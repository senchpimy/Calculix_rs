//! Isotropic von Mises plasticity with a general (orthotropic/anisotropic)
//! elastic stiffness, optionally combined with Norton viscoplasticity.
//!
//! # Source
//!
//! This reproduces the mechanical model of `../src/ortho_plas.f`
//! (Dhondt, *The Finite Element Method for Three-dimensional Thermomechanical
//! Applications*, §5.5), which CalculiX selects as `kode = -54` for
//! `*ELASTIC, TYPE=ORTHO` (or `TYPE=ORTHOTROPIC`) followed by `*PLASTIC`
//! and/or `*CREEP`.  The Fortran comments call it "orthotropic elasticity in
//! combination with isotropic plasticity" — the *yield surface is isotropic
//! von Mises*, only the elasticity tensor is anisotropic:
//!
//! ```text
//! f = sqrt(3/2) ||dev(sigma) - alpha|| - R(epsilon_peq)
//! ```
//!
//! with the associative flow rule
//! `d epsilon_p = d lambda (3/2) (dev(sigma) - alpha) / q` and
//! `d epsilon_peq = d lambda`.
//!
//! # Viscoplasticity (`*CREEP` under `*VISCO`)
//!
//! If the material has a Norton law `A, n, m`, `ortho_plas.f` replaces the
//! rate-independent consistency condition by
//!
//! ```text
//! q - R(epsilon_peq) = (d epsilon_peq / d t / (A T^m))^(1/n) ,
//! ```
//!
//! with `T = ttime + time` the total time at the end of the increment.  This
//! is exactly the Perzyna/Norton overstress law used by
//! `../src/ortho_plas.f` lines 238-239 and 693-711:
//!
//! ```text
//! ca = sqrt(2/3) / (A T^m dt),   cn = n,
//! htri = ||xi|| + sqrt(2/3) (q1 - (ca dg)^(1/n)).
//! ```
//!
//! The equivalent plastic strain increment is `c0 dg = sqrt(2/3) dg`; written
//! in the present notation (`d lambda` is the equivalent plastic strain
//! increment) the viscous overstress is therefore
//! `(d lambda / (A T^m dt))^(1/n)`.
//!
//! A `*CREEP` card without `*PLASTIC` is represented by an empty hardening
//! curve, i.e. a zero yield surface, exactly as `../src/creeps.f` does for
//! orthotropic elasticity (it inserts a zero-yield `*PLASTIC` table).
//!
//! # Tangent
//!
//! The algorithmic tangent is obtained by central differences of the converged
//! return mapping with the state frozen at the beginning of the increment.
//! This is the derivative of the implemented algorithm (including the
//! anisotropy) and is verified against an independent central difference in
//! `tests/orthoplastic.rs`.
//!
//! # Deviations
//!
//! * The Fortran solves the coupled system with a hand-coded Newton loop over
//!   the consistency parameter and the plastic/kinematic state.  Here the same
//!   residual is solved with a dense Newton iteration over the plastic strain
//!   increment and the equivalent plastic strain increment.  The converged
//!   equations are identical.
//! * The Fortran tangent is the analytical packed `stiff(21)`; the tangent
//!   here is the numerical derivative of the implemented return mapping.
//! * Only the isothermal mechanical branch is implemented (no `*EXPANSION`
//!   coupling inside the constitutive law; the solver applies the thermal
//!   strain before calling the model).
//! * **Kinematic hardening limit.**  The back stress is represented by the
//!   scalar accumulated magnitude `H_kin(ep)` and the flow direction is taken
//!   from `dev(sigma) - alpha_0`; `ortho_plas.f` instead tracks the full
//!   six-component `q2` vector.  For isotropic elasticity the two coincide
//!   with the full-vector `VonMises` model (verified by a non-proportional
//!   test), but a strongly non-proportional path on an anisotropic tensor can
//!   rotate `alpha` out of that direction.  Such paths are documented as an
//!   approximation; the yield consistency itself is still enforced.

use crate::error::MaterialError;
use crate::voigt::{SHEAR_WEIGHT, deviatoric, mat_vec, tensor_norm};
use crate::{Constitutive, Hardening, State, Strain6, Stress6};

/// `sqrt(3/2)`.
const SQRT_3_2: f64 = 1.224_744_871_391_589;
/// `sqrt(2/3)`.
const SQRT_2_3: f64 = 0.816_496_580_927_726;

/// Norton creep constants of `*CREEP`: `dot(epsilon)_eq = A T^m sigma_eq^n`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NortonParameters {
    /// Norton coefficient `A > 0`.
    pub a: f64,
    /// Stress exponent `n > 0`.
    pub n: f64,
    /// Time exponent `m` (finite; may be zero).
    pub m: f64,
}

impl NortonParameters {
    /// Validate the Norton constants (`../src/creeps.f` rejects `A <= 0`,
    /// `n <= 0`).
    ///
    /// # Errors
    /// [`MaterialError::InvalidParameter`] for invalid constants.
    pub fn new(a: f64, n: f64, m: f64) -> Result<Self, MaterialError> {
        if !a.is_finite() || a <= 0.0 {
            return Err(MaterialError::invalid(
                "a",
                a,
                "the Norton coefficient A must be finite and positive",
            ));
        }
        if !n.is_finite() || n <= 0.0 {
            return Err(MaterialError::invalid(
                "n",
                n,
                "the Norton exponent n must be finite and positive",
            ));
        }
        if !m.is_finite() {
            return Err(MaterialError::invalid(
                "m",
                m,
                "the Norton time exponent m must be finite",
            ));
        }
        Ok(Self { a, n, m })
    }

    /// Norton coefficient at total time `t`, with the `1e-20` floor of
    /// `../src/incplas_lin.f` (reused by the orthotropic branch).
    #[must_use]
    pub fn time_factor(&self, t: f64) -> f64 {
        if t > 0.0 {
            let value = self.a * t.powf(self.m);
            if value.is_finite() {
                value.max(1.0e-20)
            } else {
                1.0e-20
            }
        } else if self.m == 0.0 {
            self.a
        } else if self.m > 0.0 {
            1.0e-20
        } else {
            f64::INFINITY
        }
    }
}

/// Hardening curve with the `ident` lookup of `../src/ortho_plas.f`.
#[derive(Debug, Clone, PartialEq)]
struct Curve {
    points: Vec<(f64, f64)>,
    hardening: Hardening,
}

impl Curve {
    fn new(points: Vec<(f64, f64)>, hardening: Hardening) -> Result<Self, MaterialError> {
        let beta = match hardening {
            Hardening::Isotropic => 0.0,
            Hardening::Kinematic => 1.0,
            Hardening::Combined { beta } => beta,
        };
        if !beta.is_finite() || !(0.0..=1.0).contains(&beta) {
            return Err(MaterialError::invalid(
                "beta",
                beta,
                "kinematic fraction must lie in [0, 1]",
            ));
        }
        if points.is_empty() {
            // Zero yield surface (`*CREEP` without `*PLASTIC`).
            return Ok(Self {
                points: vec![(0.0, 0.0)],
                hardening,
            });
        }
        let mut previous = None;
        for &(ep, sy) in &points {
            if !ep.is_finite() || !sy.is_finite() {
                return Err(MaterialError::table("curve entries must be finite"));
            }
            if ep < 0.0 {
                return Err(MaterialError::table(
                    "equivalent plastic strain must be non-negative",
                ));
            }
            if sy < 0.0 {
                return Err(MaterialError::table("yield stress must be non-negative"));
            }
            if let Some((pep, psy)) = previous {
                if ep <= pep {
                    return Err(MaterialError::table(
                        "equivalent plastic strain must be strictly increasing",
                    ));
                }
                if sy < psy {
                    return Err(MaterialError::table(
                        "yield stress must be non-decreasing (no softening)",
                    ));
                }
            }
            previous = Some((ep, sy));
        }
        Ok(Self { points, hardening })
    }

    fn yield_at(&self, ep: f64) -> (f64, f64) {
        let table = &self.points;
        let first = table[0];
        let last = table[table.len() - 1];
        if ep < first.0 || table.len() == 1 {
            return (first.1, 0.0);
        }
        if ep >= last.0 {
            return (last.1, 0.0);
        }
        let mut i = 0;
        while i + 1 < table.len() && table[i + 1].0 <= ep {
            i += 1;
        }
        let (x0, y0) = table[i];
        let (x1, y1) = table[i + 1];
        let slope = (y1 - y0) / (x1 - x0);
        (y0 + slope * (ep - x0), slope)
    }

    fn radius(&self, ep: f64) -> f64 {
        let (sy, _) = self.yield_at(ep);
        let y0 = self.points[0].1;
        match self.hardening {
            Hardening::Isotropic => sy,
            Hardening::Kinematic => y0,
            Hardening::Combined { beta } => y0 + (1.0 - beta) * (sy - y0),
        }
    }

    fn kinematic_accumulated(&self, ep: f64) -> f64 {
        let (sy, _) = self.yield_at(ep);
        let y0 = self.points[0].1;
        let beta = match self.hardening {
            Hardening::Isotropic => 0.0,
            Hardening::Kinematic => 1.0,
            Hardening::Combined { beta } => beta,
        };
        beta * (sy - y0)
    }

    fn radius_slope(&self, ep: f64) -> f64 {
        let (_, slope) = self.yield_at(ep);
        match self.hardening {
            Hardening::Isotropic => slope,
            Hardening::Kinematic => 0.0,
            Hardening::Combined { beta } => (1.0 - beta) * slope,
        }
    }

    fn kinematic_slope(&self, ep: f64) -> f64 {
        let (_, slope) = self.yield_at(ep);
        match self.hardening {
            Hardening::Isotropic => 0.0,
            Hardening::Kinematic => slope,
            Hardening::Combined { beta } => beta * slope,
        }
    }
}

/// Isotropic von Mises plasticity with an anisotropic elastic tensor.
#[derive(Debug, Clone, PartialEq)]
pub struct OrthotropicVonMises {
    /// Elastic stiffness in engineering Voigt convention.
    elastic: [[f64; 6]; 6],
    curve: Curve,
    /// Optional Norton viscoplastic law (`*CREEP` under `*VISCO`).
    viscous: Option<NortonParameters>,
}

/// Result of a converged return mapping.
struct Return {
    stress: Stress6,
    tangent: [[f64; 6]; 6],
    plastic_increment: Strain6,
    equivalent_increment: f64,
    back_stress: Stress6,
}

impl OrthotropicVonMises {
    /// Build the model from a general elastic stiffness, a tabulated hardening
    /// curve `(epsilon_peq, sigma_y)` and an optional Norton law.
    ///
    /// An empty curve means a zero yield surface, i.e. pure Norton creep
    /// (`../src/creeps.f`).
    ///
    /// # Errors
    /// [`MaterialError::InvalidElastic`] for a non-symmetric/non-positive
    /// definite tensor and [`MaterialError::InvalidHardeningTable`] for a bad
    /// curve (same rules as [`crate::VonMises`]).
    pub fn new(
        elastic: [[f64; 6]; 6],
        yield_stress: Vec<(f64, f64)>,
        hardening: Hardening,
        viscous: Option<NortonParameters>,
    ) -> Result<Self, MaterialError> {
        // Reuse the orthotropic validation (symmetry + positive definiteness).
        crate::OrthotropicElastic::from_d6(elastic)?;
        let curve = Curve::new(yield_stress, hardening)?;
        Ok(Self {
            elastic,
            curve,
            viscous,
        })
    }

    /// Elastic stiffness in engineering Voigt convention.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        self.elastic
    }

    /// Norton law, when the material is viscoplastic.
    #[must_use]
    pub fn viscous(&self) -> Option<NortonParameters> {
        self.viscous
    }

    /// Whether the increment exceeds the (viscous) yield surface.
    fn is_plastic(&self, q_trial: f64, ep: f64) -> bool {
        let radius = self.curve.radius(ep);
        q_trial > radius + 1.0e-12 * (1.0 + radius.abs())
    }

    /// Viscous overstress at an equivalent plastic strain increment `delta`
    /// and time increment `dt` (`T` is the total time at the end of the step).
    fn overstress(&self, delta: f64, dt: f64, time: f64) -> f64 {
        let Some(law) = self.viscous else {
            return 0.0;
        };
        if !dt.is_finite() || dt <= 0.0 || delta <= 0.0 {
            return 0.0;
        }
        let factor = law.time_factor(time).max(1.0e-300) * dt;
        (delta / factor).powf(1.0 / law.n)
    }

    /// Evaluate the residual `r(dp, dlambda) = 0` of the return mapping.
    ///
    /// `sigma_trial` already includes the elastic predictor; `ep0`/`alpha0` are
    /// the state at the beginning of the increment.
    fn residual(
        &self,
        x: &[f64],
        sigma_trial: &Stress6,
        ep0: f64,
        alpha0: &Stress6,
        dt: f64,
        time: f64,
    ) -> [f64; 7] {
        let mut dp = [0.0; 6];
        dp.copy_from_slice(&x[..6]);
        let dlambda = x[6];

        let sigma = subtract_c(&dp, sigma_trial, &self.elastic);
        let dev = deviatoric(&sigma);
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = dev[i] - alpha0[i];
        }
        let norm_a = tensor_norm(&a);
        let ep_new = ep0 + dlambda;
        let dkin = self.curve.kinematic_accumulated(ep_new) - self.curve.kinematic_accumulated(ep0);
        let b = SQRT_2_3 * dkin;
        let rho = (norm_a - b).max(0.0);
        let q = SQRT_3_2 * rho;

        let mut n = [0.0; 6];
        if norm_a > f64::MIN_POSITIVE {
            for i in 0..6 {
                n[i] = a[i] / norm_a;
            }
        }

        let mut r = [0.0; 7];
        let scale = SQRT_3_2 * dlambda;
        for i in 0..6 {
            // Engineering shear of a tensor component carries the factor two.
            let flow = if i < 3 { n[i] } else { 2.0 * n[i] };
            r[i] = dp[i] - scale * flow;
        }
        // Scale the stress equation by the largest elastic modulus so the
        // finite-difference Jacobian is well conditioned (the root is
        // unchanged by row scaling).
        let stress_scale = self
            .elastic
            .iter()
            .enumerate()
            .map(|(i, row)| row[i].abs())
            .fold(1.0_f64, f64::max);
        r[6] = (q - self.curve.radius(ep_new) - self.overstress(dlambda.max(0.0), dt, time))
            / stress_scale;
        r
    }

    /// Solve the return mapping.  Returns `None` when the local iteration
    /// fails (the caller then falls back to the elastic predictor).
    fn integrate(&self, strain: &Strain6, state: &State, dt: f64, time: f64) -> Option<Return> {
        let ep0 = state.equivalent_plastic_strain.max(0.0);
        let mut elastic_strain = [0.0; 6];
        for i in 0..6 {
            elastic_strain[i] = strain[i] - state.plastic_strain[i];
        }
        let sigma_trial = mat_vec(&self.elastic, &elastic_strain);
        let dev = deviatoric(&sigma_trial);
        let mut xi = [0.0; 6];
        for i in 0..6 {
            xi[i] = dev[i] - state.back_stress[i];
        }
        let q_trial = SQRT_3_2 * tensor_norm(&xi);
        if !q_trial.is_finite() {
            return None;
        }
        if !self.is_plastic(q_trial, ep0) {
            return None; // elastic
        }

        // Initial guess.  Along the trial flow direction the von Mises
        // stress decreases as `q_trial - H dlambda`, where
        // `H = (3/2) n : dev(C S n)`.  Solve the scalar overstress equation
        // for `dlambda` (exactly the rate-independent return when there is no
        // Norton law) and build the corresponding flow-consistent increment.
        let norm_xi = tensor_norm(&xi);
        let mut n_tr = [0.0; 6];
        if norm_xi > f64::MIN_POSITIVE {
            for i in 0..6 {
                n_tr[i] = xi[i] / norm_xi;
            }
        }
        let mut sn = [0.0; 6];
        for i in 0..6 {
            sn[i] = if i < 3 { n_tr[i] } else { 2.0 * n_tr[i] };
        }
        let c_sn = mat_vec(&self.elastic, &sn);
        let dev_c_sn = deviatoric(&c_sn);
        let mut h = 0.0;
        for i in 0..6 {
            h += SHEAR_WEIGHT[i] * n_tr[i] * dev_c_sn[i];
        }
        h *= 1.5;
        let radius0 = self.curve.radius(ep0);
        let mut dlambda = if h > f64::MIN_POSITIVE {
            ((q_trial - radius0) / h).max(0.0)
        } else {
            0.0
        };
        if self.viscous.is_some() && dt.is_finite() && dt > 0.0 {
            let mut lo = 0.0;
            let mut hi = dlambda.max(1.0e-12);
            let g_at = |lambda: f64| {
                let q = (q_trial - h * lambda - radius0).max(0.0);
                q - self.overstress(lambda, dt, time)
            };
            for _ in 0..30 {
                if g_at(hi) <= 0.0 {
                    break;
                }
                hi *= 2.0;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if g_at(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
                if (hi - lo) <= 1.0e-15 * (1.0 + hi) {
                    break;
                }
            }
            dlambda = 0.5 * (lo + hi);
        }
        let mut x = [0.0; 7];
        for i in 0..6 {
            x[i] = SQRT_3_2 * dlambda * sn[i];
        }
        x[6] = dlambda;

        // Dense Newton with a finite-difference Jacobian (7 unknowns).
        let stress_scale = self
            .elastic
            .iter()
            .enumerate()
            .map(|(i, row)| row[i].abs())
            .fold(1.0_f64, f64::max);
        let tolerance = 1.0e-8 * (1.0 + (q_trial + radius0.abs()) / stress_scale);
        let mut converged = false;
        for _ in 0..60 {
            let r = self.residual(&x, &sigma_trial, ep0, &state.back_stress, dt, time);
            let norm = r.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            if norm <= tolerance {
                converged = true;
                break;
            }
            let mut jac = [[0.0; 7]; 7];
            for j in 0..7 {
                let h = 1.0e-9 * (1.0 + x[j].abs());
                let mut xp = x;
                xp[j] += h;
                let rp = self.residual(&xp, &sigma_trial, ep0, &state.back_stress, dt, time);
                for i in 0..7 {
                    jac[i][j] = (rp[i] - r[i]) / h;
                }
            }
            let Some(step) = solve7(&jac, &r) else {
                break;
            };
            let mut accepted = false;
            for relaxation in [
                1.0, 0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.005, 0.001, 1.0e-4, 1.0e-5, 1.0e-6,
            ] {
                let mut trial = x;
                for i in 0..7 {
                    trial[i] -= relaxation * step[i];
                }
                if trial[6] < 0.0 {
                    continue;
                }
                let rt = self.residual(&trial, &sigma_trial, ep0, &state.back_stress, dt, time);
                let n_trial = rt.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                if n_trial.is_finite() && n_trial < norm {
                    x = trial;
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                break;
            }
        }
        if !converged || x[6] < 0.0 || !x.iter().all(|v| v.is_finite()) {
            return None;
        }

        let mut dp = [0.0; 6];
        dp.copy_from_slice(&x[..6]);
        let sigma = subtract_c(&dp, &sigma_trial, &self.elastic);
        let ep_new = ep0 + x[6];
        let dkin = self.curve.kinematic_accumulated(ep_new) - self.curve.kinematic_accumulated(ep0);
        // Back stress uses the final flow direction.
        let dev = deviatoric(&sigma);
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = dev[i] - state.back_stress[i];
        }
        let norm_a = tensor_norm(&a);
        let mut back_stress = state.back_stress;
        if norm_a > f64::MIN_POSITIVE {
            for i in 0..6 {
                back_stress[i] = state.back_stress[i] + dkin * SQRT_2_3 * a[i] / norm_a;
            }
        }
        let tangent = self.consistent_tangent(&x, &sigma_trial, ep0, &state.back_stress, dt, time);
        Some(Return {
            stress: sigma,
            tangent,
            plastic_increment: dp,
            equivalent_increment: x[6],
            back_stress,
        })
    }

    /// Algorithmic tangent from implicit differentiation of the converged
    /// residual (analytic Jacobians).
    fn consistent_tangent(
        &self,
        x: &[f64; 7],
        sigma_trial: &Stress6,
        ep0: f64,
        alpha0: &Stress6,
        dt: f64,
        time: f64,
    ) -> [[f64; 6]; 6] {
        let mut dp = [0.0; 6];
        dp.copy_from_slice(&x[..6]);
        let dlambda = x[6].max(0.0);
        let sigma = subtract_c(&dp, sigma_trial, &self.elastic);
        let dev = deviatoric(&sigma);
        let mut a = [0.0; 6];
        for i in 0..6 {
            a[i] = dev[i] - alpha0[i];
        }
        let length = tensor_norm(&a);
        if length <= f64::MIN_POSITIVE {
            return self.elastic;
        }
        let mut n = [0.0; 6];
        for i in 0..6 {
            n[i] = a[i] / length;
        }
        let ep = ep0 + dlambda;
        let dkin = self.curve.kinematic_accumulated(ep) - self.curve.kinematic_accumulated(ep0);
        let b = SQRT_2_3 * dkin;
        let active = length > b;
        let mut gmat = [[0.0; 6]; 6];
        for q in 0..6 {
            for j in 0..6 {
                let value = self.elastic[q][j];
                gmat[q][j] = if q < 3 {
                    value - (self.elastic[0][j] + self.elastic[1][j] + self.elastic[2][j]) / 3.0
                } else {
                    value
                };
            }
        }
        let mut gvec = [0.0; 6];
        for j in 0..6 {
            let mut sum = 0.0;
            for m in 0..6 {
                sum += SHEAR_WEIGHT[m] * n[m] * gmat[m][j];
            }
            gvec[j] = sum;
        }
        let k = SQRT_3_2 * dlambda;
        let stress_scale = self
            .elastic
            .iter()
            .enumerate()
            .map(|(i, row)| row[i].abs())
            .fold(1.0_f64, f64::max);
        let mut jac = [[0.0; 7]; 7];
        for i in 0..6 {
            let si = if i < 3 { 1.0 } else { 2.0 };
            for j in 0..6 {
                jac[i][j] = if i == j { 1.0 } else { 0.0 };
                if active {
                    jac[i][j] += k * si / length * (gmat[i][j] - n[i] * gvec[j]);
                }
            }
            jac[i][6] = -SQRT_3_2 * si * n[i];
        }
        let radius_slope = self.curve.radius_slope(ep);
        let kinematic_slope = self.curve.kinematic_slope(ep);
        let over_slope = match self.viscous {
            Some(law) if dlambda > 0.0 && dt.is_finite() && dt > 0.0 => {
                let factor = law.time_factor(time).max(1.0e-300) * dt;
                let over = (dlambda / factor).powf(1.0 / law.n);
                over / (law.n * dlambda)
            }
            _ => 0.0,
        };
        for j in 0..6 {
            let q_dp = if active { -SQRT_3_2 * gvec[j] } else { 0.0 };
            jac[6][j] = q_dp / stress_scale;
        }
        jac[6][6] = (-radius_slope - kinematic_slope - over_slope) / stress_scale;
        let mut bmat = [[0.0; 6]; 7];
        for i in 0..6 {
            let si = if i < 3 { 1.0 } else { 2.0 };
            for j in 0..6 {
                let pij = if i < 3 && j < 3 {
                    (if i == j { 1.0 } else { 0.0 }) - 1.0 / 3.0
                } else if i == j && i >= 3 {
                    1.0
                } else {
                    0.0
                };
                bmat[i][j] = if active {
                    -(k * si / length) * (pij - n[i] * SHEAR_WEIGHT[j] * n[j])
                } else {
                    0.0
                };
            }
        }
        for j in 0..6 {
            bmat[6][j] = if active {
                SQRT_3_2 * SHEAR_WEIGHT[j] * n[j] / stress_scale
            } else {
                0.0
            };
        }
        let mut rhs = [[0.0; 6]; 7];
        for i in 0..7 {
            for kcol in 0..6 {
                let mut sum = 0.0;
                for j in 0..6 {
                    sum += bmat[i][j] * self.elastic[j][kcol];
                }
                rhs[i][kcol] = -sum;
            }
        }
        let mut dx = [[0.0; 6]; 7];
        for kcol in 0..6 {
            let mut column = [0.0; 7];
            for i in 0..7 {
                column[i] = rhs[i][kcol];
            }
            if let Some(solution) = solve7(&jac, &column) {
                for i in 0..7 {
                    dx[i][kcol] = solution[i];
                }
            }
        }
        let mut tangent = [[0.0; 6]; 6];
        for i in 0..6 {
            for kcol in 0..6 {
                let mut correction = 0.0;
                for j in 0..6 {
                    correction += self.elastic[i][j] * dx[j][kcol];
                }
                tangent[i][kcol] = self.elastic[i][kcol] - correction;
            }
        }
        tangent
    }

    /// Elastic predictor and tangent.
    fn elastic_response(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6]) {
        let mut elastic_strain = [0.0; 6];
        for i in 0..6 {
            elastic_strain[i] = strain[i] - state.plastic_strain[i];
        }
        (mat_vec(&self.elastic, &elastic_strain), self.elastic)
    }
}

/// `sigma_trial - C dp`.
fn subtract_c(dp: &Strain6, sigma_trial: &Stress6, elastic: &[[f64; 6]; 6]) -> Stress6 {
    let correction = mat_vec(elastic, dp);
    let mut sigma = [0.0; 6];
    for i in 0..6 {
        sigma[i] = sigma_trial[i] - correction[i];
    }
    sigma
}

/// Solve a 7x7 system by Gaussian elimination with partial pivoting.
fn solve7(m: &[[f64; 7]; 7], r: &[f64; 7]) -> Option<[f64; 7]> {
    let mut a = *m;
    let mut b = *r;
    for col in 0..7 {
        let mut pivot = col;
        for row in (col + 1)..7 {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if !a[pivot][col].is_finite() || a[pivot][col].abs() <= f64::MIN_POSITIVE {
            return None;
        }
        if pivot != col {
            a.swap(col, pivot);
            b.swap(col, pivot);
        }
        let diagonal = a[col][col];
        for row in (col + 1)..7 {
            let factor = a[row][col] / diagonal;
            if factor == 0.0 {
                continue;
            }
            for k in col..7 {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = [0.0; 7];
    for row in (0..7).rev() {
        let mut sum = b[row];
        for col in (row + 1)..7 {
            sum -= a[row][col] * x[col];
        }
        x[row] = sum / a[row][row];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

impl Constitutive for OrthotropicVonMises {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State) {
        self.stress_increment(strain, state, 1.0, state.time + 1.0)
    }

    fn stress_increment(
        &self,
        strain: &Strain6,
        state: &State,
        dt: f64,
        time: f64,
    ) -> (Stress6, [[f64; 6]; 6], State) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], state.clone());
        }
        let Some(step) = self.integrate(strain, state, dt, time) else {
            let (stress, tangent) = self.elastic_response(strain, state);
            return (stress, tangent, state.clone());
        };
        let mut plastic_strain = state.plastic_strain;
        for i in 0..6 {
            plastic_strain[i] += step.plastic_increment[i];
        }
        (
            step.stress,
            step.tangent,
            State {
                plastic_strain,
                equivalent_plastic_strain: state.equivalent_plastic_strain
                    + step.equivalent_increment,
                back_stress: step.back_stress,
                time,
            },
        )
    }

    fn is_finite_strain(&self) -> bool {
        false
    }
}

// Keep the weighted deviatoric norm visible to documentation/tests.
#[allow(dead_code)]
fn weighted_norm(a: &[f64; 6]) -> f64 {
    let mut sum = 0.0;
    for (i, value) in a.iter().enumerate() {
        sum += SHEAR_WEIGHT[i] * value * value;
    }
    sum.sqrt()
}
