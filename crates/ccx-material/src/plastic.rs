//! Small-strain von Mises (J2) plasticity with radial return.
//!
//! The implementation follows the additive elastoplasticity model of
//! `src/incplas_lin.f` (CalculiX, small geometrical changes), which itself
//! refers to Dhondt, *The Finite Element Method for Three-dimensional
//! Thermomechanical Applications* (Wiley, 2004), section 5.3:
//!
//! * additive decomposition `epsilon = epsilon^e + epsilon^p`;
//! * von Mises yield function `q = sqrt(3/2) ||dev(sigma) - alpha||`;
//! * associative flow rule `d epsilon^p = d lambda (3/2) s / q`;
//! * equivalent plastic strain rate `d epsilon^peq = d lambda`;
//! * tabulated hardening curve `(epsilon^peq, sigma_y)` read from `*PLASTIC`.
//!
//! `incplas_lin.f` writes the consistency parameter as `cop` and uses the
//! equivalent plastic strain increment `Delta epsilon^peq = sqrt(2/3) cop`.
//! The radial return below is written directly in `Delta lambda` (equal to the
//! equivalent plastic strain increment), so the Fortran relation is
//! `cop = sqrt(3/2) Delta lambda`.
//!
//! Hardening:
//! * [`Hardening::Isotropic`] expands the yield surface with the tabulated
//!   curve (`fiso`) exactly as `incplas_lin.f`.
//! * [`Hardening::Kinematic`] translates the yield surface.  The back stress
//!   is updated with the slope of the tabulated curve, matching the
//!   `fkin - fkin0` term of `incplas_lin.f`.
//! * [`Hardening::Combined`] splits the same tabulated curve into an isotropic
//!   fraction `1 - beta` and a kinematic fraction `beta`.  CalculiX proper
//!   reads the isotropic part from `*CYCLIC HARDENING`, which is not part of
//!   this crate's API; the split is therefore documented as an API-level
//!   simplification (see the final report).
//!
//! The consistent tangent `d sigma / d epsilon` is the analytical derivative of
//! the return mapping (not the Fortran packed stiffness); it is verified
//! against central differences in `tests/plasticity.rs`.

use crate::error::MaterialError;
use crate::linear::validate_isotropic;
use crate::voigt::{SHEAR_WEIGHT, deviatoric, isotropic_d6, mat_vec, tensor_norm};
use crate::{Constitutive, State, Strain6, Stress6};

/// `sqrt(3/2)`, the factor between a tensor norm and the von Mises stress.
const SQRT_3_2: f64 = 1.224_744_871_391_589;
/// `sqrt(2/3)`.
const SQRT_2_3: f64 = 0.816_496_580_927_726;

/// Hardening rule selected by `*PLASTIC,HARDENING=...`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Hardening {
    /// Isotropic hardening (default of `*PLASTIC`).
    Isotropic,
    /// Kinematic hardening (`HARDENING=KINEMATIC`).
    Kinematic,
    /// Combined isotropic/kinematic hardening.
    ///
    /// `beta` is the kinematic fraction (`0` = isotropic, `1` = kinematic).
    Combined {
        /// Kinematic fraction, required to be in `[0, 1]`.
        beta: f64,
    },
}

impl Hardening {
    /// Kinematic fraction `beta`.
    #[must_use]
    fn beta(self) -> f64 {
        match self {
            Self::Isotropic => 0.0,
            Self::Kinematic => 1.0,
            Self::Combined { beta } => beta,
        }
    }
}

/// Small-strain von Mises elastoplastic material.
///
/// The tabulated curve `yield_stress` contains `(epsilon_peq, sigma_y)` pairs
/// as read underneath `*PLASTIC`.  CalculiX stores these as *true* stresses;
/// the interpolation is linear between points and constant outside the table,
/// exactly as the `ident`/`fiso` logic of `src/incplas_lin.f`.
#[derive(Debug, Clone, PartialEq)]
pub struct VonMises {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
    /// Tabulated isotropic hardening curve `(epsilon_peq, sigma_y)`.
    pub yield_stress: Vec<(f64, f64)>,
    /// Hardening rule.
    pub hardening: Hardening,
}

impl VonMises {
    /// Validate and create a von Mises material.
    ///
    /// # Errors
    /// * [`MaterialError::InvalidParameter`] for invalid `E`, `nu` or `beta`;
    /// * [`MaterialError::InvalidHardeningTable`] when the curve is empty,
    ///   contains non-finite values, has non-increasing equivalent plastic
    ///   strain or decreasing yield stress (softening is not supported by the
    ///   monotone radial return).
    pub fn new(
        young: f64,
        poisson: f64,
        yield_stress: Vec<(f64, f64)>,
        hardening: Hardening,
    ) -> Result<Self, MaterialError> {
        validate_isotropic(young, poisson)?;
        let beta = hardening.beta();
        if !beta.is_finite() || !(0.0..=1.0).contains(&beta) {
            return Err(MaterialError::invalid(
                "beta",
                beta,
                "kinematic fraction must lie in [0, 1]",
            ));
        }
        if yield_stress.is_empty() {
            return Err(MaterialError::table(
                "the curve must contain at least one (epsilon_peq, sigma_y) pair",
            ));
        }
        let mut previous = None;
        for &(ep, sy) in &yield_stress {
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
        Ok(Self {
            young,
            poisson,
            yield_stress,
            hardening,
        })
    }

    /// Lamé parameters `(lambda, mu)`.
    #[must_use]
    pub fn lame(&self) -> (f64, f64) {
        let lambda =
            self.young * self.poisson / ((1.0 + self.poisson) * (1.0 - 2.0 * self.poisson));
        let mu = self.young / (2.0 * (1.0 + self.poisson));
        (lambda, mu)
    }

    /// Interpolated yield stress and its derivative with respect to the
    /// equivalent plastic strain.
    ///
    /// This reproduces `incplas_lin.f`: the first/last table values are held
    /// constant outside the tabulated range and the derivative is zero there.
    #[must_use]
    pub fn yield_at(&self, ep: f64) -> (f64, f64) {
        let table = &self.yield_stress;
        let first = table[0];
        let last = table[table.len() - 1];
        if ep < first.0 || table.len() == 1 {
            return (first.1, 0.0);
        }
        if ep >= last.0 {
            return (last.1, 0.0);
        }
        // Largest i with x_i <= ep, matching the `ident` lookup used by
        // CalculiX (at an interior node the upper segment is selected).
        let mut i = 0;
        while i + 1 < table.len() && table[i + 1].0 <= ep {
            i += 1;
        }
        let (x0, y0) = table[i];
        let (x1, y1) = table[i + 1];
        let slope = (y1 - y0) / (x1 - x0);
        (y0 + slope * (ep - x0), slope)
    }

    /// Isotropic part of the current yield radius.
    fn radius(&self, ep: f64) -> f64 {
        let (sy, _) = self.yield_at(ep);
        let y0 = self.yield_stress[0].1;
        match self.hardening {
            Hardening::Isotropic => sy,
            Hardening::Kinematic => y0,
            Hardening::Combined { beta } => y0 + (1.0 - beta) * (sy - y0),
        }
    }

    /// Accumulated kinematic back-stress magnitude (in von Mises stress units).
    ///
    /// The yield function uses `xi = dev(sigma) - alpha`, i.e. `alpha` is the
    /// conventional centre of the yield surface.  CalculiX stores the opposite
    /// sign in its `xstate` array (`stbl` in `incplas_lin.f` is `-alpha`).
    fn kinematic_accumulated(&self, ep: f64) -> f64 {
        let (sy, _) = self.yield_at(ep);
        let y0 = self.yield_stress[0].1;
        self.hardening.beta() * (sy - y0)
    }

    /// Total hardening slope in von Mises stress units:
    /// `d(radius)/d(ep) + d(kinematic)/d(ep)`.  For all three hardening
    /// options this equals the slope of the tabulated curve.
    fn total_hardening(&self, ep: f64) -> f64 {
        let (_, slope) = self.yield_at(ep);
        slope
    }

    /// Consistency function of the radial return.
    ///
    /// With `Delta = Delta lambda` the plastic multiplier (equal to the
    /// equivalent plastic strain increment), the return condition is
    ///
    /// ```text
    /// g(Delta) = q_trial - 3 mu Delta
    ///            - [H_kin(ep0 + Delta) - H_kin(ep0)]
    ///            - R(ep0 + Delta) = 0
    /// ```
    ///
    /// where `R` is the isotropic yield radius and `H_kin` the accumulated
    /// kinematic hardening.  For pure isotropic hardening the middle bracket is
    /// zero and `g = q_trial - 3 mu Delta - sigma_y(ep0 + Delta)`, the classical
    /// radial-return equation.
    fn consistency(&self, q_trial: f64, ep0: f64, delta: f64, mu: f64) -> f64 {
        let ep = ep0 + delta;
        q_trial
            - 3.0 * mu * delta
            - (self.kinematic_accumulated(ep) - self.kinematic_accumulated(ep0))
            - self.radius(ep)
    }

    /// Solve `g(Delta) = 0` with a safeguarded Newton iteration, falling back to
    /// bisection (as `incplas_lin.f` does) if Newton leaves the admissible
    /// interval.
    fn solve_delta(&self, q_trial: f64, ep0: f64, mu: f64) -> f64 {
        let upper = q_trial / (3.0 * mu);
        let tolerance = 1.0e-12 * (1.0 + q_trial);

        let slope0 = self.total_hardening(ep0);
        let mut delta = q_trial / (3.0 * mu + slope0);
        delta = delta.clamp(0.0, upper);

        let mut converged = false;
        for _ in 0..50 {
            let g = self.consistency(q_trial, ep0, delta, mu);
            if g.abs() <= tolerance {
                converged = true;
                break;
            }
            let derivative = -(3.0 * mu + self.total_hardening(ep0 + delta));
            let step = -g / derivative;
            delta += step;
            if !delta.is_finite() || delta < 0.0 || delta > upper {
                break;
            }
            if step.abs() <= 1.0e-14 * delta.abs().max(1.0) {
                converged = true;
                break;
            }
        }
        if converged {
            return delta;
        }

        // Monotone bisection fallback: g(0) >= 0 and g(upper) <= 0.
        let mut lo = 0.0;
        let mut hi = upper;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            let g = self.consistency(q_trial, ep0, mid, mu);
            if g > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if (hi - lo).abs() <= 1.0e-16 * hi.abs().max(1.0) {
                break;
            }
        }
        0.5 * (lo + hi)
    }

    /// Analytical consistent tangent of the radial return.
    ///
    /// Derivation (engineering Voigt, weighted norm `||a||^2 = a^T W a`):
    ///
    /// ```text
    /// sigma = p 1 + s,   s_tr = dev(C eps),   r = ||xi_tr||,
    /// n = xi_tr / r,     q = sqrt(3/2) r,
    /// d sigma = dp 1 + (1 - 2 mu sqrt(3/2) dLambda / r) (P - n n^T W) C d eps
    ///                 + [H_tot / (3 mu + H_tot)] n n^T W C d eps,
    /// ```
    ///
    /// with `P = I - (1/3) m m^T`, `m = [1,1,1,0,0,0]^T`,
    /// `H_tot = dR/dep + dH_kin/dep` and `W = diag(1,1,1,2,2,2)`.
    /// `H_tot` equals the tabulated curve slope for every hardening option.
    fn consistent_tangent(
        &self,
        elastic: &[[f64; 6]; 6],
        n: &[f64; 6],
        r: f64,
        delta: f64,
        ep_new: f64,
    ) -> [[f64; 6]; 6] {
        let (_, mu) = self.lame();
        let hardening = self.total_hardening(ep_new);
        let factor_p = 1.0 - 2.0 * mu * SQRT_3_2 * delta / r;
        let factor_n = hardening / (3.0 * mu + hardening);

        let mut d = [[0.0; 6]; 6];
        for i in 0..6 {
            // m_i: 1 for normal components, 0 for shear.
            let mi = if i < 3 { 1.0 } else { 0.0 };
            for j in 0..6 {
                // (m^T C)_j, (P C)_{ij} and (n^T W C)_j.
                let tr_col = elastic[0][j] + elastic[1][j] + elastic[2][j];
                let mut nwc = 0.0;
                for k in 0..6 {
                    nwc += n[k] * SHEAR_WEIGHT[k] * elastic[k][j];
                }
                let pc = elastic[i][j] - mi * tr_col / 3.0;
                let hydro = mi * tr_col / 3.0;
                d[i][j] = hydro + factor_p * (pc - n[i] * nwc) + factor_n * n[i] * nwc;
            }
        }
        d
    }
}

impl Constitutive for VonMises {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State) {
        let (lambda, mu) = self.lame();
        let elastic = isotropic_d6(lambda, mu);

        let ep0 = state.equivalent_plastic_strain.max(0.0);
        let plastic = state.plastic_strain;

        // Trial elastic strain and stress.
        let mut elastic_strain = [0.0; 6];
        for i in 0..6 {
            elastic_strain[i] = strain[i] - plastic[i];
        }
        let sigma_trial = mat_vec(&elastic, &elastic_strain);

        // Trial radius vector xi = dev(sigma) - alpha.
        let dev = deviatoric(&sigma_trial);
        let mut xi = [0.0; 6];
        for i in 0..6 {
            xi[i] = dev[i] - state.back_stress[i];
        }
        let r = tensor_norm(&xi);
        let q_trial = SQRT_3_2 * r;
        let radius0 = self.radius(ep0);
        let f_trial = q_trial - radius0;

        // Elastic step (or purely hydrostatic state).
        if f_trial <= 1.0e-12 * (1.0 + radius0.abs()) || r <= f64::MIN_POSITIVE {
            return (sigma_trial, elastic, state.clone());
        }

        let delta = self.solve_delta(q_trial, ep0, mu);
        let ep_new = ep0 + delta;

        // Unit direction of the trial radius vector (tensor components).
        let mut n = [0.0; 6];
        for i in 0..6 {
            n[i] = xi[i] / r;
        }

        // sigma_new = sigma_trial - 2 mu sqrt(3/2) Delta n.
        let reduction = 2.0 * mu * SQRT_3_2 * delta;
        let mut sigma = [0.0; 6];
        for i in 0..6 {
            sigma[i] = sigma_trial[i] - reduction * n[i];
        }

        // epsilon^p += S sqrt(3/2) Delta n (S=2 on shear components).
        let tensor_increment = SQRT_3_2 * delta;
        let mut plastic_new = [0.0; 6];
        for i in 0..6 {
            let engineering = if i < 3 { 1.0 } else { 2.0 };
            plastic_new[i] = plastic[i] + engineering * tensor_increment * n[i];
        }

        // alpha += (H_kin(ep_new) - H_kin(ep_old)) sqrt(2/3) n.
        let kinematic_increment =
            self.kinematic_accumulated(ep_new) - self.kinematic_accumulated(ep0);
        let mut back_stress = [0.0; 6];
        for i in 0..6 {
            back_stress[i] = state.back_stress[i] + kinematic_increment * SQRT_2_3 * n[i];
        }

        let tangent = self.consistent_tangent(&elastic, &n, r, delta, ep_new);

        (
            sigma,
            tangent,
            State {
                plastic_strain: plastic_new,
                equivalent_plastic_strain: ep_new,
                back_stress,
                time: state.time,
            },
        )
    }

    fn is_finite_strain(&self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::voigt::{TENSOR_PAIR, double_contract};

    #[test]
    fn table_interpolation_matches_fortran() {
        let m = VonMises::new(
            210_000.0,
            0.3,
            vec![(0.0, 800.0), (0.1, 1600.0)],
            Hardening::Isotropic,
        )
        .unwrap();
        assert_eq!(m.yield_at(-1.0), (800.0, 0.0));
        assert_eq!(m.yield_at(0.0), (800.0, 8000.0));
        assert_eq!(m.yield_at(0.05), (1200.0, 8000.0));
        assert_eq!(m.yield_at(0.1), (1600.0, 0.0));
        assert_eq!(m.yield_at(1.0), (1600.0, 0.0));
    }

    #[test]
    fn rejects_invalid_tables() {
        assert!(VonMises::new(1.0, 0.3, vec![], Hardening::Isotropic).is_err());
        assert!(
            VonMises::new(
                1.0,
                0.3,
                vec![(0.1, 10.0), (0.0, 20.0)],
                Hardening::Isotropic
            )
            .is_err()
        );
        assert!(
            VonMises::new(
                1.0,
                0.3,
                vec![(0.0, 20.0), (0.1, 10.0)],
                Hardening::Isotropic
            )
            .is_err()
        );
        assert!(
            VonMises::new(
                1.0,
                0.3,
                vec![(0.0, 10.0)],
                Hardening::Combined { beta: 1.5 }
            )
            .is_err()
        );
    }

    #[test]
    fn double_contract_weights_shear() {
        let a = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        assert!((double_contract(&a, &a) - 3.0).abs() < 1e-15);
        assert_eq!(TENSOR_PAIR[3], (0, 1));
    }
}
