//! Norton-Bailey and Garofalo (hyperbolic-sine) creep.
//!
//! # Norton law (CalculiX `*CREEP, LAW=NORTON`)
//!
//! `src/creeps.f` reads the three constants `A, n, m` of the Norton law, and
//! `src/incplas_lin.f` (lines 98-107 and 337-348) evaluates the equivalent
//! creep strain increment as
//!
//! ```text
//! xxa = A * (ttime + time)^m          (clamped to >= 1e-20)
//! decra(1) = xxa * dtime * qtild^n
//! ```
//!
//! where `ttime + time` is the **total time at the end of the increment** and
//! `qtild` the von Mises stress.  That is the time-hardening Norton-Bailey
//! rate law
//!
//! ```text
//! dot(epsilon)_cr = A * t^m * sigma_eq^n .
//! ```
//!
//! With `m = 0` the law is the classical Norton law
//! `dot(epsilon)_cr = A sigma^n`.  Under constant stress the integrated
//! uniaxial creep strain is
//!
//! ```text
//! epsilon_cr(t) = A sigma^n t^(m+1) / (m+1) .
//! ```
//!
//! The SPEC of this wave writes this closed form as
//! `epsilon(t) = A sigma^n t^m`; that is the same family with the exponent
//! shifted by one (`m_spec = m_fortran + 1`, `A_spec = A/(m_fortran+1)`).
//! This crate keeps the Fortran meaning of `m` (the exponent of the *rate*).
//!
//! The multiaxial generalisation is the associative von Mises flow rule
//! `dot(epsilon)_cr = (3/2) dot(epsilon)_eq s / sigma_eq` with incompressible
//! creep.  The implicit return solves
//!
//! ```text
//! q + 3 mu Delta epsilon_eq(q) = q_trial ,
//! Delta epsilon_eq(q) = A t^m q^n Delta t .
//! ```
//!
//! # Garofalo law
//!
//! The Garofalo (hyperbolic-sine) law is
//! `dot(epsilon)_cr = A [sinh(B sigma)]`, used here with the same von Mises
//! radial return.  (`GarofaloCreep` has two constants, so the common exponent
//! `n` of `A [sinh(B sigma)]^n` is fixed to one; an exponent `n != 1` can be
//! recovered by rescaling only for the small-stress limit.)
//!
//! # State
//!
//! [`NortonCreep`] stores:
//! * `creep_strain` — creep strain tensor (engineering shear),
//! * `internal[0]` — accumulated equivalent creep strain,
//! * `internal[1]` — total time at the end of the last increment.
//!
//! [`GarofaloCreep`] uses only `creep_strain` and `internal[0]`; it does not
//! store time.
//!
//! # Tangent
//!
//! The consistent tangent is analytic.  With `beta = q/q_trial`,
//! `n = s_trial/q_trial`, `h = d(Delta epsilon_eq)/dq` and
//! `gamma = 1/(1 + 3 mu h)`,
//!
//! ```text
//! C = K m m^T + 2 mu beta P_eng + 9 mu^2 (Delta epsilon_eq/q_trial - h gamma) n n^T
//! ```
//!
//! where `P_eng = I - m m^T/3` on the normal components and `1/2` on the
//! shear diagonals (the projector that maps engineering strains to deviatoric
//! engineering strains).  It is verified against central differences in
//! `tests/creep.rs`.

use crate::voigt::{IDENTITY6, bulk, d6_iso, deviatoric, lame, mat_vec, tensor_norm};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, internal_get, internal_set,
    validate_isotropic,
};

/// Result of a converged creep increment.
struct CreepStep {
    stress: Stress6,
    tangent: [[f64; 6]; 6],
    creep_increment: Strain6,
    eq_increment: f64,
}

/// Solve `q + 3 mu g(q) = q_trial` with a safeguarded Newton iteration and a
/// monotone bisection fallback.  `g(q)` returns `(Delta epsilon_eq, d/dq)`.
fn solve_equivalent_stress<G>(q_trial: f64, mu: f64, g: G) -> Option<(f64, f64)>
where
    G: Fn(f64) -> (f64, f64),
{
    let tolerance = 1.0e-13 * (1.0 + q_trial);
    let mut q = q_trial;
    for _ in 0..60 {
        let (delta, derivative) = g(q);
        if !delta.is_finite() || !derivative.is_finite() {
            break;
        }
        let residual = q + 3.0 * mu * delta - q_trial;
        if residual.abs() <= tolerance {
            return Some((q, derivative));
        }
        let slope = 1.0 + 3.0 * mu * derivative;
        if slope <= 0.0 || !slope.is_finite() {
            break;
        }
        let next = q - residual / slope;
        if next <= 0.0 || next >= q_trial {
            break;
        }
        q = next;
    }

    // g(0) = 0 and g is non-decreasing, so the root is bracketed by
    // [0, q_trial].
    let mut lo = 0.0;
    let mut hi = q_trial;
    for _ in 0..300 {
        let mid = 0.5 * (lo + hi);
        let (delta, _) = g(mid);
        if !delta.is_finite() {
            return None;
        }
        let residual = mid + 3.0 * mu * delta - q_trial;
        if residual > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if (hi - lo) <= 1.0e-16 * (1.0 + q_trial) {
            break;
        }
    }
    let q = 0.5 * (lo + hi);
    let (_, derivative) = g(q);
    if q.is_finite() && derivative.is_finite() {
        Some((q, derivative))
    } else {
        None
    }
}

/// Implicit creep return with an incompressible von Mises flow rule.
fn creep_increment<G>(
    young: f64,
    poisson: f64,
    strain: &Strain6,
    state: &MaterialState,
    g: G,
) -> Result<Option<CreepStep>, ()>
where
    G: Fn(f64) -> (f64, f64),
{
    let (_, mu) = lame(young, poisson);
    let d = d6_iso(young, poisson);
    let k_bulk = bulk(young, poisson);

    let mut elastic_strain = [0.0; 6];
    for (i, value) in elastic_strain.iter_mut().enumerate() {
        *value = strain[i] - state.creep_strain[i];
    }
    let sigma_trial = mat_vec(&d, &elastic_strain);
    let s_trial = deviatoric(&sigma_trial);
    let q_trial = 1.5f64.sqrt() * tensor_norm(&s_trial);
    if !q_trial.is_finite() {
        return Err(());
    }
    if q_trial <= 1.0e-20 {
        return Ok(None);
    }

    // A zero-creep rate at this state means the step is elastic.
    let (delta_trial, _) = g(q_trial);
    if !delta_trial.is_finite() {
        return Err(());
    }
    if delta_trial <= 0.0 {
        return Ok(None);
    }

    let Some((q, h)) = solve_equivalent_stress(q_trial, mu, g) else {
        return Err(());
    };
    let delta_eq = (q_trial - q) / (3.0 * mu);
    if !delta_eq.is_finite() || delta_eq < 0.0 {
        return Err(());
    }
    if delta_eq <= 1.0e-20 {
        return Ok(None);
    }

    // Direction n = s_trial / q_trial (tensor norm one).
    let mut n = [0.0; 6];
    for (ni, si) in n.iter_mut().zip(s_trial.iter()) {
        *ni = si / q_trial;
    }

    // sigma = p m + (q/q_trial) s_trial.
    let p = (sigma_trial[0] + sigma_trial[1] + sigma_trial[2]) / 3.0;
    let beta = q / q_trial;
    let mut stress = [0.0; 6];
    for (i, value) in stress.iter_mut().enumerate() {
        *value = beta * s_trial[i] + p * IDENTITY6[i];
    }

    // Creep strain increment (engineering shear: factor 2 on the shear part
    // of (3/2) Delta_eq n).
    let mut creep_increment = [0.0; 6];
    for (i, value) in creep_increment.iter_mut().enumerate() {
        *value = if i < 3 {
            1.5 * delta_eq * n[i]
        } else {
            3.0 * delta_eq * n[i]
        };
    }

    // Analytic consistent tangent.
    let gamma = 1.0 / (1.0 + 3.0 * mu * h);
    let c_n = 9.0 * mu * mu * (delta_eq / q_trial - h * gamma);
    let mut tangent = [[0.0; 6]; 6];
    for (i, row) in tangent.iter_mut().enumerate() {
        let mi = if i < 3 { 1.0 } else { 0.0 };
        for (j, value) in row.iter_mut().enumerate() {
            let mj = if j < 3 { 1.0 } else { 0.0 };
            // Deviatoric projector in engineering-strain space: shear
            // diagonals are 1/2 because gamma = 2 e.
            let p_ij = if i < 3 && j < 3 {
                (if i == j { 1.0 } else { 0.0 }) - 1.0 / 3.0
            } else if i == j {
                0.5
            } else {
                0.0
            };
            *value = k_bulk * mi * mj + 2.0 * mu * beta * p_ij + c_n * n[i] * n[j];
        }
    }

    Ok(Some(CreepStep {
        stress,
        tangent,
        creep_increment,
        eq_increment: delta_eq,
    }))
}

/// Apply a converged creep step to the state.
fn commit_creep(state: &mut MaterialState, step: &CreepStep, time: Option<f64>) {
    for (target, increment) in state
        .creep_strain
        .iter_mut()
        .zip(step.creep_increment.iter())
    {
        *target += increment;
    }
    let eq = internal_get(state, 0) + step.eq_increment;
    internal_set(state, 0, eq);
    if let Some(t) = time {
        internal_set(state, 1, t);
    }
}

/// Norton-Bailey creep (`*CREEP, LAW=NORTON`).
///
/// `a`, `n` and `m` are the three CalculiX constants
/// `dot(epsilon)_cr = A t^m sigma^n`; `young`/`poisson` are the elastic
/// constants of the accompanying `*ELASTIC` card.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NortonCreep {
    /// Norton coefficient `A > 0` (stress in the units of the deck).
    pub a: f64,
    /// Stress exponent `n > 0`.
    pub n: f64,
    /// Time exponent `m` (may be zero or negative).
    pub m: f64,
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
}

impl NortonCreep {
    /// Validate and create a Norton creep material.
    ///
    /// # Errors
    /// Returns [`AdvancedError::InvalidParameter`] when `A <= 0`, `n <= 0`,
    /// `m` is not finite, or `E`/`nu` are outside their ranges
    /// (`src/creeps.f` rejects non-positive `A` and `n`).
    pub fn new(a: f64, n: f64, m: f64, young: f64, poisson: f64) -> Result<Self, AdvancedError> {
        if !a.is_finite() || a <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "a",
                value: a,
                reason: "the Norton coefficient A must be finite and positive",
            });
        }
        if !n.is_finite() || n <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "n",
                value: n,
                reason: "the Norton exponent n must be finite and positive",
            });
        }
        if !m.is_finite() {
            return Err(AdvancedError::InvalidParameter {
                name: "m",
                value: m,
                reason: "the time exponent m must be finite",
            });
        }
        validate_isotropic(young, poisson)?;
        Ok(Self {
            a,
            n,
            m,
            young,
            poisson,
        })
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Norton coefficient at total time `t`: `max(A t^m, 1e-20)`.
    ///
    /// The `1e-20` floor and the total-time convention reproduce
    /// `src/incplas_lin.f` lines 103-104.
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

    /// Equivalent creep strain rate at `(sigma_eq, t)`.
    #[must_use]
    pub fn creep_rate(&self, sigma_eq: f64, t: f64) -> f64 {
        self.time_factor(t) * sigma_eq.max(0.0).powf(self.n)
    }

    /// Build a Norton creep material from a parsed CalculiX material
    /// (`ccx_model::Material`).
    ///
    /// The creep constants are the first data row of `*CREEP`
    /// (`A, n, m`, stored in [`ccx_model::CreepLaw::constants`]) and the
    /// elastic constants come from `*ELASTIC` (`TYPE=ISO`).
    ///
    /// # Errors
    /// * [`AdvancedError::MissingData`] when `*CREEP`, its three constants or
    ///   `*ELASTIC` are missing;
    /// * [`AdvancedError::UnsupportedModel`] for `LAW=USER` or a non-isotropic
    ///   `*ELASTIC`;
    /// * the parameter errors of [`NortonCreep::new`].
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        use ccx_model::{CreepKind, ElasticType};
        let creep = material
            .creep
            .as_ref()
            .ok_or(AdvancedError::MissingData { what: "*CREEP" })?;
        if !matches!(creep.law, CreepKind::Norton) {
            return Err(AdvancedError::UnsupportedModel {
                name: format!("*CREEP law {:?}", creep.law),
            });
        }
        if creep.constants.len() < 3 {
            return Err(AdvancedError::MissingData {
                what: "*CREEP constants A, n, m",
            });
        }
        let elastic = material
            .elastic
            .as_ref()
            .ok_or(AdvancedError::MissingData { what: "*ELASTIC" })?;
        if elastic.kind != ElasticType::Isotropic {
            return Err(AdvancedError::UnsupportedModel {
                name: format!("*ELASTIC type {:?}", elastic.kind),
            });
        }
        Self::new(
            creep.constants[0],
            creep.constants[1],
            creep.constants[2],
            elastic.young,
            elastic.poisson,
        )
    }
}

impl AdvancedMaterial for NortonCreep {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let d = d6_iso(self.young, self.poisson);
        if strain.iter().any(|v| !v.is_finite())
            || state.creep_strain.iter().any(|v| !v.is_finite())
        {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let elastic = |state: &MaterialState| {
            let mut e = [0.0; 6];
            for (i, value) in e.iter_mut().enumerate() {
                *value = strain[i] - state.creep_strain[i];
            }
            mat_vec(&d, &e)
        };

        if !dt.is_finite() || dt <= 0.0 {
            return (elastic(state), d, true);
        }

        let t_new = internal_get(state, 1).max(0.0) + dt;
        let factor = self.time_factor(t_new);
        if !factor.is_finite() {
            return (elastic(state), d, false);
        }
        let n = self.n;
        let law = |q: f64| {
            let q_safe = q.max(1.0e-30);
            let delta = factor * q_safe.powf(n) * dt;
            let derivative = n * delta / q_safe;
            (delta, derivative)
        };

        match creep_increment(self.young, self.poisson, strain, state, law) {
            Ok(Some(step)) => {
                commit_creep(state, &step, Some(t_new));
                (step.stress, step.tangent, true)
            }
            Ok(None) => (elastic(state), d, true),
            Err(()) => (elastic(state), d, false),
        }
    }

    fn name(&self) -> &'static str {
        "NortonCreep"
    }
}

/// Garofalo (hyperbolic-sine) creep.
///
/// ```text
/// dot(epsilon)_eq = a * sinh(b * sigma_eq)
/// ```
///
/// integrated with the same implicit von Mises radial return as
/// [`NortonCreep`].  The two constants are the standard Garofalo `A` and `B`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GarofaloCreep {
    /// Garofalo coefficient `a > 0`.
    pub a: f64,
    /// Stress coefficient `b > 0` (inverse stress units).
    pub b: f64,
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
}

/// `sinh(x)` saturated to the largest finite value instead of overflowing.
fn sinh_sat(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::MAX;
    }
    if x > 700.0 {
        f64::MAX
    } else if x < -700.0 {
        -f64::MAX
    } else {
        x.sinh()
    }
}

/// `cosh(x)` saturated to the largest finite value instead of overflowing.
fn cosh_sat(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::MAX;
    }
    if x.abs() > 700.0 { f64::MAX } else { x.cosh() }
}

impl GarofaloCreep {
    /// Validate and create a Garofalo creep material.
    ///
    /// # Errors
    /// Returns [`AdvancedError::InvalidParameter`] when `a <= 0`, `b <= 0` or
    /// `E`/`nu` are outside their ranges.
    pub fn new(a: f64, b: f64, young: f64, poisson: f64) -> Result<Self, AdvancedError> {
        if !a.is_finite() || a <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "a",
                value: a,
                reason: "the Garofalo coefficient a must be finite and positive",
            });
        }
        if !b.is_finite() || b <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "b",
                value: b,
                reason: "the Garofalo coefficient b must be finite and positive",
            });
        }
        validate_isotropic(young, poisson)?;
        Ok(Self {
            a,
            b,
            young,
            poisson,
        })
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Equivalent creep strain rate at a given von Mises stress.
    #[must_use]
    pub fn creep_rate(&self, sigma_eq: f64) -> f64 {
        self.a * sinh_sat(self.b * sigma_eq.max(0.0))
    }
}

impl AdvancedMaterial for GarofaloCreep {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let d = d6_iso(self.young, self.poisson);
        if strain.iter().any(|v| !v.is_finite())
            || state.creep_strain.iter().any(|v| !v.is_finite())
        {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let elastic = |state: &MaterialState| {
            let mut e = [0.0; 6];
            for (i, value) in e.iter_mut().enumerate() {
                *value = strain[i] - state.creep_strain[i];
            }
            mat_vec(&d, &e)
        };
        if !dt.is_finite() || dt <= 0.0 {
            return (elastic(state), d, true);
        }
        let a = self.a;
        let b = self.b;
        let law = |q: f64| {
            let delta = a * sinh_sat(b * q) * dt;
            let derivative = a * b * cosh_sat(b * q) * dt;
            (delta, derivative)
        };
        match creep_increment(self.young, self.poisson, strain, state, law) {
            Ok(Some(step)) => {
                commit_creep(state, &step, None);
                (step.stress, step.tangent, true)
            }
            Ok(None) => (elastic(state), d, true),
            Err(()) => (elastic(state), d, false),
        }
    }

    fn name(&self) -> &'static str {
        "GarofaloCreep"
    }
}
