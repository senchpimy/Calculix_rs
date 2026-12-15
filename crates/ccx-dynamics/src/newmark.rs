//! Newmark-β direct time integration and Rayleigh damping.
//!
//! The update follows the α-method of Hilber, Hughes and Taylor with
//! `α = 0`, i.e. the classical Newmark method (`doc/CalculiX.tex`, "Direct
//! integration dynamic analysis"), as implemented in the original sources:
//!
//! * predictor (`src/prediction.c`):
//!   `u* = u + Δt v + ½(1-2β)Δt² a`,
//!   `v* = v + (1-γ)Δt a`;
//! * effective stiffness (`src/nonlingeo.c`, written there for the
//!   displacement increment, here for the total displacement):
//!   `K_eff = K + γ/(βΔt) C + 1/(βΔt²) M`;
//! * the acceleration follows from
//!   `a_{n+1} = (u_{n+1} - u*)/(βΔt²)` and the velocity from
//!   `v_{n+1} = v* + γΔt a_{n+1}`.
//!
//! With `β = 1/4`, `γ = 1/2` (the defaults) this is the unconditionally
//! stable average-acceleration method.  In CalculiX the defaults are derived
//! from the HHT parameter `alpha(1)`: `β = (1-α)²/4`, `γ = ½-α`
//! (`src/nonlingeo.c`); `α = 0` gives exactly `1/4` and `1/2`.
//!
//! # Load convention
//!
//! `f` is an `n x steps` row-major array: column `s` is the load applied to
//! reach time `(s+1)Δt`.  The initial acceleration is evaluated with the first
//! column, i.e. the load at the start of the first increment is assumed to
//! equal the load of that increment.  The returned vector has one entry per
//! step, `result[s]` being the displacement at `t = (s+1)Δt`.

use crate::DynError;
use crate::dense::{
    cholesky, lu_factor, lu_solve, mat_vec, solve_lower, solve_upper_transpose, validate_square,
    validate_vector,
};

/// Tuning knobs for [`newmark`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewmarkOptions {
    /// Time increment `Δt` (must be finite and positive).
    pub dt: f64,
    /// Number of time increments.
    pub steps: usize,
    /// Newmark parameter `β` (default `1/4`, average acceleration).
    pub beta: f64,
    /// Newmark parameter `γ` (default `1/2`).
    pub gamma: f64,
}

impl Default for NewmarkOptions {
    fn default() -> Self {
        Self {
            dt: 1.0,
            steps: 0,
            beta: 0.25,
            gamma: 0.5,
        }
    }
}

/// Integrate `M a + C v + K u = f` with the Newmark-β method.
///
/// All matrices are dense, symmetric and row-major.  `k` may be singular (a
/// free body: then `M` carries the motion), but `m` must be positive
/// definite.  `c` is optional; use [`rayleigh_damping`] for classical
/// proportional damping.  `f` is `n x steps` row-major (see the module-level
/// load convention).  `u0`/`v0` are the initial displacement and velocity.
///
/// Returns `steps` displacement vectors, `result[s]` at `t = (s+1)Δt`.
///
/// # Errors
///
/// * non-positive/non-finite `dt`
///   ([`DynError::InvalidTimeStep`]), invalid `β`/`γ`
///   ([`DynError::InvalidNewmarkParameter`]);
/// * mismatched lengths or non-finite matrices/vectors
///   ([`DynError::Dimension`], [`DynError::Length`],
///   [`DynError::NonFinite`], [`DynError::NonFiniteVector`]);
/// * asymmetric damping or non-positive-definite mass
///   ([`DynError::NotSymmetric`], [`DynError::NotPositiveDefinite`]);
/// * a singular effective system ([`DynError::SingularEffectiveSystem`]).
///
/// The method is linear, so there is no Newton iteration and therefore no
/// convergence failure; the only possible linear-algebra failure is the
/// singular effective system.
pub fn newmark(
    k: &[f64],
    m: &[f64],
    c: Option<&[f64]>,
    f: &[f64],
    u0: &[f64],
    v0: &[f64],
    opts: &NewmarkOptions,
) -> Result<Vec<Vec<f64>>, DynError> {
    if !opts.dt.is_finite() || opts.dt <= 0.0 {
        return Err(DynError::InvalidTimeStep { dt: opts.dt });
    }
    if !opts.beta.is_finite() || opts.beta <= 0.0 {
        return Err(DynError::InvalidNewmarkParameter {
            name: "beta",
            value: opts.beta,
        });
    }
    if !opts.gamma.is_finite() || !(0.0..=1.0).contains(&opts.gamma) {
        return Err(DynError::InvalidNewmarkParameter {
            name: "gamma",
            value: opts.gamma,
        });
    }

    let n = u0.len();
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    let steps = opts.steps;
    validate_vector("u0", u0, n)?;
    validate_vector("v0", v0, n)?;
    let load_len = n.saturating_mul(steps);
    if f.len() != load_len {
        return Err(DynError::Length {
            name: "f",
            expected: load_len,
            got: f.len(),
        });
    }
    if let Some(index) = f.iter().position(|value| !value.is_finite()) {
        return Err(DynError::NonFiniteVector { name: "f", index });
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;
    if let Some(damping) = c {
        validate_square("C", damping, n)?;
    }
    if steps == 0 {
        return Ok(Vec::new());
    }

    let dt = opts.dt;
    let beta = opts.beta;
    let gamma = opts.gamma;
    let c_mass = 1.0 / (beta * dt * dt);
    let c_damp = gamma / (beta * dt);

    // Initial acceleration from equilibrium at t = 0: M a0 = f0 - C v0 - K u0.
    let l_mass = cholesky(m, n, "M")?;
    let mut rhs0: Vec<f64> = f[..n].to_vec();
    let kv0 = mat_vec(k, n, u0);
    for (value, force) in rhs0.iter_mut().zip(kv0) {
        *value -= force;
    }
    if let Some(damping) = c {
        let cv0 = mat_vec(damping, n, v0);
        for (value, force) in rhs0.iter_mut().zip(cv0) {
            *value -= force;
        }
    }
    solve_lower(&l_mass, n, &mut rhs0);
    solve_upper_transpose(&l_mass, n, &mut rhs0);
    let mut acceleration = rhs0;

    // Effective matrix, constant for a linear system and a fixed time step.
    let mut effective = k.to_vec();
    for i in 0..n * n {
        effective[i] += c_mass * m[i];
    }
    if let Some(damping) = c {
        for i in 0..n * n {
            effective[i] += c_damp * damping[i];
        }
    }
    let (lu, piv) = lu_factor(&effective, n)
        .map_err(|dof| DynError::SingularEffectiveSystem { step: 1, dof })?;

    let mut u = u0.to_vec();
    let mut v = v0.to_vec();
    let mut result = Vec::with_capacity(steps);
    for step in 0..steps {
        let predicted_u: Vec<f64> = (0..n)
            .map(|i| u[i] + dt * v[i] + 0.5 * (1.0 - 2.0 * beta) * dt * dt * acceleration[i])
            .collect();
        let predicted_v: Vec<f64> = (0..n)
            .map(|i| v[i] + (1.0 - gamma) * dt * acceleration[i])
            .collect();

        // rhs = f + M u*/(βΔt²) + C (γ/(βΔt) u* - v*).
        let mut rhs: Vec<f64> = f[step * n..(step + 1) * n].to_vec();
        let m_pred = mat_vec(m, n, &predicted_u);
        for i in 0..n {
            rhs[i] += c_mass * m_pred[i];
        }
        if let Some(damping) = c {
            let correction: Vec<f64> = (0..n)
                .map(|i| c_damp * predicted_u[i] - predicted_v[i])
                .collect();
            let c_correction = mat_vec(damping, n, &correction);
            for i in 0..n {
                rhs[i] += c_correction[i];
            }
        }

        lu_solve(&lu, &piv, n, &mut rhs);
        let new_u = rhs;
        if let Some(index) = new_u.iter().position(|value| !value.is_finite()) {
            return Err(DynError::NonFiniteVector { name: "u", index });
        }
        let new_a: Vec<f64> = (0..n)
            .map(|i| (new_u[i] - predicted_u[i]) * c_mass)
            .collect();
        let new_v: Vec<f64> = (0..n)
            .map(|i| predicted_v[i] + gamma * dt * new_a[i])
            .collect();
        if let Some(index) = new_v.iter().position(|value| !value.is_finite()) {
            return Err(DynError::NonFiniteVector { name: "v", index });
        }
        result.push(new_u.clone());
        u = new_u;
        v = new_v;
        acceleration = new_a;
    }
    Ok(result)
}

/// Proportional (Rayleigh) damping matrix `C = α M + β K`.
///
/// This is exactly the combination assembled by CalculiX in `src/dyna.c`
/// (`adc = alpham*adb + betam*ad`, with `adb` the mass matrix and `ad` the
/// stiffness matrix).  For a mass-normalised mode with frequency `ω` it gives
/// the modal damping ratio
///
/// `ζ = φᵀ C φ / (2ω) = α/(2ω) + βω/2`,
///
/// matching `zeta[i]=(alpham+betam*d[i]*d[i])/(2.*d[i])` in `src/dyna.c`.
///
/// The function is infallible by contract.  If `n` is zero, the matrices are
/// too short, or `α`/`β` are not finite, an empty vector is returned; callers
/// that need a diagnostic should validate their data beforehand.
pub fn rayleigh_damping(k: &[f64], m: &[f64], n: usize, alpha: f64, beta: f64) -> Vec<f64> {
    let Some(size) = n.checked_mul(n) else {
        return Vec::new();
    };
    if n == 0 || !alpha.is_finite() || !beta.is_finite() || k.len() < size || m.len() < size {
        return Vec::new();
    }
    (0..size).map(|i| alpha * m[i] + beta * k[i]).collect()
}
