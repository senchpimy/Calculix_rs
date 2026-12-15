//! Explicit central-difference time integration.
//!
//! CalculiX's `*DYNAMIC,EXPLICIT` procedure uses a lumped mass matrix and a
//! forward (explicit) α-method derived from the central-difference scheme; the
//! stable increment is chosen from the Courant condition
//! `Δt_cr ≈ Ω_cr/ω_max` (`doc/CalculiX.tex`, "Direct integration dynamic
//! analysis", and `src/nonlingeo.c`, `calcstabletimeincvol`).  With the
//! classical central difference of this module, `Ω_cr = 2`, so the stability
//! limit is
//!
//! ```text
//! Δt < 2 / ω_max.
//! ```
//!
//! The scheme integrates `M ü + C u̇ + K u = f` with the second-order
//! central differences
//!
//! ```text
//! ü_n = (u_{n+1} − 2u_n + u_{n−1}) / Δt²,
//! u̇_n = (u_{n+1} − u_{n−1}) / (2Δt),
//! ```
//!
//! giving
//!
//! ```text
//! (M/Δt² + C/(2Δt)) u_{n+1}
//!   = f_n − (K − 2M/Δt²) u_n − (M/Δt² − C/(2Δt)) u_{n−1}.
//! ```
//!
//! The first step starts from
//! `u_{−1} = u_0 − Δt v_0 + ½ Δt² a_0` with `a_0 = M⁻¹(f_0 − C v_0 − K u_0)`,
//! which makes the scheme second-order accurate.  With zero damping the
//! discrete energy oscillates about its initial value instead of drifting.

use crate::DynError;
use crate::dense::{
    cholesky, lu_factor, lu_solve, mat_vec, solve_mass, validate_square, validate_vector,
};
use crate::newmark::NewmarkOptions;

/// Integrate `M ü + C u̇ + K u = f` with the explicit central-difference
/// method.
///
/// `c` is optional (use [`crate::rayleigh_damping`] for proportional damping).
/// `f` is `n x steps` row-major with the same convention as
/// [`crate::newmark`]: column `s` is the load at `t = (s+1) Δt`.  `u0`/`v0`
/// are the initial displacement and velocity.
///
/// Only [`NewmarkOptions::dt`] and [`NewmarkOptions::steps`] are used;
/// `beta`/`gamma` are ignored because the central-difference scheme is fixed
/// (`β = 0`, `γ = 1/2`).
///
/// The method is conditionally stable: for the highest natural frequency
/// `ω_max` of the system, `Δt < 2/ω_max` is required.  The routine does not
/// enforce this (CalculiX selects the increment from the Courant condition
/// instead), but an unstable choice shows up as exponentially growing output.
/// Returns `steps` displacement vectors, `result[s]` at `t = (s+1) Δt`.
///
/// # Errors
///
/// * non-positive/non-finite `Δt` ([`DynError::InvalidTimeStep`]);
/// * mismatched/non-finite matrices or vectors ([`DynError::Dimension`],
///   [`DynError::Length`], [`DynError::NonFinite`],
///   [`DynError::NonFiniteVector`]);
/// * asymmetric `K`/`M`/`C` ([`DynError::NotSymmetric`]);
/// * non-positive-definite `M` ([`DynError::NotPositiveDefinite`]);
/// * a singular `M/Δt² + C/(2Δt)` ([`DynError::SingularMatrix`]).
pub fn central_difference(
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
    let inv_dt2 = 1.0 / (dt * dt);
    let inv_2dt = 0.5 / dt;

    // Initial acceleration a0 = M⁻¹ (f0 − C v0 − K u0).
    let l_mass = cholesky(m, n, "M")?;
    let mut a0: Vec<f64> = f[..n].to_vec();
    for (value, force) in a0.iter_mut().zip(mat_vec(k, n, u0)) {
        *value -= force;
    }
    if let Some(damping) = c {
        for (value, force) in a0.iter_mut().zip(mat_vec(damping, n, v0)) {
            *value -= force;
        }
    }
    solve_mass(&l_mass, n, &mut a0);

    // u_{-1} = u0 − Δt v0 + ½ Δt² a0.
    let mut u_prev: Vec<f64> = (0..n)
        .map(|i| u0[i] - dt * v0[i] + 0.5 * dt * dt * a0[i])
        .collect();
    let mut u = u0.to_vec();

    // Effective matrix M/Δt² + C/(2Δt), constant in time.
    let mut effective = m.to_vec();
    for value in &mut effective {
        *value *= inv_dt2;
    }
    if let Some(damping) = c {
        for (value, d) in effective.iter_mut().zip(damping) {
            *value += inv_2dt * d;
        }
    }
    let (lu, piv) = lu_factor(&effective, n).map_err(|dof| DynError::SingularMatrix {
        matrix: "M/Δt² + C/(2Δt)",
        dof,
    })?;

    let mut result = Vec::with_capacity(steps);
    for step in 0..steps {
        let load = &f[step * n..(step + 1) * n];
        let mut rhs = load.to_vec();
        // −(K − 2M/Δt²) u_n − (M/Δt² − C/(2Δt)) u_{n−1}
        for (i, value) in rhs.iter_mut().enumerate() {
            let mut term = 0.0;
            for j in 0..n {
                let stiffness = k[i * n + j];
                let mass = m[i * n + j];
                let damping = c.map_or(0.0, |matrix| matrix[i * n + j]);
                let a_n = stiffness - 2.0 * inv_dt2 * mass;
                let b_prev = inv_dt2 * mass - inv_2dt * damping;
                term -= a_n * u[j] + b_prev * u_prev[j];
            }
            *value += term;
        }
        lu_solve(&lu, &piv, n, &mut rhs);
        if let Some(index) = rhs.iter().position(|value| !value.is_finite()) {
            return Err(DynError::NonFiniteVector { name: "u", index });
        }
        result.push(rhs.clone());
        u_prev = std::mem::replace(&mut u, rhs);
    }
    Ok(result)
}
