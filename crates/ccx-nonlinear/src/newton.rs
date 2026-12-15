//! Dense Newton-Raphson driver with optional line search.
//!
//! # The iteration
//!
//! The nonlinear problem is written as
//!
//! ```text
//! r(u) = 0,          J(u) = dr/du,
//! ```
//!
//! with `r` the residual and `J` its tangent (row-major `n x n`).  Starting
//! from `u_0` each iteration solves
//!
//! ```text
//! J(u_k) du = -r(u_k),      u_{k+1} = u_k + lambda_k du.
//! ```
//!
//! In CalculiX `nonlingeo.c` the opposite sign convention is used for the
//! right-hand side (`b` is the residual `f_ext - f_int` and the linear system
//! is `K b = ...`); this crate stores `r = f_int - f_ext` and hence also
//! solves with the negated right-hand side.  Both formulations are
//! algebraically identical.
//!
//! # Convergence criteria
//!
//! CalculiX checks two quantities (`src/checkconvergence.c`, `ram`/`cam`/
//! `uam`, documented in `doc/CalculiX.tex` §"Convergence criteria"):
//!
//! * `r_max = ||r||_inf`, the largest residual force;
//! * `c_max = ||u_k - u_{k-1}||_inf`, the largest correction;
//! * `u_max = ||u_k - u_0||_inf`, the largest change since the start of the
//!   increment.
//!
//! Convergence requires
//!
//! ```text
//! r_max <= c_1 * q_ref
//! c_max <= c_2 * u_max   OR   c_max < 1e-8
//! ```
//!
//! where `q_ref` is the reference flux (`qam` in the original).  Here the
//! relative factor is [`NewtonOptions::tol_rel`] (CalculiX's `R_l`, default
//! `1e-8`) for both checks, and [`NewtonOptions::tol_abs`] adds an absolute
//! residual floor so that problems with an exactly zero initial residual and
//! problems with very small force scales can converge.  The displacement
//! alternative `c_max < 1e-8` is reproduced literally.  CalculiX additionally
//! requires `iit > 1`; that driver-level restriction is intentionally not
//! reproduced, so a linear system converges after a single Newton step.
//!
//! The reference force is the infinity norm of the initial residual, which is
//! the analogue of `qam` being seeded from the previous increment's average
//! force (`qam[0] = 1e-2` when no history exists).  Differences from the
//! original are listed in the crate documentation.
//!
//! # Line search
//!
//! `doc/CalculiX.tex` §"Line search" and `nonlingeo.c` scale the correction
//! so that the new residual is orthogonal to it:
//!
//! ```text
//! lambda = (du . r(u_k)) / (du . r(u_k) - du . r(u_k + du)),
//! ```
//!
//! clamped to `[0.25, 1.01]` (`ctrl[28]`/`ctrl[29]` in `ini_cal.c`; the
//! original clamps at `sminls = 0.25` and `smaxls = 1.01`).  The original
//! enables this only for static face-to-face penalty contact; here it is
//! available for every system and is on by default.

use crate::error::NlError;
use crate::linalg::{dot, inf_norm, solve_dense};

/// Lower clamp of the line-search factor (`sminls`, `ctrl[28]`).
const MIN_LINE_SEARCH_FACTOR: f64 = 0.25;
/// Upper clamp of the line-search factor (`smaxls`, `ctrl[29]`).
const MAX_LINE_SEARCH_FACTOR: f64 = 1.01;
/// Absolute correction threshold used by `checkconvergence.c` (`cam < 1e-8`).
const ABSOLUTE_CORRECTION_TOLERANCE: f64 = 1.0e-8;

/// Options of the Newton driver.
///
/// The defaults are `max_iter = 50`, `tol_abs = 1e-10`, `tol_rel = 1e-8`,
/// line search enabled and full (not modified) Newton.  `tol_rel = 1e-8` is
/// CalculiX's default `R_l` (`ral`, `ctrl[25]`), the residual below which an
/// increment is considered linear.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOptions {
    /// Maximum number of Newton iterations.
    pub max_iter: usize,
    /// Absolute residual floor (force units).
    pub tol_abs: f64,
    /// Relative residual and correction tolerance.
    pub tol_rel: f64,
    /// Use the line search of `nonlingeo.c`.
    pub line_search: bool,
    /// Freeze the tangent at `u_0` (modified Newton).
    pub modified: bool,
}

impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            max_iter: 50,
            tol_abs: 1.0e-10,
            tol_rel: 1.0e-8,
            line_search: true,
            modified: false,
        }
    }
}

/// One row of the convergence history.
///
/// The values correspond to the printed CalculiX quantities
/// (`largest residual force`, `largest correction to disp`) of the iteration
/// reported by `printout.f`/`writecvg.f`.
#[derive(Debug, Clone, PartialEq)]
pub struct ConvergenceEntry {
    /// One-based iteration number.
    pub iteration: usize,
    /// `||r(u_k)||_inf`.
    pub residual_norm: f64,
    /// `||u_k - u_{k-1}||_inf`, the applied correction (after scaling).
    pub correction_norm: f64,
    /// Line-search factor `lambda_k` (1 when no scaling was applied).
    pub step_length: f64,
}

/// Outcome of a successful [`solve`] call.
#[derive(Debug, Clone, PartialEq)]
pub struct NewtonResult {
    /// Solution vector at the last iteration.
    pub u: Vec<f64>,
    /// Number of Newton iterations performed (zero when `u_0` already
    /// satisfied the convergence criteria).
    pub iterations: usize,
    /// Final residual infinity norm.
    pub residual: f64,
    /// Whether the convergence criteria were met.
    pub converged: bool,
    /// Iteration history, one entry per performed iteration.
    pub history: Vec<ConvergenceEntry>,
}

/// A nonlinear system `r(u) = 0`.
///
/// Implementors return the residual and the tangent `J = dr/du` in row-major
/// order.  Both methods are fallible: an element routine may detect an
/// invalid state (for example a negative Jacobian) and abort the iteration.
pub trait NonlinearSystem {
    /// Number of unknowns.
    fn len(&self) -> usize;

    /// Residual vector `r(u)`.
    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError>;

    /// Tangent matrix `dr/du`, row-major `n x n`.
    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError>;

    /// `true` when the system has no unknowns.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// Solve `r(u) = 0` with a full Newton iteration.
///
/// The tangent is re-evaluated at every iterate unless
/// [`NewtonOptions::modified`] is set, in which case this is equivalent to
/// [`solve_modified`].
///
/// # Errors
/// [`NlError::InvalidOptions`] for an unusable option set,
/// [`NlError::DimensionMismatch`] for inconsistent vector sizes,
/// [`NlError::NonFinite`] when a residual, tangent or step is not finite,
/// [`NlError::SingularJacobian`] when the tangent factorisation fails, and
/// [`NlError::NotConverged`] when `max_iter` is exhausted.
pub fn solve(
    system: &mut dyn NonlinearSystem,
    u0: &[f64],
    opts: &NewtonOptions,
) -> Result<NewtonResult, NlError> {
    solve_impl(system, u0, opts, opts.modified)
}

/// Solve `r(u) = 0` with the modified Newton method: the tangent is evaluated
/// once at `u_0` and reused for every iteration.
///
/// This converges linearly instead of quadratically, but a single
/// factorisation is enough.  The `modified` flag of `opts` is ignored.
///
/// # Errors
/// Same as [`solve`].
pub fn solve_modified(
    system: &mut dyn NonlinearSystem,
    u0: &[f64],
    opts: &NewtonOptions,
) -> Result<NewtonResult, NlError> {
    solve_impl(system, u0, opts, true)
}

fn solve_impl(
    system: &mut dyn NonlinearSystem,
    u0: &[f64],
    opts: &NewtonOptions,
    modified: bool,
) -> Result<NewtonResult, NlError> {
    if opts.max_iter == 0 {
        return Err(NlError::InvalidOptions {
            detail: "max_iter must be at least one",
        });
    }
    if !opts.tol_abs.is_finite() || opts.tol_abs < 0.0 {
        return Err(NlError::InvalidOptions {
            detail: "tol_abs must be finite and non-negative",
        });
    }
    if !opts.tol_rel.is_finite() || opts.tol_rel < 0.0 {
        return Err(NlError::InvalidOptions {
            detail: "tol_rel must be finite and non-negative",
        });
    }
    if u0.iter().any(|v| !v.is_finite()) {
        return Err(NlError::NonFinite {
            context: "the initial solution",
        });
    }

    let n = system.len();
    if u0.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the initial solution",
            expected: n,
            found: u0.len(),
        });
    }

    let mut u = u0.to_vec();
    let mut residual = checked_residual(system, &u, n)?;
    let reference = inf_norm(&residual);
    let mut history = Vec::new();

    if reference == 0.0 {
        return Ok(NewtonResult {
            u,
            iterations: 0,
            residual: 0.0,
            converged: true,
            history,
        });
    }

    let mut frozen_tangent: Option<Vec<f64>> = None;

    for iteration in 1..=opts.max_iter {
        let tangent = if modified {
            if frozen_tangent.is_none() {
                frozen_tangent = Some(checked_tangent(system, &u, n)?);
            }
            frozen_tangent.clone().unwrap_or_default()
        } else {
            checked_tangent(system, &u, n)?
        };

        let mut rhs = vec![0.0; n];
        for i in 0..n {
            rhs[i] = -residual[i];
        }
        let step = solve_dense(&tangent, &rhs, n, iteration)?;
        if step.iter().any(|v| !v.is_finite()) {
            return Err(NlError::NonFinite {
                context: "the Newton step",
            });
        }

        let mut factor = 1.0;
        let mut trial = vec![0.0; n];
        for i in 0..n {
            trial[i] = u[i] + step[i];
        }
        let mut trial_residual = checked_residual(system, &trial, n)?;

        if opts.line_search {
            factor = line_search_factor(&step, &residual, &trial_residual);
            if factor != 1.0 {
                for i in 0..n {
                    trial[i] = u[i] + factor * step[i];
                }
                trial_residual = checked_residual(system, &trial, n)?;
            }
        }

        let correction = inf_norm(&step) * factor.abs();
        if !correction.is_finite() {
            return Err(NlError::NonFinite {
                context: "the solution correction",
            });
        }

        u = trial;
        residual = trial_residual;
        let residual_norm = inf_norm(&residual);
        history.push(ConvergenceEntry {
            iteration,
            residual_norm,
            correction_norm: correction,
            step_length: factor,
        });

        if converged(residual_norm, correction, &u, u0, reference, opts) {
            return Ok(NewtonResult {
                u,
                iterations: iteration,
                residual: residual_norm,
                converged: true,
                history,
            });
        }
    }

    let residual_norm = inf_norm(&residual);
    Err(NlError::NotConverged {
        iterations: opts.max_iter,
        residual: residual_norm,
    })
}

/// `checkconvergence.c` convergence test, see the module documentation.
fn converged(
    residual_norm: f64,
    correction_norm: f64,
    u: &[f64],
    u0: &[f64],
    reference: f64,
    opts: &NewtonOptions,
) -> bool {
    let force_ok = residual_norm <= opts.tol_abs + opts.tol_rel * reference;
    if !force_ok {
        return false;
    }
    let span = u
        .iter()
        .zip(u0)
        .fold(0.0_f64, |acc, (a, b)| acc.max((a - b).abs()));
    let displacement_ok =
        correction_norm <= opts.tol_rel * span || correction_norm < ABSOLUTE_CORRECTION_TOLERANCE;
    force_ok && displacement_ok
}

fn checked_residual(
    system: &mut dyn NonlinearSystem,
    u: &[f64],
    n: usize,
) -> Result<Vec<f64>, NlError> {
    let residual = system.residual(u)?;
    if residual.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the residual",
            expected: n,
            found: residual.len(),
        });
    }
    if residual.iter().any(|v| !v.is_finite()) {
        return Err(NlError::NonFinite {
            context: "the residual",
        });
    }
    Ok(residual)
}

fn checked_tangent(
    system: &mut dyn NonlinearSystem,
    u: &[f64],
    n: usize,
) -> Result<Vec<f64>, NlError> {
    let tangent = system.tangent(u)?;
    if tangent.len() != n * n {
        return Err(NlError::DimensionMismatch {
            context: "the tangent matrix",
            expected: n * n,
            found: tangent.len(),
        });
    }
    if tangent.iter().any(|v| !v.is_finite()) {
        return Err(NlError::NonFinite {
            context: "the tangent matrix",
        });
    }
    Ok(tangent)
}

/// Line-search factor of `nonlingeo.c` (see the module documentation).
fn line_search_factor(step: &[f64], residual_old: &[f64], residual_new: &[f64]) -> f64 {
    let sum_old = dot(step, residual_old);
    let sum_new = dot(step, residual_new);
    let denominator = sum_old - sum_new;
    if !denominator.is_finite() || denominator.abs() < 1.0e-30 {
        return 1.0;
    }
    let factor = sum_old / denominator;
    if !factor.is_finite() {
        return 1.0;
    }
    factor.clamp(MIN_LINE_SEARCH_FACTOR, MAX_LINE_SEARCH_FACTOR)
}
