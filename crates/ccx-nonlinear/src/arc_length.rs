//! Optional arc-length (Riks) continuation.
//!
//! **Provenance.** The CalculiX sources in this repository
//! (`src/nonlingeo.c`, `src/checkconvergence.c`, `src/ini_cal.c`) contain no
//! arc-length control: load steps are scaled by `theta`/`dtheta` only.  This
//! module therefore does **not** port an original routine.  It provides the
//! standard cylindrical (Riks) arc-length method so that limit points of
//! [`crate::NonlinearSystem`]-style problems can be traced, and it is the one
//! place in the crate where the formulation comes from the literature rather
//! than from `../src`.
//!
//! # Formulation
//!
//! The equilibrium is written with a load parameter `lambda`:
//!
//! ```text
//! r(u, lambda) = 0,      K = dr/du,      q = dr/dlambda.
//! ```
//!
//! Starting from a converged point `(u_0, lambda_0)` the increment is
//! constrained to lie on a cylinder:
//!
//! ```text
//! g(du, dlambda) = ||du||^2 + psi^2 dlambda^2 - ds^2 = 0,
//! du = u - u_0,   dlambda = lambda - lambda_0.
//! ```
//!
//! Each corrector solves the augmented Newton system
//!
//! ```text
//! [ K            q          ] [du     ]   [ -r                                     ]
//! [ 2 du^T   2 psi^2 dlambda] [dlambda] = [ -(||du||^2 + psi^2 dlambda^2 - ds^2) ].
//! ```
//!
//! The predictor solves `K v = -q`, scales `v` so that the constraint is
//! satisfied and sets `u = u_0 + v`, `lambda = lambda_0 + 1`.  The load factor
//! keeps growing until [`ArcLengthOptions::target`] is reached.

use crate::error::NlError;
use crate::linalg::{dot, euclidean_norm, inf_norm, solve_dense};

/// A parametric system `r(u, lambda) = 0` for arc-length continuation.
pub trait ParametricSystem {
    /// Number of displacement unknowns.
    fn len(&self) -> usize;

    /// Residual `r(u, lambda)`.
    fn residual(&mut self, u: &[f64], lambda: f64) -> Result<Vec<f64>, NlError>;

    /// Tangent `K = dr/du` (row-major `n x n`) and load derivative
    /// `q = dr/dlambda`.
    fn tangent(&mut self, u: &[f64], lambda: f64) -> Result<(Vec<f64>, Vec<f64>), NlError>;

    /// `true` when the system has no unknowns.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// Options of the arc-length continuation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcLengthOptions {
    /// Maximum corrector iterations per step.
    pub max_iter: usize,
    /// Absolute residual floor.
    pub tol_abs: f64,
    /// Relative residual tolerance.
    pub tol_rel: f64,
    /// Arc length of one increment `ds`.
    pub ds: f64,
    /// Maximum number of continuation steps.
    pub max_steps: usize,
    /// Weight `psi` of the load-factor part of the constraint.
    pub psi: f64,
    /// Load factor at which the continuation stops.
    pub target: f64,
}

impl Default for ArcLengthOptions {
    fn default() -> Self {
        Self {
            max_iter: 50,
            tol_abs: 1.0e-10,
            tol_rel: 1.0e-8,
            ds: 0.1,
            max_steps: 100,
            psi: 1.0,
            target: 1.0,
        }
    }
}

/// One converged arc-length step.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcLengthStep {
    /// Load parameter at the end of the step.
    pub lambda: f64,
    /// Residual infinity norm at the end of the step.
    pub residual: f64,
    /// Corrector iterations used by the step (zero for a linear predictor).
    pub iterations: usize,
}

/// Result of [`solve_arc_length`].
#[derive(Debug, Clone, PartialEq)]
pub struct ArcLengthResult {
    /// Displacement vector at the final step.
    pub u: Vec<f64>,
    /// Final load parameter.
    pub lambda: f64,
    /// Number of continuation steps.
    pub steps: usize,
    /// Total number of corrector iterations.
    pub iterations: usize,
    /// Final residual infinity norm.
    pub residual: f64,
    /// Per-step history.
    pub history: Vec<ArcLengthStep>,
}

/// Trace the equilibrium path from `u0` at `lambda = 0` to
/// [`ArcLengthOptions::target`].
///
/// # Errors
/// [`NlError::InvalidOptions`] for an unusable option set,
/// [`NlError::DimensionMismatch`] for inconsistent vector lengths,
/// [`NlError::NonFinite`] for a non-finite predictor or tangent,
/// [`NlError::SingularJacobian`] when the augmented system is singular, and
/// [`NlError::NotConverged`] when a corrector or the step budget is exhausted.
pub fn solve_arc_length(
    system: &mut dyn ParametricSystem,
    u0: &[f64],
    opts: &ArcLengthOptions,
) -> Result<ArcLengthResult, NlError> {
    if opts.max_iter == 0 || opts.max_steps == 0 {
        return Err(NlError::InvalidOptions {
            detail: "max_iter and max_steps must be at least one",
        });
    }
    if !opts.tol_abs.is_finite()
        || opts.tol_abs < 0.0
        || !opts.tol_rel.is_finite()
        || opts.tol_rel < 0.0
    {
        return Err(NlError::InvalidOptions {
            detail: "tolerances must be finite and non-negative",
        });
    }
    if !opts.ds.is_finite() || opts.ds <= 0.0 {
        return Err(NlError::InvalidOptions {
            detail: "ds must be finite and strictly positive",
        });
    }
    if !opts.psi.is_finite() || opts.psi < 0.0 {
        return Err(NlError::InvalidOptions {
            detail: "psi must be finite and non-negative",
        });
    }
    if !opts.target.is_finite() {
        return Err(NlError::InvalidOptions {
            detail: "target must be finite",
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

    let constraint_tolerance = 1.0e-12 * (opts.ds * opts.ds).max(1.0);
    let mut u = u0.to_vec();
    let mut lambda = 0.0_f64;
    let mut iterations = 0_usize;
    let mut history: Vec<ArcLengthStep> = Vec::new();
    let mut last_residual = 0.0_f64;

    for _step in 0..opts.max_steps {
        let (stiffness, load_derivative) = tangent(system, &u, lambda, n)?;
        let mut rhs = vec![0.0; n];
        for i in 0..n {
            rhs[i] = -load_derivative[i];
        }
        let direction = solve_dense(&stiffness, &rhs, n, iterations + 1)?;
        if direction.iter().any(|v| !v.is_finite()) {
            return Err(NlError::NonFinite {
                context: "the arc-length predictor",
            });
        }
        let direction_norm = euclidean_norm(&direction);
        let denominator = (direction_norm * direction_norm + opts.psi * opts.psi).sqrt();
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(NlError::NonFinite {
                context: "the arc-length predictor",
            });
        }
        let scale = opts.ds / denominator;

        let mut du = vec![0.0; n];
        for i in 0..n {
            du[i] = scale * direction[i];
            u[i] += du[i];
        }
        let mut dlambda = scale;
        lambda += dlambda;

        let mut reference = None;
        let mut step_iterations = 0_usize;

        loop {
            let residual = system.residual(&u, lambda)?;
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
            let residual_norm = inf_norm(&residual);
            last_residual = residual_norm;
            let reference = *reference.get_or_insert(residual_norm);
            let constraint =
                dot(&du, &du) + opts.psi * opts.psi * dlambda * dlambda - opts.ds * opts.ds;
            if residual_norm <= opts.tol_abs + opts.tol_rel * reference
                && constraint.abs() <= constraint_tolerance
            {
                break;
            }
            if step_iterations >= opts.max_iter {
                return Err(NlError::NotConverged {
                    iterations: iterations + step_iterations,
                    residual: residual_norm,
                });
            }

            let (stiffness, load_derivative) = tangent(system, &u, lambda, n)?;
            let m = n + 1;
            let mut augmented = vec![0.0; m * m];
            for i in 0..n {
                for j in 0..n {
                    augmented[i * m + j] = stiffness[i * n + j];
                }
                augmented[i * m + n] = load_derivative[i];
            }
            for j in 0..n {
                augmented[n * m + j] = 2.0 * du[j];
            }
            augmented[n * m + n] = 2.0 * opts.psi * opts.psi * dlambda;

            let mut augmented_rhs = vec![0.0; m];
            for i in 0..n {
                augmented_rhs[i] = -residual[i];
            }
            augmented_rhs[n] = -constraint;

            let correction = solve_dense(
                &augmented,
                &augmented_rhs,
                m,
                iterations + step_iterations + 1,
            )?;
            if correction.iter().any(|v| !v.is_finite()) {
                return Err(NlError::NonFinite {
                    context: "the arc-length corrector",
                });
            }
            for i in 0..n {
                du[i] += correction[i];
                u[i] += correction[i];
            }
            dlambda += correction[n];
            lambda += correction[n];
            step_iterations += 1;
        }

        iterations += step_iterations;
        history.push(ArcLengthStep {
            lambda,
            residual: last_residual,
            iterations: step_iterations,
        });
        if lambda >= opts.target {
            return Ok(ArcLengthResult {
                u,
                lambda,
                steps: history.len(),
                iterations,
                residual: last_residual,
                history,
            });
        }
    }

    Err(NlError::NotConverged {
        iterations,
        residual: last_residual,
    })
}

fn tangent(
    system: &mut dyn ParametricSystem,
    u: &[f64],
    lambda: f64,
    n: usize,
) -> Result<(Vec<f64>, Vec<f64>), NlError> {
    let (stiffness, load_derivative) = system.tangent(u, lambda)?;
    if stiffness.len() != n * n {
        return Err(NlError::DimensionMismatch {
            context: "the tangent matrix",
            expected: n * n,
            found: stiffness.len(),
        });
    }
    if load_derivative.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the load derivative",
            expected: n,
            found: load_derivative.len(),
        });
    }
    if stiffness.iter().any(|v| !v.is_finite()) || load_derivative.iter().any(|v| !v.is_finite()) {
        return Err(NlError::NonFinite {
            context: "the tangent",
        });
    }
    Ok((stiffness, load_derivative))
}
