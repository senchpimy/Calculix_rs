//! Errors returned by the nonlinear solution procedures.

use thiserror::Error;

/// Failure modes of the Newton driver and its adapters.
///
/// The variants mirror the failure classes of the CalculiX iteration loop
/// (`src/checkconvergence.c`): wrong vector sizes, a singular tangent
/// (CalculiX detects this in the linear solver), non-finite values, and
/// exhaustion of the iteration budget (`*ERROR: too many iterations needed`).
#[derive(Debug, Clone, PartialEq, Error)]
pub enum NlError {
    /// A residual, tangent or solution vector has the wrong length.
    #[error("dimension mismatch for {context}: expected {expected}, found {found}")]
    DimensionMismatch {
        /// What was being checked (for example `"the residual"`).
        context: &'static str,
        /// Expected number of entries.
        expected: usize,
        /// Actual number of entries.
        found: usize,
    },

    /// The tangent matrix is singular (or numerically rank deficient) at the
    /// given iteration.  The pivot test is described in [`crate::solve`].
    #[error("singular tangent matrix at iteration {iteration}")]
    SingularJacobian {
        /// One-based Newton iteration in which the factorisation failed.
        iteration: usize,
    },

    /// The iteration limit was reached without satisfying the convergence
    /// criteria (`*ERROR: too many iterations needed` in `nonlingeo.c`).
    #[error("no convergence after {iterations} iterations (residual {residual:e})")]
    NotConverged {
        /// Number of iterations performed.
        iterations: usize,
        /// Final residual norm (infinity norm, force units).
        residual: f64,
    },

    /// The residual, tangent, step or material response contained `NaN` or an
    /// infinity.
    #[error("non-finite value in {context}")]
    NonFinite {
        /// Where the offending value was found.
        context: &'static str,
    },

    /// The option structure is not usable.
    #[error("invalid Newton options: {detail}")]
    InvalidOptions {
        /// Human-readable reason.
        detail: &'static str,
    },
}
