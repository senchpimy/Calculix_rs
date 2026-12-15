//! Errors returned by the constitutive models and the Newton driver.

use thiserror::Error;

/// Error type for `ccx-material`.
///
/// Constitutive laws in this crate expose an infallible [`crate::Constitutive`]
/// interface (as required by the crate contract), so parameter validation is
/// performed by the `new` constructors and returns this error.  The Newton
/// driver reports numerical failures through the same type.
#[derive(Debug, Error, PartialEq)]
pub enum MaterialError {
    /// A scalar material parameter is outside its admissible range.
    #[error("invalid material parameter `{name}` = {value}: {reason}")]
    InvalidParameter {
        /// Parameter name.
        name: &'static str,
        /// Rejected value.
        value: f64,
        /// Human readable requirement.
        reason: String,
    },

    /// An elastic stiffness tensor is malformed or not positive definite.
    #[error("invalid elastic tensor: {reason}")]
    InvalidElastic {
        /// Description of the violated requirement.
        reason: String,
    },

    /// The tabulated hardening curve is malformed.
    #[error("invalid hardening table: {reason}")]
    InvalidHardeningTable {
        /// Description of the violated requirement.
        reason: String,
    },

    /// A dense matrix/vector has an unexpected length.
    #[error("dimension mismatch: expected {expected}, found {found}")]
    DimensionMismatch {
        /// Expected number of rows/elements.
        expected: usize,
        /// Actually supplied number.
        found: usize,
    },

    /// Gaussian elimination found a (numerically) zero pivot.
    #[error("singular Jacobian at Newton iteration {iteration}")]
    SingularJacobian {
        /// One-based iteration in which the singular pivot was found.
        iteration: usize,
    },

    /// The Newton iteration did not satisfy the convergence criterion.
    #[error(
        "Newton-Raphson did not converge after {iterations} iterations \
         (relative residual {residual:e})"
    )]
    NotConverged {
        /// Number of iterations performed.
        iterations: usize,
        /// Final relative residual.
        residual: f64,
    },

    /// A non-finite value was produced by the user supplied evaluation.
    #[error("non-finite value in the residual or Jacobian during {context}")]
    NonFinite {
        /// Where the value was found.
        context: &'static str,
    },
}

impl MaterialError {
    pub(crate) fn invalid(name: &'static str, value: f64, reason: impl Into<String>) -> Self {
        Self::InvalidParameter {
            name,
            value,
            reason: reason.into(),
        }
    }

    pub(crate) fn table(reason: impl Into<String>) -> Self {
        Self::InvalidHardeningTable {
            reason: reason.into(),
        }
    }

    pub(crate) fn elastic(reason: impl Into<String>) -> Self {
        Self::InvalidElastic {
            reason: reason.into(),
        }
    }
}
