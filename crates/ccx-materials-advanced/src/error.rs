//! Errors returned when an advanced material model is created.

use thiserror::Error;

/// Error raised while validating the parameters of an advanced material.
///
/// The constitutive update itself is infallible by contract: it reports
/// non-convergence through the `bool` third element of
/// [`crate::AdvancedMaterial::update`] and never panics on user data.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum AdvancedError {
    /// A scalar material parameter is outside its admissible range.
    #[error("invalid material parameter `{name}` = {value}: {reason}")]
    InvalidParameter {
        /// Parameter name as it appears in the documentation.
        name: &'static str,
        /// Rejected value.
        value: f64,
        /// Human readable reason.
        reason: &'static str,
    },
    /// A material matrix (for example the anisotropic stiffness) is invalid.
    #[error("invalid material matrix: {reason}")]
    InvalidMatrix {
        /// Human readable reason.
        reason: String,
    },
    /// A local integration algorithm did not converge.
    #[error(
        "material model `{model}` did not converge after {iterations} iterations \
         (residual {residual:.3e})"
    )]
    NotConverged {
        /// Model name.
        model: &'static str,
        /// Number of iterations performed.
        iterations: usize,
        /// Last residual.
        residual: f64,
    },
    /// A required material definition is missing from the parsed deck.
    #[error("missing material data: {what}")]
    MissingData {
        /// Description of the missing card or constants.
        what: &'static str,
    },
    /// A parsed material definition is not supported by this crate.
    #[error("unsupported material definition: {name}")]
    UnsupportedModel {
        /// Description of the unsupported definition.
        name: String,
    },
}
