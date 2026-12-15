//! Error type shared by the sensitivity, optimisation and fatigue routines.

/// Errors returned by the `ccx-opt` routines.
///
/// User data (bounds, S-N tables, finite-difference steps, ...) is always
/// reported through this enum; the crate never panics on invalid input.
#[derive(Debug, thiserror::Error)]
pub enum OptError {
    #[error("dimension mismatch in {context}: expected {expected}, got {got}")]
    DimensionMismatch {
        context: &'static str,
        expected: usize,
        got: usize,
    },

    #[error("empty input: {0}")]
    Empty(&'static str),

    #[error("invalid bounds for design variable {index} ('{name}'): lower={lower}, upper={upper}")]
    InvalidBounds {
        index: usize,
        name: String,
        lower: f64,
        upper: f64,
    },

    #[error("design variable {index} ('{name}') has a non-finite value")]
    NonFiniteVariable { index: usize, name: String },

    #[error("design variable {index} ('{name}') value {value} lies outside [{lower}, {upper}]")]
    StartOutsideBounds {
        index: usize,
        name: String,
        value: f64,
        lower: f64,
        upper: f64,
    },

    #[error("finite-difference step must be finite and positive, got {0}")]
    InvalidStep(f64),

    #[error("finite-difference step {0} is too small to be represented at the evaluation point")]
    StepTooSmall(f64),

    #[error("non-finite value in {0}")]
    NonFinite(&'static str),

    #[error(
        "invalid Kreisselmeier-Steinhauser parameters: rho={rho}, reference={reference} ({reason})"
    )]
    InvalidKsParameters {
        rho: f64,
        reference: f64,
        reason: &'static str,
    },

    #[error(
        "exponential argument {0} in the Kreisselmeier-Steinhauser function exceeds 600; choose other coefficients"
    )]
    KsOverflow(f64),

    #[error("the von Mises stress is zero, so the stress sensitivity is not defined")]
    SingularStress,

    #[error("invalid S-N curve: {0}")]
    InvalidSnCurve(String),

    #[error("invalid stress amplitude {0}: must be finite and positive")]
    InvalidStressAmplitude(f64),

    #[error("invalid fatigue block: {0}")]
    InvalidFatigueBlock(String),

    #[error(
        "the SLP constraints are violated at the initial point: constraint {index} has value {value:e} > tolerance {tolerance:e}"
    )]
    InfeasibleStart {
        index: usize,
        value: f64,
        tolerance: f64,
    },

    #[error(
        "SLP did not converge after {iterations} iterations (step {step:e}, objective {objective:e})"
    )]
    NotConverged {
        iterations: usize,
        step: f64,
        objective: f64,
    },

    #[error("SLP linear subproblem failed: {0}")]
    Subproblem(String),

    #[error("{0}")]
    Message(String),
}
