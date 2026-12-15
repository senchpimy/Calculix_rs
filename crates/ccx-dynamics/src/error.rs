//! Error type shared by the eigenvalue and time-integration routines.

/// Errors returned by `ccx-dynamics`.
///
/// All failures are reported as values; no routine in this crate panics on
/// user data.  Matrix names (`"K"`, `"M"`, `"C"`) and indices are included so
/// that the caller can point at the offending entry.
#[derive(Debug, thiserror::Error)]
pub enum DynError {
    /// A vector does not have the expected length.
    #[error("vector '{name}' has length {got}, expected {expected}")]
    Length {
        /// Description of the vector.
        name: &'static str,
        /// Required length.
        expected: usize,
        /// Length actually supplied.
        got: usize,
    },

    /// A matrix is not a square `n x n` row-major array.
    #[error(
        "matrix '{matrix}' is not a square {n} x {n} array: expected {expected} values, got {got}"
    )]
    Dimension {
        /// Matrix name.
        matrix: &'static str,
        /// Dimension.
        n: usize,
        /// Required number of values.
        expected: usize,
        /// Number of values actually supplied.
        got: usize,
    },

    /// A matrix contains NaN or infinity.
    #[error("matrix '{matrix}' contains a non-finite value at row-major index {index}")]
    NonFinite {
        /// Matrix name.
        matrix: &'static str,
        /// Row-major index of the offending value.
        index: usize,
    },

    /// A vector contains NaN or infinity.
    #[error("vector '{name}' contains a non-finite value at index {index}")]
    NonFiniteVector {
        /// Vector name.
        name: &'static str,
        /// Index of the offending value.
        index: usize,
    },

    /// A matrix is not symmetric within the numerical tolerance.
    #[error("matrix '{matrix}' is not symmetric: entries ({row}, {col}) and ({col}, {row}) differ")]
    NotSymmetric {
        /// Matrix name.
        matrix: &'static str,
        /// Row of the first offending entry.
        row: usize,
        /// Column of the first offending entry.
        col: usize,
    },

    /// A matrix expected to be positive definite failed its Cholesky factorisation.
    #[error("matrix '{matrix}' is not positive definite: non-positive pivot {pivot} at dof {dof}")]
    NotPositiveDefinite {
        /// Matrix name.
        matrix: &'static str,
        /// Zero-based degree of freedom where the factorisation failed.
        dof: usize,
        /// The pivot that was rejected.
        pivot: f64,
    },

    /// More eigenmodes were requested than the system has degrees of freedom.
    #[error("cannot compute {requested} eigenmodes of a {n}-dof system")]
    TooManyModes {
        /// Number of modes requested by the caller.
        requested: usize,
        /// Number of degrees of freedom.
        n: usize,
    },

    /// The system has no degrees of freedom.
    #[error("the system is empty: n must be positive")]
    EmptySystem,

    /// A computed eigenvalue of the stiffness problem is negative beyond the
    /// round-off threshold, i.e. `K` is indefinite rather than positive
    /// semi-definite.
    #[error("stiffness matrix is indefinite: computed eigenvalue {eigenvalue:e}")]
    IndefiniteStiffness {
        /// The offending eigenvalue.
        eigenvalue: f64,
    },

    /// The Jacobi eigensolver exhausted its sweep budget.
    #[error(
        "Jacobi eigensolver did not converge in {sweeps} sweeps (max off-diagonal {residual:e})"
    )]
    EigenNotConverged {
        /// Number of sweeps performed.
        sweeps: usize,
        /// Largest off-diagonal magnitude at exit.
        residual: f64,
    },

    /// [`crate::EigenOptions::tol`] is not finite and positive.
    #[error("invalid eigenvalue tolerance {tol}: must be finite and positive")]
    InvalidTolerance {
        /// The rejected tolerance.
        tol: f64,
    },

    /// The Newmark time step is not finite and positive.
    #[error("time step dt must be finite and positive, got {dt}")]
    InvalidTimeStep {
        /// The rejected time step.
        dt: f64,
    },

    /// A Newmark parameter is outside its admissible range.
    #[error("Newmark parameter {name} = {value} is invalid")]
    InvalidNewmarkParameter {
        /// Parameter name (`"beta"` or `"gamma"`).
        name: &'static str,
        /// The rejected value.
        value: f64,
    },

    /// The effective Newmark system is singular.
    ///
    /// With a positive-definite mass matrix this can only happen for a
    /// non-physical (indefinite) damping matrix supplied by the caller; all
    /// physical inputs give a positive-definite effective matrix.
    #[error("singular effective system while solving time step {step} (zero pivot at dof {dof})")]
    SingularEffectiveSystem {
        /// One-based time-step index.
        step: usize,
        /// Zero-based degree of freedom of the zero pivot.
        dof: usize,
    },

    /// A modal damping ratio is not finite or is negative.
    ///
    /// `src/dyna.c` implements the subcritical, critical and supercritical
    /// branches, so any `ζ >= 0` is admissible.  Negative ratios (anti-
    /// damping) are rejected as non-physical input.
    #[error(
        "modal damping ratio {value} at mode {index} is invalid: must be finite and non-negative"
    )]
    InvalidDampingRatio {
        /// Zero-based mode index.
        index: usize,
        /// The rejected ratio.
        value: f64,
    },

    /// An angular frequency passed to [`crate::steady_state`] is negative or
    /// not finite.
    #[error("angular frequency omega = {omega} is invalid: must be finite and non-negative")]
    InvalidFrequency {
        /// The rejected angular frequency.
        omega: f64,
    },

    /// A parameter of the rotating-frame reduction is invalid.
    #[error("rotating-frame parameter '{name}' = {value} is invalid")]
    InvalidRotation {
        /// Parameter name (`"omega"` or `"axis"`).
        name: &'static str,
        /// The rejected value (for the axis: its length).
        value: f64,
    },

    /// No eigenmodes were supplied where at least one is required.
    #[error("at least one eigenmode is required for the modal superposition")]
    NoModes,

    /// A dense system required by a direct solve is singular.
    #[error("matrix '{matrix}' is singular: zero pivot at dof {dof}")]
    SingularMatrix {
        /// Matrix name.
        matrix: &'static str,
        /// Zero-based degree of freedom of the zero pivot.
        dof: usize,
    },
}
