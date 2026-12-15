//! Error type of [`ccx_radiation`](crate).

/// Errors returned by the radiation routines.
///
/// All variants carry enough context to locate the offending patch
/// (`patch` is the 0-based index into the slice passed by the caller).
/// They are produced for *user data* problems only; the routines never
/// `panic!`.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum RadiationError {
    /// The patch has fewer than three vertices or is otherwise unusable as a
    /// surface.
    #[error("patch {patch}: degenerate geometry: {reason}")]
    DegeneratePatch {
        /// 0-based patch index.
        patch: usize,
        /// Human readable reason.
        reason: &'static str,
    },
    /// The patch has no surface area (coincident or collinear vertices).
    #[error("patch {patch}: zero surface area")]
    ZeroArea {
        /// 0-based patch index.
        patch: usize,
    },
    /// The vertices of the patch do not lie in a plane.
    #[error("patch {patch}: non-planar surface (maximum deviation {deviation:.3e})")]
    NonPlanarPatch {
        /// 0-based patch index.
        patch: usize,
        /// Largest distance of a vertex from the fitted plane.
        deviation: f64,
    },
    /// A coordinate is NaN or infinite.
    #[error("patch {patch}: non-finite coordinate")]
    NonFiniteCoordinate {
        /// 0-based patch index.
        patch: usize,
    },
    /// `SurfacePatch::nodes` is neither empty nor as long as `coords`.
    #[error("patch {patch}: {nodes} node labels for {coords} coordinates")]
    NodeCountMismatch {
        /// 0-based patch index.
        patch: usize,
        /// Length of `SurfacePatch::nodes`.
        nodes: usize,
        /// Length of `SurfacePatch::coords`.
        coords: usize,
    },
    /// The emissivity is outside `(0, 1]`.
    #[error("patch {patch}: emissivity {value} is outside (0, 1]")]
    InvalidEmissivity {
        /// 0-based patch index.
        patch: usize,
        /// Offending value.
        value: f64,
    },
    /// The absolute temperature is negative (or NaN).
    #[error("patch {patch}: absolute temperature {value} K is not a valid temperature")]
    InvalidTemperature {
        /// 0-based patch index.
        patch: usize,
        /// Offending value in kelvin.
        value: f64,
    },
    /// The Monte Carlo estimator needs at least one sample per patch.
    #[error("view factor sampling requires at least one sample")]
    NoSamples,
    /// `ViewFactorOptions::min_factor` is negative or not finite.
    #[error("min_factor must be finite and non-negative, got {0}")]
    InvalidMinFactor(f64),
    /// The view factor matrix is not square.
    #[error("view factor matrix must be square, got {rows} rows and {cols} columns")]
    NonSquareMatrix {
        /// Number of rows.
        rows: usize,
        /// Number of columns of the first offending row.
        cols: usize,
    },
    /// Input arrays have inconsistent lengths.
    #[error("dimension mismatch: {what} has length {got}, expected {expected}")]
    DimensionMismatch {
        /// Name of the offending input.
        what: &'static str,
        /// Expected length.
        expected: usize,
        /// Actual length.
        got: usize,
    },
    /// A patch area is zero, negative or not finite.
    #[error("patch {patch}: invalid area {value}")]
    InvalidArea {
        /// 0-based patch index.
        patch: usize,
        /// Offending value.
        value: f64,
    },
    /// The Stefan-Boltzmann constant is not strictly positive.
    #[error("Stefan-Boltzmann constant must be positive and finite, got {0}")]
    InvalidSigma(f64),
    /// The radiosity system is singular.
    #[error("radiosity system is singular at patch {patch}")]
    SingularSystem {
        /// Pivot row at which the factorisation failed.
        patch: usize,
    },
    /// A NaN or infinity was produced by the computation.
    #[error("non-finite value produced in {0}")]
    NonFinite(&'static str),
}
