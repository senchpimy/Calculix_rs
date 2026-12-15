//! Errors returned by the XFEM routines.

/// Error type shared by all the crack / level-set / integral routines.
#[derive(Debug, thiserror::Error)]
pub enum XfemError {
    /// A crack without any segment was supplied.
    #[error("the crack has no segments")]
    EmptyCrack,
    /// A segment has zero (or non-finite) length.
    #[error("crack segment {index} is degenerate (zero or non-finite length)")]
    DegenerateSegment { index: usize },
    /// A segment normal is zero or parallel to the segment.
    #[error("crack segment {index} has an invalid normal (zero or parallel to the segment)")]
    DegenerateNormal { index: usize },
    /// A coordinate, stress, strain or material value is not finite.
    #[error("non-finite value in {context}")]
    NonFinite { context: &'static str },
    /// Input slices do not have the same length.
    #[error("length mismatch: {first} has {first_len}, {second} has {second_len}")]
    LengthMismatch {
        first: &'static str,
        first_len: usize,
        second: &'static str,
        second_len: usize,
    },
    /// An elastic constant is outside its admissible range.
    #[error("invalid isotropic elastic constants E={young}, nu={poisson}")]
    InvalidElastic { young: f64, poisson: f64 },
    /// An enrichment option is invalid (non-positive radius, ...).
    #[error("invalid XFEM option: {reason}")]
    InvalidOptions { reason: &'static str },
    /// The nodal cloud does not contain enough nodes for the domain integral.
    #[error("domain integral needs at least {needed} nodes, got {got}")]
    NotEnoughNodes { needed: usize, got: usize },
    /// The requested annular domain is empty or outside the nodal cloud.
    #[error(
        "invalid annular domain: inner radius {inner}, outer radius {outer}, \
             maximum nodal radius {available}"
    )]
    InvalidDomain {
        inner: f64,
        outer: f64,
        available: f64,
    },
    /// A polar cell of the annular domain contains no nodes.
    #[error(
        "no nodes in annular cell (radial {radial}, angular {angular}); \
             the nodal cloud does not cover the domain integral"
    )]
    EmptyCell { radial: usize, angular: usize },
    /// A crack increment is zero, negative or not finite.
    #[error("crack increment must be finite and strictly positive, got {increment}")]
    InvalidIncrement { increment: f64 },
    /// The crack length used to scale the domain integral is zero.
    #[error("the crack has zero total length")]
    ZeroCrackLength,
    /// A local least-squares system could not be solved.
    #[error("singular local fit while reconstructing the rotation field")]
    SingularFit,
}
