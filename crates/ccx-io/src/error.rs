//! Errors produced by the result-processing helpers.
//!
//! The plain file writers return [`std::io::Result`] as required by the crate
//! contract; the helpers that *derive* nodal quantities ([`crate::nodal_stress`],
//! [`crate::nodal_field`]) validate their inputs and report problems through
//! this enum instead of panicking.

/// A problem found while extrapolating or evaluating results.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    #[error("the model is empty (no nodes or no elements)")]
    EmptyModel,
    #[error(
        "the results reference element index {element}, but the model has only {count} elements"
    )]
    UnknownElement { element: usize, count: usize },
    #[error(
        "element {element} ({etype}) references node index {node}, but the model has only {count} nodes"
    )]
    UnknownNode {
        element: usize,
        etype: String,
        node: usize,
        count: usize,
    },
    #[error("nodal result has {got} entries, expected {expected}")]
    ResultLength { expected: usize, got: usize },
    #[error("element {element} ({etype}) has {got} integration-point results, expected {expected}")]
    IntegrationPointCount {
        element: usize,
        etype: String,
        expected: usize,
        got: usize,
    },
    #[error("element {element} has type {etype}, which cannot be extrapolated")]
    UnsupportedElement { element: usize, etype: String },
    #[error("unknown result field '{0}' (supported: U, RF, T, S)")]
    UnknownField(String),
    #[error(transparent)]
    Io(#[from] std::io::Error),
}
