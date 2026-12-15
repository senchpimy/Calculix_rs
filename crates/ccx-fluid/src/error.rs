//! Errors returned by the fluid routines.

use ccx_model::ElementType;

/// Error produced by the fluid element and network routines.
///
/// All variants carry enough context to identify the offending element or
/// node; no routine panics on user data.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FluidError {
    /// The element type is not one of `F3D8`, `F3D8R` (or their `C3D8`
    /// aliases).
    #[error("element type {0:?} is not supported by ccx-fluid")]
    Unsupported(ElementType),
    /// The coordinate array has the wrong length for the element type.
    #[error("element type {etype:?} needs {expected} coordinates, got {got}")]
    NodeCount {
        /// Element type.
        etype: ElementType,
        /// Expected number of nodes.
        expected: usize,
        /// Number of coordinates supplied.
        got: usize,
    },
    /// A non-positive or non-finite Jacobian determinant.
    #[error("bad Jacobian determinant {det} (must be finite and > 0)")]
    BadJacobian {
        /// Jacobian determinant at the first failing integration point.
        det: f64,
    },
    /// Invalid dynamic viscosity.
    #[error("dynamic viscosity must be finite and > 0, got {viscosity}")]
    InvalidViscosity {
        /// Supplied viscosity.
        viscosity: f64,
    },
    /// Invalid density.
    #[error("density must be finite and >= 0, got {density}")]
    InvalidDensity {
        /// Supplied density.
        density: f64,
    },
    /// Invalid geometric or fluid property.
    #[error("{what} must be finite and > 0, got {value}")]
    InvalidProperty {
        /// Name of the property.
        what: &'static str,
        /// Supplied value.
        value: f64,
    },
    /// A network element has invalid geometry or connectivity.
    #[error("network element {element}: {message}")]
    InvalidElement {
        /// Index of the element in the network slice.
        element: usize,
        /// What is wrong.
        message: String,
    },
    /// The network is empty.
    #[error("the network contains no elements")]
    EmptyNetwork,
    /// A network element refers to a node outside the supplied state.
    #[error("network element {element} refers to node {node}, but only {nodes} nodes were given")]
    NodeOutOfRange {
        /// Index of the element in the network slice.
        element: usize,
        /// Referenced node.
        node: usize,
        /// Number of supplied states.
        nodes: usize,
    },
    /// A nodal state is not physically meaningful.
    #[error("invalid state at network node {node}: {message}")]
    InvalidState {
        /// Node index.
        node: usize,
        /// What is wrong.
        message: String,
    },
    /// The linear system of a network step is singular.
    #[error("singular network system (no fixed pressure or degenerate connectivity)")]
    SingularSystem,
    /// The nonlinear network iteration did not converge.
    #[error(
        "network iteration did not converge after {iterations} iterations (residual {residual:e})"
    )]
    NonConvergence {
        /// Number of iterations performed.
        iterations: usize,
        /// Final residual norm.
        residual: f64,
    },
    /// A numerical iteration (Fanno, Colebrook, discharge coefficient) did
    /// not converge.
    #[error("{routine} did not converge after {iterations} iterations")]
    NoConvergence {
        /// Name of the routine.
        routine: &'static str,
        /// Number of iterations performed.
        iterations: usize,
    },
    /// A free-surface channel network could not be solved (unsupported
    /// junction, missing slope/gravity or inconsistent section data).
    #[error("free-surface channel: {0}")]
    Channel(String),
}
