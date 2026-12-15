//! Error type of the electromagnetic formulation.

use ccx_model::ElementType;

/// Errors produced by the electromagnetic assembly and solution routines.
///
/// No user input leads to a panic: every failure mode of the assembly (bad
/// mesh, bad material data, singular system, unsupported element) is reported
/// here with the offending entity.
#[derive(Debug, thiserror::Error)]
pub enum EmError {
    /// A material property is missing, non-finite or out of its physical range.
    #[error("electromagnetic property '{name}' is invalid: {value}")]
    InvalidProperty {
        /// Property name (`"permeability"`, `"conductivity"`, ...).
        name: &'static str,
        /// Offending value.
        value: f64,
    },

    /// No element in the mesh.
    #[error("the mesh contains no elements")]
    EmptyMesh,

    /// The number of element types and connectivities differ.
    #[error("mesh has {etypes} element types but {connectivity} connectivities")]
    InconsistentMesh {
        /// `EmMesh::etypes` length.
        etypes: usize,
        /// `EmMesh::connectivity` length.
        connectivity: usize,
    },

    /// The element type is not a 3D continuum element.
    #[error(
        "element {element} has unsupported type {etype:?}: ccx-em supports the 3D \
         continuum elements C3D4/6/8/8R/8I/10/15/20/20R"
    )]
    UnsupportedElement {
        /// Zero-based element index.
        element: usize,
        /// Offending type.
        etype: ElementType,
    },

    /// A connectivity entry points outside `EmMesh::coords`.
    #[error("element {element} references node {node}, but the mesh has {n_nodes} nodes")]
    NodeOutOfRange {
        /// Zero-based element index.
        element: usize,
        /// Zero-based node index.
        node: usize,
        /// Number of nodes in the mesh.
        n_nodes: usize,
    },

    /// The connectivity does not match the element type.
    #[error("element {element} ({etype:?}) expects {expected} nodes, got {got}")]
    NodeCount {
        /// Zero-based element index.
        element: usize,
        /// Element type.
        etype: ElementType,
        /// Expected number of nodes.
        expected: usize,
        /// Number of nodes given.
        got: usize,
    },

    /// The element mapping has a non-positive Jacobian determinant.
    #[error("element {element} has a non-positive Jacobian determinant {det}")]
    BadJacobian {
        /// Zero-based element index.
        element: usize,
        /// Offending determinant.
        det: f64,
    },

    /// A `(dof, value)` boundary condition refers to an equation that does not
    /// exist.
    #[error("boundary condition on dof {dof} is out of range (the system has {n_dofs} dofs)")]
    BadBoundaryCondition {
        /// Offending global dof.
        dof: usize,
        /// Size of the system.
        n_dofs: usize,
    },

    /// A boundary condition value is not finite.
    #[error("boundary condition on dof {dof} has a non-finite value {value}")]
    BadBoundaryValue {
        /// Global dof.
        dof: usize,
        /// Offending value.
        value: f64,
    },

    /// A current source refers to an unknown element or contains a non-finite
    /// current density.
    #[error("current source in element {element} is invalid")]
    BadSource {
        /// Zero-based element index.
        element: usize,
    },

    /// The assembled system is singular or numerically rank deficient.
    #[error("singular electromagnetic system: zero pivot in equation {equation}")]
    SingularSystem {
        /// Equation (global dof) at which the factorisation broke down.
        equation: usize,
    },

    /// The electric scalar potential `v` of the A-V formulation is not fixed.
    ///
    /// `../doc/CalculiX.tex` (Section "Electromagnetism"): "the electric
    /// potential has to be fixed in one node"; CalculiX does this with a
    /// `*BOUNDARY` on degree of freedom 8.
    #[error(
        "the electric scalar potential v is not determined: constrain at least one v dof \
         (*BOUNDARY on CalculiX dof 8)"
    )]
    UndeterminedScalarPotential,

    /// The residual of the linear solve is too large.
    #[error("electromagnetic solve did not converge: relative residual {residual:e} > {tol:e}")]
    NotConverged {
        /// Achieved relative residual.
        residual: f64,
        /// Requested tolerance (`EmOptions::tol`).
        tol: f64,
    },

    /// The solver options are inconsistent.
    #[error("invalid electromagnetic options: {0}")]
    BadOptions(&'static str),
}
