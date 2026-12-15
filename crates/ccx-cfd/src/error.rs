//! Errors returned by the CFD routines.

use ccx_model::ElementType;

/// Error produced by [`crate::solve_cfd`], [`crate::solve_steady`] and the
/// element helpers.
///
/// All variants carry enough context to identify the offending element, node
/// or option; no routine panics on user data.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum CfdError {
    /// The mesh has no elements.
    #[error("the CFD mesh contains no elements")]
    EmptyMesh,
    /// The mesh has no coordinates.
    #[error("the CFD mesh contains no coordinates")]
    EmptyCoordinates,
    /// `etypes` and `connectivity` do not have the same length.
    #[error("mesh has {etypes} element types but {connectivity} connectivities")]
    LengthMismatch {
        /// Number of element types.
        etypes: usize,
        /// Number of connectivity entries.
        connectivity: usize,
    },
    /// The element type is not implemented by this crate.
    #[error("element {element}: element type {etype:?} is not supported by ccx-cfd")]
    UnsupportedElement {
        /// Index of the element in the mesh.
        element: usize,
        /// Element type.
        etype: ElementType,
    },
    /// An element index outside the mesh was requested.
    #[error("element {element} does not exist (the mesh has {elements} elements)")]
    ElementOutOfRange {
        /// Requested element index.
        element: usize,
        /// Number of elements in the mesh.
        elements: usize,
    },
    /// The thickness array does not match the element array.
    #[error("the mesh has {elements} elements but {thickness} thickness values")]
    ThicknessCount {
        /// Number of elements.
        elements: usize,
        /// Number of thickness values.
        thickness: usize,
    },
    /// The connectivity has the wrong number of nodes for its element type.
    #[error("element {element}: {etype:?} needs {expected} nodes, got {got}")]
    NodeCount {
        /// Index of the element in the mesh.
        element: usize,
        /// Element type.
        etype: ElementType,
        /// Expected number of nodes.
        expected: usize,
        /// Number of nodes supplied.
        got: usize,
    },
    /// The connectivity refers to a node outside the coordinate array.
    #[error("element {element} refers to node {node}, but only {nodes} coordinates were given")]
    NodeOutOfRange {
        /// Index of the element in the mesh.
        element: usize,
        /// Referenced node.
        node: usize,
        /// Number of coordinates in the mesh.
        nodes: usize,
    },
    /// A non-positive or non-finite Jacobian determinant.
    #[error("element {element}: bad Jacobian determinant {det} (must be finite and > 0)")]
    BadJacobian {
        /// Index of the element in the mesh.
        element: usize,
        /// Jacobian determinant at the first failing integration point.
        det: f64,
    },
    /// The thickness of a two-dimensional element is missing or invalid.
    #[error("element {element}: thickness must be finite and > 0, got {thickness}")]
    InvalidThickness {
        /// Index of the element in the mesh.
        element: usize,
        /// Supplied thickness.
        thickness: f64,
    },
    /// 2D and 3D elements are mixed in the same mesh.
    #[error("the CFD mesh mixes two- and three-dimensional elements")]
    MixedDimension,
    /// A coordinate is not referenced by any element.
    #[error("node {node} is not used by any element")]
    UnusedNode {
        /// Node index.
        node: usize,
    },
    /// A fluid property is not physically meaningful.
    #[error("{what} must be finite and > 0, got {value}")]
    InvalidProperty {
        /// Name of the property.
        what: &'static str,
        /// Supplied value.
        value: f64,
    },
    /// An option is outside its admissible range.
    #[error("invalid CFD option '{what}': {value}")]
    InvalidOption {
        /// Name of the option.
        what: &'static str,
        /// Supplied value.
        value: f64,
    },
    /// A boundary condition refers to a node outside the mesh.
    #[error("boundary condition refers to node {node}, but the mesh has only {nodes} nodes")]
    BoundaryNodeOutOfRange {
        /// Referenced node.
        node: usize,
        /// Number of nodes in the mesh.
        nodes: usize,
    },
    /// Two boundary conditions prescribe different values for the same dof.
    #[error(
        "conflicting boundary conditions at node {node}, component {component}: {first} and {second}"
    )]
    ConflictingBoundary {
        /// Node index.
        node: usize,
        /// Velocity component (0 = x, 1 = y, 2 = z).
        component: usize,
        /// First prescribed value.
        first: f64,
        /// Second prescribed value.
        second: f64,
    },
    /// Two pressure boundary conditions prescribe different values.
    #[error("conflicting pressure boundary conditions at node {node}: {first} and {second}")]
    ConflictingPressure {
        /// Node index.
        node: usize,
        /// First prescribed value.
        first: f64,
        /// Second prescribed value.
        second: f64,
    },
    /// The velocity array does not match the mesh.
    #[error("expected {expected} nodal velocities, got {got}")]
    VelocityCount {
        /// Number of mesh nodes.
        expected: usize,
        /// Number of supplied velocities.
        got: usize,
    },
    /// A non-zero out-of-plane velocity was prescribed on a 2D mesh.
    #[error("node {node}: a two-dimensional mesh requires the z velocity to be zero")]
    OutOfPlaneVelocity {
        /// Node index.
        node: usize,
    },
    /// No pressure degree of freedom is fixed, so the pressure null space
    /// cannot be removed.
    #[error(
        "no pressure boundary condition was given; the pressure is only determined up to a \
         constant (add a CfdBc::Pressure with a reference value)"
    )]
    MissingPressureReference,
    /// The pressure linear system is singular or its iterative solver failed.
    #[error("pressure system is singular (relative residual {residual:e})")]
    SingularPressureSystem {
        /// Relative residual of the last conjugate-gradient iterate.
        residual: f64,
    },
    /// A velocity or pressure dof became non-finite.
    #[error("the CFD solution diverged (non-finite value in iteration {iteration})")]
    Diverged {
        /// Iteration (or time step) after which the state became non-finite.
        iteration: usize,
    },
    /// A constraint refers to a dof outside the problem.
    #[error("{kind} constraint dof {dof} is outside 0..{dofs}")]
    ConstraintDofOutOfRange {
        /// Field name (`velocity`, `pressure`, `temperature`).
        kind: &'static str,
        /// Flattened dof index.
        dof: usize,
        /// Number of dofs of that field.
        dofs: usize,
    },
    /// Two constraints declare the same dependent dof.
    #[error("duplicate {kind} constraint for dof {dof}")]
    DuplicateConstraint {
        /// Field name.
        kind: &'static str,
        /// Flattened dof index.
        dof: usize,
    },
    /// The constraint graph contains a cycle.
    #[error("cyclic {kind} constraint involving dof {dof}")]
    CyclicConstraint {
        /// Field name.
        kind: &'static str,
        /// Flattened dof index at which the cycle was detected.
        dof: usize,
    },
    /// A constraint mixes dofs of different fields.
    #[error("a {kind} constraint cannot reference a dof of another field")]
    MixedConstraintField {
        /// Field name of the dependent dof.
        kind: &'static str,
    },
    /// The reduced constraint system is singular.
    #[error("singular {kind} constraint system (dependent dof {dof})")]
    SingularConstraintSystem {
        /// Field name.
        kind: &'static str,
        /// Flattened dof index.
        dof: usize,
    },
    /// The energy linear system is singular or its iterative solver failed.
    #[error("temperature system is singular (relative residual {residual:e})")]
    SingularTemperatureSystem {
        /// Relative residual of the last conjugate-gradient iterate.
        residual: f64,
    },
    /// A turbulence model was requested that this build cannot provide.
    ///
    /// The k-epsilon/k-omega/BSL/SST closures are implemented (see
    /// [`crate::CfdTurbulenceModel`]); this variant is kept for API
    /// compatibility with earlier waves and for future models.
    #[error("turbulence model {model} is not implemented by ccx-cfd")]
    UnsupportedTurbulence {
        /// Requested model name.
        model: &'static str,
    },
    /// A turbulence transport system is singular or its solver failed.
    #[error("turbulence transport system is singular (relative residual {residual:e})")]
    SingularTurbulenceSystem {
        /// Relative residual.
        residual: f64,
    },
    /// A turbulence model was requested but its freestream data are invalid.
    #[error("invalid turbulence input '{what}': {value}")]
    InvalidTurbulenceInput {
        /// Name of the datum.
        what: &'static str,
        /// Value.
        value: f64,
    },
    /// Thermal boundary data were supplied without thermal properties.
    #[error("thermal boundary condition '{what}' needs CfdThermal data")]
    ThermalDataMissing {
        /// Name of the boundary condition.
        what: &'static str,
    },
    /// The energy equation has neither a Dirichlet nor a film boundary
    /// condition and is therefore singular.
    #[error(
        "the energy equation has no temperature Dirichlet or film boundary condition; add a \
         CfdBc::Temperature or CfdBc::Film"
    )]
    MissingTemperatureReference,
    /// A film or heat-flux boundary condition did not match any boundary
    /// face of the mesh.
    #[error("boundary condition '{what}' on {nodes} nodes matches no boundary face")]
    BoundaryFaceNotFound {
        /// Name of the boundary condition.
        what: &'static str,
        /// Number of nodes of the set.
        nodes: usize,
    },
    /// A thermal property is not physically meaningful.
    #[error("{what} must be finite and > 0, got {value}")]
    InvalidThermalProperty {
        /// Name of the property.
        what: &'static str,
        /// Supplied value.
        value: f64,
    },
    /// A local coordinate frame is degenerate or non-finite.
    #[error("invalid local coordinate frame: {what}")]
    InvalidLocalFrame {
        /// Which part of the frame is invalid.
        what: &'static str,
    },
    /// Several local-frame velocity conditions disagree at one node.
    #[error("conflicting local-frame velocity conditions at node {node}")]
    ConflictingLocalConstraint {
        /// Node index.
        node: usize,
    },
}
