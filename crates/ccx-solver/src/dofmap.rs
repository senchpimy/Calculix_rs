//! Global degree-of-freedom numbering.
//!
//! The number of dofs per node is the maximum requested by any element that
//! touches the node (e.g. a node shared by a solid and a plane element gets
//! three dofs; a node of a beam or a shell gets six, so the rotational dofs
//! 4..6 are always numbered for them).  Nodes that are not referenced by any
//! assembled element have no dofs at all; loads or boundary conditions on them
//! are ignored by the solver.

use ccx_model::Model;

use crate::elements::element_dofs_per_node;

/// Sentinel used in [`DofMap::dof_index`] for "no such dof".
pub const NO_DOF: usize = usize::MAX;
/// Maximum number of dofs a single node can carry in this port.
///
/// Six for beams and shells (`u1,u2,u3,θ1,θ2,θ3`), fewer for the other
/// families; a node shared by several element families gets the maximum.
pub const MAX_DOFS_PER_NODE: usize = 6;

/// Mapping from `(node index, local dof)` to a global equation number.
#[derive(Debug, Clone, Default)]
pub struct DofMap {
    /// Number of active dofs per node (0 for nodes without elements).
    pub node_dofs: Vec<usize>,
    /// Global dof number per node/dof, [`NO_DOF`] when unused.
    pub dof_index: Vec<[usize; MAX_DOFS_PER_NODE]>,
    /// Total number of equations.
    pub ndof: usize,
}

impl DofMap {
    /// Build the dof numbering for a model.
    pub fn build(model: &Model) -> Self {
        let mut node_dofs = vec![0usize; model.nodes.len()];
        for element in &model.elements {
            // The dof count of an element type is the one of the crate that
            // assembles it (6 for beams/shells, 3 for point elements, ...).
            // Unknown types return 0 and must not create empty dofs.
            // `MASS` never creates active dofs in CalculiX (`mastruct.c`
            // handles springs but not MASS): the mass follows the dofs of the
            // node's surrounding elements.  This matters for a mass on an
            // axisymmetric node (2 dofs, `mass3`), which would otherwise get a
            // spurious third free dof with inertia but no stiffness.
            if element.etype == ccx_model::ElementType::MASS {
                continue;
            }
            let n = element_dofs_per_node(model, element).min(MAX_DOFS_PER_NODE);
            if n == 0 {
                continue;
            }
            for &node in &element.nodes {
                if let Some(nd) = node_dofs.get_mut(node) {
                    *nd = (*nd).max(n);
                }
            }
        }
        // Nodes referenced only by `*EQUATION`/`*MPC` are not attached to an
        // element, but CalculiX still numbers their active dofs
        // (`mastruct.c`, "determining the active degrees of freedom due to
        // mpc's").  Without this, equations such as `equrem4` (whose master
        // nodes 202/204 are not part of any element) fail with "master dof
        // ... does not exist".
        for equation in model
            .initial_equations
            .iter()
            .chain(model.steps.iter().flat_map(|step| step.equations.iter()))
        {
            for term in &equation.terms {
                if let Some(slot) = node_dofs.get_mut(term.node) {
                    *slot = (*slot).max(term.dof.saturating_add(1).min(MAX_DOFS_PER_NODE));
                }
            }
        }
        // Reference nodes of `*COUPLING` and `*RIGID BODY` carry dofs even
        // when they are not attached to an element: a kinematic coupling
        // needs the three rotations 4..6 of the reference node.  A
        // distributing coupling creates no equations: its reference `*CLOAD`
        // is spread over the surface in `cloaddistributing.f`, so the
        // reference node itself has no active dof.
        for coupling in &model.couplings {
            if coupling.kind == ccx_model::CouplingKind::Kinematic
                && let Some(slot) = node_dofs.get_mut(coupling.ref_node)
            {
                *slot = (*slot).max(MAX_DOFS_PER_NODE);
            }
        }
        for body in &model.rigid_bodies {
            if let Some(reference) = body.ref_node
                && let Some(slot) = node_dofs.get_mut(reference)
            {
                *slot = (*slot).max(MAX_DOFS_PER_NODE);
            }
        }
        // `*PRE-TENSION SECTION, NODE=` reference node: it carries the
        // three translations used by the governing pre-tension MPC even when
        // it is not attached to an element (`pretensionsections.f`).
        for section in &model.pretension_sections {
            if let Some(reference) = section.node
                && let Some(slot) = node_dofs.get_mut(reference)
            {
                *slot = (*slot).max(3);
            }
        }
        let mut dof_index = vec![[NO_DOF; MAX_DOFS_PER_NODE]; model.nodes.len()];
        let mut ndof = 0;
        for (row, &n) in dof_index.iter_mut().zip(&node_dofs) {
            for slot in row.iter_mut().take(n) {
                *slot = ndof;
                ndof += 1;
            }
        }
        Self {
            node_dofs,
            dof_index,
            ndof,
        }
    }

    /// Global dof number of `(node, dof)`, if that dof exists.
    pub fn dof(&self, node: usize, dof: usize) -> Option<usize> {
        if dof >= MAX_DOFS_PER_NODE {
            return None;
        }
        let index = *self.dof_index.get(node)?.get(dof)?;
        (index != NO_DOF).then_some(index)
    }

    /// Number of dofs of a node (0 when the node is unused).
    pub fn node_dof_count(&self, node: usize) -> usize {
        self.node_dofs.get(node).copied().unwrap_or(0)
    }

    /// Collect the global dofs of one element in `ccx-fem` local ordering
    /// (node-major, dof-minor).  Returns `None` when a node has fewer dofs
    /// than the element requires.
    pub fn element_dofs(&self, nodes: &[usize], dofs_per_node: usize) -> Option<Vec<usize>> {
        let mut dofs = Vec::with_capacity(nodes.len() * dofs_per_node);
        self.element_dofs_into(nodes, dofs_per_node, &mut dofs)
            .then_some(dofs)
    }

    /// Scratch-buffer variant of [`DofMap::element_dofs`]: the caller-owned
    /// `dofs` vector is cleared and filled with the element's global dofs.
    ///
    /// Returns `false` (without touching the calling code's assumptions) when
    /// a node has fewer dofs than the element requires; the contents are then
    /// unspecified and should be ignored.
    pub fn element_dofs_into(
        &self,
        nodes: &[usize],
        dofs_per_node: usize,
        dofs: &mut Vec<usize>,
    ) -> bool {
        dofs.clear();
        dofs.reserve(nodes.len() * dofs_per_node);
        for &node in nodes {
            for d in 0..dofs_per_node {
                let Some(index) = self.dof(node, d) else {
                    return false;
                };
                dofs.push(index);
            }
        }
        true
    }
}
