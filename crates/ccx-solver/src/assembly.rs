//! Reusable global assembly API.
//!
//! The functions in this module are the single implementation used by the
//! linear static driver, the frequency driver and (in later waves) the
//! dynamics and nonlinear drivers:
//!
//! * [`assemble_stiffness`] — consistent global stiffness matrix `K`;
//! * [`assemble_mass`] — consistent global mass matrix `M`
//!   ([`ccx_fem::element_mass`]);
//! * [`assemble_internal_force`] — `K u`;
//! * [`assemble_external_loads`] — the step's `*CLOAD`/`*DLOAD`/`*DSLOAD`
//!   vector.
//!
//! # Conventions and policies
//!
//! * Element matrices are added to the global matrix with the dof map of the
//!   model ([`DofMap::build`]); the element ordering is the one of
//!   [`ccx_fem::element_stiffness`], i.e. node-major, dof-minor.
//! * Every element family is dispatched through [`crate::elements`]: solids,
//!   plane, axisymmetric and membrane continua, trusses (including `T3D3`),
//!   beams, shells and the point elements (`SPRING*`, `MASS`, `DASHPOTA`,
//!   `GAPUNI`).  Unknown types produce no dofs in [`DofMap`] and are skipped.
//!   The same is true for an element whose section/material is missing or
//!   whose routine fails: it contributes nothing and is not listed in
//!   [`AssembledSystem::solvable_elements`].  A model where *no* element
//!   could be assembled is reported by the drivers as
//!   [`SolveError::NoSolvableElements`]; the assembly functions themselves
//!   return an empty matrix in that case so they can be used to probe a
//!   model.
//! * `assemble_mass` follows the `ccx-fem`/`ccx-beam` policy for density: a
//!   material without density (or with a zero density) contributes a zero
//!   matrix, while a negative/non-finite density is an element error and the
//!   element is skipped.  Elements without density are therefore *silently
//!   massless*;
//!   the frequency driver reports a non-positive-definite mass matrix from
//!   `ccx_dynamics::generalized_eigen` when that leaves free dofs without
//!   inertia.
//! * Plasticity, contact and geometric stiffness are not assembled in this
//!   wave; the API is the place where they will be added.

use ccx_model::{Model, ModelIndex, Step};

use crate::sparse::SymmetricPatternBuilder;
use crate::{
    DofMap, SolveError, SparseMatrix, element_dofs_per_node, loads::assemble_loads,
};

/// Global stiffness matrix and the bookkeeping needed by the drivers.
#[derive(Debug, Clone)]
pub struct AssembledSystem {
    /// Global degree-of-freedom numbering used by every vector/matrix here.
    pub dofmap: DofMap,
    /// Consistent global stiffness matrix (symmetric, finished CSR).
    pub stiffness: SparseMatrix,
    /// Indices (into `model.elements`) of the elements that contributed.
    pub solvable_elements: Vec<usize>,
}

impl AssembledSystem {
    /// Assemble the global stiffness matrix of a model.
    pub fn assemble(model: &Model) -> Result<Self, SolveError> {
        let dofmap = DofMap::build(model);
        let tables = ModelIndex::build(model);
        let mut solvable_elements = Vec::with_capacity(model.elements.len());
        let mut local = Vec::new();
        let mut dofs = Vec::new();

        // Pass 1: build the symmetric upper-triangle sparsity pattern from
        // element connectivity (no value materialisation, no global sort).
        let mut pattern = SymmetricPatternBuilder::new(dofmap.ndof);
        for (index, element) in model.elements.iter().enumerate() {
            let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
            if dofs_per_node == 0 || tables.section_of(index).is_none() {
                continue;
            }
            if dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs) {
                pattern.add_element(&dofs);
            }
        }
        let mut stiffness = pattern.build();

        // Pass 2: evaluate each element matrix and scatter it directly into
        // the pre-built CSR upper triangle.
        for (index, element) in model.elements.iter().enumerate() {
            let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
            if dofs_per_node == 0 {
                continue;
            }
            let Some(section) = tables.section_of(index) else {
                continue;
            };
            if !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs) {
                continue;
            }
            if crate::elements::element_stiffness_into_with_section(
                model, index, section, &mut local,
            )
            .is_err()
            {
                continue;
            }
            let size = dofs.len();
            let stride = if local.len() == size * size {
                size
            } else if element.etype == ccx_model::ElementType::MASS
                && dofs_per_node * element.nodes.len() == size
            {
                // A `MASS` element keeps its nominal 3x3 matrix when its node
                // has fewer active dofs (axisymmetric `mass3`); only the
                // upper-left active block is assembled (no copy needed).
                let nominal = local.len().isqrt();
                if nominal * nominal == local.len() && size < nominal {
                    nominal
                } else {
                    continue;
                }
            } else {
                continue;
            };
            stiffness.add_element_matrix(&dofs, &local, stride);
            solvable_elements.push(index);
        }
        let stiffness = stiffness.finish();
        Ok(Self {
            dofmap,
            stiffness,
            solvable_elements,
        })
    }

    /// Internal nodal force vector `K u` for a global displacement vector.
    ///
    /// The result is indexed by global dof; missing entries of `u` are
    /// treated as zero.
    pub fn internal_force(&self, u: &[f64]) -> Vec<f64> {
        self.stiffness.mul(u)
    }
}

/// Assemble the global stiffness matrix and the dof map of a model.
pub fn assemble_stiffness(model: &Model) -> Result<AssembledSystem, SolveError> {
    AssembledSystem::assemble(model)
}

/// Assemble the consistent global mass matrix of a model.
///
/// Uses [`ccx_fem::element_mass`] for every element that has dofs in the
/// model's [`DofMap`].  The matrix has the same dimension as the stiffness
/// matrix; see the module documentation for the density policy.
pub fn assemble_mass(model: &Model) -> Result<SparseMatrix, SolveError> {
    let dofmap = DofMap::build(model);
    let tables = ModelIndex::build(model);
    let mut dofs = Vec::new();
    let mut pattern = SymmetricPatternBuilder::new(dofmap.ndof);
    for (index, element) in model.elements.iter().enumerate() {
        let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
        if dofs_per_node == 0 || tables.section_of(index).is_none() {
            continue;
        }
        if dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs) {
            pattern.add_element(&dofs);
        }
    }
    let mut mass = pattern.build();
    for (index, element) in model.elements.iter().enumerate() {
        let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
        if dofs_per_node == 0 {
            continue;
        }
        let Some(section_index) = tables.section_of(index) else {
            continue;
        };
        if !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs) {
            continue;
        }
        let Ok(mass_local) =
            crate::elements::element_mass_with_section(model, index, section_index)
        else {
            continue;
        };
        let size = dofs.len();
        let stride = if mass_local.len() == size * size {
            size
        } else if element.etype == ccx_model::ElementType::MASS {
            let nominal = mass_local.len().isqrt();
            if nominal * nominal == mass_local.len() && size < nominal {
                nominal
            } else {
                continue;
            }
        } else {
            continue;
        };
        mass.add_element_matrix(&dofs, &mass_local, stride);
    }
    Ok(mass.finish())
}

/// Assemble the global damping matrix of the discrete dashpot elements.
///
/// Rayleigh damping (`*DAMPING`) is proportional to `K` and `M` and is formed
/// directly in the dynamic driver; only the `DASHPOTA` element contributes an
/// independent matrix (`../src/mafilldm.f`, `dashdamp.f`).
pub fn assemble_damping(model: &Model) -> Result<SparseMatrix, SolveError> {
    let dofmap = DofMap::build(model);
    let tables = ModelIndex::build(model);
    let mut damping = SymmetricPatternBuilder::new(dofmap.ndof);
    let mut dofs = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        if element.etype != ccx_model::ElementType::DASHPOTA
            || tables.section_of(index).is_none()
        {
            continue;
        }
        let dofs_per_node = element_dofs_per_node(model, element);
        if dofs_per_node == 0
            || !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs)
        {
            continue;
        }
        damping.add_element(&dofs);
    }
    let mut damping = damping.build();
    for (index, element) in model.elements.iter().enumerate() {
        if element.etype != ccx_model::ElementType::DASHPOTA {
            continue;
        }
        let Some(section_index) = tables.section_of(index) else {
            continue;
        };
        let dofs_per_node = element_dofs_per_node(model, element);
        if dofs_per_node == 0
            || !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs)
        {
            continue;
        }
        let Ok(local) =
            crate::elements::element_damping_with_section(model, index, section_index)
        else {
            continue;
        };
        let size = dofs.len();
        if local.len() != size * size {
            continue;
        }
        damping.add_element_matrix(&dofs, &local, size);
    }
    Ok(damping.finish())
}

/// Assemble the internal force vector `K u` of a model.
///
/// This is the residual of the linear problem (`f - K u` is the out-of-balance
/// force used by the future nonlinear driver).  It assembles the stiffness
/// matrix internally; call [`AssembledSystem::internal_force`] when the matrix
/// is already available.
pub fn assemble_internal_force(model: &Model, u: &[f64]) -> Result<Vec<f64>, SolveError> {
    Ok(assemble_stiffness(model)?.internal_force(u))
}

/// Assemble the external load vector of one step.
///
/// This is [`assemble_loads`] without the internal details of the load
/// routines; loads on nodes without dofs are ignored.  The static driver uses
/// the crate-internal scaled variant because the increment's load factor also
/// scales the prescribed boundary values.
pub fn assemble_external_loads(
    model: &Model,
    step: &Step,
    dofmap: &DofMap,
) -> Result<Vec<f64>, SolveError> {
    assemble_loads(model, dofmap, step)
}
