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

use ccx_model::{Model, Step};

use crate::{
    DofMap, SolveError, SparseMatrix, element_dofs_per_node, element_mass, loads::assemble_loads,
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
        let mut stiffness = SparseMatrix::with_capacity(dofmap.ndof, triplet_estimate(model));
        let mut solvable_elements = Vec::with_capacity(model.elements.len());
        let mut local = Vec::new();
        let mut dofs = Vec::new();
        let sections = crate::elements::section_map(model);
        for (index, element) in model.elements.iter().enumerate() {
            let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
            if dofs_per_node == 0 {
                continue;
            }
            let Some(section) = sections[index] else {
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
            if local.len() != size * size {
                // A `MASS` element keeps its nominal 3x3 matrix when its node
                // has fewer active dofs (axisymmetric `mass3`); the inactive
                // rows/columns are simply not assembled.
                if element.etype == ccx_model::ElementType::MASS
                    && dofs_per_node * element.nodes.len() == size
                {
                    let nominal = local.len().isqrt();
                    if nominal * nominal == local.len() && size < nominal {
                        local = submatrix(&local, nominal, size);
                    } else {
                        continue;
                    }
                } else {
                    continue;
                }
            }
            // `SparseMatrix::add` stores only the upper triangle and expands
            // both entries in `finish`, so walk `b >= a` once.
            for (a, &dof_a) in dofs.iter().enumerate() {
                for (b, &dof_b) in dofs.iter().enumerate().skip(a) {
                    let value = local[a * size + b];
                    if value != 0.0 {
                        stiffness.add(dof_a, dof_b, value);
                    }
                }
            }
            solvable_elements.push(index);
        }
        stiffness.finish();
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

/// Upper bound on the number of symmetric triplets the assembly will push.
///
/// Each element contributes at most `m(m+1)/2` upper-triangle entries for its
/// `m` local dofs; the global matrix has fewer unique entries because
/// neighbouring elements share dofs.  Pre-sizing with this bound removes all
/// growth/copy of the triplet vector during assembly.
fn triplet_estimate(model: &Model) -> usize {
    let mut total = 0usize;
    for element in &model.elements {
        let dofs = element_dofs_per_node(model, element);
        if dofs == 0 {
            continue;
        }
        let m = element.nodes.len() * dofs;
        total = total.saturating_add(m * (m + 1) / 2);
    }
    total
}

/// Upper-left `active x active` block of a row-major `nominal x nominal`
/// matrix.  Used for `MASS`, whose local matrix is always 3x3 even when the
/// node has only the two dofs of an axisymmetric model.
fn submatrix(local: &[f64], nominal: usize, active: usize) -> Vec<f64> {
    let mut out = vec![0.0; active * active];
    for i in 0..active {
        for j in 0..active {
            out[i * active + j] = local[i * nominal + j];
        }
    }
    out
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
    let mut mass = SparseMatrix::with_capacity(dofmap.ndof, triplet_estimate(model));
    let mut dofs = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let dofs_per_node = crate::elements::active_dofs_per_node(model, &dofmap, element);
        if dofs_per_node == 0 {
            continue;
        }
        if !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs) {
            continue;
        }
        let Ok(mut mass_local) = element_mass(model, index) else {
            continue;
        };
        let size = dofs.len();
        if mass_local.len() != size * size {
            if element.etype == ccx_model::ElementType::MASS {
                let nominal = mass_local.len().isqrt();
                if nominal * nominal == mass_local.len() && size < nominal {
                    mass_local = submatrix(&mass_local, nominal, size);
                } else {
                    continue;
                }
            } else {
                continue;
            }
        }
        for (a, &dof_a) in dofs.iter().enumerate() {
            for (b, &dof_b) in dofs.iter().enumerate().skip(a) {
                let value = mass_local[a * size + b];
                if value != 0.0 {
                    mass.add(dof_a, dof_b, value);
                }
            }
        }
    }
    mass.finish();
    Ok(mass)
}

/// Assemble the global damping matrix of the discrete dashpot elements.
///
/// Rayleigh damping (`*DAMPING`) is proportional to `K` and `M` and is formed
/// directly in the dynamic driver; only the `DASHPOTA` element contributes an
/// independent matrix (`../src/mafilldm.f`, `dashdamp.f`).
pub fn assemble_damping(model: &Model) -> Result<SparseMatrix, SolveError> {
    let dofmap = DofMap::build(model);
    let mut damping = SparseMatrix::with_capacity(dofmap.ndof, triplet_estimate(model));
    let mut dofs = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        if element.etype != ccx_model::ElementType::DASHPOTA {
            continue;
        }
        let dofs_per_node = element_dofs_per_node(model, element);
        if dofs_per_node == 0 || !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs)
        {
            continue;
        }
        let Ok(local) = crate::elements::element_damping(model, index) else {
            continue;
        };
        let size = dofs.len();
        if local.len() != size * size {
            continue;
        }
        for (a, &dof_a) in dofs.iter().enumerate() {
            for (b, &dof_b) in dofs.iter().enumerate().skip(a) {
                let value = local[a * size + b];
                if value != 0.0 {
                    damping.add(dof_a, dof_b, value);
                }
            }
        }
    }
    damping.finish();
    Ok(damping)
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
