//! Boundary conditions and multi-point constraints.
//!
//! Both kinds of constraints are expressed with a global affine transformation
//!
//! ```text
//! u = u0 + T q
//! ```
//!
//! where `u0` holds the prescribed boundary values (and the constant part of
//! MPC relations) and `q` contains the remaining independent dofs.  Each MPC
//! slave is eliminated in favour of its masters, chains of MPCs are resolved by
//! substitution, and cycles/conflicts are reported as errors.
//!
//! The transformation is never materialised as a dense matrix.  Instead
//! [`ReducedSystem`] stores one sparse column of `T` per independent dof,
//! which is enough to build the reduced dense system, the reduced right-hand
//! side, and a matrix-free reduced operator for the iterative solver.

use ccx_model::{Model, Step};

use crate::{
    SolveError,
    dofmap::{DofMap, MAX_DOFS_PER_NODE},
    sparse::SparseMatrix,
};

/// Resolved MPC: `u_slave = constant + sum(coef * u_master)`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SlaveRelation {
    pub constant: f64,
    /// Independent (neither prescribed nor slave) master dofs.
    pub masters: Vec<(usize, f64)>,
}

/// Boundary conditions and MPCs of one step after inheritance is applied.
#[derive(Debug, Clone, Default)]
pub struct Constraints {
    /// Prescribed value per global dof (`None` = not prescribed).
    pub prescribed: Vec<Option<f64>>,
    /// Resolved MPC relation per global dof (`None` = not a slave).
    pub slaves: Vec<Option<SlaveRelation>>,
}

impl Constraints {
    /// Total number of constrained equations (boundary + MPC slaves).
    pub fn constrained_count(&self) -> usize {
        self.prescribed.iter().filter(|v| v.is_some()).count()
            + self.slaves.iter().filter(|v| v.is_some()).count()
    }
}

#[derive(Debug, Clone, PartialEq)]
struct RawRelation {
    constant: f64,
    masters: Vec<(usize, f64)>,
}

/// Apply CalculiX's `gen3dboun.f` projection to prescribed shell rotations.
///
/// For a node belonging to shell elements, an applied rotation about a global
/// axis has its drilling component removed (`gen3dboun.f` lines 630-682:
/// the axis is projected onto the shell tangent plane and the angle is
/// scaled by `√(1-dot²)`; a pure drilling rotation is ignored).  The
/// projection is linear, so the sum of the applied axes can be projected in
/// one step.
///
/// The projection is applied only when at least one rotational dof
/// (`4..=6`) of the node is prescribed.  It constrains the tangential
/// rotation components; the drilling component is set to zero, which is
/// equivalent to CalculiX's MEANROT MPC because the drilling rotation has no
/// stiffness.
fn project_shell_rotation_boundaries(
    model: &Model,
    dofmap: &DofMap,
    prescribed: &mut [Option<f64>],
) {
    let normals = ccx_shell::nodal_normals(model);
    for (node, normal) in normals.iter().enumerate() {
        let Some(normal) = normal else {
            continue;
        };
        let mut rotation = [0.0_f64; 3];
        let mut any = false;
        let mut dofs = [None; 3];
        for (k, component) in (3..6).enumerate() {
            let Some(global) = dofmap.dof(node, component) else {
                continue;
            };
            dofs[k] = Some(global);
            if let Some(value) = prescribed.get(global).copied().flatten() {
                rotation[k] = value;
                any = true;
            }
        }
        if !any {
            continue;
        }
        let projected = ccx_shell::project_rotation(rotation, *normal);
        let applied = rotation.iter().map(|v| v * v).sum::<f64>().sqrt();
        let tangential = projected.iter().map(|v| v * v).sum::<f64>().sqrt();
        // `gen3dboun.f` skips a rotation that is (nearly) purely about the
        // drilling direction.  Removing the prescription leaves the dof free,
        // matching CalculiX; fixing it to zero would over-constrain the
        // tangential rotations.
        let purely_drilling = applied > 0.0 && tangential <= 1.0e-9 * applied;
        for (k, global) in dofs.iter().enumerate() {
            if let Some(global) = *global {
                prescribed[global] = if purely_drilling {
                    None
                } else {
                    Some(projected[k])
                };
            }
        }
    }
}

/// Collect boundary conditions and equations for one step.
///
/// Boundary conditions from `initial_boundary` are applied first, then the
/// step's own entries; a later entry for the same dof wins.  MPC slaves that
/// are also prescribed by a boundary condition are ignored (the boundary
/// condition wins).
pub fn build_constraints(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
) -> Result<Constraints, SolveError> {
    build_constraints_scaled(model, dofmap, step, 1.0)
}

/// Collect boundary conditions and equations with the prescribed values
/// scaled by `load_factor`.
///
/// This is [`build_constraints`] with the increment factor of a `*STATIC`
/// step: CalculiX ramps boundary conditions and loads together
/// (`src/tempload.f`: `xbounact=xbounold+(xboun-xbounold)*reltime` with
/// `reltime = theta + dtheta`).  A factor of 1.0 reproduces the
/// single-increment result exactly.  The ramp starts at zero for every step
/// because this linear driver rebuilds the complete step constraints from the
/// deck (`xbounold` is zero); with one increment the result is identical to
/// CalculiX.
pub fn build_constraints_scaled(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
) -> Result<Constraints, SolveError> {
    build_constraints_with_equations(model, dofmap, step, load_factor, &[])
}

/// [`build_constraints_scaled`] with extra MPCs (for example the `*TIE`
/// equations of [`crate::mpc::generate_tied_mpcs`], which `ccx-input` does
/// not read yet).
///
/// The extra equations are applied after the deck's `*EQUATION`s and after
/// the generated `*COUPLING`/`*RIGID BODY` relations; a boundary condition
/// wins over all of them.
pub fn build_constraints_with_equations(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    extra: &[crate::mpc::MpcEquation],
) -> Result<Constraints, SolveError> {
    build_constraints_with_displacements(model, dofmap, step, load_factor, extra, None)
}

/// As [`build_constraints_with_equations`], with the current displacement
/// field used by geometric `*MPC` labels (the `BEAM` constant-distance
/// Newton linearisation).
pub(crate) fn build_constraints_with_displacements(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    extra: &[crate::mpc::MpcEquation],
    displacements: Option<&[f64]>,
) -> Result<Constraints, SolveError> {
    let ndof = dofmap.ndof;
    let mut prescribed = vec![None; ndof];
    // The parser resolves step inheritance (and `OP=NEW`) by storing the
    // complete active set in `step.boundary`. Programmatically built models
    // usually put the constraints in `initial_boundary`, so fall back to it
    // only when the step has none of its own.
    let boundaries: &[ccx_model::Boundary] = if step.boundary.is_empty() {
        &model.initial_boundary
    } else {
        &step.boundary
    };
    for boundary in boundaries {
        let last = boundary.last_dof.min(MAX_DOFS_PER_NODE - 1);
        if boundary.first_dof > last {
            continue;
        }
        for dof in boundary.first_dof..=last {
            if let Some(global) = dofmap.dof(boundary.node, dof) {
                prescribed[global] = Some(boundary.value * load_factor);
            }
        }
    }
    project_shell_rotation_boundaries(model, dofmap, &mut prescribed);

    let mut raw: Vec<Option<RawRelation>> = vec![None; ndof];
    apply_transform_boundaries(
        model,
        dofmap,
        boundaries,
        load_factor,
        &mut prescribed,
        &mut raw,
    )?;
    let equations: &[ccx_model::Equation] = if step.equations.is_empty() {
        &model.initial_equations
    } else {
        &step.equations
    };
    for equation in equations {
        let Some(slave) = equation.terms.first().copied() else {
            continue;
        };
        let Some(slave_dof) = dofmap.dof(slave.node, slave.dof) else {
            return Err(SolveError::InvalidMpc(format!(
                "dependent dof ({}, {}) does not exist or belongs to a node without elements",
                slave.node, slave.dof
            )));
        };
        if prescribed[slave_dof].is_some() {
            // Boundary conditions take precedence over MPCs.
            continue;
        }
        if slave.coef.abs() <= f64::MIN_POSITIVE || !slave.coef.is_finite() {
            return Err(SolveError::InvalidMpc(format!(
                "dependent dof {} has a zero coefficient",
                slave_dof
            )));
        }
        let mut masters = Vec::new();
        for term in equation.masters() {
            let Some(master_dof) = dofmap.dof(term.node, term.dof) else {
                return Err(SolveError::InvalidMpc(format!(
                    "master dof ({}, {}) does not exist or belongs to a node without elements",
                    term.node, term.dof
                )));
            };
            if master_dof == slave_dof {
                return Err(SolveError::ConflictingMpc { dof: slave_dof });
            }
            let coef = -term.coef / slave.coef;
            if !coef.is_finite() {
                return Err(SolveError::InvalidMpc(format!(
                    "non-finite coefficient for master dof {master_dof}"
                )));
            }
            if coef != 0.0 {
                masters.push((master_dof, coef));
            }
        }
        masters.sort_unstable_by_key(|&(d, _)| d);
        let relation = RawRelation {
            constant: 0.0,
            masters,
        };
        match &raw[slave_dof] {
            // The same equation may be reached twice through step
            // inheritance (e.g. an `*EQUATION` before `*STEP` is copied
            // into the first step by the parser) or listed twice in a deck.
            // CalculiX applies it once; only identical duplicates are
            // harmless, a different relation for the same slave is a real
            // conflict.
            Some(existing) if *existing == relation => {}
            Some(_) => return Err(SolveError::ConflictingMpc { dof: slave_dof }),
            None => raw[slave_dof] = Some(relation),
        }
    }

    // `*COUPLING`/`*RIGID BODY` and the caller's extra equations (`*TIE`).
    let mut extras = crate::mpc::generate_equations_at(model, dofmap, &prescribed, displacements)?;
    extras.extend_from_slice(extra);
    for equation in extras {
        if equation.slave >= ndof {
            continue;
        }
        if prescribed[equation.slave].is_some() {
            continue;
        }
        let mut masters: Vec<(usize, f64)> = equation
            .terms
            .into_iter()
            .filter(|&(dof, coef)| dof < ndof && coef != 0.0 && coef.is_finite())
            .collect();
        if masters.iter().any(|(dof, _)| *dof == equation.slave) {
            return Err(SolveError::ConflictingMpc {
                dof: equation.slave,
            });
        }
        masters.sort_unstable_by_key(|&(dof, _)| dof);
        let relation = RawRelation {
            constant: equation.constant,
            masters,
        };
        match &raw[equation.slave] {
            Some(existing) if *existing == relation => {}
            Some(_) => {
                return Err(SolveError::ConflictingMpc {
                    dof: equation.slave,
                });
            }
            None => raw[equation.slave] = Some(relation),
        }
    }

    // Nodes that carry dofs only because of an `*EQUATION` of some step
    // (`DofMap` numbers them even when they are not attached to an element)
    // are inactive in a step whose equations no longer reference them.  This
    // happens when `*EQUATION, REMOVE` drops the last relation of such a node
    // (`equrem4`): prescribe the orphan dofs to zero so the reduced system
    // stays solvable.
    let mut attached = vec![false; model.nodes.len()];
    for element in &model.elements {
        if crate::elements::element_dofs_per_node(model, element) > 0 {
            for &node in &element.nodes {
                if let Some(slot) = attached.get_mut(node) {
                    *slot = true;
                }
            }
        }
    }
    let mut mpc_nodes = vec![false; ndof];
    for (dof, relation) in raw.iter().enumerate() {
        if let Some(relation) = relation {
            mpc_nodes[dof] = true;
            for &(master, _) in &relation.masters {
                if master < ndof {
                    mpc_nodes[master] = true;
                }
            }
        }
    }
    for node in 0..model.nodes.len() {
        if attached.get(node).copied().unwrap_or(true) {
            continue;
        }
        for dof in 0..dofmap.node_dof_count(node) {
            if let Some(global) = dofmap.dof(node, dof)
                && !mpc_nodes[global]
                && prescribed[global].is_none()
            {
                prescribed[global] = Some(0.0);
            }
        }
    }

    // Reference-node dofs that no generated relation uses do not exist in
    // CalculiX (`couplings.f` only numbers the dofs it connects).  Prescribe
    // them to zero so that a `*KINEMATIC` coupling which selects one
    // translation does not leave the other reference translations as a
    // spurious mechanism.
    let mut referenced = vec![false; ndof];
    for relation in raw.iter().flatten() {
        for &(master, _) in &relation.masters {
            if master < ndof {
                referenced[master] = true;
            }
        }
    }
    let mut reference_nodes: Vec<usize> = model
        .couplings
        .iter()
        .map(|coupling| coupling.ref_node)
        .chain(model.rigid_bodies.iter().filter_map(|body| body.ref_node))
        .chain(
            model
                .pretension_sections
                .iter()
                .filter_map(|section| section.node),
        )
        .collect();
    reference_nodes.sort_unstable();
    reference_nodes.dedup();
    for node in reference_nodes {
        for dof in 0..dofmap.node_dof_count(node) {
            if let Some(global) = dofmap.dof(node, dof)
                && !referenced[global]
                && prescribed[global].is_none()
                && raw[global].is_none()
            {
                prescribed[global] = Some(0.0);
            }
        }
    }

    let mut state = vec![0u8; ndof];
    let mut memo: Vec<Option<SlaveRelation>> = vec![None; ndof];
    for dof in 0..ndof {
        if raw[dof].is_some() {
            resolve(dof, &raw, &prescribed, &mut state, &mut memo)?;
        }
    }

    Ok(Constraints {
        prescribed,
        slaves: memo,
    })
}

/// Replace the prescribed translations of `*TRANSFORM` nodes by the
/// equivalent inhomogeneous MPC in global coordinates.
///
/// `../src/bounadd.f:167-300`: a local prescribed translation `u_i = value`
/// (with `a` the local frame of `transformatrix.f`) is the global relation
/// `sum_k a(k,i) u_k = value`.  The original creates a duplicate node and a
/// non-homogeneous MPC; here the largest global component is chosen as the
/// dependent dof, which is algebraically the same elimination:
///
/// ```text
/// u_j = value / a(j,i) - sum_{k != j} a(k,i)/a(j,i) u_k .
/// ```
///
/// Rotational dofs are not transformed (`bounadd.f:108-113`).
fn apply_transform_boundaries(
    model: &Model,
    dofmap: &DofMap,
    boundaries: &[ccx_model::Boundary],
    load_factor: f64,
    prescribed: &mut [Option<f64>],
    raw: &mut [Option<RawRelation>],
) -> Result<(), SolveError> {
    let map = crate::transform::node_transforms(model);
    if model.transforms.is_empty() {
        return Ok(());
    }
    // Local values, last entry wins.  All translation boundaries of a
    // transformed node are interpreted in its local frame, so any global
    // prescription written for dofs 0..2 is cleared first.
    let mut local: std::collections::BTreeMap<(usize, usize), f64> =
        std::collections::BTreeMap::new();
    for boundary in boundaries {
        let Some(transform_index) = map.get(boundary.node).copied().flatten() else {
            continue;
        };
        if transform_index >= model.transforms.len() {
            continue;
        }
        let last = boundary.last_dof.min(MAX_DOFS_PER_NODE - 1);
        for dof in boundary.first_dof..=last {
            if dof < 3 {
                local.insert((boundary.node, dof), boundary.value);
            }
        }
    }
    for &(node, _) in local.keys() {
        for dof in 0..3 {
            if let Some(global) = dofmap.dof(node, dof) {
                prescribed[global] = None;
            }
        }
    }

    // Group by node: `(local dof, value)`.
    let mut by_node: std::collections::BTreeMap<usize, Vec<(usize, f64)>> =
        std::collections::BTreeMap::new();
    for (&(node, local_dof), &value) in &local {
        by_node.entry(node).or_default().push((local_dof, value));
    }

    for (node, rows) in by_node {
        let Some(transform_index) = map.get(node).copied().flatten() else {
            continue;
        };
        let Some(axes) = crate::transform::axes_at(model, &model.transforms[transform_index], node)
        else {
            return Err(SolveError::InvalidMpc(format!(
                "*TRANSFORM of node {} is degenerate (zero-length axis or direction)",
                model.nodes[node].id
            )));
        };
        // Equations `sum_k A[k][i_r] g_k = value_r` for every prescribed local
        // direction `i_r` (`A` is the local frame of `transformatrix.f`).
        let k = rows.len();
        let coefficients: Vec<[f64; 3]> = rows
            .iter()
            .map(|&(local_dof, _)| [axes[0][local_dof], axes[1][local_dof], axes[2][local_dof]])
            .collect();
        let values: Vec<f64> = rows.iter().map(|&(_, value)| value * load_factor).collect();

        // Pick the `k` global translations to eliminate such that the
        // corresponding submatrix has the largest determinant.  The remaining
        // `3-k` translations become the masters; this always avoids the
        // cyclic MPCs a per-row pivot would create when several local
        // directions of the same node are prescribed.
        let mut best: Option<(f64, Vec<usize>)> = None;
        for combination in combinations3(k) {
            let mut matrix = vec![vec![0.0; k]; k];
            for (r, _) in combination.iter().enumerate() {
                for (c, &other) in combination.iter().enumerate() {
                    matrix[r][c] = coefficients[r][other];
                }
            }
            let det = determinant(&matrix);
            if det.abs() > 1.0e-12 && best.as_ref().is_none_or(|(d, _)| det.abs() > *d) {
                best = Some((det.abs(), combination));
            }
        }
        let Some((_, eliminated)) = best else {
            return Err(SolveError::InvalidMpc(format!(
                "*TRANSFORM: the local boundary of node {} is linearly dependent",
                model.nodes[node].id
            )));
        };
        let free: Vec<usize> = (0..3).filter(|c| !eliminated.contains(c)).collect();
        // Right-hand side `[M_S | v | M_F]`, then Gauss-Jordan on `M_S`.
        let mut augmented = vec![vec![0.0; k + 1 + free.len()]; k];
        for r in 0..k {
            for (c, &component) in eliminated.iter().enumerate() {
                augmented[r][c] = coefficients[r][component];
            }
            augmented[r][k] = values[r];
            for (c, &component) in free.iter().enumerate() {
                augmented[r][k + 1 + c] = coefficients[r][component];
            }
        }
        if solve_square(&mut augmented, k).is_none() {
            return Err(SolveError::InvalidMpc(format!(
                "*TRANSFORM: the local boundary of node {} is singular",
                model.nodes[node].id
            )));
        }
        for (row, &component) in eliminated.iter().enumerate() {
            let Some(slave) = dofmap.dof(node, component) else {
                continue;
            };
            if prescribed[slave].is_some() {
                // A global boundary that came from another card wins.
                continue;
            }
            let constant = augmented[row][k];
            let masters: Vec<(usize, f64)> = free
                .iter()
                .enumerate()
                .filter_map(|(c, &master_component)| {
                    let coefficient = -augmented[row][k + 1 + c];
                    (coefficient != 0.0)
                        .then(|| {
                            dofmap
                                .dof(node, master_component)
                                .map(|dof| (dof, coefficient))
                        })
                        .flatten()
                })
                .collect();
            raw[slave] = Some(RawRelation { constant, masters });
        }
    }
    Ok(())
}

/// All `k`-element subsets of `0..3`.
fn combinations3(k: usize) -> Vec<Vec<usize>> {
    match k {
        0 => vec![Vec::new()],
        1 => vec![vec![0], vec![1], vec![2]],
        2 => vec![vec![0, 1], vec![0, 2], vec![1, 2]],
        3 => vec![vec![0, 1, 2]],
        _ => Vec::new(),
    }
}

/// Determinant of a small square matrix (row-major `Vec<Vec<f64>>`).
fn determinant(matrix: &[Vec<f64>]) -> f64 {
    let n = matrix.len();
    if n == 0 {
        return 1.0;
    }
    let mut a = matrix.to_vec();
    let mut det = 1.0;
    for column in 0..n {
        let Some(pivot) = (column..n).max_by(|&i, &j| {
            a[i][column]
                .abs()
                .partial_cmp(&a[j][column].abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        }) else {
            return 0.0;
        };
        if a[pivot][column].abs() <= f64::MIN_POSITIVE {
            return 0.0;
        }
        if pivot != column {
            a.swap(pivot, column);
            det = -det;
        }
        det *= a[column][column];
        for row in column + 1..n {
            let factor = a[row][column] / a[column][column];
            for c in column..n {
                a[row][c] -= factor * a[column][c];
            }
        }
    }
    det
}

/// Gauss-Jordan solve of the first `k` columns of `augmented`; the remaining
/// columns are transformed along with the right-hand side.
fn solve_square(augmented: &mut [Vec<f64>], k: usize) -> Option<()> {
    let width = augmented.first().map(Vec::len).unwrap_or(0);
    for column in 0..k {
        let pivot = (column..k).max_by(|&i, &j| {
            augmented[i][column]
                .abs()
                .partial_cmp(&augmented[j][column].abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        })?;
        if augmented[pivot][column].abs() <= 1.0e-14 {
            return None;
        }
        augmented.swap(pivot, column);
        let scale = augmented[column][column];
        for value in &mut augmented[column][column..width] {
            *value /= scale;
        }
        for row in 0..k {
            if row == column {
                continue;
            }
            let factor = augmented[row][column];
            if factor == 0.0 {
                continue;
            }
            for c in column..width {
                augmented[row][c] -= factor * augmented[column][c];
            }
        }
    }
    Some(())
}

/// Resolve one slave dof, expanding slave masters recursively.
fn resolve(
    dof: usize,
    raw: &[Option<RawRelation>],
    prescribed: &[Option<f64>],
    state: &mut [u8],
    memo: &mut [Option<SlaveRelation>],
) -> Result<SlaveRelation, SolveError> {
    match state[dof] {
        1 => return Err(SolveError::CyclicMpc { dof }),
        2 => {
            return memo[dof].clone().ok_or(SolveError::CyclicMpc { dof });
        }
        _ => {}
    }
    state[dof] = 1;
    let relation = raw
        .get(dof)
        .and_then(|r| r.as_ref())
        .ok_or(SolveError::CyclicMpc { dof })?;
    let mut constant = relation.constant;
    let mut accumulated: Vec<(usize, f64)> = Vec::new();
    for &(master, coef) in &relation.masters {
        if let Some(value) = prescribed.get(master).copied().flatten() {
            constant += coef * value;
        } else if raw.get(master).is_some_and(|r| r.is_some()) {
            let sub = resolve(master, raw, prescribed, state, memo)?;
            constant += coef * sub.constant;
            for (m, c) in sub.masters {
                accumulated.push((m, coef * c));
            }
        } else {
            accumulated.push((master, coef));
        }
    }
    accumulated.sort_unstable_by_key(|&(d, _)| d);
    let mut masters: Vec<(usize, f64)> = Vec::with_capacity(accumulated.len());
    for (master, coef) in accumulated {
        if let Some(last) = masters.last_mut()
            && last.0 == master
        {
            last.1 += coef;
        } else {
            masters.push((master, coef));
        }
    }
    masters.retain(|&(_, c)| c != 0.0);
    state[dof] = 2;
    let resolved = SlaveRelation { constant, masters };
    memo[dof] = Some(resolved.clone());
    Ok(resolved)
}

/// One eliminated MPC slave in free-dof numbering.
#[derive(Debug, Clone)]
pub struct SlaveRow {
    pub dof: usize,
    /// Position of this dof in [`ReducedSystem::free`].
    pub free_pos: usize,
    pub constant: f64,
    /// `(position in q, coefficient)`.
    pub masters: Vec<(usize, f64)>,
}

/// The affine reduction `u = u0 + T q` of a constrained system.
#[derive(Debug, Clone, Default)]
pub struct ReducedSystem {
    pub ndof: usize,
    /// Global dofs kept in the reduced system (all non-prescribed dofs,
    /// including MPC slaves).
    pub free: Vec<usize>,
    /// Global dofs that are actual unknowns of `q` (free and not a slave).
    pub indep: Vec<usize>,
    /// Global dof -> position in [`Self::free`] (or [`usize::MAX`]).
    pub free_pos: Vec<usize>,
    /// Global dof -> position in [`Self::indep`] (or [`usize::MAX`]).
    pub indep_pos: Vec<usize>,
    /// Constant part of the transformation (prescribed values + MPC constants).
    pub u0: Vec<f64>,
    /// Sparse columns of `T`: `(free position, coefficient)` per `q` dof.
    pub columns: Vec<Vec<(usize, f64)>>,
    /// Eliminated slaves (one entry per MPC slave).
    pub slaves: Vec<SlaveRow>,
}

impl ReducedSystem {
    /// Build the reduction from resolved constraints.
    pub fn build(dofmap: &DofMap, constraints: &Constraints) -> Self {
        let ndof = dofmap.ndof;
        let mut free = Vec::new();
        let mut free_pos = vec![usize::MAX; ndof];
        for (dof, value) in constraints.prescribed.iter().enumerate() {
            if value.is_none() {
                free_pos[dof] = free.len();
                free.push(dof);
            }
        }
        let mut indep = Vec::new();
        let mut indep_pos = vec![usize::MAX; ndof];
        for &dof in &free {
            if constraints.slaves[dof].is_none() {
                indep_pos[dof] = indep.len();
                indep.push(dof);
            }
        }

        let mut u0 = vec![0.0; ndof];
        for (dof, value) in constraints.prescribed.iter().enumerate() {
            if let Some(value) = value {
                u0[dof] = *value;
            }
        }
        let mut columns: Vec<Vec<(usize, f64)>> = indep
            .iter()
            .map(|&dof| vec![(free_pos[dof], 1.0)])
            .collect();
        let mut slaves = Vec::new();
        for (dof, relation) in constraints.slaves.iter().enumerate() {
            let Some(relation) = relation else {
                continue;
            };
            u0[dof] = relation.constant;
            let fp = free_pos[dof];
            let mut masters = Vec::with_capacity(relation.masters.len());
            for &(master, coef) in &relation.masters {
                let ip = indep_pos[master];
                if ip == usize::MAX {
                    // Cannot happen for resolved relations, but stay robust.
                    continue;
                }
                columns[ip].push((fp, coef));
                masters.push((ip, coef));
            }
            slaves.push(SlaveRow {
                dof,
                free_pos: fp,
                constant: relation.constant,
                masters,
            });
        }

        Self {
            ndof,
            free,
            indep,
            free_pos,
            indep_pos,
            u0,
            columns,
            slaves,
        }
    }

    /// Number of unknowns in the reduced system.
    pub fn len(&self) -> usize {
        self.indep.len()
    }

    /// True when the reduced system has no unknowns.
    pub fn is_empty(&self) -> bool {
        self.indep.is_empty()
    }

    /// Reduced right-hand side `T^T (f - K u0)`.
    pub fn reduced_rhs(&self, matrix: &SparseMatrix, f: &[f64]) -> Vec<f64> {
        let k_u0 = matrix.mul(&self.u0);
        let mut rhs = vec![0.0; self.indep.len()];
        for (i, column) in self.columns.iter().enumerate() {
            let mut sum = 0.0;
            for &(fp, coef) in column {
                let dof = self.free[fp];
                let value =
                    f.get(dof).copied().unwrap_or(0.0) - k_u0.get(dof).copied().unwrap_or(0.0);
                sum += coef * value;
            }
            rhs[i] = sum;
        }
        rhs
    }

    /// Dense reduced matrix `T^T K_ff T` (row-major).
    pub fn dense_matrix(&self, matrix: &SparseMatrix) -> Vec<f64> {
        let ni = self.indep.len();
        let nf = self.free.len();
        if ni == 0 {
            return Vec::new();
        }
        // Fast path: no MPCs, so `T` is just the identity.
        if self.slaves.is_empty() {
            return matrix.dense_submatrix(&self.indep);
        }
        let kff = matrix.dense_submatrix(&self.free);
        let mut reduced = vec![0.0; ni * ni];
        let mut y = vec![0.0; nf];
        for i in 0..ni {
            y.fill(0.0);
            for &(fp, coef) in &self.columns[i] {
                for (row, yi) in y.iter_mut().enumerate() {
                    *yi += coef * kff[row * nf + fp];
                }
            }
            for j in 0..=i {
                let mut sum = 0.0;
                for &(fp, coef) in &self.columns[j] {
                    sum += coef * y[fp];
                }
                reduced[i * ni + j] = sum;
                reduced[j * ni + i] = sum;
            }
        }
        reduced
    }

    /// Sparse reduced matrix `T^T K T`, used by the sparse direct solver.
    ///
    /// `T` is sparse (one column per independent dof) and so is the result;
    /// the cost is one pass over the rows of the free-dof block per nonzero of
    /// `T`, which is much cheaper than materialising the dense reduced matrix
    /// for large models without (or with few) MPCs.
    pub fn reduced_sparse(&self, matrix: &SparseMatrix) -> SparseMatrix {
        let size = self.indep.len();
        let mut reduced = SparseMatrix::new(size);
        if size == 0 {
            reduced.finish();
            return reduced;
        }
        // Rows of `T`: for each free position, the independent columns that
        // contain it.
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); self.free.len()];
        for (column, entries) in self.columns.iter().enumerate() {
            for &(position, coefficient) in entries {
                rows[position].push((column, coefficient));
            }
        }
        for i in 0..size {
            for &(position_i, coefficient_i) in &self.columns[i] {
                let dof_i = self.free[position_i];
                for (dof_j, value) in matrix.row(dof_i) {
                    let position_j = self.free_pos[dof_j];
                    if position_j == usize::MAX {
                        continue;
                    }
                    for &(j, coefficient_j) in &rows[position_j] {
                        if j > i {
                            continue;
                        }
                        let entry = coefficient_i * coefficient_j * value;
                        if entry != 0.0 {
                            // `add` inserts both triangles; the `j <= i`
                            // guard prevents counting each pair twice.
                            reduced.add(i, j, entry);
                        }
                    }
                }
            }
        }
        reduced.finish();
        reduced
    }

    /// General (possibly nonsymmetric) sparse reduced matrix `T^T K T`.
    pub fn reduced_sparse_general(&self, matrix: &SparseMatrix) -> SparseMatrix {
        let size = self.indep.len();
        let mut reduced = SparseMatrix::new(size);
        if size == 0 {
            reduced.finish();
            return reduced;
        }
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); self.free.len()];
        for (column, entries) in self.columns.iter().enumerate() {
            for &(position, coefficient) in entries {
                rows[position].push((column, coefficient));
            }
        }
        for i in 0..size {
            for &(position_i, coefficient_i) in &self.columns[i] {
                let dof_i = self.free[position_i];
                for (dof_j, value) in matrix.row(dof_i) {
                    let position_j = self.free_pos[dof_j];
                    if position_j == usize::MAX {
                        continue;
                    }
                    for &(j, coefficient_j) in &rows[position_j] {
                        let entry = coefficient_i * coefficient_j * value;
                        if entry != 0.0 {
                            reduced.add_unsymmetric(i, j, entry);
                        }
                    }
                }
            }
        }
        reduced.finish();
        reduced
    }

    /// Matrix-free product `(T^T K T) q`, used by the iterative solver.
    pub fn matvec(&self, matrix: &SparseMatrix, q: &[f64]) -> Vec<f64> {
        let mut full = vec![0.0; self.ndof];
        for (i, &dof) in self.indep.iter().enumerate() {
            full[dof] = q.get(i).copied().unwrap_or(0.0);
        }
        for slave in &self.slaves {
            let mut value = 0.0;
            for &(i, coef) in &slave.masters {
                value += coef * q.get(i).copied().unwrap_or(0.0);
            }
            full[slave.dof] = value;
        }
        let product = matrix.mul(&full);
        let mut out = vec![0.0; self.indep.len()];
        for (i, &dof) in self.indep.iter().enumerate() {
            out[i] = product[dof];
        }
        for slave in &self.slaves {
            for &(i, coef) in &slave.masters {
                out[i] += coef * product[slave.dof];
            }
        }
        out
    }

    /// Approximation of the diagonal of `T^T K T` for Jacobi preconditioning.
    pub fn jacobi_diagonal(&self, matrix: &SparseMatrix) -> Vec<f64> {
        let diag = matrix.diagonal();
        let mut out = vec![0.0; self.indep.len()];
        for (i, &dof) in self.indep.iter().enumerate() {
            let mut value = diag.get(dof).copied().unwrap_or(0.0);
            for slave in &self.slaves {
                for &(master, coef) in &slave.masters {
                    if master == i {
                        value += coef * coef * diag.get(slave.dof).copied().unwrap_or(0.0);
                    }
                }
            }
            out[i] = if value > 0.0 { value } else { 1.0 };
        }
        out
    }

    /// Expand the reduced solution into the full displacement vector.
    pub fn expand(&self, q: &[f64]) -> Vec<f64> {
        let mut u = self.u0.clone();
        for (i, &dof) in self.indep.iter().enumerate() {
            u[dof] += q.get(i).copied().unwrap_or(0.0);
        }
        for slave in &self.slaves {
            let mut value = slave.constant;
            for &(i, coef) in &slave.masters {
                value += coef * q.get(i).copied().unwrap_or(0.0);
            }
            u[slave.dof] = value;
        }
        u
    }

    /// Reduced vector `Tᵀ g` of a full vector `g`.
    ///
    /// Used by the nonlinear driver, whose residual `r = f_int - f_ext` is
    /// assembled in global dof numbering and must be projected onto the
    /// independent dofs.  `g` entries outside `0..ndof` are treated as zero.
    pub fn reduce_vector(&self, g: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.indep.len()];
        for (i, column) in self.columns.iter().enumerate() {
            let mut sum = 0.0;
            for &(fp, coef) in column {
                let dof = self.free[fp];
                sum += coef * g.get(dof).copied().unwrap_or(0.0);
            }
            out[i] = sum;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{
        Boundary, Elastic, ElasticType, Element, ElementType, Equation, Material, MpcTerm, Section,
    };

    fn cube_model() -> Model {
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let mut model = Model::new();
        for (i, x) in coords.iter().enumerate() {
            model.add_node((i + 1) as i32, *x).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: (0..8).collect(),
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.materials.push(Material {
            name: "MAT".to_string(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 1.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
    }

    fn equation(terms: &[(usize, usize, f64)]) -> Equation {
        Equation {
            terms: terms
                .iter()
                .map(|&(node, dof, coef)| MpcTerm { node, dof, coef })
                .collect(),
        }
    }

    #[test]
    fn mpc_chains_are_resolved() {
        let mut model = cube_model();
        // u(node0,x) = u(node1,x), u(node1,x) = u(node2,x)
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (1, 0, -1.0)]));
        model
            .initial_equations
            .push(equation(&[(1, 0, 1.0), (2, 0, -1.0)]));
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &Step::default()).unwrap();
        let slave0 = constraints.slaves[dofmap.dof(0, 0).unwrap()]
            .as_ref()
            .unwrap();
        assert_eq!(slave0.masters.len(), 1);
        assert_eq!(slave0.masters[0], (dofmap.dof(2, 0).unwrap(), 1.0));
        assert!(constraints.slaves[dofmap.dof(1, 0).unwrap()].is_some());
        assert_eq!(constraints.constrained_count(), 2);
    }

    #[test]
    fn mpc_cycles_are_reported() {
        let mut model = cube_model();
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (1, 0, -1.0)]));
        model
            .initial_equations
            .push(equation(&[(1, 0, 1.0), (0, 0, -1.0)]));
        let dofmap = DofMap::build(&model);
        assert!(matches!(
            build_constraints(&model, &dofmap, &Step::default()),
            Err(SolveError::CyclicMpc { .. })
        ));
    }

    #[test]
    fn boundary_wins_over_mpc() {
        let mut model = cube_model();
        model.initial_boundary.push(Boundary {
            node: 0,
            first_dof: 0,
            last_dof: 0,
            value: 0.0,
            explicit_value: false,
        });
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (1, 0, -1.0)]));
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &Step::default()).unwrap();
        assert!(constraints.slaves[dofmap.dof(0, 0).unwrap()].is_none());
    }

    #[test]
    fn inherited_duplicate_equation_is_applied_once() {
        // The parser stores `*EQUATION` before `*STEP` in
        // `initial_equations` and copies it into the first step's
        // `equations` (inheritance).  This is one equation, not two, and
        // must not be reported as a conflicting MPC.
        let mut model = cube_model();
        let eq = equation(&[(0, 0, 1.0), (1, 0, -1.0)]);
        model.initial_equations.push(eq.clone());
        let mut step = Step::default();
        step.equations.push(eq);
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &step).unwrap();
        assert_eq!(constraints.constrained_count(), 1);
        assert!(constraints.slaves[dofmap.dof(0, 0).unwrap()].is_some());
    }

    #[test]
    fn duplicate_equation_in_one_list_is_applied_once() {
        let mut model = cube_model();
        let eq = equation(&[(0, 0, 1.0), (1, 0, -1.0)]);
        model.initial_equations.push(eq.clone());
        model.initial_equations.push(eq);
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &Step::default()).unwrap();
        assert_eq!(constraints.constrained_count(), 1);
    }

    #[test]
    fn step_equations_override_initial_set() {
        // A step produced by the parser carries the complete active set.
        // Its entries must be used as-is, not chained with the initial ones.
        let mut model = cube_model();
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (1, 0, -1.0)]));
        let mut step = Step::default();
        step.equations.push(equation(&[(0, 0, 1.0), (2, 0, -1.0)]));
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &step).unwrap();
        let slave = constraints.slaves[dofmap.dof(0, 0).unwrap()]
            .as_ref()
            .unwrap();
        assert_eq!(slave.masters, vec![(dofmap.dof(2, 0).unwrap(), 1.0)]);
    }

    #[test]
    fn conflicting_mpcs_are_reported() {
        let mut model = cube_model();
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (1, 0, -1.0)]));
        model
            .initial_equations
            .push(equation(&[(0, 0, 1.0), (2, 0, -1.0)]));
        let dofmap = DofMap::build(&model);
        assert!(matches!(
            build_constraints(&model, &dofmap, &Step::default()),
            Err(SolveError::ConflictingMpc { .. })
        ));
    }

    #[test]
    fn transformed_boundary_becomes_an_inhomogeneous_mpc() {
        use ccx_model::{Transform, TransformKind};
        let mut model = cube_model();
        model.transforms.push(Transform {
            name: "N".to_string(),
            kind: TransformKind::Rectangular,
            // e1 = x, e2 = y, e3 = z.
            params: [1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            nodes: vec![0],
        });
        model.initial_boundary.push(Boundary {
            node: 0,
            first_dof: 0,
            last_dof: 0,
            value: 2.5,
            explicit_value: true,
        });
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &Step::default()).unwrap();
        let relation = constraints.slaves[dofmap.dof(0, 0).unwrap()]
            .as_ref()
            .expect("local x must become an MPC");
        assert!((relation.constant - 2.5).abs() < 1e-14);
        assert!(relation.masters.is_empty());
    }

    #[test]
    fn a_fully_prescribed_transform_is_a_rigid_translation() {
        use ccx_model::{Transform, TransformKind};
        let mut model = cube_model();
        model.transforms.push(Transform {
            name: "N".to_string(),
            kind: TransformKind::Rectangular,
            // 45° frame: e1=(x+y)/√2, e2=(-x+y)/√2, e3=z.
            params: [1.0, 1.0, 0.0, -1.0, 1.0, 0.0],
            nodes: vec![0],
        });
        for dof in 0..3 {
            model.initial_boundary.push(Boundary {
                node: 0,
                first_dof: dof,
                last_dof: dof,
                value: if dof == 2 { 3.0 } else { 0.0 },
                explicit_value: true,
            });
        }
        let dofmap = DofMap::build(&model);
        let constraints = build_constraints(&model, &dofmap, &Step::default()).unwrap();
        let reduced = ReducedSystem::build(&dofmap, &constraints);
        let u = reduced.expand(&[]);
        assert!((u[dofmap.dof(0, 2).unwrap()] - 3.0).abs() < 1e-12);
        assert!(u[dofmap.dof(0, 0).unwrap()].abs() < 1e-12);
        assert!(u[dofmap.dof(0, 1).unwrap()].abs() < 1e-12);
    }
}
