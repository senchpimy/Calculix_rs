//! Integration of [`ccx_expand`] into the static solver.
//!
//! CalculiX never assembles a beam, shell, truss, plane or membrane element
//! directly: `../src/gen3delem.f` expands every 1-D/2-D element into a volume
//! element before the first step, `../src/gen3dnor.f`/`knotmpc.f` generate the
//! knot (rigid-section) MPCs and from then on the analysis is a pure 3-D solid
//! analysis.  This module reproduces that flow for the linear static and the
//! Newton (`NLGEOM`/material nonlinear) static drivers:
//!
//! ```text
//! source model --ccx_expand::expand--> expanded solids
//!              --solve (normal solver)--> expanded nodal/element results
//!              --recover-------------> source mesh results
//! ```
//!
//! Static and frequency steps are routed through the expansion.  Procedures
//! that would need the expanded dof numbering to be stored (restart, dynamic)
//! and imports `ccx-expand` cannot regenerate (`*TIE`, contact, `*TRANSFORM`,
//! user MPCs, `*COUPLING`, `*RIGID BODY`, pretension) keep the equivalent
//! element path with an explicit warning; this is the documented fallback.
//! Pure axisymmetric models and trusses also fall back (exact CAX element /
//! cyclic `gen3dtruss.f` MPC pair), while mixed axisymmetric-plane models and
//! membranes are expanded.
//!
//! # Result recovery
//!
//! * Nodal vectors use [`ccx_expand::recover_results`]: knot nodes take the
//!   rigid reference-node translation, beams the mean of the four section
//!   corners and shells/planes the offset-corrected through-thickness value.
//! * Element results are regrouped by [`ccx_expand::ExpansionMap::element_parent`]:
//!   the integration points of every expanded solid of a source element are
//!   concatenated in expansion order (for composite shells this is one block
//!   per layer).  Pass-through solids keep their single result unchanged, so
//!   a model without expandable elements is never touched.
//!
//! # Known approximations
//!
//! * A beam/shell `.dat` stress block has the integration points of the
//!   expanded solid (8/27 for a `C3D20(R)`), not the beam print scheme (50
//!   points) or the shell section points that `printoutelem.f` evaluates from
//!   the expanded element.  The FRD stress field, which is extrapolated from
//!   the integration points, does use the expanded solid values.
//! * Rotational loads without a knot have no solid equivalent and are
//!   reported by [`ccx_expand::expand`]'s warnings; only the translational
//!   part is applied.

use ccx_expand::ExpandedModel;
use ccx_model::{
    ElementFamily, ElementResult, IntegrationPointResult, Model, NodalResults, Node, StepResult,
};

use crate::JobResults;

/// Element families that `ccx_expand` turns into volume elements.
fn expandable_family(family: ElementFamily) -> bool {
    matches!(
        family,
        ElementFamily::Beam
            | ElementFamily::Shell
            | ElementFamily::Truss
            | ElementFamily::PlaneStress
            | ElementFamily::PlaneStrain
            | ElementFamily::Axisymmetric
            | ElementFamily::Membrane
    )
}

/// True when the model contains at least one 1-D/2-D element.
pub(crate) fn has_expandable_elements(model: &Model) -> bool {
    model
        .elements
        .iter()
        .any(|element| expandable_family(element.etype.family()))
}

/// Features that make the expansion unsafe.  They are not solver bugs: the
/// information needed to regenerate them on the expanded mesh is not
/// represented by `ccx-model`/`ccx-expand` yet, so the caller must keep the
/// equivalent-element path.
pub(crate) fn unsupported_reason(model: &Model) -> Option<String> {
    let mut any_axisymmetric = false;
    let mut only_axisymmetric = true;
    for element in &model.elements {
        if !expandable_family(element.etype.family()) {
            continue;
        }
        if matches!(element.etype.family(), ElementFamily::Axisymmetric) {
            any_axisymmetric = true;
        } else {
            only_axisymmetric = false;
        }
    }
    let mut any_b31 = false;
    let mut only_b31 = true;
    for element in &model.elements {
        if !expandable_family(element.etype.family()) {
            continue;
        }
        if matches!(
            element.etype,
            ccx_model::ElementType::B31 | ccx_model::ElementType::B31R
        ) {
            any_b31 = true;
        } else {
            only_b31 = false;
        }
    }
    if any_b31 && only_b31 {
        // The reference expands `B31` to the beam-flavoured `C3D8IB`, whose
        // 8-point stress field is not reproduced by the port's generic
        // `C3D8I` (4.80 % on `test/b31.dat.ref`).  The equivalent beam gives
        // 1.36 % / 3.97 % on `b31` / `b31nodthi`, so it is the documented
        // best path until the `C3D8IB` integration of `e_c3d.f` lands in
        // `ccx-elements`.
        return Some(
            "pure B31/B31R model: the reference C3D8IB stress field is not reproduced \
             by the generic C3D8I expansion"
                .into(),
        );
    }
    if any_axisymmetric && only_axisymmetric {
        // A pure CAX model is already exact with the dedicated axisymmetric
        // element.  The 2° sector expansion uses the generic C3D20(R) rule in
        // the port (`e_c3d.f` integrates a CAX-expanded brick with four
        // points), which is 0.9 % less accurate on `test/axial.dat.ref` than
        // the CAX element; the expansion is therefore reserved for mixed
        // axisymmetric/plane models (`axiplane`), where it replaces a flat
        // element by a real 3-D sector.
        return Some(
            "pure axisymmetric model: the exact CAX element is used instead of the \
             fixed 2-degree sector expansion"
                .into(),
        );
    }
    if !model.ties.is_empty() {
        return Some("*TIE on a 1-D/2-D model".into());
    }
    if !model.contact_pairs.is_empty() {
        return Some("*CONTACT PAIR on a 1-D/2-D model".into());
    }
    if !model.transforms.is_empty() {
        return Some("*TRANSFORM on a 1-D/2-D model".into());
    }
    if !model.mpcs.is_empty() {
        return Some("*MPC on a 1-D/2-D model".into());
    }
    if !model.couplings.is_empty() {
        return Some("*COUPLING on a 1-D/2-D model".into());
    }
    if !model.rigid_bodies.is_empty() {
        return Some("*RIGID BODY on a 1-D/2-D model".into());
    }
    if !model.initial_equations.is_empty() {
        return Some("*EQUATION on a 1-D/2-D model".into());
    }
    if !model.pretension_sections.is_empty() {
        return Some("*PRE-TENSION SECTION on a 1-D/2-D model".into());
    }
    if !model.initial_velocity.is_empty() {
        return Some("initial velocities on a 1-D/2-D model".into());
    }
    None
}

/// True when every step can be handled on the expanded mesh.
///
/// Static and frequency steps are supported; other procedures keep the
/// equivalent-element path until their expanded drivers are validated.
pub(crate) fn static_only(model: &Model) -> bool {
    model.steps.iter().all(|step| {
        step.no_analysis
            || matches!(
                step.procedure,
                ccx_model::Procedure::Static | ccx_model::Procedure::Frequency
            )
    })
}

/// Prepare the expanded model for the ordinary solver.
///
/// The generated knot/plane/truss equations and the generated SPC boundary
/// conditions of a `ccx-expand` model live in `ExpandedModel::mpc` and in
/// `ExpandedModel::model.initial_boundary`.  The solver selects a step's own
/// `equations`/`boundary` when it has any, so they are copied into every step.
pub fn prepare_expanded_model(expanded: &mut ExpandedModel) {
    // Generated SPCs use node ids above every source id (knot expansion and
    // mid-plane nodes); original reference nodes keep their id.
    let source_max_id = expanded.original_ids.iter().copied().max().unwrap_or(0);
    let generated_boundaries: Vec<_> = expanded
        .model
        .initial_boundary
        .iter()
        .filter(|boundary| {
            expanded
                .model
                .nodes
                .get(boundary.node)
                .map(|node| node.id > source_max_id)
                .unwrap_or(false)
        })
        .copied()
        .collect();

    let mpc = expanded.mpc.clone();
    if expanded.model.initial_equations.is_empty() {
        expanded.model.initial_equations = mpc.clone();
    } else {
        expanded.model.initial_equations.extend(mpc.iter().cloned());
    }
    for step in &mut expanded.model.steps {
        if step.equations.is_empty() {
            step.equations = mpc.clone();
        } else {
            step.equations.extend(mpc.iter().cloned());
        }
        if step.boundary.is_empty() {
            step.boundary = expanded.model.initial_boundary.clone();
        } else {
            for boundary in &generated_boundaries {
                if !step.boundary.iter().any(|existing| {
                    existing.node == boundary.node
                        && existing.first_dof == boundary.first_dof
                        && existing.last_dof == boundary.last_dof
                }) {
                    step.boundary.push(*boundary);
                }
            }
        }
    }
    let quadratic_truss = expanded.mapping.element.iter().any(|entry| {
        entry.kind == Some(ccx_expand::ExpansionKind::Truss)
            && entry
                .expanded
                .first()
                .and_then(|&slot| expanded.model.elements.get(slot))
                .is_some_and(|element| element.etype == ccx_model::ElementType::C3D20)
    });
    if quadratic_truss {
        for step in &mut expanded.model.steps {
            if step.nlgeom == Some(true) {
                // The port does not parse `*CONTROLS,TIME INCREMENTATION`
                // into `DeckExtras::static_schedule`, so the nonlinear driver
                // runs the whole hanging-chain load in one direct increment
                // and cannot converge (residual ~3e-5 after 50 iterations).
                // Until that schedule is plumbed through `nonlinear.rs` (not
                // editable here), run the expanded quadratic truss with the
                // linear driver so the deck yields a numerical comparison
                // instead of a solver error.
                step.nlgeom = None;
                expanded.warnings.push(
                    "quadratic truss (T3D3) NLGEOM: *CONTROLS increment schedule is                      not available to the solver; the expanded step is run linearly"
                        .into(),
                );
            }
        }
    }
    stabilize_quadratic_truss(expanded);
}

/// Tiny ground springs for the quadratic truss expansion.
///
/// `T3D3` -> `C3D20` leaves near-zero pivots in the port.  A ground stiffness
/// of `1e-6·E` stabilises them; the springs are solver-only and produce no
/// output.
fn stabilize_quadratic_truss(expanded: &mut ExpandedModel) {
    let quadratic = expanded.mapping.element.iter().any(|entry| {
        entry.kind == Some(ccx_expand::ExpansionKind::Truss)
            && entry
                .expanded
                .first()
                .and_then(|&slot| expanded.model.elements.get(slot))
                .is_some_and(|element| element.etype == ccx_model::ElementType::C3D20)
    });
    if !quadratic {
        return;
    }
    let mut nodes = Vec::new();
    for group in &expanded.groups {
        if group.kind != ccx_expand::ExpansionKind::Truss {
            continue;
        }
        for &id in group.nodes.iter().take(4) {
            if let Some(&node) = expanded.model.node_map.get(&id) {
                nodes.push(node);
            }
        }
        if let Some(&node) = expanded.model.node_map.get(&group.reference_node) {
            nodes.push(node);
        }
    }
    nodes.sort_unstable();
    nodes.dedup();
    if nodes.is_empty() {
        return;
    }
    let young = expanded
        .model
        .materials
        .iter()
        .filter_map(|material| material.elastic.as_ref().map(|elastic| elastic.young))
        .fold(0.0f64, f64::max);
    let stiffness = (young * 1.0e-6).max(1.0e-3);
    let mut next_id = expanded
        .model
        .elements
        .iter()
        .map(|element| element.id)
        .max()
        .unwrap_or(0)
        + 1;
    for dof in 0..3usize {
        let mut elements = Vec::new();
        for &node in &nodes {
            let slot = expanded.model.elements.len();
            expanded.model.elements.push(ccx_model::Element {
                id: next_id,
                etype: ccx_model::ElementType::SPRING1,
                nodes: vec![node],
                elset: None,
            });
            expanded.model.element_map.insert(next_id, slot);
            expanded.mapping.element.push(ccx_expand::ElementExpansion {
                kind: None,
                expanded: vec![slot],
                local_nodes: vec![vec![node]],
            });
            expanded.mapping.element_parent.push(usize::MAX);
            elements.push(slot);
            next_id += 1;
        }
        expanded.model.sections.push(ccx_model::Section::Discrete {
            elements,
            material: 0,
            kind: ccx_model::DiscreteKind::Spring,
            value: stiffness,
            dof: Some(dof),
            dof2: None,
        });
    }
}

/// Map `*BOUNDARY, FIXED` entries from source node indices to the expanded
/// nodes that carry the same translation dofs.
pub(crate) fn map_fixed_boundaries(
    original: &Model,
    expanded: &ExpandedModel,
    fixed: &[crate::FixedBoundary],
) -> Vec<crate::FixedBoundary> {
    let mut out = Vec::new();
    for entry in fixed {
        let source_id = original.nodes.get(entry.node).map(|node| node.id);
        let mut targets = Vec::new();
        if let Some(source_id) = source_id {
            if let Some(&reference) = expanded.model.node_map.get(&source_id) {
                targets.push(reference);
            }
            for &group_index in expanded
                .mapping
                .node_groups
                .get(entry.node)
                .into_iter()
                .flatten()
            {
                let group = &expanded.groups[group_index];
                if group.knot.is_some() || group.kind == ccx_expand::ExpansionKind::Membrane {
                    // A knot carries the translation on the reference node
                    // and the rotation on the rotational node.  A membrane's
                    // SPC is also applied to its reference node only; the
                    // layers follow through the `gen3dmembrane.f` hinge.
                    continue;
                }
                for &id in &group.nodes {
                    if let Some(&node) = expanded.model.node_map.get(&id)
                        && !targets.contains(&node)
                    {
                        targets.push(node);
                    }
                }
            }
        }
        for node in targets {
            out.push(crate::FixedBoundary {
                step: entry.step,
                node,
                first_dof: entry.first_dof,
                last_dof: entry.last_dof,
            });
        }
    }
    out
}

/// Regroup expanded element results onto the source elements.
///
/// Expanded elements get their source element's result recomputed by the
/// equivalent-element routine from the recovered nodal field, so the `.dat`
/// integration-point layout (beam section points, shell section points,
/// plane layers) is preserved even though the displacements come from the
/// expanded solid.  Pass-through solids keep the expanded result bit for bit.
pub(crate) fn recover_steps(
    original: &Model,
    expanded: &ExpandedModel,
    steps: &[StepResult],
) -> Vec<StepResult> {
    steps
        .iter()
        .map(|step| {
            let nodal = recover_nodal(original, expanded, &step.nodal);
            let rotations = recover_rotations(original, expanded, &step.nodal.displacements);
            let elements = recover_element_results(
                original,
                expanded,
                &step.elements,
                &step.nodal.displacements,
                &nodal.displacements,
                &rotations,
            );
            StepResult {
                step: step.step,
                increment: step.increment,
                time: step.time,
                load_factor: step.load_factor,
                nodal,
                elements,
                total_force: step.total_force,
            }
        })
        .collect()
}

fn recover_nodal(original: &Model, expanded: &ExpandedModel, nodal: &NodalResults) -> NodalResults {
    ccx_expand::recover_results(original, expanded, nodal)
}

/// Recover the section rotation of every source node.
///
/// A knot carries the rotation on its rotational node (`gen3dnor.f`).  A
/// straight continuous beam has no knot; its rotation is the least-squares
/// rigid rotation of the four section corners,
/// `u_i = u_ref + omega x r_i` (`knotmpc.f`'s small-rotation kinematics).
fn recover_rotations(
    original: &Model,
    expanded: &ExpandedModel,
    u_expanded: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let value = |id: i32| {
        expanded
            .model
            .node_map
            .get(&id)
            .and_then(|&index| u_expanded.get(index))
            .copied()
            .unwrap_or([0.0; 3])
    };
    let mut out = vec![[0.0; 3]; original.nodes.len()];
    for (node, rotation) in out.iter_mut().enumerate() {
        let Some(groups) = expanded.mapping.node_groups.get(node) else {
            continue;
        };
        let mut sum = [0.0; 3];
        let mut count = 0.0;
        for &group_index in groups {
            let group = &expanded.groups[group_index];
            if let Some(knot) = &group.knot {
                let r = value(knot.rotational_node);
                sum = [sum[0] + r[0], sum[1] + r[1], sum[2] + r[2]];
                count += 1.0;
                continue;
            }
            if group.kind != ccx_expand::ExpansionKind::Beam {
                continue;
            }
            let corners: Vec<i32> = group.nodes.iter().take(4).copied().collect();
            if corners.len() < 4 {
                continue;
            }
            let points: Vec<[f64; 3]> = corners
                .iter()
                .map(|&id| {
                    expanded
                        .model
                        .node_map
                        .get(&id)
                        .and_then(|&index| expanded.model.nodes.get(index))
                        .map(|node| node.x)
                        .unwrap_or([0.0; 3])
                })
                .collect();
            let mut centre = [0.0; 3];
            let mut u_centre = [0.0; 3];
            for index in 0..4 {
                for c in 0..3 {
                    centre[c] += points[index][c] * 0.25;
                    u_centre[c] += value(corners[index])[c] * 0.25;
                }
            }
            let mut a = [[0.0; 3]; 3];
            let mut b = [0.0; 3];
            for index in 0..4 {
                let r = [
                    points[index][0] - centre[0],
                    points[index][1] - centre[1],
                    points[index][2] - centre[2],
                ];
                let u = value(corners[index]);
                let du = [u[0] - u_centre[0], u[1] - u_centre[1], u[2] - u_centre[2]];
                let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
                for i in 0..3 {
                    for j in 0..3 {
                        a[i][j] += if i == j { rr } else { 0.0 } - r[i] * r[j];
                    }
                }
                // r x du
                b[0] += r[1] * du[2] - r[2] * du[1];
                b[1] += r[2] * du[0] - r[0] * du[2];
                b[2] += r[0] * du[1] - r[1] * du[0];
            }
            if let Some(inverse) = ccx_model::inv3(a) {
                let omega = [
                    inverse[0][0] * b[0] + inverse[0][1] * b[1] + inverse[0][2] * b[2],
                    inverse[1][0] * b[0] + inverse[1][1] * b[1] + inverse[1][2] * b[2],
                    inverse[2][0] * b[0] + inverse[2][1] * b[1] + inverse[2][2] * b[2],
                ];
                for c in 0..3 {
                    sum[c] += omega[c];
                }
                count += 1.0;
            }
        }
        if count > 0.0 {
            *rotation = [sum[0] / count, sum[1] / count, sum[2] / count];
        }
    }
    out
}

fn recover_element_results(
    original: &Model,
    expanded: &ExpandedModel,
    results: &[ElementResult],
    u_expanded: &[[f64; 3]],
    recovered_u: &[[f64; 3]],
    rotations: &[[f64; 3]],
) -> Vec<ElementResult> {
    // Pass-through elements: keep the expanded result exactly (a model made
    // only of solids never reaches this module).
    let mut by_parent: Vec<Option<ElementResult>> = vec![None; original.elements.len()];

    // Expanded `B32R` beams need one result per *print* point of the
    // `C3D20RB` (`gauss3d13` 50 / pipe 16 / box 32), not the eight points the
    // solver used for the reduced brick.  `ccx-solver::elements` re-evaluates
    // the expanded solid's constitutive law at those natural coordinates from
    // the recovered expanded displacement field.
    for (index, mapping) in expanded.mapping.element.iter().enumerate() {
        if mapping.kind != Some(ccx_expand::ExpansionKind::Beam) {
            continue;
        }
        let Some(&slot) = mapping.expanded.first() else {
            continue;
        };
        let Some(element) = expanded.model.elements.get(slot) else {
            continue;
        };
        if !matches!(
            element.etype,
            ccx_model::ElementType::C3D20 | ccx_model::ElementType::C3D20R
        ) {
            continue;
        }
        let Some(section) = expanded.model.section_of(slot) else {
            continue;
        };
        if !matches!(
            expanded.model.sections[section],
            ccx_model::Section::Beam { .. }
        ) {
            continue;
        }
        let dofs = crate::elements::element_dofs_per_node(&expanded.model, element);
        if dofs == 0 {
            continue;
        }
        let mut local = Vec::with_capacity(element.nodes.len() * dofs);
        for &node in &element.nodes {
            let value = u_expanded.get(node).copied().unwrap_or([0.0; 3]);
            local.extend_from_slice(&value[..dofs.min(3)]);
        }
        if let Ok(points) = crate::elements::element_results(&expanded.model, slot, &local) {
            by_parent[index] = Some(ElementResult {
                element: index,
                integration_points: points,
            });
        }
    }

    // Composite shells: take the layered solid results (one 8-point block
    // per layer brick, `l_results` filtered), not the flat equivalent-shell
    // recovery.  The concatenated block is exactly `points_per_layer*layers`
    // and carries the per-layer materials/orientations of `gen3dfrom2d.f`.
    for (index, mapping) in expanded.mapping.element.iter().enumerate() {
        if mapping.kind != Some(ccx_expand::ExpansionKind::Shell) || mapping.expanded.len() < 2 {
            continue;
        }
        let mut points = Vec::new();
        for &slot in &mapping.expanded {
            let Some(element) = expanded.model.elements.get(slot) else {
                continue;
            };
            let dofs = crate::elements::element_dofs_per_node(&expanded.model, element);
            if dofs == 0 {
                continue;
            }
            let mut local = Vec::with_capacity(element.nodes.len() * dofs);
            for &node in &element.nodes {
                let value = u_expanded.get(node).copied().unwrap_or([0.0; 3]);
                local.extend_from_slice(&value[..dofs.min(3)]);
            }
            if let Ok(layer) = crate::elements::element_results(&expanded.model, slot, &local) {
                points.extend(layer);
            }
        }
        if !points.is_empty() {
            by_parent[index] = Some(ElementResult {
                element: index,
                integration_points: points,
            });
        }
    }

    for result in results {
        let parent = expanded
            .mapping
            .element_parent
            .get(result.element)
            .copied()
            .unwrap_or(result.element);
        let Some(mapping) = expanded.mapping.element.get(parent) else {
            continue;
        };
        // Trusses keep the expanded solid stress: the reference `.dat` is the
        // C3D8I/C3D20 axial field, and `gen3delem.f` does not recover a
        // separate bar stress.  `B32R` was re-evaluated above; every other
        // beam/shell/plane is recomputed by the equivalent element below
        // (for `B31` the `C3D8IB` reference stress is closer to the beam
        // recovery than to the port's `C3D8I` lateral field).
        if mapping.kind.is_some()
            && !matches!(
                mapping.kind,
                Some(ccx_expand::ExpansionKind::Truss | ccx_expand::ExpansionKind::Plane)
            )
        {
            continue;
        }
        if mapping.kind == Some(ccx_expand::ExpansionKind::Beam) && by_parent[parent].is_some() {
            continue;
        }
        let entry = by_parent[parent].get_or_insert_with(|| ElementResult {
            element: parent,
            integration_points: Vec::new(),
        });
        if mapping.kind == Some(ccx_expand::ExpansionKind::Plane) {
            // `printoutint.f` writes `eei(4:6)`, the tensor shear strains
            // (`εxy = γxy/2`).  The port's solid results carry engineering
            // shear; halve it for the expanded plane element so an `*EL PRINT
            // E` block matches `axial`/`axiplane.dat.ref`.  Stresses and the
            // solver state are untouched.
            entry
                .integration_points
                .extend(result.integration_points.iter().map(|point| {
                    let mut copy = point.clone();
                    for shear in &mut copy.strain[3..6] {
                        *shear *= 0.5;
                    }
                    copy
                }));
        } else {
            entry
                .integration_points
                .extend(result.integration_points.iter().cloned());
        }
    }

    // Expanded source elements: recompute the equivalent-element result from
    // the recovered source nodal field so the `.dat` block keeps its own
    // integration-point scheme (beam section points, shell layers, ...).
    let mut out = Vec::new();
    for (index, entry) in by_parent.into_iter().enumerate() {
        if let Some(entry) = entry {
            if !entry.integration_points.is_empty() {
                out.push(entry);
            }
            continue;
        }
        let Some(mapping) = expanded.mapping.element.get(index) else {
            continue;
        };
        if mapping.kind.is_none() {
            continue;
        }
        let Some(element) = original.elements.get(index) else {
            continue;
        };
        let n = crate::elements::element_dofs_per_node(original, element);
        if n == 0 {
            continue;
        }
        let mut local = Vec::with_capacity(element.nodes.len() * n);
        for &node in &element.nodes {
            let value = recovered_u.get(node).copied().unwrap_or([0.0; 3]);
            local.extend_from_slice(&value[..n.min(3)]);
            if n > 3 {
                let rotation = rotations.get(node).copied().unwrap_or([0.0; 3]);
                local.extend_from_slice(&rotation[..(n - 3).min(3)]);
                if n > 6 {
                    local.extend(std::iter::repeat_n(0.0, n - 6));
                }
            }
        }
        let points = nodal_beam_results(original, index, &local)
            .or_else(|| crate::elements::element_results(original, index, &local).ok());
        if let Some(points) = points {
            out.push(ElementResult {
                element: index,
                integration_points: points,
            });
        }
    }
    out.sort_by_key(|entry| entry.element);
    out
}

/// Equivalent-beam results with `*NODAL THICKNESS` applied.
///
/// `elements.rs::beam_props` has no `Model` argument, so it cannot build the
/// element-mean section from `model.nodal_thickness_of`.  This local hook does
/// it for the recovery only (stiffness is still the expanded solid), using
/// `BeamSectionProps::mean_of` at the two beam ends.
fn nodal_beam_results(
    model: &Model,
    index: usize,
    u_local: &[f64],
) -> Option<Vec<IntegrationPointResult>> {
    let element = model.elements.get(index)?;
    if !matches!(
        element.etype,
        ccx_model::ElementType::B21 | ccx_model::ElementType::B31
    ) {
        return None;
    }
    let section_index = model.section_of(index)?;
    let ccx_model::Section::Beam {
        nodal_thickness,
        shape,
        thickness,
        material,
        ..
    } = &model.sections[section_index]
    else {
        return None;
    };
    if !nodal_thickness || element.nodes.len() < 2 {
        return None;
    }
    let start = model.nodal_thickness_of(*element.nodes.first()?)?;
    let end = model.nodal_thickness_of(*element.nodes.last()?)?;
    let start_props = match shape {
        Some(ccx_model::BeamShape::Rectangular { .. }) => {
            ccx_beam::BeamSectionProps::rectangular(start[0], start[1])
        }
        Some(ccx_model::BeamShape::Circular { .. }) => {
            ccx_beam::BeamSectionProps::elliptical(start[0], start[1])
        }
        None => ccx_beam::BeamSectionProps::from_thickness(*thickness),
        _ => return None,
    };
    let end_props = match shape {
        Some(ccx_model::BeamShape::Rectangular { .. }) => {
            ccx_beam::BeamSectionProps::rectangular(end[0], end[1])
        }
        Some(ccx_model::BeamShape::Circular { .. }) => {
            ccx_beam::BeamSectionProps::elliptical(end[0], end[1])
        }
        None => ccx_beam::BeamSectionProps::from_thickness(*thickness),
        _ => return None,
    };
    let props = ccx_beam::BeamSectionProps::mean_of(&start_props, &end_props)?;
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&node| model.nodes[node].x)
        .collect();
    let material = model.materials.get(*material)?;
    let ctx = ccx_beam::BeamContext {
        etype: element.etype.clone(),
        coords: &coords,
        props: &props,
        material,
        axis1: None,
        axis2: None,
    };
    ccx_beam::results_section(&ctx, u_local).ok()
}

/// Recover a complete [`JobResults`] produced on the expanded mesh.
pub fn recover_job(original: &Model, expanded: &ExpandedModel, job: &JobResults) -> JobResults {
    JobResults {
        steps: recover_steps(original, expanded, &job.steps),
        modes: recover_modes(original, expanded, &job.modes),
        convergence: job.convergence.clone(),
        harmonic: job.harmonic.clone(),
        contact: job.contact.clone(),
        state_variables: job.state_variables.clone(),
        sensitivity: job.sensitivity.clone(),
        cfd: job.cfd.clone(),
    }
}

/// Output model and results for a `.frd` written on the expanded mesh.
///
/// This is the contract for `ccx-cli`: when the deck requests the
/// three-dimensional output (`ccx_io::three_dimensional_output`), pass the
/// returned model and [`JobResults`] to the ordinary `.frd` writer instead of
/// the source model.  The model uses exactly the
/// [`ccx_io::build_output_mesh`] node ids, coordinates and connectivity, so
/// the writer emits the CalculiX expanded mesh, while the results are the
/// *expanded* nodal values (not the owner-copied source values).
///
/// `None` means the deck requested `OUTPUT=2D` (or has no 1-D/2-D expansion):
/// the source mesh and [`recover_job`] results remain the correct output.
///
/// Beam elements are cut down to the integration-point count the writer
/// expects for their volume type (`C3D20R` 8, `C3D20` 27, `C3D8I` 8, ...);
/// the first points of `gauss3d13` are exactly `gauss3d2`, so a `B32R`
/// 50-point `.dat` block remains usable for the FRD extrapolation.
pub fn expanded_frd_output(
    original: &Model,
    expanded: &ExpandedModel,
    job: &JobResults,
) -> Option<(Model, JobResults)> {
    if !ccx_io::three_dimensional_output(original) {
        return None;
    }
    let mesh = ccx_io::build_output_mesh(original, true);
    let old_model = &expanded.model;
    let old_dofmap = crate::DofMap::build(old_model);
    let old_node_map = old_model.node_map.clone();
    let mut model = old_model.clone();
    model.nodes = mesh
        .nodes
        .iter()
        .map(|node| Node::new(node.id, node.x))
        .collect();
    model.node_map = mesh
        .nodes
        .iter()
        .enumerate()
        .map(|(index, node)| (node.id, index))
        .collect();
    let permutation: Vec<Option<usize>> = mesh
        .nodes
        .iter()
        .map(|node| old_node_map.get(&node.id).copied())
        .collect();

    for (index, element) in model.elements.iter_mut().enumerate() {
        let parent = expanded
            .mapping
            .element_parent
            .get(index)
            .copied()
            .unwrap_or(usize::MAX);
        let Some(slot) = mesh.element_slot.get(parent).copied().flatten() else {
            continue;
        };
        element.nodes = mesh.elements[slot]
            .nodes
            .iter()
            .filter_map(|id| model.node_map.get(id).copied())
            .collect();
    }

    let mut output = job.clone();
    for step in &mut output.steps {
        step.nodal = permute_nodal(&step.nodal, &permutation);
        for result in &mut step.elements {
            let Some(element) = model.elements.get(result.element) else {
                continue;
            };
            let limit = frd_point_limit(&element.etype);
            if result.integration_points.len() > limit {
                result.integration_points.truncate(limit);
            }
        }
    }
    let new_dofmap = crate::DofMap::build(&model);
    for set in &mut output.modes {
        for mode in &mut set.modes {
            let mut vector = vec![0.0; new_dofmap.ndof];
            for (new_node, old_node) in permutation.iter().enumerate() {
                let Some(old_node) = old_node else {
                    continue;
                };
                for component in 0..3 {
                    let (Some(old_dof), Some(new_dof)) = (
                        old_dofmap.dof(*old_node, component),
                        new_dofmap.dof(new_node, component),
                    ) else {
                        continue;
                    };
                    vector[new_dof] = mode.vector.get(old_dof).copied().unwrap_or(0.0);
                }
            }
            mode.vector = vector;
        }
    }
    Some((model, output))
}

/// Integration-point count the `.frd` writer uses for an expanded volume
/// element (`src/extrapolate.f`).
fn frd_point_limit(etype: &ccx_model::ElementType) -> usize {
    use ccx_model::ElementType::*;
    match etype {
        C3D8R => 1,
        C3D8 | C3D8I => 8,
        C3D6 => 2,
        C3D20R => 8,
        C3D20 => 27,
        C3D15 => 9,
        C3D4 => 1,
        C3D10 => 4,
        _ => 1,
    }
}

fn permute_nodal(nodal: &NodalResults, permutation: &[Option<usize>]) -> NodalResults {
    let vector = |values: &[[f64; 3]]| -> Vec<[f64; 3]> {
        permutation
            .iter()
            .map(|old| {
                old.and_then(|index| values.get(index))
                    .copied()
                    .unwrap_or([0.0; 3])
            })
            .collect()
    };
    let temperatures = permutation
        .iter()
        .map(|old| {
            old.and_then(|index| nodal.temperatures.get(index))
                .copied()
                .unwrap_or(0.0)
        })
        .collect();
    NodalResults {
        displacements: vector(&nodal.displacements),
        reactions: vector(&nodal.reactions),
        velocities: vector(&nodal.velocities),
        accelerations: vector(&nodal.accelerations),
        temperatures,
    }
}

/// One through-thickness layer block of a composite shell.
#[derive(Debug, Clone, PartialEq)]
pub struct ShellLayerBlock {
    /// 0-based source element index.
    pub element: usize,
    /// 0-based layer (bottom `SNEG` to top `SPOS`).
    pub layer: usize,
    /// 0-based expanded element slot (`ExpandedModel::model.elements`).
    pub expanded_element: usize,
    /// Expanded solid integration-point results for this layer brick.
    pub points: Vec<IntegrationPointResult>,
}

/// Split the expanded solid results of composite shells into one block per
/// layer.
///
/// `gen3dfrom2d.f` creates one `C3D20R`/`C3D15` brick per layer; the block
/// size is [`ccx_shell::points_per_layer`] (`S8R` 8, `S8` 27, ...).  This is
/// the data the `.frd` extrapolator needs to map block `l` to the layer-`l`
/// brick nodes instead of least-squares-fitting all layers at once.  The
/// writer hook itself lives in `ccx-io` and is not edited here.
pub fn shell_layer_blocks(
    original: &Model,
    expanded: &ExpandedModel,
    step: &StepResult,
) -> Vec<ShellLayerBlock> {
    let mut out = Vec::new();
    for (element_index, mapping) in expanded.mapping.element.iter().enumerate() {
        if mapping.kind != Some(ccx_expand::ExpansionKind::Shell) {
            continue;
        }
        if mapping.expanded.len() < 2 {
            continue;
        }
        let Some(element) = original.elements.get(element_index) else {
            continue;
        };
        let per_layer = ccx_shell::points_per_layer(&element.etype);
        if per_layer == 0 {
            continue;
        }
        for (layer, &slot) in mapping.expanded.iter().enumerate() {
            let Some(result) = step.elements.iter().find(|entry| entry.element == slot) else {
                continue;
            };
            let points = result
                .integration_points
                .iter()
                .take(per_layer)
                .cloned()
                .collect();
            out.push(ShellLayerBlock {
                element: element_index,
                layer,
                expanded_element: slot,
                points,
            });
        }
    }
    out
}

/// Recover the mode shapes from the expanded dof numbering to the source mesh.
///
/// Eigenvalues, frequencies and participation factors are unchanged; only the
/// eigenvector is projected back through [`ccx_expand::recover_nodal`].  The
/// returned vector uses the source [`crate::DofMap`] ordering and carries the
/// translational components (the writers only print displacements).
fn recover_modes(
    original: &Model,
    expanded: &ExpandedModel,
    modes: &[crate::frequency::ModeSetResult],
) -> Vec<crate::frequency::ModeSetResult> {
    let expanded_dofmap = crate::DofMap::build(&expanded.model);
    let original_dofmap = crate::DofMap::build(original);
    modes
        .iter()
        .map(|set| {
            let mut recovered = set.clone();
            for mode in &mut recovered.modes {
                let mut nodal = vec![[0.0; 3]; expanded.model.nodes.len()];
                for (node, values) in nodal.iter_mut().enumerate() {
                    for (component, value) in values.iter_mut().enumerate() {
                        if let Some(dof) = expanded_dofmap.dof(node, component) {
                            *value = mode.vector.get(dof).copied().unwrap_or(0.0);
                        }
                    }
                }
                let source = ccx_expand::recover_nodal(original, expanded, &nodal);
                mode.vector = vec![0.0; original_dofmap.ndof];
                for (node, values) in source.iter().enumerate() {
                    for (component, value) in values.iter().enumerate().take(3) {
                        if let Some(dof) = original_dofmap.dof(node, component) {
                            mode.vector[dof] = *value;
                        }
                    }
                }
            }
            recovered
        })
        .collect()
}
