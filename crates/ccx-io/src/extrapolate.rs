//! Extrapolation of integration-point results to the nodes.
//!
//! # Scheme
//!
//! [`Extrapolation::NodalAverage`] reproduces the scheme of CalculiX
//! `src/extrapolate.f`: for every element the integration-point values are
//! combined with a fixed extrapolation matrix, the resulting element-node
//! values are summed into the nodes, and finally divided by the number of
//! contributing elements (`extrapolate.f` lines 1056-1065).
//!
//! The matrices are the ones hard-coded in `extrapolate.f`:
//!
//! | element(s) | integration points | matrix | corner/midside handling |
//! |---|---|---|---|
//! | `C3D4`, `C3D8R` | 1 | constant | constant |
//! | `C3D6` | 2 (`gauss3d7`) | `a2` | all six nodes |
//! | `C3D8`, `C3D8I` | 8 (`gauss3d2`) | `a8` | all eight nodes |
//! | `C3D10` | 4 (`gauss3d5`) | `a4` | corners + midside average (`nonei10`) |
//! | `C3D15` | 9 (`gauss3d8`) | `a9` | corners + midside average (`nonei15`) |
//! | `C3D20R` | 8 (`gauss3d2`) | `a8` | corners + midside average (`nonei20`) |
//! | `C3D20` | 27 (`gauss3d3`) | `a27` | all twenty nodes |
//!
//! The midside values are always the arithmetic mean of the two adjacent
//! corner values (`extrapolate.f` lines 973-1020).
//!
//! Two dimensional elements use the direct 2-D analogue of that scheme:
//! bilinear extrapolation from the 2x2 Gauss rule for quads, biquadratic
//! least-squares recovery from the 3x3 rule for `CPS8`/`CPE8`, quadratic
//! recovery from the seven-point triangle rule for `CPS6`/`CPE6`, and the
//! constant value for the reduced/linear variants. CalculiX itself expands
//! 2-D elements to three dimensions (`gen3delem.f`) before extrapolating; the
//! two dimensional matrices are therefore the reduced form of the same
//! trilinear polynomial and differ from CalculiX only where it uses the
//! through-thickness direction. This deviation is documented and tested.
//!
//! Averaging across elements does **not** look at the material or section:
//! CalculiX sums every contribution and divides by the number of
//! contributions, so a node shared by two materials receives the arithmetic
//! mean of both sides. There is no material-jump tolerance in
//! `extrapolate.f`; [`Extrapolation::NodalAverage`] reproduces exactly that
//! behaviour (see the `material_interface_averages_blindly` test).
//!
//! # Alternative methods
//!
//! * [`Extrapolation::IntegrationPoints`] performs no polynomial
//!   extrapolation: every element node takes the value of the nearest
//!   integration point of its element (the raw point values are then averaged
//!   across elements like above).
//! * [`Extrapolation::NodalPatch`] fits a linear polynomial in the *global*
//!   coordinates to the integration-point values of each element (least
//!   squares, dropping constant coordinate directions) and evaluates it at
//!   the element nodes before averaging. CalculiX has no such method; it is a
//!   port extension provided for smoothing.

use ccx_fem::{quad, quadrature, shape::ShapeKind, tri};
use ccx_model::{
    ElementFamily, ElementResult, ElementType, Model, ModelIndex, Section, StepResult,
};

use crate::error::IoError;

/// Extrapolation method used by [`nodal_stress`] and [`crate::write_frd_nodal`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Extrapolation {
    /// Take the nearest integration-point value (no polynomial extrapolation).
    IntegrationPoints,
    /// CalculiX scheme: per-element extrapolation, arithmetic nodal mean.
    #[default]
    NodalAverage,
    /// Per-element least-squares linear patch in global coordinates.
    NodalPatch,
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Nodal stresses, one `[xx, yy, zz, xy, xz, yz]` entry per model node.
///
/// The component order is the [`ccx_model::IntegrationPointResult`] order
/// (not the FRD order). Nodes without any contributing element result are
/// zero. Elements without integration-point results simply do not contribute.
pub fn nodal_stress(
    model: &Model,
    result: &StepResult,
    method: Extrapolation,
) -> Result<Vec<[f64; 6]>, IoError> {
    let values = nodal_tensor(model, result, method, |point| point.stress)?;
    Ok(values
        .into_iter()
        .map(|value| [value[0], value[1], value[2], value[3], value[4], value[5]])
        .collect())
}

/// Nodal total strains, in the [`ccx_model::IntegrationPointResult`] order.
///
/// Same extrapolation as [`nodal_stress`]; used for the `TOSTRAIN` FRD block
/// (`src/frd.c`, `filab(4) == "E"`).
pub fn nodal_strain(
    model: &Model,
    result: &StepResult,
    method: Extrapolation,
) -> Result<Vec<[f64; 6]>, IoError> {
    let values = nodal_tensor(model, result, method, |point| point.strain)?;
    Ok(values
        .into_iter()
        .map(|value| [value[0], value[1], value[2], value[3], value[4], value[5]])
        .collect())
}

/// Nodal internal energy density (`ENER` FRD block).
///
/// `src/extrapolate.f` extrapolates `ener` like the stresses; the port uses
/// the same scheme on [`ccx_model::IntegrationPointResult::energy`].
pub fn nodal_energy(
    model: &Model,
    result: &StepResult,
    method: Extrapolation,
) -> Result<Vec<f64>, IoError> {
    let values = nodal_tensor(model, result, method, |point| {
        [point.energy, 0.0, 0.0, 0.0, 0.0, 0.0]
    })?;
    Ok(values.into_iter().map(|value| value[0]).collect())
}

/// Nodal stress on the `.frd` output mesh.
///
/// In three-dimensional output mode every source node feeds the expanded
/// nodes of its normal group (`src/extrapolate.f` writes the extrapolated
/// value into `kon(indexe+j)`, i.e. the expanded connectivity), so two
/// elements that share an original node but not its expanded copy are *not*
/// averaged.  In compact (`OUTPUT=2D`) mode the groups are one-to-one and this
/// reduces to [`nodal_stress`].
///
/// Beams, trusses and shells are special: their integration points are axial
/// stations × section points (or bottom/top surfaces), not source-node
/// values.  For these elements the expanded-node values are recovered by a
/// linear 3-D patch through the integration-point coordinates, which restores
/// the through-thickness variation of the expanded brick.  If the patch is
/// rank deficient (for example a truss with a single point) the constant
/// source-node scheme is used.
pub fn nodal_stress_on_mesh(
    model: &Model,
    result: &StepResult,
    mesh: &crate::expand::OutputMesh,
    method: Extrapolation,
) -> Result<Vec<[f64; 6]>, IoError> {
    nodal_field_on_mesh(model, result, mesh, method, |point| point.stress)
}

/// Nodal total strain on the `.frd` output mesh (see
/// [`nodal_stress_on_mesh`]).
pub fn nodal_strain_on_mesh(
    model: &Model,
    result: &StepResult,
    mesh: &crate::expand::OutputMesh,
    method: Extrapolation,
) -> Result<Vec<[f64; 6]>, IoError> {
    nodal_field_on_mesh(model, result, mesh, method, |point| point.strain)
}

/// Nodal energy density on the `.frd` output mesh.
pub fn nodal_energy_on_mesh(
    model: &Model,
    result: &StepResult,
    mesh: &crate::expand::OutputMesh,
    method: Extrapolation,
) -> Result<Vec<f64>, IoError> {
    let values = nodal_field_on_mesh(model, result, mesh, method, |point| {
        [point.energy, 0.0, 0.0, 0.0, 0.0, 0.0]
    })?;
    Ok(values.into_iter().map(|value| value[0]).collect())
}

/// Extrapolate a six-component field to the nodes of the output mesh.
pub fn nodal_field_on_mesh(
    model: &Model,
    result: &StepResult,
    mesh: &crate::expand::OutputMesh,
    method: Extrapolation,
    value: impl Fn(&ccx_model::IntegrationPointResult) -> [f64; 6],
) -> Result<Vec<[f64; 6]>, IoError> {
    if model.nodes.is_empty() || model.elements.is_empty() {
        return Err(IoError::EmptyModel);
    }
    let tables = ModelIndex::build(model);
    let mut sums = vec![[0.0; 6]; mesh.nodes.len()];
    let mut counts = vec![0usize; mesh.nodes.len()];

    for element_result in &result.elements {
        let Some(Some(slot)) = mesh.element_slot.get(element_result.element) else {
            continue;
        };
        if element_result.integration_points.is_empty() {
            continue;
        }
        let element = &model.elements[element_result.element];
        // Beams, trusses and shells are solved with their section/through-
        // thickness integration points but written as expanded bricks.  The
        // expanded nodes are not at the source nodes, so the regular
        // source-node extrapolation would average the whole section.  Build
        // the expanded-node values directly from the integration-point
        // coordinates instead, reproducing the through-thickness variation of
        // the expanded solid (`src/extrapolate.f` on the `gen3delem` grid).
        let expanded = mesh
            .groups
            .get(element_result.element)
            .is_some_and(|groups| groups.iter().any(|group| group.count > 1));
        if expanded
            && matches!(
                element.etype.family(),
                ElementFamily::Beam
                    | ElementFamily::Shell
                    | ElementFamily::Truss
                    | ElementFamily::PlaneStress
                    | ElementFamily::PlaneStrain
                    | ElementFamily::Axisymmetric
                    | ElementFamily::Membrane
            )
            && method != Extrapolation::IntegrationPoints
        {
            // Composite shell: `ccx-shell` repeats its per-layer result block
            // (8 points for S8R, 27 for S8, ...) from the bottom layer up.
            // Each block belongs to the brick of that layer, exactly as
            // `gen3dfrom2d.f`/`extrapolate.f` sees them.
            if element.etype.family() == ElementFamily::Shell
                && let Some(Section::Shell { layers, .. }) =
                    tables.section(model, element_result.element)
                && layers.len() > 1
            {
                let per_layer = ccx_shell::points_per_layer(&element.etype);
                if per_layer > 0
                    && element_result.integration_points.len() == per_layer * layers.len()
                {
                    let expanded_layers: Vec<&crate::expand::OutElement> = mesh
                        .elements
                        .iter()
                        .filter(|expanded| expanded.source == element_result.element)
                        .collect();
                    if expanded_layers.len() == layers.len() {
                        let mut contributions: Vec<(i32, [f64; 6])> = Vec::new();
                        let mut complete = true;
                        for (layer, expanded) in expanded_layers.iter().enumerate() {
                            let chunk = &element_result.integration_points
                                [layer * per_layer..(layer + 1) * per_layer];
                            let node_coords: Vec<[f64; 3]> = expanded
                                .nodes
                                .iter()
                                .filter_map(|id| mesh.slot_of(*id))
                                .map(|slot| mesh.nodes[slot].x)
                                .collect();
                            let weights = expanded_continuum_weights(
                                expanded.code,
                                expanded.nodes.len(),
                                chunk.len(),
                            )
                            .or_else(|| {
                                let points: Vec<[f64; 3]> =
                                    chunk.iter().map(|point| point.point).collect();
                                patch_weights(&points, &node_coords)
                            });
                            let Some(weights) = weights else {
                                complete = false;
                                break;
                            };
                            let values =
                                apply_weights(&weights, chunk, expanded.nodes.len(), &value);
                            contributions.extend(expanded.nodes.iter().copied().zip(values));
                        }
                        if complete {
                            for (id, node_value) in contributions {
                                let Some(node_slot) = mesh.slot_of(id) else {
                                    continue;
                                };
                                let sum = &mut sums[node_slot];
                                for c in 0..6 {
                                    sum[c] += node_value[c];
                                }
                                counts[node_slot] += 1;
                            }
                            continue;
                        }
                    }
                }
            }
            // Expanded plane/axisymmetric/membrane elements are real solids
            // in the result set (the solver returns the 8/27-point C3D* rule).
            // Use the exact `extrapolate.f` matrix of that solid, permuted to
            // the FRD connectivity order.
            if matches!(
                element.etype.family(),
                ElementFamily::PlaneStress
                    | ElementFamily::PlaneStrain
                    | ElementFamily::Axisymmetric
                    | ElementFamily::Membrane
            ) && let Some(output) = mesh.elements.get(*slot)
                && let Some(weights) = expanded_continuum_weights(
                    output.code,
                    output.nodes.len(),
                    element_result.integration_points.len(),
                )
                && output.nodes.len() == weights.len()
            {
                let values = apply_weights(
                    &weights,
                    &element_result.integration_points,
                    output.nodes.len(),
                    &value,
                );
                for (id, node_value) in output.nodes.iter().zip(&values) {
                    let Some(node_slot) = mesh.slot_of(*id) else {
                        continue;
                    };
                    let sum = &mut sums[node_slot];
                    for c in 0..6 {
                        sum[c] += node_value[c];
                    }
                    counts[node_slot] += 1;
                }
                continue;
            }
            // A composite shell has several expanded bricks but only the
            // first is recorded in `element_slot`; collect the nodes of every
            // expanded element generated from this source element.
            let mut ids: Vec<i32> = mesh
                .elements
                .iter()
                .filter(|expanded| expanded.source == element_result.element)
                .flat_map(|expanded| expanded.nodes.iter().copied())
                .collect();
            ids.sort_unstable();
            ids.dedup();
            let coords: Vec<[f64; 3]> = ids
                .iter()
                .filter_map(|id| mesh.slot_of(*id))
                .map(|slot| mesh.nodes[slot].x)
                .collect();
            let point_coords: Vec<[f64; 3]> = element_result
                .integration_points
                .iter()
                .map(|point| point.point)
                .collect();
            if coords.len() == ids.len()
                && let Some(weights) = patch_weights(&point_coords, &coords)
            {
                let values = apply_weights(
                    &weights,
                    &element_result.integration_points,
                    ids.len(),
                    &value,
                );
                for (id, node_value) in ids.iter().zip(&values) {
                    let Some(node_slot) = mesh.slot_of(*id) else {
                        continue;
                    };
                    let sum = &mut sums[node_slot];
                    for c in 0..6 {
                        sum[c] += node_value[c];
                    }
                    counts[node_slot] += 1;
                }
                continue;
            }
        }
        let values = element_node_field(model, element_result, method, &value)?;
        for (local, group) in mesh
            .groups
            .get(element_result.element)
            .map(Vec::as_slice)
            .unwrap_or_default()
            .iter()
            .enumerate()
        {
            let node_value = values.get(local).copied().unwrap_or([0.0; 6]);
            for k in 0..group.count {
                let id = group.base + k as i32;
                let Some(node_slot) = mesh.slot_of(id) else {
                    continue;
                };
                let sum = &mut sums[node_slot];
                for c in 0..6 {
                    sum[c] += node_value[c];
                }
                counts[node_slot] += 1;
            }
        }
        let _ = slot;
    }

    Ok(sums
        .iter()
        .zip(&counts)
        .map(|(sum, &count)| {
            if count == 0 {
                [0.0; 6]
            } else {
                let inv = 1.0 / count as f64;
                sum.map(|v| v * inv)
            }
        })
        .collect())
}

/// Extrapolate a six-component integration-point field to the nodes,
/// averaging across the elements that share a node.
fn nodal_tensor(
    model: &Model,
    result: &StepResult,
    method: Extrapolation,
    value: impl Fn(&ccx_model::IntegrationPointResult) -> [f64; 6],
) -> Result<Vec<[f64; 6]>, IoError> {
    if model.nodes.is_empty() || model.elements.is_empty() {
        return Err(IoError::EmptyModel);
    }
    let mut sums = vec![[0.0; 6]; model.nodes.len()];
    let mut counts = vec![0usize; model.nodes.len()];

    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            return Err(IoError::UnknownElement {
                element: element_result.element,
                count: model.elements.len(),
            });
        };
        if element_result.integration_points.is_empty() {
            continue;
        }
        let values = element_node_field(model, element_result, method, &value)?;
        for (local, &node) in element.nodes.iter().enumerate() {
            let Some(slot) = sums.get_mut(node) else {
                return Err(IoError::UnknownNode {
                    element: element_result.element,
                    etype: element.etype.name().to_string(),
                    node,
                    count: model.nodes.len(),
                });
            };
            let weight = values.get(local).copied().unwrap_or([0.0; 6]);
            for c in 0..6 {
                slot[c] += weight[c];
            }
            counts[node] += 1;
        }
    }

    Ok(sums
        .iter()
        .zip(&counts)
        .map(|(sum, &count)| {
            if count == 0 {
                [0.0; 6]
            } else {
                let inv = 1.0 / count as f64;
                sum.map(|v| v * inv)
            }
        })
        .collect())
}

/// Nodal values for the requested result `keys`, one entry per model node.
///
/// The inner vectors hold the components of every requested key concatenated
/// in the given order:
///
/// * `"U"` — three displacement components,
/// * `"RF"` — three reaction-force components,
/// * `"T"` — one temperature,
/// * `"S"` — six extrapolated stress components ([`Extrapolation::NodalAverage`]).
///
/// Components outside the model dimension stay zero, matching the `.frd`
/// writer (which always writes three displacement components).
pub fn nodal_field(
    model: &Model,
    result: &StepResult,
    keys: &[&str],
) -> Result<Vec<Vec<f64>>, IoError> {
    if model.nodes.is_empty() || model.elements.is_empty() {
        return Err(IoError::EmptyModel);
    }
    let n = model.nodes.len();
    // Resolve every key once; this also validates the request before any
    // expensive extrapolation is performed.
    let mut resolved: Vec<ResolvedField> = Vec::with_capacity(keys.len());
    for key in keys {
        resolved.push(match key.to_ascii_uppercase().as_str() {
            "U" => ResolvedField::Nodal(&result.nodal.displacements, 3),
            "RF" => ResolvedField::Nodal(&result.nodal.reactions, 3),
            "T" | "NT" => ResolvedField::Scalar(&result.nodal.temperatures),
            "S" => {
                let stress = nodal_stress(model, result, Extrapolation::NodalAverage)?;
                ResolvedField::Stress(stress)
            }
            _ => return Err(IoError::UnknownField((*key).to_string())),
        });
    }

    let mut out = vec![Vec::new(); n];
    for field in resolved {
        match field {
            ResolvedField::Nodal(values, components) => {
                if values.len() < n {
                    return Err(IoError::ResultLength {
                        expected: n,
                        got: values.len(),
                    });
                }
                for (node, entry) in out.iter_mut().enumerate() {
                    entry.extend_from_slice(&values[node][..components]);
                }
            }
            ResolvedField::Scalar(values) => {
                if values.len() < n {
                    return Err(IoError::ResultLength {
                        expected: n,
                        got: values.len(),
                    });
                }
                for (node, entry) in out.iter_mut().enumerate() {
                    entry.push(values[node]);
                }
            }
            ResolvedField::Stress(values) => {
                for (node, entry) in out.iter_mut().enumerate() {
                    entry.extend_from_slice(&values[node]);
                }
            }
        }
    }
    Ok(out)
}

enum ResolvedField<'a> {
    Nodal(&'a [[f64; 3]], usize),
    Scalar(&'a [f64]),
    Stress(Vec<[f64; 6]>),
}

// ---------------------------------------------------------------------------
// Per-element transfer
// ---------------------------------------------------------------------------

/// Per-element transfer of an arbitrary six-component integration-point
/// field to the element nodes.
fn element_node_field(
    model: &Model,
    element_result: &ElementResult,
    method: Extrapolation,
    value: &impl Fn(&ccx_model::IntegrationPointResult) -> [f64; 6],
) -> Result<Vec<[f64; 6]>, IoError> {
    let element = &model.elements[element_result.element];
    let nnode = element.nodes.len();
    let points = &element_result.integration_points;

    if matches!(element.etype, ElementType::Unsupported(_)) {
        return Err(IoError::UnsupportedElement {
            element: element_result.element,
            etype: element.etype.name().to_string(),
        });
    }

    match method {
        Extrapolation::NodalAverage => {
            let weights = weights(&element.etype, points.len()).map_err(|expected| {
                IoError::IntegrationPointCount {
                    element: element_result.element,
                    etype: element.etype.name().to_string(),
                    expected,
                    got: points.len(),
                }
            })?;
            Ok(apply_weights(&weights, points, nnode, value))
        }
        Extrapolation::IntegrationPoints => Ok(nearest_point_values(model, element_result, value)),
        Extrapolation::NodalPatch => {
            let node_points: Vec<[f64; 3]> = element
                .nodes
                .iter()
                .map(|&node| model.nodes[node].x)
                .collect();
            let point_coords: Vec<[f64; 3]> = points.iter().map(|p| p.point).collect();
            match patch_weights(&point_coords, &node_points) {
                Some(weights) => Ok(apply_weights(&weights, points, nnode, value)),
                // A patch needs at least four independent directions; fall
                // back to the CalculiX scheme instead of failing.
                None => {
                    let weights = weights(&element.etype, points.len()).map_err(|expected| {
                        IoError::IntegrationPointCount {
                            element: element_result.element,
                            etype: element.etype.name().to_string(),
                            expected,
                            got: points.len(),
                        }
                    })?;
                    Ok(apply_weights(&weights, points, nnode, value))
                }
            }
        }
    }
}

/// Apply an `nnode x npoints` weight matrix to the integration-point values.
fn apply_weights(
    weights: &[Vec<f64>],
    points: &[ccx_model::IntegrationPointResult],
    nnode: usize,
    value: &impl Fn(&ccx_model::IntegrationPointResult) -> [f64; 6],
) -> Vec<[f64; 6]> {
    let mut out = vec![[0.0; 6]; nnode];
    for (node, row) in weights.iter().enumerate() {
        let Some(slot) = out.get_mut(node) else {
            break;
        };
        for (ip, &w) in row.iter().enumerate() {
            let Some(point) = points.get(ip) else {
                break;
            };
            if w == 0.0 {
                continue;
            }
            let values = value(point);
            for c in 0..6 {
                slot[c] += w * values[c];
            }
        }
    }
    out
}

/// Value of the integration point closest to each element node.
fn nearest_point_values(
    model: &Model,
    element_result: &ElementResult,
    value: &impl Fn(&ccx_model::IntegrationPointResult) -> [f64; 6],
) -> Vec<[f64; 6]> {
    let element = &model.elements[element_result.element];
    element
        .nodes
        .iter()
        .map(|&node| {
            let x = model.nodes[node].x;
            let mut best = 0;
            let mut best_distance = f64::INFINITY;
            for (ip, point) in element_result.integration_points.iter().enumerate() {
                let d = (0..3).map(|c| (point.point[c] - x[c]).powi(2)).sum::<f64>();
                if d < best_distance {
                    best_distance = d;
                    best = ip;
                }
            }
            value(&element_result.integration_points[best])
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Weight matrices
// ---------------------------------------------------------------------------

/// Weight matrix for `npoints` integration points of `etype`.
///
/// `Err(expected)` reports the number of integration points the scheme needs.
fn weights(etype: &ElementType, npoints: usize) -> Result<Vec<Vec<f64>>, usize> {
    use ElementType::*;

    let nnode = etype.nodes();
    // Reduced / constant schemes first (a single integration point).
    match etype {
        C3D4 | C3D8R | CPS3 | CPE3 | CPS4R | CPE4R | CAX3 | CAX4R | CAX8R | M3D3 | M3D4R
        | M3D8R | M2D3 => {
            return if npoints == 1 {
                Ok(constant_weights(nnode, 1))
            } else {
                Err(1)
            };
        }
        _ => {}
    }

    match etype {
        // Already handled above; kept for exhaustiveness.
        C3D4 | C3D8R | CPS3 | CPE3 | CPS4R | CPE4R | CAX3 | CAX4R | CAX8R | M3D3 | M3D4R
        | M3D8R | M2D3 => Ok(constant_weights(nnode, 1)),
        // --- 3-D continuum: hard-coded CalculiX matrices -------------------
        C3D8 | C3D8I => expect(npoints, 8).map(|_| matrix_weights(&A8)),
        C3D20R => expect(npoints, 8).map(|_| {
            let mut w = matrix_weights(&A8);
            add_midpoint_rows(&mut w, &HEX20_MIDS);
            w
        }),
        C3D20 => expect(npoints, 27).map(|_| matrix_weights(&A27)),
        C3D10 => expect(npoints, 4).map(|_| {
            let mut w = matrix_weights(&A4);
            add_midpoint_rows(&mut w, &TET10_MIDS);
            w
        }),
        C3D15 => expect(npoints, 9).map(|_| {
            let mut w = wedge15_weights();
            add_midpoint_rows(&mut w, &WEDGE15_MIDS);
            w
        }),
        C3D6 => expect(npoints, 2).map(|_| matrix_weights(&A2)),

        // --- plane elements: direct 2-D analogue ---------------------------
        CPS4 | CPE4 | CAX4 | M3D4 | M2D4 => expect(npoints, 4)
            .map(|_| quad_bilinear(&[(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)])),
        CPS8R | CPE8R | CAX8 | M3D8 => expect(npoints, 4).map(|_| {
            let mut w = quad_bilinear(&[(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]);
            add_midpoint_rows(&mut w, &QUAD8_MIDS);
            w
        }),
        CPS6 | CPE6 | CAX6 | M3D6 => expect(npoints, 7).map(|_| {
            let points: Vec<[f64; 2]> = tri(7)
                .into_iter()
                .map(|q| [q.point[0], q.point[1]])
                .collect();
            tri6_recovery(&points)
        }),
        CPS8 | CPE8 => expect(npoints, 9).map(|_| {
            let points: Vec<[f64; 2]> = quad(3)
                .into_iter()
                .map(|q| [q.point[0], q.point[1]])
                .collect();
            biquadratic_recovery(&points)
        }),

        // --- 1-D / structural elements: constant average -------------------
        T2D2 | T3D2 | T3D3 | B21 | B22 | B31 | B32 | B31R | B32R | S3 | S4 | S4R | S6 | S8
        | S8R => Ok(constant_weights(nnode, npoints.max(1))),

        // Handled before this function (reported as UnsupportedElement).
        SPRING1 | SPRING2 | SPRINGA | MASS | DASHPOTA | GAPUNI | D | DCOUP3D | F3D4 | F3D6
        | F3D8 | F3D8R | Unsupported(_) => Ok(constant_weights(nnode.max(1), npoints.max(1))),
    }
}

/// Weight matrix of an expanded continuum element, with its rows permuted to
/// the FRD/CGX connectivity order used by [`crate::expand::OutputMesh`].
///
/// Expanded plane/axisymmetric/membrane elements are real `C3D*` solids in
/// the solver result set, so their integration-point values must be
/// extrapolated with the matching solid rule (`a8`, `a27`, ...) rather than
/// the original 2-D rule.
fn expanded_continuum_weights(
    code: u8,
    node_count: usize,
    npoints: usize,
) -> Option<Vec<Vec<f64>>> {
    let (etype, permutations): (ElementType, &[usize]) = match (code, node_count) {
        (1, 8) => (
            if npoints == 1 {
                ElementType::C3D8R
            } else {
                ElementType::C3D8
            },
            &[],
        ),
        (2, 6) => (ElementType::C3D6, &[]),
        (3, 4) => (ElementType::C3D4, &[]),
        (4, 20) => (
            if npoints == 27 {
                ElementType::C3D20
            } else {
                ElementType::C3D20R
            },
            &[
                0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 12, 13, 14, 15,
            ],
        ),
        (5, 15) => (
            ElementType::C3D15,
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11],
        ),
        _ => return None,
    };
    let mut matrix = weights(&etype, npoints).ok()?;
    if !permutations.is_empty() {
        let mut ordered: Vec<Vec<f64>> = Vec::with_capacity(matrix.len());
        for &source_row in permutations {
            ordered.push(matrix.get(source_row)?.clone());
        }
        matrix = ordered;
    }
    Some(matrix)
}

fn expect(npoints: usize, expected: usize) -> Result<(), usize> {
    if npoints == expected {
        Ok(())
    } else {
        Err(expected)
    }
}

/// All nodes get the arithmetic mean of all integration points.
fn constant_weights(nnode: usize, npoints: usize) -> Vec<Vec<f64>> {
    let w = 1.0 / npoints as f64;
    vec![vec![w; npoints]; nnode]
}

/// Expand a hard-coded `nnode x npoints` matrix into owned rows.
fn matrix_weights<const N: usize, const M: usize>(matrix: &[[f64; M]; N]) -> Vec<Vec<f64>> {
    matrix.iter().map(|row| row.to_vec()).collect()
}

fn add_midpoint_rows(weights: &mut Vec<Vec<f64>>, mids: &[(usize, usize)]) {
    let npoints = weights.first().map_or(0, Vec::len);
    for &(a, b) in mids {
        let mut row = vec![0.0; npoints];
        for ip in 0..npoints {
            row[ip] = 0.5 * (weights[a][ip] + weights[b][ip]);
        }
        weights.push(row);
    }
}

/// Bilinear (2x2 Gauss) extrapolation weights for a four-node quad.
fn quad_bilinear(nodes: &[(f64, f64)]) -> Vec<Vec<f64>> {
    let points: Vec<[f64; 2]> = quadrature::quad(2)
        .into_iter()
        .map(|q| [q.point[0], q.point[1]])
        .collect();
    let node_points: Vec<[f64; 2]> = nodes.iter().map(|&(x, y)| [x, y]).collect();
    least_squares(&points, &node_points, |[x, y]| {
        ShapeKind::Quad4.eval_basis(x, y)
    })
    .unwrap_or_else(|| {
        // Numerically unreachable for the regular Gauss rule.
        vec![vec![0.25; 4]; 4]
    })
}

/// Quadratic (six-node triangle) recovery from seven integration points.
fn tri6_recovery(points: &[[f64; 2]]) -> Vec<Vec<f64>> {
    let node_points: Vec<[f64; 2]> = vec![
        [0.0, 0.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [0.5, 0.0],
        [0.5, 0.5],
        [0.0, 0.5],
    ];
    least_squares(points, &node_points, |[x, y]| {
        ShapeKind::Tri6.eval_basis(x, y)
    })
    .unwrap_or_else(|| vec![vec![1.0 / points.len() as f64; points.len()]; node_points.len()])
}

/// Biquadratic (nine-node Lagrange) recovery from nine integration points.
fn biquadratic_recovery(points: &[[f64; 2]]) -> Vec<Vec<f64>> {
    let node_points: Vec<[f64; 2]> = vec![
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [-1.0, 0.0],
    ];
    least_squares(points, &node_points, biquadratic_basis)
        .unwrap_or_else(|| vec![vec![1.0 / points.len() as f64; points.len()]; node_points.len()])
}

fn biquadratic_basis([x, y]: [f64; 2]) -> Vec<f64> {
    let lx = [0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)];
    let ly = [0.5 * y * (y - 1.0), 1.0 - y * y, 0.5 * y * (y + 1.0)];
    let mut basis = Vec::with_capacity(9);
    for j in ly {
        for i in lx {
            basis.push(i * j);
        }
    }
    basis
}

trait BasisAt {
    fn eval_basis(self, x: f64, y: f64) -> Vec<f64>;
}

impl BasisAt for ShapeKind {
    fn eval_basis(self, x: f64, y: f64) -> Vec<f64> {
        ccx_fem::shape::evaluate(self, x, y, 0.0).n
    }
}

/// Least-squares recovery matrix: `w[node][ip]`.
fn least_squares(
    points: &[[f64; 2]],
    node_points: &[[f64; 2]],
    basis: impl Fn([f64; 2]) -> Vec<f64>,
) -> Option<Vec<Vec<f64>>> {
    let npoints = points.len();
    let phi: Vec<Vec<f64>> = points.iter().map(|&p| basis(p)).collect();
    let nbasis = phi.first().map_or(0, Vec::len);
    if nbasis == 0 || npoints < nbasis {
        return None;
    }
    let mut normal = vec![0.0; nbasis * nbasis];
    for row in &phi {
        for i in 0..nbasis {
            for j in 0..nbasis {
                normal[i * nbasis + j] += row[i] * row[j];
            }
        }
    }
    let inverse = invert(&normal, nbasis)?;
    let mut out = Vec::with_capacity(node_points.len());
    for &node in node_points {
        let phi_node = basis(node);
        let mut weights = vec![0.0; npoints];
        for ip in 0..npoints {
            let mut s = 0.0;
            for i in 0..nbasis {
                for j in 0..nbasis {
                    s += phi_node[i] * inverse[i * nbasis + j] * phi[ip][j];
                }
            }
            weights[ip] = s;
        }
        out.push(weights);
    }
    Some(out)
}

/// Linear least-squares patch in global coordinates.
///
/// Constant coordinate directions are dropped, so the fit works for planar
/// and linear element point sets as well.
fn patch_weights(points: &[[f64; 3]], node_points: &[[f64; 3]]) -> Option<Vec<Vec<f64>>> {
    let npoints = points.len();
    if npoints < 2 {
        return None;
    }
    let mut scale = 0.0_f64;
    for p in points {
        for c in p {
            scale = scale.max(c.abs());
        }
    }
    let tolerance = 1e-12 * (1.0 + scale);
    let mut varying = Vec::new();
    for axis in 0..3 {
        let min = points.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let max = points
            .iter()
            .map(|p| p[axis])
            .fold(f64::NEG_INFINITY, f64::max);
        if max - min > tolerance {
            varying.push(axis);
        }
    }
    let basis = |p: [f64; 3]| {
        let mut row = Vec::with_capacity(1 + varying.len());
        row.push(1.0);
        for &axis in &varying {
            row.push(p[axis]);
        }
        row
    };
    let phi: Vec<Vec<f64>> = points.iter().map(|&p| basis(p)).collect();
    let nbasis = 1 + varying.len();
    if npoints < nbasis {
        return None;
    }
    let mut normal = vec![0.0; nbasis * nbasis];
    for row in &phi {
        for i in 0..nbasis {
            for j in 0..nbasis {
                normal[i * nbasis + j] += row[i] * row[j];
            }
        }
    }
    let inverse = invert(&normal, nbasis)?;
    let mut out = Vec::with_capacity(node_points.len());
    for &node in node_points {
        let phi_node = basis(node);
        let mut weights = vec![0.0; npoints];
        for ip in 0..npoints {
            let mut s = 0.0;
            for i in 0..nbasis {
                for j in 0..nbasis {
                    s += phi_node[i] * inverse[i * nbasis + j] * phi[ip][j];
                }
            }
            weights[ip] = s;
        }
        out.push(weights);
    }
    Some(out)
}

/// Inverse of a small dense row-major matrix (Gauss-Jordan, partial pivoting).
fn invert(matrix: &[f64], n: usize) -> Option<Vec<f64>> {
    let width = 2 * n;
    let mut work = vec![0.0; n * width];
    for i in 0..n {
        for j in 0..n {
            work[i * width + j] = matrix[i * n + j];
        }
        work[i * width + n + i] = 1.0;
    }
    let mut scale = 0.0_f64;
    for &v in matrix {
        scale = scale.max(v.abs());
    }
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    for col in 0..n {
        let mut pivot = col;
        let mut best = work[col * width + col].abs();
        for row in (col + 1)..n {
            let v = work[row * width + col].abs();
            if v > best {
                best = v;
                pivot = row;
            }
        }
        if !best.is_finite() || best <= scale * 1e-13 {
            return None;
        }
        if pivot != col {
            for j in 0..width {
                work.swap(col * width + j, pivot * width + j);
            }
        }
        let divisor = work[col * width + col];
        for j in 0..width {
            work[col * width + j] /= divisor;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = work[row * width + col];
            if factor != 0.0 {
                for j in 0..width {
                    work[row * width + j] -= factor * work[col * width + j];
                }
            }
        }
    }
    let mut inverse = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            inverse[i * n + j] = work[i * width + n + j];
        }
    }
    Some(inverse)
}

// ---------------------------------------------------------------------------
// Midside node tables (0-based, from `extrapolate.f` `nonei10/15/20`)
// ---------------------------------------------------------------------------

const TET10_MIDS: [(usize, usize); 6] = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
const WEDGE15_MIDS: [(usize, usize); 9] = [
    (0, 1),
    (1, 2),
    (2, 0),
    (3, 4),
    (4, 5),
    (5, 3),
    (0, 3),
    (1, 4),
    (2, 5),
];
const HEX20_MIDS: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];
const QUAD8_MIDS: [(usize, usize); 4] = [(0, 1), (1, 2), (2, 3), (3, 0)];

// ---------------------------------------------------------------------------
// Extrapolation matrices transcribed from `src/extrapolate.f`
// ---------------------------------------------------------------------------

/// 2 integration points -> 6-node wedge (`gauss3d7`).
const A2: [[f64; 2]; 6] = [
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
];

/// 4 integration points -> 4 tetrahedron corners (`gauss3d5`).
const A4: [[f64; 4]; 4] = [
    [1.92705, -0.30902, -0.30902, -0.30902],
    [-0.30902, 1.92705, -0.30902, -0.30902],
    [-0.30902, -0.30902, 1.92705, -0.30902],
    [-0.30902, -0.30902, -0.30902, 1.92705],
];

/// 8 integration points -> 8 hexahedron corners (`gauss3d2`).
const A8: [[f64; 8]; 8] = [
    [2.549, -0.683, -0.683, 0.183, -0.683, 0.183, 0.183, -0.04904],
    [-0.683, 2.549, 0.183, -0.683, 0.183, -0.683, -0.04904, 0.183],
    [0.183, -0.683, -0.683, 2.549, -0.04904, 0.183, 0.183, -0.683],
    [-0.683, 0.183, 2.549, -0.683, 0.183, -0.04904, -0.683, 0.183],
    [-0.683, 0.183, 0.183, -0.04904, 2.549, -0.683, -0.683, 0.183],
    [0.183, -0.683, -0.04904, 0.183, -0.683, 2.549, 0.183, -0.683],
    [-0.04904, 0.183, 0.183, -0.683, 0.183, -0.683, -0.683, 2.549],
    [0.183, -0.04904, -0.683, 0.183, -0.683, 0.183, 2.549, -0.683],
];

// The columns of `a9` are stored in the CalculiX `gauss3d8` order (zeta
// major), while `ccx_fem::quadrature::wedge(3, 3)` emits the triangle point
// major. `wedge_weights` reorders the columns accordingly.
const A9: [[f64; 9]; 6] = [
    [
        1.63138, -0.32628, -0.32628, 0.55556, -0.11111, -0.11111, -0.52027, 0.10405, 0.10405,
    ],
    [
        -0.32628, 1.63138, -0.32628, -0.11111, 0.55556, -0.11111, 0.10405, -0.52027, 0.10405,
    ],
    [
        -0.32628, -0.32628, 1.63138, -0.11111, -0.11111, 0.55556, 0.10405, 0.10405, -0.52027,
    ],
    [
        -0.52027, 0.10405, 0.10405, 0.55556, -0.11111, -0.11111, 1.63138, -0.32628, -0.32628,
    ],
    [
        0.10405, -0.52027, 0.10405, -0.11111, 0.55556, -0.11111, -0.32628, 1.63138, -0.32628,
    ],
    [
        0.10405, 0.10405, -0.52027, -0.11111, -0.11111, 0.55556, -0.32628, -0.32628, 1.63138,
    ],
];

/// 27 integration points -> 20 hexahedron nodes (`gauss3d3`).
const A27: [[f64; 27]; 20] = [
    [
        2.37499, -0.31246, -0.12559, -0.31246, -0.48824, 0.31481, -0.12559, 0.31481, -0.16145,
        -0.31246, -0.48824, 0.31481, -0.48824, -0.2963, 0.22898, 0.31481, 0.22898, -0.16902,
        -0.12559, 0.31481, -0.16145, 0.31481, 0.22898, -0.16902, -0.16145, -0.16902, 0.11575,
    ],
    [
        -0.12559, -0.31246, 2.37499, 0.31481, -0.48824, -0.31246, -0.16145, 0.31481, -0.12559,
        0.31481, -0.48824, -0.31246, 0.22898, -0.2963, -0.48824, -0.16902, 0.22898, 0.31481,
        -0.16145, 0.31481, -0.12559, -0.16902, 0.22898, 0.31481, 0.11575, -0.16902, -0.16145,
    ],
    [
        -0.16145, 0.31481, -0.12559, 0.31481, -0.48824, -0.31246, -0.12559, -0.31246, 2.37499,
        -0.16902, 0.22898, 0.31481, 0.22898, -0.2963, -0.48824, 0.31481, -0.48824, -0.31246,
        0.11575, -0.16902, -0.16145, -0.16902, 0.22898, 0.31481, -0.16145, 0.31481, -0.12559,
    ],
    [
        -0.12559, 0.31481, -0.16145, -0.31246, -0.48824, 0.31481, 2.37499, -0.31246, -0.12559,
        0.31481, 0.22898, -0.16902, -0.48824, -0.2963, 0.22898, -0.31246, -0.48824, 0.31481,
        -0.16145, -0.16902, 0.11575, 0.31481, 0.22898, -0.16902, -0.12559, 0.31481, -0.16145,
    ],
    [
        -0.12559, 0.31481, -0.16145, 0.31481, 0.22898, -0.16902, -0.16145, -0.16902, 0.11575,
        -0.31246, -0.48824, 0.31481, -0.48824, -0.2963, 0.22898, 0.31481, 0.22898, -0.16902,
        2.37499, -0.31246, -0.12559, -0.31246, -0.48824, 0.31481, -0.12559, 0.31481, -0.16145,
    ],
    [
        -0.16145, 0.31481, -0.12559, -0.16902, 0.22898, 0.31481, 0.11575, -0.16902, -0.16145,
        0.31481, -0.48824, -0.31246, 0.22898, -0.2963, -0.48824, -0.16902, 0.22898, 0.31481,
        -0.12559, -0.31246, 2.37499, 0.31481, -0.48824, -0.31246, -0.16145, 0.31481, -0.12559,
    ],
    [
        0.11575, -0.16902, -0.16145, -0.16902, 0.22898, 0.31481, -0.16145, 0.31481, -0.12559,
        -0.16902, 0.22898, 0.31481, 0.22898, -0.2963, -0.48824, 0.31481, -0.48824, -0.31246,
        -0.16145, 0.31481, -0.12559, 0.31481, -0.48824, -0.31246, -0.12559, -0.31246, 2.37499,
    ],
    [
        -0.16145, -0.16902, 0.11575, 0.31481, 0.22898, -0.16902, -0.12559, 0.31481, -0.16145,
        0.31481, 0.22898, -0.16902, -0.48824, -0.2963, 0.22898, -0.31246, -0.48824, 0.31481,
        -0.12559, 0.31481, -0.16145, -0.31246, -0.48824, 0.31481, 2.37499, -0.31246, -0.12559,
    ],
    [
        0.32628, 1.28439, 0.32628, -0.27072, 0.05556, -0.27072, 0.11111, -0.19444, 0.11111,
        -0.27072, 0.05556, -0.27072, -0.22222, -0.11111, -0.22222, 0.15961, 0.05556, 0.15961,
        0.11111, -0.19444, 0.11111, 0.15961, 0.05556, 0.15961, -0.10405, -0.00661, -0.10405,
    ],
    [
        0.11111, -0.27072, 0.32628, -0.19444, 0.05556, 1.28439, 0.11111, -0.27072, 0.32628,
        0.15961, -0.22222, -0.27072, 0.05556, -0.11111, 0.05556, 0.15961, -0.22222, -0.27072,
        -0.10405, 0.15961, 0.11111, -0.00661, 0.05556, -0.19444, -0.10405, 0.15961, 0.11111,
    ],
    [
        0.11111, -0.19444, 0.11111, -0.27072, 0.05556, -0.27072, 0.32628, 1.28439, 0.32628,
        0.15961, 0.05556, 0.15961, -0.22222, -0.11111, -0.22222, -0.27072, 0.05556, -0.27072,
        -0.10405, -0.00661, -0.10405, 0.15961, 0.05556, 0.15961, 0.11111, -0.19444, 0.11111,
    ],
    [
        0.32628, -0.27072, 0.11111, 1.28439, 0.05556, -0.19444, 0.32628, -0.27072, 0.11111,
        -0.27072, -0.22222, 0.15961, 0.05556, -0.11111, 0.05556, -0.27072, -0.22222, 0.15961,
        0.11111, 0.15961, -0.10405, -0.19444, 0.05556, -0.00661, 0.11111, 0.15961, -0.10405,
    ],
    [
        0.11111, -0.19444, 0.11111, 0.15961, 0.05556, 0.15961, -0.10405, -0.00661, -0.10405,
        -0.27072, 0.05556, -0.27072, -0.22222, -0.11111, -0.22222, 0.15961, 0.05556, 0.15961,
        0.32628, 1.28439, 0.32628, -0.27072, 0.05556, -0.27072, 0.11111, -0.19444, 0.11111,
    ],
    [
        -0.10405, 0.15961, 0.11111, -0.00661, 0.05556, -0.19444, -0.10405, 0.15961, 0.11111,
        0.15961, -0.22222, -0.27072, 0.05556, -0.11111, 0.05556, 0.15961, -0.22222, -0.27072,
        0.11111, -0.27072, 0.32628, -0.19444, 0.05556, 1.28439, 0.11111, -0.27072, 0.32628,
    ],
    [
        -0.10405, -0.00661, -0.10405, 0.15961, 0.05556, 0.15961, 0.11111, -0.19444, 0.11111,
        0.15961, 0.05556, 0.15961, -0.22222, -0.11111, -0.22222, -0.27072, 0.05556, -0.27072,
        0.11111, -0.19444, 0.11111, -0.27072, 0.05556, -0.27072, 0.32628, 1.28439, 0.32628,
    ],
    [
        0.11111, 0.15961, -0.10405, -0.19444, 0.05556, -0.00661, 0.11111, 0.15961, -0.10405,
        -0.27072, -0.22222, 0.15961, 0.05556, -0.11111, 0.05556, -0.27072, -0.22222, 0.15961,
        0.32628, -0.27072, 0.11111, 1.28439, 0.05556, -0.19444, 0.32628, -0.27072, 0.11111,
    ],
    [
        0.32628, -0.27072, 0.11111, -0.27072, -0.22222, 0.15961, 0.11111, 0.15961, -0.10405,
        1.28439, 0.05556, -0.19444, 0.05556, -0.11111, 0.05556, -0.19444, 0.05556, -0.00661,
        0.32628, -0.27072, 0.11111, -0.27072, -0.22222, 0.15961, 0.11111, 0.15961, -0.10405,
    ],
    [
        0.11111, -0.27072, 0.32628, 0.15961, -0.22222, -0.27072, -0.10405, 0.15961, 0.11111,
        -0.19444, 0.05556, 1.28439, 0.05556, -0.11111, 0.05556, -0.00661, 0.05556, -0.19444,
        0.11111, -0.27072, 0.32628, 0.15961, -0.22222, -0.27072, -0.10405, 0.15961, 0.11111,
    ],
    [
        -0.10405, 0.15961, 0.11111, 0.15961, -0.22222, -0.27072, 0.11111, -0.27072, 0.32628,
        -0.00661, 0.05556, -0.19444, 0.05556, -0.11111, 0.05556, -0.19444, 0.05556, 1.28439,
        -0.10405, 0.15961, 0.11111, 0.15961, -0.22222, -0.27072, 0.11111, -0.27072, 0.32628,
    ],
    [
        0.11111, 0.15961, -0.10405, -0.27072, -0.22222, 0.15961, 0.32628, -0.27072, 0.11111,
        -0.19444, 0.05556, -0.00661, 0.05556, -0.11111, 0.05556, 1.28439, 0.05556, -0.19444,
        0.11111, 0.15961, -0.10405, -0.27072, -0.22222, 0.15961, 0.32628, -0.27072, 0.11111,
    ],
];

/// Wedge-15 weights with the columns reordered from the CalculiX
/// `gauss3d8` layout (zeta major) to the [`ccx_fem`] layout (triangle major).
fn wedge15_weights() -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0; 9]; 6];
    for (node, row) in out.iter_mut().enumerate() {
        for (k, value) in row.iter_mut().enumerate() {
            let ccx_column = 3 * (k % 3) + k / 3;
            *value = A9[node][ccx_column];
        }
    }
    out
}
