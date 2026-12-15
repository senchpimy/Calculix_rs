//! Element location and isoparametric interpolation of an [`FrdField`].
//!
//! # Interpolation scheme
//!
//! CalculiX itself remeshes the global model into linear tetrahedra and
//! interpolates with the tetrahedral (barycentric) basis
//! (`../src/getglobalresults.c`, `../src/basis.f`,
//! `../src/interpolsubmodel.f`).  This crate follows the contract of wave 5
//! and interpolates directly on the original element: the containing element
//! is found by inverting its isoparametric map, and the field is evaluated
//! with the element shape functions.  For the linear fields a submodel
//! boundary usually carries, both schemes are identical; for quadratic
//! elements the isoparametric interpolation is at least as accurate as the
//! tetrahedral one.
//!
//! # Outside the mesh
//!
//! A node is *inside* an element when its natural coordinates satisfy the
//! element domain constraints (possibly by `tolerance`, see below).  Nodes
//! outside every element are reported, never silently set to zero:
//!
//! * [`interpolate_displacements`] returns the sentinel `[-1.0, -1.0, -1.0]`
//!   for such a node (the contract's "-1 = fuera de la malla"),
//! * [`interpolate_temperatures`] returns `None`,
//! * [`boundary_from_field`] fails with [`SubmodelError::NodeOutsideMesh`].
//!
//! # Tolerance and extrapolation at edges
//!
//! `tolerance` is a geometric length in model units.  A point whose natural
//! coordinates exceed the element domain by at most `2*tolerance/size`
//! (`size` = largest corner-to-corner distance of the element) is accepted and
//! evaluated with the *unclamped* shape functions.  This is a deliberately
//! controlled extrapolation: it only bridges round-off and sub-tolerance gaps
//! between a submodel boundary and the global mesh.  Larger distances are
//! reported as outside; CalculiX instead projects onto the nearest parent
//! element (`../src/basis.f`, lines 365-509), which would silently
//! extrapolate arbitrarily far and is therefore not reproduced here.
//!
//! Along shared element faces the first element in `Model::elements` order
//! wins.  Node ids of the FRD field are matched against `Model::nodes[i].id`,
//! so the caller must pass the **global** mesh (the mesh stored in the FRD
//! file) as `model`; the returned vectors are indexed like `Model::nodes`.

use ccx_model::{Boundary, Model};

use crate::error::SubmodelError;
use crate::frd::FrdField;
use crate::shape::{ShapeKind, Space, evaluate, seeds, shape_for, violation};

/// An element prepared for the location search.
struct Element {
    id: i32,
    kind: ShapeKind,
    space: Space,
    /// 0-based node indices into `Model::nodes`, in connectivity order.
    nodes: Vec<usize>,
    coords: Vec<[f64; 3]>,
    /// Largest distance between two nodes (corner-to-corner scale).
    size: f64,
    bbox_min: [f64; 3],
    bbox_max: [f64; 3],
}

struct Located {
    element: usize,
    xi: [f64; 3],
}

fn prepare(model: &Model) -> Result<Vec<Element>, SubmodelError> {
    if model.nodes.is_empty() {
        return Err(SubmodelError::EmptyModel);
    }
    let mut out = Vec::new();
    for element in &model.elements {
        let Some((kind, space)) = shape_for(&element.etype) else {
            continue;
        };
        if element.nodes.len() != kind.node_count() {
            return Err(SubmodelError::NodeCount {
                element: element.id,
                expected: kind.node_count(),
                given: element.nodes.len(),
            });
        }
        let mut coords = Vec::with_capacity(element.nodes.len());
        for &index in &element.nodes {
            let Some(node) = model.nodes.get(index) else {
                return Err(SubmodelError::BadConnectivity {
                    element: element.id,
                    index,
                    nodes: model.nodes.len(),
                });
            };
            coords.push(if space == Space::TwoD {
                [node.x[0], node.x[1], 0.0]
            } else {
                node.x
            });
        }
        let mut size: f64 = 0.0;
        for i in 0..coords.len() {
            for j in i + 1..coords.len() {
                size = size.max(distance(coords[i], coords[j]));
            }
        }
        if size <= 0.0 || !size.is_finite() {
            return Err(SubmodelError::DegenerateElement {
                element: element.id,
            });
        }
        let mut bbox_min = [f64::INFINITY; 3];
        let mut bbox_max = [f64::NEG_INFINITY; 3];
        for coord in &coords {
            for k in 0..3 {
                bbox_min[k] = bbox_min[k].min(coord[k]);
                bbox_max[k] = bbox_max[k].max(coord[k]);
            }
        }
        out.push(Element {
            id: element.id,
            kind,
            space,
            nodes: element.nodes.clone(),
            coords,
            size,
            bbox_min,
            bbox_max,
        });
    }
    if out.is_empty() {
        return Err(SubmodelError::NoSupportedElements);
    }
    Ok(out)
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Locate the first element containing `p`, in `Model::elements` order.
fn locate(elements: &[Element], p: [f64; 3], tolerance: f64) -> Option<Located> {
    let tolerance = tolerance.max(0.0);
    for (index, element) in elements.iter().enumerate() {
        let margin = tolerance + 1e-12 * element.size;
        if !in_bounding_box(element, p, margin) {
            continue;
        }
        if let Some(xi) = invert(element, p, tolerance) {
            return Some(Located { element: index, xi });
        }
    }
    None
}

fn in_bounding_box(element: &Element, p: [f64; 3], margin: f64) -> bool {
    let dims = if element.space == Space::TwoD { 2 } else { 3 };
    for k in 0..dims {
        if p[k] < element.bbox_min[k] - margin || p[k] > element.bbox_max[k] + margin {
            return false;
        }
    }
    true
}

/// Invert the isoparametric map of `element` at the physical point `p`.
fn invert(element: &Element, p: [f64; 3], tolerance: f64) -> Option<[f64; 3]> {
    let tol_nat = (2.0 * tolerance / element.size).max(1e-10);
    match element.kind {
        ShapeKind::Tet4 => linear_tet(element, p, tol_nat),
        ShapeKind::Tri3 => linear_tri(element, p, tol_nat),
        _ => {
            for seed in seeds(element.kind) {
                if let Some(xi) = newton(element, p, *seed)
                    && violation(element.kind, xi) <= tol_nat
                {
                    return Some(xi);
                }
            }
            None
        }
    }
}

fn linear_tet(element: &Element, p: [f64; 3], tol_nat: f64) -> Option<[f64; 3]> {
    let x0 = element.coords[0];
    let columns = [
        [
            element.coords[1][0] - x0[0],
            element.coords[2][0] - x0[0],
            element.coords[3][0] - x0[0],
        ],
        [
            element.coords[1][1] - x0[1],
            element.coords[2][1] - x0[1],
            element.coords[3][1] - x0[1],
        ],
        [
            element.coords[1][2] - x0[2],
            element.coords[2][2] - x0[2],
            element.coords[3][2] - x0[2],
        ],
    ];
    let rhs = [p[0] - x0[0], p[1] - x0[1], p[2] - x0[2]];
    let xi = mat_vec(ccx_model::inv3(columns)?, rhs);
    (violation(ShapeKind::Tet4, xi) <= tol_nat).then_some(xi)
}

fn linear_tri(element: &Element, p: [f64; 3], tol_nat: f64) -> Option<[f64; 3]> {
    let x0 = element.coords[0];
    let a = element.coords[1][0] - x0[0];
    let b = element.coords[2][0] - x0[0];
    let c = element.coords[1][1] - x0[1];
    let d = element.coords[2][1] - x0[1];
    let det = a * d - b * c;
    if det.abs() < 1e-300 {
        return None;
    }
    let rx = p[0] - x0[0];
    let ry = p[1] - x0[1];
    let xi = [(d * rx - b * ry) / det, (-c * rx + a * ry) / det, 0.0];
    (violation(ShapeKind::Tri3, xi) <= tol_nat).then_some(xi)
}

fn mat_vec(m: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// Solve the 2x2 system `J d = rhs` embedded in 3x3 storage.
fn solve2(j: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    if det.abs() < 1e-300 {
        return None;
    }
    Some([
        (j[1][1] * rhs[0] - j[0][1] * rhs[1]) / det,
        (-j[1][0] * rhs[0] + j[0][0] * rhs[1]) / det,
        0.0,
    ])
}

/// Newton iteration for the natural coordinates of `p`.
fn newton(element: &Element, p: [f64; 3], seed: [f64; 3]) -> Option<[f64; 3]> {
    let mut xi = seed;
    let mut converged = false;
    for _ in 0..50 {
        let (n, dn) = evaluate(element.kind, xi);
        let (mapped, jacobian) = iso_map(element, &n, &dn);
        let residual = [mapped[0] - p[0], mapped[1] - p[1], mapped[2] - p[2]];
        let residual = if element.space == Space::TwoD {
            [residual[0], residual[1], 0.0]
        } else {
            residual
        };
        if norm(residual) <= 1e-12 * element.size {
            converged = true;
            break;
        }
        let rhs = [-residual[0], -residual[1], -residual[2]];
        let delta = match element.space {
            Space::ThreeD => ccx_model::inv3(jacobian).map(|m| mat_vec(m, rhs)),
            Space::TwoD => solve2(jacobian, rhs),
        }?;
        if !delta.iter().all(|v| v.is_finite()) {
            return None;
        }
        let largest = delta.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
        let scale = if largest > 1.0 { largest } else { 1.0 };
        xi = [
            xi[0] + delta[0] / scale,
            xi[1] + delta[1] / scale,
            xi[2] + delta[2] / scale,
        ];
        if !xi.iter().all(|v| v.is_finite()) {
            return None;
        }
    }
    if !converged {
        let (n, dn) = evaluate(element.kind, xi);
        let (mapped, _) = iso_map(element, &n, &dn);
        let residual = if element.space == Space::TwoD {
            [mapped[0] - p[0], mapped[1] - p[1], 0.0]
        } else {
            [mapped[0] - p[0], mapped[1] - p[1], mapped[2] - p[2]]
        };
        if norm(residual) > 1e-8 * element.size {
            return None;
        }
    }
    Some(xi)
}

/// Physical point and Jacobian of the isoparametric map at natural
/// coordinates `xi`.
fn iso_map(element: &Element, n: &[f64], dn: &[[f64; 3]]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut mapped = [0.0; 3];
    let mut jacobian = [[0.0; 3]; 3];
    for (a, coord) in element.coords.iter().enumerate() {
        for k in 0..3 {
            mapped[k] += n[a] * coord[k];
            for m in 0..3 {
                jacobian[k][m] += dn[a][m] * coord[k];
            }
        }
    }
    (mapped, jacobian)
}

fn displacement_at(
    model: &Model,
    elements: &[Element],
    field: &FrdField,
    node: usize,
    tolerance: f64,
) -> Result<Option<[f64; 3]>, SubmodelError> {
    let p = model.nodes[node].x;
    let Some(located) = locate(elements, p, tolerance) else {
        return Ok(None);
    };
    let element = &elements[located.element];
    let (n, _) = evaluate(element.kind, located.xi);
    let mut value = [0.0; 3];
    for (a, &index) in element.nodes.iter().enumerate() {
        let id = model.nodes[index].id;
        let Some(displacement) = field.displacements.get(&id) else {
            return Err(SubmodelError::MissingDisplacement {
                element: element.id,
                node: id,
            });
        };
        for k in 0..3 {
            value[k] += n[a] * displacement[k];
        }
    }
    Ok(Some(value))
}

fn temperature_at(
    model: &Model,
    elements: &[Element],
    field: &FrdField,
    node: usize,
    tolerance: f64,
) -> Result<Option<f64>, SubmodelError> {
    let p = model.nodes[node].x;
    let Some(located) = locate(elements, p, tolerance) else {
        return Ok(None);
    };
    let element = &elements[located.element];
    let (n, _) = evaluate(element.kind, located.xi);
    let mut value = 0.0;
    for (a, &index) in element.nodes.iter().enumerate() {
        let id = model.nodes[index].id;
        let Some(temperature) = field.temperatures.get(&id) else {
            return Err(SubmodelError::MissingTemperature {
                element: element.id,
                node: id,
            });
        };
        value += n[a] * temperature;
    }
    Ok(Some(value))
}

/// Interpolate the `DISP` field at every node of `model`.
///
/// The result is indexed like `Model::nodes`; nodes outside the mesh are
/// reported as `[-1.0, -1.0, -1.0]`.
pub fn interpolate_displacements(
    model: &Model,
    field: &FrdField,
    tolerance: f64,
) -> Result<Vec<[f64; 3]>, SubmodelError> {
    if field.displacements.is_empty() {
        return Err(SubmodelError::NoDisplacements { step: field.step });
    }
    let elements = prepare(model)?;
    let mut out = Vec::with_capacity(model.nodes.len());
    for node in 0..model.nodes.len() {
        out.push(displacement_at(model, &elements, field, node, tolerance)?.unwrap_or([-1.0; 3]));
    }
    Ok(out)
}

/// Interpolate the `NDTEMP` field at every node of `model`.
///
/// The result is indexed like `Model::nodes`; nodes outside the mesh yield
/// `None`.
pub fn interpolate_temperatures(
    model: &Model,
    field: &FrdField,
    tolerance: f64,
) -> Result<Vec<Option<f64>>, SubmodelError> {
    if field.temperatures.is_empty() {
        return Err(SubmodelError::NoTemperatures { step: field.step });
    }
    let elements = prepare(model)?;
    let mut out = Vec::with_capacity(model.nodes.len());
    for node in 0..model.nodes.len() {
        out.push(temperature_at(model, &elements, field, node, tolerance)?);
    }
    Ok(out)
}

/// Build `*BOUNDARY` entries prescribing dofs 1, 2 and 3 (0-based 0, 1, 2) of
/// every node from the interpolated `DISP` field.
///
/// This is the submodel boundary condition of
/// `../src/tempload.f` lines 175-233: for every `*BOUNDARY, SUBMODEL` entry
/// the component `ndirboun` of the global displacement is interpolated at the
/// undeformed submodel node position and prescribed.  The caller is expected
/// to intersect the returned entries with the actual submodel boundary set;
/// the nodes outside the global mesh are a hard error here because silently
/// omitting them (or prescribing zero) would produce a wrong submodel.
pub fn boundary_from_field(
    model: &Model,
    field: &FrdField,
    tolerance: f64,
) -> Result<Vec<Boundary>, SubmodelError> {
    if field.displacements.is_empty() {
        return Err(SubmodelError::NoDisplacements { step: field.step });
    }
    let elements = prepare(model)?;
    let mut out = Vec::with_capacity(3 * model.nodes.len());
    for (node, model_node) in model.nodes.iter().enumerate() {
        let Some(value) = displacement_at(model, &elements, field, node, tolerance)? else {
            return Err(SubmodelError::NodeOutsideMesh {
                node: model_node.id,
                x: model_node.x[0],
                y: model_node.x[1],
                z: model_node.x[2],
            });
        };
        for (dof, component) in value.iter().enumerate() {
            out.push(Boundary {
                node,
                first_dof: dof,
                last_dof: dof,
                value: *component,
                explicit_value: true,
            });
        }
    }
    Ok(out)
}
