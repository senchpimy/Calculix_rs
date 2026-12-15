//! Section and normal data used by the expansion.
//!
//! The thickness/offset extraction reproduces the `thicke`/`offset` arrays of
//! `../src/solidsections.f`, `../src/beamsections.f`,
//! `../src/shellsections.f` and the nodal-thickness handling of
//! `../src/gen3delem.f`.  The normals are the `norshell*.f` / `gen3dnor.f`
//! expressions.

use ccx_model::{BeamShape, ElementFamily, ElementType, Model, Section};

#[derive(Debug, Clone)]
pub(crate) struct LayerData {
    pub thickness: f64,
    pub material: usize,
    pub orientation: Option<usize>,
}

#[derive(Debug, Clone)]
pub(crate) struct NodeSection {
    /// Thickness in the 1- and 2-direction (`thicke(1:2)`).
    pub thickness: [f64; 2],
    /// Offset in the 1- and 2-direction (`offset(1:2)`).
    pub offset: [f64; 2],
    /// 8th character of `lakon` (`R`, `C`, `P`, `B`, `G`, `L`, `A`).
    pub section_char: u8,
    /// Through-thickness total (plane/shell/membrane); equals
    /// `thickness[0]` for beams and trusses.
    pub total: f64,
    /// Composite shell layers (empty for non-composite sections).
    pub layers: Vec<LayerData>,
}

impl Default for NodeSection {
    fn default() -> Self {
        Self {
            thickness: [1.0, 1.0],
            offset: [0.0, 0.0],
            section_char: b' ',
            total: 1.0,
            layers: Vec::new(),
        }
    }
}

fn section_of(model: &Model, element: usize) -> Option<&Section> {
    model
        .section_of(element)
        .map(|index| &model.sections[index])
}

pub(crate) fn node_section(
    model: &Model,
    element: usize,
    node: usize,
    has_cax: bool,
) -> NodeSection {
    let etype = &model.elements[element].etype;
    let family = etype.family();
    let Some(section) = section_of(model, element) else {
        return NodeSection::default();
    };
    let nodal = model.nodal_thickness_of(node);
    match section {
        Section::Solid { thickness, .. } => {
            if matches!(family, ElementFamily::Axisymmetric) {
                // `../src/solidsections.f` (axial=180) stores 2π/180 rad for
                // every CAX element; the value on the *SOLID SECTION line is
                // ignored (`doc/CalculiX.tex`).
                let angle = std::f64::consts::TAU / 180.0;
                return NodeSection {
                    thickness: [angle, angle],
                    offset: [0.0, 0.0],
                    section_char: b'A',
                    total: angle,
                    layers: vec![LayerData {
                        thickness: angle,
                        material: section.material(),
                        orientation: None,
                    }],
                };
            }
            if matches!(family, ElementFamily::Truss) {
                let side = match thickness {
                    Some(value) if *value > 0.0 => value.sqrt(),
                    _ => 1.0,
                };
                return NodeSection {
                    thickness: [side, side],
                    offset: [0.0, 0.0],
                    section_char: b'R',
                    total: side,
                    layers: vec![LayerData {
                        thickness: side,
                        material: section.material(),
                        orientation: None,
                    }],
                };
            }
            let mut value = match thickness {
                Some(value) if *value > 0.0 => *value,
                _ => nodal.map_or(1.0, |t| t[0]),
            };
            if value <= 0.0 {
                value = 1.0;
            }
            // `../src/solidsections.f`: plane stress/strain thickness is
            // reduced by 180 when an axisymmetric element sets axial=180.
            let nodal_used = !matches!(thickness, Some(value) if *value > 0.0);
            if !nodal_used
                && has_cax
                && matches!(
                    family,
                    ElementFamily::PlaneStress | ElementFamily::PlaneStrain
                )
            {
                value /= 180.0;
            }
            NodeSection {
                thickness: [value, value],
                offset: [0.0, 0.0],
                section_char: b' ',
                total: value,
                layers: vec![LayerData {
                    thickness: value,
                    material: section.material(),
                    orientation: None,
                }],
            }
        }
        Section::Beam {
            thickness,
            shape,
            offset,
            nodal_thickness,
            ..
        } => {
            let mut values = *thickness;
            if (*nodal_thickness || values[0] < 0.0)
                && let Some(nodal) = nodal
            {
                values = nodal;
            }
            NodeSection {
                thickness: values,
                offset: *offset,
                section_char: match shape {
                    Some(BeamShape::Circular { .. }) => b'C',
                    Some(BeamShape::Pipe { .. }) => b'P',
                    Some(BeamShape::Box { .. }) => b'B',
                    Some(BeamShape::General { .. }) => b'G',
                    _ => b'R',
                },
                total: values[0],
                layers: Vec::new(),
            }
        }
        Section::Shell { offset, layers, .. } | Section::Membrane { offset, layers, .. } => {
            let composite = layers.len() > 1;
            if composite {
                let total: f64 = layers.iter().map(|layer| layer.thickness).sum();
                return NodeSection {
                    thickness: [total, total],
                    offset: [*offset, 0.0],
                    section_char: b'L',
                    total,
                    layers: layers
                        .iter()
                        .map(|layer| LayerData {
                            thickness: layer.thickness,
                            material: layer.material,
                            orientation: layer.orientation,
                        })
                        .collect(),
                };
            }
            let value = shell_thickness(model, node, section);
            NodeSection {
                thickness: [value, value],
                offset: [*offset, 0.0],
                section_char: b'L',
                total: value,
                layers: vec![LayerData {
                    thickness: value,
                    material: section.material(),
                    orientation: match section {
                        Section::Shell { orientation, .. }
                        | Section::Membrane { orientation, .. } => *orientation,
                        _ => None,
                    },
                }],
            }
        }
        _ => NodeSection::default(),
    }
}

fn shell_thickness(model: &Model, node: usize, section: &Section) -> f64 {
    let (thickness, nodal_thickness, layers) = match section {
        Section::Shell {
            thickness,
            nodal_thickness,
            layers,
            ..
        }
        | Section::Membrane {
            thickness,
            nodal_thickness,
            layers,
            ..
        } => (*thickness, *nodal_thickness, layers),
        _ => return 1.0,
    };
    if (nodal_thickness || thickness < 0.0)
        && let Some(nodal) = model.nodal_thickness_of(node)
        && nodal[0] > 0.0
    {
        return nodal[0];
    }
    if thickness > 0.0 {
        return thickness;
    }
    let sum: f64 = layers.iter().map(|layer| layer.thickness).sum();
    if sum > 0.0 { sum } else { 1.0 }
}

// ---------------------------------------------------------------------------
// Normals
// ---------------------------------------------------------------------------

/// Local reference coordinates (`coloc6`/`coloc8` of `../src/gen3dnor.f`).
pub(crate) fn shell_local_coordinates(etype: &ElementType, j: usize) -> Option<(f64, f64)> {
    use ElementType::*;
    let tri3 = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)];
    let tri6 = [
        (0.0, 0.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (0.5, 0.0),
        (0.5, 0.5),
        (0.0, 0.5),
    ];
    let quad4 = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let quad8 = [
        (-1.0, -1.0),
        (1.0, -1.0),
        (1.0, 1.0),
        (-1.0, 1.0),
        (0.0, -1.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (-1.0, 0.0),
    ];
    let table: &[(f64, f64)] = match *etype {
        CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3 => &tri3,
        CPS6 | CPE6 | CAX6 | S6 | M3D6 => &tri6,
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | S4 | S4R | M3D4 | M3D4R | M2D4 => &quad4,
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | S8 | S8R | M3D8 | M3D8R => &quad8,
        _ => return None,
    };
    table.get(j).copied()
}

/// Derivatives of the shape functions at `(xi, et)` (`norshell3/4/6/8.f`).
pub(crate) fn shell_derivatives(n: usize, xi: f64, et: f64) -> (Vec<f64>, Vec<f64>) {
    let mut dxi = vec![0.0; n];
    let mut deta = vec![0.0; n];
    if n == 3 {
        dxi[0] = -1.0;
        dxi[1] = 1.0;
        deta[0] = -1.0;
        deta[2] = 1.0;
    } else if n == 6 {
        dxi[0] = 4.0 * xi + 4.0 * et - 3.0;
        dxi[1] = 4.0 * xi - 1.0;
        dxi[2] = 0.0;
        dxi[3] = -8.0 * xi - 4.0 * et + 4.0;
        dxi[4] = 4.0 * et;
        dxi[5] = -4.0 * et;
        deta[0] = 4.0 * xi + 4.0 * et - 3.0;
        deta[1] = 0.0;
        deta[2] = 4.0 * et - 1.0;
        deta[3] = -4.0 * xi;
        deta[4] = 4.0 * xi;
        deta[5] = -4.0 * xi - 8.0 * et + 4.0;
    } else if n == 4 {
        dxi[0] = -(1.0 - et) / 4.0;
        dxi[1] = (1.0 - et) / 4.0;
        dxi[2] = (1.0 + et) / 4.0;
        dxi[3] = -(1.0 + et) / 4.0;
        deta[0] = -(1.0 - xi) / 4.0;
        deta[1] = -(1.0 + xi) / 4.0;
        deta[2] = (1.0 + xi) / 4.0;
        deta[3] = (1.0 - xi) / 4.0;
    } else {
        dxi[0] = (1.0 - et) * (2.0 * xi + et) / 4.0;
        dxi[1] = (1.0 - et) * (2.0 * xi - et) / 4.0;
        dxi[2] = (1.0 + et) * (2.0 * xi + et) / 4.0;
        dxi[3] = (1.0 + et) * (2.0 * xi - et) / 4.0;
        dxi[4] = -xi * (1.0 - et);
        dxi[5] = (1.0 - et * et) / 2.0;
        dxi[6] = -xi * (1.0 + et);
        dxi[7] = -(1.0 - et * et) / 2.0;
        deta[0] = (1.0 - xi) * (2.0 * et + xi) / 4.0;
        deta[1] = (1.0 + xi) * (2.0 * et - xi) / 4.0;
        deta[2] = (1.0 + xi) * (2.0 * et + xi) / 4.0;
        deta[3] = (1.0 - xi) * (2.0 * et - xi) / 4.0;
        deta[4] = -(1.0 - xi * xi) / 2.0;
        deta[5] = -et * (1.0 + xi);
        deta[6] = (1.0 - xi * xi) / 2.0;
        deta[7] = -et * (1.0 - xi);
    }
    (dxi, deta)
}

pub(crate) fn plane_normal(model: &Model, element: usize, local: usize) -> [f64; 3] {
    use crate::geometry::normalize;
    // `*NORMAL` (`../src/normals.f`, `gen3dnor.f`): the user-supplied unit
    // normal replaces the geometric ∂x/∂ξ × ∂x/∂η for this element/node.
    let el = &model.elements[element];
    if let Some(&node) = el.nodes.get(local)
        && let Some(normal) = model.shell_normals.get(&(element, node))
    {
        return *normal;
    }
    let Some((xi, et)) = shell_local_coordinates(&el.etype, local) else {
        return [0.0, 0.0, 1.0];
    };
    let corner = match el.etype {
        ElementType::CPS3
        | ElementType::CPE3
        | ElementType::CAX3
        | ElementType::S3
        | ElementType::M3D3
        | ElementType::M2D3 => 3,
        ElementType::CPS6
        | ElementType::CPE6
        | ElementType::CAX6
        | ElementType::S6
        | ElementType::M3D6 => 6,
        ElementType::CPS4
        | ElementType::CPS4R
        | ElementType::CPE4
        | ElementType::CPE4R
        | ElementType::CAX4
        | ElementType::CAX4R
        | ElementType::S4
        | ElementType::S4R
        | ElementType::M3D4
        | ElementType::M3D4R
        | ElementType::M2D4 => 4,
        _ => 8,
    };
    let n = el.nodes.len().min(corner);
    let xl: Vec<[f64; 3]> = el.nodes[..n]
        .iter()
        .map(|&index| model.nodes[index].x)
        .collect();
    let (dxi, deta) = shell_derivatives(n, xi, et);
    let mut xs = [[0.0; 2]; 3];
    for (i, row) in xs.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (0..n)
                .map(|k| xl[k][i] * if j == 0 { dxi[k] } else { deta[k] })
                .sum();
        }
    }
    let normal = [
        xs[1][0] * xs[2][1] - xs[2][0] * xs[1][1],
        xs[0][1] * xs[2][0] - xs[2][1] * xs[0][0],
        xs[0][0] * xs[1][1] - xs[1][0] * xs[0][1],
    ];
    normalize(normal).unwrap_or([0.0, 0.0, 1.0])
}

pub(crate) fn beam_normal(
    model: &Model,
    element: usize,
    local: usize,
) -> ([f64; 3], [f64; 3], bool) {
    use crate::geometry::{cross, normalize};
    let el = &model.elements[element];
    let xl: Vec<[f64; 3]> = el.nodes.iter().map(|&index| model.nodes[index].x).collect();
    let tangent = if xl.len() >= 3 {
        let xi = [-1.0, 0.0, 1.0][local.min(2)];
        let mut t = [0.0; 3];
        for c in 0..3 {
            t[c] = (xi - 0.5) * xl[0][c] - 2.0 * xi * xl[1][c] + (xi + 0.5) * xl[2][c];
        }
        t
    } else {
        let mut t = [0.0; 3];
        for c in 0..3 {
            t[c] = xl[1][c] - xl[0][c];
        }
        t
    };
    let tangent = normalize(tangent).unwrap_or([0.0, 0.0, 1.0]);
    let user = model
        .section_of(element)
        .and_then(|s| match &model.sections[s] {
            Section::Beam { normal, .. } => *normal,
            _ => None,
        });
    if let Some(p) = user
        && let Some(p) = normalize(p)
    {
        // `gen3dnor.f`: the data line is direction 1; n2 = tangent × n1.
        let normal = normalize(cross(tangent, p)).unwrap_or([1.0, 0.0, 0.0]);
        return (tangent, normal, false);
    }
    let direction1 = if matches!(el.etype.family(), ElementFamily::Truss) {
        truss_direction1(xl.last().copied().unwrap_or(xl[0]), xl[0])
    } else {
        [0.0, 0.0, -1.0]
    };
    let normal = normalize(cross(tangent, direction1)).unwrap_or([1.0, 0.0, 0.0]);
    (tangent, normal, false)
}

/// The orthogonal vector computed by `../src/solidsections.f` for trusses.
pub(crate) fn truss_direction1(node2: [f64; 3], node1: [f64; 3]) -> [f64; 3] {
    use crate::geometry::{normalize, sub};
    let axis = normalize(sub(node2, node1)).unwrap_or([1.0, 0.0, 0.0]);
    let p = if axis[0].abs() > 0.57 {
        [-axis[2], 0.0, axis[0]]
    } else if axis[1].abs() > 0.57 {
        [axis[1], -axis[0], 0.0]
    } else {
        [0.0, axis[2], -axis[1]]
    };
    normalize(p).unwrap_or([0.0, 1.0, 0.0])
}

/// Unit normal at the centre `(xi, et) = (0, 0)` of a shell/plane element.
///
/// Reproduces the `xi = 0`, `et = 0` evaluation used by
/// `../src/gen3dfrom2d.f` when it creates the per-layer shell orientation.
pub(crate) fn center_normal(model: &Model, element: usize) -> [f64; 3] {
    use crate::geometry::normalize;
    let el = &model.elements[element];
    let n = match el.etype {
        ElementType::S3
        | ElementType::CPS3
        | ElementType::CPE3
        | ElementType::CAX3
        | ElementType::M3D3
        | ElementType::M2D3 => 3,
        ElementType::S6
        | ElementType::CPS6
        | ElementType::CPE6
        | ElementType::CAX6
        | ElementType::M3D6 => 6,
        ElementType::S4
        | ElementType::S4R
        | ElementType::CPS4
        | ElementType::CPS4R
        | ElementType::CPE4
        | ElementType::CPE4R
        | ElementType::CAX4
        | ElementType::CAX4R
        | ElementType::M3D4
        | ElementType::M3D4R
        | ElementType::M2D4 => 4,
        _ => 8,
    };
    let n = n.min(el.nodes.len());
    let xl: Vec<[f64; 3]> = el.nodes[..n]
        .iter()
        .map(|&index| model.nodes[index].x)
        .collect();
    let (dxi, deta) = shell_derivatives(n, 0.0, 0.0);
    let mut xs = [[0.0; 2]; 3];
    for (i, row) in xs.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (0..n)
                .map(|k| xl[k][i] * if j == 0 { dxi[k] } else { deta[k] })
                .sum();
        }
    }
    normalize([
        xs[1][0] * xs[2][1] - xs[2][0] * xs[1][1],
        xs[0][1] * xs[2][0] - xs[2][1] * xs[0][0],
        xs[0][0] * xs[1][1] - xs[1][0] * xs[0][1],
    ])
    .unwrap_or([0.0, 0.0, 1.0])
}
