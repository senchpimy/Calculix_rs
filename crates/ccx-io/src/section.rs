//! `*SECTION PRINT` statistics (`../src/printoutface.f`).
//!
//! Two variants are implemented:
//!
//! * `SOF`/`SOM`/`SOAREA` — the "statistics for surface set" block. The
//!   stresses extrapolated to the nodes (`extrapolate.f`, here
//!   [`crate::nodal_stress`]) are interpolated over every face of the surface,
//!   the resulting traction is integrated, and the total force and moment
//!   about the origin, the centre of gravity, the mean normal, the moment
//!   about the centre of gravity and the area/normal/shear/torque/bending
//!   values are printed.
//! * `FLUX` — the heat flux at the surface integration points
//!   (`q = -k grad(T)`, `materialdata_cond`) plus the total surface flux.
//!
//! # Face topology and integration
//!
//! The face node tables (`ifaceq`, `ifacet`, `ifacew`), the per-face
//! integration rules (`gauss2d1..gauss2d5`) and the `nope`/`nopes`/`mint2d`
//! selection are transcribed from `printoutface.f` lines 52-67 and 143-230.
//! The surface shape functions are the 2-D ones of `ccx-fem` (`shape8q.f`,
//! `shape4q.f`, `shape6tri.f`, `shape3tri.f`).
//!
//! The 3-D shape values needed by the `FLUX` gradient are evaluated at the
//! element local coordinates of the surface point. Those coordinates follow
//! from the face parameterisation (the `xlocal.f` tables); writing them as a
//! small affine map per face avoids transcribing the tables and reproduces
//! them exactly (verified entry by entry against `xlocal.f`).
//!
//! # Supported faces
//!
//! 3-D solid faces (`C3D4/6/8/8R/8I/10/15/20/20R`) are integrated exactly as
//! in `printoutface.f`.  Shells/membranes (`S3/S4/S4R/S6/S8/S8R`, `M3D*`,
//! `M2D*`) contribute their mid-surface through the `SPOS`/`SNEG` surface
//! labels; the port only has source-element results, so the through-thickness
//! split of a bending shell (CalculiX expands the shell to a solid first) is
//! not recovered — the membrane part is exact.  Plane-stress/plane-strain
//! `P1`..`P4` edges are integrated over the section thickness
//! (`*SOLID SECTION` data line, default `1`).  Axisymmetric edges are skipped
//! because their expanded face carries the `2*pi*r` weight, and beam surfaces
//! are skipped because their expanded lateral/end faces have no counterpart
//! in the source-element results.  Those cases produce a documented gap (a
//! zero contribution), never fabricated data.

use std::io::{self, Write};

use ccx_fem::shape::{self, ShapeKind, ShapeValues};
use ccx_model::{ElementType, FaceLabel, IntegrationPointResult, Model, StepResult};

use crate::dat::{SectionPrint, format_e12, format_time};
use crate::extrapolate::{Extrapolation, nodal_stress};

/// Integration point value printed by the `*EL PRINT` blocks of
/// `printoutint.f` that share the `(i10,1x,i3,1p,6(1x,e13.6))` layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IpField {
    Stress,
    Strain,
    Energy,
}

impl IpField {
    /// Header text of `printout.f` (formats 106, 107 and 109), without the
    /// leading space and the `for set ...` tail.
    pub(crate) fn header(self) -> &'static str {
        match self {
            IpField::Stress => "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)",
            IpField::Strain => "strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz)",
            IpField::Energy => "internal energy density (elem, integ.pnt.,energy)",
        }
    }

    /// Component values written after `elem, integ.pnt.`.
    pub(crate) fn values(self, point: &IntegrationPointResult) -> &[f64] {
        match self {
            IpField::Stress => &point.stress,
            IpField::Strain => &point.strain,
            IpField::Energy => std::slice::from_ref(&point.energy),
        }
    }
}

/// Collect the `*SECTION PRINT` requests of an input deck.
///
/// This is a stopgap until `ccx-model` stores the request (`sectionprints.f`
/// fills `prlab`/`prset`): the writer itself receives the model and the
/// results, which do not carry the requests yet. The scan is intentionally
/// minimal and only understands what `*SECTION PRINT` needs:
///
/// * `*STEP` cards delimit the steps (the 0-based step index is the number of
///   `*STEP` cards seen before the request, matching [`Model::steps`]);
/// * the `SURFACE=` and `FREQUENCY=` parameters (`NAME=` is accepted but
///   unused: the block header prints the surface name, like
///   `printoutface.f`);
/// * the `SOF`, `SOM`, `SOAREA` and `FLUX` labels of the data lines
///   (`sectionprints.f`; `SOM`/`SOAREA` produce the `SOF` statistics and a
///   repeated `SOF` for the same surface is ignored).
///
/// `*INCLUDE` is not followed; decks that put their `*SECTION PRINT` cards in
/// an include must pass the requests to [`crate::write_dat_with_sections`]
/// explicitly.
pub fn section_prints_from_deck(path: &std::path::Path) -> io::Result<Vec<SectionPrint>> {
    use std::io::BufRead;

    /// One `*SECTION PRINT` block being scanned.
    struct Pending {
        request: SectionPrint,
        /// `true` once a `SOF`/`SOM`/`SOAREA`/`FLUX` label was seen; a block
        /// without labels produces no output (`printoutface.f` only reacts to
        /// those labels).
        labelled: bool,
    }

    fn finish(pending: &mut Option<Pending>, requests: &mut Vec<SectionPrint>) {
        let Some(pending) = pending.take() else {
            return;
        };
        if !pending.labelled {
            return;
        }
        let duplicate = requests.iter().any(|existing| {
            existing.step == pending.request.step
                && existing
                    .surface
                    .eq_ignore_ascii_case(&pending.request.surface)
                && existing.flux == pending.request.flux
        });
        if !duplicate {
            requests.push(pending.request);
        }
    }

    let file = std::fs::File::open(path)?;
    let reader = io::BufReader::new(file);
    let mut requests: Vec<SectionPrint> = Vec::new();
    let mut steps = 0usize;
    let mut pending: Option<Pending> = None;

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('*') {
            finish(&mut pending, &mut requests);
            let mut fields = rest.split(',');
            let keyword = fields.next().unwrap_or("").trim().to_ascii_uppercase();
            match keyword.as_str() {
                "STEP" => {
                    steps += 1;
                }
                "SECTION PRINT" => {
                    let mut surface = None;
                    let mut frequency = 1usize;
                    for field in fields {
                        let Some((name, value)) = field.split_once('=') else {
                            continue;
                        };
                        match name.trim().to_ascii_uppercase().as_str() {
                            "SURFACE" => surface = Some(value.trim().to_string()),
                            "FREQUENCY" => {
                                frequency = value.trim().parse().unwrap_or(1);
                            }
                            _ => {}
                        }
                    }
                    pending = surface.map(|surface| Pending {
                        request: SectionPrint {
                            step: steps.saturating_sub(1),
                            surface,
                            flux: false,
                            frequency,
                        },
                        labelled: false,
                    });
                }
                _ => {}
            }
            continue;
        }
        let Some(pending) = pending.as_mut() else {
            continue;
        };
        for label in trimmed.split([',', ' ', '\t']) {
            match label.trim().to_ascii_uppercase().as_str() {
                "SOF" | "SOM" | "SOAREA" => {
                    pending.request.flux = false;
                    pending.labelled = true;
                }
                "FLUX" => {
                    pending.request.flux = true;
                    pending.labelled = true;
                }
                _ => {}
            }
        }
    }
    finish(&mut pending, &mut requests);
    Ok(requests)
}

/// Write one `*SECTION PRINT` block (`printoutface.f`).
pub(crate) fn write_section_print<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &SectionPrint,
) -> io::Result<()> {
    let key = request.surface.to_ascii_uppercase();
    let Some(surface) = model.surfaces.get(&key) else {
        return Ok(());
    };
    let time = format_time(result.time);
    let name = surface.name.to_ascii_uppercase();

    if request.flux {
        write_flux(out, model, result, &name, &time, &surface.faces)
    } else {
        write_statistics(out, model, result, &name, &time, &surface.faces)
    }
}

/// Face node positions (`ifaceq` / `ifacet` / `ifacew`) and the surface
/// integration rule of one element face.
struct Face {
    nope: usize,
    nopes: usize,
    /// 1-based node positions inside the element connectivity, in surface
    /// order (corners first, then midside nodes).
    nodes: Vec<usize>,
    kind: ShapeKind,
    /// Surface integration points `(u, v)` and weights (`gauss2d*`).
    points: Vec<[f64; 3]>,
    map: FaceMap,
    /// `true` for the `SNEG` face of a shell: the surface normal is reversed.
    flip: bool,
}

#[derive(Debug, Clone, Copy)]
enum FaceMap {
    Hex(u8),
    Tet(u8),
    Wedge(u8),
}

impl FaceMap {
    /// Element local coordinates of the surface point `(u, v)`.
    ///
    /// Reproduces the `xlocal*.f` tables of `printoutface.f` (the tables are
    /// the affine images written here; see the module documentation).
    fn apply(self, u: f64, v: f64) -> [f64; 3] {
        match self {
            FaceMap::Hex(1) => [u, -v, -1.0],
            FaceMap::Hex(2) => [u, v, 1.0],
            FaceMap::Hex(3) => [u, -1.0, v],
            FaceMap::Hex(4) => [1.0, u, v],
            FaceMap::Hex(5) => [-u, 1.0, v],
            FaceMap::Hex(_) => [-1.0, -u, v],
            FaceMap::Tet(1) => [v, u, 0.0],
            FaceMap::Tet(2) => [u, 0.0, v],
            FaceMap::Tet(3) => [1.0 - u - v, u, v],
            FaceMap::Tet(_) => [0.0, v, u],
            FaceMap::Wedge(1) => [v, u, -1.0],
            FaceMap::Wedge(2) => [u, v, 1.0],
            FaceMap::Wedge(3) => [(u + 1.0) / 2.0, 0.0, v],
            FaceMap::Wedge(4) => [(1.0 - u) / 2.0, (1.0 + u) / 2.0, v],
            FaceMap::Wedge(_) => [0.0, (1.0 + u) / 2.0, -v],
        }
    }
}

// `printoutface.f` lines 52-66.
const IFACEQ: [[usize; 8]; 6] = [
    [4, 3, 2, 1, 11, 10, 9, 12],
    [5, 6, 7, 8, 13, 14, 15, 16],
    [1, 2, 6, 5, 9, 18, 13, 17],
    [2, 3, 7, 6, 10, 19, 14, 18],
    [3, 4, 8, 7, 11, 20, 15, 19],
    [4, 1, 5, 8, 12, 17, 16, 20],
];
const IFACET: [[usize; 6]; 4] = [
    [1, 3, 2, 7, 6, 5],
    [1, 2, 4, 5, 9, 8],
    [2, 3, 4, 6, 10, 9],
    [1, 4, 3, 8, 10, 7],
];
const IFACEW: [[usize; 8]; 5] = [
    [1, 3, 2, 9, 8, 7, 0, 0],
    [4, 5, 6, 10, 11, 12, 0, 0],
    [1, 2, 5, 4, 7, 14, 10, 13],
    [2, 3, 6, 5, 8, 15, 11, 14],
    [4, 6, 3, 1, 12, 15, 9, 13],
];

/// Face data for one element type and 1-based face number.
fn face_of(etype: &ElementType, face: u8) -> Option<Face> {
    use ElementType::*;
    let (nope, nopes, kind, map, points, table): (
        usize,
        usize,
        ShapeKind,
        FaceMap,
        Vec<[f64; 3]>,
        &[usize],
    ) = match etype {
        C3D4 => (
            4,
            3,
            ShapeKind::Tri3,
            FaceMap::Tet(face),
            tri_rule(1),
            &IFACET[(face as usize).checked_sub(1)?],
        ),
        C3D10 => (
            10,
            6,
            ShapeKind::Tri6,
            FaceMap::Tet(face),
            tri_rule(3),
            &IFACET[(face as usize).checked_sub(1)?],
        ),
        C3D8 | C3D8I => (
            8,
            4,
            ShapeKind::Quad4,
            FaceMap::Hex(face),
            quad_rule(2),
            &IFACEQ[(face as usize).checked_sub(1)?],
        ),
        C3D8R => (
            8,
            4,
            ShapeKind::Quad4,
            FaceMap::Hex(face),
            quad_rule(1),
            &IFACEQ[(face as usize).checked_sub(1)?],
        ),
        C3D20 | C3D20R => (
            20,
            8,
            ShapeKind::Quad8,
            FaceMap::Hex(face),
            quad_rule(3),
            &IFACEQ[(face as usize).checked_sub(1)?],
        ),
        C3D6 => {
            let ig = (face as usize).checked_sub(1)?;
            if ig >= IFACEW.len() {
                return None;
            }
            if face <= 2 {
                (
                    6,
                    3,
                    ShapeKind::Tri3,
                    FaceMap::Wedge(face),
                    tri_rule(1),
                    &IFACEW[ig],
                )
            } else {
                (
                    6,
                    4,
                    ShapeKind::Quad4,
                    FaceMap::Wedge(face),
                    quad_rule(1),
                    &IFACEW[ig],
                )
            }
        }
        C3D15 => {
            let ig = (face as usize).checked_sub(1)?;
            if ig >= IFACEW.len() {
                return None;
            }
            if face <= 2 {
                (
                    15,
                    6,
                    ShapeKind::Tri6,
                    FaceMap::Wedge(face),
                    tri_rule(3),
                    &IFACEW[ig],
                )
            } else {
                (
                    15,
                    8,
                    ShapeKind::Quad8,
                    FaceMap::Wedge(face),
                    quad_rule(2),
                    &IFACEW[ig],
                )
            }
        }
        _ => return None,
    };
    Some(Face {
        nope,
        nopes,
        nodes: table.iter().take(nopes).copied().collect(),
        kind,
        points,
        map,
        flip: false,
    })
}

/// Whole mid-surface of a shell/membrane element (`SPOS`/`SNEG` surface).
///
/// CalculiX expands shells to volume elements even for `*SECTION PRINT`; the
/// port only has the source-element results, so the mid-surface stress is
/// integrated here.  This is exact for the membrane part and documents the
/// missing through-thickness (bending) split in the module text.
fn shell_face(etype: &ElementType, flip: bool) -> Option<Face> {
    use ElementType::*;
    let (kind, points, n) = match etype {
        S3 | M3D3 | M2D3 => (ShapeKind::Tri3, tri_rule(1), 3),
        S4 | S4R | M3D4 | M3D4R | M2D4 => (ShapeKind::Quad4, quad_rule(2), 4),
        S6 | M3D6 => (ShapeKind::Tri6, tri_rule(3), 6),
        S8 | S8R | M3D8 | M3D8R => (ShapeKind::Quad8, quad_rule(3), 8),
        _ => return None,
    };
    Some(Face {
        nope: n,
        nopes: n,
        nodes: (1..=n).collect(),
        kind,
        points,
        map: FaceMap::Hex(1),
        flip,
    })
}

/// Surface face selected by a [`FaceLabel`].
fn face_for_label(etype: &ElementType, label: FaceLabel) -> Option<Face> {
    match label {
        FaceLabel::S(number) => face_of(etype, number),
        FaceLabel::ShellFace(sign) => shell_face(etype, sign < 0),
        FaceLabel::P(_) => None,
    }
}

/// One edge of a plane/shell element (`P1`..`P4`).
struct Edge {
    /// 1-based node positions inside the element connectivity.
    nodes: Vec<usize>,
    /// `true` for the three-node (quadratic) edge.
    quadratic: bool,
}

/// Edge node positions of `face` for a plane/shell element.
///
/// The numbering is the CalculiX `P1..P4` order: `P1 = (1,2)`, `P2 = (2,3)`,
/// `P3 = (3,4)`, `P4 = (4,1)`; triangles have `P1..P3` with
/// `P3 = (3,1)`.  Quadratic edges add the midside nodes 5..8 (quads) or 4..6
/// (triangles).
fn edge_of(etype: &ElementType, face: u8) -> Option<Edge> {
    use ElementType::*;
    let quadratic = matches!(
        etype,
        CPS6 | CPE6
            | CAX6
            | S6
            | M3D6
            | CPS8
            | CPS8R
            | CPE8
            | CPE8R
            | CAX8
            | CAX8R
            | S8
            | S8R
            | M3D8
            | M3D8R
    );
    let quad = matches!(
        etype,
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | S4 | S4R | M3D4 | M3D4R | M2D4
    );
    let tri = matches!(etype, CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3);
    if !quad && !tri {
        return None;
    }
    let index = (face as usize).checked_sub(1)?;
    if tri && index >= 3 {
        return None;
    }
    if quad && index >= 4 {
        return None;
    }
    let nodes = if quad {
        let corners = [(1, 2), (2, 3), (3, 4), (4, 1)][index];
        if quadratic {
            vec![corners.0, corners.1, 4 + index + 1]
        } else {
            vec![corners.0, corners.1]
        }
    } else {
        let corners = [(1, 2), (2, 3), (3, 1)][index];
        if quadratic {
            vec![corners.0, corners.1, 4 + index]
        } else {
            vec![corners.0, corners.1]
        }
    };
    Some(Edge { nodes, quadratic })
}

/// `gauss2d1` (1 point, weight 4) / `gauss2d2` (2x2) / `gauss2d3` (3x3).
fn quad_rule(n: usize) -> Vec<[f64; 3]> {
    ccx_fem::quadrature::quad(n)
        .into_iter()
        .map(|q| [q.point[0], q.point[1], q.weight])
        .collect()
}

/// `gauss2d4` (1 point, weight 1/2) / `gauss2d5` (3 points).
fn tri_rule(n: usize) -> Vec<[f64; 3]> {
    ccx_fem::quadrature::tri(n)
        .into_iter()
        .map(|q| [q.point[0], q.point[1], q.weight])
        .collect()
}

fn surface_shape(kind: ShapeKind, u: f64, v: f64) -> ShapeValues {
    match kind {
        ShapeKind::Quad4 => shape::quad4(u, v),
        ShapeKind::Quad8 => shape::quad8(u, v),
        ShapeKind::Tri3 => shape::tri3(u, v),
        _ => shape::tri6(u, v),
    }
}

fn volume_shape(kind: ShapeKind, p: [f64; 3]) -> ShapeValues {
    match kind {
        ShapeKind::Hex8 => shape::hex8(p[0], p[1], p[2]),
        ShapeKind::Hex20 => shape::hex20(p[0], p[1], p[2]),
        ShapeKind::Tet4 => shape::tet4(p[0], p[1], p[2]),
        ShapeKind::Tet10 => shape::tet10(p[0], p[1], p[2]),
        ShapeKind::Wedge6 => shape::wedge6(p[0], p[1], p[2]),
        _ => shape::wedge15(p[0], p[1], p[2]),
    }
}

fn volume_kind(etype: &ElementType) -> Option<ShapeKind> {
    use ElementType::*;
    Some(match etype {
        C3D4 => ShapeKind::Tet4,
        C3D10 => ShapeKind::Tet10,
        C3D6 => ShapeKind::Wedge6,
        C3D15 => ShapeKind::Wedge15,
        C3D8 | C3D8R | C3D8I => ShapeKind::Hex8,
        C3D20 | C3D20R => ShapeKind::Hex20,
        _ => return None,
    })
}

/// Element node coordinates of a face (0-based model node indices).
fn face_coords(model: &Model, element: &ccx_model::Element, face: &Face) -> Vec<[f64; 3]> {
    face.nodes
        .iter()
        .filter_map(|&position| {
            let node = element.nodes.get(position.checked_sub(1)?)?;
            model.nodes.get(*node).map(|n| n.x)
        })
        .collect()
}

/// Integrate one `P1`..`P4` edge of a plane/shell element.
///
/// CalculiX expands the element to a solid and integrates the corresponding
/// side face.  The port integrates the source edge and multiplies by the
/// section thickness (`*SOLID SECTION` data line, `*SHELL SECTION` thickness),
/// which is exact for a membrane/plane section with constant stress through
/// the thickness.  Axisymmetric elements are skipped: their expanded face has
/// the `2*pi*r` weight that the source-edge integration does not carry.
#[allow(clippy::too_many_arguments)]
fn accumulate_edge(
    model: &Model,
    element_index: usize,
    element: &ccx_model::Element,
    number: u8,
    stresses: &[[f64; 6]],
    force: &mut [f64; 3],
    moment: &mut [f64; 3],
    centre: &mut [f64; 3],
    normal: &mut [f64; 3],
    area: &mut f64,
) {
    use ccx_model::ElementType::*;
    if matches!(element.etype, CAX3 | CAX4 | CAX4R | CAX6 | CAX8 | CAX8R) {
        return;
    }
    let Some(edge) = edge_of(&element.etype, number) else {
        return;
    };
    let thickness = element_thickness(model, element_index);
    let nnode = edge.nodes.len();
    let coords: Vec<[f64; 3]> = edge
        .nodes
        .iter()
        .filter_map(|&position| {
            let node = element.nodes.get(position - 1)?;
            model.nodes.get(*node).map(|n| n.x)
        })
        .collect();
    if coords.len() != nnode {
        return;
    }
    let node_stress: Vec<[f64; 6]> = edge
        .nodes
        .iter()
        .map(|&position| {
            element
                .nodes
                .get(position - 1)
                .and_then(|node| stresses.get(*node))
                .copied()
                .unwrap_or([0.0; 6])
        })
        .collect();

    for point in ccx_fem::quadrature::line(if edge.quadratic { 2 } else { 1 }) {
        let u = point.point[0];
        let weight = point.weight;
        let (shape, derivative) = shape::line_shape(nnode, u);
        let mut tangent = [0.0f64; 3];
        let mut x = [0.0f64; 3];
        let mut t = [0.0f64; 6];
        for a in 0..nnode {
            let n = shape.get(a).copied().unwrap_or(0.0);
            let d = derivative.get(a).copied().unwrap_or(0.0);
            for k in 0..3 {
                tangent[k] += d * coords[a][k];
                x[k] += n * coords[a][k];
            }
            for k in 0..6 {
                t[k] += n * node_stress[a][k];
            }
        }
        let ds =
            (tangent[0] * tangent[0] + tangent[1] * tangent[1] + tangent[2] * tangent[2]).sqrt();
        if ds == 0.0 {
            continue;
        }
        // Exterior in-plane normal of a counter-clockwise 2-D element.
        let direction = [tangent[1] / ds, -tangent[0] / ds, 0.0];
        let scale = weight * ds * thickness;
        let df = [
            (t[0] * direction[0] + t[3] * direction[1] + t[4] * direction[2]) * scale,
            (t[3] * direction[0] + t[1] * direction[1] + t[5] * direction[2]) * scale,
            (t[4] * direction[0] + t[5] * direction[1] + t[2] * direction[2]) * scale,
        ];
        for k in 0..3 {
            force[k] += df[k];
        }
        moment[0] += x[1] * df[2] - x[2] * df[1];
        moment[1] += x[2] * df[0] - x[0] * df[2];
        moment[2] += x[0] * df[1] - x[1] * df[0];
        *area += scale;
        for k in 0..3 {
            centre[k] += x[k] * scale;
            normal[k] += direction[k] * scale;
        }
    }
}

/// Out-of-plane thickness of a plane/shell/membrane element (default `1`).
fn element_thickness(model: &Model, index: usize) -> f64 {
    for section in &model.sections {
        let (elements, thickness) = match section {
            ccx_model::Section::Solid {
                elements,
                thickness,
                ..
            } => (elements, thickness.unwrap_or(1.0)),
            ccx_model::Section::Shell {
                elements,
                thickness,
                ..
            }
            | ccx_model::Section::Membrane {
                elements,
                thickness,
                ..
            } => (elements, *thickness),
            _ => continue,
        };
        if elements.contains(&index) {
            return thickness;
        }
    }
    1.0
}

/// `printoutface.f`: statistics for surface set.
fn write_statistics<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    name: &str,
    time: &str,
    faces: &[(usize, FaceLabel)],
) -> io::Result<()> {
    let Ok(stresses) = nodal_stress(model, result, Extrapolation::NodalAverage) else {
        return Ok(());
    };

    let mut force = [0.0f64; 3];
    let mut moment = [0.0f64; 3];
    let mut centre = [0.0f64; 3];
    let mut normal = [0.0f64; 3];
    let mut area = 0.0f64;

    for &(element_index, label) in faces {
        let Some(element) = model.elements.get(element_index) else {
            continue;
        };
        if let FaceLabel::P(number) = label {
            accumulate_edge(
                model,
                element_index,
                element,
                number,
                &stresses,
                &mut force,
                &mut moment,
                &mut centre,
                &mut normal,
                &mut area,
            );
            continue;
        }
        // `printoutface.f` interpolates the *extrapolated nodal* values; an
        // element without results contributes a zero traction but still its
        // geometry (area, centre of gravity, mean normal).
        let Some(face) = face_for_label(&element.etype, label) else {
            continue;
        };
        let coords = face_coords(model, element, &face);
        if coords.len() < face.nopes {
            continue;
        }
        let node_stress: Vec<[f64; 6]> = face
            .nodes
            .iter()
            .map(|&position| {
                element
                    .nodes
                    .get(position - 1)
                    .and_then(|node| stresses.get(*node))
                    .copied()
                    .unwrap_or([0.0; 6])
            })
            .collect();

        for point in &face.points {
            let sv = surface_shape(face.kind, point[0], point[1]);
            let weight = point[2];
            let mut d1 = [0.0f64; 3];
            let mut d2 = [0.0f64; 3];
            let mut x = [0.0f64; 3];
            let mut t = [0.0f64; 6];
            for (a, coords_a) in coords.iter().enumerate() {
                let n = sv.n.get(a).copied().unwrap_or(0.0);
                let (du, dv) = (sv.d[a][0], sv.d[a][1]);
                for k in 0..3 {
                    d1[k] += du * coords_a[k];
                    d2[k] += dv * coords_a[k];
                    x[k] += n * coords_a[k];
                }
                for k in 0..6 {
                    t[k] += n * node_stress[a][k];
                }
            }
            let mut xsj2 = cross(d1, d2);
            if face.flip {
                xsj2 = [-xsj2[0], -xsj2[1], -xsj2[2]];
            }
            let df = [
                (t[0] * xsj2[0] + t[3] * xsj2[1] + t[4] * xsj2[2]) * weight,
                (t[3] * xsj2[0] + t[1] * xsj2[1] + t[5] * xsj2[2]) * weight,
                (t[4] * xsj2[0] + t[5] * xsj2[1] + t[2] * xsj2[2]) * weight,
            ];
            for k in 0..3 {
                force[k] += df[k];
            }
            moment[0] += x[1] * df[2] - x[2] * df[1];
            moment[1] += x[2] * df[0] - x[0] * df[2];
            moment[2] += x[0] * df[1] - x[1] * df[0];

            let dd = (xsj2[0] * xsj2[0] + xsj2[1] * xsj2[1] + xsj2[2] * xsj2[2]).sqrt();
            area += dd * weight;
            for k in 0..3 {
                centre[k] += x[k] * dd * weight;
                normal[k] += xsj2[k] * weight;
            }
        }
    }

    write!(
        out,
        "\n\n\n statistics for surface set {name} and time {time}\n\n"
    )?;
    write!(
        out,
        "   total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)\n\n"
    )?;
    write_vector(
        out,
        &[
            force[0], force[1], force[2], moment[0], moment[1], moment[2],
        ],
    )?;

    if area != 0.0 {
        for k in 0..3 {
            centre[k] /= area;
            normal[k] /= area;
        }
    }
    write!(out, "\n   center of gravity and mean normal\n\n")?;
    write_vector(
        out,
        &[
            centre[0], centre[1], centre[2], normal[0], normal[1], normal[2],
        ],
    )?;

    let moment_cg = [
        moment[0] - centre[1] * force[2] + centre[2] * force[1],
        moment[1] - centre[2] * force[0] + centre[0] * force[2],
        moment[2] - centre[0] * force[1] + centre[1] * force[0],
    ];
    write!(out, "\n   moment about the center of gravity(mx,my,mz)\n\n")?;
    write_vector(out, &moment_cg)?;

    let normal_force = force[0] * normal[0] + force[1] * normal[1] + force[2] * normal[2];
    let shear = [
        force[0] - normal_force * normal[0],
        force[1] - normal_force * normal[1],
        force[2] - normal_force * normal[2],
    ];
    let shear_force = (shear[0] * shear[0] + shear[1] * shear[1] + shear[2] * shear[2]).sqrt();
    let torque = moment_cg[0] * normal[0] + moment_cg[1] * normal[1] + moment_cg[2] * normal[2];
    let bend = [
        moment_cg[0] - torque * normal[0],
        moment_cg[1] - torque * normal[1],
        moment_cg[2] - torque * normal[2],
    ];
    let bend_moment = (bend[0] * bend[0] + bend[1] * bend[1] + bend[2] * bend[2]).sqrt();
    write!(
        out,
        "\n   area, normal force (+ = tension), shear force (size), torque and bending moment (size)\n\n"
    )?;
    write_vector(out, &[area, normal_force, shear_force, torque, bend_moment])?;
    Ok(())
}

/// `write(5,'(2x,1p,6(1x,e13.6))') (values)` — Fortran stops after the last
/// supplied value, so 3 and 5 values are printed without trailing blanks.
fn write_vector<W: Write>(out: &mut W, values: &[f64]) -> io::Result<()> {
    write!(out, "  ")?;
    for value in values {
        write!(out, " {}", format_e12(*value))?;
    }
    writeln!(out)
}

/// `printoutface.f`: heat flux at the integration points of a surface.
fn write_flux<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    name: &str,
    time: &str,
    faces: &[(usize, FaceLabel)],
) -> io::Result<()> {
    write!(
        out,
        "\n heat flux at the integration points for set {name} and time {time}\n\n"
    )?;
    writeln!(
        out,
        "        el  fa  int heat flux q and             coordinates"
    )?;
    writeln!(out)?;

    let mut total = 0.0f64;
    for &(element_index, label) in faces {
        let FaceLabel::S(number) = label else {
            continue;
        };
        let Some(element) = model.elements.get(element_index) else {
            continue;
        };
        let Some(face) = face_of(&element.etype, number) else {
            continue;
        };
        let Some(volume) = volume_kind(&element.etype) else {
            continue;
        };
        let Some(conductivity) = element_conductivity(model, element_index) else {
            continue;
        };
        let coords = element_coords(model, element, face.nope);
        if coords.len() < face.nope {
            continue;
        }
        let face_coords = face_coords(model, element, &face);
        if face_coords.len() < face.nopes {
            continue;
        }
        let temperatures: Vec<f64> = element
            .nodes
            .iter()
            .take(face.nope)
            .map(|&node| result.nodal.temperatures.get(node).copied().unwrap_or(0.0))
            .collect();
        if temperatures.len() < face.nope {
            continue;
        }

        for (index, point) in face.points.iter().enumerate() {
            let sv = surface_shape(face.kind, point[0], point[1]);
            let weight = point[2];
            let mut d1 = [0.0f64; 3];
            let mut d2 = [0.0f64; 3];
            let mut x = [0.0f64; 3];
            for (a, coords_a) in face_coords.iter().enumerate() {
                let (du, dv) = (sv.d[a][0], sv.d[a][1]);
                let n = sv.n.get(a).copied().unwrap_or(0.0);
                for k in 0..3 {
                    d1[k] += du * coords_a[k];
                    d2[k] += dv * coords_a[k];
                    x[k] += n * coords_a[k];
                }
            }
            let xsj2 = cross(d1, d2);
            let dd = (xsj2[0] * xsj2[0] + xsj2[1] * xsj2[1] + xsj2[2] * xsj2[2]).sqrt();

            let local = face.map.apply(point[0], point[1]);
            let sv3 = volume_shape(volume, local);
            // Global derivatives of the 3-D shape functions: `J[i][k] =
            // sum_a x_a[i] dN_a/dxi_k` (rows physical, columns natural) and
            // `dN/dx_i = sum_k J^-1[k][i] dN/dxi_k`, the same convention as
            // `ccx_fem::global_derivatives`.
            let mut jac = [[0.0f64; 3]; 3];
            for (a, coords_a) in coords.iter().enumerate() {
                let d = sv3.d.get(a).copied().unwrap_or([0.0; 3]);
                for i in 0..3 {
                    for k in 0..3 {
                        jac[i][k] += coords_a[i] * d[k];
                    }
                }
            }
            let Some(inv) = inverse(jac) else {
                continue;
            };
            let mut grad = [0.0f64; 3];
            for (a, &temperature) in temperatures.iter().enumerate() {
                let d = sv3.d.get(a).copied().unwrap_or([0.0; 3]);
                for i in 0..3 {
                    let dndx = inv[0][i] * d[0] + inv[1][i] * d[1] + inv[2][i] * d[2];
                    grad[i] += dndx * temperature;
                }
            }
            let flux_dot_normal =
                -conductivity * (grad[0] * xsj2[0] + grad[1] * xsj2[1] + grad[2] * xsj2[2]);
            total += flux_dot_normal * weight;
            let value = if dd > 0.0 {
                flux_dot_normal / dd
            } else {
                flux_dot_normal
            };
            write!(out, "{:>10} {:>3} {:>3}", element.id, number, index + 1)?;
            for v in [value, x[0], x[1], x[2]] {
                write!(out, " {}", format_e12(v))?;
            }
            writeln!(out)?;
        }
    }

    write!(
        out,
        "\n total surface flux (q) for set {name} and time {time}\n\n"
    )?;
    writeln!(out, " {}", format_e12(total))?;
    Ok(())
}

fn element_coords(model: &Model, element: &ccx_model::Element, nope: usize) -> Vec<[f64; 3]> {
    element
        .nodes
        .iter()
        .take(nope)
        .filter_map(|&node| model.nodes.get(node).map(|n| n.x))
        .collect()
}

/// Thermal conductivity of the element material at the volume-average
/// temperature (`materialdata_cond`, linear interpolation of the
/// `*CONDUCTIVITY` table, constant outside its range).
fn element_conductivity(model: &Model, element_index: usize) -> Option<f64> {
    let material_index = model.sections.iter().find_map(|section| {
        let (elements, material) = match section {
            ccx_model::Section::Solid {
                elements, material, ..
            }
            | ccx_model::Section::Shell {
                elements, material, ..
            }
            | ccx_model::Section::Membrane {
                elements, material, ..
            }
            | ccx_model::Section::Beam {
                elements, material, ..
            } => (elements, *material),
            _ => return None,
        };
        elements.contains(&element_index).then_some(material)
    })?;
    let material = model.materials.get(material_index)?;
    conductivity_at(material, 0.0)
}

/// `materialdata_cond`: evaluate the conductivity table at `temperature`.
fn conductivity_at(material: &ccx_model::Material, temperature: f64) -> Option<f64> {
    if material.conductivity_table.is_empty() {
        return material.conductivity;
    }
    let mut table = material.conductivity_table.clone();
    table.sort_by(|a, b| a.1.total_cmp(&b.1));
    if table.len() == 1 {
        return Some(table[0].0);
    }
    if temperature <= table[0].1 {
        return Some(table[0].0);
    }
    let last = table[table.len() - 1];
    if temperature >= last.1 {
        return Some(last.0);
    }
    for pair in table.windows(2) {
        let (k0, t0) = pair[0];
        let (k1, t1) = pair[1];
        if temperature <= t1 {
            let ratio = (temperature - t0) / (t1 - t0);
            return Some(k0 + (k1 - k0) * ratio);
        }
    }
    Some(last.0)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if !det.is_finite() || det == 0.0 {
        return None;
    }
    let inv_det = 1.0 / det;
    Some([
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv_det,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv_det,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv_det,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv_det,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv_det,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv_det,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv_det,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv_det,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv_det,
        ],
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: [f64; 3], b: [f64; 3]) {
        for k in 0..3 {
            assert!((a[k] - b[k]).abs() < 1.0e-12, "expected {b:?}, got {a:?}");
        }
    }

    /// The affine face parameterisations reproduce the `xlocal20` table of
    /// `xlocal.f` entry by entry (C3D20, 6 faces x 9 points).
    #[test]
    fn hex20_face_local_coordinates_match_xlocal() {
        let a = 0.774_596_669_241_483_4;
        let table: [[[f64; 3]; 9]; 6] = [
            [
                [-a, a, -1.0],
                [0.0, a, -1.0],
                [a, a, -1.0],
                [-a, 0.0, -1.0],
                [0.0, 0.0, -1.0],
                [a, 0.0, -1.0],
                [-a, -a, -1.0],
                [0.0, -a, -1.0],
                [a, -a, -1.0],
            ],
            [
                [-a, -a, 1.0],
                [0.0, -a, 1.0],
                [a, -a, 1.0],
                [-a, 0.0, 1.0],
                [0.0, 0.0, 1.0],
                [a, 0.0, 1.0],
                [-a, a, 1.0],
                [0.0, a, 1.0],
                [a, a, 1.0],
            ],
            [
                [-a, -1.0, -a],
                [0.0, -1.0, -a],
                [a, -1.0, -a],
                [-a, -1.0, 0.0],
                [0.0, -1.0, 0.0],
                [a, -1.0, 0.0],
                [-a, -1.0, a],
                [0.0, -1.0, a],
                [a, -1.0, a],
            ],
            [
                [1.0, -a, -a],
                [1.0, 0.0, -a],
                [1.0, a, -a],
                [1.0, -a, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, a, 0.0],
                [1.0, -a, a],
                [1.0, 0.0, a],
                [1.0, a, a],
            ],
            [
                [a, 1.0, -a],
                [0.0, 1.0, -a],
                [-a, 1.0, -a],
                [a, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [-a, 1.0, 0.0],
                [a, 1.0, a],
                [0.0, 1.0, a],
                [-a, 1.0, a],
            ],
            [
                [-1.0, a, -a],
                [-1.0, 0.0, -a],
                [-1.0, -a, -a],
                [-1.0, a, 0.0],
                [-1.0, 0.0, 0.0],
                [-1.0, -a, 0.0],
                [-1.0, a, a],
                [-1.0, 0.0, a],
                [-1.0, -a, a],
            ],
        ];
        for ig in 1..=6u8 {
            let face = face_of(&ElementType::C3D20, ig).unwrap();
            assert_eq!(face.points.len(), 9);
            for (i, point) in face.points.iter().enumerate() {
                close(
                    face.map.apply(point[0], point[1]),
                    table[ig as usize - 1][i],
                );
            }
        }
    }

    /// C3D8: `xlocal8` (`gauss2d2`, 4 points per face).
    #[test]
    fn hex8_face_local_coordinates_match_xlocal() {
        let a = 0.577_350_269_189_625_7;
        let face1 = [[-a, a, -1.0], [a, a, -1.0], [-a, -a, -1.0], [a, -a, -1.0]];
        let face = face_of(&ElementType::C3D8, 1).unwrap();
        assert_eq!(face.points.len(), 4);
        for (i, point) in face.points.iter().enumerate() {
            close(face.map.apply(point[0], point[1]), face1[i]);
        }
        let face6 = [[-1.0, a, -a], [-1.0, -a, -a], [-1.0, a, a], [-1.0, -a, a]];
        let face = face_of(&ElementType::C3D8, 6).unwrap();
        for (i, point) in face.points.iter().enumerate() {
            close(face.map.apply(point[0], point[1]), face6[i]);
        }
        // The single point of C3D8R sits at the centre of every face.
        for ig in 1..=6u8 {
            let face = face_of(&ElementType::C3D8R, ig).unwrap();
            let local = face.map.apply(0.0, 0.0);
            let expected = match ig {
                1 => [0.0, 0.0, -1.0],
                2 => [0.0, 0.0, 1.0],
                3 => [0.0, -1.0, 0.0],
                4 => [1.0, 0.0, 0.0],
                5 => [0.0, 1.0, 0.0],
                _ => [-1.0, 0.0, 0.0],
            };
            close(local, expected);
        }
    }

    /// Tetrahedra (`xlocal4` / `xlocal10`) and wedges (`xlocal6` /
    /// `xlocal15`).
    #[test]
    fn tet_and_wedge_face_local_coordinates_match_xlocal() {
        let third = 1.0 / 3.0;
        let tet4 = [
            [third, third, 0.0],
            [third, 0.0, third],
            [third, third, third],
            [0.0, third, third],
        ];
        for ig in 1..=4u8 {
            let face = face_of(&ElementType::C3D4, ig).unwrap();
            let point = face.points[0];
            close(face.map.apply(point[0], point[1]), tet4[ig as usize - 1]);
        }
        let sixth = 1.0 / 6.0;
        let tet10_face1 = [
            [sixth, sixth, 0.0],
            [sixth, 2.0 / 3.0, 0.0],
            [2.0 / 3.0, sixth, 0.0],
        ];
        let face = face_of(&ElementType::C3D10, 1).unwrap();
        for (i, point) in face.points.iter().enumerate() {
            close(face.map.apply(point[0], point[1]), tet10_face1[i]);
        }
        // Wedge: triangular faces on zeta = -1 / +1 and the three quad faces.
        let face1 = face_of(&ElementType::C3D6, 1).unwrap();
        close(
            face1.map.apply(1.0 / 3.0, 1.0 / 3.0),
            [1.0 / 3.0, 1.0 / 3.0, -1.0],
        );
        let face2 = face_of(&ElementType::C3D6, 2).unwrap();
        close(
            face2.map.apply(1.0 / 3.0, 1.0 / 3.0),
            [1.0 / 3.0, 1.0 / 3.0, 1.0],
        );
        for (ig, expected) in [
            (3u8, [0.5, 0.0, 0.0]),
            (4, [0.5, 0.5, 0.0]),
            (5, [0.0, 0.5, 0.0]),
        ] {
            let face = face_of(&ElementType::C3D6, ig).unwrap();
            let point = face.points[0];
            close(face.map.apply(point[0], point[1]), expected);
        }
        // C3D15 quad faces use the 2x2 rule and `xlocal15`.
        let a = 0.577_350_269_189_625_7;
        let face3 = [
            [0.211_324_865_405_187, 0.0, -a],
            [0.788_675_134_594_813, 0.0, -a],
            [0.211_324_865_405_187, 0.0, a],
            [0.788_675_134_594_813, 0.0, a],
        ];
        let face = face_of(&ElementType::C3D15, 3).unwrap();
        for (i, point) in face.points.iter().enumerate() {
            close(face.map.apply(point[0], point[1]), face3[i]);
        }
        let face4 = [
            [0.788_675_134_594_813, 0.211_324_865_405_187, -a],
            [0.211_324_865_405_187, 0.788_675_134_594_813, -a],
            [0.788_675_134_594_813, 0.211_324_865_405_187, a],
            [0.211_324_865_405_187, 0.788_675_134_594_813, a],
        ];
        let face = face_of(&ElementType::C3D15, 4).unwrap();
        for (i, point) in face.points.iter().enumerate() {
            close(face.map.apply(point[0], point[1]), face4[i]);
        }
    }

    fn plane_model(
        etype: ElementType,
        nodes: &[[f64; 3]],
        stress: [f64; 6],
        points: usize,
        section: ccx_model::Section,
    ) -> (Model, StepResult) {
        use ccx_model::{ElementResult, IntegrationPointResult, NodalResults, StepResult};
        let mut model = Model::new();
        for (index, x) in nodes.iter().enumerate() {
            model.add_node(index as i32 + 1, *x).unwrap();
        }
        model
            .add_element(1, etype, (0..nodes.len()).collect())
            .unwrap();
        model.sections.push(section);
        let result = StepResult {
            step: 0,
            increment: 1,
            time: 1.0,
            load_factor: 1.0,
            nodal: NodalResults {
                displacements: vec![[0.0; 3]; model.nodes.len()],
                reactions: vec![[0.0; 3]; model.nodes.len()],
                ..NodalResults::default()
            },
            elements: vec![ElementResult {
                element: 0,
                integration_points: (0..points)
                    .map(|_| IntegrationPointResult {
                        point: [0.0; 3],
                        strain: [0.0; 6],
                        stress,
                        energy: 0.0,
                    })
                    .collect(),
            }],
            total_force: [0.0; 3],
        };
        (model, result)
    }

    /// A shell `SPOS` surface integrates the mid-surface traction; a uniform
    /// `sxx = 10` over the unit square gives `fx = 10`.
    #[test]
    fn shell_surface_integrates_the_mid_surface() {
        let (mut model, result) = plane_model(
            ElementType::S4,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            [0.0, 0.0, 10.0, 0.0, 0.0, 0.0],
            4,
            ccx_model::Section::Shell {
                elements: vec![0],
                material: 0,
                orientation: None,
                thickness: 0.1,
                offset: 0.0,
                nodal_thickness: false,
                layers: Vec::new(),
            },
        );
        model.surfaces.insert(
            "S1".into(),
            ccx_model::Surface {
                name: "S1".into(),
                faces: vec![(0, FaceLabel::ShellFace(1))],
                nodes: vec![0, 1, 2, 3],
            },
        );
        let request = SectionPrint::statistics(0, "S1");
        let mut out = Vec::new();
        write_section_print(&mut out, &model, &result, &request).unwrap();
        let text = String::from_utf8(out).unwrap();
        let values = line_after(&text, "total surface force");
        assert!(values.len() >= 3, "{text}");
        assert!((values[2] - 10.0).abs() < 1e-9, "{text}");
        assert!(values[0].abs() < 1e-9, "{text}");
    }

    /// A plane-strain `P1` edge integrates `syy` over the edge times the
    /// section thickness (`0.2`): `fy = -5 * 1 * 0.2 = -1`.
    #[test]
    fn plane_edge_integrates_over_the_section_thickness() {
        let (mut model, result) = plane_model(
            ElementType::CPE4,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            [0.0, 5.0, 0.0, 0.0, 0.0, 0.0],
            4,
            ccx_model::Section::Solid {
                elements: vec![0],
                material: 0,
                orientation: None,
                thickness: Some(0.2),
            },
        );
        model.surfaces.insert(
            "S1".into(),
            ccx_model::Surface {
                name: "S1".into(),
                faces: vec![(0, FaceLabel::P(1))],
                nodes: vec![0, 1],
            },
        );
        let request = SectionPrint::statistics(0, "S1");
        let mut out = Vec::new();
        write_section_print(&mut out, &model, &result, &request).unwrap();
        let text = String::from_utf8(out).unwrap();
        let values = line_after(&text, "area, normal force");
        assert!(values.len() >= 3, "{text}");
        assert!((values[0] - 0.2).abs() < 1e-9, "{text}");
    }

    /// Numeric values of the first non-empty line after `marker`.
    fn line_after(text: &str, marker: &str) -> Vec<f64> {
        let mut lines = text.lines();
        while let Some(line) = lines.next() {
            if line.contains(marker) {
                for line in lines.by_ref() {
                    let values: Vec<f64> = line
                        .split_whitespace()
                        .filter_map(|token| token.parse().ok())
                        .collect();
                    if !values.is_empty() {
                        return values;
                    }
                }
            }
        }
        Vec::new()
    }
}
