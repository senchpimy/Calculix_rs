//! Element geometry, shape functions and local fluid matrices.
//!
//! The quadrature rules and shape functions are taken from [`ccx_fem`]
//! (`src/shape*.f`, `src/gauss.f`).  The local Stokes matrix reproduces the
//! velocity/pressure block of `src/e_c3d_vlhs.f` / `src/e_c3d_plhs.f` with
//! the node-major `[vx, vy, vz, p]` ordering of [`ccx_fluid`], which makes it
//! directly comparable with [`ccx_fluid::stokes_stiffness`].

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::{self, ShapeKind};
use ccx_model::{ElementType, det3, inv3};

use crate::error::CfdError;
use crate::types::CfdMesh;

/// Degrees of freedom per node of the local velocity/pressure block.
///
/// Taken from [`ccx_fluid`] so that the local matrices keep the node-major
/// `[vx, vy, vz, p]` layout of the fluid element shared with the rest of the
/// port (`src/compfluidfem.c`).
pub(crate) const DOF: usize = ccx_fluid::fluid_dofs_per_node();

// The local element matrices below hard-code the four-dof layout; this
// compile-time assertion fails if `ccx-fluid` ever changes it.
const _: () = assert!(DOF == 4);

/// Shape family of a fluid element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Family {
    /// 8-node brick, `2x2x2` integration (`F3D8`).
    Hex8,
    /// 8-node brick, one integration point (`F3D8R`).
    Hex8R,
    /// 4-node tetrahedron, one integration point (`F3D4`).
    Tet4,
    /// 6-node wedge, two integration points (`F3D6`).
    Wedge6,
    /// 4-node plane quadrilateral, `2x2` integration.
    Quad4,
    /// 3-node plane triangle, one integration point.
    Tri3,
}

impl Family {
    /// Determine the family from the CalculiX element type.
    pub(crate) fn from_type(etype: &ElementType) -> Option<Self> {
        match etype {
            // `C3D8I` shares the geometry and shape functions of `C3D8`.
            ElementType::C3D8 | ElementType::C3D8I => Some(Self::Hex8),
            ElementType::C3D8R => Some(Self::Hex8R),
            ElementType::C3D4 => Some(Self::Tet4),
            ElementType::C3D6 => Some(Self::Wedge6),
            ElementType::CPS4 | ElementType::CPS4R | ElementType::CPE4 | ElementType::CPE4R => {
                Some(Self::Quad4)
            }
            ElementType::CPS3 | ElementType::CPE3 => Some(Self::Tri3),
            ElementType::F3D8 => Some(Self::Hex8),
            ElementType::F3D8R => Some(Self::Hex8R),
            ElementType::F3D4 => Some(Self::Tet4),
            ElementType::F3D6 => Some(Self::Wedge6),
            // Keep the name-based alias for synthetic models that still carry
            // `Unsupported("F3D8I")` (not a CalculiX `*ELEMENT` type).
            ElementType::Unsupported(name) => match name.trim().to_ascii_uppercase().as_str() {
                "F3D8" | "F3D8I" => Some(Self::Hex8),
                "F3D8R" => Some(Self::Hex8R),
                "F3D4" => Some(Self::Tet4),
                "F3D6" => Some(Self::Wedge6),
                _ => None,
            },
            _ => None,
        }
    }

    /// Number of nodes.
    pub(crate) fn nnode(self) -> usize {
        match self {
            Self::Hex8 | Self::Hex8R => 8,
            Self::Tet4 => 4,
            Self::Wedge6 => 6,
            Self::Quad4 => 4,
            Self::Tri3 => 3,
        }
    }

    /// Number of space dimensions (2 or 3).
    pub(crate) fn ndim(self) -> usize {
        match self {
            Self::Hex8 | Self::Hex8R | Self::Tet4 | Self::Wedge6 => 3,
            Self::Quad4 | Self::Tri3 => 2,
        }
    }

    /// `true` for the planar families.
    pub(crate) fn is_2d(self) -> bool {
        self.ndim() == 2
    }

    /// Shape-function family used for the geometry and the interpolation.
    fn shape(self) -> ShapeKind {
        match self {
            Self::Hex8 | Self::Hex8R => ShapeKind::Hex8,
            Self::Tet4 => ShapeKind::Tet4,
            Self::Wedge6 => ShapeKind::Wedge6,
            Self::Quad4 => ShapeKind::Quad4,
            Self::Tri3 => ShapeKind::Tri3,
        }
    }

    /// Quadrature rule of the element.
    ///
    /// The choice follows `mint3d` in `src/e_c3d_vlhs.f`: `F3D8` uses eight
    /// points, `F3D8R` one, `F3D4` one and `F3D6` two.  The plane elements
    /// use full `2x2` / one-point rules.
    fn rule(self) -> Vec<QuadPoint> {
        match self {
            Self::Hex8 => quadrature::hex(2),
            Self::Hex8R => quadrature::hex(1),
            Self::Tet4 => quadrature::tet(1),
            Self::Wedge6 => quadrature::wedge(1, 2),
            Self::Quad4 => quadrature::quad(2),
            Self::Tri3 => quadrature::tri(1),
        }
    }

    /// Faces (local node lists) and the volume/area factor of every face.
    ///
    /// The face lists follow the CalculiX face numbering (`ifaceq`/`ifacet`/
    /// `ifacew` of `src/e_c3d_v1rhs.f`).  The factor converts `V / A_face`
    /// into the distance between the face and the opposite node(s), exactly
    /// as in `src/initialcfdfem.f`: 1 for quadrilateral faces, 3 for the
    /// triangular faces of a tetrahedron, 1 and 2 for the triangular and
    /// quadrilateral faces of a wedge, 1 for quad edges and 2 for tri edges.
    pub(crate) fn faces(self) -> (Vec<Vec<usize>>, Vec<f64>) {
        match self {
            Self::Hex8 | Self::Hex8R => (
                vec![
                    vec![0, 1, 2, 3],
                    vec![4, 5, 6, 7],
                    vec![0, 1, 5, 4],
                    vec![1, 2, 6, 5],
                    vec![2, 3, 7, 6],
                    vec![3, 0, 4, 7],
                ],
                vec![1.0; 6],
            ),
            Self::Tet4 => (
                vec![vec![0, 2, 1], vec![0, 1, 3], vec![1, 2, 3], vec![0, 3, 2]],
                vec![3.0; 4],
            ),
            Self::Wedge6 => (
                vec![
                    vec![0, 2, 1],
                    vec![3, 4, 5],
                    vec![0, 1, 4, 3],
                    vec![1, 2, 5, 4],
                    vec![2, 0, 3, 5],
                ],
                vec![1.0, 1.0, 2.0, 2.0, 2.0],
            ),
            Self::Quad4 => (
                vec![vec![0, 1], vec![1, 2], vec![2, 3], vec![3, 0]],
                vec![1.0; 4],
            ),
            Self::Tri3 => (vec![vec![0, 1], vec![1, 2], vec![2, 0]], vec![2.0; 3]),
        }
    }
}

/// Shape data at one integration point.
#[derive(Debug, Clone)]
pub(crate) struct GaussPoint {
    /// Shape-function values.
    pub(crate) n: Vec<f64>,
    /// Global shape-function derivatives.
    pub(crate) dndx: Vec<[f64; 3]>,
    /// Integration weight including the Jacobian determinant and (for plane
    /// elements) the thickness.
    pub(crate) w: f64,
}

/// Precomputed geometry of one element.
#[derive(Debug, Clone)]
pub(crate) struct Elem {
    /// Shape family.
    pub(crate) family: Family,
    /// Global node indices.
    pub(crate) nodes: Vec<usize>,
    /// Integration-point data.
    pub(crate) gauss: Vec<GaussPoint>,
    /// Characteristic element length.
    pub(crate) h: f64,
    /// Global node indices of every face.
    pub(crate) face_global: Vec<Vec<usize>>,
    /// Area/length of every face.
    pub(crate) face_areas: Vec<f64>,
    /// Out-of-plane thickness (1 for three-dimensional elements).
    pub(crate) thickness: f64,
}

/// Determinant and inverse of the (2x2) in-plane Jacobian.
fn jacobian_2d(coords: &[[f64; 3]], d: &[[f64; 3]]) -> Result<(f64, [[f64; 2]; 2]), f64> {
    let j00 = coords
        .iter()
        .zip(d)
        .map(|(c, dl)| c[0] * dl[0])
        .sum::<f64>();
    let j01 = coords
        .iter()
        .zip(d)
        .map(|(c, dl)| c[0] * dl[1])
        .sum::<f64>();
    let j10 = coords
        .iter()
        .zip(d)
        .map(|(c, dl)| c[1] * dl[0])
        .sum::<f64>();
    let j11 = coords
        .iter()
        .zip(d)
        .map(|(c, dl)| c[1] * dl[1])
        .sum::<f64>();
    let det = j00 * j11 - j01 * j10;
    if !det.is_finite() || det <= 0.0 {
        return Err(det);
    }
    Ok((det, [[j11 / det, -j01 / det], [-j10 / det, j00 / det]]))
}

/// Length or area of a face given by its vertex coordinates.
fn face_measure(pts: &[[f64; 3]]) -> f64 {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let norm = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    match pts.len() {
        2 => norm(sub(pts[1], pts[0])),
        3 => 0.5 * norm(cross(sub(pts[1], pts[0]), sub(pts[2], pts[0]))),
        _ => {
            let a = sub(pts[1], pts[0]);
            let b = sub(pts[2], pts[0]);
            let c = sub(pts[3], pts[0]);
            0.5 * norm(cross(a, b)) + 0.5 * norm(cross(b, c))
        }
    }
}

/// Build the geometry of one element.
pub(crate) fn build_element(mesh: &CfdMesh, index: usize) -> Result<Elem, CfdError> {
    let Some(etype) = mesh.etypes.get(index) else {
        return Err(CfdError::ElementOutOfRange {
            element: index,
            elements: mesh.etypes.len(),
        });
    };
    let family = Family::from_type(etype).ok_or_else(|| CfdError::UnsupportedElement {
        element: index,
        etype: etype.clone(),
    })?;
    let Some(conn) = mesh.connectivity.get(index) else {
        return Err(CfdError::ElementOutOfRange {
            element: index,
            elements: mesh.connectivity.len(),
        });
    };
    if conn.len() != family.nnode() {
        return Err(CfdError::NodeCount {
            element: index,
            etype: etype.clone(),
            expected: family.nnode(),
            got: conn.len(),
        });
    }
    let mut coords = Vec::with_capacity(conn.len());
    for &node in conn {
        let c = mesh.coords.get(node).ok_or(CfdError::NodeOutOfRange {
            element: index,
            node,
            nodes: mesh.coords.len(),
        })?;
        coords.push(*c);
    }

    let thickness = if family.is_2d() {
        let t = match mesh.thickness.get(index) {
            Some(&t) => t,
            None => 1.0,
        };
        if !t.is_finite() || t <= 0.0 {
            return Err(CfdError::InvalidThickness {
                element: index,
                thickness: t,
            });
        }
        t
    } else {
        1.0
    };

    let kind = family.shape();
    let mut gauss = Vec::new();
    let mut volume = 0.0;
    for qp in family.rule() {
        let sv = shape::evaluate(kind, qp.point[0], qp.point[1], qp.point[2]);
        let (det, dndx) = if family.is_2d() {
            let (det, inv) = jacobian_2d(&coords, &sv.d).map_err(|det| CfdError::BadJacobian {
                element: index,
                det,
            })?;
            let dndx =
                sv.d.iter()
                    .map(|dl| {
                        [
                            dl[0] * inv[0][0] + dl[1] * inv[1][0],
                            dl[0] * inv[0][1] + dl[1] * inv[1][1],
                            0.0,
                        ]
                    })
                    .collect::<Vec<_>>();
            (det, dndx)
        } else {
            let mut j = [[0.0; 3]; 3];
            for (c, dl) in coords.iter().zip(&sv.d) {
                for (i, ji) in j.iter_mut().enumerate() {
                    for (k, jik) in ji.iter_mut().enumerate() {
                        *jik += c[i] * dl[k];
                    }
                }
            }
            let det = det3(j);
            if !det.is_finite() || det <= 0.0 {
                return Err(CfdError::BadJacobian {
                    element: index,
                    det,
                });
            }
            let inv = inv3(j).ok_or(CfdError::BadJacobian {
                element: index,
                det,
            })?;
            let dndx =
                sv.d.iter()
                    .map(|dl| {
                        [
                            dl[0] * inv[0][0] + dl[1] * inv[1][0] + dl[2] * inv[2][0],
                            dl[0] * inv[0][1] + dl[1] * inv[1][1] + dl[2] * inv[2][1],
                            dl[0] * inv[0][2] + dl[1] * inv[1][2] + dl[2] * inv[2][2],
                        ]
                    })
                    .collect::<Vec<_>>();
            (det, dndx)
        };
        let w = det * qp.weight * thickness;
        volume += w;
        gauss.push(GaussPoint { n: sv.n, dndx, w });
    }
    if volume <= 0.0 || !volume.is_finite() {
        return Err(CfdError::BadJacobian {
            element: index,
            det: volume,
        });
    }
    let measure = if family.is_2d() {
        volume / thickness
    } else {
        volume
    };
    // Characteristic length: the smallest face height V/A_face, as in
    // `src/initialcfdfem.f`.
    let (faces, factors) = family.faces();
    let mut h = f64::INFINITY;
    let mut face_areas = Vec::with_capacity(faces.len());
    let mut face_global = Vec::with_capacity(faces.len());
    for (face, factor) in faces.iter().zip(&factors) {
        let pts: Vec<[f64; 3]> = face.iter().map(|&k| coords[k]).collect();
        let area = face_measure(&pts);
        face_areas.push(area);
        face_global.push(face.iter().map(|&k| conn[k]).collect());
        if area > 0.0 {
            h = h.min(measure / (area * factor));
        }
    }
    if !h.is_finite() || h <= 0.0 {
        return Err(CfdError::BadJacobian {
            element: index,
            det: h,
        });
    }
    Ok(Elem {
        family,
        nodes: conn.clone(),
        gauss,
        h,
        face_global,
        face_areas,
        thickness,
    })
}

/// Build the geometry of every element of the mesh.
pub(crate) fn build_all(mesh: &CfdMesh) -> Result<Vec<Elem>, CfdError> {
    if mesh.connectivity.is_empty() {
        return Err(CfdError::EmptyMesh);
    }
    if mesh.coords.is_empty() {
        return Err(CfdError::EmptyCoordinates);
    }
    if mesh.etypes.len() != mesh.connectivity.len() {
        return Err(CfdError::LengthMismatch {
            etypes: mesh.etypes.len(),
            connectivity: mesh.connectivity.len(),
        });
    }
    let ne = mesh.connectivity.len();
    let mut elems = Vec::with_capacity(ne);
    for i in 0..ne {
        elems.push(build_element(mesh, i)?);
    }
    // The thickness only applies to the plane elements; a 3D mesh may carry
    // an unrelated array.
    if elems.iter().any(|e| e.family.is_2d())
        && !mesh.thickness.is_empty()
        && mesh.thickness.len() != ne
    {
        return Err(CfdError::ThicknessCount {
            elements: ne,
            thickness: mesh.thickness.len(),
        });
    }
    Ok(elems)
}

/// Quadrature data on one exterior face of an element.
#[derive(Debug, Clone)]
pub(crate) struct FaceGauss {
    /// Global derivatives of the volume shape functions.
    pub(crate) dndx: Vec<[f64; 3]>,
    /// Restriction of the shape functions to the face nodes (same order as
    /// the face node list).
    pub(crate) n_face: Vec<f64>,
    /// Outward normal times the surface quadrature weight (`n dA`).
    pub(crate) area_normal: [f64; 3],
}

impl Elem {
    /// Quadrature points on local face `local_face` with the face node order
    /// of [`Family::faces`].  Integrates a physical-coordinate function by
    /// `sum_qp sum_k N_k(q) f(q) n(q) dA(q)`.
    pub(crate) fn face_gauss(&self, node_coords: &[[f64; 3]], local_face: usize) -> Vec<FaceGauss> {
        let local_vertices: Vec<[f64; 3]> = match self.family {
            Family::Hex8 | Family::Hex8R => vec![
                [-1.0, -1.0, -1.0],
                [1.0, -1.0, -1.0],
                [1.0, 1.0, -1.0],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0],
                [1.0, -1.0, 1.0],
                [1.0, 1.0, 1.0],
                [-1.0, 1.0, 1.0],
            ],
            Family::Tet4 => vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            Family::Wedge6 => vec![
                [0.0, 0.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
            ],
            Family::Quad4 => vec![
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ],
            Family::Tri3 => vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        };
        let (face_lists, _) = self.family.faces();
        let face = &face_lists[local_face];
        let nf = face.len();
        let qlocal: Vec<[f64; 3]> = face.iter().map(|&k| local_vertices[k]).collect();
        let kind = self.family.shape();
        let coords: Vec<[f64; 3]> = self.nodes.iter().map(|&node| node_coords[node]).collect();
        let elem_center = coords.iter().fold([0.0; 3], |mut a, p| {
            for i in 0..3 {
                a[i] += p[i] / coords.len() as f64;
            }
            a
        });
        let face_center = face.iter().fold([0.0; 3], |mut a, &k| {
            for i in 0..3 {
                a[i] += coords[k][i] / nf as f64;
            }
            a
        });
        enum SurfaceRule {
            Line,
            Tri,
            Quad,
        }
        let (rule, points): (SurfaceRule, Vec<([f64; 2], f64)>) = match nf {
            2 => (
                SurfaceRule::Line,
                vec![
                    ([-1.0 / 3.0_f64.sqrt(), 0.0], 1.0),
                    ([1.0 / 3.0_f64.sqrt(), 0.0], 1.0),
                ],
            ),
            3 => (
                SurfaceRule::Tri,
                vec![
                    ([1.0 / 6.0, 1.0 / 6.0], 1.0 / 6.0),
                    ([2.0 / 3.0, 1.0 / 6.0], 1.0 / 6.0),
                    ([1.0 / 6.0, 2.0 / 3.0], 1.0 / 6.0),
                ],
            ),
            _ => {
                let g = 1.0 / 3.0_f64.sqrt();
                (
                    SurfaceRule::Quad,
                    vec![
                        ([-g, -g], 1.0),
                        ([g, -g], 1.0),
                        ([g, g], 1.0),
                        ([-g, g], 1.0),
                    ],
                )
            }
        };
        let mut out = Vec::with_capacity(points.len());
        for (param, weight) in points {
            let (shape, dshape_du, dshape_dv): (Vec<f64>, Vec<f64>, Vec<f64>) = match rule {
                SurfaceRule::Line => {
                    let (u, _) = (param[0], param[1]);
                    (
                        vec![0.5 * (1.0 - u), 0.5 * (1.0 + u)],
                        vec![-0.5, 0.5],
                        vec![0.0, 0.0],
                    )
                }
                SurfaceRule::Tri => {
                    let (u, v) = (param[0], param[1]);
                    (
                        vec![1.0 - u - v, u, v],
                        vec![-1.0, 1.0, 0.0],
                        vec![-1.0, 0.0, 1.0],
                    )
                }
                SurfaceRule::Quad => {
                    let (u, v) = (param[0], param[1]);
                    (
                        vec![
                            0.25 * (1.0 - u) * (1.0 - v),
                            0.25 * (1.0 + u) * (1.0 - v),
                            0.25 * (1.0 + u) * (1.0 + v),
                            0.25 * (1.0 - u) * (1.0 + v),
                        ],
                        vec![
                            -0.25 * (1.0 - v),
                            0.25 * (1.0 - v),
                            0.25 * (1.0 + v),
                            -0.25 * (1.0 + v),
                        ],
                        vec![
                            -0.25 * (1.0 - u),
                            -0.25 * (1.0 + u),
                            0.25 * (1.0 + u),
                            0.25 * (1.0 - u),
                        ],
                    )
                }
            };
            let mut loc = [0.0; 3];
            let mut dloc_du = [0.0; 3];
            let mut dloc_dv = [0.0; 3];
            for k in 0..nf {
                for i in 0..3 {
                    loc[i] += shape[k] * qlocal[k][i];
                    dloc_du[i] += dshape_du[k] * qlocal[k][i];
                    dloc_dv[i] += dshape_dv[k] * qlocal[k][i];
                }
            }
            let sv = shape::evaluate(kind, loc[0], loc[1], loc[2]);
            let dndx: Vec<[f64; 3]> = if self.family.is_2d() {
                let (_, inv) =
                    jacobian_2d(&coords, &sv.d).unwrap_or((1.0, [[1.0, 0.0], [0.0, 1.0]]));
                sv.d.iter()
                    .map(|dl| {
                        [
                            dl[0] * inv[0][0] + dl[1] * inv[1][0],
                            dl[0] * inv[0][1] + dl[1] * inv[1][1],
                            0.0,
                        ]
                    })
                    .collect()
            } else {
                let mut j = [[0.0; 3]; 3];
                for (c, dl) in coords.iter().zip(&sv.d) {
                    for (i, ji) in j.iter_mut().enumerate() {
                        for (k, jik) in ji.iter_mut().enumerate() {
                            *jik += c[i] * dl[k];
                        }
                    }
                }
                let inv = inv3(j).unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
                sv.d.iter()
                    .map(|dl| {
                        [
                            dl[0] * inv[0][0] + dl[1] * inv[1][0] + dl[2] * inv[2][0],
                            dl[0] * inv[0][1] + dl[1] * inv[1][1] + dl[2] * inv[2][1],
                            dl[0] * inv[0][2] + dl[1] * inv[1][2] + dl[2] * inv[2][2],
                        ]
                    })
                    .collect()
            };
            let mut tangent_u = [0.0; 3];
            let mut tangent_v = [0.0; 3];
            for (a, c) in coords.iter().enumerate() {
                let du_local =
                    sv.d[a][0] * dloc_du[0] + sv.d[a][1] * dloc_du[1] + sv.d[a][2] * dloc_du[2];
                let dv_local =
                    sv.d[a][0] * dloc_dv[0] + sv.d[a][1] * dloc_dv[1] + sv.d[a][2] * dloc_dv[2];
                for i in 0..3 {
                    tangent_u[i] += c[i] * du_local;
                    tangent_v[i] += c[i] * dv_local;
                }
            }
            let mut area_normal = if matches!(rule, SurfaceRule::Line) {
                [-tangent_u[1], tangent_u[0], 0.0]
            } else {
                [
                    tangent_u[1] * tangent_v[2] - tangent_u[2] * tangent_v[1],
                    tangent_u[2] * tangent_v[0] - tangent_u[0] * tangent_v[2],
                    tangent_u[0] * tangent_v[1] - tangent_u[1] * tangent_v[0],
                ]
            };
            let outward = [
                face_center[0] - elem_center[0],
                face_center[1] - elem_center[1],
                face_center[2] - elem_center[2],
            ];
            if area_normal[0] * outward[0]
                + area_normal[1] * outward[1]
                + area_normal[2] * outward[2]
                < 0.0
            {
                area_normal = [-area_normal[0], -area_normal[1], -area_normal[2]];
            }
            let scale = weight * self.thickness;
            for component in &mut area_normal {
                *component *= scale;
            }
            let n_face: Vec<f64> = face.iter().map(|&k| sv.n[k]).collect();
            out.push(FaceGauss {
                dndx,
                n_face,
                area_normal,
            });
        }
        out
    }
}

/// Local Stokes stiffness matrix of one element.
///
/// The returned matrix is `(4*nnode)^2`, row-major, with the node-major
/// ordering `[vx, vy, vz, p]` of [`ccx_fluid`].  It contains
///
/// ```text
///   K[v_a,i, v_b,i] = mu * (grad N_a, grad N_b)
///   K[p_a,   v_b,i] = -(N_a, dN_b/dx_i)
///   K[v_b,i, p_a]   = -(N_a, dN_b/dx_i)
/// ```
///
/// exactly as the velocity/pressure block of `src/e_c3d_vlhs.f` and
/// [`ccx_fluid::stokes_stiffness`] (the pressure rows are written
/// symmetrically with the sign of the weak continuity equation).
///
/// # Errors
///
/// Invalid viscosity, unsupported element type, malformed connectivity or a
/// bad Jacobian.
pub fn element_stokes_stiffness(
    mesh: &CfdMesh,
    element: usize,
    viscosity: f64,
) -> Result<Vec<f64>, CfdError> {
    if !viscosity.is_finite() || viscosity <= 0.0 {
        return Err(CfdError::InvalidProperty {
            what: "viscosity",
            value: viscosity,
        });
    }
    let elem = build_element(mesh, element)?;
    let nloc = elem.nodes.len();
    let ndof = nloc * DOF;
    let mut k = vec![0.0; ndof * ndof];
    for gp in &elem.gauss {
        for (a, (na, ga)) in gp.n.iter().zip(&gp.dndx).enumerate() {
            for (b, gb) in gp.dndx.iter().enumerate() {
                let s = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
                let v = viscosity * gp.w * s;
                for c in 0..3 {
                    k[(a * DOF + c) * ndof + (b * DOF + c)] += v;
                }
                for i in 0..3 {
                    let v = -gp.w * *na * gb[i];
                    k[(a * DOF + 3) * ndof + (b * DOF + i)] += v;
                    k[(b * DOF + i) * ndof + (a * DOF + 3)] += v;
                }
            }
        }
    }
    Ok(k)
}
