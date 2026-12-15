//! Master-face topology and shape-function data.
//!
//! Node numbering
//! --------------
//! The tables are a 0-based transcription of the CalculiX arrays `ifaceq`,
//! `ifacet`, `ifacew1` and `ifacew2` as they appear in
//! `../src/gencontelem_n2f.f` (lines 64-92):
//!
//! ```text
//! ifaceq (hex, 1-based)
//!   face 1: 4 3 2 1  11 10  9 12
//!   face 2: 5 6 7 8  13 14 15 16
//!   face 3: 1 2 6 5   9 18 13 17
//!   face 4: 2 3 7 6  10 19 14 18
//!   face 5: 3 4 8 7  11 20 15 19
//!   face 6: 4 1 5 8  12 17 16 20
//!
//! ifacet (tet, 1-based)      ifacew1 (wedge6)     ifacew2 (wedge15)
//!   face 1: 1 3 2 7 6 5      face 1: 1 3 2        face 1: 1 3 2 9 8 7
//!   face 2: 1 2 4 5 9 8      face 2: 4 5 6        face 2: 4 5 6 10 11 12
//!   face 3: 2 3 4 6 10 9     face 3: 1 2 5 4      face 3: 1 2 5 4 7 14 10 13
//!   face 4: 1 4 3 8 10 7     face 4: 2 3 6 5      face 4: 2 3 6 5 8 15 11 14
//!                            face 5: 3 1 4 6      face 5: 3 1 4 6 9 13 12 15
//! ```
//!
//! Unlike [`ccx_fem::pressure_vector`] (whose private tables are *reversed*
//! because the pressure sign is fixed a posteriori from the element
//! centroid), these tables keep the **original CalculiX winding**: seen from
//! outside the master body the face nodes run counter-clockwise, so
//!
//! ```text
//! m = dX/dxi x dX/deta
//! ```
//!
//! points **out** of the master body. That is the normal used by
//! `springforc_n2f.f`/`springstiff_n2f.f` to define the clearance
//! (`clear = (x_slave - x_projection) . n`) and therefore fixes the contact
//! sign convention of this crate.
//!
//! The tables of `ccx-fem` are private (`solid_face`, `plane_edge`), so the
//! four arrays above and the plane-edge lists are re-implemented here. Both
//! are small constant tables; the deviation is reported in the crate docs.

use ccx_fem::shape::{self, ShapeKind, ShapeValues};
use ccx_model::{ElementType, FaceLabel};

/// Shape-function family of a master face.
///
/// `Edge2`/`Edge3` are the two- and three-node edges of plane and
/// axisymmetric elements (`gen3dfrom2d.f`): CalculiX expands the 2-D model to
/// a 3-D wedge before contact detection, so a `CAX4`/`CAX8`/`CPE*`/`CPS*`
/// `*SURFACE` entry is a line segment (two nodes, or three for the quadratic
/// elements). Both are handled natively here; for an axisymmetric model the
/// integration weight is multiplied by `2 pi r` (see
/// [`crate::FaceContactOptions::axisymmetric`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FaceKind {
    Quad4,
    Quad8,
    Tri3,
    Tri6,
    Edge2,
    Edge3,
}

impl FaceKind {
    /// Face family from its number of nodes.
    ///
    /// A three-node face is ambiguous (a `Tri3` of a solid or the quadratic
    /// edge of a `CAX8`); [`Self::from_nodes`] returns `Tri3` and
    /// [`resolve_kind`] disambiguates it from the geometry (collinear nodes =
    /// edge).
    pub(crate) fn from_nodes(nodes: usize) -> Option<FaceKind> {
        match nodes {
            2 => Some(FaceKind::Edge2),
            3 => Some(FaceKind::Tri3),
            4 => Some(FaceKind::Quad4),
            6 => Some(FaceKind::Tri6),
            8 => Some(FaceKind::Quad8),
            _ => None,
        }
    }

    /// `true` for the 1-D edges of plane/axisymmetric elements.
    pub(crate) fn is_edge(self) -> bool {
        matches!(self, FaceKind::Edge2 | FaceKind::Edge3)
    }

    /// Shape functions of `ccx-fem` used for this face.
    ///
    /// Only defined for the two-dimensional faces; the edges implement their
    /// own basis in [`Self::values`].
    pub(crate) fn shape(self) -> Option<ShapeKind> {
        match self {
            FaceKind::Tri3 => Some(ShapeKind::Tri3),
            FaceKind::Quad4 => Some(ShapeKind::Quad4),
            FaceKind::Tri6 => Some(ShapeKind::Tri6),
            FaceKind::Quad8 => Some(ShapeKind::Quad8),
            FaceKind::Edge2 | FaceKind::Edge3 => None,
        }
    }

    /// Number of nodes of the face.
    pub(crate) fn nnode(self) -> usize {
        match self {
            FaceKind::Edge2 => 2,
            FaceKind::Edge3 => 3,
            _ => self.shape().expect("2-D face").nnode(),
        }
    }

    /// `true` for triangles.
    pub(crate) fn is_triangle(self) -> bool {
        matches!(self, FaceKind::Tri3 | FaceKind::Tri6)
    }

    /// Natural coordinates of the face centre (starting point of the
    /// closest-point iteration).
    pub(crate) fn center(self) -> (f64, f64) {
        if self.is_triangle() {
            (1.0 / 3.0, 1.0 / 3.0)
        } else {
            (0.0, 0.0)
        }
    }

    /// Shape functions and first derivatives at `(xi, eta)`.
    ///
    /// For the edges `eta` is unused and the second derivative column is
    /// zero. The node order of `Edge3` is `(start, end, mid)` as in
    /// `ifacew`/`gen3dfrom2d.f` (the mid-side node follows the two vertices
    /// in the element connectivity).
    pub(crate) fn values(self, xi: f64, eta: f64) -> ShapeValues {
        match self {
            FaceKind::Edge2 => ShapeValues {
                n: vec![0.5 * (1.0 - xi), 0.5 * (1.0 + xi)],
                d: vec![[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]],
            },
            FaceKind::Edge3 => ShapeValues {
                n: vec![0.5 * xi * (xi - 1.0), 0.5 * xi * (xi + 1.0), 1.0 - xi * xi],
                d: vec![
                    [xi - 0.5, 0.0, 0.0],
                    [xi + 0.5, 0.0, 0.0],
                    [-2.0 * xi, 0.0, 0.0],
                ],
            },
            _ => shape::evaluate(self.shape().expect("2-D face"), xi, eta, 0.0),
        }
    }

    /// Transformed (corrected) slave shape **values** `N~_a` of the dual
    /// mortar method at `(xi, eta)`.
    ///
    /// CalculiX replaces the serendipity basis of the quadratic faces by
    /// positive functions before building the dual basis
    /// (`../src/shape8qtilde.f`, `../src/shape6tritilde.f`; Sitzmann's thesis
    /// Chapter 4.1, `../doc/CalculiX.tex` lines 10008-10010):
    ///
    /// ```text
    /// alpha = 1/5
    /// N~_corner = N_corner + alpha (N_edge1 + N_edge2)
    /// N~_edge   = (1 - 2 alpha) N_edge
    /// ```
    ///
    /// With this correction the lumped slave areas `W_a = int N~_a dGamma`
    /// are positive (for a unit Quad8 `W_corner = 1/5`,
    /// `W_edge = 4/5`; for the reference triangle `W_corner = 2/15`,
    /// `W_edge = 1/5`), whereas the plain serendipity basis has
    /// `W_corner = -1/3` for Quad8 and zero for Tri6. The derivatives and
    /// the Jacobian are **not** corrected: `shape8qtilde.f`/`shape6tritilde.f`
    /// explicitly keep the standard derivatives for the geometry, so
    /// [`Self::values`] is used for `m = dX/dxi x dX/deta` and the area.
    ///
    /// The linear faces are unchanged (`N~ = N`).
    pub(crate) fn tilde_values(self, xi: f64, eta: f64) -> Vec<f64> {
        let n = self.values(xi, eta).n;
        const ALPHA: f64 = 0.2;
        match self {
            FaceKind::Tri3 | FaceKind::Quad4 | FaceKind::Edge2 | FaceKind::Edge3 => n,
            FaceKind::Quad8 => vec![
                n[0] + ALPHA * (n[4] + n[7]),
                n[1] + ALPHA * (n[4] + n[5]),
                n[2] + ALPHA * (n[5] + n[6]),
                n[3] + ALPHA * (n[6] + n[7]),
                (1.0 - 2.0 * ALPHA) * n[4],
                (1.0 - 2.0 * ALPHA) * n[5],
                (1.0 - 2.0 * ALPHA) * n[6],
                (1.0 - 2.0 * ALPHA) * n[7],
            ],
            FaceKind::Tri6 => vec![
                n[0] + ALPHA * (n[3] + n[5]),
                n[1] + ALPHA * (n[3] + n[4]),
                n[2] + ALPHA * (n[4] + n[5]),
                (1.0 - 2.0 * ALPHA) * n[3],
                (1.0 - 2.0 * ALPHA) * n[4],
                (1.0 - 2.0 * ALPHA) * n[5],
            ],
        }
    }

    /// Local second derivatives of the shape functions at `(xi, eta)`:
    /// `[d2N/dxi2, d2N/dxi/deta, d2N/deta2]` per node.
    ///
    /// Transcribed from `../src/shape4q.f` (iflag=4, all zero),
    /// `../src/shape8q.f` (iflag=4) and `../src/shape6tri.f` (iflag=4);
    /// `shape3tri.f` has no second derivatives (they are zero).
    pub(crate) fn second(self, xi: f64, eta: f64) -> Vec<[f64; 3]> {
        match self {
            FaceKind::Quad4 | FaceKind::Tri3 | FaceKind::Edge2 => vec![[0.0; 3]; self.nnode()],
            FaceKind::Edge3 => vec![[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]],
            FaceKind::Quad8 => {
                let (xip, xim) = (1.0 + xi, 1.0 - xi);
                let (etp, etm) = (1.0 + eta, 1.0 - eta);
                vec![
                    [etm / 2.0, (1.0 - 2.0 * (xi + eta)) / 4.0, xim / 2.0],
                    [etm / 2.0, (-1.0 - 2.0 * (xi - eta)) / 4.0, xip / 2.0],
                    [etp / 2.0, (1.0 + 2.0 * (xi + eta)) / 4.0, xip / 2.0],
                    [etp / 2.0, (-1.0 + 2.0 * (xi - eta)) / 4.0, xim / 2.0],
                    [-etm, xi, 0.0],
                    [0.0, -eta, -xip],
                    [-etp, -xi, 0.0],
                    [0.0, eta, -xim],
                ]
            }
            FaceKind::Tri6 => vec![
                [4.0, 4.0, 4.0],
                [4.0, 0.0, 0.0],
                [0.0, 0.0, 4.0],
                [-8.0, -4.0, 0.0],
                [0.0, 4.0, 0.0],
                [0.0, -4.0, -8.0],
            ],
        }
    }

    /// Clamp `(xi, eta)` onto the reference domain of the face.
    ///
    /// Quads: `[-1, 1] x [-1, 1]`; triangles: `xi >= 0`, `eta >= 0`,
    /// `xi + eta <= 1`. CalculiX's `attach_2d.f`/`distattach_2d.f` likewise
    /// only searches inside the face domain (for triangles through the
    /// piecewise-linear square-to-triangle map of `attach_2d.f`).
    pub(crate) fn clamp(self, xi: f64, eta: f64) -> (f64, f64) {
        if self.is_edge() {
            (xi.clamp(-1.0, 1.0), 0.0)
        } else if self.is_triangle() {
            let mut x = xi.max(0.0);
            let mut e = eta.max(0.0);
            if x + e > 1.0 {
                let s = x + e;
                x /= s;
                e /= s;
            }
            (x, e)
        } else {
            (xi.clamp(-1.0, 1.0), eta.clamp(-1.0, 1.0))
        }
    }

    /// `true` when `(xi, eta)` lies in the reference domain.
    pub(crate) fn inside(self, xi: f64, eta: f64, tol: f64) -> bool {
        if self.is_edge() {
            xi.abs() <= 1.0 + tol
        } else if self.is_triangle() {
            xi >= -tol && eta >= -tol && xi + eta <= 1.0 + tol
        } else {
            xi.abs() <= 1.0 + tol && eta.abs() <= 1.0 + tol
        }
    }
}

/// Resolve the family of a face from its node count **and** its geometry.
///
/// A three-node face is either a `Tri3` of a solid element or the quadratic
/// edge of a `CAX8`/`CPE8`/`CPS8` element (`gen3dfrom2d.f`). The two are told
/// apart by collinearity: the three nodes of a quadratic edge lie on the
/// straight segment between the two vertices, a `Tri3` does not (except in a
/// degenerate element, which the contact evaluation rejects later through its
/// Jacobian).
pub(crate) fn resolve_kind(nodes: &[usize], coords: &[[f64; 3]]) -> Option<FaceKind> {
    let kind = FaceKind::from_nodes(nodes.len())?;
    if nodes.len() != 3 {
        return Some(kind);
    }
    let a = coords[nodes[0]];
    let b = coords[nodes[1]];
    let c = coords[nodes[2]];
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let cross = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    let area2 = (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
    let scale = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    if area2 <= 1e-10 * scale {
        Some(FaceKind::Edge3)
    } else {
        Some(kind)
    }
}

/// Gauss rule used to integrate over a face (`(xi, eta)` and weight).
///
/// * quads: 2x2 Gauss rule (weights sum to 4, the area of `[-1,1]^2`);
/// * triangles: 3-point rule (weights sum to 1/2, the area of the
///   reference triangle of [`ccx_fem::shape`]).
///
/// CalculiX's face-to-face penalty contact does not use the ordinary Gauss
/// points but a triangulation of the master/slave overlap with a 7-point
/// scheme (`../doc/CalculiX.tex` lines 9705-9711, `slavintmortar.f` lines
/// 169-175). This crate uses the standard rules instead, which reproduce the
/// same integrals for the polynomial faces of this crate; the difference is
/// documented in the crate docs.
pub(crate) fn quadrature(kind: FaceKind) -> Vec<([f64; 2], f64)> {
    let rule = match kind {
        // 3x3 is required for the quadratic faces: the consistent slave mass
        // matrix of the dual mortar basis (a product of two quadratic shape
        // functions) has degree 4 and is singular under a 2x2 rule.
        FaceKind::Quad8 => ccx_fem::quadrature::quad(3),
        FaceKind::Quad4 => ccx_fem::quadrature::quad(2),
        FaceKind::Tri3 => ccx_fem::quadrature::tri(3),
        FaceKind::Tri6 => ccx_fem::quadrature::tri(7),
        FaceKind::Edge2 => ccx_fem::quadrature::line(2),
        FaceKind::Edge3 => ccx_fem::quadrature::line(3),
    };
    rule.into_iter()
        .map(|q| ([q.point[0], q.point[1]], q.weight))
        .collect()
}

/// Geometry of a face at `(xi, eta)` for the coordinates `y(node)`.
///
/// `u` is added to `coords` (`None` means the reference configuration, i.e.
/// `u = 0`). Returns the shape values, the point and
/// `m = dX/dxi x dX/deta` (whose norm is the surface Jacobian).
pub(crate) fn geometry_at(
    kind: FaceKind,
    nodes: &[usize],
    coords: &[[f64; 3]],
    u: Option<&[[f64; 3]]>,
    xi: f64,
    eta: f64,
) -> (ShapeValues, [f64; 3], [f64; 3]) {
    let sv = kind.values(xi, eta);
    let mut x = [0.0; 3];
    let mut xxi = [0.0; 3];
    let mut xeta = [0.0; 3];
    for (a, &node) in nodes.iter().enumerate() {
        let mut y = coords[node];
        if let Some(u) = u {
            for i in 0..3 {
                y[i] += u[node][i];
            }
        }
        for i in 0..3 {
            x[i] += sv.n[a] * y[i];
            xxi[i] += sv.d[a][0] * y[i];
            xeta[i] += sv.d[a][1] * y[i];
        }
    }
    let m = if kind.is_edge() {
        // A line has no `dX/deta`; use the in-plane outward normal
        // `(t_y, -t_x, 0)` of the counter-clockwise edge `a -> b`
        // (`face::plane_edge`). `|m|` is then the line Jacobian and
        // `m/|m|` the outward normal, so every downstream formula keeps its
        // 2-D meaning without a degenerate cross product.
        [xxi[1], -xxi[0], 0.0]
    } else {
        [
            xxi[1] * xeta[2] - xxi[2] * xeta[1],
            xxi[2] * xeta[0] - xxi[0] * xeta[2],
            xxi[0] * xeta[1] - xxi[1] * xeta[0],
        ]
    };
    (sv, x, m)
}

/// Local node indices (0-based, CalculiX winding) of a solid face.
///
/// `number` is the face number of `S1..S6` / `P1..P6`. Returns `None` when
/// the face number does not exist for `etype`.
pub(crate) fn solid_face(etype: &ElementType, number: u8) -> Option<(FaceKind, Vec<usize>)> {
    use ElementType::*;
    let f = match etype {
        C3D8 | C3D8R | C3D8I => match number {
            1 => (FaceKind::Quad4, vec![3, 2, 1, 0]),
            2 => (FaceKind::Quad4, vec![4, 5, 6, 7]),
            3 => (FaceKind::Quad4, vec![0, 1, 5, 4]),
            4 => (FaceKind::Quad4, vec![1, 2, 6, 5]),
            5 => (FaceKind::Quad4, vec![2, 3, 7, 6]),
            6 => (FaceKind::Quad4, vec![3, 0, 4, 7]),
            _ => return None,
        },
        C3D20 | C3D20R => match number {
            1 => (FaceKind::Quad8, vec![3, 2, 1, 0, 10, 9, 8, 11]),
            2 => (FaceKind::Quad8, vec![4, 5, 6, 7, 12, 13, 14, 15]),
            3 => (FaceKind::Quad8, vec![0, 1, 5, 4, 8, 17, 12, 16]),
            4 => (FaceKind::Quad8, vec![1, 2, 6, 5, 9, 18, 13, 17]),
            5 => (FaceKind::Quad8, vec![2, 3, 7, 6, 10, 19, 14, 18]),
            6 => (FaceKind::Quad8, vec![3, 0, 4, 7, 11, 16, 15, 19]),
            _ => return None,
        },
        C3D4 => match number {
            1 => (FaceKind::Tri3, vec![0, 2, 1]),
            2 => (FaceKind::Tri3, vec![0, 1, 3]),
            3 => (FaceKind::Tri3, vec![1, 2, 3]),
            4 => (FaceKind::Tri3, vec![0, 3, 2]),
            _ => return None,
        },
        C3D10 => match number {
            1 => (FaceKind::Tri6, vec![0, 2, 1, 6, 5, 4]),
            2 => (FaceKind::Tri6, vec![0, 1, 3, 4, 8, 7]),
            3 => (FaceKind::Tri6, vec![1, 2, 3, 5, 9, 8]),
            4 => (FaceKind::Tri6, vec![0, 3, 2, 7, 9, 6]),
            _ => return None,
        },
        C3D6 => match number {
            1 => (FaceKind::Tri3, vec![0, 2, 1]),
            2 => (FaceKind::Tri3, vec![3, 4, 5]),
            3 => (FaceKind::Quad4, vec![0, 1, 4, 3]),
            4 => (FaceKind::Quad4, vec![1, 2, 5, 4]),
            5 => (FaceKind::Quad4, vec![2, 0, 3, 5]),
            _ => return None,
        },
        C3D15 => match number {
            1 => (FaceKind::Tri6, vec![0, 2, 1, 8, 7, 6]),
            2 => (FaceKind::Tri6, vec![3, 4, 5, 9, 10, 11]),
            3 => (FaceKind::Quad8, vec![0, 1, 4, 3, 6, 13, 9, 12]),
            4 => (FaceKind::Quad8, vec![1, 2, 5, 4, 7, 14, 10, 13]),
            5 => (FaceKind::Quad8, vec![2, 0, 3, 5, 8, 12, 11, 14]),
            _ => return None,
        },
        _ => return None,
    };
    Some(f)
}

/// Local node indices of a plane-element edge (`P1..P4`).
///
/// The edge is ordered counter-clockwise around the element (the same order
/// as the private `ccx-fem::plane_edge` table), so the in-plane outward
/// normal of an edge `a -> b` is `(dy, -dx)` in the element plane.
/// Node-to-face contact itself needs a two-dimensional master face; the
/// edge list is provided so that `*SURFACE` definitions of plane models can
/// still be resolved.
pub(crate) fn plane_edge(etype: &ElementType, number: u8) -> Option<Vec<usize>> {
    use ElementType::*;
    let e = match etype {
        CPS3 | CPE3 | CAX3 => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 0],
            _ => return None,
        },
        CPS6 | CPE6 | CAX6 => match number {
            1 => vec![0, 1, 3],
            2 => vec![1, 2, 4],
            3 => vec![2, 0, 5],
            _ => return None,
        },
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 3],
            4 => vec![3, 0],
            _ => return None,
        },
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R => match number {
            1 => vec![0, 1, 4],
            2 => vec![1, 2, 5],
            3 => vec![2, 3, 6],
            4 => vec![3, 0, 7],
            _ => return None,
        },
        _ => return None,
    };
    Some(e)
}

/// Resolve a `*SURFACE` entry `(element type, face label)` to local node
/// indices.
///
/// * Solids accept `S1..S6` and the equivalent `P1..P6` (both refer to the
///   same `ifaceq`/`ifacet`/`ifacew` numbering, see
///   `../src/addizdofdload.f` and `ccx_fem::pressure_vector`).
/// * Plane elements accept `P1..P4` (and `S1..S4` as an alias) and return
///   the edge nodes.
///
/// The returned indices are local to the element; the caller maps them onto
/// global node indices with the element connectivity.
pub fn surface_face_nodes(
    etype: &ElementType,
    face: FaceLabel,
) -> Result<Vec<usize>, crate::ContactError> {
    let number = match face {
        FaceLabel::S(n) | FaceLabel::P(n) => n,
        FaceLabel::ShellFace(_) => {
            return Err(crate::ContactError::InvalidFace {
                face,
                etype: etype.clone(),
            });
        }
    };
    if let Some((_, nodes)) = solid_face(etype, number) {
        return Ok(nodes);
    }
    if let Some(nodes) = plane_edge(etype, number) {
        return Ok(nodes);
    }
    Err(crate::ContactError::InvalidFace {
        face,
        etype: etype.clone(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hex_face_windings_are_outward() {
        // Unit cube [0,1]^3 with CalculiX C3D8 ordering: nodes 1-4 at z=0
        // in the order (-1,-1), (1,-1), (1,1), (-1,1) of the local frame.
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
        let centroid = [0.5, 0.5, 0.5];
        for number in 1..=6u8 {
            let (kind, nodes) = solid_face(&ElementType::C3D8, number).unwrap();
            assert_eq!(kind, FaceKind::Quad4);
            let sv = kind.values(0.0, 0.0);
            let mut x = [0.0; 3];
            let mut xxi = [0.0; 3];
            let mut xeta = [0.0; 3];
            for (a, &n) in nodes.iter().enumerate() {
                for i in 0..3 {
                    x[i] += sv.n[a] * coords[n][i];
                    xxi[i] += sv.d[a][0] * coords[n][i];
                    xeta[i] += sv.d[a][1] * coords[n][i];
                }
            }
            let m = [
                xxi[1] * xeta[2] - xxi[2] * xeta[1],
                xxi[2] * xeta[0] - xxi[0] * xeta[2],
                xxi[0] * xeta[1] - xxi[1] * xeta[0],
            ];
            let outward = [x[0] - centroid[0], x[1] - centroid[1], x[2] - centroid[2]];
            let d = m[0] * outward[0] + m[1] * outward[1] + m[2] * outward[2];
            assert!(d > 0.0, "face S{number} is not outward-facing (dot={d})");
        }
    }

    #[test]
    fn surface_face_nodes_resolves_s_and_p() {
        assert_eq!(
            surface_face_nodes(&ElementType::C3D8, FaceLabel::S(5)).unwrap(),
            vec![2, 3, 7, 6]
        );
        assert_eq!(
            surface_face_nodes(&ElementType::C3D8, FaceLabel::P(5)).unwrap(),
            vec![2, 3, 7, 6]
        );
        assert_eq!(
            surface_face_nodes(&ElementType::CPS4, FaceLabel::P(2)).unwrap(),
            vec![1, 2]
        );
        assert!(surface_face_nodes(&ElementType::C3D8, FaceLabel::S(7)).is_err());
        assert!(surface_face_nodes(&ElementType::B31, FaceLabel::S(1)).is_err());
        assert!(surface_face_nodes(&ElementType::C3D8, FaceLabel::ShellFace(1)).is_err());
    }

    #[test]
    fn triangle_clamp_stays_inside_reference_domain() {
        let k = FaceKind::Tri6;
        assert_eq!(k.clamp(0.2, 0.3), (0.2, 0.3));
        assert_eq!(k.clamp(-0.5, 0.3), (0.0, 0.3));
        let (x, e) = k.clamp(2.0, 2.0);
        assert!((x + e - 1.0).abs() < 1e-15);
        assert!(k.inside(x, e, 1e-12));
        assert!(!k.inside(0.7, 0.7, 1e-12));
    }
}
