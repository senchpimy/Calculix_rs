//! Face / edge numbering of the continuum elements.
//!
//! The tables are a 0-based transcription of the CalculiX arrays `ifaceq`,
//! `ifacet` and `ifacew` (`../src/e_c3d_th.f`, also `../src/e_c3d_rhs_th.f`)
//! and are **identical** to the (private) tables used by
//! [`ccx_fem::pressure_vector`], so a face label selects the same nodes in
//! both crates.
//!
//! CalculiX ordering (1-based `ifaceq`, 20-node brick):
//!
//! ```text
//! face 1: 4 3 2 1 11 10  9 12      face 4: 2 3 7 6 10 19 14 18
//! face 2: 5 6 7 8 13 14 15 16      face 5: 3 4 8 7 11 20 15 19
//! face 3: 1 2 6 5  9 18 13 17      face 6: 4 1 5 8 12 17 16 20
//! ```
//!
//! which is stored below in the (reversed-winding) 0-based form used by
//! `ccx-fem`. For heat transfer the winding is irrelevant: `*DFLUX`,
//! `*FILM` and `*RADIATE` are scalar fluxes per unit area, so only the
//! *magnitude* of the surface Jacobian enters the integral
//! (`|t_xi x t_eta|`), never its sign.

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::ShapeKind;
use ccx_model::ElementType;

/// Shape-function family of a surface (or edge).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FaceKind {
    Quad4,
    Quad8,
    Tri3,
    Tri6,
}

impl FaceKind {
    /// Shape functions of the face.
    pub(crate) fn shape(self) -> ShapeKind {
        match self {
            FaceKind::Quad4 => ShapeKind::Quad4,
            FaceKind::Quad8 => ShapeKind::Quad8,
            FaceKind::Tri3 => ShapeKind::Tri3,
            FaceKind::Tri6 => ShapeKind::Tri6,
        }
    }

    /// Surface quadrature of the face.
    ///
    /// Chosen to be the exact rule for the face shape functions (and the
    /// same rule as `ccx-fem::pressure_vector`):
    /// 2x2 for a bilinear quad, 3x3 for a serendipity quad8, 1 point for a
    /// linear triangle and 3 points for a quadratic triangle.
    ///
    /// CalculiX (`../src/e_c3d_th.f` lines 657-682) uses the *reduced* face
    /// rule of the parent element instead (`gauss2d1` for C3D8R/C3D20R,
    /// `gauss2d2` for C3D8/C3D20R faces, `gauss2d5` for quadratic
    /// tetrahedra, ...). Both rules integrate the total area exactly; they
    /// only differ in the distribution of the consistent nodal values
    /// between the nodes of the face. The exact rules are used here so that
    /// `sum(film_matrix rows) = integral(h) dA` holds to machine precision
    /// for every supported element.
    pub(crate) fn rule(self) -> Vec<QuadPoint> {
        match self {
            FaceKind::Quad4 => quadrature::quad(2),
            FaceKind::Quad8 => quadrature::quad(3),
            FaceKind::Tri3 => quadrature::tri(1),
            FaceKind::Tri6 => quadrature::tri(3),
        }
    }
}

/// Face nodes (0-based) and face family of a solid element.
///
/// Mirrors `ifaceq` (hexahedra), `ifacet` (tetrahedra) and `ifacew`
/// (wedges) of CalculiX.
pub(crate) fn solid_face(etype: &ElementType, number: u8) -> Option<(FaceKind, Vec<usize>)> {
    use ElementType::*;
    let f = match etype {
        C3D8 | C3D8R | C3D8I => match number {
            1 => (FaceKind::Quad4, vec![0, 1, 2, 3]),
            2 => (FaceKind::Quad4, vec![4, 7, 6, 5]),
            3 => (FaceKind::Quad4, vec![0, 4, 5, 1]),
            4 => (FaceKind::Quad4, vec![1, 5, 6, 2]),
            5 => (FaceKind::Quad4, vec![2, 6, 7, 3]),
            6 => (FaceKind::Quad4, vec![3, 7, 4, 0]),
            _ => return None,
        },
        C3D20 | C3D20R => match number {
            1 => (FaceKind::Quad8, vec![0, 1, 2, 3, 8, 9, 10, 11]),
            2 => (FaceKind::Quad8, vec![4, 7, 6, 5, 15, 14, 13, 12]),
            3 => (FaceKind::Quad8, vec![0, 4, 5, 1, 16, 12, 17, 8]),
            4 => (FaceKind::Quad8, vec![1, 5, 6, 2, 17, 13, 18, 9]),
            5 => (FaceKind::Quad8, vec![2, 6, 7, 3, 18, 14, 19, 10]),
            6 => (FaceKind::Quad8, vec![3, 7, 4, 0, 19, 15, 16, 11]),
            _ => return None,
        },
        C3D4 => match number {
            1 => (FaceKind::Tri3, vec![0, 1, 2]),
            2 => (FaceKind::Tri3, vec![0, 3, 1]),
            3 => (FaceKind::Tri3, vec![1, 3, 2]),
            4 => (FaceKind::Tri3, vec![2, 3, 0]),
            _ => return None,
        },
        C3D10 => match number {
            1 => (FaceKind::Tri6, vec![0, 1, 2, 4, 5, 6]),
            2 => (FaceKind::Tri6, vec![0, 3, 1, 7, 8, 4]),
            3 => (FaceKind::Tri6, vec![1, 3, 2, 8, 9, 5]),
            4 => (FaceKind::Tri6, vec![2, 3, 0, 9, 7, 6]),
            _ => return None,
        },
        C3D6 => match number {
            1 => (FaceKind::Tri3, vec![0, 1, 2]),
            2 => (FaceKind::Tri3, vec![3, 4, 5]),
            3 => (FaceKind::Quad4, vec![0, 1, 4, 3]),
            4 => (FaceKind::Quad4, vec![1, 2, 5, 4]),
            5 => (FaceKind::Quad4, vec![2, 0, 3, 5]),
            _ => return None,
        },
        C3D15 => match number {
            1 => (FaceKind::Tri6, vec![0, 1, 2, 6, 7, 8]),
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

/// Edge nodes (0-based) of a plane element, in the CalculiX `P1..P4` order.
///
/// Mirrors the private table used by `ccx-fem::pressure_vector`; the
/// quadratic edges list `[end1, end2, midside]`, the order expected by
/// [`ccx_fem::shape::line_shape`].
pub(crate) fn plane_edge(etype: &ElementType, number: u8) -> Option<Vec<usize>> {
    use ElementType::*;
    let e = match etype {
        CPS3 | CPE3 | CAX3 | M3D3 | M2D3 => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 0],
            _ => return None,
        },
        CPS6 | CPE6 | CAX6 | M3D6 => match number {
            1 => vec![0, 1, 3],
            2 => vec![1, 2, 4],
            3 => vec![2, 0, 5],
            _ => return None,
        },
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | M3D4 | M3D4R | M2D4 => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 3],
            4 => vec![3, 0],
            _ => return None,
        },
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | M3D8 | M3D8R => match number {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_supported_element_has_its_faces() {
        let cases: &[(ElementType, u8)] = &[
            (ElementType::C3D4, 4),
            (ElementType::C3D6, 5),
            (ElementType::C3D8, 6),
            (ElementType::C3D8R, 6),
            (ElementType::C3D8I, 6),
            (ElementType::C3D10, 4),
            (ElementType::C3D15, 5),
            (ElementType::C3D20, 6),
            (ElementType::C3D20R, 6),
        ];
        for (etype, nfaces) in cases {
            for f in 1..=*nfaces {
                let (kind, nodes) = solid_face(etype, f).expect("face");
                assert_eq!(nodes.len(), kind.shape().nnode(), "{etype:?} S{f}");
                let nnode = etype.nodes();
                assert!(nodes.iter().all(|&n| n < nnode), "{etype:?} S{f}");
            }
            assert!(solid_face(etype, nfaces + 1).is_none());
        }
    }

    #[test]
    fn plane_edges_are_ordered_ccx_way() {
        let e = plane_edge(&ElementType::CPS8, 1).unwrap();
        assert_eq!(e, vec![0, 1, 4]);
        assert!(plane_edge(&ElementType::CPS8, 5).is_none());
        assert!(plane_edge(&ElementType::C3D8, 1).is_none());
        assert!(solid_face(&ElementType::CPS4, 1).is_none());
    }
}
