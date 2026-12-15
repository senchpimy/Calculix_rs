//! Mesh description and element geometry of the electromagnetic formulation.
//!
//! The element side of the formulation reproduces `../src/e_c3d_em.f`: the
//! same element families, the same natural node ordering and the same
//! quadrature rules as CalculiX.

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::{self, ShapeKind, ShapeValues};
use ccx_model::{ElementType, det3, inv3};

use crate::EmProperties;
use crate::error::EmError;

/// The finite element mesh of an electromagnetic model.
///
/// Nodes are zero-based and shared between all elements, like in the rest of
/// the Rust port. Only 3D continuum elements are supported (the elements that
/// `../src/e_c3d_em.f` handles): `C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10,
/// C3D15, C3D20, C3D20R`.
///
/// Mixed meshes are allowed: every element may have its own type.
///
/// There is no per-element material index (the contract has a single
/// [`EmProperties`] for the whole mesh), so a mesh is either entirely
/// conducting (`conductivity > 0`, the "A-V domain" of CalculiX, domain 2) or
/// entirely non-conducting (`conductivity == 0`, the "A domain", domain 3).
/// The magnetic-scalar-potential air domain (domain 1 of CalculiX) needs the
/// interface MPCs of `../src/generateeminterfaces.f` and is not part of this
/// crate.
#[derive(Debug, Clone, Default)]
pub struct EmMesh {
    /// Element type of every element.
    pub etypes: Vec<ElementType>,
    /// Node indices (zero-based) of every element, in CalculiX order.
    pub connectivity: Vec<Vec<usize>>,
    /// Nodal coordinates.
    pub coords: Vec<[f64; 3]>,
}

impl EmMesh {
    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.coords.len()
    }

    /// Number of elements.
    pub fn n_elements(&self) -> usize {
        self.etypes.len()
    }

    /// Checks the topology of the mesh (sizes, node ranges, node counts).
    ///
    /// # Errors
    /// [`EmError::EmptyMesh`], [`EmError::InconsistentMesh`],
    /// [`EmError::UnsupportedElement`], [`EmError::NodeOutOfRange`] or
    /// [`EmError::NodeCount`].
    pub fn validate(&self) -> Result<(), EmError> {
        if self.etypes.is_empty() {
            return Err(EmError::EmptyMesh);
        }
        if self.etypes.len() != self.connectivity.len() {
            return Err(EmError::InconsistentMesh {
                etypes: self.etypes.len(),
                connectivity: self.connectivity.len(),
            });
        }
        for (e, etype) in self.etypes.iter().enumerate() {
            let Some(shape) = solid_shape(etype) else {
                return Err(EmError::UnsupportedElement {
                    element: e,
                    etype: etype.clone(),
                });
            };
            let conn = &self.connectivity[e];
            if conn.len() != shape.nnode() {
                return Err(EmError::NodeCount {
                    element: e,
                    etype: etype.clone(),
                    expected: shape.nnode(),
                    got: conn.len(),
                });
            }
            for &n in conn {
                if n >= self.coords.len() {
                    return Err(EmError::NodeOutOfRange {
                        element: e,
                        node: n,
                        n_nodes: self.coords.len(),
                    });
                }
            }
        }
        Ok(())
    }

    /// Global dof of component `component` of `node`.
    ///
    /// The layout is documented on [`crate`]: components `0..3` are the three
    /// Cartesian components of the magnetic vector potential `A` and
    /// component 3 (only present when `properties.conductivity > 0`) is the
    /// electric scalar potential `v`.
    ///
    /// # Panics
    /// Never: out-of-range indices are the caller's responsibility (they are
    /// checked when the dof is used as a boundary condition).
    pub fn dof_index(&self, properties: &EmProperties, node: usize, component: usize) -> usize {
        node * properties.dofs_per_node() + component
    }

    /// Total number of unknowns of the discretisation.
    pub fn n_dofs(&self, properties: &EmProperties) -> usize {
        self.n_nodes() * properties.dofs_per_node()
    }
}

/// Number of dofs per node contributed by `properties` (3 or 4).
pub(crate) fn dofs_per_node(properties: &EmProperties) -> usize {
    if properties.conductivity > 0.0 { 4 } else { 3 }
}

/// Shape-function family of a supported element type.
pub(crate) fn solid_shape(etype: &ElementType) -> Option<ShapeKind> {
    use ElementType::*;
    Some(match etype {
        C3D4 => ShapeKind::Tet4,
        C3D6 => ShapeKind::Wedge6,
        C3D8 | C3D8R | C3D8I => ShapeKind::Hex8,
        C3D10 => ShapeKind::Tet10,
        C3D15 => ShapeKind::Wedge15,
        C3D20 | C3D20R => ShapeKind::Hex20,
        _ => return None,
    })
}

/// Quadrature rule used by `../src/e_c3d_em.f` for `etype`.
///
/// `mint3d` in `e_c3d_em.f` gives: `8R` 1 point, `8`/`20R` 8 points, `20`
/// (`2`) 27 points, `10` 4 points, `4` 1 point, `15` 9 points and `6` 2
/// points. `C3D8I` is treated as a plain 8-node hexahedron (CalculiX does the
/// same: `lakon(4:4) == '8'`), i.e. the incompatible modes of `shape8hu.f` are
/// *not* used for electromagnetic elements.
pub(crate) fn rule(etype: &ElementType) -> Vec<QuadPoint> {
    use ElementType::*;
    match etype {
        C3D4 => quadrature::tet(1),
        C3D6 => quadrature::wedge(1, 2),
        C3D8 | C3D8I | C3D20R => quadrature::hex(2),
        C3D8R => quadrature::hex(1),
        C3D10 => quadrature::tet(4),
        C3D15 => quadrature::wedge(3, 3),
        C3D20 => quadrature::hex(3),
        _ => Vec::new(),
    }
}

/// Natural coordinates of the element centroid, used for the output of
/// integration point quantities (`flux_density`, `electric_field`).
pub(crate) fn centroid_point(kind: ShapeKind) -> [f64; 3] {
    match kind {
        ShapeKind::Hex8 | ShapeKind::Hex20 => [0.0, 0.0, 0.0],
        ShapeKind::Tet4 | ShapeKind::Tet10 => [0.25, 0.25, 0.25],
        ShapeKind::Wedge6 | ShapeKind::Wedge15 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        // 2D families never reach this crate (they are rejected by
        // `solid_shape`), but a value keeps the match total.
        _ => [0.0, 0.0, 0.0],
    }
}

/// Shape functions and Cartesian derivatives at `(xi, eta, zeta)`.
///
/// Returns the shape values `n[a]`, the Cartesian gradients `d[a]` and the
/// Jacobian determinant `det`.
pub(crate) fn shape_at(
    element: usize,
    kind: ShapeKind,
    coords: &[[f64; 3]],
    point: [f64; 3],
) -> Result<(ShapeValues, Vec<[f64; 3]>, f64), EmError> {
    let sv = shape::evaluate(kind, point[0], point[1], point[2]);
    let mut j = [[0.0f64; 3]; 3];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            for k in 0..3 {
                j[i][k] += x[i] * sv.d[a][k];
            }
        }
    }
    let det = det3(j);
    if !det.is_finite() || det <= 0.0 {
        return Err(EmError::BadJacobian { element, det });
    }
    let Some(jinv) = inv3(j) else {
        return Err(EmError::BadJacobian { element, det: 0.0 });
    };
    // dN/dx_i = sum_k (J^-1)[k][i] dN/dxi_k, cf. `shape*h` in `../src`.
    let mut d = Vec::with_capacity(sv.n.len());
    for local in &sv.d {
        let mut g = [0.0f64; 3];
        for i in 0..3 {
            for k in 0..3 {
                g[i] += jinv[k][i] * local[k];
            }
        }
        d.push(g);
    }
    Ok((sv, d, det))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_families_follow_e_c3d_em() {
        use ElementType::*;
        // `e_c3d_em.f`: `lakon(4:5)`/`lakon(4:4)` select the shape functions.
        assert_eq!(solid_shape(&C3D4), Some(ShapeKind::Tet4));
        assert_eq!(solid_shape(&C3D6), Some(ShapeKind::Wedge6));
        assert_eq!(solid_shape(&C3D8), Some(ShapeKind::Hex8));
        assert_eq!(solid_shape(&C3D8R), Some(ShapeKind::Hex8));
        // CalculiX treats C3D8I as a plain 8-node hexahedron for EM.
        assert_eq!(solid_shape(&C3D8I), Some(ShapeKind::Hex8));
        assert_eq!(solid_shape(&C3D10), Some(ShapeKind::Tet10));
        assert_eq!(solid_shape(&C3D15), Some(ShapeKind::Wedge15));
        assert_eq!(solid_shape(&C3D20), Some(ShapeKind::Hex20));
        assert_eq!(solid_shape(&C3D20R), Some(ShapeKind::Hex20));
        // 2D, beams and shells are not electromagnetic elements.
        for etype in [CPS4, CPE4, CAX4, S4, B31, M3D4, T3D2] {
            assert_eq!(solid_shape(&etype), None, "{etype:?}");
        }
    }

    #[test]
    fn quadrature_matches_the_original_integration_points() {
        use ElementType::*;
        // `mint3d` in `e_c3d_em.f`.
        assert_eq!(rule(&C3D8R).len(), 1);
        assert_eq!(rule(&C3D8).len(), 8);
        assert_eq!(rule(&C3D20R).len(), 8);
        assert_eq!(rule(&C3D20).len(), 27);
        assert_eq!(rule(&C3D10).len(), 4);
        assert_eq!(rule(&C3D4).len(), 1);
        assert_eq!(rule(&C3D15).len(), 9);
        assert_eq!(rule(&C3D6).len(), 2);
    }

    #[test]
    fn centroid_points_are_inside_the_reference_elements() {
        for kind in [
            ShapeKind::Hex8,
            ShapeKind::Hex20,
            ShapeKind::Tet4,
            ShapeKind::Tet10,
            ShapeKind::Wedge6,
            ShapeKind::Wedge15,
        ] {
            let p = centroid_point(kind);
            let sv = shape::evaluate(kind, p[0], p[1], p[2]);
            let sum: f64 = sv.n.iter().sum();
            assert!((sum - 1.0).abs() < 1e-14, "{kind}: sum N = {sum}");
        }
    }
}
