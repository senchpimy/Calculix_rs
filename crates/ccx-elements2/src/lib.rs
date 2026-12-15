//! `ccx-elements2` — axisymmetric, membrane, three-node truss and gap
//! elements for the CalculiX Rust port.
//!
//! The crate implements the element formulations that were missing from
//! [`ccx_fem`]:
//!
//! * [`axisym`] — `CAX3`, `CAX4`, `CAX4R`, `CAX6`, `CAX8`, `CAX8R`
//!   (revolved 2-D continuum, 2 dofs per node);
//! * [`membrane`] — `M3D3`, `M3D4`, `M3D4R`, `M3D6`, `M3D8`, `M3D8R`
//!   (flat membranes, 3 translational dofs per node, no bending);
//! * [`truss3`] — `T3D3`, the three-node quadratic truss;
//! * [`gap`] — `GAPUNI`, the two-node unidirectional gap element.
//!
//! Conventions (identical to [`ccx_fem`])
//! --------------------------------------
//!
//! * Strain/stress order is `[xx, yy, zz, xy, xz, yz]` with **engineering**
//!   shear strains. The stiffness matrices are row-major and use the
//!   node-major / dof-minor local ordering (`u1a, u1b, u2a, ...`).
//! * For axisymmetric elements the 3-D tensor is mapped onto that order as
//!   `x -> radial`, `y -> axial`, `z -> circumferential`:
//!
//!   ```text
//!   index 0 = xx ~ rr  (radial)          index 3 = xy ~ rz (in-plane shear)
//!   index 1 = yy = zz  (axial)           index 4 = xz (expansion shear)
//!   index 2 = zz ~ tt  (hoop)            index 5 = yz (expansion shear)
//!   ```
//!
//!   so a result vector reads `[s_xx, s_yy, s_zz, t_xy, t_xz, t_yz]` in the
//!   Cartesian frame of CalculiX's 2-degree wedge (the radial/hoop axes are
//!   rotated by `±1/sqrt(3)` degree); before the rotation the local
//!   components are `[rr, zz, tt, rz, 0, 0]`. This is exactly the ordering
//!   used by CalculiX when it prints the expanded C3D8/C3D20 element
//!   (`test/ax6.dat.ref`, `test/axial.dat.ref`, `test/axiplane.dat.ref`).
//! * Positive pressure pushes **into** the element (inward normal), as in
//!   [`ccx_fem::pressure_vector`].
//!
//! Geometry and node numbering
//! ---------------------------
//!
//! Axisymmetric and membrane elements reuse CalculiX's 2-D families
//! (`shape8q`, `shape6tri`, ...): the in-plane node ordering is the one of
//! the corresponding plane / expanded solid element (`src/gen3dfrom2d.f`,
//! `src/shape*.f`). Axisymmetric coordinates are `(r, z)` with `r > 0`.
//!
//! `T3D3` connectivity follows `test/truss2.inp`: `[end1, midside, end2]`.
//! `GAPUNI` connectivity is `[node1, node2]`.
//!
//! Deviations from CalculiX (documented, deliberate)
//! ------------------------------------------------
//!
//! * CalculiX expands axisymmetric elements into a **2-degree** 3-D wedge
//!   (`iaxial = 180`, `src/gen3dfrom2d.f`, `src/solidsections.f`) and scales
//!   point loads / mass elements by `1/180`. The present implementation
//!   integrates the equivalent **full revolution** analytically with the
//!   factor `2*pi*r`. Displacements, strains and stresses are identical;
//!   masses, stiffnesses and loads are the ones of the complete 360-degree
//!   structure (the contract of this crate). The `*SOLID SECTION` thickness
//!   of an axisymmetric element is ignored, as in CalculiX.
//! * Nodes on the axis (`r = 0`) are accepted. The hoop strain uses the
//!   analytic limit `lim_{r->0} u_r/r = du_r/dr`; negative radii are
//!   rejected with [`ElemError::NonPositiveRadius`].
//! * CalculiX's expanded axisymmetric element reports one result point per
//!   3-D Gauss point (e.g. 9 for CAX6, 8 for CAX8R); the analytic hoop
//!   integration collapses the circumferential direction, so this crate
//!   reports one point per in-plane Gauss point (3 for CAX6, 4 for CAX8R).
//! * Membranes are supported for **flat** elements only. CalculiX expands
//!   them into thin C3D* solids and therefore also allows curved membranes;
//!   a non-planar geometry is rejected with
//!   [`ElemError::NonPlanarMembrane`] instead of being silently
//!   mis-integrated.
//! * The reduced-integration variants use Flanagan-Belytschko hourglass
//!   control built with [`ccx_fem::hourglass::stabilize_reduced`]:
//!   - `CAX4R` rank 4 -> 7 (the only physical zero mode is the axial
//!     translation); the three spurious modes are suppressed.
//!   - `M3D4R` and `M3D8R` get the two/one in-plane hourglass modes of the
//!     corresponding plane elements. The entire transverse subspace stays
//!     zero-energy, because this port's flat membrane has no bending
//!     stiffness.
//!   - `CAX8R` is left unstabilised, matching CalculiX, which applies
//!     `hgstiffness` only to `C3D8R` (`src/e_c3d.f:1201`). In the 2-D
//!     idealisation its reduced stiffness has rank 14 of 16 (axial
//!     translation plus one spurious mode).
//! * Consistent masses always use the full quadrature rule (the convention
//!   of [`ccx_fem::element_mass`]) instead of CalculiX's stiffness rule, so
//!   the total mass is exact also for reduced elements.
//!
//! No `unsafe` code is used. Invalid user data never panics: it is reported
//! through [`ElemError`].

#![forbid(unsafe_code)]

pub mod axisym;
pub mod gap;
pub mod membrane;
pub mod truss3;

pub use axisym::{
    AxisymContext, AxisymKind, axisym_dofs_per_node, axisym_edge_load, axisym_mass, axisym_results,
    axisym_stiffness,
};
pub use gap::{
    GapUniContext, GapUniResponse, gap_direction, gap_opening, gap_response, gap_stiffness,
    gap_tangent, is_gap_element,
};
pub use membrane::{
    MembraneContext, MembraneKind, membrane_dofs_per_node, membrane_edge_load, membrane_mass,
    membrane_results, membrane_stiffness,
};
pub use truss3::truss3_stiffness;

use ccx_fem::FemError;

/// Errors produced by the element routines of this crate.
///
/// Material errors are forwarded transparently from [`ccx_fem`] through
/// [`ElemError::Fem`] so that the message is identical to the rest of the
/// port (missing `*ELASTIC`, non-isotropic material, invalid constants).
#[derive(Debug, thiserror::Error)]
pub enum ElemError {
    /// Error raised by the shared material / shape machinery of `ccx-fem`.
    #[error(transparent)]
    Fem(#[from] FemError),

    #[error("element type '{etype}' is not supported by ccx-elements2")]
    Unsupported { etype: String },

    #[error("element type {etype} expects {expected} nodes, got {got}")]
    NodeCount {
        etype: String,
        expected: usize,
        got: usize,
    },

    #[error("local displacement vector has {got} entries, expected {expected}")]
    DisplacementLength { expected: usize, got: usize },

    #[error("bad Jacobian determinant {det} (must be finite and > 0)")]
    BadJacobian { det: f64 },

    #[error("axisymmetric node {node} has negative radius r={r}; r must be >= 0")]
    NonPositiveRadius { node: usize, r: f64 },

    #[error("axisymmetric integration point has negative radius r={r}")]
    NonPositiveIntegrationRadius { r: f64 },

    #[error("membrane thickness must be finite and positive, got {thickness}")]
    InvalidThickness { thickness: f64 },

    #[error("cross-section area must be finite and positive, got {area}")]
    InvalidArea { area: f64 },

    #[error("Young's modulus must be finite and positive, got {young}")]
    InvalidYoung { young: f64 },

    #[error("gap stiffness must be finite and positive, got {stiffness}")]
    InvalidStiffness { stiffness: f64 },

    #[error("gap 'force at infinite clearance' must be finite and positive, got {value}")]
    InvalidGapSmoothing { value: f64 },

    #[error("gap direction must be a finite, nonzero 3-vector")]
    InvalidDirection,

    #[error("edge {edge} is not defined for element type {etype}")]
    BadEdge { edge: u8, etype: String },

    #[error("degenerate element geometry: {0}")]
    Degenerate(String),

    #[error(
        "non-planar membrane element: out-of-plane deviation {deviation} exceeds {limit} \
         (curved membranes are not supported by this port)"
    )]
    NonPlanarMembrane { deviation: f64, limit: f64 },

    #[error("invalid density {density}")]
    InvalidDensity { density: f64 },
}

impl ElemError {
    /// Build an [`ElemError::Unsupported`] from an element type.
    pub(crate) fn unsupported(etype: &ccx_model::ElementType) -> Self {
        ElemError::Unsupported {
            etype: etype.name().to_string(),
        }
    }
}

/// Reject `NaN`/infinite node coordinates of a 2-D element.
pub(crate) fn check_finite2(coords: &[[f64; 2]]) -> Result<(), ElemError> {
    for c in coords {
        if !c[0].is_finite() || !c[1].is_finite() {
            return Err(ElemError::Degenerate(format!(
                "non-finite node coordinate ({}, {})",
                c[0], c[1]
            )));
        }
    }
    Ok(())
}

/// Reject `NaN`/infinite node coordinates of a 3-D element.
pub(crate) fn check_finite3(coords: &[[f64; 3]]) -> Result<(), ElemError> {
    for c in coords {
        if !c.iter().all(|v| v.is_finite()) {
            return Err(ElemError::Degenerate(format!(
                "non-finite node coordinate ({}, {}, {})",
                c[0], c[1], c[2]
            )));
        }
    }
    Ok(())
}

/// `2 * pi`.
pub(crate) const TWO_PI: f64 = std::f64::consts::TAU;

/// Inverse and determinant of a `2 x 2` matrix, row-major.
pub(crate) fn inverse2(j: [[f64; 2]; 2], det: f64) -> [[f64; 2]; 2] {
    [
        [j[1][1] / det, -j[0][1] / det],
        [-j[1][0] / det, j[0][0] / det],
    ]
}

/// `out += w * B^T * D * B` for a `6 x ndof` strain-displacement matrix.
pub(crate) fn add_bt_db6(out: &mut [f64], ndof: usize, b: &[f64], d: &[[f64; 6]; 6], w: f64) {
    // db = D * B (6 x ndof)
    let mut db = vec![0.0; 6 * ndof];
    for i in 0..6 {
        for k in 0..6 {
            let dik = d[i][k];
            if dik == 0.0 {
                continue;
            }
            for j in 0..ndof {
                db[i * ndof + j] += dik * b[k * ndof + j];
            }
        }
    }
    for i in 0..ndof {
        for j in 0..ndof {
            let mut s = 0.0;
            for r in 0..6 {
                s += b[r * ndof + i] * db[r * ndof + j];
            }
            out[i * ndof + j] += w * s;
        }
    }
}

/// `out += w * B^T * D * B` for a `3 x ndof` plane-stress matrix.
pub(crate) fn add_bt_db3(out: &mut [f64], ndof: usize, b: &[f64], d: &[[f64; 3]; 3], w: f64) {
    let mut db = vec![0.0; 3 * ndof];
    for i in 0..3 {
        for k in 0..3 {
            let dik = d[i][k];
            if dik == 0.0 {
                continue;
            }
            for j in 0..ndof {
                db[i * ndof + j] += dik * b[k * ndof + j];
            }
        }
    }
    for i in 0..ndof {
        for j in 0..ndof {
            let mut s = 0.0;
            for r in 0..3 {
                s += b[r * ndof + i] * db[r * ndof + j];
            }
            out[i * ndof + j] += w * s;
        }
    }
}

/// Density of a material following the `ccx-fem` convention: absent means
/// zero, negative is an error.
pub(crate) fn density(material: &ccx_model::Material) -> Result<f64, ElemError> {
    match material.density {
        None => Ok(0.0),
        Some(d) if d.is_finite() && d >= 0.0 => Ok(d),
        Some(d) => Err(ElemError::InvalidDensity { density: d }),
    }
}

/// Edge node children (0-based) in CalculiX `P1..P4` order for a 2-D
/// shape family.
///
/// `*DLOAD` addresses the edges of plane/stress/strain, axisymmetric and
/// membrane elements as `P1..P4`; `src/dloads.f` shifts them to the 3-D
/// side faces `P3..P6` of the expanded element, which is the same edge
/// order used here. Quadratic edges list `[end1, end2, midside]`, matching
/// [`ccx_fem::shape::line_shape`].
pub(crate) fn edge_nodes(shape: ccx_fem::ShapeKind, edge: u8) -> Option<Vec<usize>> {
    use ccx_fem::ShapeKind;
    let e = match shape {
        ShapeKind::Tri3 => match edge {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 0],
            _ => return None,
        },
        ShapeKind::Quad4 => match edge {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 3],
            4 => vec![3, 0],
            _ => return None,
        },
        ShapeKind::Tri6 => match edge {
            1 => vec![0, 1, 3],
            2 => vec![1, 2, 4],
            3 => vec![2, 0, 5],
            _ => return None,
        },
        ShapeKind::Quad8 => match edge {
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
    fn density_convention() {
        let mut m = ccx_model::Material::default();
        assert_eq!(density(&m).unwrap(), 0.0);
        m.density = Some(1.5);
        assert_eq!(density(&m).unwrap(), 1.5);
        m.density = Some(-2.0);
        assert!(matches!(density(&m), Err(ElemError::InvalidDensity { .. })));
    }
}
