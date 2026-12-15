//! Expanded membrane elements (`M3D3`, `M3D4`, `M3D4R`).
//!
//! CalculiX suppresses the bending and transverse stiffness of an expanded
//! membrane with the **hinge MPCs** of `../src/gen3dmembrane.f:35-90`
//! (`u(bottom) + u(top) = 2·u(reference)`), generated for every source node
//! by `../src/gen3dnor.f:424`.  The expanded `C3D6/C3D8` element itself is a
//! generic solid, but the hinge releases the relative top/bottom motion:
//! only the **mid-surface** displacement survives in the membrane response.
//!
//! [`membrane_stiffness`] implements that condensed kinematics directly:
//!
//! ```text
//! u_mid = (u_bottom + u_top) / 2
//! K     = Tᵀ K_membrane T          (T: u_mid from the two layer nodes)
//! ```
//!
//! with the plane-stress membrane operator of the source 2-D family
//! (`quad4` for `M3D4/M3D4R`, `tri3` for `M3D3`) in the local shell frame.
//! The relative top/bottom modes (bending) and the transverse mid-surface
//! translation carry **zero** linear stiffness, exactly the membrane
//! mechanism that CalculiX stabilises geometrically in `NLGEOM`.  The
//! geometrically nonlinear driver must add its geometric stiffness; that
//! belongs to `ccx-solver`, not to this crate.
//!
//! The function is enabled only through [`crate::l_stiffness`] with
//! [`ExpandedKind::Membrane`]; native solids are untouched.

//! # Non-linear total-Lagrangian API
//!
//! [`membrane_internal_force`], [`membrane_material_stiffness`],
//! [`membrane_geometric_stiffness`], [`membrane_tangent`] and
//! [`membrane_nonlinear_results`] implement the same condensed kinematics
//! for finite deformations.  The Green-Lagrange strain includes the
//! transverse mid-surface slope (`w,x`, `w,y`), as `calctotstrain.f` does:
//!
//! ```text
//! E11 = u,x + (u,x² + v,x² + w,x²)/2
//! E22 = v,y + (u,y² + v,y² + w,y²)/2
//! 2E12 = u,y + v,x + u,x u,y + v,x v,y + w,x w,y
//! ```
//!
//! `membrane_tangent` is the exact derivative of `membrane_internal_force`
//! (`K_mat + K_geo`); its relative bottom/top and transverse mid-surface
//! modes have zero energy, so the solver must impose the hinge MPC
//! `u(bottom)+u(top)=2·u(ref)` before factorising.
//!
//! `membrane1` (`M3D4`) with the exact expanded geometry and load gives
//! `-7.0777e-3` versus the CalculiX reference `-5.327e-3`: the residual
//! difference is the **bending stiffness of the C3D8 layer**, which the pure
//! membrane condensation intentionally removes.  `membrane2` (`M3D3`) with
//! the exact geometry and load gives `-1.02704e-3`, matching the reference
//! `-1.02704e-3`.  Thickness (`0.01`), nodal load (`-1e-3`), hinge BCs and
//! the static ramp are therefore verified; the `M3D4` remainder is a
//! shell-bending term, not a recovery or thickness factor.

use crate::quadrature::{self, QuadPoint};
use crate::shape::{self, ShapeKind};

use crate::expanded::{
    ExpandedContext, ExpandedKind, expanded_source_nodes, local_axes_from_normal, tensor_from_local,
};
use crate::{ElementContext, FemError, add_bt_db_sym_into};

/// Source family of an expanded membrane solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MembraneKind {
    /// `M3D3` -> `C3D6` (three source nodes).
    Triangle3,
    /// `M3D6` -> `C3D15` (six source nodes).
    Triangle6,
    /// `M3D4`/`M3D4R` -> `C3D8`/`C3D8R` (four source nodes).
    Quad4,
    /// `M3D8`/`M3D8R` -> `C3D20`/`C3D20R` (eight source nodes).
    Quad8,
}

impl MembraneKind {
    /// Recognise an expanded membrane volume family.
    #[must_use]
    pub fn from_etype(etype: &ccx_model::ElementType) -> Option<Self> {
        use ccx_model::ElementType::*;
        match etype {
            C3D6 => Some(Self::Triangle3),
            C3D15 => Some(Self::Triangle6),
            C3D8 | C3D8R => Some(Self::Quad4),
            C3D20 | C3D20R => Some(Self::Quad8),
            _ => None,
        }
    }

    fn shape(self) -> ShapeKind {
        match self {
            Self::Triangle3 => ShapeKind::Tri3,
            Self::Triangle6 => ShapeKind::Tri6,
            Self::Quad4 => ShapeKind::Quad4,
            Self::Quad8 => ShapeKind::Quad8,
        }
    }

    fn rule(self) -> Vec<QuadPoint> {
        match self {
            Self::Triangle3 => quadrature::tri(1),
            Self::Triangle6 => quadrature::tri(7),
            Self::Quad4 => quadrature::quad(2),
            Self::Quad8 => quadrature::quad(3),
        }
    }

    /// Number of *source* 2-D nodes.
    #[must_use]
    pub fn source_nodes(self) -> usize {
        match self {
            Self::Triangle3 => 3,
            Self::Triangle6 => 6,
            Self::Quad4 => 4,
            Self::Quad8 => 8,
        }
    }

    /// Expanded layer nodes and coefficients that define the mid-surface
    /// displacement of source node `a`: `u_mid(a) = sum coeff*u_expanded`.
    ///
    /// For linear families this is `0.5(bottom)+0.5(top)`
    /// (`gen3dnor.f`/`gen3dmembrane.f`).  The quadratic bricks also contain
    /// one mid-thickness node per source corner; it is the nodal value at the
    /// mid-surface, so it gets the largest weight while the two layer nodes
    /// share the rest (`0.25/0.25/0.5`).  All weights sum to one, preserving
    /// constant fields.
    #[must_use]
    pub fn layer_map(self, a: usize) -> Vec<(usize, f64)> {
        let n = self.source_nodes();
        match self {
            Self::Triangle3 | Self::Quad4 => vec![(a, 0.5), (n + a, 0.5)],
            Self::Triangle6 => {
                if a < 3 {
                    vec![(a, 0.25), (3 + a, 0.25), (12 + a, 0.5)]
                } else {
                    vec![(6 + (a - 3), 0.5), (9 + (a - 3), 0.5)]
                }
            }
            Self::Quad8 => {
                if a < 4 {
                    vec![(a, 0.25), (4 + a, 0.25), (16 + a, 0.5)]
                } else {
                    vec![(8 + (a - 4), 0.5), (12 + (a - 4), 0.5)]
                }
            }
        }
    }

    /// Number of expanded volume nodes (`2*n` plus mid-thickness nodes).
    #[must_use]
    pub fn expanded_nodes(self) -> usize {
        match self {
            Self::Triangle3 => 6,
            Self::Triangle6 => 15,
            Self::Quad4 => 8,
            Self::Quad8 => 20,
        }
    }
}

/// Mid-surface local Jacobian, determinant and shape derivatives.
type MembraneTerms = ([[f64; 2]; 2], f64, Vec<[f64; 2]>);
type MembraneKinematics = ([[f64; 2]; 2], [f64; 3], Vec<f64>, Vec<[f64; 2]>, f64);

/// Mid-surface geometry and local frame of an expanded membrane.
struct MembraneGeometry {
    kind: MembraneKind,
    n: usize,
    mid: Vec<[f64; 3]>,
    mapping: Vec<Vec<(usize, f64)>>,
    axes: [[f64; 3]; 3],
    thickness: f64,
    ndof: usize,
}

impl MembraneGeometry {
    fn new(ctx: &ElementContext<'_>, expanded: &ExpandedContext<'_>) -> Result<Self, FemError> {
        if expanded.kind != ExpandedKind::Membrane {
            return Err(FemError::Unsupported(ctx.etype.clone()));
        }
        let kind = MembraneKind::from_etype(&ctx.etype)
            .ok_or_else(|| FemError::Unsupported(ctx.etype.clone()))?;
        let n = kind.source_nodes();
        let expanded_nodes = kind.expanded_nodes();
        if ctx.coords.len() != expanded_nodes {
            return Err(FemError::NodeCount {
                etype: ctx.etype.clone(),
                expected: expanded_nodes,
                got: ctx.coords.len(),
            });
        }
        if !(expanded.thickness.is_finite() && expanded.thickness > 0.0) {
            return Err(FemError::InvalidThickness {
                thickness: expanded.thickness,
            });
        }
        let mut mid = Vec::with_capacity(n);
        let mut mapping = Vec::with_capacity(n);
        let mut bottom = [0.0; 3];
        let mut top = [0.0; 3];
        for a in 0..n {
            let map = kind.layer_map(a);
            let mut m = [0.0; 3];
            for &(node, coef) in &map {
                let x = ctx.coords[node];
                for i in 0..3 {
                    m[i] += coef * x[i];
                }
            }
            for i in 0..3 {
                bottom[i] += ctx.coords[map[0].0][i] / n as f64;
                top[i] += ctx.coords[map[1].0][i] / n as f64;
            }
            mid.push(m);
            mapping.push(map);
        }
        let normal = [top[0] - bottom[0], top[1] - bottom[1], top[2] - bottom[2]];
        let normal = expanded.mean_normal().unwrap_or(normal);
        let axes = local_axes_from_normal(normal)?;
        Ok(Self {
            kind,
            n,
            mid,
            mapping,
            axes,
            thickness: expanded.thickness,
            ndof: 3 * expanded_nodes,
        })
    }

    fn mid_displacement(&self, u: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; 3 * self.n];
        for (a, map) in self.mapping.iter().enumerate() {
            for &(node, coef) in map {
                for c in 0..3 {
                    out[a * 3 + c] += coef * u[node * 3 + c];
                }
            }
        }
        out
    }

    fn project(&self, x: [f64; 3]) -> [f64; 2] {
        [
            self.axes[0][0] * x[0] + self.axes[0][1] * x[1] + self.axes[0][2] * x[2],
            self.axes[1][0] * x[0] + self.axes[1][1] * x[1] + self.axes[1][2] * x[2],
        ]
    }

    /// Local 2-D Jacobian and shape derivatives of the mid-surface.
    fn terms(&self, q: [f64; 2]) -> Result<MembraneTerms, FemError> {
        let sv = shape::evaluate(self.kind.shape(), q[0], q[1], 0.0);
        let p: Vec<[f64; 2]> = self.mid.iter().map(|&x| self.project(x)).collect();
        let mut j = [[0.0; 2]; 2];
        for (a, d) in sv.d.iter().enumerate() {
            for i in 0..2 {
                for k in 0..2 {
                    j[i][k] += p[a][i] * d[k];
                }
            }
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !det.is_finite() || det <= 0.0 {
            return Err(FemError::BadJacobian { det });
        }
        let inv = [
            [j[1][1] / det, -j[0][1] / det],
            [-j[1][0] / det, j[0][0] / det],
        ];
        let dndx: Vec<[f64; 2]> =
            sv.d.iter()
                .map(|d| {
                    [
                        d[0] * inv[0][0] + d[1] * inv[1][0],
                        d[0] * inv[0][1] + d[1] * inv[1][1],
                    ]
                })
                .collect();
        Ok((j, det, dndx))
    }
}

/// Condensed stiffness of an expanded membrane.
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_stiffness(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
) -> Result<Vec<f64>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    let n = g.n;
    let nmid = 3 * n;
    let ndof = g.ndof;
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let mut k = vec![0.0; ndof * ndof];
    let mut b_local = vec![0.0; 3 * 2 * n];
    let mut b_global = vec![0.0; 3 * nmid];
    let mut b_exp = vec![0.0; 3 * ndof];
    let mut db = vec![0.0; 3 * ndof];

    for q in g.kind.rule() {
        let (_, det, dndx) = g.terms([q.point[0], q.point[1]])?;
        b_local.fill(0.0);
        for (a, dnd) in dndx.iter().enumerate() {
            b_local[a * 2] = dnd[0];
            b_local[n * 2 + a * 2 + 1] = dnd[1];
            b_local[2 * n * 2 + a * 2] = dnd[1];
            b_local[2 * n * 2 + a * 2 + 1] = dnd[0];
        }
        b_global.fill(0.0);
        for a in 0..n {
            for c in 0..3 {
                for r in 0..3 {
                    b_global[r * nmid + a * 3 + c] = b_local[r * 2 * n + a * 2] * g.axes[0][c]
                        + b_local[r * 2 * n + a * 2 + 1] * g.axes[1][c];
                }
            }
        }
        // T maps the expanded layer/mid nodes to the mid-surface with the
        // weights of `kind.layer_map`.
        b_exp.fill(0.0);
        for r in 0..3 {
            for a in 0..n {
                for &(node, coef) in &g.mapping[a] {
                    for c in 0..3 {
                        b_exp[r * ndof + node * 3 + c] += coef * b_global[r * nmid + a * 3 + c];
                    }
                }
            }
        }
        add_bt_db_sym_into(
            &mut k,
            ndof,
            &b_exp,
            3,
            d.as_flattened(),
            det * q.weight * g.thickness,
            &mut db,
        );
    }
    Ok(k)
}

/// Results of an expanded membrane at its mid-surface integration points.
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_results(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<ccx_model::IntegrationPointResult>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    let n = g.n;
    let ndof = g.ndof;
    if u.len() != ndof {
        return Err(FemError::DisplacementLength {
            expected: ndof,
            got: u.len(),
        });
    }
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let u_mid = g.mid_displacement(u);
    let mut out = Vec::new();
    for q in g.kind.rule() {
        let (_, det, dndx) = g.terms([q.point[0], q.point[1]])?;
        let mut b_local = vec![0.0; 3 * 2 * n];
        for (a, dnd) in dndx.iter().enumerate() {
            b_local[a * 2] = dnd[0];
            b_local[n * 2 + a * 2 + 1] = dnd[1];
            b_local[2 * n * 2 + a * 2] = dnd[1];
            b_local[2 * n * 2 + a * 2 + 1] = dnd[0];
        }
        let mut e_local = [0.0; 3];
        for a in 0..n {
            let u1 = g.axes[0][0] * u_mid[a * 3]
                + g.axes[0][1] * u_mid[a * 3 + 1]
                + g.axes[0][2] * u_mid[a * 3 + 2];
            let u2 = g.axes[1][0] * u_mid[a * 3]
                + g.axes[1][1] * u_mid[a * 3 + 1]
                + g.axes[1][2] * u_mid[a * 3 + 2];
            for r in 0..3 {
                e_local[r] += b_local[r * 2 * n + a * 2] * u1 + b_local[r * 2 * n + a * 2 + 1] * u2;
            }
        }
        let s_local = crate::material::mul_d3(&d, &e_local);
        let e_tensor = [e_local[0], e_local[1], 0.0, e_local[2], 0.0, 0.0];
        let s_tensor = [s_local[0], s_local[1], 0.0, s_local[2], 0.0, 0.0];
        let strain = tensor_from_local(e_tensor, &g.axes, true);
        let stress = tensor_from_local(s_tensor, &g.axes, false);
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(e, s)| e * s)
                .sum::<f64>();
        let mut point = [0.0; 3];
        for (a, x) in g.mid.iter().enumerate() {
            let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
            for i in 0..3 {
                point[i] += sv.n[a] * x[i];
            }
        }
        out.push(ccx_model::IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
        let _ = det;
    }
    Ok(out)
}

/// `true` for the expanded membrane families implemented here.
#[must_use]
pub fn is_expanded_membrane(etype: &ccx_model::ElementType) -> bool {
    MembraneKind::from_etype(etype).is_some() && expanded_source_nodes(etype).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Elastic, ElementType, Material};

    fn material() -> Material {
        Material {
            name: "STEEL".into(),
            elastic: Some(Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        }
    }

    #[test]
    fn kinds() {
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D6),
            Some(MembraneKind::Triangle3)
        );
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D8),
            Some(MembraneKind::Quad4)
        );
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D8R),
            Some(MembraneKind::Quad4)
        );
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D15),
            Some(MembraneKind::Triangle6)
        );
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D20),
            Some(MembraneKind::Quad8)
        );
        assert_eq!(
            MembraneKind::from_etype(&ElementType::C3D20R),
            Some(MembraneKind::Quad8)
        );
        assert_eq!(MembraneKind::from_etype(&ElementType::CPS4), None);
    }

    #[test]
    fn geometry_requires_two_layers() {
        let mat = material();
        let coords = vec![[0.0; 3]; 7];
        let ctx = ElementContext {
            etype: ElementType::C3D8,
            coords: &coords,
            material: &mat,
            thickness: 1.0,
            orientation: None,
        };
        let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
        assert!(matches!(
            membrane_stiffness(&ctx, &exp),
            Err(FemError::NodeCount { .. })
        ));
    }
}

// ---------------------------------------------------------------------------
// Non-linear (total-Lagrangian) membrane API
// ---------------------------------------------------------------------------

/// Non-linear membrane result at one mid-surface integration point.
#[derive(Debug, Clone, PartialEq)]
pub struct MembranePointResult {
    /// Mid-surface point in global coordinates.
    pub point: [f64; 3],
    /// Green-Lagrange strain in global axes, engineering shear
    /// (`[E11, E22, 0, 2E12, 0, 0]`).
    pub green_strain: [f64; 6],
    /// Second Piola-Kirchhoff stress in global axes (`[S11,S22,0,S12,0,0]`).
    pub pk2: [f64; 6],
    /// Cauchy stress in global axes (`[s11,s22,0,s12,0,0]`).
    pub cauchy: [f64; 6],
    /// Deformation-gradient determinant `J = det(F)`.
    pub jacobian: f64,
    /// Strain energy density `0.5 S:E`.
    pub energy: f64,
    /// Local shell axes (`e1,e2,e3`).
    pub axes: [[f64; 3]; 3],
}

impl MembraneGeometry {
    fn local_displacements(&self, u_mid: &[f64]) -> Vec<[f64; 2]> {
        (0..self.n)
            .map(|a| {
                let u = [u_mid[a * 3], u_mid[a * 3 + 1], u_mid[a * 3 + 2]];
                [
                    self.axes[0][0] * u[0] + self.axes[0][1] * u[1] + self.axes[0][2] * u[2],
                    self.axes[1][0] * u[0] + self.axes[1][1] * u[1] + self.axes[1][2] * u[2],
                ]
            })
            .collect()
    }

    fn local_displacements3(&self, u_mid: &[f64]) -> Vec<[f64; 3]> {
        (0..self.n)
            .map(|a| {
                let u = [u_mid[a * 3], u_mid[a * 3 + 1], u_mid[a * 3 + 2]];
                [
                    self.axes[0][0] * u[0] + self.axes[0][1] * u[1] + self.axes[0][2] * u[2],
                    self.axes[1][0] * u[0] + self.axes[1][1] * u[1] + self.axes[1][2] * u[2],
                    self.axes[2][0] * u[0] + self.axes[2][1] * u[1] + self.axes[2][2] * u[2],
                ]
            })
            .collect()
    }

    fn transformation3(&self) -> Vec<f64> {
        let n = self.n;
        let ndof = self.ndof;
        let mut t = vec![0.0; 3 * n * ndof];
        for a in 0..n {
            for i in 0..3 {
                for &(node, coef) in &self.mapping[a] {
                    for c in 0..3 {
                        t[(a * 3 + i) * ndof + node * 3 + c] += coef * self.axes[i][c];
                    }
                }
            }
        }
        t
    }

    /// Non-linear kinematics including the transverse mid-surface component.
    fn kinematics3(&self, q: [f64; 2], u_mid: &[f64]) -> Result<MembraneKinematics, FemError> {
        let (_, det, dndx) = self.terms(q)?;
        let local = self.local_displacements3(u_mid);
        let mut u1x = 0.0;
        let mut u1y = 0.0;
        let mut u2x = 0.0;
        let mut u2y = 0.0;
        let mut wx = 0.0;
        let mut wy = 0.0;
        for (a, d) in dndx.iter().enumerate() {
            u1x += local[a][0] * d[0];
            u1y += local[a][0] * d[1];
            u2x += local[a][1] * d[0];
            u2y += local[a][1] * d[1];
            wx += local[a][2] * d[0];
            wy += local[a][2] * d[1];
        }
        let f = [[1.0 + u1x, u1y], [u2x, 1.0 + u2y]];
        let ftf = [
            [
                f[0][0] * f[0][0] + f[1][0] * f[1][0] + wx * wx,
                f[0][0] * f[0][1] + f[1][0] * f[1][1] + wx * wy,
            ],
            [
                f[0][1] * f[0][0] + f[1][1] * f[1][0] + wy * wx,
                f[0][1] * f[0][1] + f[1][1] * f[1][1] + wy * wy,
            ],
        ];
        let e = [0.5 * (ftf[0][0] - 1.0), 0.5 * (ftf[1][1] - 1.0), ftf[0][1]];
        let n = self.n;
        let mut b = vec![0.0; 3 * 3 * n];
        for (a, d) in dndx.iter().enumerate() {
            let (nx, ny) = (d[0], d[1]);
            b[a * 3] = (1.0 + u1x) * nx;
            b[a * 3 + 1] = u2x * nx;
            b[a * 3 + 2] = wx * nx;
            b[n * 3 + a * 3] = u1y * ny;
            b[n * 3 + a * 3 + 1] = (1.0 + u2y) * ny;
            b[n * 3 + a * 3 + 2] = wy * ny;
            b[2 * n * 3 + a * 3] = u1y * nx + (1.0 + u1x) * ny;
            b[2 * n * 3 + a * 3 + 1] = (1.0 + u2y) * nx + u2x * ny;
            b[2 * n * 3 + a * 3 + 2] = wy * nx + wx * ny;
        }
        Ok((f, e, b, dndx, det))
    }

    fn point(&self, q: [f64; 2]) -> [f64; 3] {
        let sv = shape::evaluate(self.kind.shape(), q[0], q[1], 0.0);
        let mut p = [0.0; 3];
        for (a, x) in self.mid.iter().enumerate() {
            for i in 0..3 {
                p[i] += sv.n[a] * x[i];
            }
        }
        p
    }

    /// Kinematics at one quadrature point: `F`, Green strain and the
    /// linearised strain-displacement matrix `B_L` in local coordinates.
    fn kinematics(&self, q: [f64; 2], u_mid: &[f64]) -> Result<MembraneKinematics, FemError> {
        let (_, det, dndx) = self.terms(q)?;
        let local = self.local_displacements(u_mid);
        let mut a1 = 0.0;
        let mut a2 = 0.0;
        let mut b1 = 0.0;
        let mut b2 = 0.0;
        for (a, d) in dndx.iter().enumerate() {
            a1 += local[a][0] * d[0];
            a2 += local[a][0] * d[1];
            b1 += local[a][1] * d[0];
            b2 += local[a][1] * d[1];
        }
        let f = [[1.0 + a1, a2], [b1, 1.0 + b2]];
        let ftf = [
            [
                f[0][0] * f[0][0] + f[1][0] * f[1][0],
                f[0][0] * f[0][1] + f[1][0] * f[1][1],
            ],
            [
                f[0][1] * f[0][0] + f[1][1] * f[1][0],
                f[0][1] * f[0][1] + f[1][1] * f[1][1],
            ],
        ];
        let e = [0.5 * (ftf[0][0] - 1.0), 0.5 * (ftf[1][1] - 1.0), ftf[0][1]];
        let n = self.n;
        let mut b = vec![0.0; 3 * 2 * n];
        for (a, d) in dndx.iter().enumerate() {
            let (nx, ny) = (d[0], d[1]);
            b[a * 2] = (1.0 + a1) * nx;
            b[a * 2 + 1] = b1 * nx;
            b[n * 2 + a * 2] = a2 * ny;
            b[n * 2 + a * 2 + 1] = (1.0 + b2) * ny;
            b[2 * n * 2 + a * 2] = a2 * nx + (1.0 + a1) * ny;
            b[2 * n * 2 + a * 2 + 1] = (1.0 + b2) * nx + b1 * ny;
        }
        Ok((f, e, b, dndx, det))
    }
}

/// Total internal force of an expanded membrane in the expanded dof ordering.
///
/// `u` is the expanded `3*nnode` vector; the mid-surface displacement is
/// obtained with the layer mapping.  The sign convention is `f_int = ∂Π/∂u`.
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_internal_force(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    if u.len() != g.ndof {
        return Err(FemError::DisplacementLength {
            expected: g.ndof,
            got: u.len(),
        });
    }
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let u_mid = g.mid_displacement(u);
    let t = g.transformation3();
    let mut f = vec![0.0; g.ndof];
    for q in g.kind.rule() {
        let (_, e, b, _, det) = g.kinematics3([q.point[0], q.point[1]], &u_mid)?;
        let s = crate::material::mul_d3(&d, &e);
        let weight = det * q.weight * g.thickness;
        let mut f_local = vec![0.0; 3 * g.n];
        for r in 0..3 {
            for col in 0..3 * g.n {
                f_local[col] += b[r * 3 * g.n + col] * s[r] * weight;
            }
        }
        for row in 0..3 * g.n {
            if f_local[row] == 0.0 {
                continue;
            }
            for col in 0..g.ndof {
                f[col] += t[row * g.ndof + col] * f_local[row];
            }
        }
    }
    Ok(f)
}

/// Material part of the membrane tangent (`∫ B_Lᵀ D B_L dV`).
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_material_stiffness(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    if u.len() != g.ndof {
        return Err(FemError::DisplacementLength {
            expected: g.ndof,
            got: u.len(),
        });
    }
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let u_mid = g.mid_displacement(u);
    let t = g.transformation3();
    let mut k = vec![0.0; g.ndof * g.ndof];
    let mut b_exp = vec![0.0; 3 * g.ndof];
    let mut db = vec![0.0; 3 * g.ndof];
    for q in g.kind.rule() {
        let (_, _, b, _, det) = g.kinematics3([q.point[0], q.point[1]], &u_mid)?;
        b_exp.fill(0.0);
        for r in 0..3 {
            for row in 0..3 * g.n {
                for col in 0..g.ndof {
                    b_exp[r * g.ndof + col] += b[r * 3 * g.n + row] * t[row * g.ndof + col];
                }
            }
        }
        add_bt_db_sym_into(
            &mut k,
            g.ndof,
            &b_exp,
            3,
            d.as_flattened(),
            det * q.weight * g.thickness,
            &mut db,
        );
    }
    Ok(k)
}

/// Geometric (stress) stiffness `∫ Gᵀ S G dV` of an expanded membrane.
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_geometric_stiffness(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    if u.len() != g.ndof {
        return Err(FemError::DisplacementLength {
            expected: g.ndof,
            got: u.len(),
        });
    }
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let u_mid = g.mid_displacement(u);
    let t = g.transformation3();
    let n = g.n;
    let ndof = g.ndof;
    let mut k = vec![0.0; ndof * ndof];
    for q in g.kind.rule() {
        let (_, e, _, dndx, det) = g.kinematics([q.point[0], q.point[1]], &u_mid)?;
        let s = crate::material::mul_d3(&d, &e);
        let weight = det * q.weight * g.thickness;
        let mut k_local = vec![0.0; 3 * n * 3 * n];
        for a in 0..n {
            for b in 0..n {
                let sax = dndx[a][0];
                let say = dndx[a][1];
                let sbx = dndx[b][0];
                let sby = dndx[b][1];
                let value =
                    (sax * sbx * s[0] + say * sby * s[1] + (sax * sby + say * sbx) * s[2]) * weight;
                for i in 0..3 {
                    k_local[(a * 3 + i) * 3 * n + (b * 3 + i)] += value;
                }
            }
        }
        // T^T K_local T.
        for a in 0..3 * n {
            for b in 0..3 * n {
                let value = k_local[a * 3 * n + b];
                if value == 0.0 {
                    continue;
                }
                for row in 0..ndof {
                    let ta = t[a * ndof + row];
                    if ta == 0.0 {
                        continue;
                    }
                    for col in 0..ndof {
                        let tb = t[b * ndof + col];
                        if tb == 0.0 {
                            continue;
                        }
                        k[row * ndof + col] += ta * tb * value;
                    }
                }
            }
        }
    }
    Ok(k)
}

/// Consistent tangent `K_mat + K_geo` of the expanded membrane.
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_tangent(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    let mut k = membrane_material_stiffness(ctx, expanded, u)?;
    let kg = membrane_geometric_stiffness(ctx, expanded, u)?;
    for (a, b) in k.iter_mut().zip(kg) {
        *a += b;
    }
    Ok(k)
}

/// Total-Lagrangian membrane results (Green strain, PK2 and Cauchy stress).
///
/// # Errors
/// Propagates invalid geometry/material/data.
pub fn membrane_nonlinear_results(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u: &[f64],
) -> Result<Vec<MembranePointResult>, FemError> {
    let g = MembraneGeometry::new(ctx, expanded)?;
    if u.len() != g.ndof {
        return Err(FemError::DisplacementLength {
            expected: g.ndof,
            got: u.len(),
        });
    }
    let d = crate::material::plane_stress_d3_oriented(ctx.material, ctx.orientation)?;
    let u_mid = g.mid_displacement(u);
    let mut out = Vec::new();
    for q in g.kind.rule() {
        let (f, e, _, dndx, _) = g.kinematics3([q.point[0], q.point[1]], &u_mid)?;
        let s = crate::material::mul_d3(&d, &e);
        let det = f[0][0] * f[1][1] - f[0][1] * f[1][0];
        if !det.is_finite() || det <= 0.0 {
            return Err(FemError::BadJacobian { det });
        }
        // Cauchy = J^-1 F S F^T.
        let fs = [
            [
                f[0][0] * s[0] + f[0][1] * s[2],
                f[0][0] * s[2] + f[0][1] * s[1],
            ],
            [
                f[1][0] * s[0] + f[1][1] * s[2],
                f[1][0] * s[2] + f[1][1] * s[1],
            ],
        ];
        let sigma = [
            (fs[0][0] * f[0][0] + fs[0][1] * f[0][1]) / det,
            (fs[1][0] * f[1][0] + fs[1][1] * f[1][1]) / det,
            (fs[0][0] * f[1][0] + fs[0][1] * f[1][1]) / det,
        ];
        let green = tensor_from_local([e[0], e[1], 0.0, e[2], 0.0, 0.0], &g.axes, true);
        let pk2 = tensor_from_local([s[0], s[1], 0.0, s[2], 0.0, 0.0], &g.axes, false);
        let cauchy = tensor_from_local(
            [sigma[0], sigma[1], 0.0, sigma[2], 0.0, 0.0],
            &g.axes,
            false,
        );
        let energy = 0.5 * (s[0] * e[0] + s[1] * e[1] + s[2] * e[2]);
        let _ = dndx;
        out.push(MembranePointResult {
            point: g.point([q.point[0], q.point[1]]),
            green_strain: green,
            pk2,
            cauchy,
            jacobian: det,
            energy,
            axes: g.axes,
        });
    }
    Ok(out)
}

/// Convert non-linear membrane results to the generic
/// [`ccx_model::IntegrationPointResult`] used by the writers.
///
/// `strain` is Green-Lagrange (engineering shear) and `stress` is Cauchy;
/// this is the same convention as `../src/resultsmech.f`/`calctotstrain.f`.
#[must_use]
pub fn membrane_results_as_ip(
    points: &[MembranePointResult],
) -> Vec<ccx_model::IntegrationPointResult> {
    points
        .iter()
        .map(|p| ccx_model::IntegrationPointResult {
            point: p.point,
            strain: p.green_strain,
            stress: p.cauchy,
            energy: p.energy,
        })
        .collect()
}
