//! Axisymmetric continuum elements (`CAX3`, `CAX4`, `CAX4R`, `CAX6`,
//! `CAX8`, `CAX8R`).
//!
//! # Formulation
//!
//! The element is described in the `(r, z)` half-plane (`r >= 0`) and the
//! stiffness/mass are integrated over the complete revolution:
//!
//! ```text
//! K = 2*pi * integral B^T D B r dr dz
//! M = 2*pi * integral rho N_a N_b r dr dz
//! f = 2*pi * integral p N_a n_inward r ds        (edge pressure)
//! ```
//!
//! This is the exact counterpart of CalculiX's 2-degree wedge expansion
//! (`src/gen3dfrom2d.f`, `src/solidsection.f`: `thickness = 2*pi/180`,
//! `src/e_c3d.f:661` calls `shape20h_ax`). Displacements, strains and
//! stresses are identical to CalculiX's; stiffness, mass and loads are the
//! full-circle values. See the crate documentation for the details.
//!
//! # Nodes on the axis
//!
//! Nodes with `r = 0` are accepted. The hoop strain `u_r / r` is singular
//! there, but axisymmetry requires `u_r(0) = 0`, so the analytic limit is
//!
//! ```text
//! lim_{r->0} u_r/r = du_r/dr .
//! ```
//!
//! [`b_matrix`] uses that limit whenever the integration point sits exactly
//! on the axis; every regular Gauss point of a non-degenerate element has
//! `r > 0`, so the limit is only active for genuinely axis-touching result
//! points. Edge and mass integrals on the axis carry the factor `r = 0` and
//! therefore contribute nothing.
//!
//! # Output frame of the 3-D expansion
//!
//! CalculiX expands the element into a 2-degree wedge of a 3-D solid and
//! reports the stresses in the **global Cartesian** frame of that wedge
//! (`src/gen3dfrom2d.f`, `src/resultsmech.f`). At an angular position
//! `theta` of the wedge the local `(r, z, theta)` tensor maps to the
//! Cartesian components as
//!
//! ```text
//! sxx = s_rr cos^2 + s_tt sin^2
//! syy = s_zz
//! szz = s_rr sin^2 + s_tt cos^2
//! sxy = t_rz cos
//! sxz = (s_rr - s_tt) sin cos
//! syz = t_rz sin
//! ```
//!
//! with the same transformation for the strains. [`axisym_results`] applies
//! this rotation at the first reduced through-thickness Gauss station
//! (`theta = -pi/(180*sqrt(3))`, the `zeta = -1/sqrt(3)` layer of the
//! `gauss3d2` rule). This reproduces the small non-zero `sxz`/`syz` of
//! `test/axial.dat.ref` and `test/axiplane.dat.ref`. Note that CalculiX's
//! discrete wedge has additional parasitic `tau_rtheta`/`tau_theta-z` terms
//! of a few percent of `sxz`; they are interpolation artefacts of the 3-D
//! expansion and are not present in the exact axisymmetric formulation.
//!
//! # Strain-displacement matrix
//!
//! With `(u, v)` the radial and axial displacements of a node and
//! `(N_r, N_z)` its global shape-function derivatives:
//!
//! ```text
//! row 0 (xx = rr): [N_r, 0  ]
//! row 1 (yy = zz): [0,   N_z]
//! row 2 (zz = tt): [N/r, 0  ]      <- hoop strain
//! row 3 (xy = rz): [N_z, N_r]
//! row 4 (xz)     : [0,   0  ]
//! row 5 (yz)     : [0,   0  ]
//! ```
//!
//! # Integration rules
//!
//! Derived from `src/e_c3d.f` (which uses the expanded 3-D element and its
//! `mint3d`) and `src/gauss.f`:
//!
//! | element | in-plane rule (this crate) | CalculiX 3-D rule |
//! |---------|----------------------------|-------------------|
//! | CAX3    | 1-point triangle           | `gauss3d7`  (2 pts)  |
//! | CAX4    | 2x2 Gauss                  | `gauss3d2`  (8 pts)  |
//! | CAX4R   | 1-point (centre)           | `gauss3d1`  (1 pt)   |
//! | CAX6    | 3-point triangle           | `gauss3d8`  (9 pts)  |
//! | CAX8    | 3x3 Gauss                  | `gauss3d3`  (27 pts) |
//! | CAX8R   | 2x2 Gauss                  | `gauss3d2`  (8 pts)  |
//!
//! The in-plane rules are the same as the corresponding plane elements of
//! [`ccx_fem`]. Masses use the full (non-reduced) rule so that the total
//! mass is exact, following the convention of
//! [`ccx_fem::element_mass`].

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::{self, ShapeKind};
use ccx_model::{ElementType, IntegrationPointResult, Material};

use crate::{ElemError, TWO_PI, add_bt_db6, check_finite2, density, inverse2};

/// Half of the 2-degree wedge angle used by `gen3dfrom2d.f`
/// (`thickness = 2*pi/180 = 2 degrees`).  `theta = zeta * HALF_ANGLE`.
const WEDGE_HALF_ANGLE: f64 = std::f64::consts::PI / 180.0;

/// Through-thickness `zeta` coordinate of the first `gauss3d2` layer.
const FIRST_LAYER_ZETA: f64 = 0.577_350_269_189_625_7;

/// Rotation angle of the first 3-D Gauss layer, `-1/sqrt(3)` of 1 degree.
const FIRST_LAYER_ANGLE: f64 = -FIRST_LAYER_ZETA * WEDGE_HALF_ANGLE;

/// Axisymmetric element families.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AxisymKind {
    /// 3-node triangle `CAX3`.
    Cax3,
    /// 4-node quadrilateral `CAX4`.
    Cax4,
    /// 4-node quadrilateral `CAX4R` (reduced integration).
    Cax4R,
    /// 6-node triangle `CAX6`.
    Cax6,
    /// 8-node quadrilateral `CAX8`.
    Cax8,
    /// 8-node quadrilateral `CAX8R` (reduced integration).
    Cax8R,
}

impl AxisymKind {
    /// Recognise an axisymmetric element from its CalculiX name.
    ///
    /// [`ccx_model::ElementType`] has no dedicated `CAX*` variants, so a
    /// parser stores them as `ElementType::Unsupported("CAX8")`. Matching on
    /// [`ElementType::name`] also keeps working if the model later gains
    /// explicit variants.
    pub fn from_etype(etype: &ElementType) -> Result<AxisymKind, ElemError> {
        let name = etype.name().trim().to_ascii_uppercase();
        match name.as_str() {
            "CAX3" => Ok(AxisymKind::Cax3),
            "CAX4" => Ok(AxisymKind::Cax4),
            "CAX4R" => Ok(AxisymKind::Cax4R),
            "CAX6" => Ok(AxisymKind::Cax6),
            "CAX8" => Ok(AxisymKind::Cax8),
            "CAX8R" => Ok(AxisymKind::Cax8R),
            _ => Err(ElemError::unsupported(etype)),
        }
    }

    /// Shape-function family (2-D).
    pub fn shape(self) -> ShapeKind {
        match self {
            AxisymKind::Cax3 => ShapeKind::Tri3,
            AxisymKind::Cax4 | AxisymKind::Cax4R => ShapeKind::Quad4,
            AxisymKind::Cax6 => ShapeKind::Tri6,
            AxisymKind::Cax8 | AxisymKind::Cax8R => ShapeKind::Quad8,
        }
    }

    /// Number of nodes.
    pub fn nnode(self) -> usize {
        self.shape().nnode()
    }

    /// Quadrature rule used for stiffness and stresses.
    pub fn rule(self) -> Vec<QuadPoint> {
        match self {
            AxisymKind::Cax3 => quadrature::tri(1),
            AxisymKind::Cax4 => quadrature::quad(2),
            AxisymKind::Cax4R => quadrature::quad(1),
            AxisymKind::Cax6 => quadrature::tri(3),
            AxisymKind::Cax8 => quadrature::quad(3),
            AxisymKind::Cax8R => quadrature::quad(2),
        }
    }

    /// Full quadrature rule used for masses.
    pub fn full_rule(self) -> Vec<QuadPoint> {
        match self {
            AxisymKind::Cax3 => quadrature::tri(3),
            AxisymKind::Cax4 | AxisymKind::Cax4R => quadrature::quad(2),
            AxisymKind::Cax6 => quadrature::tri(7),
            AxisymKind::Cax8 | AxisymKind::Cax8R => quadrature::quad(3),
        }
    }
}

/// Context for one axisymmetric element.
pub struct AxisymContext<'a> {
    /// Element type (`CAX3/CAX4/CAX4R/CAX6/CAX8/CAX8R`).
    pub etype: ElementType,
    /// Node coordinates `(r, z)` in CalculiX node order, `r > 0`.
    pub coords: &'a [[f64; 2]],
    /// Material assigned to the element (isotropic elasticity).
    pub material: &'a Material,
}

/// Number of degrees of freedom per node of an axisymmetric element.
pub fn axisym_dofs_per_node() -> usize {
    2
}

struct Geometry {
    kind: AxisymKind,
    nnode: usize,
}

impl Geometry {
    fn new(ctx: &AxisymContext<'_>) -> Result<Geometry, ElemError> {
        let kind = AxisymKind::from_etype(&ctx.etype)?;
        let nnode = kind.nnode();
        if ctx.coords.len() != nnode {
            return Err(ElemError::NodeCount {
                etype: ctx.etype.name().to_string(),
                expected: nnode,
                got: ctx.coords.len(),
            });
        }
        check_finite2(ctx.coords)?;
        for (i, c) in ctx.coords.iter().enumerate() {
            if c[0] < 0.0 {
                return Err(ElemError::NonPositiveRadius {
                    node: i + 1,
                    r: c[0],
                });
            }
        }
        Ok(Geometry { kind, nnode })
    }
}

/// Jacobian of the `(r, z)` isoparametric map and its determinant.
fn jacobian(coords: &[[f64; 2]], dlocal: &[[f64; 3]]) -> Result<([[f64; 2]; 2], f64), ElemError> {
    let mut j = [[0.0; 2]; 2];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..2 {
            for k in 0..2 {
                j[i][k] += x[i] * dlocal[a][k];
            }
        }
    }
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    if !det.is_finite() || det <= 0.0 {
        return Err(ElemError::BadJacobian { det });
    }
    Ok((j, det))
}

/// Global derivatives `dN_a/dr`, `dN_a/dz`.
fn global_derivatives(dlocal: &[[f64; 3]], inv: [[f64; 2]; 2]) -> Vec<[f64; 2]> {
    dlocal
        .iter()
        .map(|d| {
            [
                d[0] * inv[0][0] + d[1] * inv[1][0],
                d[0] * inv[0][1] + d[1] * inv[1][1],
            ]
        })
        .collect()
}

/// `6 x 2*nnode` axisymmetric strain-displacement matrix.
///
/// The hoop row uses `N_a / r` for `r > 0` and the axis limit
/// `dN_a/dr` for `r = 0` (see the module documentation).
fn b_matrix(dndx: &[[f64; 2]], n: &[f64], r: f64, nnode: usize) -> Vec<f64> {
    let ndof = 2 * nnode;
    let mut b = vec![0.0; 6 * ndof];
    let on_axis = r == 0.0;
    for (a, d) in dndx.iter().enumerate() {
        let c = 2 * a;
        b[c] = d[0]; // rr
        b[ndof + c + 1] = d[1]; // zz (axial)
        b[2 * ndof + c] = if on_axis { d[0] } else { n[a] / r }; // hoop
        b[3 * ndof + c] = d[1]; // gamma_rz
        b[3 * ndof + c + 1] = d[0];
    }
    b
}

/// Integrate `B` and the full-revolution volume with the full rule.
///
/// Returns `(b_avg, volume)`.  `b_avg` keeps the six strain rows (the last
/// two are zero) flattened row-major, as required by
/// [`ccx_fem::hourglass::stiffness_parameter_flat`].
fn mean_strain_operator(
    kind: AxisymKind,
    coords: &[[f64; 2]],
    nnode: usize,
) -> Result<(Vec<f64>, f64), ElemError> {
    let ndof = 2 * nnode;
    let mut b_avg = vec![0.0; 6 * ndof];
    let mut volume = 0.0;
    for q in kind.full_rule() {
        let sv = shape::evaluate(kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = jacobian(coords, &sv.d)?;
        let inv = inverse2(j, det);
        let dndx = global_derivatives(&sv.d, inv);
        let r: f64 = sv.n.iter().zip(coords).map(|(n, x)| n * x[0]).sum();
        if !r.is_finite() || r < 0.0 {
            return Err(ElemError::NonPositiveIntegrationRadius { r });
        }
        let b = b_matrix(&dndx, &sv.n, r, nnode);
        let w = TWO_PI * r * det * q.weight;
        volume += w;
        for (dst, src) in b_avg.iter_mut().zip(&b) {
            *dst += w * src;
        }
    }
    if !volume.is_finite() || volume <= 0.0 {
        return Err(ElemError::Degenerate(format!(
            "axisymmetric element has zero volume ({volume})"
        )));
    }
    for v in &mut b_avg {
        *v /= volume;
    }
    Ok((b_avg, volume))
}

/// Add the Flanagan-Belytschko hourglass stiffness to a `CAX4R` element.
///
/// `CAX4R` has 8 dofs and a rank-4 one-point `B` (`rr, zz, tt, rz`).  The
/// only physical zero-energy mode of the axisymmetric idealisation is the
/// axial translation `u_z = 1`; the remaining three null vectors are
/// spurious hourglass modes.  This reproduces the effect of CalculiX's
/// `C3D8R` expansion (`src/gen3dfrom2d.f` renames `CAX4R` to `C3D8R A`,
/// `src/e_c3d.f` then calls `shape8hr`/`hgstiffness`):
///
/// ```text
/// K += E * a * sum_m g_m g_m^T
/// a  = 0.005 * sum(B_avg^2) * V          (V = full revolution)
/// ```
fn add_cax4r_hourglass(
    kind: AxisymKind,
    coords: &[[f64; 2]],
    nnode: usize,
    young: f64,
    k: &mut [f64],
) -> Result<(), ElemError> {
    debug_assert_eq!(kind, AxisymKind::Cax4R);
    let ndof = 2 * nnode;
    // One-point reduced operator.
    let q = kind.rule()[0];
    let sv = shape::evaluate(kind.shape(), q.point[0], q.point[1], 0.0);
    let (j, det) = jacobian(coords, &sv.d)?;
    let inv = inverse2(j, det);
    let dndx = global_derivatives(&sv.d, inv);
    let r: f64 = sv.n.iter().zip(coords).map(|(n, x)| n * x[0]).sum();
    if !r.is_finite() || r < 0.0 {
        return Err(ElemError::NonPositiveIntegrationRadius { r });
    }
    let b6 = b_matrix(&dndx, &sv.n, r, nnode);
    // Rows rr, zz, tt, rz (the two out-of-plane rows are identically zero).
    let b = &b6[..4 * ndof];
    let (b_avg, volume) = mean_strain_operator(kind, coords, nnode)?;

    // Only the axial translation is a physical zero mode.
    let mut axial = vec![0.0; ndof];
    for a in 0..nnode {
        axial[2 * a + 1] = 1.0;
    }
    let rigid: [&[f64]; 1] = [&axial];
    let rms = (nnode as f64).sqrt();
    ccx_fem::hourglass::stabilize_reduced(k, ndof, b, 4, &b_avg, volume, &rigid, rms, young)?;
    Ok(())
}

/// Rotate an axisymmetric `[rr, zz, tt, rz, 0, 0]` tensor to the Cartesian
/// frame of the 3-D expansion (`sxx, syy, szz, sxy, sxz, syz`).
fn rotate_to_cartesian(t: &mut [f64; 6], theta: f64) {
    let (s, c) = (theta.sin(), theta.cos());
    let (rr, zz, tt, rz) = (t[0], t[1], t[2], t[3]);
    t[0] = rr * c * c + tt * s * s;
    t[1] = zz;
    t[2] = rr * s * s + tt * c * c;
    t[3] = rz * c;
    t[4] = (rr - tt) * s * c;
    t[5] = rz * s;
}

/// Young's modulus after the material has been validated by
/// [`ccx_fem::material::d6`].
fn young_modulus(material: &Material) -> Result<f64, ElemError> {
    match material.elastic.as_ref() {
        Some(e) if e.young.is_finite() && e.young > 0.0 => Ok(e.young),
        _ => Err(ElemError::InvalidYoung {
            young: material.elastic.as_ref().map_or(f64::NAN, |e| e.young),
        }),
    }
}

/// Element stiffness matrix (`2*nnode` square, row-major).
pub fn axisym_stiffness(ctx: &AxisymContext<'_>) -> Result<Vec<f64>, ElemError> {
    let g = Geometry::new(ctx)?;
    let d = ccx_fem::material::d6(ctx.material)?;
    let ndof = 2 * g.nnode;
    let mut k = vec![0.0; ndof * ndof];
    for q in g.kind.rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = jacobian(ctx.coords, &sv.d)?;
        let inv = inverse2(j, det);
        let dndx = global_derivatives(&sv.d, inv);
        let r: f64 = sv.n.iter().zip(ctx.coords).map(|(n, x)| n * x[0]).sum();
        if !r.is_finite() || r < 0.0 {
            return Err(ElemError::NonPositiveIntegrationRadius { r });
        }
        let b = b_matrix(&dndx, &sv.n, r, g.nnode);
        add_bt_db6(&mut k, ndof, &b, &d, TWO_PI * r * det * q.weight);
    }
    if g.kind == AxisymKind::Cax4R {
        add_cax4r_hourglass(
            g.kind,
            ctx.coords,
            g.nnode,
            young_modulus(ctx.material)?,
            &mut k,
        )?;
    }
    Ok(k)
}

/// Strain, stress and energy density at every integration point.
///
/// `u` is the local displacement vector in node-major / dof-minor order
/// (`u1r, u1z, u2r, ...`). The reported point is `[r, z, 0]`. Strain and
/// stress are rotated to the Cartesian frame of the 3-D expansion, i.e.
/// `[xx, yy, zz, xy, xz, yz]` with `xx ~ rr`, `yy = zz` (axial) and
/// `zz ~ tt`; `xz`/`yz` are the small expansion shears described in the
/// module documentation.
pub fn axisym_results(
    ctx: &AxisymContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, ElemError> {
    let g = Geometry::new(ctx)?;
    let ndof = 2 * g.nnode;
    if u.len() != ndof {
        return Err(ElemError::DisplacementLength {
            expected: ndof,
            got: u.len(),
        });
    }
    let d = ccx_fem::material::d6(ctx.material)?;
    let mut out = Vec::new();
    for q in g.kind.rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = jacobian(ctx.coords, &sv.d)?;
        let inv = inverse2(j, det);
        let dndx = global_derivatives(&sv.d, inv);
        let mut r = 0.0;
        let mut z = 0.0;
        for (a, x) in ctx.coords.iter().enumerate() {
            r += sv.n[a] * x[0];
            z += sv.n[a] * x[1];
        }
        if !r.is_finite() || r < 0.0 {
            return Err(ElemError::NonPositiveIntegrationRadius { r });
        }
        let b = b_matrix(&dndx, &sv.n, r, g.nnode);
        let mut strain = [0.0; 6];
        for (row, e) in strain.iter_mut().enumerate() {
            let mut s = 0.0;
            for c in 0..ndof {
                s += b[row * ndof + c] * u[c];
            }
            *e = s;
        }
        let mut stress = ccx_fem::material::mul_d6(&d, &strain);
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(e, s)| e * s)
                .sum::<f64>();
        // CalculiX reports the expanded 3-D tensor in Cartesian axes.
        rotate_to_cartesian(&mut strain, FIRST_LAYER_ANGLE);
        rotate_to_cartesian(&mut stress, FIRST_LAYER_ANGLE);
        out.push(IntegrationPointResult {
            point: [r, z, 0.0],
            strain,
            stress,
            energy,
        });
    }
    Ok(out)
}

/// Consistent mass matrix (`2*nnode` square, row-major), full revolution.
///
/// Uses `Material::density`; a missing density gives the zero matrix and a
/// negative one is an error. Total mass is `rho * 2*pi * rbar * A` for a
/// straight-sided element.
pub fn axisym_mass(ctx: &AxisymContext<'_>) -> Result<Vec<f64>, ElemError> {
    let g = Geometry::new(ctx)?;
    let rho = density(ctx.material)?;
    let ndof = 2 * g.nnode;
    let mut m = vec![0.0; ndof * ndof];
    if rho == 0.0 {
        return Ok(m);
    }
    for q in g.kind.full_rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (_, det) = jacobian(ctx.coords, &sv.d)?;
        let r: f64 = sv.n.iter().zip(ctx.coords).map(|(n, x)| n * x[0]).sum();
        if !r.is_finite() || r < 0.0 {
            return Err(ElemError::NonPositiveIntegrationRadius { r });
        }
        let w = rho * TWO_PI * r * det * q.weight;
        for a in 0..g.nnode {
            for b in 0..g.nnode {
                let v = w * sv.n[a] * sv.n[b];
                if v == 0.0 {
                    continue;
                }
                for i in 0..2 {
                    m[(2 * a + i) * ndof + (2 * b + i)] += v;
                }
            }
        }
    }
    Ok(m)
}

/// Edge node children (0-based) in CalculiX `P1..P4` order.
///
/// The labels are the ones of `*DLOAD` on 2-D elements (`src/dloads.f`
/// shifts `P1..P4` to the 3-D side faces `P3..P6` of the expanded element,
/// which corresponds to the in-plane edges in this order).
pub(crate) fn edge_nodes(kind: AxisymKind, edge: u8) -> Option<Vec<usize>> {
    crate::edge_nodes(kind.shape(), edge)
}

/// Consistent nodal loads of a pressure `p` on an edge (full revolution).
///
/// `p > 0` pushes into the element (inward normal), as in
/// [`ccx_fem::pressure_vector`]. The resultant on the radial dofs of a
/// vertical edge at radius `r0` and length `L` is `p * 2*pi*r0*L`.
pub fn axisym_edge_load(ctx: &AxisymContext<'_>, edge: u8, p: f64) -> Result<Vec<f64>, ElemError> {
    let g = Geometry::new(ctx)?;
    let Some(enodes) = edge_nodes(g.kind, edge) else {
        return Err(ElemError::BadEdge {
            edge,
            etype: ctx.etype.name().to_string(),
        });
    };
    let ndof = 2 * g.nnode;
    let mut f = vec![0.0; ndof];

    // Element centroid in the (r, z) plane.
    let n = ctx.coords.len() as f64;
    let mut centroid = [0.0; 2];
    for x in ctx.coords {
        centroid[0] += x[0] / n;
        centroid[1] += x[1] / n;
    }

    // Edge centre, used to fix the inward normal once.
    let (nc, _) = shape::line_shape(enodes.len(), 0.0);
    let mut edge_center = [0.0; 2];
    for (a, &node) in enodes.iter().enumerate() {
        for i in 0..2 {
            edge_center[i] += nc[a] * ctx.coords[node][i];
        }
    }
    let outward = [edge_center[0] - centroid[0], edge_center[1] - centroid[1]];

    // 3-point Gauss is exact for straight quadratic edges (N*r is at most
    // cubic and r at most quadratic).
    for q in quadrature::line(3) {
        let u = q.point[0];
        let (nsh, dsh) = shape::line_shape(enodes.len(), u);
        let mut tangent = [0.0; 2];
        let mut r = 0.0;
        for (a, &node) in enodes.iter().enumerate() {
            let x = ctx.coords[node];
            tangent[0] += dsh[a] * x[0];
            tangent[1] += dsh[a] * x[1];
            r += nsh[a] * x[0];
        }
        let ds = (tangent[0] * tangent[0] + tangent[1] * tangent[1]).sqrt();
        if !ds.is_finite() || ds <= 0.0 {
            return Err(ElemError::Degenerate(format!(
                "zero-length edge {edge} (ds = {ds})"
            )));
        }
        if !r.is_finite() || r < 0.0 {
            return Err(ElemError::NonPositiveIntegrationRadius { r });
        }
        if r == 0.0 {
            // The edge lies on the axis: its revolved area is zero.
            continue;
        }
        // Unit normal in the plane, oriented towards the element interior.
        let mut normal = [-tangent[1] / ds, tangent[0] / ds];
        if normal[0] * outward[0] + normal[1] * outward[1] > 0.0 {
            normal = [-normal[0], -normal[1]];
        }
        let weight = TWO_PI * r * ds * q.weight;
        for (a, &node) in enodes.iter().enumerate() {
            for i in 0..2 {
                f[node * 2 + i] += p * nsh[a] * normal[i] * weight;
            }
        }
    }
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinds_and_node_counts() {
        let cases = [
            ("CAX3", AxisymKind::Cax3, 3),
            ("CAX4", AxisymKind::Cax4, 4),
            ("CAX4R", AxisymKind::Cax4R, 4),
            ("CAX6", AxisymKind::Cax6, 6),
            ("CAX8", AxisymKind::Cax8, 8),
            ("CAX8R", AxisymKind::Cax8R, 8),
        ];
        for (name, kind, nnode) in cases {
            let etype = ElementType::Unsupported(name.to_string());
            assert_eq!(AxisymKind::from_etype(&etype).unwrap(), kind);
            assert_eq!(kind.nnode(), nnode);
            assert_eq!(kind.shape().nnode(), nnode);
        }
        assert!(matches!(
            AxisymKind::from_etype(&ElementType::C3D8),
            Err(ElemError::Unsupported { .. })
        ));
    }

    #[test]
    fn dofs() {
        assert_eq!(axisym_dofs_per_node(), 2);
    }

    #[test]
    fn edge_tables() {
        for kind in [
            AxisymKind::Cax4,
            AxisymKind::Cax4R,
            AxisymKind::Cax8,
            AxisymKind::Cax8R,
            AxisymKind::Cax3,
            AxisymKind::Cax6,
        ] {
            let n = kind.nnode();
            let expected = if matches!(kind, AxisymKind::Cax3 | AxisymKind::Cax6) {
                3
            } else {
                4
            };
            for e in 1..=expected {
                let nodes = edge_nodes(kind, e).unwrap();
                assert!(nodes.iter().all(|&x| x < n));
            }
            assert!(edge_nodes(kind, expected + 1).is_none());
        }
    }

    #[test]
    fn p1_to_p4_edge_mapping() {
        // `src/dloads.f` shifts the 2-D labels P1..P4 to the 3-D faces
        // P3..P6, whose connectivity is the in-plane edge order below.
        let cases: [(AxisymKind, [&[usize]; 4]); 6] = [
            (AxisymKind::Cax3, [&[0, 1], &[1, 2], &[2, 0], &[]]),
            (AxisymKind::Cax4, [&[0, 1], &[1, 2], &[2, 3], &[3, 0]]),
            (AxisymKind::Cax4R, [&[0, 1], &[1, 2], &[2, 3], &[3, 0]]),
            (AxisymKind::Cax6, [&[0, 1, 3], &[1, 2, 4], &[2, 0, 5], &[]]),
            (
                AxisymKind::Cax8,
                [&[0, 1, 4], &[1, 2, 5], &[2, 3, 6], &[3, 0, 7]],
            ),
            (
                AxisymKind::Cax8R,
                [&[0, 1, 4], &[1, 2, 5], &[2, 3, 6], &[3, 0, 7]],
            ),
        ];
        for (kind, edges) in cases {
            for (i, expected) in edges.iter().enumerate() {
                let got = edge_nodes(kind, (i + 1) as u8);
                if expected.is_empty() {
                    assert!(got.is_none(), "{kind:?} P{} must not exist", i + 1);
                } else {
                    assert_eq!(got.as_deref(), Some(*expected), "{kind:?} P{}", i + 1);
                }
            }
        }
    }

    #[test]
    fn hoop_row_uses_axis_limit() {
        // dN/dr = [1, 2], N = [0.25, 0.75].
        let dndx = [[1.0, 0.0], [2.0, 0.0]];
        let n = [0.25, 0.75];
        let b = b_matrix(&dndx, &n, 0.0, 2);
        assert_eq!(b[8], 1.0); // row 2, u_r of node 0
        assert_eq!(b[10], 2.0); // row 2, u_r of node 1
        let b = b_matrix(&dndx, &n, 2.0, 2);
        assert!((b[8] - 0.125).abs() < 1e-15);
        assert!((b[10] - 0.375).abs() < 1e-15);
    }

    #[test]
    fn axis_node_is_accepted() {
        let material = ccx_model::Material::default();
        let coords = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let ctx = AxisymContext {
            etype: ElementType::Unsupported("CAX4".into()),
            coords: &coords,
            material: &material,
        };
        let g = Geometry::new(&ctx).unwrap();
        assert_eq!(g.nnode, 4);
    }

    #[test]
    fn tensor_rotation_is_invariant() {
        let mut t = [1.0, 2.0, 3.0, 4.0, 0.0, 0.0];
        rotate_to_cartesian(&mut t, FIRST_LAYER_ANGLE);
        // The trace is preserved.
        assert!((t[0] + t[1] + t[2] - 6.0).abs() < 1e-12);
        // Out-of-plane shear is non-zero and follows the expansion sign.
        assert!(t[4] > 0.0);
        assert!(t[5] < 0.0);
    }
}
