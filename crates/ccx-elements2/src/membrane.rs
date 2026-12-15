//! Flat membrane elements (`M3D3`, `M3D4`, `M3D4R`, `M3D6`, `M3D8`,
//! `M3D8R`).
//!
//! # Formulation
//!
//! CalculiX models a membrane as a thin solid with hinges at the nodes
//! (`src/gen3dfrom2d.f`, `src/gen3dmembrane.f`), which is equivalent to a
//! plane-stress element with thickness `t` and **no bending stiffness**
//! (`doc/CalculiX.tex`, sections M3D3/M3D4/M3D6/M3D8).
//!
//! The element therefore has 3 translational degrees of freedom per node
//! and a plane-stress material:
//!
//! ```text
//! K = t * integral B^T D_plane-stress B dA
//! M = rho * t * integral N_a N_b dA        (all three directions)
//! ```
//!
//! The element must be flat. A local orthonormal frame `(e1, e2, n)` is
//! built from the element geometry; `e1`/`e2` span the mid-surface. The
//! `3 x 3*nnode` strain-displacement matrix in global dofs is
//!
//! ```text
//! eps_11 = sum_a (dN_a/dx1) (u_a . e1)
//! eps_22 = sum_a (dN_a/dx2) (u_a . e2)
//! gamma_12 = sum_a [(dN_a/dx2)(u_a . e1) + (dN_a/dx1)(u_a . e2)]
//! ```
//!
//! Results are rotated back to the global `[xx, yy, zz, xy, xz, yz]`
//! ordering of [`ccx_fem`]. The stiffness matrix has the six rigid-body
//! modes of a rigid body (three translations and three rotations) with zero
//! energy. In addition, every out-of-plane displacement field of a flat
//! membrane is zero-energy (there is no bending stiffness), so a finite
//! element model made only of flat membranes needs the transverse dofs
//! stabilised by the surrounding structure. The out-of-plane strain and
//! stress components are reported as zero, following the plane-stress
//! convention of [`ccx_fem`] for `CPS*` elements.
//!
//! # Integration rules
//!
//! | element | stiffness rule | mass rule |
//! |---------|----------------|-----------|
//! | M3D3    | 1-point triangle (`CPS3`/`gauss3d7`) | 3-point triangle |
//! | M3D4    | 2x2 Gauss (`CPS4`)                    | 2x2 Gauss |
//! | M3D4R   | 1-point (`CPS4R`/`C3D8R`)             | 2x2 Gauss |
//! | M3D6    | 3-point triangle (`CPS6`/`gauss3d8`)  | 7-point triangle |
//! | M3D8    | 3x3 Gauss (`CPS8`)                    | 3x3 Gauss |
//! | M3D8R   | 2x2 Gauss (`CPS8R`/`C3D20R`)          | 3x3 Gauss |
//!
//! CalculiX expands `M3D4`/`M3D4R` into `C3D8`/`C3D8R`, `M3D8`/`M3D8R`
//! into `C3D20`/`C3D20R` and `M3D3`/`M3D6` into `C3D6`/`C3D15`
//! (`src/elements.f`, `src/gen3delem.f`), so the in-plane rules are the
//! ones of the corresponding plane elements. Masses use the full rule, as
//! in [`ccx_fem::element_mass`].
//!
//! The reduced variants `M3D4R` and `M3D8R` receive Flanagan-Belytschko
//! stabilisation through [`ccx_fem::hourglass::stabilize_reduced`]: two
//! in-plane hourglass modes for the former, one for the latter. The
//! transverse (`z`) subspace is deliberately excluded from the control
//! because it is a physical zero-energy direction of the flat-membrane
//! idealisation (no bending stiffness).

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::{self, ShapeKind};
use ccx_model::{ElementType, IntegrationPointResult, Material};

use crate::{ElemError, add_bt_db3, check_finite3, density, inverse2};

/// Membrane element families.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MembraneKind {
    /// 3-node triangle `M3D3`.
    M3d3,
    /// 4-node quadrilateral `M3D4`.
    M3d4,
    /// 4-node quadrilateral `M3D4R` (reduced integration).
    M3d4R,
    /// 6-node triangle `M3D6`.
    M3d6,
    /// 8-node quadrilateral `M3D8`.
    M3d8,
    /// 8-node quadrilateral `M3D8R` (reduced integration).
    M3d8R,
}

impl MembraneKind {
    /// Recognise a membrane element from its CalculiX name.
    ///
    /// [`ccx_model::ElementType`] has no dedicated `M3D*` variants, so a
    /// parser stores them as `ElementType::Unsupported("M3D4")`.
    pub fn from_etype(etype: &ElementType) -> Result<MembraneKind, ElemError> {
        let name = etype.name().trim().to_ascii_uppercase();
        match name.as_str() {
            "M3D3" => Ok(MembraneKind::M3d3),
            "M3D4" => Ok(MembraneKind::M3d4),
            "M3D4R" => Ok(MembraneKind::M3d4R),
            "M3D6" => Ok(MembraneKind::M3d6),
            "M3D8" => Ok(MembraneKind::M3d8),
            "M3D8R" => Ok(MembraneKind::M3d8R),
            _ => Err(ElemError::unsupported(etype)),
        }
    }

    /// Shape-function family (2-D).
    pub fn shape(self) -> ShapeKind {
        match self {
            MembraneKind::M3d3 => ShapeKind::Tri3,
            MembraneKind::M3d4 | MembraneKind::M3d4R => ShapeKind::Quad4,
            MembraneKind::M3d6 => ShapeKind::Tri6,
            MembraneKind::M3d8 | MembraneKind::M3d8R => ShapeKind::Quad8,
        }
    }

    /// Number of nodes.
    pub fn nnode(self) -> usize {
        self.shape().nnode()
    }

    /// Quadrature rule used for stiffness and stresses.
    pub fn rule(self) -> Vec<QuadPoint> {
        match self {
            MembraneKind::M3d3 => quadrature::tri(1),
            MembraneKind::M3d4 => quadrature::quad(2),
            MembraneKind::M3d4R => quadrature::quad(1),
            MembraneKind::M3d6 => quadrature::tri(3),
            MembraneKind::M3d8 => quadrature::quad(3),
            MembraneKind::M3d8R => quadrature::quad(2),
        }
    }

    /// Full quadrature rule used for masses.
    pub fn full_rule(self) -> Vec<QuadPoint> {
        match self {
            MembraneKind::M3d3 => quadrature::tri(3),
            MembraneKind::M3d4 | MembraneKind::M3d4R => quadrature::quad(2),
            MembraneKind::M3d6 => quadrature::tri(7),
            MembraneKind::M3d8 | MembraneKind::M3d8R => quadrature::quad(3),
        }
    }
}

/// Context for one membrane element.
pub struct MembraneContext<'a> {
    /// Element type (`M3D3/M3D4/M3D4R/M3D6/M3D8/M3D8R`).
    pub etype: ElementType,
    /// Node coordinates in CalculiX node order.
    pub coords: &'a [[f64; 3]],
    /// Material assigned to the element (isotropic elasticity).
    pub material: &'a Material,
    /// Membrane thickness.
    pub thickness: f64,
}

/// Number of degrees of freedom per node of a membrane element.
pub fn membrane_dofs_per_node() -> usize {
    3
}

/// Local frame and 2-D coordinates of a flat membrane.
struct Flat {
    kind: MembraneKind,
    nnode: usize,
    /// First in-plane unit vector.
    e1: [f64; 3],
    /// Second in-plane unit vector (`n x e1`).
    e2: [f64; 3],
    /// In-plane coordinates of the nodes.
    local: Vec<[f64; 2]>,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(v, v).sqrt();
    if !n.is_finite() || n <= 0.0 {
        return None;
    }
    Some([v[0] / n, v[1] / n, v[2] / n])
}

impl Flat {
    fn new(ctx: &MembraneContext<'_>) -> Result<Flat, ElemError> {
        let kind = MembraneKind::from_etype(&ctx.etype)?;
        let nnode = kind.nnode();
        if ctx.coords.len() != nnode {
            return Err(ElemError::NodeCount {
                etype: ctx.etype.name().to_string(),
                expected: nnode,
                got: ctx.coords.len(),
            });
        }
        if !ctx.thickness.is_finite() || ctx.thickness <= 0.0 {
            return Err(ElemError::InvalidThickness {
                thickness: ctx.thickness,
            });
        }
        check_finite3(ctx.coords)?;

        let n = nnode as f64;
        let mut centroid = [0.0; 3];
        for x in ctx.coords {
            for i in 0..3 {
                centroid[i] += x[i] / n;
            }
        }

        // Newell normal: follows the right-hand rule of the connectivity,
        // so the resulting local coordinates are always counter-clockwise.
        let mut normal = [0.0; 3];
        for a in 0..nnode {
            let b = (a + 1) % nnode;
            let pa = [
                ctx.coords[a][0] - centroid[0],
                ctx.coords[a][1] - centroid[1],
                ctx.coords[a][2] - centroid[2],
            ];
            let pb = [
                ctx.coords[b][0] - centroid[0],
                ctx.coords[b][1] - centroid[1],
                ctx.coords[b][2] - centroid[2],
            ];
            let c = cross(pa, pb);
            for i in 0..3 {
                normal[i] += c[i];
            }
        }
        let Some(normal) = normalize(normal) else {
            return Err(ElemError::Degenerate(
                "membrane element has zero area".to_string(),
            ));
        };

        // e1: first edge (node 0 -> node 1, both corners for all families)
        // projected on the mid-surface.
        let edge = [
            ctx.coords[1][0] - ctx.coords[0][0],
            ctx.coords[1][1] - ctx.coords[0][1],
            ctx.coords[1][2] - ctx.coords[0][2],
        ];
        let proj = [
            edge[0] - dot(edge, normal) * normal[0],
            edge[1] - dot(edge, normal) * normal[1],
            edge[2] - dot(edge, normal) * normal[2],
        ];
        let Some(e1) = normalize(proj) else {
            return Err(ElemError::Degenerate(
                "membrane element has a zero-length first edge".to_string(),
            ));
        };
        let e2 = normalize(cross(normal, e1)).ok_or_else(|| {
            ElemError::Degenerate("membrane element frame is degenerate".to_string())
        })?;

        let mut local = Vec::with_capacity(nnode);
        let mut deviation: f64 = 0.0;
        for x in ctx.coords {
            let d = [x[0] - centroid[0], x[1] - centroid[1], x[2] - centroid[2]];
            local.push([dot(d, e1), dot(d, e2)]);
            deviation = deviation.max(dot(d, normal).abs());
        }
        // Characteristic size: largest corner-to-corner distance.
        let mut diameter: f64 = 0.0;
        for i in 0..nnode {
            for j in (i + 1)..nnode {
                let d = [
                    ctx.coords[i][0] - ctx.coords[j][0],
                    ctx.coords[i][1] - ctx.coords[j][1],
                    ctx.coords[i][2] - ctx.coords[j][2],
                ];
                diameter = diameter.max(dot(d, d).sqrt());
            }
        }
        let limit = 1e-6 * diameter + 1e-12;
        if deviation > limit {
            return Err(ElemError::NonPlanarMembrane { deviation, limit });
        }

        Ok(Flat {
            kind,
            nnode,
            e1,
            e2,
            local,
        })
    }

    fn jacobian(&self, dlocal: &[[f64; 3]]) -> Result<([[f64; 2]; 2], f64), ElemError> {
        let mut j = [[0.0; 2]; 2];
        for (a, x) in self.local.iter().enumerate() {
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

    /// Global derivatives in the local in-plane frame.
    fn global_derivatives(&self, dlocal: &[[f64; 3]], inv: [[f64; 2]; 2]) -> Vec<[f64; 2]> {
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

    /// `3 x 3*nnode` membrane strain-displacement matrix in global dofs.
    fn b_matrix(&self, dndx: &[[f64; 2]]) -> Vec<f64> {
        let ndof = 3 * self.nnode;
        let mut b = vec![0.0; 3 * ndof];
        for (a, d) in dndx.iter().enumerate() {
            let (dx, dy) = (d[0], d[1]);
            for i in 0..3 {
                let c = 3 * a + i;
                b[c] = dx * self.e1[i];
                b[ndof + c] = dy * self.e2[i];
                b[2 * ndof + c] = dy * self.e1[i] + dx * self.e2[i];
            }
        }
        b
    }
}

/// Young's modulus after the material has been validated by
/// [`ccx_fem::material::plane_stress_d3`].
fn young_modulus(material: &Material) -> Result<f64, ElemError> {
    match material.elastic.as_ref() {
        Some(e) if e.young.is_finite() && e.young > 0.0 => Ok(e.young),
        _ => Err(ElemError::InvalidYoung {
            young: material.elastic.as_ref().map_or(f64::NAN, |e| e.young),
        }),
    }
}

/// Mean membrane strain operator and volume, used by hourglass control.
fn mean_strain_operator(ctx: &MembraneContext<'_>, g: &Flat) -> Result<(Vec<f64>, f64), ElemError> {
    let ndof = 3 * g.nnode;
    let mut b_avg = vec![0.0; 3 * ndof];
    let mut volume = 0.0;
    for q in g.kind.full_rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = g.jacobian(&sv.d)?;
        let inv = inverse2(j, det);
        let dndx = g.global_derivatives(&sv.d, inv);
        let b = g.b_matrix(&dndx);
        let w = ctx.thickness * det * q.weight;
        volume += w;
        for (dst, src) in b_avg.iter_mut().zip(&b) {
            *dst += w * src;
        }
    }
    if !volume.is_finite() || volume <= 0.0 {
        return Err(ElemError::Degenerate(format!(
            "membrane element has zero area ({volume})"
        )));
    }
    for v in &mut b_avg {
        *v /= volume;
    }
    Ok((b_avg, volume))
}

/// Flanagan-Belytschko stabilisation of a reduced membrane.
///
/// `M3D4R`/`M3D8R` are the reductions of the bilinear/quadratic plane-stress
/// families.  In the plane their reduced `B` leaves, respectively, two and
/// one spurious in-plane hourglass modes.  CalculiX expands the membranes to
/// `C3D8R`/`C3D20R` (`src/gen3delem.f`) and stabilises the brick with
/// `shape8hr.f`/`hgstiffness.f`; the same orthogonal control is built here
/// with [`ccx_fem::hourglass::stabilize_reduced`].
///
/// The flat membrane has no bending stiffness, hence **every** transverse
/// (`z`) displacement is a physical zero-energy mode of this formulation.
/// The transverse unit vectors are therefore passed as additional
/// "rigid" directions so that only the in-plane hourglass modes are
/// penalised.
fn add_membrane_hourglass(
    ctx: &MembraneContext<'_>,
    g: &Flat,
    coords: &[[f64; 3]],
    k: &mut [f64],
) -> Result<(), ElemError> {
    let nnode = g.nnode;
    let ndof = 3 * nnode;
    // Reduced B, one row block per reduced Gauss point.
    let mut reduced_b = Vec::new();
    for q in g.kind.rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = g.jacobian(&sv.d)?;
        let inv = inverse2(j, det);
        let dndx = g.global_derivatives(&sv.d, inv);
        reduced_b.extend_from_slice(&g.b_matrix(&dndx));
    }
    let nrows = 3 * g.kind.rule().len();
    let (b_avg, volume) = mean_strain_operator(ctx, g)?;

    // Six rigid-body modes.
    let mut centroid = [0.0; 3];
    for x in coords {
        for i in 0..3 {
            centroid[i] += x[i] / nnode as f64;
        }
    }
    let mut modes: Vec<Vec<f64>> = Vec::with_capacity(6 + nnode);
    for comp in 0..3 {
        let mut u = vec![0.0; ndof];
        for a in 0..nnode {
            u[3 * a + comp] = 1.0;
        }
        modes.push(u);
    }
    for axis in 0..3 {
        let omega = match axis {
            0 => [1.0, 0.0, 0.0],
            1 => [0.0, 1.0, 0.0],
            _ => [0.0, 0.0, 1.0],
        };
        let mut u = vec![0.0; ndof];
        for a in 0..nnode {
            let d = [
                coords[a][0] - centroid[0],
                coords[a][1] - centroid[1],
                coords[a][2] - centroid[2],
            ];
            let rot = [
                omega[1] * d[2] - omega[2] * d[1],
                omega[2] * d[0] - omega[0] * d[2],
                omega[0] * d[1] - omega[1] * d[0],
            ];
            for i in 0..3 {
                u[3 * a + i] = rot[i];
            }
        }
        modes.push(u);
    }
    // Exclude the whole transverse subspace (no bending stiffness).
    for a in 0..nnode {
        let mut u = vec![0.0; ndof];
        u[3 * a + 2] = 1.0;
        modes.push(u);
    }
    let refs: Vec<&[f64]> = modes.iter().map(Vec::as_slice).collect();

    ccx_fem::hourglass::stabilize_reduced(
        k,
        ndof,
        &reduced_b,
        nrows,
        &b_avg,
        volume,
        &refs,
        (nnode as f64).sqrt(),
        young_modulus(ctx.material)?,
    )?;
    Ok(())
}

/// Element stiffness matrix (`3*nnode` square, row-major).
pub fn membrane_stiffness(ctx: &MembraneContext<'_>) -> Result<Vec<f64>, ElemError> {
    let g = Flat::new(ctx)?;
    let d3 = ccx_fem::material::plane_stress_d3(ctx.material)?;
    let ndof = 3 * g.nnode;
    let mut k = vec![0.0; ndof * ndof];
    for q in g.kind.rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = g.jacobian(&sv.d)?;
        let inv = inverse2(j, det);
        let dndx = g.global_derivatives(&sv.d, inv);
        let b = g.b_matrix(&dndx);
        add_bt_db3(&mut k, ndof, &b, &d3, ctx.thickness * det * q.weight);
    }
    if matches!(g.kind, MembraneKind::M3d4R | MembraneKind::M3d8R) {
        add_membrane_hourglass(ctx, &g, ctx.coords, &mut k)?;
    }
    Ok(k)
}

/// Strain, stress and energy density at every integration point.
///
/// `u` is the local displacement vector in node-major / dof-minor order
/// (`u1x, u1y, u1z, u2x, ...`) of the global 3-D frame.
pub fn membrane_results(
    ctx: &MembraneContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, ElemError> {
    let g = Flat::new(ctx)?;
    let ndof = 3 * g.nnode;
    if u.len() != ndof {
        return Err(ElemError::DisplacementLength {
            expected: ndof,
            got: u.len(),
        });
    }
    let d3 = ccx_fem::material::plane_stress_d3(ctx.material)?;
    let mut out = Vec::new();
    for q in g.kind.rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (j, det) = g.jacobian(&sv.d)?;
        let inv = inverse2(j, det);
        let dndx = g.global_derivatives(&sv.d, inv);
        let b = g.b_matrix(&dndx);
        let mut e3 = [0.0; 3];
        for (row, e) in e3.iter_mut().enumerate() {
            let mut s = 0.0;
            for c in 0..ndof {
                s += b[row * ndof + c] * u[c];
            }
            *e = s;
        }
        let s3 = ccx_fem::material::mul_d3(&d3, &e3);

        // Local tensor components (engineering shear for the strain).
        let (e11, e22, g12) = (e3[0], e3[1], e3[2]);
        let t12 = 0.5 * g12;
        let (s11, s22, s12) = (s3[0], s3[1], s3[2]);
        let (a, b) = (g.e1, g.e2);
        let strain_tensor = |i: usize, j: usize| {
            e11 * a[i] * a[j] + e22 * b[i] * b[j] + t12 * (a[i] * b[j] + b[i] * a[j])
        };
        let stress_tensor = |i: usize, j: usize| {
            s11 * a[i] * a[j] + s22 * b[i] * b[j] + s12 * (a[i] * b[j] + b[i] * a[j])
        };
        let mut strain = [0.0; 6];
        let mut stress = [0.0; 6];
        strain[0] = strain_tensor(0, 0);
        strain[1] = strain_tensor(1, 1);
        strain[2] = strain_tensor(2, 2);
        strain[3] = 2.0 * strain_tensor(0, 1);
        strain[4] = 2.0 * strain_tensor(0, 2);
        strain[5] = 2.0 * strain_tensor(1, 2);
        stress[0] = stress_tensor(0, 0);
        stress[1] = stress_tensor(1, 1);
        stress[2] = stress_tensor(2, 2);
        stress[3] = stress_tensor(0, 1);
        stress[4] = stress_tensor(0, 2);
        stress[5] = stress_tensor(1, 2);
        let energy = 0.5 * (s11 * e11 + s22 * e22 + s12 * g12);

        let mut point = [0.0; 3];
        for (an, x) in ctx.coords.iter().enumerate() {
            for i in 0..3 {
                point[i] += sv.n[an] * x[i];
            }
        }
        out.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(out)
}

/// Consistent mass matrix (`3*nnode` square, row-major).
///
/// Uses `Material::density` and the full quadrature rule. The total mass is
/// `rho * t * A`.
pub fn membrane_mass(ctx: &MembraneContext<'_>) -> Result<Vec<f64>, ElemError> {
    let g = Flat::new(ctx)?;
    let rho = density(ctx.material)?;
    let ndof = 3 * g.nnode;
    let mut m = vec![0.0; ndof * ndof];
    if rho == 0.0 {
        return Ok(m);
    }
    for q in g.kind.full_rule() {
        let sv = shape::evaluate(g.kind.shape(), q.point[0], q.point[1], 0.0);
        let (_, det) = g.jacobian(&sv.d)?;
        let w = rho * ctx.thickness * det * q.weight;
        for a in 0..g.nnode {
            for b in 0..g.nnode {
                let v = w * sv.n[a] * sv.n[b];
                if v == 0.0 {
                    continue;
                }
                for i in 0..3 {
                    m[(3 * a + i) * ndof + (3 * b + i)] += v;
                }
            }
        }
    }
    Ok(m)
}

/// Consistent nodal loads of a pressure `p` on an edge.
///
/// `p > 0` pushes into the element (inward in-plane normal), as in
/// [`ccx_fem::pressure_vector`]. The load is `p * t` per unit edge length.
pub fn membrane_edge_load(
    ctx: &MembraneContext<'_>,
    edge: u8,
    p: f64,
) -> Result<Vec<f64>, ElemError> {
    let g = Flat::new(ctx)?;
    let Some(enodes) = crate::edge_nodes(g.kind.shape(), edge) else {
        return Err(ElemError::BadEdge {
            edge,
            etype: ctx.etype.name().to_string(),
        });
    };
    let ndof = 3 * g.nnode;
    let mut f = vec![0.0; ndof];

    // Local 2-D centroid and edge centre for the inward normal.
    let mut centroid = [0.0; 2];
    for x in &g.local {
        centroid[0] += x[0] / g.nnode as f64;
        centroid[1] += x[1] / g.nnode as f64;
    }
    let (nc, _) = shape::line_shape(enodes.len(), 0.0);
    let mut edge_center = [0.0; 2];
    for (a, &node) in enodes.iter().enumerate() {
        for i in 0..2 {
            edge_center[i] += nc[a] * g.local[node][i];
        }
    }
    let outward = [edge_center[0] - centroid[0], edge_center[1] - centroid[1]];

    for q in quadrature::line(3) {
        let (nsh, dsh) = shape::line_shape(enodes.len(), q.point[0]);
        let mut tangent = [0.0; 2];
        for (a, &node) in enodes.iter().enumerate() {
            for i in 0..2 {
                tangent[i] += dsh[a] * g.local[node][i];
            }
        }
        let ds = (tangent[0] * tangent[0] + tangent[1] * tangent[1]).sqrt();
        if !ds.is_finite() || ds <= 0.0 {
            return Err(ElemError::Degenerate(format!(
                "zero-length membrane edge {edge} (ds = {ds})"
            )));
        }
        let mut normal = [-tangent[1] / ds, tangent[0] / ds];
        if normal[0] * outward[0] + normal[1] * outward[1] > 0.0 {
            normal = [-normal[0], -normal[1]];
        }
        let weight = p * ctx.thickness * ds * q.weight;
        for (a, &node) in enodes.iter().enumerate() {
            let force = [
                weight * nsh[a] * (normal[0] * g.e1[0] + normal[1] * g.e2[0]),
                weight * nsh[a] * (normal[0] * g.e1[1] + normal[1] * g.e2[1]),
                weight * nsh[a] * (normal[0] * g.e1[2] + normal[1] * g.e2[2]),
            ];
            for i in 0..3 {
                f[node * 3 + i] += force[i];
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
            ("M3D3", MembraneKind::M3d3, 3),
            ("M3D4", MembraneKind::M3d4, 4),
            ("M3D4R", MembraneKind::M3d4R, 4),
            ("M3D6", MembraneKind::M3d6, 6),
            ("M3D8", MembraneKind::M3d8, 8),
            ("M3D8R", MembraneKind::M3d8R, 8),
        ];
        for (name, kind, nnode) in cases {
            let etype = ElementType::Unsupported(name.to_string());
            assert_eq!(MembraneKind::from_etype(&etype).unwrap(), kind);
            assert_eq!(kind.nnode(), nnode);
        }
        assert!(matches!(
            MembraneKind::from_etype(&ElementType::CPS4),
            Err(ElemError::Unsupported { .. })
        ));
    }

    #[test]
    fn dofs() {
        assert_eq!(membrane_dofs_per_node(), 3);
    }
}
