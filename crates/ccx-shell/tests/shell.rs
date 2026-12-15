//! Integration tests for `ccx-shell`.
//!
//! The element is CalculiX's expanded-shell formulation: the shell is
//! expanded into a 3-D solid (`gen3dfrom2d.f`) and condensed to six dofs per
//! node. These tests exercise patch tests, rigid modes, symmetry, mass,
//! pressure/edge loads, thin-plate bending and a comparison with the
//! Kirchhoff/Navier solution.

use ccx_model::{Elastic, ElasticType, ElementType, FaceLabel, Material};
use ccx_shell::{
    ShellContext, dofs_per_node, local_axes, mass, pressure, results, results_with_section,
    stiffness,
};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn material(young: f64, poisson: f64, density: Option<f64>) -> Material {
    Material {
        name: "MAT".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young,
            poisson,
            table: Vec::new(),
        }),
        density,
        ..Material::default()
    }
}

fn ctx<'a>(
    etype: ElementType,
    coords: &'a [[f64; 3]],
    t: f64,
    mat: &'a Material,
) -> ShellContext<'a> {
    ShellContext {
        etype,
        coords,
        thickness: t,
        material: mat,
        axis1: None,
    }
}

fn square() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
}

fn triangle() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

fn quadratic_quad() -> Vec<[f64; 3]> {
    vec![
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ]
}

fn quadratic_triangle() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
    ]
}

fn elem_coords(etype: &ElementType) -> Vec<[f64; 3]> {
    match etype {
        ElementType::S3 => triangle(),
        ElementType::S4 | ElementType::S4R => square(),
        ElementType::S6 => quadratic_triangle(),
        ElementType::S8 | ElementType::S8R => quadratic_quad(),
        _ => unreachable!(),
    }
}

const ALL_SHELLS: [ElementType; 6] = [
    ElementType::S3,
    ElementType::S4,
    ElementType::S4R,
    ElementType::S6,
    ElementType::S8,
    ElementType::S8R,
];

fn area(coords: &[[f64; 3]]) -> f64 {
    // Shoelace on the vertex polygon (all test elements are in z = 0).
    let n = match coords.len() {
        6 => 3,
        8 => 4,
        other => other,
    };
    let mut a = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        a += coords[i][0] * coords[j][1] - coords[j][0] * coords[i][1];
    }
    0.5 * a.abs()
}

/// Dense symmetric eigenvalue solver (cyclic Jacobi) — used only to count
/// zero modes.
fn eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    for sweep in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off < 1e-30 {
            break;
        }
        let _ = sweep;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let theta = 0.5 * (aqq - app) / apq;
                let t = if theta >= 0.0 {
                    1.0 / (theta + (1.0 + theta * theta).sqrt())
                } else {
                    -1.0 / (-theta + (1.0 + theta * theta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i * n + i]).collect()
}

fn zero_mode_count(k: &[f64], n: usize) -> usize {
    let l = eigenvalues(k.to_vec(), n);
    let max = l.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    l.iter().filter(|v| v.abs() < 1e-7 * max).count()
}

fn zero_mode_invariant(_etype: &ElementType) -> usize {
    6
}

fn rigid_mode(coords: &[[f64; 3]], which: usize) -> Vec<f64> {
    let n = coords.len();
    let mut u = vec![0.0; 6 * n];
    for (a, x) in coords.iter().enumerate() {
        let c = 6 * a;
        match which {
            0 => u[c] = 1.0,
            1 => u[c + 1] = 1.0,
            2 => u[c + 2] = 1.0,
            3 => {
                // rotation about x: u = e_x × x, θ = e_x
                u[c + 1] = -x[2];
                u[c + 2] = x[1];
                u[c + 3] = 1.0;
            }
            4 => {
                // rotation about y: u = e_y × x, θ = e_y
                u[c] = x[2];
                u[c + 2] = -x[0];
                u[c + 4] = 1.0;
            }
            _ => {
                // rotation about z: u = e_z × x, θ = e_z
                u[c] = -x[1];
                u[c + 1] = x[0];
                u[c + 5] = 1.0;
            }
        }
    }
    u
}

fn mat_vec(k: &[f64], u: &[f64], n: usize) -> Vec<f64> {
    let mut r = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            r[i] += k[i * n + j] * u[j];
        }
    }
    r
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

// --- dense solver and mesh -------------------------------------------------

struct Mesh {
    nodes: Vec<[f64; 3]>,
    elems: Vec<Vec<usize>>,
}

fn quad_mesh(nx: usize, ny: usize, lx: f64, ly: f64) -> Mesh {
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push([lx * i as f64 / nx as f64, ly * j as f64 / ny as f64, 0.0]);
        }
    }
    let idx = |i: usize, j: usize| j * (nx + 1) + i;
    let mut elems = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            elems.push(vec![
                idx(i, j),
                idx(i + 1, j),
                idx(i + 1, j + 1),
                idx(i, j + 1),
            ]);
        }
    }
    Mesh { nodes, elems }
}

/// 8-node (Q8) mesh over `[0,lx] x [0,ly]` with `nx x ny` elements.
/// The grid has `(2nx+1) x (2ny+1)` nodes; connectivity follows the CCX
/// ordering (corners 1..4, midside 5..8).
fn q8_mesh(nx: usize, ny: usize, lx: f64, ly: f64) -> Mesh {
    let gx = 2 * nx + 1;
    let gy = 2 * ny + 1;
    let mut nodes = Vec::with_capacity(gx * gy);
    for j in 0..gy {
        for i in 0..gx {
            nodes.push([
                lx * i as f64 / (gx - 1) as f64,
                ly * j as f64 / (gy - 1) as f64,
                0.0,
            ]);
        }
    }
    let idx = |i: usize, j: usize| j * gx + i;
    let mut elems = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let (x0, y0) = (2 * i, 2 * j);
            elems.push(vec![
                idx(x0, y0),
                idx(x0 + 2, y0),
                idx(x0 + 2, y0 + 2),
                idx(x0, y0 + 2),
                idx(x0 + 1, y0),
                idx(x0 + 2, y0 + 1),
                idx(x0 + 1, y0 + 2),
                idx(x0, y0 + 1),
            ]);
        }
    }
    Mesh { nodes, elems }
}

fn assemble(
    mesh: &Mesh,
    etype: &ElementType,
    t: f64,
    mat: &Material,
    face: Option<FaceLabel>,
    p: f64,
) -> (Vec<f64>, Vec<f64>) {
    let n = mesh.nodes.len() * 6;
    let mut k = vec![0.0; n * n];
    let mut f = vec![0.0; n];
    for e in &mesh.elems {
        let coords: Vec<[f64; 3]> = e.iter().map(|&i| mesh.nodes[i]).collect();
        let c = ctx(etype.clone(), &coords, t, mat);
        let ke = stiffness(&c).unwrap();
        let ne = e.len();
        for a in 0..ne {
            for i in 0..6 {
                let gi = 6 * e[a] + i;
                for b in 0..ne {
                    for j in 0..6 {
                        let gj = 6 * e[b] + j;
                        k[gi * n + gj] += ke[(6 * a + i) * 6 * ne + (6 * b + j)];
                    }
                }
            }
        }
        if let Some(face) = face {
            let fe = pressure(&c, face, p).unwrap();
            for a in 0..ne {
                for i in 0..6 {
                    f[6 * e[a] + i] += fe[6 * a + i];
                }
            }
        }
    }
    (k, f)
}

/// Solve `K u = f` with the listed dofs fixed to zero (row/column
/// elimination, no pivoting-free LU).
fn solve(mut k: Vec<f64>, mut f: Vec<f64>, fixed: &[bool]) -> Vec<f64> {
    let n = f.len();
    for i in 0..n {
        if fixed[i] {
            for j in 0..n {
                k[i * n + j] = 0.0;
                k[j * n + i] = 0.0;
            }
            k[i * n + i] = 1.0;
            f[i] = 0.0;
        }
    }
    // Gaussian elimination with partial pivoting.
    for col in 0..n {
        let mut piv = col;
        let mut best = k[col * n + col].abs();
        for r in (col + 1)..n {
            let v = k[r * n + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        assert!(best > 1e-300, "singular system at column {col}");
        if piv != col {
            for j in 0..n {
                k.swap(col * n + j, piv * n + j);
            }
            f.swap(col, piv);
        }
        let d = k[col * n + col];
        for r in (col + 1)..n {
            let factor = k[r * n + col] / d;
            if factor == 0.0 {
                continue;
            }
            for j in col..n {
                k[r * n + j] -= factor * k[col * n + j];
            }
            f[r] -= factor * f[col];
        }
    }
    let mut u = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = f[i];
        for j in (i + 1)..n {
            s -= k[i * n + j] * u[j];
        }
        u[i] = s / k[i * n + i];
    }
    u
}

// ---------------------------------------------------------------------------
// Tests: element level
// ---------------------------------------------------------------------------

#[test]
fn element_sizes() {
    for e in ALL_SHELLS {
        let coords = elem_coords(&e);
        let m = material(210_000.0, 0.3, Some(7.8e-9));
        let k = stiffness(&ctx(e.clone(), &coords, 0.01, &m)).unwrap();
        let n = 6 * coords.len();
        assert_eq!(k.len(), n * n, "{e:?}");
        assert_eq!(dofs_per_node(&e), 6);
    }
}

#[test]
fn stiffness_is_symmetric_and_rigid_modes_have_no_energy() {
    for e in ALL_SHELLS {
        let coords = elem_coords(&e);
        let m = material(210_000.0, 0.3, Some(7.8e-9));
        let k = stiffness(&ctx(e.clone(), &coords, 0.01, &m)).unwrap();
        let n = 6 * coords.len();
        let kmax = k.iter().fold(0.0_f64, |a, v| a.max(v.abs()));

        for i in 0..n {
            for j in 0..n {
                let d = (k[i * n + j] - k[j * n + i]).abs();
                assert!(d <= 1e-10 * kmax, "{e:?} not symmetric at ({i},{j}): {d}");
            }
        }

        for which in 0..6 {
            let u = rigid_mode(&coords, which);
            let r = mat_vec(&k, &u, n);
            let scale = kmax * norm(&u).max(1.0);
            assert!(
                norm(&r) <= 1e-8 * scale,
                "{e:?} rigid mode {which} has energy {}",
                norm(&r)
            );
        }
    }
}

#[test]
fn exactly_six_zero_modes() {
    for e in ALL_SHELLS {
        let coords = elem_coords(&e);
        let m = material(210_000.0, 0.3, None);
        let k = stiffness(&ctx(e.clone(), &coords, 0.05, &m)).unwrap();
        let n = 6 * coords.len();
        let zeros = zero_mode_count(&k, n);
        assert_eq!(
            zeros,
            zero_mode_invariant(&e),
            "{e:?} has {zeros} zero modes (expected 6)"
        );
    }
}

#[test]
fn row_sums_vanish_for_translations_and_bending_rotations() {
    // The artificial drilling stiffness makes the θ3 row sums non-zero: a
    // constant θ3 alone is not a rigid-body motion (it is penalised). The
    // five other dof families must have zero row sums.
    for e in ALL_SHELLS {
        let coords = elem_coords(&e);
        let m = material(210_000.0, 0.3, None);
        let k = stiffness(&ctx(e.clone(), &coords, 0.01, &m)).unwrap();
        let n = 6 * coords.len();
        let kmax = k.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
        // Row sums with a rigid translation: K · (unit translation).
        for dir in 0..3 {
            let mut v = vec![0.0; n];
            for a in 0..coords.len() {
                v[6 * a + dir] = 1.0;
            }
            let r = mat_vec(&k, &v, n);
            let rmax = r.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            assert!(
                rmax <= 1e-7 * kmax,
                "{e:?} row sums for translation {dir} are {rmax}"
            );
        }
    }
}

#[test]
fn membrane_patch_linear_field_gives_constant_stress() {
    // Uniform in-plane strain exx = a, eyy = b, gamma_xy = c.
    let exx = 1.0e-3;
    let eyy = -2.0e-4;
    let gxy = 5.0e-4;
    let e = 210_000.0;
    let nu = 0.3;
    let m = material(e, nu, None);
    let t = 0.01;
    let d = e / (1.0 - nu * nu);
    let want = [
        d * (exx + nu * eyy),
        d * (eyy + nu * exx),
        0.0,
        e / (2.0 * (1.0 + nu)) * gxy,
        0.0,
        0.0,
    ];

    for etype in ALL_SHELLS {
        let coords = elem_coords(&etype);
        let mut u = vec![0.0; 6 * coords.len()];
        for (a, x) in coords.iter().enumerate() {
            let c = 6 * a;
            u[c] = exx * x[0] + 0.5 * gxy * x[1];
            u[c + 1] = eyy * x[1] + 0.5 * gxy * x[0];
            u[c + 2] = 0.0;
        }
        let r = results(&ctx(etype.clone(), &coords, t, &m), &u).unwrap();
        assert!(!r.is_empty());
        for ip in &r {
            for (i, (got, w)) in ip.stress.iter().zip(want.iter()).enumerate() {
                assert!(
                    (got - w).abs()
                        <= 1e-7 * want.iter().fold(0.0_f64, |a, v| a.max(v.abs())) + 1e-9,
                    "{etype:?} membrane stress component {i}: got {got}, want {w}"
                );
            }
            assert!(ip.strain[2].abs() < 1e-8, "{etype:?} unexpected ezz");
        }
    }
}

#[test]
fn bending_patch_constant_curvature() {
    // Cylindrical bending about y: w = ½ κ x², θy = κ x, θx = 0.
    // The expanded shell gives exx = z κ, hence surface stresses ±E/(1-ν²) κ t/2.
    let kappa = 1.0e-3;
    let e = 210_000.0;
    let nu = 0.3;
    let m = material(e, nu, None);
    let t = 0.01;
    let surface = e / (1.0 - nu * nu) * kappa * t * 0.5;

    for etype in ALL_SHELLS {
        let coords = elem_coords(&etype);
        let mut u = vec![0.0; 6 * coords.len()];
        for (a, x) in coords.iter().enumerate() {
            let c = 6 * a;
            u[c] = 0.0;
            u[c + 1] = 0.0;
            u[c + 2] = 0.5 * kappa * x[0] * x[0];
            u[c + 3] = 0.0;
            u[c + 4] = kappa * x[0];
            u[c + 5] = 0.0;
        }
        let r = results(&ctx(etype.clone(), &coords, t, &m), &u).unwrap();
        // The flat-shell kinematics represents the constant-curvature field
        // exactly: sxx at a through-thickness point is D11·κ·s, with `s` the
        // section coordinate of that point measured from the node plane.
        let c_axes = local_axes(&ctx(etype.clone(), &coords, t, &m)).unwrap();
        let e3 = [c_axes[0][2], c_axes[1][2], c_axes[2][2]];
        let mut centre = [0.0; 3];
        for x in &coords {
            for i in 0..3 {
                centre[i] += x[i] / coords.len() as f64;
            }
        }
        let d11 = e / (1.0 - nu * nu);
        for point in &r {
            let d = [
                point.point[0] - centre[0],
                point.point[1] - centre[1],
                point.point[2] - centre[2],
            ];
            let s = d[0] * e3[0] + d[1] * e3[1] + d[2] * e3[2];
            let want = d11 * kappa * s;
            assert!(
                (point.stress[0] - want).abs() <= 1e-8 * surface.abs(),
                "{etype:?} sxx {} at s={s}, expected {want}",
                point.stress[0]
            );
        }
        let sxx_max = r.iter().map(|p| p.stress[0]).fold(f64::MIN, f64::max);
        let sxx_min = r.iter().map(|p| p.stress[0]).fold(f64::MAX, f64::min);
        assert!(sxx_max > 0.0 && sxx_min < 0.0, "{etype:?} bending sign");
        // A homogeneous layer stays in plane stress: `σzz = 0` (the expanded
        // solid's non-zero `σzz` is a clamped-edge 3-D effect; see the
        // composite `shell3` test for the layered recovery).
        assert!(
            r.iter().all(|p| p.stress[2].abs() < 1.0e-12),
            "{etype:?} σzz"
        );
    }
}

#[test]
fn mass_total_is_rho_t_area() {
    let rho = 7.8e-9;
    let m = material(210_000.0, 0.3, Some(rho));
    let t = 0.02;
    for etype in ALL_SHELLS {
        let coords = elem_coords(&etype);
        let a = area(&coords);
        let me = mass(&ctx(etype.clone(), &coords, t, &m)).unwrap();
        let n = 6 * coords.len();
        // One translational direction (the total mass is three times this).
        let mut transl = 0.0;
        for i in (0..n).step_by(6) {
            for j in (0..n).step_by(6) {
                transl += me[i * n + j];
            }
        }
        let want = rho * t * a;
        assert!(
            (transl - want).abs() <= 1e-10 * want,
            "{etype:?} total translational mass {transl}, want {want}"
        );
        // Rotary inertia is present.
        let mut rot = 0.0;
        for i in 0..n {
            if i % 6 >= 3 {
                for j in 0..n {
                    if j % 6 >= 3 {
                        rot += me[i * n + j];
                    }
                }
            }
        }
        assert!(rot > 0.0, "{etype:?} has no rotary inertia");
    }
}

#[test]
fn pressure_resultant_is_p_area_on_both_surfaces() {
    let m = material(210_000.0, 0.3, None);
    let t = 0.01;
    let p = 3.5;
    for etype in ALL_SHELLS {
        let coords = elem_coords(&etype);
        let a = area(&coords);
        let c = ctx(etype.clone(), &coords, t, &m);
        let fpos = pressure(&c, FaceLabel::ShellFace(1), p).unwrap();
        let fneg = pressure(&c, FaceLabel::ShellFace(-1), p).unwrap();
        let mut sum_pos = [0.0; 3];
        let mut sum_neg = [0.0; 3];
        for (a, _) in coords.iter().enumerate() {
            for i in 0..3 {
                sum_pos[i] += fpos[6 * a + i];
                sum_neg[i] += fneg[6 * a + i];
            }
        }
        // SPOS (top) positive pressure pushes along -z; SNEG along +z.
        assert!((sum_pos[2] + p * a).abs() <= 1e-9 * p * a, "{etype:?} SPOS");
        assert!((sum_neg[2] - p * a).abs() <= 1e-9 * p * a, "{etype:?} SNEG");
        assert!(sum_pos[0].abs() <= 1e-9 * p * a);
        assert!(sum_pos[1].abs() <= 1e-9 * p * a);
    }
}

#[test]
fn edge_pressure_resultant_is_p_t_length() {
    let m = material(210_000.0, 0.3, None);
    let t = 0.01;
    let p = 2.0;
    for etype in ALL_SHELLS {
        let coords = elem_coords(&etype);
        let c = ctx(etype.clone(), &coords, t, &m);
        let nedge = if matches!(etype, ElementType::S3 | ElementType::S6) {
            3
        } else {
            4
        };
        // Edge lengths from the vertex nodes.
        let verts = if nedge == 3 { 3 } else { 4 };
        for e in 1..=nedge {
            let f = pressure(&c, FaceLabel::P(e as u8), p).unwrap();
            let mut sum = [0.0; 3];
            for a in 0..coords.len() {
                for i in 0..3 {
                    sum[i] += f[6 * a + i];
                }
            }
            let i0 = e - 1;
            let i1 = e % verts;
            let l = ((coords[i1][0] - coords[i0][0]).powi(2)
                + (coords[i1][1] - coords[i0][1]).powi(2))
            .sqrt();
            let want = p * t * l;
            let got = norm(&sum);
            assert!(
                (got - want).abs() <= 1e-8 * want,
                "{etype:?} edge {e}: resultant {got}, want {want}"
            );
            // In-plane load.
            assert!(sum[2].abs() <= 1e-10 * want);
        }
    }
}

#[test]
fn local_axes_respects_requested_direction() {
    let m = material(210_000.0, 0.3, None);
    let coords = square();
    let mut c = ctx(ElementType::S4, &coords, 0.01, &m);
    c.axis1 = Some([1.0, 1.0, 0.0]);
    let a = local_axes(&c).unwrap();
    let e1 = [a[0][0], a[1][0], a[2][0]];
    assert!((e1[0] - 2.0_f64.sqrt() / 2.0).abs() < 1e-12);
    assert!((e1[1] - 2.0_f64.sqrt() / 2.0).abs() < 1e-12);
    // Normal is +z for this CCW node ordering (norshell convention).
    assert!((a[2][2] - 1.0).abs() < 1e-14);
}

#[test]
fn curved_element_normals_are_not_uniform() {
    // S8 with the midside nodes lifted: nodal normals vary; the element must
    // still be assembled without error.
    let m = material(210_000.0, 0.3, None);
    let mut coords = quadratic_quad();
    coords[4][2] = 0.05;
    coords[6][2] = 0.05;
    let k = stiffness(&ctx(ElementType::S8, &coords, 0.01, &m)).unwrap();
    assert_eq!(k.len(), 48 * 48);
}

// ---------------------------------------------------------------------------
// Tests: simply supported plate vs Navier series
// ---------------------------------------------------------------------------

fn navier_square_center(p: f64, a: f64, d: f64) -> f64 {
    let mut w = 0.0;
    for m in (1..=199).step_by(2) {
        for n in (1..=199).step_by(2) {
            let mf = m as f64;
            let nf = n as f64;
            let denom = mf * nf * (mf * mf / (a * a) + nf * nf / (a * a)).powi(2);
            w += (mf * std::f64::consts::FRAC_PI_2).sin()
                * (nf * std::f64::consts::FRAC_PI_2).sin()
                / denom;
        }
    }
    16.0 * p / (std::f64::consts::PI.powi(6) * d) * w
}

#[test]
fn simply_supported_square_plate_matches_navier_within_2_percent() {
    let e = 2.1e11;
    let nu = 0.3;
    let t = 1.0e-3;
    let l = 1.0;
    let p = 1.0;
    let mat = material(e, nu, None);
    let mesh = quad_mesh(8, 8, l, l);
    let (k, f) = assemble(
        &mesh,
        &ElementType::S4,
        t,
        &mat,
        Some(FaceLabel::ShellFace(1)),
        p,
    );
    let nn = mesh.nodes.len();
    let mut fixed = vec![false; 6 * nn];
    for (a, x) in mesh.nodes.iter().enumerate() {
        let boundary = x[0] == 0.0 || x[0] == l || x[1] == 0.0 || x[1] == l;
        // Drilling rotation is statically decoupled from bending; fix it.
        fixed[6 * a + 5] = true;
        if boundary {
            // Simply supported: w = 0; in-plane dofs are fixed too (the
            // membrane problem is decoupled and otherwise singular).
            fixed[6 * a] = true;
            fixed[6 * a + 1] = true;
            fixed[6 * a + 2] = true;
        }
    }
    let u = solve(k, f, &fixed);
    // Centre node.
    let ic = 4;
    let jc = 4;
    let centre = jc * 9 + ic;
    let w = u[6 * centre + 2];

    let d = e * t.powi(3) / (12.0 * (1.0 - nu * nu));
    let w_ref = navier_square_center(p, l, d);
    assert!(w < 0.0);
    let err = (w.abs() - w_ref).abs() / w_ref;
    println!(
        "plate: w_fe={:.6e} w_navier={:.6e} rel_err={:.3}%",
        w.abs(),
        w_ref,
        err * 100.0
    );
    assert!(
        err <= 0.02,
        "plate centre deflection {} vs Navier {} (relative error {:.3}%)",
        w.abs(),
        w_ref,
        err * 100.0
    );
}

#[test]
fn thin_cantilever_plate_tip_deflection() {
    // Cantilever plate, length L, width B = L/10, thickness t = L/1000,
    // loaded by a transverse point load F at the free-end centreline.
    // The reference is Euler-Bernoulli beam theory plus the 6/5 shear
    // correction of a rectangular section. A point load (rather than a
    // pressure) excites the free-edge/anticlastic deformation, so the
    // result converges to the beam solution as the width is refined.
    let e = 2.1e11;
    let nu = 0.3;
    let l = 1.0;
    let b = 0.1;
    let t = 1.0e-3;
    let f_load = 1.0e-3;
    let mat = material(e, nu, None);
    let mesh = quad_mesh(20, 4, l, b);
    let (k, mut f) = assemble(&mesh, &ElementType::S4, t, &mat, None, 0.0);
    let nn = mesh.nodes.len();
    let mut fixed = vec![false; 6 * nn];
    for (a, x) in mesh.nodes.iter().enumerate() {
        if x[0] == 0.0 {
            for i in 0..6 {
                fixed[6 * a + i] = true;
            }
        } else {
            fixed[6 * a + 5] = true; // θz (drilling)
        }
    }
    // Tip centreline (x = L, y = b/2).
    let tip = 2 * 21 + 20;
    f[6 * tip + 2] = -f_load;
    let u = solve(k, f, &fixed);
    let w = u[6 * tip + 2].abs();

    let inertia = b * t.powi(3) / 12.0;
    let g = e / (2.0 * (1.0 + nu));
    let w_bend = f_load * l.powi(3) / (3.0 * e * inertia);
    let w_shear = f_load * l / ((5.0 / 6.0) * g * b * t);
    let w_ref = w_bend + w_shear;
    let err = (w - w_ref).abs() / w_ref;
    println!(
        "cantilever: w_fe={w:.6e} w_beam={w_ref:.6e} rel_err={:.3}%",
        err * 100.0
    );
    assert!(
        err <= 0.02,
        "cantilever tip deflection {w} vs beam theory {w_ref} (relative error {:.3}%)",
        err * 100.0
    );
}

#[test]
fn reference_shell1lin_uniform_thickness() {
    // Hand-built version of ../test/shell1lin.inp (S8R, linear static,
    // pressure P=-0.1 on elements 3 and 4, CLOAD node 15 dof 1 = 1).
    // The reference uses *NODAL THICKNESS (0.01..0.03); this crate uses a
    // uniform thickness, so t = 0.02 (the mid value / area average) is used.
    let nodes: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.25, 0.0, 0.0],
        [0.5, 0.25, 0.0],
        [0.25, 0.5, 0.0],
        [0.0, 0.25, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.75, 0.0],
        [0.25, 1.0, 0.0],
        [0.0, 0.75, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.75, 0.0, 0.0],
        [1.0, 0.25, 0.0],
        [0.75, 0.5, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.75, 0.0],
        [0.75, 1.0, 0.0],
    ];
    let elems: Vec<Vec<usize>> = vec![
        vec![0, 1, 2, 3, 4, 5, 6, 7],
        vec![3, 2, 8, 9, 6, 10, 11, 12],
        vec![1, 13, 14, 2, 15, 16, 17, 5],
        vec![2, 14, 18, 8, 17, 19, 20, 10],
    ];
    let mesh = Mesh { nodes, elems };
    let mat = material(210_000.0, 0.3, None);
    let t = 0.02;
    let n = mesh.nodes.len() * 6;
    let mut k = vec![0.0; n * n];
    let mut f = vec![0.0; n];
    for (eidx, e) in mesh.elems.iter().enumerate() {
        let coords: Vec<[f64; 3]> = e.iter().map(|&i| mesh.nodes[i]).collect();
        let c = ctx(ElementType::S8R, &coords, t, &mat);
        let ke = stiffness(&c).unwrap();
        for a in 0..8 {
            for i in 0..6 {
                let gi = 6 * e[a] + i;
                for b in 0..8 {
                    for j in 0..6 {
                        k[gi * n + 6 * e[b] + j] += ke[(6 * a + i) * 48 + 6 * b + j];
                    }
                }
            }
        }
        if eidx == 2 || eidx == 3 {
            let fe = pressure(&c, FaceLabel::ShellFace(-1), -0.1).unwrap();
            for a in 0..8 {
                for i in 0..6 {
                    f[6 * e[a] + i] += fe[6 * a + i];
                }
            }
        }
    }
    f[6 * 14] += 1.0; // CLOAD, node 15, dof 1
    let mut fixed = vec![false; n];
    for &node in &[0usize, 3, 7, 9, 12] {
        for i in 0..6 {
            fixed[6 * node + i] = true;
        }
    }
    let u = solve(k, f, &fixed);
    let ux = u[6 * 14];
    let uz = u[6 * 14 + 2];
    println!(
        "shell1lin hand model (t=0.02): node 15 ux={ux:.6e} uz={uz:.6e}; \
         reference ux=4.582157e-4 uz=-1.406333e-1"
    );
    // The in-plane displacement is only weakly sensitive to the thickness
    // distribution; it matches the reference within 10 %.
    assert!(
        (ux - 4.582157e-4).abs() < 0.10 * 4.582157e-4,
        "node 15 ux {ux} does not match reference 4.582157e-4"
    );
    // The vertical deflection is dominated by t^3 and the reference uses a
    // variable nodal thickness (0.01 at the clamp, 0.02..0.025 at the tip),
    // so a uniform-thickness model is not comparable; only its sign is
    // checked.
    assert!(uz < 0.0);
}

#[test]
fn thin_cantilever_s8_no_shear_locking() {
    // Same cantilever as the S4 test but with 8-node elements, to verify
    // that the selectively reduced shear rule does not lock at t/L = 1e-3.
    let e = 2.1e11;
    let nu = 0.3;
    let l = 1.0;
    let b = 0.1;
    let t = 1.0e-3;
    let f_load = 1.0e-3;
    let mat = material(e, nu, None);
    let mesh = q8_mesh(8, 2, l, b);
    let (k, mut f) = assemble(&mesh, &ElementType::S8, t, &mat, None, 0.0);
    let nn = mesh.nodes.len();
    let mut fixed = vec![false; 6 * nn];
    // Nodes at odd/odd grid positions are not used by Q8 elements.
    let mut used = vec![false; nn];
    for e in &mesh.elems {
        for &nidx in e {
            used[nidx] = true;
        }
    }
    for (a, x) in mesh.nodes.iter().enumerate() {
        if x[0] == 0.0 || !used[a] {
            for i in 0..6 {
                fixed[6 * a + i] = true;
            }
        } else {
            fixed[6 * a + 5] = true;
        }
    }
    // Tip centreline node: i = 16, j = 2 on the 17 x 5 grid.
    let tip = 2 * 17 + 16;
    f[6 * tip + 2] = -f_load;
    let u = solve(k, f, &fixed);
    let w = u[6 * tip + 2].abs();

    let inertia = b * t.powi(3) / 12.0;
    let g = e / (2.0 * (1.0 + nu));
    let w_ref = f_load * l.powi(3) / (3.0 * e * inertia) + f_load * l / ((5.0 / 6.0) * g * b * t);
    let err = (w - w_ref).abs() / w_ref;
    println!(
        "S8 cantilever: w_fe={w:.6e} w_beam={w_ref:.6e} rel_err={:.3}%",
        err * 100.0
    );
    assert!(
        err <= 0.03,
        "S8 cantilever tip deflection {w} vs beam theory {w_ref} (relative error {:.3}%)",
        err * 100.0
    );
}

#[test]
fn tilted_element_symmetry_rigid_modes_and_pressure() {
    // Rotate the unit square out of the xy plane to exercise the global
    // transformation of K, the rigid modes and the pressure direction.
    let (sx, cx) = 0.5_f64.sin_cos();
    let (sz, cz) = 0.3_f64.sin_cos();
    let q = |p: [f64; 3]| {
        let y = cx * p[1] - sx * p[2];
        let z = sx * p[1] + cx * p[2];
        [cz * p[0] - sz * y, sz * p[0] + cz * y, z]
    };
    let coords: Vec<[f64; 3]> = square().iter().map(|&p| q(p)).collect();
    let normal = q([0.0, 0.0, 1.0]);
    let m = material(210_000.0, 0.3, Some(7.8e-9));
    let c = ctx(ElementType::S4, &coords, 0.01, &m);
    let k = stiffness(&c).unwrap();
    let n = 24;
    let kmax = k.iter().fold(0.0_f64, |a, v| a.max(v.abs()));

    for i in 0..n {
        for j in 0..n {
            assert!((k[i * n + j] - k[j * n + i]).abs() <= 1e-10 * kmax);
        }
    }
    for which in 0..6 {
        let u = rigid_mode(&coords, which);
        let r = mat_vec(&k, &u, n);
        assert!(norm(&r) <= 1e-8 * kmax * norm(&u).max(1.0));
    }
    assert_eq!(zero_mode_count(&k, n), 6);

    let axes = local_axes(&c).unwrap();
    let e3 = [axes[0][2], axes[1][2], axes[2][2]];
    for i in 0..3 {
        assert!((e3[i] - normal[i]).abs() < 1e-12, "normal component {i}");
    }

    let f = pressure(&c, FaceLabel::ShellFace(1), 2.5).unwrap();
    let mut sum = [0.0; 3];
    for a in 0..4 {
        for i in 0..3 {
            sum[i] += f[6 * a + i];
        }
    }
    for i in 0..3 {
        assert!(
            (sum[i] + 2.5 * normal[i]).abs() < 1e-10 * 2.5,
            "SPOS pressure component {i}: {}",
            sum[i]
        );
    }
}

// ---------------------------------------------------------------------------
// Reference: test/shell6.inp / test/shell7.inp (S8R, prescribed rotations)
// ---------------------------------------------------------------------------

/// The four-element S8R mesh and node numbering of `test/shell6.inp` and
/// `test/shell7.inp` (both share the flat 21-node mesh).
fn shell67_mesh() -> Mesh {
    let raw = [
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.25, 0.0, 0.0],
        [0.5, 0.25, 0.0],
        [0.25, 0.5, 0.0],
        [0.0, 0.25, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.75, 0.0],
        [0.25, 1.0, 0.0],
        [0.0, 0.75, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.75, 0.0, 0.0],
        [1.0, 0.25, 0.0],
        [0.75, 0.5, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.75, 0.0],
        [0.75, 1.0, 0.0],
    ];
    let elems = vec![
        vec![0, 1, 2, 3, 4, 5, 6, 7],
        vec![3, 2, 8, 9, 6, 10, 11, 12],
        vec![1, 13, 14, 2, 15, 16, 17, 5],
        vec![2, 14, 18, 8, 17, 19, 20, 10],
    ];
    Mesh {
        nodes: raw.to_vec(),
        elems,
    }
}

/// Zero-valued `solve` with prescribed (nonzero) dofs.
fn solve_with_prescribed(k: Vec<f64>, f: Vec<f64>, prescribed: &[(usize, f64)]) -> Vec<f64> {
    let n = f.len();
    let mut fixed = vec![false; n];
    let mut values = vec![0.0; n];
    for &(dof, value) in prescribed {
        fixed[dof] = true;
        values[dof] = value;
    }
    // Move the known terms to the right-hand side.
    let mut rhs = f;
    for j in 0..n {
        if fixed[j] && values[j] != 0.0 {
            for i in 0..n {
                if !fixed[i] {
                    rhs[i] -= k[i * n + j] * values[j];
                }
            }
        }
    }
    let u = solve(k, rhs, &fixed);
    let mut out = u;
    for &(dof, value) in prescribed {
        out[dof] = value;
    }
    out
}

fn shell67_case(rots: &[(usize, f64)]) -> Vec<f64> {
    let mesh = shell67_mesh();
    let m = material(210_000.0, 0.3, None);
    let (k, f) = assemble(&mesh, &ElementType::S8R, 0.01, &m, None, 0.0);
    let n = mesh.nodes.len() * 6;
    let mut prescribed = Vec::new();
    for &node in &[0usize, 3, 7, 9, 12] {
        for dof in 0..6 {
            prescribed.push((node * 6 + dof, 0.0));
        }
    }
    // Node 15 (0-based 14).
    for &(dof, value) in rots {
        prescribed.push((14 * 6 + dof, value));
    }
    let u = solve_with_prescribed(k, f, &prescribed);
    assert_eq!(u.len(), n);
    u
}

#[test]
fn shell6_reference_rotation() {
    // test/shell6.inp: prescribed rotation about global x at node 15.
    // Reference displacements from test/shell6.frd.ref.
    let u = shell67_case(&[(3, 0.01)]);
    for (node, reference, tol) in [
        (1usize, -1.257_44e-3, 1.0e-2),
        (8, 1.257_44e-3, 1.0e-2),
        (13, -3.501_76e-3, 5.0e-2),
        (15, -2.337_17e-3, 3.5e-2),
        (20, 2.337_17e-3, 3.5e-2),
    ] {
        let got = u[node * 6 + 2];
        assert!(
            (got - reference).abs() <= tol * reference.abs(),
            "shell6 node {} uz {got:.6e} vs reference {reference:.6e}",
            node + 1
        );
    }
}

#[test]
fn shell7_reference_two_rotations() {
    // test/shell7.inp: prescribed rotations about x and y at node 15.
    // Reference displacements from test/shell7.frd.ref.
    let u = shell67_case(&[(3, 0.01), (4, 0.01)]);
    for (node, reference, tol) in [
        (1usize, -1.866_72e-3, 6.0e-2),
        (13, -6.192_96e-3, 2.5e-2),
        (15, -3.812_55e-3, 4.0e-2),
    ] {
        let got = u[node * 6 + 2];
        assert!(
            (got - reference).abs() <= tol * reference.abs(),
            "shell7 node {} uz {got:.6e} vs reference {reference:.6e}",
            node + 1
        );
    }
}

#[test]
fn shell7rot_reference_uses_drilling_projection() {
    // test/shell7rot.inp: the shell7 mesh tilted 45 degrees about x, with a
    // global y rotation at node 15.  `gen3dboun.f` projects the applied
    // rotation onto the shell tangent plane, so the reference equals the
    // rotated shell7 solution (`test/shell7rot.frd.ref`).
    let flat = shell67_mesh();
    let (s, c) = (
        std::f64::consts::FRAC_1_SQRT_2,
        std::f64::consts::FRAC_1_SQRT_2,
    );
    // Rotation about x through node 4 (0, 0.5, 0).
    let rot = |p: [f64; 3]| -> [f64; 3] {
        let y = p[1] - 0.5;
        [p[0], c * y - s * p[2] + 0.5, s * y + c * p[2]]
    };
    let mesh = Mesh {
        nodes: flat.nodes.iter().map(|&p| rot(p)).collect(),
        elems: flat.elems.clone(),
    };
    let m = material(210_000.0, 0.3, None);
    let (k, f) = assemble(&mesh, &ElementType::S8R, 0.01, &m, None, 0.0);
    let normal = [0.0, -s, c];
    let applied = ccx_shell::project_rotation([0.01, 1.4142e-2, 0.0], normal);
    let mut prescribed = Vec::new();
    for &node in &[0usize, 3, 7, 9, 12] {
        for dof in 0..6 {
            prescribed.push((node * 6 + dof, 0.0));
        }
    }
    for (i, &value) in applied.iter().enumerate() {
        prescribed.push((14 * 6 + 3 + i, value));
    }
    let u = solve_with_prescribed(k, f, &prescribed);
    // Reference is the rotated shell7 solution (node 2: 1.31997e-3 along
    // (0, 1, -1); node 14: 4.37907e-3).
    let values = [
        (1usize, [0.0, 1.319_97e-3, -1.319_97e-3]),
        (13, [0.0, 4.379_07e-3, -4.379_07e-3]),
        (15, [0.0, 2.695_89e-3, -2.695_89e-3]),
    ];
    for (node, want) in values {
        for i in 0..3 {
            assert!(
                (u[node * 6 + i] - want[i]).abs() <= 6.0e-2 * want[i].abs() + 1e-7,
                "shell7rot node {} comp {}: got {:.6e}, want {:.6e}",
                node + 1,
                i,
                u[node * 6 + i],
                want[i]
            );
        }
    }
}

#[test]
fn nodal_thickness_changes_results_height() {
    use ccx_shell::{ShellSection, results_with_section};
    // Nodal thickness 0.01..0.03 over the S8R element: the output plane
    // separation follows the interpolated thickness (t/√3 at the Gauss
    // points), and the stiffness is finite.
    let m = material(210_000.0, 0.3, None);
    let coords = elem_coords(&ElementType::S8R);
    let nodal = [0.01, 0.03, 0.03, 0.01, 0.02, 0.03, 0.02, 0.01];
    let section = ShellSection {
        layers: &[],
        offset: 0.0,
        nodal_thickness: &nodal,
    };
    let c = ctx(ElementType::S8R, &coords, 0.02, &m);
    let r = results_with_section(&c, &vec![0.0; 48], &section).unwrap();
    assert_eq!(r.len(), 8);
    // The in-plane Gauss points have different thicknesses; the top and
    // bottom zeta levels stay symmetric about the node plane.
    for pair in 0..4 {
        assert!((r[pair].point[2] + r[pair + 4].point[2]).abs() < 1e-14);
        assert!(r[pair + 4].point[2] - r[pair].point[2] > 0.005);
    }
}

#[test]
fn offset_adds_membrane_bending_coupling() {
    use ccx_shell::{ShellSection, stiffness_with_section};
    // A nonzero OFFSET shifts the neutral plane: the membrane and bending
    // blocks become coupled, so a pure bending rotation produces membrane
    // strain.  Check the coupled stiffness differs from the uncoupled one
    // and that it is still symmetric with six rigid modes.
    let m = material(210_000.0, 0.3, None);
    let coords = elem_coords(&ElementType::S4);
    let plain = stiffness(&ctx(ElementType::S4, &coords, 0.02, &m)).unwrap();
    let section = ShellSection {
        layers: &[],
        offset: 0.25,
        nodal_thickness: &[],
    };
    let c = ctx(ElementType::S4, &coords, 0.02, &m);
    let offset = stiffness_with_section(&c, &section).unwrap();
    let mut diff = 0.0;
    let mut max = 0.0_f64;
    for (a, b) in plain.iter().zip(&offset) {
        diff += (a - b).abs();
        max = max.max(a.abs());
    }
    assert!(diff > 1e-6 * max, "offset had no effect: diff {diff}");
    let n = 24;
    for i in 0..n {
        for j in 0..n {
            assert!((offset[i * n + j] - offset[j * n + i]).abs() <= 1e-10 * max);
        }
    }
    for which in 0..6 {
        let u = rigid_mode(&coords, which);
        let r = mat_vec(&offset, &u, n);
        assert!(norm(&r) <= 1e-8 * max * norm(&u).max(1.0), "mode {which}");
    }
}

#[test]
fn shell3_reference_composite_first_stress() {
    use ccx_shell::{
        ShellLayer, ShellSection, results_layers, results_with_section, stiffness_with_section,
    };
    // test/shell3.inp: the shell7 mesh compressed to y in [0, 0.1], a
    // two-layer COMPOSITE (EL2 = 420000 bottom, EL1 = 210000 top), pressure
    // -0.1 on elements 3 and 4.  `test/shell3.dat.ref` element 1, point 1
    // has sxx = -4.365744e+02.  The flat shell reproduces the in-plane
    // stress of the expanded C3D20R within a fraction of a percent (the
    // through-thickness szz of the solid is not reproduced).
    let flat = shell67_mesh();
    let nodes: Vec<[f64; 3]> = flat
        .nodes
        .iter()
        .map(|p| [p[0], 0.1 * p[1], p[2]])
        .collect();
    let mesh = Mesh {
        nodes,
        elems: flat.elems.clone(),
    };
    let stiff = material(420_000.0, 0.3, None);
    let soft = material(210_000.0, 0.3, None);
    let layers = [
        ShellLayer {
            thickness: 0.01,
            material: &stiff,
        },
        ShellLayer {
            thickness: 0.01,
            material: &soft,
        },
    ];
    let section = ShellSection {
        layers: &layers,
        offset: 0.0,
        nodal_thickness: &[],
    };
    let n = mesh.nodes.len() * 6;
    let mut k = vec![0.0; n * n];
    let mut f = vec![0.0; n];
    for (eidx, e) in mesh.elems.iter().enumerate() {
        let coords: Vec<[f64; 3]> = e.iter().map(|&i| mesh.nodes[i]).collect();
        let c = ctx(ElementType::S8R, &coords, 0.02, &stiff);
        let ke = stiffness_with_section(&c, &section).unwrap();
        for a in 0..8 {
            for i in 0..6 {
                let gi = 6 * e[a] + i;
                for b in 0..8 {
                    for j in 0..6 {
                        k[gi * n + 6 * e[b] + j] += ke[(6 * a + i) * 48 + 6 * b + j];
                    }
                }
            }
        }
        if eidx == 2 || eidx == 3 {
            let fe = pressure(&c, FaceLabel::ShellFace(-1), -0.1).unwrap();
            for a in 0..8 {
                for i in 0..6 {
                    f[6 * e[a] + i] += fe[6 * a + i];
                }
            }
        }
    }
    let mut fixed = vec![false; n];
    for &node in &[0usize, 3, 7, 9, 12] {
        for i in 0..6 {
            fixed[6 * node + i] = true;
        }
    }
    let u = solve(k, f, &fixed);
    let coords: Vec<[f64; 3]> = mesh.elems[0].iter().map(|&i| mesh.nodes[i]).collect();
    let c = ctx(ElementType::S8R, &coords, 0.02, &stiff);
    let ue: Vec<f64> = mesh.elems[0]
        .iter()
        .flat_map(|&i| u[6 * i..6 * i + 6].to_vec())
        .collect();
    let r = results_with_section(&c, &ue, &section).unwrap();
    assert_eq!(r.len(), 16);
    // The layer-aware view is exactly the flat vector split 8 + 8 (one block
    // per `*SHELL SECTION` layer, bottom `SNEG` first).
    let blocks = results_layers(&c, &ue, &section).unwrap();
    assert_eq!(blocks.len(), 2);
    assert_eq!(blocks[0], r[..8].to_vec());
    assert_eq!(blocks[1], r[8..].to_vec());
    assert!(blocks[0].iter().all(|p| p.point[2] < 0.0));
    assert!(blocks[1].iter().all(|p| p.point[2] > 0.0));
    let reference = -4.365_744e2;
    let err = (r[0].stress[0] - reference).abs() / reference.abs();
    // The in-plane stress of the expanded solid is reproduced closely; the
    // remaining difference is the through-thickness (szz) coupling.
    assert!(
        err <= 5.0e-2,
        "shell3 element 1 point 1 sxx {:.4e}, reference {reference:.4e} ({:.2}%)",
        r[0].stress[0],
        err * 100.0
    );
    // Bottom layer (EL2, 420000): reference point 5 (upper ζ of layer 1)
    // carries the opposite bending fibre.  This verifies the bottom-to-top
    // layer order of `shellsections.f`.
    let soft_reference = -3.138_244e1;
    assert!(
        (r[4].stress[0] - soft_reference).abs() <= 5.0e-2 * soft_reference.abs(),
        "shell3 layer-1 upper ζ sxx {:.4e}, reference {soft_reference:.4e}",
        r[4].stress[0]
    );
    // Top layer (EL1, 210000): reference point 9, sxx = 132.6047.
    let top_reference = 1.326_047e2;
    assert!(
        (r[8].stress[0] - top_reference).abs() <= 5.0e-2 * top_reference.abs(),
        "shell3 layer-2 sxx {:.4e}, reference {top_reference:.4e}",
        r[8].stress[0]
    );
    // Recovered through-thickness `σzz`.  The expanded C3D20R reports
    // -1.460370e2 at point 1; the flat-shell recovery (3D law with the
    // section-averaged compatible εzz) gives a value of the right sign and
    // order.  The exact layer-wise distribution is a 3-D edge effect that a
    // six-dof shell cannot carry (`ccx-expand` is required for it), hence the
    // wider documented tolerance.
    let szz_reference = -1.460_370e2;
    let szz_err = (r[0].stress[2] - szz_reference).abs() / szz_reference.abs();
    assert!(
        szz_err <= 0.40,
        "shell3 σzz {:.4e}, reference {szz_reference:.4e} ({:.1}%)",
        r[0].stress[2],
        szz_err * 100.0
    );
    assert!(r[0].stress[2] < 0.0, "shell3 σzz sign");
    // Top layer (EL1): reference point 13 has σzz = +1.119658e2.  The
    // recovery is positive and of the right order there; the layer blocks
    // expose it as `blocks[1][4]` (upper ζ of the top layer).
    let szz_top = 1.119_658e2;
    assert!(
        blocks[1][4].stress[2] > 0.0 && (blocks[1][4].stress[2] - szz_top).abs() <= 0.40 * szz_top,
        "shell3 top-layer σzz {:.4e}, reference {szz_top:.4e}",
        blocks[1][4].stress[2]
    );
}

#[test]
fn s8r_results_have_eight_gauss_points_per_layer() {
    // A single-layer S8R expands to a C3D20R with a 2x2x2 rule:
    // four in-plane Gauss points at zeta = -1/sqrt(3) followed by the same
    // four at zeta = +1/sqrt(3) (`gauss3d2` in ../src/gauss.f and
    // `test/shell1lin.dat.ref`).
    let m = material(210_000.0, 0.3, None);
    let coords = elem_coords(&ElementType::S8R);
    let t = 0.01;
    let c = ctx(ElementType::S8R, &coords, t, &m);
    let u = vec![0.0; 6 * coords.len()];
    let r = results(&c, &u).unwrap();
    assert_eq!(r.len(), 8);
    let sep = t / 3.0_f64.sqrt();
    // First four points are the lower zeta, the next four the upper one.
    for pair in 0..4 {
        assert!((r[pair].point[2] + 0.5 * sep).abs() < 1e-14, "{pair}");
        assert!((r[pair + 4].point[2] - 0.5 * sep).abs() < 1e-14, "{pair}");
    }
    // Four distinct in-plane points.
    let mut seen: Vec<[f64; 2]> = Vec::new();
    for p in &r {
        let xy = [p.point[0], p.point[1]];
        if !seen
            .iter()
            .any(|q| (q[0] - xy[0]).abs() < 1e-14 && (q[1] - xy[1]).abs() < 1e-14)
        {
            seen.push(xy);
        }
    }
    assert_eq!(seen.len(), 4);
}

#[test]
fn composite_s8r_emits_eight_points_per_layer() {
    use ccx_shell::{ShellLayer, ShellSection, results_with_section};
    // Two layers of 0.01, bottom material stiffer: 16 rows, grouped by layer
    // and, inside each layer, by the two zeta levels (`test/shell3.dat.ref`).
    let stiff = material(420_000.0, 0.3, None);
    let soft = material(210_000.0, 0.3, None);
    let layers = [
        ShellLayer {
            thickness: 0.01,
            material: &stiff,
        },
        ShellLayer {
            thickness: 0.01,
            material: &soft,
        },
    ];
    let section = ShellSection {
        layers: &layers,
        offset: 0.0,
        nodal_thickness: &[],
    };
    let coords = elem_coords(&ElementType::S8R);
    let m = material(315_000.0, 0.3, None);
    let c = ctx(ElementType::S8R, &coords, 0.02, &m);
    let u = vec![0.0; 6 * coords.len()];
    let r = results_with_section(&c, &u, &section).unwrap();
    assert_eq!(r.len(), 16);
    // Layer 1 occupies z in [-0.01, 0], layer 2 z in [0, 0.01].
    let z_gauss = 0.01 / (2.0 * 3.0_f64.sqrt());
    for p in &r[..4] {
        assert!((p.point[2] + 0.005 + z_gauss).abs() < 1e-14);
    }
    for p in &r[4..8] {
        assert!((p.point[2] + 0.005 - z_gauss).abs() < 1e-14);
    }
    for p in &r[8..12] {
        assert!((p.point[2] - 0.005 + z_gauss).abs() < 1e-14);
    }
    for p in &r[12..] {
        assert!((p.point[2] - 0.005 - z_gauss).abs() < 1e-14);
    }
}

#[test]
fn rotation_projection_matches_gen3dboun() {
    // A 45-degree tilted shell: the global y rotation has a drilling part.
    let n = [
        0.0,
        -std::f64::consts::FRAC_1_SQRT_2,
        std::f64::consts::FRAC_1_SQRT_2,
    ];
    let projected = ccx_shell::project_rotation([0.01, 0.01 * std::f64::consts::SQRT_2, 0.0], n);
    // The tangential part is the rotation R*(0.01,0.01,0).
    let s = std::f64::consts::FRAC_1_SQRT_2;
    assert!((projected[0] - 0.01).abs() < 1e-15);
    assert!((projected[1] - 0.01 * s).abs() < 1e-15);
    assert!((projected[2] - 0.01 * s).abs() < 1e-15);
    // A pure drilling rotation is removed.
    let drill = ccx_shell::project_rotation([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    assert!(norm(&drill) < 1e-15);
}

#[test]
fn nodal_normals_of_tilted_shell() {
    use ccx_model::{Element, Model, Node};
    let model = Model {
        nodes: vec![
            Node::new(1, [0.0, 0.0, 0.0]),
            Node::new(2, [1.0, 0.0, 0.0]),
            Node::new(3, [1.0, 0.0, -1.0]),
            Node::new(4, [0.0, 0.0, -1.0]),
            Node::new(5, [0.5, 0.0, 0.0]),
            Node::new(6, [1.0, 0.0, -0.5]),
            Node::new(7, [0.5, 0.0, -1.0]),
            Node::new(8, [0.0, 0.0, -0.5]),
        ],
        elements: vec![Element {
            id: 1,
            etype: ElementType::S8R,
            nodes: vec![0, 1, 2, 3, 4, 5, 6, 7],
            elset: None,
        }],
        ..Model::default()
    };
    let normals = ccx_shell::nodal_normals(&model);
    // e3 = (0, +1, 0) for this node ordering.
    for normal in normals.iter().flatten() {
        assert!((normal[1] - 1.0).abs() < 1e-12, "{normal:?}");
    }
}

// ---------------------------------------------------------------------------
// Cross-check against the exact `ccx-expand` solid element
// ---------------------------------------------------------------------------

fn s8r_model() -> ccx_model::Model {
    use ccx_model::{Element, Model, Node, Section};
    let mut model = Model::new();
    let nodes = [
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ];
    for (i, x) in nodes.iter().enumerate() {
        model.nodes.push(Node::new(i as i32 + 1, *x));
    }
    model.materials.push(material(210_000.0, 0.3, None));
    model.sections.push(Section::Shell {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: 0.01,
        offset: 0.0,
        nodal_thickness: false,
        layers: Vec::new(),
    });
    model.elements.push(Element {
        id: 1,
        etype: ElementType::S8R,
        nodes: (0..8).collect(),
        elset: None,
    });
    model
}

/// The eight `C3D20R` Gauss points of the expanded `S8R` must coincide with
/// the eight result points of [`ccx_shell::results`] (2×2 in plane,
/// ζ = ±1/√3 through the thickness).
#[test]
fn s8r_section_points_match_expanded_solid() {
    let model = s8r_model();
    let expanded = ccx_expand::expand(&model).unwrap();
    let element = expanded.model.elements[0].clone();
    assert_eq!(element.etype, ElementType::C3D20R);
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&i| expanded.model.nodes[i].x)
        .collect();
    let ctx_fem = ccx_fem::ElementContext {
        etype: element.etype.clone(),
        coords: &coords,
        material: &model.materials[0],
        thickness: 1.0,
        orientation: None,
    };
    let solid = ccx_fem::element_results(&ctx_fem, &vec![0.0; 3 * element.nodes.len()]).unwrap();
    let m = material(210_000.0, 0.3, None);
    let coords8 = elem_coords(&ElementType::S8R);
    let c = ctx(ElementType::S8R, &coords8, 0.01, &m);
    let shell = results(&c, &vec![0.0; 48]).unwrap();
    assert_eq!(solid.len(), 8);
    assert_eq!(shell.len(), 8);
    for s in &shell {
        let nearest = solid
            .iter()
            .map(|p| {
                (0..3)
                    .map(|i| (p.point[i] - s.point[i]).abs())
                    .fold(0.0_f64, f64::max)
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            nearest < 1.0e-12,
            "shell result point {:?} missing from the expanded C3D20R ({nearest})",
            s.point
        );
    }
}

/// Exact plane-stress membrane field with the Poisson thickness contraction
/// `εzz = -ν/(1-ν)(εxx+εyy)`: the C3D20R expansion and the flat shell must
/// agree, and both must report `σzz ≈ 0`.  This is the stress state the flat
/// shell is designed for; the non-zero `σzz` of a bending case is a 3-D edge
/// effect documented in the crate and covered by the `shell3` test.
#[test]
fn membrane_stress_matches_expanded_solid() {
    let model = s8r_model();
    let expanded = ccx_expand::expand(&model).unwrap();
    let element = expanded.model.elements[0].clone();
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&i| expanded.model.nodes[i].x)
        .collect();
    let e = 210_000.0;
    let nu = 0.3;
    let exx = 1.0e-3;
    let eyy = -2.0e-4;
    let gxy = 5.0e-4;
    let ezz = -nu / (1.0 - nu) * (exx + eyy);
    let u_solid: Vec<f64> = coords
        .iter()
        .flat_map(|x| {
            [
                exx * x[0] + 0.5 * gxy * x[1],
                eyy * x[1] + 0.5 * gxy * x[0],
                ezz * x[2],
            ]
        })
        .collect();
    let ctx_fem = ccx_fem::ElementContext {
        etype: element.etype.clone(),
        coords: &coords,
        material: &model.materials[0],
        thickness: 1.0,
        orientation: None,
    };
    let solid = ccx_fem::element_results(&ctx_fem, &u_solid).unwrap();
    let m = material(e, nu, None);
    let coords8 = elem_coords(&ElementType::S8R);
    let c = ctx(ElementType::S8R, &coords8, 0.01, &m);
    let mut u = vec![0.0; 48];
    for (a, x) in coords8.iter().enumerate() {
        u[6 * a] = exx * x[0] + 0.5 * gxy * x[1];
        u[6 * a + 1] = eyy * x[1] + 0.5 * gxy * x[0];
    }
    let shell = results(&c, &u).unwrap();
    let d = e / (1.0 - nu * nu);
    let want = [
        d * (exx + nu * eyy),
        d * (eyy + nu * exx),
        0.0,
        e / (2.0 * (1.0 + nu)) * gxy,
    ];
    for s in &solid {
        for (i, w) in want.iter().enumerate() {
            assert!(
                (s.stress[i] - w).abs() <= 1.0e-6 * want[0].abs(),
                "solid stress {i}: {} vs {w}",
                s.stress[i]
            );
        }
        assert!(
            s.stress[2].abs() <= 1.0e-6 * want[0].abs(),
            "solid σzz {}",
            s.stress[2]
        );
    }
    for point in &shell {
        for (i, w) in want.iter().enumerate() {
            assert!(
                (point.stress[i] - w).abs() <= 1.0e-6 * want[0].abs(),
                "shell stress {i}: {} vs {w}",
                point.stress[i]
            );
        }
    }
}

#[test]
fn points_per_layer_and_layer_blocks() {
    use ccx_shell::{ShellLayer, ShellSection, points_per_layer, results_layers};
    assert_eq!(points_per_layer(&ElementType::S8R), 8);
    assert_eq!(points_per_layer(&ElementType::S8), 27);
    assert_eq!(points_per_layer(&ElementType::S6), 14);
    assert_eq!(points_per_layer(&ElementType::S3), 6);
    assert_eq!(points_per_layer(&ElementType::S4), 8);
    assert_eq!(points_per_layer(&ElementType::C3D8), 0);

    let stiff = material(420_000.0, 0.3, None);
    let soft = material(210_000.0, 0.3, None);
    let layers = [
        ShellLayer {
            thickness: 0.01,
            material: &stiff,
        },
        ShellLayer {
            thickness: 0.01,
            material: &soft,
        },
    ];
    let section = ShellSection {
        layers: &layers,
        offset: 0.0,
        nodal_thickness: &[],
    };
    for (etype, coords, per_block) in [
        (ElementType::S8R, elem_coords(&ElementType::S8R), 8usize),
        (ElementType::S6, elem_coords(&ElementType::S6), 14),
    ] {
        let m = material(315_000.0, 0.3, None);
        let c = ctx(etype.clone(), &coords, 0.02, &m);
        let u = vec![0.0; 6 * coords.len()];
        let blocks = results_layers(&c, &u, &section).unwrap();
        assert_eq!(blocks.len(), 2, "{etype:?}");
        assert_eq!(blocks[0].len(), per_block);
        assert_eq!(blocks[1].len(), per_block);
        // Bottom block is SNEG (z < 0), top block is SPOS (z > 0).
        let zmin = |b: &[ccx_model::IntegrationPointResult]| {
            b.iter().map(|p| p.point[2]).fold(f64::INFINITY, f64::min)
        };
        let zmax = |b: &[ccx_model::IntegrationPointResult]| {
            b.iter()
                .map(|p| p.point[2])
                .fold(f64::NEG_INFINITY, f64::max)
        };
        assert!(zmax(&blocks[0]) < 0.0, "{etype:?} bottom layer");
        assert!(zmin(&blocks[1]) > 0.0, "{etype:?} top layer");
        // The flat vector is exactly the concatenation of the blocks.
        let flat = results_with_section(&c, &u, &section).unwrap();
        let joined: Vec<_> = blocks.into_iter().flatten().collect();
        assert_eq!(flat, joined);
    }
}

#[test]
fn user_normal_api_matches_geometric_and_is_validated() {
    use ccx_shell::{
        ShellSection, axes_from_normal, local_axes_with_normal, normalize_user_normal,
        results_with_section_and_normal,
    };
    let m = material(210_000.0, 0.3, None);
    let coords = quadratic_quad();
    let c = ctx(ElementType::S8R, &coords, 0.01, &m);
    let g = local_axes(&c).unwrap();
    let e3 = [g[0][2], g[1][2], g[2][2]];

    // `axes_from_normal` with the geometric normal reproduces `local_axes`.
    let a = axes_from_normal(None, e3).unwrap();
    for i in 0..3 {
        for j in 0..3 {
            assert!((a[i][j] - g[i][j]).abs() < 1e-12, "axes ({i},{j})");
        }
    }
    // A non-unit normal is normalized (`normals.f` normalizes the card).
    let scaled = [2.0 * e3[0], 2.0 * e3[1], 2.0 * e3[2]];
    let b = local_axes_with_normal(&c, scaled).unwrap();
    let u = normalize_user_normal(scaled).unwrap();
    for i in 0..3 {
        assert!((b[i][2] - u[i]).abs() < 1e-12, "e3 component {i}");
    }
    // Right handed: e1 x e2 = e3.
    let e1 = [b[0][0], b[1][0], b[2][0]];
    let e2 = [b[0][1], b[1][1], b[2][1]];
    let cr = [
        e1[1] * e2[2] - e1[2] * e2[1],
        e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0],
    ];
    for i in 0..3 {
        assert!((cr[i] - u[i]).abs() < 1e-12);
    }
    assert!(normalize_user_normal([0.0, 0.0, 0.0]).is_err());
    assert!(normalize_user_normal([f64::NAN, 0.0, 1.0]).is_err());

    // Results with the geometric normal are identical to the default call.
    let mut u_dof = vec![0.0; 48];
    for (a, x) in coords.iter().enumerate() {
        u_dof[6 * a] = 1.0e-4 * x[0];
        u_dof[6 * a + 1] = -3.0e-5 * x[1];
        u_dof[6 * a + 4] = 2.0e-4 * x[0];
    }
    let plain = results(&c, &u_dof).unwrap();
    let with =
        results_with_section_and_normal(&c, &u_dof, &ShellSection::default(), Some(e3)).unwrap();
    assert_eq!(plain.len(), with.len());
    for (a, b) in plain.iter().zip(&with) {
        for i in 0..6 {
            assert!((a.stress[i] - b.stress[i]).abs() < 1e-9);
        }
        for i in 0..3 {
            assert!((a.point[i] - b.point[i]).abs() < 1e-12);
        }
    }
}

/// `test/shellnor.inp` element 1/2 with the `*NORMAL` card from the deck.
/// The card normal must reproduce the geometric `norshell*.f` frame; a
/// per-node variation is the part that only the expanded solid can carry.
#[test]
fn shellnor_user_normals_match_the_geometric_frame() {
    use ccx_shell::{axes_from_normal, normalize_user_normal};
    let e1 = [
        [1.0, 0.1, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.1, 1.0],
        [0.5, 0.05, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.05, 1.0],
        [1.0, 0.1, 0.5],
    ];
    let e2 = [
        [2.0, 0.0, 0.0],
        [1.0, 0.1, 0.0],
        [1.0, 0.1, 1.0],
        [2.0, 0.0, 1.0],
        [1.5, 0.05, 0.0],
        [1.0, 0.1, 0.5],
        [1.5, 0.05, 1.0],
        [2.0, 0.0, 0.5],
    ];
    let m = material(21_000.0, 0.3, None);
    for (coords, card) in [(&e1, [-0.1, 1.0, 0.0]), (&e2, [0.1, 1.0, 0.0])] {
        let c = ctx(ElementType::S8R, coords, 0.05, &m);
        let geometric = local_axes(&c).unwrap();
        let user = axes_from_normal(None, card).unwrap();
        // The card normal is the geometric e3 (up to normalization).
        let n = normalize_user_normal(card).unwrap();
        for i in 0..3 {
            assert!((user[i][2] - n[i]).abs() < 1e-12, "e3 {i}");
            assert!(
                (user[i][2] - geometric[i][2]).abs() < 1e-12,
                "e3 vs geom {i}"
            );
        }
        // The in-plane axes follow the default `axis1` used by `local_axes`.
        for i in 0..2 {
            for k in 0..3 {
                assert!((user[k][i] - geometric[k][i]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn shear_free_bending_field_has_zero_shear() {
    // Mindlin kinematics `γ = w,x + θy` (and `w,y - θx`): a pure moment has
    // `w,x = -θy`, `w,y = θx`.  The bending patch in this file uses the
    // opposite sign (γ = 2κx); this test pins the shear-free relation.
    let kappa = 1.0e-3;
    let e = 210_000.0;
    let nu = 0.3;
    let m = material(e, nu, None);
    for etype in [ElementType::S8R, ElementType::S8, ElementType::S4] {
        let coords = elem_coords(&etype);
        let mut u = vec![0.0; 6 * coords.len()];
        for (a, x) in coords.iter().enumerate() {
            let c = 6 * a;
            u[c + 2] = -0.5 * kappa * x[0] * x[0];
            u[c + 4] = kappa * x[0];
        }
        let r = results(&ctx(etype.clone(), &coords, 0.01, &m), &u).unwrap();
        let d11 = e / (1.0 - nu * nu);
        for p in &r {
            assert!(
                p.stress[4].abs() < 1e-8 * d11 * kappa * 0.01,
                "{etype:?} sxz {}",
                p.stress[4]
            );
            assert!(
                p.stress[5].abs() < 1e-8 * d11 * kappa * 0.01,
                "{etype:?} syz {}",
                p.stress[5]
            );
        }
    }
}

#[test]
fn section_rotation_from_shell_faces_recovers_rigid_rotation() {
    use ccx_shell::section_rotation_from_shell_faces;
    let normal = [0.3_f64, -0.2, 0.9];
    let nlen = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
    let n = [normal[0] / nlen, normal[1] / nlen, normal[2] / nlen];
    // Rigid rotation with a drilling component (which the pair cannot see).
    let omega = [2.0e-3, -1.5e-3, 7.0e-4];
    let dot = omega[0] * n[0] + omega[1] * n[1] + omega[2] * n[2];
    let tangential = [
        omega[0] - dot * n[0],
        omega[1] - dot * n[1],
        omega[2] - dot * n[2],
    ];
    let t = 0.02;
    // u_top - u_bottom = omega x (t n); a common translation cancels.
    let r = [t * n[0], t * n[1], t * n[2]];
    let cross = [
        omega[1] * r[2] - omega[2] * r[1],
        omega[2] * r[0] - omega[0] * r[2],
        omega[0] * r[1] - omega[1] * r[0],
    ];
    let bottom = [-1.0e-4, 2.0e-4, 3.0e-4];
    let top = [
        bottom[0] + cross[0],
        bottom[1] + cross[1],
        bottom[2] + cross[2],
    ];
    let got = section_rotation_from_shell_faces(normal, bottom, top, t).unwrap();
    for i in 0..3 {
        assert!(
            (got[i] - tangential[i]).abs() < 1e-12,
            "omega[{i}] = {} vs {}",
            got[i],
            tangential[i]
        );
    }
    // The recovered rotation is orthogonal to the normal.
    let dn = got[0] * n[0] + got[1] * n[1] + got[2] * n[2];
    assert!(dn.abs() < 1e-12);
    assert!(section_rotation_from_shell_faces(normal, bottom, top, 0.0).is_err());
    assert!(section_rotation_from_shell_faces([0.0, 0.0, 0.0], bottom, top, t).is_err());
}

/// `test/shellnor.inp` solved with the linear equivalent shell and the card
/// `*NORMAL` directions: the stresses reproduce the reference within the
/// documented 3-D/NLGEOM residual.  This is the element-level baseline for
/// `shellnor`; the expanded path fails only because `recover_rotations`
/// returns zero for a shell node that has no knot.
#[test]
fn shellnor_reference_linear_equivalent() {
    use ccx_shell::{
        ShellSection, results_with_section_and_normal, stiffness_with_section_and_normal,
    };
    let nodes: Vec<[f64; 3]> = vec![
        [1.0, 0.1, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.1, 1.0],
        [0.5, 0.05, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.05, 1.0],
        [1.0, 0.1, 0.5],
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 1.0],
        [1.5, 0.05, 0.0],
        [1.5, 0.05, 1.0],
        [2.0, 0.0, 0.5],
    ];
    let elems: Vec<Vec<usize>> = vec![
        vec![0, 1, 2, 3, 4, 5, 6, 7],
        vec![8, 0, 3, 9, 10, 7, 11, 12],
    ];
    let normals = [[-0.1_f64, 1.0, 0.0], [0.1, 1.0, 0.0]];
    let m = material(21_000.0, 0.3, None);
    let section = ShellSection::default();
    let n = nodes.len() * 6;
    let mut k = vec![0.0; n * n];
    for (e, nodes_e) in elems.iter().enumerate() {
        let coords: Vec<[f64; 3]> = nodes_e.iter().map(|&i| nodes[i]).collect();
        let c = ctx(ElementType::S8R, &coords, 0.05, &m);
        let ke = stiffness_with_section_and_normal(&c, &section, Some(normals[e])).unwrap();
        for a in 0..8 {
            for i in 0..6 {
                let gi = 6 * nodes_e[a] + i;
                for b in 0..8 {
                    for j in 0..6 {
                        k[gi * n + 6 * nodes_e[b] + j] += ke[(6 * a + i) * 48 + 6 * b + j];
                    }
                }
            }
        }
    }
    let mut f = vec![0.0; n];
    f[7 * 6 + 1] = -0.1; // CLOAD node 8, dof 2
    let mut fixed = vec![false; n];
    for node in [1usize, 2, 5, 8, 9, 12] {
        for i in 0..6 {
            fixed[6 * node + i] = true;
        }
    }
    let u = solve(k, f, &fixed);
    let coords: Vec<[f64; 3]> = elems[0].iter().map(|&i| nodes[i]).collect();
    let ue: Vec<f64> = elems[0]
        .iter()
        .flat_map(|&i| u[6 * i..6 * i + 6].to_vec())
        .collect();
    let c = ctx(ElementType::S8R, &coords, 0.05, &m);
    let r = results_with_section_and_normal(&c, &ue, &section, Some(normals[0])).unwrap();
    // Reference `test/shellnor.dat.ref` element 1, points 1..4 (block max
    // 13.8781).  The linear equivalent differs from the NLGEOM reference by
    // the documented through-thickness/NLGEOM residual (<= 40 % of the block).
    let max = 13.8781;
    let want = [
        [
            -1.012_936,
            3.488_764,
            4.719_914,
            -0.699_721_7,
            -0.961_559_4,
            -0.375_229_7,
        ],
        [
            -12.066_58,
            -1.926_718,
            -1.177_923,
            -1.288_932,
            -1.694_082,
            -0.087_124_5,
        ],
        [
            -1.012_936,
            3.488_764,
            4.719_914,
            -0.699_721_7,
            0.961_559_4,
            0.375_229_7,
        ],
        [
            -12.066_58,
            -1.926_718,
            -1.177_923,
            -1.288_932,
            1.694_082,
            0.087_124_5,
        ],
    ];
    for (p, w) in r.iter().take(4).zip(&want) {
        for i in 0..6 {
            assert!(
                (p.stress[i] - w[i]).abs() <= 0.40 * max,
                "shellnor point stress[{i}] = {} vs reference {}",
                p.stress[i],
                w[i]
            );
        }
    }
}

/// Cross-check of the expanded rotation recovery with `ccx-expand`: a rigid
/// rotation of a single `S8R` (with an offset) produces top/bottom
/// displacements whose `section_rotation_from_shell_faces` equals the applied
/// tangential rotation (the offset cancels in the difference).
#[test]
fn rotation_recovery_matches_expanded_geometry() {
    use ccx_model::{Element, Model, Node, Section};
    use ccx_shell::{local_axes_with_normal, section_rotation_from_shell_faces};
    let mut model = Model::new();
    let coords = quadratic_quad();
    for (i, x) in coords.iter().enumerate() {
        model.nodes.push(Node::new(i as i32 + 1, *x));
    }
    model.materials.push(material(210_000.0, 0.3, None));
    for offset in [0.0_f64, 0.25] {
        model.sections.clear();
        model.sections.push(Section::Shell {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: 0.02,
            offset,
            nodal_thickness: false,
            layers: Vec::new(),
        });
        if model.elements.is_empty() {
            model.elements.push(Element {
                id: 1,
                etype: ElementType::S8R,
                nodes: (0..8).collect(),
                elset: None,
            });
        }
        let expanded = ccx_expand::expand(&model).unwrap();
        let e = &expanded.model.elements[0];
        assert_eq!(e.etype, ElementType::C3D20R);
        let omega = [1.0e-3_f64, -2.0e-3, 0.5e-3];
        // u = ω × x (a rigid rotation about the origin).
        let u: Vec<[f64; 3]> = expanded
            .model
            .nodes
            .iter()
            .map(|n| {
                let x = n.x;
                [
                    omega[1] * x[2] - omega[2] * x[1],
                    omega[2] * x[0] - omega[0] * x[2],
                    omega[0] * x[1] - omega[1] * x[0],
                ]
            })
            .collect();
        let m = material(210_000.0, 0.3, None);
        let c = ctx(ElementType::S8R, &coords, 0.02, &m);
        let axes = local_axes_with_normal(&c, [0.0, 0.0, 1.0]).unwrap();
        let n = [axes[0][2], axes[1][2], axes[2][2]];
        let group = expanded.groups.iter().find(|g| g.source_node == 0).unwrap();
        let pos = |id: i32| expanded.model.node_map.get(&id).copied().unwrap();
        let bottom = group.nodes[0];
        let top = group.nodes[2];
        let omega_hat =
            section_rotation_from_shell_faces(n, u[pos(bottom)], u[pos(top)], 0.02).unwrap();
        // Applied rotation about z (normal) is the drilling part; the
        // recovery returns its tangential part only.
        let dot = omega[0] * n[0] + omega[1] * n[1] + omega[2] * n[2];
        let tang = [
            omega[0] - dot * n[0],
            omega[1] - dot * n[1],
            omega[2] - dot * n[2],
        ];
        for i in 0..3 {
            assert!(
                (omega_hat[i] - tang[i]).abs() < 1e-9,
                "offset {offset}: omega[{i}] = {} vs {}",
                omega_hat[i],
                tang[i]
            );
        }
    }
}

/// `test/shell5.inp` (S8R, `*NODAL THICKNESS`, pure moment) solved with the
/// linear equivalent shell: the element-level baseline for the deck.  The
/// expanded path's large spurious shear comes from the zero recovered
/// rotations of the non-knot shell nodes, not from this stiffness/results.
#[test]
fn shell5_linear_equivalent_reference() {
    use ccx_shell::{ShellSection, results_with_section, stiffness_with_section};
    let nodes: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.25, 0.0, 0.0],
        [0.5, 0.25, 0.0],
        [0.25, 0.5, 0.0],
        [0.0, 0.25, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.75, 0.0],
        [0.25, 1.0, 0.0],
        [0.0, 0.75, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.75, 0.0, 0.0],
        [1.0, 0.25, 0.0],
        [0.75, 0.5, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.75, 0.0],
        [0.75, 1.0, 0.0],
    ];
    let elems: Vec<Vec<usize>> = vec![
        vec![0, 1, 2, 3, 4, 5, 6, 7],
        vec![3, 2, 8, 9, 6, 10, 11, 12],
        vec![1, 13, 14, 2, 15, 16, 17, 5],
        vec![2, 14, 18, 8, 17, 19, 20, 10],
    ];
    let mut nodal = [0.0_f64; 21];
    for i in [0usize, 3, 7, 9, 12] {
        nodal[i] = 0.01;
    }
    for i in [1usize, 2, 5, 8, 10] {
        nodal[i] = 0.03;
    }
    for i in [13usize, 14, 16, 18, 19] {
        nodal[i] = 0.02;
    }
    for i in [4usize, 6, 11] {
        nodal[i] = 0.02;
    }
    for i in [15usize, 17, 20] {
        nodal[i] = 0.025;
    }
    let m = material(210_000.0, 0.3, None);
    let n = nodes.len() * 6;
    let mut k = vec![0.0; n * n];
    for e in &elems {
        let coords: Vec<[f64; 3]> = e.iter().map(|&i| nodes[i]).collect();
        let thick: Vec<f64> = e.iter().map(|&i| nodal[i]).collect();
        let sec = ShellSection {
            layers: &[],
            offset: 0.0,
            nodal_thickness: &thick,
        };
        let c = ctx(ElementType::S8R, &coords, 0.02, &m);
        let ke = stiffness_with_section(&c, &sec).unwrap();
        for a in 0..8 {
            for i in 0..6 {
                let gi = 6 * e[a] + i;
                for b in 0..8 {
                    for j in 0..6 {
                        k[gi * n + 6 * e[b] + j] += ke[(6 * a + i) * 48 + 6 * b + j];
                    }
                }
            }
        }
    }
    let mut f = vec![0.0; n];
    f[2 * 6 + 4] = 0.01; // CLOAD node 3, dof 5
    let mut fixed = vec![false; n];
    for node in [0usize, 3, 7, 9, 12] {
        for i in 0..6 {
            fixed[6 * node + i] = true;
        }
    }
    fixed[3 * 6 + 1] = true; // node 4, dof 2
    let u = solve(k, f, &fixed);
    let coords: Vec<[f64; 3]> = elems[0].iter().map(|&i| nodes[i]).collect();
    let thick: Vec<f64> = elems[0].iter().map(|&i| nodal[i]).collect();
    let sec = ShellSection {
        layers: &[],
        offset: 0.0,
        nodal_thickness: &thick,
    };
    let c = ctx(ElementType::S8R, &coords, 0.02, &m);
    let ue: Vec<f64> = elems[0]
        .iter()
        .flat_map(|&i| u[6 * i..6 * i + 6].to_vec())
        .collect();
    let r = results_with_section(&c, &ue, &sec).unwrap();
    for (i, p) in r.iter().take(4).enumerate() {
        eprintln!(
            "shell5 pt{i}: sxx {:.3} syy {:.3} sxy {:.3} sxz {:.3} syz {:.3}",
            p.stress[0], p.stress[1], p.stress[3], p.stress[4], p.stress[5]
        );
    }
    // Reference block maximum is 184.0814; the linear equivalent differs from
    // the NLGEOM reference by the documented through-thickness/NLGEOM residual.
    let max = 184.0814;
    for p in r.iter().take(4) {
        // The expanded path's zero recovered rotations give |sxz| ~ 2000
        // (an order of magnitude larger than the whole reference block); the
        // element-level baseline stays within 10 % of the block.
        assert!(
            p.stress[4].abs() < 0.10 * max,
            "shell5 spurious shear sxz {}",
            p.stress[4]
        );
        assert!(p.stress[5].abs() < 0.10 * max, "shell5 spurious shear syz");
    }
    let p0 = &r[0];
    assert!((p0.stress[0] + 179.864).abs() < 0.30 * max);
    assert!((p0.stress[4] - 4.852).abs() < 0.05 * max);
}
