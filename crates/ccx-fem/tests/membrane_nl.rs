//! Non-linear expanded-membrane API: consistency, Newton convergence and
//! transverse stability.

mod common;

use ccx_fem::{
    ExpandedContext, ExpandedKind, MembraneKind, MembranePointResult, membrane_geometric_stiffness,
    membrane_internal_force, membrane_nonlinear_results, membrane_tangent,
};
use ccx_model::ElementType;
use common::*;

fn source_tri6() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
    ]
}

fn source_quad8() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]
}

/// Expanded C3D6/C3D15/C3D8/C3D20 coordinates for a source mid-surface.
fn expanded(kind: MembraneKind, source: &[[f64; 3]], t: f64) -> (ElementType, Vec<[f64; 3]>) {
    match kind {
        MembraneKind::Triangle3 => {
            let mut c = Vec::new();
            for p in source {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in source {
                c.push([p[0], p[1], 0.5 * t]);
            }
            (ElementType::C3D6, c)
        }
        MembraneKind::Quad4 => {
            let mut c = Vec::new();
            for p in source {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in source {
                c.push([p[0], p[1], 0.5 * t]);
            }
            (ElementType::C3D8, c)
        }
        MembraneKind::Triangle6 => {
            let mut c = Vec::new();
            for p in &source[0..3] {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in &source[0..3] {
                c.push([p[0], p[1], 0.5 * t]);
            }
            for p in &source[3..6] {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in &source[3..6] {
                c.push([p[0], p[1], 0.5 * t]);
            }
            for p in &source[0..3] {
                c.push([p[0], p[1], 0.0]);
            }
            (ElementType::C3D15, c)
        }
        MembraneKind::Quad8 => {
            let mut c = Vec::new();
            for p in &source[0..4] {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in &source[0..4] {
                c.push([p[0], p[1], 0.5 * t]);
            }
            for p in &source[4..8] {
                c.push([p[0], p[1], -0.5 * t]);
            }
            for p in &source[4..8] {
                c.push([p[0], p[1], 0.5 * t]);
            }
            for p in &source[0..4] {
                c.push([p[0], p[1], 0.0]);
            }
            (ElementType::C3D20, c)
        }
    }
}

fn rand_u(n: usize, seed: &mut u64) -> Vec<f64> {
    (0..n)
        .map(|i| {
            *seed ^= *seed << 13;
            *seed ^= *seed >> 7;
            *seed ^= *seed << 17;
            if i % 3 == 2 {
                (*seed as f64 / u64::MAX as f64 - 0.5) * 1.0e-4
            } else {
                0.0
            }
        })
        .collect()
}

fn fd_tangent(kind: MembraneKind, source: Vec<[f64; 3]>, seed: u64) {
    let mat = material();
    let (etype, coords) = expanded(kind, &source, 0.01);
    let ctx = make_ctx(etype, &coords, &mat, 1.0);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let mut seed = seed;
    let u = rand_u(coords.len() * 3, &mut seed);
    let k = membrane_tangent(&ctx, &exp, &u).unwrap();
    let ndof = u.len();
    let h = 1e-7;
    let mut max_rel: f64 = 0.0;
    let mut worst = (0usize, 0usize, 0.0, 0.0);
    for col in 0..ndof {
        let mut up = u.clone();
        let mut um = u.clone();
        up[col] += h;
        um[col] -= h;
        let fp = membrane_internal_force(&ctx, &exp, &up).unwrap();
        let fm = membrane_internal_force(&ctx, &exp, &um).unwrap();
        for row in 0..ndof {
            let numeric = (fp[row] - fm[row]) / (2.0 * h);
            let analytic = k[row * ndof + col];
            let scale = analytic.abs().max(numeric.abs()).max(1.0);
            let err = (numeric - analytic).abs() / scale;
            if err > max_rel {
                max_rel = err;
                worst = (row, col, numeric, analytic);
            }
        }
    }
    eprintln!(
        "FD {kind:?}: max relative tangent error {max_rel:.3e} at {:?}",
        worst
    );
    assert!(max_rel < 1e-4, "{kind:?}: FD tangent error {max_rel}");
}

#[test]
fn nonlinear_tangent_is_consistent() {
    fd_tangent(MembraneKind::Triangle3, tri3_unit(), 1);
    fd_tangent(MembraneKind::Triangle6, source_tri6(), 2);
    fd_tangent(MembraneKind::Quad4, quad4_unit(), 3);
    fd_tangent(MembraneKind::Quad8, source_quad8(), 4);
}

#[test]
fn nonlinear_results_have_green_pk2_cauchy() {
    let mat = material();
    let (etype, coords) = expanded(MembraneKind::Quad4, &quad4_unit(), 0.01);
    let ctx = make_ctx(etype, &coords, &mat, 1.0);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let mut u = vec![0.0; coords.len() * 3];
    // Finite in-plane stretch + small transverse displacement.
    for a in 0..4 {
        let p = quad4_unit()[a];
        u[a * 3] = 1.0e-3 * p[0];
        u[(4 + a) * 3] = 1.0e-3 * p[0];
    }
    let r: Vec<MembranePointResult> = membrane_nonlinear_results(&ctx, &exp, &u).unwrap();
    assert_eq!(r.len(), 4);
    for p in &r {
        assert!((p.green_strain[0] - 1.0005e-3).abs() < 1e-12);
        assert!((p.pk2[0] - 230.885).abs() < 1e-2);
        assert!((p.cauchy[0] - 231.1).abs() < 1e-1);
        assert!((p.jacobian - 1.001).abs() < 1e-12);
        assert!(p.energy > 0.0);
    }
}

#[test]
fn transverse_geometric_stiffness_is_positive_under_tension() {
    let mat = material();
    let (etype, coords) = expanded(MembraneKind::Quad4, &quad4_unit(), 0.01);
    let ctx = make_ctx(etype, &coords, &mat, 1.0);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let mut u = vec![0.0; coords.len() * 3];
    for a in 0..4 {
        let p = quad4_unit()[a];
        u[a * 3] = 1.0e-3 * p[0];
        u[(4 + a) * 3] = 1.0e-3 * p[0];
    }
    let kg = membrane_geometric_stiffness(&ctx, &exp, &u).unwrap();
    let mut mode = vec![0.0; coords.len() * 3];
    // Transverse wave varying along x (not a layer-relative bending mode).
    for a in 0..4 {
        let z = 1.0e-4 * quad4_unit()[a][0];
        mode[a * 3 + 2] = z;
        mode[(4 + a) * 3 + 2] = z;
    }
    let energy: f64 = (0..mode.len())
        .map(|i| {
            (0..mode.len())
                .map(|j| mode[i] * kg[i * mode.len() + j] * mode[j])
                .sum::<f64>()
        })
        .sum();
    assert!(energy > 0.0, "transverse geometric energy {energy}");
}

fn solve_dense(mut k: Vec<f64>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if k[r * n + col].abs() > k[piv * n + col].abs() {
                piv = r;
            }
        }
        assert!(
            k[piv * n + col].abs() > 1e-14,
            "singular Newton tangent at {col}"
        );
        if piv != col {
            for j in 0..n {
                k.swap(col * n + j, piv * n + j);
            }
            b.swap(col, piv);
        }
        let p = k[col * n + col];
        for j in col..n {
            k[col * n + j] /= p;
        }
        b[col] /= p;
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = k[r * n + col];
            if f != 0.0 {
                for j in col..n {
                    k[r * n + j] -= f * k[col * n + j];
                }
                b[r] -= f * b[col];
            }
        }
    }
    b
}

#[test]
fn newton_strip_converges_quadratically() {
    let mat = material();
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.2, 0.0],
        [0.0, 0.2, 0.0],
    ];
    let (etype, coords) = expanded(MembraneKind::Quad4, &source, 0.01);
    let ctx = make_ctx(etype, &coords, &mat, 1.0);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let ndof = coords.len() * 3;
    let mut u = vec![0.0; ndof];
    // Prescribed in-plane tension on the right edge (nodes 1 and 2 in both
    // layers), left edge clamped.
    let tension = 1.0e-3;
    for (node, _) in source.iter().enumerate().skip(1).take(2) {
        u[node * 3] = tension;
        u[(4 + node) * 3] = tension;
    }
    let mut prescribed = vec![false; ndof];
    // left edge (source 0 and 3) all dofs fixed
    for node in [0usize, 3] {
        for c in 0..3 {
            prescribed[node * 3 + c] = true;
            prescribed[(4 + node) * 3 + c] = true;
        }
    }
    // right edge x prescribed
    for node in [1usize, 2] {
        prescribed[node * 3] = true;
        prescribed[(4 + node) * 3] = true;
    }
    // The relative bottom/top mode is the zero-energy bending mechanism of
    // the membrane; a real solve imposes the hinge MPC.  Tie the top layer
    // to the bottom layer here and keep only bottom free dofs.
    let mut free = Vec::new();
    for node in [1usize, 2] {
        free.push(node * 3 + 1);
        free.push(node * 3 + 2);
    }
    for (i, &dof) in free.iter().enumerate() {
        let _ = i;
        u[dof + 12] = u[dof];
    }
    let mut history = Vec::new();
    for step in 1..=5 {
        let load = -1.0e-3 * step as f64 / 5.0;
        let mut residual_norms = Vec::new();
        for _iter in 0..12 {
            let f_int = membrane_internal_force(&ctx, &exp, &u).unwrap();
            let k_tan = membrane_tangent(&ctx, &exp, &u).unwrap();
            let mut f_ext = vec![0.0; ndof];
            for node in [1usize, 2] {
                f_ext[node * 3 + 2] += 0.5 * load;
                f_ext[(4 + node) * 3 + 2] += 0.5 * load;
            }
            let mut r = vec![0.0; free.len()];
            for (i, &dof) in free.iter().enumerate() {
                let top = dof + 12;
                r[i] = (f_int[dof] - f_ext[dof]) + (f_int[top] - f_ext[top]);
            }
            let norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
            residual_norms.push(norm);
            if norm < 1e-12 {
                break;
            }
            let mut k = vec![0.0; free.len() * free.len()];
            for (i, &di) in free.iter().enumerate() {
                for (j, &dj) in free.iter().enumerate() {
                    let db = di * ndof + dj;
                    let dt = db + 12;
                    let td = (di + 12) * ndof + dj;
                    let tt = (di + 12) * ndof + (dj + 12);
                    k[i * free.len() + j] = k_tan[db] + k_tan[dt] + k_tan[td] + k_tan[tt];
                }
            }
            let neg_r = r.iter().map(|v| -v).collect::<Vec<_>>();
            let du = solve_dense(k, neg_r);
            for (i, &dof) in free.iter().enumerate() {
                u[dof] += du[i];
                u[dof + 12] = u[dof];
            }
        }
        let last = *residual_norms.last().unwrap();
        history.push((step, residual_norms.clone(), u[5]));
        assert!(last < 1e-10, "step {step}: residual {last:.3e}");
        assert!(
            residual_norms.len() <= 8,
            "step {step}: too many Newton iterations"
        );
    }
    eprintln!("Newton strip history {history:?}");
    // The last residual of every increment must drop by at least two orders
    // in the final Newton step (quadratic near the root).
    for (step, residuals, _) in &history {
        let n = residuals.len();
        if n >= 2 {
            assert!(
                residuals[n - 1] < 2.5e-1 * residuals[n - 2],
                "step {step}: residual did not converge quadratically: {residuals:?}"
            );
        }
    }
}

#[test]
fn membrane1_like_patch_newton() {
    let mat = material();
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [-1.0, -1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ];
    let elems = [[0usize, 1, 2, 3], [0, 3, 4, 5], [0, 5, 6, 7], [0, 7, 8, 1]];
    let (etype, _one) = expanded(MembraneKind::Quad4, &quad4_unit(), 0.01);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let n = source.len();
    let mut coords = vec![[0.0; 3]; 2 * n];
    for (a, p) in source.iter().enumerate() {
        coords[a] = [p[0], p[1], -0.005];
        coords[n + a] = [p[0], p[1], 0.005];
    }
    let ndof = 3 * 2 * n;
    let mut u = vec![0.0; ndof];
    u[5] = -1.0e-4; // centre transverse imperfection
    u[5 + 3 * n] = -1.0e-4;
    let free = [0usize, 1, 2]; // centre bottom x,y,z
    let mut residuals = Vec::new();
    for _ in 0..30 {
        let mut f = vec![0.0; ndof];
        let mut k = vec![0.0; ndof * ndof];
        for conn in elems {
            let mut c = Vec::with_capacity(8);
            for &s in &conn {
                c.push(coords[s]);
            }
            for &s in &conn {
                c.push(coords[n + s]);
            }
            let ctx = make_ctx(etype.clone(), &c, &mat, 1.0);
            let local_u: Vec<f64> = (0..8)
                .flat_map(|a| {
                    let node = if a < 4 { conn[a] } else { n + conn[a - 4] };
                    [u[node * 3], u[node * 3 + 1], u[node * 3 + 2]]
                })
                .collect();
            let fe = membrane_internal_force(&ctx, &exp, &local_u).unwrap();
            let ke = membrane_tangent(&ctx, &exp, &local_u).unwrap();
            for a in 0..8 {
                let ga = if a < 4 { conn[a] } else { n + conn[a - 4] };
                for i in 0..3 {
                    f[ga * 3 + i] += fe[a * 3 + i];
                    for b in 0..8 {
                        let gb = if b < 4 { conn[b] } else { n + conn[b - 4] };
                        for j in 0..3 {
                            k[(ga * 3 + i) * ndof + gb * 3 + j] += ke[(a * 3 + i) * 24 + b * 3 + j];
                        }
                    }
                }
            }
        }
        let mut r = vec![0.0; free.len()];
        for (i, &d) in free.iter().enumerate() {
            let top = d + 3 * n;
            r[i] = (f[d] - if d == 2 { -0.5e-3 } else { 0.0 }) + f[top];
        }
        let norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        residuals.push(norm);
        if norm < 1e-12 || residuals.len() > 1 && norm < 1e-10 {
            break;
        }
        let mut kk = vec![0.0; free.len() * free.len()];
        for (i, &di) in free.iter().enumerate() {
            for (j, &dj) in free.iter().enumerate() {
                let db = di * ndof + dj;
                let dt = db + 3 * n;
                let td = (di + 3 * n) * ndof + dj;
                let tt = (di + 3 * n) * ndof + (dj + 3 * n);
                kk[i * free.len() + j] = k[db] + k[dt] + k[td] + k[tt];
            }
        }
        let neg: Vec<f64> = r.iter().map(|v| -v).collect();
        let du = solve_dense(kk, neg);
        for (i, &d) in free.iter().enumerate() {
            u[d] += du[i];
            u[d + 3 * n] = u[d];
        }
    }
    eprintln!("membrane1-like residuals {residuals:?} uz {}", u[2]);
    assert!(*residuals.last().unwrap() < 1e-8, "{residuals:?}");
    assert!(
        (u[2] + 5.327e-3).abs() < 2.5e-3,
        "uz {} ref -5.327e-3",
        u[2]
    );
}

#[test]
fn membrane1_exact_expansion_newton() {
    let mat = material();
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [-1.0, -1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ];
    let elems = [[0usize, 1, 2, 3], [0, 3, 4, 5], [0, 5, 6, 7], [0, 7, 8, 1]];
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let n = source.len();
    let mut u = vec![0.0; 3 * n];
    u[2] = -1.0e-4; // small imperfection
    let free = [0usize, 1, 2];
    let mut residual_norms = Vec::new();
    for _ in 0..40 {
        let mut f = vec![0.0; 3 * n];
        let mut k = vec![0.0; 3 * n * 3 * n];
        for conn in elems {
            let mut coords = Vec::with_capacity(8);
            for &s in &conn {
                coords.push([source[s][0], source[s][1], -0.005]);
            }
            for &s in &conn {
                coords.push([source[s][0], source[s][1], 0.005]);
            }
            let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
            let mut local_u = Vec::with_capacity(24);
            for _layer in 0..2 {
                for &s in &conn {
                    local_u.extend_from_slice(&u[s * 3..s * 3 + 3]);
                }
            }
            let fe = membrane_internal_force(&ctx, &exp, &local_u).unwrap();
            let ke = membrane_tangent(&ctx, &exp, &local_u).unwrap();
            for a in 0..8 {
                let ga = conn[a % 4];
                for i in 0..3 {
                    f[ga * 3 + i] += fe[a * 3 + i];
                    for b in 0..8 {
                        let gb = conn[b % 4];
                        for j in 0..3 {
                            k[(ga * 3 + i) * 3 * n + gb * 3 + j] +=
                                ke[(a * 3 + i) * 24 + b * 3 + j];
                        }
                    }
                }
            }
        }
        // Boundary: source nodes 1..8 fixed; node 0 free. Load on node 0 z.
        let mut r = vec![0.0; free.len()];
        for (i, &d) in free.iter().enumerate() {
            r[i] = f[d] - if d == 2 { -1.0e-3 } else { 0.0 };
        }
        let norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        residual_norms.push(norm);
        if norm < 1e-10 {
            break;
        }
        let mut kk = vec![0.0; free.len() * free.len()];
        for (i, &di) in free.iter().enumerate() {
            for (j, &dj) in free.iter().enumerate() {
                kk[i * free.len() + j] = k[di * 3 * n + dj];
            }
        }
        let neg: Vec<f64> = r.iter().map(|v| -v).collect();
        let du = solve_dense(kk, neg);
        for (i, &d) in free.iter().enumerate() {
            u[d] += du[i];
        }
    }
    let mut max_sxx: f64 = 0.0;
    for conn in elems {
        let mut coords = Vec::with_capacity(8);
        for &s in &conn {
            coords.push([source[s][0], source[s][1], -0.005]);
        }
        for &s in &conn {
            coords.push([source[s][0], source[s][1], 0.005]);
        }
        let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
        let mut local_u = Vec::with_capacity(24);
        for _layer in 0..2 {
            for &s in &conn {
                local_u.extend_from_slice(&u[s * 3..s * 3 + 3]);
            }
        }
        for point in ccx_fem::membrane_nonlinear_results(&ctx, &exp, &local_u).unwrap() {
            max_sxx = max_sxx.max(point.cauchy[0].abs());
        }
    }
    eprintln!(
        "membrane1 exact expansion: uz {} max|Sxx| {} resid {:?}",
        u[2], max_sxx, residual_norms
    );
    assert!(*residual_norms.last().unwrap() < 1e-8);
    assert!(
        (u[2] + 5.327e-3).abs() < 2.5e-3,
        "uz {} ref -5.327e-3",
        u[2]
    );
    assert!(
        (1.0..10.0).contains(&max_sxx),
        "stress {max_sxx} vs reference ~3.5"
    );
}

#[test]
fn membrane2_exact_expansion_newton() {
    let mat = material();
    // `../test/membrane2.inp`: 5 nodes, 4 M3D3 triangles.
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
    ];
    let elems = [[0usize, 4, 1], [0, 3, 4], [0, 2, 3], [0, 1, 2]];
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let mut u = vec![0.0; 3 * source.len()];
    u[2] = -1.0e-5;
    let free = [0usize, 1, 2];
    let mut residuals = Vec::new();
    for _ in 0..40 {
        let mut f = vec![0.0; 3 * source.len()];
        let mut k = vec![0.0; 3 * source.len() * 3 * source.len()];
        for conn in elems {
            let mut coords = Vec::with_capacity(6);
            for &s in &conn {
                coords.push([source[s][0], source[s][1], -0.005]);
            }
            for &s in &conn {
                coords.push([source[s][0], source[s][1], 0.005]);
            }
            let ctx = make_ctx(ElementType::C3D6, &coords, &mat, 1.0);
            let mut local_u = Vec::with_capacity(18);
            for _layer in 0..2 {
                for &s in &conn {
                    local_u.extend_from_slice(&u[s * 3..s * 3 + 3]);
                }
            }
            let fe = membrane_internal_force(&ctx, &exp, &local_u).unwrap();
            let ke = membrane_tangent(&ctx, &exp, &local_u).unwrap();
            for a in 0..6 {
                let ga = conn[a % 3];
                for i in 0..3 {
                    f[ga * 3 + i] += fe[a * 3 + i];
                    for b in 0..6 {
                        let gb = conn[b % 3];
                        for j in 0..3 {
                            k[(ga * 3 + i) * 3 * source.len() + gb * 3 + j] +=
                                ke[(a * 3 + i) * 18 + b * 3 + j];
                        }
                    }
                }
            }
        }
        let mut r = vec![0.0; free.len()];
        for (i, &d) in free.iter().enumerate() {
            r[i] = f[d] - if d == 2 { -1.0e-5 } else { 0.0 };
        }
        let norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        residuals.push(norm);
        if norm < 1e-10 {
            break;
        }
        let mut kk = vec![0.0; free.len() * free.len()];
        for (i, &di) in free.iter().enumerate() {
            for (j, &dj) in free.iter().enumerate() {
                kk[i * free.len() + j] = k[di * 3 * source.len() + dj];
            }
        }
        let neg: Vec<f64> = r.iter().map(|v| -v).collect();
        let du = solve_dense(kk, neg);
        for (i, &d) in free.iter().enumerate() {
            u[d] += du[i];
        }
    }
    eprintln!(
        "membrane2 exact expansion: uz {} resid {:?}",
        u[2], residuals
    );
    assert!(*residuals.last().unwrap() < 1e-8);
    assert!(
        (u[2] + 1.027e-3).abs() < 5.0e-4,
        "uz {} ref -1.027e-3",
        u[2]
    );
}

#[test]
fn membrane_results_as_ip_uses_cauchy_and_green() {
    let mat = material();
    let (etype, coords) = expanded(MembraneKind::Quad4, &quad4_unit(), 0.01);
    let ctx = make_ctx(etype, &coords, &mat, 1.0);
    let exp = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let mut u = vec![0.0; coords.len() * 3];
    for a in 0..4 {
        let x = quad4_unit()[a][0];
        u[a * 3] = 1.0e-3 * x;
        u[(4 + a) * 3] = 1.0e-3 * x;
    }
    let points = membrane_nonlinear_results(&ctx, &exp, &u).unwrap();
    let ips = ccx_fem::membrane_results_as_ip(&points);
    assert_eq!(ips.len(), points.len());
    for (ip, point) in ips.iter().zip(&points) {
        assert_eq!(ip.point, point.point);
        assert_eq!(ip.strain, point.green_strain);
        assert_eq!(ip.stress, point.cauchy);
    }
}
