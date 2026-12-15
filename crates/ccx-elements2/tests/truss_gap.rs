//! Integration tests for `T3D3` and `GAPUNI`.

mod common;

use ccx_elements2::{
    ElemError, GapUniContext, gap_opening, gap_response, gap_stiffness, gap_tangent,
    truss3_stiffness,
};
use ccx_fem::quadrature;
use ccx_fem::shape::line_shape;
use common::rel_err;

// ---------------------------------------------------------------------------
// T3D3: analytic bar with a distributed axial load
// ---------------------------------------------------------------------------

/// Consistent nodal loads of an axial line load `q(x)` on one T3D3 element.
///
/// `q` is evaluated at the physical abscissa. The returned vector is in the
/// element order `[end1, end2, midside]`; `nodes` is the connectivity in
/// CalculiX order `[end1, midside, end2]`.
fn consistent_load(x0: f64, h: f64, q: impl Fn(f64) -> f64) -> [f64; 3] {
    let mut f = [0.0; 3];
    for g in quadrature::line(3) {
        let u = g.point[0];
        let x = x0 + 0.5 * h * (u + 1.0);
        let (n_ref, _) = line_shape(3, u);
        let w = 0.5 * h * g.weight * q(x);
        f[0] += w * n_ref[0];
        f[1] += w * n_ref[1];
        f[2] += w * n_ref[2];
    }
    f
}

fn bar_solution(e: f64, area: f64, len: f64, q0: f64, n: usize) -> (Vec<f64>, Vec<[f64; 3]>) {
    let h = len / n as f64;
    let nnodes = 2 * n + 1;
    let mut coords = Vec::with_capacity(nnodes);
    for i in 0..nnodes {
        coords.push([0.5 * h * i as f64, 0.0, 0.0]);
    }
    let mut k = vec![0.0; 9 * nnodes * nnodes];
    let mut f = vec![0.0; 3 * nnodes];
    for el in 0..n {
        let conn = [2 * el, 2 * el + 1, 2 * el + 2];
        let local = [coords[conn[0]], coords[conn[1]], coords[conn[2]]];
        let ke = truss3_stiffness(&local, area, e).unwrap();
        for i in 0..9 {
            let gi = conn[i / 3] * 3 + i % 3;
            f[gi] += 0.0;
            for j in 0..9 {
                let gj = conn[j / 3] * 3 + j % 3;
                k[gi * 3 * nnodes + gj] += ke[i * 9 + j];
            }
        }
        let le = consistent_load(0.5 * h * (2 * el) as f64, h, |x| q0 * (1.0 - x / len));
        // le is [end1, end2, midside] and conn is [end1, midside, end2].
        f[3 * conn[0]] += le[0];
        f[3 * conn[2]] += le[1];
        f[3 * conn[1]] += le[2];
    }
    // Constraints: all y/z dofs, and x of the first node.
    let ndof = 3 * nnodes;
    for a in 0..nnodes {
        for comp in [1usize, 2] {
            let dof = 3 * a + comp;
            for j in 0..ndof {
                k[dof * ndof + j] = 0.0;
                k[j * ndof + dof] = 0.0;
            }
            k[dof * ndof + dof] = 1.0;
            f[dof] = 0.0;
        }
    }
    let dof = 0;
    for j in 0..ndof {
        k[dof * ndof + j] = 0.0;
        k[j * ndof + dof] = 0.0;
    }
    k[dof * ndof + dof] = 1.0;
    f[dof] = 0.0;
    (common::solve(&k, &f, ndof), coords)
}

#[test]
fn truss3_distributed_load_and_convergence() {
    let (e, area, len) = (70_000.0, 0.01, 2.0);
    let q0 = 5.0;
    let tip = q0 * len * len / (6.0 * e * area);
    let max_exact = q0 * len / (2.0 * area); // N(0)/A
    let mut disp_errors = Vec::new();
    let mut stress_errors = Vec::new();
    for n in [1usize, 2, 4, 8] {
        let (u, coords) = bar_solution(e, area, len, q0, n);
        let nnodes = coords.len();
        let utip = u[3 * (nnodes - 1)];
        disp_errors.push(rel_err(utip, tip));

        // Pointwise stress at the element Gauss points.
        let mut worst = 0.0_f64;
        for el in 0..n {
            let x1 = coords[2 * el][0];
            let x2 = coords[2 * el + 2][0];
            let h = x2 - x1;
            let u1 = u[3 * (2 * el)];
            let um = u[3 * (2 * el + 1)];
            let u2 = u[3 * (2 * el + 2)];
            for g in quadrature::line(3) {
                let xi = g.point[0];
                let (_, d_ref) = line_shape(3, xi);
                // d_ref order [end1, end2, mid].
                let dh = (d_ref[0] * u1 + d_ref[1] * u2 + d_ref[2] * um) / (0.5 * h);
                let stress = e * dh;
                let x = x1 + 0.5 * h * (xi + 1.0);
                let exact = q0 * (len - x) * (len - x) / (2.0 * len * area);
                worst = worst.max((stress - exact).abs() / max_exact);
            }
        }
        stress_errors.push(worst);
    }
    // The nodal displacements are reproduced exactly by the quadratic bar
    // for this load (they are superconvergent); only round-off remains.
    for e in &disp_errors {
        assert!(*e < 1e-12, "tip error {:e} (all: {disp_errors:?})", e);
    }
    // The pointwise stress converges in the L_infinity norm.
    for w in stress_errors.windows(2) {
        assert!(
            w[1] <= w[0] * 1.000001,
            "stress errors are not decreasing: {stress_errors:?}"
        );
    }
    assert!(
        stress_errors[stress_errors.len() - 1] < 5e-3,
        "stress error {:e}",
        stress_errors[stress_errors.len() - 1]
    );
    assert!(
        stress_errors[0] > stress_errors[stress_errors.len() - 1],
        "no convergence: {stress_errors:?}"
    );
}

#[test]
fn truss3_rigid_rotation_and_symmetry() {
    // A straight bar rotated in space: a rigid rotation produces no force.
    let coords = [[1.0, 2.0, -1.0], [1.7, 2.4, -1.4], [2.4, 2.8, -1.8]];
    let k = truss3_stiffness(&coords, 0.5, 1000.0).unwrap();
    let axis = [0.0, 0.0, 1.0];
    let c = [1.5, 2.5, -1.5];
    let mut u = vec![0.0; 9];
    for a in 0..3 {
        let r = [
            coords[a][0] - c[0],
            coords[a][1] - c[1],
            coords[a][2] - c[2],
        ];
        u[3 * a] = axis[1] * r[2] - axis[2] * r[1];
        u[3 * a + 1] = axis[2] * r[0] - axis[0] * r[2];
        u[3 * a + 2] = axis[0] * r[1] - axis[1] * r[0];
    }
    let ku = common::matvec(&k, &u, 9);
    let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for v in ku {
        assert!(v.abs() < 1e-9 * scale, "rigid rotation: {v}");
    }
    for i in 0..9 {
        for j in 0..9 {
            assert!((k[i * 9 + j] - k[j * 9 + i]).abs() < 1e-9 * scale);
        }
    }
    // Degenerate: midside node placed so that dx/dxi <= 0.
    let bad = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    assert!(matches!(
        truss3_stiffness(&bad, 1.0, 1.0),
        Err(ElemError::Degenerate(_))
    ));
}

// ---------------------------------------------------------------------------
// GAPUNI
// ---------------------------------------------------------------------------

fn gap(coords: &[[f64; 3]]) -> GapUniContext<'_> {
    GapUniContext {
        coords,
        clearance: 0.5,
        direction: [0.0, 1.0, 0.0],
        stiffness: 1.0e6,
        force_at_infinity: 1.0e-3,
    }
}

#[test]
fn gap_closed_stiffness_matrix() {
    let coords = [[0.0; 3], [0.0, 1.0, 0.0]];
    let k = gap_stiffness(&coords, 1.0e6, [0.0, 3.0, 0.0]).unwrap();
    // Normalised direction, block structure and symmetry.
    for i in 0..6 {
        for j in 0..6 {
            assert!((k[i * 6 + j] - k[j * 6 + i]).abs() < 1e-9);
        }
    }
    assert!(rel_err(k[7], 1.0e6) < 1e-15);
    assert!(rel_err(k[10], -1.0e6) < 1e-15);
    // Force for a relative displacement du along n:
    // f = K u -> node 1 sees +k*du, node 2 sees -k*du.
    let mut u = [0.0; 6];
    u[4] = 0.01; // node 2 moves +n by 0.01
    let f = common::matvec(&k, &u, 6);
    assert!(rel_err(f[1], -1.0e4) < 1e-12);
    assert!(rel_err(f[4], 1.0e4) < 1e-12);
}

#[test]
fn gap_opening_closing() {
    let coords = [[0.0; 3], [0.0, 1.0, 0.0]];
    let ctx = gap(&coords);
    // Closing by 0.7: overclosure = 0.2 -> strong compression.
    let mut u = [0.0; 6];
    u[4] = -0.7;
    let opening = gap_opening(&ctx, &u).unwrap();
    assert!((opening + 0.2).abs() < 1e-12);
    let (force, tangent) = gap_tangent(&ctx, &u).unwrap();
    // Node 1 is pushed along +n (away from node 2), node 2 along -n.
    assert!(force[1] > 1.0e5);
    assert!(force[4] < -1.0e5);
    assert!(tangent[7] > 0.9e6);
    assert!(tangent[10] < -0.9e6);
    // Force and tangent are consistent with a finite difference.
    let h = 1e-7;
    let mut up = u;
    up[4] += h;
    let (fp, _) = gap_tangent(&ctx, &up).unwrap();
    for i in [1usize, 4] {
        let fd = (fp[i] - force[i]) / h;
        let ana = (0..6)
            .map(|j| tangent[i * 6 + j] * (if j == 4 { 1.0 } else { 0.0 }))
            .sum::<f64>();
        assert!((fd - ana).abs() < 1e-3 * ana.abs(), "fd {fd} vs {ana}");
    }
    // Opening by 0.3: overclosure = -0.8 -> practically no force.
    let mut u = [0.0; 6];
    u[4] = 0.3;
    let (force, tangent) = gap_tangent(&ctx, &u).unwrap();
    assert!(force[1].abs() < 1.1e-3, "open-gap force {}", force[1]);
    assert!(force[4].abs() < 1.1e-3);
    assert!(tangent[7] < 1.0, "open-gap tangent {}", tangent[7]);
    // Contact point: opening 0 -> zero force, tangent k/2.
    let mut u = [0.0; 6];
    u[4] = -ctx.clearance;
    assert!(gap_opening(&ctx, &u).unwrap().abs() < 1e-15);
    let (force, tangent) = gap_tangent(&ctx, &u).unwrap();
    assert!(force[1].abs() < 1e-15);
    assert!(rel_err(tangent[7], 0.5e6) < 1e-12);
    // The closed-gap stiffness is the large-overclosure limit of the
    // smooth tangent.
    let r = gap_response(1.0e3, ctx.stiffness, ctx.force_at_infinity).unwrap();
    assert!(rel_err(r.tangent, 1.0e6) < 1e-6);
}

#[test]
fn gap_errors() {
    let coords = [[0.0; 3], [0.0, 1.0, 0.0]];
    assert!(matches!(
        gap_stiffness(&coords[..1], 1.0, [0.0, 1.0, 0.0]),
        Err(ElemError::NodeCount { .. })
    ));
    assert!(matches!(
        gap_stiffness(&coords, 0.0, [0.0, 1.0, 0.0]),
        Err(ElemError::InvalidStiffness { .. })
    ));
    assert!(matches!(
        gap_stiffness(&coords, 1.0, [0.0, 0.0, 0.0]),
        Err(ElemError::InvalidDirection)
    ));
    let mut ctx = gap(&coords);
    ctx.stiffness = -1.0;
    assert!(matches!(
        gap_tangent(&ctx, &[0.0; 6]),
        Err(ElemError::InvalidStiffness { .. })
    ));
    let mut ctx = gap(&coords);
    ctx.force_at_infinity = 0.0;
    assert!(matches!(
        gap_tangent(&ctx, &[0.0; 6]),
        Err(ElemError::InvalidGapSmoothing { .. })
    ));
    let ctx = gap(&coords);
    assert!(matches!(
        gap_tangent(&ctx, &[0.0; 3]),
        Err(ElemError::DisplacementLength { .. })
    ));
    assert!(matches!(
        gap_response(0.0, -1.0, 1e-3),
        Err(ElemError::InvalidStiffness { .. })
    ));
    // `gap_direction` normalises and rejects a zero vector.
    let n = ccx_elements2::gap_direction([0.0, 2.0, 0.0]).unwrap();
    assert!((n[1] - 1.0).abs() < 1e-15);
    assert!(ccx_elements2::gap_direction([0.0, 0.0, 0.0]).is_err());
}
