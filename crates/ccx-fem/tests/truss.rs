//! Truss elements: axial stiffness `EA/L`, axial stress and mass.

mod common;

use ccx_fem::element_results;
use ccx_model::ElementType;
use common::*;

fn axial_stiffness(e: f64, a: f64, l: f64) -> f64 {
    e * a / l
}

#[test]
fn bar_along_x_3d() {
    let mat = material();
    let coords = [[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]];
    let area = 2.0;
    let ctx = make_ctx(ElementType::T3D2, &coords, &mat, area);
    let k = ccx_fem::element_stiffness(&ctx).unwrap();
    let s = axial_stiffness(210_000.0, area, 5.0);
    assert_eq!(k.len(), 36);
    let expected = [
        [s, 0.0, 0.0, -s, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [-s, 0.0, 0.0, s, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    ];
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (k[i * 6 + j] - expected[i][j]).abs() <= 1e-10 * s,
                "K({i},{j})"
            );
        }
    }
    check_stiffness_properties(&k, 6, &rotation_u_3d(&coords));

    // Axial stress at the 8 Gauss points of the C3D8I expansion
    // (`printoutint.f`): eps = 1e-3 and a constant uniaxial state.
    let delta = 1.0e-3 * 5.0;
    let u = [0.0, 0.0, 0.0, delta, 0.0, 0.0];
    let res = element_results(&ctx, &u).unwrap();
    assert_eq!(res.len(), 8);
    let g = 1.0 / 3.0_f64.sqrt();
    for r in &res {
        // Points span the square cross-section of side sqrt(area) around
        // the bar axis (here x); the expanded element is centred at 2.5.
        assert!((r.point[0] - 2.5).abs() <= 0.5 * 5.0 * g + 1e-12);
        assert!((r.point[1].abs() - 0.5 * area.sqrt() * g).abs() < 1e-12);
        assert!((r.point[2].abs() - 0.5 * area.sqrt() * g).abs() < 1e-12);
        assert!((r.strain[0] - 1.0e-3).abs() < 1e-14);
        assert!((r.stress[0] - 210.0).abs() < 1e-10);
        for c in 1..6 {
            assert_eq!(r.stress[c], 0.0);
            assert_eq!(r.strain[c], 0.0);
        }
        assert!((r.energy - 0.5 * 210.0 * 1.0e-3).abs() < 1e-12);
    }
}

fn rotation_u_3d(coords: &[[f64; 3]]) -> Vec<f64> {
    let omega = [0.3, -0.5, 0.8];
    let trans = [1.0, -2.0, 0.5];
    coords
        .iter()
        .flat_map(|x| {
            [
                trans[0] + omega[1] * x[2] - omega[2] * x[1],
                trans[1] + omega[2] * x[0] - omega[0] * x[2],
                trans[2] + omega[0] * x[1] - omega[1] * x[0],
            ]
        })
        .collect()
}

#[test]
fn bar_in_plane_2d() {
    let mat = material();
    let coords = [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    let area = 1.3;
    let ctx = make_ctx(ElementType::T2D2, &coords, &mat, area);
    let k = ccx_fem::element_stiffness(&ctx).unwrap();
    let s = axial_stiffness(210_000.0, area, 5.0);
    let n = [0.6, 0.8];
    let expected = [
        [n[0] * n[0], n[0] * n[1], -n[0] * n[0], -n[0] * n[1]],
        [n[0] * n[1], n[1] * n[1], -n[0] * n[1], -n[1] * n[1]],
        [-n[0] * n[0], -n[0] * n[1], n[0] * n[0], n[0] * n[1]],
        [-n[0] * n[1], -n[1] * n[1], n[0] * n[1], n[1] * n[1]],
    ];
    for i in 0..4 {
        for j in 0..4 {
            assert!(
                (k[i * 4 + j] - s * expected[i][j]).abs() <= 1e-10 * s,
                "K({i},{j})"
            );
        }
    }
    check_stiffness_properties(&k, 4, &[0.0, 0.0, -0.8 * 4.0, 0.8 * 3.0]);

    // Axial extension along the bar direction.
    let eps = 2.0e-3;
    let u = [0.0, 0.0, eps * 5.0 * n[0], eps * 5.0 * n[1]];
    let res = element_results(&ctx, &u).unwrap();
    let r = &res[0];
    assert!((r.strain[0] - eps * n[0] * n[0]).abs() < 1e-15);
    assert!((r.strain[1] - eps * n[1] * n[1]).abs() < 1e-15);
    assert!((r.strain[3] - eps * n[0] * n[1]).abs() < 1e-15);
    assert!((r.stress[0] - eps * 210_000.0 * 0.36).abs() < 1e-9);
    assert!((r.stress[3] - eps * 210_000.0 * 0.48).abs() < 1e-9);
}

#[test]
fn bar_in_3d_space_axial_stress_tensor() {
    let mat = material();
    let l = 2.0_f64.sqrt();
    let coords = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
    let area = 0.7;
    let ctx = make_ctx(ElementType::T3D2, &coords, &mat, area);
    let eps = 5.0e-4;
    let n = [1.0 / l, 1.0 / l, 0.0];
    let u = [0.0, 0.0, 0.0, eps * l * n[0], eps * l * n[1], 0.0];
    let res = element_results(&ctx, &u).unwrap();
    let r = &res[0];
    let sigma = 210_000.0 * eps;
    assert!((r.stress[0] - sigma / 2.0).abs() < 1e-9);
    assert!((r.stress[1] - sigma / 2.0).abs() < 1e-9);
    assert!(r.stress[2].abs() < 1e-12);
    assert!((r.stress[3] - sigma / 2.0).abs() < 1e-9);
    assert!(r.stress[4].abs() < 1e-12);
    assert!(r.stress[5].abs() < 1e-12);
    // Trace equals the axial stress.
    assert!((r.stress[0] + r.stress[1] + r.stress[2] - sigma).abs() < 1e-9);
}
