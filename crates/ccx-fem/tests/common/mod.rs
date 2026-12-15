//! Shared helpers for the `ccx-fem` integration tests.
#![allow(dead_code)]

use ccx_fem::ElementContext;
use ccx_model::{Elastic, ElasticType, ElementType, Material};

/// A linear-elastic steel-like material (unit-agnostic).
pub fn material() -> Material {
    Material {
        name: "STEEL".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        density: Some(7.8e-9),
        ..Material::default()
    }
}

pub fn make_ctx<'a>(
    etype: ElementType,
    coords: &'a [[f64; 3]],
    material: &'a Material,
    thickness: f64,
) -> ElementContext<'a> {
    ElementContext {
        etype,
        coords,
        material,
        thickness,
        orientation: None,
    }
}

// --- element coordinate builders (CalculiX node order) ---------------------

/// Unit cube, C3D8 order.
pub fn hex8_cube() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

/// Unit cube, C3D20 order.
pub fn hex20_cube() -> Vec<[f64; 3]> {
    let mut c = hex8_cube();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 0.5, 1.0],
        [0.5, 1.0, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [1.0, 1.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

/// Unit tetrahedron (volume 1/6), C3D4 order.
pub fn tet4_unit() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
}

/// Unit tetrahedron, C3D10 order.
pub fn tet10_unit() -> Vec<[f64; 3]> {
    let mut c = tet4_unit();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ]);
    c
}

/// Unit wedge (bottom triangle z=0, top z=1; volume 1/2), C3D6 order.
pub fn wedge6_unit() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

/// Unit wedge, C3D15 order.
pub fn wedge15_unit() -> Vec<[f64; 3]> {
    let mut c = wedge6_unit();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [0.5, 0.5, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

/// Unit square, quad4 order.
pub fn quad4_unit() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
}

/// Unit square, quad8 order.
pub fn quad8_unit() -> Vec<[f64; 3]> {
    let mut c = quad4_unit();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]);
    c
}

/// A distorted (non-parallelogram) 4-node quadrilateral, quad4 order.
pub fn quad4_distorted() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.1, 0.05, 0.0],
        [1.0, 1.2, 0.0],
        [-0.1, 0.9, 0.0],
    ]
}

/// A distorted 8-node quadrilateral (midside nodes at corner midpoints).
pub fn quad8_distorted() -> Vec<[f64; 3]> {
    let c = quad4_distorted();
    let mid = |a: usize, b: usize| [0.5 * (c[a][0] + c[b][0]), 0.5 * (c[a][1] + c[b][1]), 0.0];
    vec![
        c[0],
        c[1],
        c[2],
        c[3],
        mid(0, 1),
        mid(1, 2),
        mid(2, 3),
        mid(3, 0),
    ]
}

/// Unit right triangle (area 1/2), tri3 order.
pub fn tri3_unit() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

/// Unit right triangle, tri6 order.
pub fn tri6_unit() -> Vec<[f64; 3]> {
    let mut c = tri3_unit();
    c.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
    c
}

/// A deliberately distorted hexahedron (still positively oriented), C3D8.
pub fn hex8_distorted() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.1, 0.05, -0.02],
        [1.0, 1.2, 0.1],
        [-0.1, 0.9, 0.05],
        [0.05, -0.05, 1.05],
        [1.2, 0.0, 0.95],
        [1.05, 1.1, 1.15],
        [0.0, 1.0, 1.0],
    ]
}

/// Displacement field `u_i = sum_j A[i][j] * x_j` (node-major / dof-minor).
pub fn affine_u(coords: &[[f64; 3]], a: [[f64; 3]; 3], dofs: usize) -> Vec<f64> {
    let mut u = vec![0.0; coords.len() * dofs];
    for (n, x) in coords.iter().enumerate() {
        for i in 0..dofs {
            u[n * dofs + i] = (0..dofs).map(|j| a[i][j] * x[j]).sum();
        }
    }
    u
}

/// Engineering strain vector `[xx, yy, zz, xy, xz, yz]` of `A`.
pub fn strain_from_a(a: [[f64; 3]; 3]) -> [f64; 6] {
    [
        a[0][0],
        a[1][1],
        a[2][2],
        a[0][1] + a[1][0],
        a[0][2] + a[2][0],
        a[1][2] + a[2][1],
    ]
}

/// Assert `actual` is within `tol` of `expected` (a mixed absolute/relative
/// tolerance scaled by `scale`).
pub fn assert_close(actual: f64, expected: f64, scale: f64, tol: f64, what: &str) {
    let diff = (actual - expected).abs();
    let bound = tol * scale.max(expected.abs()) + 1e-14 * scale.max(1.0);
    assert!(
        diff <= bound,
        "{what}: actual={actual:.12e} expected={expected:.12e} |diff|={diff:.3e} bound={bound:.3e}"
    );
}

/// Symmetry, row/column sum and rigid-body checks of a stiffness matrix.
pub fn check_stiffness_properties(k: &[f64], ndof: usize, u_rb: &[f64]) {
    assert_eq!(k.len(), ndof * ndof);
    let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(scale > 0.0, "stiffness matrix is zero");
    for i in 0..ndof {
        for j in 0..ndof {
            let d = (k[i * ndof + j] - k[j * ndof + i]).abs();
            assert!(
                d <= 1e-10 * scale,
                "asymmetry at ({i},{j}): {d:.3e} vs scale {scale:.3e}"
            );
        }
    }
    for i in 0..ndof {
        let row: f64 = (0..ndof).map(|j| k[i * ndof + j]).sum();
        assert!(row.abs() <= 1e-9 * scale, "row sum {i} = {row:.3e}");
        let col: f64 = (0..ndof).map(|j| k[j * ndof + i]).sum();
        assert!(col.abs() <= 1e-9 * scale, "column sum {i} = {col:.3e}");
    }
    let energy: f64 = (0..ndof)
        .map(|i| {
            (0..ndof)
                .map(|j| u_rb[i] * k[i * ndof + j] * u_rb[j])
                .sum::<f64>()
        })
        .sum();
    assert!(
        energy.abs() <= 1e-10 * scale,
        "rigid-body energy {energy:.3e} (scale {scale:.3e})"
    );
}
