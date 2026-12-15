//! Structural properties of the element matrices: rigid-body invariance,
//! symmetry, zero row sums, volumes, consistent masses and body forces.

mod common;

use ccx_fem::{
    body_force_vector, element_mass, element_stiffness, element_volume, pressure_vector,
};
use ccx_model::{ElementType, FaceLabel};
use common::*;

fn rotation_u(coords: &[[f64; 3]], dofs: usize) -> Vec<f64> {
    let omega = [0.3, -0.5, 0.8];
    let trans = [1.0, -2.0, 0.5];
    coords
        .iter()
        .flat_map(|x| {
            let u = [
                trans[0] + omega[1] * x[2] - omega[2] * x[1],
                trans[1] + omega[2] * x[0] - omega[0] * x[2],
                trans[2] + omega[0] * x[1] - omega[1] * x[0],
            ];
            (0..dofs).map(move |i| u[i]).collect::<Vec<_>>()
        })
        .collect()
}

fn rigid_body_check(etype: ElementType, coords: Vec<[f64; 3]>, dofs: usize) {
    let mat = material();
    let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
    let k = element_stiffness(&ctx).unwrap();
    let u = rotation_u(&coords, dofs);
    check_stiffness_properties(&k, coords.len() * dofs, &u);

    // Pure translation as well.
    let mut ut = vec![0.0; coords.len() * dofs];
    for node in 0..coords.len() {
        for i in 0..dofs {
            ut[node * dofs + i] = [1.0, -2.0, 0.5][i];
        }
    }
    let ndof = ut.len();
    let energy: f64 = (0..ndof)
        .map(|i| {
            (0..ndof)
                .map(|j| ut[i] * k[i * ndof + j] * ut[j])
                .sum::<f64>()
        })
        .sum();
    let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(
        energy.abs() <= 1e-10 * scale,
        "{etype:?}: translation energy {energy:.3e}"
    );
}

#[test]
fn rigid_body_and_symmetry_solids() {
    let cases = vec![
        (ElementType::C3D4, tet4_unit()),
        (ElementType::C3D6, wedge6_unit()),
        (ElementType::C3D8, hex8_cube()),
        (ElementType::C3D8R, hex8_cube()),
        (ElementType::C3D8R, hex8_distorted()),
        (ElementType::C3D8I, hex8_cube()),
        (ElementType::C3D8I, hex8_distorted()),
        (ElementType::C3D10, tet10_unit()),
        (ElementType::C3D15, wedge15_unit()),
        (ElementType::C3D20, hex20_cube()),
        (ElementType::C3D20R, hex20_cube()),
    ];
    for (etype, coords) in cases {
        rigid_body_check(etype, coords, 3);
    }
}

#[test]
fn rigid_body_and_symmetry_planes() {
    let cases = vec![
        (ElementType::CPS3, tri3_unit()),
        (ElementType::CPE3, tri3_unit()),
        (ElementType::CPS4, quad4_unit()),
        (ElementType::CPE4, quad4_unit()),
        (ElementType::CPS4R, quad4_unit()),
        (ElementType::CPE4R, quad4_unit()),
        (ElementType::CPS4R, quad4_distorted()),
        (ElementType::CPE4R, quad4_distorted()),
        (ElementType::CPS6, tri6_unit()),
        (ElementType::CPE6, tri6_unit()),
        (ElementType::CPS8, quad8_unit()),
        (ElementType::CPE8, quad8_unit()),
        (ElementType::CPS8R, quad8_unit()),
        (ElementType::CPE8R, quad8_unit()),
        (ElementType::CPS8R, quad8_distorted()),
        (ElementType::CPE8R, quad8_distorted()),
    ];
    for (etype, coords) in cases {
        rigid_body_check(etype, coords, 2);
    }
}

#[test]
fn rigid_body_trusses() {
    for (etype, dofs, coords) in [
        (
            ElementType::T3D2,
            3usize,
            vec![[0.3, -0.2, 0.5], [1.4, 0.7, -0.9]],
        ),
        (
            ElementType::T2D2,
            2usize,
            vec![[0.3, -0.2, 0.0], [1.4, 0.7, 0.0]],
        ),
    ] {
        rigid_body_check(etype, coords, dofs);
    }
}

#[test]
fn volumes() {
    let mat = material();
    let cases = vec![
        (ElementType::C3D4, tet4_unit(), 1.0, 1.0 / 6.0),
        (ElementType::C3D10, tet10_unit(), 1.0, 1.0 / 6.0),
        (ElementType::C3D6, wedge6_unit(), 1.0, 0.5),
        (ElementType::C3D15, wedge15_unit(), 1.0, 0.5),
        (ElementType::C3D8, hex8_cube(), 1.0, 1.0),
        (ElementType::C3D8R, hex8_cube(), 1.0, 1.0),
        (ElementType::C3D8I, hex8_cube(), 1.0, 1.0),
        (ElementType::C3D20, hex20_cube(), 1.0, 1.0),
        (ElementType::C3D20R, hex20_cube(), 1.0, 1.0),
        (ElementType::CPS3, tri3_unit(), 1.0, 0.5),
        (ElementType::CPE3, tri3_unit(), 1.0, 0.5),
        (ElementType::CPS6, tri6_unit(), 1.0, 0.5),
        (ElementType::CPE6, tri6_unit(), 1.0, 0.5),
        (ElementType::CPS4, quad4_unit(), 1.0, 1.0),
        (ElementType::CPS4R, quad4_unit(), 1.0, 1.0),
        (ElementType::CPE4, quad4_unit(), 1.0, 1.0),
        (ElementType::CPE4R, quad4_unit(), 1.0, 1.0),
        (ElementType::CPS8, quad8_unit(), 1.0, 1.0),
        (ElementType::CPS8R, quad8_unit(), 1.0, 1.0),
        (ElementType::CPE8, quad8_unit(), 1.0, 1.0),
        (ElementType::CPE8R, quad8_unit(), 1.0, 1.0),
        (ElementType::CPS4, quad4_unit(), 2.5, 2.5),
        (ElementType::CPE8, quad8_unit(), 0.4, 0.4),
    ];
    for (etype, coords, thickness, want) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, thickness);
        let vol = element_volume(&ctx).unwrap();
        assert!(
            (vol - want).abs() <= 1e-10,
            "{etype:?}: volume {vol} want {want}"
        );
    }

    // Truss: area (thickness) * length.
    let coords = [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    let ctx = make_ctx(ElementType::T3D2, &coords, &mat, 2.0);
    assert!((element_volume(&ctx).unwrap() - 10.0).abs() < 1e-12);
}

#[test]
fn consistent_mass_and_body_force() {
    let mat = material();
    let rho = mat.density.unwrap();
    let cases = vec![
        (ElementType::C3D4, tet4_unit(), 1.0, 3),
        (ElementType::C3D8, hex8_cube(), 1.0, 3),
        (ElementType::C3D8R, hex8_cube(), 1.0, 3),
        (ElementType::C3D8I, hex8_cube(), 1.0, 3),
        (ElementType::C3D10, tet10_unit(), 1.0, 3),
        (ElementType::C3D15, wedge15_unit(), 1.0, 3),
        (ElementType::C3D20, hex20_cube(), 1.0, 3),
        (ElementType::C3D20R, hex20_cube(), 1.0, 3),
        (ElementType::CPS3, tri3_unit(), 1.0, 2),
        (ElementType::CPE4, quad4_unit(), 1.0, 2),
        (ElementType::CPS4R, quad4_unit(), 1.0, 2),
        (ElementType::CPS6, tri6_unit(), 1.0, 2),
        (ElementType::CPE8, quad8_unit(), 1.0, 2),
        (ElementType::CPS8R, quad8_unit(), 2.0, 2),
    ];
    for (etype, coords, thickness, dofs) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, thickness);
        let vol = element_volume(&ctx).unwrap();
        let ndof = coords.len() * dofs;
        let m = element_mass(&ctx).unwrap();
        assert_eq!(m.len(), ndof * ndof);
        for c in 0..dofs {
            let total: f64 = (0..coords.len())
                .map(|a| {
                    (0..coords.len())
                        .map(|b| m[(a * dofs + c) * ndof + (b * dofs + c)])
                        .sum::<f64>()
                })
                .sum();
            assert!(
                (total - rho * vol).abs() <= 1e-10 * (rho * vol),
                "{etype:?} component {c}: total mass {total} want {}",
                rho * vol
            );
        }

        let b = [2.0, -3.0, 0.7];
        let f = body_force_vector(&ctx, b).unwrap();
        assert_eq!(f.len(), ndof);
        for c in 0..dofs {
            let total: f64 = (0..coords.len()).map(|a| f[a * dofs + c]).sum();
            assert!((total - b[c] * vol).abs() <= 1e-10 * (b[c] * vol).abs());
        }
    }

    // Truss mass: only the axial direction carries inertia.
    let coords = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let area = 1.5;
    let ctx = make_ctx(ElementType::T3D2, &coords, &mat, area);
    let m = element_mass(&ctx).unwrap();
    let total_mass = rho * area * 2.0;
    let sum_x: f64 = [0, 3]
        .iter()
        .map(|&i| [0, 3].iter().map(|&j| m[i * 6 + j]).sum::<f64>())
        .sum();
    assert!((sum_x - total_mass).abs() <= 1e-12 * total_mass);
    let f = body_force_vector(&ctx, [1.0, 2.0, 3.0]).unwrap();
    assert!((f[0] + f[3] - 2.0 * area).abs() < 1e-12);
    assert!((f[1] + f[4] - 4.0 * area).abs() < 1e-12);
}

#[test]
fn plane_stress_differs_from_plane_strain() {
    let mat = material();
    let coords = quad4_unit();
    let stress_ctx = make_ctx(ElementType::CPS4, &coords, &mat, 1.0);
    let strain_ctx = make_ctx(ElementType::CPE4, &coords, &mat, 1.0);
    let u = affine_u(
        &coords,
        [[1.0e-3, 0.4e-3, 0.0], [0.2e-3, -0.3e-3, 0.0], [0.0; 3]],
        2,
    );
    let rs = ccx_fem::element_results(&stress_ctx, &u).unwrap();
    let re = ccx_fem::element_results(&strain_ctx, &u).unwrap();
    for (s, e) in rs.iter().zip(re.iter()) {
        assert!(s.stress[2].abs() < 1e-8, "plane stress szz != 0");
        assert!(e.stress[2].abs() > 1e-3, "plane strain szz == 0");
        assert!(
            (e.stress[2] - 0.3 * (e.stress[0] + e.stress[1])).abs()
                <= 1e-8 * e.stress[0].abs().max(1.0)
        );
        assert!(
            (s.stress[0] - e.stress[0]).abs() > 1.0,
            "families must differ"
        );
        assert!(e.strain[2].abs() < 1e-14, "plane strain ezz != 0");
    }

    // The plane-strain element is stiffer for the same in-plane displacement.
    let ks = element_stiffness(&stress_ctx).unwrap();
    let ke = element_stiffness(&strain_ctx).unwrap();
    let energy = |k: &[f64]| -> f64 {
        let n = u.len();
        (0..n)
            .map(|i| (0..n).map(|j| u[i] * k[i * n + j] * u[j]).sum::<f64>())
            .sum()
    };
    assert!(energy(&ke) > 1.05 * energy(&ks));
}

#[test]
fn stiffness_rank_is_ndof_minus_rigid_modes() {
    fn rank(a: &[f64], n: usize) -> usize {
        let mut m = a.to_vec();
        let scale = m.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
        let mut r = 0;
        for c in 0..n {
            let mut piv = r;
            let mut best = 0.0;
            for i in r..n {
                if m[i * n + c].abs() > best {
                    best = m[i * n + c].abs();
                    piv = i;
                }
            }
            if best <= 1e-10 * scale {
                continue;
            }
            if piv != r {
                for j in 0..n {
                    m.swap(r * n + j, piv * n + j);
                }
            }
            let p = m[r * n + c];
            for i in (r + 1)..n {
                let f = m[i * n + c] / p;
                if f != 0.0 {
                    for j in c..n {
                        m[i * n + j] -= f * m[r * n + j];
                    }
                }
            }
            r += 1;
        }
        r
    }

    let mat = material();
    // Fully integrated elements have exactly the six (3D) or three (2D)
    // rigid-body zero modes.
    let solids = [
        (ElementType::C3D4, tet4_unit()),
        (ElementType::C3D8, hex8_cube()),
        (ElementType::C3D8I, hex8_cube()),
        (ElementType::C3D10, tet10_unit()),
        (ElementType::C3D15, wedge15_unit()),
        (ElementType::C3D20, hex20_cube()),
    ];
    for (etype, coords) in solids {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        let n = coords.len() * 3;
        assert_eq!(rank(&k, n), n - 6, "{etype:?}: rank");
    }
    let planes = [
        (ElementType::CPS3, tri3_unit()),
        (ElementType::CPS4, quad4_unit()),
        (ElementType::CPE4, quad4_unit()),
        (ElementType::CPS6, tri6_unit()),
        (ElementType::CPS8, quad8_unit()),
    ];
    for (etype, coords) in planes {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        let n = coords.len() * 2;
        assert_eq!(rank(&k, n), n - 3, "{etype:?}: rank");
    }
    // Reduced families: `C3D8R` and the `C3D8R`-expanded `CPS4R`/`CPE4R`
    // carry Flanagan–Belytschko hourglass control and recover the full rank;
    // `C3D6` (2-point wedge rule), `C3D20R` and the `C3D20R`-expanded
    // `CPS8R`/`CPE8R` are left unstabilised, exactly as in CalculiX.
    for (etype, coords, dofs, expected) in [
        (ElementType::C3D6, wedge6_unit(), 3usize, 11usize),
        (ElementType::C3D8R, hex8_cube(), 3, 18),
        (ElementType::CPS4R, quad4_unit(), 2, 5),
        (ElementType::CPE4R, quad4_unit(), 2, 5),
        (ElementType::CPS8R, quad8_unit(), 2, 12),
        (ElementType::CPE8R, quad8_unit(), 2, 12),
    ] {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        assert_eq!(
            rank(&k, coords.len() * dofs),
            expected,
            "{etype:?}: reduced rank"
        );
    }
    // A truss has a single axial mode.
    for (etype, dofs, coords) in [
        (
            ElementType::T3D2,
            3usize,
            vec![[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]],
        ),
        (
            ElementType::T2D2,
            2usize,
            vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        ),
    ] {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        let n = 2 * dofs;
        assert_eq!(rank(&k, n), 1, "{etype:?}: rank");
    }
}

#[test]
fn invalid_inputs_error_cleanly() {
    let mat = material();
    let coords = quad4_unit();
    // Zero thickness.
    let ctx = make_ctx(ElementType::CPS4, &coords, &mat, 0.0);
    assert!(ccx_fem::element_stiffness(&ctx).is_err());
    // Negative density.
    let mut bad = mat.clone();
    bad.density = Some(-1.0);
    let ctx = make_ctx(ElementType::CPS4, &coords, &bad, 1.0);
    assert!(ccx_fem::element_mass(&ctx).is_err());
    // Missing elastic data.
    let mut bad = mat.clone();
    bad.elastic = None;
    let ctx = make_ctx(ElementType::CPS4, &coords, &bad, 1.0);
    assert!(matches!(
        ccx_fem::element_stiffness(&ctx),
        Err(ccx_fem::FemError::MissingElastic { .. })
    ));
    // Wrong displacement length.
    let ctx = make_ctx(ElementType::CPS4, &coords, &mat, 1.0);
    assert!(matches!(
        ccx_fem::element_results(&ctx, &[0.0, 0.0]),
        Err(ccx_fem::FemError::DisplacementLength { .. })
    ));
    // Invalid face labels.
    assert!(matches!(
        pressure_vector(&ctx, FaceLabel::S(1), 1.0),
        Err(ccx_fem::FemError::BadFace { .. })
    ));
    assert!(pressure_vector(&ctx, FaceLabel::P(5), 1.0).is_err());
    let solid = hex8_cube();
    let ctx = make_ctx(ElementType::C3D8, &solid, &mat, 1.0);
    assert!(pressure_vector(&ctx, FaceLabel::S(0), 1.0).is_err());
    assert!(pressure_vector(&ctx, FaceLabel::S(7), 1.0).is_err());
    // `P` labels are valid for solid faces (`*DLOAD`), but not out of range.
    assert!(pressure_vector(&ctx, FaceLabel::P(1), 1.0).is_ok());
    assert!(pressure_vector(&ctx, FaceLabel::P(7), 1.0).is_err());
    // Degenerate (inverted/zero) Jacobian.
    let flat = vec![[0.0, 0.0, 0.0]; 4];
    let ctx = make_ctx(ElementType::CPS4, &flat, &mat, 1.0);
    assert!(matches!(
        ccx_fem::element_stiffness(&ctx),
        Err(ccx_fem::FemError::BadJacobian { .. })
    ));
    // Zero-length truss.
    let same = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let ctx = make_ctx(ElementType::T3D2, &same, &mat, 1.0);
    assert!(matches!(
        ccx_fem::element_stiffness(&ctx),
        Err(ccx_fem::FemError::Degenerate(_))
    ));
}
