//! Patch tests: a single element under a linear displacement field must
//! reproduce the constant analytical strain/stress at every integration
//! point.

mod common;

use ccx_fem::{
    d6, element_results, element_stiffness, mul_d4, mul_d6, plane_strain_d4, plane_stress_d4,
};
use ccx_model::ElementType;
use common::*;

fn check_patch_3d(etype: ElementType, coords: Vec<[f64; 3]>) {
    let mat = material();
    let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
    let a = [
        [1.0e-3, 0.2e-3, -0.1e-3],
        [0.3e-3, -0.5e-3, 0.15e-3],
        [-0.2e-3, 0.1e-3, 0.4e-3],
    ];
    let u = affine_u(&coords, a, 3);
    let strain_ref = strain_from_a(a);
    let d = d6(&mat).unwrap();
    let stress_ref = mul_d6(&d, &strain_ref);
    let scale = stress_ref
        .iter()
        .fold(0.0_f64, |m, v| m.max(v.abs()))
        .max(1.0);

    let res = element_results(&ctx, &u).unwrap();
    assert!(!res.is_empty(), "{etype:?}: no integration points");
    for (ip, r) in res.iter().enumerate() {
        for c in 0..6 {
            assert_close(
                r.strain[c],
                strain_ref[c],
                strain_ref.iter().fold(0.0_f64, |m, v| m.max(v.abs())),
                1e-9,
                &format!("{etype:?} ip{ip} strain[{c}]"),
            );
            assert_close(
                r.stress[c],
                stress_ref[c],
                scale,
                1e-8,
                &format!("{etype:?} ip{ip} stress[{c}]"),
            );
        }
        let energy_ref = 0.5
            * stress_ref
                .iter()
                .zip(strain_ref.iter())
                .map(|(s, e)| s * e)
                .sum::<f64>();
        assert_close(
            r.energy,
            energy_ref,
            energy_ref.abs(),
            1e-8,
            &format!("{etype:?} ip{ip} energy"),
        );
    }

    // The stiffness matrix of a linear-displacement state must be in
    // equilibrium with the produced nodal forces; constant-stress elements
    // must at least give a symmetric matrix here.
    let k = element_stiffness(&ctx).unwrap();
    assert_eq!(k.len(), u.len() * u.len());
    let kscale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for i in 0..u.len() {
        for j in 0..u.len() {
            assert!((k[i * u.len() + j] - k[j * u.len() + i]).abs() <= 1e-10 * kscale);
        }
    }
}

fn check_patch_2d(etype: ElementType, coords: Vec<[f64; 3]>) {
    let mat = material();
    let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
    let a = [
        [1.0e-3, 0.2e-3, 0.0],
        [0.3e-3, -0.5e-3, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let u = affine_u(&coords, a, 2);
    let strain_ref = strain_from_a(a);
    let strain4 = [strain_ref[0], strain_ref[1], 0.0, strain_ref[3]];
    let d4 = match ctx.etype.family() {
        ccx_model::ElementFamily::PlaneStress => plane_stress_d4(&mat).unwrap(),
        _ => plane_strain_d4(&mat).unwrap(),
    };
    let s4 = mul_d4(&d4, &strain4);
    let stress_ref = [s4[0], s4[1], s4[2], s4[3], 0.0, 0.0];
    let scale = stress_ref
        .iter()
        .fold(0.0_f64, |m, v| m.max(v.abs()))
        .max(1.0);

    let res = element_results(&ctx, &u).unwrap();
    assert!(!res.is_empty(), "{etype:?}: no integration points");
    for (ip, r) in res.iter().enumerate() {
        for c in 0..6 {
            assert_close(
                r.strain[c],
                strain_ref[c],
                strain_ref.iter().fold(0.0_f64, |m, v| m.max(v.abs())),
                1e-9,
                &format!("{etype:?} ip{ip} strain[{c}]"),
            );
            assert_close(
                r.stress[c],
                stress_ref[c],
                scale,
                1e-8,
                &format!("{etype:?} ip{ip} stress[{c}]"),
            );
        }
    }
}

#[test]
fn patch_all_solid_elements() {
    let cases = vec![
        (ElementType::C3D4, tet4_unit()),
        (ElementType::C3D6, wedge6_unit()),
        (ElementType::C3D8, hex8_cube()),
        (ElementType::C3D8R, hex8_cube()),
        (ElementType::C3D8I, hex8_cube()),
        (ElementType::C3D8, hex8_distorted()),
        (ElementType::C3D8R, hex8_distorted()),
        (ElementType::C3D8I, hex8_distorted()),
        (ElementType::C3D10, tet10_unit()),
        (ElementType::C3D15, wedge15_unit()),
        (ElementType::C3D20, hex20_cube()),
        (ElementType::C3D20R, hex20_cube()),
    ];
    for (etype, coords) in cases {
        check_patch_3d(etype, coords);
    }
}

#[test]
fn patch_all_plane_elements() {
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
        check_patch_2d(etype, coords);
    }
}

#[test]
fn integration_point_counts() {
    let mat = material();
    let cases = vec![
        (ElementType::C3D4, tet4_unit(), 1),
        (ElementType::C3D6, wedge6_unit(), 2),
        (ElementType::C3D8, hex8_cube(), 8),
        (ElementType::C3D8R, hex8_cube(), 1),
        (ElementType::C3D8I, hex8_cube(), 8),
        (ElementType::C3D10, tet10_unit(), 4),
        (ElementType::C3D15, wedge15_unit(), 9),
        (ElementType::C3D20, hex20_cube(), 27),
        (ElementType::C3D20R, hex20_cube(), 8),
        (ElementType::CPS3, tri3_unit(), 1),
        (ElementType::CPE3, tri3_unit(), 1),
        (ElementType::CPS4, quad4_unit(), 4),
        (ElementType::CPS4R, quad4_unit(), 1),
        (ElementType::CPE4, quad4_unit(), 4),
        (ElementType::CPE4R, quad4_unit(), 1),
        (ElementType::CPS6, tri6_unit(), 7),
        (ElementType::CPE6, tri6_unit(), 7),
        (ElementType::CPS8, quad8_unit(), 9),
        (ElementType::CPS8R, quad8_unit(), 4),
        (ElementType::CPE8, quad8_unit(), 9),
        (ElementType::CPE8R, quad8_unit(), 4),
    ];
    for (etype, coords, n) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let ndof = coords.len() * ccx_fem::dofs_per_node(&etype);
        let u = vec![0.0; ndof];
        let res = element_results(&ctx, &u).unwrap();
        assert_eq!(res.len(), n, "{etype:?}");
    }
}
