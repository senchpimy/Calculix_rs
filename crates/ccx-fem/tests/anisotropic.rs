//! Orthotropic/anisotropic elasticity and thermal expansion analytic checks.
//!
//! These tests exercise the public `ccx-fem::material` API used by the element
//! routines and the solver.  They complement the unit tests in the module with
//! analytic stiffness/compliance identities and rigid-rotation invariance.

use ccx_fem::material::{
    ElasticModelKind, d6, d6_oriented, elastic_model_kind, mul_d3, mul_d6, plane_stress_d3,
    thermal_expansion, thermal_strain,
};
use ccx_model::{DataTableKind, Elastic, ElasticType, Material, Orientation};

fn ortho(kind: ElasticType, rows: Vec<Vec<f64>>) -> Material {
    Material {
        name: "ORTHO".into(),
        elastic: Some(Elastic {
            kind,
            young: rows[0][0],
            poisson: rows[0].get(1).copied().unwrap_or(0.0),
            table: rows,
        }),
        ..Material::default()
    }
}

fn ortho_d_material() -> Material {
    ortho(
        ElasticType::Orthotropic,
        vec![
            vec![
                500_000.0, 157_200.0, 400_000.0, 120_000.0, 100_000.0, 300_000.0, 126_200.0,
                110_000.0,
            ],
            vec![90_000.0],
        ],
    )
}

fn swap_xy() -> Orientation {
    Orientation {
        name: "ROT".into(),
        point_a: [0.0, 1.0, 0.0],
        point_b: [1.0, 0.0, 0.0],
        rotation_deg: 0.0,
        distribution: None,
    }
}

#[test]
fn uniaxial_strain_uses_orthotropic_constants() {
    let m = ortho_d_material();
    assert_eq!(
        elastic_model_kind(&m).unwrap(),
        ElasticModelKind::Orthotropic
    );
    let d = d6(&m).unwrap();
    let stress = mul_d6(&d, &[1e-3, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!((stress[0] - 500.0).abs() < 1e-9, "D1111 = 500000");
    assert!((stress[1] - 157.2).abs() < 1e-9, "D1122 = 157200");
    assert!((stress[2] - 120.0).abs() < 1e-9, "D1133 = 120000");
    assert!(stress[3].abs() < 1e-15);
}

#[test]
fn rotated_axes_swap_the_directional_moduli() {
    let m = ortho_d_material();
    let local = d6(&m).unwrap();
    let global = d6_oriented(&m, Some(&swap_xy())).unwrap();
    // Local x becomes global y and vice versa; z stays.
    assert!((global[0][0] - local[1][1]).abs() < 1e-9);
    assert!((global[1][1] - local[0][0]).abs() < 1e-9);
    assert!((global[2][2] - local[2][2]).abs() < 1e-9);
    assert!((global[0][1] - local[0][1]).abs() < 1e-9);
}

#[test]
fn rigid_rotation_of_tensor_and_strain_is_invariant() {
    let m = ortho_d_material();
    let local = d6(&m).unwrap();
    // Rotation by 30 degrees about z.
    let (s, c) = 30.0_f64.to_radians().sin_cos();
    let r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let o = Orientation {
        name: "R30".into(),
        point_a: [c, s, 0.0],
        point_b: [-s, c, 0.0],
        rotation_deg: 0.0,
        distribution: None,
    };
    let global = d6_oriented(&m, Some(&o)).unwrap();
    let strain_local = [1e-3, -2e-4, 3e-5, 4e-4, 0.0, 0.0];
    let strain_global = ccx_material::rotate_strain(&r, &strain_local);
    let stress_global = mul_d6(&global, &strain_global);
    let expected = ccx_material::rotate_stress(&r, &mul_d6(&local, &strain_local));
    for i in 0..6 {
        assert!((stress_global[i] - expected[i]).abs() < 1e-9, "row {i}");
    }
    // Energy is invariant.
    let energy_local: f64 = (0..6)
        .map(|i| strain_local[i] * mul_d6(&local, &strain_local)[i])
        .sum();
    let energy_global: f64 = (0..6).map(|i| strain_global[i] * stress_global[i]).sum();
    assert!((energy_local - energy_global).abs() < 1e-12);
}

#[test]
fn engineering_constants_are_equivalent_to_ortho_tensor() {
    let engineering = ortho(
        ElasticType::EngineeringConstants,
        vec![
            vec![
                140_000.0, 10_000.0, 10_000.0, 0.3, 0.3, 0.3, 5_000.0, 5_000.0,
            ],
            vec![4_000.0],
        ],
    );
    let d = d6(&engineering).unwrap();
    // The compliance S = D^-1 must have S11 = 1/E1, S12 = -nu12/E1 and
    // S44 = 1/G12.  Solve D * s = e1 with a small dense Gauss elimination.
    let s11 = solve_column(&d, 0)[0];
    let s21 = solve_column(&d, 0)[1];
    assert!((s11 - 1.0 / 140_000.0).abs() < 1e-15);
    assert!((s21 + 0.3 / 140_000.0).abs() < 1e-15);
    let s44 = solve_column(&d, 3)[3];
    assert!((s44 - 1.0 / 5_000.0).abs() < 1e-15);
}

#[test]
fn plane_stress_reduced_orthotropic_satisfies_szz_zero() {
    let m = ortho_d_material();
    let d = d6(&m).unwrap();
    let d3 = plane_stress_d3(&m).unwrap();
    let strain3 = [1e-3, 2e-4, 4e-4];
    let ezz = -(d[2][0] * strain3[0] + d[2][1] * strain3[1] + d[2][3] * strain3[2]) / d[2][2];
    let full = mul_d6(&d, &[strain3[0], strain3[1], ezz, strain3[2], 0.0, 0.0]);
    assert!(full[2].abs() < 1e-8);
    let reduced = mul_d3(&d3, &strain3);
    assert!((reduced[0] - full[0]).abs() < 1e-8);
    assert!((reduced[1] - full[1]).abs() < 1e-8);
    assert!((reduced[2] - full[3]).abs() < 1e-8);
}

#[test]
fn thermal_expansion_tensor_rotates_and_scales_with_temperature() {
    let mut m = ortho(ElasticType::Isotropic, vec![vec![210_000.0, 0.3]]);
    m.expansion_kind = Some(DataTableKind::Orthotropic);
    m.expansion_table_rows = vec![vec![1e-5, 2e-5, 3e-5, 0.0]];
    m.expansion = Some(1e-5);
    let alpha = thermal_expansion(&m, Some(&swap_xy()), 0.0).unwrap();
    assert!((alpha[0] - 2e-5).abs() < 1e-15);
    assert!((alpha[1] - 1e-5).abs() < 1e-15);
    assert!((alpha[2] - 3e-5).abs() < 1e-15);
    let eth = thermal_strain(&m, 0.0, 100.0, Some(&swap_xy())).unwrap();
    assert!((eth[0] - 2e-3).abs() < 1e-15);
    assert!((eth[1] - 1e-3).abs() < 1e-15);
    assert!((eth[2] - 3e-3).abs() < 1e-15);
    // No stress is produced by a free expansion.
    assert!(eth[3..].iter().all(|v| *v == 0.0));
}

#[test]
fn temperature_dependent_ortho_table_is_interpolated() {
    let m = ortho(
        ElasticType::Orthotropic,
        vec![
            vec![
                100_000.0, 30_000.0, 80_000.0, 25_000.0, 22_000.0, 70_000.0, 40_000.0, 38_000.0,
            ],
            vec![35_000.0, 0.0],
            vec![
                200_000.0, 60_000.0, 160_000.0, 50_000.0, 44_000.0, 140_000.0, 80_000.0, 76_000.0,
            ],
            vec![70_000.0, 100.0],
        ],
    );
    let d0 = ccx_fem::material::d6_at(&m, 0.0).unwrap();
    let d100 = ccx_fem::material::d6_at(&m, 100.0).unwrap();
    let d50 = ccx_fem::material::d6_at(&m, 50.0).unwrap();
    assert!((d0[0][0] - 100_000.0).abs() < 1e-9);
    assert!((d100[0][0] - 200_000.0).abs() < 1e-9);
    assert!((d50[0][0] - 150_000.0).abs() < 1e-9);
}

fn solve_column(d: &[[f64; 6]; 6], column: usize) -> [f64; 6] {
    let mut a = *d;
    let mut b = [0.0; 6];
    b[column] = 1.0;
    for col in 0..6 {
        let mut pivot = col;
        for row in (col + 1)..6 {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let p = a[col][col];
        for value in &mut a[col] {
            *value /= p;
        }
        b[col] /= p;
        for row in 0..6 {
            if row == col {
                continue;
            }
            let f = a[row][col];
            for j in 0..6 {
                a[row][j] -= f * a[col][j];
            }
            b[row] -= f * b[col];
        }
    }
    b
}
