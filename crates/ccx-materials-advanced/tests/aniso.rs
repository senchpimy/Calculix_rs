//! Anisotropic elasticity tests: rotated axes, symmetry, errors.

use ccx_materials_advanced::voigt::{d6_iso, mat_vec};
use ccx_materials_advanced::{AdvancedError, AdvancedMaterial, AnisotropicElastic, MaterialState};

const E1: f64 = 100_000.0;
const E2: f64 = 50_000.0;
const E3: f64 = 25_000.0;

fn orthotropic() -> AnisotropicElastic {
    AnisotropicElastic::from_engineering_constants(
        E1, E2, E3, 0.25, 0.2, 0.3, 20_000.0, 15_000.0, 10_000.0,
    )
    .unwrap()
}

#[test]
fn engineering_constants_reproduce_uniaxial_compliance() {
    let material = orthotropic();
    let compliance = material.compliance().unwrap();
    // Uniaxial stress along 1.
    let strain = mat_vec(&compliance, &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!((strain[0] - 1.0 / E1).abs() < 1e-18);
    assert!((strain[1] + 0.25 / E1).abs() < 1e-18);
    assert!((strain[2] + 0.2 / E1).abs() < 1e-18);
    // Uniaxial stress along 2.
    let strain = mat_vec(&compliance, &[0.0, 1.0, 0.0, 0.0, 0.0, 0.0]);
    assert!((strain[1] - 1.0 / E2).abs() < 1e-18);
    assert!((strain[2] + 0.3 / E2).abs() < 1e-18);
    // Shear compliances: G12, G13, G23 in the xy, xz, yz slots.
    assert!((compliance[3][3] - 1.0 / 20_000.0).abs() < 1e-18);
    assert!((compliance[4][4] - 1.0 / 15_000.0).abs() < 1e-18);
    assert!((compliance[5][5] - 1.0 / 10_000.0).abs() < 1e-18);
}

#[test]
fn rotated_axes_swap_the_material_directions() {
    let material = orthotropic();
    // 90 degree rotation about z: new x' = old y, new y' = -old x.
    let rotation = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let rotated = material.rotated(rotation).unwrap();
    let compliance = rotated.compliance().unwrap();
    // A uniaxial stress along the new x' loads the old y direction: the
    // strain is 1/E2 (and the lateral strain along new y' is -nu12/E2,
    // because the old x is now the new y').
    let strain = mat_vec(&compliance, &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(
        (strain[0] - 1.0 / E2).abs() < 1e-18,
        "rotated compliance {} vs {}",
        strain[0],
        1.0 / E2
    );
    assert!((strain[1] + 0.25 / E1).abs() < 1e-18);
    // Stiffness entries follow C'_xxxx = C_yyyy and C'_yyyy = C_xxxx.
    let original = material.d_matrix;
    assert!((rotated.d_matrix[0][0] - original[1][1]).abs() < 1e-8);
    assert!((rotated.d_matrix[1][1] - original[0][0]).abs() < 1e-8);
    // The rotated matrix is still valid (symmetric positive definite).
    assert!(AnisotropicElastic::new(rotated.d_matrix).is_ok());
}

#[test]
fn isotropic_matrix_is_rotation_invariant() {
    let material = AnisotropicElastic::isotropic(210_000.0, 0.3).unwrap();
    let theta = 0.7f64;
    let (s, c) = theta.sin_cos();
    let rotation = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let rotated = material.rotated(rotation).unwrap();
    let reference = d6_iso(210_000.0, 0.3);
    for i in 0..6 {
        for j in 0..6 {
            assert!((rotated.d_matrix[i][j] - reference[i][j]).abs() < 1e-6);
        }
    }
}

#[test]
fn update_is_linear_elastic_and_leaves_state_untouched() {
    let material = orthotropic();
    let mut state = MaterialState::new();
    let strain = [1.0e-3, -2.0e-4, 3.0e-4, 5.0e-4, -6.0e-4, 7.0e-4];
    let (stress, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.is_virgin());
    let expected = mat_vec(&material.d_matrix, &strain);
    for i in 0..6 {
        assert!((stress[i] - expected[i]).abs() < 1e-12);
        for j in 0..6 {
            assert!((tangent[i][j] - material.d_matrix[i][j]).abs() < 1e-12);
        }
    }
    // Superposition.
    let mut doubled = strain;
    for value in &mut doubled {
        *value *= 2.0;
    }
    let (stress2, _, _) = material.update(&doubled, &mut state, 1.0);
    for i in 0..6 {
        assert!((stress2[i] - 2.0 * stress[i]).abs() < 1e-12);
    }
}

#[test]
fn invalid_matrices_and_rotations_are_rejected() {
    // Non-symmetric.
    let mut d = d6_iso(1000.0, 0.3);
    d[0][1] += 10.0;
    assert!(matches!(
        AnisotropicElastic::new(d),
        Err(AdvancedError::InvalidMatrix { .. })
    ));

    // Not positive definite (negative normal stiffness).
    let mut d = d6_iso(1000.0, 0.3);
    d[0][0] = -1.0;
    d[1][0] = 0.0;
    d[0][1] = 0.0;
    assert!(matches!(
        AnisotropicElastic::new(d),
        Err(AdvancedError::InvalidMatrix { .. })
    ));

    // Zero matrix.
    assert!(matches!(
        AnisotropicElastic::new([[0.0; 6]; 6]),
        Err(AdvancedError::InvalidMatrix { .. })
    ));

    // Non-orthonormal rotation.
    let material = orthotropic();
    let bad = [[1.0, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    assert!(matches!(
        material.rotated(bad),
        Err(AdvancedError::InvalidMatrix { .. })
    ));

    // Reflection (det = -1) is not a proper rotation.
    let reflection = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    assert!(matches!(
        material.rotated(reflection),
        Err(AdvancedError::InvalidMatrix { .. })
    ));

    // Invalid engineering constants.
    assert!(matches!(
        AnisotropicElastic::from_engineering_constants(
            0.0, E2, E3, 0.25, 0.2, 0.3, 20_000.0, 15_000.0, 10_000.0
        ),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        AnisotropicElastic::from_engineering_constants(
            E1, E2, E3, 0.6, 0.2, 0.3, 20_000.0, 15_000.0, 10_000.0
        ),
        Err(AdvancedError::InvalidParameter { .. })
    ));
}

#[test]
fn non_finite_strain_is_rejected() {
    let material = orthotropic();
    let mut state = MaterialState::new();
    let (_, _, ok) = material.update(&[f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(!ok);
}
