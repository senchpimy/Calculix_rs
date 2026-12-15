//! Linear elastic reference behaviour.

use ccx_material::{Constitutive, LinearElastic, MaterialError, State, von_mises};

#[test]
fn uniaxial_stress_gives_sigma_equal_e_epsilon() {
    let e = 210_000.0;
    let nu = 0.3;
    let material = LinearElastic::new(e, nu).unwrap();
    let eps = 1.0e-3;
    // Strain state of a uniaxial stress test: lateral contraction -nu*eps.
    let strain = [eps, -nu * eps, -nu * eps, 0.0, 0.0, 0.0];
    let (sigma, _, _) = material.stress(&strain, &State::default());

    assert!((sigma[0] - e * eps).abs() < 1e-9 * e * eps);
    assert!(sigma[1].abs() < 1e-9 * e * eps);
    assert!(sigma[2].abs() < 1e-9 * e * eps);
    assert!(sigma[3].abs() < 1e-12);
}

#[test]
fn uniaxial_strain_uses_constrained_modulus() {
    let material = LinearElastic::new(210_000.0, 0.3).unwrap();
    let (lambda, mu) = material.lame();
    let eps = 1.0e-3;
    let strain = [eps, 0.0, 0.0, 0.0, 0.0, 0.0];
    let (sigma, _, _) = material.stress(&strain, &State::default());
    assert!((sigma[0] - (lambda + 2.0 * mu) * eps).abs() < 1e-9);
    assert!((sigma[1] - lambda * eps).abs() < 1e-9);
}

#[test]
fn pure_shear_uses_shear_modulus_and_engineering_strain() {
    let material = LinearElastic::new(210_000.0, 0.3).unwrap();
    let (_, mu) = material.lame();
    let gamma = 1.0e-3;
    let (sigma, d, _) = material.stress(&[0.0, 0.0, 0.0, gamma, 0.0, 0.0], &State::default());
    assert!((sigma[3] - mu * gamma).abs() < 1e-10);
    assert!((d[3][3] - mu).abs() < 1e-10);
    assert!((von_mises(&sigma) - 3.0_f64.sqrt() * mu * gamma).abs() < 1e-10);
}

#[test]
fn matrix_is_symmetric_and_positive_definite() {
    let material = LinearElastic::new(210_000.0, 0.3).unwrap();
    let d = material.d_matrix();
    for i in 0..6 {
        for j in 0..6 {
            assert!((d[i][j] - d[j][i]).abs() < 1e-9);
        }
    }
    // Sylvester criterion for the three distinct eigenvalues.
    let (lambda, mu) = material.lame();
    assert!(mu > 0.0);
    assert!(lambda + 2.0 * mu > 0.0);
    assert!(lambda + 2.0 * mu / 3.0 > 0.0);
}

#[test]
fn invalid_elastic_parameters_are_rejected() {
    for (e, nu) in [
        (0.0, 0.3),
        (-1.0, 0.3),
        (f64::NAN, 0.3),
        (210_000.0, 0.5),
        (210_000.0, -1.0),
        (210_000.0, f64::INFINITY),
    ] {
        assert!(
            LinearElastic::new(e, nu).is_err(),
            "E={e}, nu={nu} should be rejected"
        );
    }
    assert!(matches!(
        LinearElastic::new(0.0, 0.3),
        Err(MaterialError::InvalidParameter { .. })
    ));
}
