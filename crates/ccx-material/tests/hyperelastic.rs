//! Compressible neo-Hookean checks.

use ccx_material::{Constitutive, LinearElastic, NeoHookean, State, Strain6};

fn green_uniaxial(lambda1: f64, lambda2: f64) -> Strain6 {
    [
        0.5 * (lambda1 * lambda1 - 1.0),
        0.5 * (lambda2 * lambda2 - 1.0),
        0.5 * (lambda2 * lambda2 - 1.0),
        0.0,
        0.0,
        0.0,
    ]
}

#[test]
fn small_strain_limit_reduces_to_linear_elasticity() {
    let mu = 80_000.0;
    let kappa = 200_000.0;
    let nh = NeoHookean::from_mu_kappa(mu, kappa).unwrap();
    let linear = LinearElastic::new(nh.young(), nh.poisson()).unwrap();

    let strain: Strain6 = [1e-6, -3e-7, 2e-7, 1e-6, -2e-7, 3e-7];
    let (sigma, tangent, _) = nh.stress(&strain, &State::default());
    let (sigma_lin, d_lin, _) = linear.stress(&strain, &State::default());

    let scale = d_lin
        .iter()
        .flatten()
        .fold(0.0_f64, |acc, v| acc.max(v.abs()));
    for i in 0..6 {
        assert!(
            (sigma[i] - sigma_lin[i]).abs() < 1e-5 * sigma_lin[i].abs().max(1e-2),
            "stress {i}: {} vs {}",
            sigma[i],
            sigma_lin[i]
        );
        for j in 0..6 {
            assert!(
                (tangent[i][j] - d_lin[i][j]).abs() < 1e-5 * scale,
                "D[{i}][{j}]: {} vs {}",
                tangent[i][j],
                d_lin[i][j]
            );
        }
    }
    assert!(nh.is_finite_strain());
}

#[test]
fn uniaxial_incompressible_limit_matches_mu_lambda2_minus_one_over_lambda() {
    // Large kappa/mu ratio: the lateral stretch found from sigma22 = 0 must
    // approach the incompressible value 1/sqrt(lambda1), and the axial Cauchy
    // stress must approach mu (lambda^2 - 1/lambda).
    let mu = 1.0;
    let kappa = 1.0e6;
    let nh = NeoHookean::from_mu_kappa(mu, kappa).unwrap();
    let lambda1 = 1.5;

    let sigma22 = |lambda2: f64| {
        let (sigma, _, _) = nh.stress(&green_uniaxial(lambda1, lambda2), &State::default());
        sigma[1]
    };

    let mut lo = 0.2;
    let mut hi = 1.2;
    assert!(sigma22(lo) * sigma22(hi) < 0.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if sigma22(lo) * sigma22(mid) <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let lambda2 = 0.5 * (lo + hi);
    let (sigma, _, _) = nh.stress(&green_uniaxial(lambda1, lambda2), &State::default());

    let j = lambda1 * lambda2 * lambda2;
    let expected_lambda2 = 1.0 / lambda1.sqrt();
    assert!(
        (j - 1.0).abs() < 1e-3,
        "J={j}, expected ~1 (lambda2={lambda2}, incompressible {expected_lambda2})"
    );
    assert!((lambda2 - expected_lambda2).abs() < 2e-3);

    let expected = mu * (lambda1 * lambda1 - 1.0 / lambda1);
    assert!(
        (sigma[0] - expected).abs() < 0.01 * expected,
        "sigma11={}, expected {}",
        sigma[0],
        expected
    );
}

#[test]
fn finite_strain_tangent_matches_central_differences() {
    let nh = NeoHookean::new(0.5, 0.01).unwrap();
    let base: Strain6 = [0.10, -0.03, -0.02, 0.05, 0.02, -0.01];
    let (_, tangent, _) = nh.stress(&base, &State::default());

    let h = 1e-7;
    let mut fd = [[0.0; 6]; 6];
    for j in 0..6 {
        let mut plus = base;
        let mut minus = base;
        plus[j] += h;
        minus[j] -= h;
        let (sp, _, _) = nh.stress(&plus, &State::default());
        let (sm, _, _) = nh.stress(&minus, &State::default());
        for i in 0..6 {
            fd[i][j] = (sp[i] - sm[i]) / (2.0 * h);
        }
    }

    let scale = tangent
        .iter()
        .flatten()
        .fold(0.0_f64, |acc, v| acc.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            let error = (tangent[i][j] - fd[i][j]).abs();
            assert!(
                error <= 1e-6 * scale,
                "D[{i}][{j}]: analytic {} vs FD {} (error {error:e})",
                tangent[i][j],
                fd[i][j]
            );
        }
    }
}

#[test]
fn invalid_neo_hookean_parameters_are_rejected() {
    assert!(NeoHookean::new(0.0, 1.0).is_err());
    assert!(NeoHookean::new(1.0, 0.0).is_err());
    assert!(NeoHookean::new(-1.0, 1.0).is_err());
    assert!(NeoHookean::new(1.0, f64::NAN).is_err());
    assert!(NeoHookean::from_mu_kappa(0.0, 1.0).is_err());
    assert!(NeoHookean::from_mu_kappa(1.0, -1.0).is_err());

    let nh = NeoHookean::new(0.5, 0.01).unwrap();
    assert!((nh.mu() - 1.0).abs() < 1e-15);
    assert!((nh.kappa() - 200.0).abs() < 1e-12);
}
