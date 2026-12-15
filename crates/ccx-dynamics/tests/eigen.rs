//! Eigenvalue tests: analytic SDOF/2-DOF cases, a fixed-fixed Euler-Bernoulli
//! beam, normalization/ordering and the documented error paths.

use ccx_dynamics::{DynError, EigenOptions, generalized_eigen};

fn assert_close(actual: f64, expected: f64, relative: f64) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= relative * scale,
        "expected {expected}, got {actual} (relative tolerance {relative})"
    );
}

#[test]
fn sdof_frequency_and_mode_shape() {
    // ω = sqrt(k/m) = sqrt(50).
    let k = vec![100.0];
    let m = vec![2.0];
    let modes = generalized_eigen(&k, &m, 1, 1, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), 1);
    let lambda = 50.0;
    assert!((modes[0].eigenvalue - lambda).abs() < 1e-10 * lambda);
    let omega = lambda.sqrt();
    assert!((modes[0].frequency_hz - omega / std::f64::consts::TAU).abs() < 1e-12);
    // Mass-normalised: φ = 1/sqrt(m).
    assert!((modes[0].vector[0] - 1.0 / 2.0_f64.sqrt()).abs() < 1e-14);
}

#[test]
fn coupled_two_dof_analytic_eigenvalues() {
    // K = [[2,-1],[-1,2]], M = [[2,1],[1,2]].
    // det(K - λM) = (2-2λ)² - (-1-λ)² = (3-λ)(1-3λ) => λ = 1/3, 3.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), 2);
    assert!((modes[0].eigenvalue - 1.0 / 3.0).abs() < 1e-11);
    assert!((modes[1].eigenvalue - 3.0).abs() < 1e-11);
    assert!(modes[0].eigenvalue < modes[1].eigenvalue);
    assert_close(
        modes[0].frequency_hz,
        (1.0 / 3.0_f64).sqrt() / std::f64::consts::TAU,
        1e-11,
    );
    assert_close(
        modes[1].frequency_hz,
        3.0_f64.sqrt() / std::f64::consts::TAU,
        1e-11,
    );

    // Analytic mode shapes: [1,1] and [1,-1]; check K φ = λ M φ and the
    // mass normalisation directly.
    for mode in &modes {
        let phi = &mode.vector;
        let mphi = [m[0] * phi[0] + m[1] * phi[1], m[2] * phi[0] + m[3] * phi[1]];
        let kphi = [k[0] * phi[0] + k[1] * phi[1], k[2] * phi[0] + k[3] * phi[1]];
        for i in 0..2 {
            assert!((kphi[i] - mode.eigenvalue * mphi[i]).abs() < 1e-10);
        }
        assert!((phi[0] * mphi[0] + phi[1] * mphi[1] - 1.0).abs() < 1e-12);
        assert!((phi[0].abs() - phi[1].abs()).abs() < 1e-10);
    }
    assert!(modes[0].vector[0] * modes[0].vector[1] > 0.0);
    assert!(modes[1].vector[0] * modes[1].vector[1] < 0.0);
}

#[test]
fn two_dof_chain_classical_eigenvalues() {
    // Wall - k - m - k - m - k - wall with m = 1, k = 1:
    // K = [[2,-1],[-1,2]], M = I => λ = 1, 3.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![1.0, 0.0, 0.0, 1.0];
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    assert!((modes[0].eigenvalue - 1.0).abs() < 1e-11);
    assert!((modes[1].eigenvalue - 3.0).abs() < 1e-11);
}

/// Stiffness and consistent mass matrices of a fixed-fixed Euler-Bernoulli
/// beam discretised with two-node cubic Hermite elements (2 dof per node:
/// deflection and rotation, `[w1, θ1, w2, θ2]`).
fn fixed_fixed_beam(ne: usize, ei: f64, rho_a: f64, length: f64) -> (Vec<f64>, Vec<f64>, usize) {
    let le = length / ne as f64;
    let ndof = 2 * (ne + 1);
    let mut k = vec![0.0; ndof * ndof];
    let mut m = vec![0.0; ndof * ndof];

    let ke = [
        12.0 * ei / le.powi(3),
        6.0 * ei / le.powi(2),
        -12.0 * ei / le.powi(3),
        6.0 * ei / le.powi(2),
        6.0 * ei / le.powi(2),
        4.0 * ei / le,
        -6.0 * ei / le.powi(2),
        2.0 * ei / le,
        -12.0 * ei / le.powi(3),
        -6.0 * ei / le.powi(2),
        12.0 * ei / le.powi(3),
        -6.0 * ei / le.powi(2),
        6.0 * ei / le.powi(2),
        2.0 * ei / le,
        -6.0 * ei / le.powi(2),
        4.0 * ei / le,
    ];
    let factor = rho_a * le / 420.0;
    let me = [
        156.0 * factor,
        22.0 * le * factor,
        54.0 * factor,
        -13.0 * le * factor,
        22.0 * le * factor,
        4.0 * le * le * factor,
        13.0 * le * factor,
        -3.0 * le * le * factor,
        54.0 * factor,
        13.0 * le * factor,
        156.0 * factor,
        -22.0 * le * factor,
        -13.0 * le * factor,
        -3.0 * le * le * factor,
        -22.0 * le * factor,
        4.0 * le * le * factor,
    ];

    for element in 0..ne {
        let base = 2 * element;
        for i in 0..4 {
            for j in 0..4 {
                k[(base + i) * ndof + base + j] += ke[i * 4 + j];
                m[(base + i) * ndof + base + j] += me[i * 4 + j];
            }
        }
    }

    // Remove the clamped end nodes (dofs 0,1 and 2ne,2ne+1).
    let free: Vec<usize> = (2..2 * ne).collect();
    let nf = free.len();
    let mut kf = vec![0.0; nf * nf];
    let mut mf = vec![0.0; nf * nf];
    for (a, &i) in free.iter().enumerate() {
        for (b, &j) in free.iter().enumerate() {
            kf[a * nf + b] = k[i * ndof + j];
            mf[a * nf + b] = m[i * ndof + j];
        }
    }
    (kf, mf, nf)
}

#[test]
fn fixed_fixed_beam_matches_euler_bernoulli() {
    // First root of cos(βL)cosh(βL) = 1 for a clamped-clamped beam.
    let beta_l = 4.730_040_744_862_704_f64;
    let e = 2.1e11_f64;
    let rho = 7850.0_f64;
    let b = 0.05_f64;
    let h = 0.05_f64;
    let area = b * h;
    let inertia = b * h.powi(3) / 12.0;
    let length = 1.0_f64;
    let omega = beta_l * beta_l / (length * length) * (e * inertia / (rho * area)).sqrt();
    let expected_hz = omega / std::f64::consts::TAU;

    // 20 Hermite elements: the consistent-mass model is accurate to well
    // below 1 %; the SPEC allows 2 %.
    let (k, m, n) = fixed_fixed_beam(20, e * inertia, rho * area, length);
    let modes = generalized_eigen(&k, &m, n, n, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), n);
    assert!(modes.windows(2).all(|w| w[0].eigenvalue <= w[1].eigenvalue));
    assert_close(modes[0].frequency_hz, expected_hz, 0.02);

    // Check the eigenpair on the dense matrices and the mass normalisation.
    let phi = &modes[0].vector;
    let mut kphi = vec![0.0; n];
    let mut mphi = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            kphi[i] += k[i * n + j] * phi[j];
            mphi[i] += m[i * n + j] * phi[j];
        }
    }
    let lambda = modes[0].eigenvalue;
    let residual = kphi
        .iter()
        .zip(&mphi)
        .map(|(a, b)| (a - lambda * b).abs())
        .fold(0.0_f64, f64::max);
    let scale = kphi.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
    assert!(residual <= 1e-8 * scale, "eigenpair residual {residual:e}");
    let generalised_mass: f64 = phi.iter().zip(&mphi).map(|(a, b)| a * b).sum();
    assert!((generalised_mass - 1.0).abs() < 1e-12);
}

#[test]
fn singular_stiffness_yields_rigid_body_modes() {
    // Rank-one K: one zero eigenvalue (rigid translation) and one positive.
    let k = vec![1.0, -1.0, -1.0, 1.0];
    let m = vec![1.0, 0.0, 0.0, 1.0];
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    assert!(modes[0].eigenvalue.abs() < 1e-12);
    assert_eq!(modes[0].frequency_hz, 0.0);
    assert!((modes[1].eigenvalue - 2.0).abs() < 1e-10);
    // The zero mode is the translation [1,1].
    assert!((modes[0].vector[0] - modes[0].vector[1]).abs() < 1e-10);
}

#[test]
fn repeated_eigenvalues_stay_orthonormal() {
    let k = vec![2.0, 0.0, 0.0, 2.0];
    let m = vec![1.0, 0.0, 0.0, 1.0];
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    for mode in &modes {
        assert!((mode.eigenvalue - 2.0).abs() < 1e-12);
        let norm = mode.vector.iter().map(|v| v * v).sum::<f64>();
        assert!((norm - 1.0).abs() < 1e-12);
    }
    let dot: f64 = modes[0]
        .vector
        .iter()
        .zip(&modes[1].vector)
        .map(|(a, b)| a * b)
        .sum();
    assert!(dot.abs() < 1e-12);
}

#[test]
fn nev_zero_returns_no_modes_and_nev_gt_n_is_an_error() {
    let k = vec![1.0];
    let m = vec![1.0];
    assert!(
        generalized_eigen(&k, &m, 1, 0, &EigenOptions::default())
            .unwrap()
            .is_empty()
    );
    assert!(matches!(
        generalized_eigen(&k, &m, 1, 2, &EigenOptions::default()),
        Err(DynError::TooManyModes { requested: 2, n: 1 })
    ));
}

#[test]
fn singular_and_non_positive_definite_mass_are_reported() {
    let k = vec![1.0, 0.0, 0.0, 1.0];
    // Singular mass: [[1,1],[1,1]].
    let m_singular = vec![1.0, 1.0, 1.0, 1.0];
    assert!(matches!(
        generalized_eigen(&k, &m_singular, 2, 1, &EigenOptions::default()),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    // Indefinite mass: diag(1,-1).
    let m_indefinite = vec![1.0, 0.0, 0.0, -1.0];
    assert!(matches!(
        generalized_eigen(&k, &m_indefinite, 2, 1, &EigenOptions::default()),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    // Zero mass.
    let m_zero = vec![0.0; 4];
    assert!(matches!(
        generalized_eigen(&k, &m_zero, 2, 1, &EigenOptions::default()),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
}

#[test]
fn input_validation_errors() {
    let k = vec![1.0, 0.0, 0.0, 1.0];
    let m = vec![1.0, 0.0, 0.0, 1.0];
    assert!(matches!(
        generalized_eigen(&[1.0], &m, 2, 1, &EigenOptions::default()),
        Err(DynError::Dimension { matrix: "K", .. })
    ));
    assert!(matches!(
        generalized_eigen(&k, &k, 0, 0, &EigenOptions::default()),
        Err(DynError::EmptySystem)
    ));
    let asymmetric = vec![1.0, 1.0, 0.0, 1.0];
    assert!(matches!(
        generalized_eigen(&asymmetric, &m, 2, 1, &EigenOptions::default()),
        Err(DynError::NotSymmetric { matrix: "K", .. })
    ));
    let mut k_nan = k.clone();
    k_nan[0] = f64::NAN;
    assert!(matches!(
        generalized_eigen(&k_nan, &m, 2, 1, &EigenOptions::default()),
        Err(DynError::NonFinite { matrix: "K", .. })
    ));
    assert!(matches!(
        generalized_eigen(
            &k,
            &m,
            2,
            1,
            &EigenOptions {
                max_iter: 10,
                tol: 0.0
            }
        ),
        Err(DynError::InvalidTolerance { .. })
    ));
}

#[test]
fn indefinite_stiffness_and_jacobi_non_convergence_are_reported() {
    let m = vec![1.0, 0.0, 0.0, 1.0];
    // K = diag(-1, 1) is indefinite.
    let k_indefinite = vec![-1.0, 0.0, 0.0, 1.0];
    assert!(matches!(
        generalized_eigen(&k_indefinite, &m, 2, 2, &EigenOptions::default()),
        Err(DynError::IndefiniteStiffness { .. })
    ));
    // A genuinely coupled matrix with zero sweeps cannot converge.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    assert!(matches!(
        generalized_eigen(
            &k,
            &m,
            2,
            2,
            &EigenOptions {
                max_iter: 0,
                tol: 1e-10
            }
        ),
        Err(DynError::EigenNotConverged { sweeps: 0, .. })
    ));
}
