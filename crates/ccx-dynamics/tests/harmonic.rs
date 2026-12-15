//! Steady-state harmonic response: analytic SDOF amplitude/phase, resonance,
//! a proportionally damped two-DOF system checked against the modal sum, and
//! error paths.

use ccx_dynamics::{DynError, EigenOptions, generalized_eigen, rayleigh_damping, steady_state};

fn amplitude(value: [f64; 2]) -> f64 {
    value[0].hypot(value[1])
}

#[test]
fn sdof_amplitude_and_phase_match_the_analytic_solution() {
    // m = 1, k = 4, c = 0.4 -> ω0 = 2, ζ = 0.1.
    let k = vec![4.0];
    let m = vec![1.0];
    let c = vec![0.4];
    let omegas = vec![0.5, 1.0, 1.5, 2.0, 3.0];
    let response = steady_state(&k, &m, &c, &[1.0], &omegas, 1).unwrap();
    assert_eq!(response.len(), omegas.len());

    for (entry, &omega) in response.iter().zip(&omegas) {
        let st = k[0] - omega * omega * m[0];
        let damp = omega * c[0];
        let den = st * st + damp * damp;
        let expected_amp = 1.0 / den.sqrt();
        let expected_re = st / den;
        let expected_im = -damp / den;
        let value = entry.displacement[0];
        assert!(
            (amplitude(value) - expected_amp).abs() < 1e-12,
            "ω={omega}: |u|={} expected {expected_amp}",
            amplitude(value)
        );
        assert!((value[0] - expected_re).abs() < 1e-12);
        assert!((value[1] - expected_im).abs() < 1e-12);
    }
}

#[test]
fn resonance_amplitude_and_phase() {
    // At ω = ω0 = 2 the SDOF response is 1/(cω0) = 1.25 and lags by 90°.
    let response = steady_state(&[4.0], &[1.0], &[0.4], &[1.0], &[2.0], 1).unwrap();
    let u = response[0].displacement[0];
    assert!((amplitude(u) - 1.25).abs() < 1e-12);
    assert!(u[0].abs() < 1e-12);
    assert!((u[1] + 1.25).abs() < 1e-12);
}

#[test]
fn two_dof_proportional_damping_matches_the_modal_sum() {
    // K = [[2,-1],[-1,2]], M = [[2,1],[1,2]], C = αM + βK.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let alpha = 0.05;
    let beta = 0.02;
    let c = rayleigh_damping(&k, &m, 2, alpha, beta);
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    let force = [1.0, -0.5];

    for &omega in &[0.3, 0.6, 1.0, 1.7, 2.5] {
        let response = steady_state(&k, &m, &c, &force, &[omega], 2).unwrap();
        let u = &response[0].displacement;

        // u = Σ_j φ_j (φ_jᵀ f) / (ω_j² − ω² + 2iζ_jω_jω).
        let mut re = [0.0_f64; 2];
        let mut im = [0.0_f64; 2];
        for mode in &modes {
            let wj = mode.eigenvalue.sqrt();
            let zeta = alpha / (2.0 * wj) + beta * wj / 2.0;
            let modal_force: f64 = mode.vector.iter().zip(&force).map(|(phi, f)| phi * f).sum();
            let a = wj * wj - omega * omega;
            let b = 2.0 * zeta * wj * omega;
            let den = a * a + b * b;
            let factor_re = modal_force * a / den;
            let factor_im = -modal_force * b / den;
            for i in 0..2 {
                re[i] += mode.vector[i] * factor_re;
                im[i] += mode.vector[i] * factor_im;
            }
        }
        for i in 0..2 {
            assert!(
                (u[i][0] - re[i]).abs() < 1e-10,
                "ω={omega} dof {i}: re {} vs {re:?}",
                u[i][0]
            );
            assert!(
                (u[i][1] - im[i]).abs() < 1e-10,
                "ω={omega} dof {i}: im {} vs {im:?}",
                u[i][1]
            );
        }
    }
}

#[test]
fn static_limit_is_the_inverse_of_the_stiffness_matrix() {
    // ω = 0 gives K u = f.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let c = vec![0.0; 4];
    let response = steady_state(&k, &m, &c, &[1.0, 0.0], &[0.0], 2).unwrap();
    let u = &response[0].displacement;
    // K⁻¹ = 1/3 [[2,1],[1,2]].
    assert!((u[0][0] - 2.0 / 3.0).abs() < 1e-13);
    assert!((u[1][0] - 1.0 / 3.0).abs() < 1e-13);
    assert!(u.iter().all(|v| v[1].abs() < 1e-13));
}

#[test]
fn invalid_inputs_are_reported() {
    let k = vec![1.0];
    let m = vec![1.0];
    let c = vec![0.1];
    assert!(matches!(
        steady_state(&k, &m, &c, &[1.0], &[1.0], 0),
        Err(DynError::EmptySystem)
    ));
    assert!(matches!(
        steady_state(&k, &m, &c, &[1.0], &[-1.0], 1),
        Err(DynError::InvalidFrequency { .. })
    ));
    assert!(matches!(
        steady_state(&k, &m, &c, &[1.0], &[f64::NAN], 1),
        Err(DynError::InvalidFrequency { .. })
    ));
    assert!(matches!(
        steady_state(&k, &m, &c, &[1.0, 0.0], &[1.0], 1),
        Err(DynError::Length { name: "f_amp", .. })
    ));
    assert!(matches!(
        steady_state(&[1.0, 0.0, 0.0, 1.0], &m, &c, &[1.0], &[1.0], 1),
        Err(DynError::Dimension { matrix: "K", .. })
    ));
    // Zero dynamic stiffness at ω² = k/m, zero damping: singular.
    assert!(matches!(
        steady_state(&[1.0], &[1.0], &[0.0], &[1.0], &[1.0], 1),
        Err(DynError::SingularMatrix { .. })
    ));
    // Non-symmetric stiffness is rejected.
    let asymmetric = vec![1.0, 1.0, 0.0, 1.0];
    assert!(matches!(
        steady_state(
            &asymmetric,
            &[1.0, 0.0, 0.0, 1.0],
            &[0.0; 4],
            &[1.0, 0.0],
            &[1.0],
            2
        ),
        Err(DynError::NotSymmetric { matrix: "K", .. })
    ));
}
