//! Rayleigh damping: matrix construction and the resulting modal damping
//! ratios, following `src/dyna.c`.

use ccx_dynamics::{EigenOptions, generalized_eigen, rayleigh_damping};

#[test]
fn rayleigh_matrix_is_alpha_m_plus_beta_k() {
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let alpha = 0.1;
    let beta = 0.05;
    let c = rayleigh_damping(&k, &m, 2, alpha, beta);
    for i in 0..4 {
        let expected = alpha * m[i] + beta * k[i];
        assert!((c[i] - expected).abs() < 1e-14);
    }
    assert_eq!(c.len(), 4);
    // Symmetric input gives symmetric damping.
    assert!((c[1] - c[2]).abs() < 1e-15);
}

#[test]
fn modal_damping_ratio_is_alpha_over_2omega_plus_beta_omega_over_2() {
    // Coupled 2-dof system with analytic eigenvalues 1/3 and 3.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let alpha = 0.08;
    let beta = 0.03;
    let c = rayleigh_damping(&k, &m, 2, alpha, beta);
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();

    for mode in &modes {
        let phi = &mode.vector;
        let cphi = [c[0] * phi[0] + c[1] * phi[1], c[2] * phi[0] + c[3] * phi[1]];
        let modal_damping: f64 = phi[0] * cphi[0] + phi[1] * cphi[1];
        let omega = mode.eigenvalue.sqrt();
        let zeta = modal_damping / (2.0 * omega);
        let expected = alpha / (2.0 * omega) + beta * omega / 2.0;
        assert!(
            (zeta - expected).abs() < 1e-12,
            "mode ω={omega}: ζ={zeta}, expected {expected}"
        );
    }
}

#[test]
fn sdof_modal_ratio_with_one_matrix_entry() {
    let k = vec![4.0];
    let m = vec![1.0];
    let alpha = 0.2;
    let beta = 0.01;
    let c = rayleigh_damping(&k, &m, 1, alpha, beta);
    assert!((c[0] - (alpha + 4.0 * beta)).abs() < 1e-15);
    let omega = 2.0;
    let zeta = c[0] / (2.0 * omega);
    assert!((zeta - (alpha / (2.0 * omega) + beta * omega / 2.0)).abs() < 1e-15);
}

#[test]
fn invalid_inputs_return_an_empty_vector() {
    assert!(rayleigh_damping(&[1.0], &[1.0], 0, 0.1, 0.1).is_empty());
    assert!(rayleigh_damping(&[1.0], &[1.0, 1.0, 1.0, 1.0], 2, 0.1, 0.1).is_empty());
    assert!(rayleigh_damping(&[1.0], &[1.0], 1, f64::NAN, 0.1).is_empty());
    assert!(rayleigh_damping(&[1.0], &[1.0], 1, 0.1, f64::INFINITY).is_empty());
}
