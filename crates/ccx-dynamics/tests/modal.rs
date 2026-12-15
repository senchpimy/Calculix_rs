//! Modal superposition tests: exact reproduction of the direct Newmark
//! solution for a complete, proportionally damped mode set, damping ratios,
//! piecewise-linear loading and error paths.

use ccx_dynamics::{
    DynError, EigenOptions, ModalOptions, Mode, NewmarkOptions, generalized_eigen,
    modal_superposition, newmark, rayleigh_damping,
};

fn options(steps: usize, dt: f64) -> ModalOptions {
    ModalOptions {
        steps,
        dt,
        damping_ratio: None,
    }
}

#[test]
fn modal_superposition_matches_direct_newmark() {
    // K = [[2,-1],[-1,2]], M = [[2,1],[1,2]], eigenvalues 1/3 and 3.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let modes = generalized_eigen(&k, &m, 2, 2, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), 2);

    // Proportional damping handled through the modal ratios.
    let alpha = 0.1;
    let beta = 0.01;
    let c = rayleigh_damping(&k, &m, 2, alpha, beta);
    let ratios: Vec<f64> = modes
        .iter()
        .map(|mode| {
            let omega = mode.eigenvalue.sqrt();
            alpha / (2.0 * omega) + beta * omega / 2.0
        })
        .collect();

    let steps = 10_000;
    let dt = 2.0e-6;
    let mut f = vec![0.0; 2 * steps];
    for step in 0..steps {
        let t = (step + 1) as f64 * dt;
        f[2 * step] = (2.0 * t).sin();
        f[2 * step + 1] = 0.5 * (3.0 * t).cos();
    }

    let modal = modal_superposition(
        &k,
        &m,
        &f,
        2,
        &modes,
        &ModalOptions {
            steps,
            dt,
            damping_ratio: Some(ratios),
        },
    )
    .unwrap();
    assert_eq!(modal.len(), steps);

    let direct = newmark(
        &k,
        &m,
        Some(&c),
        &f,
        &[0.0, 0.0],
        &[0.0, 0.0],
        &NewmarkOptions {
            dt,
            steps,
            ..NewmarkOptions::default()
        },
    )
    .unwrap();

    let mut worst = 0.0_f64;
    let mut peak = 0.0_f64;
    for (a, b) in modal.iter().zip(&direct) {
        for (x, y) in a.iter().zip(b) {
            worst = worst.max((x - y).abs());
            peak = peak.max(x.abs());
        }
    }
    assert!(
        peak > 1e-5,
        "response is too small to be meaningful: {peak:e}"
    );
    assert!(
        worst < 1e-8,
        "modal vs direct Newmark difference = {worst:e}"
    );
}

#[test]
fn piecewise_linear_load_is_integrated_exactly() {
    // q̈ + q = t, q(0) = q̇(0) = 0 -> q = t − sin t.
    // CalculiX documents the modal dynamic result as exact for piecewise
    // linear loading (doc/CalculiX.tex, "Modal dynamic analysis").
    let k = vec![1.0];
    let m = vec![1.0];
    let modes = generalized_eigen(&k, &m, 1, 1, &EigenOptions::default()).unwrap();
    for &dt in &[0.1_f64, 0.03] {
        let steps = (2.0 / dt).round() as usize;
        let f: Vec<f64> = (0..steps).map(|s| (s + 1) as f64 * dt).collect();
        let response = modal_superposition(&k, &m, &f, 1, &modes, &options(steps, dt)).unwrap();
        let mut worst = 0.0_f64;
        for (s, u) in response.iter().enumerate() {
            let t = (s + 1) as f64 * dt;
            worst = worst.max((u[0] - (t - t.sin())).abs());
        }
        assert!(worst < 1e-12, "piecewise-linear error {worst:e} at dt={dt}");
    }
}

#[test]
fn modal_superposition_matches_direct_newmark_three_modes() {
    // Three uncoupled oscillators: modes are the unit vectors, ω = 1, 2, 3.
    let k = vec![1.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 9.0];
    let m = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let modes = generalized_eigen(&k, &m, 3, 3, &EigenOptions::default()).unwrap();
    let steps = 10_000;
    let dt = 2.0e-6;
    let mut f = vec![0.0; 3 * steps];
    for step in 0..steps {
        let t = (step + 1) as f64 * dt;
        f[3 * step] = t.sin();
        f[3 * step + 1] = (1.5 * t).sin();
        f[3 * step + 2] = 0.25;
    }
    let modal = modal_superposition(&k, &m, &f, 3, &modes, &options(steps, dt)).unwrap();
    let direct = newmark(
        &k,
        &m,
        None,
        &f,
        &[0.0; 3],
        &[0.0; 3],
        &NewmarkOptions {
            dt,
            steps,
            ..NewmarkOptions::default()
        },
    )
    .unwrap();
    let mut worst = 0.0_f64;
    for (a, b) in modal.iter().zip(&direct) {
        for (x, y) in a.iter().zip(b) {
            worst = worst.max((x - y).abs());
        }
    }
    assert!(worst < 1e-8, "three-mode difference = {worst:e}");
}

#[test]
fn damping_ratio_reproduces_an_overdamped_sdof() {
    // m = 1, k = 1, ζ = 1.2: analytic q(0)=1, q̇(0)=0.
    let k = vec![1.0];
    let m = vec![1.0];
    let modes = generalized_eigen(&k, &m, 1, 1, &EigenOptions::default()).unwrap();
    // The modal initial conditions are zero in this API, so drive the system
    // with an impulse-like short load and check it decays without oscillation
    // (the supercritical branch must stay finite and monotone after the pulse).
    let steps = 400;
    let dt = 0.01;
    let mut f = vec![0.0; steps];
    for value in f.iter_mut().take(5) {
        *value = 1.0 / dt;
    }
    let response = modal_superposition(
        &k,
        &m,
        &f,
        1,
        &modes,
        &ModalOptions {
            steps,
            dt,
            damping_ratio: Some(vec![1.2]),
        },
    )
    .unwrap();
    assert!(response.iter().all(|u| u[0].is_finite()));
    let peak = response.iter().map(|u| u[0]).fold(0.0_f64, f64::max);
    assert!(peak > 0.0);
    // Overdamped response cannot change sign.
    assert!(response.iter().all(|u| u[0] >= -1e-12));
}

#[test]
fn zero_steps_returns_empty_history() {
    let modes = vec![Mode {
        eigenvalue: 1.0,
        frequency_hz: 1.0 / std::f64::consts::TAU,
        vector: vec![1.0],
    }];
    let result = modal_superposition(&[1.0], &[1.0], &[], 1, &modes, &options(0, 1.0)).unwrap();
    assert!(result.is_empty());
}

#[test]
fn invalid_inputs_are_reported() {
    let k = vec![1.0];
    let m = vec![1.0];
    let modes = generalized_eigen(&k, &m, 1, 1, &EigenOptions::default()).unwrap();

    assert!(matches!(
        modal_superposition(&k, &m, &[0.0], 1, &modes, &options(1, 0.0)),
        Err(DynError::InvalidTimeStep { .. })
    ));
    assert!(matches!(
        modal_superposition(&k, &m, &[0.0, 0.0], 1, &modes, &options(1, 1.0)),
        Err(DynError::Length { name: "f", .. })
    ));
    assert!(matches!(
        modal_superposition(&k, &m, &[0.0], 1, &[], &options(1, 1.0)),
        Err(DynError::NoModes)
    ));
    assert!(matches!(
        modal_superposition(
            &k,
            &m,
            &[0.0],
            1,
            &modes,
            &ModalOptions {
                steps: 1,
                dt: 1.0,
                damping_ratio: Some(vec![-0.1]),
            }
        ),
        Err(DynError::InvalidDampingRatio { index: 0, .. })
    ));
    assert!(
        modal_superposition(
            &k,
            &m,
            &[0.0],
            1,
            &modes,
            &ModalOptions {
                steps: 1,
                dt: 1.0,
                damping_ratio: Some(vec![0.1, 0.2]),
            }
        )
        .is_ok(),
        "extra damping ratios are ignored, exactly like src/dyna.c"
    );
    let wrong = vec![Mode {
        eigenvalue: 1.0,
        frequency_hz: 1.0,
        vector: vec![1.0, 2.0],
    }];
    assert!(matches!(
        modal_superposition(&k, &m, &[0.0], 1, &wrong, &options(1, 1.0)),
        Err(DynError::Length {
            name: "mode vector",
            ..
        })
    ));
}
