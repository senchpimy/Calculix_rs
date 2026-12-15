//! Explicit central-difference tests: analytic SDOF response, the stability
//! limit `Δt < 2/ω_max`, discrete energy behaviour, damping and errors.

use ccx_dynamics::{DynError, NewmarkOptions, central_difference, rayleigh_damping};

fn options(dt: f64, steps: usize) -> NewmarkOptions {
    NewmarkOptions {
        dt,
        steps,
        ..NewmarkOptions::default()
    }
}

#[test]
fn sdof_matches_the_exact_cosine_solution() {
    // m = 1, k = 1 -> ω = 1, u = cos(t).
    let steps = 1000;
    let dt = std::f64::consts::TAU / steps as f64;
    let f = vec![0.0; steps];
    let result = central_difference(
        &[1.0],
        &[1.0],
        None,
        &f,
        &[1.0],
        &[0.0],
        &options(dt, steps),
    )
    .unwrap();
    let mut worst = 0.0_f64;
    for (s, u) in result.iter().enumerate() {
        let t = (s + 1) as f64 * dt;
        worst = worst.max((u[0] - t.cos()).abs());
    }
    assert!(worst < 1e-5, "max error over one period = {worst:e}");
}

#[test]
fn stability_limit_is_two_over_omega_max() {
    // SDOF ω = 1: Δt = 1.9 is stable, Δt = 2.1 is not.
    let steps = 200;
    let f = vec![0.0; steps];

    let stable = central_difference(
        &[1.0],
        &[1.0],
        None,
        &f,
        &[1.0],
        &[0.0],
        &options(1.9, steps),
    )
    .unwrap();
    let stable_peak = stable.iter().map(|u| u[0].abs()).fold(0.0_f64, f64::max);
    assert!(
        stable_peak < 1.5,
        "Δt = 1.9 should be stable, peak = {stable_peak}"
    );

    let unstable = central_difference(
        &[1.0],
        &[1.0],
        None,
        &f,
        &[1.0],
        &[0.0],
        &options(2.1, steps),
    )
    .unwrap();
    let unstable_peak = unstable.iter().map(|u| u[0].abs()).fold(0.0_f64, f64::max);
    assert!(
        unstable_peak > 1e3,
        "Δt = 2.1 should be unstable, peak = {unstable_peak}"
    );
}

#[test]
fn energy_does_not_drift_without_damping() {
    // Two coupled dofs; energy from displacement history with the central
    // difference velocity (u_{n+1} − u_{n−1})/(2Δt).
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let u0 = vec![1.0, -0.5];
    let v0 = vec![0.2, 0.0];
    let steps = 2000;
    let dt = 0.01;
    let f = vec![0.0; 2 * steps];
    let result = central_difference(&k, &m, None, &f, &u0, &v0, &options(dt, steps)).unwrap();

    let energy = |u: &[f64], v: &[f64]| {
        let mut kinetic = 0.0;
        let mut potential = 0.0;
        for i in 0..2 {
            for j in 0..2 {
                kinetic += 0.5 * v[i] * m[i * 2 + j] * v[j];
                potential += 0.5 * u[i] * k[i * 2 + j] * u[j];
            }
        }
        kinetic + potential
    };
    let initial = energy(&u0, &v0);

    let mut worst = 0.0_f64;
    for s in 0..(steps - 1) {
        let v: Vec<f64> = (0..2)
            .map(|i| {
                (result[s + 1][i] - if s == 0 { u0[i] } else { result[s - 1][i] }) / (2.0 * dt)
            })
            .collect();
        let total = energy(&result[s], &v);
        worst = worst.max((total - initial).abs() / initial);
    }
    assert!(worst < 1e-3, "relative energy deviation = {worst:e}");
}

#[test]
fn damped_response_decays() {
    let k = vec![4.0];
    let m = vec![1.0];
    let c = rayleigh_damping(&k, &m, 1, 0.4, 0.0);
    let steps = 4000;
    let dt = 0.005;
    let f = vec![0.0; steps];
    let result =
        central_difference(&k, &m, Some(&c), &f, &[1.0], &[0.0], &options(dt, steps)).unwrap();
    let peak_early = result[..200]
        .iter()
        .map(|u| u[0].abs())
        .fold(0.0_f64, f64::max);
    let peak_late = result[steps - 200..]
        .iter()
        .map(|u| u[0].abs())
        .fold(0.0_f64, f64::max);
    assert!(
        peak_late < 0.5 * peak_early,
        "early {peak_early}, late {peak_late}"
    );
}

#[test]
fn invalid_inputs_are_reported() {
    let k = vec![1.0];
    let m = vec![1.0];
    let f = vec![0.0];
    for dt in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            central_difference(&k, &m, None, &f, &[0.0], &[0.0], &options(dt, 1)),
            Err(DynError::InvalidTimeStep { .. })
        ));
    }
    assert!(matches!(
        central_difference(&k, &[0.0], None, &f, &[0.0], &[0.0], &options(1.0, 1)),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    assert!(matches!(
        central_difference(&k, &m, None, &[0.0, 0.0], &[0.0], &[0.0], &options(1.0, 1)),
        Err(DynError::Length { name: "f", .. })
    ));
    let asymmetric = vec![0.0, 1.0, 0.0, 0.0];
    assert!(matches!(
        central_difference(
            &[1.0, 0.0, 0.0, 1.0],
            &[1.0, 0.0, 0.0, 1.0],
            Some(&asymmetric),
            &[0.0; 2],
            &[0.0; 2],
            &[0.0; 2],
            &options(1.0, 1)
        ),
        Err(DynError::NotSymmetric { matrix: "C", .. })
    ));
    assert!(matches!(
        central_difference(&k, &m, None, &[], &[], &[], &options(1.0, 0)),
        Err(DynError::EmptySystem)
    ));
}
