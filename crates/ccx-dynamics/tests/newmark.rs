//! Newmark-β integration tests: exact SDOF response, second-order period
//! error, energy conservation, forced response and error paths.

use ccx_dynamics::{DynError, NewmarkOptions, newmark, rayleigh_damping};

fn options(dt: f64, steps: usize) -> NewmarkOptions {
    NewmarkOptions {
        dt,
        steps,
        ..NewmarkOptions::default()
    }
}

#[test]
fn sdof_matches_exact_harmonic_solution() {
    // m = 1, k = 1 -> ω = 1, exact u = cos(t) for u0 = 1, v0 = 0.
    let k = vec![1.0];
    let m = vec![1.0];
    let steps = 1000;
    let dt = std::f64::consts::TAU / steps as f64;
    let f = vec![0.0; steps];
    let result = newmark(&k, &m, None, &f, &[1.0], &[0.0], &options(dt, steps)).unwrap();
    assert_eq!(result.len(), steps);
    let mut max_error = 0.0_f64;
    for (s, u) in result.iter().enumerate() {
        let time = (s + 1) as f64 * dt;
        max_error = max_error.max((u[0] - time.cos()).abs());
    }
    assert!(
        max_error < 1e-4,
        "max error over one period = {max_error:e}"
    );
}

#[test]
fn period_error_is_second_order() {
    // Same oscillator, one full period, refined time steps.
    let k = vec![1.0];
    let m = vec![1.0];
    let mut errors = Vec::new();
    for steps in [200usize, 400, 800] {
        let dt = std::f64::consts::TAU / steps as f64;
        let f = vec![0.0; steps];
        let result = newmark(&k, &m, None, &f, &[1.0], &[0.0], &options(dt, steps)).unwrap();
        let mut max_error = 0.0_f64;
        for (s, u) in result.iter().enumerate() {
            let time = (s + 1) as f64 * dt;
            max_error = max_error.max((u[0] - time.cos()).abs());
        }
        errors.push(max_error);
    }
    let ratio_1 = errors[0] / errors[1];
    let ratio_2 = errors[1] / errors[2];
    assert!(
        (3.4..4.6).contains(&ratio_1) && (3.4..4.6).contains(&ratio_2),
        "expected O(dt²) convergence, got ratios {ratio_1:.3} and {ratio_2:.3} (errors {errors:?})"
    );
}

#[test]
fn energy_is_conserved_without_damping() {
    // Two coupled dofs, free vibration.
    let k = vec![2.0, -1.0, -1.0, 2.0];
    let m = vec![2.0, 1.0, 1.0, 2.0];
    let u0 = vec![1.0, -0.5];
    let v0 = vec![0.2, 0.0];
    let steps = 5000;
    let dt = 0.01;
    let f = vec![0.0; 2 * steps];
    let result = newmark(&k, &m, None, &f, &u0, &v0, &options(dt, steps)).unwrap();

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
    assert!(initial > 0.0);

    // For the average-acceleration method (β=1/4, γ=1/2) the displacement
    // increment satisfies u_{n+1}-u_n = Δt (v_n+v_{n+1})/2, so the velocity
    // history follows exactly from the displacements and v0.  This checks the
    // reported *displacements* against the physical energy, independently of
    // the integrator internals.
    let mut v_previous = v0.clone();
    let mut u_previous = u0.clone();
    let mut worst = 0.0_f64;
    for u in &result {
        let v_new: Vec<f64> = (0..2)
            .map(|i| 2.0 * (u[i] - u_previous[i]) / dt - v_previous[i])
            .collect();
        let total = energy(u, &v_new);
        worst = worst.max((total - initial).abs() / initial);
        u_previous = u.clone();
        v_previous = v_new;
    }
    assert!(worst < 1e-6, "relative energy drift = {worst:e}");
}

#[test]
fn damped_sdof_matches_exact_solution() {
    // m = 1, k = 4 -> ω = 2.  Rayleigh damping with ζ = 0.045.
    let k = vec![4.0];
    let m = vec![1.0];
    let alpha = 0.1;
    let beta = 0.02;
    let c = rayleigh_damping(&k, &m, 1, alpha, beta);
    let c0 = c[0];
    assert!((c0 - 0.18).abs() < 1e-14);

    let omega = 2.0;
    let zeta = c0 / (2.0 * omega);
    let omega_d = omega * (1.0 - zeta * zeta).sqrt();
    let steps = 2000;
    let dt = std::f64::consts::TAU / omega / steps as f64;
    let f = vec![0.0; steps];
    let result = newmark(&k, &m, Some(&c), &f, &[1.0], &[0.0], &options(dt, steps)).unwrap();

    let mut max_error = 0.0_f64;
    for (s, u) in result.iter().enumerate() {
        let t = (s + 1) as f64 * dt;
        let exact = (-zeta * omega * t).exp()
            * ((omega_d * t).cos() + (zeta * omega / omega_d) * (omega_d * t).sin());
        max_error = max_error.max((u[0] - exact).abs());
    }
    assert!(
        max_error < 1e-5,
        "max damped-response error = {max_error:e}"
    );
}

#[test]
fn forced_response_reaches_static_equilibrium() {
    // Constant force F = 4 with k = 4, damped so the transient decays.
    let k = vec![4.0];
    let m = vec![1.0];
    let c = rayleigh_damping(&k, &m, 1, 0.6, 0.0);
    let steps = 4000;
    let dt = 0.01;
    let f = vec![4.0; steps];
    let result = newmark(&k, &m, Some(&c), &f, &[0.0], &[0.0], &options(dt, steps)).unwrap();
    let last = result.last().unwrap()[0];
    assert!((last - 1.0).abs() < 1e-5, "static limit = {last}");
}

#[test]
fn zero_steps_returns_empty_history() {
    let result = newmark(&[1.0], &[1.0], None, &[], &[0.0], &[0.0], &options(1.0, 0)).unwrap();
    assert!(result.is_empty());
}

#[test]
fn invalid_time_step_and_parameters_are_reported() {
    let k = vec![1.0];
    let m = vec![1.0];
    let f = vec![0.0];
    for dt in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            newmark(&k, &m, None, &f, &[0.0], &[0.0], &options(dt, 1)),
            Err(DynError::InvalidTimeStep { .. })
        ));
    }
    for (beta, gamma) in [(0.0, 0.5), (-0.25, 0.5), (0.25, -0.1), (0.25, 1.5)] {
        let opts = NewmarkOptions {
            dt: 1.0,
            steps: 1,
            beta,
            gamma,
        };
        assert!(matches!(
            newmark(&k, &m, None, &f, &[0.0], &[0.0], &opts),
            Err(DynError::InvalidNewmarkParameter { .. })
        ));
    }
}

#[test]
fn mass_and_damping_validation() {
    let k = vec![1.0];
    let f = vec![0.0];
    assert!(matches!(
        newmark(&k, &[0.0], None, &f, &[0.0], &[0.0], &options(1.0, 1)),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    assert!(matches!(
        newmark(&k, &[-1.0], None, &f, &[0.0], &[0.0], &options(1.0, 1)),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    // Asymmetric damping matrix.
    let c = vec![0.0, 1.0, 0.0, 0.0];
    assert!(matches!(
        newmark(
            &[1.0, 0.0, 0.0, 1.0],
            &[1.0, 0.0, 0.0, 1.0],
            Some(&c),
            &[0.0; 2],
            &[0.0, 0.0],
            &[0.0, 0.0],
            &options(1.0, 1)
        ),
        Err(DynError::NotSymmetric { matrix: "C", .. })
    ));
    // Wrong load length and non-finite load.
    assert!(matches!(
        newmark(
            &k,
            &[1.0],
            None,
            &[0.0, 0.0],
            &[0.0],
            &[0.0],
            &options(1.0, 1)
        ),
        Err(DynError::Length { name: "f", .. })
    ));
    assert!(matches!(
        newmark(
            &k,
            &[1.0],
            None,
            &[f64::NAN],
            &[0.0],
            &[0.0],
            &options(1.0, 1)
        ),
        Err(DynError::NonFiniteVector { name: "f", .. })
    ));
}

#[test]
fn singular_effective_system_is_reported() {
    // K_eff = k + m/(βΔt²) + γ c/(βΔt); choose c to cancel it exactly.
    let beta = 0.25;
    let gamma = 0.5;
    let dt = 1.0;
    let k = vec![1.0];
    let m = vec![1.0];
    let force = vec![0.0];
    let c_value = -(1.0 + 1.0 / (beta * dt * dt)) * beta * dt / gamma;
    let c = vec![c_value];
    let opts = NewmarkOptions {
        dt,
        steps: 1,
        beta,
        gamma,
    };
    assert!(matches!(
        newmark(&k, &m, Some(&c), &force, &[0.0], &[0.0], &opts),
        Err(DynError::SingularEffectiveSystem { step: 1, dof: 0 })
    ));
}
