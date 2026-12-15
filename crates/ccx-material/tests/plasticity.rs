//! Small-strain J2 plasticity: yield, hardening, unloading and tangent.

use ccx_material::{Constitutive, Hardening, MaterialError, State, Strain6, VonMises, von_mises};

fn mu_of(vm: &VonMises) -> f64 {
    vm.lame().1
}

/// Isochoric uniaxial strain path `(eps, -eps/2, -eps/2)`.
///
/// It is a convenient material-point path for J2: the stress is purely
/// deviatoric and `q = 3 mu eps` in the elastic range.
fn isochoric(eps: f64) -> Strain6 {
    [eps, -0.5 * eps, -0.5 * eps, 0.0, 0.0, 0.0]
}

#[test]
fn perfect_plasticity_yields_exactly_at_sigma_y() {
    let e = 200_000.0;
    let nu = 0.3;
    let sy = 200.0;
    let vm = VonMises::new(e, nu, vec![(0.0, sy)], Hardening::Isotropic).unwrap();
    let mu = mu_of(&vm);
    let eps_y = sy / (3.0 * mu);

    let mut state = State::new();
    let mut previous_q = 0.0;
    for step in 1..=40 {
        let eps = 0.002 * step as f64 / 40.0;
        let (sigma, _, new_state) = vm.stress(&isochoric(eps), &state);
        let q = von_mises(&sigma);

        if eps <= eps_y * (1.0 - 1e-12) {
            assert!((q - 3.0 * mu * eps).abs() < 1e-8 * sy, "elastic branch");
            assert!((sigma[0] - 2.0 * mu * eps).abs() < 1e-8 * sy);
        } else {
            assert!((q - sy).abs() < 1e-9 * sy, "q={q}, expected {sy}");
            assert!((sigma[0] - 2.0 * sy / 3.0).abs() < 1e-9 * sy);
            assert!((sigma[1] + sy / 3.0).abs() < 1e-9 * sy);
        }
        assert!(q + 1e-10 >= previous_q - 1e-9, "stress must not decrease");
        previous_q = q;
        state = new_state;
    }

    // No hardening: the yield surface stays at sy and ep is the plastic part
    // of the imposed isochoric axial strain.
    let (_, slope) = vm.yield_at(state.equivalent_plastic_strain);
    assert_eq!(slope, 0.0);
    let (sigma, _, _) = vm.stress(&isochoric(0.002), &state);
    assert!((von_mises(&sigma) - sy).abs() < 1e-9 * sy);
    assert!((state.equivalent_plastic_strain - (0.002 - eps_y)).abs() < 1e-8);
}

#[test]
fn bilinear_isotropic_hardening_matches_analytic_curve() {
    let e = 210_000.0;
    let nu = 0.3;
    let sy0 = 200.0;
    let hardening_modulus = 2000.0;
    let vm = VonMises::new(
        e,
        nu,
        vec![(0.0, sy0), (0.05, sy0 + hardening_modulus * 0.05)],
        Hardening::Isotropic,
    )
    .unwrap();
    let mu = mu_of(&vm);
    let eps_y = sy0 / (3.0 * mu);

    let mut state = State::new();
    for step in 1..=100 {
        let eps = 0.01 * step as f64 / 100.0;
        let (sigma, _, new_state) = vm.stress(&isochoric(eps), &state);

        let (q_expected, ep_expected) = if eps <= eps_y {
            (3.0 * mu * eps, 0.0)
        } else {
            let ep = (3.0 * mu * eps - sy0) / (3.0 * mu + hardening_modulus);
            (sy0 + hardening_modulus * ep, ep)
        };
        let q = von_mises(&sigma);
        assert!(
            (q - q_expected).abs() < 1e-9 * q_expected.max(1.0),
            "step {step}: q={q}, expected {q_expected}"
        );
        assert!(
            (new_state.equivalent_plastic_strain - ep_expected).abs() < 1e-10,
            "step {step}: ep={}, expected {ep_expected}",
            new_state.equivalent_plastic_strain
        );
        assert!((sigma[0] - 2.0 * q / 3.0).abs() < 1e-9 * q.max(1.0));
        // Plastic flow is isochoric: lateral plastic strain is -ep/2.
        assert!(
            (new_state.plastic_strain[0] - ep_expected).abs() < 1e-10
                && (new_state.plastic_strain[1] + 0.5 * ep_expected).abs() < 1e-10
        );
        state = new_state;
    }
}

#[test]
fn unloading_is_elastic_and_leaves_permanent_strain() {
    let vm = VonMises::new(
        210_000.0,
        0.3,
        vec![(0.0, 200.0), (0.05, 300.0)],
        Hardening::Isotropic,
    )
    .unwrap();

    let mut state = State::new();
    let eps_peak = 0.006;
    for step in 1..=60 {
        let eps = eps_peak * step as f64 / 60.0;
        let (_, _, s) = vm.stress(&isochoric(eps), &state);
        state = s;
    }
    let (sigma_peak, _, state_peak) = vm.stress(&isochoric(eps_peak), &state);
    assert!(state_peak.equivalent_plastic_strain > 0.0);
    assert!(von_mises(&sigma_peak) > 200.0);

    // Total strain equal to the plastic strain -> zero elastic strain, zero
    // stress, state unchanged (purely elastic unloading).
    let (sigma_zero, _, state_zero) = vm.stress(&state_peak.plastic_strain, &state_peak);
    assert!(
        sigma_zero.iter().all(|s| s.abs() < 1e-8),
        "residual stress after unloading: {sigma_zero:?}"
    );
    assert_eq!(state_zero, state_peak);
    assert!(
        state_peak.plastic_strain[0] > 0.0,
        "permanent plastic strain must remain"
    );

    // Reloading to the same total strain reproduces the same state and stress
    // (isotropic hardening has no Bauschinger effect in the state variables).
    let (sigma_reload, _, state_reload) = vm.stress(&isochoric(eps_peak), &state_zero);
    for i in 0..6 {
        assert!((sigma_reload[i] - sigma_peak[i]).abs() < 1e-10);
    }
    assert_eq!(state_reload, state_peak);
}

#[test]
fn reverse_loading_yields_at_the_same_isotropic_radius() {
    let vm = VonMises::new(
        210_000.0,
        0.3,
        vec![(0.0, 200.0), (0.05, 300.0)],
        Hardening::Isotropic,
    )
    .unwrap();

    // Forward plastic loading.
    let mut state = State::new();
    for step in 1..=60 {
        let eps = 0.006 * step as f64 / 60.0;
        let (_, _, s) = vm.stress(&isochoric(eps), &state);
        state = s;
    }
    // Elastic unloading to zero stress.
    let (_, _, zero_state) = vm.stress(&state.plastic_strain, &state);
    let ep0 = zero_state.equivalent_plastic_strain;
    let radius = vm.yield_at(ep0).0;

    // Reverse loading from zero stress.  The first plastic step must occur
    // when the von Mises stress reaches +radius (isotropic, no Bauschinger
    // reduction) and the plastic strain must decrease.
    let mut current = zero_state.clone();
    let mut yielded = false;
    for step in 1..=200 {
        let a = 0.004 * step as f64 / 200.0;
        let mut strain = zero_state.plastic_strain;
        let reverse = isochoric(-a);
        for i in 0..6 {
            strain[i] += reverse[i];
        }
        let (sigma, _, next) = vm.stress(&strain, &current);
        let q = von_mises(&sigma);
        if next.equivalent_plastic_strain > current.equivalent_plastic_strain + 1e-14 {
            yielded = true;
            let radius_new = vm.yield_at(next.equivalent_plastic_strain).0;
            assert!(
                (q - radius_new).abs() < 1e-8 * radius_new,
                "reverse yield at q={q}, expected {radius_new}"
            );
            // Isotropic: the radius does not drop, so there is no Bauschinger
            // reduction.  The first plastic step only increases it slightly.
            assert!(radius_new >= radius - 1e-12);
            assert!(radius_new - radius < 0.05, "unexpected radius jump");
            assert!(next.plastic_strain[0] < current.plastic_strain[0]);
            break;
        }
        assert!(
            q <= radius + 1e-9 * radius,
            "q={q} exceeded radius {radius}"
        );
        current = next;
    }
    assert!(yielded, "reverse loading never reached the yield surface");
}

#[test]
fn consistent_tangent_matches_central_differences() {
    let vm = VonMises::new(
        210_000.0,
        0.3,
        vec![(0.0, 200.0), (0.1, 900.0)],
        Hardening::Isotropic,
    )
    .unwrap();

    // A well-developed plastic state.
    let mut state = State::new();
    for step in 1..=100 {
        let eps = 0.008 * step as f64 / 100.0;
        let (_, _, s) = vm.stress(&isochoric(eps), &state);
        state = s;
    }
    let base: Strain6 = [0.012, -0.004, -0.001, 0.003, 0.002, -0.001];
    let (_, tangent, _) = vm.stress(&base, &state);

    let h = 1e-7;
    let mut fd = [[0.0; 6]; 6];
    for j in 0..6 {
        let mut plus = base;
        let mut minus = base;
        plus[j] += h;
        minus[j] -= h;
        let (sp, _, _) = vm.stress(&plus, &state);
        let (sm, _, _) = vm.stress(&minus, &state);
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
                "D[{i}][{j}]: analytic {} vs finite difference {} (error {error:e})",
                tangent[i][j],
                fd[i][j]
            );
        }
    }
}

#[test]
fn kinematic_consistent_tangent_matches_central_differences() {
    let vm = VonMises::new(
        210_000.0,
        0.3,
        vec![(0.0, 200.0), (0.1, 900.0)],
        Hardening::Kinematic,
    )
    .unwrap();

    // Develop a non-zero back stress, then load in a different direction so
    // that the tangent is exercised away from the coaxial uniaxial case.
    let mut state = State::new();
    for step in 1..=100 {
        let eps = 0.008 * step as f64 / 100.0;
        let (_, _, s) = vm.stress(&isochoric(eps), &state);
        state = s;
    }
    assert!(state.back_stress.iter().any(|v| v.abs() > 0.0));

    let base: Strain6 = [0.010, -0.003, -0.001, 0.004, -0.002, 0.001];
    let (_, tangent, _) = vm.stress(&base, &state);

    let h = 1e-7;
    let mut fd = [[0.0; 6]; 6];
    for j in 0..6 {
        let mut plus = base;
        let mut minus = base;
        plus[j] += h;
        minus[j] -= h;
        let (sp, _, _) = vm.stress(&plus, &state);
        let (sm, _, _) = vm.stress(&minus, &state);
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
fn elastic_tangent_is_the_linear_elastic_matrix() {
    let vm = VonMises::new(210_000.0, 0.3, vec![(0.0, 200.0)], Hardening::Isotropic).unwrap();
    let linear = ccx_material::LinearElastic::new(210_000.0, 0.3).unwrap();
    let (sigma, d, state) = vm.stress(&[1e-5, 2e-5, -1e-5, 1e-6, 0.0, 0.0], &State::default());
    let (sigma_lin, d_lin, _) =
        linear.stress(&[1e-5, 2e-5, -1e-5, 1e-6, 0.0, 0.0], &State::default());
    for i in 0..6 {
        assert!((sigma[i] - sigma_lin[i]).abs() < 1e-9);
        for j in 0..6 {
            assert!((d[i][j] - d_lin[i][j]).abs() < 1e-9);
        }
    }
    assert!(state.is_elastic());
}

#[test]
fn invalid_plastic_parameters_are_rejected() {
    assert!(VonMises::new(0.0, 0.3, vec![(0.0, 200.0)], Hardening::Isotropic).is_err());
    assert!(VonMises::new(210_000.0, 0.3, vec![], Hardening::Isotropic).is_err());
    assert!(matches!(
        VonMises::new(210_000.0, 0.3, vec![], Hardening::Isotropic),
        Err(MaterialError::InvalidHardeningTable { .. })
    ));
    assert!(
        VonMises::new(
            210_000.0,
            0.3,
            vec![(0.0, 200.0), (0.1, 100.0)],
            Hardening::Isotropic
        )
        .is_err()
    );
    assert!(
        VonMises::new(
            210_000.0,
            0.3,
            vec![(0.0, 200.0)],
            Hardening::Combined { beta: -0.1 }
        )
        .is_err()
    );
}

/// Material definition of `test/beampiso.inp`:
/// `*ELASTIC 210000., .3`, `*PLASTIC 800.,0. / 1600.,0.1`.
///
/// The peak axial stress in `test/beampiso.dat.ref` (time 1.0, element 1,
/// integration point 1) is `szz = 9.898645E+02`, the other components being
/// negligible.  Inverting the bilinear isotropic curve gives the equivalent
/// plastic strain
/// `ep = (989.8645 - 800) / ((1600 - 800) / 0.1) = 0.02373306`.
/// This is a material-point check of the tabulated curve used by that deck; the
/// deck itself is a 32-element cantilever, so its structural stress field is
/// not reproduced without element assembly.
#[test]
fn beampiso_reference_yield_curve() {
    let vm = VonMises::new(
        210_000.0,
        0.3,
        vec![(0.0, 800.0), (0.1, 1600.0)],
        Hardening::Isotropic,
    )
    .unwrap();
    let ep = (989.8645 - 800.0) / 8000.0;
    let (sy, slope) = vm.yield_at(ep);
    assert!((sy - 989.8645).abs() < 1e-9);
    assert!((slope - 8000.0).abs() < 1e-9);
    assert!((ep - 0.023_733_062_5).abs() < 1e-12);
}
