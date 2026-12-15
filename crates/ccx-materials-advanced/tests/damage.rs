//! Lemaitre damage and concrete damaged plasticity tests.

use ccx_materials_advanced::voigt::{mat_vec, von_mises};
use ccx_materials_advanced::{
    AdvancedError, AdvancedMaterial, ConcreteDamagedPlasticity, LemaitreDamage, MaterialState,
    Strain6,
};

const YOUNG: f64 = 200_000.0;
const POISSON: f64 = 0.3;

/// Deviatoric (constant volume) strain with von Mises stress `3 mu e`.
fn deviatoric_strain(e: f64) -> Strain6 {
    [e, -0.5 * e, -0.5 * e, 0.0, 0.0, 0.0]
}

#[test]
fn lemaitre_damage_grows_monotonically() {
    let material = LemaitreDamage::new(YOUNG, POISSON, 300.0, 1.0, 0.005, 0.3).unwrap();
    let steps = 400;
    let de = 0.01;
    let mut state = MaterialState::new();
    let mut previous_damage = 0.0;
    let mut previous_eq = 0.0;
    let mut first_damage_step = None;
    for step in 0..steps {
        let (_, _, ok) =
            material.update(&deviatoric_strain(de * (step + 1) as f64), &mut state, 1.0);
        assert!(ok);
        assert!(
            state.damage >= previous_damage,
            "damage must be non-decreasing"
        );
        assert!(state.eq_plastic >= previous_eq);
        if state.damage > previous_damage && first_damage_step.is_none() {
            first_damage_step = Some(step);
            // The evolution is dot(D) = Y/S dot(eps_peq) with
            // Y = q^2/(2E) R_v, R_v = 0.8667 for zero triaxiality.  Only the
            // part of the plastic increment beyond the damage threshold
            // contributes.
            let delta_eq = state.eq_plastic - previous_eq;
            let start = material.damage_threshold.max(previous_eq);
            let fraction = ((state.eq_plastic - start) / delta_eq).clamp(0.0, 1.0);
            let r_v = 2.0 / 3.0 * (1.0 + POISSON);
            let y = 300.0f64.powi(2) / (2.0 * YOUNG) * r_v;
            let expected = y / material.s * delta_eq * fraction;
            assert!(
                ((state.damage - previous_damage) - expected).abs() <= 1e-9 * expected,
                "damage increment {} vs {expected}",
                state.damage - previous_damage
            );
        }
        previous_damage = state.damage;
        previous_eq = state.eq_plastic;
    }
    assert!(first_damage_step.is_some());
    assert!(
        material.is_failed(&state),
        "damage {} never reached critical",
        state.damage
    );
    assert!((state.damage - material.critical_damage).abs() < 1e-12);
}

#[test]
fn lemaitre_below_yield_is_elastic() {
    let material = LemaitreDamage::new(YOUNG, POISSON, 300.0, 1.0, 0.0, 0.3).unwrap();
    let strain = deviatoric_strain(5.0e-4);
    let mut state = MaterialState::new();
    let (stress, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.is_virgin());
    let elastic = mat_vec(&material.d_matrix(), &strain);
    for i in 0..6 {
        assert!((stress[i] - elastic[i]).abs() < 1e-9);
        for (j, value) in tangent[i].iter().enumerate() {
            assert!((value - material.d_matrix()[i][j]).abs() < 1e-9);
        }
    }
}

fn central_difference<M: AdvancedMaterial>(
    material: &M,
    strain: &Strain6,
    state: &MaterialState,
) -> [[f64; 6]; 6] {
    let mut tangent = [[0.0; 6]; 6];
    for j in 0..6 {
        let h = 1.0e-7 * strain[j].abs().max(1.0);
        let mut plus = *strain;
        let mut minus = *strain;
        plus[j] += h;
        minus[j] -= h;
        let mut sp = state.clone();
        let mut sm = state.clone();
        let (a, _, ok_a) = material.update(&plus, &mut sp, 1.0);
        let (b, _, ok_b) = material.update(&minus, &mut sm, 1.0);
        assert!(ok_a && ok_b);
        for i in 0..6 {
            tangent[i][j] = (a[i] - b[i]) / (2.0 * h);
        }
    }
    tangent
}

fn assert_tangent_close(analytic: &[[f64; 6]; 6], numeric: &[[f64; 6]; 6], label: &str) {
    let mut scale = 1.0f64;
    for row in analytic {
        for value in row {
            scale = scale.max(value.abs());
        }
    }
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (analytic[i][j] - numeric[i][j]).abs() <= 1.0e-6 * scale,
                "{label}: tangent ({i},{j}) = {} vs numeric {}",
                analytic[i][j],
                numeric[i][j]
            );
        }
    }
}

#[test]
fn lemaitre_tangent_matches_central_difference() {
    let material = LemaitreDamage::new(YOUNG, POISSON, 300.0, 2.0, 0.001, 0.5).unwrap();
    // Pre-damage the state so that both plasticity and damage are active.
    let mut state = MaterialState::new();
    for step in 1..=40 {
        let (_, _, ok) = material.update(&deviatoric_strain(0.01 * step as f64), &mut state, 1.0);
        assert!(ok);
    }
    assert!(state.damage > 0.0);
    let strain = deviatoric_strain(0.41);
    let initial = state.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "lemaitre");
}

#[test]
fn lemaitre_rejects_invalid_parameters() {
    let bad = [
        LemaitreDamage::new(0.0, 0.3, 300.0, 1.0, 0.0, 0.3),
        LemaitreDamage::new(YOUNG, 0.5, 300.0, 1.0, 0.0, 0.3),
        LemaitreDamage::new(YOUNG, 0.3, 0.0, 1.0, 0.0, 0.3),
        LemaitreDamage::new(YOUNG, 0.3, 300.0, 0.0, 0.0, 0.3),
        LemaitreDamage::new(YOUNG, 0.3, 300.0, 1.0, -1.0, 0.3),
        LemaitreDamage::new(YOUNG, 0.3, 300.0, 1.0, 0.0, 0.0),
        LemaitreDamage::new(YOUNG, 0.3, 300.0, 1.0, 0.0, 1.5),
    ];
    for result in bad {
        assert!(matches!(
            result,
            Err(AdvancedError::InvalidParameter { .. })
        ));
    }
}

/// Uniaxial-stress response of a (possibly damaged) material point.
///
/// Solves for the lateral strain that makes `sigma_yy = sigma_zz = 0`, using a
/// bisection on the lateral strain with the update evaluated on a clone.
fn uniaxial_stress<M: AdvancedMaterial>(
    material: &M,
    state: &MaterialState,
    exx: f64,
) -> (f64, f64) {
    let scale = exx.abs().max(1e-12);
    let mut lo = -0.8 * scale;
    let mut hi = 0.8 * scale;
    let lateral_stress = |eyy: f64| {
        let mut probe = state.clone();
        let (stress, _, ok) = material.update(&[exx, eyy, eyy, 0.0, 0.0, 0.0], &mut probe, 1.0);
        assert!(ok);
        stress[1]
    };
    assert!(lateral_stress(lo) < 0.0, "bracket lo");
    assert!(lateral_stress(hi) > 0.0, "bracket hi");
    for _ in 0..120 {
        let mid = 0.5 * (lo + hi);
        if lateral_stress(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let eyy = 0.5 * (lo + hi);
    let mut probe = state.clone();
    let (stress, _, ok) = material.update(&[exx, eyy, eyy, 0.0, 0.0, 0.0], &mut probe, 1.0);
    assert!(ok);
    assert!(stress[1].abs() < 1e-8 * YOUNG * scale, "lateral stress");
    (stress[0], eyy)
}

#[test]
fn concrete_tension_compression_asymmetry() {
    let material =
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 30.0, 1.0e-4, 2.0e-3).unwrap();
    let state = MaterialState::new();

    // Yield onset in uniaxial tension corresponds to f_t/E.
    let strain_t = 1.2 * material.tensile_strength / material.young;
    let (sigma_t, _) = uniaxial_stress(&material, &state, strain_t);
    assert!(
        sigma_t > 0.0 && sigma_t <= material.tensile_strength * 1.001,
        "tension stress {sigma_t}"
    );

    // Yield onset in uniaxial compression corresponds to f_c/E, ten times
    // larger than in tension.
    let strain_c = 1.2 * material.compressive_strength / material.young;
    let (sigma_c, _) = uniaxial_stress(&material, &state, -strain_c);
    assert!(
        sigma_c < 0.0 && -sigma_c <= material.compressive_strength * 1.001,
        "compression stress {sigma_c}"
    );
    assert!(
        -sigma_c > 5.0 * sigma_t,
        "expected a strong asymmetry, got |sigma_c|={} and sigma_t={sigma_t}",
        -sigma_c
    );

    // The DP surface reproduces both uniaxial strengths exactly.
    let yield_t = material.yield_function(&[material.tensile_strength, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let yield_c =
        material.yield_function(&[-material.compressive_strength, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(yield_t.abs() < 1e-10);
    assert!(yield_c.abs() < 1e-10);
}

#[test]
fn concrete_damage_softening_and_failure() {
    let material =
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 30.0, 1.0e-4, 1.0e-3).unwrap();
    let mut state = MaterialState::new();
    let mut previous_damage = 0.0;
    let mut peak = 0.0f64;
    let mut last_stress = 0.0f64;
    let mut failed = false;
    // Constant-volume compression path (p = 0, q = 3 mu e).  The mean
    // effective stress is not tensile, so the compressive damage variable is
    // the active one and the material softens under continued shearing.
    for step in 1..=400 {
        let e = 2.0e-2 * step as f64 / 400.0;
        let strain = [-e, 0.5 * e, 0.5 * e, 0.0, 0.0, 0.0];
        let mut probe = state.clone();
        let (stress, _, ok) = material.update(&strain, &mut probe, 1.0);
        assert!(ok);
        state = probe;
        assert!(state.damage >= previous_damage);
        previous_damage = state.damage;
        peak = peak.min(stress[0]);
        last_stress = stress[0];
        if material.is_failed(&state) {
            failed = true;
        }
    }
    assert!(state.damage > 0.5, "damage only reached {}", state.damage);
    assert!(failed);
    assert!(
        last_stress > peak,
        "stress must soften: peak {peak}, last {last_stress}"
    );
}

#[test]
fn concrete_tangent_matches_central_difference() {
    let material =
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 20.0, 5.0e-4, 2.0e-3).unwrap();
    let strain = [1.5e-3, -6.0e-4, -5.0e-4, 6.0e-4, 2.0e-4, -1.0e-4];
    let initial = MaterialState::new();
    let mut state = initial.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "concrete");
}

#[test]
fn concrete_rejects_invalid_parameters() {
    let bad = [
        ConcreteDamagedPlasticity::new(0.0, 0.2, 30.0, 3.0, 30.0, 1.0e-4, 1.0e-3),
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 0.0, 3.0, 30.0, 1.0e-4, 1.0e-3),
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 0.0, 30.0, 1.0e-4, 1.0e-3),
        // tensile strength must be smaller than the compressive strength
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 3.0, 30.0, 30.0, 1.0e-4, 1.0e-3),
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 90.0, 1.0e-4, 1.0e-3),
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 30.0, 0.0, 1.0e-3),
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 30.0, 1.0e-4, 0.0),
    ];
    for result in bad {
        assert!(matches!(
            result,
            Err(AdvancedError::InvalidParameter { .. })
        ));
    }
}

#[test]
fn damage_non_finite_strain_is_rejected() {
    let lem = LemaitreDamage::new(YOUNG, POISSON, 300.0, 1.0, 0.0, 0.3).unwrap();
    let mut state = MaterialState::new();
    let (_, _, ok) = lem.update(&[f64::NAN; 6], &mut state, 1.0);
    assert!(!ok);
    let concrete =
        ConcreteDamagedPlasticity::new(30_000.0, 0.2, 30.0, 3.0, 30.0, 1.0e-4, 1.0e-3).unwrap();
    let (_, _, ok) = concrete.update(&[f64::INFINITY; 6], &mut state, 1.0);
    assert!(!ok);
}

#[test]
fn von_mises_of_deviatoric_path() {
    // Sanity check: the deviatoric path has q = 3 mu e.
    let material = LemaitreDamage::new(YOUNG, POISSON, 1.0e9, 1.0, 0.0, 0.5).unwrap();
    let strain = deviatoric_strain(1.0e-3);
    let mut state = MaterialState::new();
    let (stress, _, _) = material.update(&strain, &mut state, 1.0);
    let mu = YOUNG / (2.0 * (1.0 + POISSON));
    assert!((von_mises(&stress) - 3.0 * mu * 1.0e-3).abs() < 1e-6);
}
