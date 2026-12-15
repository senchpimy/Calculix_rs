//! Tests for the Johnson-Cook flow stress, its `*RATE DEPENDENT` table and the
//! damage-initiation criteria of `calcdamage.f`.
//!
//! The parsed-deck tests use `ccx-input` so the constants really flow from the
//! reference decks in `../test` through `ccx-model` into `from_material`.

use std::path::{Path, PathBuf};

use ccx_materials_advanced::{
    AdvancedMaterial, DamageInitiation, DamageModel, DamageState, JohnsonCook, MaterialState,
    RateDependence,
};

fn central_difference<F>(f: F, base: &[f64; 6]) -> [[f64; 6]; 6]
where
    F: Fn(&[f64; 6]) -> [f64; 6],
{
    let mut jac = [[0.0; 6]; 6];
    for j in 0..6 {
        let h = 1.0e-6 * (1.0 + base[j].abs());
        let mut plus = *base;
        let mut minus = *base;
        plus[j] += h;
        minus[j] -= h;
        let fp = f(&plus);
        let fm = f(&minus);
        for i in 0..6 {
            jac[i][j] = (fp[i] - fm[i]) / (2.0 * h);
        }
    }
    jac
}

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parsed_material(deck: &str, name: &str) -> ccx_model::Material {
    let path = test_dir().join(deck);
    let model = ccx_input::parse_file(&path)
        .unwrap_or_else(|error| panic!("failed to parse {}: {error}", path.display()));
    model
        .materials
        .into_iter()
        .find(|material| material.name == name)
        .unwrap_or_else(|| panic!("{deck}: no material named {name}"))
}

fn model() -> JohnsonCook {
    // `../test/beam8pjc.inp`: A=240, B=1220, n=0.66, m=0.77.
    JohnsonCook::new(
        200_000.0, 0.35, 240.0, 1220.0, 0.66, 0.0298, 1.0, 1500.0, 293.0, 0.77,
    )
    .unwrap()
    .at_temperature(293.0)
}

#[test]
fn flow_stress_matches_source_formula() {
    let m = model();
    let ep = 0.1;
    let dep = 0.01;
    let dt = 1.0;
    let (sy, hard) = m.flow_stress(ep, dep, dt);
    let epsdot = dep / (dt * m.epsdot0);
    let xrate = 1.0 + m.c * (epsdot - 1.0);
    let xstrain = m.a + m.b * ep.powf(m.n);
    let expected = xstrain * xrate;
    assert!((sy - expected).abs() < 1e-10 * expected);
    let dx = m.b * ep.powf(m.n - 1.0);
    let expected_hard = xstrain * m.c / (m.epsdot0 * dt) + xrate * m.n * dx;
    assert!((hard - expected_hard).abs() < 1e-8 * expected_hard.abs());
}

#[test]
fn rate_dependent_reference_values() {
    // Independent evaluation of `userhard` for the reference deck constants:
    // A=240, B=1220, n=0.66, m=0.77, C=0.0298, epsdot_0=1, ep=0.1,
    // dep=0.01, dt=1 (linear branch because epsdot/epsdot_0 = 0.01 < 1).
    let m = model();
    let (sy, hard) = m.flow_stress(0.1, 0.01, 1.0);
    assert!(
        (sy - 491.952_150_223_414_7).abs() < 1e-9,
        "flow stress {sy}"
    );
    assert!(
        (hard - 1_724.721_185_634_568_2).abs() < 1e-7,
        "slope {hard}"
    );

    // Above the reference rate the logarithmic branch applies:
    // epsdot = 10 -> xrate = 1 + C ln(10).
    let (sy_log, _) = m.flow_stress(0.0, 10.0, 1.0);
    let expected = 240.0 * (1.0 + 0.0298 * 10.0_f64.ln());
    assert!((sy_log - expected).abs() < 1e-12, "log branch {sy_log}");
}

#[test]
fn rate_table_interpolates_c_and_reference_rate() {
    let base = JohnsonCook::new(
        200_000.0, 0.3, 240.0, 0.0, 0.5, 0.01, 1.0, 1500.0, 500.0, 1.0,
    )
    .unwrap();
    let table = vec![
        RateDependence {
            temperature: 0.0,
            c: 0.01,
            reference_strain_rate: 1.0,
        },
        RateDependence {
            temperature: 1000.0,
            c: 0.05,
            reference_strain_rate: 10.0,
        },
    ];
    let model = base.with_rate_table(table).at_temperature(500.0);
    let (c, rate) = model.rate_at(500.0);
    assert!((c - 0.03).abs() < 1e-15);
    assert!((rate - 5.5).abs() < 1e-15);
    // Clamping outside the table.
    assert_eq!(model.rate_at(-10.0), (0.01, 1.0));
    assert_eq!(model.rate_at(2000.0), (0.05, 10.0));
    // `with_rate` removes the table and restores the scalar constants.
    let scalar = model.clone().with_rate(0.02, 2.0);
    assert!(scalar.rate_table().is_empty());
    assert_eq!(scalar.rate_at(500.0), (0.02, 2.0));
}

#[test]
fn parsed_beam8pjc_rate_constants_enter_from_material() {
    let material = parsed_material("beam8pjc.inp", "JOHNSONCOOKSTEEL");
    let model = JohnsonCook::from_material(&material).unwrap();
    assert_eq!(
        (model.a, model.b, model.n, model.m),
        (240.0, 1220.0, 0.66, 0.77)
    );
    assert_eq!(model.c, 0.0298);
    assert_eq!(model.epsdot0, 1.0);
    assert_eq!(model.rate_table().len(), 1);
    assert_eq!(model.rate_table()[0].reference_strain_rate, 1.0);
    // Same reference value as the hand-built model.
    let (sy, _) = model
        .clone()
        .at_temperature(293.0)
        .flow_stress(0.1, 0.01, 1.0);
    assert!((sy - 491.952_150_223_414_7).abs() < 1e-9);
    // The deck gives no `T_melt`/`T_transition`; `plastics.f` leaves both at
    // zero and `umat_johnson_cook.f` then sets `constant = 1` at every
    // temperature (it must not soften spuriously).
    assert_eq!((model.t_melt, model.t_transition), (0.0, 0.0));
    assert_eq!(model.clone().at_temperature(293.0).thermal_factor(), 1.0);
    assert_eq!(model.at_temperature(5000.0).thermal_factor(), 1.0);

    // `scheibejc.inp` has the same `A,B,n,m,C,epsdot_0` values.
    let material = parsed_material("scheibejc.inp", "JOHNSONCOOKSTEEL");
    let scheibe = JohnsonCook::from_material(&material).unwrap();
    assert_eq!(
        (scheibe.a, scheibe.b, scheibe.n, scheibe.m),
        (240.0, 1220.0, 0.66, 0.77)
    );
    assert_eq!((scheibe.c, scheibe.epsdot0), (0.0298, 1.0));
}

#[test]
fn parsed_damage_decks_enter_from_material() {
    // `damage1.inp`: Johnson-Cook damage initiation.
    let material = parsed_material("damage1.inp", "EL");
    let damage = DamageInitiation::from_material(&material)
        .unwrap()
        .expect("Johnson-Cook damage");
    match damage {
        DamageInitiation::JohnsonCook {
            d,
            t_melt,
            t_transition,
            epsdot0,
            limit,
        } => {
            assert_eq!(d, [1.0, 1.0, -1.0, 0.0, 1.0]);
            assert_eq!((t_melt, t_transition), (1000.0, 500.0));
            assert_eq!(epsdot0, 1.0e-2);
            assert_eq!(limit, 0.045);
        }
        other => panic!("expected Johnson-Cook, got {other:?}"),
    }

    // `damage2.inp`: Rice-Tracey.
    let material = parsed_material("damage2.inp", "EL");
    let damage = DamageInitiation::from_material(&material)
        .unwrap()
        .expect("Rice-Tracey damage");
    assert_eq!(
        damage,
        DamageInitiation::RiceTracey {
            eps0: 1.0,
            limit: 1.0,
        }
    );
    // The solver-facing wrapper accepts both criteria.
    assert!(DamageModel::from_material(&material).unwrap().is_some());

    // `anipla2.inp` has no damage card: `from_material` reports `None`, not an
    // error, and the orthotropic plastic curve is intact.
    let material = parsed_material("anipla2.inp", "EL");
    assert!(
        DamageInitiation::from_material(&material)
            .unwrap()
            .is_none()
    );
    let plastic = material.plastic.as_ref().expect("*PLASTIC");
    assert_eq!(plastic.yield_stress, [(0.0, 100.0), (1.0, 1100.0)]);
    assert!(material.johnson_cook.is_none());
    assert!(material.rate_dependent.is_none());

    // `sc123.inp` is a *USER MATERIAL, not a Johnson-Cook/damage material.
    let material = parsed_material("sc123.inp", "SINGLE_CRYSTAL");
    assert!(
        DamageInitiation::from_material(&material)
            .unwrap()
            .is_none()
    );
    let user = material.user_material.as_ref().expect("*USER MATERIAL");
    assert_eq!(user.constants, 21);
    assert!(!user.table.is_empty());
    assert!(JohnsonCook::from_material(&material).is_err());
}

#[test]
fn ideal_plastic_limit_and_thermal_softening() {
    // B = 0 gives the constant flow stress A * (1 + C ln rate) * Theta.
    let m = JohnsonCook::new(
        200_000.0, 0.3, 240.0, 0.0, 0.5, 0.0, 1.0, 1000.0, 300.0, 1.0,
    )
    .unwrap()
    .at_temperature(650.0);
    let (sy, _) = m.flow_stress(0.0, 0.0, 1.0);
    assert!((sy - 240.0 * 0.5).abs() < 1e-9, "thermal factor: {sy}");
    let hot = m.at_temperature(1100.0);
    let (sy_hot, _) = hot.flow_stress(0.0, 0.0, 1.0);
    assert_eq!(sy_hot, 0.0);
}

#[test]
fn tangent_matches_central_difference() {
    let m = model();
    let state = MaterialState::new();
    let strain = [1.0e-3, -2.0e-4, -2.0e-4, 1.0e-4, 0.0, 0.0];
    let (_, tangent, converged) = m.update(&strain, &mut state.clone(), 1.0);
    assert!(converged);
    let reference = central_difference(
        |e| {
            let mut st = state.clone();
            m.update(e, &mut st, 1.0).0
        },
        &strain,
    );
    for i in 0..6 {
        for j in 0..6 {
            let scale = 1.0 + reference[i][j].abs();
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn rate_table_tangent_matches_central_difference() {
    // A temperature table changes `C` and `epsdot_0`; the algorithmic tangent
    // must still be the derivative of the implemented radial return.
    let table = vec![
        RateDependence {
            temperature: 0.0,
            c: 0.01,
            reference_strain_rate: 1.0,
        },
        RateDependence {
            temperature: 1000.0,
            c: 0.05,
            reference_strain_rate: 10.0,
        },
    ];
    let m = model().with_rate_table(table).at_temperature(500.0);
    let state = MaterialState::new();
    let strain = [2.0e-3, -4.0e-4, -4.0e-4, 2.0e-4, 0.0, 0.0];
    let (_, tangent, converged) = m.update(&strain, &mut state.clone(), 0.5);
    assert!(converged);
    let reference = central_difference(
        |e| {
            let mut st = state.clone();
            m.update(e, &mut st, 0.5).0
        },
        &strain,
    );
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "table tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn uniaxial_return_and_unloading() {
    let m = model();
    let mut state = MaterialState::new();
    let (stress, _, converged) = m.update(&[0.01, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(converged);
    assert!(state.eq_plastic > 0.0);
    assert!(state.internal[0] >= 0.0);
    let ep = state.eq_plastic;
    let saved = state.clone();
    // Elastic unloading to the plastic strain leaves a small stress state
    // (inside the yield surface) and does not change the plastic state.
    let mut unloaded = state.clone();
    let _ = m.update(&saved.plastic_strain, &mut unloaded, 1.0);
    assert!((unloaded.eq_plastic - ep).abs() < 1e-12);
    assert!(stress[0] > 0.0);
}

#[test]
fn rice_tracey_and_johnson_cook_damage() {
    let rt = DamageInitiation::RiceTracey {
        eps0: 1.0,
        limit: 1.0,
    };
    let ef = rt.failure_strain(0.0, 1.0, 0.0);
    assert!((ef - 1.65).abs() < 1e-12);
    let mut damage = 0.0;
    assert!(!rt.accumulate(&mut damage, 0.5, 0.0, 1.0, 0.0));
    assert!((damage - 0.5 / 1.65).abs() < 1e-12);
    assert!(rt.accumulate(&mut damage, 2.0, 0.0, 1.0, 0.0));

    // `../test/damage1.inp` constants.
    let jc = DamageInitiation::JohnsonCook {
        d: [1.0, 1.0, -1.0, 0.0, 1.0],
        t_melt: 1000.0,
        t_transition: 500.0,
        epsdot0: 1.0e-2,
        limit: 0.045,
    };
    // triaxiality 0, rate below reference, T below transition.
    let ef = jc.failure_strain(0.0, 1.0e-3, 293.0);
    assert!((ef - 2.0 * (1.0 + 0.0 * (0.1 - 1.0))).abs() < 1e-12);
    // Above the reference rate the logarithmic branch applies.
    let ef = jc.failure_strain(0.0, 1.0, 293.0);
    assert!((ef - 2.0).abs() < 1e-12);
}

#[test]
fn damage_initiation_sequence_and_failure_flag() {
    // `damage1.inp` Johnson-Cook criterion: triaxiality 0, T below the
    // transition, rate equal to the reference -> eps_f = 2.
    let jc = DamageInitiation::JohnsonCook {
        d: [1.0, 1.0, -1.0, 0.0, 1.0],
        t_melt: 1000.0,
        t_transition: 500.0,
        epsdot0: 1.0e-2,
        limit: 0.045,
    };
    let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0]; // eta = 1/3
    assert!((DamageInitiation::triaxiality(&stress) - 1.0 / 3.0).abs() < 1e-12);
    // Triaxiality 1/3 changes the JC factor: 1 + exp(1/3).
    let ef = jc.failure_strain(1.0 / 3.0, 1.0e-2, 293.0);
    let expected = 1.0 + (1.0_f64 / 3.0).exp();
    assert!((ef - expected).abs() < 1e-12, "ef {ef} vs {expected}");

    let mut state = DamageState::new();
    let mut step = 0;
    while !state.is_failed() && step < 100 {
        jc.update(&mut state, &stress, 0.02, 1.0, 293.0);
        step += 1;
    }
    assert!(state.is_failed());
    assert!(state.damage > jc.limit());
    assert_eq!(jc.stiffness_scale(&state), 0.0);
    // The threshold is crossed exactly when damage exceeds the limit.
    assert!(state.damage - 0.02 / expected > 0.0);
    let mut virgin = DamageState::new();
    assert_eq!(jc.stiffness_scale(&virgin), 1.0);
    virgin.reset();
    assert!(!virgin.is_failed());
}

#[test]
fn rice_tracey_sequence_and_stiffness_scale() {
    let rt = DamageInitiation::RiceTracey {
        eps0: 1.0,
        limit: 1.0,
    };
    let mut state = DamageState::new();
    // eta = 0: eps_f = 1.65. Four 0.4 increments -> 1.6/1.65 < 1.
    for _ in 0..4 {
        rt.update(
            &mut state,
            &[100.0, 100.0, 100.0, 0.0, 0.0, 0.0],
            0.4,
            1.0,
            293.0,
        );
    }
    assert!(!state.is_failed(), "damage {}", state.damage);
    assert_eq!(rt.stiffness_scale(&state), 1.0);
    // Fifth increment crosses the limit.
    rt.update(
        &mut state,
        &[100.0, 100.0, 100.0, 0.0, 0.0, 0.0],
        0.4,
        1.0,
        293.0,
    );
    assert!(state.is_failed());
    assert_eq!(rt.stiffness_scale(&state), 0.0);
}

#[test]
fn damage_model_rejects_unread_damage_evolution() {
    let material = parsed_material("damage1.inp", "EL");
    let model = DamageModel::from_material(&material)
        .unwrap()
        .expect("damage model");
    assert_eq!(model.limit(), 0.045);
    let mut state = DamageState::new();
    assert!(!model.is_failed(&state));
    model.update(
        &mut state,
        &[100.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        0.1,
        1.0,
        293.0,
    );
    assert!(!model.is_failed(&state));
    assert_eq!(model.stiffness_scale(&state), 1.0);

    // `*DAMAGE EVOLUTION` has no reader in this CalculiX tree; the material
    // model reports that precisely instead of inventing a softening law.
    let mut material = material;
    material.damage_evolution = Some(ccx_model::DamageEvolution::default());
    let text = DamageModel::from_material(&material)
        .unwrap_err()
        .to_string();
    assert!(text.contains("DAMAGE EVOLUTION"), "{text}");
}

#[test]
fn elastic_fiber_model_zero_strain_and_tangent() {
    // C1=1000, C2=0.01, one fiber along x with k1=10, k2=0.1.
    let model = ccx_materials_advanced::ElasticFiberUserMaterial::from_constants(&[
        1000.0, 0.01, 1.0, 0.0, 10.0, 0.1,
    ])
    .unwrap();
    let (zero, _, ok) = model.update(&[0.0; 6], &mut MaterialState::new(), 1.0);
    assert!(ok);
    assert!(zero.iter().all(|v| v.abs() < 1e-12), "zero {zero:?}");
    let strain = [1.0e-3, -2.0e-4, -3.0e-4, 1.0e-4, -2.0e-5, 3.0e-5];
    let (stress, tangent, ok) = model.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok);
    assert!(stress.iter().all(|v| v.is_finite()));
    let reference = central_difference(
        |e| {
            let mut st = MaterialState::new();
            model.update(e, &mut st, 1.0).0
        },
        &strain,
    );
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "fiber tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
    // The fiber only acts for J >= 1 (positive fiber stretch).  A model with
    // the same matrix but a strong fiber must be stiffer under axial stretch.
    let without = ccx_materials_advanced::ElasticFiberUserMaterial::from_constants(&[
        1000.0, 0.01, 1.0, 0.0, 0.0, 0.0,
    ])
    .unwrap();
    let (soft, _, _) = without.update(
        &[0.02, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    let (stiff, _, _) = model.update(
        &[0.02, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    assert!(stiff[0] > soft[0]);
    // Direction norm constraint from `umat_elastic_fiber.f`.
    assert!(
        ccx_materials_advanced::ElasticFiberUserMaterial::from_constants(&[
            1000.0, 0.01, 1.0, 1.0, 1.0, 1.0,
        ])
        .is_err()
    );
}

#[test]
fn single_crystal_runtime_and_state_layout() {
    use ccx_materials_advanced::{SingleCrystal, SingleCrystalCreep, SingleCrystalParameters};
    let material = parsed_material("sc123.inp", "SINGLE_CRYSTAL");
    let parameters = SingleCrystalParameters::from_material(&material).unwrap();
    assert!(!parameters.creep);
    assert_eq!(parameters.slip_system_count(), 18);
    assert_eq!(parameters.state_variable_count(), 60);
    let model = SingleCrystal::from_material(&material).unwrap();
    assert_eq!(model.c1111, 135468.0);
    assert_eq!(model.c1122, 68655.0);
    assert_eq!(model.c1212, 201207.0);
    let mut state = MaterialState::new();
    let strain = [5.0e-3, -1.0e-3, -1.0e-3, 1.0e-3, 0.0, 0.0];
    let (stress, tangent, ok) = model.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(stress.iter().all(|v| v.is_finite()));
    assert!(tangent.iter().flatten().all(|v| v.is_finite()));
    assert_eq!(state.internal.len(), 54);
    assert!(state.eq_plastic >= 0.0);
    // The tangent is the derivative of the implemented active-set return.
    let reference = central_difference(
        |e| {
            let mut st = MaterialState::new();
            model.update(e, &mut st, 1.0).0
        },
        &strain,
    );
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "crystal tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }

    let material = parsed_material("sc123creep.inp", "SINGLE_CRYSTAL_CREEP");
    let parameters = SingleCrystalParameters::from_material(&material).unwrap();
    assert!(parameters.creep);
    assert_eq!(parameters.state_variable_count(), 24);
    let creep = SingleCrystalCreep::from_material(&material).unwrap();
    let mut state = MaterialState::new();
    let (stress, tangent, ok) = creep.update(
        &[5.0e-3, -1.0e-3, -1.0e-3, 1.0e-3, 0.0, 0.0],
        &mut state,
        1.0,
    );
    assert!(ok);
    assert!(stress.iter().all(|v| v.is_finite()));
    assert!(tangent.iter().flatten().all(|v| v.is_finite()));
    assert_eq!(state.internal.len(), 18);
}

#[test]
fn damage_zero_increment_is_elastic_and_keeps_state() {
    let rt = DamageInitiation::RiceTracey {
        eps0: 1.0,
        limit: 1.0,
    };
    let mut state = DamageState {
        damage: 0.5,
        failed: false,
    };
    assert!(!rt.update(&mut state, &[10.0, 0.0, 0.0, 0.0, 0.0, 0.0], 0.0, 1.0, 0.0));
    assert_eq!(state.damage, 0.5);
    assert!(!state.is_failed());
}
