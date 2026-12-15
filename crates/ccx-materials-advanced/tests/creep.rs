//! Creep tests: Norton-Bailey, Garofalo, relaxation, tangents, errors.
//!
//! The uniaxial tests drive the material in **stress control** by bisecting
//! the axial total strain until the returned axial stress equals the target.
//! The lateral strain is `-nu sigma/E` (creep is incompressible, so there is
//! no lateral creep strain), which makes the material point a true uniaxial
//! stress test.

use ccx_materials_advanced::voigt::{mat_vec, von_mises};
use ccx_materials_advanced::{
    AdvancedError, AdvancedMaterial, GarofaloCreep, MaterialState, NortonCreep, Strain6,
};

const YOUNG: f64 = 200_000.0;
const POISSON: f64 = 0.3;

/// Total strain of a uniaxial stress state under incompressible creep.
///
/// With `epsilon_cr_axial = eq` and lateral creep `-eq/2`, the lateral stress
/// stays zero, so the stress state is exactly uniaxial and `q = sigma_axial`.
fn uniaxial_strain(target: f64, eq: f64) -> Strain6 {
    let axial = target / YOUNG + eq;
    let lateral = -POISSON * target / YOUNG - 0.5 * eq;
    [axial, lateral, lateral, 0.0, 0.0, 0.0]
}

#[test]
fn norton_uniaxial_creep_matches_closed_form() {
    // Time-hardening Norton law, rate exponent m = 1:
    //   dot(eps_cr) = A t^1 sigma^n
    //   eps_cr(t) = A sigma^n t^2 / 2
    // (the SPEC's `A sigma^n t^m` is this expression with m_spec = 2 and
    //  A_spec = A/2; the Fortran exponent is the rate exponent).
    let a = 1.0e-12;
    let n = 4.0;
    let m = 1.0;
    let material = NortonCreep::new(a, n, m, YOUNG, POISSON).unwrap();
    let target = 100.0;

    let steps = 400;
    let total_time = 1.0;
    let dt = total_time / steps as f64;

    let mut state = MaterialState::new();
    let mut eq = 0.0;
    let mut time = 0.0;
    for _ in 0..steps {
        time += dt;
        eq += material.creep_rate(target, time) * dt;
        let strain = uniaxial_strain(target, eq);
        let (stress, _, ok) = material.update(&strain, &mut state, dt);
        assert!(ok);
        assert!((stress[0] - target).abs() <= 1e-8 * target);
        assert!((stress[1]).abs() <= 1e-8 * target);
    }
    let numerical = state.internal[0];
    let analytic = a * target.powf(n) * total_time.powi(2) / 2.0;
    assert!(
        (numerical - analytic).abs() <= 0.01 * analytic,
        "creep strain {numerical} vs analytic {analytic}"
    );
    // Same relation in the SPEC notation: eps = A_spec sigma^n t^m_spec.
    let a_spec = a / (m + 1.0);
    let m_spec = m + 1.0;
    let spec = a_spec * target.powf(n) * total_time.powf(m_spec);
    assert!((analytic - spec).abs() <= 1e-12 * spec);
}

#[test]
fn norton_constant_rate_is_exact() {
    // m = 0: dot(eps) = A sigma^n is constant, backward Euler is exact.
    let a = 2.0e-10;
    let n = 3.0;
    let material = NortonCreep::new(a, n, 0.0, YOUNG, POISSON).unwrap();
    let target = 150.0;
    let dt = 0.02;
    let steps = 100;
    let mut state = MaterialState::new();
    let mut eq = 0.0;
    for _ in 0..steps {
        eq += material.creep_rate(target, 0.0) * dt;
        let strain = uniaxial_strain(target, eq);
        let (stress, _, ok) = material.update(&strain, &mut state, dt);
        assert!(ok);
        assert!((stress[0] - target).abs() <= 1e-8 * target);
        assert!((stress[1]).abs() <= 1e-8 * target);
    }
    let analytic = a * target.powf(n) * dt * steps as f64;
    let numerical = state.internal[0];
    assert!(
        (numerical - analytic).abs() <= 1e-8 * analytic,
        "creep strain {numerical} vs analytic {analytic}"
    );
}

#[test]
fn garofalo_uniaxial_creep_matches_closed_form() {
    let a = 2.0e-7;
    let b = 0.01;
    let material = GarofaloCreep::new(a, b, YOUNG, POISSON).unwrap();
    let target = 120.0;
    let dt = 0.05;
    let steps = 40;
    let mut state = MaterialState::new();
    let mut eq = 0.0;
    for _ in 0..steps {
        eq += material.creep_rate(target) * dt;
        let strain = uniaxial_strain(target, eq);
        let (stress, _, ok) = material.update(&strain, &mut state, dt);
        assert!(ok);
        assert!((stress[0] - target).abs() <= 1e-8 * target);
    }
    let analytic = a * (b * target).sinh() * dt * steps as f64;
    let numerical = state.internal[0];
    assert!(
        (numerical - analytic).abs() <= 1e-8 * analytic,
        "creep strain {numerical} vs analytic {analytic}"
    );
    assert!(state.internal[0] > 0.0);
}

#[test]
fn creep_relaxation_decreases_stress() {
    let material = NortonCreep::new(1.0e-11, 3.5, 0.3, YOUNG, POISSON).unwrap();
    let sigma0 = 120.0;
    let exx = sigma0 / YOUNG;
    let lateral = -POISSON * sigma0 / YOUNG;
    let strain = [exx, lateral, lateral, 0.0, 0.0, 0.0];
    let dt = 0.01;
    let mut state = MaterialState::new();
    let mut previous = sigma0;
    for _ in 0..200 {
        let (stress, _, ok) = material.update(&strain, &mut state, dt);
        assert!(ok);
        assert!(
            stress[0] < previous,
            "stress must relax: {} then {}",
            stress[0],
            previous
        );
        previous = stress[0];
    }
    assert!(previous < 0.9 * sigma0, "relaxation too small: {previous}");

    // In each increment the equivalent creep increment must equal
    // A t^m sigma^n dt with the converged stress.
    let mut state = MaterialState::new();
    let mut time = 0.0;
    let mut eq_previous = 0.0;
    for _ in 0..5 {
        time += dt;
        let (stress, _, ok) = material.update(&strain, &mut state, dt);
        assert!(ok);
        let q = von_mises(&stress);
        let increment = state.internal[0] - eq_previous;
        eq_previous = state.internal[0];
        let expected = material.creep_rate(q, time) * dt;
        assert!(
            (increment - expected).abs() <= 1e-9 * expected,
            "increment {increment} vs law {expected}"
        );
    }
}

/// Independent central difference of the update with respect to the strain.
fn central_difference<M: AdvancedMaterial>(
    material: &M,
    strain: &Strain6,
    state: &MaterialState,
    dt: f64,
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
        let (stress_plus, _, ok_plus) = material.update(&plus, &mut sp, dt);
        let (stress_minus, _, ok_minus) = material.update(&minus, &mut sm, dt);
        assert!(ok_plus && ok_minus);
        for i in 0..6 {
            tangent[i][j] = (stress_plus[i] - stress_minus[i]) / (2.0 * h);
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
            let difference = (analytic[i][j] - numeric[i][j]).abs();
            assert!(
                difference <= 1.0e-6 * scale,
                "{label}: tangent ({i},{j}) = {} vs numeric {}",
                analytic[i][j],
                numeric[i][j]
            );
        }
    }
}

#[test]
fn norton_tangent_matches_central_difference() {
    let material = NortonCreep::new(5.0e-12, 4.0, 0.5, YOUNG, POISSON).unwrap();
    let mut state = MaterialState::new();
    let strain = [1.2e-3, -3.0e-4, -2.0e-4, 1.5e-3, 5.0e-4, -2.0e-4];
    let dt = 0.25;
    let initial = state.clone();
    let (stress, tangent, ok) = material.update(&strain, &mut state, dt);
    assert!(ok);
    assert!(von_mises(&stress) > 0.0);
    let numeric = central_difference(&material, &strain, &initial, dt);
    assert_tangent_close(&tangent, &numeric, "norton");
}

#[test]
fn garofalo_tangent_matches_central_difference() {
    let material = GarofaloCreep::new(1.0e-6, 0.02, YOUNG, POISSON).unwrap();
    let mut state = MaterialState::new();
    let strain = [8.0e-4, -2.0e-4, -1.0e-4, 7.0e-4, 1.0e-4, 0.0];
    let dt = 0.5;
    let initial = state.clone();
    let (stress, tangent, ok) = material.update(&strain, &mut state, dt);
    assert!(ok);
    assert!(von_mises(&stress) > 0.0);
    let numeric = central_difference(&material, &strain, &initial, dt);
    assert_tangent_close(&tangent, &numeric, "garofalo");
}

#[test]
fn creep_negative_dt_is_elastic() {
    let material = NortonCreep::new(1.0e-12, 4.0, 0.0, YOUNG, POISSON).unwrap();
    let mut state = MaterialState::new();
    let strain = [1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0];
    let (stress, tangent, ok) = material.update(&strain, &mut state, -1.0);
    assert!(ok);
    assert_eq!(state.creep_strain, [0.0; 6]);
    let elastic = mat_vec(&material.d_matrix(), &strain);
    for i in 0..6 {
        assert!((stress[i] - elastic[i]).abs() < 1e-9);
        assert!((tangent[i][i] - material.d_matrix()[i][i]).abs() < 1e-9);
    }
}

#[test]
fn creep_non_finite_strain_is_rejected() {
    let material = NortonCreep::new(1.0e-12, 4.0, 0.0, YOUNG, POISSON).unwrap();
    let mut state = MaterialState::new();
    let (_, _, ok) = material.update(&[f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(!ok);
    assert!(state.is_virgin());
}

#[test]
fn norton_from_parsed_material() {
    use ccx_model::{CreepKind, CreepLaw, Elastic, ElasticType, Material};

    let material = Material {
        name: "creep".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: YOUNG,
            poisson: POISSON,
            table: Vec::new(),
        }),
        creep: Some(CreepLaw {
            law: CreepKind::Norton,
            constants: vec![1.0e-12, 4.0, 0.5],
            table: Vec::new(),
        }),
        ..Material::default()
    };
    let creep = NortonCreep::from_material(&material).unwrap();
    assert_eq!(creep.a, 1.0e-12);
    assert_eq!(creep.n, 4.0);
    assert_eq!(creep.m, 0.5);
    assert_eq!(creep.young, YOUNG);

    // Missing *CREEP.
    let empty = Material::default();
    assert!(matches!(
        NortonCreep::from_material(&empty),
        Err(AdvancedError::MissingData { .. })
    ));

    // Missing *ELASTIC.
    let no_elastic = Material {
        creep: material.creep.clone(),
        ..Material::default()
    };
    assert!(matches!(
        NortonCreep::from_material(&no_elastic),
        Err(AdvancedError::MissingData { .. })
    ));

    // Non-Norton law.
    let user = Material {
        creep: Some(CreepLaw {
            law: CreepKind::User,
            constants: vec![1.0, 1.0, 1.0],
            table: Vec::new(),
        }),
        ..material.clone()
    };
    assert!(matches!(
        NortonCreep::from_material(&user),
        Err(AdvancedError::UnsupportedModel { .. })
    ));
}

#[test]
fn creep_rejects_invalid_parameters() {
    assert!(matches!(
        NortonCreep::new(0.0, 4.0, 0.0, YOUNG, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        NortonCreep::new(1.0, -1.0, 0.0, YOUNG, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        NortonCreep::new(1.0, 1.0, f64::NAN, YOUNG, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        NortonCreep::new(1.0, 1.0, 0.0, -1.0, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        GarofaloCreep::new(-1.0, 1.0, YOUNG, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
    assert!(matches!(
        GarofaloCreep::new(1.0, 0.0, YOUNG, POISSON),
        Err(AdvancedError::InvalidParameter { .. })
    ));
}
