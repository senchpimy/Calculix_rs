//! Drucker-Prager and Mohr-Coulomb tests.
//!
//! The analytic triaxial-compression check uses the closed-form
//! Mohr-Coulomb meridian
//!
//! ```text
//! k sigma_1 - sigma_3 = 2 c sqrt(k),   k = (1+sin phi)/(1-sin phi)
//! ```
//!
//! with `sigma_1 = sigma_2 = -P` (confining pressure, tension positive:
//! `-P`) and `sigma_1` the least compressive stress.  The Drucker-Prager
//! parameters of this crate are matched to that same meridian, so both models
//! must yield at the same axial stress.

use ccx_materials_advanced::voigt::{invert6, mat_vec, von_mises};
use ccx_materials_advanced::{
    AdvancedError, AdvancedMaterial, DruckerPrager, MaterialState, MohrCoulomb, Strain6, Stress6,
};

const YOUNG: f64 = 30_000.0;
const POISSON: f64 = 0.3;

fn elastic_strain(d: &[[f64; 6]; 6], stress: &Stress6) -> Strain6 {
    mat_vec(&invert6(d).unwrap(), stress)
}

/// Mohr-Coulomb triaxial-compression yield stress for confining pressure `p`.
fn mc_triaxial(phi_deg: f64, cohesion: f64, confining: f64) -> (f64, f64) {
    let phi = phi_deg.to_radians();
    let k = (1.0 + phi.sin()) / (1.0 - phi.sin());
    let sigma3 = -confining;
    let sigma1 = (2.0 * cohesion * k.sqrt() + sigma3) / k;
    (sigma1, sigma3)
}

/// Smallest load factor `lambda` at which plastic strain starts.
fn yield_load_factor<M: AdvancedMaterial>(material: &M, elastic: &Strain6, max: f64) -> f64 {
    let mut lo = 0.0;
    let mut hi = max;
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        let mut strain = [0.0; 6];
        for (value, e) in strain.iter_mut().zip(elastic.iter()) {
            *value = mid * e;
        }
        let mut state = MaterialState::new();
        let (_, _, ok) = material.update(&strain, &mut state, 1.0);
        assert!(ok);
        if state.eq_plastic > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn drucker_prager_triaxial_yield_matches_mohr_coulomb() {
    let phi = 30.0;
    let cohesion = 10.0;
    let confining = 10.0;
    let material = DruckerPrager::new(YOUNG, POISSON, cohesion, phi, 0.0).unwrap();
    let (sigma1, sigma3) = mc_triaxial(phi, cohesion, confining);
    let stress = [sigma1, sigma3, sigma3, 0.0, 0.0, 0.0];
    let elastic = elastic_strain(&material.d_matrix(), &stress);

    let lambda = yield_load_factor(&material, &elastic, 2.0);
    assert!(
        (lambda - 1.0).abs() < 1e-6,
        "yield onset at lambda = {lambda}, expected 1.0"
    );

    // At 5 % beyond the yield point the returned stress must lie on the
    // Drucker-Prager cone and on the Mohr-Coulomb meridian.
    let mut strain = [0.0; 6];
    for (value, e) in strain.iter_mut().zip(elastic.iter()) {
        *value = 1.05 * e;
    }
    let mut state = MaterialState::new();
    let (stress_new, _, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    assert!(
        material.yield_function(&stress_new).abs() < 1e-6 * cohesion,
        "DP yield residual {}",
        material.yield_function(&stress_new)
    );
    // Mohr-Coulomb residual for the same returned state.
    let phi_rad = phi.to_radians();
    let k = (1.0 + phi_rad.sin()) / (1.0 - phi_rad.sin());
    let mc_residual = k * stress_new[0] - stress_new[2] - 2.0 * cohesion * k.sqrt();
    assert!(
        mc_residual.abs() < 1e-5 * cohesion,
        "MC residual on the DP meridian: {mc_residual}"
    );
}

#[test]
fn mohr_coulomb_triaxial_yield_matches_analytic() {
    let phi = 30.0;
    let cohesion = 10.0;
    let confining = 10.0;
    let material = MohrCoulomb::new(YOUNG, POISSON, cohesion, phi, 0.0).unwrap();
    let (sigma1, sigma3) = mc_triaxial(phi, cohesion, confining);
    let stress = [sigma1, sigma3, sigma3, 0.0, 0.0, 0.0];
    let elastic = elastic_strain(&material.d_matrix(), &stress);

    let lambda = yield_load_factor(&material, &elastic, 2.0);
    assert!(
        (lambda - 1.0).abs() < 1e-6,
        "yield onset at lambda = {lambda}, expected 1.0"
    );

    let mut strain = [0.0; 6];
    for (value, e) in strain.iter_mut().zip(elastic.iter()) {
        *value = 1.05 * e;
    }
    let mut state = MaterialState::new();
    let (stress_new, _, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    assert!(
        material.yield_function(&stress_new).abs() < 1e-6 * cohesion,
        "MC yield residual {}",
        material.yield_function(&stress_new)
    );
}

#[test]
fn drucker_prager_dilation_sign() {
    let phi = 30.0;
    let cohesion = 10.0;
    let confining = 10.0;
    let (sigma1, sigma3) = mc_triaxial(phi, cohesion, confining);

    for (psi, expected_sign, label) in [
        (30.0, 1.0, "associated dilation"),
        (0.0, 0.0, "no dilation"),
        (-30.0, -1.0, "compaction"),
    ] {
        let material = DruckerPrager::new(YOUNG, POISSON, cohesion, phi, psi).unwrap();
        let stress = [sigma1, sigma3, sigma3, 0.0, 0.0, 0.0];
        let elastic = elastic_strain(&material.d_matrix(), &stress);
        let mut strain = [0.0; 6];
        for (value, e) in strain.iter_mut().zip(elastic.iter()) {
            *value = 1.1 * e;
        }
        let mut state = MaterialState::new();
        let (_, _, ok) = material.update(&strain, &mut state, 1.0);
        assert!(ok);
        let volumetric =
            state.plastic_strain[0] + state.plastic_strain[1] + state.plastic_strain[2];
        match expected_sign {
            1.0 => assert!(volumetric > 0.0, "{label}: {volumetric}"),
            -1.0 => assert!(volumetric < 0.0, "{label}: {volumetric}"),
            _ => assert!(volumetric.abs() < 1e-12, "{label}: {volumetric}"),
        }
    }
}

#[test]
fn mohr_coulomb_dilation_sign() {
    let phi = 30.0;
    let cohesion = 10.0;
    let confining = 10.0;
    let (sigma1, sigma3) = mc_triaxial(phi, cohesion, confining);

    for (psi, expected_sign) in [(30.0, 1.0), (0.0, 0.0), (-30.0, -1.0)] {
        let material = MohrCoulomb::new(YOUNG, POISSON, cohesion, phi, psi).unwrap();
        let stress = [sigma1, sigma3, sigma3, 0.0, 0.0, 0.0];
        let elastic = elastic_strain(&material.d_matrix(), &stress);
        let mut strain = [0.0; 6];
        for (value, e) in strain.iter_mut().zip(elastic.iter()) {
            *value = 1.1 * e;
        }
        let mut state = MaterialState::new();
        let (_, _, ok) = material.update(&strain, &mut state, 1.0);
        assert!(ok);
        let volumetric =
            state.plastic_strain[0] + state.plastic_strain[1] + state.plastic_strain[2];
        if expected_sign > 0.0 {
            assert!(volumetric > 0.0, "psi={psi}: {volumetric}");
        } else if expected_sign < 0.0 {
            assert!(volumetric < 0.0, "psi={psi}: {volumetric}");
        } else {
            assert!(volumetric.abs() < 1e-12, "psi={psi}: {volumetric}");
        }
    }
}

#[test]
fn mohr_coulomb_apex_and_zero_cohesion_deck() {
    // Single-element reference deck `test/mohr1.inp`: E = 210000, nu = 0,
    // friction angle 20 deg, dilation 0 deg, cohesion 0 (the hardening table
    // is c = 0 for every plastic strain).  The deck imposes a uniform axial
    // strain eps_xx = 0.01.  With zero cohesion the pyramid apex is at the
    // origin, which is the closest admissible point, so the reference
    // stresses in `test/mohr1.frd.ref` are zero to round-off.
    let material = MohrCoulomb::new(210_000.0, 0.0, 0.0, 20.0, 0.0).unwrap();
    let mut state = MaterialState::new();
    let (stress, _, ok) = material.update(&[0.01, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(ok);
    let scale = 210_000.0 * 0.01;
    for value in stress {
        assert!(
            value.abs() < 1e-9 * scale,
            "reference stress must vanish, got {value}"
        );
    }
    assert!(state.eq_plastic > 0.0);

    // Above the apex of a cohesive material the return is the apex
    // c/tan(phi).
    let material = MohrCoulomb::new(YOUNG, POISSON, 10.0, 30.0, 0.0).unwrap();
    let apex = material.apex_stress();
    assert!((apex - 10.0 / 30.0f64.to_radians().tan()).abs() < 1e-12);
    let mut state = MaterialState::new();
    let strain = elastic_strain(&material.d_matrix(), &[500.0, 500.0, 500.0, 0.0, 0.0, 0.0]);
    let (stress, _, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    for value in &stress[0..3] {
        assert!(
            (value - apex).abs() < 1e-6 * apex.abs(),
            "apex {value} vs {apex}"
        );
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
fn drucker_prager_tangent_matches_central_difference() {
    let material = DruckerPrager::new(YOUNG, POISSON, 5.0, 25.0, 15.0).unwrap();
    let strain = [1.2e-3, -4.0e-4, -3.0e-4, 8.0e-4, 2.0e-4, -1.0e-4];
    let initial = MaterialState::new();
    let mut state = initial.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "drucker-prager");
}

#[test]
fn drucker_prager_associated_tangent_is_symmetric() {
    let material = DruckerPrager::new(YOUNG, POISSON, 5.0, 25.0, 25.0).unwrap();
    let strain = [1.2e-3, -4.0e-4, -3.0e-4, 8.0e-4, 2.0e-4, -1.0e-4];
    let initial = MaterialState::new();
    let mut state = initial.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "drucker-prager associated");
    // Associated flow gives a symmetric consistent tangent.
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - tangent[j][i]).abs() <= 1e-9 * 1e5,
                "asymmetry at ({i},{j}): {} vs {}",
                tangent[i][j],
                tangent[j][i]
            );
        }
    }
}

#[test]
fn mohr_coulomb_tangent_matches_central_difference() {
    let material = MohrCoulomb::new(YOUNG, POISSON, 5.0, 25.0, 15.0).unwrap();
    let strain = [1.2e-3, -4.0e-4, -3.0e-4, 8.0e-4, 2.0e-4, -1.0e-4];
    let initial = MaterialState::new();
    let mut state = initial.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "mohr-coulomb");
}

#[test]
fn mohr_coulomb_hardening_tangent_matches_central_difference() {
    let material = MohrCoulomb::new(YOUNG, POISSON, 5.0, 25.0, 15.0)
        .unwrap()
        .with_hardening(vec![(0.0, 5.0), (0.5, 55.0)])
        .unwrap();
    let strain = [1.2e-3, -4.0e-4, -3.0e-4, 8.0e-4, 2.0e-4, -1.0e-4];
    let initial = MaterialState::new();
    let mut state = initial.clone();
    let (_, tangent, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    assert!(material.cohesion_at(state.eq_plastic).0 > 5.0);
    let numeric = central_difference(&material, &strain, &initial);
    assert_tangent_close(&tangent, &numeric, "mohr-coulomb-hardening");
}

#[test]
fn mohr_coulomb_pure_shear_return() {
    // Tresca limit phi = psi = 0: pure shear yields at tau = c.  The trial
    // principal stresses are (+mu gamma, 0, -mu gamma), so the returned
    // stresses must be (+c, 0, -c).
    use ccx_materials_advanced::voigt::principal_stress;
    let cohesion = 10.0;
    let material = MohrCoulomb::new(YOUNG, POISSON, cohesion, 0.0, 0.0).unwrap();
    let shear = 5.0e-3;
    let strain = [0.0, 0.0, 0.0, shear, 0.0, 0.0];
    let mut state = MaterialState::new();
    let (stress, _, ok) = material.update(&strain, &mut state, 1.0);
    assert!(ok);
    let (values, _) = principal_stress(&stress);
    assert!(
        (values[0] - values[2] - 2.0 * cohesion).abs() < 1e-8,
        "principal difference {} vs {}",
        values[0] - values[2],
        2.0 * cohesion
    );
    assert!((values[0] + values[2]).abs() < 1e-8, "mean stress changed");
    let volumetric = state.plastic_strain[0] + state.plastic_strain[1] + state.plastic_strain[2];
    assert!(volumetric.abs() < 1e-12);
    assert!(state.plastic_strain[3] > 0.0);
}

#[test]
fn plasticity_elastic_unloading_restores_elastic_tangent() {
    let material = DruckerPrager::new(YOUNG, POISSON, 5.0, 25.0, 15.0).unwrap();
    let d = material.d_matrix();
    let yield_strain = [2.0e-3, -8.0e-4, -6.0e-4, 1.0e-3, 0.0, 0.0];
    let mut state = MaterialState::new();
    let (_, _, ok) = material.update(&yield_strain, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0);
    let previous = state.clone();
    // Unload to half of the elastic strain of the converged state.  The
    // trial stress is then half of the yield stress, i.e. well inside.
    let mut unload = state.plastic_strain;
    for i in 0..6 {
        unload[i] += 0.5 * (yield_strain[i] - state.plastic_strain[i]);
    }
    let (_, tangent, ok) = material.update(&unload, &mut state, 1.0);
    assert!(ok);
    assert_eq!(state, previous);
    for i in 0..6 {
        for j in 0..6 {
            assert!((tangent[i][j] - d[i][j]).abs() < 1e-9);
        }
    }
}

#[test]
fn plasticity_non_finite_strain_is_rejected() {
    let material = MohrCoulomb::new(YOUNG, POISSON, 5.0, 25.0, 15.0).unwrap();
    let mut state = MaterialState::new();
    let (_, _, ok) = material.update(&[f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(!ok);
    let material = DruckerPrager::new(YOUNG, POISSON, 5.0, 25.0, 15.0).unwrap();
    let (_, _, ok) = material.update(&[f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
    assert!(!ok);
}

#[test]
fn plasticity_rejects_invalid_parameters() {
    let bad = [
        DruckerPrager::new(0.0, 0.3, 1.0, 20.0, 0.0),
        DruckerPrager::new(1.0, 0.5, 1.0, 20.0, 0.0),
        DruckerPrager::new(1.0, 0.3, -1.0, 20.0, 0.0),
        DruckerPrager::new(1.0, 0.3, 1.0, 90.0, 0.0),
        DruckerPrager::new(1.0, 0.3, 1.0, 20.0, 90.0),
    ];
    for result in bad {
        assert!(matches!(
            result,
            Err(AdvancedError::InvalidParameter { .. })
        ));
    }
    let bad = [
        MohrCoulomb::new(0.0, 0.3, 1.0, 20.0, 0.0),
        MohrCoulomb::new(1.0, 0.5, 1.0, 20.0, 0.0),
        MohrCoulomb::new(1.0, 0.3, -1.0, 20.0, 0.0),
        MohrCoulomb::new(1.0, 0.3, 1.0, -1.0, 0.0),
        MohrCoulomb::new(1.0, 0.3, 1.0, 20.0, -95.0),
    ];
    for result in bad {
        assert!(matches!(
            result,
            Err(AdvancedError::InvalidParameter { .. })
        ));
    }
}

#[test]
fn mohr_coulomb_from_reference_decks() {
    use std::path::Path;
    let test_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test");
    let parse = |name: &str| -> ccx_model::Material {
        let model = ccx_input::parse_file(&test_dir.join(name))
            .unwrap_or_else(|e| panic!("parse {name}: {e}"));
        model
            .materials
            .into_iter()
            .find(|m| m.name == "MC")
            .unwrap()
    };

    // mohr1.inp: E=210000, nu=0, phi=20, psi=0, hardening (0,0),(1,0).
    let material = parse("mohr1.inp");
    let model = MohrCoulomb::from_material(&material).unwrap();
    assert_eq!((model.young, model.poisson), (210_000.0, 0.0));
    assert_eq!((model.friction_angle, model.dilation_angle), (20.0, 0.0));
    assert_eq!(model.hardening, vec![(0.0, 0.0), (1.0, 0.0)]);
    assert_eq!(model.cohesion_at(0.5), (0.0, 0.0));

    // mohr2.inp: E=21000, nu=0.26, phi=10, psi=10,
    // cohesion 10 at ep=0 and 100 at ep=1.
    let material = parse("mohr2.inp");
    let model = MohrCoulomb::from_material(&material).unwrap();
    assert_eq!((model.young, model.poisson), (21_000.0, 0.26));
    assert_eq!((model.friction_angle, model.dilation_angle), (10.0, 10.0));
    assert_eq!(model.hardening, vec![(0.0, 10.0), (1.0, 100.0)]);
    assert_eq!(model.cohesion_at(-1.0), (10.0, 0.0));
    assert_eq!(model.cohesion_at(0.0), (10.0, 90.0));
    let (c, slope) = model.cohesion_at(0.5);
    assert!((c - 55.0).abs() < 1e-12);
    assert!((slope - 90.0).abs() < 1e-12);
    assert_eq!(model.cohesion_at(2.0), (100.0, 0.0));

    // Missing *MOHR COULOMB is a precise error.
    let mut missing = material;
    missing.mohr_coulomb = None;
    let text = MohrCoulomb::from_material(&missing)
        .unwrap_err()
        .to_string();
    assert!(text.contains("*MOHR COULOMB"), "{text}");
}

#[test]
fn mohr_coulomb_hardening_loads_and_unloads() {
    use std::path::Path;
    let test_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test");
    let deck = ccx_input::parse_file(&test_dir.join("mohr2.inp")).unwrap();
    let material = deck.materials.into_iter().find(|m| m.name == "MC").unwrap();
    let model = MohrCoulomb::from_material(&material).unwrap();

    // Uniaxial stress above the initial yield (phi=10, c=10) produces plastic
    // flow and raises the cohesion through the hardening table.
    let d = model.d_matrix();
    let elastic = elastic_strain(&d, &[30.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let mut state = MaterialState::new();
    let (stress, _, ok) = model.update(&elastic, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > 0.0, "ep={}", state.eq_plastic);
    let (cohesion, _) = model.cohesion_at(state.eq_plastic);
    assert!(cohesion > 10.0, "cohesion={cohesion}");
    assert!(stress[0] > 0.0);

    // Unloading to the plastic strain leaves the state and cohesion unchanged.
    let ep = state.eq_plastic;
    let saved = state.clone();
    let (unloaded, _, ok) = model.update(&saved.plastic_strain, &mut state, 1.0);
    assert!(ok);
    assert!(unloaded[0].abs() < 1e-6 * stress[0].abs());
    assert_eq!(state.eq_plastic, ep);
    assert_eq!(
        model.cohesion_at(state.eq_plastic),
        (cohesion, model.cohesion_at(ep).1)
    );

    // Reloading further increases the accumulated plastic strain and cohesion.
    let further = elastic_strain(&d, &[60.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let (_, _, ok) = model.update(&further, &mut state, 1.0);
    assert!(ok);
    assert!(state.eq_plastic > ep);
    assert!(model.cohesion_at(state.eq_plastic).0 > cohesion);
}

#[test]
fn mohr_coulomb_rejects_invalid_hardening() {
    let base = MohrCoulomb::new(YOUNG, POISSON, 5.0, 20.0, 0.0).unwrap();
    // Decreasing cohesion is not the source's monotone `ident` table.
    assert!(
        base.clone()
            .with_hardening(vec![(0.0, 10.0), (1.0, 5.0)])
            .is_err()
    );
    // Non-increasing plastic strain.
    assert!(base.with_hardening(vec![(0.0, 10.0), (0.0, 20.0)]).is_err());
}

#[test]
fn von_mises_helper_is_consistent() {
    // Sanity check of the stress invariant used by both models.
    let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    assert!((von_mises(&stress) - 100.0).abs() < 1e-12);
}
