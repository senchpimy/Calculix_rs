//! Tests for the embedded `*USER MATERIAL` models mapped from the reference
//! decks.

use std::path::{Path, PathBuf};

use ccx_materials_advanced::{
    AdvancedMaterial, IdealGasUserMaterial, MaterialState, OneSidedKind, OneSidedUserMaterial,
    UserMaterialModel,
};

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

#[test]
fn linear_iso_user_material_from_beamu() {
    let material = parsed_material("beamu.inp", "LIN_ISO_EL");
    let model = UserMaterialModel::from_material(&material).unwrap();
    let (stress, tangent, ok) = model.update(
        &[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    assert!(ok);
    // E = 210000, nu = 0.3 and a uniaxial *strain* state: the lateral
    // stresses follow from lambda.
    assert!((stress[0] - 282.692_307_692_307_7).abs() < 1e-9);
    assert!((stress[1] - 121.153_846_153_846_16).abs() < 1e-9);
    assert!((tangent[0][0] - 282_692.307_692_307_7).abs() < 1e-6);
    assert!(!model.is_finite_strain());
}

#[test]
fn biot_linear_user_material_from_largerot_decks() {
    // largerot2: UNDO_NLGEOM_LIN_ISO_EL_1 with E, nu.
    let material = parsed_material("largerot2.inp", "UNDO_NLGEOM_LIN_ISO_EL_1");
    let model = UserMaterialModel::from_material(&material).unwrap();
    assert!(model.is_finite_strain());
    let strain = [1.0e-3, -2.0e-4, -2.0e-4, 1.0e-4, 0.0, 0.0];
    let (stress, tangent, ok) = model.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok);
    // Small strain: Biot strain reduces to the infinitesimal strain, so the
    // isotropic response must equal E/(1+nu) etc.
    let reference = {
        let mut st = MaterialState::new();
        UserMaterialModel::from_material(&parsed_material("beamu.inp", "LIN_ISO_EL"))
            .unwrap()
            .update(&strain, &mut st, 1.0)
            .0
    };
    for i in 0..6 {
        assert!((stress[i] - reference[i]).abs() < 1e-2 * (1.0 + reference[i].abs()));
    }
    let reference_tangent = central_difference(
        |e| {
            let mut st = MaterialState::new();
            model.update(e, &mut st, 1.0).0
        },
        &strain,
    );
    let scale = reference_tangent
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference_tangent[i][j]).abs() <= 1e-6 * scale,
                "biot tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference_tangent[i][j]
            );
        }
    }

    // largerot4: nine orthotropic constants (the tenth value is temperature).
    let material = parsed_material("largerot4.inp", "UNDO_NLGEOM_LIN_EL_1");
    let model = UserMaterialModel::from_material(&material).unwrap();
    let (stress, _, ok) = model.update(
        &[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    assert!(ok);
    assert!(stress[0] > 0.0);
    assert!(stress[1] > 0.0); // orthotropic coupling

    // largerot5: fully anisotropic 21 constants (plus temperature).
    let material = parsed_material("largerot5.inp", "UNDO_NLGEOM_LIN_EL_1");
    let model = UserMaterialModel::from_material(&material).unwrap();
    let (stress, _, ok) = model.update(
        &[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    assert!(ok);
    assert!(stress.iter().all(|v| v.is_finite()));
}

#[test]
fn ciarlet_user_material_from_beamp_ciarlet() {
    let material = parsed_material("beamp_ciarlet.inp", "CIARLET_ELEL");
    let model = UserMaterialModel::from_material(&material).unwrap();
    assert_eq!(model.name(), "CIARLET_EL");
    let strain = [1.0e-3, -2.0e-4, -3.0e-4, 1.0e-4, -5.0e-5, 2.0e-5];
    let (stress, tangent, ok) = model.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok);
    // Small-strain limit: Ciarlet reduces to isotropic elasticity at C=I
    // (the `(det C - 1)` term is second order).
    let (iso, _, _) = UserMaterialModel::from_material(&parsed_material("beamu.inp", "LIN_ISO_EL"))
        .unwrap()
        .update(&strain, &mut MaterialState::new(), 1.0);
    for i in 0..6 {
        assert!((stress[i] - iso[i]).abs() < 1e-2 * (1.0 + iso[i].abs()));
    }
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
                "ciarlet tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn tension_only_and_compression_only_user_materials() {
    // leifer2: TENSION_ONLY / 3790, 1.
    let material = parsed_material("leifer2.inp", "TENSION_ONLY");
    let tension = UserMaterialModel::from_material(&material).unwrap();
    match &tension {
        UserMaterialModel::OneSided(m) => {
            assert_eq!(m.kind, OneSidedKind::Tension);
            assert_eq!(m.young, 3790.0);
        }
        other => panic!("expected one-sided model, got {other:?}"),
    }
    let (positive, _, _) = tension.update(
        &[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    let (negative, _, _) = tension.update(
        &[-1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    // `umat_tension_only.f`: f = E lambda (1/2 + atan(lambda/eps)/pi),
    // eps = p_max pi / E. For E=3790, p_max=1 and lambda=1e-3 this gives
    // about 2.955 (not the full E*lambda).
    let eps = std::f64::consts::PI / 3790.0;
    let expected = 3790.0 * 1.0e-3 * (0.5 + (1.0e-3_f64 / eps).atan() / std::f64::consts::PI);
    assert!((positive[0] - expected).abs() < 1e-9);
    let expected_negative =
        3790.0 * -1.0e-3 * (0.5 + (-1.0e-3_f64 / eps).atan() / std::f64::consts::PI);
    assert!((negative[0] - expected_negative).abs() < 1e-9);
    assert!(
        positive[0] > 3.0 * negative[0].abs(),
        "tension-only negative {negative:?}"
    );

    // concretebeam: COMPRESSION_ONLY / 1.4e10, 1.e5.
    let material = parsed_material("concretebeam.inp", "COMPRESSION_ONLY");
    let compression = UserMaterialModel::from_material(&material).unwrap();
    let (positive, _, _) = compression.update(
        &[1.0e-5, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    let (negative, _, _) = compression.update(
        &[-1.0e-5, 0.0, 0.0, 0.0, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    let eps_comp = 1.0e5 * std::f64::consts::PI / 1.4e10;
    let expected_positive =
        1.4e10 * 1.0e-5 * (0.5 + (-1.0e-5_f64 / eps_comp).atan() / std::f64::consts::PI);
    assert!((positive[0] - expected_positive).abs() < 1e-4);
    assert!(
        negative[0].abs() > 1.5 * positive[0].abs(),
        "compression-only positive/negative {positive:?} {negative:?}"
    );
}

#[test]
fn one_sided_tangent_matches_central_difference() {
    let model = OneSidedUserMaterial::tension(3790.0, 1.0).unwrap();
    let strain = [5.0e-4, 1.0e-4, -2.0e-4, 1.0e-4, 0.0, 0.0];
    let (_, tangent, _) = model.update(&strain, &mut MaterialState::new(), 1.0);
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
                "one-sided tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn ideal_gas_user_material_from_acou5() {
    let material = parsed_material("acou5.inp", "IDEAL_GAS");
    let model = UserMaterialModel::from_material(&material).unwrap();
    match &model {
        UserMaterialModel::IdealGas(m) => assert!((m.rho0r - 287.058).abs() < 1e-12),
        other => panic!("expected ideal gas, got {other:?}"),
    }
    let gas = IdealGasUserMaterial::new(287.058)
        .unwrap()
        .at_temperature(300.0)
        .at_absolute_zero(0.0);
    let (stress, _, ok) = gas.update(&[0.0; 6], &mut MaterialState::new(), 1.0);
    assert!(ok);
    for value in &stress[..3] {
        assert!((value + 287.058 * 300.0).abs() < 1e-9);
    }
}

#[test]
fn external_and_not_ported_user_materials_report_precisely() {
    // ABAQUS / ABAQUSNL are external wrappers.
    for (deck, name) in [("beamabq.inp", "ABAQUS"), ("beamabqnl.inp", "ABAQUSNL")] {
        let material = parsed_material(deck, name);
        let error = UserMaterialModel::from_material(&material).unwrap_err();
        let text = error.to_string();
        assert!(text.contains("external"), "{deck}: {text}");
    }
    // ANISO_CREEP needs the external creep subroutine.
    let material = parsed_material("beamcr2.inp", "ANISO_CREEP");
    let text = UserMaterialModel::from_material(&material)
        .unwrap_err()
        .to_string();
    assert!(text.contains("creep"), "{text}");
    // Embedded crystal plasticity now maps to the full models.
    let material = parsed_material("sc123.inp", "SINGLE_CRYSTAL");
    let model = UserMaterialModel::from_material(&material).unwrap();
    assert_eq!(model.name(), "SINGLE_CRYSTAL");
    let material = parsed_material("sc123creep.inp", "SINGLE_CRYSTAL_CREEP");
    let model = UserMaterialModel::from_material(&material).unwrap();
    assert_eq!(model.name(), "SINGLE_CRYSTAL_CREEP");
    // Unknown name: the Fortran `umat_main` exit path.
    let mut material = parsed_material("beamu.inp", "LIN_ISO_EL");
    material.name = "CRACK".to_string();
    let text = UserMaterialModel::from_material(&material)
        .unwrap_err()
        .to_string();
    assert!(text.contains("external"), "{text}");
}

#[test]
#[allow(clippy::needless_range_loop)]
fn elastic_fiber_energy_derivative_matches_stress() {
    use ccx_materials_advanced::ElasticFiberUserMaterial;
    let model =
        ElasticFiberUserMaterial::from_constants(&[1000.0, 0.01, 0.8, 0.2, 10.0, 0.1]).unwrap();
    let strain = [1.0e-3, -2.0e-4, -3.0e-4, 1.0e-4, -2.0e-5, 3.0e-5];
    let direction = [2.0e-4, -1.0e-4, 3.0e-4, 2.0e-4, 1.0e-4, -2.0e-4];
    let energy = |e: &[f64; 6]| -> f64 {
        // U = C1 (I1b - 3) + (sqrt(det C) - 1)/C2
        //     + sum k1 (J-1) exp(k2 (J-1)^2) for J>=1
        let mut c = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = if i == j { 1.0 } else { 0.0 };
            }
        }
        for i in 0..3 {
            c[i][i] += 2.0 * e[i];
        }
        c[0][1] += e[3];
        c[1][0] += e[3];
        c[0][2] += e[4];
        c[2][0] += e[4];
        c[1][2] += e[5];
        c[2][1] += e[5];
        let det = c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[2][1])
            - c[0][1] * (c[1][0] * c[2][2] - c[1][2] * c[2][0])
            + c[0][2] * (c[1][0] * c[2][1] - c[1][1] * c[2][0]);
        let v33 = det.powf(-1.0 / 3.0);
        let i1 = c[0][0] + c[1][1] + c[2][2];
        let mut u = model.c1 * (i1 * v33 - 3.0) + (det - 2.0 * det.sqrt()) / model.c2;
        for fiber in &model.fibers {
            let a = fiber.direction;
            let mut v4 = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    v4 += a[i] * c[i][j] * a[j];
                }
            }
            let j = v4 * v33 - 1.0;
            if j >= 0.0 {
                // The source's dU/dC is `k1 j exp(k2 j^2) dJ/dC`, i.e. the
                // potential is k1/(2 k2) (exp(k2 j^2) - 1).
                u += fiber.k1 / (2.0 * fiber.k2) * ((fiber.k2 * j * j).exp() - 1.0);
            }
        }
        u
    };
    let (stress, _, ok) = model.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok);
    let h = 1.0e-7;
    let mut plus = strain;
    let mut minus = strain;
    for i in 0..6 {
        plus[i] += h * direction[i];
        minus[i] -= h * direction[i];
    }
    let derivative = (energy(&plus) - energy(&minus)) / (2.0 * h);
    // dU = S : dE; the engineering shear direction is converted to the tensor
    // component (gamma = 2 E) for the off-diagonal terms.
    let mut expected = 0.0;
    for i in 0..6 {
        expected += stress[i] * direction[i];
    }
    assert!(
        (derivative - expected).abs() <= 1e-5 * (1.0 + expected.abs()),
        "dU={derivative} S:dE={expected}"
    );
}

#[test]
fn ogden_from_beamog_and_tangent() {
    use ccx_materials_advanced::{AdvancedMaterial, Ogden};
    let material = parsed_material("beamog.inp", "HY");
    let model = Ogden::from_material(&material).unwrap();
    assert_eq!(model.terms.len(), 1);
    assert!((model.terms[0].0 - 3.488).abs() < 1e-12);
    assert!((model.terms[0].1 - 2.163).abs() < 1e-12);
    // Small-strain shear: the initial shear modulus of Ogden is sum(mu_m).
    let (stress, _, ok) = model.update(
        &[0.0, 0.0, 0.0, 1.0e-4, 0.0, 0.0],
        &mut MaterialState::new(),
        1.0,
    );
    assert!(ok);
    assert!((stress[3] - 3.488 * 1.0e-4).abs() < 1.0e-6);
    let strain = [1.0e-3, -2.0e-4, -3.0e-4, 1.0e-4, -5.0e-5, 2.0e-5];
    let (_, tangent, ok) = model.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok);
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
                "ogden tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn single_crystal_and_fiber_orientation_are_applied() {
    let path = test_dir().join("sc123.inp");
    let model = ccx_input::parse_file(&path).unwrap();
    let orientation = model
        .orientations
        .iter()
        .find(|o| o.name == "OR1")
        .expect("OR1 orientation");
    let material = model
        .materials
        .iter()
        .find(|m| m.name == "SINGLE_CRYSTAL")
        .unwrap();
    let unrotated = UserMaterialModel::from_material(material).unwrap();
    let rotated =
        UserMaterialModel::from_material_with_orientation(material, Some(orientation)).unwrap();
    let strain = [1.0e-4, -2.0e-5, -3.0e-5, 1.0e-5, 0.0, 0.0];
    let (s1, _, ok1) = unrotated.update(&strain, &mut MaterialState::new(), 1.0);
    let (s2, _, ok2) = rotated.update(&strain, &mut MaterialState::new(), 1.0);
    assert!(ok1 && ok2);
    assert!(s1.iter().all(|v| v.is_finite()) && s2.iter().all(|v| v.is_finite()));
    assert!(
        s1.iter().zip(s2.iter()).any(|(a, b)| (a - b).abs() > 1e-3),
        "orientation had no effect: {s1:?} vs {s2:?}"
    );

    // ELASTIC_FIBER: direction (1,0,0) rotated by 90 deg about z becomes
    // (0,1,0).
    let fiber = ccx_materials_advanced::ElasticFiberUserMaterial::from_constants(&[
        1000.0, 0.01, 1.0, 0.0, 10.0, 0.1,
    ])
    .unwrap()
    .with_orientation([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
    let d = fiber.fibers[0].direction;
    assert!(d[0].abs() < 1e-12 && (d[1] - 1.0).abs() < 1e-12 && d[2].abs() < 1e-12);
}

#[test]
fn elastic_fiber_maps_from_a_parsed_deck() {
    use ccx_materials_advanced::ElasticFiberUserMaterial;
    let model = ccx_input::parse_deck(
        "\
*MATERIAL,NAME=ELASTIC_FIBER
*USER MATERIAL,CONSTANTS=6
1000.,0.01,1.,0.,10.,0.1
*SOLID SECTION,ELSET=EALL,MATERIAL=ELASTIC_FIBER
",
    )
    .unwrap();
    let material = &model.materials[0];
    let mapped = UserMaterialModel::from_material(material).unwrap();
    assert_eq!(mapped.name(), "ELASTIC_FIBER");
    let fiber = ElasticFiberUserMaterial::from_material(material).unwrap();
    assert_eq!(fiber.fibers.len(), 1);
    assert_eq!(fiber.fibers[0].direction, [1.0, 0.0, 0.0]);
    assert!((fiber.c2 - 0.01).abs() < 1e-15);
}

#[test]
fn thermal_user_material_is_rejected() {
    let mut material = parsed_material("beamu.inp", "LIN_ISO_EL");
    material.user_material.as_mut().unwrap().kind = ccx_model::UserMaterialKind::Thermal;
    let text = UserMaterialModel::from_material(&material)
        .unwrap_err()
        .to_string();
    assert!(text.contains("THERMAL"), "{text}");
}
