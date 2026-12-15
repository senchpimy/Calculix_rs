//! Reference-temperature (`*EXPANSION, ZERO=`) checks using the material
//! blocks of `beamt3`, `beam8t`, `contactdeleteelement`, `beamt4` and
//! `beam20t`.
//!
//! Formula from `../src/materialdata_me.f:246-300` and
//! `../src/expansions.f:37,71-77`:
//!
//! ```text
//! eps_th = alpha(T1) (T1 - ZERO) - alpha(T0) (T0 - ZERO)
//! ```

use ccx_fem::material::{
    ThermalReference, d6_at_oriented, d6_at_oriented_with_reference, d6_at_oriented_with_zero,
    thermal_expansion, thermal_expansion_strain, thermal_expansion_strain_with_reference,
    thermal_strain, thermal_strain_with_reference, thermal_strain_with_zero,
};
use ccx_model::{DataTableKind, Elastic, ElasticType, Material, Orientation};

fn deck_material(
    name: &str,
    young: f64,
    poisson: f64,
    elastic_rows: Vec<Vec<f64>>,
    zero: Option<f64>,
    alpha_rows: &[(f64, f64)],
) -> Material {
    let mut material = Material {
        name: name.into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young,
            poisson,
            table: elastic_rows,
        }),
        expansion_kind: Some(DataTableKind::Isotropic),
        expansion_zero: zero,
        ..Material::default()
    };
    for &(alpha, temperature) in alpha_rows {
        material.expansion_table.push((alpha, temperature));
        material.expansion_table_rows.push(vec![alpha, temperature]);
    }
    material.expansion = alpha_rows.first().map(|row| row.0);
    material
}

/// The pre-wave implementation: `alpha(T1) T1 - alpha(T0) T0`.
fn old_thermal_strain(
    material: &Material,
    t0: f64,
    t1: f64,
    orientation: Option<&Orientation>,
) -> [f64; 6] {
    let alpha0 = thermal_expansion(material, orientation, t0).unwrap();
    let alpha1 = thermal_expansion(material, orientation, t1).unwrap();
    let mut out = [0.0; 6];
    for i in 0..6 {
        out[i] = alpha1[i] * t1 - alpha0[i] * t0;
    }
    out
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance * expected.abs().max(1.0),
        "{what}: {actual} vs {expected}"
    );
}

fn assert_bits_equal(actual: [f64; 6], expected: [f64; 6], what: &str) {
    for i in 0..6 {
        assert_eq!(
            actual[i].to_bits(),
            expected[i].to_bits(),
            "{what}[{i}]: {} vs {}",
            actual[i],
            expected[i]
        );
    }
}

#[test]
fn beamt3_zero_293_constant_alpha() {
    // beamt3.inp: *ELASTIC 2.05E5, 0.3, 293.; *EXPANSION, TYPE=ISO,
    // ZERO=293.; 11.5E-6, 373.; initial temperature 293, N1=300 ... N10=1200.
    let m = deck_material(
        "EL",
        2.05e5,
        0.3,
        vec![vec![2.05e5, 0.3, 293.0]],
        Some(293.0),
        &[(11.5e-6, 373.0)],
    );
    assert_eq!(m.expansion_zero, Some(293.0));
    let alpha = thermal_expansion(&m, None, 300.0).unwrap();
    let a = 11.5e-6;
    assert_eq!(alpha, [a, a, a, 0.0, 0.0, 0.0]);

    // Single-temperature expansion from the reference: alpha*(T-293).
    let at_zero = thermal_expansion_strain(&m, None, 293.0, 293.0).unwrap();
    assert!(at_zero.iter().all(|v| *v == 0.0));
    let at_800 = thermal_expansion_strain(&m, None, 800.0, 293.0).unwrap();
    assert_close(at_800[0], a * (800.0 - 293.0), 1e-15, "beamt3 T=800");
    assert_eq!(at_800[1], at_800[0]);
    assert_eq!(at_800[2], at_800[0]);
    assert!(at_800[3..].iter().all(|v| *v == 0.0));

    // Two-temperature CJX formula, including a state above the reference.
    let expected = a * (300.0 - 293.0) - a * (293.0 - 293.0);
    let strain = thermal_strain(&m, 293.0, 300.0, None).unwrap();
    assert_close(strain[0], expected, 1e-15, "beamt3 N1=300");
    let expected = a * (800.0 - 293.0) - a * (400.0 - 293.0);
    let strain = thermal_strain(&m, 400.0, 800.0, None).unwrap();
    assert_close(strain[0], expected, 1e-15, "beamt3 400->800");
}

#[test]
fn beam8t_zero_293_two_materials() {
    // beam8t.inp: initial 293 -> 500, ZERO=293, EL1 alpha=1e-6, EL2 alpha=2e-6.
    for (name, alpha) in [("EL1", 1.0e-6), ("EL2", 2.0e-6)] {
        let m = deck_material(
            name,
            210_000.0,
            0.3,
            vec![vec![210_000.0, 0.3]],
            Some(293.0),
            &[(alpha, 0.0)],
        );
        let eta = thermal_expansion_strain(&m, None, 500.0, 293.0).unwrap();
        assert_close(
            eta[0],
            alpha * (500.0 - 293.0),
            1e-15,
            &format!("beam8t {name} single-temperature"),
        );
        let strain = thermal_strain(&m, 293.0, 500.0, None).unwrap();
        let expected = alpha * (500.0 - 293.0) - alpha * (293.0 - 293.0);
        assert_close(strain[0], expected, 1e-15, &format!("beam8t {name}"));
        assert!(strain[3..].iter().all(|v| *v == 0.0));
    }
}

#[test]
fn contactdeleteelement_zero_20() {
    // contactdeleteelement.inp: *EXPANSION, ZERO=20; 1.1E-5.
    let alpha = 1.1e-5;
    let m = deck_material(
        "S235",
        210_000.0,
        0.28,
        vec![vec![210_000.0, 0.28]],
        Some(20.0),
        &[(alpha, 0.0)],
    );
    assert_eq!(m.expansion_zero, Some(20.0));
    let at_293 = thermal_expansion_strain(&m, None, 293.0, 20.0).unwrap();
    assert_close(at_293[0], alpha * (293.0 - 20.0), 1e-15, "contact T=293");
    let at_zero = thermal_expansion_strain(&m, None, 20.0, 20.0).unwrap();
    assert!(at_zero.iter().all(|v| *v == 0.0));
    let below = thermal_expansion_strain(&m, None, 0.0, 20.0).unwrap();
    assert_close(below[0], -alpha * 20.0, 1e-15, "contact T=0");

    let expected = alpha * (500.0 - 20.0) - alpha * (293.0 - 20.0);
    let strain = thermal_strain(&m, 293.0, 500.0, None).unwrap();
    assert_close(strain[0], expected, 1e-15, "contact 293->500");

    // Explicit `t_zero` overrides the material field.
    let overridden = thermal_strain_with_zero(&m, 293.0, 500.0, None, 0.0).unwrap();
    assert_bits_equal(
        overridden,
        old_thermal_strain(&m, 293.0, 500.0, None),
        "contact explicit t_zero=0",
    );
}

#[test]
fn beamt4_zero_0_is_bit_identical_to_old() {
    // beamt4.inp: ZERO=0, alpha = 12e-6 at 0 and 24e-6 at 1000.
    let alpha_rows = [(12.0e-6, 0.0), (24.0e-6, 1000.0)];
    let m = deck_material(
        "EL",
        210_000.0,
        0.3,
        vec![vec![210_000.0, 0.3, 0.0], vec![100_000.0, 0.3, 1000.0]],
        Some(0.0),
        &alpha_rows,
    );
    assert_close(
        thermal_expansion(&m, None, 100.0).unwrap()[0],
        13.2e-6,
        1e-15,
        "beamt4 alpha(100)",
    );
    assert_close(
        thermal_expansion(&m, None, 900.0).unwrap()[0],
        22.8e-6,
        1e-15,
        "beamt4 alpha(900)",
    );
    let temperatures = [0.0, 100.0, 350.0, 500.0, 900.0, 1000.0, 1300.0];
    for &t0 in &temperatures {
        for &t1 in &temperatures {
            let got = thermal_strain(&m, t0, t1, None).unwrap();
            let old = old_thermal_strain(&m, t0, t1, None);
            assert_bits_equal(got, old, &format!("beamt4 ZERO=0 {t0}->{t1}"));

            // `None` (parser default 0.0) is bit-identical to `Some(0.0)`.
            let mut none = m.clone();
            none.expansion_zero = None;
            assert_bits_equal(
                thermal_strain(&none, t0, t1, None).unwrap(),
                got,
                &format!("beamt4 ZERO=None {t0}->{t1}"),
            );
            assert_eq!(ThermalReference::from_material(&none).zero, 0.0);
            assert_eq!(ThermalReference::from_material(&m).zero, 0.0);
        }
    }
    // Deck initial 100 -> final 900: 22.8e-6*900 - 13.2e-6*100 = 0.0192.
    let strain = thermal_strain(&m, 100.0, 900.0, None).unwrap();
    assert_close(strain[0], 0.0192, 1e-15, "beamt4 100->900");
    assert_bits_equal(
        thermal_strain_with_reference(&m, 100.0, 900.0, None, ThermalReference::ZERO).unwrap(),
        strain,
        "beamt4 ThermalReference::ZERO",
    );
}

#[test]
fn beam20t_default_none_and_absolute_elastic_table() {
    // beam20t.inp: no ZERO= (None -> 0), alpha = 4e-6@-1300, 12e-6@-100,
    // 20e-6@1100, 28e-6@2300; elastic E = 270000, 210000, 150000, 90000.
    let alpha_rows = [
        (4.0e-6, -1300.0),
        (12.0e-6, -100.0),
        (20.0e-6, 1100.0),
        (28.0e-6, 2300.0),
    ];
    let elastic_rows = vec![
        vec![270_000.0, 0.3, -1300.0],
        vec![210_000.0, 0.3, -100.0],
        vec![150_000.0, 0.3, 1100.0],
        vec![90_000.0, 0.3, 2300.0],
    ];
    let m = deck_material("EL", 270_000.0, 0.3, elastic_rows, None, &alpha_rows);
    assert_eq!(m.expansion_zero, None);
    assert_eq!(ThermalReference::from_material(&m).zero, 0.0);

    assert_close(
        thermal_expansion(&m, None, 500.0).unwrap()[0],
        16.0e-6,
        1e-15,
        "beam20t alpha(500)",
    );
    // Outside the table the interpolation clamps to the end coefficients.
    assert_close(
        thermal_expansion(&m, None, -2000.0).unwrap()[0],
        4.0e-6,
        1e-15,
        "beam20t alpha(-2000)",
    );
    assert_close(
        thermal_expansion(&m, None, 3000.0).unwrap()[0],
        28.0e-6,
        1e-15,
        "beam20t alpha(3000)",
    );

    for &t0 in &[0.0, 100.0, 500.0, 1000.0] {
        for &t1 in &[0.0, 500.0, 750.0, 1000.0] {
            let got = thermal_strain(&m, t0, t1, None).unwrap();
            let old = old_thermal_strain(&m, t0, t1, None);
            assert_bits_equal(got, old, &format!("beam20t None {t0}->{t1}"));
        }
    }

    // `*ELASTIC` interpolation uses the absolute temperature, not T-ZERO.
    // At T=0, between -100 (210000) and 1100 (150000), E = 205000; the
    // isotropic uniaxial modulus is D1111 = E(1-nu)/((1+nu)(1-2nu)).
    let d1111 = |young: f64| young * (1.0 - 0.3) / ((1.0 + 0.3) * (1.0 - 2.0 * 0.3));
    let d0 = d6_at_oriented(&m, None, 0.0).unwrap();
    assert_close(d0[0][0], d1111(205_000.0), 1e-12, "beam20t E(0)");
    let d0_ref =
        d6_at_oriented_with_reference(&m, None, 0.0, ThermalReference::new(2300.0)).unwrap();
    assert_eq!(
        d0_ref[0][0].to_bits(),
        d0[0][0].to_bits(),
        "ThermalReference must not shift *ELASTIC lookup"
    );
    let d0_zero = d6_at_oriented_with_zero(&m, None, 0.0, 2300.0).unwrap();
    assert_eq!(d0_zero[0][0].to_bits(), d0[0][0].to_bits());
    let d2300 = ThermalReference::new(2300.0)
        .d6_at_oriented(&m, None, 2300.0)
        .unwrap();
    assert_close(d2300[0][0], d1111(90_000.0), 1e-12, "beam20t E(2300)");
}

#[test]
fn anisotropic_orientation_and_reference_combine() {
    let mut m = Material {
        name: "ORTHO".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        expansion_kind: Some(DataTableKind::Orthotropic),
        expansion_zero: Some(293.0),
        expansion_table: vec![(1.0e-5, 373.0)],
        expansion_table_rows: vec![vec![1.0e-5, 2.0e-5, 3.0e-5, 373.0]],
        ..Material::default()
    };
    m.expansion = Some(1.0e-5);
    let orientation = Orientation {
        name: "ROT".into(),
        point_a: [0.0, 1.0, 0.0],
        point_b: [1.0, 0.0, 0.0],
        rotation_deg: 0.0,
        distribution: None,
    };
    let alpha = thermal_expansion(&m, Some(&orientation), 600.0).unwrap();
    assert_close(alpha[0], 2.0e-5, 1e-15, "rotated alpha x");
    assert_close(alpha[1], 1.0e-5, 1e-15, "rotated alpha y");
    assert_close(alpha[2], 3.0e-5, 1e-15, "rotated alpha z");

    let single = thermal_expansion_strain_with_reference(
        &m,
        Some(&orientation),
        600.0,
        ThermalReference::new(293.0),
    )
    .unwrap();
    assert_close(single[0], 2.0e-5 * (600.0 - 293.0), 1e-15, "single x");
    assert_close(single[1], 1.0e-5 * (600.0 - 293.0), 1e-15, "single y");
    assert_close(single[2], 3.0e-5 * (600.0 - 293.0), 1e-15, "single z");

    let strain = thermal_strain_with_reference(
        &m,
        293.0,
        600.0,
        Some(&orientation),
        ThermalReference::from_material(&m),
    )
    .unwrap();
    assert_close(strain[0], 2.0e-5 * (600.0 - 293.0), 1e-15, "strain x");
    assert_close(strain[1], 1.0e-5 * (600.0 - 293.0), 1e-15, "strain y");
    assert_close(strain[2], 3.0e-5 * (600.0 - 293.0), 1e-15, "strain z");
    assert!(strain[3..].iter().all(|v| *v == 0.0));

    // Context methods expose the same reference to expansion, strain and D.
    let reference = ThermalReference::new(293.0);
    assert_eq!(
        reference
            .thermal_strain(&m, 293.0, 600.0, Some(&orientation))
            .unwrap(),
        strain
    );
    assert_eq!(
        reference
            .thermal_expansion_strain(&m, Some(&orientation), 600.0)
            .unwrap(),
        single
    );
    assert_eq!(
        reference
            .thermal_expansion(&m, Some(&orientation), 600.0)
            .unwrap(),
        alpha
    );
}
