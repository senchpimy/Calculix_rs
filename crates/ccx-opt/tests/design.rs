//! Integration tests for the design-variable and response definitions.

use ccx_opt::{
    DesignKind, DesignResponse, DesignVariable, DisplacementComponent, OptError, ResponseKind,
    displacement_norm, kreisselmeier_steinhauser, principal_stresses, total_mass, von_mises,
};

#[test]
fn design_variable_validation() {
    let variable = DesignVariable::new("thickness", DesignKind::Thickness, 0.5, 0.1, 1.0).unwrap();
    assert!((variable.range() - 0.9).abs() < 1e-15);
    assert!(!variable.kind.is_orientation());

    assert!(matches!(
        DesignVariable::new("x", DesignKind::Coordinate, 0.0, 1.0, 2.0),
        Err(OptError::StartOutsideBounds { .. })
    ));
    assert!(matches!(
        DesignVariable::new("x", DesignKind::Coordinate, 0.0, f64::NAN, 2.0),
        Err(OptError::InvalidBounds { .. })
    ));
    assert!(matches!(
        DesignVariable::new("x", DesignKind::Coordinate, f64::INFINITY, 0.0, 2.0),
        Err(OptError::NonFiniteVariable { .. })
    ));
}

#[test]
fn design_response_constraint_target() {
    let response = DesignResponse::new(
        ResponseKind::MisesStress {
            rho: 10.0,
            reference: 100.0,
        },
        1.2,
    )
    .unwrap()
    .with_target(1.0)
    .unwrap();
    assert!((response.violation(0.0) - 0.2).abs() < 1e-14);
    assert!(response.is_satisfied(0.2));
    assert!(!response.is_satisfied(0.1));
}

#[test]
fn displacement_responses_follow_objective_disp() {
    let displacements = [[0.0, 3.0, 4.0], [1.0, 0.0, 0.0]];
    let all = displacement_norm(&displacements, DisplacementComponent::All).unwrap();
    assert!((all - (26.0f64).sqrt()).abs() < 1e-14);
    let x = displacement_norm(&displacements, DisplacementComponent::X).unwrap();
    assert!((x - 1.0).abs() < 1e-14);
}

#[test]
fn ks_response_is_normalised_by_the_reference_stress() {
    // Constant field sigma_i = sigma_ref gives f = 1 + ln(n)/rho.
    let values = [150.0; 3];
    let response = kreisselmeier_steinhauser(&values, 10.0, 150.0).unwrap();
    assert!((response - (1.0 + 3.0f64.ln() / 10.0)).abs() < 1e-14);

    // For large rho the KS function approaches the normalised maximum.
    let values = [90.0, 120.0, 150.0];
    let response = kreisselmeier_steinhauser(&values, 100.0, 150.0).unwrap();
    assert!((response - 1.0).abs() < 1e-4);
}

#[test]
fn stress_measures_match_calcstress() {
    let stress = [100.0, 40.0, -20.0, 15.0, -10.0, 5.0];
    let mises = von_mises(&stress).unwrap();
    let principal = principal_stresses(&stress).unwrap();
    assert!(mises > 0.0);
    assert!(principal[0] >= principal[1]);
    assert!(principal[1] >= principal[2]);

    let response = ResponseKind::Ps1Stress {
        rho: 10.0,
        reference: 150.0,
    };
    assert!((response.stress_measure(&stress).unwrap() - principal[0]).abs() < 1e-14);
    let response = ResponseKind::Ps3Stress {
        rho: 10.0,
        reference: -150.0,
    };
    assert!((response.stress_measure(&stress).unwrap() - principal[2]).abs() < 1e-14);
}

/// Reproduces the MASS design response of `test/opt1.inp` against its reference
/// value in `test/opt1.dat.ref`.
///
/// `opt1.inp` is a unit-square beam of length 8 with density `7.8E-9`, so
/// `m = 8 * 7.8E-9 = 6.24E-8`.  The reference file reports
/// `MASS 0.6240000E-07` (the small difference is the deck's rounded density).
#[test]
fn mass_response_matches_opt1_reference() {
    let reference = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../test/opt1.dat.ref"
    ))
    .expect("test/opt1.dat.ref must be available");
    let expected = reference
        .lines()
        .find(|line| line.trim_start().starts_with("MASS"))
        .and_then(|line| line.split_whitespace().nth(1))
        .and_then(|value| value.parse::<f64>().ok())
        .expect("MASS line in opt1.dat.ref");

    // Unit cross-section, length 8, density 7.8E-9 (opt1.inp).
    let computed = total_mass(7.8e-9, &[8.0]).unwrap();
    assert!((computed - expected).abs() / expected < 1e-6);
    assert!((computed - 6.24e-8).abs() < 1e-20);
}

#[test]
fn ks_parameter_validation_follows_the_manual() {
    assert!(
        DesignResponse::new(
            ResponseKind::Ps3Stress {
                rho: 10.0,
                reference: -150.0
            },
            -10.0
        )
        .is_ok()
    );
    assert!(
        DesignResponse::new(
            ResponseKind::Ps3Stress {
                rho: 10.0,
                reference: 150.0
            },
            -10.0
        )
        .is_err()
    );
    assert!(
        DesignResponse::new(
            ResponseKind::EquivalentPlasticStrain {
                rho: -1.0,
                reference: 0.01
            },
            0.001
        )
        .is_err()
    );
}
