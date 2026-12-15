//! Integration tests for the sensitivity routines.

use ccx_opt::{
    OptError, finite_difference_sensitivity, principal_stresses, stress_sensitivity, von_mises,
};

#[test]
fn finite_difference_of_known_function_is_accurate() {
    // f(x, y) = x^3 + 2 y^2 + x y
    // df/dx = 3 x^2 + y,  df/dy = 4 y + x
    let eval = |x: &[f64]| Ok(x[0].powi(3) + 2.0 * x[1].powi(2) + x[0] * x[1]);
    let x = [1.2, -0.7];
    let gradient = finite_difference_sensitivity(&x, eval, 1e-6).unwrap();
    let exact = [3.0 * x[0] * x[0] + x[1], 4.0 * x[1] + x[0]];
    for (computed, expected) in gradient.iter().zip(exact.iter()) {
        let relative = (computed - expected).abs() / expected.abs().max(1.0);
        assert!(relative < 1e-6, "{computed} vs {expected}");
    }
}

#[test]
fn finite_difference_of_linear_function_is_exact() {
    let eval = |x: &[f64]| Ok(2.0 * x[0] - 3.0 * x[1] + 5.0);
    let gradient = finite_difference_sensitivity(&[7.0, -2.0], eval, 1e-5).unwrap();
    assert!((gradient[0] - 2.0).abs() < 1e-9);
    assert!((gradient[1] + 3.0).abs() < 1e-9);
}

#[test]
fn finite_difference_rejects_bad_input() {
    let eval = |x: &[f64]| Ok(x[0]);
    assert!(matches!(
        finite_difference_sensitivity(&[], eval, 1e-6),
        Err(OptError::Empty(_))
    ));
    assert!(matches!(
        finite_difference_sensitivity(&[1.0], eval, 0.0),
        Err(OptError::InvalidStep(_))
    ));
    assert!(matches!(
        finite_difference_sensitivity(&[1.0], eval, f64::NAN),
        Err(OptError::InvalidStep(_))
    ));
}

#[test]
fn stress_sensitivity_of_uniaxial_field() {
    // sigma = [100, 0, 0, 0, 0, 0]; svm = 100.
    // d(svm)/d(sxx) = 1, d(svm)/d(syy) = -0.5.
    let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let derivatives = [
        [2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    ];
    let result = stress_sensitivity(&stress, &derivatives).unwrap();
    assert!((result[0] - 2.0).abs() < 1e-12);
    assert!((result[1] + 0.5).abs() < 1e-12);
    // Superposition: d(sxx) + d(syy) changes svm by 1 - 0.5 = 0.5.
    assert!((result[2] - 0.5).abs() < 1e-12);
    assert_eq!(result[3], 0.0);
    assert_eq!(result[4], 0.0);
    assert_eq!(result[5], 0.0);
}

#[test]
fn stress_sensitivity_rejects_more_than_six_variables() {
    let derivatives = [[0.0; 6]; 7];
    assert!(matches!(
        stress_sensitivity(&[1.0, 0.0, 0.0, 0.0, 0.0, 0.0], &derivatives),
        Err(OptError::DimensionMismatch { .. })
    ));
}

#[test]
fn equivalent_stress_and_principal_values() {
    let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    assert!((von_mises(&stress).unwrap() - 100.0).abs() < 1e-12);
    let principal = principal_stresses(&stress).unwrap();
    assert!((principal[0] - 100.0).abs() < 1e-12);
    assert!(principal[1].abs() < 1e-12);
    assert!(principal[2].abs() < 1e-12);
}

#[test]
fn stress_sensitivity_matches_finite_difference_of_von_mises() {
    // Cross-check the analytic chain rule against a finite difference of the
    // equivalent stress along a design direction.
    let stress = [80.0, -20.0, 10.0, 25.0, -5.0, 15.0];
    let derivative = [2.0, -1.0, 0.5, 3.0, -2.0, 1.0];
    let analytic = stress_sensitivity(&stress, &[derivative]).unwrap()[0];
    let h = 1e-6;
    let plus = std::array::from_fn(|i| stress[i] + h * derivative[i]);
    let minus = std::array::from_fn(|i| stress[i] - h * derivative[i]);
    let numeric = (von_mises(&plus).unwrap() - von_mises(&minus).unwrap()) / (2.0 * h);
    assert!((analytic - numeric).abs() < 1e-7, "{analytic} vs {numeric}");
}
