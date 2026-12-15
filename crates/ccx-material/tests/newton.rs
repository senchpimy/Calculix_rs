//! Dense Newton-Raphson driver.

use ccx_material::{MaterialError, NewtonOptions, newton_raphson};

fn rosenbrock(x: &[f64]) -> Result<(Vec<f64>, Vec<f64>), MaterialError> {
    let (x0, x1) = (x[0], x[1]);
    let r = vec![
        2.0 * x0 - 2.0 - 400.0 * x0 * x1 + 400.0 * x0.powi(3),
        200.0 * x1 - 200.0 * x0 * x0,
    ];
    let j = vec![
        2.0 - 400.0 * x1 + 1200.0 * x0 * x0,
        -400.0 * x0,
        -400.0 * x0,
        200.0,
    ];
    Ok((r, j))
}

#[test]
fn solves_rosenbrock() {
    let opts = NewtonOptions::default();
    let result = newton_raphson(&[-1.2, 1.0], &opts, rosenbrock).unwrap();
    assert!((result.x[0] - 1.0).abs() < 1e-8);
    assert!((result.x[1] - 1.0).abs() < 1e-8);
    assert!(result.residual <= opts.tol);
    assert!(result.iterations > 0 && result.iterations <= opts.max_iter);
}

#[test]
fn solves_quadratic_system_in_few_iterations() {
    // x^2 + y^2 = 1, x = y  ->  (1/sqrt(2), 1/sqrt(2))
    let eval = |x: &[f64]| {
        Ok((
            vec![x[0] * x[0] + x[1] * x[1] - 1.0, x[0] - x[1]],
            vec![2.0 * x[0], 2.0 * x[1], 1.0, -1.0],
        ))
    };
    let result = newton_raphson(&[0.8, 0.2], &NewtonOptions::default(), eval).unwrap();
    let expected = 0.5_f64.sqrt();
    assert!((result.x[0] - expected).abs() < 1e-10);
    assert!((result.x[1] - expected).abs() < 1e-10);
    assert!(
        result.iterations <= 10,
        "unexpected iteration count: {}",
        result.iterations
    );
}

#[test]
fn scalar_sqrt_two_converges_in_a_handful_of_iterations() {
    let eval = |x: &[f64]| Ok((vec![x[0] * x[0] - 2.0], vec![2.0 * x[0]]));
    let result = newton_raphson(&[1.0], &NewtonOptions::default(), eval).unwrap();
    assert!((result.x[0] - 2.0_f64.sqrt()).abs() < 1e-10);
    assert!(result.iterations <= 8, "iterations: {}", result.iterations);
}

#[test]
fn initial_guess_at_the_root_uses_zero_iterations() {
    let result = newton_raphson(&[1.0, 1.0], &NewtonOptions::default(), rosenbrock).unwrap();
    assert_eq!(result.iterations, 0);
    assert!(result.residual <= NewtonOptions::default().tol);
}

#[test]
fn non_convergence_is_an_error() {
    let opts = NewtonOptions {
        max_iter: 1,
        tol: 1e-12,
    };
    let error = newton_raphson(&[-1.2, 1.0], &opts, rosenbrock).unwrap_err();
    assert!(matches!(error, MaterialError::NotConverged { .. }));
}

#[test]
fn singular_jacobian_is_an_error() {
    let eval = |x: &[f64]| Ok((vec![x[0], 1.0], vec![1.0, 0.0, 0.0, 0.0]));
    let error = newton_raphson(&[0.0, 0.0], &NewtonOptions::default(), eval).unwrap_err();
    assert!(matches!(
        error,
        MaterialError::SingularJacobian { iteration: 1 }
    ));
}

#[test]
fn dimension_and_finiteness_errors_are_reported() {
    let bad_residual = |_: &[f64]| Ok((vec![0.0, 0.0, 0.0], vec![1.0, 0.0, 0.0, 1.0]));
    assert!(matches!(
        newton_raphson(&[0.0, 0.0], &NewtonOptions::default(), bad_residual),
        Err(MaterialError::DimensionMismatch { .. })
    ));

    let bad_jacobian = |_: &[f64]| Ok((vec![0.0, 0.0], vec![1.0, 0.0, 0.0]));
    assert!(matches!(
        newton_raphson(&[0.0, 0.0], &NewtonOptions::default(), bad_jacobian),
        Err(MaterialError::DimensionMismatch { .. })
    ));

    let non_finite = |_: &[f64]| Ok((vec![f64::NAN], vec![1.0]));
    assert!(matches!(
        newton_raphson(&[0.0], &NewtonOptions::default(), non_finite),
        Err(MaterialError::NonFinite { .. })
    ));

    assert!(newton_raphson(&[], &NewtonOptions::default(), |_| { Ok((vec![], vec![])) }).is_err());
    assert!(
        newton_raphson(
            &[1.0],
            &NewtonOptions {
                max_iter: 0,
                tol: 1e-10
            },
            |x: &[f64]| Ok((vec![x[0]], vec![1.0]))
        )
        .is_err()
    );
    assert!(
        newton_raphson(
            &[1.0],
            &NewtonOptions {
                max_iter: 10,
                tol: 0.0
            },
            |x: &[f64]| Ok((vec![x[0]], vec![1.0]))
        )
        .is_err()
    );
}
