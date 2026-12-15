//! Integration tests for the sequential-linear-programming driver.

use ccx_opt::{OptError, OptOptions, OptResult, optimize_slp};

type Constraint = Box<dyn Fn(&[f64]) -> Result<f64, OptError>>;

fn boxed<F>(function: F) -> Constraint
where
    F: Fn(&[f64]) -> Result<f64, OptError> + 'static,
{
    Box::new(function)
}

fn quadratic(x: &[f64]) -> Result<f64, OptError> {
    Ok((x[0] - 3.0).powi(2) + (x[1] - 2.0).powi(2))
}

/// min (x0-3)^2 + (x1-2)^2 subject to x0 + x1 - 4 <= 0, 0 <= x_i <= 10.
///
/// KKT point: x0 + x1 = 4, grad f = 2(x-opt) = lambda * (1,1) with lambda = 1,
/// hence x = (2.5, 1.5) and f = 0.5.
#[test]
fn slp_converges_to_the_analytic_kkt_point() {
    let constraints = [boxed(|x: &[f64]| Ok(x[0] + x[1] - 4.0))];
    let options = OptOptions {
        max_iterations: 200,
        tolerance: 1e-9,
        ..OptOptions::default()
    };
    let result: OptResult = optimize_slp(
        &quadratic,
        &constraints,
        &[0.0, 0.0],
        &[0.0, 0.0],
        &[10.0, 10.0],
        &options,
    )
    .unwrap();

    assert!(result.converged);
    assert!((result.x[0] - 2.5).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.x[1] - 1.5).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.objective - 0.5).abs() < 1e-8);
    assert!(result.constraints[0] <= 1e-7);
    assert!(!result.history.is_empty());
}

#[test]
fn slp_respects_move_limits_and_bounds() {
    let constraints = [boxed(|x: &[f64]| Ok(x[0] + x[1] - 4.0))];
    let options = OptOptions {
        max_iterations: 500,
        move_limit_fraction: 0.05, // 5 % of the [0,10] range -> 0.5
        tolerance: 1e-9,
        ..OptOptions::default()
    };
    let result = optimize_slp(
        &quadratic,
        &constraints,
        &[0.0, 0.0],
        &[0.0, 0.0],
        &[10.0, 10.0],
        &options,
    )
    .unwrap();

    assert!(result.history.len() > 1);
    for iteration in &result.history {
        assert!(
            iteration.step <= iteration.move_limit + 1e-10,
            "step {} exceeds move limit {}",
            iteration.step,
            iteration.move_limit
        );
        assert!(iteration.step > 0.0);
        for (value, (&lower, &upper)) in iteration
            .x
            .iter()
            .zip([0.0, 0.0].iter().zip([10.0, 10.0].iter()))
        {
            assert!(*value >= lower - 1e-12 && *value <= upper + 1e-12);
        }
        assert!(iteration.constraints[0] <= options.constraint_tolerance);
    }
    assert!((result.x[0] - 2.5).abs() < 1e-5);
    assert!((result.x[1] - 1.5).abs() < 1e-5);
}

#[test]
fn slp_solves_an_unconstrained_box_problem() {
    let objective = |x: &[f64]| Ok((x[0] - 1.0).powi(2) + (x[1] + 2.0).powi(2));
    let options = OptOptions {
        max_iterations: 200,
        tolerance: 1e-10,
        ..OptOptions::default()
    };
    let result = optimize_slp(
        &objective,
        &[],
        &[0.0, 0.0],
        &[-5.0, -5.0],
        &[5.0, 5.0],
        &options,
    )
    .unwrap();
    assert!((result.x[0] - 1.0).abs() < 1e-5);
    assert!((result.x[1] + 2.0).abs() < 1e-5);
    assert!(result.objective < 1e-9);
}

#[test]
fn slp_stops_at_a_bound() {
    // Minimum of (x-5)^2 on [0, 2] is x = 2.
    let objective = |x: &[f64]| Ok((x[0] - 5.0).powi(2));
    let result = optimize_slp(
        &objective,
        &[],
        &[0.0],
        &[0.0],
        &[2.0],
        &OptOptions::default(),
    )
    .unwrap();
    assert!((result.x[0] - 2.0).abs() < 1e-6);
    assert!((result.objective - 9.0).abs() < 1e-6);
}

#[test]
fn slp_reports_bad_bounds_and_dimensions() {
    let options = OptOptions::default();
    assert!(matches!(
        optimize_slp(
            &quadratic,
            &[],
            &[0.0, 0.0],
            &[5.0, 0.0],
            &[0.0, 1.0],
            &options
        ),
        Err(OptError::InvalidBounds { .. })
    ));
    assert!(matches!(
        optimize_slp(&quadratic, &[], &[0.0, 0.0], &[0.0], &[1.0, 1.0], &options),
        Err(OptError::DimensionMismatch { .. })
    ));
    assert!(matches!(
        optimize_slp(
            &quadratic,
            &[],
            &[0.0, 0.0],
            &[1.0, 0.0],
            &[2.0, 1.0],
            &options
        ),
        Err(OptError::StartOutsideBounds { .. })
    ));
    assert!(matches!(
        optimize_slp(&quadratic, &[], &[], &[], &[], &options),
        Err(OptError::Empty(_))
    ));
}

#[test]
fn slp_reports_an_infeasible_start() {
    let constraints = [boxed(|x: &[f64]| Ok(x[0] + x[1] - 4.0))];
    let result = optimize_slp(
        &quadratic,
        &constraints,
        &[3.0, 3.0],
        &[0.0, 0.0],
        &[10.0, 10.0],
        &OptOptions::default(),
    );
    assert!(matches!(result, Err(OptError::InfeasibleStart { .. })));
}

#[test]
fn slp_reports_non_convergence() {
    let objective = |x: &[f64]| Ok((x[0] - 10.0).powi(2));
    let options = OptOptions {
        max_iterations: 1,
        move_limit_fraction: 0.05,
        ..OptOptions::default()
    };
    let result = optimize_slp(&objective, &[], &[0.0], &[0.0], &[10.0], &options);
    assert!(matches!(result, Err(OptError::NotConverged { .. })));
}
