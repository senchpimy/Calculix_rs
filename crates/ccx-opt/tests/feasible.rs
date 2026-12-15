//! Integration tests of the feasible-direction (gradient-projection) driver.

use ccx_opt::{
    ConstraintGradient, ConstraintSense, FeasibleConstraint, FeasibleOptions, OptError,
    gradient_projection_direction, optimize_feasible_direction,
};

fn quadratic(x: &[f64]) -> Result<f64, OptError> {
    Ok((x[0] - 2.0).powi(2) + (x[1] - 2.0).powi(2))
}

fn options(move_limit: f64) -> FeasibleOptions {
    FeasibleOptions {
        max_iterations: 2000,
        move_limit,
        tolerance: 1e-10,
        ..FeasibleOptions::default()
    }
}

/// min (x0-2)² + (x1-2)² subject to x0 + x1 <= 2, 0 <= x <= 4.
/// KKT point (1, 1), objective 2.
#[test]
fn gradient_projection_reaches_the_analytic_linear_constraint_optimum() {
    let constraint = |x: &[f64]| Ok(x[0] + x[1]);
    let constraints = [FeasibleConstraint {
        function: &constraint,
        sense: ConstraintSense::LessEqual,
        bound: 2.0,
        linear_variable: None,
    }];
    let result = optimize_feasible_direction(
        &quadratic,
        &constraints,
        &[0.0, 0.0],
        &[0.0, 0.0],
        &[4.0, 4.0],
        &options(0.2),
    )
    .unwrap();

    assert!((result.x[0] - 1.0).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.x[1] - 1.0).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.objective - 2.0).abs() < 1e-7);
    assert!(result.constraints[0] <= 1e-7);
    assert!(!result.history.is_empty());
    for iteration in &result.history {
        assert!(iteration.step <= 0.2 + 1e-12);
        assert!(iteration.constraints[0] <= 1e-7);
    }
}

/// The same problem with the constraint written as `GE`:
/// min x0² + x1² subject to x0 + x1 >= 2, start (4, 4).
#[test]
fn gradient_projection_handles_a_greater_equal_constraint() {
    let objective = |x: &[f64]| Ok(x[0] * x[0] + x[1] * x[1]);
    let constraint = |x: &[f64]| Ok(x[0] + x[1]);
    let constraints = [FeasibleConstraint {
        function: &constraint,
        sense: ConstraintSense::GreaterEqual,
        bound: 2.0,
        linear_variable: None,
    }];
    let result = optimize_feasible_direction(
        &objective,
        &constraints,
        &[4.0, 4.0],
        &[0.0, 0.0],
        &[6.0, 6.0],
        &options(0.1),
    )
    .unwrap();
    assert!((result.x[0] - 1.0).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.x[1] - 1.0).abs() < 1e-5, "x = {:?}", result.x);
}

/// Box/geometric constraint handled as a unit normal (`checkconstraint.f`):
/// min (x0-2)² + (x1-2)² subject to x0 <= 1.
#[test]
fn gradient_projection_handles_a_linear_geometric_constraint() {
    let constraint = |x: &[f64]| Ok(x[0]);
    let constraints = [FeasibleConstraint {
        function: &constraint,
        sense: ConstraintSense::LessEqual,
        bound: 1.0,
        linear_variable: Some(0),
    }];
    let result = optimize_feasible_direction(
        &quadratic,
        &constraints,
        &[0.0, 0.0],
        &[0.0, 0.0],
        &[4.0, 4.0],
        &options(0.2),
    )
    .unwrap();
    assert!((result.x[0] - 1.0).abs() < 1e-5, "x = {:?}", result.x);
    assert!((result.x[1] - 2.0).abs() < 1e-5, "x = {:?}", result.x);
}

/// Without constraints the feasible-direction driver is the projected
/// gradient; it must still find the unconstrained minimum.
#[test]
fn gradient_projection_solves_an_unconstrained_problem() {
    let result = optimize_feasible_direction(
        &quadratic,
        &[],
        &[0.0, 0.0],
        &[-5.0, -5.0],
        &[5.0, 5.0],
        &options(0.3),
    )
    .unwrap();
    assert!((result.x[0] - 2.0).abs() < 1e-6);
    assert!((result.x[1] - 2.0).abs() < 1e-6);
    assert!(result.objective < 1e-10);
}

#[test]
fn gradient_projection_stops_at_the_bound() {
    // Minimum of (x0 - 5)² on [0, 2] is x0 = 2.
    let objective = |x: &[f64]| Ok((x[0] - 5.0).powi(2));
    let result =
        optimize_feasible_direction(&objective, &[], &[0.0], &[0.0], &[2.0], &options(0.5))
            .unwrap();
    assert!((result.x[0] - 2.0).abs() < 1e-6);
    assert!((result.objective - 9.0).abs() < 1e-6);
}

#[test]
fn gradient_projection_rejects_an_infeasible_start() {
    let constraint = |x: &[f64]| Ok(x[0] + x[1]);
    let constraints = [FeasibleConstraint {
        function: &constraint,
        sense: ConstraintSense::LessEqual,
        bound: 2.0,
        linear_variable: None,
    }];
    let result = optimize_feasible_direction(
        &quadratic,
        &constraints,
        &[3.0, 3.0],
        &[0.0, 0.0],
        &[4.0, 4.0],
        &options(0.1),
    );
    assert!(matches!(result, Err(OptError::InfeasibleStart { .. })));
}

#[test]
fn gradient_projection_rejects_bad_input() {
    let options = FeasibleOptions::default();
    assert!(matches!(
        optimize_feasible_direction(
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
        optimize_feasible_direction(&quadratic, &[], &[], &[], &[], &options),
        Err(OptError::Empty(_))
    ));
    assert!(matches!(
        gradient_projection_direction(
            &[1.0, 1.0],
            &[
                ConstraintGradient::nonlinear(0.0, vec![0.0, 0.0], ConstraintSense::LessEqual)
                    .unwrap()
            ],
            1e-10
        ),
        Err(OptError::Message(_))
    ));
}

/// Analytic 2-variable projection with two constraints: only the one whose
/// multiplier has the correct sign stays active.
#[test]
fn active_set_keeps_only_the_correctly_signed_constraint() {
    // Objective descent b = (1, 1).  g0 = -x0 <= 0 lies on the feasible
    // side of the descent (wrong multiplier sign) and is dropped; g1 =
    // x1 <= 0 caps the descent and is kept.
    let descent = [1.0, 1.0];
    let constraints = [
        ConstraintGradient::nonlinear(0.0, vec![-1.0, 0.0], ConstraintSense::LessEqual).unwrap(),
        ConstraintGradient::nonlinear(0.0, vec![0.0, 1.0], ConstraintSense::LessEqual).unwrap(),
    ];
    let result = gradient_projection_direction(&descent, &constraints, 1e-12).unwrap();
    assert_eq!(result.active, vec![1]);
    assert!((result.direction[0] - 1.0).abs() < 1e-12);
    assert!(result.direction[1].abs() < 1e-12);
}
