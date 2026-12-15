//! Newton driver tests: convergence rates, line search, failures.

use ccx_nonlinear::{NewtonOptions, NewtonResult, NlError, NonlinearSystem, solve, solve_modified};

/// Decoupled quadratic system `r = [x^2 - 4, y^2 - 9]`, root `(2, 3)`.
struct Quadratic {
    evaluations: usize,
}

impl Quadratic {
    fn new() -> Self {
        Self { evaluations: 0 }
    }
}

impl NonlinearSystem for Quadratic {
    fn len(&self) -> usize {
        2
    }

    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        self.evaluations += 1;
        Ok(vec![u[0] * u[0] - 4.0, u[1] * u[1] - 9.0])
    }

    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        Ok(vec![2.0 * u[0], 0.0, 0.0, 2.0 * u[1]])
    }
}

/// Rosenbrock function, root `(1, 1)`.
struct Rosenbrock;

impl NonlinearSystem for Rosenbrock {
    fn len(&self) -> usize {
        2
    }

    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        let (x, y) = (u[0], u[1]);
        Ok(vec![
            -2.0 * (1.0 - x) - 400.0 * x * (y - x * x),
            200.0 * (y - x * x),
        ])
    }

    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        let (x, y) = (u[0], u[1]);
        Ok(vec![
            2.0 - 400.0 * y + 1200.0 * x * x,
            -400.0 * x,
            -400.0 * x,
            200.0,
        ])
    }
}

/// Geometrically nonlinear bar (total Lagrangian, 1 dof).
///
/// With stretch `lambda = 1 + u/L` the axial force is
/// `N = EA/2 (lambda^2 - 1)/lambda = EA/2 (lambda - 1/lambda)`, the force
/// consistent with the Green-Lagrange strain `E = (lambda^2 - 1)/2` divided
/// by the stretch.  The tangent is `dN/du = EA/(2L)(1 + 1/lambda^2)` and the
/// small-strain limit is `N -> EA u/L`.
struct NonlinearBar {
    length: f64,
    ea: f64,
    load: f64,
}

impl NonlinearBar {
    fn stretch(&self, u: &[f64]) -> f64 {
        1.0 + u[0] / self.length
    }
}

impl NonlinearSystem for NonlinearBar {
    fn len(&self) -> usize {
        1
    }

    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        let lambda = self.stretch(u);
        let force = 0.5 * self.ea * (lambda * lambda - 1.0) / lambda;
        Ok(vec![force - self.load])
    }

    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        let lambda = self.stretch(u);
        Ok(vec![
            0.5 * self.ea / self.length * (1.0 + 1.0 / (lambda * lambda)),
        ])
    }
}

/// `r(u) = u^3 + u - 5`; a full Newton step from `u = 0` overshoots badly.
struct OvershootingCubic;

impl NonlinearSystem for OvershootingCubic {
    fn len(&self) -> usize {
        1
    }

    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        Ok(vec![u[0] * u[0] * u[0] + u[0] - 5.0])
    }

    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        Ok(vec![3.0 * u[0] * u[0] + 1.0])
    }
}

fn no_line_search() -> NewtonOptions {
    NewtonOptions {
        line_search: false,
        ..NewtonOptions::default()
    }
}

#[test]
fn quadratic_system_converges_in_expected_iterations() {
    let mut system = Quadratic::new();
    let result = solve(&mut system, &[1.0, 1.0], &no_line_search()).unwrap();
    assert!(result.converged);
    assert!((result.u[0] - 2.0).abs() < 1.0e-10);
    assert!((result.u[1] - 3.0).abs() < 1.0e-10);
    // x: 1 -> 2.5 -> 2.05 -> 2.00061 -> 2.00000009 -> 2 exactly.
    // y: 1 -> 5 -> 3.4 -> 3.0235 -> 3.00009 -> converged.
    assert_eq!(result.iterations, 6);
    assert_eq!(result.history.len(), 6);
}

#[test]
fn rosenbrock_converges_in_expected_iterations() {
    let result = solve(
        &mut Rosenbrock,
        &[-1.2, 1.0],
        &NewtonOptions {
            line_search: false,
            ..NewtonOptions::default()
        },
    )
    .unwrap();
    assert!(result.converged);
    assert!((result.u[0] - 1.0).abs() < 1.0e-10);
    assert!((result.u[1] - 1.0).abs() < 1.0e-10);
    // Undamped Newton from the classical starting point: 7 iterations.
    assert_eq!(result.iterations, 7);
}

#[test]
fn bar_matches_analytic_solution_and_small_strain_limit() {
    // P = EA/2 (lambda^2 - 1)/lambda, L = EA = 1, P = 1/2.
    // lambda - 1/lambda = 1  =>  lambda = golden ratio.
    let expected = std::f64::consts::GOLDEN_RATIO - 1.0;
    let mut bar = NonlinearBar {
        length: 1.0,
        ea: 1.0,
        load: 0.5,
    };
    let result = solve(&mut bar, &[0.0], &no_line_search()).unwrap();
    assert!(result.converged);
    assert!((result.u[0] - expected).abs() < 1.0e-12);
    assert_eq!(result.iterations, 5);

    // Small-strain limit: the analytic displacement P L / EA = 1e-3 is
    // recovered for small loads.
    let mut small = NonlinearBar {
        length: 2.0,
        ea: 3.0,
        load: 1.0e-3,
    };
    let small_result = solve(&mut small, &[0.0], &no_line_search()).unwrap();
    let linear = 1.0e-3 * 2.0 / 3.0;
    // The nonlinear correction is O((P/EA)^2): about 3.3e-7 here, i.e. a
    // relative deviation of 5e-4 from the small-strain solution.
    assert!((small_result.u[0] - linear).abs() < 1.0e-6);
}

#[test]
fn bar_converges_quadratically() {
    let mut bar = NonlinearBar {
        length: 1.0,
        ea: 1.0,
        load: 0.5,
    };
    let result = solve(
        &mut bar,
        &[0.0],
        &NewtonOptions {
            max_iter: 10,
            tol_abs: 0.0,
            tol_rel: 1.0e-12,
            line_search: false,
            modified: false,
        },
    )
    .unwrap();
    let history = &result.history;
    assert!(history.len() >= 4);
    // Once the iterate is close enough, the residual behaves like the error
    // and `r_{k+1} ~ C r_k^2`: the successive ratio doubles each step.
    for window in history.windows(2).skip(1) {
        let previous = window[0].residual_norm;
        let next = window[1].residual_norm;
        if previous < 1.0e-2 && next > 0.0 {
            assert!(
                next <= 1.0e3 * previous * previous,
                "residual sequence is not quadratic: {previous:e} -> {next:e}"
            );
        }
    }
}

#[test]
fn line_search_rescues_a_divergent_step() {
    let pristine = NewtonOptions {
        line_search: false,
        ..NewtonOptions::default()
    };
    // The undamped first step from u = 0 is +5 (J = 1) and increases the
    // residual magnitude from 5 to 120.
    let full = solve(&mut OvershootingCubic, &[0.0], &pristine);
    let full_history = match full {
        Ok(result) => result.history,
        Err(NlError::NotConverged { .. }) => Vec::new(),
        Err(other) => panic!("unexpected error: {other}"),
    };
    assert!(
        full_history
            .first()
            .is_some_and(|entry| entry.residual_norm > 5.0),
        "the undamped step was expected to increase the residual"
    );

    let mut system = OvershootingCubic;
    let result = solve(&mut system, &[0.0], &NewtonOptions::default()).unwrap();
    assert!(result.converged);
    assert!((result.u[0] - 1.515_980_079).abs() < 1.0e-6);
    let first = &result.history[0];
    assert!(first.step_length < 1.0);
    assert!(first.step_length >= 0.25);
    assert!(first.residual_norm < 5.0);
}

#[test]
fn modified_newton_needs_more_iterations_for_the_same_solution() {
    let options = no_line_search();
    let mut full_bar = NonlinearBar {
        length: 1.0,
        ea: 1.0,
        load: 0.5,
    };
    let full = solve(&mut full_bar, &[0.0], &options).unwrap();

    let mut frozen_bar = NonlinearBar {
        length: 1.0,
        ea: 1.0,
        load: 0.5,
    };
    let modified = solve_modified(&mut frozen_bar, &[0.0], &options).unwrap();

    assert!((full.u[0] - modified.u[0]).abs() < 1.0e-8);
    assert!(modified.iterations > full.iterations);
    // The frozen tangent (EA/L = 1) gives a linear contraction: 16
    // iterations versus 5 for the full Newton method.
    assert_eq!(modified.iterations, 16);
}

#[test]
fn convergence_history_is_monotone_for_a_monotone_problem() {
    struct CubicRoot;
    impl NonlinearSystem for CubicRoot {
        fn len(&self) -> usize {
            1
        }
        fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![u[0] * u[0] * u[0] - 8.0])
        }
        fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![3.0 * u[0] * u[0]])
        }
    }
    let result = solve(&mut CubicRoot, &[1.5], &no_line_search()).unwrap();
    assert!(result.converged);
    for window in result.history.windows(2) {
        assert!(
            window[1].residual_norm <= window[0].residual_norm,
            "residual increased: {} -> {}",
            window[0].residual_norm,
            window[1].residual_norm
        );
    }
}

#[test]
fn singular_tangent_is_reported() {
    struct Singular;
    impl NonlinearSystem for Singular {
        fn len(&self) -> usize {
            2
        }
        fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![u[0] + u[1] - 1.0, 2.0 * u[0] + 2.0 * u[1] - 2.0])
        }
        fn tangent(&mut self, _: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![1.0, 1.0, 2.0, 2.0])
        }
    }
    let error = solve(&mut Singular, &[0.0, 0.0], &NewtonOptions::default()).unwrap_err();
    assert!(matches!(error, NlError::SingularJacobian { iteration: 1 }));
}

#[test]
fn iteration_limit_is_reported_with_residual() {
    let mut bar = NonlinearBar {
        length: 1.0,
        ea: 1.0,
        load: 0.5,
    };
    let options = NewtonOptions {
        max_iter: 1,
        line_search: false,
        ..NewtonOptions::default()
    };
    let error = solve(&mut bar, &[0.0], &options).unwrap_err();
    match error {
        NlError::NotConverged {
            iterations,
            residual,
        } => {
            assert_eq!(iterations, 1);
            assert!(residual > 0.0 && residual.is_finite());
        }
        other => panic!("unexpected error: {other}"),
    }
}

#[test]
fn dimension_mismatch_is_reported() {
    let error = solve(&mut Quadratic::new(), &[1.0], &NewtonOptions::default()).unwrap_err();
    assert!(matches!(error, NlError::DimensionMismatch { .. }));
}

#[test]
fn invalid_options_are_rejected() {
    let error = solve(
        &mut Quadratic::new(),
        &[1.0, 1.0],
        &NewtonOptions {
            max_iter: 0,
            ..NewtonOptions::default()
        },
    )
    .unwrap_err();
    assert!(matches!(error, NlError::InvalidOptions { .. }));
}

#[test]
fn zero_initial_residual_stops_immediately() {
    struct AtRoot;
    impl NonlinearSystem for AtRoot {
        fn len(&self) -> usize {
            1
        }
        fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![u[0] - 2.0])
        }
        fn tangent(&mut self, _: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![1.0])
        }
    }
    let result: NewtonResult = solve(&mut AtRoot, &[2.0], &NewtonOptions::default()).unwrap();
    assert_eq!(result.iterations, 0);
    assert!(result.history.is_empty());
}
