//! Arc-length continuation tests.

use ccx_nonlinear::{ArcLengthOptions, NlError, ParametricSystem, solve_arc_length};

/// Linear parametric system `r = k u - lambda P`.
struct LinearPath {
    k: f64,
    load: f64,
}

impl ParametricSystem for LinearPath {
    fn len(&self) -> usize {
        1
    }

    fn residual(&mut self, u: &[f64], lambda: f64) -> Result<Vec<f64>, NlError> {
        Ok(vec![self.k * u[0] - lambda * self.load])
    }

    fn tangent(&mut self, _: &[f64], _: f64) -> Result<(Vec<f64>, Vec<f64>), NlError> {
        Ok((vec![self.k], vec![-self.load]))
    }
}

#[test]
fn linear_path_is_traced_to_the_target_load_factor() {
    let mut system = LinearPath { k: 1.0, load: 1.0 };
    let options = ArcLengthOptions {
        ds: 0.25,
        ..ArcLengthOptions::default()
    };
    let result = solve_arc_length(&mut system, &[0.0], &options).unwrap();
    assert!(result.lambda >= 1.0);
    // The predictor is exact for a linear system, so every step uses zero
    // corrector iterations and the path is u = lambda.
    assert!(result.iterations == 0);
    assert!((result.u[0] - result.lambda).abs() < 1.0e-12);
    // ds = 0.25 with the psi = 1 constraint gives a load-factor increment of
    // 0.25 / sqrt(2) ~ 0.17678, hence six steps to exceed 1.
    assert_eq!(result.steps, 6);
    assert_eq!(result.history.len(), 6);
}

#[test]
fn nonlinear_arc_length_satisfies_the_constraint() {
    // r(u, lambda) = u + u^3/8 - lambda, a stiffening path.
    struct Hardening;
    impl ParametricSystem for Hardening {
        fn len(&self) -> usize {
            1
        }
        fn residual(&mut self, u: &[f64], lambda: f64) -> Result<Vec<f64>, NlError> {
            Ok(vec![u[0] + u[0] * u[0] * u[0] / 8.0 - lambda])
        }
        fn tangent(&mut self, u: &[f64], _: f64) -> Result<(Vec<f64>, Vec<f64>), NlError> {
            Ok((vec![1.0 + 3.0 * u[0] * u[0] / 8.0], vec![-1.0]))
        }
    }
    let mut system = Hardening;
    let options = ArcLengthOptions {
        ds: 0.2,
        ..ArcLengthOptions::default()
    };
    let result = solve_arc_length(&mut system, &[0.0], &options).unwrap();
    assert!(result.lambda >= 1.0);
    assert!(result.u[0] > 0.0);
    assert!(result.residual < 1.0e-8);
}

#[test]
fn invalid_arc_length_options_are_rejected() {
    let mut system = LinearPath { k: 1.0, load: 1.0 };
    let error = solve_arc_length(
        &mut system,
        &[0.0],
        &ArcLengthOptions {
            ds: 0.0,
            ..ArcLengthOptions::default()
        },
    )
    .unwrap_err();
    assert!(matches!(error, NlError::InvalidOptions { .. }));
}
