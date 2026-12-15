//! Structural and contact adapters.

use ccx_nonlinear::{
    ContactContribution, MaterialPoint, NewtonOptions, NonlinearSystem, StructuralProblem, solve,
};

/// Uniaxial cubic spring `sigma = k eps^3`, tangent `3 k eps^2`.
struct CubicSpring {
    k: f64,
}

impl MaterialPoint for CubicSpring {
    fn update(&self, strain: &[f64; 6], _state: &mut [f64]) -> ([f64; 6], [[f64; 6]; 6]) {
        let mut stress = [0.0; 6];
        let mut tangent = [[0.0; 6]; 6];
        stress[0] = self.k * strain[0] * strain[0] * strain[0];
        tangent[0][0] = 3.0 * self.k * strain[0] * strain[0];
        (stress, tangent)
    }
}

/// Linear uniaxial spring `sigma = k eps`.
struct LinearSpring {
    k: f64,
}

impl MaterialPoint for LinearSpring {
    fn update(&self, strain: &[f64; 6], _state: &mut [f64]) -> ([f64; 6], [[f64; 6]; 6]) {
        let mut stress = [0.0; 6];
        let mut tangent = [[0.0; 6]; 6];
        stress[0] = self.k * strain[0];
        tangent[0][0] = self.k;
        (stress, tangent)
    }
}

/// Penalty spring between two dofs, active only under penetration.
///
/// Gap `g = u_0 - u_1 - g0`.  For `g > 0` the contact internal force is
/// `f = [k g, -k g]` (it opposes further penetration) and the tangent is
/// `[[k, -k], [-k, k]]`.
struct PenaltySpring {
    k: f64,
    g0: f64,
}

impl ContactContribution for PenaltySpring {
    fn residual_tangent(&self, u: &[f64]) -> (Vec<f64>, Vec<(usize, usize, f64)>) {
        let gap = u[0] - u[1] - self.g0;
        if gap <= 0.0 {
            return (vec![0.0; 2], Vec::new());
        }
        let force = self.k * gap;
        (
            vec![force, -force],
            vec![
                (0, 0, self.k),
                (0, 1, -self.k),
                (1, 0, -self.k),
                (1, 1, self.k),
            ],
        )
    }
}

#[test]
fn structural_adapter_solves_a_nonlinear_spring() {
    // r(u) = k u^3 - P with k = 1, P = 8 -> u = 2.
    let stiffness = [0.0];
    let external = [8.0];
    let material = CubicSpring { k: 1.0 };
    let mut problem = StructuralProblem::new(1, &stiffness, &external, Some(&material), None);
    assert_eq!(problem.state.len(), 1);
    let result = solve(&mut problem, &[1.5], &NewtonOptions::default()).unwrap();
    assert!(result.converged);
    assert!((result.u[0] - 2.0).abs() < 1.0e-8);
}

#[test]
fn structural_adapter_reproduces_the_linear_stiffness() {
    // K = 2, material k = 1, external 9 -> (2 + 1) u = 9 -> u = 3.
    let stiffness = [2.0];
    let external = [9.0];
    let material = LinearSpring { k: 1.0 };
    let mut problem = StructuralProblem::new(1, &stiffness, &external, Some(&material), None);
    let result = solve(&mut problem, &[0.0], &NewtonOptions::default()).unwrap();
    // First step lands on the exact solution; the second one confirms that
    // the correction has vanished (the displacement criterion of
    // `checkconvergence.c` needs a settled increment).
    assert_eq!(result.iterations, 2);
    assert!((result.u[0] - 3.0).abs() < 1.0e-12);
}

#[test]
fn structural_adapter_assembles_a_penalty_contact_spring() {
    // K = diag(1, 1), external = [0, -1], gap g = u0 - u1 - 0.1, k = 10.
    //   u0 + 10 g = 0
    //   u1 - 10 g = -1
    //   => g = 0.9 / 21 = 3/70, u0 = -3/7, u1 = -4/7.
    let stiffness = [1.0, 0.0, 0.0, 1.0];
    let external = [0.0, -1.0];
    let contact = PenaltySpring { k: 10.0, g0: 0.1 };
    let mut problem = StructuralProblem::new(2, &stiffness, &external, None, Some(&contact));
    let options = NewtonOptions {
        line_search: false,
        ..NewtonOptions::default()
    };
    let result = solve(&mut problem, &[0.0, 0.0], &options).unwrap();
    assert!(result.converged);
    assert!((result.u[0] + 3.0 / 7.0).abs() < 1.0e-10);
    assert!((result.u[1] + 4.0 / 7.0).abs() < 1.0e-10);

    // The contact gap is in penetration.
    let gap = result.u[0] - result.u[1] - 0.1;
    assert!((gap - 3.0 / 70.0).abs() < 1.0e-10);
}

#[test]
fn structural_adapter_validates_sizes() {
    let mut problem = StructuralProblem::new(2, &[1.0], &[0.0, 0.0], None, None);
    let error = problem.residual(&[0.0, 0.0]).unwrap_err();
    assert!(matches!(
        error,
        ccx_nonlinear::NlError::DimensionMismatch { .. }
    ));

    let mut problem = StructuralProblem::new(1, &[1.0], &[0.0], None, None);
    let error = problem.residual(&[0.0, 0.0]).unwrap_err();
    assert!(matches!(
        error,
        ccx_nonlinear::NlError::DimensionMismatch { .. }
    ));
}

#[test]
fn contact_triplets_outside_the_system_are_ignored() {
    struct StrayContact;
    impl ContactContribution for StrayContact {
        fn residual_tangent(&self, _: &[f64]) -> (Vec<f64>, Vec<(usize, usize, f64)>) {
            (vec![0.0], vec![(0, 0, 5.0), (7, 7, 1.0)])
        }
    }
    let contact = StrayContact;
    let mut problem = StructuralProblem::new(1, &[1.0], &[5.0], None, Some(&contact));
    let tangent = problem.tangent(&[0.0]).unwrap();
    assert_eq!(tangent, vec![6.0]);
}

#[test]
fn empty_structural_problem_is_well_formed() {
    let mut problem = StructuralProblem::new(0, &[], &[], None, None);
    assert!(NonlinearSystem::is_empty(&problem));
    assert!(problem.residual(&[]).unwrap().is_empty());
    assert!(problem.tangent(&[]).unwrap().is_empty());
}
