//! Integration tests for the Green-function/adjoint API and the `*GREEN`
//! unit-force contract of `greens.f` / `arpack.c`.

use std::path::{Path, PathBuf};

use ccx_opt::{
    DenseLinearSolver, MediumDimension, Receiver, ResponseKind, free_space_green,
    free_space_green_response, green_functions_from_solver, green_receiver_derivative,
};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn read(name: &str) -> String {
    std::fs::read_to_string(test_dir().join(name))
        .unwrap_or_else(|error| panic!("cannot read test/{name}: {error}"))
}

/// 1D rod of five nodes with `EA/h = 100`: the static Green function at the
/// free end is exact for the discrete operator, and `dX/d(EA) = -X/EA`.
#[test]
fn one_dimensional_rod_green_function_and_adjoint_derivative() {
    let n = 5usize;
    let stiffness_scale = 100.0_f64;
    let mut stiffness = vec![vec![0.0; n]; n];
    for element in 0..(n - 1) {
        for (i, j) in [(element, element), (element + 1, element + 1)] {
            stiffness[i][j] += stiffness_scale;
        }
        stiffness[element][element + 1] -= stiffness_scale;
        stiffness[element + 1][element] -= stiffness_scale;
    }
    // Node 0 is fixed: reduce to dofs 1..4.
    let reduced: Vec<Vec<f64>> = (1..n)
        .map(|i| (1..n).map(|j| stiffness[i][j]).collect())
        .collect();
    let mut solver = DenseLinearSolver::new(reduced.clone()).unwrap();
    // Source at the free end (dof 3 in the reduced map).
    let green = green_functions_from_solver(&mut solver, 0.0, &[3]).unwrap();
    let receiver = Receiver::nodal(0);
    let tip_displacement = green.response_at(&receiver).unwrap()[0];
    assert!((tip_displacement - 1.0 / stiffness_scale).abs() < 1e-12);

    // dK/d(EA) = K / EA for every element.
    let derivative = |vector: &[f64]| {
        Ok(reduced
            .iter()
            .map(|row| {
                row.iter()
                    .zip(vector.iter())
                    .map(|(a, b)| a / stiffness_scale * b)
                    .sum()
            })
            .collect())
    };
    let sensitivity =
        green_receiver_derivative(&mut solver, &green, &receiver, &derivative).unwrap()[0];
    assert!((sensitivity + tip_displacement / stiffness_scale).abs() < 1e-12);
}

#[test]
fn free_space_green_response_matrix_is_reciprocal() {
    let sources = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let receivers = [[0.0, 2.0, 0.0], [1.0, 2.0, 0.0]];
    // In 2D the diagonal / reciprocal pairs must agree.
    let matrix = free_space_green_response(MediumDimension::Two, &sources, &receivers).unwrap();
    let g01 = free_space_green(MediumDimension::Two, sources[0], receivers[1]).unwrap();
    let g10 = free_space_green(MediumDimension::Two, sources[1], receivers[0]).unwrap();
    assert!((g01 - g10).abs() < 1e-15);
    assert!(
        (matrix[0][0] - free_space_green(MediumDimension::Two, sources[0], receivers[0]).unwrap())
            .abs()
            < 1e-15
    );
    assert!(
        (matrix[1][1] - free_space_green(MediumDimension::Two, sources[1], receivers[1]).unwrap())
            .abs()
            < 1e-15
    );
}

#[test]
fn green_decks_follow_the_green_response_contract() {
    let green1 = read("green1.inp");
    assert!(green1.contains("*GREEN"));
    assert!(green1.contains("OMEGA0=1.e-5"));
    let green2 = read("green2.dat.ref");
    assert!(green2.contains("VARIABLE ORIENTATION"));
    assert!(green2.contains("OR1"));
    assert!(green2.contains("Rx"));
    assert!(ResponseKind::Green.supports_orientation());
}
