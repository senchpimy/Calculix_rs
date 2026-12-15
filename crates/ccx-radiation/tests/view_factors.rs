//! Structural properties of the view factor matrix: closure, reciprocity,
//! symmetry and deterministic sampling.

mod common;

use ccx_radiation::{ViewFactorOptions, check_reciprocity, view_factors, view_factors_monte_carlo};
use common::{offset_parallel_squares, trihedral_corner, unit_cube};

fn options(samples: usize, seed: u64) -> ViewFactorOptions {
    ViewFactorOptions {
        samples,
        seed,
        min_factor: 0.0,
    }
}

fn row_sums(f: &[Vec<f64>]) -> Vec<f64> {
    f.iter().map(|row| row.iter().sum()).collect()
}

#[test]
fn three_face_enclosure_closure_and_reciprocity() {
    let patches = trihedral_corner();
    let f = view_factors(&patches, &options(200_000, 7)).unwrap();
    let areas: Vec<f64> = patches.iter().map(|p| p.area().unwrap()).collect();

    // Equal areas and identical geometry: the matrix must be symmetric.
    for i in 0..3 {
        assert_eq!(f[i][i], 0.0);
        for j in 0..3 {
            assert!((f[i][j] - f[j][i]).abs() < 1e-9, "F[{i}][{j}] asymmetry");
        }
    }

    // An open corner loses part of the hemisphere: every row is below one,
    // but the three plates cover a substantial part of it.
    for (i, &sum) in row_sums(&f).iter().enumerate() {
        assert!(sum <= 1.0 + 1e-12, "row {i} sums to {sum}");
        assert!(sum > 0.3, "row {i} sums to {sum}");
    }

    assert!(check_reciprocity(&f, &areas, 1e-9));
    // The view factors between two perpendicular unit squares in a corner are
    // equal by symmetry, up to the Monte Carlo noise.
    assert!((f[0][1] - f[0][2]).abs() < 0.005);
}

#[test]
fn closed_cavity_rows_sum_to_one_and_are_reciprocal() {
    let patches = unit_cube(0.75, 600.0);
    let f = view_factors(&patches, &options(100_000, 1234)).unwrap();
    let areas: Vec<f64> = patches.iter().map(|p| p.area().unwrap()).collect();

    for (i, &sum) in row_sums(&f).iter().enumerate() {
        assert!((sum - 1.0).abs() < 1e-12, "row {i} sums to {sum}");
        assert_eq!(f[i][i], 0.0);
    }
    assert!(check_reciprocity(&f, &areas, 1e-9));

    // Every face of a cube sees each of the other five with the same factor
    // 0.2 (analytic result for equal, orthogonal, fully visible faces).
    for (i, row) in f.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            if i != j {
                assert!((value - 0.2).abs() < 0.002, "F[{i}][{j}] = {value}");
            }
        }
    }
}

#[test]
fn deterministic_sampling_same_seed_same_factors() {
    let patches = offset_parallel_squares();
    let a = view_factors_monte_carlo(&patches, &options(20_000, 99)).unwrap();
    let b = view_factors_monte_carlo(&patches, &options(20_000, 99)).unwrap();
    assert_eq!(a, b);

    let c = view_factors_monte_carlo(&patches, &options(20_000, 100)).unwrap();
    let difference: f64 = a
        .iter()
        .flatten()
        .zip(c.iter().flatten())
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    assert!(
        difference > 0.0,
        "different seeds produced identical factors"
    );
    assert!(difference < 0.05, "seed-to-seed spread {difference}");
}

#[test]
fn min_factor_thresholds_small_entries() {
    let patches = offset_parallel_squares();
    let f = view_factors_monte_carlo(
        &patches,
        &ViewFactorOptions {
            samples: 20_000,
            seed: 5,
            min_factor: 0.5,
        },
    )
    .unwrap();
    // Both factors are well below 0.5, so the matrix is empty.
    assert!(f.iter().flatten().all(|&v| v == 0.0));
}
