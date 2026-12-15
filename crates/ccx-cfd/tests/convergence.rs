//! Steady-state convergence reporting.
//!
//! `CfdResult::converged` reports whether the pseudo-time iteration reached
//! `tol`; a tighter tolerance requires (and reports) more iterations, which is
//! the external evidence of a decreasing convergence history (the residual
//! itself is not part of the public result type).

mod common;

use ccx_cfd::{
    CfdBc, CfdOptions, CfdProperties, Stabilization, solve_cfd, solve_steady, solve_steady_history,
};

fn problem() -> (common::Grid, CfdProperties, Vec<CfdBc>) {
    let grid = common::Grid::new(1.0, 1.0, 8, 6);
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
    ];
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    (grid, props, bcs)
}

fn options(tol: f64, max_iter: usize) -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter,
        tol,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    }
}

#[test]
fn non_convergence_is_reported_through_the_result_flag() {
    let (grid, props, bcs) = problem();
    let result = solve_steady(&grid.mesh, &props, &bcs, &options(1e-12, 3)).unwrap();
    assert!(!result.converged);
    assert_eq!(result.iterations, 3);
    assert_eq!(result.velocities.len(), grid.mesh.coords.len());
    assert_eq!(result.pressures.len(), grid.mesh.coords.len());
}

#[test]
fn tighter_tolerances_need_more_iterations() {
    let (grid, props, bcs) = problem();
    let mut previous = 0;
    for tol in [1e-3, 1e-5, 1e-7] {
        let result = solve_steady(&grid.mesh, &props, &bcs, &options(tol, 50_000)).unwrap();
        assert!(result.converged, "tol {tol:e} did not converge");
        assert!(
            result.iterations > previous,
            "tol {tol:e}: {} iterations after {previous}",
            result.iterations
        );
        previous = result.iterations;
    }
}

#[test]
fn convergence_history_decreases() {
    let (grid, props, bcs) = problem();
    let (result, history) =
        solve_steady_history(&grid.mesh, &props, &bcs, &options(1e-7, 50_000)).unwrap();
    assert!(result.converged);
    assert_eq!(history.len(), result.iterations);
    // The first step jumps from rest (relative change 1).  Afterwards the
    // velocity change decreases at every step; the pressure change grows for
    // a few steps while the pressure establishes itself, then also decreases
    // monotonically to the tolerance.
    assert!(history[0][0] > 0.5, "initial change {:e}", history[0][0]);
    for i in 2..history.len() {
        assert!(
            history[i][0] <= history[i - 1][0] * (1.0 + 1e-12),
            "velocity change increased at step {i}: {:e} -> {:e}",
            history[i - 1][0],
            history[i][0]
        );
    }
    for i in 12..history.len() {
        assert!(
            history[i][1] <= history[i - 1][1] * (1.0 + 1e-12),
            "pressure change increased at step {i}: {:e} -> {:e}",
            history[i - 1][1],
            history[i][1]
        );
    }
    let last = history.last().unwrap();
    assert!(last[0] < 1e-7 && last[1] < 1e-7);
    assert!(
        history
            .iter()
            .all(|h| h[0].is_finite() && h[1].is_finite() && h[0] >= 0.0 && h[1] >= 0.0)
    );
}

#[test]
fn steady_run_reports_time_and_iterations() {
    let (grid, props, bcs) = problem();
    let result = solve_steady(&grid.mesh, &props, &bcs, &options(1e-6, 50_000)).unwrap();
    assert!(result.converged);
    assert!(result.iterations > 1);
    assert!(result.time > 0.0 && result.time.is_finite());
    // A steady run of `solve_cfd` is a single `solve_steady` result.
    let mut opts = options(1e-6, 50_000);
    opts.steady = true;
    let results = solve_cfd(&grid.mesh, &props, &bcs, &opts).unwrap();
    assert_eq!(results.len(), 1);
    assert_eq!(results[0].iterations, result.iterations);
    let mut max_diff = 0.0_f64;
    for (a, b) in results[0].velocities.iter().zip(&result.velocities) {
        for i in 0..2 {
            max_diff = max_diff.max((a[i] - b[i]).abs());
        }
    }
    assert!(max_diff < 1e-12, "solve_cfd/steady differ by {max_diff:e}");
}
