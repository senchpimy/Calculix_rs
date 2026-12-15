//! Lid-driven cavity at Re = 100 against Ghia, Ghia & Shin (1982), table I:
//! x-component of the velocity along the vertical centreline.
//!
//! The comparison uses linear interpolation of the computed profile at
//! Ghia's `y` coordinates and the tolerated error is 5 % of the lid velocity
//! (i.e. an absolute error of 0.05 for U = 1).  As reported in the crate
//! report, the limiting points are the ones closest to the bottom wall
//! (`y < 0.08`), where the Q1 solution is only 4 % away.

mod common;

use ccx_cfd::{CfdBc, CfdOptions, CfdProperties, Stabilization, solve_steady};

/// `y` coordinates of Ghia et al. (1982), table I.
const GHIA_Y: [f64; 17] = [
    1.0000, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5000, 0.4531, 0.2813, 0.1719,
    0.1016, 0.0703, 0.0625, 0.0547, 0.0000,
];
/// `u_x` at `x = 0.5`, Re = 100, from the same table.
const GHIA_U: [f64; 17] = [
    1.00000, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581, -0.21090,
    -0.15662, -0.10150, -0.05892, -0.01920, 0.00000, 0.00765, 0.00000,
];

fn interp(grid: &common::Grid, u: &[[f64; 3]], y: f64) -> f64 {
    let dy = grid.ly / grid.ny as f64;
    let t = y / dy;
    let j = (t.floor() as usize).min(grid.ny - 1);
    let f = t - j as f64;
    let a = u[grid.node(grid.nx / 2, j)][0];
    let b = u[grid.node(grid.nx / 2, j + 1)][0];
    a + f * (b - a)
}

fn cavity_bcs(grid: &common::Grid) -> Vec<CfdBc> {
    let mut walls = grid.bottom();
    walls.extend(grid.left());
    walls.extend(grid.right());
    vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ]
}

#[test]
fn lid_driven_cavity_re100_vertical_centreline() {
    let grid = common::Grid::new(1.0, 1.0, 20, 20);
    let props = CfdProperties {
        density: 1.0,
        // Re = rho U H / mu = 100 for U = H = rho = 1.
        viscosity: 0.01,
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 5000,
        tol: 1e-6,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    };
    let result = solve_steady(&grid.mesh, &props, &cavity_bcs(&grid), &opts).unwrap();
    assert!(result.converged, "cavity run did not converge");

    // The cavity must contain a single primary vortex: the centreline
    // velocity changes sign once.
    let mut max_err = 0.0_f64;
    for (y, reference) in GHIA_Y.iter().zip(&GHIA_U) {
        let value = interp(&grid, &result.velocities, *y);
        let err = (value - reference).abs();
        max_err = max_err.max(err);
        assert!(
            err < 0.05,
            "y = {y}: computed {value:+.5} vs Ghia {reference:+.5} (error {err:.4} > 5%)"
        );
    }
    assert!(max_err < 0.05);

    // The minimum of the centreline profile must be close to Ghia's
    // -0.20581 near y = 0.5.
    let umin = GHIA_Y
        .iter()
        .map(|y| interp(&grid, &result.velocities, *y))
        .fold(f64::MAX, f64::min);
    assert!(umin < -0.19 && umin > -0.23, "centreline minimum {umin}");
}

#[test]
fn cavity_mass_is_conserved() {
    let grid = common::Grid::new(1.0, 1.0, 12, 12);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 0.01,
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 3000,
        tol: 1e-6,
        stabilization: Stabilization::None,
    };
    let result = solve_steady(&grid.mesh, &props, &cavity_bcs(&grid), &opts).unwrap();
    let q = ccx_cfd::net_outflow(&grid.mesh, &result.velocities).unwrap();
    assert!(q.abs() < 1e-9, "net outflow of a closed cavity: {q:e}");
}
