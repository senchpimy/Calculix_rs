//! Long channel with a fully developed prescribed inlet.
//!
//! This is the plane model of `test/cou2d` / `test/slant`: a Couette channel
//! with a linear inlet profile, a moving upper plate and a pressure outlet.
//! The exact solution is the linear profile `u = y`, `v = 0`, constant
//! pressure.  The test checks that the fully developed inlet is preserved
//! (the earlier total-pressure projection produced a cross-flow `v ~ 0.19`)
//! and that the net outflow vanishes.

mod common;

use ccx_cfd::{CfdBc, CfdOptions, CfdProperties, net_outflow, solve_steady};

#[test]
fn fully_developed_inlet_stays_linear_and_conserves_mass() {
    let grid = common::Grid::new(6.0, 1.0, 40, 12);
    let mut bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::VelocityComponent {
            nodes: (0..=grid.nx).map(|i| grid.node(i, grid.ny)).collect(),
            component: 0,
            value: 1.0,
        },
        CfdBc::VelocityComponent {
            nodes: (0..=grid.nx).map(|i| grid.node(i, grid.ny)).collect(),
            component: 1,
            value: 0.0,
        },
        CfdBc::VelocityComponent {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            component: 1,
            value: 0.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 1.0,
        },
    ];
    for j in 1..grid.ny {
        let value = j as f64 / grid.ny as f64;
        bcs.push(CfdBc::VelocityComponent {
            nodes: vec![grid.node(0, j)],
            component: 0,
            value,
        });
    }
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    };
    let result = solve_steady(&grid.mesh, &props, &bcs, &opts).unwrap();
    assert!(result.converged);

    let mut max_u = 0.0_f64;
    let mut max_v = 0.0_f64;
    for j in 0..=grid.ny {
        let node = grid.node(grid.nx / 2, j);
        max_u = max_u.max((result.velocities[node][0] - grid.y(j)).abs());
        max_v = max_v.max(result.velocities[node][1].abs());
    }
    assert!(max_u < 2e-2, "linear profile error {max_u:e}");
    assert!(max_v < 2e-2, "spurious cross-flow {max_v:e}");

    let q = net_outflow(&grid.mesh, &result.velocities).unwrap();
    assert!(q.abs() < 1e-3, "net outflow {q:e}");
    // The through-flow is the integral of y over [0, 1], i.e. 0.5.
    let through = grid.mid_flow_rate(&result.velocities);
    assert!((through - 0.5).abs() < 2e-2, "through-flow {through:e}");
}
