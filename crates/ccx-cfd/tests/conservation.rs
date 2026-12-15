//! Mass conservation.
//!
//! The pressure projection makes `(grad N_a, u^{n+1})` vanish for every free
//! pressure dof.  The net outflow of the resulting finite element velocity
//! field is therefore zero up to the residual of the pressure-Dirichlet
//! boundary rows and the tolerance of the inner pressure solve; the tests
//! require it to be below `1e-4` of the through-flow (plus a `1e-8` absolute
//! floor for the very first transient steps).

mod common;

use ccx_cfd::{
    CfdBc, CfdOptions, CfdProperties, Stabilization, net_outflow, solve_cfd, solve_steady,
};

fn pressure_driven_channel(grid: &common::Grid) -> Vec<CfdBc> {
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
    ]
}

fn assert_conserved(grid: &common::Grid, u: &[[f64; 3]], context: &str) {
    let q = net_outflow(&grid.mesh, u).unwrap();
    let through = grid.mid_flow_rate(u).abs();
    let tol = 1e-4 * through + 1e-8;
    assert!(
        q.abs() <= tol,
        "{context}: net outflow {q:e} exceeds {tol:e} (through-flow {through:e})"
    );
}

#[test]
fn mass_is_conserved_at_every_transient_step() {
    let grid = common::Grid::new(2.0, 1.0, 12, 6);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        steady: false,
        dt: 5e-4,
        steps: 200,
        theta: 1.0,
        max_iter: 1,
        tol: 1e-8,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    };
    let results = solve_cfd(&grid.mesh, &props, &pressure_driven_channel(&grid), &opts).unwrap();
    assert_eq!(results.len(), 200);
    for (step, result) in results.iter().enumerate() {
        assert_conserved(&grid, &result.velocities, &format!("step {step}"));
        assert_eq!(result.iterations, step + 1);
        assert!(result.converged);
        assert!((result.time - (step + 1) as f64 * opts.dt).abs() < 1e-12);
    }
    // The flow must actually be evolving (not trivially zero).
    let last = results.last().unwrap();
    let umax = last
        .velocities
        .iter()
        .map(|v| v[0].abs())
        .fold(0.0, f64::max);
    assert!(umax > 1e-4, "the transient run did not move any fluid");
}

#[test]
fn mass_is_conserved_with_the_theta_method() {
    // theta < 1 uses the theta-weighted pressure gradient and the matching
    // theta-weighted Poisson equation; mass conservation still holds.
    let grid = common::Grid::new(2.0, 1.0, 10, 5);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        steady: false,
        dt: 1e-3,
        steps: 50,
        theta: 0.5,
        max_iter: 1,
        tol: 1e-8,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    };
    let results = solve_cfd(&grid.mesh, &props, &pressure_driven_channel(&grid), &opts).unwrap();
    for (step, result) in results.iter().enumerate() {
        assert_conserved(&grid, &result.velocities, &format!("theta step {step}"));
    }
}

#[test]
fn mass_is_conserved_at_steady_state() {
    let grid = common::Grid::new(4.0, 1.0, 20, 8);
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
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    };
    let result = solve_steady(&grid.mesh, &props, &pressure_driven_channel(&grid), &opts).unwrap();
    assert!(result.converged);
    assert_conserved(&grid, &result.velocities, "steady channel");
}

#[test]
fn a_closed_domain_has_exactly_zero_net_outflow() {
    // All boundary velocity dofs are prescribed, so the flux is zero by
    // construction and the divergence theorem is checked on the whole mesh.
    let grid = common::Grid::new(1.0, 1.0, 8, 8);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 0.1,
    };
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    walls.extend(grid.left());
    walls.extend(grid.right());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 2000,
        tol: 1e-6,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    };
    let result = solve_steady(&grid.mesh, &props, &bcs, &opts).unwrap();
    let q = net_outflow(&grid.mesh, &result.velocities).unwrap();
    assert!(q.abs() < 1e-12, "closed domain net outflow {q:e}");
}
