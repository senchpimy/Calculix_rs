//! Couette flow between two parallel plates.
//!
//! The steady solution is the linear profile `u_x = U y / H`.  The CalculiX
//! reference deck `test/couette1.inp` gives (see `test/couette1.dat.ref`)
//!
//! ```text
//!   y = 0.95  ->  u_x = 0.9500003
//!   y = 0.90  ->  u_x = 0.9000006
//!   y = 0.50  ->  u_x = 0.5000020
//!   y = 0.00  ->  u_x = 0.0000000
//! ```
//!
//! i.e. the exact linear profile to within 4e-6.
//!
//! The model is a plane channel of length `L` whose ends are open and whose
//! pressure is prescribed there (`p = 0` on both ends, which is the exact
//! Couette pressure); the velocity at the ends is free.  This reproduces the
//! configuration of the CalculiX deck, where the ends are tied periodically
//! (a periodic boundary condition is not part of the `CfdBc` API).

mod common;

use ccx_cfd::{
    CfdBc, CfdOptions, CfdProperties, CfdSetup, CfdThermal, Stabilization, solve_steady,
    solve_steady_advanced,
};

/// Reference values of `test/couette1.dat.ref` (nodes 2, 9, 13, 21, 81): the
/// moving plate is at y = 1 with u_x = 1 and the fixed plate at y = 0.
const DECK: [(f64, f64); 5] = [
    (0.0, 0.0),
    (0.5, 0.5000020),
    (0.9, 0.9000006),
    (0.95, 0.9500003),
    (1.0, 1.0),
];

fn options() -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    }
}

fn props() -> CfdProperties {
    CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    }
}

fn end_pressures(grid: &common::Grid, p_in: f64, p_out: f64) -> Vec<CfdBc> {
    vec![
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: p_in,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: p_out,
        },
    ]
}

#[test]
fn couette_profile_is_linear() {
    let grid = common::Grid::new(4.0, 1.0, 12, 10);
    let mut bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
    ];
    bcs.extend(end_pressures(&grid, 0.0, 0.0));
    let result = solve_steady(&grid.mesh, &props(), &bcs, &options()).unwrap();
    assert!(result.converged);

    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let node = grid.node(grid.nx / 2, j);
        let y = grid.y(j);
        max_err = max_err.max((result.velocities[node][0] - y).abs());
        assert!(result.velocities[node][1].abs() < 1e-3);
    }
    assert!(max_err < 2e-3, "linear profile error {max_err:e}");
}

#[test]
fn couette_matches_the_calculix_reference_deck() {
    let grid = common::Grid::new(4.0, 1.0, 16, 16);
    let mut bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
    ];
    bcs.extend(end_pressures(&grid, 0.0, 0.0));
    let result = solve_steady(&grid.mesh, &props(), &bcs, &options()).unwrap();
    assert!(result.converged);
    let interp = |y: f64| {
        let dy = grid.ly / grid.ny as f64;
        let t = y / dy;
        let j = (t.floor() as usize).min(grid.ny - 1);
        let f = t - j as f64;
        let a = result.velocities[grid.node(grid.nx / 2, j)][0];
        let b = result.velocities[grid.node(grid.nx / 2, j + 1)][0];
        a + f * (b - a)
    };
    for (y, reference) in DECK {
        let value = interp(y);
        // The deck value is the exact linear profile to ~4e-6; the tolerance
        // absorbs the end effects of the finite plane model.
        assert!(
            (value - reference).abs() < 2e-3,
            "y={y}: u={value:e} vs deck {reference:e}"
        );
    }
}

#[test]
fn couette_with_a_pressure_gradient_has_a_parabolic_correction() {
    // Couette + adverse pressure gradient:
    //   mu u'' = dp/dx,  u(0) = 0, u(1) = 1
    // with the solution u = y + g y (y - 1) / (2 mu), g = dp/dx.  The channel
    // has open ends with p(0) = 1 and p(L) = 0, so g = -1/L.
    let grid = common::Grid::new(4.0, 1.0, 12, 10);
    let g = -1.0 / grid.lx;
    let mut bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
    ];
    bcs.extend(end_pressures(&grid, 1.0, 0.0));
    let result = solve_steady(&grid.mesh, &props(), &bcs, &options()).unwrap();
    assert!(result.converged);
    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let y = grid.y(j);
        let exact = y + g * y * (y - 1.0) / 2.0;
        let node = grid.node(grid.nx / 2, j);
        max_err = max_err.max((result.velocities[node][0] - exact).abs());
    }
    assert!(max_err < 5e-3, "Couette-Poiseuille error {max_err:e}");
}

/// `test/couette1.dat.ref`: with both plates at `T = 1`, `mu = k = 1` and a
/// unit shear, the energy equation `k T'' = -mu (du/dy)^2` gives
/// `T = 1 + y (1 - y) / 2`, whose maximum is the deck's `1.125`.
#[test]
fn couette_temperature_matches_the_deck_maximum() {
    let grid = common::Grid::new(4.0, 1.0, 16, 12);
    let mut bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Temperature {
            nodes: grid.bottom(),
            value: 1.0,
        },
        CfdBc::Temperature {
            nodes: grid.top(),
            value: 1.0,
        },
    ];
    bcs.extend(end_pressures(&grid, 0.0, 0.0));
    let thermal = CfdThermal {
        conductivity: 1.0,
        specific_heat: 1.0,
        reference_temperature: 1.0,
    };
    let setup = CfdSetup {
        thermal: Some(thermal),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    assert!(result.converged);

    let mut max_err = 0.0_f64;
    let mut max_t: f64 = 0.0;
    for j in 0..=grid.ny {
        let y = grid.y(j);
        let exact = 1.0 + 0.5 * y * (1.0 - y);
        let node = grid.node(grid.nx / 2, j);
        max_err = max_err.max((result.temperatures[node] - exact).abs());
        max_t = max_t.max(result.temperatures[node]);
    }
    assert!(
        max_err < 2e-3,
        "temperature profile error {max_err:e} (couette1 TSF reference 1.125)"
    );
    assert!(
        (max_t - 1.125).abs() < 1e-3,
        "TSF maximum {max_t:e} vs deck 1.125"
    );

    // The viscous stress block (SVF/VSTRES) must contain the unit shear.
    let node = grid.node(grid.nx / 2, grid.ny / 2);
    assert!(
        (result.stress[node][3] - 1.0).abs() < 1e-2,
        "sxy = {}",
        result.stress[node][3]
    );
}
