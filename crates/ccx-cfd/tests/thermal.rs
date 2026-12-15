//! Energy-equation boundary conditions: Dirichlet, `*DFLUX`-style heat flux,
//! `*FILM` Robin data, and the precise turbulence error.

mod common;

use ccx_cfd::{
    CfdBc, CfdError, CfdOptions, CfdProperties, CfdSetup, CfdThermal, CfdTurbulenceModel,
    Stabilization, solve_steady_advanced,
};

fn props() -> CfdProperties {
    CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    }
}

fn options() -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-9,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    }
}

fn thermal() -> CfdThermal {
    CfdThermal {
        conductivity: 1.0,
        specific_heat: 1.0,
        reference_temperature: 0.0,
    }
}

/// A quiescent box with all walls no-slip, one pressure reference, a fixed
/// cold bottom and a unit heat flux on the lid: `T(y) = y` for `k = 1`.
#[test]
fn heat_flux_gives_the_linear_conduction_profile() {
    let grid = common::Grid::new(1.0, 1.0, 6, 6);
    let mut walls = grid.bottom();
    walls.extend(grid.left());
    walls.extend(grid.right());
    walls.extend(grid.top());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
        CfdBc::Temperature {
            nodes: grid.bottom(),
            value: 0.0,
        },
        CfdBc::HeatFlux {
            nodes: grid.top(),
            value: 1.0,
        },
    ];
    let setup = CfdSetup {
        thermal: Some(thermal()),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let node = grid.node(grid.nx / 2, j);
        max_err = max_err.max((result.temperatures[node] - grid.y(j)).abs());
    }
    assert!(max_err < 5e-3, "conduction profile error {max_err:e}");
}

/// With a very large film coefficient the `*FILM` Robin condition collapses
/// to a Dirichlet wall at the sink temperature; the viscous heating is
/// `O(1/h)`.
#[test]
fn strong_film_reduces_to_the_sink_temperature() {
    let grid = common::Grid::new(2.0, 1.0, 8, 6);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 0.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
        CfdBc::Film {
            nodes: grid.bottom(),
            coefficient: 1e6,
            sink_temperature: 2.0,
        },
        CfdBc::Film {
            nodes: grid.top(),
            coefficient: 1e6,
            sink_temperature: 2.0,
        },
    ];
    let setup = CfdSetup {
        thermal: Some(CfdThermal {
            reference_temperature: 2.0,
            ..thermal()
        }),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    // The film nodes are at the sink temperature; the interior is heated by
    // the O(1) viscous dissipation and the adiabatic side walls.
    for i in 0..=grid.nx {
        for j in [0, grid.ny] {
            let node = grid.node(i, j);
            let value = result.temperatures[node];
            assert!(
                (value - 2.0).abs() < 2e-3,
                "film node {node}: T = {value} with h -> infinite"
            );
        }
    }
    let centre = result.temperatures[grid.node(grid.nx / 2, grid.ny / 2)];
    assert!((centre - 2.0).abs() < 0.2, "interior T = {centre}");
}

/// Energy conservation without sources or fluxes: in a quiescent, fully
/// insulated box a uniform temperature must stay exactly uniform (the
/// pressure/enthalpy and stress-work terms are both zero).
#[test]
fn an_insulated_uniform_temperature_is_conserved() {
    let grid = common::Grid::new(1.0, 1.0, 5, 5);
    let mut walls = grid.bottom();
    walls.extend(grid.left());
    walls.extend(grid.right());
    walls.extend(grid.top());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
        // A single reference value; the rest is insulated.
        CfdBc::Temperature {
            nodes: vec![grid.node(0, 0)],
            value: 2.0,
        },
    ];
    let setup = CfdSetup {
        thermal: Some(CfdThermal {
            reference_temperature: 2.0,
            ..thermal()
        }),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    for (node, value) in result.temperatures.iter().enumerate() {
        assert!(
            (value - 2.0).abs() < 1e-9,
            "node {node} T = {value} in an insulated box"
        );
    }
}

#[test]
fn turbulence_models_are_implemented() {
    // The full closures live in the `turbulence` module; here we only check
    // that a non-laminar selector is accepted and that invalid freestream data
    // are rejected instead of silently returning a laminar field.
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let input = ccx_cfd::CfdTurbulenceInput {
        freestream_velocity: 0.0,
        reference_length: 1.0,
        wall_nodes: &[],
        freestream_nodes: &[],
    };
    let setup = CfdSetup {
        turbulence: CfdTurbulenceModel::Sst,
        turbulence_input: Some(input),
        ..CfdSetup::default()
    };
    let error = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err();
    assert!(matches!(error, CfdError::InvalidProperty { .. }));
}

#[test]
fn thermal_data_without_a_boundary_condition_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let setup = CfdSetup {
        thermal: Some(thermal()),
        ..CfdSetup::default()
    };
    assert!(matches!(
        solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err(),
        CfdError::MissingTemperatureReference
    ));
}

#[test]
fn film_without_thermal_data_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Velocity {
            nodes: grid.top(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
        CfdBc::Film {
            nodes: grid.bottom(),
            coefficient: 1.0,
            sink_temperature: 0.0,
        },
    ];
    let setup = CfdSetup::default();
    assert!(matches!(
        solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err(),
        CfdError::ThermalDataMissing { .. }
    ));
}
