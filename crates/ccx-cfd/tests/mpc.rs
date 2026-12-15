//! Linear multi-point constraints: the periodic treatment of the CalculiX
//! Couette decks (`*EQUATION`, `src/equations.f`, `src/applybounfem.f`,
//! `src/mafillplhs.f`).

mod common;

use ccx_cfd::{
    CfdBc, CfdConstraint, CfdDof, CfdError, CfdOptions, CfdProperties, CfdSetup, CfdThermal,
    Stabilization, solve_steady_advanced,
};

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

fn props() -> CfdProperties {
    CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    }
}

/// Periodic `u_x`, `u_y` and `T` between the left and right columns of a
/// plane Couette channel, i.e. exactly the `*EQUATION` block of
/// `test/couette1.inp`.
fn periodic_constraints(grid: &common::Grid) -> Vec<CfdConstraint> {
    let mut constraints = Vec::new();
    for j in 1..grid.ny {
        for component in 0..2 {
            constraints.push(CfdConstraint {
                dependent: CfdDof::Velocity {
                    node: grid.node(grid.nx, j),
                    component,
                },
                masters: vec![(
                    CfdDof::Velocity {
                        node: grid.node(0, j),
                        component,
                    },
                    1.0,
                )],
                offset: 0.0,
            });
        }
        constraints.push(CfdConstraint {
            dependent: CfdDof::Temperature {
                node: grid.node(grid.nx, j),
            },
            masters: vec![(
                CfdDof::Temperature {
                    node: grid.node(0, j),
                },
                1.0,
            )],
            offset: 0.0,
        });
    }
    constraints
}

#[test]
fn periodic_couette_velocity_and_temperature() {
    let grid = common::Grid::new(1.0, 1.0, 4, 10);
    let all_nodes: Vec<usize> = (0..=grid.ny)
        .flat_map(|j| (0..=grid.nx).map(move |i| (i, j)))
        .map(|(i, j)| grid.node(i, j))
        .collect();
    let bcs = vec![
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
        // The deck prescribes the uniform pressure on every node
        // (`Nall,8,8,1.`).
        CfdBc::Pressure {
            nodes: all_nodes,
            value: 0.0,
        },
    ];
    let constraints = periodic_constraints(&grid);
    let thermal = CfdThermal {
        conductivity: 1.0,
        specific_heat: 1.0,
        reference_temperature: 1.0,
    };
    let setup = CfdSetup {
        constraints: &constraints,
        thermal: Some(thermal),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    assert!(result.converged);

    // Linear Couette profile and identical periodic end faces.
    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let y = grid.y(j);
        let left = result.velocities[grid.node(0, j)][0];
        let right = result.velocities[grid.node(grid.nx, j)][0];
        assert!((left - right).abs() < 1e-9, "periodic u mismatch at y={y}");
        max_err = max_err.max((left - y).abs());
    }
    assert!(max_err < 2e-3, "linear profile error {max_err:e}");

    // Couette1 TSF: T = 1 + mu/(2k) y(1-y), maximum 1.125.
    let mid = grid.node(grid.nx / 2, grid.ny / 2);
    assert!(
        (result.temperatures[mid] - 1.125).abs() < 1e-4,
        "TSF at the centre {}, deck 1.125",
        result.temperatures[mid]
    );
    for j in 0..=grid.ny {
        let left = result.temperatures[grid.node(0, j)];
        let right = result.temperatures[grid.node(grid.nx, j)];
        assert!(
            (left - right).abs() < 1e-9,
            "periodic T mismatch at y={}",
            grid.y(j)
        );
    }
}

#[test]
fn pressure_constraint_is_satisfied_and_anchored() {
    // A plane channel with the outlet pressure free; tie the two outlet
    // corners together, which is redundant but must keep the two equal.
    let grid = common::Grid::new(2.0, 1.0, 8, 6);
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(grid.nx, grid.ny / 2)],
            value: 0.0,
        },
        CfdBc::Velocity {
            nodes: (1..grid.ny).map(|j| grid.node(0, j)).collect(),
            value: [1.0, 0.0, 0.0],
        },
    ];
    let constraints = vec![CfdConstraint {
        dependent: CfdDof::Pressure {
            node: grid.node(grid.nx, grid.ny),
        },
        masters: vec![(
            CfdDof::Pressure {
                node: grid.node(grid.nx, grid.ny - 1),
            },
            1.0,
        )],
        offset: 0.0,
    }];
    let setup = CfdSetup {
        constraints: &constraints,
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    let a = result.pressures[grid.node(grid.nx, grid.ny)];
    let b = result.pressures[grid.node(grid.nx, grid.ny - 1)];
    assert!((a - b).abs() < 1e-9, "pressure constraint: {a} vs {b}");
}

#[test]
fn cyclic_constraints_are_rejected() {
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
    let constraints = vec![
        CfdConstraint {
            dependent: CfdDof::Velocity {
                node: grid.node(1, 1),
                component: 0,
            },
            masters: vec![(
                CfdDof::Velocity {
                    node: grid.node(2, 1),
                    component: 0,
                },
                1.0,
            )],
            offset: 0.0,
        },
        CfdConstraint {
            dependent: CfdDof::Velocity {
                node: grid.node(2, 1),
                component: 0,
            },
            masters: vec![(
                CfdDof::Velocity {
                    node: grid.node(1, 1),
                    component: 0,
                },
                1.0,
            )],
            offset: 0.0,
        },
    ];
    let setup = CfdSetup {
        constraints: &constraints,
        ..CfdSetup::default()
    };
    let error = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err();
    assert!(matches!(error, CfdError::CyclicConstraint { .. }));
}

#[test]
fn multi_master_constraint_is_satisfied() {
    let grid = common::Grid::new(2.0, 1.0, 8, 6);
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Velocity {
            nodes: (1..grid.ny).map(|j| grid.node(0, j)).collect(),
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
    ];
    let j = grid.ny / 2;
    let dependent = grid.node(grid.nx / 2, j);
    let a = grid.node(0, j);
    let b = grid.node(0, j - 1);
    let constraints = vec![CfdConstraint {
        dependent: CfdDof::Velocity {
            node: dependent,
            component: 0,
        },
        masters: vec![
            (
                CfdDof::Velocity {
                    node: a,
                    component: 0,
                },
                0.5,
            ),
            (
                CfdDof::Velocity {
                    node: b,
                    component: 0,
                },
                0.5,
            ),
        ],
        offset: 0.0,
    }];
    let setup = CfdSetup {
        constraints: &constraints,
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    let expected = 0.5 * result.velocities[a][0] + 0.5 * result.velocities[b][0];
    assert!(
        (result.velocities[dependent][0] - expected).abs() < 1e-9,
        "multi-master constraint: {} vs {expected}",
        result.velocities[dependent][0]
    );
}

#[test]
fn duplicate_and_out_of_range_constraints_are_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let duplicate = vec![
        CfdConstraint {
            dependent: CfdDof::Velocity {
                node: grid.node(1, 1),
                component: 0,
            },
            masters: vec![(
                CfdDof::Velocity {
                    node: grid.node(0, 1),
                    component: 0,
                },
                1.0,
            )],
            offset: 0.0,
        },
        CfdConstraint {
            dependent: CfdDof::Velocity {
                node: grid.node(1, 1),
                component: 0,
            },
            masters: vec![(
                CfdDof::Velocity {
                    node: grid.node(1, 0),
                    component: 0,
                },
                1.0,
            )],
            offset: 0.0,
        },
    ];
    let setup = CfdSetup {
        constraints: &duplicate,
        ..CfdSetup::default()
    };
    assert!(matches!(
        solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err(),
        CfdError::DuplicateConstraint { .. }
    ));

    let out_of_range = vec![CfdConstraint {
        dependent: CfdDof::Velocity {
            node: grid.node(1, 1),
            component: 0,
        },
        masters: vec![(
            CfdDof::Velocity {
                node: 999,
                component: 0,
            },
            1.0,
        )],
        offset: 0.0,
    }];
    let setup = CfdSetup {
        constraints: &out_of_range,
        ..CfdSetup::default()
    };
    assert!(matches!(
        solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err(),
        CfdError::ConstraintDofOutOfRange { .. }
    ));
}

#[test]
fn mixed_field_constraint_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let constraints = vec![CfdConstraint {
        dependent: CfdDof::Velocity {
            node: grid.node(1, 1),
            component: 0,
        },
        masters: vec![(
            CfdDof::Pressure {
                node: grid.node(0, 1),
            },
            1.0,
        )],
        offset: 0.0,
    }];
    let setup = CfdSetup {
        constraints: &constraints,
        ..CfdSetup::default()
    };
    assert!(matches!(
        solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap_err(),
        CfdError::MixedConstraintField { .. }
    ));
}

#[test]
fn dirichlet_dependent_constraint_is_reduced_to_free_master() {
    // A caller-side MPC reduction can land its dependent on a fixed wall dof
    // (the `coucyl` transformed *EQUATION rows at 45 degrees do this before
    // the reduction prefers the first-term node).  The relation must still be
    // enforced: with `u_wall = u_interior` and `u_wall = 0`, the interior
    // master becomes zero as well.
    let grid = common::Grid::new(2.0, 1.0, 4, 4);
    let wall_node = grid.node(2, 4);
    let interior_node = grid.node(2, 3);
    let constraints = vec![CfdConstraint {
        dependent: CfdDof::Velocity {
            node: wall_node,
            component: 0,
        },
        masters: vec![(
            CfdDof::Velocity {
                node: interior_node,
                component: 0,
            },
            1.0,
        )],
        offset: 0.0,
    }];
    let bcs = vec![
        CfdBc::Wall { nodes: grid.top() },
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
    ];
    let setup = CfdSetup {
        constraints: &constraints,
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&grid.mesh, &props(), &bcs, &options(), &setup).unwrap();
    assert!(result.converged);
    assert!(
        result.velocities[interior_node][0].abs() < 1e-8,
        "master velocity {} should be constrained to the fixed wall value 0",
        result.velocities[interior_node][0]
    );
    assert!((result.velocities[wall_node][0] - result.velocities[interior_node][0]).abs() < 1e-12);
}
