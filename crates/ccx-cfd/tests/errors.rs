//! Error handling of the public API: no routine may panic on invalid input.

mod common;

use ccx_cfd::{
    CfdBc, CfdError, CfdMesh, CfdOptions, CfdProperties, Stabilization, net_outflow, solve_cfd,
    solve_steady,
};
use ccx_model::ElementType;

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
        max_iter: 100,
        tol: 1e-6,
        stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
    }
}

fn channel_bcs(grid: &common::Grid) -> Vec<CfdBc> {
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ]
}

#[test]
fn empty_mesh_is_rejected() {
    let mesh = CfdMesh::default();
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::EmptyMesh)
    ));
    let mesh = CfdMesh {
        etypes: vec![ElementType::CPS4],
        connectivity: vec![vec![0, 1, 2, 3]],
        coords: Vec::new(),
        thickness: Vec::new(),
    };
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::EmptyCoordinates)
    ));
}

#[test]
fn missing_pressure_reference_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 4, 4);
    let bcs = vec![CfdBc::Wall {
        nodes: grid.bottom(),
    }];
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::MissingPressureReference)
    ));
    assert!(matches!(
        solve_cfd(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::MissingPressureReference)
    ));
}

#[test]
fn conflicting_boundary_conditions_are_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 4, 4);
    let node = grid.node(0, 0);
    let bcs = vec![
        CfdBc::Wall { nodes: vec![node] },
        CfdBc::Velocity {
            nodes: vec![node],
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![node],
            value: 0.0,
        },
    ];
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::ConflictingBoundary { component: 0, .. })
    ));

    let bcs = vec![
        CfdBc::Pressure {
            nodes: vec![node],
            value: 0.0,
        },
        CfdBc::Pressure {
            nodes: vec![node],
            value: 1.0,
        },
    ];
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::ConflictingPressure { .. })
    ));
}

#[test]
fn invalid_properties_are_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 4, 4);
    let bcs = channel_bcs(&grid);
    for density in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let p = CfdProperties {
            density,
            viscosity: 1.0,
        };
        assert!(matches!(
            solve_steady(&grid.mesh, &p, &bcs, &options()),
            Err(CfdError::InvalidProperty {
                what: "density",
                ..
            })
        ));
    }
    for viscosity in [0.0, -1.0, f64::NAN] {
        let p = CfdProperties {
            density: 1.0,
            viscosity,
        };
        assert!(matches!(
            solve_steady(&grid.mesh, &p, &bcs, &options()),
            Err(CfdError::InvalidProperty {
                what: "viscosity",
                ..
            })
        ));
    }
}

#[test]
fn invalid_options_are_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 4, 4);
    let bcs = channel_bcs(&grid);

    let mut opts = options();
    opts.theta = 1.5;
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption { what: "theta", .. })
    ));

    let mut opts = options();
    opts.tol = 0.0;
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption { what: "tol", .. })
    ));

    let mut opts = options();
    opts.max_iter = 0;
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption {
            what: "max_iter",
            ..
        })
    ));

    let mut opts = options();
    opts.stabilization = Stabilization::SupgPspg { tau_scale: 0.0 };
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption {
            what: "tau_scale",
            ..
        })
    ));

    // Transient requirements.
    let mut opts = options();
    opts.steady = false;
    opts.dt = 0.0;
    assert!(matches!(
        solve_cfd(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption { .. })
    ));

    let mut opts = options();
    opts.steady = false;
    opts.dt = 0.1;
    opts.steps = 0;
    assert!(matches!(
        solve_cfd(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption { what: "steps", .. })
    ));

    let mut opts = options();
    opts.dt = -1.0;
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &opts),
        Err(CfdError::InvalidOption { what: "dt", .. })
    ));
}

#[test]
fn malformed_connectivity_is_rejected() {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let base = |connectivity: Vec<Vec<usize>>, etypes: Vec<ElementType>| CfdMesh {
        etypes,
        connectivity,
        coords: coords.clone(),
        thickness: vec![1.0],
    };

    let mesh = base(vec![vec![0, 1, 2]], vec![ElementType::CPS4]);
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::NodeCount {
            expected: 4,
            got: 3,
            ..
        })
    ));

    let mesh = base(vec![vec![0, 1, 2, 9]], vec![ElementType::CPS4]);
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::NodeOutOfRange { node: 9, .. })
    ));

    let mesh = base(vec![vec![0, 1, 2, 3]], vec![ElementType::C3D10]);
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::UnsupportedElement { .. })
    ));

    let mut mesh = base(vec![vec![0, 1, 2, 3]], vec![ElementType::CPS4]);
    mesh.etypes.push(ElementType::CPS4);
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::LengthMismatch { .. })
    ));
}

#[test]
fn degenerate_element_is_rejected() {
    let mesh = CfdMesh {
        etypes: vec![ElementType::CPS4],
        connectivity: vec![vec![0, 1, 2, 3]],
        coords: vec![[0.0, 0.0, 0.0]; 4],
        thickness: vec![1.0],
    };
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::BadJacobian { .. })
    ));
}

#[test]
fn invalid_thickness_is_rejected() {
    let mut grid = common::Grid::new(1.0, 1.0, 2, 2);
    grid.mesh.thickness[0] = 0.0;
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &[], &options()),
        Err(CfdError::InvalidThickness { element: 0, .. })
    ));

    let mut grid = common::Grid::new(1.0, 1.0, 2, 2);
    grid.mesh.thickness.pop();
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &[], &options()),
        Err(CfdError::ThicknessCount {
            elements: 4,
            thickness: 3
        })
    ));
}

#[test]
fn element_index_out_of_range_is_rejected() {
    let mesh = common::unit_cube();
    assert!(matches!(
        ccx_cfd::element_stokes_stiffness(&mesh, 3, 1.0),
        Err(CfdError::ElementOutOfRange {
            element: 3,
            elements: 1
        })
    ));
}

#[test]
fn mixed_dimensions_are_rejected() {
    let mut mesh = common::unit_cube();
    mesh.etypes[0] = ElementType::CPS4;
    mesh.connectivity[0] = vec![0, 1, 2, 3];
    // Add a valid brick so that both dimensions are present.
    mesh.etypes.push(ElementType::C3D8);
    mesh.connectivity.push((0..8).collect());
    assert!(matches!(
        solve_steady(&mesh, &props(), &[], &options()),
        Err(CfdError::MixedDimension)
    ));
}

#[test]
fn unused_node_is_rejected() {
    let mut grid = common::Grid::new(1.0, 1.0, 2, 2);
    grid.mesh.coords.push([0.5, 0.5, 0.0]);
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &[], &options()),
        Err(CfdError::UnusedNode { .. })
    ));
}

#[test]
fn out_of_plane_velocity_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Velocity {
            nodes: vec![grid.node(0, 0)],
            value: [0.0, 0.0, 1.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::OutOfPlaneVelocity { .. })
    ));
}

#[test]
fn boundary_node_out_of_range_is_rejected() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let bcs = vec![
        CfdBc::Pressure {
            nodes: vec![999],
            value: 0.0,
        },
        CfdBc::Wall { nodes: vec![0] },
    ];
    assert!(matches!(
        solve_steady(&grid.mesh, &props(), &bcs, &options()),
        Err(CfdError::BoundaryNodeOutOfRange { node: 999, .. })
    ));
}

#[test]
fn net_outflow_checks_the_velocity_count() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    assert!(matches!(
        net_outflow(&grid.mesh, &[[0.0; 3]; 2]),
        Err(CfdError::VelocityCount { .. })
    ));
}
