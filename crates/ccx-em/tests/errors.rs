//! Error handling: every failure mode must be a typed error, never a panic.

mod common;

use ccx_em::{
    EmCurrentSource, EmError, EmMesh, EmOptions, EmProperties, assemble_em, element_fields,
    magnetic_energy, solve_em, solve_em_with_sources, solve_harmonic, solve_transient,
};
use ccx_model::ElementType;
use common::*;

fn cube() -> EmMesh {
    EmMesh {
        etypes: vec![ElementType::C3D8],
        connectivity: vec![vec![0, 1, 2, 3, 4, 5, 6, 7]],
        coords: vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
    }
}

#[test]
fn invalid_properties() {
    let mesh = cube();
    let opts = EmOptions::default();
    for (props, needle) in [
        (
            EmProperties {
                conductivity: 0.0,
                permeability: 0.0,
                permittivity: 0.0,
            },
            "permeability",
        ),
        (
            EmProperties {
                conductivity: 0.0,
                permeability: f64::NAN,
                permittivity: 0.0,
            },
            "permeability",
        ),
        (
            EmProperties {
                conductivity: -1.0,
                permeability: ccx_em::MU0,
                permittivity: 0.0,
            },
            "conductivity",
        ),
        (
            EmProperties {
                conductivity: 0.0,
                permeability: ccx_em::MU0,
                permittivity: -1.0,
            },
            "permittivity",
        ),
    ] {
        match solve_em(&mesh, &props, &[], &opts) {
            Err(EmError::InvalidProperty { name, .. }) => assert_eq!(name, needle),
            other => panic!("expected InvalidProperty({needle}), got {other:?}"),
        }
    }
}

#[test]
fn invalid_meshes() {
    let props = vacuum();
    // Empty.
    assert!(matches!(
        EmMesh::default().validate(),
        Err(EmError::EmptyMesh)
    ));
    // Element type / connectivity mismatch.
    let mesh = EmMesh {
        etypes: vec![ElementType::C3D8, ElementType::C3D8],
        connectivity: vec![vec![0; 8]],
        coords: vec![[0.0; 3]; 8],
    };
    assert!(matches!(
        mesh.validate(),
        Err(EmError::InconsistentMesh { .. })
    ));
    // Unsupported element type (a shell).
    let mut shell = cube();
    shell.etypes[0] = ElementType::S4;
    match shell.validate() {
        Err(EmError::UnsupportedElement { element, etype }) => {
            assert_eq!(element, 0);
            assert_eq!(etype, ElementType::S4);
        }
        other => panic!("expected UnsupportedElement, got {other:?}"),
    }
    // Wrong number of nodes.
    let mut short = cube();
    short.connectivity[0].pop();
    assert!(matches!(
        short.validate(),
        Err(EmError::NodeCount { got: 7, .. })
    ));
    // Node index out of range.
    let mut out = cube();
    out.connectivity[0][3] = 99;
    assert!(matches!(
        out.validate(),
        Err(EmError::NodeOutOfRange { node: 99, .. })
    ));
    // Degenerate geometry (all nodes coincident) is caught during assembly.
    let flat = EmMesh {
        etypes: vec![ElementType::C3D8],
        connectivity: vec![vec![0, 1, 2, 3, 4, 5, 6, 7]],
        coords: vec![[0.0; 3]; 8],
    };
    assert!(matches!(
        assemble_em(&flat, &props, 0.0),
        Err(EmError::BadJacobian { element: 0, .. })
    ));
    // Inverted element: swap the top and bottom faces.
    let mut inverted = cube();
    inverted.connectivity[0] = vec![0, 1, 2, 3, 4, 5, 6, 7];
    for c in inverted.coords.iter_mut() {
        c[2] = -c[2];
    }
    assert!(matches!(
        assemble_em(&inverted, &props, 0.0),
        Err(EmError::BadJacobian { .. })
    ));
}

#[test]
fn singular_system_and_unfixed_potential() {
    // A single element without any boundary condition: the vector potential is
    // only defined up to the (affine) gauge, so the system is singular.
    let mesh = grid(1, 1, 1, [1.0, 1.0, 1.0]);
    let props = vacuum();
    let opts = EmOptions::default();
    assert!(matches!(
        solve_em(&mesh, &props, &[], &opts),
        Err(EmError::SingularSystem { .. })
    ));

    // Conducting mesh with A fixed but the scalar potential floating; the
    // harmonic operator needs v to be fixed in at least one node.
    let conducting = EmProperties {
        conductivity: 1.0,
        permeability: ccx_em::MU0,
        permittivity: 0.0,
    };
    assert_eq!(conducting.dofs_per_node(), 4);
    let mesh = grid(2, 1, 1, [1.0, 1.0, 1.0]);
    let mut bcs = Vec::new();
    for node in 0..mesh.n_nodes() {
        for c in 0..3 {
            bcs.push((4 * node + c, 0.0));
        }
    }
    let frequency = EmOptions {
        frequency: Some(1.0),
        ..EmOptions::default()
    };
    match solve_em(&mesh, &conducting, &bcs, &frequency) {
        Err(EmError::UndeterminedScalarPotential) => {}
        other => panic!("expected UndeterminedScalarPotential, got {other:?}"),
    }
    // Fixing one v dof makes it solvable.
    bcs.push((3, 0.0));
    match solve_em(&mesh, &conducting, &bcs, &frequency) {
        Ok(_) => {}
        Err(e) => panic!("expected success after fixing v, got {e:?}"),
    }
    // In a magnetostatic analysis the scalar potential plays no role and is
    // held at zero automatically.
    assert!(solve_em(&mesh, &conducting, &bcs, &opts).is_ok());
}

#[test]
fn invalid_boundary_conditions() {
    let mesh = grid(2, 2, 1, [1.0, 1.0, 1.0]);
    let props = vacuum();
    let opts = EmOptions::default();
    assert!(matches!(
        solve_em(&mesh, &props, &[(9999, 0.0)], &opts),
        Err(EmError::BadBoundaryCondition { dof: 9999, .. })
    ));
    assert!(matches!(
        solve_em(&mesh, &props, &[(0, f64::INFINITY)], &opts),
        Err(EmError::BadBoundaryValue { dof: 0, .. })
    ));
}

#[test]
fn invalid_options() {
    let mesh = grid(1, 1, 1, [1.0, 1.0, 1.0]);
    let props = vacuum();
    let negative = EmOptions {
        frequency: Some(-1.0),
        ..EmOptions::default()
    };
    assert!(matches!(
        solve_em(&mesh, &props, &[], &negative),
        Err(EmError::BadOptions(_))
    ));
    let no_steps = EmOptions {
        frequency: None,
        steady: false,
        dt: 1.0,
        steps: 0,
        tol: 1e-10,
    };
    assert!(matches!(
        solve_em(&mesh, &props, &[], &no_steps),
        Err(EmError::BadOptions(_))
    ));
    let zero_dt = EmOptions {
        frequency: None,
        steady: false,
        dt: 0.0,
        steps: 2,
        tol: 1e-10,
    };
    assert!(matches!(
        solve_em(&mesh, &props, &[], &zero_dt),
        Err(EmError::BadOptions(_))
    ));
    // solve_harmonic requires a positive omega.
    assert!(matches!(
        solve_harmonic(&mesh, &props, &[], &[], 0.0),
        Err(EmError::BadOptions(_))
    ));
    // A transient run must be requested explicitly.
    assert!(matches!(
        solve_transient(
            &mesh,
            &props,
            &[],
            &[],
            &EmOptions {
                dt: 1.0,
                steps: 1,
                ..EmOptions::default()
            },
            &[]
        ),
        Err(EmError::BadOptions(_))
    ));
}

#[test]
fn invalid_sources_and_post_processing() {
    let mesh = grid(2, 1, 1, [1.0, 1.0, 1.0]);
    let props = vacuum();
    let opts = EmOptions::default();
    let bad = [EmCurrentSource {
        element: 42,
        density: [1.0, 0.0, 0.0],
    }];
    assert!(matches!(
        solve_em_with_sources(&mesh, &props, &[], &bad, &opts),
        Err(EmError::BadSource { element: 42 })
    ));
    let nan = [EmCurrentSource {
        element: 0,
        density: [f64::NAN, 0.0, 0.0],
    }];
    assert!(matches!(
        solve_em_with_sources(&mesh, &props, &[], &nan, &opts),
        Err(EmError::BadSource { element: 0 })
    ));
    // Post-processing checks the vector length.
    assert!(matches!(
        magnetic_energy(&mesh, &props, &[0.0; 3]),
        Err(EmError::BadOptions(_))
    ));
    assert!(matches!(
        element_fields(&mesh, &props, &[0.0; 3]),
        Err(EmError::BadOptions(_))
    ));
}
