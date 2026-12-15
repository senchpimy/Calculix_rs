//! Mass element and user-element tests.

use ccx_elements3::{
    Elem3Error, SpringKind, UserElementSpec, UserKind, mass_dofs, mass_matrix, spring_stiffness,
    user_element_stiffness,
};

#[test]
fn mass_total_and_rotary_inertia() {
    let m = mass_matrix(1, 3.0, None).unwrap();
    assert_eq!(m.len(), 9);
    let total: f64 = (0..3).map(|i| m[i * 4]).sum();
    assert!((total - 9.0).abs() < 1e-12, "three times the nodal mass");

    let m = mass_matrix(1, 3.0, Some([0.5, 0.6, 0.7])).unwrap();
    assert_eq!(m.len(), 36);
    assert_eq!(mass_dofs(None), 3);
    assert_eq!(mass_dofs(Some([0.0; 3])), 6);
    let expected = [3.0, 3.0, 3.0, 0.5, 0.6, 0.7];
    for (d, want) in expected.iter().enumerate() {
        assert_eq!(m[d * 7], *want);
        assert_eq!(mass_dofs(Some([1.0; 3])), 6);
    }
}

#[test]
fn mass_element_errors() {
    assert!(matches!(
        mass_matrix(0, 1.0, None),
        Err(Elem3Error::NodeCount {
            expected: 1,
            got: 0,
            ..
        })
    ));
    assert!(matches!(
        mass_matrix(2, 1.0, None),
        Err(Elem3Error::NodeCount { .. })
    ));
    assert!(matches!(
        mass_matrix(1, -1.0, None),
        Err(Elem3Error::InvalidMass { .. })
    ));
    assert!(matches!(
        mass_matrix(1, f64::INFINITY, None),
        Err(Elem3Error::InvalidMass { .. })
    ));
    assert!(matches!(
        mass_matrix(1, 1.0, Some([0.0, f64::NAN, 0.0])),
        Err(Elem3Error::InvalidInertia { component: 2, .. })
    ));
}

#[test]
fn user_element_spring_with_known_stiffness() {
    // A 2-node user spring with k = 10 along x.
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 3,
        integration_points: 0,
        constants: vec![10.0],
        kind: UserKind::Spring,
    };
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = user_element_stiffness(&spec, &coords, &[0.0; 6]).unwrap();
    let reference = spring_stiffness(SpringKind::SpringA, &coords, 10.0, None).unwrap();
    assert_eq!(k, reference);
    // 6x6 node-major/dof-minor.
    assert_eq!(k[0], 10.0);
    assert_eq!(k[3], -10.0);
    assert_eq!(k[18], -10.0);
    assert_eq!(k[21], 10.0);
}

#[test]
fn user_element_spring_uses_deformed_direction() {
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 3,
        integration_points: 0,
        constants: vec![10.0],
        kind: UserKind::Spring,
    };
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let u = [0.0, 0.0, 0.0, 0.0, 1.0, 0.0];
    let k = user_element_stiffness(&spec, &coords, &u).unwrap();
    // Compared with the linear matrix, the direction rotated and the
    // geometric c1/c2 terms of src/springstiff_n2f.f are present.
    let linear = spring_stiffness(SpringKind::SpringA, &coords, 10.0, None).unwrap();
    assert!((k[0] - linear[0]).abs() > 1e-6);
    let geometric =
        ccx_elements3::spring_stiffness_geometric(SpringKind::SpringA, &coords, 10.0, None, &u)
            .unwrap();
    assert_eq!(k, geometric);
    // Off-diagonal xy terms carry the new direction.
    let n = 1.0 / 2.0_f64.sqrt();
    let c1 = 10.0 * (2.0_f64.sqrt() - 1.0) / 2.0_f64.sqrt();
    let c2 = 10.0 - c1;
    assert!((k[0] - (c2 * n * n + c1)).abs() < 1e-12);
}

#[test]
fn user_element_matrix_round_trip_and_errors() {
    let coords = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let reference = spring_stiffness(SpringKind::SpringA, &coords, 2.5, None).unwrap();
    let mut constants = Vec::new();
    for row in 0..6 {
        for col in row..6 {
            constants.push(reference[row * 6 + col]);
        }
    }
    assert_eq!(constants.len(), 6 * 7 / 2);
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 3,
        integration_points: 2,
        constants,
        kind: UserKind::Matrix,
    };
    assert_eq!(
        user_element_stiffness(&spec, &coords, &[0.0; 6]).unwrap(),
        reference
    );

    // Built-in US3 / U1 are recognised but unsupported.
    for kind in [UserKind::Us3, UserKind::U1] {
        let spec = UserElementSpec {
            nodes: 2,
            dofs: 6,
            integration_points: 2,
            constants: vec![],
            kind,
        };
        assert!(matches!(
            user_element_stiffness(&spec, &coords, &[0.0; 12]),
            Err(Elem3Error::UnsupportedUserElement { .. })
        ));
    }

    // Impossible dof count.
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 7,
        integration_points: 0,
        constants: vec![],
        kind: UserKind::Spring,
    };
    assert!(matches!(
        user_element_stiffness(&spec, &coords, &[0.0; 14]),
        Err(Elem3Error::UnsupportedDofs { dofs: 7 })
    ));

    // More than 255 integration points (src/userelements.f).
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 3,
        integration_points: 256,
        constants: vec![1.0],
        kind: UserKind::Spring,
    };
    assert!(matches!(
        user_element_stiffness(&spec, &coords, &[0.0; 6]),
        Err(Elem3Error::InvalidIntegrationPoints { points: 256 })
    ));

    // A user spring must have two nodes.
    let spec = UserElementSpec {
        nodes: 1,
        dofs: 3,
        integration_points: 0,
        constants: vec![1.0],
        kind: UserKind::Spring,
    };
    assert!(matches!(
        user_element_stiffness(&spec, &[[0.0; 3]], &[0.0; 3]),
        Err(Elem3Error::NodeCount {
            expected: 2,
            got: 1,
            ..
        })
    ));
}
