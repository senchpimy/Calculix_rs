//! Dashpot and gasket tests.

use ccx_elements3::{
    DashpotKind, Elem3Error, GasketProperties, dashpot_damping_force, dashpot_matrix,
    dashpot_matrix_deformed, gasket_closure, gasket_response, gasket_stiffness,
};

#[test]
fn dashpot_damping_force_2d() {
    // test/dashpot1.inp: DASHPOTA between (0,0,0) and (1,0,0).
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let v = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
    let f = dashpot_damping_force(DashpotKind::DashpotA, &coords, 7.0, &v).unwrap();
    assert_eq!(f, [-14.0, 0.0, 0.0, 14.0, 0.0, 0.0]);

    // 2-D element in the x-y plane, velocity along the axis.
    let coords = [[0.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    let f = dashpot_damping_force(
        DashpotKind::DashpotA,
        &coords,
        3.0,
        &[0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    )
    .unwrap();
    assert!((f[1] - 3.0).abs() < 1e-12);
    assert!((f[4] + 3.0).abs() < 1e-12);
}

#[test]
fn dashpot_matrix_matches_force() {
    let coords = [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    let c = dashpot_matrix(DashpotKind::DashpotA, &coords, 2.0).unwrap();
    let v = [1.0, -2.0, 0.5, -0.5, 2.0, 1.0];
    let f = dashpot_damping_force(DashpotKind::DashpotA, &coords, 2.0, &v).unwrap();
    for i in 0..6 {
        let mut sum = 0.0;
        for j in 0..6 {
            sum += c[6 * i + j] * v[j];
        }
        assert!((sum - f[i]).abs() < 1e-12);
    }
    // The element transmits no net force.
    for i in 0..3 {
        assert!((f[i] + f[3 + i]).abs() < 1e-12);
    }
}

#[test]
fn dashpot_deformed_and_errors() {
    let coords = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let u = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    let c = dashpot_matrix_deformed(DashpotKind::DashpotA, &coords, 4.0, &u).unwrap();
    // Direction is now (1,1,0)/sqrt(2).
    assert!((c[0] - 2.0).abs() < 1e-12);
    assert!((c[1] - 2.0).abs() < 1e-12);
    assert!((c[6] - 2.0).abs() < 1e-12);
    assert!((c[7] - 2.0).abs() < 1e-12);

    assert!(matches!(
        dashpot_matrix(DashpotKind::DashpotA, &coords[..1], 1.0),
        Err(Elem3Error::NodeCount { .. })
    ));
    assert!(matches!(
        dashpot_matrix(DashpotKind::DashpotA, &coords, -1.0),
        Err(Elem3Error::InvalidDamping { .. })
    ));
    assert!(matches!(
        dashpot_damping_force(DashpotKind::DashpotA, &coords, 1.0, &[0.0; 5]),
        Err(Elem3Error::VectorLength {
            expected: 6,
            got: 5
        })
    ));
}

fn props() -> GasketProperties {
    GasketProperties {
        loading_stiffness: 1000.0,
        unloading_stiffness: 1200.0,
        closed_gap: 0.2,
        thickness: 1.0,
    }
}

#[test]
fn gasket_loading_vs_unloading_branch() {
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    // Loading: d = 0.2, P = 1000 * 0.2 = 200.
    let r = gasket_response(&props(), &coords, &[0.0, 0.0, 0.0, -0.2, 0.0, 0.0], 0.0).unwrap();
    assert!((r.closure - 0.2).abs() < 1e-12);
    assert!((r.force - 200.0).abs() < 1e-9);
    assert_eq!(r.tangent, 1000.0);
    // Unloading from d_max = 0.2: d = 0.1 -> P = 200 + 1200*(-0.1) = 80.
    let r = gasket_response(&props(), &coords, &[0.0, 0.0, 0.0, -0.1, 0.0, 0.0], 0.2).unwrap();
    assert!((r.force - 80.0).abs() < 1e-9);
    assert_eq!(r.tangent, 1200.0);
    // Full unloading: P would be negative -> open, no stiffness.
    let r = gasket_response(&props(), &coords, &[0.0, 0.0, 0.0, 0.1, 0.0, 0.0], 0.2).unwrap();
    assert!(r.closure < 0.0);
    assert_eq!((r.force, r.tangent), (0.0, 0.0));
}

#[test]
fn gasket_stiffness_and_closed_gap() {
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = gasket_stiffness(&props(), &coords).unwrap();
    assert_eq!(k.len(), 36);
    assert_eq!(k[0], 1000.0);
    assert_eq!(k[3], -1000.0);
    assert_eq!(k[18], -1000.0);
    assert_eq!(k[21], 1000.0);

    // Closed gap = 0.2: initial length 1.0 -> open; compressed to 0.15 ->
    // sealed.
    let r = gasket_response(&props(), &coords, &[0.0; 6], 0.0).unwrap();
    assert!(!r.closed);
    let r = gasket_response(&props(), &coords, &[0.0, 0.0, 0.0, -0.85, 0.0, 0.0], 0.0).unwrap();
    assert!(r.closed);
    assert!((r.gap + 0.05).abs() < 1e-12);
    assert!((r.closure - 0.85).abs() < 1e-12);
}

#[test]
fn gasket_thickness_and_errors() {
    // Free thickness 1.0, nodes 0.9 apart: initial closure 0.1.
    let coords = [[0.0, 0.0, 0.0], [0.9, 0.0, 0.0]];
    assert!((gasket_closure(&props(), &coords, &[0.0; 6]).unwrap() - 0.1).abs() < 1e-12);

    let mut p = props();
    p.unloading_stiffness = f64::NAN;
    assert!(matches!(
        gasket_stiffness(&p, &coords),
        Err(Elem3Error::InvalidGasket {
            field: "unloading_stiffness",
            ..
        })
    ));
    let mut p = props();
    p.thickness = 0.0;
    assert!(matches!(
        gasket_stiffness(&p, &coords),
        Err(Elem3Error::InvalidGasket {
            field: "thickness",
            ..
        })
    ));
    let mut p = props();
    p.closed_gap = -0.1;
    assert!(matches!(
        gasket_stiffness(&p, &coords),
        Err(Elem3Error::InvalidGasket {
            field: "closed_gap",
            ..
        })
    ));
    assert!(matches!(
        gasket_stiffness(&props(), &coords[..1]),
        Err(Elem3Error::NodeCount {
            expected: 2,
            got: 1,
            ..
        })
    ));
}
