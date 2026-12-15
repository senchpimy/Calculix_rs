//! Analytical tests of the massless / proximal-point contact API
//! (`../src/massless.c`, `inclusion.f`, `detectactivecont.f`).

use ccx_contact::{
    ContactOptions, ContactPairDefinition, ContactState, MasslessError, MasslessOperator,
    MasslessOptions, MasslessPartition, MasterSurface, evaluate, evaluate_massless_proximal,
    massless_multipliers,
};
use ccx_model::FaceLabel;

fn quad_master() -> MasterSurface {
    MasterSurface {
        nodes: vec![0, 1, 2, 3],
        faces: vec![(vec![0, 1, 2, 3], FaceLabel::S(5))],
    }
}

fn zeros(n: usize) -> Vec<f64> {
    vec![0.0; n]
}

fn diagonal(n: usize, value: f64) -> Vec<f64> {
    let mut k = vec![0.0; n * n];
    for i in 0..n {
        k[i * n + i] = value;
    }
    k
}

fn node_dofs(n_nodes: usize) -> Vec<[usize; 3]> {
    (0..n_nodes)
        .map(|node| [3 * node, 3 * node + 1, 3 * node + 2])
        .collect()
}

/// One slave node above a flat Quad4 master. The unconstrained multiplier is
/// `lambda = -c/G = 0.8` in the normal direction; the analytical
/// complementarity is `G lambda + c = 0`.
#[test]
fn massless_one_face_one_slave_complementarity() {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.5, -0.02],
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![4],
        master: quad_master(),
        friction: None,
    };
    let options = ContactOptions {
        normal_penalty: 1000.0,
        tangential_penalty: 100.0,
        ..Default::default()
    };
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &vec![[0.0; 3]; coords.len()],
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 1);
    let n = 15;
    let partition = MasslessPartition::from_blocks(&blocks, &node_dofs(coords.len()), n);
    // The operator partition must include the master reactions as well as
    // the slave (all 5 nodes of this patch).
    assert_eq!(partition.boundary.len(), n);
    assert!(partition.internal.is_empty());
    let stiffness = diagonal(n, 100.0);
    let mass = diagonal(n, 1.0);
    let mut external = zeros(n);
    // Downward load of 1 N on the slave node.
    external[14] = -1.0;
    let displacement = zeros(n);
    let previous = zeros(n);
    let opts = MasslessOptions {
        dtime: 1.0,
        ..Default::default()
    };
    let result = evaluate_massless_proximal(
        &blocks,
        &stiffness,
        &mass,
        &partition,
        &node_dofs(coords.len()),
        &external,
        &displacement,
        &previous,
        &[],
        &zeros(coords.len()),
        &opts,
    )
    .unwrap();
    assert!(result.converged, "iterations {}", result.iterations);
    // W normal: slave +1, each master -1/4; K^-1 = 1/100.
    // G = (1 + 4*(1/4)^2)/100 = 0.0125, c = -1/100, lambda = 0.8.
    assert!(
        (result.lambda[0] - 0.8).abs() < 1e-10,
        "{:?}",
        result.lambda
    );
    assert!(result.lambda[1].abs() < 1e-10);
    assert!(result.lambda[2].abs() < 1e-10);
    let gamma = 0.0125 * result.lambda[0] - 0.01;
    assert!(gamma.abs() < 1e-10, "gamma {gamma}");
    // U_b = K^-1 (F + W lambda): slave z = (-1 + 0.8)/100.
    assert!((result.boundary_displacement[14] + 0.002).abs() < 1e-12);
    // Master z dofs carry -lambda/4.
    for node in 0..4 {
        assert!((result.boundary_displacement[3 * node + 2] + 0.002).abs() < 1e-12);
    }
    // W lambda: +0.8 on the slave, -0.2 on each master.
    assert!((result.boundary_force[14] - 0.8).abs() < 1e-12);
    for node in 0..4 {
        assert!((result.boundary_force[3 * node + 2] + 0.2).abs() < 1e-12);
    }
}

/// Two slave nodes: only the penetrating one is active
/// (`detectactivecont.f`), the separated one keeps `lambda = 0`.
#[test]
fn massless_active_set_keeps_separated_node_inactive() {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.5, -0.02],
        [0.7, 0.5, 0.01],
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![4, 5],
        master: quad_master(),
        friction: None,
    };
    let options = ContactOptions {
        normal_penalty: 1000.0,
        tangential_penalty: 100.0,
        max_gap: 1e-3,
        ..Default::default()
    };
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &vec![[0.0; 3]; coords.len()],
        &mut state,
        &options,
    )
    .unwrap();
    let operator = ccx_contact::massless_operator(
        &blocks,
        &MasslessPartition::from_boundary(18, &(0..18).collect::<Vec<_>>()),
        &node_dofs(coords.len()),
        &zeros(coords.len()),
        0.0,
    )
    .unwrap();
    assert_eq!(operator.slave_nodes, vec![4, 5]);
    assert_eq!(operator.active, vec![true, false]);
    let n = 18;
    let opts = MasslessOptions {
        dtime: 1.0,
        ..Default::default()
    };
    let result = evaluate_massless_proximal(
        &blocks,
        &diagonal(n, 100.0),
        &diagonal(n, 1.0),
        &MasslessPartition::from_boundary(n, &(0..n).collect::<Vec<_>>()),
        &node_dofs(coords.len()),
        &zeros(n),
        &zeros(n),
        &zeros(n),
        &[],
        &zeros(coords.len()),
        &opts,
    )
    .unwrap();
    assert!(result.lambda[3..].iter().all(|v| v.abs() < 1e-14));
}

/// The proximal projection: normal to R+, tangential to the Coulomb disk
/// `|t| <= mu lambda_n` (`inclusion.f` lines 45-100).
#[test]
fn massless_proximal_projects_to_the_coulomb_disk() {
    let operator = MasslessOperator {
        slave_nodes: vec![0],
        columns: vec![vec![(0, 1.0)], vec![(1, 1.0)], vec![(2, 1.0)]],
        normals: vec![[0.0, 0.0, 1.0]],
        tangents: vec![([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])],
        friction: vec![0.2],
        gaps: vec![0.01],
        active: vec![true],
    };
    let g = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let c = vec![-1.0, -1.0, -1.0];
    let mut lambda = vec![0.0; 3];
    let opts = MasslessOptions {
        dtime: 1.0,
        ..Default::default()
    };
    let result = massless_multipliers(&operator, &g, &c, &mut lambda, &opts).unwrap();
    assert!(result.converged);
    assert!((result.lambda[0] - 1.0).abs() < 1e-9, "{:?}", result.lambda);
    let tangential =
        (result.lambda[1] * result.lambda[1] + result.lambda[2] * result.lambda[2]).sqrt();
    assert!((tangential - 0.2).abs() < 1e-9, "|t| {tangential}");
    // Non-negative normal force, no adhesion.
    assert!(result.lambda[0] >= 0.0);
    // The normal inclusion is exactly satisfied at the active point.
    let gamma_n = g[0] * result.lambda[0] + c[0];
    assert!(gamma_n.abs() < 1e-9, "gamma_n {gamma_n}");
}

/// Stick branch of the Coulomb cone: the tangential component below
/// `mu * lambda_n` is not clipped and the inclusion `G lambda + c = 0`
/// holds in all three local components (the explicit massless tangential
/// constraint is exact stick, no penalty/stick-slope spring).
#[test]
fn massless_proximal_stick_keeps_the_tangential_inclusion_equality() {
    let operator = MasslessOperator {
        slave_nodes: vec![0],
        columns: vec![vec![(0, 1.0)], vec![(1, 1.0)], vec![(2, 1.0)]],
        normals: vec![[0.0, 0.0, 1.0]],
        tangents: vec![([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])],
        friction: vec![0.2],
        gaps: vec![0.01],
        active: vec![true],
    };
    let g = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let c = vec![-1.0, -0.05, 0.0];
    let mut lambda = vec![0.0; 3];
    let result =
        massless_multipliers(&operator, &g, &c, &mut lambda, &MasslessOptions::default()).unwrap();
    assert!(result.converged);
    assert!((result.lambda[0] - 1.0).abs() < 1e-12);
    assert!((result.lambda[1] - 0.05).abs() < 1e-12);
    assert!(result.lambda[2].abs() < 1e-12);
    // Inside the cone: equality in every direction (`G = I`), not
    // clipped to `mu * lambda_n`.
    for (component, (&lam, &cv)) in result.lambda.iter().zip(&c).enumerate() {
        assert!(
            (lam + cv).abs() < 1e-12,
            "component {component}: G lambda + c = {}",
            lam + cv
        );
    }
    // The cone limit is `mu * lambda_n = 0.2`, the stick force is below it.
    assert!(result.lambda[1] < operator.friction[0] * result.lambda[0]);
}

/// One slave node blocked by a support: `c > 0` gives `lambda = 0`
/// (projection on R+).
#[test]
fn massless_proximal_does_not_produce_tension() {
    let operator = MasslessOperator {
        slave_nodes: vec![0],
        columns: vec![vec![(0, 1.0)], vec![(1, 1.0)], vec![(2, 1.0)]],
        normals: vec![[0.0, 0.0, 1.0]],
        tangents: vec![([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])],
        friction: vec![0.0],
        gaps: vec![0.01],
        active: vec![true],
    };
    let g = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let c = vec![0.5, 0.0, 0.0];
    let mut lambda = vec![0.0; 3];
    let result =
        massless_multipliers(&operator, &g, &c, &mut lambda, &MasslessOptions::default()).unwrap();
    assert!(result.lambda[0].abs() < 1e-12);
}

#[test]
fn massless_partition_and_errors() {
    let n = 6;
    let partition = MasslessPartition::from_boundary(n, &[0, 2, 4]);
    assert_eq!(partition.boundary, vec![0, 2, 4]);
    assert_eq!(partition.internal, vec![1, 3, 5]);
    // Empty block list: no slave node -> no W_b.
    let opts = MasslessOptions::default();
    let result = evaluate_massless_proximal(
        &[],
        &diagonal(n, 1.0),
        &diagonal(n, 1.0),
        &partition,
        &node_dofs(2),
        &zeros(n),
        &zeros(n),
        &zeros(n),
        &[],
        &zeros(2),
        &opts,
    );
    assert!(matches!(result, Err(MasslessError::EmptyOperator)));
    // Overlapping/duplicated partition is rejected.
    let bad = MasslessPartition {
        boundary: vec![0, 1],
        internal: vec![1, 2, 3, 4, 5],
    };
    let result = evaluate_massless_proximal(
        &[],
        &diagonal(n, 1.0),
        &diagonal(n, 1.0),
        &bad,
        &node_dofs(2),
        &zeros(n),
        &zeros(n),
        &zeros(n),
        &[],
        &zeros(2),
        &opts,
    );
    assert!(matches!(result, Err(MasslessError::Dimension(_))));
    // Singular K_bb: a zero diagonal in the boundary partition.
    assert!(ccx_contact::DenseBoundarySolve::new(&[1.0, 0.0, 0.0, 0.0], 2).is_err());
}
