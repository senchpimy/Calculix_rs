//! Integration tests of the node-to-face penalty contact.
//!
//! The sign convention is the one of `../src/springforc_n2f.f` and
//! `../doc/CalculiX.tex`: the master normal `n` points out of the master
//! body, `clear = (x_slave - x_projection) . n`, `gap = -clear > 0` in
//! penetration, and the contact force on the slave is `p n`.
//!
//! `contact3_reference_force_at_the_converged_state` reproduces the contact
//! force of `../test/contact3.dat.ref` from its converged displacements.

use ccx_contact::{
    ContactBlock, ContactError, ContactFormulation, ContactOptions, ContactPairDefinition,
    ContactState, MasterSurface, NewtonContactOptions, evaluate, newton_solve_contact,
    surface_face_nodes,
};
use ccx_model::{ElementType, FaceLabel};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Master quad at `z = 0`, nodes `(0,0)`, `(1,0)`, `(1,1)`, `(0,1)`, which is
/// the CalculiX (outward) winding for a normal `+z`.
fn quad_master(slaves: Vec<usize>, friction: Option<f64>) -> ContactPairDefinition {
    ContactPairDefinition {
        slave_nodes: slaves,
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3],
            faces: vec![(vec![0, 1, 2, 3], FaceLabel::S(5))],
        },
        friction,
    }
}

fn quad_coords(n_nodes: usize) -> Vec<[f64; 3]> {
    let mut coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    for i in 4..n_nodes {
        coords.push([0.25 + 0.1 * (i - 4) as f64, 0.5, -0.1]);
    }
    coords
}

fn opts(kn: f64, kt: f64, mu: Option<f64>) -> ContactOptions {
    ContactOptions {
        normal_penalty: kn,
        tangential_penalty: kt,
        friction: mu,
        max_gap: 1e-3,
        smoothing: false,
        exponential: None,
    }
}

fn one_block(blocks: &[ContactBlock]) -> &ContactBlock {
    assert_eq!(blocks.len(), 1);
    &blocks[0]
}

/// Central-difference tangent of the slave residual row for the nodes
/// listed in `block.tangent` (slave first, then the master nodes).
fn fd_slave_row(
    pair: &ContactPairDefinition,
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    options: &ContactOptions,
    block: &ContactBlock,
) -> Vec<(usize, [[f64; 3]; 3])> {
    let eps = 1e-7;
    let mut out = Vec::new();
    for &(node, _) in &block.tangent {
        let mut fd = [[0.0; 3]; 3];
        for c in 0..3 {
            let mut up = u.to_vec();
            let mut um = u.to_vec();
            up[node][c] += eps;
            um[node][c] -= eps;
            let mut sp = ContactState::new(std::slice::from_ref(pair));
            let mut sm = ContactState::new(std::slice::from_ref(pair));
            let rp = evaluate(std::slice::from_ref(pair), coords, &up, &mut sp, options)
                .unwrap()
                .remove(0);
            let rm = evaluate(std::slice::from_ref(pair), coords, &um, &mut sm, options)
                .unwrap()
                .remove(0);
            for i in 0..3 {
                fd[i][c] = (rp.residual[i] - rm.residual[i]) / (2.0 * eps);
            }
        }
        out.push((node, fd));
    }
    out
}

fn assert_tangent_close(analytic: &[(usize, [[f64; 3]; 3])], fd: &[(usize, [[f64; 3]; 3])]) {
    assert_eq!(analytic.len(), fd.len());
    let scale = analytic
        .iter()
        .flat_map(|(_, b)| b.iter().flatten())
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    let tol = 1e-6 * scale + 1e-8;
    for (a, b) in analytic.iter().zip(fd) {
        assert_eq!(a.0, b.0, "node order mismatch");
        for i in 0..3 {
            for c in 0..3 {
                let d = (a.1[i][c] - b.1[i][c]).abs();
                assert!(
                    d <= tol,
                    "tangent mismatch at node {} [{i}][{c}]: analytic {} finite-difference {} (tol {tol})",
                    a.0,
                    a.1[i][c],
                    b.1[i][c]
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Normal contact
// ---------------------------------------------------------------------------

#[test]
fn flat_penetration_gives_force_k_times_gap() {
    let pair = quad_master(vec![4], None);
    let coords = quad_coords(5);
    let u = vec![[0.0; 3]; 5];
    let options = opts(1.0e4, 1.0e4, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    // Slave coordinate is z = -0.1: penetration.
    assert!((b.gap - 0.1).abs() < 1e-14, "gap = {}", b.gap);
    assert!((b.pressure - 1.0e3).abs() < 1e-10);
    assert!((b.residual[0]).abs() < 1e-14);
    assert!((b.residual[1]).abs() < 1e-14);
    assert!((b.residual[2] - 1.0e3).abs() < 1e-10);
    assert_eq!(b.traction, b.residual);
    assert_eq!(b.master_nodes, vec![0, 1, 2, 3]);
    // The tangent of the flat slave block is -k n n^T.
    let slave_block = b.tangent[0].1;
    assert!((slave_block[2][2] + 1.0e4).abs() < 1e-9);
    assert!(slave_block[0][0].abs() < 1e-9);
    assert!(slave_block[1][1].abs() < 1e-9);
}

#[test]
fn no_force_beyond_max_gap_and_no_tension() {
    let pair = quad_master(vec![4], None);
    let coords = quad_coords(5);
    let options = ContactOptions {
        max_gap: 0.05,
        ..opts(1.0e4, 1.0e4, None)
    };
    // Slave just outside the activation band: z = 0.1, gap = -0.1.
    let mut u = vec![[0.0; 3]; 5];
    u[4][2] = 0.2; // z = 0.1
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    assert!((b.gap + 0.1).abs() < 1e-14);
    assert_eq!(b.residual, [0.0; 3]);
    assert_eq!(b.pressure, 0.0);
    assert!(b.tangent.is_empty());
    assert!(!state.pairs[0][0].active);

    // Inside the band but separated: the spring exists, the force is zero.
    let mut u = vec![[0.0; 3]; 5];
    u[4][2] = 0.13; // z = 0.03, gap = -0.03
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    assert!((b.gap + 0.03).abs() < 1e-14);
    assert!(state.pairs[0][0].active);
    assert_eq!(b.traction, [0.0; 3]);
}

#[test]
fn exactly_touching_slave_gets_stiffness_without_force() {
    // `gencontelem_n2f.f` generates a contact spring for `clear <= 0`. At
    // `clear = 0` (`gap = 0`) the force is zero but the stiffness is the full
    // `K * a_p`; this is what removes the old solver's `1e-7` seeding.
    let pair = quad_master(vec![4], None);
    let mut coords = quad_coords(5);
    coords[4][2] = 0.0; // exactly on the master plane
    let options = opts(1.0e4, 5.0e3, None);
    let u = vec![[0.0; 3]; 5];
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    assert_eq!(b.gap, 0.0, "gap at exact touch");
    assert!(state.pairs[0][0].active, "the spring must exist");
    assert_eq!(b.pressure, 0.0, "no force at exact touch");
    assert_eq!(b.residual, [0.0; 3]);
    assert_eq!(b.tangent.len(), 5, "slave + four master rows");
    let slave_block = b.tangent[0].1;
    assert!((slave_block[2][2] + 1.0e4).abs() < 1e-12);
}

#[test]
fn friction_loop_keeps_the_active_branch_history() {
    // Load-unload-reverse cycle of one slave node (`fricloop.inp` pattern):
    // the Coulomb cone is never exceeded, the plastic slip only grows on the
    // slip branch, and returning to zero displacement keeps the history
    // instead of resetting it (`xstate` of `springforc_n2f.f`).
    let pair = quad_master(vec![4], Some(0.3));
    let coords = quad_coords(5);
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let history = [0.0, 0.2, 0.35, 0.2, -0.2, -0.35, 0.0];
    let mut maximum_slip: f64 = 0.0;
    for &ux in &history {
        let mut u = vec![[0.0; 3]; 5];
        u[4] = [ux, 0.0, 0.0];
        let b = evaluate(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state,
            &options,
        )
        .unwrap()
        .remove(0);
        let t = (b.residual[0] * b.residual[0] + b.residual[1] * b.residual[1]).sqrt();
        // Stick or on the cone, never outside.
        assert!(t <= 0.3 * b.pressure + 1e-8, "|t|={t} outside the cone");
        let slip = state.pairs[0][0].slip;
        maximum_slip = maximum_slip.max((slip[0] * slip[0] + slip[1] * slip[1]).sqrt());
    }
    assert!(maximum_slip > 0.1, "the loop must accumulate sliding slip");
    // After the full cycle the state is not reset.
    assert!(state.pairs[0][0].slip.iter().any(|v| v.abs() > 1e-8));
    // The force is zero at zero tangential displacement only if the elastic
    // part is zero, which it is not; it must be inside the cone.
    let t = {
        let mut u = vec![[0.0; 3]; 5];
        u[4] = [0.0, 0.0, 0.0];
        let b = evaluate(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state,
            &options,
        )
        .unwrap()
        .remove(0);
        (b.residual[0] * b.residual[0] + b.residual[1] * b.residual[1]).sqrt()
    };
    assert!(t <= 0.3 * 1.0e3 + 1e-6);
}

#[test]
fn node_to_surface_output_matches_the_print_statistics() {
    // Per-node output needed by `.frd CONTACT` / `*CONTACT PRINT`:
    // `COPEN = -gap`, pressure and force of a flat patch. One slave node
    // penetrating 0.1 with `K a_p = 1e4` carries 1000 N; the block has no
    // representative area (node-to-surface), as documented.
    let pair = quad_master(vec![4], Some(0.3));
    let coords = quad_coords(5);
    let u = vec![[0.0; 3]; 5];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let output = ccx_contact::ContactOutput::from_blocks(&blocks);
    assert_eq!(output.pairs.len(), 1);
    let pair_out = &output.pairs[0];
    assert_eq!(pair_out.points.len(), 1);
    assert_eq!(pair_out.nodes.len(), 1);
    assert_eq!(pair_out.nodes[0].node, 4);
    assert!((pair_out.nodes[0].open + 0.1).abs() < 1e-14);
    assert!((pair_out.nodes[0].pressure - 1.0e3).abs() < 1e-9);
    assert!((pair_out.nodes[0].force[2] - 1.0e3).abs() < 1e-9);
    assert!((pair_out.force[2] - 1.0e3).abs() < 1e-9);
    assert_eq!(
        pair_out.area, 0.0,
        "node-to-surface has no area in the block"
    );
    assert_eq!(pair_out.points[0].pressure, None);
}

#[test]
fn multiple_slaves_on_one_face_are_independent() {
    let pair = quad_master(vec![4, 5, 6], None);
    let coords = quad_coords(7);
    let mut u = vec![[0.0; 3]; 7];
    u[4] = [0.0, 0.0, -0.1]; // penetration 0.2
    u[5] = [0.0, 0.0, 0.05]; // penetration 0.05
    u[6] = [0.0, 0.0, 0.3]; // gap = -0.2: separated
    let options = opts(1.0e4, 1.0e4, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 3);
    assert_eq!(blocks[0].slave, 4);
    assert_eq!(blocks[1].slave, 5);
    assert_eq!(blocks[2].slave, 6);
    assert!((blocks[0].gap - 0.2).abs() < 1e-13);
    assert!((blocks[1].gap - 0.05).abs() < 1e-13);
    assert!((blocks[2].gap + 0.2).abs() < 1e-13);
    assert!((blocks[0].residual[2] - 2.0e3).abs() < 1e-8);
    assert!((blocks[1].residual[2] - 5.0e2).abs() < 1e-8);
    assert_eq!(blocks[2].residual, [0.0; 3]);
    for b in &blocks {
        assert_eq!(b.master_nodes, vec![0, 1, 2, 3]);
    }
}

// ---------------------------------------------------------------------------
// Friction
// ---------------------------------------------------------------------------

#[test]
fn stick_tangential_stiffness() {
    let pair = quad_master(vec![4], Some(0.5));
    let coords = quad_coords(5);
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [1.0e-4, 0.0, 0.0];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    // Pressure 1000, mu*p = 500 > kt*1e-4 = 0.5: stick.
    assert!((b.residual[0] + 0.5).abs() < 1e-12);
    assert!((b.residual[2] - 1.0e3).abs() < 1e-10);
    assert_eq!(state.pairs[0][0].slip, [0.0; 3]);
    // Stick tangent of the slave block: -kt(I - nn^T) - kn nn^T.
    let t = b.tangent[0].1;
    assert!((t[0][0] + 5.0e3).abs() < 1e-9);
    assert!((t[1][1] + 5.0e3).abs() < 1e-9);
    assert!((t[2][2] + 1.0e4).abs() < 1e-9);
    assert!(t[0][2].abs() < 1e-9 && t[2][0].abs() < 1e-9);
    // Symmetric slave block in stick.
    for i in 0..3 {
        for j in 0..3 {
            assert!((t[i][j] - t[j][i]).abs() < 1e-9);
        }
    }
}

#[test]
fn slip_saturates_at_mu_p() {
    let pair = quad_master(vec![4], Some(0.3));
    let coords = quad_coords(5);
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [0.2, 0.05, 0.0];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    let t_norm = (b.residual[0] * b.residual[0] + b.residual[1] * b.residual[1]).sqrt();
    assert!((t_norm - 0.3 * 1.0e3).abs() < 1e-8, "|t| = {t_norm}");
    // The friction force opposes the relative tangential motion.
    assert!(b.residual[0] < 0.0 && b.residual[1] < 0.0);
    let slip = state.pairs[0][0].slip;
    let slip_norm = (slip[0] * slip[0] + slip[1] * slip[1]).sqrt();
    // s_t = (0.2, 0.05), |t|/kt = 300/5000 = 0.06.
    assert!((slip_norm - (0.2_f64.hypot(0.05) - 0.06)).abs() < 1e-10);
    // Slip tangent of the slave block is not symmetric (dp/dU coupling).
    let t = b.tangent[0].1;
    assert!(
        (t[0][2] - t[2][0]).abs() > 1.0,
        "slip tangent should be asymmetric"
    );
}

#[test]
fn tangent_matches_central_differences_in_stick() {
    let pair = quad_master(vec![4], Some(0.5));
    let coords = quad_coords(5);
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [1.0e-4, 2.0e-4, 0.0];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    let fd = fd_slave_row(&pair, &coords, &u, &options, b);
    assert_tangent_close(&b.tangent, &fd);
}

#[test]
fn tangent_matches_central_differences_in_slip() {
    let pair = quad_master(vec![4], Some(0.3));
    let coords = quad_coords(5);
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [0.2, 0.05, 0.0];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    let fd = fd_slave_row(&pair, &coords, &u, &options, b);
    assert_tangent_close(&b.tangent, &fd);
}

#[test]
fn curved_master_tangent_matches_central_differences() {
    // Curved Quad8 master face (mid-side nodes lifted by 0.05 in z).
    let coords: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.05],
        [1.0, 0.5, 0.05],
        [0.5, 1.0, 0.05],
        [0.0, 0.5, 0.05],
        [0.4, 0.6, 0.05], // slave
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![8],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3, 4, 5, 6, 7],
            faces: vec![(vec![0, 1, 2, 3, 4, 5, 6, 7], FaceLabel::S(3))],
        },
        friction: Some(0.5),
    };
    let mut u = vec![[0.0; 3]; 9];
    u[8] = [1.0e-4, -1.0e-4, 0.0];
    let options = opts(1.0e4, 5.0e3, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    // The slave is at z=0.05, the face centre at z=0.1: penetration 0.05.
    assert!(b.gap > 0.03 && b.gap < 0.07, "gap = {}", b.gap);
    let fd = fd_slave_row(&pair, &coords, &u, &options, b);
    assert_tangent_close(&b.tangent, &fd);
}

// ---------------------------------------------------------------------------
// State handling
// ---------------------------------------------------------------------------

#[test]
fn state_updates_are_deterministic_and_idempotent() {
    let pair = quad_master(vec![4, 5], Some(0.3));
    let coords = quad_coords(6);
    let mut u = vec![[0.0; 3]; 6];
    u[4] = [0.2, 0.05, 0.0];
    u[5] = [0.01, 0.0, 0.0];
    let options = opts(1.0e4, 5.0e3, None);

    let mut s1 = ContactState::new(std::slice::from_ref(&pair));
    let b1 = evaluate(std::slice::from_ref(&pair), &coords, &u, &mut s1, &options).unwrap();
    let mut s2 = ContactState::new(std::slice::from_ref(&pair));
    let b2 = evaluate(std::slice::from_ref(&pair), &coords, &u, &mut s2, &options).unwrap();
    assert_eq!(b1, b2);
    assert_eq!(s1, s2);

    // Evaluating again at the same displacement is idempotent (both for the
    // stick and for the slip node).
    let b3 = evaluate(std::slice::from_ref(&pair), &coords, &u, &mut s1, &options).unwrap();
    for (a, c) in b1.iter().zip(&b3) {
        for i in 0..3 {
            assert!((a.residual[i] - c.residual[i]).abs() < 1e-9);
            assert!((a.traction[i] - c.traction[i]).abs() < 1e-9);
        }
        assert!((a.gap - c.gap).abs() < 1e-12);
        assert!((a.pressure - c.pressure).abs() < 1e-9);
    }
    // The tangent is *not* compared here: the consistent tangent of the
    // radial return depends on the stored sliding history (`s_t^p`), so the
    // first evaluation from a zeroed state and a re-evaluation at the same
    // displacement (now on the Coulomb cone) legitimately differ. The
    // residual and the state are idempotent.
    for (a, c) in s1.pairs[0].iter().zip(&s2.pairs[0]) {
        for i in 0..3 {
            assert!((a.slip[i] - c.slip[i]).abs() < 1e-12);
        }
        assert!((a.pressure - c.pressure).abs() < 1e-9);
    }

    // A new state forgets the sliding history.
    let mut s3 = ContactState::new(std::slice::from_ref(&pair));
    let _ = evaluate(std::slice::from_ref(&pair), &coords, &u, &mut s3, &options).unwrap();
    assert_eq!(s3.pairs[0][0].slip, s2.pairs[0][0].slip);
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn error_cases() {
    let coords = quad_coords(5);
    let u = vec![[0.0; 3]; 5];

    let empty = ContactPairDefinition {
        slave_nodes: vec![4],
        master: MasterSurface {
            nodes: vec![],
            faces: vec![],
        },
        friction: None,
    };
    let mut st = ContactState::new(std::slice::from_ref(&empty));
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&empty),
            &coords,
            &u,
            &mut st,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::EmptySurface { pair: 0 })
    ));

    // 5-node face.
    let bad = ContactPairDefinition {
        slave_nodes: vec![4],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3],
            faces: vec![(vec![0, 1, 2, 3, 4], FaceLabel::S(1))],
        },
        friction: None,
    };
    let mut st = ContactState::new(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut st,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::UnsupportedFace {
            pair: 0,
            face: 0,
            nodes: 5
        })
    ));

    // Out-of-range master node.
    let bad = ContactPairDefinition {
        slave_nodes: vec![4],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3],
            faces: vec![(vec![0, 1, 2, 9], FaceLabel::S(1))],
        },
        friction: None,
    };
    let mut st = ContactState::new(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut st,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::NodeOutOfRange { node: 9, .. })
    ));

    // Penalties.
    let pair = quad_master(vec![4], None);
    let mut state2 = ContactState::new(std::slice::from_ref(&pair));
    for bad_kn in [0.0, -1.0, f64::NAN] {
        let o = ContactOptions {
            normal_penalty: bad_kn,
            ..opts(1.0, 1.0, None)
        };
        assert!(matches!(
            evaluate(std::slice::from_ref(&pair), &coords, &u, &mut state2, &o),
            Err(ContactError::InvalidPenalty(_))
        ));
    }
    let o = ContactOptions {
        tangential_penalty: 0.0,
        ..opts(1.0, 1.0, None)
    };
    assert!(matches!(
        evaluate(std::slice::from_ref(&pair), &coords, &u, &mut state2, &o),
        Err(ContactError::InvalidTangentialPenalty(_))
    ));
    let o = ContactOptions {
        max_gap: -1.0,
        ..opts(1.0, 1.0, None)
    };
    assert!(matches!(
        evaluate(std::slice::from_ref(&pair), &coords, &u, &mut state2, &o),
        Err(ContactError::InvalidMaxGap(_))
    ));
    let o = ContactOptions {
        friction: Some(f64::NAN),
        ..opts(1.0, 1.0, None)
    };
    assert!(matches!(
        evaluate(std::slice::from_ref(&pair), &coords, &u, &mut state2, &o),
        Err(ContactError::InvalidFriction(_))
    ));

    // NaN geometry / displacement.
    let mut bad_coords = coords.clone();
    bad_coords[4][0] = f64::NAN;
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&pair),
            &bad_coords,
            &u,
            &mut state2,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::NonFinite {
            what: "coordinate",
            ..
        })
    ));
    let mut bad_u = u.clone();
    bad_u[0][2] = f64::INFINITY;
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&pair),
            &coords,
            &bad_u,
            &mut state2,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::NonFinite {
            what: "displacement",
            ..
        })
    ));

    // Wrong state dimensions.
    let mut empty_state = ContactState::default();
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut empty_state,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::StateMismatch { pair: 0, .. })
    ));

    // Degenerate (collapsed) master face.
    let deg = ContactPairDefinition {
        slave_nodes: vec![4],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3],
            faces: vec![(vec![0, 0, 0, 0], FaceLabel::S(1))],
        },
        friction: None,
    };
    let mut st = ContactState::new(std::slice::from_ref(&deg));
    assert!(matches!(
        evaluate(
            std::slice::from_ref(&deg),
            &coords,
            &u,
            &mut st,
            &opts(1.0, 1.0, None)
        ),
        Err(ContactError::DegenerateFace {
            pair: 0,
            face: 0,
            ..
        })
    ));

    // Unsupported formulations.
    assert!(ContactFormulation::NodeToSurface.validate().is_ok());
    for f in [
        ContactFormulation::SurfaceToSurface,
        ContactFormulation::Mortar,
        ContactFormulation::Massless,
        ContactFormulation::Tied,
    ] {
        assert!(matches!(f.validate(), Err(ContactError::Unsupported(_))));
    }
}

#[test]
fn surface_face_nodes_matches_the_calculix_tables() {
    // C3D8 face S5 = nodes 3,4,8,7 (1-based) of `ifaceq`.
    assert_eq!(
        surface_face_nodes(&ElementType::C3D8, FaceLabel::S(5)).unwrap(),
        vec![2, 3, 7, 6]
    );
    // S1 = 4,3,2,1.
    assert_eq!(
        surface_face_nodes(&ElementType::C3D8, FaceLabel::S(1)).unwrap(),
        vec![3, 2, 1, 0]
    );
    // C3D10 face S1 = 1,3,2,7,6,5.
    assert_eq!(
        surface_face_nodes(&ElementType::C3D10, FaceLabel::S(1)).unwrap(),
        vec![0, 2, 1, 6, 5, 4]
    );
    assert!(surface_face_nodes(&ElementType::C3D8, FaceLabel::S(7)).is_err());
    // Axisymmetric elements expose the same plane edge labels (`P1..P4`).
    // CalculiX expands them to 3D before contact (`gen3d*.f`); the crate
    // resolves the label and reports the 2-node edge as an unsupported face
    // downstream instead of an invalid label.
    assert_eq!(
        surface_face_nodes(&ElementType::CAX4, FaceLabel::P(2)).unwrap(),
        vec![1, 2]
    );
    assert_eq!(
        surface_face_nodes(&ElementType::CAX8, FaceLabel::P(4)).unwrap(),
        vec![3, 0, 7]
    );
    assert_eq!(
        surface_face_nodes(&ElementType::CAX6, FaceLabel::S(3)).unwrap(),
        vec![2, 0, 5]
    );
}

// ---------------------------------------------------------------------------
// Newton loop
// ---------------------------------------------------------------------------

#[test]
fn newton_solves_a_constant_stiffness_system_with_contact() {
    // One free node above a rigid master quad; a vertical spring of
    // stiffness 1000 N/m and a vertical load of -1 N. The initial gap is
    // 0.002, the normal penalty is 1000 N/m.
    //
    // Equilibrium: 1000 u = -1 - 1000 (0.002 + u)  =>  u = -0.0015,
    // gap = 0.0005, contact force 0.5 N, elastic force -1.5 N.
    let pair = quad_master(vec![4], None);
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.5, 0.002],
    ];
    let ndof = 15;
    let mut k = vec![0.0; ndof * ndof];
    // Large lateral stiffness to regularise x/y of the slave node.
    for i in [0usize, 1] {
        k[(3 * 4 + i) * ndof + 3 * 4 + i] = 1.0e6;
    }
    k[(3 * 4 + 2) * ndof + 3 * 4 + 2] = 1000.0;
    let mut f = vec![0.0; ndof];
    f[3 * 4 + 2] = -10.0;
    let fixed: Vec<bool> = (0..ndof).map(|i| i <= 13).collect();
    let options = opts(1000.0, 1000.0, None);
    let solution = newton_solve_contact(
        &k,
        &f,
        &fixed,
        &coords,
        std::slice::from_ref(&pair),
        &options,
        &NewtonContactOptions::default(),
    )
    .unwrap();
    assert!(
        (solution[3 * 4 + 2] + 0.006).abs() < 1e-10,
        "u_z = {}",
        solution[3 * 4 + 2]
    );
    for &dof in [0usize, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13].iter() {
        assert_eq!(solution[dof], 0.0);
    }

    // Unsupported: free master nodes.
    let all_free = vec![false; ndof];
    assert!(matches!(
        newton_solve_contact(
            &k,
            &f,
            &all_free,
            &coords,
            std::slice::from_ref(&pair),
            &options,
            &NewtonContactOptions::default()
        ),
        Err(ContactError::Unsupported(_))
    ));
}

// ---------------------------------------------------------------------------
// Reference deck
// ---------------------------------------------------------------------------

#[test]
fn contact3_reference_force_at_the_converged_state() {
    // `../test/contact3.inp`: two cubes, node-to-surface contact with
    // `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR / 1.E7, 3.`
    // (`K = 1e7`, `sigma_inf = 3`), master `Emast, S5` (the z = 1 face of
    // the first cube) and slave `Nslav = {10}`.
    //
    // `../test/contact3.dat.ref`, step 1, increment 1: node 10 moves
    // uz = +1.997221e-2 (from z = 0.98) and the master nodes 3,4,8,7 move
    // uz = -1.414996e-5 (from z = 1). The remaining overclosure is
    // d = 1.364004e-5. In the reference the contact force balances the four
    // `*CLOAD` values of -1 N, i.e. 4 N in +z.
    //
    // Node 10 is a corner of three external faces of the second cube
    // (the 0.2 x 0.2 bottom face and two side faces), and `tiefaccont.f`
    // assigns 1/4 of every face area to a corner node:
    // a_p = 3 * 0.04 / 4 = 0.03 m^2. The contract's `normal_penalty` is
    // K * a_p = 3e5 N/m.
    let coords = vec![
        [1.0, 0.0, 1.0],       // 3
        [1.0, 1.0, 1.0],       // 4
        [0.0, 1.0, 1.0],       // 8
        [0.0, 0.0, 1.0],       // 7
        [0.641421, 0.5, 0.98], // 10 (slave)
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![4],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3],
            faces: vec![(vec![0, 1, 2, 3], FaceLabel::S(5))],
        },
        friction: None,
    };
    let mut u = vec![[0.0; 3]; 5];
    for node in u.iter_mut().take(4) {
        node[2] = -1.414996e-5;
    }
    u[4][2] = 1.997221e-2;
    let a_p = 3.0 * 0.04 / 4.0;
    let k = 1.0e7;
    let options = ContactOptions {
        normal_penalty: k * a_p,
        tangential_penalty: k * a_p,
        friction: None,
        max_gap: 1e-3,
        smoothing: false,
        exponential: None,
    };
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    let d = 1.364004e-5;
    assert!((b.gap - d).abs() < 1e-12, "gap = {}", b.gap);
    assert!(
        b.residual[2] > 0.0,
        "the contact force must push the slave up"
    );
    assert_eq!(b.residual[0], 0.0);
    assert_eq!(b.residual[1], 0.0);
    let force_ideal = b.residual[2];
    assert!((force_ideal - k * a_p * d).abs() < 1e-9);
    // The ideal bilinear penalty law is 2.3 % above the 4 N of the deck.
    assert!(
        (force_ideal - 4.0).abs() / 4.0 < 0.03,
        "ideal penalty force = {force_ideal} N (reference 4 N)"
    );
    // CalculiX's arctan-smoothed linear law (eq. prescleareq) with the deck's
    // sigma_inf = 3 Pa reproduces the reference force to better than 0.1 %;
    // this is the documented reason for the 2.3 % difference above.
    let eps = 3.0 * std::f64::consts::PI / k;
    let bracket = 0.5 + (d / eps).atan() / std::f64::consts::PI;
    let force_ccx = k * a_p * d * bracket;
    assert!(
        (force_ccx - 4.0).abs() / 4.0 < 0.001,
        "smoothed CCX force = {force_ccx} N"
    );
    // `smoothing = true` uses eps = 1e-3 * max_gap instead of sigma_inf; it
    // lies between the ideal and the deck value only if max_gap is chosen
    // accordingly, which is documented as a port-level choice.
    let smooth = ContactOptions {
        smoothing: true,
        max_gap: 1e-3,
        ..options
    };
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let bb = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &smooth,
    )
    .unwrap()
    .remove(0);
    assert!(bb.residual[2] < force_ideal);
    assert!(bb.residual[2] > 0.0);
}

#[test]
fn triangle_master_tangent_matches_central_differences() {
    // Curved Tri6 master face (mid-side nodes lifted by 0.05 in z).
    let coords: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.05],
        [0.5, 0.5, 0.05],
        [0.0, 0.5, 0.05],
        [0.3, 0.3, -0.02], // slave, below the curved face
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![6],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3, 4, 5],
            faces: vec![(vec![0, 1, 2, 3, 4, 5], FaceLabel::S(1))],
        },
        friction: Some(0.4),
    };
    let mut u = vec![[0.0; 3]; 7];
    u[6] = [2.0e-4, -1.0e-4, 0.0];
    let options = opts(2.0e4, 1.0e4, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    assert!(b.gap > 0.0, "gap = {}", b.gap);
    let fd = fd_slave_row(&pair, &coords, &u, &options, b);
    assert_tangent_close(&b.tangent, &fd);
}

#[test]
fn nearest_of_several_master_faces_is_selected() {
    // Two adjacent quads in the z=0 plane: A = x in [0,1], B = x in [1,2].
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.1, 0.5, -0.05], // slave (near B)
        [0.9, 0.5, -0.05], // slave (near A)
    ];
    let pair = ContactPairDefinition {
        slave_nodes: vec![6, 7],
        master: MasterSurface {
            nodes: vec![0, 1, 2, 3, 4, 5],
            faces: vec![
                (vec![0, 1, 2, 3], FaceLabel::S(1)),
                (vec![1, 4, 5, 2], FaceLabel::S(2)),
            ],
        },
        friction: None,
    };
    let u = vec![[0.0; 3]; 8];
    let options = opts(1.0e4, 1.0e4, None);
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 2);
    assert_eq!(blocks[0].master_nodes, vec![1, 4, 5, 2]);
    assert_eq!(blocks[1].master_nodes, vec![0, 1, 2, 3]);
    // Both are in contact (same normal and penetration).
    for b in &blocks {
        assert!((b.gap - 0.05).abs() < 1e-13);
        assert!((b.residual[2] - 500.0).abs() < 1e-9);
    }
}

#[test]
fn tangent_matches_central_differences_with_smoothing() {
    // The arctan pressure law of CalculiX; the tangent uses its derivative
    // dp/d(gap) = K [1/2 + atan(t)/pi + t/(pi(1+t^2))], t = gap/eps.
    let pair = quad_master(vec![4], Some(0.5));
    let coords = quad_coords(5);
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [1.0e-4, 2.0e-4, 0.0];
    let options = ContactOptions {
        smoothing: true,
        max_gap: 1e-2,
        ..opts(1.0e4, 5.0e3, None)
    };
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    let blocks = evaluate(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let b = one_block(&blocks);
    assert!(b.pressure > 0.0 && b.pressure < 1.0e4 * b.gap);
    let fd = fd_slave_row(&pair, &coords, &u, &options, b);
    assert_tangent_close(&b.tangent, &fd);
}

#[test]
fn newton_solves_a_stick_friction_problem() {
    // Slave node initially 0.001 below the master face, three springs of
    // 1000 N/m, vertical load -0.5 N and lateral load +0.2 N, mu = 0.5.
    //
    // Vertical: 1000 uz = -0.5 + 1000 (0.001 - uz)  =>  uz = 2.5e-4,
    // contact force 0.75 N, mu p = 0.375 N > kt ux = 0.1 N (stick).
    // Lateral:  1000 ux = 0.2 - 1000 ux  =>  ux = 1e-4.
    let pair = quad_master(vec![4], Some(0.5));
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.5, -0.001],
    ];
    let ndof = 15;
    let mut k = vec![0.0; ndof * ndof];
    for i in 0..3 {
        k[(12 + i) * ndof + 12 + i] = 1000.0;
    }
    let mut f = vec![0.0; ndof];
    f[12] = 0.2;
    f[14] = -0.5;
    let fixed: Vec<bool> = (0..ndof).map(|i| i < 12).collect();
    let options = ContactOptions {
        normal_penalty: 1000.0,
        tangential_penalty: 1000.0,
        friction: Some(0.5),
        max_gap: 1e-3,
        smoothing: false,
        exponential: None,
    };
    let solution = newton_solve_contact(
        &k,
        &f,
        &fixed,
        &coords,
        std::slice::from_ref(&pair),
        &options,
        &NewtonContactOptions {
            tolerance: 1e-12,
            max_iterations: 100,
        },
    )
    .unwrap();
    assert!(
        (solution[12] - 1.0e-4).abs() < 1e-10,
        "ux = {}",
        solution[12]
    );
    assert!(
        (solution[14] - 2.5e-4).abs() < 1e-10,
        "uz = {}",
        solution[14]
    );
}

#[test]
fn newton_reports_a_singular_system() {
    let pair = quad_master(vec![4], None);
    let coords = quad_coords(5);
    let ndof = 15;
    let k = vec![0.0; ndof * ndof];
    let mut f = vec![0.0; ndof];
    f[14] = -1.0;
    let fixed: Vec<bool> = (0..ndof).map(|i| i < 12).collect();
    let options = opts(1000.0, 1000.0, None);
    let err = newton_solve_contact(
        &k,
        &f,
        &fixed,
        &coords,
        std::slice::from_ref(&pair),
        &options,
        &NewtonContactOptions::default(),
    )
    .unwrap_err();
    assert!(matches!(err, ContactError::SingularSystem { iteration: 0 }));
}

#[test]
fn contact_state_snapshot_roundtrips_the_per_increment_history() {
    // The dynamic driver stores this value next to each increment.
    let pair = quad_master(vec![4], Some(0.3));
    let options = opts(1000.0, 500.0, Some(0.3));
    let mut u = vec![[0.0; 3]; 5];
    u[4] = [0.2, 0.0, 0.0];
    let mut state = ContactState::new(std::slice::from_ref(&pair));
    evaluate(
        std::slice::from_ref(&pair),
        &quad_coords(5),
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    state.pairs[0][0].normal_velocity = -0.25;
    state.pairs[0][0].tangential_velocity = [0.5, 0.0, 0.0];
    let snapshot = state.snapshot();
    let mut restored = ContactState::new(std::slice::from_ref(&pair));
    restored.restore(&snapshot).unwrap();
    assert_eq!(restored.snapshot(), snapshot);
    assert_eq!(restored.pairs[0][0].pressure, state.pairs[0][0].pressure);
    assert_eq!(restored.pairs[0][0].slip, state.pairs[0][0].slip);
    assert_eq!(restored.pairs[0][0].normal_velocity, -0.25);
    // Wrong dimensions are rejected, not silently truncated.
    let mut wrong = ContactState::new(&[quad_master(vec![4, 4], None)]);
    assert!(matches!(
        wrong.restore(&snapshot),
        Err(crate::ContactError::StateMismatch { .. })
    ));
}
