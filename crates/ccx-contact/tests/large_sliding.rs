//! Integration tests of large sliding (`update_pairing`,
//! `evaluate_face_to_face_deformed`), self contact (`self_contact_pairs`) and
//! `*ADJUST` on the deformed geometry.
//!
//! Conventions as in the crate: `gap > 0` is penetration, the master normal
//! points out of the master body, the contact force on the slave is `p n - t`.

use ccx_contact::{
    ContactBlock, ContactError, ContactState, FaceContactOptions, FaceContactPair,
    LargeSlidingOptions, MasterSurface, adjust_initial_gap_deformed,
    evaluate_face_to_face_deformed, self_contact_pairs, update_pairing,
};
use ccx_model::FaceLabel;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn grid(nx: usize, ny: usize, x0: f64, x1: f64, y0: f64, y1: f64, z: f64) -> Vec<[f64; 3]> {
    let mut out = Vec::with_capacity((nx + 1) * (ny + 1));
    for iy in 0..=ny {
        for ix in 0..=nx {
            let x = x0 + (x1 - x0) * ix as f64 / nx as f64;
            let y = y0 + (y1 - y0) * iy as f64 / ny as f64;
            out.push([x, y, z]);
        }
    }
    out
}

fn grid_faces(nx: usize, ny: usize) -> Vec<(Vec<usize>, FaceLabel)> {
    let mut faces = Vec::new();
    for iy in 0..ny {
        for ix in 0..nx {
            let n = |ix: usize, iy: usize| iy * (nx + 1) + ix;
            faces.push((
                vec![n(ix, iy), n(ix + 1, iy), n(ix + 1, iy + 1), n(ix, iy + 1)],
                FaceLabel::S(1),
            ));
        }
    }
    faces
}

fn surface(nodes: Vec<usize>, faces: Vec<(Vec<usize>, FaceLabel)>) -> MasterSurface {
    MasterSurface { nodes, faces }
}

/// Master block `[-0.5,1.5]^2` at `z = 0` (4x4 quads) and a slave quad
/// `[0,1]^2` at `z = -gap`.
fn flat_block(gap: f64) -> (FaceContactPair, Vec<[f64; 3]>) {
    let mut coords = grid(4, 4, -0.5, 1.5, -0.5, 1.5, 0.0);
    let base = coords.len();
    for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
        coords.push([x, y, -gap]);
    }
    let slave_nodes = (base..base + 4).collect();
    let slave = surface(
        slave_nodes,
        vec![(vec![base, base + 1, base + 2, base + 3], FaceLabel::S(1))],
    );
    let master = surface((0..25).collect(), grid_faces(4, 4));
    (
        FaceContactPair {
            slave,
            master,
            friction: None,
        },
        coords,
    )
}

fn zero_u(n: usize) -> Vec<[f64; 3]> {
    vec![[0.0; 3]; n]
}

fn opts(kn: f64, kt: f64) -> FaceContactOptions {
    FaceContactOptions {
        normal_penalty: kn,
        tangential_penalty: kt,
        ..Default::default()
    }
}

fn slave_force(blocks: &[ContactBlock], slave_nodes: &[usize]) -> [f64; 3] {
    let mut f = [0.0; 3];
    for b in blocks {
        for &(node, value) in &b.node_forces {
            if slave_nodes.contains(&node) {
                for i in 0..3 {
                    f[i] += value[i];
                }
            }
        }
    }
    f
}

fn tangential_norm(f: [f64; 3]) -> f64 {
    (f[0] * f[0] + f[1] * f[1]).sqrt()
}

/// Rigid rotation about the y axis: `u = R x - x`.
fn rotate_y(coords: &[[f64; 3]], angle: f64) -> Vec<[f64; 3]> {
    let (s, c) = angle.sin_cos();
    coords
        .iter()
        .map(|p| {
            let x = c * p[0] + s * p[2];
            let z = -s * p[0] + c * p[2];
            [x - p[0], 0.0, z - p[2]]
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Large sliding
// ---------------------------------------------------------------------------

#[test]
fn large_sliding_has_no_gap_drift_under_rigid_motion() {
    let h = 0.01;
    let (pair, coords) = flat_block(h);
    let options = opts(1.0e4, 1.0e5);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let mut worst_deformed = 0.0_f64;
    let mut worst_reference = 0.0_f64;
    for step in 1..=50 {
        let angle = 0.01 * step as f64;
        let u = rotate_y(&coords, angle);
        let blocks = evaluate_face_to_face_deformed(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state,
            &options,
        )
        .unwrap();
        assert_eq!(blocks.len(), 4, "step {step}");
        for b in &blocks {
            worst_deformed = worst_deformed.max((b.gap - h).abs());
        }
        // The reference-configuration pairing freezes the master normal on
        // the flat geometry, so the gap must shrink by cos(angle).
        let mut state_ref = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
        let blocks_ref = ccx_contact::evaluate_face_to_face(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state_ref,
            &options,
        )
        .unwrap();
        for b in &blocks_ref {
            worst_reference = worst_reference.max((b.gap - h).abs());
        }
    }
    assert!(
        worst_deformed < 1e-12,
        "deformed gap drifts by {worst_deformed:e}"
    );
    assert!(
        worst_reference > 1e-4,
        "the reference pairing must drift (got {worst_reference:e})"
    );
    assert!(
        worst_deformed < 1.0e-6 * worst_reference,
        "deformed drift {worst_deformed:e} vs reference {worst_reference:e}"
    );
}

#[test]
fn large_sliding_tangential_force_is_stable_and_gap_constant() {
    let h = 0.01;
    let (mut pair, coords) = flat_block(h);
    let mu = 0.3;
    pair.friction = Some(mu);
    let kn = 1.0e4;
    let options = opts(kn, 1.0e5);
    let normal = kn * h * 1.0; // K * gap * total slave area
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let mut previous_tangential = 0.0;
    for step in 1..=40 {
        let mut u = zero_u(coords.len());
        for &node in &pair.slave.nodes {
            u[node][0] = 0.01 * step as f64;
        }
        let blocks = evaluate_face_to_face_deformed(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state,
            &options,
        )
        .unwrap();
        assert_eq!(blocks.len(), 4);
        let mut normal_force = 0.0;
        for b in &blocks {
            assert!((b.gap - h).abs() < 1e-13, "gap drift at step {step}");
            normal_force += b.pressure;
        }
        assert!((normal_force - normal).abs() < 1e-9);
        let f = slave_force(&blocks, &pair.slave.nodes);
        assert!((f[2] - normal).abs() < 1e-8);
        let t = tangential_norm(f);
        // The Coulomb cone is reached from the first increment (large total
        // slide), so the tangential force is mu*p and does not change.
        assert!((t - mu * normal).abs() < 1e-8, "t = {t} at step {step}");
        previous_tangential = t;
    }
    assert!((previous_tangential - mu * normal).abs() < 1e-8);
}

#[test]
fn update_pairing_moves_paired_faces_to_the_front() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let before = evaluate_face_to_face_deformed(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let before_force = slave_force(&before, &pair.slave.nodes);

    let mut pairs = vec![pair.clone()];
    let sliding = LargeSlidingOptions {
        update_normals: true,
        ..Default::default()
    };
    update_pairing(&mut pairs, &coords, &u, &sliding).unwrap();
    let updated = &pairs[0];
    // Nothing is dropped: the node sets are unchanged (the contact state
    // layout survives) and all faces remain available for later increments.
    assert_eq!(updated.slave.faces.len(), 1);
    assert_eq!(updated.slave.nodes, pair.slave.nodes);
    assert_eq!(updated.master.nodes, pair.master.nodes);
    assert_eq!(updated.master.faces.len(), pair.master.faces.len());
    // The four slave Gauss points (0.2113 and 0.7887 in x and y) project
    // into the four central master cells of the 4x4 grid over
    // [-0.5,1.5]^2: faces 5, 6, 9, 10 (ix = 1,2; iy = 1,2), moved to the
    // front in their original relative order.
    let central: Vec<Vec<usize>> = [5, 6, 9, 10]
        .iter()
        .map(|&i| pair.master.faces[i].0.clone())
        .collect();
    let front: Vec<Vec<usize>> = updated.master.faces[..4]
        .iter()
        .map(|(nodes, _)| nodes.clone())
        .collect();
    assert_eq!(front, central);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(updated));
    let after = evaluate_face_to_face_deformed(
        std::slice::from_ref(updated),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let after_force = slave_force(&after, &updated.slave.nodes);
    for i in 0..3 {
        assert!((before_force[i] - after_force[i]).abs() < 1e-9);
    }

    // No face is lost: after sliding by 0.5 the slave sits over different
    // master faces and the reordered pair still reproduces the contact of the
    // untouched pair.
    let mut u2 = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u2[node][0] = 0.5;
    }
    update_pairing(
        &mut pairs,
        &coords,
        &u2,
        &LargeSlidingOptions {
            update_normals: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(pairs[0].master.faces.len(), pair.master.faces.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let untouched = evaluate_face_to_face_deformed(
        std::slice::from_ref(&pair),
        &coords,
        &u2,
        &mut state,
        &options,
    )
    .unwrap();
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pairs[0]));
    let reordered = evaluate_face_to_face_deformed(
        std::slice::from_ref(&pairs[0]),
        &coords,
        &u2,
        &mut state,
        &options,
    )
    .unwrap();
    let f0 = slave_force(&untouched, &pair.slave.nodes);
    let f1 = slave_force(&reordered, &pairs[0].slave.nodes);
    for i in 0..3 {
        assert!((f0[i] - f1[i]).abs() < 1e-9);
    }

    // Frozen pairing (small sliding): the face order is untouched.
    let mut frozen = vec![pair.clone()];
    let sliding = LargeSlidingOptions {
        update_normals: false,
        ..Default::default()
    };
    update_pairing(&mut frozen, &coords, &u, &sliding).unwrap();
    assert_eq!(frozen[0].master.faces, pair.master.faces);

    // Determinism: two calls give identical face orders.
    let mut once = vec![pair.clone()];
    update_pairing(
        &mut once,
        &coords,
        &u,
        &LargeSlidingOptions {
            update_normals: true,
            ..Default::default()
        },
    )
    .unwrap();
    let mut again = vec![pair.clone()];
    update_pairing(
        &mut again,
        &coords,
        &u,
        &LargeSlidingOptions {
            update_normals: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(again[0].master.faces, once[0].master.faces);
}

#[test]
fn large_sliding_error_cases() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let mut pairs = vec![pair];
    let bad = LargeSlidingOptions {
        max_slip_increment: f64::NAN,
        ..Default::default()
    };
    assert!(matches!(
        update_pairing(&mut pairs, &coords, &u, &bad),
        Err(ContactError::InvalidMaxSlipIncrement(_))
    ));
    let bad = LargeSlidingOptions {
        bucket_size: -1.0,
        ..Default::default()
    };
    assert!(matches!(
        update_pairing(&mut pairs, &coords, &u, &bad),
        Err(ContactError::InvalidBucketSize(_))
    ));
    let short = vec![[0.0; 3]; 2];
    assert!(matches!(
        update_pairing(&mut pairs, &coords, &short, &LargeSlidingOptions::default()),
        Err(ContactError::SizeMismatch { .. })
    ));
    let mut bad_coords = coords.clone();
    bad_coords[0][0] = f64::INFINITY;
    assert!(matches!(
        update_pairing(&mut pairs, &bad_coords, &u, &LargeSlidingOptions::default()),
        Err(ContactError::NonFinite { .. })
    ));
}

// ---------------------------------------------------------------------------
// Self contact
// ---------------------------------------------------------------------------

/// Folded strip with consistent winding: the top row's outward normal
/// points `-z` and the bottom row's `+z`, i.e. both point into the gap of
/// the fold. The rows share the fold column `x = 0`. Four quads per row;
/// with `bottom_z > top_z` the rows overlap and the bottom faces 1 and 2
/// penetrate the top faces 1 and 2 (bottom face 0 and top face 0 share the
/// fold nodes and are skipped as adjacent).
fn folded_strip(top_z: f64, bottom_z: f64) -> (MasterSurface, Vec<[f64; 3]>) {
    let mut coords = Vec::new();
    // Top row T[ix][iy], node 2*ix+iy.
    for ix in 0..=3 {
        for iy in 0..=1 {
            coords.push([ix as f64, iy as f64, top_z]);
        }
    }
    // Bottom row B[ix][iy] for ix >= 1 (ix = 0 uses the fold nodes T[0][*]).
    for ix in 1..=3 {
        for iy in 0..=1 {
            coords.push([ix as f64, iy as f64, bottom_z]);
        }
    }
    let t = |ix: usize, iy: usize| 2 * ix + iy;
    let b = |ix: usize, iy: usize| {
        if ix == 0 {
            t(0, iy)
        } else {
            8 + 2 * (ix - 1) + iy
        }
    };
    let mut faces = Vec::new();
    // Top faces: clockwise seen from +z, i.e. normal -z.
    for ix in 0..3 {
        faces.push((
            vec![t(ix, 0), t(ix, 1), t(ix + 1, 1), t(ix + 1, 0)],
            FaceLabel::S(1),
        ));
    }
    // Bottom faces: counter-clockwise seen from +z, i.e. normal +z.
    for ix in 0..3 {
        faces.push((
            vec![b(ix, 0), b(ix + 1, 0), b(ix + 1, 1), b(ix, 1)],
            FaceLabel::S(2),
        ));
    }
    let nodes = (0..coords.len()).collect();
    (surface(nodes, faces), coords)
}

fn canonical_pairs(pairs: &[FaceContactPair]) -> Vec<(Vec<usize>, Vec<usize>)> {
    let key = |v: &[usize]| {
        let mut v = v.to_vec();
        v.sort_unstable();
        v
    };
    let mut out: Vec<(Vec<usize>, Vec<usize>)> = pairs
        .iter()
        .map(|p| {
            let a = key(&p.slave.faces[0].0);
            let b = key(&p.master.faces[0].0);
            if a <= b { (a, b) } else { (b, a) }
        })
        .collect();
    out.sort_unstable();
    out
}

#[test]
fn self_contact_of_a_folded_strip_is_symmetric_and_duplicate_free() {
    let (surface, coords) = folded_strip(0.0, 0.005);
    let opts = LargeSlidingOptions {
        self_contact: true,
        ..Default::default()
    };
    let pairs = self_contact_pairs(&surface, &coords, &opts).unwrap();
    assert_eq!(pairs.len(), 2, "expected the two overlapping face pairs");
    let mut found: Vec<(usize, usize)> = pairs
        .iter()
        .map(|p| {
            let s = surface
                .faces
                .iter()
                .position(|(n, _)| *n == p.slave.faces[0].0)
                .unwrap();
            let m = surface
                .faces
                .iter()
                .position(|(n, _)| *n == p.master.faces[0].0)
                .unwrap();
            (s.min(m), s.max(m))
        })
        .collect();
    found.sort_unstable();
    assert_eq!(found, vec![(1, 4), (2, 5)]);
    // No duplicates (also in canonical node-set form).
    let canonical = canonical_pairs(&pairs);
    let mut dedup = canonical.clone();
    dedup.dedup();
    assert_eq!(canonical.len(), dedup.len());
    // Adjacent faces (sharing the fold nodes) never appear.
    for p in &pairs {
        let s = &p.slave.faces[0].0;
        let m = &p.master.faces[0].0;
        assert!(!s.iter().any(|n| m.contains(n)));
    }
    // The slave and master surfaces contain exactly the face nodes.
    for p in &pairs {
        assert_eq!(p.slave.nodes, p.slave.faces[0].0);
        assert_eq!(p.master.nodes, p.master.faces[0].0);
    }

    // Mirror through z = 0 and reverse the windings, as a mirrored mesh
    // with consistent orientation would: the same unordered face pairs.
    let (mut mirrored_surface, _) = folded_strip(0.0, 0.005);
    for (nodes, _) in &mut mirrored_surface.faces {
        nodes.reverse();
    }
    let mut mirrored = coords.clone();
    for p in &mut mirrored {
        p[2] = -p[2];
    }
    let mirrored_pairs = self_contact_pairs(&mirrored_surface, &mirrored, &opts).unwrap();
    assert_eq!(canonical_pairs(&mirrored_pairs), canonical);

    // Determinism and independence of the bucket size.
    for bucket in [0.0, 0.01, 1.0] {
        let options = LargeSlidingOptions {
            self_contact: true,
            bucket_size: bucket,
            ..Default::default()
        };
        let again = self_contact_pairs(&surface, &coords, &options).unwrap();
        assert_eq!(canonical_pairs(&again), canonical, "bucket {bucket}");
    }
    // Repeated calls are bit-identical.
    assert_eq!(self_contact_pairs(&surface, &coords, &opts).unwrap(), pairs);

    // Disabled self contact: no pairs.
    assert!(
        self_contact_pairs(&surface, &coords, &LargeSlidingOptions::default())
            .unwrap()
            .is_empty()
    );

    // Clearance band: with a 0.005 clearance, no band -> no pairs; a band of
    // 0.01 -> the same two pairs.
    let (separated, separated_coords) = folded_strip(0.0, -0.005);
    let none = LargeSlidingOptions {
        self_contact: true,
        max_slip_increment: 0.0,
        ..Default::default()
    };
    assert!(
        self_contact_pairs(&separated, &separated_coords, &none)
            .unwrap()
            .is_empty()
    );
    let band = LargeSlidingOptions {
        self_contact: true,
        max_slip_increment: 0.01,
        ..Default::default()
    };
    let pairs = self_contact_pairs(&separated, &separated_coords, &band).unwrap();
    assert_eq!(canonical_pairs(&pairs), canonical);
}

#[test]
fn self_contact_error_cases() {
    let (surface, coords) = folded_strip(0.0, 0.005);
    let opts = self_contact_opts();
    let bad = LargeSlidingOptions {
        bucket_size: f64::NAN,
        ..self_contact_opts()
    };
    assert!(matches!(
        self_contact_pairs(&surface, &coords, &bad),
        Err(ContactError::InvalidBucketSize(_))
    ));
    let bad = LargeSlidingOptions {
        max_slip_increment: -1.0,
        ..self_contact_opts()
    };
    assert!(matches!(
        self_contact_pairs(&surface, &coords, &bad),
        Err(ContactError::InvalidMaxSlipIncrement(_))
    ));
    let mut bad_coords = coords.clone();
    bad_coords[3][1] = f64::NAN;
    assert!(matches!(
        self_contact_pairs(&surface, &bad_coords, &opts),
        Err(ContactError::NonFinite { .. })
    ));
    let mut short = coords.clone();
    short.truncate(5);
    assert!(matches!(
        self_contact_pairs(&surface, &short, &opts),
        Err(ContactError::NodeOutOfRange { .. })
    ));
    let mut wrong = surface.clone();
    wrong.faces[0] = (vec![0, 1, 2, 3, 4], FaceLabel::S(1));
    assert!(matches!(
        self_contact_pairs(&wrong, &coords, &opts),
        Err(ContactError::UnsupportedFace { .. })
    ));
    let empty = MasterSurface {
        nodes: Vec::new(),
        faces: Vec::new(),
    };
    assert!(matches!(
        self_contact_pairs(&empty, &coords, &opts),
        Err(ContactError::EmptySurface { .. })
    ));
}

fn self_contact_opts() -> LargeSlidingOptions {
    LargeSlidingOptions {
        self_contact: true,
        ..Default::default()
    }
}

// ---------------------------------------------------------------------------
// *ADJUST on the deformed geometry
// ---------------------------------------------------------------------------

#[test]
fn adjust_on_deformed_geometry_uses_the_current_master_position() {
    // A tilted master plate: the reference configuration is flat at z=0, the
    // deformed configuration is rotated about the y axis by 0.4 rad.
    let mut coords = grid(2, 2, -1.0, 1.0, -1.0, 1.0, 0.0);
    let base = coords.len();
    for (x, y, z) in [
        (-0.2, -0.2, 0.001),
        (0.2, -0.2, 0.001),
        (0.2, 0.2, 0.001),
        (-0.2, 0.2, 0.001),
    ] {
        coords.push([x, y, z]);
    }
    let slave = surface(
        (base..base + 4).collect(),
        vec![((base..base + 4).collect(), FaceLabel::S(1))],
    );
    let master = surface((0..base).collect(), grid_faces(2, 2));
    let pair = FaceContactPair {
        slave,
        master,
        friction: None,
    };
    let u = rotate_y(&coords, 0.4);
    let tol = 0.002;
    let options = FaceContactOptions {
        adjust: Some(tol),
        ..opts(1.0e4, 1.0e4)
    };
    let deformed =
        adjust_initial_gap_deformed(std::slice::from_ref(&pair), &coords, &u, &options).unwrap();
    // Every clearance is below the tolerance: both variants adjust to zero.
    for c in &deformed {
        assert_eq!(*c, 0.0);
    }
    // Without adjustment the two configurations report different clearances.
    let plain = opts(1.0e4, 1.0e4);
    let reference_clear =
        ccx_contact::adjust_initial_gap(std::slice::from_ref(&pair), &coords, &u, &plain).unwrap();
    let deformed_clear =
        adjust_initial_gap_deformed(std::slice::from_ref(&pair), &coords, &u, &plain).unwrap();
    assert!(
        (reference_clear[0] - deformed_clear[0]).abs() > 1e-4,
        "the rotated master must change the clearance ({:?} vs {:?})",
        reference_clear,
        deformed_clear
    );
    // The deformed clearance is the exact clearance to the rotated plate.
    let h = 0.001;
    for c in &deformed_clear {
        assert!((c - h).abs() < 1e-12, "clear = {c}");
    }
}
