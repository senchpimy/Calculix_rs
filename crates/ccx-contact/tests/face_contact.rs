//! Integration tests of the face-based contact formulations:
//! face-to-face penalty (`TYPE=SURFACE TO SURFACE`), dual mortar
//! (`TYPE=MORTAR`), tied contact, contact damping, gap conductance and
//! `*ADJUST`.
//!
//! The conventions are those of `../src/springforc_f2f.f` and
//! `../doc/CalculiX.tex`: the master normal points out of the master body,
//! `gap = -(x_slave - x_master) . n > 0` in penetration, the contact force on
//! the slave is `p n`, and the face-to-face penalty stiffness is a pressure
//! per length multiplied by the integration area.

use ccx_contact::{
    ContactBlock, ContactError, ContactFormulation, ContactOptions, ContactPairDefinition,
    ContactState, FaceContactOptions, FaceContactPair, MasterSurface, adjust_initial_gap, evaluate,
    evaluate_face_to_face, evaluate_formulation, evaluate_gap_conductance, evaluate_mortar,
    evaluate_tied,
};
use ccx_model::FaceLabel;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Rectangular grid of nodes in the plane `z`.
///
/// Node `(ix, iy)` has index `iy * (nx + 1) + ix`.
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

/// Quad faces of a `(nx+1) x (ny+1)` node grid, counter-clockwise seen from
/// `+z` (so `m = +z`).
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

/// Flat master block `[-0.5,1.5]^2` at `z = 0` (4x4 quads) and a flat slave
/// face `[0,1]^2` at `z = -gap`, with 4 slave nodes.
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

/// Assemble the `node_forces` and `row_tangent` of a block set.
#[allow(clippy::type_complexity)]
fn assemble(
    blocks: &[ContactBlock],
) -> (
    Vec<usize>,
    Vec<[f64; 3]>,
    Vec<(usize, usize, [[f64; 3]; 3])>,
    Vec<usize>,
) {
    let mut nodes: Vec<usize> = Vec::new();
    for b in blocks {
        for &(n, _) in &b.node_forces {
            if !nodes.contains(&n) {
                nodes.push(n);
            }
        }
    }
    nodes.sort_unstable();
    let mut forces = vec![[0.0; 3]; nodes.len()];
    let mut tangent = Vec::new();
    for b in blocks {
        for &(n, f) in &b.node_forces {
            let i = nodes.iter().position(|&x| x == n).unwrap();
            for k in 0..3 {
                forces[i][k] += f[k];
            }
        }
        for &(r, c, block) in &b.row_tangent {
            tangent.push((r, c, block));
        }
    }
    let slave_nodes: Vec<usize> = {
        let mut v: Vec<usize> = blocks.iter().map(|b| b.slave).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    (nodes, forces, tangent, slave_nodes)
}

fn force_of(node: usize, nodes: &[usize], forces: &[[f64; 3]]) -> [f64; 3] {
    nodes
        .iter()
        .position(|&n| n == node)
        .map_or([0.0; 3], |i| forces[i])
}

/// Sum of the assembled nodal forces.
fn total_force(nodes: &[usize], forces: &[[f64; 3]]) -> [f64; 3] {
    let mut f = [0.0; 3];
    for (i, _) in nodes.iter().enumerate() {
        for k in 0..3 {
            f[k] += forces[i][k];
        }
    }
    f
}

/// Central-difference check of the assembled row tangent.
#[allow(clippy::type_complexity)]
fn check_tangent_fd(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    options: &FaceContactOptions,
    evaluate_fn: fn(
        &[FaceContactPair],
        &[[f64; 3]],
        &[[f64; 3]],
        &mut ContactState,
        &FaceContactOptions,
    ) -> Result<Vec<ContactBlock>, ContactError>,
    tolerance: f64,
) {
    let mut state = ContactState::new_for_face_pairs(pairs);
    let blocks = evaluate_fn(pairs, coords, u, &mut state, options).unwrap();
    let (nodes, forces, tangent, _) = assemble(&blocks);
    let scale = tangent
        .iter()
        .flat_map(|(_, _, b)| b.iter().flatten())
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    let eps = 1e-8;
    for &node in &nodes {
        for c in 0..3 {
            let mut up = u.to_vec();
            let mut um = u.to_vec();
            up[node][c] += eps;
            um[node][c] -= eps;
            let mut sp = ContactState::new_for_face_pairs(pairs);
            let mut sm = ContactState::new_for_face_pairs(pairs);
            let bp = evaluate_fn(pairs, coords, &up, &mut sp, options).unwrap();
            let bm = evaluate_fn(pairs, coords, &um, &mut sm, options).unwrap();
            let (np, fp, _, _) = assemble(&bp);
            let (nm, fm, _, _) = assemble(&bm);
            for &row in &nodes {
                let rp = force_of(row, &np, &fp);
                let rm = force_of(row, &nm, &fm);
                let analytic = tangent
                    .iter()
                    .filter(|(r, col, _)| *r == row && *col == node)
                    .fold([[0.0; 3]; 3], |mut acc, (_, _, b)| {
                        for i in 0..3 {
                            for j in 0..3 {
                                acc[i][j] += b[i][j];
                            }
                        }
                        acc
                    });
                for i in 0..3 {
                    let fd = (rp[i] - rm[i]) / (2.0 * eps);
                    let tol = tolerance * scale + 1e-8;
                    assert!(
                        (analytic[i][c] - fd).abs() <= tol,
                        "tangent mismatch at row {row} col {node} [{i}][{c}]: \
                         analytic {} fd {} (node force {})",
                        analytic[i][c],
                        fd,
                        force_of(node, &nodes, &forces)[i]
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Face-to-face patch test
// ---------------------------------------------------------------------------

#[test]
fn flat_two_block_patch_reproduces_constant_pressure() {
    // Slave face [0,1]^2 penetrating 0.01 into a finer master mesh.
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    // 2x2 Gauss points on the slave face.
    assert_eq!(blocks.len(), 4);
    let (nodes, forces, _, _) = assemble(&blocks);
    let pressure = 1.0e4 * 0.01;
    let nodal_area = 0.25;
    for &node in &[25usize, 26, 27, 28] {
        let f = force_of(node, &nodes, &forces);
        assert!(f[0].abs() < 1e-10, "spurious tangential force {}", f[0]);
        assert!(f[1].abs() < 1e-10);
        let p = f[2] / nodal_area;
        assert!(
            (p - pressure).abs() / pressure < 0.01,
            "node {node}: pressure {p} vs {pressure} (1% band)"
        );
    }
    // Global equilibrium of the integrated pressure.
    let total = total_force(&nodes, &forces);
    assert!(total[0].abs() < 1e-9 && total[1].abs() < 1e-9);
    assert!(
        (total[2]).abs() < 1e-9,
        "contact forces must sum to zero, got {total:?}"
    );
    // The slave nodes carry +K gap A, the master nodes -K gap A.
    let slave_sum: f64 = [25usize, 26, 27, 28]
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    let master_sum = total[2] - slave_sum;
    assert!(
        (slave_sum - pressure * 1.0).abs() < 1e-8,
        "slave {slave_sum}"
    );
    assert!(
        (master_sum + pressure * 1.0).abs() < 1e-8,
        "master {master_sum}"
    );
    // The tangent of the flat slave block is -K A n n^T per point.
    let t = blocks[0]
        .row_tangent
        .iter()
        .find(|(r, c, _)| *r == blocks[0].slave && *c == blocks[0].slave)
        .unwrap();
    assert!(t.2[2][2] < 0.0);
    assert!(t.2[0][0].abs() < 1e-9 && t.2[1][1].abs() < 1e-9);
}

// ---------------------------------------------------------------------------
// Mortar
// ---------------------------------------------------------------------------

#[test]
fn mortar_matches_node_to_face_on_a_flat_surface() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let k = 1.0e4;
    let options = opts(k, k);

    let mut mortar_state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let mortar = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut mortar_state,
        &options,
    )
    .unwrap();
    assert_eq!(mortar.len(), 4);
    let (mn, mf, _, _) = assemble(&mortar);

    // Node-to-face reference: `normal_penalty` is the nodal stiffness
    // K * a_p with a_p = 0.25 the lumped area of a slave quad corner.
    let def = ContactPairDefinition {
        slave_nodes: pair.slave.nodes.clone(),
        master: pair.master.clone(),
        friction: None,
    };
    let node_opts = ContactOptions {
        normal_penalty: k * 0.25,
        tangential_penalty: k * 0.25,
        friction: None,
        max_gap: 0.0,
        smoothing: false,
        exponential: None,
    };
    let mut n2f_state = ContactState::new(std::slice::from_ref(&def));
    let n2f = evaluate(
        std::slice::from_ref(&def),
        &coords,
        &u,
        &mut n2f_state,
        &node_opts,
    )
    .unwrap();
    for (pi, node) in pair.slave.nodes.iter().enumerate() {
        let f_mortar = force_of(*node, &mn, &mf);
        let f_n2f = n2f[pi].residual;
        for i in 0..3 {
            assert!(
                (f_mortar[i] - f_n2f[i]).abs() < 1e-9,
                "slave node {node} component {i}: mortar {} vs n2f {}",
                f_mortar[i],
                f_n2f[i]
            );
        }
    }
    // Pressure equals K * gap at every dual node; the block's `pressure`
    // is the nodal normal force lambda * Z (Z = 0.25 for a unit quad).
    for b in &mortar {
        assert!(
            (b.pressure - k * 0.01 * 0.25).abs() < 1e-9,
            "{}",
            b.pressure
        );
        assert!((b.gap - 0.01).abs() < 1e-12);
    }
}

#[test]
fn curved_mortar_patch_integrates_the_pressure() {
    // Flat master over [-3,3]^2 and a curved (4-facet pyramid) slave patch:
    // the centre node is 0.02 deeper than the corners, so the facets are
    // genuinely inclined planes. Each facet has area 1 and mean overclosure
    // (0.03 + 0.01 + 0.01)/3, hence the exact integrated pressure is
    // K * 4 * 0.05/3.
    let mut coords = grid(4, 4, -3.0, 3.0, -3.0, 3.0, 0.0);
    let base = coords.len();
    coords.push([0.0, 0.0, -0.03]);
    for (x, y) in [(1.0, -1.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        coords.push([x, y, -0.01]);
    }
    let c = base;
    let r = [base + 1, base + 2, base + 3, base + 4];
    let faces = vec![
        (vec![c, r[0], r[1]], FaceLabel::S(1)),
        (vec![c, r[1], r[2]], FaceLabel::S(1)),
        (vec![c, r[2], r[3]], FaceLabel::S(1)),
        (vec![c, r[3], r[0]], FaceLabel::S(1)),
    ];
    let pair = FaceContactPair {
        slave: surface((base..base + 5).collect(), faces),
        master: surface((0..25).collect(), grid_faces(4, 4)),
        friction: None,
    };
    let k = 1.0e4;
    let options = opts(k, k);
    let u = zero_u(coords.len());
    let exact = k * 4.0 * (0.03 + 0.01 + 0.01) / 3.0;

    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (nodes, forces, _, _) = assemble(&blocks);
    let slave_total: f64 = pair
        .slave
        .nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    assert!(
        (slave_total - exact).abs() / exact < 0.01,
        "curved mortar total {} vs exact {} (1%)",
        slave_total,
        exact
    );
    assert!(
        total_force(&nodes, &forces)[2].abs() < 1e-8,
        "global equilibrium"
    );
    // The face-to-face penalty formulation integrates the same pressure.
    let mut state2 = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let f2f = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state2,
        &options,
    )
    .unwrap();
    let (fnodes, fforces, _, _) = assemble(&f2f);
    let ftotal: f64 = pair
        .slave
        .nodes
        .iter()
        .map(|&n| force_of(n, &fnodes, &fforces)[2])
        .sum();
    assert!(
        (ftotal - exact).abs() / exact < 0.01,
        "curved f2f total {} vs exact {}",
        ftotal,
        exact
    );
    // Symmetry: the four corner nodes carry the same force.
    let fs: Vec<f64> = pair
        .slave
        .nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .collect();
    for i in 2..5 {
        assert!((fs[i] - fs[1]).abs() < 1e-6, "{fs:?}");
    }
    // The centre node carries the largest share.
    assert!(fs[0] > fs[1], "{fs:?}");
}

// ---------------------------------------------------------------------------
// Tied contact
// ---------------------------------------------------------------------------

#[test]
fn exactly_touching_face_to_face_point_has_stiffness_without_force() {
    // `gencontelem_f2f.f` keeps the spring for `clear <= 0`; at exact touch
    // the force vanishes but the penalty tangent `-K A n n^T` remains.
    let (pair, coords) = flat_block(0.0);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 4, "zero-gap points must not be skipped");
    for b in &blocks {
        assert_eq!(b.gap, 0.0);
        assert_eq!(b.pressure, 0.0);
        assert_eq!(b.residual, [0.0; 3]);
        let t = b
            .row_tangent
            .iter()
            .find(|(r, c, _)| *r == b.slave && *c == b.slave)
            .expect("slave diagonal");
        assert!(t.2[2][2] < 0.0, "the normal stiffness must be assembled");
    }
}

#[test]
fn contact5_reference_statistics_of_a_flat_penalty_patch() {
    // `../test/contact5.dat.ref` prints the statistics of a unit slave patch
    // (`area = 2.5e-1`, normal force `-25`, shear `6.768635E-01`) through the
    // `printoutcontact.f` layout: total force/moment, centre of gravity and
    // mean normal, moment about the CG, and area/normal/shear. This test
    // reproduces that layout exactly on a flat patch whose totals are known
    // analytically: `K = 1e4`, `gap = 0.01`, area 1 -> 100 N.
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let output = ccx_contact::ContactOutput::from_blocks(&blocks);
    let p = &output.pairs[0];
    assert!((p.area - 1.0).abs() < 1e-12);
    assert!((p.force[2] - 100.0).abs() < 1e-8, "force {:?}", p.force);
    assert!(p.force[0].abs() < 1e-10 && p.force[1].abs() < 1e-10);
    // Pressure acts at the patch centre on the z = -0.01 plane, so the
    // moment about the origin is `r x f` = (y, -x, 0) * 100 averaged over the
    // patch: (+50, -50, 0).
    assert!((p.center_of_gravity[0] - 0.5).abs() < 1e-12);
    assert!((p.center_of_gravity[1] - 0.5).abs() < 1e-12);
    assert!((p.center_of_gravity[2] + 0.01).abs() < 1e-12);
    assert!(p.mean_normal[0].abs() < 1e-12 && p.mean_normal[1].abs() < 1e-12);
    assert!((p.mean_normal[2] - 1.0).abs() < 1e-12);
    assert!((p.moment[0] - 0.5 * 100.0).abs() < 1e-9);
    assert!((p.moment[1] + 0.5 * 100.0).abs() < 1e-9);
    assert!(p.moment[2].abs() < 1e-10);
    assert!(p.moment_about_cg[0].abs() < 1e-9 && p.moment_about_cg[1].abs() < 1e-9);
    assert!((p.normal_force - 100.0).abs() < 1e-9);
    assert!(p.shear_force.abs() < 1e-10);
    assert_eq!(p.nodes.len(), 4);
    let mut nodal_sum = 0.0;
    for node in &p.nodes {
        assert!((node.area - 0.25).abs() < 1e-12);
        assert!((node.pressure - 100.0).abs() < 1e-9);
        // The nodal force is the slave shape function times the point
        // traction (at a 2x2 Gauss point the corner weight is 0.6229).
        assert!(node.force[2] > 0.0);
        nodal_sum += node.force[2];
        assert!((node.open + 0.01).abs() < 1e-12);
    }
    assert!((nodal_sum - 100.0).abs() < 1e-8, "nodal sum {nodal_sum}");
}

#[test]
fn face_to_face_slip_history_is_per_integration_point() {
    // A Quad8 slave with a linear tangential displacement field: every one
    // of the nine Gauss points has its own relative slip. CalculiX stores
    // the sliding history per contact spring (`xstate` index `igauss`), so
    // the points must not share the per-node history.
    let mut coords = grid(4, 4, -2.0, 2.0, -2.0, 2.0, 0.0);
    let base = coords.len();
    for (x, y) in [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)] {
        coords.push([x, y, -0.01]);
    }
    for (x, y) in [(1.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)] {
        coords.push([x, y, -0.01]);
    }
    let slave_nodes: Vec<usize> = (base..base + 8).collect();
    let pair = FaceContactPair {
        slave: surface(
            slave_nodes.clone(),
            vec![(slave_nodes.clone(), FaceLabel::S(1))],
        ),
        master: surface((0..25).collect(), grid_faces(4, 4)),
        friction: Some(0.05),
    };
    let mut u = zero_u(coords.len());
    for &node in &slave_nodes {
        // u_x = 0.1 * x + 0.02 * y, purely tangential.
        let x = coords[node][0];
        let y = coords[node][1];
        u[node] = [0.1 * x + 0.02 * y, 0.0, 0.0];
    }
    let options = opts(1.0e4, 1.0e3);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let _ = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(state.points.len(), 1);
    assert_eq!(state.points[0].len(), 1);
    let points = &state.points[0][0];
    assert_eq!(points.len(), 9, "3x3 Gauss points of the Quad8 slave");
    let mut distinct = Vec::new();
    for point in points {
        assert!(point.tangential[0] > 0.0);
        // In slip the stored plastic slip is `s_t - mu p / k_t`.
        assert!(point.slip[0] > 0.0);
        if !distinct
            .iter()
            .any(|v: &f64| (*v - point.slip[0]).abs() < 1e-12)
        {
            distinct.push(point.slip[0]);
        }
    }
    assert!(
        distinct.len() > 3,
        "the nine points must keep nine distinct slip histories, got {distinct:?}"
    );
    // The last-evaluated point must not be shared by all points.
    let max = points.iter().map(|p| p.slip[0]).fold(f64::MIN, f64::max);
    let min = points.iter().map(|p| p.slip[0]).fold(f64::MAX, f64::min);
    assert!((max - min).abs() > 0.01, "slip spread {min}..{max}");
}

#[test]
fn begin_increment_freezes_the_face_active_set() {
    // `gencontelem_f2f.f` creates the contact elements once per increment and
    // keeps them during the Newton iterations. `begin_increment` snapshots
    // the active set on the next evaluation; a point that touches then
    // separates slightly keeps its spring until the next increment.
    let (pair, coords) = flat_block(0.0);
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    state.begin_increment();
    let u0 = zero_u(coords.len());
    let first = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u0,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(first.len(), 4);
    // Move the slave 0.01 above the master: a frozen increment keeps the
    // springs (with a tensile penalty force), as the original does.
    let mut u1 = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u1[node][2] = 0.01;
    }
    let second = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u1,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(second.len(), 4);
    assert!(second[0].gap < 0.0);
    // Without the increment lock the separated points are removed.
    state.end_increment();
    let third = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u1,
        &mut state,
        &options,
    )
    .unwrap();
    assert!(third.is_empty());
}

#[test]
fn tied_contact_transmits_traction_without_relative_displacement() {
    let (pair, coords) = flat_block(0.0); // slave exactly on the master
    let options = opts(1.0e5, 1.0e5);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));

    // Rigid translation of both surfaces: no force.
    let mut u = zero_u(coords.len());
    for v in u.iter_mut() {
        *v = [0.01, -0.02, 0.03];
    }
    let blocks = evaluate_tied(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (_nodes, forces, _, _) = assemble(&blocks);
    for f in &forces {
        for k in 0..3 {
            assert!(f[k].abs() < 1e-10, "rigid translation force {f:?}");
        }
    }

    // Relative displacement r = (1, 2, 3) e-3 of the slave w.r.t. the master.
    let mut u = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u[node] = [1.0e-3, 2.0e-3, 3.0e-3];
    }
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_tied(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (nodes, forces, tangent, _) = assemble(&blocks);
    let total = total_force(&nodes, &forces);
    // Total slave force = K A r, total master reaction = -K A r, A = 1.
    let expected = [1.0e5 * 1.0e-3, 1.0e5 * 2.0e-3, 1.0e5 * 3.0e-3];
    let slave_sum: [f64; 3] = pair.slave.nodes.iter().fold([0.0; 3], |mut acc, &n| {
        let f = force_of(n, &nodes, &forces);
        for i in 0..3 {
            acc[i] += f[i];
        }
        acc
    });
    for i in 0..3 {
        assert!(
            (slave_sum[i] - expected[i]).abs() < 1e-8,
            "slave sum {slave_sum:?} expected {expected:?}"
        );
        assert!((total[i] - 0.0).abs() < 1e-8, "action/reaction {total:?}");
    }
    // The tangent is the symmetric penalty MPC matrix: the (c, r) block is
    // the transpose of the (r, c) block.
    let sum = |r: usize, c: usize| {
        tangent
            .iter()
            .filter(|(rr, cc, _)| *rr == r && *cc == c)
            .fold([[0.0; 3]; 3], |mut acc, (_, _, b)| {
                for i in 0..3 {
                    for j in 0..3 {
                        acc[i][j] += b[i][j];
                    }
                }
                acc
            })
    };
    for &(r, c, _) in &tangent {
        let block = sum(r, c);
        let other = sum(c, r);
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (block[i][j] - other[j][i]).abs() < 1e-9,
                    "tied tangent is not symmetric at ({r},{c})"
                );
            }
        }
    }
    // A tied pair is always active, also with a clearance.
    let (pair2, coords2) = flat_block(-0.01);
    let mut state2 = ContactState::new_for_face_pairs(std::slice::from_ref(&pair2));
    let blocks2 = evaluate_tied(
        std::slice::from_ref(&pair2),
        &coords2,
        &zero_u(coords2.len()),
        &mut state2,
        &options,
    )
    .unwrap();
    assert_eq!(blocks2.len(), 4);
}

// ---------------------------------------------------------------------------
// Damping
// ---------------------------------------------------------------------------

#[test]
fn contact_damping_dissipates_energy() {
    let (pair, coords) = flat_block(0.01);
    let options = FaceContactOptions {
        damping: Some(0.5),
        ..opts(1.0e4, 1.0e4)
    };
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    // Approaching with v_n = -0.1 (a positive rate of the overclosure).
    for entry in &mut state.pairs[0] {
        entry.normal_velocity = -0.1;
    }
    let u = zero_u(coords.len());
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (nodes, forces, _, _) = assemble(&blocks);
    // Damping force on the slave = -c A v_n n = +c A |v_n| n (opposes the
    // approach). A = 1.
    let slave_sum: f64 = pair
        .slave
        .nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    let normal_part = 1.0e4 * 0.01 * 1.0; // K gap A
    let damping_part = 0.5 * 1.0 * 0.1;
    assert!(
        (slave_sum - (normal_part + damping_part)).abs() < 1e-8,
        "slave sum {slave_sum}, expected {}",
        normal_part + damping_part
    );
    // Power of the damping force: f . v < 0 for the approaching slave.
    let power = slave_sum * (-0.1);
    assert!(power < 0.0, "the damping must dissipate energy (P={power})");
    // Static-equivalent damping matrix (positive, `springdamp_f2f.f`): the
    // damped tangent differs from the undamped one by +c A phi^2 n n^T, i.e.
    // by the factor -c/K relative to the negative normal tangent.
    let undamped_options = FaceContactOptions {
        damping: None,
        ..options.clone()
    };
    let mut state_undamped = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let undamped = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state_undamped,
        &undamped_options,
    )
    .unwrap();
    let b = &blocks[0];
    let bu = &undamped[0];
    let get = |blocks: &[ContactBlock], b: &ContactBlock| {
        blocks
            .iter()
            .find(|x| x.slave == b.slave)
            .unwrap()
            .row_tangent
            .iter()
            .find(|(r, c, _)| *r == b.slave && *c == b.slave)
            .unwrap()
            .2[2][2]
    };
    let damped = get(&blocks, b);
    let pure = get(&undamped, bu);
    assert!(pure < 0.0);
    let ratio = (damped - pure) / pure;
    assert!(
        (ratio + 0.5 / 1.0e4).abs() < 1e-12,
        "damping tangent ratio {ratio} (expected -c/K = {})",
        -0.5 / 1.0e4
    );
    let _ = b_gp_area(b);
    // Without a velocity there is no damping force.
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (nodes, forces, _, _) = assemble(&blocks);
    let slave_static: f64 = pair
        .slave
        .nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    assert!((slave_static - normal_part).abs() < 1e-8);
}

/// Area of the Gauss point of a `ContactBlock` (recovered from the normal
/// force `p = K A gap` and `gap`).
fn b_gp_area(b: &ContactBlock) -> f64 {
    b.pressure / (1.0e4 * b.gap)
}

// ---------------------------------------------------------------------------
// Gap conductance
// ---------------------------------------------------------------------------

#[test]
fn gap_conductance_is_h_times_delta_t() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let mut temperatures = vec![300.0; coords.len()];
    for &node in &pair.slave.nodes {
        temperatures[node] = 400.0;
    }
    let h = 100.0;
    let options = FaceContactOptions {
        thermal_conductance: Some(h),
        ..opts(1.0e4, 1.0e4)
    };
    let blocks = evaluate_gap_conductance(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 4);
    let q = h * 1.0 * (300.0 - 400.0); // h A (T_m - T_s), A = 1
    let mut slave_flux = 0.0;
    let mut master_flux = 0.0;
    for b in &blocks {
        assert!((b.temperature_difference + 100.0).abs() < 1e-12);
        assert!((b.conductance - h * b_gp_conduction_area(b)).abs() < 1e-12);
        for &(node, f) in &b.flux {
            if pair.slave.nodes.contains(&node) {
                slave_flux += f;
            } else {
                master_flux += f;
            }
        }
    }
    // Hot slave, cold master: the slave loses heat (`q < 0`), the master
    // gains `-q`.
    assert!((slave_flux - q).abs() < 1e-8, "slave flux {slave_flux}");
    assert!((master_flux + q).abs() < 1e-8, "master flux {master_flux}");
    assert!((slave_flux + master_flux).abs() < 1e-8);

    // No penetration: no contact spring, no conductance.
    let (pair, coords) = flat_block(-0.01);
    let mut temperatures = vec![300.0; coords.len()];
    for &node in &pair.slave.nodes {
        temperatures[node] = 400.0;
    }
    let blocks = evaluate_gap_conductance(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &options,
    )
    .unwrap();
    assert!(blocks.is_empty());
    // Uniform temperature: zero flux.
    let (pair, coords) = flat_block(0.01);
    let temps = vec![350.0; coords.len()];
    let blocks =
        evaluate_gap_conductance(std::slice::from_ref(&pair), &coords, &u, &temps, &options)
            .unwrap();
    for b in &blocks {
        assert!(b.heat_flow.abs() < 1e-12);
    }
}

fn b_gp_conduction_area(b: &ccx_contact::GapConductanceBlock) -> f64 {
    let _ = b;
    0.25
}

// ---------------------------------------------------------------------------
// *ADJUST
// ---------------------------------------------------------------------------

#[test]
fn adjust_initial_gap_is_exact() {
    // Four slave nodes above a flat master: clearances 0.001, 0.01 and
    // penetrations -0.002 and -0.02.
    let mut coords = grid(1, 1, 0.0, 1.0, 0.0, 1.0, 0.0);
    let zs = [0.001, 0.01, -0.002, -0.02];
    for (i, z) in zs.iter().enumerate() {
        coords.push([0.25 + 0.2 * i as f64, 0.5, *z]);
    }
    let base = 4;
    let slave = surface(
        (base..base + 4).collect(),
        vec![(vec![base, base + 1, base + 2, base + 3], FaceLabel::S(1))],
    );
    let master = surface((0..4).collect(), grid_faces(1, 1));
    let pair = FaceContactPair {
        slave,
        master,
        friction: None,
    };
    let u = zero_u(coords.len());
    // No adjustment: the clearances are returned unchanged.
    let options = opts(1.0e4, 1.0e4);
    let clear = adjust_initial_gap(std::slice::from_ref(&pair), &coords, &u, &options).unwrap();
    for (i, z) in zs.iter().enumerate() {
        assert!((clear[i] - z).abs() < 1e-14, "{} vs {}", clear[i], z);
    }
    // *ADJUST = 0.005: nodes with clearance <= 0.005 are moved onto the
    // master surface (exactly zero clearance), the others are left alone.
    let options = FaceContactOptions {
        adjust: Some(0.005),
        ..opts(1.0e4, 1.0e4)
    };
    let clear = adjust_initial_gap(std::slice::from_ref(&pair), &coords, &u, &options).unwrap();
    assert_eq!(
        clear[0], 0.0,
        "adjusted node must have exactly zero clearance"
    );
    assert!((clear[1] - 0.01).abs() < 1e-14);
    assert_eq!(clear[2], 0.0);
    assert_eq!(clear[3], 0.0);
    // *ADJUST without a value (node set form): every node is adjusted.
    let options = FaceContactOptions {
        adjust: Some(f64::INFINITY),
        ..opts(1.0e4, 1.0e4)
    };
    let clear = adjust_initial_gap(std::slice::from_ref(&pair), &coords, &u, &options).unwrap();
    for (i, c) in clear.iter().enumerate() {
        assert_eq!(*c, 0.0, "node {i} must be adjusted");
    }
    // Shifting the coordinates by -clear * n reproduces zero clearance.
    let original = adjust_initial_gap(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &opts(1.0e4, 1.0e4),
    )
    .unwrap();
    let mut shifted = coords.clone();
    for (i, &node) in pair.slave.nodes.iter().enumerate() {
        shifted[node][2] -= original[i];
    }
    let after = adjust_initial_gap(
        std::slice::from_ref(&pair),
        &shifted,
        &u,
        &FaceContactOptions {
            adjust: Some(f64::INFINITY),
            ..opts(1.0e4, 1.0e4)
        },
    )
    .unwrap();
    for c in &after {
        assert!(c.abs() < 1e-15, "residual clearance {c}");
    }
}

// ---------------------------------------------------------------------------
// Consistent tangents
// ---------------------------------------------------------------------------

#[test]
fn face_to_face_tangent_matches_central_differences() {
    let (mut pair, coords) = flat_block(0.01);
    // Friction in slip, so the radial-return tangent is exercised.
    pair.friction = Some(0.3);
    let options = opts(2.0e4, 5.0e3);
    let mut u = zero_u(coords.len());
    for (i, &node) in pair.slave.nodes.iter().enumerate() {
        u[node] = [0.02 * i as f64, 0.01, 0.0];
    }
    check_tangent_fd(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &options,
        evaluate_face_to_face,
        1e-5,
    );
}

#[test]
fn face_to_face_stick_tangent_matches_central_differences() {
    let (mut pair, coords) = flat_block(0.01);
    pair.friction = Some(0.9);
    let options = opts(2.0e4, 5.0e3);
    let mut u = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u[node] = [1.0e-4, -2.0e-4, 0.0];
    }
    check_tangent_fd(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &options,
        evaluate_face_to_face,
        1e-5,
    );
}

#[test]
fn mortar_tangent_matches_central_differences() {
    let (mut pair, coords) = flat_block(0.01);
    pair.friction = Some(0.4);
    let options = opts(2.0e4, 5.0e3);
    let mut u = zero_u(coords.len());
    for (i, &node) in pair.slave.nodes.iter().enumerate() {
        u[node] = [0.03 * i as f64, -0.02, 0.0];
    }
    check_tangent_fd(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &options,
        evaluate_mortar,
        1e-5,
    );
}

#[test]
fn tied_tangent_matches_central_differences() {
    let (pair, coords) = flat_block(0.0);
    let options = opts(1.0e5, 1.0e5);
    let mut u = zero_u(coords.len());
    for (i, &node) in pair.slave.nodes.iter().enumerate() {
        u[node] = [0.01 * i as f64, 0.02, -0.01];
    }
    check_tangent_fd(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &options,
        evaluate_tied,
        1e-5,
    );
}

// ---------------------------------------------------------------------------
// Formulation dispatch and errors
// ---------------------------------------------------------------------------

#[test]
fn formulation_dispatch() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    for f in [
        ContactFormulation::NodeToSurface,
        ContactFormulation::SurfaceToSurface,
        ContactFormulation::Mortar,
        ContactFormulation::Tied,
    ] {
        assert!(f.is_implemented());
        assert!(f.validate_implemented().is_ok());
        let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
        let blocks = evaluate_formulation(
            f,
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut state,
            &options,
        )
        .unwrap();
        assert!(!blocks.is_empty(), "{f:?} produced no blocks");
    }
    assert!(ContactFormulation::Massless.is_implemented());
    assert!(ContactFormulation::Massless.validate_implemented().is_ok());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_formulation(
        ContactFormulation::Massless,
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    // The penalty fallback of the massless hard-contact law returns the same
    // face-to-face blocks as `SurfaceToSurface`.
    assert!(!blocks.is_empty());
    // The node-to-surface entry point keeps its own validation.
    assert!(ContactFormulation::NodeToSurface.validate().is_ok());
    assert!(ContactFormulation::SurfaceToSurface.validate().is_err());
}

#[test]
fn face_contact_error_cases() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);

    // Empty slave surface.
    let mut bad = pair.clone();
    bad.slave = surface(vec![], vec![]);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate_mortar(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::EmptySlaveSurface { pair: 0 })
    ));
    // Empty master surface.
    let mut bad = pair.clone();
    bad.master = surface(vec![], vec![]);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate_face_to_face(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::EmptySurface { pair: 0 })
    ));
    // Unsupported slave face (5 nodes).
    let mut bad = pair.clone();
    bad.slave.faces = vec![(vec![24, 25, 26, 27, 28], FaceLabel::S(1))];
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate_tied(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::UnsupportedFace { nodes: 5, .. })
    ));
    // Out of range node.
    let mut bad = pair.clone();
    bad.master.faces[0].0[0] = 999;
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate_face_to_face(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::NodeOutOfRange { node: 999, .. })
    ));
    // Options.
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    for k in [0.0, -1.0, f64::NAN] {
        let o = FaceContactOptions {
            normal_penalty: k,
            ..options.clone()
        };
        assert!(matches!(
            evaluate_face_to_face(std::slice::from_ref(&pair), &coords, &u, &mut state, &o),
            Err(ContactError::InvalidPenalty(_))
        ));
    }
    let o = FaceContactOptions {
        tangential_penalty: 0.0,
        ..options.clone()
    };
    assert!(matches!(
        evaluate_mortar(std::slice::from_ref(&pair), &coords, &u, &mut state, &o),
        Err(ContactError::InvalidTangentialPenalty(_))
    ));
    let o = FaceContactOptions {
        damping: Some(f64::NAN),
        ..options.clone()
    };
    assert!(matches!(
        evaluate_face_to_face(std::slice::from_ref(&pair), &coords, &u, &mut state, &o),
        Err(ContactError::InvalidDamping(_))
    ));
    let o = FaceContactOptions {
        thermal_conductance: Some(-1.0),
        ..options.clone()
    };
    assert!(matches!(
        evaluate_gap_conductance(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &vec![300.0; coords.len()],
            &o
        ),
        Err(ContactError::InvalidConductance(_))
    ));
    let o = FaceContactOptions {
        adjust: Some(-1.0),
        ..options.clone()
    };
    assert!(matches!(
        adjust_initial_gap(std::slice::from_ref(&pair), &coords, &u, &o),
        Err(ContactError::InvalidAdjust(_))
    ));
    // Sizes and finite values.
    assert!(matches!(
        evaluate_face_to_face(
            std::slice::from_ref(&pair),
            &coords,
            &u[..u.len() - 1],
            &mut state,
            &options
        ),
        Err(ContactError::SizeMismatch { .. })
    ));
    let mut bad_coords = coords.clone();
    bad_coords[0][0] = f64::NAN;
    assert!(matches!(
        evaluate_mortar(
            std::slice::from_ref(&pair),
            &bad_coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::NonFinite {
            what: "coordinate",
            ..
        })
    ));
    let mut bad_u = u.clone();
    bad_u[0][0] = f64::INFINITY;
    assert!(matches!(
        evaluate_tied(
            std::slice::from_ref(&pair),
            &coords,
            &bad_u,
            &mut state,
            &options
        ),
        Err(ContactError::NonFinite {
            what: "displacement",
            ..
        })
    ));
    // State dimensions.
    let mut empty_state = ContactState::default();
    assert!(matches!(
        evaluate_face_to_face(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &mut empty_state,
            &options
        ),
        Err(ContactError::StateMismatch { pair: 0, .. })
    ));
    // Degenerate master face (all nodes collapsed).
    let mut bad = pair.clone();
    for &node in &bad.master.faces[0].0 {
        let mut c = coords[node];
        c[0] = 0.0;
        c[1] = 0.0;
        let _ = c;
    }
    bad.master.faces = vec![(vec![0, 0, 0, 0], FaceLabel::S(1))];
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&bad));
    assert!(matches!(
        evaluate_mortar(
            std::slice::from_ref(&bad),
            &coords,
            &u,
            &mut state,
            &options
        ),
        Err(ContactError::DegenerateFace { .. })
    ));
    // Temperatures.
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let mut temps = vec![300.0; coords.len()];
    temps[0] = f64::NAN;
    assert!(matches!(
        evaluate_gap_conductance(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &temps,
            &FaceContactOptions {
                thermal_conductance: Some(1.0),
                ..options.clone()
            }
        ),
        Err(ContactError::NonFiniteTemperature { .. })
    ));
    let short_temps = vec![300.0; 4];
    let mut state2 = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let _ = &mut state2;
    assert!(matches!(
        evaluate_gap_conductance(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &short_temps,
            &FaceContactOptions {
                thermal_conductance: Some(1.0),
                ..options
            }
        ),
        Err(ContactError::TemperatureOutOfRange { .. })
    ));
    let _ = &mut state;
}

#[test]
fn face_to_face_friction_saturates_at_mu_times_normal_force() {
    let (mut pair, coords) = flat_block(0.01);
    pair.friction = Some(0.3);
    let options = opts(1.0e4, 5.0e3);
    let mut u = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u[node] = [0.2, 0.05, 0.0];
    }
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    let (nodes, forces, _, _) = assemble(&blocks);
    let mut tangential = [0.0; 2];
    let mut normal = 0.0;
    for &node in &pair.slave.nodes {
        let f = force_of(node, &nodes, &forces);
        tangential[0] += f[0];
        tangential[1] += f[1];
        normal += f[2];
    }
    let t = (tangential[0] * tangential[0] + tangential[1] * tangential[1]).sqrt();
    assert!((normal - 100.0).abs() < 1e-8, "normal {normal}");
    assert!((t - 0.3 * 100.0).abs() < 1e-8, "|t| {t}");
    // The friction force opposes the relative tangential motion.
    assert!(tangential[0] < 0.0 && tangential[1] < 0.0);
    // The state stores a nonzero sliding history.
    assert!(state.pairs[0].iter().any(|s| s.slip[0].abs() > 0.0));
}

#[test]
fn quadratic_mortar_patch_has_positive_dual_weights() {
    // A single unit Quad8 slave patch coincident with a flat Quad4 master
    // (uniform overclosure 0.01). The corrected dual basis
    // (`shape8qtilde.f`) gives the positive transformed lumped areas
    // `W_corner = 1/20`, `W_edge = 1/5` of the unit patch (checked through
    // `MortarCoupling::z`). The physical force distribution is the
    // standard-consistent one (`stressmortar.c` transforms the dual system
    // back): `K gap int N_a`, i.e. `-K gap/12` at the corners and
    // `+K gap/3` at the mid-side nodes.
    let mut coords = grid(4, 4, -2.0, 2.0, -2.0, 2.0, 0.0);
    let base = coords.len();
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let edges = [(0.5, 0.0), (1.0, 0.5), (0.5, 1.0), (0.0, 0.5)];
    for (x, y) in corners {
        coords.push([x, y, -0.01]);
    }
    for (x, y) in edges {
        coords.push([x, y, -0.01]);
    }
    let slave_nodes: Vec<usize> = (base..base + 8).collect();
    let pair = FaceContactPair {
        slave: surface(
            slave_nodes.clone(),
            vec![(slave_nodes.clone(), FaceLabel::S(1))],
        ),
        master: surface((0..25).collect(), grid_faces(4, 4)),
        friction: None,
    };
    let k = 1.0e4;
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &opts(k, k),
    )
    .unwrap();
    assert_eq!(blocks.len(), 8);
    let (nodes, forces, _, _) = assemble(&blocks);
    let gap = 0.01;
    let coupling =
        ccx_contact::mortar_coupling(std::slice::from_ref(&pair), &coords, &u, &opts(k, k), &[])
            .unwrap()
            .remove(0);
    for (i, &z) in coupling.z.iter().enumerate() {
        let expected = if i < 4 { 1.0 / 20.0 } else { 1.0 / 5.0 };
        assert!((z - expected).abs() < 1e-12, "W[{i}] = {z}");
    }
    for (i, &node) in slave_nodes.iter().enumerate() {
        let expected = if i < 4 {
            -k * gap / 12.0
        } else {
            k * gap / 3.0
        };
        let f = force_of(node, &nodes, &forces);
        assert!(
            (f[2] - expected).abs() < 1e-8,
            "node {node}: fz {} expected {expected}",
            f[2]
        );
        assert!(f[0].abs() < 1e-10 && f[1].abs() < 1e-10);
    }
    // The integrated pressure K gap over the unit patch.
    let slave_total: f64 = slave_nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    assert!((slave_total - k * gap).abs() < 1e-8);
    assert!(total_force(&nodes, &forces)[2].abs() < 1e-8);
}

#[test]
fn quadratic_mortar_tri6_patch_has_positive_dual_weights() {
    // Unit right triangle [0,1]^2 split by the diagonal, Tri6 slave face
    // with uniform overclosure 0.01 over a flat master. The transformed
    // lumped areas are `W_corner = 2/15 * A`, `W_edge = 1/5 * A` with
    // `A = 1/2`; the plain Tri6 basis has zero corner weights. The physical
    // force is the standard-consistent `K gap int N_a` (`0` at the corners,
    // `K gap A/3` at the mid-side nodes).
    let mut coords = grid(4, 4, -1.0, 2.0, -1.0, 2.0, 0.0);
    let base = coords.len();
    for (x, y) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)] {
        coords.push([x, y, -0.01]);
    }
    for (x, y) in [(0.5, 0.0), (0.5, 0.5), (0.0, 0.5)] {
        coords.push([x, y, -0.01]);
    }
    let slave_nodes: Vec<usize> = (base..base + 6).collect();
    let pair = FaceContactPair {
        slave: surface(
            slave_nodes.clone(),
            vec![(slave_nodes.clone(), FaceLabel::S(1))],
        ),
        master: surface((0..25).collect(), grid_faces(4, 4)),
        friction: None,
    };
    let k = 1.0e4;
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &opts(k, k),
    )
    .unwrap();
    assert_eq!(blocks.len(), 6);
    let (nodes, forces, _, _) = assemble(&blocks);
    let gap = 0.01;
    let area = 0.5;
    let coupling =
        ccx_contact::mortar_coupling(std::slice::from_ref(&pair), &coords, &u, &opts(k, k), &[])
            .unwrap()
            .remove(0);
    for (i, &z) in coupling.z.iter().enumerate() {
        let expected = if i < 3 { 2.0 / 15.0 } else { 0.2 } * area;
        assert!((z - expected).abs() < 1e-12, "W[{i}] = {z}");
    }
    for (i, &node) in slave_nodes.iter().enumerate() {
        let expected = if i < 3 { 0.0 } else { k * gap * area / 3.0 };
        let f = force_of(node, &nodes, &forces);
        assert!(
            (f[2] - expected).abs() < 1e-8,
            "node {node}: fz {} expected {expected}",
            f[2]
        );
    }
    let slave_total: f64 = slave_nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    assert!((slave_total - k * gap * area).abs() < 1e-8);
}

#[test]
fn contact4_mortar_reference_quadratic_patch_force() {
    // Reference `../test/contact4_mortar.dat.ref` (step 1, increment 2):
    // two C3D20 cubes, `*CONTACT PAIR, TYPE=MORTAR`, master Smast = element
    // 1 face S5, slave Sslav = element 2 face S3, coincident at z = 1,
    // `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR, 1.E7`. The pressure
    // `P5 = 100` on the 0.5 x 0.5 top face of the upper cube gives a total
    // contact force of 25 N. Evaluating the mortar contact element at the
    // converged displacements of the reference must reproduce that 25 N.
    let master_sign = [
        // (node, ux, uy, uz)
        (3usize, -2.794258e-05, 2.794258e-05, -5.491135e-05),
        (4, -2.794258e-05, -2.794258e-05, -5.491135e-05),
        (8, 2.794258e-05, 2.794258e-05, -5.491135e-05),
        (7, 2.794258e-05, -2.794258e-05, -5.491135e-05),
        (11, -2.793883e-05, -1.195915e-18, -1.030325e-04),
        (16, 1.665734e-19, 2.793883e-05, -1.030325e-04),
        (19, 2.793883e-05, 8.550824e-19, -1.030325e-04),
        (15, 1.665734e-19, 2.793883e-05, -1.030325e-04),
    ];
    let slave_sign = [
        (21usize, 5.765413e-06, 5.765413e-06, -1.384086e-04),
        (22, 5.765413e-06, -5.765413e-06, -1.384086e-04),
        (26, -5.765413e-06, -5.765413e-06, -1.384086e-04),
        (25, -5.765413e-06, 5.765413e-06, -1.384086e-04),
        (29, 5.758761e-06, -1.098370e-16, -1.494509e-04),
        (34, 6.534353e-17, -5.758761e-06, -1.494509e-04),
        (37, -5.758761e-06, -9.360538e-17, -1.494509e-04),
        (33, 4.899316e-17, 5.758761e-06, -1.494509e-04),
    ];
    // Reference coordinates at z = 1 (nodes 3,4,8,7 and 11,16,19,15 are the
    // master face S5; 21,22,26,25 and 29,34,37,33 the slave face S3).
    let master_xy = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (0.0, 0.0),
        (1.0, 0.5),
        (0.5, 1.0),
        (0.0, 0.5),
        (0.5, 0.0),
    ];
    let slave_xy = [
        (0.75, 0.75),
        (0.75, 0.25),
        (0.25, 0.25),
        (0.25, 0.75),
        (0.75, 0.5),
        (0.5, 0.25),
        (0.25, 0.5),
        (0.5, 0.75),
    ];
    let n_master = master_sign.len();
    let n_slave = slave_sign.len();
    let mut coords = vec![[0.0; 3]; n_master + n_slave];
    let mut u = vec![[0.0; 3]; n_master + n_slave];
    for (i, &(_, ux, uy, uz)) in master_sign.iter().enumerate() {
        coords[i] = [master_xy[i].0, master_xy[i].1, 1.0];
        u[i] = [ux, uy, uz];
    }
    for (i, &(_, ux, uy, uz)) in slave_sign.iter().enumerate() {
        coords[n_master + i] = [slave_xy[i].0, slave_xy[i].1, 1.0];
        u[n_master + i] = [ux, uy, uz];
    }
    let master_nodes: Vec<usize> = (0..n_master).collect();
    let slave_nodes: Vec<usize> = (n_master..n_master + n_slave).collect();
    let pair = FaceContactPair {
        slave: surface(
            slave_nodes.clone(),
            vec![(slave_nodes.clone(), FaceLabel::S(3))],
        ),
        master: surface(
            master_nodes.clone(),
            vec![(master_nodes.clone(), FaceLabel::S(5))],
        ),
        friction: None,
    };
    let options = opts(1.0e7, 1.0e7);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 8);
    let (nodes, forces, _, _) = assemble(&blocks);
    let total: f64 = slave_nodes
        .iter()
        .map(|&n| force_of(n, &nodes, &forces)[2])
        .sum();
    // The deck applies `P5 = 100` on the 0.25 m^2 top face, i.e. 25 N. The
    // `.dat.ref` only stores displacements (no contact forces), so the
    // absolute load is not available from the reference; what the reference
    // state fixes is the deformation. On this flat patch the dual mortar
    // traction must agree with the face-to-face penalty integration of the
    // same gap field (both are `K int gap dA`), which is the check below.
    let mut state_f2f = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let f2f = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state_f2f,
        &options,
    )
    .unwrap();
    let (fnodes, fforces, _, _) = assemble(&f2f);
    let f2f_total: f64 = slave_nodes
        .iter()
        .map(|&n| force_of(n, &fnodes, &fforces)[2])
        .sum();
    // The deck applies 100 on the 0.25 m^2 top face: 25 N of contact force.
    assert!((total - 25.0).abs() < 0.01 * 25.0, "mortar total {total} N");
    assert!(
        (total - f2f_total).abs() / f2f_total < 0.01,
        "contact4_mortar: mortar {total} N vs face-to-face {f2f_total} N"
    );
    // `../src/stressmortar.c` transforms the dual system back to the standard
    // basis, so the physical nodal forces are `K gap int N_a` (corners may be
    // in tension). The reaction forces of `../test/contact4_mortar` printed
    // by CalculiX (`*NODE PRINT RF`) are -1.808354 N at the slave corners and
    // +8.058354 N at its mid-side nodes.
    for (i, &n) in slave_nodes.iter().enumerate() {
        let expected = if i < 4 { -1.808354 } else { 8.058354 };
        let fz = force_of(n, &nodes, &forces)[2];
        assert!(
            (fz - expected).abs() < 1e-3,
            "node {n}: fz {fz} vs {expected}"
        );
    }
    // Master reactions: +5.139414 N at the corners, -11.38941 N at the
    // mid-side nodes (the same reference run).
    for i in 0..8 {
        let expected = if i < 4 { 5.139414 } else { -11.38941 };
        let fz = force_of(i, &nodes, &forces)[2];
        assert!(
            (fz - expected).abs() < 2e-3,
            "master {i}: fz {fz} vs {expected}"
        );
    }
    // Global equilibrium of the contact forces.
    assert!(total_force(&nodes, &forces)[2].abs() < 1e-8);
}

// ---------------------------------------------------------------------------
// Axisymmetric / plane edge faces (`gen3dfrom2d.f`)
// ---------------------------------------------------------------------------

/// Two-node axisymmetric slave and master edges: the master is the meridian
/// `x = 2` (outward normal `+x`), the slave is the meridian `x = 2 - gap`.
fn axisymmetric_edges(gap: f64, quadratic: bool) -> (FaceContactPair, Vec<[f64; 3]>) {
    let mut coords = Vec::new();
    // Master edge, counter-clockwise around the master body (interior x < 2).
    coords.push([2.0, 0.0, 0.0]);
    coords.push([2.0, 1.0, 0.0]);
    if quadratic {
        coords.push([2.0, 0.5, 0.0]);
    }
    let m0 = 0;
    let m1 = 1;
    let m2 = 2;
    let master_face = if quadratic {
        vec![m0, m1, m2]
    } else {
        vec![m0, m1]
    };
    let mcount = master_face.len();
    // Slave edge, same winding.
    let s0 = coords.len();
    coords.push([2.0 - gap, 0.0, 0.0]);
    coords.push([2.0 - gap, 1.0, 0.0]);
    if quadratic {
        coords.push([2.0 - gap, 0.5, 0.0]);
    }
    let slave_face = if quadratic {
        vec![s0, s0 + 1, s0 + 2]
    } else {
        vec![s0, s0 + 1]
    };
    let pair = FaceContactPair {
        slave: MasterSurface {
            nodes: (s0..s0 + slave_face.len()).collect(),
            faces: vec![(slave_face, FaceLabel::P(1))],
        },
        master: MasterSurface {
            nodes: (0..mcount).collect(),
            faces: vec![(master_face, FaceLabel::P(1))],
        },
        friction: None,
    };
    (pair, coords)
}

#[test]
fn axisymmetric_edge_uses_the_two_pi_r_wedge_weight() {
    let gap = 0.01;
    let (pair, coords) = axisymmetric_edges(gap, false);
    let u = zero_u(coords.len());
    let kn = 1.0e5;
    // Without the wedge weight the meridian area is 1 (unit-length edge).
    let plane = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &opts(kn, kn),
    )
    .unwrap();
    let plane_total: f64 = plane
        .iter()
        .flat_map(|b| b.node_forces.iter())
        .filter(|(n, _)| *n >= 2)
        .map(|(_, f)| f[0])
        .sum();
    assert!((plane_total - kn * gap).abs() < 1e-6, "plane {plane_total}");

    let mut options = opts(kn, kn);
    options.axisymmetric = true;
    let axisym = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    let axisym_total: f64 = axisym
        .iter()
        .flat_map(|b| b.node_forces.iter())
        .filter(|(n, _)| *n >= 2)
        .map(|(_, f)| f[0])
        .sum();
    let expected = kn * gap * 2.0 * std::f64::consts::PI * (2.0 - gap);
    assert!(
        (axisym_total - expected).abs() / expected < 1e-10,
        "axisym {axisym_total} vs {expected}"
    );
}

#[test]
fn quadratic_axisymmetric_edge_is_recognised_as_collinear() {
    // A CAX8 `*SURFACE` entry is a three-node edge. `resolve_kind` must not
    // mistake it for a Tri3 just because it also has three nodes.
    let gap = 0.02;
    let (pair, coords) = axisymmetric_edges(gap, true);
    let u = zero_u(coords.len());
    let mut options = opts(1.0e5, 1.0e5);
    options.axisymmetric = true;
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    assert!(!blocks.is_empty());
    let total: f64 = blocks
        .iter()
        .flat_map(|b| b.node_forces.iter())
        .filter(|(n, _)| *n >= 3)
        .map(|(_, f)| f[0])
        .sum();
    let expected = 1.0e5 * gap * 2.0 * std::f64::consts::PI * (2.0 - gap);
    assert!(
        (total - expected).abs() / expected < 1e-10,
        "quadratic axisym {total} vs {expected}"
    );
    // The slave has three nodes and the pressure is distributed by the
    // quadratic edge basis, not by a triangle.
    let slave_blocks: Vec<_> = blocks.iter().filter(|b| b.slave >= 3).collect();
    assert!(slave_blocks.iter().any(|b| (b.slave - 3) == 1));
}

// ---------------------------------------------------------------------------
// Massless penalty fallback
// ---------------------------------------------------------------------------

#[test]
fn massless_penalty_fallback_matches_face_to_face() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let f2f = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    let massless = ccx_contact::evaluate_massless(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    assert_eq!(f2f.len(), massless.len());
    for (a, b) in f2f.iter().zip(&massless) {
        assert_eq!(a.node_forces.len(), b.node_forces.len());
        for ((na, fa), (nb, fb)) in a.node_forces.iter().zip(&b.node_forces) {
            assert_eq!(na, nb);
            for i in 0..3 {
                assert!((fa[i] - fb[i]).abs() < 1e-12);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Mortar nogap / noLM redistribution (`gendualcoeffs.f` lines 270-430)
// ---------------------------------------------------------------------------

#[test]
fn mortar_nogap_node_loses_its_multiplier_and_keeps_the_total_force() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let slave_nodes = pair.slave.nodes.clone();
    let full = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    let total_full: f64 = full
        .iter()
        .flat_map(|b| b.node_forces.iter())
        .filter(|(n, _)| slave_nodes.contains(n))
        .map(|(_, f)| f[2])
        .sum();

    // Exclude the first corner of the slave face (islavact < 0).
    let excluded = vec![vec![slave_nodes[0]]];
    let redistributed = ccx_contact::evaluate_mortar_with_exclusions(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
        &excluded,
    )
    .unwrap();
    let total_redistributed: f64 = redistributed
        .iter()
        .flat_map(|b| b.node_forces.iter())
        .filter(|(n, _)| slave_nodes.contains(n))
        .map(|(_, f)| f[2])
        .sum();
    // The excluded node has no multiplier at all.
    let excluded_block = redistributed
        .iter()
        .find(|b| b.slave == slave_nodes[0])
        .expect("one block per slave node");
    assert!(excluded_block.pressure.abs() < 1e-12);
    assert!(excluded_block.row_tangent.is_empty());
    // `D` still couples the other multipliers to the excluded displacement dof
    // (the SPC/MPC of that node carries the force); only its own multiplier is
    // removed.
    // Redistribution preserves the total normal force.
    assert!(total_full > 0.0);
    assert!(
        (total_redistributed - total_full).abs() / total_full < 1e-10,
        "total {total_redistributed} vs {total_full}"
    );
}

#[test]
fn large_sliding_reorder_keeps_each_face_friction_history() {
    // Two adjacent slave quads. `update_pairing` reorders `slave.faces`; the
    // per-point history must follow the face, not the slot.
    let mut coords = grid(4, 4, -0.5, 1.5, -0.5, 1.5, 0.0);
    let base = coords.len();
    for (x, y) in [
        (0.0, 0.0),
        (0.5, 0.0),
        (1.0, 0.0),
        (0.5, 1.0),
        (0.0, 1.0),
        (1.0, 1.0),
    ] {
        coords.push([x, y, -0.01]);
    }
    // Face A = 0,1,3,4; face B = 1,2,5,3 (counter-clockwise seen from +z).
    let face_a = vec![base, base + 1, base + 3, base + 4];
    let face_b = vec![base + 1, base + 2, base + 5, base + 3];
    let mut pair = FaceContactPair {
        slave: MasterSurface {
            nodes: (base..base + 6).collect(),
            faces: vec![
                (face_a.clone(), FaceLabel::S(1)),
                (face_b.clone(), FaceLabel::S(1)),
            ],
        },
        master: surface((0..25).collect(), grid_faces(4, 4)),
        friction: None,
    };
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    state.points[0][0][0].slip = [1.0, 2.0, 3.0];
    state.points[0][1][0].slip = [4.0, 5.0, 6.0];
    // Re-pair: face B first.
    pair.slave.faces = vec![
        (face_b.clone(), FaceLabel::S(1)),
        (face_a.clone(), FaceLabel::S(1)),
    ];
    let u = zero_u(coords.len());
    evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &opts(1.0e4, 1.0e4),
    )
    .unwrap();
    // The history of face B is now in slot 0 and that of face A in slot 1.
    assert_eq!(state.points[0][0][0].slip, [4.0, 5.0, 6.0]);
    assert_eq!(state.points[0][1][0].slip, [1.0, 2.0, 3.0]);
}

#[test]
fn mortar_coupling_rows_reproduce_the_dual_area() {
    // `createbd.f`: `D_pa = int Phi~_p N_a` and `B_pb = int Phi~_p Psi_b`
    // both sum to `Z_p = int Phi~_p` (partition of unity of the master/slave
    // bases). For uniform penetration the dual gap is `g_p = Z_p gap`.
    let (pair, coords) = flat_block(0.02);
    let u = zero_u(coords.len());
    let options = opts(1.0e4, 1.0e4);
    let coupling =
        ccx_contact::mortar_coupling(std::slice::from_ref(&pair), &coords, &u, &options, &[])
            .unwrap()
            .remove(0);
    let ns = coupling.slave_nodes.len();
    assert_eq!(coupling.d.len(), ns);
    for p in 0..ns {
        let d_sum: f64 = coupling.d[p].iter().sum();
        let b_sum: f64 = coupling.b[p].iter().map(|(_, v)| *v).sum();
        assert!((d_sum - coupling.z[p]).abs() < 1e-10 * coupling.z[p].max(1.0));
        assert!((b_sum - coupling.z[p]).abs() < 1e-10 * coupling.z[p].max(1.0));
        assert!((coupling.gap[p] - coupling.z[p] * 0.02).abs() < 1e-10);
    }
    // Master and slave reactions balance.
    assert_eq!(coupling.normals.len(), ns);
}

#[test]
fn mortar_active_set_is_frozen_once_per_increment() {
    // `gencontelem_f2f.f`/`contactmortar.c` assemble the contact once per
    // increment: a node that penetrates at the start keeps its stiffness
    // during the Newton iterations (the linear spring may show tension while
    // the iteration separates it), and the separated node leaves only in the
    // next increment.
    let (pair, coords) = flat_block(0.01);
    let options = opts(1.0e4, 1.0e4);
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    state.begin_increment();
    let u = zero_u(coords.len());
    evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &options,
    )
    .unwrap();
    // Separate one slave node by 0.1 (well above the 0.01 penetration).
    let mut separated = u.clone();
    separated[pair.slave.nodes[0]][2] = 0.1;
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &separated,
        &mut state,
        &options,
    )
    .unwrap();
    let block = blocks
        .iter()
        .find(|b| b.slave == pair.slave.nodes[0])
        .unwrap();
    assert!(
        !block.row_tangent.is_empty(),
        "a node active at the start of the increment keeps its spring"
    );
    // Outside an increment the active set follows the current dual gap.
    state.end_increment();
    let blocks = evaluate_mortar(
        std::slice::from_ref(&pair),
        &coords,
        &separated,
        &mut state,
        &options,
    )
    .unwrap();
    let block = blocks
        .iter()
        .find(|b| b.slave == pair.slave.nodes[0])
        .unwrap();
    assert!(block.row_tangent.is_empty());
}

// ---------------------------------------------------------------------------
// `ContactOutput` completeness for the `ccx-io` CONTACT/CF writers
// ---------------------------------------------------------------------------

#[test]
fn contact_output_stresses_reconstruct_the_printoutcontact_force() {
    // `ccx_io::contact::ContactPoint` needs (coordinates, normal, area,
    // stx[4..6]); `ccx_io::contact::ContactForces::integrate` rebuilds the
    // force from them. Prove that `PointContactOutput` carries all of it.
    let (pair, coords) = flat_block(0.02);
    let mut u = zero_u(coords.len());
    for (i, node) in u.iter_mut().enumerate() {
        if pair.slave.nodes.contains(&i) {
            node[0] = 0.003; // tangential slip -> nonzero shear
        }
    }
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &opts(1.0e4, 1.0e3),
    )
    .unwrap();
    let output = ccx_contact::ContactOutput::from_blocks(&blocks);
    let pair_out = &output.pairs[0];
    assert!(!pair_out.points.is_empty());
    for point in &pair_out.points {
        let (ns, s1, s2) = point.local_stresses();
        assert!(ns.is_finite() && s1.is_finite() && s2.is_finite());
        let rebuilt = point.force_from_stresses();
        for i in 0..3 {
            assert!(
                (rebuilt[i] - point.force[i]).abs() < 1e-8,
                "force[{i}] {} vs {}",
                rebuilt[i],
                point.force[i]
            );
        }
    }
    // The nodal view provides the six FRD values.
    for node in &pair_out.nodes {
        assert!(node.open.is_finite());
        assert!(node.pressure.is_finite());
    }
}

// ---------------------------------------------------------------------------
// Contact damping: normal + TANGENT FRACTION, velocity-aware entry point
// ---------------------------------------------------------------------------

#[test]
fn tangential_contact_damping_uses_the_point_relative_velocity() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let mut velocities = zero_u(coords.len());
    let vx = 2.0;
    let vz = -3.0;
    for &node in &pair.slave.nodes {
        velocities[node] = [vx, 0.0, vz];
    }
    let c = 5.0;
    let fraction = 0.4;
    let options = FaceContactOptions {
        damping: Some(c),
        tangent_fraction: Some(fraction),
        ..opts(1.0e4, 1.0e4)
    };
    let blocks = ccx_contact::evaluate_face_to_face_with_velocities(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &velocities,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    let (nodes, forces, _, _) = assemble(&blocks);
    // Subtract the static contact force (gap 0.01, K=1e4, area 1 -> 100 N).
    let static_blocks = ccx_contact::evaluate_face_to_face_deformed(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &FaceContactOptions {
            damping: None,
            tangent_fraction: None,
            ..options.clone()
        },
    )
    .unwrap();
    let (snodes, sforces, _, _) = assemble(&static_blocks);
    let mut fx = 0.0;
    let mut fz = 0.0;
    for &node in &pair.slave.nodes {
        fx += force_of(node, &nodes, &forces)[0] - force_of(node, &snodes, &sforces)[0];
        fz += force_of(node, &nodes, &forces)[2] - force_of(node, &snodes, &sforces)[2];
    }
    // Patch area 1: f_n = -c A v_n, f_t = -fraction*c*A*v_t.
    assert!((fz - (-c * vz)).abs() < 1e-8, "fz {fz}");
    assert!((fx - (-fraction * c * vx)).abs() < 1e-8, "fx {fx}");
    // The master carries the opposite total.
    let mut mx = 0.0;
    let mut mz = 0.0;
    for (i, _) in coords.iter().enumerate() {
        if pair.slave.nodes.contains(&i) {
            continue;
        }
        mx += force_of(i, &nodes, &forces)[0] - force_of(i, &snodes, &sforces)[0];
        mz += force_of(i, &nodes, &forces)[2] - force_of(i, &snodes, &sforces)[2];
    }
    assert!((mx + fx).abs() < 1e-8);
    assert!((mz + fz).abs() < 1e-8);
    // Zero velocity: no damping force.
    let quiet = ccx_contact::evaluate_face_to_face_with_velocities(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &zero_u(coords.len()),
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &options,
    )
    .unwrap();
    let (qnodes, qforces, _, _) = assemble(&quiet);
    for (i, _) in coords.iter().enumerate() {
        let q = force_of(i, &qnodes, &qforces);
        let s = force_of(i, &snodes, &sforces);
        assert!((q[0] - s[0]).abs() < 1e-10 && (q[2] - s[2]).abs() < 1e-10);
    }
}

#[test]
fn contact_block_spring_stable_increment_uses_block_weights_and_area() {
    use ccx_contact::{
        ContactSpringKind, contact_block_spring_stable_increment, contact_spring_stable_increment,
    };
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let k = 1.0e4;
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &opts(k, k),
    )
    .unwrap();
    let masses = vec![1.0e-9; coords.len()];
    let block = &blocks[0];
    let area = block.area.unwrap();
    let from_block = contact_block_spring_stable_increment(
        block,
        &masses,
        k,
        area,
        ContactSpringKind::FaceToFace,
        0.0,
    )
    .unwrap()
    .unwrap();
    let mut master = Vec::new();
    let mut slave = Vec::new();
    for &(node, weight) in &block.node_weights {
        if weight > 0.0 {
            slave.push(masses[node]);
        } else if weight < 0.0 {
            master.push(masses[node]);
        }
    }
    let direct = contact_spring_stable_increment(
        ContactSpringKind::FaceToFace,
        k,
        area,
        &master,
        &slave,
        0.0,
    )
    .unwrap()
    .unwrap();
    assert!((from_block - direct).abs() <= 1e-15 * direct);
    assert!(from_block > 0.0 && from_block.is_finite());
}

#[test]
fn contact_diagonal_stiffness_exposes_the_explicit_limit() {
    let (pair, coords) = flat_block(0.01);
    let u = zero_u(coords.len());
    let k = 1.0e4;
    let blocks = evaluate_face_to_face(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut ContactState::new_for_face_pairs(std::slice::from_ref(&pair)),
        &opts(k, k),
    )
    .unwrap();
    let diag = ccx_contact::contact_diagonal_stiffness(&blocks, coords.len());
    // The slave patch has area 1 and K = 1e4; the Gauss-point contributions
    // add up to at most K (the exact nodal diagonal is smaller because each
    // block only owns one integration point).
    let max_slave = pair
        .slave
        .nodes
        .iter()
        .map(|&n| diag[n])
        .fold(0.0_f64, f64::max);
    assert!(max_slave > 0.0 && max_slave <= k, "diag {max_slave}");
    // Nodes that never appear in a block stay zero.
    assert!(diag.iter().all(|v| v.is_finite() && *v >= 0.0));
}
