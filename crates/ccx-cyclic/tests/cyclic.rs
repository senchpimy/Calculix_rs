//! Integration tests for `ccx-cyclic`.
//!
//! The reference for the pairing, the rotation matrix and the coupling
//! equations is `src/cyclicsymmetrymodels.f` + `src/generatecycmpcs.f`; see
//! the crate documentation. The test geometry follows the decks
//! (`test/greencyc1.inp`: axis through (0,0,0) and (1,0,0), `N=12`, 30°
//! sectors, axis along x) but with a handful of hand-computed nodes so that
//! every coefficient is checkable by hand.

use ccx_cyclic::{
    CyclicError, CyclicMap, CyclicOptions, CyclicSides, build_map, cyclic_equations,
    expand_displacements, expand_to_full,
};
use ccx_model::Equation;

const TOL: f64 = 1e-9;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn assert_close(actual: f64, expected: f64, eps: f64) {
    assert!(
        (actual - expected).abs() <= eps,
        "expected {expected:.17e}, got {actual:.17e} (|diff| = {:.3e} > {eps:.1e})",
        (actual - expected).abs()
    );
}

fn assert_vec_close(actual: [f64; 3], expected: [f64; 3], eps: f64) {
    for i in 0..3 {
        assert_close(actual[i], expected[i], eps);
    }
}

/// Coefficient of `(node, dof)` in an equation (0.0 when absent).
fn coef(eq: &Equation, node: usize, dof: usize) -> f64 {
    eq.terms
        .iter()
        .filter(|t| t.node == node && t.dof == dof)
        .map(|t| t.coef)
        .sum()
}

fn mat_vec(m: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Right-handed rotation of `angle_deg` about the *unit* vector `axis`.
/// Written out independently of the crate (Rodrigues) so that the tests do not
/// verify the implementation with itself.
fn rodrigues(angle_deg: f64, axis: [f64; 3]) -> [[f64; 3]; 3] {
    let a = angle_deg.to_radians();
    let (c, s) = (a.cos(), a.sin());
    let t = 1.0 - c;
    let [x, y, z] = axis;
    [
        [c + t * x * x, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, c + t * y * y, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, c + t * z * z],
    ]
}

/// Quarter sector around +z (left at 0°, right at 90°), plus one node on the
/// axis that is shared by both sides.
///
/// ```text
/// 0: (2,0,0) left   outer
/// 1: (1,0,0) left   inner
/// 2: (0,2,0) right  outer
/// 3: (0,1,0) right  inner
/// 4: (0,0,3) on the axis (both sides)
/// ```
fn quarter() -> (Vec<[f64; 3]>, CyclicSides, CyclicOptions) {
    let coords = vec![
        [2.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 3.0],
    ];
    let sides = CyclicSides::new(vec![0, 1, 4], vec![2, 3, 4]);
    let opts = CyclicOptions::new(4, [0.0; 3], [0.0, 0.0, 1.0], TOL);
    (coords, sides, opts)
}

// ---------------------------------------------------------------------------
// Pairing and rotation
// ---------------------------------------------------------------------------

#[test]
fn quarter_sector_pairs_nodes_and_builds_the_rotation() {
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");

    assert_eq!(map.pairs, vec![(0, 2), (1, 3)]);
    assert!(map.unmatched_left.is_empty());
    assert!(map.unmatched_right.is_empty());
    assert!(map.is_complete());
    assert_eq!(map.len(), 2);
    assert_eq!(map.right_of(0), Some(2));
    assert_eq!(map.left_of(3), Some(1));
    assert_eq!(map.right_of(99), None);

    // Sector angle defaults to 360/4 = 90°:  R = [[0,-1,0],[1,0,0],[0,0,1]].
    assert_close(coef_rot(&map, 0, 0), 0.0, 1e-15);
    assert_close(coef_rot(&map, 0, 1), -1.0, 1e-15);
    assert_close(coef_rot(&map, 1, 0), 1.0, 1e-15);
    assert_close(coef_rot(&map, 1, 1), 0.0, 1e-15);
    assert_close(coef_rot(&map, 2, 2), 1.0, 1e-15);
    // R maps the left node exactly onto the right node.
    assert_vec_close(mat_vec(map.rotation, coords[0]), coords[2], 1e-15);
    assert_vec_close(mat_vec(map.rotation, coords[1]), coords[3], 1e-15);
}

fn coef_rot(map: &CyclicMap, i: usize, j: usize) -> f64 {
    map.rotation[i][j]
}

#[test]
fn explicit_angle_is_used_and_the_rotation_is_orthonormal() {
    // 30° sectors around +x, exactly like test/greencyc1.inp (axis (0,0,0)-(1,0,0)).
    let angle = 30.0_f64;
    let coords = vec![
        [0.1, 1.0, 0.0],
        [0.05, 1.0, 0.0],
        [0.1, angle.to_radians().cos(), angle.to_radians().sin()],
        [0.05, angle.to_radians().cos(), angle.to_radians().sin()],
    ];
    let sides = CyclicSides::new(vec![0, 1], vec![2, 3]);
    let opts = CyclicOptions {
        angle_deg: 30.0,
        ..CyclicOptions::new(12, [0.0; 3], [1.0, 0.0, 0.0], 1e-10)
    };
    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(map.pairs, vec![(0, 2), (1, 3)]);

    let expected = rodrigues(30.0, [1.0, 0.0, 0.0]);
    for (i, row) in expected.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            assert_close(map.rotation[i][j], value, 1e-15);
        }
    }
    // R^T R = I and det R = +1 (a proper rotation, required for axial vectors).
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for row in &map.rotation {
                s += row[i] * row[j];
            }
            assert_close(s, if i == j { 1.0 } else { 0.0 }, 1e-14);
        }
    }
    let det = dot(cross(map.rotation[0], map.rotation[1]), map.rotation[2]);
    assert_close(det, 1.0, 1e-14);

    // A wrong angle (e.g. N=9 => 40°) leaves the nodes unmatched, which is how
    // CalculiX's geometric angle check (1 %, cyclicsymmetrymodels.f:782-798)
    // shows up in this API.
    let wrong = CyclicOptions {
        angle_deg: 40.0,
        ..opts
    };
    let bad = build_map(&coords, &sides, &wrong).expect("map");
    assert_eq!(bad.pairs.len(), 0);
    assert_eq!(bad.unmatched_left, vec![0, 1]);
    assert_eq!(bad.unmatched_right, vec![2, 3]);
}

#[test]
fn pairing_survives_translation_scaling_and_rotation_of_the_whole_setup() {
    let (coords, sides, opts) = quarter();
    let reference = build_map(&coords, &sides, &opts).expect("map");

    // Rigid transform of the model *and* the axis: Q (rotation) plus t.
    let q = rodrigues(37.0, {
        let v = [1.0, 2.0, 3.0];
        let n = dot(v, v).sqrt();
        [v[0] / n, v[1] / n, v[2] / n]
    });
    let t = [5.0, -3.0, 2.0];
    let moved: Vec<[f64; 3]> = coords
        .iter()
        .map(|&x| {
            let y = mat_vec(q, x);
            [y[0] + t[0], y[1] + t[1], y[2] + t[2]]
        })
        .collect();
    let moved_opts = CyclicOptions {
        // Non-unit axis on purpose: it must be normalised internally.
        axis_dir: mat_vec(q, [0.0, 0.0, 7.0]),
        axis_point: t,
        ..opts
    };
    let map = build_map(&moved, &sides, &moved_opts).expect("map");
    assert_eq!(map.pairs, reference.pairs);
    assert!(map.is_complete());

    // rotation' = Q R Q^T
    for i in 0..3 {
        for j in 0..3 {
            let mut value = 0.0;
            for k in 0..3 {
                for l in 0..3 {
                    value += q[i][k] * reference.rotation[k][l] * q[j][l];
                }
            }
            assert_close(map.rotation[i][j], value, 1e-14);
        }
    }

    // Reversing the axis direction reverses the rotation, so a right side at
    // -90° must be used then (the pairing is direction aware).
    let flipped = CyclicOptions {
        axis_dir: [0.0, 0.0, -1.0],
        ..opts
    };
    let flipped_coords = vec![[2.0, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0, -1.0, 0.0]];
    let flipped_sides = CyclicSides::new(vec![0], vec![1, 2]);
    let map = build_map(&flipped_coords, &flipped_sides, &flipped).expect("map");
    assert_eq!(map.pairs, vec![(0, 1)]);
    assert_eq!(map.unmatched_right, vec![2]);
}

#[test]
fn nodes_on_the_axis_are_ignored() {
    // Node 4 lies on the axis and is listed on both sides; it must neither be
    // paired nor reported as unmatched (generatecycmpcs.f:75-79).
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");
    assert!(!map.pairs.iter().any(|&(l, r)| l == 4 || r == 4));
    assert!(!map.unmatched_left.contains(&4));
    assert!(!map.unmatched_right.contains(&4));

    // Only axis nodes on both sides: an empty but valid map.
    let axis_only = CyclicSides::new(vec![4], vec![4]);
    let map = build_map(&coords, &axis_only, &opts).expect("map");
    assert!(map.is_empty());
    assert!(map.is_complete());
    assert!(cyclic_equations(&map, 3, 1e-12).expect("eqs").is_empty());

    // A node lying "on both sides" *off* the axis is ambiguous and rejected
    // (here node 0 at radius 2 is put on both sides).
    let overlapping = CyclicSides::new(vec![0, 1], vec![0, 2]);
    assert_eq!(
        build_map(&coords, &overlapping, &opts),
        Err(CyclicError::NodeOnBothSides { node: 0 })
    );
}

#[test]
fn single_sector_is_the_identity() {
    // One sector = a full revolution: the left and right sides are the same
    // ring, every node pairs with itself and no constraint is generated.
    let coords = vec![
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
    ];
    let sides = CyclicSides::new(vec![0, 1, 2, 3], vec![0, 1, 2, 3]);
    let opts = CyclicOptions::new(1, [0.0; 3], [0.0, 0.0, 1.0], TOL);
    assert_close(opts.sector_angle_deg().expect("angle"), 360.0, 1e-12);

    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(map.pairs, vec![(0, 0), (1, 1), (2, 2), (3, 3)]);
    assert_close(map.rotation[0][0], 1.0, 1e-15);
    assert_close(map.rotation[0][1], 0.0, 1e-15);
    assert_close(map.rotation[1][0], 0.0, 1e-15);
    assert_close(map.rotation[2][2], 1.0, 1e-15);

    assert!(cyclic_equations(&map, 3, 1e-12).expect("eqs").is_empty());
    assert!(cyclic_equations(&map, 6, 1e-12).expect("eqs").is_empty());

    // Expansion into one sector returns the input unchanged (copy 0 verbatim).
    let u = vec![
        [0.1, 0.0, 0.0],
        [0.0, 0.2, 0.0],
        [-0.3, 0.0, 0.0],
        [0.0, 0.0, 0.4],
    ];
    let (c, d) = expand_to_full(&coords, &u, &opts).expect("expand");
    assert_eq!(c, coords);
    assert_eq!(d, u);
}

// ---------------------------------------------------------------------------
// Equations
// ---------------------------------------------------------------------------

#[test]
fn quarter_sector_equations_have_exact_coefficients() {
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");
    let eqs = cyclic_equations(&map, 3, 1e-12).expect("eqs");
    assert_eq!(eqs.len(), 6, "2 pairs x 3 translations");

    // R = [[0,-1,0],[1,0,0],[0,0,1]];  u_right - R u_left = 0.
    // Pair (0, 2), dof x: u2x - (0*u0x - 1*u0y + 0*u0z) = 0
    let ex = &eqs[0];
    assert_eq!(ex.terms[0].node, 2);
    assert_eq!(ex.terms[0].dof, 0);
    assert_close(ex.terms[0].coef, 1.0, 0.0);
    assert_close(coef(ex, 0, 0), 0.0, 1e-15);
    assert_close(coef(ex, 0, 1), 1.0, 1e-15);
    assert_close(coef(ex, 0, 2), 0.0, 1e-15);
    assert_eq!(ex.terms.len(), 2, "the ~1e-17 entries are dropped");

    // dof y: u2y - u0x = 0.
    let ey = &eqs[1];
    assert_eq!((ey.terms[0].node, ey.terms[0].dof), (2, 1));
    assert_close(coef(ey, 0, 0), -1.0, 1e-15);
    assert_close(coef(ey, 0, 1), 0.0, 1e-15);

    // dof z: u2z - u0z = 0.
    let ez = &eqs[2];
    assert_eq!((ez.terms[0].node, ez.terms[0].dof), (2, 2));
    assert_close(coef(ez, 0, 2), -1.0, 1e-15);

    // Same three rows for the second pair (1, 3).
    assert_eq!((eqs[3].terms[0].node, eqs[3].terms[0].dof), (3, 0));
    assert_close(coef(&eqs[3], 1, 1), 1.0, 1e-15);
    assert_close(coef(&eqs[4], 1, 0), -1.0, 1e-15);
    assert_close(coef(&eqs[5], 1, 2), -1.0, 1e-15);

    // The constraint is exactly satisfied by a rigid rotation of the sector.
    let omega = 0.25_f64; // arbitrary amplitude
    let u: Vec<[f64; 3]> = coords
        .iter()
        .map(|p| [-omega * p[1], omega * p[0], 0.0])
        .collect();
    for eq in &eqs {
        let residual: f64 = eq.terms.iter().map(|t| t.coef * u[t.node][t.dof]).sum();
        assert_close(residual, 0.0, 1e-14);
    }
}

#[test]
fn unmatched_nodes_are_reported_and_block_the_equations() {
    let (coords, _, opts) = quarter();
    // The right inner node (3) is missing: node 1 and node 3 cannot pair.
    let sides = CyclicSides::new(vec![0, 1], vec![2]);
    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(map.pairs, vec![(0, 2)]);
    assert_eq!(map.unmatched_left, vec![1]);
    assert!(map.unmatched_right.is_empty());
    assert!(!map.is_complete());

    assert_eq!(
        cyclic_equations(&map, 3, 1e-12),
        Err(CyclicError::UnmatchedNodes {
            left: 1,
            right: 0,
            first_left: Some(1),
            first_right: None,
        })
    );

    // A right node without a left counterpart is reported the same way
    // (setting up the sector the other way round).
    let sides = CyclicSides::new(vec![0], vec![2, 3]);
    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(map.pairs, vec![(0, 2)]);
    assert_eq!(map.unmatched_right, vec![3]);
}

#[test]
fn tolerance_controls_the_pairing() {
    let (mut coords, sides, opts) = quarter();
    // Move the right side radially outwards by 1e-3.
    for node in [2usize, 3] {
        let scale = 1.0 + 1e-3 / (coords[node][1]);
        coords[node][1] *= scale;
    }

    let strict = CyclicOptions {
        tolerance: 1e-6,
        ..opts
    };
    let map = build_map(&coords, &sides, &strict).expect("map");
    assert!(map.pairs.is_empty());
    assert_eq!(map.unmatched_left, vec![0, 1]);
    assert_eq!(map.unmatched_right, vec![2, 3]);

    let loose = CyclicOptions {
        tolerance: 1e-2,
        ..opts
    };
    let map = build_map(&coords, &sides, &loose).expect("map");
    assert_eq!(map.pairs, vec![(0, 2), (1, 3)]);
    assert!(map.is_complete());
}

#[test]
fn invalid_input_is_rejected_with_context() {
    let (coords, sides, opts) = quarter();

    assert_eq!(
        build_map(&coords, &CyclicSides::default(), &opts),
        Err(CyclicError::EmptySides)
    );
    assert_eq!(
        build_map(
            &coords,
            &sides,
            &CyclicOptions {
                tolerance: 0.0,
                ..opts
            }
        ),
        Err(CyclicError::InvalidTolerance { tolerance: 0.0 })
    );
    // NaN never compares equal to itself, hence `matches!`.
    assert!(matches!(
        build_map(&coords, &sides, &CyclicOptions { tolerance: f64::NAN, ..opts }),
        Err(CyclicError::InvalidTolerance { tolerance }) if tolerance.is_nan()
    ));
    assert_eq!(
        build_map(&coords, &sides, &CyclicOptions { sectors: 0, ..opts }),
        Err(CyclicError::NoSectors)
    );
    assert_eq!(
        build_map(
            &coords,
            &sides,
            &CyclicOptions {
                axis_dir: [0.0; 3],
                ..opts
            }
        ),
        Err(CyclicError::ZeroAxis)
    );
    assert_eq!(
        build_map(
            &coords,
            &sides,
            &CyclicOptions {
                angle_deg: 400.0,
                ..opts
            }
        ),
        Err(CyclicError::InvalidAngle { angle: 400.0 })
    );
    assert_eq!(
        build_map(&coords, &CyclicSides::new(vec![0, 99], vec![2]), &opts),
        Err(CyclicError::NodeOutOfRange { node: 99, nodes: 5 })
    );
    assert_eq!(
        build_map(&coords, &CyclicSides::new(vec![0, 0], vec![2]), &opts),
        Err(CyclicError::DuplicateSideNode {
            node: 0,
            side: "left"
        })
    );
    assert_eq!(
        build_map(&coords, &CyclicSides::new(vec![0], vec![2, 2]), &opts),
        Err(CyclicError::DuplicateSideNode {
            node: 2,
            side: "right"
        })
    );

    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(
        cyclic_equations(&map, 2, 1e-12),
        Err(CyclicError::UnsupportedDofs { dofs_per_node: 2 })
    );
    assert_eq!(
        cyclic_equations(&map, 3, -1.0),
        Err(CyclicError::InvalidTolerance { tolerance: -1.0 })
    );
    assert_eq!(
        expand_to_full(&coords, &coords[..3], &opts),
        Err(CyclicError::LengthMismatch {
            nodes: 5,
            values: 3
        })
    );
    assert_eq!(
        expand_to_full(&coords, &coords, &CyclicOptions { sectors: 0, ..opts }),
        Err(CyclicError::NoSectors)
    );
    // Map referring to nodes that are not in the coordinate array.
    let bogus = CyclicMap {
        pairs: vec![(0, 42)],
        rotation: map.rotation,
        unmatched_left: Vec::new(),
        unmatched_right: Vec::new(),
    };
    assert_eq!(
        expand_displacements(&coords, &coords, &bogus, &opts),
        Err(CyclicError::NodeOutOfRange { nodes: 5, node: 42 })
    );

    // "Not given" sector angles fall back to 360/sectors (CalculiX `N=`).
    for angle in [0.0, -30.0, f64::INFINITY] {
        let mut o = opts;
        o.angle_deg = angle;
        assert_close(o.sector_angle_deg().expect("angle"), 90.0, 1e-12);
    }
}

#[test]
fn rotational_and_scalar_dofs() {
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");

    // 6 dofs per node: translations 0..2 and rotations 3..5, both with R.
    let eqs = cyclic_equations(&map, 6, 1e-12).expect("eqs");
    assert_eq!(eqs.len(), 2 * 6);
    // First rotational row of pair (0,2), dof 3 (about x):
    // theta_right,x - (0*theta_l,x - 1*theta_l,y + 0*theta_l,z) = 0.
    let rx = &eqs[3];
    assert_eq!((rx.terms[0].node, rx.terms[0].dof), (2, 3));
    assert_close(rx.terms[0].coef, 1.0, 0.0);
    assert_close(coef(rx, 0, 3), 0.0, 1e-15);
    assert_close(coef(rx, 0, 4), 1.0, 1e-15);
    // dof 4 (about y): theta_r,y - (-1 * theta_l,x) = 0.
    let ry = &eqs[4];
    assert_eq!((ry.terms[0].node, ry.terms[0].dof), (2, 4));
    assert_close(coef(ry, 0, 3), -1.0, 1e-15);
    assert_close(coef(ry, 0, 5), 0.0, 1e-15);
    // dof 5 (about z, the axis): pure equality.
    let rz = &eqs[5];
    assert_eq!((rz.terms[0].node, rz.terms[0].dof), (2, 5));
    assert_close(coef(rz, 0, 5), -1.0, 1e-15);
    // Rotations must never leak into translations.
    assert_eq!(coef(&eqs[0], 0, 3), 0.0);
    assert_eq!(coef(&eqs[3], 0, 0), 0.0);

    // 4 dofs: 3 translations + one scalar (temperature/pressure), the scalar
    // uses the plain +1/-1 coupling of generatecycmpcs.f:314-467.
    let eqs = cyclic_equations(&map, 4, 1e-12).expect("eqs");
    assert_eq!(eqs.len(), 2 * 4);
    assert_eq!(eqs[3].terms.len(), 2);
    assert_eq!((eqs[3].terms[0].node, eqs[3].terms[0].dof), (2, 3));
    assert_close(eqs[3].terms[0].coef, 1.0, 0.0);
    assert_eq!((eqs[3].terms[1].node, eqs[3].terms[1].dof), (0, 3));
    assert_close(eqs[3].terms[1].coef, -1.0, 0.0);

    let eqs = cyclic_equations(&map, 5, 1e-12).expect("eqs");
    assert_eq!(eqs.len(), 2 * 5);
    // A large coefficient tolerance must not degenerate the row into
    // u_right = 0: the dominant coefficient is always kept.
    let eqs = cyclic_equations(&map, 3, 2.0).expect("eqs");
    assert_eq!(eqs.len(), 6);
    assert_eq!(eqs[0].terms.len(), 2);
    assert_close(coef(&eqs[0], 0, 1), 1.0, 1e-15);
}

// ---------------------------------------------------------------------------
// Expansion
// ---------------------------------------------------------------------------

#[test]
fn expansion_of_a_linear_field_and_seam_continuity() {
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");
    let n = coords.len();

    // Radial expansion u = 0.1 x is a cyclic field: u(R x) = R u(x).
    let u: Vec<[f64; 3]> = coords
        .iter()
        .map(|x| [0.1 * x[0], 0.1 * x[1], 0.1 * x[2]])
        .collect();
    let (full_x, full_u) = expand_to_full(&coords, &u, &opts).expect("expand");
    assert_eq!(full_x.len(), 4 * n);
    assert_eq!(full_u.len(), 4 * n);

    // Copy 0 is verbatim.
    assert_eq!(&full_x[..n], &coords[..]);
    assert_eq!(&full_u[..n], &u[..]);

    // Copy 1 is the 90° rotation of the datum sector.
    let r90 = rodrigues(90.0, [0.0, 0.0, 1.0]);
    for i in 0..n {
        assert_vec_close(full_x[n + i], mat_vec(r90, coords[i]), 1e-15);
        assert_vec_close(full_u[n + i], mat_vec(r90, u[i]), 1e-15);
    }
    assert_vec_close(full_x[n], [-0.0, 2.0, 0.0], 1e-15);
    assert_vec_close(full_x[2 * n], [-2.0, 0.0, 0.0], 1e-15);
    assert_vec_close(full_x[3 * n + 1], [0.0, -1.0, 0.0], 1e-15);

    // Seam: right node of copy k coincides with left node of copy k+1, and so
    // does the displacement there (no duplicated/torn nodes).
    for k in 0..4 {
        for &(left, right) in &map.pairs {
            let a = k * n + right;
            let b = ((k + 1) % 4) * n + left;
            assert_vec_close(full_x[a], full_x[b], 1e-14);
            assert_vec_close(full_u[a], full_u[b], 1e-14);
        }
    }

    // expand_displacements returns the same nodes in the same (copy-major)
    // order, and verifies the seams.
    let pairs = expand_displacements(&coords, &u, &map, &opts).expect("expand");
    assert_eq!(pairs.len(), 4 * n);
    for (i, (x, d)) in pairs.iter().enumerate() {
        assert_eq!(*x, full_x[i]);
        assert_eq!(*d, full_u[i]);
    }
    assert_eq!(pairs[0], (coords[0], u[0]));
}

#[test]
fn expanded_axis_nodes_are_duplicated_per_sector() {
    let (coords, _, opts) = quarter();
    let u = vec![[0.0; 3]; coords.len()];
    let (full_x, _) = expand_to_full(&coords, &u, &opts).expect("expand");
    // Node 4 is on the axis: its four copies coincide.
    for k in 0..4 {
        assert_vec_close(full_x[k * coords.len() + 4], [0.0, 0.0, 3.0], 1e-15);
    }
}

#[test]
fn an_incoherent_seam_is_detected() {
    let (coords, sides, opts) = quarter();
    let map = build_map(&coords, &sides, &opts).expect("map");

    let mut u: Vec<[f64; 3]> = coords
        .iter()
        .map(|x| [0.1 * x[0], 0.1 * x[1], 0.0])
        .collect();
    // Corrupt the right-side node 2; the seam to the next sector tears.
    u[2] = [0.0, 0.5, 0.0];
    match expand_displacements(&coords, &u, &map, &opts) {
        Err(CyclicError::SeamMismatch {
            left,
            right,
            sector,
            distance,
        }) => {
            assert_eq!((left, right), (0, 2));
            assert_eq!(sector, 0);
            assert!(distance > 1e-3, "distance {distance}");
        }
        other => panic!("expected SeamMismatch, got {other:?}"),
    }
}

#[test]
fn multi_sector_expansion_is_deterministic() {
    let (coords, sides, opts) = quarter();
    let u: Vec<[f64; 3]> = coords.iter().map(|x| [0.01 * x[2], 0.0, 0.0]).collect();

    let a = build_map(&coords, &sides, &opts).expect("map");
    let b = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(a, b);
    assert_eq!(
        cyclic_equations(&a, 6, 1e-12).expect("eqs"),
        cyclic_equations(&b, 6, 1e-12).expect("eqs")
    );

    let first = expand_to_full(&coords, &u, &opts).expect("expand");
    let second = expand_to_full(&coords, &u, &opts).expect("expand");
    assert_eq!(first.0, second.0);
    assert_eq!(first.1, second.1);

    // 8 sectors of 45°: 8 n nodes, and copy 7 is a 315° rotation.
    let fine = CyclicOptions::new(8, [0.0; 3], [0.0, 0.0, 1.0], TOL);
    let (x8, _) = expand_to_full(&coords, &u, &fine).expect("expand");
    assert_eq!(x8.len(), 8 * coords.len());
    let r315 = rodrigues(315.0, [0.0, 0.0, 1.0]);
    assert_vec_close(x8[7 * coords.len()], mat_vec(r315, coords[0]), 1e-14);
}

#[test]
fn translation_of_the_axis_moves_the_expanded_copies() {
    // Axis through (10, 0, 0) along z; sector from 90° to 180°.
    let origin = [10.0, 0.0, 0.0];
    let coords = vec![
        [10.0, 1.0, 0.0], // left  (angle 90° w.r.t. the axis)
        [9.0, 0.0, 0.0],  // right (angle 180°)
    ];
    let sides = CyclicSides::new(vec![0], vec![1]);
    let opts = CyclicOptions::new(4, origin, [0.0, 0.0, 1.0], TOL);
    let map = build_map(&coords, &sides, &opts).expect("map");
    assert_eq!(map.pairs, vec![(0, 1)]);
    assert_vec_close(
        mat_vec(map.rotation, [1.0, 0.0, 0.0]),
        [0.0, 1.0, 0.0],
        1e-15,
    );

    let u = vec![[0.1, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let (x, d) = expand_to_full(&coords, &u, &opts).expect("expand");
    // Copy 1 is the 90° continuation of the datum sector: node 0 moves from
    // ring angle 90° to 180° (i.e. onto node 1's position) and its radial
    // displacement is rotated with it.
    assert_vec_close(x[2], [9.0, 0.0, 0.0], 1e-14);
    assert_vec_close(d[2], [0.0, 0.1, 0.0], 1e-15);
}
