//! Spring element tests: stiffness, direction, 2-D/3-D, error handling.

use ccx_elements3::{
    Elem3Error, SpringKind, spring_dofs_per_node, spring_node_count, spring_stiffness,
    spring_stiffness_geometric,
};

fn mul(n: usize, k: &[f64], u: &[f64]) -> Vec<f64> {
    let mut f = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            f[i] += k[i * n + j] * u[j];
        }
    }
    f
}

#[test]
fn spring1_acts_on_the_requested_dof_only() {
    // test/spring6.inp: SPRING1 on dof 1, k = 10, F = 1 -> u = 0.1.
    let coords = [[0.0, 0.0, 0.0]];
    let k = spring_stiffness(SpringKind::Spring1, &coords, 10.0, Some(1)).unwrap();
    assert_eq!(k.len(), 9);
    let f = mul(3, &k, &[0.1, 0.0, 0.0]);
    assert!((f[0] - 1.0).abs() < 1e-12);
    assert_eq!(f[1], 0.0);
    assert_eq!(f[2], 0.0);
    assert_eq!(spring_dofs_per_node(SpringKind::Spring1), 3);
    assert_eq!(spring_node_count(SpringKind::Spring1), 1);
}

#[test]
fn spring2_two_dimensional_axial_direction() {
    // Two nodes in the x-y plane, dof 2 (y): 2-D spring.
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = spring_stiffness(SpringKind::Spring2, &coords, 40.0, Some(2)).unwrap();
    assert_eq!(k.len(), 36);
    // Node 1 y is index 1, node 2 y is index 4.
    assert_eq!(k[6 + 1], 40.0);
    assert_eq!(k[6 + 4], -40.0);
    assert_eq!(k[4 * 6 + 1], -40.0);
    assert_eq!(k[4 * 6 + 4], 40.0);
    // No coupling with x or z.
    for i in [0usize, 2, 3, 5] {
        for j in 0..6 {
            assert_eq!(k[i * 6 + j], 0.0);
        }
    }
    // A relative elongation of 0.25 gives +-10.
    let f = mul(6, &k, &[0.0, 0.0, 0.0, 0.0, 0.25, 0.0]);
    assert!((f[1] + 10.0).abs() < 1e-12);
    assert!((f[4] - 10.0).abs() < 1e-12);
}

#[test]
fn springa_three_dimensional_diagonal() {
    // n = (1,1,1)/sqrt(3), k = 30 -> every entry of k n n^T is 10.
    let coords = [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]];
    let k = spring_stiffness(SpringKind::SpringA, &coords, 30.0, None).unwrap();
    for i in 0..3 {
        for j in 0..3 {
            let expected = 10.0;
            assert!((k[i * 6 + j] - expected).abs() < 1e-12);
            assert!((k[(3 + i) * 6 + (3 + j)] - expected).abs() < 1e-12);
            assert!((k[i * 6 + (3 + j)] + expected).abs() < 1e-12);
            assert!((k[(3 + i) * 6 + j] + expected).abs() < 1e-12);
        }
    }
    // Axial strain: F = k * elongation along n.
    let u = [0.0, 0.0, 0.0, 0.03, 0.03, 0.03];
    let f = mul(6, &k, &u);
    // extension = 0.03*sqrt(3); F = 30*0.03*sqrt(3) along n, so each
    // cartesian component is 30*0.03 = 0.9.
    for i in 0..3 {
        assert!((f[i] + 0.9).abs() < 1e-9);
        assert!((f[3 + i] - 0.9).abs() < 1e-9);
    }
}

#[test]
fn springa_two_dimensional_in_plane() {
    // Nodes in the x-y plane: the direction automatically stays in-plane.
    let coords = [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    let k = spring_stiffness(SpringKind::SpringA, &coords, 50.0, None).unwrap();
    let n = [0.6, 0.8, 0.0];
    for i in 0..3 {
        for j in 0..3 {
            let expected = 50.0 * n[i] * n[j];
            assert!((k[i * 6 + j] - expected).abs() < 1e-12);
        }
    }
}

#[test]
fn springa_geometric_tangent_converges_to_force_equilibrium() {
    // test/spring1.inp: SPRINGA, k = 10, F = 1 on node 2 along x.
    // Newton iterations on f(u) = k (L(u) - L0) - F with the consistent
    // geometric tangent of src/springstiff_n2f.f.
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k: f64 = 10.0;
    let load: f64 = 1.0;
    let mut u = [0.0; 6];
    for _ in 0..20 {
        let l0 = 1.0;
        let l = l0 + u[3];
        let f = k * (l - l0) - load;
        if f.abs() < 1e-13 {
            break;
        }
        let kt = spring_stiffness_geometric(SpringKind::SpringA, &coords, k, None, &u).unwrap();
        u[3] -= f / kt[3 * 6 + 3];
    }
    // Exactly u = F/k = 0.1 (test/spring1.dat.ref, test/spring6.dat.ref).
    assert!((u[3] - 0.1).abs() < 1e-12);
}

#[test]
fn error_cases() {
    let coords1 = [[0.0, 0.0, 0.0]];
    let coords2 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];

    assert!(matches!(
        spring_stiffness(SpringKind::Spring1, &coords2, 1.0, Some(1)),
        Err(Elem3Error::NodeCount {
            expected: 1,
            got: 2,
            ..
        })
    ));
    assert!(
        matches!(
            spring_stiffness(SpringKind::SpringA, &coords1, 1.0, None),
            Err(Elem3Error::NodeCount {
                expected: 2,
                got: 1,
                ..
            })
        ),
        "SPRINGA needs two nodes"
    );
    assert!(matches!(
        spring_stiffness(SpringKind::SpringA, &coords2, 0.0, None),
        Err(Elem3Error::InvalidStiffness { .. })
    ));
    assert!(matches!(
        spring_stiffness(SpringKind::SpringA, &coords2, f64::NAN, None),
        Err(Elem3Error::InvalidStiffness { .. })
    ));
    let same = [[1.0, 1.0, 1.0], [1.0, 1.0, 1.0]];
    assert!(matches!(
        spring_stiffness(SpringKind::SpringA, &same, 1.0, None),
        Err(Elem3Error::Degenerate { .. })
    ));
    let nan = [[0.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]];
    assert!(matches!(
        spring_stiffness(SpringKind::SpringA, &nan, 1.0, None),
        Err(Elem3Error::NonFiniteCoordinate { .. })
    ));
}
