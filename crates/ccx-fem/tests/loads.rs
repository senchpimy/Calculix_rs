//! Consistent pressure load vectors: resultant equals `p * area` along the
//! inward normal, and the load is distributed to the face nodes only.

mod common;

use ccx_fem::pressure_vector;
use ccx_model::{ElementType, FaceLabel};
use common::*;

fn resultant(f: &[f64], dofs: usize) -> [f64; 3] {
    let mut r = [0.0; 3];
    for chunk in f.chunks_exact(dofs) {
        for i in 0..dofs {
            r[i] += chunk[i];
        }
    }
    r
}

fn assert_vec(actual: [f64; 3], expected: [f64; 3], what: &str) {
    for i in 0..3 {
        assert!(
            (actual[i] - expected[i]).abs()
                <= 1e-10 * expected.iter().fold(1.0_f64, |m, v| m.max(v.abs())),
            "{what}: component {i}: {:?} vs {:?}",
            actual,
            expected
        );
    }
}

#[test]
fn hexahedron_faces() {
    let mat = material();
    let p = 2.0;
    let expected = [
        (1u8, [0.0, 0.0, p]),
        (2, [0.0, 0.0, -p]),
        (3, [0.0, p, 0.0]),
        (4, [-p, 0.0, 0.0]),
        (5, [0.0, -p, 0.0]),
        (6, [p, 0.0, 0.0]),
    ];
    for etype in [
        ElementType::C3D8,
        ElementType::C3D8R,
        ElementType::C3D8I,
        ElementType::C3D20,
        ElementType::C3D20R,
    ] {
        let coords = if matches!(etype, ElementType::C3D20 | ElementType::C3D20R) {
            hex20_cube()
        } else {
            hex8_cube()
        };
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        for (label, want) in expected {
            let f = pressure_vector(&ctx, FaceLabel::S(label), p).unwrap();
            assert_eq!(f.len(), coords.len() * 3);
            assert_vec(resultant(&f, 3), want, &format!("{etype:?} S{label}"));
        }
    }

    // Linear hex: uniform pressure on S1 gives p/4 per corner, nothing else.
    let coords = hex8_cube();
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let f = pressure_vector(&ctx, FaceLabel::S(1), p).unwrap();
    for (a, chunk) in f.as_chunks::<3>().0.iter().enumerate() {
        let want = if a < 4 { p / 4.0 } else { 0.0 };
        assert!(
            (chunk[2] - want).abs() < 1e-12,
            "node {a} z-force {}",
            chunk[2]
        );
        assert!(chunk[0].abs() < 1e-12 && chunk[1].abs() < 1e-12);
    }
}

/// `*DLOAD` labels solid faces `P1..P6` while `*SURFACE` uses `S1..S6`;
/// both address the same face numbering (`ifaceq`/`ifacew` in the original
/// sources), so the consistent load vectors must be identical.
#[test]
fn solid_p_and_s_labels_are_equivalent() {
    let mat = material();
    let p = 3.5;
    let cases = [
        (
            ElementType::C3D8,
            hex8_cube(),
            [1u8, 2, 3, 4, 5, 6].as_slice(),
        ),
        (
            ElementType::C3D6,
            wedge6_unit(),
            [1u8, 2, 3, 4, 5].as_slice(),
        ),
        (
            ElementType::C3D15,
            wedge15_unit(),
            [1u8, 2, 3, 4, 5].as_slice(),
        ),
    ];
    for (etype, coords, labels) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        for &label in labels {
            let s = pressure_vector(&ctx, FaceLabel::S(label), p).unwrap();
            let pp = pressure_vector(&ctx, FaceLabel::P(label), p).unwrap();
            assert_eq!(s, pp, "{etype:?} P{label} differs from S{label}");
        }
        // Face numbers beyond the element's faces are still rejected.
        let out_of_range = labels.iter().max().copied().unwrap_or(0) + 1;
        assert!(pressure_vector(&ctx, FaceLabel::P(out_of_range), p).is_err());
    }
}

#[test]
fn tetrahedron_faces() {
    let mat = material();
    let p = 1.7;
    let expected = [
        (1u8, [0.0, 0.0, 0.5 * p]),
        (2, [0.0, 0.5 * p, 0.0]),
        (3, [-0.5 * p, -0.5 * p, -0.5 * p]),
        (4, [0.5 * p, 0.0, 0.0]),
    ];
    for etype in [ElementType::C3D4, ElementType::C3D10] {
        let coords = if etype == ElementType::C3D10 {
            tet10_unit()
        } else {
            tet4_unit()
        };
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        for (label, want) in expected {
            let f = pressure_vector(&ctx, FaceLabel::S(label), p).unwrap();
            assert_vec(resultant(&f, 3), want, &format!("{etype:?} S{label}"));
        }
    }
}

#[test]
fn wedge_faces() {
    let mat = material();
    let p = 3.1;
    let expected = [
        (1u8, [0.0, 0.0, 0.5 * p]),
        (2, [0.0, 0.0, -0.5 * p]),
        (3, [0.0, p, 0.0]),
        (4, [-p, -p, 0.0]),
        (5, [p, 0.0, 0.0]),
    ];
    for etype in [ElementType::C3D6, ElementType::C3D15] {
        let coords = if etype == ElementType::C3D15 {
            wedge15_unit()
        } else {
            wedge6_unit()
        };
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        for (label, want) in expected {
            let f = pressure_vector(&ctx, FaceLabel::S(label), p).unwrap();
            assert_vec(resultant(&f, 3), want, &format!("{etype:?} S{label}"));
        }
    }
}

#[test]
fn plane_edges() {
    let mat = material();
    let p = 2.5;
    let t = 1.5;
    let coords = quad4_unit();
    let want_quad = [
        (1u8, [0.0, p * t, 0.0]),
        (2, [-p * t, 0.0, 0.0]),
        (3, [0.0, -p * t, 0.0]),
        (4, [p * t, 0.0, 0.0]),
    ];
    for etype in [
        ElementType::CPS4,
        ElementType::CPS4R,
        ElementType::CPE4,
        ElementType::CPE4R,
        ElementType::CPS8,
        ElementType::CPS8R,
        ElementType::CPE8,
        ElementType::CPE8R,
    ] {
        let c = if etype.nodes() == 8 {
            quad8_unit()
        } else {
            coords.clone()
        };
        let ctx = make_ctx(etype.clone(), &c, &mat, t);
        for (label, want) in want_quad {
            let f = pressure_vector(&ctx, FaceLabel::P(label), p).unwrap();
            assert_eq!(f.len(), c.len() * 2);
            assert_vec(resultant(&f, 2), want, &format!("{etype:?} P{label}"));
        }
    }

    // Triangle: area 1/2; P2 has length sqrt(2).
    let tri = tri3_unit();
    let want_tri = [
        (1u8, [0.0, p * t, 0.0]),
        (2, [-p * t, -p * t, 0.0]),
        (3, [p * t, 0.0, 0.0]),
    ];
    for etype in [
        ElementType::CPS3,
        ElementType::CPE3,
        ElementType::CPS6,
        ElementType::CPE6,
    ] {
        let c = if etype.nodes() == 6 {
            tri6_unit()
        } else {
            tri.clone()
        };
        let ctx = make_ctx(etype.clone(), &c, &mat, t);
        for (label, want) in want_tri {
            let f = pressure_vector(&ctx, FaceLabel::P(label), p).unwrap();
            assert_vec(resultant(&f, 2), want, &format!("{etype:?} P{label}"));
        }
    }

    // Only the nodes of the loaded edge carry load.
    let ctx = make_ctx(ElementType::CPS4, &coords, &mat, t);
    let f = pressure_vector(&ctx, FaceLabel::P(3), p).unwrap();
    for (a, chunk) in f.as_chunks::<2>().0.iter().enumerate() {
        let active = a == 2 || a == 3;
        assert_eq!(
            chunk[0].abs() > 0.0 || chunk[1].abs() > 0.0,
            active,
            "node {a}"
        );
    }
}

#[test]
fn shell_faces_are_unsupported() {
    let mat = material();
    let coords = hex8_cube();
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    assert!(matches!(
        pressure_vector(&ctx, FaceLabel::ShellFace(1), 1.0),
        Err(ccx_fem::FemError::BadFace { .. })
    ));
    // Trusses have no faces/edges.
    let bar = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let ctx = make_ctx(ElementType::T3D2, &bar, &mat, 1.0);
    assert!(matches!(
        pressure_vector(&ctx, FaceLabel::S(1), 1.0),
        Err(ccx_fem::FemError::UnsupportedLoad { .. })
    ));
}
