//! Beam element tests: analytical beam theory, rigid modes, mass,
//! body forces, local axes, error handling and CalculiX reference decks.
//!
//! Reference decks used:
//! * `test/b31.inp` — 10 × B31 cantilever, 0.25 × 0.25 mm², E = 1e7,
//!   ν = 0.3, tip load 1. `test/b31.dat.ref` prints stresses only; the tip
//!   displacement `1.02148e-1` is taken from `test/b31.frd.ref` (D1 of the
//!   tip node). This crate yields `1.02450e-1` (+0.30 %, the difference
//!   between the equivalent Timoshenko beam and CalculiX's C3D8I expansion).
//! * `test/simplebeam.inp` — one B32R, length 10, 0.25 × 0.25, fixed at
//!   z = 10, tip load 1. CalculiX gives `9.22015e-2` (10 % stiffer than
//!   `FL³/3EI = 1.024e-1`, as documented in `doc/CalculiX.tex`).

use ccx_beam::{
    BeamContext, BeamError, BeamGeometry, BeamSectionProps, body_force, dofs_per_node, local_axes,
    mass, results, results_section, section_scheme, stiffness,
};
use ccx_model::{Elastic, ElasticType, ElementType, Material};

// ---------------------------------------------------------------------------
// Test helpers
// ---------------------------------------------------------------------------

fn material(e: f64, nu: f64, density: Option<f64>) -> Material {
    Material {
        name: "TEST".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: e,
            poisson: nu,
            table: Vec::new(),
        }),
        density,
        ..Material::default()
    }
}

fn ctx<'a>(
    etype: ElementType,
    coords: &'a [[f64; 3]],
    props: &'a BeamSectionProps,
    material: &'a Material,
    axis1: Option<[f64; 3]>,
    axis2: Option<[f64; 3]>,
) -> BeamContext<'a> {
    BeamContext {
        etype,
        coords,
        props,
        material,
        axis1,
        axis2,
    }
}

fn matvec(k: &[f64], v: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            out[i] += k[i * n + j] * v[j];
        }
    }
    out
}

fn max_abs(k: &[f64]) -> f64 {
    k.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Dense Gaussian elimination with partial pivoting, in place.
fn solve(a: &mut [f64], b: &mut [f64], n: usize) {
    for col in 0..n {
        let mut pivot = col;
        let mut best = a[col * n + col].abs();
        for row in col + 1..n {
            let v = a[row * n + col].abs();
            if v > best {
                best = v;
                pivot = row;
            }
        }
        assert!(best > 0.0, "singular system at column {col}");
        if pivot != col {
            for j in 0..n {
                a.swap(col * n + j, pivot * n + j);
            }
            b.swap(col, pivot);
        }
        let d = a[col * n + col];
        for row in col + 1..n {
            let f = a[row * n + col] / d;
            if f == 0.0 {
                continue;
            }
            for j in col..n {
                a[row * n + j] -= f * a[col * n + j];
            }
            b[row] -= f * b[col];
        }
    }
    for row in (0..n).rev() {
        let mut sum = b[row];
        for j in row + 1..n {
            sum -= a[row * n + j] * b[j];
        }
        b[row] = sum / a[row * n + row];
    }
}

/// Numerical rank by row echelon with partial pivoting.
fn rank(a: &[f64], n: usize) -> usize {
    let mut m = a.to_vec();
    let scale = max_abs(&m).max(1.0);
    let tol = 1e-9 * scale;
    let mut r = 0;
    for col in 0..n {
        let mut pivot = None;
        let mut best = tol;
        for row in r..n {
            let v = m[row * n + col].abs();
            if v > best {
                best = v;
                pivot = Some(row);
            }
        }
        let Some(p) = pivot else { continue };
        if p != r {
            for j in 0..n {
                m.swap(r * n + j, p * n + j);
            }
        }
        let d = m[r * n + col];
        for row in r + 1..n {
            let f = m[row * n + col] / d;
            if f != 0.0 {
                for j in col..n {
                    m[row * n + j] -= f * m[r * n + j];
                }
            }
        }
        r += 1;
        if r == n {
            break;
        }
    }
    r
}

fn assert_symmetric(k: &[f64], n: usize) {
    let s = max_abs(k).max(1.0);
    for i in 0..n {
        for j in 0..i {
            assert!(
                (k[i * n + j] - k[j * n + i]).abs() <= 1e-10 * s,
                "asymmetric entry ({i},{j}): {} vs {}",
                k[i * n + j],
                k[j * n + i]
            );
        }
    }
}

fn assert_zero_rows(k: &[f64], n: usize) {
    let s = max_abs(k).max(1.0);
    // The rigid translation mode is the vector with every *translational* dof
    // equal to one, hence the sum of every row over the translational columns
    // must vanish (not the sum over all six dofs, rotations are not
    // translations).
    for i in 0..n {
        let sum: f64 = (0..n).filter(|j| j % 6 < 3).map(|j| k[i * n + j]).sum();
        assert!(
            sum.abs() <= 1e-9 * s,
            "row {i} translation sum {sum} is not zero"
        );
    }
}

fn rigid_vectors(coords: &[[f64; 3]], nnode: usize) -> Vec<Vec<f64>> {
    let mut vectors = Vec::new();
    let ndof = nnode * 6;
    for d in 0..3 {
        let mut v = vec![0.0; ndof];
        for n in 0..nnode {
            v[n * 6 + d] = 1.0;
        }
        vectors.push(v);
    }
    for axis in 0..3 {
        let mut v = vec![0.0; ndof];
        let omega = match axis {
            0 => [1.0, 0.0, 0.0],
            1 => [0.0, 1.0, 0.0],
            _ => [0.0, 0.0, 1.0],
        };
        for n in 0..nnode {
            let r = coords[n];
            // u = ω × r
            v[n * 6] = omega[1] * r[2] - omega[2] * r[1];
            v[n * 6 + 1] = omega[2] * r[0] - omega[0] * r[2];
            v[n * 6 + 2] = omega[0] * r[1] - omega[1] * r[0];
            v[n * 6 + 3] = omega[0];
            v[n * 6 + 4] = omega[1];
            v[n * 6 + 5] = omega[2];
        }
        vectors.push(v);
    }
    vectors
}

// ---------------------------------------------------------------------------
// Section properties
// ---------------------------------------------------------------------------

#[test]
fn section_properties_are_exact() {
    let r = BeamSectionProps::rectangular(0.1, 0.2);
    assert!((r.area - 0.02).abs() < 1e-15);
    // i11 = w h³/12 (about local 1), i22 = h w³/12.
    assert!((r.i11 - 0.1 * 0.2_f64.powi(3) / 12.0).abs() < 1e-18);
    assert!((r.i22 - 0.2 * 0.1_f64.powi(3) / 12.0).abs() < 1e-18);
    // Saint-Venant torsion of a 2:1 rectangle: 0.2287 a b³ (exact series).
    assert!((r.j / (0.2 * 0.1_f64.powi(3)) - 0.228_7).abs() < 2e-4);
    assert_eq!((r.shear_k1, r.shear_k2), (5.0 / 6.0, 5.0 / 6.0));

    let c = BeamSectionProps::circular(2.0);
    assert!((c.area - 4.0 * std::f64::consts::PI).abs() < 1e-13);
    assert!((c.i11 - 4.0 * std::f64::consts::PI).abs() < 1e-13);
    assert!((c.j - 8.0 * std::f64::consts::PI).abs() < 1e-13);
    assert_eq!(c.shear_k1, 6.0 / 7.0);

    let p = BeamSectionProps::pipe(3.0, 2.0);
    assert!((p.area - 5.0 * std::f64::consts::PI).abs() < 1e-13);
    assert!((p.i11 - 65.0 * std::f64::consts::PI / 4.0).abs() < 1e-12);
    assert!((p.j - 65.0 * std::f64::consts::PI / 2.0).abs() < 1e-12);

    // `*BEAM SECTION` thickness compatibility.
    let t = BeamSectionProps::from_thickness([0.1, 0.2]);
    assert_eq!(t, r);
}

// ---------------------------------------------------------------------------
// Analytical beam tests (2-node)
// ---------------------------------------------------------------------------

#[test]
fn cantilever_tip_load_bending_plus_shear() {
    let e = 210e9;
    let nu = 0.3;
    let g = e / (2.0 * (1.0 + nu));
    let l = 2.0;
    let f = 1000.0;
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(e, nu, None);
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, l]];
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let k = stiffness(&c).unwrap();
    assert_eq!(k.len(), 144);
    assert_symmetric(&k, 12);
    assert_zero_rows(&k, 12);

    // Clamp node 1, load node 2 in global x.
    let free: Vec<usize> = (6..12).collect();
    let mut a = vec![0.0; 36];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * 6 + j] = k[gi * 12 + gj];
        }
    }
    let mut b = vec![0.0; 6];
    b[0] = f;
    solve(&mut a, &mut b, 6);
    let ux = b[0];
    let theta_y = b[4];

    let i22 = props.i22;
    let expected_ux = f * l.powi(3) / (3.0 * e * i22) + f * l / (props.shear_k1 * g * props.area);
    // The cross-section rotation is the Euler-Bernoulli value; the *slope*
    // carries the extra shear term: w' = θ + V/(kGA).
    let expected_theta = f * l * l / (2.0 * e * i22);
    assert!(
        (ux - expected_ux).abs() <= 1e-12 * expected_ux,
        "ux={ux}, expected={expected_ux}"
    );
    assert!(
        (theta_y - expected_theta).abs() <= 1e-10 * expected_theta,
        "theta={theta_y}, expected={expected_theta}"
    );

    // The shear contribution is small but present.
    let euler = f * l.powi(3) / (3.0 * e * i22);
    let shear = f * l / (props.shear_k1 * g * props.area);
    assert!(shear > 0.0 && shear / euler < 1.0e-2);
}

#[test]
fn cantilever_pure_torsion() {
    let e = 210e9;
    let nu = 0.3;
    let g = e / (2.0 * (1.0 + nu));
    let l = 2.0;
    let torque = 500.0;
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(e, nu, None);
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, l]];
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let k = stiffness(&c).unwrap();
    // Clamp node 1, torque about z at node 2 (dof 5).
    let free: Vec<usize> = (6..12).collect();
    let mut a = vec![0.0; 36];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * 6 + j] = k[gi * 12 + gj];
        }
    }
    let mut b = vec![0.0; 6];
    b[5] = torque;
    solve(&mut a, &mut b, 6);
    // J = 0.2287 a b³ for a 2:1 rectangle.
    let j = 0.228_692 * 0.2 * 0.1_f64.powi(3);
    let expected = torque * l / (g * j);
    assert!(
        (b[5] - expected).abs() <= 2e-3 * expected,
        "theta_z={}, expected={expected}",
        b[5]
    );
    // No coupling to bending/axial for a symmetric section.
    assert!(b[0].abs() < 1e-14);
    assert!(b[2].abs() < 1e-14);
}

#[test]
fn cantilever_axial() {
    let e = 210e9;
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(e, 0.3, None);
    let l = 2.0;
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, l]];
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let k = stiffness(&c).unwrap();
    let free: Vec<usize> = (6..12).collect();
    let mut a = vec![0.0; 36];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * 6 + j] = k[gi * 12 + gj];
        }
    }
    let mut b = vec![0.0; 6];
    b[2] = 1000.0;
    solve(&mut a, &mut b, 6);
    let expected = 1000.0 * l / (e * props.area);
    assert!((b[2] - expected).abs() <= 1e-12 * expected);
}

// ---------------------------------------------------------------------------
// Rigid modes, symmetry, rank
// ---------------------------------------------------------------------------

fn check_element(
    etype: ElementType,
    coords: &[[f64; 3]],
    props: &BeamSectionProps,
    axis1: [f64; 3],
) {
    let mat = material(210e9, 0.3, Some(7850.0));
    let c = ctx(etype.clone(), coords, props, &mat, Some(axis1), None);
    let nnode = coords.len();
    let ndof = nnode * 6;
    let k = stiffness(&c).unwrap();
    assert_eq!(k.len(), ndof * ndof);
    assert_symmetric(&k, ndof);
    assert_zero_rows(&k, ndof);

    let scale = max_abs(&k).max(1.0);
    for (idx, v) in rigid_vectors(coords, nnode).iter().enumerate() {
        let kv = matvec(&k, v, ndof);
        assert!(
            norm(&kv) <= 1e-9 * scale * norm(v),
            "{etype:?}: rigid vector {idx} has energy (|Kv|={})",
            norm(&kv)
        );
    }
    // Exactly six zero modes: rank = ndof - 6.
    assert_eq!(
        rank(&k, ndof),
        ndof - 6,
        "{etype:?}: expected {} zero modes",
        ndof - 6
    );

    let m = mass(&c).unwrap();
    assert_eq!(m.len(), ndof * ndof);
    assert_symmetric(&m, ndof);
}

#[test]
fn rigid_modes_all_beam_types() {
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let c2 = [[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]];
    let c3 = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    for etype in [ElementType::B31, ElementType::B31R, ElementType::B21] {
        check_element(etype, &c2, &props, [1.0, 0.0, 0.0]);
    }
    for etype in [ElementType::B32, ElementType::B32R, ElementType::B22] {
        check_element(etype, &c3, &props, [1.0, 0.0, 0.0]);
    }
    // 2D deck coordinates (z = 0).
    let c2d = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    check_element(ElementType::B21, &c2d, &props, [0.0, 0.0, 1.0]);
    let c3d = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    check_element(ElementType::B22, &c3d, &props, [0.0, 0.0, 1.0]);
}

#[test]
fn dofs_per_node_is_six() {
    for etype in [
        ElementType::B21,
        ElementType::B22,
        ElementType::B31,
        ElementType::B32,
        ElementType::B31R,
        ElementType::B32R,
    ] {
        assert_eq!(dofs_per_node(&etype), 6);
    }
    assert_eq!(dofs_per_node(&ElementType::C3D8), 0);
}

// ---------------------------------------------------------------------------
// Mass and body force
// ---------------------------------------------------------------------------

#[test]
fn mass_total_is_rho_a_l() {
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let rho = 7850.0;
    let mat = material(210e9, 0.3, Some(rho));
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    for (etype, cs) in [
        (ElementType::B31, &coords[..2]),
        (ElementType::B32, &coords[..]),
        (ElementType::B32R, &coords[..]),
    ] {
        let c = ctx(etype.clone(), cs, &props, &mat, Some([1.0, 0.0, 0.0]), None);
        let m = mass(&c).unwrap();
        let nnode = cs.len();
        let ndof = nnode * 6;
        let length = cs[nnode - 1][2] - cs[0][2];
        for d in 0..3 {
            let mut v = vec![0.0; ndof];
            for n in 0..nnode {
                v[n * 6 + d] = 1.0;
            }
            let f = matvec(&m, &v, ndof);
            let total: f64 = (0..nnode).map(|n| f[n * 6 + d]).sum();
            let expected = rho * props.area * length;
            assert!(
                (total - expected).abs() <= 1e-10 * expected,
                "total mass {total} != {expected} for {etype:?}"
            );
        }
    }
}

#[test]
fn body_force_resultant_is_rho_a_l_b() {
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let rho = 7850.0;
    let mat = material(210e9, 0.3, None);
    let b = [0.0, 0.0, -9.81];
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    for (etype, cs) in [
        (ElementType::B31, &coords[..2]),
        (ElementType::B32, &coords[..]),
        (ElementType::B32R, &coords[..]),
    ] {
        let c = ctx(etype, cs, &props, &mat, Some([1.0, 0.0, 0.0]), None);
        let f = body_force(&c, b, rho).unwrap();
        let nnode = cs.len();
        let length = cs[nnode - 1][2] - cs[0][2];
        for d in 0..3 {
            let total: f64 = (0..nnode).map(|n| f[n * 6 + d]).sum();
            let expected = rho * props.area * length * b[d];
            assert!(
                (total - expected).abs() <= 1e-12 * expected.abs().max(1.0),
                "force resultant {total} != {expected}"
            );
        }
        // No rotational loads from a constant body force.
        for n in 0..nnode {
            for d in 3..6 {
                assert_eq!(f[n * 6 + d], 0.0);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Local axes
// ---------------------------------------------------------------------------

#[test]
fn local_axes_follow_calculix_convention() {
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(210e9, 0.3, None);
    let coords = [[1.0, 2.0, 0.0], [1.0, 2.0, 3.0]];

    // n1 = global x, t = global z, n2 = t × n1 = global y.
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let a = local_axes(&c).unwrap();
    assert!((a[0][0] - 1.0).abs() < 1e-15 && a[0][1].abs() < 1e-15 && a[0][2].abs() < 1e-15);
    assert!(a[1][1] - 1.0 < 1e-15);
    assert!(a[2][2] - 1.0 < 1e-15);
    for i in 0..3 {
        for j in 0..3 {
            let expected = if i == j { 1.0 } else { 0.0 };
            assert!((dot3(a[i], a[j]) - expected).abs() < 1e-14);
        }
    }
    // Right handed: n1 × n2 = t.
    let cross = cross3(a[0], a[1]);
    for k in 0..3 {
        assert!((cross[k] - a[2][k]).abs() < 1e-14);
    }

    // Explicit normal (axis2): n2 given, n1 = n2 × t.
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        None,
        Some([0.0, 1.0, 0.0]),
    );
    let a = local_axes(&c).unwrap();
    assert!((a[1][1] - 1.0).abs() < 1e-15);
    assert!((a[0][0] - 1.0).abs() < 1e-15);

    // Sign: n2 = t × n1. A beam along x with n1 = y gives n2 = z.
    let coords_x = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
    let c = ctx(
        ElementType::B31,
        &coords_x,
        &props,
        &mat,
        Some([0.0, 1.0, 0.0]),
        None,
    );
    let a = local_axes(&c).unwrap();
    assert!((a[0][1] - 1.0).abs() < 1e-15);
    assert!((a[1][2] - 1.0).abs() < 1e-15);
    assert!((a[2][0] - 1.0).abs() < 1e-15);

    // Projection: a non-perpendicular axis1 is projected onto the plane
    // normal to t (CalculiX normal definition).
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 1.0, 1.0]),
        None,
    );
    let a = local_axes(&c).unwrap();
    assert!((dot3(a[0], a[2])).abs() < 1e-14);
    assert!((dot3(a[1], a[2])).abs() < 1e-14);
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

// ---------------------------------------------------------------------------
// Error cases
// ---------------------------------------------------------------------------

#[test]
fn errors_are_reported_not_panics() {
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(210e9, 0.3, None);

    let degenerate = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let c = ctx(
        ElementType::B31,
        &degenerate,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(
        stiffness(&c),
        Err(BeamError::DegenerateLength { .. })
    ));

    let good = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let no_material = Material::default();
    let c = ctx(
        ElementType::B31,
        &good,
        &props,
        &no_material,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(
        stiffness(&c),
        Err(BeamError::MissingElastic { .. })
    ));

    let zero = BeamSectionProps::from_thickness([0.0, 0.0]);
    let c = ctx(
        ElementType::B31,
        &good,
        &zero,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(stiffness(&c), Err(BeamError::InvalidSection(_))));

    let c = ctx(
        ElementType::B31,
        &good,
        &props,
        &mat,
        Some([0.0, 0.0, 1.0]), // parallel to the beam axis
        None,
    );
    assert!(matches!(local_axes(&c), Err(BeamError::BadOrientation(_))));

    let three = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    let c = ctx(
        ElementType::B31,
        &three,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(stiffness(&c), Err(BeamError::NodeCount { .. })));

    let c = ctx(
        ElementType::B31,
        &good,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(
        results(&c, &[0.0; 6]),
        Err(BeamError::DisplacementLength { .. })
    ));

    let c = ctx(
        ElementType::B31,
        &good,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(
        body_force(&c, [0.0, 0.0, 0.0], 0.0),
        Err(BeamError::InvalidDensity { .. })
    ));
    let no_density = material(210e9, 0.3, None);
    let c = ctx(
        ElementType::B31,
        &good,
        &props,
        &no_density,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    assert!(matches!(mass(&c), Err(BeamError::MissingDensity { .. })));

    let c = ctx(ElementType::C3D8, &good, &props, &mat, None, None);
    assert!(matches!(stiffness(&c), Err(BeamError::UnsupportedType(_))));
}

// ---------------------------------------------------------------------------
// CalculiX reference: test/b31.inp (10 × B31)
// ---------------------------------------------------------------------------

/// Assemble and solve the 10-element B31 cantilever of `test/b31.inp`.
fn b31_cantilever() -> (Vec<f64>, BeamSectionProps, Vec<[f64; 3]>, Material) {
    let e = 1.0e7;
    let nu = 0.3;
    let mat = material(e, nu, None);
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let coords: Vec<[f64; 3]> = (0..=10).map(|i| [0.0, 0.0, i as f64]).collect();

    let nnode = coords.len();
    let ndof = nnode * 6;
    let mut global = vec![0.0; ndof * ndof];
    for elem in 0..10 {
        let cs = [coords[elem], coords[elem + 1]];
        let c = ctx(
            ElementType::B31,
            &cs,
            &props,
            &mat,
            Some([1.0, 0.0, 0.0]),
            None,
        );
        let k = stiffness(&c).unwrap();
        let nodes = [elem, elem + 1];
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..6 {
                    for j in 0..6 {
                        global[(na * 6 + i) * ndof + nb * 6 + j] += k[(a * 6 + i) * 12 + b * 6 + j];
                    }
                }
            }
        }
    }

    // Node 0 is clamped (all 6 dofs); load F = 1 in global x at node 10.
    let free: Vec<usize> = (6..ndof).collect();
    let n = free.len();
    let mut a = vec![0.0; n * n];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * n + j] = global[gi * ndof + gj];
        }
    }
    let mut b = vec![0.0; n];
    b[free.iter().position(|&d| d == 10 * 6).unwrap()] = 1.0;
    solve(&mut a, &mut b, n);

    let mut u = vec![0.0; ndof];
    for (i, &gi) in free.iter().enumerate() {
        u[gi] = b[i];
    }
    (u, props, coords, mat)
}

#[test]
fn b31_reference_cantilever() {
    let (u, props, coords, mat) = b31_cantilever();
    let tip = 10;
    let ux = u[tip * 6];
    // test/b31.frd.ref, D1 of the tip node.
    let reference = 1.02148e-1;
    assert!(
        (ux - reference).abs() <= 1.0e-2 * reference,
        "tip ux = {ux:.6e}, CalculiX b31.frd.ref = {reference:.6e}"
    );
    // Timoshenko cross-section rotation at the tip is PL²/(2EI); the slope
    // w' adds V/(kGA).
    let e = 1.0e7;
    let l = 10.0;
    let expected_theta = l * l / (2.0 * e * props.i22);
    let theta = u[tip * 6 + 4];
    assert!(
        (theta - expected_theta).abs() <= 1e-9 * expected_theta,
        "tip rotation {theta} != Timoshenko {expected_theta}"
    );

    // Element 1 (z = 0..1), first Gauss station x = 0.2113:
    // the section moment is 9.7887, the corner stress -M c1 / I22.
    let cs = [coords[0], coords[1]];
    let c = ctx(
        ElementType::B31,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let ue = &u[0..12];
    let res = results(&c, ue).unwrap();
    // The historical API: one result per axial station at the extreme fibre.
    assert_eq!(res.len(), 2);
    // The `B31` expansion (C3D8I) has a constant axial strain per element;
    // the recovery uses the element-mean moment `10 - L/2 = 9.5`.
    let moment = 10.0 - 0.5;
    let expected_szz = -moment * 0.125 / props.i22;
    assert!(
        (res[0].stress[2] - expected_szz).abs() <= 1e-9 * expected_szz.abs(),
        "szz = {}, expected {expected_szz}",
        res[0].stress[2]
    );
    // test/b31.dat.ref: |szz| = 2.099897e3/2.112450e3 at the Gauss points and
    // 3.659e3 at the corner.  The element-mean moment gives 3.648e3 (-0.3 %).
    let reference_corner = 2.112_450e3 * 3.0_f64.sqrt();
    assert!(
        (res[0].stress[2].abs() - reference_corner).abs() <= 1e-2 * reference_corner,
        "corner stress {} vs reference {reference_corner}",
        res[0].stress[2]
    );
    // Constant shear force V = 1; the reported stress is the section average
    // V/A = 1.6e1 (b31.dat.ref), not V/(kA).
    for r in &res {
        assert!((r.stress[4] - 16.0).abs() < 1e-9);
        let shear_resultant = r.stress[4] * props.area;
        assert!(
            (shear_resultant - 1.0).abs() < 1e-10,
            "shear resultant {shear_resultant}"
        );
    }
}

// ---------------------------------------------------------------------------
// CalculiX reference: test/simplebeam.inp (one B32R)
// ---------------------------------------------------------------------------

#[test]
fn b32r_simplebeam_reference() {
    let e = 1.0e7;
    let nu = 0.3;
    let mat = material(e, nu, None);
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    // Deck: free node 1 at z=0, mid 2 at z=5, fixed node 3 at z=10.
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 5.0], [0.0, 0.0, 10.0]];
    let c = ctx(
        ElementType::B32R,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let k = stiffness(&c).unwrap();
    let ndof = 18;
    // Clamp node 3 (dofs 12..18), load node 1 dof 0.
    let free: Vec<usize> = (0..12).collect();
    let mut a = vec![0.0; 144];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * 12 + j] = k[gi * ndof + gj];
        }
    }
    let mut b = vec![0.0; 12];
    b[0] = 1.0;
    solve(&mut a, &mut b, 12);
    let ux = b[0];
    // CalculiX test/simplebeam.frd.ref: 9.22015e-2 (one B32R element,
    // 10 % stiffer than the Euler-Bernoulli value 1.024e-1).
    let reference = 9.22015e-2;
    // Our quadratic reduced element is more flexible than the C3D20R
    // expansion (it recovers FL³/3EI + shear exactly for this load); the
    // CalculiX value is 11 % lower. This is the documented model difference.
    assert!(
        (ux - reference).abs() <= 0.15 * reference,
        "one-element B32R tip = {ux:.5e}, CalculiX = {reference:.5e}"
    );

    // Rotation at the free tip, Timoshenko reference (the .dat.ref prints no
    // rotations): PL²/2EI (the slope adds the shear term).
    let expected_theta = 100.0 / (2.0 * e * props.i22);
    let theta = -b[4]; // load at the free end, support at node 3
    assert!(
        theta > 0.0 && theta <= 1.5 * expected_theta,
        "tip rotation {theta}, Timoshenko {expected_theta}"
    );
    // The quadratic reduced element reproduces the exact EB tip rotation
    // (the slope carries the shear term, the cross-section rotation does not).
    assert!(
        (theta - expected_theta).abs() <= 1e-8 * expected_theta,
        "tip rotation {theta}, Timoshenko {expected_theta}"
    );
}

// ---------------------------------------------------------------------------
// Results: pure tension and torsion strains
// ---------------------------------------------------------------------------

#[test]
fn results_recover_section_forces() {
    let e = 210e9;
    let nu = 0.3;
    let g = e / 2.6;
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(e, nu, None);
    let l = 2.0;
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, l]];
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    // Pure axial stretch: uz2 - uz1 = F L / (E A).
    let f = 1000.0;
    let u = [
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        f * l / (e * props.area),
        0.0,
        0.0,
        0.0,
    ];
    let res = results(&c, &u).unwrap();
    assert_eq!(res.len(), 2);
    for r in &res {
        assert!((r.stress[2] - f / props.area).abs() <= 1e-9 * f / props.area);
        assert!((r.strain[2] - f / (e * props.area)).abs() <= 1e-12);
    }
    // Pure torque: theta_z2 = T L / (G J).
    let t = 100.0;
    let th = t * l / (g * props.j);
    let mut u = [0.0; 12];
    u[11] = th;
    let res = results(&c, &u).unwrap();
    // Torsional shear at the extreme fibre: tau = T x1 / J with
    // x1 = sqrt(3 i22 / A) = width/2.
    let c1 = (3.0 * props.i22 / props.area).sqrt();
    let tau = t * c1 / props.j;
    assert!(
        (res[0].stress[5].abs() - tau).abs() <= 1e-9 * tau,
        "torsion shear {} vs {tau}",
        res[0].stress[5]
    );
}

// ---------------------------------------------------------------------------
// B32 convergence (quadratic element, full integration)
// ---------------------------------------------------------------------------

#[test]
fn b32_cantilever_converges_to_timoshenko() {
    let e = 210e9;
    let nu = 0.3;
    let g = e / 2.6;
    let mat = material(e, nu, None);
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let l: f64 = 2.0;
    let f: f64 = 1000.0;
    let expected =
        f * l.powi(3) / (3.0 * e * props.i22) + f * l / (props.shear_k1 * g * props.area);

    let mut previous_error = f64::INFINITY;
    for nelem in [2usize, 4] {
        // Each element gets its own midside node.
        let h = l / nelem as f64;
        let mut coords: Vec<[f64; 3]> = Vec::new();
        for i in 0..=nelem {
            if i > 0 {
                coords.push([0.0, 0.0, i as f64 * h - h / 2.0]);
            }
            coords.push([0.0, 0.0, i as f64 * h]);
        }
        let nnode = coords.len();
        let ndof = nnode * 6;
        let mut global = vec![0.0; ndof * ndof];
        for elem in 0..nelem {
            let cs = [coords[2 * elem], coords[2 * elem + 1], coords[2 * elem + 2]];
            let c = ctx(
                ElementType::B32,
                &cs,
                &props,
                &mat,
                Some([1.0, 0.0, 0.0]),
                None,
            );
            let k = stiffness(&c).unwrap();
            let nodes = [2 * elem, 2 * elem + 1, 2 * elem + 2];
            for (a, &na) in nodes.iter().enumerate() {
                for (b, &nb) in nodes.iter().enumerate() {
                    for i in 0..6 {
                        for j in 0..6 {
                            global[(na * 6 + i) * ndof + nb * 6 + j] +=
                                k[(a * 6 + i) * 18 + b * 6 + j];
                        }
                    }
                }
            }
        }
        let free: Vec<usize> = (6..ndof).collect();
        let n = free.len();
        let mut a = vec![0.0; n * n];
        for (i, &gi) in free.iter().enumerate() {
            for (j, &gj) in free.iter().enumerate() {
                a[i * n + j] = global[gi * ndof + gj];
            }
        }
        let tip = ndof - 6;
        let mut b = vec![0.0; n];
        b[free.iter().position(|&d| d == tip).unwrap()] = f;
        solve(&mut a, &mut b, n);
        let ux = b[free.iter().position(|&d| d == tip).unwrap()];
        let error = (ux - expected).abs() / expected;
        assert!(
            error < previous_error,
            "{nelem} elements: error {error} did not decrease"
        );
        previous_error = error;
        assert!(
            error <= 6e-2,
            "{nelem} x B32 tip = {ux:.6e}, Timoshenko = {expected:.6e} (error {error})"
        );
    }
}

#[test]
fn b32_results_axial_and_pure_bending() {
    let e = 210e9;
    let props = BeamSectionProps::rectangular(0.1, 0.2);
    let mat = material(e, 0.3, None);
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    let c = ctx(
        ElementType::B32,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );

    // Axial strain field eps0 = 1e-4: uz = eps0 * z at every node.
    let eps0 = 1e-4;
    let mut u = [0.0; 18];
    for (n, z) in [0.0, 1.0, 2.0].iter().enumerate() {
        u[n * 6 + 2] = eps0 * z;
    }
    let res = results(&c, &u).unwrap();
    // One result per axial station (the historical API).
    assert_eq!(res.len(), 3);
    // B32 -> C3D20: 3 axial stations x 3x3 section points.
    assert_eq!(results_section(&c, &u).unwrap().len(), 27);
    for r in &res {
        assert!((r.strain[2] - eps0).abs() < 1e-14);
        assert!((r.stress[2] - e * eps0).abs() < 1e-6);
    }

    // Pure bending about axis 2: θ2 = κ z, u1 = κ z²/2 (γ1 = 0).
    let kappa = 1e-4;
    let mut u = [0.0; 18];
    for (n, z) in [0.0, 1.0, 2.0].iter().enumerate() {
        u[n * 6] = 0.5 * kappa * z * z;
        u[n * 6 + 4] = kappa * z;
    }
    let res = results(&c, &u).unwrap();
    let c1 = (3.0 * props.i22 / props.area).sqrt();
    let expected = -e * c1 * kappa;
    for r in &res {
        assert!(
            (r.stress[2] - expected).abs() <= 1e-9 * expected.abs(),
            "bending stress {} != {expected}",
            r.stress[2]
        );
        assert!(r.stress[4].abs() < 1e-6);
    }
}

// ---------------------------------------------------------------------------
// Section integration points (`gen3dfrom1d.f`, `beamintscheme.f`)
// ---------------------------------------------------------------------------

#[test]
fn section_points_follow_calculix_schemes() {
    // RECT B31 -> C3D8I: gauss3d2, 8 points in `gauss.f` order.
    let rect = BeamSectionProps::rectangular(0.25, 0.25);
    let scheme = section_scheme(&ElementType::B31, &rect).unwrap();
    assert_eq!(scheme.len(), 8);
    // Four section points per axial station, each station integrates to A.
    let station_sum: f64 = scheme[..4].iter().map(|p| p.weight).sum();
    assert!((station_sum - rect.area).abs() <= 1e-15 * rect.area);
    let sum: f64 = scheme.iter().map(|p| p.weight).sum();
    assert!((sum - 2.0 * rect.area).abs() <= 1e-15 * rect.area);
    let g = 1.0 / 3.0_f64.sqrt();
    // natural (xi=-g, eta=-g, zeta=-g) -> offset (s1*zeta, -s2*eta)
    assert!((scheme[0].axial + g).abs() < 1e-15);
    assert!((scheme[0].offset[0] + 0.125 * g).abs() < 1e-15);
    assert!((scheme[0].offset[1] - 0.125 * g).abs() < 1e-15);
    // gauss3d2 varies xi fastest: entries 0 and 1 differ only in xi.
    assert!((scheme[1].axial - g).abs() < 1e-15);
    assert_eq!(scheme[0].offset, scheme[1].offset);
    // weights are uniform on the 2x2x2 rule.
    assert!((scheme[0].weight - rect.area / 4.0).abs() < 1e-15);

    // B31R -> C3D8R prints a single integration point.
    let b31r = section_scheme(&ElementType::B31R, &rect).unwrap();
    assert_eq!(b31r.len(), 1);
    assert_eq!(b31r[0].offset, [0.0, 0.0]);
    assert!((b31r[0].weight - rect.area).abs() < 1e-15);

    // B32 -> C3D20: 27 points, gauss3d3 order.
    assert_eq!(section_scheme(&ElementType::B32, &rect).unwrap().len(), 27);
    // B32R RECT -> C3D20R print rule gauss3d13: 2 x 5 x 5 = 50.
    let b32r = section_scheme(&ElementType::B32R, &rect).unwrap();
    assert_eq!(b32r.len(), 50);
    assert!(
        (b32r.iter().map(|p| p.weight).sum::<f64>() - 2.0 * rect.area).abs() < 1e-14 * rect.area
    );
    // First point of gauss3d13 is (-.577, -.577, -.577).
    let h = 0.577_350_269_189_626;
    assert!((b32r[0].axial + h).abs() < 1e-15);
    assert!((b32r[0].offset[0] + 0.125 * h).abs() < 1e-15);
    assert!((b32r[0].offset[1] - 0.125 * h).abs() < 1e-15);
    // The full 5x5 cross-section includes the outer fibre at .9258.
    let outer = b32r
        .iter()
        .map(|p| p.offset[0].abs().max(p.offset[1].abs()))
        .fold(0.0_f64, f64::max);
    assert!((outer - 0.125 * 0.925_820_099_8).abs() < 1e-14);

    // Pipe: sixteen points = two axial stations x eight annulus points
    // (beamintscheme.f), axial station outermost.
    let pipe = BeamSectionProps::pipe(0.11, 0.10);
    let scheme = section_scheme(&ElementType::B32R, &pipe).unwrap();
    assert_eq!(scheme.len(), 16);
    let ratio2 = (0.10_f64 / 0.11).powi(2);
    let r = 0.11 * (0.5 * (1.0 + ratio2)).sqrt();
    let mut sum = 0.0;
    let mut station_sum = 0.0;
    for (j, p) in scheme.iter().enumerate() {
        let axial = if j < 8 {
            -1.0 / 3.0_f64.sqrt()
        } else {
            1.0 / 3.0_f64.sqrt()
        };
        assert!((p.axial - axial).abs() < 1e-15);
        let jj = j % 8;
        let theta = jj as f64 * std::f64::consts::FRAC_PI_4;
        // offset = (R sin theta, -R cos theta)
        assert!((p.offset[0] - r * theta.sin()).abs() < 1e-14, "pipe {j}");
        assert!((p.offset[1] + r * theta.cos()).abs() < 1e-14, "pipe {j}");
        sum += p.weight;
        if j < 8 {
            station_sum += p.weight;
        }
    }
    assert!(
        (station_sum - pipe.area).abs() <= 1e-13 * pipe.area,
        "pipe station weights {station_sum} area {}",
        pipe.area
    );
    assert!((sum - 2.0 * pipe.area).abs() <= 1e-13 * pipe.area);
    // First section point (theta = 0) sits at the negative local-2 fibre.
    assert!(scheme[0].offset[0].abs() < 1e-15 && scheme[0].offset[1] < 0.0);

    // Box: thirty-two points = two axial stations x sixteen ring points.
    let bx = BeamSectionProps::box_section(50.0, 50.0, [3.0; 4]);
    let scheme = section_scheme(&ElementType::B32R, &bx).unwrap();
    assert_eq!(scheme.len(), 32);
    let station_sum: f64 = scheme[..16].iter().map(|p| p.weight).sum();
    assert!(
        (station_sum - bx.area).abs() <= 1e-12 * bx.area,
        "box station weights {station_sum} != area {}",
        bx.area
    );
    let sum: f64 = scheme.iter().map(|p| p.weight).sum();
    assert!((sum - 2.0 * bx.area).abs() <= 1e-12 * bx.area);
    // jj = 1 is the (+local1, +local2) outer corner: eta = .94, zeta = .94.
    assert!((scheme[0].offset[0] - 25.0 * 0.94).abs() < 1e-12);
    assert!((scheme[0].offset[1] + 25.0 * 0.94).abs() < 1e-12);
    // Every ring point stays strictly inside the outer rectangle.
    for p in &scheme {
        assert!(p.offset[0].abs() <= 25.0 + 1e-12);
        assert!(p.offset[1].abs() <= 25.0 + 1e-12);
    }
}

#[test]
fn b31_dat_ref_section_rows() {
    // test/b31.dat.ref writes eight integration points per B31 element:
    // four section points at each of the two axial Gauss stations.
    let (u, props, coords, mat) = b31_cantilever();
    let cs = [coords[0], coords[1]];
    let c = ctx(
        ElementType::B31,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..12]).unwrap();
    assert_eq!(res.len(), 8);
    // CalculiX's gauss3d2 order: local 1 slowest, local 2 next, axial
    // station fastest. Even indices are the first axial station.
    let x1 = 0.5 * (1.0 - 0.577_350_269_189_625_8);
    for (k, r) in res.iter().enumerate() {
        let expected_z = if k % 2 == 0 { x1 } else { 1.0 - x1 };
        assert!((r.point[2] - expected_z).abs() < 1e-12);
    }
    // |szz| has two values per station; the reference has 2.099897e3 and
    // 2.112450e3 (the 0.6% spread is the C3D8I section coupling that the
    // equivalent beam does not carry). Every value is within 4%.
    for r in &res[..4] {
        assert!(
            (r.stress[2].abs() - 2.112_450e3).abs() <= 4e-2 * 2.112_450e3,
            "section-point szz {} vs b31.dat.ref 2.112450e3",
            r.stress[2]
        );
    }
    // The shear stress is constant V/A = 16 exactly (b31.dat.ref, column sxz).
    for r in &res {
        assert!((r.stress[4] - 16.0).abs() < 1e-9, "sxz={}", r.stress[4]);
        // No torsion in this deck; CalculiX's expanded solid has a small
        // 1.046e0 syz from the 3D Poisson/shear coupling, which the beam
        // model does not reproduce.
        assert_eq!(r.stress[5], 0.0);
    }
}

// ---------------------------------------------------------------------------
// Reference deck: beamlin (two B32, axial load)
// ---------------------------------------------------------------------------

fn assemble_beam_chain(
    etype: ElementType,
    coords: &[[f64; 3]],
    sections: &[(usize, BeamSectionProps)], // (first element index, props)
    mat: &Material,
    axis1: [f64; 3],
    loads: &[(usize, usize, f64)],   // (node, dof, value)
    fixed: &[(usize, usize, usize)], // (node, first dof, last dof)
) -> Vec<f64> {
    let nnode = coords.len();
    let ndof = nnode * 6;
    let mut global = vec![0.0; ndof * ndof];
    let quadratic = matches!(
        etype,
        ElementType::B32 | ElementType::B32R | ElementType::B22
    );
    let nelem = if quadratic {
        (nnode - 1) / 2
    } else {
        nnode - 1
    };
    for elem in 0..nelem {
        let props = &sections
            .iter()
            .rev()
            .find(|(start, _)| *start <= elem)
            .unwrap()
            .1;
        let n = if matches!(
            etype,
            ElementType::B32 | ElementType::B32R | ElementType::B22
        ) {
            3
        } else {
            2
        };
        let nodes: Vec<usize> = if n == 3 {
            // Nodes are ordered end, mid, end for every element.
            if elem == 0 {
                vec![0, 1, 2]
            } else {
                vec![2 * elem, 2 * elem + 1, 2 * elem + 2]
            }
        } else {
            vec![elem, elem + 1]
        };
        let cs: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let c = ctx(etype.clone(), &cs, props, mat, Some(axis1), None);
        let k = stiffness(&c).unwrap();
        let nd = nodes.len() * 6;
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..6 {
                    for j in 0..6 {
                        global[(na * 6 + i) * ndof + nb * 6 + j] += k[(a * 6 + i) * nd + b * 6 + j];
                    }
                }
            }
        }
    }
    let fixed_dofs: Vec<usize> = fixed
        .iter()
        .flat_map(|&(node, first, last)| (first..=last).map(move |d| node * 6 + d))
        .collect();
    let free: Vec<usize> = (0..ndof).filter(|d| !fixed_dofs.contains(d)).collect();
    let n = free.len();
    let mut a = vec![0.0; n * n];
    for (i, &gi) in free.iter().enumerate() {
        for (j, &gj) in free.iter().enumerate() {
            a[i * n + j] = global[gi * ndof + gj];
        }
    }
    let mut b = vec![0.0; n];
    for &(node, dof, value) in loads {
        b[free.iter().position(|&d| d == node * 6 + dof).unwrap()] = value;
    }
    solve(&mut a, &mut b, n);
    let mut u = vec![0.0; ndof];
    for (i, &gi) in free.iter().enumerate() {
        u[gi] = b[i];
    }
    u
}

#[test]
fn beamlin_reference_axial_displacements() {
    // test/beamlin.inp: two B32 elements (0..100, 100..150), 10x10 and 5x5,
    // axial load 5000 at the tip. Reference `test/beamlin.dat.ref`.
    let e = 200_000.0;
    let mat = material(e, 0.3, None);
    let coords = [
        [0.0, 0.0, 0.0],
        [50.0, 0.0, 0.0],
        [100.0, 0.0, 0.0],
        [125.0, 0.0, 0.0],
        [150.0, 0.0, 0.0],
    ];
    let sections = [
        (0usize, BeamSectionProps::rectangular(10.0, 10.0)),
        (1usize, BeamSectionProps::rectangular(5.0, 5.0)),
    ];
    let u = assemble_beam_chain(
        ElementType::B32,
        &coords,
        &sections,
        &mat,
        [0.0, 1.0, 0.0],
        &[(4, 0, 5000.0)],
        &[(0, 0, 5)],
    );
    // Reference values at nodes 2..5 (0-based 1..4).
    for (idx, reference) in [
        (1usize, 1.243_034e-2),
        (2, 2.528_089e-2),
        (3, 4.914_651e-2),
        (4, 7.480_466e-2),
    ] {
        let got = u[idx * 6];
        assert!(
            (got - reference).abs() <= 2.0e-2 * reference,
            "beamlin node {} ux {got:.6e} vs reference {reference:.6e}",
            idx + 1
        );
    }
}

#[test]
fn rot1_reference_moment_deflection() {
    // test/rot1.inp, step 1: two B32, 0.03 x 0.015, local 1-direction (0,0,1),
    // tip moment about global z = 1e-3. Reference displacements from
    // test/rot1.dat.ref (node 20 = x 0.2, node 5 = tip).
    let e = 210_000.0;
    let mat = material(e, 0.3, None);
    let coords = [
        [0.0, 0.0, 0.0],
        [0.2, 0.0, 0.0],
        [0.4, 0.0, 0.0],
        [0.6, 0.0, 0.0],
        [0.8, 0.0, 0.0],
    ];
    let sections = [(0usize, BeamSectionProps::rectangular(0.03, 0.015))];
    let u = assemble_beam_chain(
        ElementType::B32,
        &coords,
        &sections,
        &mat,
        [0.0, 0.0, 1.0],
        &[(4, 5, 1.0e-3)],
        &[(0, 0, 5)],
    );
    // n1 = z, n2 = -y, so the deflection is along -y and the reference
    // reports +y for the opposite local-2 sign; compare magnitudes.
    for (idx, reference) in [(1usize, 1.045_381e-2), (2, 4.186_560e-2), (4, 1.713_995e-1)] {
        let got = u[idx * 6 + 1].abs();
        assert!(
            (got - reference).abs() <= 9e-2 * reference,
            "rot1 node {} |uy| {got:.6e} vs reference {reference:.6e}",
            idx + 1
        );
    }
}

#[test]
fn simplebeampipe2_reference() {
    // test/simplebeampipe2.inp: ten B32R pipe elements (outer 0.11, wall
    // 0.01), fixed at the far end, tip load 1. Reference tip 9.043046e-1.
    let e = 1.0e7;
    let mat = material(e, 0.3, None);
    let mut coords = Vec::new();
    for i in 0..=20 {
        coords.push([0.0, 0.0, 0.5 * i as f64]);
    }
    let sections = [(0usize, BeamSectionProps::pipe(0.11, 0.10))];
    let u = assemble_beam_chain(
        ElementType::B32R,
        &coords,
        &sections,
        &mat,
        [1.0, 0.0, 0.0],
        &[(0, 0, 1.0)],
        &[(20, 0, 5)],
    );
    let got = u[0];
    let reference = 9.043_046e-1;
    assert!(
        (got - reference).abs() <= 2e-2 * reference,
        "simplebeampipe2 tip {got:.6e} vs reference {reference:.6e}"
    );
    // The pipe section has eight integration points per axial station
    // (beamintscheme.f), i.e. sixteen results per B32R element.
    let cs = [coords[0], coords[1], coords[2]];
    let c = ctx(
        ElementType::B32R,
        &cs,
        &sections[0].1,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..18]).unwrap();
    assert_eq!(res.len(), 16);
    assert_eq!(results(&c, &u[0..18]).unwrap().len(), 2);
}

#[test]
fn simplebeampipe1_reference_rows() {
    // test/simplebeampipe1.inp: same pipe cantilever as pipe2 but with
    // `direction 1 = (1,0,0)` and `*EL PRINT`. Reference stresses are in
    // test/simplebeampipe1.dat.ref (16 points per B32R element).
    let e = 1.0e7;
    let mat = material(e, 0.3, None);
    let mut coords = Vec::new();
    for i in 0..=20 {
        coords.push([0.0, 0.0, 0.5 * i as f64]);
    }
    let props = BeamSectionProps::pipe(0.11, 0.10);
    let sections = [(0usize, props)];
    let u = assemble_beam_chain(
        ElementType::B32R,
        &coords,
        &sections,
        &mat,
        [1.0, 0.0, 0.0],
        &[(0, 0, 1.0)],
        &[(20, 0, 5)],
    );
    // Tip displacement, test/simplebeampipe1.dat.ref node 1: 9.043046e-1.
    assert!(
        (u[0] - 9.043_046e-1).abs() <= 2e-2 * 9.043_046e-1,
        "pipe1 tip {:.6e}",
        u[0]
    );

    let cs = [coords[0], coords[1], coords[2]];
    let c = ctx(
        ElementType::B32R,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..18]).unwrap();
    assert_eq!(res.len(), 16);
    // Element 1, first axial station (xi = -1/sqrt(3)):
    // theta = 90 deg (index 2) carries the extreme bending fibre,
    // reference szz = -6.088398e2.
    let szz_ref = -6.088_398e2;
    assert!(
        (res[2].stress[2] - szz_ref).abs() <= 6e-2 * szz_ref.abs(),
        "pipe1 element 1, point 3 szz = {:.6e}, reference {szz_ref:.6e}",
        res[2].stress[2]
    );
    // Second axial station (index 10) reference szz = -2.273858e3.
    let szz_ref2 = -2.273_858e3;
    assert!(
        (res[10].stress[2] - szz_ref2).abs() <= 6e-2 * szz_ref2.abs(),
        "pipe1 element 1, point 11 szz = {:.6e}, reference {szz_ref2:.6e}",
        res[10].stress[2]
    );
    // The section shear in this crate is the resultant V/A = 1/A, the
    // established CalculiX convention for its expanded brick (b31.dat.ref).
    // The reference's thin-wall shear flow varies with theta
    // (-1.4147e2 ... -1.6170e2); the average is V/A = 1.5158e2.
    let v_over_a = 1.0 / props.area;
    for (j, r) in res.iter().enumerate() {
        assert!(
            (r.stress[4].abs() - v_over_a).abs() <= 1e-9 * v_over_a,
            "pipe1 shear point {}: {:.6e} vs V/A {v_over_a:.6e}",
            j + 1,
            r.stress[4]
        );
        assert!(r.stress[3].abs() < 1e-12);
    }
    // Bending about local 2 must vanish at theta = 0 and 180 deg.
    assert!(res[0].stress[2].abs() < 1e-6);
    assert!(res[4].stress[2].abs() < 1e-6);
}

#[test]
fn simplebeampipe4_reference_torsion() {
    // test/simplebeampipe4.inp: pure torque about global z at the free end.
    // test/simplebeampipe4.dat.ref element 1, point 1: sxz = -1.436048e3.
    let e = 1.0e7;
    let mat = material(e, 0.3, None);
    let mut coords = Vec::new();
    for i in 0..=20 {
        coords.push([0.0, 0.0, 0.5 * i as f64]);
    }
    let props = BeamSectionProps::pipe(0.11, 0.10);
    let sections = [(0usize, props)];
    let u = assemble_beam_chain(
        ElementType::B32R,
        &coords,
        &sections,
        &mat,
        [1.0, 0.0, 0.0],
        &[(0, 5, 1.0)],
        &[(20, 0, 5)],
    );
    let cs = [coords[0], coords[1], coords[2]];
    let c = ctx(
        ElementType::B32R,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..18]).unwrap();
    // Reference shear components of the eight section points.
    let reference = [
        (-1.436_048e3, 0.0),
        (-1.023_784e3, -1.023_784e3),
        (0.0, -1.436_048e3),
        (1.023_784e3, -1.023_784e3),
        (1.436_048e3, 0.0),
        (1.023_784e3, 1.023_784e3),
        (0.0, 1.436_048e3),
        (-1.023_784e3, 1.023_784e3),
    ];
    for (j, (sxz, syz)) in reference.iter().enumerate() {
        let scale = 1.436_048e3;
        assert!(
            (res[j].stress[4] - sxz).abs() <= 1.5e-2 * scale,
            "pipe4 point {} sxz {:.6e}, reference {sxz:.6e}",
            j + 1,
            res[j].stress[4]
        );
        assert!(
            (res[j].stress[5] - syz).abs() <= 1.5e-2 * scale,
            "pipe4 point {} syz {:.6e}, reference {syz:.6e}",
            j + 1,
            res[j].stress[5]
        );
        // Pure torsion: the axial stress is zero.
        assert!(res[j].stress[2].abs() < 1e-6, "pipe4 point {}", j + 1);
    }
    // The second axial station carries the same torque.
    for j in 0..8 {
        assert!((res[8 + j].stress[4] - res[j].stress[4]).abs() < 1e-9 * 1.436e3);
    }
}

#[test]
fn simplebeampipe5_reference_displacement() {
    // test/simplebeampipe5.inp has no `.dat.ref` (only the `.frd`): the deck
    // is pipe1 with `*NODE FILE, OUTPUT=2D`.  Reference tip 9.043046e-1.
    let e = 1.0e7;
    let mat = material(e, 0.3, None);
    let mut coords = Vec::new();
    for i in 0..=20 {
        coords.push([0.0, 0.0, 0.5 * i as f64]);
    }
    let sections = [(0usize, BeamSectionProps::pipe(0.11, 0.10))];
    let u = assemble_beam_chain(
        ElementType::B32R,
        &coords,
        &sections,
        &mat,
        [1.0, 0.0, 0.0],
        &[(0, 0, 1.0)],
        &[(20, 0, 5)],
    );
    assert!(
        (u[0] - 9.043_046e-1).abs() <= 2e-2 * 9.043_046e-1,
        "pipe5 tip {:.6e}",
        u[0]
    );
}

#[test]
fn b31nodthi_first_elements_match_b31_rows() {
    // test/b31nodthi.inp: elements 1-9 carry the uniform 0.25 x 0.25 section
    // and reproduce test/b31.dat.ref; element 10 uses `*NODAL THICKNESS`
    // (0.3/0.5 at node 10, 0.4/0.3 at node 11), which the equivalent beam
    // cannot represent (one section per element).  Check the first element
    // against the reference rows shared with b31.
    let (u, props, coords, mat) = b31_cantilever();
    let cs = [coords[0], coords[1]];
    let c = ctx(
        ElementType::B31,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..12]).unwrap();
    assert_eq!(res.len(), 8);
    for r in &res {
        assert!(
            (r.stress[2].abs() - 2.112_450e3).abs() <= 4e-2 * 2.112_450e3,
            "b31nodthi szz {:.6e} vs 2.112450e3",
            r.stress[2]
        );
        assert!((r.stress[4] - 1.6e1).abs() < 1e-9);
    }
}

#[test]
fn box_section_properties_and_print_scheme() {
    // test/boxprofile2.inp: BOX 50 x 50 with walls [3, 3, 3, 3].
    let props = BeamSectionProps::box_section(50.0, 50.0, [3.0; 4]);
    let inner = 44.0_f64;
    assert!((props.area - (2500.0 - inner * inner)).abs() < 1e-12);
    let i = (50.0 * 50.0_f64.powi(3) - inner * inner.powi(3)) / 12.0;
    assert!((props.i11 - i).abs() < 1e-10);
    assert!((props.i22 - i).abs() < 1e-10);
    assert_eq!(props.i12, 0.0);
    // Bredt: J = 4 A_m^2 / sum(s_i/t_i), s_i the mid-line side lengths.
    let enclosed = inner * inner;
    let sum = 4.0 * inner / 3.0;
    let j = 4.0 * enclosed * enclosed / sum;
    assert!((props.j - j).abs() < 1e-9, "J {} vs {j}", props.j);
    assert!((props.shear_k1 - 5.0 / 6.0).abs() < 1e-15);
    assert!(matches!(
        props.kind(),
        ccx_beam::BeamSectionKind::Box { .. }
    ));
    // The BOX card is only valid for B32R (`beamgeneralsections.f`), whose
    // print scheme is 2 axial stations x 16 ring points.
    assert_eq!(
        section_scheme(&ElementType::B32R, &props).unwrap().len(),
        32
    );

    // test/boxprofile2.inp: five B32R elements over L = 1000, tip load
    // -100 in global y.  The reference FRD `SZX` column is the root bending
    // moment, 1.00004e5.  Recover it from the beam stress: M = |szz| I / c.
    let mat = material(70000.0, 0.3, Some(7.85e-9));
    let e = 70000.0;
    let coords: Vec<[f64; 3]> = (0..=10).map(|i| [0.0, 0.0, 100.0 * i as f64]).collect();
    let sections = [(0usize, props)];
    let u = assemble_beam_chain(
        ElementType::B32R,
        &coords,
        &sections,
        &mat,
        [1.0, 0.0, 0.0],
        &[(10, 1, -100.0)],
        &[(0, 0, 5)],
    );
    let cs = [coords[0], coords[1], coords[2]];
    let c = ctx(
        ElementType::B32R,
        &cs,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let res = results(&c, &u[0..18]).unwrap();
    // results() reports the extreme fibre; bending is about local 1 and
    // |szz| = M c / I11 there.
    let c_extreme = (3.0 * props.i11 / props.area).sqrt();
    let moment = res[0].stress[2].abs() * props.i11 / c_extreme;
    let reference = 1.000_04e5;
    assert!(
        (moment - reference).abs() <= 6e-2 * reference,
        "boxprofile2 root moment {moment:.5e} vs reference {reference:.5e} (E={e})"
    );
}

#[test]
fn general_section_constructor_matches_userbeam2() {
    // test/userbeam2.inp: SECTION=GENERAL with 0.0625, 3.2552e-4, 0.0,
    // 3.2552e-4, 0.8333.  The fifth value is the Timoshenko shear
    // coefficient (doc/CalculiX.tex), not a torsion constant.
    let props = BeamSectionProps::general(0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333);
    assert!((props.area - 0.0625).abs() < 1e-15);
    assert!((props.i11 - 3.2552e-4).abs() < 1e-18);
    assert!((props.i12).abs() < 1e-18);
    assert!((props.shear_k1 - 0.8333).abs() < 1e-15);
    // No torsion constant on the card: J = I11 + I22 (polar inertia).
    assert!((props.j - 2.0 * 3.2552e-4).abs() < 1e-18);
    assert_eq!(props.geometry, ccx_beam::BeamGeometry::Derived);
    // Equivalent rectangle of gen3dfrom1d.f for the print points.
    let scheme = section_scheme(&ElementType::B31R, &props).unwrap();
    assert_eq!(scheme.len(), 1);
    assert_eq!(scheme[0].offset, [0.0, 0.0]);
    assert!(
        BeamSectionProps::general(0.0, 1.0, 0.0, 1.0, 0.8)
            .area
            .is_nan()
    );
}

// ---------------------------------------------------------------------------
// Cross-check against the exact `ccx-expand` solid element
// ---------------------------------------------------------------------------

fn single_beam_model() -> ccx_model::Model {
    use ccx_model::{Elastic, ElasticType, Element, ElementType, Material, Node, Section};
    let mut model = ccx_model::Model::new();
    model.nodes.push(Node::new(1, [0.0, 0.0, 0.0]));
    model.nodes.push(Node::new(2, [0.0, 0.0, 1.0]));
    model.materials.push(Material {
        name: "EL".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 1.0e7,
            poisson: 0.3,
            table: Vec::new(),
        }),
        ..Material::default()
    });
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: [0.25, 0.25],
        shape: None,
        normal: Some([1.0, 0.0, 0.0]),
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model.elements.push(Element {
        id: 1,
        etype: ElementType::B31,
        nodes: vec![0, 1],
        elset: None,
    });
    model
}

fn expanded_solid(expanded: &ccx_expand::ExpandedModel) -> (ccx_model::Element, Vec<[f64; 3]>) {
    let element = expanded.model.elements[0].clone();
    let coords = element
        .nodes
        .iter()
        .map(|&i| expanded.model.nodes[i].x)
        .collect();
    (element, coords)
}

/// The `gauss3d2`/`gauss3d3` points of the expanded solid and the print
/// scheme points of the equivalent beam must be the same physical locations.
#[test]
fn b31_section_points_match_expanded_solid() {
    let model = single_beam_model();
    let expanded = ccx_expand::expand(&model).unwrap();
    let (element, coords) = expanded_solid(&expanded);
    let ctx_fem = ccx_fem::ElementContext {
        etype: element.etype.clone(),
        coords: &coords,
        material: &model.materials[0],
        thickness: 1.0,
        orientation: None,
    };
    let solid = ccx_fem::element_results(&ctx_fem, &[0.0; 24]).unwrap();
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let mat = material(1.0e7, 0.3, None);
    let c = ctx(
        ElementType::B31,
        &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let beam = results_section(&c, &[0.0; 12]).unwrap();
    assert_eq!(solid.len(), beam.len());
    // Match points irrespective of the order of the two schemes.
    for b in &beam {
        let nearest = solid
            .iter()
            .map(|s| {
                (0..3)
                    .map(|i| (s.point[i] - b.point[i]).abs())
                    .fold(0.0_f64, f64::max)
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            nearest < 1.0e-12,
            "B31 section point {:?} missing from the expanded solid ({nearest})",
            b.point
        );
    }
}

/// Exact uniaxial stress field: `u_x = -ν ε x`, `u_y = -ν ε y`,
/// `u_z = ε z`.  Both the C3D8I expansion and the equivalent beam must give
/// `σzz = E ε` and `σxx = σyy = 0` at every section point.  This also
/// documents the one state a 6-dof beam cannot carry: the lateral Poisson
/// contraction, which is a cross-section mode rather than a beam dof.
#[test]
fn b31_axial_stress_matches_expanded_solid() {
    let model = single_beam_model();
    let expanded = ccx_expand::expand(&model).unwrap();
    let (element, coords) = expanded_solid(&expanded);
    let e = 1.0e7;
    let nu = 0.3;
    let eps = 1.0e-4;
    // Expanded nodal displacements from the physical coordinates.
    let u_solid: Vec<f64> = coords
        .iter()
        .flat_map(|x| [-nu * eps * x[0], -nu * eps * x[1], eps * x[2]])
        .collect();
    let ctx_fem = ccx_fem::ElementContext {
        etype: element.etype.clone(),
        coords: &coords,
        material: &model.materials[0],
        thickness: 1.0,
        orientation: None,
    };
    let solid = ccx_fem::element_results(&ctx_fem, &u_solid).unwrap();
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let mat = material(e, nu, None);
    let c = ctx(
        ElementType::B31,
        &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let mut u_beam = vec![0.0; 12];
    u_beam[2] = 0.0;
    u_beam[8] = eps;
    let beam = results_section(&c, &u_beam).unwrap();
    for s in &solid {
        // Nearest beam print point.
        let b = beam
            .iter()
            .min_by(|a, b| {
                let da: f64 = (0..3).map(|i| (a.point[i] - s.point[i]).powi(2)).sum();
                let db: f64 = (0..3).map(|i| (b.point[i] - s.point[i]).powi(2)).sum();
                da.partial_cmp(&db).unwrap()
            })
            .unwrap();
        assert!(
            (s.stress[2] - e * eps).abs() < 1.0e-6 * e * eps,
            "solid σzz {} vs Eε {}",
            s.stress[2],
            e * eps
        );
        assert!(
            (s.stress[0]).abs() < 1.0e-6 * e * eps,
            "solid σxx {}",
            s.stress[0]
        );
        assert!((b.stress[2] - e * eps).abs() < 1.0e-9 * e * eps);
    }
}

/// `test/beamlin.inp` runs along global x: the axial stress must be reported
/// in the global `sxx` slot.  Before the global-frame rotation it was written
/// into `szz`, which made the whole `beamlin` stress block 100 % wrong.
#[test]
fn beamlin_axial_stress_is_global_sxx() {
    let mat = material(200_000.0, 0.3, None);
    let coords = [
        [0.0, 0.0, 0.0],
        [50.0, 0.0, 0.0],
        [100.0, 0.0, 0.0],
        [125.0, 0.0, 0.0],
        [150.0, 0.0, 0.0],
    ];
    let props = BeamSectionProps::rectangular(10.0, 10.0);
    let u = assemble_beam_chain(
        ElementType::B32,
        &coords,
        &[(0usize, props)],
        &mat,
        [0.0, 1.0, 0.0],
        &[(4, 0, 5000.0)],
        &[(0, 0, 5)],
    );
    let c = ctx(
        ElementType::B32,
        &coords[0..3],
        &props,
        &mat,
        Some([0.0, 1.0, 0.0]),
        None,
    );
    let res = results_section(&c, &u[0..18]).unwrap();
    let axial = 5000.0 / props.area;
    for r in &res {
        assert!(
            (r.stress[0] - axial).abs() <= 1.0e-9 * axial,
            "global sxx = {}, expected {axial}",
            r.stress[0]
        );
        assert!(
            r.stress[2].abs() < 1.0e-6 * axial,
            "unexpected szz {}",
            r.stress[2]
        );
    }
}

// ---------------------------------------------------------------------------
// Cross-check against the expanded solid (`ccx-expand`, now with the
// CalculiX B32/B32R corner connectivity)
// ---------------------------------------------------------------------------

fn beam_model(etype: ElementType, shape: ccx_model::BeamShape) -> ccx_model::Model {
    use ccx_model::{BeamShape, Element, Node, Section};
    let thickness = match &shape {
        BeamShape::Rectangular { width, height } => [*width, *height],
        BeamShape::Circular { radius } => [2.0 * radius, 2.0 * radius],
        BeamShape::Pipe { outer, .. } => [2.0 * outer, 2.0 * outer],
        BeamShape::Box { width, height, .. } => [*width, *height],
        BeamShape::General { .. } => [1.0, 1.0],
    };
    let mut model = ccx_model::Model::new();
    for (i, z) in [0.0, 5.0, 10.0].iter().enumerate() {
        model.nodes.push(Node::new(i as i32 + 1, [0.0, 0.0, *z]));
    }
    model.materials.push(material(1.0e7, 0.3, None));
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness,
        shape: Some(shape),
        normal: Some([1.0, 0.0, 0.0]),
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    let nodes = if etype == ElementType::B31 {
        vec![0, 1]
    } else {
        vec![0, 1, 2]
    };
    model.elements.push(Element {
        id: 1,
        etype,
        nodes,
        elset: None,
    });
    model
}

fn section_from_shape(shape: &ccx_model::BeamShape) -> BeamSectionProps {
    use ccx_model::BeamShape;
    match shape {
        BeamShape::Rectangular { width, height } => BeamSectionProps::rectangular(*width, *height),
        BeamShape::Circular { radius } => BeamSectionProps::circular(*radius),
        BeamShape::Pipe { outer, inner } => BeamSectionProps::pipe(*outer, *inner),
        BeamShape::Box { width, height, t } => BeamSectionProps::box_section(*width, *height, *t),
        BeamShape::General { .. } => unreachable!(),
    }
}

/// The B32R print scheme must place its rows at the physical natural points
/// of the expanded `C3D20RB` (the `gauss3d13` 2×5×5, the 16 pipe annulus
/// points and the 32 box wall points).  Evaluate the expanded `C3D20` shape
/// functions at the natural coordinates derived from `ccx_beam` and compare
/// with the beam's own section mapping.
fn check_scheme_against_expansion(etype: ElementType, shape: ccx_model::BeamShape) {
    let model = beam_model(etype.clone(), shape.clone());
    let expanded = ccx_expand::expand(&model).unwrap();
    let element = expanded.model.elements[0].clone();
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&i| expanded.model.nodes[i].x)
        .collect();
    let props = section_from_shape(&shape);
    let scheme = section_scheme(&etype, &props).unwrap();
    let (s1, s2) = match props.geometry {
        BeamGeometry::Rectangular { width, height } => (0.5 * width, 0.5 * height),
        BeamGeometry::Elliptical { width, height } => (
            0.5 * width / std::f64::consts::SQRT_2,
            0.5 * height / std::f64::consts::SQRT_2,
        ),
        BeamGeometry::Pipe { outer, .. } => (outer, outer),
        BeamGeometry::Box { width, height, .. } => (0.5 * width, 0.5 * height),
        BeamGeometry::Derived => (1.0, 1.0),
    };
    let mat = material(1.0e7, 0.3, None);
    let source_coords: Vec<[f64; 3]> = model.elements[0]
        .nodes
        .iter()
        .map(|&i| model.nodes[i].x)
        .collect();
    let axes = {
        let c = ctx(
            etype.clone(),
            &source_coords,
            &props,
            &mat,
            Some([1.0, 0.0, 0.0]),
            None,
        );
        local_axes(&c).unwrap()
    };
    let nnode = source_coords.len();
    for point in &scheme {
        let xi = point.axial;
        let eta = -point.offset[1] / s2;
        let zeta = point.offset[0] / s1;
        let sv = ccx_fem::shape::evaluate(ccx_fem::shape::ShapeKind::Hex20, xi, eta, zeta);
        let mut solid = [0.0; 3];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..3 {
                solid[i] += sv.n[a] * x[i];
            }
        }
        let (n, _) = beam_line_shape(nnode, xi);
        let mut beam = [0.0; 3];
        for (a, x) in source_coords.iter().enumerate() {
            for i in 0..3 {
                beam[i] += n[a] * x[i];
            }
        }
        for i in 0..3 {
            beam[i] += point.offset[0] * axes[0][i] + point.offset[1] * axes[1][i];
        }
        let d = (0..3)
            .map(|i| (solid[i] - beam[i]).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            d < 1.0e-10,
            "{etype:?} {shape:?}: section point {point:?} at {solid:?} vs beam {beam:?} (d={d})"
        );
    }
}

fn beam_line_shape(nnode: usize, xi: f64) -> ([f64; 3], [f64; 3]) {
    if nnode == 2 {
        ([0.5 * (1.0 - xi), 0.5 * (1.0 + xi), 0.0], [-0.5, 0.5, 0.0])
    } else {
        (
            [0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)],
            [xi - 0.5, -2.0 * xi, xi + 0.5],
        )
    }
}

#[test]
fn b32r_rect_scheme_matches_expanded_solid() {
    check_scheme_against_expansion(
        ElementType::B32R,
        ccx_model::BeamShape::Rectangular {
            width: 0.25,
            height: 0.25,
        },
    );
}

#[test]
fn b32r_pipe_scheme_matches_expanded_solid() {
    check_scheme_against_expansion(
        ElementType::B32R,
        ccx_model::BeamShape::Pipe {
            outer: 0.11,
            inner: 0.10,
        },
    );
}

#[test]
fn b32r_box_scheme_matches_expanded_solid() {
    check_scheme_against_expansion(
        ElementType::B32R,
        ccx_model::BeamShape::Box {
            width: 50.0,
            height: 50.0,
            t: [3.0; 4],
        },
    );
}

#[test]
fn b32_c3d20_scheme_matches_expanded_solid() {
    check_scheme_against_expansion(
        ElementType::B32,
        ccx_model::BeamShape::Rectangular {
            width: 0.25,
            height: 0.25,
        },
    );
}

/// Exact uniaxial field on the quadratic `B32`/`C3D20` expansion: both give
/// `σzz = Eε` and `σxx = σyy = 0` at all 27 `gauss3d3` points.
#[test]
fn b32_axial_stress_matches_expanded_solid() {
    let model = beam_model(
        ElementType::B32,
        ccx_model::BeamShape::Rectangular {
            width: 0.25,
            height: 0.25,
        },
    );
    let expanded = ccx_expand::expand(&model).unwrap();
    let element = expanded.model.elements[0].clone();
    assert_eq!(element.etype, ElementType::C3D20);
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&i| expanded.model.nodes[i].x)
        .collect();
    let e = 1.0e7;
    let nu = 0.3;
    let eps = 1.0e-4;
    let u_solid: Vec<f64> = coords
        .iter()
        .flat_map(|x| [-nu * eps * x[0], -nu * eps * x[1], eps * x[2]])
        .collect();
    let ctx_fem = ccx_fem::ElementContext {
        etype: element.etype.clone(),
        coords: &coords,
        material: &model.materials[0],
        thickness: 1.0,
        orientation: None,
    };
    let solid = ccx_fem::element_results(&ctx_fem, &u_solid).unwrap();
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let mat = material(e, nu, None);
    let c = ctx(
        ElementType::B32,
        &[[0.0, 0.0, 0.0], [0.0, 0.0, 5.0], [0.0, 0.0, 10.0]],
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let mut u_beam = vec![0.0; 18];
    for k in 0..3 {
        u_beam[6 * k + 2] = eps * 5.0 * k as f64;
    }
    let beam = results_section(&c, &u_beam).unwrap();
    assert_eq!(solid.len(), 27);
    for s in &solid {
        assert!((s.stress[2] - e * eps).abs() < 1.0e-6 * e * eps);
        assert!(s.stress[0].abs() < 1.0e-6 * e * eps);
        assert!(s.stress[1].abs() < 1.0e-6 * e * eps);
    }
    for b in &beam {
        assert!((b.stress[2] - e * eps).abs() < 1.0e-9 * e * eps);
    }
}

/// Pure bending must report **zero** transverse shear in the global frame.
///
/// `test/beamlin.inp` is an axial member along x; its reference `sxy/syy` are
/// not a beam shear: they appear at the 10×10 → 5×5 **section change**
/// (element 2), where the expanded C3D20 knot constrains the lateral
/// contraction.  Element 1 (uniform section) has `|sxy| ≤ 0.23` and
/// `|syy| ≤ 4.96` (≤2.4 % of the block maximum); element 2 reaches
/// `|syy| = 40.43` (19.3 %).  A six-dof Timoshenko state has no such
/// transition mode, so this crate deliberately reports zero there; the fix is
/// to re-evaluate the `B32` (`C3D20`) results from the expanded solid, as the
/// solver already does for `B32R` (`C3D20RB`).
#[test]
fn pure_bending_has_no_transverse_shear() {
    let e = 1.0e7;
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let mat = material(e, 0.3, None);
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let c = ctx(
        ElementType::B31,
        &coords,
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    // Bending about local 2 (y): u1 = ½κz², θ2 = κz, no shear.
    let kappa = 1.0e-4;
    let mut u = [0.0; 12];
    u[0] = 0.0;
    u[6] = 0.5 * kappa;
    u[4] = 0.0;
    u[10] = kappa;
    let res = results_section(&c, &u).unwrap();
    for point in &res {
        assert!(point.stress[3].abs() < 1e-9, "sxy {}", point.stress[3]);
        assert!(point.stress[4].abs() < 1e-9, "sxz {}", point.stress[4]);
        assert!(point.stress[5].abs() < 1e-9, "syz {}", point.stress[5]);
    }

    // Pure axial along x (the beamlin orientation) has zero lateral stress too.
    let coords_x = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let c = ctx(
        ElementType::B31,
        &coords_x,
        &props,
        &mat,
        Some([0.0, 1.0, 0.0]),
        None,
    );
    let mut u = [0.0; 12];
    u[6] = 1.0e-4;
    for point in results_section(&c, &u).unwrap() {
        assert!(point.stress[1].abs() < 1e-9, "syy {}", point.stress[1]);
        assert!(point.stress[2].abs() < 1e-9, "szz {}", point.stress[2]);
        assert!(point.stress[3].abs() < 1e-9, "sxy {}", point.stress[3]);
        assert!(
            (point.stress[0] - 1.0e3).abs() < 1e-6,
            "sxx {}",
            point.stress[0]
        );
    }
}

/// The `b31` lateral stress is the C3D8I residual Poisson stress, not a beam
/// state.
///
/// The port's C3D8I on the exact free-contraction bending field
/// (`u_x = ½κz² + ½νκ(x²−y²)`, `u_y = νκxy`, `u_z = −κxz`) gives zero lateral
/// stress and the exact `σzz` — so the element is consistent.  Imposing the
/// rigid-section kinematics (`u_x` constant over the section, as a six-dof
/// beam does) instead gives `σyy = ν σzz` (plane strain); the reference's
/// small `syy ≈ ±26` is the residual between the two, from one C3D8I element
/// through the cross-section.  The equivalent beam reports zero lateral
/// stress (the converged limit).
#[test]
fn b31_lateral_stress_is_the_c3d8i_cross_section_residual() {
    let e = 1.0e7;
    let nu = 0.3;
    let kappa = 1.0e-3;
    let coords = [
        [-0.125, 0.125, 0.0],
        [-0.125, 0.125, 1.0],
        [-0.125, -0.125, 1.0],
        [-0.125, -0.125, 0.0],
        [0.125, 0.125, 0.0],
        [0.125, 0.125, 1.0],
        [0.125, -0.125, 1.0],
        [0.125, -0.125, 0.0],
    ];
    let mat = material(e, nu, None);
    // Exact free-contraction field: zero lateral stress.
    let u_exact: Vec<f64> = coords
        .iter()
        .flat_map(|p| {
            let (x, y, z) = (p[0], p[1], p[2]);
            [
                0.5 * kappa * z * z + 0.5 * nu * kappa * x * x - 0.5 * nu * kappa * y * y,
                nu * kappa * x * y,
                -kappa * x * z,
            ]
        })
        .collect();
    let fctx = ccx_fem::ElementContext {
        etype: ElementType::C3D8I,
        coords: &coords,
        material: &mat,
        thickness: 1.0,
        orientation: None,
    };
    let exact = ccx_fem::element_results(&fctx, &u_exact).unwrap();
    for p in &exact {
        assert!(
            p.stress[0].abs() < 1e-6 * e * kappa * 0.125,
            "sxx {}",
            p.stress[0]
        );
        assert!(
            p.stress[1].abs() < 1e-6 * e * kappa * 0.125,
            "syy {}",
            p.stress[1]
        );
        assert!(
            p.stress[3].abs() < 1e-6 * e * kappa * 0.125,
            "sxy {}",
            p.stress[3]
        );
    }
    // Rigid-section field (constant u_x over the section): plane-strain
    // lateral stress `syy = ν szz`.
    let u_rigid: Vec<f64> = coords
        .iter()
        .flat_map(|p| {
            let (x, z) = (p[0], p[2]);
            [0.5 * kappa * z * z, 0.0, -kappa * x * z]
        })
        .collect();
    let rigid = ccx_fem::element_results(&fctx, &u_rigid).unwrap();
    for p in &rigid {
        let ratio = p.stress[1] / p.stress[2];
        assert!(
            (ratio - nu).abs() < 1e-6,
            "plane-strain syy/szz = {ratio} vs nu {nu}"
        );
    }
    // The equivalent beam reports zero lateral stress for the same bending.
    let props = BeamSectionProps::rectangular(0.25, 0.25);
    let c = ctx(
        ElementType::B31,
        &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        &props,
        &mat,
        Some([1.0, 0.0, 0.0]),
        None,
    );
    let mut u = [0.0; 12];
    u[6] = 0.5 * kappa; // node 2, u_x
    u[10] = kappa; // node 2, theta_y
    for p in results_section(&c, &u).unwrap() {
        assert_eq!(p.stress[1], 0.0);
        assert_eq!(p.stress[0], 0.0);
        // The print point sits at `x1 = point.x`; `σzz = -E κ x1`.
        let expected = e * kappa * p.point[0].abs();
        assert!(
            (p.stress[2].abs() - expected).abs() < 1e-6 * expected,
            "beam szz {} vs {expected}",
            p.stress[2]
        );
    }
}
