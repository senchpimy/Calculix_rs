//! Element-level tests of `ccx-thermal`.
//!
//! The reference values marked "DAT.REF" come from the CalculiX reference
//! decks in `../test/*.dat.ref`; they are quoted in the assertion messages.

use ccx_model::{ElementType, FaceLabel, Material};
use ccx_thermal::{
    ThermalContext, capacity_matrix, conductivity_from_material, conductivity_matrix,
    dofs_per_node, film_matrix, film_vector, flux_vector, radiation_matrix, radiation_matrix_at,
    radiation_vector, results,
};

// ---------------------------------------------------------------------------
// Small dense solver (test only)
// ---------------------------------------------------------------------------

/// Solve `a x = b` (row-major `n x n`) by Gauss-Jordan with partial pivoting.
fn solve(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let w = n + 1;
    let mut m = vec![0.0; n * w];
    for i in 0..n {
        m[i * w..i * w + n].copy_from_slice(&a[i * n..i * n + n]);
        m[i * w + n] = b[i];
    }
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if m[r * w + col].abs() > m[piv * w + col].abs() {
                piv = r;
            }
        }
        assert!(
            m[piv * w + col].abs() > 1e-13,
            "singular reduced system at column {col}"
        );
        if piv != col {
            for j in 0..=n {
                m.swap(col * w + j, piv * w + j);
            }
        }
        let p = m[col * w + col];
        for j in col..=n {
            m[col * w + j] /= p;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = m[r * w + col];
            if f != 0.0 {
                for j in col..=n {
                    m[r * w + j] -= f * m[col * w + j];
                }
            }
        }
    }
    (0..n).map(|i| m[i * w + n]).collect()
}

/// Solve one element with prescribed temperatures and nodal loads, adding an
/// optional extra element matrix (film, radiation).
fn solve_element(
    ctx: &ThermalContext<'_>,
    fixed: &[(usize, f64)],
    extra: Option<&[f64]>,
    f: &[f64],
) -> Vec<f64> {
    let n = ctx.coords.len();
    let mut k = conductivity_matrix(ctx).expect("conductivity");
    if let Some(e) = extra {
        assert_eq!(e.len(), n * n);
        for (ki, ei) in k.iter_mut().zip(e) {
            *ki += ei;
        }
    }
    let mut t = vec![0.0; n];
    for &(i, v) in fixed {
        t[i] = v;
    }
    let free: Vec<usize> = (0..n)
        .filter(|i| !fixed.iter().any(|(j, _)| j == i))
        .collect();
    let m = free.len();
    let mut a = vec![0.0; m * m];
    let mut b = vec![0.0; m];
    for (r, &i) in free.iter().enumerate() {
        b[r] = f[i];
        for &(j, tj) in fixed {
            b[r] -= k[i * n + j] * tj;
        }
        for (c, &j) in free.iter().enumerate() {
            a[r * m + c] = k[i * n + j];
        }
    }
    let x = solve(&a, &b, m);
    for (r, &i) in free.iter().enumerate() {
        t[i] = x[r];
    }
    t
}

fn matvec(m: &[f64], v: &[f64], n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| (0..n).map(|j| m[i * n + j] * v[j]).sum())
        .collect()
}

// ---------------------------------------------------------------------------
// Reference geometries (unit cube / unit square, CalculiX node order)
// ---------------------------------------------------------------------------

fn hex8() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn hex20() -> Vec<[f64; 3]> {
    let mut c = hex8();
    // midside nodes 9..20: 1-2, 2-3, 3-4, 4-1, 5-6, 6-7, 7-8, 8-5, 1-5, 2-6,
    // 3-7, 4-8
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 0.5, 1.0],
        [0.5, 1.0, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [1.0, 1.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

fn tet4() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
}

fn tet10() -> Vec<[f64; 3]> {
    let mut c = tet4();
    // 5:1-2, 6:2-3, 7:3-1, 8:1-4, 9:2-4, 10:3-4
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ]);
    c
}

fn wedge6() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn wedge15() -> Vec<[f64; 3]> {
    let mut c = wedge6();
    // 7:1-2, 8:2-3, 9:3-1, 10:4-5, 11:5-6, 12:6-4, 13:1-4, 14:2-5, 15:3-6
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [0.5, 0.5, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

fn quad4() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
}

fn quad8() -> Vec<[f64; 3]> {
    let mut c = quad4();
    // 5:1-2, 6:2-3, 7:3-4, 8:4-1
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]);
    c
}

fn tri3() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

fn tri6() -> Vec<[f64; 3]> {
    let mut c = tri3();
    // 4:1-2, 5:2-3, 6:3-1
    c.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
    c
}

/// Plane-element thickness used by the family sweep.
const T: f64 = 0.5;

/// `(type, coords, volume, area of face 1 / edge 1)`, the area including the
/// thickness for plane elements.
fn all_elements() -> Vec<(ElementType, Vec<[f64; 3]>, f64, f64)> {
    use ElementType::*;
    vec![
        (C3D4, tet4(), 1.0 / 6.0, 0.5),
        (C3D6, wedge6(), 0.5, 0.5),
        (C3D8, hex8(), 1.0, 1.0),
        (C3D8R, hex8(), 1.0, 1.0),
        (C3D8I, hex8(), 1.0, 1.0),
        (C3D10, tet10(), 1.0 / 6.0, 0.5),
        (C3D15, wedge15(), 0.5, 0.5),
        (C3D20, hex20(), 1.0, 1.0),
        (C3D20R, hex20(), 1.0, 1.0),
        (CPS3, tri3(), 0.5 * 0.5, 1.0 * T),
        (CPS4, quad4(), 1.0 * T, 1.0 * T),
        (CPS4R, quad4(), 1.0 * T, 1.0 * T),
        (CPS6, tri6(), 0.5 * T, 1.0 * T),
        (CPS8, quad8(), 1.0 * T, 1.0 * T),
        (CPS8R, quad8(), 1.0 * T, 1.0 * T),
        (CPE3, tri3(), 0.5 * T, 1.0 * T),
        (CPE4, quad4(), 1.0 * T, 1.0 * T),
        (CPE4R, quad4(), 1.0 * T, 1.0 * T),
        (CPE6, tri6(), 0.5 * T, 1.0 * T),
        (CPE8, quad8(), 1.0 * T, 1.0 * T),
        (CPE8R, quad8(), 1.0 * T, 1.0 * T),
    ]
}

fn is_solid(etype: &ElementType) -> bool {
    use ElementType::*;
    matches!(
        etype,
        C3D4 | C3D6 | C3D8 | C3D8R | C3D8I | C3D10 | C3D15 | C3D20 | C3D20R
    )
}

/// First face label of an element (S1 for solids, P1 for plane elements).
fn first_face(etype: &ElementType) -> FaceLabel {
    if is_solid(etype) {
        FaceLabel::S(1)
    } else {
        FaceLabel::P(1)
    }
}

fn ctx<'a>(etype: ElementType, coords: &'a [[f64; 3]], k: f64) -> ThermalContext<'a> {
    ThermalContext {
        etype,
        coords,
        conductivity: k,
        thickness: T,
    }
}

/// Relative comparison; the tolerance is scaled by `max(1, |got|, |want|)` so
/// that the same value works for zero and for `rho c V`.
fn assert_close(got: f64, want: f64, tol: f64, what: &str) {
    let scale = got.abs().max(want.abs()).max(1.0);
    assert!(
        (got - want).abs() <= tol * scale,
        "{what}: got {got:.15e}, want {want:.15e} (|diff| = {:.3e} > {:.3e})",
        (got - want).abs(),
        tol * scale
    );
}

// ---------------------------------------------------------------------------
// Steady conduction
// ---------------------------------------------------------------------------

/// Four C3D8 elements in a row (length 4, unit square cross-section).
fn bar_mesh() -> (Vec<[f64; 3]>, Vec<Vec<usize>>) {
    let mut coords = Vec::new();
    for i in 0..5 {
        let x = i as f64;
        coords.push([x, 0.0, 0.0]);
        coords.push([x, 1.0, 0.0]);
        coords.push([x, 1.0, 1.0]);
        coords.push([x, 0.0, 1.0]);
    }
    let elements = (0..4)
        .map(|e| (0..8).map(|a| 4 * e + a).collect())
        .collect();
    (coords, elements)
}

#[test]
fn bar_steady_conduction_exact_linear_profile() {
    // Bar 0 <= x <= 4, T(0) = 100, inward flux q = -100 on the x = 4 end.
    // Analytic solution: dT/dx = q/k, T(x) = 100 - 2 x, qx = -k dT/dx = 100.
    let k = 50.0;
    let q = -100.0;
    let (coords, elements) = bar_mesh();
    let nnode = coords.len();
    let mut kg = vec![0.0; nnode * nnode];
    let mut f = vec![0.0; nnode];

    for nodes in &elements {
        let local: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let c = ctx(ElementType::C3D8, &local, k);
        let ke = conductivity_matrix(&c).unwrap();
        for (a, &ia) in nodes.iter().enumerate() {
            for (b, &ib) in nodes.iter().enumerate() {
                kg[ia * nnode + ib] += ke[a * 8 + b];
            }
        }
    }
    // The last element carries the end face (local S2 = global nodes 4,7,6,5).
    let last: Vec<[f64; 3]> = elements[3].iter().map(|&i| coords[i]).collect();
    let fe = flux_vector(&ctx(ElementType::C3D8, &last, k), FaceLabel::S(2), q).unwrap();
    assert_close(fe.iter().sum::<f64>(), q * 1.0, 1e-12, "total end flux");
    for (a, &ia) in elements[3].iter().enumerate() {
        f[ia] += fe[a];
    }

    let fixed: Vec<(usize, f64)> = (0..4).map(|i| (i, 100.0)).collect();
    let free: Vec<usize> = (4..nnode).collect();
    let m = free.len();
    let mut a = vec![0.0; m * m];
    let mut b = vec![0.0; m];
    for (r, &i) in free.iter().enumerate() {
        b[r] = f[i];
        for &(j, tj) in &fixed {
            b[r] -= kg[i * nnode + j] * tj;
        }
        for (c, &j) in free.iter().enumerate() {
            a[r * m + c] = kg[i * nnode + j];
        }
    }
    let x = solve(&a, &b, m);
    let mut t = vec![0.0; nnode];
    for &(i, v) in &fixed {
        t[i] = v;
    }
    for (r, &i) in free.iter().enumerate() {
        t[i] = x[r];
    }

    for (i, &ti) in t.iter().enumerate() {
        let xi = coords[i][0];
        assert_close(ti, 100.0 - 2.0 * xi, 1e-10, "nodal temperature");
    }
    for nodes in &elements {
        let local: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let tl: Vec<f64> = nodes.iter().map(|&i| t[i]).collect();
        let out = results(&ctx(ElementType::C3D8, &local, k), &tl).unwrap();
        for r in &out {
            assert_close(r.flux[0], 100.0, 1e-9, "qx");
            assert_close(r.flux[1], 0.0, 1e-9, "qy");
            assert_close(r.flux[2], 0.0, 1e-9, "qz");
        }
    }
}

/// Unit cube of the `oneel20df.inp` deck (20-node brick), same node order as
/// the reference deck.
#[test]
fn cube_imposed_flux_matches_oneel20df() {
    // DAT.REF oneel20df.dat.ref: NT = -2 on the loaded face (nodes 1-4,
    // 9-12), HFL qx = +100 everywhere (k = 50, *DFLUX S1, -100).
    let k = 50.0;
    let coords = hex20();
    let c = ctx(ElementType::C3D20R, &coords, k);
    // x = 1 face of this node ordering is S4 (see ccx_fem::pressure_vector).
    let face = FaceLabel::S(4);
    let face_nodes: Vec<usize> = (0..20).filter(|&i| coords[i][0] == 1.0).collect();
    assert_eq!(face_nodes, vec![1, 2, 5, 6, 9, 13, 17, 18]);
    // Fix only the x = 0 face; the midside nodes at x = 0.5 are unknowns.
    let fixed: Vec<(usize, f64)> = (0..20)
        .filter(|&i| coords[i][0] == 0.0)
        .map(|i| (i, 0.0))
        .collect();
    let f = flux_vector(&c, face, -100.0).unwrap();
    assert_close(f.iter().sum::<f64>(), -100.0, 1e-12, "total flux");
    let t = solve_element(&c, &fixed, None, &f);
    for &i in &face_nodes {
        assert_close(t[i], -2.0, 1e-10, "DAT.REF oneel20df NT");
    }
    for r in results(&c, &t).unwrap() {
        assert_close(r.flux[0], 100.0, 1e-9, "DAT.REF oneel20df HFL qx");
        assert_close(r.flux[1], 0.0, 1e-9, "qy");
        assert_close(r.flux[2], 0.0, 1e-9, "qz");
    }
}

#[test]
fn concentrated_flux_matches_oneel20cf() {
    // DAT.REF oneel20cf.dat.ref: four corner nodes carry +10 and four
    // midside nodes -40 (total -120, *CFLUX) on the x = 1 face; the steady
    // solution is T = -2.4 there and qx = +120.
    let k = 50.0;
    let coords = hex20();
    let c = ctx(ElementType::C3D20R, &coords, k);
    let face = FaceLabel::S(4);
    let f = flux_vector(&c, face, -120.0).unwrap();
    // Uniform-flux consistent loads: -q/12 at the corners, q/3 midside.
    for &i in &[1usize, 2, 5, 6] {
        assert_close(f[i], 10.0, 1e-12, "corner consistent flux");
    }
    for &i in &[9usize, 13, 17, 18] {
        assert_close(f[i], -40.0, 1e-12, "midside consistent flux");
    }
    assert_close(f.iter().sum::<f64>(), -120.0, 1e-12, "total flux");

    let face_nodes: Vec<usize> = (0..20).filter(|&i| coords[i][0] == 1.0).collect();
    let fixed: Vec<(usize, f64)> = (0..20)
        .filter(|&i| coords[i][0] == 0.0)
        .map(|i| (i, 0.0))
        .collect();
    let t = solve_element(&c, &fixed, None, &f);
    for &i in &face_nodes {
        assert_close(t[i], -2.4, 1e-10, "DAT.REF oneel20cf NT");
    }
    for r in results(&c, &t).unwrap() {
        assert_close(r.flux[0], 120.0, 1e-9, "DAT.REF oneel20cf HFL qx");
    }
}

#[test]
fn film_matches_oneel20fi() {
    // DAT.REF oneel20fi.dat.ref: *FILM F1, sink -12, h 10 on the x = 1 face,
    // T = 0 on x = 0 => T = -2 on the film face (k = 50).
    let k = 50.0;
    let coords = hex20();
    let c = ctx(ElementType::C3D20R, &coords, k);
    let face = FaceLabel::S(4);
    let face_nodes: Vec<usize> = (0..20).filter(|&i| coords[i][0] == 1.0).collect();
    let fixed: Vec<(usize, f64)> = (0..20)
        .filter(|&i| coords[i][0] == 0.0)
        .map(|i| (i, 0.0))
        .collect();
    let km = film_matrix(&c, face, 10.0).unwrap();
    let f = film_vector(&c, face, 10.0, -12.0).unwrap();
    assert_close(f.iter().sum::<f64>(), 10.0 * -12.0 * 1.0, 1e-10, "h Tref A");
    let t = solve_element(&c, &fixed, Some(&km), &f);
    for &i in &face_nodes {
        assert_close(t[i], -2.0, 1e-10, "DAT.REF oneel20fi NT");
    }
    for r in results(&c, &t).unwrap() {
        assert_close(r.flux[0], 100.0, 1e-9, "DAT.REF oneel20fi HFL qx");
    }
}

#[test]
fn radiation_matches_oneel8ra() {
    // DAT.REF oneel8ra.dat.ref: k = 50, *RADIATE R1, environment -12,
    // emissivity 1, absolute zero -273.15, Stefan-Boltzmann 5.669e-8,
    // T = 0 on x = 0 => T = -0.9507386 on x = 1, qx = 47.53693.
    let k = 50.0;
    let coords = hex8();
    let c = ctx(ElementType::C3D8, &coords, k);
    let face = FaceLabel::S(4);
    let t0 = -273.15;
    let sigma = 5.669e-8;
    let t_env = -12.0;
    let face_nodes = [1usize, 2, 5, 6];

    // Nonlinear residual of the free (x = 1) dofs for a uniform face
    // temperature t1:  K T - radiation_vector(T) = 0.
    let residual = |t1: f64| -> f64 {
        let mut t = vec![0.0; 8];
        for &i in &face_nodes {
            t[i] = t1;
        }
        let km = conductivity_matrix(&c).unwrap();
        let vec = radiation_vector(&c, face, 1.0, sigma, t0, t1, t_env).unwrap();
        let kt = matvec(&km, &t, 8);
        kt[face_nodes[0]] - vec[face_nodes[0]]
    };

    // Bisection on the monotone residual, bracket [-5, 0].
    let (mut lo, mut hi) = (-5.0, 0.0);
    assert!(residual(lo) < 0.0 && residual(hi) > 0.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if residual(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let t1 = 0.5 * (lo + hi);
    assert_close(t1, -0.950_738_6, 1e-7, "DAT.REF oneel8ra NT");
    assert_close(-k * t1, 47.536_93, 1e-4, "DAT.REF oneel8ra HFL qx");

    // The same solution satisfies the Newton update built from the API
    // matrices: (K + K_rad) T = K_rad * t_surface + radiation_vector.
    let rmat = radiation_matrix_at(&c, face, 1.0, sigma, t0, t1).unwrap();
    let mut lhs = conductivity_matrix(&c).unwrap();
    for (l, r) in lhs.iter_mut().zip(&rmat) {
        *l += r;
    }
    let vec = radiation_vector(&c, face, 1.0, sigma, t0, t1, t_env).unwrap();
    let rhs = matvec(
        &rmat,
        &{
            let mut v = vec![0.0; 8];
            for &i in &face_nodes {
                v[i] = t1;
            }
            v
        },
        8,
    );
    let mut t = vec![0.0; 8];
    for &i in &face_nodes {
        t[i] = t1;
    }
    let lhs_t = matvec(&lhs, &t, 8);
    for &i in &face_nodes {
        assert_close(lhs_t[i], rhs[i] + vec[i], 1e-9, "radiation Newton balance");
    }
}

// ---------------------------------------------------------------------------
// Integrals over every supported family
// ---------------------------------------------------------------------------

#[test]
fn conductivity_is_symmetric_with_constant_mode() {
    for (etype, coords, _, _) in all_elements() {
        let c = ctx(etype.clone(), &coords, 3.5);
        let n = coords.len();
        let km = conductivity_matrix(&c).unwrap();
        assert_eq!(km.len(), n * n);
        for i in 0..n {
            for j in 0..n {
                assert_close(km[i * n + j], km[j * n + i], 1e-9, "symmetry");
            }
        }
        // K * 1 = 0: a constant temperature carries no energy.
        for i in 0..n {
            let row: f64 = (0..n).map(|j| km[i * n + j]).sum();
            assert_close(row, 0.0, 1e-9, "constant mode");
        }
        let energy: f64 = km.iter().sum();
        assert_close(energy, 0.0, 1e-9, "total energy of the constant mode");
        // Positive semi-definite: the quadratic form of a linear field is
        // non-negative (the exact flux of a linear field is constant).
        let lin: Vec<f64> = coords.iter().map(|x| 2.0 * x[0] - 3.0 * x[1]).collect();
        let kx = matvec(&km, &lin, n);
        let q: f64 = lin.iter().zip(&kx).map(|(a, b)| a * b).sum();
        assert!(q >= -1e-12, "{etype:?}: quadratic form {q} < 0");
    }
}

#[test]
fn capacity_total_is_rho_c_volume() {
    let (rho, cp) = (1000.0, 500.0);
    for (etype, coords, volume, _) in all_elements() {
        let c = ctx(etype.clone(), &coords, 1.0);
        let n = coords.len();
        let cm = capacity_matrix(&c, rho, cp).unwrap();
        for i in 0..n {
            for j in 0..n {
                assert_close(cm[i * n + j], cm[j * n + i], 1e-9, "capacity symmetry");
            }
        }
        let total: f64 = cm.iter().sum();
        assert_close(total, rho * cp * volume, 1e-9, "rho c V");
        // A lumped/consistent capacity is not entry-wise positive for
        // quadratic families (N_a < 0 away from its node), but the diagonal
        // and the total are.
        for i in 0..n {
            assert!(cm[i * n + i] > 0.0, "{etype:?}: non-positive diagonal");
        }
    }
}

#[test]
fn film_matrix_and_vector_integrals() {
    let (h, t_ref) = (7.0, 250.0);
    for (etype, coords, _, area) in all_elements() {
        let c = ctx(etype.clone(), &coords, 1.0);
        let n = coords.len();
        let face = first_face(&etype);
        let km = film_matrix(&c, face, h).unwrap();
        assert_eq!(km.len(), n * n);
        for i in 0..n {
            for j in 0..n {
                assert_close(km[i * n + j], km[j * n + i], 1e-9, "film symmetry");
            }
        }
        // sum of all rows = integral(h) dA
        let all: f64 = km.iter().sum();
        assert_close(all, h * area, 1e-9, "h A");

        // every row sum is the consistent h * integral(N_i) dA
        let fv1 = film_vector(&c, face, h, 1.0).unwrap();
        for i in 0..n {
            let row: f64 = (0..n).map(|j| km[i * n + j]).sum();
            assert_close(row, fv1[i], 1e-10, "row sum vs h*int(N_i)");
        }
        let fv = film_vector(&c, face, h, t_ref).unwrap();
        assert_close(fv.iter().sum::<f64>(), h * t_ref * area, 1e-9, "h Tref A");
        for i in 0..n {
            assert_close(fv[i], t_ref * fv1[i], 1e-10, "linearity in Tref");
        }
    }
}

#[test]
fn flux_vector_sums_to_q_times_area() {
    for (etype, coords, _, area) in all_elements() {
        let c = ctx(etype.clone(), &coords, 1.0);
        let face = first_face(&etype);
        for q in [-100.0, 0.0, 25.0] {
            let f = flux_vector(&c, face, q).unwrap();
            assert_eq!(f.len(), coords.len());
            // Positive q = heat into the body: the total nodal load is +q*A.
            // Individual nodal values may have the opposite sign for
            // quadratic faces (consistent load of a uniform flux).
            assert_close(f.iter().sum::<f64>(), q * area, 1e-9, "q A");
            if q > 0.0 {
                let energy: f64 = f.iter().zip(&f).map(|(a, _)| a).sum::<f64>();
                assert!(energy > 0.0);
            }
        }
    }
}

#[test]
fn radiation_linearization_matches_film() {
    let (eps, sigma, t0): (f64, f64, f64) = (0.8, 5.669e-8, -273.15);
    for t_surface in [-50.0, 20.0, 400.0] {
        let h_r = 4.0 * eps * sigma * (t_surface - t0).powi(3);
        for (etype, coords, _, _) in all_elements() {
            let c = ctx(etype.clone(), &coords, 1.0);
            let face = first_face(&etype);
            let rmat = radiation_matrix(&c, face, eps, sigma, t0).unwrap();
            let rat = radiation_matrix_at(&c, face, eps, sigma, t0, t_surface).unwrap();
            let fmat = film_matrix(&c, face, h_r).unwrap();
            for i in 0..rat.len() {
                assert_close(rat[i], fmat[i], 1e-10, "h_r S vs film matrix");
            }
            // S = eps sigma * integral(N N), independent of temperature.
            let unit = film_matrix(&c, face, eps * sigma).unwrap();
            for i in 0..unit.len() {
                assert_close(rmat[i], unit[i], 1e-12, "radiation shape integral");
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Plane elements
// ---------------------------------------------------------------------------

#[test]
fn plane_element_conduction_with_thickness() {
    // CPS4 unit square, thickness 0.5, prescribed linear field
    // T = 10 + 4 x - 6 y. grad(T) = (4, -6, 0), q = -k grad(T).
    let coords = quad4();
    let k = 12.0;
    let c = ctx(ElementType::CPS4, &coords, k);
    let t: Vec<f64> = coords
        .iter()
        .map(|x| 10.0 + 4.0 * x[0] - 6.0 * x[1])
        .collect();
    let out = results(&c, &t).unwrap();
    assert_eq!(out.len(), 4);
    for r in &out {
        assert_close(
            r.temperature,
            10.0 + 4.0 * r.point[0] - 6.0 * r.point[1],
            1e-10,
            "T",
        );
        assert_close(r.flux[0], -k * 4.0, 1e-9, "qx");
        assert_close(r.flux[1], -k * -6.0, 1e-9, "qy");
        assert_close(r.flux[2], 0.0, 1e-12, "qz");
    }
    // Capacity includes the thickness: rho c A t.
    let cm = capacity_matrix(&c, 2.0, 3.0).unwrap();
    assert_close(
        cm.iter().sum::<f64>(),
        2.0 * 3.0 * 1.0 * T,
        1e-12,
        "rho c A t",
    );
    // Edge load includes the thickness: h * length * t.
    let fm = film_matrix(&c, FaceLabel::P(1), 5.0).unwrap();
    assert_close(fm.iter().sum::<f64>(), 5.0 * 1.0 * T, 1e-12, "h L t");
}

// ---------------------------------------------------------------------------
// Errors and edge cases
// ---------------------------------------------------------------------------

#[test]
fn error_cases() {
    let coords = hex8();
    let c = ctx(ElementType::C3D8, &coords, 50.0);
    // Bad element families.
    for etype in [ElementType::B31, ElementType::S4, ElementType::T3D2] {
        let c = ThermalContext {
            etype,
            coords: &coords,
            conductivity: 1.0,
            thickness: 1.0,
        };
        assert!(matches!(
            conductivity_matrix(&c),
            Err(ccx_thermal::ThermalError::Unsupported(_))
        ));
    }
    // Node count.
    let short = &coords[..4];
    let c3 = ThermalContext {
        etype: ElementType::C3D8,
        coords: short,
        conductivity: 1.0,
        thickness: 1.0,
    };
    assert!(matches!(
        conductivity_matrix(&c3),
        Err(ccx_thermal::ThermalError::NodeCount {
            expected: 8,
            got: 4,
            ..
        })
    ));
    // Unsupported face labels.
    assert!(matches!(
        flux_vector(&c, FaceLabel::S(7), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    assert!(matches!(
        flux_vector(&c, FaceLabel::P(1), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    assert!(matches!(
        film_matrix(&c, FaceLabel::ShellFace(1), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    let q = quad4();
    let cq = ctx(ElementType::CPS4, &q, 1.0);
    assert!(matches!(
        flux_vector(&cq, FaceLabel::S(1), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    assert!(matches!(
        flux_vector(&cq, FaceLabel::P(5), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    // Conductivity: negative in the context, missing/invalid in a material.
    let bad = ctx(ElementType::C3D8, &coords, -1.0);
    assert!(matches!(
        conductivity_matrix(&bad),
        Err(ccx_thermal::ThermalError::InvalidConductivity { .. })
    ));
    let no_k = Material::default();
    assert!(matches!(
        conductivity_from_material(&no_k),
        Err(ccx_thermal::ThermalError::MissingConductivity { .. })
    ));
    assert!(matches!(
        ThermalContext::from_material(ElementType::C3D8, &coords, &no_k, 1.0),
        Err(ccx_thermal::ThermalError::MissingConductivity { .. })
    ));
    let mut mk = Material {
        name: "STEEL".into(),
        ..Material::default()
    };
    mk.conductivity = Some(45.0);
    let ok = ThermalContext::from_material(ElementType::C3D8, &coords, &mk, 1.0).unwrap();
    assert_eq!(ok.conductivity, 45.0);
    mk.conductivity = Some(f64::NAN);
    assert!(matches!(
        conductivity_from_material(&mk),
        Err(ccx_thermal::ThermalError::InvalidConductivity { .. })
    ));
    // Thickness of a plane element.
    let cq0 = ThermalContext {
        etype: ElementType::CPS4,
        coords: &q,
        conductivity: 1.0,
        thickness: 0.0,
    };
    assert!(matches!(
        conductivity_matrix(&cq0),
        Err(ccx_thermal::ThermalError::InvalidThickness { .. })
    ));
    // Results length.
    assert!(matches!(
        results(&c, &[0.0; 4]),
        Err(ccx_thermal::ThermalError::TemperatureLength { .. })
    ));
    // Invalid coefficients.
    assert!(matches!(
        capacity_matrix(&c, -1.0, 1.0),
        Err(ccx_thermal::ThermalError::InvalidParameter { .. })
    ));
    assert!(matches!(
        flux_vector(&c, FaceLabel::S(1), f64::NAN),
        Err(ccx_thermal::ThermalError::InvalidParameter { .. })
    ));
    assert!(matches!(
        film_matrix(&c, FaceLabel::S(1), f64::INFINITY),
        Err(ccx_thermal::ThermalError::InvalidParameter { .. })
    ));
    // Inverted / degenerate element: the Jacobian is not positive.
    let mut inverted = hex8();
    for p in &mut inverted {
        p[0] = -p[0];
    }
    let ci = ctx(ElementType::C3D8, &inverted, 1.0);
    assert!(matches!(
        conductivity_matrix(&ci),
        Err(ccx_thermal::ThermalError::BadJacobian { .. })
    ));
}

#[test]
fn dofs_per_node_is_temperature_only() {
    assert_eq!(dofs_per_node(), 1);
}
