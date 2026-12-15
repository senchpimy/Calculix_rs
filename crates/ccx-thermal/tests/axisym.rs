//! Axisymmetric (`CAX3/4/4R/6/8/8R`) heat-transfer tests.
//!
//! The formulations are the `2*pi*r` integrals documented in the crate root,
//! transcribed from the 2-degree wedge expansion of
//! `../src/gen3dfrom2d.f` and the axisymmetric thickness rule of
//! `../src/solidsections.f` (lines 251-264).
//!
//! Reference values marked `DAT.REF` come from `../test/ax6ht.dat.ref`; the
//! `axrad*` decks use cavity radiation and view factors, which are outside
//! this element crate (see the final report).

use ccx_model::{ElementType, FaceLabel};
use ccx_thermal::{
    PhysicalConstants, ThermalContext, body_flux_vector, capacity_matrix, conductivity_matrix,
    film_matrix, film_vector, flux_vector, radiation_matrix, radiation_matrix_at,
    radiation_matrix_at_with_constants, radiation_matrix_with_constants, radiation_vector,
    radiation_vector_with_constants, results,
};

const TAU: f64 = std::f64::consts::TAU;

// ---------------------------------------------------------------------------
// Small dense solver (test only)
// ---------------------------------------------------------------------------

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

fn assert_close(got: f64, want: f64, tol: f64, what: &str) {
    let scale = got.abs().max(want.abs()).max(1.0);
    assert!(
        (got - want).abs() <= tol * scale,
        "{what}: got {got:.15e}, want {want:.15e} (|diff| = {:.3e} > {:.3e})",
        (got - want).abs(),
        tol * scale
    );
}

fn rel_err(got: f64, want: f64) -> f64 {
    (got - want).abs() / got.abs().max(want.abs()).max(1.0)
}

// ---------------------------------------------------------------------------
// Reference geometries of the six axisymmetric families
// ---------------------------------------------------------------------------

fn rect4() -> Vec<[f64; 3]> {
    vec![
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ]
}

fn rect8() -> Vec<[f64; 3]> {
    let mut c = rect4();
    // 5:1-2, 6:2-3, 7:3-4, 8:4-1
    c.extend_from_slice(&[
        [1.5, 0.0, 0.0],
        [2.0, 0.5, 0.0],
        [1.5, 1.0, 0.0],
        [1.0, 0.5, 0.0],
    ]);
    c
}

fn tri3() -> Vec<[f64; 3]> {
    vec![[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
}

fn tri6() -> Vec<[f64; 3]> {
    let mut c = tri3();
    // 4:1-2, 5:2-3, 6:3-1
    c.extend_from_slice(&[[1.5, 0.0, 0.0], [1.5, 0.5, 0.0], [1.0, 0.5, 0.0]]);
    c
}

/// `(type, coords, revolved volume)`. All elements have straight sides, so
/// `V = 2*pi*r_centroid*area` is exact.
fn all_axisym() -> Vec<(ElementType, Vec<[f64; 3]>, f64)> {
    use ElementType::*;
    let tri_area = 0.5;
    let tri_centroid = 4.0 / 3.0;
    let rect = || TAU * 1.5 * 1.0;
    vec![
        (CAX3, tri3(), TAU * tri_centroid * tri_area),
        (CAX4, rect4(), rect()),
        (CAX4R, rect4(), rect()),
        (CAX6, tri6(), TAU * tri_centroid * tri_area),
        (CAX8, rect8(), rect()),
        (CAX8R, rect8(), rect()),
    ]
}

fn ctx<'a>(etype: ElementType, coords: &'a [[f64; 3]]) -> ThermalContext<'a> {
    ThermalContext {
        etype,
        coords,
        conductivity: 2.5,
        thickness: 1.0,
    }
}

// ---------------------------------------------------------------------------
// Conductivity / capacity / body flux
// ---------------------------------------------------------------------------

#[test]
fn axisym_conductivity_is_symmetric_with_constant_mode() {
    for (etype, coords, _) in all_axisym() {
        let c = ctx(etype.clone(), &coords);
        let n = coords.len();
        let km = conductivity_matrix(&c).unwrap();
        assert_eq!(km.len(), n * n);
        for i in 0..n {
            for j in 0..n {
                assert_close(km[i * n + j], km[j * n + i], 1e-11, "symmetry");
            }
            let row: f64 = (0..n).map(|j| km[i * n + j]).sum();
            assert_close(row, 0.0, 1e-9, "constant temperature");
        }
        assert_close(km.iter().sum::<f64>(), 0.0, 1e-9, "total energy");
    }
}

#[test]
fn axisym_capacity_total_is_rho_c_times_revolved_volume() {
    let (rho, cp) = (7800.0, 446.0);
    for (etype, coords, volume) in all_axisym() {
        let c = ctx(etype.clone(), &coords);
        let n = coords.len();
        let cm = capacity_matrix(&c, rho, cp).unwrap();
        for i in 0..n {
            for j in 0..n {
                assert_close(cm[i * n + j], cm[j * n + i], 1e-11, "symmetry");
            }
            assert!(cm[i * n + i] > 0.0, "{etype:?}: non-positive diagonal");
        }
        assert_close(cm.iter().sum::<f64>(), rho * cp * volume, 1e-11, "rho c V");
    }
}

#[test]
fn axisym_body_flux_total_is_q_times_revolved_volume() {
    for (etype, coords, volume) in all_axisym() {
        let c = ctx(etype.clone(), &coords);
        for q in [-7.0, 0.0, 3.5] {
            let f = body_flux_vector(&c, q).unwrap();
            assert_close(f.iter().sum::<f64>(), q * volume, 1e-11, "q V");
        }
    }
}

#[test]
fn axisym_linear_field_gives_exact_flux() {
    let k = 2.5;
    for (etype, coords, _) in all_axisym() {
        let c = ctx(etype.clone(), &coords);
        // T = 3 r - 2 z + 5 => q = -k grad T = (-3k, +2k, 0).
        let t: Vec<f64> = coords
            .iter()
            .map(|x| 3.0 * x[0] - 2.0 * x[1] + 5.0)
            .collect();
        let out = results(&c, &t).unwrap();
        assert!(!out.is_empty(), "{etype:?}: no integration points");
        for r in &out {
            assert_close(
                r.temperature,
                3.0 * r.point[0] - 2.0 * r.point[1] + 5.0,
                1e-11,
                "T",
            );
            assert_close(r.flux[0], -3.0 * k, 1e-10, "qr");
            assert_close(r.flux[1], 2.0 * k, 1e-10, "qz");
            assert_close(r.flux[2], 0.0, 1e-12, "qtheta");
        }
    }
}

// ---------------------------------------------------------------------------
// Edge loads: flux / film / radiation
// ---------------------------------------------------------------------------

fn sum(f: &[f64]) -> f64 {
    f.iter().sum()
}

/// A straight vertical edge at radius `r0` and length `L` has revolved area
/// `2*pi*r0*L`; these elements all have `L = 1`.
#[test]
fn axisym_edge_flux_film_and_radiation_are_2pir_l() {
    let sigma = 5.669e-8;
    let t0 = -273.15;
    let eps = 0.8;
    let t_surface = 400.0;
    let t_env = 300.0;
    let q = 7.0;
    let h = 11.0;
    let t_ref = 25.0;

    let cases = [
        (ElementType::CAX3, tri3(), FaceLabel::P(3), 1.0),
        (ElementType::CAX6, tri6(), FaceLabel::P(3), 1.0),
        (ElementType::CAX4, rect4(), FaceLabel::P(4), 1.0),
        (ElementType::CAX4, rect4(), FaceLabel::P(2), 2.0),
        (ElementType::CAX4R, rect4(), FaceLabel::P(4), 1.0),
        (ElementType::CAX8, rect8(), FaceLabel::P(4), 1.0),
        (ElementType::CAX8R, rect8(), FaceLabel::P(4), 1.0),
    ];
    for (etype, coords, face, r0) in cases {
        let c = ctx(etype.clone(), &coords);
        let area = TAU * r0 * 1.0;

        let f = flux_vector(&c, face, q).unwrap();
        assert_close(sum(&f), q * area, 1e-12, "flux q*2*pi*r*L");

        let fm = film_matrix(&c, face, h).unwrap();
        assert_close(sum(&fm), h * area, 1e-11, "film h*2*pi*r*L");
        let fv = film_vector(&c, face, h, t_ref).unwrap();
        assert_close(sum(&fv), h * t_ref * area, 1e-11, "film h*Tref*2*pi*r*L");

        let s = radiation_matrix(&c, face, eps, sigma, t0).unwrap();
        assert_close(sum(&s), eps * sigma * area, 1e-11, "radiation 2*pi*r*L");
        let sv = radiation_vector(&c, face, eps, sigma, t0, t_surface, t_env).unwrap();
        let q_rad = eps * sigma * ((t_env - t0).powi(4) - (t_surface - t0).powi(4));
        assert_close(sum(&sv), q_rad * area, 1e-11, "radiation vector");

        let sa = radiation_matrix_at(&c, face, eps, sigma, t0, t_surface).unwrap();
        let h_r = 4.0 * eps * sigma * (t_surface - t0).powi(3);
        assert_close(sum(&sa), h_r * area, 1e-11, "linearised radiation");
    }
}

#[test]
fn axisym_typed_physical_constants_match_scalar_arguments() {
    let constants = PhysicalConstants::new(-273.15, 5.669e-8);
    for (etype, coords, _) in all_axisym() {
        let c = ctx(etype, &coords);
        let face = FaceLabel::P(1);
        let a = radiation_matrix(
            &c,
            face,
            0.7,
            constants.stefan_boltzmann,
            constants.absolute_zero,
        )
        .unwrap();
        let b = radiation_matrix_with_constants(&c, face, 0.7, constants).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_close(*x, *y, 1e-14, "radiation_matrix constants");
        }
        let a = radiation_matrix_at(
            &c,
            face,
            0.7,
            constants.stefan_boltzmann,
            constants.absolute_zero,
            500.0,
        )
        .unwrap();
        let b = radiation_matrix_at_with_constants(&c, face, 0.7, constants, 500.0).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_close(*x, *y, 1e-14, "radiation_matrix_at constants");
        }
        let a = radiation_vector(
            &c,
            face,
            0.7,
            constants.stefan_boltzmann,
            constants.absolute_zero,
            500.0,
            300.0,
        )
        .unwrap();
        let b = radiation_vector_with_constants(&c, face, 0.7, constants, 500.0, 300.0).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_close(*x, *y, 1e-14, "radiation_vector constants");
        }
    }
}

#[test]
fn axisym_edge_on_the_axis_has_zero_revolved_area() {
    // CAX4 with its left edge (P4) on the axis r = 0.
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let c = ctx(ElementType::CAX4, &coords);
    let face = FaceLabel::P(4);
    let f = flux_vector(&c, face, 100.0).unwrap();
    assert_eq!(f, vec![0.0; 4]);
    assert!(
        film_matrix(&c, face, 10.0)
            .unwrap()
            .iter()
            .all(|&v| v == 0.0)
    );
    assert!(
        radiation_matrix(&c, face, 1.0, 5.669e-8, -273.15)
            .unwrap()
            .iter()
            .all(|&v| v == 0.0)
    );

    // The element itself is regular: all quantities are finite, the constant
    // mode costs nothing, and the revolved volume is 2*pi*(1/2)*1.
    let km = conductivity_matrix(&c).unwrap();
    assert_close(km.iter().sum::<f64>(), 0.0, 1e-12, "constant mode");
    let cm = capacity_matrix(&c, 2.0, 3.0).unwrap();
    assert_close(
        cm.iter().sum::<f64>(),
        2.0 * 3.0 * TAU * 0.5 * 1.0,
        1e-12,
        "rho c V at the axis",
    );
    let bf = body_flux_vector(&c, 4.0).unwrap();
    assert_close(
        bf.iter().sum::<f64>(),
        4.0 * TAU * 0.5,
        1e-12,
        "body flux at the axis",
    );
}

// ---------------------------------------------------------------------------
// Thick cylinder: analytic logarithmic steady profile
// ---------------------------------------------------------------------------

#[test]
fn axisym_thick_cylinder_matches_log_profile() {
    let a = 1.0_f64;
    let b = 2.0_f64;
    let h = 1.0_f64;
    let k = 50.0_f64;
    let t_inner = 100.0_f64;
    let t_outer = 0.0_f64;

    // 8 quadratic (CAX8) elements through the thickness, one element high.
    let n_el = 8usize;
    let ncol = 2 * n_el + 1;
    let rows = [0.0, 0.5 * h, h];
    let cols: Vec<f64> = (0..ncol)
        .map(|i| a + (b - a) / (2 * n_el) as f64 * i as f64)
        .collect();
    let mut node_of = vec![None; ncol * 3];
    let mut coords: Vec<[f64; 3]> = Vec::new();
    for c in 0..ncol {
        for r in 0..3 {
            // Quad8 has no centre node.
            if c % 2 == 1 && r % 2 == 1 {
                continue;
            }
            node_of[c * 3 + r] = Some(coords.len());
            coords.push([cols[c], rows[r], 0.0]);
        }
    }
    let idx = |c: usize, r: usize| node_of[c * 3 + r].expect("unused mesh point");
    let elements: Vec<Vec<usize>> = (0..n_el)
        .map(|el| {
            let (c0, cm, c1) = (2 * el, 2 * el + 1, 2 * el + 2);
            vec![
                idx(c0, 0),
                idx(c1, 0),
                idx(c1, 2),
                idx(c0, 2),
                idx(cm, 0),
                idx(c1, 1),
                idx(cm, 2),
                idx(c0, 1),
            ]
        })
        .collect();

    let nnode = coords.len();
    let mut kg = vec![0.0; nnode * nnode];
    for nodes in &elements {
        let local: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let c = ThermalContext::new(ElementType::CAX8, &local, k, 1.0);
        let ke = conductivity_matrix(&c).unwrap();
        for (x, &ix) in nodes.iter().enumerate() {
            for (y, &iy) in nodes.iter().enumerate() {
                kg[ix * nnode + iy] += ke[x * 8 + y];
            }
        }
    }

    let mut fixed = Vec::new();
    for (i, x) in coords.iter().enumerate() {
        if (x[0] - a).abs() < 1e-14 {
            fixed.push((i, t_inner));
        } else if (x[0] - b).abs() < 1e-14 {
            fixed.push((i, t_outer));
        }
    }
    let free: Vec<usize> = (0..nnode)
        .filter(|i| !fixed.iter().any(|(j, _)| j == i))
        .collect();
    let m = free.len();
    let mut amat = vec![0.0; m * m];
    let mut rhs = vec![0.0; m];
    for (row, &i) in free.iter().enumerate() {
        for &(j, tj) in &fixed {
            rhs[row] -= kg[i * nnode + j] * tj;
        }
        for (col, &j) in free.iter().enumerate() {
            amat[row * m + col] = kg[i * nnode + j];
        }
    }
    let x = solve(&amat, &rhs, m);
    let mut t = vec![0.0; nnode];
    for &(i, value) in &fixed {
        t[i] = value;
    }
    for (row, &i) in free.iter().enumerate() {
        t[i] = x[row];
    }

    let exact = |r: f64| t_inner + (t_outer - t_inner) * (r / a).ln() / (b / a).ln();
    let mut worst_t = 0.0_f64;
    for (i, x) in coords.iter().enumerate() {
        let want = exact(x[0]);
        let err = rel_err(t[i], want);
        worst_t = worst_t.max(err);
        assert!(err < 0.01, "node {i} r={}: T={} want {want}", x[0], t[i]);
    }

    // q_r = k (T_inner - T_outer) / (r ln(b/a)).
    let mut worst_q = 0.0_f64;
    for nodes in &elements {
        let local: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let c = ThermalContext::new(ElementType::CAX8, &local, k, 1.0);
        let tl: Vec<f64> = nodes.iter().map(|&i| t[i]).collect();
        for point in results(&c, &tl).unwrap() {
            let r = point.point[0];
            let q_exact = k * (t_inner - t_outer) / (r * (b / a).ln());
            let err = rel_err(point.flux[0], q_exact);
            worst_q = worst_q.max(err);
            assert!(err < 0.01, "r={r}: qr={} want {q_exact}", point.flux[0]);
            assert!(point.flux[1].abs() < 1e-8 * q_exact.abs());
        }
    }
    eprintln!("thick cylinder: max |dT|/max = {worst_t:.3e}, max |dq|/q = {worst_q:.3e}");
}

// ---------------------------------------------------------------------------
// Reference deck: test/ax6ht.inp (CAX6, steady conduction)
// ---------------------------------------------------------------------------

/// `(node coordinates, element connectivity, prescribed temperatures)`.
type Ax6htDeck = (Vec<[f64; 3]>, Vec<Vec<usize>>, Vec<(usize, f64)>);

fn parse_ax6ht(path: &str) -> Ax6htDeck {
    let text = std::fs::read_to_string(path).expect("read ax6ht.inp");
    #[derive(Clone, Copy, PartialEq)]
    enum Mode {
        None,
        Node,
        Element,
        Boundary,
    }
    let mut mode = Mode::None;
    let mut nodes = std::collections::BTreeMap::new();
    let mut elements: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut boundaries: Vec<(usize, f64)> = Vec::new();

    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with("**") {
            continue;
        }
        if line.starts_with('*') {
            let key = line.to_ascii_uppercase();
            mode = if key.starts_with("*NODE") {
                Mode::Node
            } else if key.starts_with("*ELEMENT") {
                Mode::Element
            } else if key.starts_with("*BOUNDARY") {
                Mode::Boundary
            } else {
                Mode::None
            };
            continue;
        }
        let tokens: Vec<&str> = line
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|s| !s.is_empty())
            .collect();
        match mode {
            Mode::Node if tokens.len() >= 4 => {
                let id: usize = tokens[0].parse().expect("node id");
                let r: f64 = tokens[1].parse().expect("node r");
                let z: f64 = tokens[2].parse().expect("node z");
                nodes.insert(id, [r, z, 0.0]);
            }
            Mode::Element if tokens.len() >= 7 => {
                let id: usize = tokens[0].parse().expect("element id");
                let conn = tokens[1..7]
                    .iter()
                    .map(|s| s.parse::<usize>().expect("element node") - 1)
                    .collect();
                elements.push((id, conn));
            }
            Mode::Boundary if tokens.len() >= 4 => {
                let node: usize = tokens[0].parse().expect("boundary node");
                let value: f64 = tokens[3].parse().expect("boundary value");
                boundaries.push((node - 1, value));
            }
            _ => {}
        }
    }

    let max_id = *nodes.keys().max().expect("nodes in ax6ht.inp");
    let coords = (1..=max_id)
        .map(|id| {
            *nodes
                .get(&id)
                .unwrap_or_else(|| panic!("missing node {id}"))
        })
        .collect();
    elements.sort_by_key(|(id, _)| *id);
    let elements = elements.into_iter().map(|(_, c)| c).collect();
    (coords, elements, boundaries)
}

#[test]
fn ax6ht_reference_heat_flux() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../test/ax6ht.inp");
    let (coords, elements, fixed) = parse_ax6ht(path);
    assert_eq!(coords.len(), 85);
    assert_eq!(elements.len(), 32);
    assert_eq!(fixed.len(), 2);

    let k = 50.0_f64;
    let nnode = coords.len();
    let mut kg = vec![0.0; nnode * nnode];
    for nodes in &elements {
        let local: Vec<[f64; 3]> = nodes.iter().map(|&i| coords[i]).collect();
        let c = ThermalContext::new(ElementType::CAX6, &local, k, 1.0);
        let ke = conductivity_matrix(&c).unwrap();
        for (x, &ix) in nodes.iter().enumerate() {
            for (y, &iy) in nodes.iter().enumerate() {
                kg[ix * nnode + iy] += ke[x * 6 + y];
            }
        }
    }
    let free: Vec<usize> = (0..nnode)
        .filter(|i| !fixed.iter().any(|(j, _)| j == i))
        .collect();
    let m = free.len();
    let mut amat = vec![0.0; m * m];
    let mut rhs = vec![0.0; m];
    for (row, &i) in free.iter().enumerate() {
        for &(j, tj) in &fixed {
            rhs[row] -= kg[i * nnode + j] * tj;
        }
        for (col, &j) in free.iter().enumerate() {
            amat[row * m + col] = kg[i * nnode + j];
        }
    }
    let x = solve(&amat, &rhs, m);
    let mut t = vec![0.0; nnode];
    for &(i, value) in &fixed {
        t[i] = value;
    }
    for (row, &i) in free.iter().enumerate() {
        t[i] = x[row];
    }

    // DAT.REF ax6ht.dat.ref, element 1, integration points 4..6 (the
    // theta = 0 mid-plane of the 2-degree wedge): qx, qy.
    let local: Vec<[f64; 3]> = elements[0].iter().map(|&i| coords[i]).collect();
    let c = ThermalContext::new(ElementType::CAX6, &local, k, 1.0);
    let tl: Vec<f64> = elements[0].iter().map(|&i| t[i]).collect();
    let points = results(&c, &tl).unwrap();
    assert_eq!(points.len(), 3);

    let expected = [
        (-6.492398e3, 6.650036e3),
        (-2.971359e3, 2.865291e3),
        (-1.082659e3, -3.920428e2),
    ];
    let mut worst = 0.0_f64;
    for (qx, qy) in expected {
        let best = points
            .iter()
            .min_by(|a, b| {
                (a.flux[0] - qx)
                    .abs()
                    .partial_cmp(&(b.flux[0] - qx).abs())
                    .unwrap()
            })
            .unwrap();
        eprintln!(
            "DAT.REF ax6ht IP: qx {:.6e} vs {qx:.6e}, qy {:.6e} vs {qy:.6e}",
            best.flux[0], best.flux[1]
        );
        worst = worst
            .max(rel_err(best.flux[0], qx))
            .max(rel_err(best.flux[1], qy));
        assert!(
            rel_err(best.flux[0], qx) < 2e-3,
            "DAT.REF ax6ht qx {} vs {qx}",
            best.flux[0]
        );
        assert!(
            rel_err(best.flux[1], qy) < 2e-3,
            "DAT.REF ax6ht qy {} vs {qy}",
            best.flux[1]
        );
        assert!(
            best.flux[2].abs() < 1e-6 * qx.abs().max(qy.abs()),
            "mid-plane qz must vanish, got {}",
            best.flux[2]
        );
    }
    eprintln!("DAT.REF ax6ht worst relative error: {worst:.3e}");
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn axisym_errors() {
    // Negative radius.
    let coords = vec![
        [-0.1, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let c = ctx(ElementType::CAX4, &coords);
    assert!(matches!(
        conductivity_matrix(&c),
        Err(ccx_thermal::ThermalError::NegativeRadius { .. })
    ));

    // Unsupported labels and type.
    let good = rect4();
    let c = ctx(ElementType::CAX4, &good);
    assert!(matches!(
        flux_vector(&c, FaceLabel::S(1), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    assert!(matches!(
        flux_vector(&c, FaceLabel::P(5), 1.0),
        Err(ccx_thermal::ThermalError::BadFace { .. })
    ));
    let c = ctx(ElementType::Unsupported("CAX9".into()), &good);
    assert!(matches!(
        conductivity_matrix(&c),
        Err(ccx_thermal::ThermalError::Unsupported(_))
    ));
}
