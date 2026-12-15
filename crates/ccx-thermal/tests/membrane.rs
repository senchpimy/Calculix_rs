//! Membrane (`M3D*`/`M2D*`) heat-transfer tests.
//!
//! The membrane formulation is the surface conduction of the crate root:
//! `K = integral t k grad(N_a).grad(N_b) dA`, `C = integral t rho c N_a N_b
//! dA`, surface loads on the `P1..P4` edges times the thickness.

use ccx_model::{ElementType, FaceLabel};
use ccx_thermal::{
    ThermalContext, ThermalError, body_flux_vector, capacity_matrix, conductivity_matrix,
    film_matrix, film_vector, flux_vector, results,
};

fn assert_close(got: f64, want: f64, tol: f64, what: &str) {
    let scale = got.abs().max(want.abs()).max(1.0);
    assert!(
        (got - want).abs() <= tol * scale,
        "{what}: got {got:.15e}, want {want:.15e} (|diff| = {:.3e} > {:.3e})",
        (got - want).abs(),
        tol * scale
    );
}

fn tri3() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

fn tri6() -> Vec<[f64; 3]> {
    let mut c = tri3();
    c.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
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
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]);
    c
}

fn ctx<'a>(etype: ElementType, coords: &'a [[f64; 3]], k: f64) -> ThermalContext<'a> {
    ThermalContext {
        etype,
        coords,
        conductivity: k,
        thickness: 0.25,
    }
}

fn matvec(m: &[f64], v: &[f64], n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| (0..n).map(|j| m[i * n + j] * v[j]).sum())
        .collect()
}

#[test]
fn flat_membrane_matches_the_plane_element() {
    let coords = quad4();
    let t = 0.25;
    let m3 = ctx(ElementType::M3D4, &coords, 7.0);
    let cp = ThermalContext::new(ElementType::CPS4, &coords, 7.0, t);
    let k_m = conductivity_matrix(&m3).unwrap();
    let k_p = conductivity_matrix(&cp).unwrap();
    assert_eq!(k_m.len(), k_p.len());
    for (a, b) in k_m.iter().zip(&k_p) {
        assert_close(*a, *b, 1e-12, "conductivity vs CPS4");
    }
    let c_m = capacity_matrix(&m3, 100.0, 3.0).unwrap();
    let c_p = capacity_matrix(&cp, 100.0, 3.0).unwrap();
    for (a, b) in c_m.iter().zip(&c_p) {
        assert_close(*a, *b, 1e-12, "capacity vs CPS4");
    }
    for face in [FaceLabel::P(1), FaceLabel::P(2)] {
        let f_m = flux_vector(&m3, face, 5.0).unwrap();
        let f_p = flux_vector(&cp, face, 5.0).unwrap();
        for (a, b) in f_m.iter().zip(&f_p) {
            assert_close(*a, *b, 1e-12, "edge flux vs CPS4");
        }
        let fm_m = film_matrix(&m3, face, 2.0).unwrap();
        let fm_p = film_matrix(&cp, face, 2.0).unwrap();
        for (a, b) in fm_m.iter().zip(&fm_p) {
            assert_close(*a, *b, 1e-12, "edge film vs CPS4");
        }
    }
    let temps = [10.0, 20.0, 30.0, 40.0];
    let r_m = results(&m3, &temps).unwrap();
    let r_p = results(&cp, &temps).unwrap();
    assert_eq!(r_m.len(), r_p.len());
    for (a, b) in r_m.iter().zip(&r_p) {
        assert_close(a.temperature, b.temperature, 1e-12, "temperature");
        for i in 0..3 {
            assert_close(a.flux[i], b.flux[i], 1e-12, "flux vs CPS4");
        }
    }
}

#[test]
fn tilted_membrane_gradient_stays_in_the_surface() {
    let (e1, e2) = (
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0],
    );
    let flat = quad4();
    let coords: Vec<[f64; 3]> = flat
        .iter()
        .map(|p| {
            [
                p[0] * e1[0] + p[1] * e2[0],
                p[0] * e1[1] + p[1] * e2[1],
                p[0] * e1[2] + p[1] * e2[2],
            ]
        })
        .collect();
    let k = 7.0;
    let m = ctx(ElementType::M3D4, &coords, k);
    // Linear temperature field T(u, v) = 2 u + 3 v on the surface:
    // T_i = 2 x_i + 3 y_i in the flat coordinates.
    let temps: Vec<f64> = flat.iter().map(|p| 2.0 * p[0] + 3.0 * p[1]).collect();
    let gradient = [
        2.0 * e1[0] + 3.0 * e2[0],
        2.0 * e1[1] + 3.0 * e2[1],
        2.0 * e1[2] + 3.0 * e2[2],
    ];
    let out = results(&m, &temps).unwrap();
    assert_eq!(out.len(), 4);
    for r in &out {
        for i in 0..3 {
            assert_close(r.flux[i], -k * gradient[i], 1e-10, "surface flux");
        }
        // Surface coordinates of the point: u = p . e1, v = p . e2.
        let u = r.point[0] * e1[0] + r.point[1] * e1[1] + r.point[2] * e1[2];
        let v = r.point[0] * e2[0] + r.point[1] * e2[1] + r.point[2] * e2[2];
        assert_close(r.temperature, 2.0 * u + 3.0 * v, 1e-10, "temperature");
    }
    // The matrices are invariant under a rigid rotation of the surface.
    let flat_ctx = ctx(ElementType::M3D4, &flat, k);
    let k_flat = conductivity_matrix(&flat_ctx).unwrap();
    let k_tilt = conductivity_matrix(&m).unwrap();
    for (a, b) in k_flat.iter().zip(&k_tilt) {
        assert_close(*a, *b, 1e-11, "rotation invariance");
    }
    // Capacity total: rho c A t with A = 1.
    let cm = capacity_matrix(&m, 2.0, 5.0).unwrap();
    assert_close(
        cm.iter().sum::<f64>(),
        2.0 * 5.0 * 1.0 * 0.25,
        1e-11,
        "rho c A t",
    );
}

#[test]
fn warped_membrane_keeps_flux_tangent_and_conserves_heat() {
    // A warped bilinear quad: lift node 2 out of the plane.
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.3],
        [0.0, 1.0, 0.0],
    ];
    let m = ctx(ElementType::M3D4, &coords, 3.0);
    let k = conductivity_matrix(&m).unwrap();
    let n = 4;
    for i in 0..n {
        let row: f64 = (0..n).map(|j| k[i * n + j]).sum();
        assert_close(row, 0.0, 1e-12, "constant mode");
        for j in 0..n {
            assert_close(k[i * n + j], k[j * n + i], 1e-12, "symmetry");
        }
    }
    // Capacity total equals rho c t times the integrated area; the area comes
    // from an independent Gauss integration of |t_xi x t_eta| here.
    let mut area = 0.0;
    for q in ccx_fem::quadrature::quad(2) {
        let sv = ccx_fem::shape::quad4(q.point[0], q.point[1]);
        let mut t_xi = [0.0; 3];
        let mut t_eta = [0.0; 3];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..3 {
                t_xi[i] += sv.d[a][0] * x[i];
                t_eta[i] += sv.d[a][1] * x[i];
            }
        }
        let cross = [
            t_xi[1] * t_eta[2] - t_xi[2] * t_eta[1],
            t_xi[2] * t_eta[0] - t_xi[0] * t_eta[2],
            t_xi[0] * t_eta[1] - t_xi[1] * t_eta[0],
        ];
        let d_a = (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        area += d_a * q.weight;
    }
    let cm = capacity_matrix(&m, 4.0, 2.0).unwrap();
    assert_close(
        cm.iter().sum::<f64>(),
        4.0 * 2.0 * area * 0.25,
        1e-11,
        "warped capacity area",
    );
    let bf = body_flux_vector(&m, 6.0).unwrap();
    assert_close(
        bf.iter().sum::<f64>(),
        6.0 * area * 0.25,
        1e-11,
        "warped body flux area",
    );
    // Flux of a linear field is tangent to the surface at every point.
    let temps: Vec<f64> = coords.iter().map(|x| 2.0 * x[0] - x[1]).collect();
    for r in results(&m, &temps).unwrap() {
        // Surface normal at a point: gradient of the graph z(x, y); the
        // bilinear surface z(x,y) = 0.3 x y has normal (-0.3 y, -0.3 x, 1).
        let nrm = [-0.3 * r.point[1], -0.3 * r.point[0], 1.0];
        let dot = r.flux[0] * nrm[0] + r.flux[1] * nrm[1] + r.flux[2] * nrm[2];
        assert_close(dot, 0.0, 1e-9, "tangent flux");
    }
}

#[test]
fn membrane_families_integrals() {
    let families: Vec<(ElementType, Vec<[f64; 3]>, f64)> = vec![
        (ElementType::M3D3, tri3(), 0.5),
        (ElementType::M3D6, tri6(), 0.5),
        (ElementType::M3D4, quad4(), 1.0),
        (ElementType::M3D4R, quad4(), 1.0),
        (ElementType::M3D8, quad8(), 1.0),
        (ElementType::M3D8R, quad8(), 1.0),
        (ElementType::M2D3, tri3(), 0.5),
        (ElementType::M2D4, quad4(), 1.0),
    ];
    let thickness = 0.25;
    for (etype, coords, area) in families {
        let c = ThermalContext::new(etype.clone(), &coords, 5.0, thickness);
        let n = coords.len();
        let k = conductivity_matrix(&c).unwrap();
        for i in 0..n {
            let row: f64 = (0..n).map(|j| k[i * n + j]).sum();
            assert_close(row, 0.0, 1e-9, "constant mode");
            for j in 0..n {
                assert_close(k[i * n + j], k[j * n + i], 1e-9, "symmetry");
            }
        }
        let cm = capacity_matrix(&c, 10.0, 20.0).unwrap();
        assert_close(
            cm.iter().sum::<f64>(),
            10.0 * 20.0 * area * thickness,
            1e-10,
            "rho c A t",
        );
        // Edge P1 runs from (0,0) to (1,0), length 1.
        let f = flux_vector(&c, FaceLabel::P(1), 7.0).unwrap();
        assert_close(f.iter().sum::<f64>(), 7.0 * 1.0 * thickness, 1e-10, "q L t");
        let fm = film_matrix(&c, FaceLabel::P(1), 3.0).unwrap();
        assert_close(
            fm.iter().sum::<f64>(),
            3.0 * 1.0 * thickness,
            1e-10,
            "h L t",
        );
        let fv = film_vector(&c, FaceLabel::P(1), 3.0, 100.0).unwrap();
        assert_close(
            fv.iter().sum::<f64>(),
            3.0 * 100.0 * 1.0 * thickness,
            1e-10,
            "h T L t",
        );
        // Linear temperature field: flux = -k grad(T).
        let temps: Vec<f64> = coords
            .iter()
            .map(|x| 10.0 + 4.0 * x[0] - 6.0 * x[1])
            .collect();
        let out = results(&c, &temps).unwrap();
        assert!(!out.is_empty());
        for r in &out {
            assert_close(r.flux[0], -5.0 * 4.0, 1e-9, "qx");
            assert_close(r.flux[1], -5.0 * -6.0, 1e-9, "qy");
            assert_close(r.flux[2], 0.0, 1e-10, "qz");
        }
        // Quadratic ranked families integrate the linear field exactly too.
        if matches!(
            etype,
            ElementType::M3D6 | ElementType::M3D8 | ElementType::M3D8R
        ) {
            let unit: Vec<f64> = vec![1.0; n];
            let ku = matvec(&k, &unit, n);
            assert!(ku.iter().all(|v| v.abs() < 1e-9));
        }
    }
}

#[test]
fn quadratic_membrane_with_curved_edge_load() {
    // M3D8 whose midside node 5 (edge 1-2) is lifted out of the plane: the
    // curved edge is longer than 1 and the edge integral uses its true arc
    // length times the thickness.
    let mut coords = quad8();
    coords[4] = [0.5, 0.0, 0.4];
    let thickness = 0.25;
    let c = ThermalContext::new(ElementType::M3D8, &coords, 5.0, thickness);
    // Arc length of the parabola through (0,0), (0.5,0.4), (1,0):
    // x = u, z = 1.6 u (1 - u) on u in [0, 1]; integrate |(1, 0, dz/du)|.
    let len = {
        let mut sum = 0.0;
        let n = 2000;
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let dz = 1.6 * (1.0 - 2.0 * u);
            sum += (1.0 + dz * dz).sqrt() / n as f64;
        }
        sum
    };
    // The 3-point line rule of `ccx_fem::quadrature::line(3)` integrates the
    // polynomial edge Jacobian exactly but the arc length of a curved
    // quadratic edge is an elliptic integral: the quadrature is within 0.4 %.
    let f = flux_vector(&c, FaceLabel::P(1), 2.0).unwrap();
    assert_close(
        f.iter().sum::<f64>(),
        2.0 * len * thickness,
        5e-3,
        "curved edge q L t",
    );
    // Far from the curved edge, the opposite edge P3 (2-3) is straight.
    let f3 = flux_vector(&c, FaceLabel::P(3), 2.0).unwrap();
    assert_close(
        f3.iter().sum::<f64>(),
        2.0 * 1.0 * thickness,
        1e-10,
        "straight edge P3",
    );
}

#[test]
fn membrane_errors() {
    let coords = quad4();
    // Non-positive thickness.
    let c0 = ThermalContext::new(ElementType::M3D4, &coords, 1.0, 0.0);
    assert!(matches!(
        conductivity_matrix(&c0),
        Err(ThermalError::InvalidThickness { .. })
    ));
    // Bad face labels (solid S and out-of-range P).
    let c = ctx(ElementType::M3D4, &coords, 1.0);
    assert!(matches!(
        flux_vector(&c, FaceLabel::S(1), 1.0),
        Err(ThermalError::BadFace { .. })
    ));
    assert!(matches!(
        flux_vector(&c, FaceLabel::P(5), 1.0),
        Err(ThermalError::BadFace { .. })
    ));
    // Degenerate (collinear) membrane.
    let flat = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    let cd = ctx(ElementType::M3D4, &flat, 1.0);
    assert!(matches!(
        conductivity_matrix(&cd),
        Err(ThermalError::BadJacobian { .. })
    ));
    // Node count.
    let short = &coords[..3];
    let cn = ctx(ElementType::M3D4, short, 1.0);
    assert!(matches!(
        conductivity_matrix(&cn),
        Err(ThermalError::NodeCount {
            expected: 4,
            got: 3,
            ..
        })
    ));
}
