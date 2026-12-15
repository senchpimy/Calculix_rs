//! Numerical tests for the J-integral / interaction integral.

use ccx_xfem::{
    Crack, CrackAngle, CrackSegment, DomainOptions, PlaneKind, XfemOptions, domain_j_integral,
    domain_stress_intensity, enriched_nodes, heaviside, j_integral, level_sets, propagate,
    signed_distance, stress_intensity, tip_functions,
};

const E: f64 = 1.0;
const NU: f64 = 0.3;

fn mu() -> f64 {
    E / (2.0 * (1.0 + NU))
}

fn kappa(plane: PlaneKind) -> f64 {
    match plane {
        PlaneKind::Strain => 3.0 - 4.0 * NU,
        PlaneKind::Stress => (3.0 - NU) / (1.0 + NU),
    }
}

/// Williams displacement field for `K_I`, `K_II` (unit modulus).
fn displacement(ki: f64, kii: f64, x: f64, y: f64, plane: PlaneKind) -> (f64, f64) {
    let r = x.hypot(y);
    let theta = y.atan2(x);
    let (s, c) = (0.5 * theta).sin_cos();
    let rr = (r / std::f64::consts::TAU).sqrt();
    let a = 0.5 / mu();
    let kp = kappa(plane);
    let ct = theta.cos();
    let u1 = a * rr * (ki * c * (kp - ct) + kii * s * (kp + 2.0 + ct));
    let u2 = a * rr * (ki * s * (kp - ct) - kii * c * (kp - 2.0 + ct));
    (u1, u2)
}

fn strain_at(ki: f64, kii: f64, x: f64, y: f64, plane: PlaneKind) -> [f64; 3] {
    let h = 1.0e-6 * (1.0 + x.abs().max(y.abs()));
    let (u1x, u2x) = (
        displacement(ki, kii, x + h, y, plane).0,
        displacement(ki, kii, x + h, y, plane).1,
    );
    let (u1xm, u2xm) = (
        displacement(ki, kii, x - h, y, plane).0,
        displacement(ki, kii, x - h, y, plane).1,
    );
    let (u1y, u2y) = (
        displacement(ki, kii, x, y + h, plane).0,
        displacement(ki, kii, x, y + h, plane).1,
    );
    let (u1ym, u2ym) = (
        displacement(ki, kii, x, y - h, plane).0,
        displacement(ki, kii, x, y - h, plane).1,
    );
    let du1dx = (u1x - u1xm) / (2.0 * h);
    let du2dx = (u2x - u2xm) / (2.0 * h);
    let du1dy = (u1y - u1ym) / (2.0 * h);
    let du2dy = (u2y - u2ym) / (2.0 * h);
    [du1dx, du2dy, 0.5 * (du1dy + du2dx)]
}

fn stress_from_strain(e: [f64; 3], plane: PlaneKind) -> [f64; 3] {
    let m = mu();
    match plane {
        PlaneKind::Stress => {
            let fac = E / (1.0 - NU * NU);
            [
                fac * (e[0] + NU * e[1]),
                fac * (e[1] + NU * e[0]),
                2.0 * m * e[2],
            ]
        }
        PlaneKind::Strain => {
            let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
            let tr = e[0] + e[1];
            [
                lambda * tr + 2.0 * m * e[0],
                lambda * tr + 2.0 * m * e[1],
                2.0 * m * e[2],
            ]
        }
    }
}

/// Full six-component stress/strain in the global (crack-aligned) frame.
fn field6(ki: f64, kii: f64, x: f64, y: f64, plane: PlaneKind) -> ([f64; 6], [f64; 6]) {
    let e = strain_at(ki, kii, x, y, plane);
    let s = stress_from_strain(e, plane);
    let ezz = match plane {
        PlaneKind::Stress => -NU / E * (s[0] + s[1]),
        PlaneKind::Strain => 0.0,
    };
    let szz = match plane {
        PlaneKind::Stress => 0.0,
        PlaneKind::Strain => NU * (s[0] + s[1]),
    };
    (
        [s[0], s[1], szz, s[2], 0.0, 0.0],
        [e[0], e[1], ezz, 2.0 * e[2], 0.0, 0.0],
    )
}

fn crack(a: f64) -> Crack {
    Crack {
        segments: vec![CrackSegment {
            start: [0.0, 0.0, 0.0],
            end: [a, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
        }],
    }
}

/// Polar nodal cloud centred on the crack front at `(a, 0)`.
fn cloud(a: f64, r0: f64, r1: f64, nr: usize, nt: usize) -> Vec<[f64; 3]> {
    let mut out = Vec::with_capacity(nr * nt);
    for i in 0..nr {
        let r = r0 + (r1 - r0) * i as f64 / (nr - 1) as f64;
        for j in 0..nt {
            let theta =
                -std::f64::consts::PI + (j as f64 + 0.5) * std::f64::consts::TAU / nt as f64;
            out.push([a + r * theta.cos(), r * theta.sin(), 0.0]);
        }
    }
    out
}

fn assemble(
    coords: &[[f64; 3]],
    a: f64,
    ki: f64,
    kii: f64,
    plane: PlaneKind,
) -> (Vec<[f64; 6]>, Vec<[f64; 6]>) {
    let mut stress = Vec::with_capacity(coords.len());
    let mut strain = Vec::with_capacity(coords.len());
    for p in coords {
        let (s, e) = field6(ki, kii, p[0] - a, p[1], plane);
        stress.push(s);
        strain.push(e);
    }
    (stress, strain)
}

#[test]
fn signed_distance_sides_and_magnitude() {
    let c = crack(1.0);
    let coords = [
        [0.5, 0.2, 0.0],  // above -> positive
        [0.5, -0.2, 0.0], // below -> negative
        [2.0, 0.0, 0.0],  // beyond the front
        [0.5, 0.0, 0.0],  // on the crack
    ];
    let d = signed_distance(&coords, &c).unwrap();
    assert!((d[0] - 0.2).abs() < 1e-14);
    assert!((d[1] + 0.2).abs() < 1e-14);
    assert!((d[2] - 1.0).abs() < 1e-14);
    assert_eq!(d[3], 0.0);
}

#[test]
fn level_set_signs_and_tip_nodes() {
    let c = crack(1.0);
    let coords = [
        [0.5, 0.1, 0.0],
        [0.5, -0.1, 0.0],
        [1.2, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    ];
    let opts = XfemOptions {
        enrichment_radius: 0.15,
        heaviside: true,
        tip_enrichment: true,
    };
    let level = level_sets(&coords, &c, &opts).unwrap();
    assert!(level.phi[0] > 0.0);
    assert!(level.phi[1] < 0.0);
    assert!((level.psi[0] + 0.5).abs() < 1e-14);
    assert!((level.psi[2] - 0.2).abs() < 1e-14);
    assert_eq!(level.tip_nodes, vec![3]);
    let nodes = enriched_nodes(&coords, &level, &opts);
    assert!(nodes.contains(&3));
    assert!(nodes.contains(&0));
    assert!(nodes.contains(&1));
    assert!(!nodes.contains(&2)); // ahead of the front
}

#[test]
fn heaviside_and_tip_functions() {
    assert_eq!(heaviside(1.0), 1.0);
    assert_eq!(heaviside(-1.0), 0.0);
    assert_eq!(heaviside(0.0), 0.0);

    let f = tip_functions(&[4.0, 0.0]);
    assert!((f[0] - 0.0).abs() < 1e-14);
    assert!((f[1] - 2.0).abs() < 1e-14);
    assert!((f[2] - 0.0).abs() < 1e-14);
    assert!((f[3] - 0.0).abs() < 1e-14);

    let g = tip_functions(&[-4.0, 0.0]);
    assert!((g[0] - 2.0).abs() < 1e-14);
    assert!(g[1].abs() < 1e-14);
    assert!(g[2].abs() < 1e-14);
    assert!(g[3].abs() < 1e-14);

    assert_eq!(tip_functions(&[0.0, 0.0]), [0.0; 4]);

    let h = tip_functions(&[1.0, 1.0]);
    let r = 2.0_f64.sqrt();
    let theta = std::f64::consts::FRAC_PI_4;
    let expected = [
        r.sqrt() * (theta / 2.0).sin(),
        r.sqrt() * (theta / 2.0).cos(),
        r.sqrt() * (theta / 2.0).sin() * theta.sin(),
        r.sqrt() * (theta / 2.0).cos() * theta.sin(),
    ];
    for (a, b) in h.iter().zip(expected) {
        assert!((a - b).abs() < 1e-13);
    }
}

#[test]
fn mode_one_stress_intensity() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let (stress, _) = assemble(&coords, a, 1.0, 0.0, PlaneKind::Strain);
    let k = stress_intensity(&stress, &coords, &c, E, NU, PlaneKind::Strain).unwrap();
    assert!((k[0] - 1.0).abs() < 0.02, "K_I = {}", k[0]);
    assert!(k[1].abs() < 0.02, "K_II = {}", k[1]);
}

#[test]
fn mode_one_plane_stress() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let (stress, _) = assemble(&coords, a, 1.0, 0.0, PlaneKind::Stress);
    let k = domain_stress_intensity(
        &stress,
        &coords,
        &c,
        E,
        NU,
        PlaneKind::Stress,
        &DomainOptions {
            inner_radius: Some(0.1 * a),
            outer_radius: Some(0.5 * a),
            radial_bins: Some(90),
            angular_bins: Some(180),
        },
    )
    .unwrap();
    let (_, strain) = assemble(&coords, a, 1.0, 0.0, PlaneKind::Stress);
    eprintln!(
        "PLANE STRESS J {:?}",
        j_integral(&stress, &strain, &coords, &c, E, NU)
    );
    eprintln!("PLANE STRESS K {:?}", k);
    assert!((k[0] - 1.0).abs() < 0.02, "K_I = {}", k[0]);
    assert!(k[1].abs() < 0.02, "K_II = {}", k[1]);
}

#[test]
fn mode_two_stress_intensity() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let (stress, _) = assemble(&coords, a, 0.0, 1.0, PlaneKind::Strain);
    let k = stress_intensity(&stress, &coords, &c, E, NU, PlaneKind::Strain).unwrap();
    assert!(k[0].abs() < 0.02, "K_I = {}", k[0]);
    assert!((k[1] - 1.0).abs() < 0.02, "K_II = {}", k[1]);
}

#[test]
fn mixed_mode_stress_intensity() {
    let a = 0.4;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let (stress, _) = assemble(&coords, a, 0.7, 0.3, PlaneKind::Strain);
    let k = stress_intensity(&stress, &coords, &c, E, NU, PlaneKind::Strain).unwrap();
    assert!((k[0] - 0.7).abs() < 0.02, "K_I = {}", k[0]);
    assert!((k[1] - 0.3).abs() < 0.02, "K_II = {}", k[1]);
}

#[test]
fn j_integral_path_independence() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 240, 180);
    let (stress, strain) = assemble(&coords, a, 0.7, 0.3, PlaneKind::Strain);
    let j1 = domain_j_integral(
        &stress,
        &strain,
        &coords,
        &c,
        &DomainOptions {
            inner_radius: Some(0.10 * a),
            outer_radius: Some(0.30 * a),
            radial_bins: Some(180),
            angular_bins: Some(180),
        },
    )
    .unwrap();
    let j2 = domain_j_integral(
        &stress,
        &strain,
        &coords,
        &c,
        &DomainOptions {
            inner_radius: Some(0.15 * a),
            outer_radius: Some(0.45 * a),
            radial_bins: Some(180),
            angular_bins: Some(180),
        },
    )
    .unwrap();
    assert!((j1 - j2).abs() / j1.abs() < 0.01, "J1 = {j1}, J2 = {j2}");
    let expected = (0.7_f64.powi(2) + 0.3_f64.powi(2)) * (1.0 - NU * NU) / E;
    assert!(
        (j1 - expected).abs() / expected < 0.02,
        "J = {j1}, expected {expected}"
    );
}

#[test]
fn edge_crack_reference_value() {
    // Single-edge notched tension: K_I = sigma sqrt(pi a) F(a/W) with the
    // Tada polynomial.  The stress field is the matching Williams field, so
    // this checks the interaction-integral operator and the geometric factor.
    let w: f64 = 1.0;
    let a = 0.3 * w;
    let sigma = 1.0;
    let ratio = a / w;
    let f = 1.12 - 0.231 * ratio + 10.55 * ratio.powi(2) - 21.72 * ratio.powi(3)
        + 30.39 * ratio.powi(4);
    let expected = sigma * (std::f64::consts::PI * a).sqrt() * f;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let (stress, _) = assemble(&coords, a, expected, 0.0, PlaneKind::Strain);
    let k = stress_intensity(&stress, &coords, &c, E, NU, PlaneKind::Strain).unwrap();
    assert!(
        (k[0] - expected).abs() / expected < 0.02,
        "K_I = {}, expected {expected}",
        k[0]
    );
}

#[test]
fn uniform_field_has_zero_j() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 120, 180);
    let stress = vec![[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]; coords.len()];
    let strain = vec![[1.0 / E, -NU / E, -NU / E, 0.0, 0.0, 0.0]; coords.len()];
    let j = j_integral(&stress, &strain, &coords, &c, E, NU).unwrap();
    assert!(j.abs() < 1e-8, "J = {j}");
    let k = stress_intensity(&stress, &coords, &c, E, NU, PlaneKind::Stress).unwrap();
    assert!(k[0].abs() < 1e-4, "K_I = {}", k[0]);
}

#[test]
fn propagation_angles() {
    let c = crack(1.0);
    // Pure mode II: maximum hoop stress at -70.53 degrees.
    let p = propagate(&c, [0.0, 1.0], CrackAngle::MaximumHoop, 0.1).unwrap();
    let seg = p.segments.last().unwrap();
    let dx = seg.end[0] - seg.start[0];
    let dy = seg.end[1] - seg.start[1];
    let angle = dy.atan2(dx).to_degrees();
    assert!((angle + 70.53).abs() < 0.05, "angle = {angle}");
    assert!((dx.hypot(dy) - 0.1).abs() < 1e-12);

    // K_I = K_II: -53.13 degrees.
    let p = propagate(&c, [1.0, 1.0], CrackAngle::MaximumHoop, 0.1).unwrap();
    let seg = p.segments.last().unwrap();
    let angle = (seg.end[1] - seg.start[1])
        .atan2(seg.end[0] - seg.start[0])
        .to_degrees();
    assert!((angle + 53.13).abs() < 0.05, "angle = {angle}");

    // Negative K_II mirrors the angle to the other side.
    let p = propagate(&c, [0.0, -1.0], CrackAngle::MaximumHoop, 0.1).unwrap();
    let seg = p.segments.last().unwrap();
    let angle = (seg.end[1] - seg.start[1])
        .atan2(seg.end[0] - seg.start[0])
        .to_degrees();
    assert!((angle - 70.53).abs() < 0.05, "angle = {angle}");

    // Pure mode I: no kink.
    let p = propagate(&c, [1.0, 0.0], CrackAngle::MaximumHoop, 0.1).unwrap();
    let seg = p.segments.last().unwrap();
    assert!(seg.end[1].abs() < 1e-7);

    // Maximum energy release gives the same symmetry and a kink for mode II.
    let p = propagate(&c, [0.0, 1.0], CrackAngle::MaximumEnergyRelease, 0.1).unwrap();
    let seg = p.segments.last().unwrap();
    let angle = (seg.end[1] - seg.start[1])
        .atan2(seg.end[0] - seg.start[0])
        .to_degrees();
    assert!(angle < -60.0 && angle > -80.0, "angle = {angle}");
}

#[test]
fn error_cases() {
    let empty = Crack::default();
    assert!(signed_distance(&[[0.0; 3]], &empty).is_err());
    let bad = Crack {
        segments: vec![CrackSegment {
            start: [0.0, 0.0, 0.0],
            end: [0.0, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
        }],
    };
    assert!(signed_distance(&[[0.0; 3]], &bad).is_err());
    let c = crack(1.0);
    let opts = XfemOptions {
        enrichment_radius: 0.0,
        ..XfemOptions::default()
    };
    assert!(level_sets(&[[0.5, 0.0, 0.0]], &c, &opts).is_err());
    assert!(propagate(&c, [1.0, 0.0], CrackAngle::MaximumHoop, 0.0).is_err());
    let coords = cloud(1.0, 0.01, 3.0, 20, 36);
    let stress = vec![[0.0; 6]; coords.len()];
    let strain = vec![[0.0; 6]; coords.len() - 1];
    assert!(j_integral(&stress, &strain, &coords, &c, E, NU).is_err());
    assert!(stress_intensity(&stress, &coords, &c, -1.0, NU, PlaneKind::Stress).is_err());
    let empty_stress: Vec<[f64; 6]> = Vec::new();
    let empty_coords: Vec<[f64; 3]> = Vec::new();
    assert!(stress_intensity(&empty_stress, &empty_coords, &c, E, NU, PlaneKind::Stress).is_err());
    let opt_off = XfemOptions {
        enrichment_radius: 1.0,
        heaviside: false,
        tip_enrichment: false,
    };
    let level = level_sets(&coords, &c, &XfemOptions::default()).unwrap();
    assert!(enriched_nodes(&coords, &level, &opt_off).is_empty());
    let _ = domain_stress_intensity(
        &stress,
        &coords,
        &c,
        E,
        NU,
        PlaneKind::Strain,
        &DomainOptions::default(),
    );
}

#[test]
fn default_j_integral_accuracy() {
    let a = 0.3;
    let c = crack(a);
    let coords = cloud(a, 0.01 * a, 3.0 * a, 240, 180);
    let (stress, strain) = assemble(&coords, a, 0.7, 0.3, PlaneKind::Strain);
    let j = j_integral(&stress, &strain, &coords, &c, E, NU).unwrap();
    let expected = (0.7_f64.powi(2) + 0.3_f64.powi(2)) * (1.0 - NU * NU) / E;
    assert!(
        (j - expected).abs() / expected < 0.005,
        "J = {j}, expected {expected}"
    );
}
