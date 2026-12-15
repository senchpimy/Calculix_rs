//! Implicit transient magnetic diffusion against the analytic exponential.
//!
//! A conducting bar `0 <= x <= L` with `A = A_z(x) e_z`, `A_z = 0` at both
//! ends and the initial condition `A_z(x, 0) = A_0 sin(pi x / L)` has the exact
//! solution
//!
//! ```text
//! A_z(x, t) = A_0 sin(pi x / L) exp(-t / tau),   tau = mu sigma L^2 / pi^2,
//! ```
//!
//! i.e. the lowest diffusion mode (the same first order equation as heat
//! conduction, `doc/CalculiX.tex`: "both phenomena are described by first
//! order differential equations in time"). The implicit Euler scheme of
//! `../src/electromagnetics.c` (`ad = adb/dtime + ad`) damps the mode by
//! `1 / (1 + dt / tau)` per increment, so the comparison is second-order
//! accurate in `dt`.

mod common;

use ccx_em::{EmMesh, EmOptions, EmProperties, solve_transient};
use common::*;

const SIGMA: f64 = 1.0e3;
const NX: usize = 40;
const LENGTH: f64 = 1.0;
const CROSS: f64 = 0.1;

fn bar() -> EmMesh {
    grid(NX, 1, 1, [LENGTH, CROSS, CROSS])
}

fn props() -> EmProperties {
    EmProperties {
        conductivity: SIGMA,
        permeability: ccx_em::MU0,
        permittivity: 0.0,
    }
}

fn bcs(mesh: &EmMesh) -> Vec<(usize, f64)> {
    let mut bcs = Vec::new();
    for node in 0..mesh.n_nodes() {
        // A = A_z(x) e_z and E = -dA/dt: the scalar potential v vanishes
        // identically (see the skin-effect test for the same convention).
        for c in [0usize, 1, 3] {
            bcs.push((4 * node + c, 0.0));
        }
    }
    for j in 0..=1 {
        for k in 0..=1 {
            bcs.push((4 * node_index(NX, 1, 0, j, k) + 2, 0.0));
            bcs.push((4 * node_index(NX, 1, NX, j, k) + 2, 0.0));
        }
    }
    bcs
}

fn initial(mesh: &EmMesh) -> Vec<f64> {
    let mut u = vec![0.0; mesh.n_nodes() * 4];
    for node in 0..mesh.n_nodes() {
        let x = mesh.coords[node][0];
        u[4 * node + 2] = (std::f64::consts::PI * x / LENGTH).sin();
    }
    u
}

#[test]
fn transient_decay_matches_analytic_exponential() {
    let mesh = bar();
    let properties = props();
    let tau = ccx_em::MU0 * SIGMA * LENGTH * LENGTH / (std::f64::consts::PI.powi(2));
    let steps = 200;
    let dt = tau / steps as f64;
    let opts = EmOptions {
        frequency: None,
        steady: false,
        dt,
        steps,
        tol: 1e-10,
    };
    let u0 = initial(&mesh);
    let results =
        solve_transient(&mesh, &properties, &bcs(&mesh), &[], &opts, &u0).expect("transient solve");
    assert_eq!(results.len(), steps);

    let analytic = (-1.0f64).exp(); // exp(-t/tau) with t = tau
    let mid = node_index(NX, 1, NX / 2, 0, 0);
    let last = results.last().unwrap();
    assert!((last.time - tau).abs() < 1e-15);
    let a_mid = last.potential[4 * mid + 2];
    println!(
        "A(pi/2, tau) = {a_mid:e}, analytic = {analytic:e}, error {:.3} %",
        100.0 * rel_err(a_mid, analytic)
    );
    assert!(
        rel_err(a_mid, analytic) < 0.02,
        "transient decay is off by {:.2} %",
        100.0 * rel_err(a_mid, analytic)
    );

    // The mode shape must survive: A(x) / A(pi/2) = sin(pi x / L).
    for step in 1..4 {
        let node = node_index(NX, 1, step * NX / 4, 0, 0);
        let ratio = last.potential[4 * node + 2] / a_mid;
        let x = mesh.coords[node][0];
        let expected = (std::f64::consts::PI * x / LENGTH).sin();
        assert!(
            rel_err(ratio, expected) < 1e-3,
            "mode shape at x = {x}: {ratio} vs {expected}"
        );
    }

    // Every intermediate step follows the same exponential within the
    // implicit Euler discretisation error.
    for (i, r) in results.iter().enumerate() {
        let t = r.time;
        let expected = (-t / tau).exp();
        let got = r.potential[4 * mid + 2];
        assert!(
            rel_err(got, expected) < 0.02,
            "step {} (t = {t:e}): {got:e} vs {expected:e}",
            i + 1
        );
    }

    // The induced electric field of the first increment is
    // E = -(A1 - A0)/dt and must have the sign that opposes the decay
    // (A > 0 decreasing => E > 0).
    let first = &results[0];
    let e = first.electric_field[mid][2];
    let a1 = first.potential[4 * mid + 2];
    let a0 = u0[4 * mid + 2];
    let expected_e = -(a1 - a0) / dt;
    // The reported nodal field is averaged from the element centroids, so it
    // agrees with the nodal finite difference only to within the element
    // discretisation.
    assert!(
        rel_err(e, expected_e) < 0.02,
        "E = {e:e}, nodal difference quotient {expected_e:e}"
    );
    assert!(e > 0.0, "induced field must oppose the decay, got {e:e}");

    // Joule heating of the first increment is positive and matches
    // sigma |E|^2 element by element.
    let element_fields =
        ccx_em::element_fields_increment(&mesh, &properties, &first.potential, &u0, dt).unwrap();
    for f in &element_fields {
        assert!(f.magnetic_energy_density >= 0.0);
        assert!(f.joule_heating > 0.0, "element {} is not heated", f.element);
        let e2 = f.electric_field.iter().map(|v| v * v).sum::<f64>();
        assert!(rel_err(f.joule_heating, SIGMA * e2) < 1e-12);
        assert!(rel_err(f.current_density[2], SIGMA * f.electric_field[2]) < 1e-12);
    }
    // Static post-processing reports B only.
    for f in ccx_em::element_fields(&mesh, &properties, &first.potential).unwrap() {
        assert!(f.magnetic_energy_density >= 0.0);
        assert_eq!(f.electric_field, [0.0; 3]);
        assert_eq!(f.joule_heating, 0.0);
    }
}

#[test]
fn transient_options_are_validated() {
    let mesh = bar();
    let properties = props();
    let u0 = initial(&mesh);
    let bad = EmOptions {
        steady: false,
        dt: 0.0,
        steps: 3,
        ..EmOptions::default()
    };
    assert!(matches!(
        solve_transient(&mesh, &properties, &bcs(&mesh), &[], &bad, &u0),
        Err(ccx_em::EmError::BadOptions(_))
    ));
    let bad = EmOptions {
        steady: false,
        dt: 1e-6,
        steps: 0,
        ..EmOptions::default()
    };
    assert!(matches!(
        solve_transient(&mesh, &properties, &bcs(&mesh), &[], &bad, &u0),
        Err(ccx_em::EmError::BadOptions(_))
    ));
    // An initial state of the wrong length is rejected.
    let ok = EmOptions {
        steady: false,
        dt: 1e-8,
        steps: 1,
        ..EmOptions::default()
    };
    assert!(matches!(
        solve_transient(&mesh, &properties, &bcs(&mesh), &[], &ok, &[1.0, 2.0]),
        Err(ccx_em::EmError::BadOptions(_))
    ));
}
