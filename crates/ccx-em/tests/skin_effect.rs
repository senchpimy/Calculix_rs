//! One-dimensional skin effect in a conducting half-space.
//!
//! A conductor occupying `x >= 0` with a tangential magnetic field imposed at
//! the surface has the harmonic solution
//!
//! ```text
//! A_z(x) = A_0 exp(-(1 + i) x / delta),   delta = sqrt(2 / (omega mu sigma))
//! ```
//!
//! (the standard skin depth; see `../doc/CalculiX.tex`, "Alternating Current is
//! known to induce the skin effect in structures"). The model is a column of
//! `C3D8` elements with `A = A_z(x) e_z`, `A_x = A_y = 0` and `A_z(0) = A_0`,
//! `A_z(5 delta) = 0`. This is exactly the problem `../src/e_c3d_em.f` solves
//! (the curl-curl operator reduces to `-d^2A_z/dx^2` and the regularisation
//! term vanishes because `div A = 0`).

mod common;

use ccx_em::{EmMesh, EmOptions, EmProperties, solve_em, solve_harmonic};
use common::*;

const SIGMA: f64 = 5.8e7; // copper, S/m
const FREQUENCY: f64 = 1.0e4; // Hz
const NX: usize = 100;
const CROSS: f64 = 0.1; // cross-section of the column (irrelevant: 1D field)

fn column(nx: usize, length: f64) -> EmMesh {
    grid(nx, 1, 1, [length, CROSS, CROSS])
}

#[test]
fn skin_depth_matches_analytic_solution() {
    let omega = 2.0 * std::f64::consts::PI * FREQUENCY;
    let mu = ccx_em::MU0;
    let delta = (2.0 / (omega * mu * SIGMA)).sqrt();
    let length = 5.0 * delta;
    let mesh = column(NX, length);
    let properties = EmProperties {
        conductivity: SIGMA,
        permeability: mu,
        permittivity: 0.0,
    };
    assert_eq!(properties.dofs_per_node(), 4);

    let a0 = 1.0;
    let mut bcs = Vec::new();
    for node in 0..mesh.n_nodes() {
        // The one-dimensional solution has A = A_z(x) e_z, hence
        // v = 0 (there is no gradient of the scalar potential). Fixing v also
        // avoids the natural boundary condition of the A-V formulation on the
        // truncation faces perpendicular to z (see the crate docs).
        for c in [0usize, 1, 3] {
            bcs.push((4 * node + c, 0.0));
        }
    }
    for k in 0..=1 {
        for j in 0..=1 {
            let left = node_index(NX, 1, 0, j, k);
            let right = node_index(NX, 1, NX, j, k);
            bcs.push((4 * left + 2, a0));
            bcs.push((4 * right + 2, 0.0));
        }
    }
    let solution = solve_harmonic(&mesh, &properties, &bcs, &[], omega).expect("harmonic solve");

    let value = |node: usize| solution.potential[4 * node + 2];
    let mut checked = 0;
    for step in 1..=3 {
        let x = step as f64 * delta;
        let node = node_index(NX, 1, step * NX / 5, 0, 0);
        let analytic = ccx_em::Complex::new(-x / delta, -x / delta);
        let analytic = ccx_em::Complex::new(
            a0 * (-x / delta).exp() * analytic.im.cos(),
            a0 * (-x / delta).exp() * analytic.im.sin(),
        );
        let error = (value(node) - analytic).abs() / analytic.abs();
        println!(
            "x = {step} delta: |A| = {:e} (analytic {:e}), relative error {:.3} %",
            value(node).abs(),
            analytic.abs(),
            100.0 * error
        );
        assert!(
            error < 0.05,
            "skin effect at x = {step} delta is off by {:.2} %",
            100.0 * error
        );
        checked += 1;
    }
    assert_eq!(checked, 3);

    // Current density: J = sigma E = -i omega sigma A, so |J| decays with the
    // same exponent as |A|. The nodal values are averaged from the element
    // centroids, so the *ratio* between two nodes is the meaningful check.
    let abs_j = |node: usize| solution.current_density[node][2].abs();
    // Two interior nodes one skin depth apart (both are averaged from two
    // elements, so the ratio is free of the averaging offset).
    let ratio =
        abs_j(node_index(NX, 1, 3 * NX / 5, 0, 0)) / abs_j(node_index(NX, 1, 2 * NX / 5, 0, 0));
    println!(
        "|J(3 delta)| / |J(2 delta)| = {ratio:e} (analytic {:e})",
        (-1.0f64).exp()
    );
    assert!(
        rel_err(ratio, (-1.0f64).exp()) < 0.02,
        "current density does not decay with the skin depth: {ratio:e}"
    );
    assert!(solution.omega == omega);

    // Consistency with the general driver: solve_em returns the real and the
    // imaginary part of the same phasor.
    let opts = EmOptions {
        frequency: Some(FREQUENCY),
        ..EmOptions::default()
    };
    let parts = solve_em(&mesh, &properties, &bcs, &opts).unwrap();
    assert_eq!(parts.len(), 2);
    for (k, part) in parts.iter().enumerate() {
        for node in [0usize, 10, 40] {
            let a = part.potential[4 * node + 2];
            let reference = if k == 0 {
                solution.potential[4 * node + 2].re
            } else {
                solution.potential[4 * node + 2].im
            };
            assert!((a - reference).abs() < 1e-12);
        }
    }
}

#[test]
fn deeper_skin_at_higher_frequency() {
    // The surface value is fixed; at ten times the frequency the skin depth is
    // sqrt(10) smaller, so the field at the low-frequency skin depth must be
    // far weaker.
    let mu = ccx_em::MU0;
    let low_frequency = 1.0e3;
    let delta_low = (2.0 / (2.0 * std::f64::consts::PI * low_frequency * mu * SIGMA)).sqrt();
    let length = 5.0 * delta_low;
    let mesh = column(60, length);
    let properties = EmProperties {
        conductivity: SIGMA,
        permeability: mu,
        permittivity: 0.0,
    };
    let mut bcs = Vec::new();
    for node in 0..mesh.n_nodes() {
        for c in [0usize, 1, 3] {
            bcs.push((4 * node + c, 0.0));
        }
    }
    for j in 0..=1 {
        for k in 0..=1 {
            bcs.push((4 * node_index(60, 1, 0, j, k) + 2, 1.0));
            bcs.push((4 * node_index(60, 1, 60, j, k) + 2, 0.0));
        }
    }

    let omega = |f: f64| 2.0 * std::f64::consts::PI * f;
    let low = solve_harmonic(&mesh, &properties, &bcs, &[], omega(low_frequency)).unwrap();
    let high = solve_harmonic(&mesh, &properties, &bcs, &[], omega(10.0 * low_frequency)).unwrap();
    // 60 elements over 5 delta: x = delta is node 12.
    let inside = node_index(60, 1, 12, 0, 0);
    let a_low = low.potential[4 * inside + 2].abs();
    let a_high = high.potential[4 * inside + 2].abs();
    println!("|A(delta)| = {a_low:e} at 1 kHz, {a_high:e} at 10 kHz");
    assert!(
        rel_err(a_low, (-1.0f64).exp()) < 0.05,
        "|A(delta)| = {a_low:e}, expected 1/e"
    );
    // e^{-sqrt(10)} = 0.042 for the ten-fold frequency.
    assert!(
        rel_err(a_high, (-10.0f64.sqrt()).exp()) < 0.05,
        "high-frequency field {a_high:e} vs analytic {:e}",
        (-10.0f64.sqrt()).exp()
    );
}
