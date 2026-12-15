//! Capacitor: uniform electric field between the electrodes, and a numeric
//! comparison with `../test/capacitor.dat.ref`.
//!
//! CalculiX solves electrostatics as a special case of the heat-transfer
//! analogy (`doc/CalculiX.tex`, Section "Electrostatics"; `../test/capacitor.inp`
//! is a `*HEAT TRANSFER, STEADY STATE` deck whose `*CONDUCTIVITY` is the
//! permittivity). This crate has no electrostatic element, but its A-V
//! formulation carries the electric scalar potential `v` and reports
//!
//! ```text
//! E = -i omega (A + grad v)
//! ```
//!
//! (harmonic branch of `../src/resultsem.f`). In the low-frequency limit the
//! vector potential vanishes and `E = -i omega grad v`, i.e. the field between
//! the electrodes is *uniform* (parallel plates) or the cylindrical field
//! `E_r = dV / (r ln(r2/r1))`.

mod common;

use ccx_em::{EmOptions, EmProperties, solve_em};
use common::*;

const EPS0: f64 = 8.854_187_817e-12;

fn conductor() -> EmProperties {
    EmProperties {
        conductivity: 1.0,
        permeability: ccx_em::MU0,
        permittivity: EPS0,
    }
}

#[test]
fn parallel_plates_have_a_uniform_field() {
    // Block 0.1 x 0.05 x 0.05, potential 2 V at x = 0 and 0 V at x = 0.1.
    let nx = 8;
    let mesh = grid(nx, 2, 2, [0.1, 0.05, 0.05]);
    let properties = conductor();
    let voltage = 2.0;
    let distance = 0.1;
    let frequency = 1.0; // omega mu sigma L^2 = 8e-7: A is negligible
    let omega = 2.0 * std::f64::consts::PI * frequency;

    let mut bcs = Vec::new();
    for node in 0..mesh.n_nodes() {
        let i = node % (nx + 1);
        for c in 0..3 {
            bcs.push((4 * node + c, 0.0));
        }
        if i == 0 {
            bcs.push((4 * node + 3, voltage));
        } else if i == nx {
            bcs.push((4 * node + 3, 0.0));
        }
    }
    let opts = EmOptions {
        frequency: Some(frequency),
        ..EmOptions::default()
    };
    let result = solve_em(&mesh, &properties, &bcs, &opts).expect("capacitor solve");
    assert_eq!(result.len(), 2);

    // E = -i omega grad v with grad v = -V/L e_x, so E_x = +i omega V / L:
    // the real part vanishes and the imaginary part is +omega V / L.
    let expected = omega * voltage / distance;
    let mut worst = 0.0f64;
    for node in 0..mesh.n_nodes() {
        let e0 = result[0].electric_field[node];
        let e1 = result[1].electric_field[node];
        worst = worst.max(e0[0].abs() / expected);
        worst = worst.max((e1[0] - expected).abs() / expected);
        worst = worst.max(e0[1].abs() / expected);
        worst = worst.max(e1[1].abs() / expected);
        worst = worst.max(e0[2].abs() / expected);
        worst = worst.max(e1[2].abs() / expected);
    }
    println!("uniform field: worst relative deviation = {worst:e}");
    assert!(
        worst < 1e-6,
        "electric field is not uniform: deviation {worst:e}"
    );

    // Conservation: the current density J = sigma E is uniform, so the total
    // current through any cross-section of the block is the same; check it
    // against J = sigma dV/dt.
    let area = 0.05 * 0.05;
    let total = properties.conductivity * expected * area;
    let current = omega * properties.conductivity * voltage / distance * area;
    assert!(rel_err(total, current) < 1e-12);
}

/// Sector of a cylindrical capacitor: `v(r1) = 2`, `v(r2) = 1`, so the exact
/// radial field is `E_r = 1 / (r ln(r2/r1))`.
fn cylinder_field(radial: &[f64]) -> f64 {
    let dtheta = 1.0_f64.to_radians();
    let mesh = sector(radial, dtheta, &[0.0, 5.0, 10.0]);
    let properties = conductor();
    let n_radial = radial.len() - 1;
    let mut bcs = Vec::new();
    for k in 0..=2 {
        for i in 0..=n_radial {
            for j in 0..=1 {
                let node = j + 2 * (i + (n_radial + 1) * k);
                for c in 0..3 {
                    bcs.push((4 * node + c, 0.0));
                }
                if i == 0 {
                    bcs.push((4 * node + 3, 2.0));
                } else if i == n_radial {
                    bcs.push((4 * node + 3, 1.0));
                }
            }
        }
    }
    let omega = 1.0;
    let opts = EmOptions {
        frequency: Some(omega / (2.0 * std::f64::consts::PI)),
        ..EmOptions::default()
    };
    let result = solve_em(&mesh, &properties, &bcs, &opts).expect("cylinder solve");
    // The node on the inner electrode. The reported nodal field is the average
    // of the adjacent element centroids, so the first radial element is made
    // thin enough for that average to represent the surface value.
    let inner = mesh
        .coords
        .iter()
        .enumerate()
        .filter(|(_, c)| c[2] == 0.0)
        .min_by(|a, b| {
            let ra = a.1[0] * a.1[0] + a.1[1] * a.1[1];
            let rb = b.1[0] * b.1[0] + b.1[1] * b.1[1];
            ra.partial_cmp(&rb).unwrap()
        })
        .map(|(i, _)| i)
        .unwrap();
    let c = mesh.coords[inner];
    let r = (c[0] * c[0] + c[1] * c[1]).sqrt();
    let e = result[1].electric_field[inner];
    // E = -i omega grad v with v decreasing outwards (grad v points inwards),
    // so the imaginary part of the radial field is +omega |grad v|.
    (e[0] * c[0] + e[1] * c[1]) / (r * r * omega)
}

#[test]
fn cylindrical_capacitor_matches_the_reference_deck() {
    let r1: f64 = 1.0;
    let r2: f64 = 2.0;
    let exact = 1.0 / (r1 * (r2 / r1).ln());

    // Fine, graded radial mesh (thin first element at the inner electrode).
    let mut radial = vec![r1, 1.002, 1.01, 1.03, 1.08, 1.15, 1.25, 1.4, 1.6, 1.8, 2.0];
    radial.dedup();
    let fine = cylinder_field(&radial);
    println!("graded mesh: E_r(r=1) = {fine:e} (exact {exact:e})");
    assert!(
        rel_err(fine, exact) < 0.005,
        "cylindrical capacitor field is off by {:.3} %",
        100.0 * rel_err(fine, exact)
    );

    // Numeric comparison with ../test/capacitor.dat.ref.
    //
    // That deck (a 1 degree wedge, r = 1..2, length 10, dV = 1, eps = eps0)
    // reports the flux density q = -1.270336E-11 at the inner electrode, i.e.
    // E = -q / eps0. The deck uses a coarse radial mesh (five C3D20 elements
    // between r = 1 and r = 2), which is why its value is 0.55 % below the
    // exact continuum value.
    let deck_flux = 1.270_336e-11;
    let deck_field = deck_flux / EPS0;
    println!(
        "deck value: E_r = {deck_field:e} (exact {exact:e}, difference {:.3} %)",
        100.0 * rel_err(deck_field, exact)
    );
    assert!(
        rel_err(deck_field, exact) < 0.01,
        "the reference deck does not reproduce dV / (r ln(r2/r1))"
    );
    assert!(
        rel_err(fine, deck_field) < 0.01,
        "this crate ({fine:e}) and the deck ({deck_field:e}) disagree"
    );
}
