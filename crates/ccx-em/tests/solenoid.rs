//! Solenoid: uniform interior field and `L = mu N^2 A / l`.
//!
//! A long solenoid is a two-dimensional problem: a closed current sheet with
//! surface current `K` produces the uniform field `B = mu K` inside and zero
//! field outside, whatever the shape of the loop. Here the loop is a circular
//! annulus (radii `R1`, `R2`, thickness `t = R2 - R1`) carrying the impressed
//! current density `J = K/t` (see [`ccx_em::EmCurrentSource`]).
//!
//! With `N` turns and terminal current `I`, `N I = K l`, so the flux linkage is
//! `lambda = N B A = N mu K A` and
//!
//! ```text
//! L = lambda / I = mu N^2 A / l .
//! ```
//!
//! References: `../doc/CalculiX.tex` (Section "Electromagnetism": the coil
//! current enters as a source, `B = curl A`), `../src/e_c3d_em.f` (element
//! matrices), `../src/magneticenergy.f` (magnetic energy).

mod common;

use ccx_em::{
    EmCurrentSource, EmMesh, EmOptions, EmProperties, element_fields, magnetic_energy,
    solve_em_with_sources,
};
use common::*;

const R1: f64 = 0.5; // inner radius of the winding
const R2: f64 = 0.75; // outer radius of the winding
const LENGTH: f64 = 1.0; // `l`
const DENSITY: f64 = 1.0; // `J` in A/m^2
const TURNS: f64 = 10.0; // `N`
const N_THETA: usize = 48; // circumferential discretisation
const R_OUT: f64 = 12.0; // truncation radius

/// Radial grid: fine near the axis, in the winding and towards the boundary.
fn radial_lines() -> Vec<f64> {
    vec![
        0.02, 0.15, 0.3, 0.4, R1, 0.625, R2, 1.0, 1.6, 3.0, 6.0, R_OUT,
    ]
}

struct Model {
    annulus: common::Annulus,
    sources: Vec<EmCurrentSource>,
}

fn model() -> Model {
    let annulus = common::annulus(&radial_lines(), N_THETA, LENGTH);
    let mut sources = Vec::new();
    for i in 0..annulus.nr {
        let rc = annulus.mid_radius(i);
        if rc <= R1 || rc >= R2 {
            continue;
        }
        for j in 0..N_THETA {
            // Azimuthal current density e_theta = (-sin, cos, 0).
            let th = annulus.angle(j) + std::f64::consts::PI / N_THETA as f64;
            sources.push(EmCurrentSource {
                element: annulus.element(i, j, 0),
                density: [-DENSITY * th.sin(), DENSITY * th.cos(), 0.0],
            });
        }
    }
    Model { annulus, sources }
}

/// Boundary conditions: `A_z = 0` everywhere and `A = 0` on the axis ring and
/// on the outer truncation boundary.
///
/// * `A_z = 0` is exact (the solution is `A = A_theta e_theta`).
/// * `A = 0` on the axis is the regularity condition `A_theta(0) = 0`.
/// * `A = 0` at `R_out` is the usual "ballooning" of an open boundary; the
///   relative error of the truncated exterior field is of order `R1 / R_out`.
fn bcs(annulus: &common::Annulus) -> Vec<(usize, f64)> {
    let mut bcs = Vec::new();
    for node in 0..annulus.mesh.n_nodes() {
        bcs.push((3 * node + 2, 0.0));
    }
    for k in 0..=1 {
        for j in 0..N_THETA {
            for c in 0..2 {
                bcs.push((3 * annulus.node(0, j, k) + c, 0.0));
                bcs.push((3 * annulus.node(annulus.nr, j, k) + c, 0.0));
            }
        }
    }
    bcs
}

fn props() -> EmProperties {
    EmProperties {
        conductivity: 0.0,
        permeability: ccx_em::MU0,
        permittivity: 8.854_187_817e-12,
    }
}

/// Mean `B_z` over the interior rings and the corresponding mean radius.
fn interior_field(fields: &[ccx_em::EmElementField], annulus: &common::Annulus) -> f64 {
    let mut sum = 0.0;
    let mut count = 0.0;
    for i in 0..annulus.nr {
        if annulus.mid_radius(i) >= R1 {
            continue;
        }
        for j in 0..N_THETA {
            sum += fields[annulus.element(i, j, 0)].flux_density[2];
            count += 1.0;
        }
    }
    sum / count
}

#[test]
fn solenoid_uniform_field_and_inductance() {
    let model = model();
    let properties = props();
    let opts = EmOptions {
        steady: true,
        ..EmOptions::default()
    };
    let result = solve_em_with_sources(
        &model.annulus.mesh,
        &properties,
        &bcs(&model.annulus),
        &model.sources,
        &opts,
    )
    .expect("solenoid solve");
    assert_eq!(result.len(), 1);
    let fields = element_fields(&model.annulus.mesh, &properties, &result[0].potential).unwrap();

    let k_surface = DENSITY * (R2 - R1);
    let b_exact = ccx_em::MU0 * k_surface;
    let b_mean = interior_field(&fields, &model.annulus);
    let field_error = rel_err(b_mean, b_exact);
    println!(
        "B_hole = {b_mean:e} (exact {b_exact:e}), error {:.3} %",
        100.0 * field_error
    );
    assert!(
        field_error < 0.02,
        "uniform interior field is off by {:.2} %",
        100.0 * field_error
    );

    // Flux linkage L = N Phi / I with Phi = B * A and I = K l / N.
    let area = std::f64::consts::PI * R1 * R1;
    let flux = b_mean * area;
    let current = k_surface * LENGTH / TURNS;
    let l_numeric = TURNS * flux / current;
    let l_exact = ccx_em::MU0 * TURNS * TURNS * area / LENGTH;
    println!(
        "L = {l_numeric:e} (exact {l_exact:e}), error {:.3} %",
        100.0 * rel_err(l_numeric, l_exact)
    );
    assert!(
        rel_err(l_numeric, l_exact) < 0.02,
        "inductance is off by {:.2} %",
        100.0 * rel_err(l_numeric, l_exact)
    );

    // The magnetic energy is the more sensitive quantity (it is quadratic in
    // the field error); check it against W = mu K^2 A l / 2 as well.
    let mut energy = 0.0;
    for i in 0..model.annulus.nr {
        let rc = model.annulus.mid_radius(i);
        if rc >= R1 {
            continue;
        }
        for j in 0..N_THETA {
            energy += fields[model.annulus.element(i, j, 0)].magnetic_energy_density
                * model.annulus.volume(i);
        }
    }
    let energy_exact = ccx_em::MU0 * k_surface * k_surface * area * LENGTH / 2.0;
    println!(
        "W_hole = {energy:e} (exact {energy_exact:e}), error {:.3} %",
        100.0 * rel_err(energy, energy_exact)
    );
    assert!(
        rel_err(energy, energy_exact) < 0.05,
        "interior magnetic energy is off by {:.2} %",
        100.0 * rel_err(energy, energy_exact)
    );

    // Total magnetic energy of the whole mesh must be positive and larger
    // than the hole contribution (the winding itself stores energy).
    let total = magnetic_energy(&model.annulus.mesh, &properties, &result[0].potential).unwrap();
    assert!(
        total > energy,
        "total energy {total} < hole energy {energy}"
    );
}

#[test]
fn solenoid_field_is_axisymmetric_and_flux_is_conserved() {
    let model = model();
    let properties = props();
    let opts = EmOptions {
        steady: true,
        ..EmOptions::default()
    };
    let result = solve_em_with_sources(
        &model.annulus.mesh,
        &properties,
        &bcs(&model.annulus),
        &model.sources,
        &opts,
    )
    .unwrap();
    let fields = element_fields(&model.annulus.mesh, &properties, &result[0].potential).unwrap();

    // Rotational symmetry of the interior field (the mesh and the current are
    // invariant under 2 pi / N_THETA rotations).
    let r_index = 2; // r in the hole
    let reference = fields[model.annulus.element(r_index, 0, 0)].flux_density[2];
    for j in 1..N_THETA {
        let b = fields[model.annulus.element(r_index, j, 0)].flux_density[2];
        assert!(
            rel_err(b, reference) < 1e-10,
            "sector {j}: B = {b:e} differs from {reference:e}"
        );
    }

    // Stokes: the circulation of A around a circle of the hole equals the
    // magnetic flux through it (conservation of flux / Ampere's law).
    let i = 3; // r = 0.4, inside the hole
    let radius = model.annulus.rs[i];
    // Circulation along the polygonal ring through the nodes (the chord path,
    // which is the path the finite element mesh actually represents).
    let mut circulation = 0.0;
    for j in 0..N_THETA {
        let a = model.annulus.node(i, j, 0);
        let b = model.annulus.node(i, j + 1, 0);
        let ca = model.annulus.mesh.coords[a];
        let cb = model.annulus.mesh.coords[b];
        for c in 0..2 {
            let ai = result[0].potential[3 * a + c];
            let bi = result[0].potential[3 * b + c];
            circulation += 0.5 * (ai + bi) * (cb[c] - ca[c]);
        }
    }
    // Discrete flux through the ring (element-wise, using the exact element
    // volumes) must equal the circulation exactly (Stokes).
    let mut flux = 0.0;
    for ring in 0..i {
        for j in 0..N_THETA {
            let e = model.annulus.element(ring, j, 0);
            let mut coords = [[0.0f64; 3]; 8];
            for (a, &n) in model.annulus.mesh.connectivity[e].iter().enumerate() {
                coords[a] = model.annulus.mesh.coords[n];
            }
            flux += fields[e].flux_density[2] * hex_volume(&coords);
        }
    }
    println!("circulation = {circulation:e}, discrete flux = {flux:e}");
    assert!(
        rel_err(circulation, flux) < 1e-3,
        "Stokes' theorem violated: {circulation:e} vs {flux:e}"
    );

    // The circulation is the flux of the uniform interior field through the
    // polygon of radius `radius` (the polygon area, not the circle area).
    let polygon = 0.5
        * N_THETA as f64
        * radius
        * radius
        * (2.0 * std::f64::consts::PI / N_THETA as f64).sin();
    let exact = polygon * ccx_em::MU0 * DENSITY * (R2 - R1);
    println!("circulation vs exact {exact:e}");
    assert!(
        rel_err(circulation, exact) < 0.02,
        "circulation is off by {:.2} %",
        100.0 * rel_err(circulation, exact)
    );
    let _ = (EmMesh::default(), vacuum());
}
