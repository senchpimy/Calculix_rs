//! Radiosity and net flux tests.

mod common;

use ccx_radiation::{
    PhysicalConstants, ViewFactorOptions, radiosity, solve_enclosure, view_factors,
};
use common::{SIGMA_DECK, unit_cube};

fn options(samples: usize, seed: u64) -> ViewFactorOptions {
    ViewFactorOptions {
        samples,
        seed,
        min_factor: 0.0,
    }
}

#[test]
fn closed_cavity_at_uniform_temperature_is_in_equilibrium() {
    let temperature = 750.0;
    let emissivity = 0.8;
    let patches = unit_cube(emissivity, temperature);
    let (j, q) = solve_enclosure(&patches, SIGMA_DECK, &options(100_000, 11)).unwrap();

    let blackbody = SIGMA_DECK * temperature.powi(4);
    for (i, &radiosity) in j.iter().enumerate() {
        assert!(
            (radiosity - blackbody).abs() < 1e-9 * blackbody,
            "J[{i}] = {radiosity}, expected {blackbody}"
        );
    }
    for (i, &flux) in q.iter().enumerate() {
        assert!(flux.abs() < 1e-9 * blackbody, "Q[{i}] = {flux}");
    }
}

#[test]
fn energy_balance_of_each_patch() {
    let mut patches = unit_cube(0.6, 800.0);
    // Non-uniform data: different emissivities and temperatures per face.
    for (i, patch) in patches.iter_mut().enumerate() {
        patch.emissivity = 0.3 + 0.1 * i as f64;
        patch.temperature = 400.0 + 50.0 * i as f64;
    }
    let opts = options(150_000, 2026);
    let f = view_factors(&patches, &opts).unwrap();
    let (j, q) = solve_enclosure(&patches, SIGMA_DECK, &opts).unwrap();
    let areas: Vec<f64> = patches.iter().map(|p| p.area().unwrap()).collect();

    for i in 0..patches.len() {
        let mut q_from_factor: f64 = 0.0;
        let mut magnitude: f64 = 0.0;
        for k in 0..patches.len() {
            let term = areas[i] * f[i][k] * (j[i] - j[k]);
            q_from_factor += term;
            magnitude += term.abs();
        }
        assert!(
            (q[i] - q_from_factor).abs() < 1e-7 * magnitude.max(1.0),
            "Q[{i}] = {} vs sum {{}} = {}",
            q[i],
            q_from_factor
        );
    }

    // Total net heat rate of a closed cavity must vanish.
    let total: f64 = q.iter().sum();
    let scale: f64 = q.iter().map(|v| v.abs()).sum();
    assert!(total.abs() < 1e-9 * scale.max(1.0), "total Q = {total}");
}

#[test]
fn two_infinite_parallel_plates_match_series_formula() {
    // Exact view factors of infinite parallel plates.
    let f = vec![vec![0.0, 1.0], vec![1.0, 0.0]];
    let areas = vec![1.0, 1.0];
    let eps = [0.5, 0.8];
    let temperatures = [500.0, 300.0];
    let sigma = SIGMA_DECK;

    let (j, q) = radiosity(&eps, &temperatures, &f, &areas, sigma).unwrap();
    let eb1 = sigma * temperatures[0].powi(4);
    let eb2 = sigma * temperatures[1].powi(4);
    let expected = (eb1 - eb2) / (1.0 / eps[0] + 1.0 / eps[1] - 1.0);

    assert!((q[0] - expected).abs() < 1e-12 * expected.abs());
    assert!((q[1] + expected).abs() < 1e-12 * expected.abs());
    // The radiosities satisfy J_i = eps_i Eb_i + (1-eps_i) J_j.
    assert!((j[0] - (eps[0] * eb1 + (1.0 - eps[0]) * j[1])).abs() < 1e-9 * eb1);
    assert!((j[1] - (eps[1] * eb2 + (1.0 - eps[1]) * j[0])).abs() < 1e-9 * eb1);
}

#[test]
fn blackbody_in_open_space_radiates_sigma_t4() {
    let f = vec![vec![0.0]];
    let (j, q) = radiosity(&[1.0], &[400.0], &f, &[2.5], SIGMA_DECK).unwrap();
    let blackbody = SIGMA_DECK * 400.0f64.powi(4);
    assert!((j[0] - blackbody).abs() < 1e-12 * blackbody);
    assert!((q[0] - 2.5 * blackbody).abs() < 1e-12 * blackbody);
}

#[test]
fn gray_surface_against_black_environment() {
    // eps = 0.4, F = 0 (open): J = eps Eb, Q = A eps Eb.
    let eps = 0.4;
    let sigma = PhysicalConstants::SI.stefan_boltzmann;
    let (j, q) = radiosity(&[eps], &[300.0], &[vec![0.0]], &[1.0], sigma).unwrap();
    let eb = sigma * 300.0f64.powi(4);
    assert!((j[0] - eps * eb).abs() < 1e-14 * eb);
    assert!((q[0] - eps * eb).abs() < 1e-14 * eb);
}
