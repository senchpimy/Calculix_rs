//! Verification tests for the `ccx-heat` drivers.
//!
//! The reference values come from the CalculiX decks
//! `test/oneel20df.inp`, `oneel20cf.inp`, `oneel20fi.inp` and
//! `test/oneel8ra.inp` (and their `.dat.ref` files).

use ccx_heat::{
    HeatError, HeatLoads, HeatModel, HeatOptions, HeatResult, solve_nonlinear, solve_steady,
    solve_transient,
};
use ccx_model::{ElementType, FaceLabel};

const PI: f64 = std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Mesh helpers
// ---------------------------------------------------------------------------

/// Unit cube, standard CalculiX C3D8 node ordering.
///
/// Face `S1` is `z = 0` (nodes 1-4), face `S2` is `z = 1` (nodes 5-8).
fn cube() -> (Vec<[f64; 3]>, Vec<usize>) {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    (coords, vec![0, 1, 2, 3, 4, 5, 6, 7])
}

/// Mesh of `test/oneel8ra.inp`: one C3D8 cube, face `S1` at `x = 1`, face
/// `S2` at `x = 0` (nodes 5-8 are fixed in the deck).
fn oneel8ra_mesh() -> (Vec<[f64; 3]>, Vec<usize>) {
    let coords = vec![
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    (coords, vec![0, 1, 2, 3, 4, 5, 6, 7])
}

/// Mesh of `test/oneel20cf.inp` / `oneel20df.inp`: one C3D20R cube with face
/// `S1` at `x = 1`.
fn oneel20_mesh() -> (Vec<[f64; 3]>, Vec<usize>) {
    let coords = vec![
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
        [1.0, 0.5, 0.0],
        [1.0, 0.0, 0.5],
        [1.0, 0.5, 1.0],
        [1.0, 1.0, 0.5],
        [0.5, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.0, 1.0],
        [0.5, 1.0, 1.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
        [0.0, 0.5, 1.0],
        [0.0, 1.0, 0.5],
    ];
    let conn = vec![
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 12, 13, 14, 15,
    ];
    (coords, conn)
}

/// Bar of `sections` C3D8 elements along `x`, unit square cross-section.
///
/// The four nodes of every cross-section are ordered counter-clockwise in the
/// `y-z` plane, so the element Jacobians are positive.
fn bar(sections: usize, length: f64) -> (Vec<[f64; 3]>, Vec<Vec<usize>>) {
    let mut coords = Vec::with_capacity(4 * (sections + 1));
    for i in 0..=sections {
        let x = length * i as f64 / sections as f64;
        coords.push([x, 0.0, 0.0]);
        coords.push([x, 1.0, 0.0]);
        coords.push([x, 1.0, 1.0]);
        coords.push([x, 0.0, 1.0]);
    }
    let mut connectivity = Vec::with_capacity(sections);
    for i in 0..sections {
        let base = 4 * i;
        connectivity.push(vec![
            base,
            base + 1,
            base + 2,
            base + 3,
            base + 4,
            base + 5,
            base + 6,
            base + 7,
        ]);
    }
    (coords, connectivity)
}

fn single_element_model(etype: ElementType) -> HeatModel {
    let (coords, conn) = cube();
    HeatModel {
        etypes: vec![etype],
        connectivity: vec![conn],
        coords,
        conductivity: vec![50.0],
        density: vec![1.0],
        specific_heat: vec![1.0],
        thickness: vec![1.0],
        bcs: Vec::new(),
        loads: HeatLoads::default(),
        initial_temperature: Vec::new(),
    }
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let difference = (actual - expected).abs();
    assert!(
        difference <= tolerance,
        "{label}: got {actual:.12e}, expected {expected:.12e} (difference {difference:.3e} > {tolerance:.3e})"
    );
}

// ---------------------------------------------------------------------------
// 1D bar with fixed ends: exact linear profile
// ---------------------------------------------------------------------------

#[test]
fn bar_with_fixed_ends_has_linear_profile() {
    let sections = 8;
    let (coords, connectivity) = bar(sections, 1.0);
    let nodes = coords.len();
    let mut bcs = Vec::new();
    for node in 0..4 {
        bcs.push((node, 0.0));
        bcs.push((nodes - 4 + node, 100.0));
    }
    let model = HeatModel {
        etypes: vec![ElementType::C3D8; sections],
        connectivity,
        coords,
        conductivity: vec![1.0],
        density: vec![1.0],
        specific_heat: vec![1.0],
        thickness: vec![1.0],
        bcs,
        loads: HeatLoads::default(),
        initial_temperature: Vec::new(),
    };
    let result = solve_steady(&model, &HeatOptions::default()).expect("steady solve");

    for (node, x) in model.coords.iter().enumerate() {
        assert_close(
            result.temperatures[node],
            100.0 * x[0],
            1e-10,
            &format!("temperature of node {node}"),
        );
    }
    for (node, flux) in result.fluxes.iter().enumerate() {
        assert_close(flux[0], -100.0, 1e-8, &format!("qx of node {node}"));
        assert_close(flux[1], 0.0, 1e-8, &format!("qy of node {node}"));
        assert_close(flux[2], 0.0, 1e-8, &format!("qz of node {node}"));
    }

    // Heat entering at x = 0 is 1 (unit area, k = 1, dT/dx = 100): the
    // reaction must balance it.
    let hot_side: f64 = (0..4).map(|node| result.reactions[node]).sum();
    let cold_side: f64 = (nodes - 4..nodes).map(|node| result.reactions[node]).sum();
    assert_close(hot_side + cold_side, 0.0, 1e-8, "global reaction balance");
    // Unit cross-section, k = 1, dT/dx = 100 => 100 units of heat.
    assert_close(hot_side.abs(), 100.0, 1e-8, "reaction at x = 0");
    // Free nodes carry no reaction.
    for &reaction in &result.reactions[4..nodes - 4] {
        assert_close(reaction, 0.0, 1e-10, "free-node reaction");
    }
}

// ---------------------------------------------------------------------------
// Cube with imposed surface flux: constant gradient
// ---------------------------------------------------------------------------

#[test]
fn cube_with_imposed_flux_has_constant_gradient() {
    let (coords, conn) = cube();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    model.bcs = (0..4).map(|node| (node, 0.0)).collect();
    // Face S2 (z = 1), -100 into the deck => heat leaving, T = -2 on the face.
    model.loads.face_flux = vec![(0, FaceLabel::S(2), -100.0)];

    let result = solve_steady(&model, &HeatOptions::default()).expect("steady solve");
    for &temperature in &result.temperatures[4..8] {
        assert_close(temperature, -2.0, 1e-10, "loaded face");
    }
    for &temperature in &result.temperatures[0..4] {
        assert_close(temperature, 0.0, 1e-12, "fixed face");
    }
    for flux in &result.fluxes {
        assert_close(flux[2], 100.0, 1e-8, "qz");
        assert_close(flux[0], 0.0, 1e-8, "qx");
        assert_close(flux[1], 0.0, 1e-8, "qy");
    }
}

#[test]
fn oneel20df_distributed_flux_reference() {
    let (coords, conn) = oneel20_mesh();
    let mut model = single_element_model(ElementType::C3D20R);
    model.coords = coords;
    model.connectivity = vec![conn];
    // FIX = nodes 5..8 and 17..20 (1-based) => 0-based 4..8 and 16..20.
    model.bcs = (4..8).chain(16..20).map(|node| (node, 0.0)).collect();
    model.loads.face_flux = vec![(0, FaceLabel::S(1), -100.0)];

    let result = solve_steady(&model, &HeatOptions::default()).expect("steady solve");
    let expected: Vec<(usize, f64)> = (0..4)
        .chain(8..12)
        .map(|node| (node, -2.0))
        .chain((12..16).map(|node| (node, -1.0)))
        .collect();
    for (node, value) in expected {
        assert_close(
            result.temperatures[node],
            value,
            1e-9,
            &format!("oneel20df node {node}"),
        );
    }
    for flux in &result.fluxes {
        assert_close(flux[0], 100.0, 1e-6, "oneel20df qx");
        assert_close(flux[1], 0.0, 1e-6, "oneel20df qy");
        assert_close(flux[2], 0.0, 1e-6, "oneel20df qz");
    }
}

#[test]
fn oneel20cf_concentrated_flux_reference() {
    let (coords, conn) = oneel20_mesh();
    let mut model = single_element_model(ElementType::C3D20R);
    model.coords = coords;
    model.connectivity = vec![conn];
    model.bcs = (4..8).chain(16..20).map(|node| (node, 0.0)).collect();
    // *CFLUX of oneel20cf.inp (1-based node ids 1,2,3,4 and 9,10,11,12).
    model.loads.nodal_flux = vec![
        (0, 10.0),
        (1, 10.0),
        (2, 10.0),
        (3, 10.0),
        (8, -40.0),
        (9, -40.0),
        (10, -40.0),
        (11, -40.0),
    ];

    let result = solve_steady(&model, &HeatOptions::default()).expect("steady solve");
    let expected: Vec<(usize, f64)> = (0..4)
        .chain(8..12)
        .map(|node| (node, -2.4))
        .chain((12..16).map(|node| (node, -1.2)))
        .collect();
    for (node, value) in expected {
        assert_close(
            result.temperatures[node],
            value,
            1e-9,
            &format!("oneel20cf node {node}"),
        );
    }
    for flux in &result.fluxes {
        assert_close(flux[0], 120.0, 1e-6, "oneel20cf qx");
    }
}

// ---------------------------------------------------------------------------
// Film balance h (T_ref - T) = q
// ---------------------------------------------------------------------------

#[test]
fn film_balance_and_oneel20fi_reference() {
    let (coords, conn) = cube();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    model.bcs = (0..4).map(|node| (node, 0.0)).collect();
    model.loads.film = vec![(0, FaceLabel::S(2), 10.0, -12.0)];

    let result = solve_steady(&model, &HeatOptions::default()).expect("steady solve");
    let top = result.temperatures[4];
    // h (T_ref - T) = h (-12 - T) must equal the conduction q = -k T.
    // Heat leaving through the film h (T - T_ref) is supplied by the
    // conduction flux q_z = -k dT/dz arriving at the face.
    let film_flux_out = 10.0 * (top - (-12.0));
    let conduction_flux = -50.0 * top;
    assert_close(
        film_flux_out,
        conduction_flux,
        1e-9,
        "film/conduction balance",
    );
    assert_close(top, -2.0, 1e-10, "oneel20fi temperature");
    for flux in &result.fluxes {
        assert_close(flux[2], 100.0, 1e-8, "oneel20fi qz");
    }
}

// ---------------------------------------------------------------------------
// Radiation: oneel8ra
// ---------------------------------------------------------------------------

fn oneel8ra_model() -> HeatModel {
    let (coords, conn) = oneel8ra_mesh();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    model.bcs = (4..8).map(|node| (node, 0.0)).collect();
    model.loads.radiation = vec![(0, FaceLabel::S(1), 1.0, -12.0)];
    model
}

#[test]
fn oneel8ra_radiation_reference() {
    let model = oneel8ra_model();
    let options = HeatOptions {
        steady: true,
        tol: 1e-12,
        max_iter: 100,
        ..HeatOptions::default()
    };
    let result = solve_steady(&model, &options).expect("radiation solve");
    assert!(result.converged);
    for node in 0..4 {
        assert_close(
            result.temperatures[node],
            -0.9507386,
            1e-6,
            &format!("oneel8ra T of node {node}"),
        );
        assert_close(
            result.fluxes[node][0],
            47.5369,
            1e-3,
            &format!("oneel8ra qx of node {node}"),
        );
        assert_close(result.fluxes[node][1], 0.0, 1e-6, "oneel8ra qy");
        assert_close(result.fluxes[node][2], 0.0, 1e-6, "oneel8ra qz");
    }
    // The heat radiated away at x = 1 (47.5369 per unit area) enters through
    // the fixed face at x = 0; CalculiX prints +1.188423E+01 there in
    // oneel8ra.dat.ref. The free nodes carry no reaction by construction.
    let fixed: f64 = (4..8).map(|node| result.reactions[node]).sum();
    assert_close(fixed, 47.5369, 1e-3, "radiation reaction at the fixed face");
    for &reaction in &result.reactions[0..4] {
        assert_close(reaction, 0.0, 1e-12, "free-node reaction");
    }
}

#[test]
fn solve_nonlinear_matches_steady_radiation() {
    let model = oneel8ra_model();
    let options = HeatOptions {
        steady: true,
        tol: 1e-12,
        max_iter: 100,
        ..HeatOptions::default()
    };
    let nonlinear = solve_nonlinear(&model, &options).expect("nonlinear solve");
    assert_close(
        nonlinear.temperatures[0],
        -0.9507386,
        1e-6,
        "solve_nonlinear radiation",
    );
}

// ---------------------------------------------------------------------------
// Transient: 1D bar against the Fourier series
// ---------------------------------------------------------------------------

/// Exact solution of a unit bar with both ends raised to 1 at `t = 0`:
///
/// `T(x,t) = 1 - (4/pi) sum_{n odd} sin(n pi x)/n * exp(-n^2 pi^2 alpha t)`.
fn fourier_bar(x: f64, time: f64, alpha: f64) -> f64 {
    let mut sum = 0.0;
    for k in 0..300 {
        let n = (2 * k + 1) as f64;
        let decay = (-n * n * PI * PI * alpha * time).exp();
        if decay < 1e-18 {
            break;
        }
        sum += (n * PI * x).sin() / n * decay;
    }
    1.0 - 4.0 / PI * sum
}

fn transient_bar_model(sections: usize) -> HeatModel {
    let (coords, connectivity) = bar(sections, 1.0);
    let nodes = coords.len();
    let mut bcs = Vec::new();
    for node in 0..4 {
        bcs.push((node, 1.0));
        bcs.push((nodes - 4 + node, 1.0));
    }
    HeatModel {
        etypes: vec![ElementType::C3D8; sections],
        connectivity,
        coords,
        conductivity: vec![1.0],
        density: vec![1.0],
        specific_heat: vec![1.0],
        thickness: vec![1.0],
        bcs,
        loads: HeatLoads::default(),
        initial_temperature: Vec::new(),
    }
}

fn transient_center(model: &HeatModel, options: &HeatOptions) -> HeatResult {
    let history = solve_transient(model, options).expect("transient solve");
    assert_eq!(history.len(), options.steps + 1);
    history.last().expect("transient history").clone()
}

#[test]
fn transient_bar_matches_fourier_series() {
    let sections = 16;
    let model = transient_bar_model(sections);
    let options = HeatOptions {
        steady: false,
        dt: 5e-4,
        steps: 200,
        theta: 1.0,
        tol: 1e-11,
        max_iter: 20,
    };
    // alpha = k / (rho c) = 1.
    let result = transient_center(&model, &options);
    assert_close(result.time, 0.1, 1e-15, "final time");
    let center = result.temperatures[4 * (sections / 2)];
    let exact = fourier_bar(0.5, 0.1, 1.0);
    let relative = (center - exact).abs() / exact.abs();
    assert!(
        relative < 0.01,
        "Fourier comparison: T = {center:.6}, exact = {exact:.6}, relative error {relative:.4}"
    );
}

/// Bar with the smooth initial field `sin(pi x)` and zero end temperatures.
///
/// The exact solution is `sin(pi x) exp(-pi^2 t)`, so the initial data is
/// compatible with the boundary conditions and the order of the time
/// integration is not degraded by an initial discontinuity.
fn smooth_bar_model(sections: usize) -> HeatModel {
    let (coords, connectivity) = bar(sections, 1.0);
    let nodes = coords.len();
    let initial = coords.iter().map(|x| (PI * x[0]).sin()).collect();
    let mut bcs = Vec::new();
    for node in 0..4 {
        bcs.push((node, 0.0));
        bcs.push((nodes - 4 + node, 0.0));
    }
    HeatModel {
        etypes: vec![ElementType::C3D8; sections],
        connectivity,
        coords,
        conductivity: vec![1.0],
        density: vec![1.0],
        specific_heat: vec![1.0],
        thickness: vec![1.0],
        bcs,
        loads: HeatLoads::default(),
        initial_temperature: initial,
    }
}

#[test]
fn crank_nicolson_is_more_accurate_than_backward_euler() {
    // 16 elements keep the spatial error well below the theta = 1 time
    // integration error at this increment size.
    let model = smooth_bar_model(16);
    let exact = (PI * 0.5).sin() * (-PI * PI * 0.1).exp();
    let mut options = HeatOptions {
        steady: false,
        dt: 1e-2,
        steps: 10,
        theta: 1.0,
        tol: 1e-11,
        max_iter: 20,
    };
    let be = transient_center(&model, &options).temperatures[32];
    options.theta = 0.5;
    let cn = transient_center(&model, &options).temperatures[32];

    let be_error = (be - exact).abs();
    let cn_error = (cn - exact).abs();
    assert!(
        cn_error < be_error,
        "theta=1/2 (T={cn:.6}, error {cn_error:.3e}) should beat theta=1 (T={be:.6}, error {be_error:.3e})"
    );
    assert!(
        cn_error / exact.abs() < 0.01,
        "theta=1/2 relative error {:.3} exceeds 1%",
        cn_error / exact.abs()
    );
}

// ---------------------------------------------------------------------------
// Capacity and energy balance
// ---------------------------------------------------------------------------

#[test]
fn uniform_nodal_flux_raises_temperature_uniformly() {
    let (coords, conn) = cube();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    // Unit cube, rho = c = 1 => total capacity 1. Total power 1 over 1 s.
    model.loads.nodal_flux = (0..8).map(|node| (node, 1.0 / 8.0)).collect();
    let options = HeatOptions {
        steady: false,
        dt: 0.01,
        steps: 100,
        theta: 1.0,
        tol: 1e-12,
        max_iter: 20,
    };
    let history = solve_transient(&model, &options).expect("transient solve");
    let last = history.last().expect("history");
    for (node, &temperature) in last.temperatures.iter().enumerate() {
        assert_close(
            temperature,
            1.0,
            1e-10,
            &format!("uniform heating node {node}"),
        );
    }
    // The state after n steps is the analytic linear heating.
    let halfway = &history[50];
    assert_close(halfway.temperatures[0], 0.5, 1e-10, "half-time temperature");
}

#[test]
fn adiabatic_transient_conserves_energy() {
    let (coords, connectivity) = bar(4, 1.0);
    let nodes = coords.len();
    let mut initial = Vec::with_capacity(nodes);
    for x in &coords {
        initial.push(100.0 * x[0]);
    }
    let model = HeatModel {
        etypes: vec![ElementType::C3D8; 4],
        connectivity,
        coords,
        conductivity: vec![1.0],
        density: vec![1.0],
        specific_heat: vec![1.0],
        thickness: vec![1.0],
        bcs: Vec::new(),
        loads: HeatLoads::default(),
        initial_temperature: initial.clone(),
    };
    let options = HeatOptions {
        steady: false,
        dt: 0.01,
        steps: 50,
        theta: 1.0,
        tol: 1e-12,
        max_iter: 20,
    };
    let history = solve_transient(&model, &options).expect("transient solve");
    let last = history.last().expect("history");
    // With no boundary conditions the steady conduction operator has the
    // constant mode in its kernel, so the discrete energy (sum of the
    // consistent capacity times T) is conserved; the profile must flatten.
    let initial_mean = initial.iter().sum::<f64>() / nodes as f64;
    let final_mean = last.temperatures.iter().sum::<f64>() / nodes as f64;
    assert_close(final_mean, initial_mean, 1e-10, "mean temperature");
    let spread = last
        .temperatures
        .iter()
        .fold(f64::NEG_INFINITY, |a, &b| a.max(b))
        - last
            .temperatures
            .iter()
            .fold(f64::INFINITY, |a, &b| a.min(b));
    assert!(spread < 5.0, "profile should flatten, spread = {spread}");
}

#[test]
fn uniform_initial_temperature_is_preserved_without_loads() {
    let (coords, conn) = cube();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    model.initial_temperature = vec![5.0; 8];
    let options = HeatOptions {
        steady: false,
        dt: 0.1,
        steps: 10,
        theta: 0.5,
        tol: 1e-12,
        max_iter: 20,
    };
    let history = solve_transient(&model, &options).expect("transient solve");
    for state in &history {
        for &temperature in &state.temperatures {
            assert_close(temperature, 5.0, 1e-12, "uniform temperature");
        }
    }
}

// ---------------------------------------------------------------------------
// Error cases
// ---------------------------------------------------------------------------

fn unit_model() -> HeatModel {
    let (coords, conn) = cube();
    let mut model = single_element_model(ElementType::C3D8);
    model.coords = coords;
    model.connectivity = vec![conn];
    model
}

#[test]
fn incompatible_boundary_conditions_are_rejected() {
    let mut model = unit_model();
    model.bcs = vec![(0, 0.0), (0, 1.0)];
    match solve_steady(&model, &HeatOptions::default()) {
        Err(HeatError::IncompatibleBc { node, .. }) => assert_eq!(node, 0),
        other => panic!("expected IncompatibleBc, got {other:?}"),
    }
}

#[test]
fn pure_neumann_problem_is_singular() {
    let model = unit_model();
    match solve_steady(&model, &HeatOptions::default()) {
        Err(HeatError::Singular { .. }) => {}
        other => panic!("expected Singular, got {other:?}"),
    }
}

#[test]
fn radiation_without_enough_iterations_fails() {
    let model = oneel8ra_model();
    let options = HeatOptions {
        steady: true,
        tol: 1e-12,
        max_iter: 1,
        ..HeatOptions::default()
    };
    match solve_steady(&model, &options) {
        Err(HeatError::NonConverged { iterations, .. }) => assert_eq!(iterations, 1),
        other => panic!("expected NonConverged, got {other:?}"),
    }
}

#[test]
fn unsupported_element_type_is_rejected() {
    let mut model = unit_model();
    model.etypes = vec![ElementType::T3D2];
    model.connectivity = vec![vec![0, 1]];
    match solve_steady(&model, &HeatOptions::default()) {
        Err(HeatError::Thermal { source, .. }) => {
            assert!(matches!(
                source,
                ccx_thermal::ThermalError::Unsupported(ElementType::T3D2)
            ));
        }
        other => panic!("expected a Thermal error, got {other:?}"),
    }
}

#[test]
fn bad_connectivity_length_is_rejected() {
    let mut model = unit_model();
    model.connectivity = vec![vec![0, 1, 2, 3]];
    match solve_steady(&model, &HeatOptions::default()) {
        Err(HeatError::ElementNodes { expected, got, .. }) => {
            assert_eq!((expected, got), (8, 4));
        }
        other => panic!("expected ElementNodes, got {other:?}"),
    }
}

#[test]
fn out_of_range_node_is_rejected() {
    let mut model = unit_model();
    model.bcs = vec![(99, 0.0)];
    match solve_steady(&model, &HeatOptions::default()) {
        Err(HeatError::NodeOutOfRange { node, nodes }) => {
            assert_eq!((node, nodes), (99, 8));
        }
        other => panic!("expected NodeOutOfRange, got {other:?}"),
    }
}

#[test]
fn invalid_transient_options_are_rejected() {
    let model = unit_model();
    let options = HeatOptions {
        steady: false,
        dt: 0.0,
        steps: 1,
        ..HeatOptions::default()
    };
    match solve_transient(&model, &options) {
        Err(HeatError::InvalidOption { name: "dt", .. }) => {}
        other => panic!("expected InvalidOption(dt), got {other:?}"),
    }
    let options = HeatOptions {
        steady: false,
        theta: 1.5,
        ..HeatOptions::default()
    };
    match solve_transient(&model, &options) {
        Err(HeatError::InvalidOption { name: "theta", .. }) => {}
        other => panic!("expected InvalidOption(theta), got {other:?}"),
    }
}
