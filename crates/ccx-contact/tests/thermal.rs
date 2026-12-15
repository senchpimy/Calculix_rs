//! Integration tests of the thermal contact: gap conductance, energy
//! conservation and friction heating (`*GAP CONDUCTANCE`,
//! `*GAP HEAT GENERATION`).

use ccx_contact::{
    ContactError, ContactState, FaceContactOptions, FaceContactPair, FrictionHeatingOptions,
    MasterSurface, ThermalContactOptions, evaluate_face_to_face_deformed, evaluate_thermal,
    friction_heating_flux, friction_heating_flux_with,
};
use ccx_model::FaceLabel;

fn grid(nx: usize, ny: usize, x0: f64, x1: f64, y0: f64, y1: f64, z: f64) -> Vec<[f64; 3]> {
    let mut out = Vec::with_capacity((nx + 1) * (ny + 1));
    for iy in 0..=ny {
        for ix in 0..=nx {
            let x = x0 + (x1 - x0) * ix as f64 / nx as f64;
            let y = y0 + (y1 - y0) * iy as f64 / ny as f64;
            out.push([x, y, z]);
        }
    }
    out
}

fn grid_faces(nx: usize, ny: usize) -> Vec<(Vec<usize>, FaceLabel)> {
    let mut faces = Vec::new();
    for iy in 0..ny {
        for ix in 0..nx {
            let n = |ix: usize, iy: usize| iy * (nx + 1) + ix;
            faces.push((
                vec![n(ix, iy), n(ix + 1, iy), n(ix + 1, iy + 1), n(ix, iy + 1)],
                FaceLabel::S(1),
            ));
        }
    }
    faces
}

fn surface(nodes: Vec<usize>, faces: Vec<(Vec<usize>, FaceLabel)>) -> MasterSurface {
    MasterSurface { nodes, faces }
}

/// Master block `[-0.5,1.5]^2` at `z = 0` (4x4 quads) and a slave quad
/// `[0,1]^2` at `z = -gap`.
fn flat_block(gap: f64, friction: Option<f64>) -> (FaceContactPair, Vec<[f64; 3]>) {
    let mut coords = grid(4, 4, -0.5, 1.5, -0.5, 1.5, 0.0);
    let base = coords.len();
    for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
        coords.push([x, y, -gap]);
    }
    let slave_nodes = (base..base + 4).collect();
    let slave = surface(
        slave_nodes,
        vec![(vec![base, base + 1, base + 2, base + 3], FaceLabel::S(1))],
    );
    let master = surface((0..25).collect(), grid_faces(4, 4));
    (
        FaceContactPair {
            slave,
            master,
            friction,
        },
        coords,
    )
}

fn zero_u(n: usize) -> Vec<[f64; 3]> {
    vec![[0.0; 3]; n]
}

fn mechanical(kn: f64, kt: f64) -> FaceContactOptions {
    FaceContactOptions {
        normal_penalty: kn,
        tangential_penalty: kt,
        ..Default::default()
    }
}

fn thermal(conductance: f64) -> ThermalContactOptions {
    ThermalContactOptions {
        conductance,
        gap_conductance: None,
        friction_heating: false,
        table: Vec::new(),
    }
}

// ---------------------------------------------------------------------------
// Gap conductance
// ---------------------------------------------------------------------------

#[test]
fn conductance_conserves_energy_with_non_uniform_temperatures() {
    let (pair, coords) = flat_block(0.01, None);
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    // Linear temperature field on both surfaces, different gradients.
    let mut temperatures = vec![0.0; coords.len()];
    for (i, p) in coords.iter().enumerate() {
        temperatures[i] = if pair.slave.nodes.contains(&i) {
            420.0 + 15.0 * p[0] - 5.0 * p[1]
        } else {
            300.0 + 20.0 * p[0] + 10.0 * p[1]
        };
    }
    let h = 100.0;
    let options = thermal(h);
    let blocks = evaluate_thermal(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 4);

    let mut total = 0.0;
    let mut slave_flux = 0.0;
    let mut master_flux = 0.0;
    let mut dtemps = Vec::new();
    for b in &blocks {
        let block_sum: f64 = b.flux.iter().map(|(_, q)| *q).sum();
        assert!(block_sum.abs() < 1e-10, "block flux sum {block_sum}");
        let q = b.conductance * b.temperature_difference;
        assert!((b.conductance - h * 0.25).abs() < 1e-12);
        let mut s = 0.0;
        let mut m = 0.0;
        for &(node, flux) in &b.flux {
            total += flux;
            if pair.slave.nodes.contains(&node) {
                s += flux;
            } else {
                m += flux;
            }
        }
        // Hot slave, cold master: the slave loses heat (`+q`, q < 0), the
        // master gains it (`-q`).
        assert!((s - q).abs() < 1e-10, "slave flux {s} vs {q}");
        assert!((m + q).abs() < 1e-10, "master flux {m} vs {q}");
        slave_flux += s;
        master_flux += m;
        dtemps.push(b.temperature_difference);
    }
    assert!(total.abs() < 1e-9, "global energy not conserved: {total}");
    assert!((slave_flux + master_flux).abs() < 1e-9);
    // Non-uniform field: the four Gauss points see different dtemps.
    let (min, max) = dtemps
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(v), hi.max(v))
        });
    assert!(max - min > 10.0, "dtemps = {dtemps:?}");

    // Total exchanged power equals sum h*A*dtemp.
    let expected: f64 = blocks
        .iter()
        .map(|b| b.conductance * b.temperature_difference)
        .sum();
    assert!((master_flux + expected).abs() < 1e-9);
}

#[test]
fn uniform_temperature_gives_zero_flux() {
    let (pair, coords) = flat_block(0.01, None);
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let temperatures = vec![350.0; coords.len()];
    let blocks = evaluate_thermal(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &mut state,
        &thermal(100.0),
    )
    .unwrap();
    assert_eq!(blocks.len(), 4);
    for b in &blocks {
        assert!(b.temperature_difference.abs() < 1e-12);
        for &(_, q) in &b.flux {
            assert!(q.abs() < 1e-10);
        }
    }
}

#[test]
fn open_gap_conductance_is_opt_in() {
    let (pair, coords) = flat_block(-0.01, None); // clearance 0.01
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let mut temperatures = vec![300.0; coords.len()];
    for &node in &pair.slave.nodes {
        temperatures[node] = 400.0;
    }
    // Default: no contact spring, no conductance.
    let blocks = evaluate_thermal(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &mut state,
        &thermal(100.0),
    )
    .unwrap();
    assert!(blocks.is_empty());
    // Open-gap conductance (documented extension).
    let options = ThermalContactOptions {
        conductance: 100.0,
        gap_conductance: Some(50.0),
        friction_heating: false,
        table: Vec::new(),
    };
    let blocks = evaluate_thermal(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &mut state,
        &options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 4);
    let mut total = 0.0;
    for b in &blocks {
        assert!((b.conductance - 50.0 * 0.25).abs() < 1e-12);
        total += b.flux.iter().map(|(_, q)| *q).sum::<f64>();
    }
    assert!(total.abs() < 1e-10);
}

// ---------------------------------------------------------------------------
// Friction heating
// ---------------------------------------------------------------------------

#[test]
fn friction_heating_equals_mu_p_v() {
    let knob = 1.0e4;
    let kt = 1.0e5;
    let h = 0.01;
    let mu = 0.4;
    let (pair, coords) = flat_block(h, Some(mu));
    let mechanical_options = mechanical(knob, kt);
    let mut u = zero_u(coords.len());
    for &node in &pair.slave.nodes {
        u[node][0] = 0.05; // enter the slip branch
    }
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let blocks = evaluate_face_to_face_deformed(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &mechanical_options,
    )
    .unwrap();
    assert_eq!(blocks.len(), 4);
    let normal_force: f64 = blocks.iter().map(|b| b.pressure).sum();
    assert!((normal_force - knob * h).abs() < 1e-9);
    assert!(state.pairs[0].iter().any(|s| s.slip[0].abs() > 0.0));

    let v = 2.0_f64;
    for entry in &mut state.pairs[0] {
        entry.tangential_velocity = [v, 0.0, 0.0];
    }
    let options = ThermalContactOptions {
        conductance: 0.0,
        gap_conductance: None,
        friction_heating: true,
        table: Vec::new(),
    };
    let power =
        friction_heating_flux(std::slice::from_ref(&pair), &coords, &u, &state, &options).unwrap();
    let total: f64 = power.iter().map(|(_, q)| *q).sum();
    let expected = mu * normal_force * v;
    assert!(
        (total - expected).abs() < 1e-9,
        "q = {total}, expected {expected}"
    );
    assert!(total > 0.0);
    // Every node receiving power does so once, sorted.
    let mut sorted = power.clone();
    sorted.sort_unstable_by_key(|(n, _)| *n);
    assert_eq!(power, sorted);

    // eta = 0.9, f = 0.3: 30 % to the slave, 70 % to the master.
    let heating = FrictionHeatingOptions {
        heat_conversion: 0.9,
        slave_fraction: 0.3,
        relative_velocity: None,
        friction: None,
    };
    let split = friction_heating_flux_with(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &state,
        &options,
        &heating,
    )
    .unwrap();
    let total_split: f64 = split.iter().map(|(_, q)| *q).sum();
    assert!((total_split - 0.9 * expected).abs() < 1e-9);
    let slave: f64 = split
        .iter()
        .filter(|(n, _)| pair.slave.nodes.contains(n))
        .map(|(_, q)| *q)
        .sum();
    let master: f64 = split
        .iter()
        .filter(|(n, _)| !pair.slave.nodes.contains(n))
        .map(|(_, q)| *q)
        .sum();
    assert!((slave - 0.3 * total_split).abs() < 1e-9);
    assert!((master - 0.7 * total_split).abs() < 1e-9);

    // A user-prescribed velocity replaces the state velocity; a purely
    // normal velocity generates no heat.
    let heating = FrictionHeatingOptions {
        relative_velocity: Some([0.0, 0.0, v]),
        ..Default::default()
    };
    let normal_only = friction_heating_flux_with(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &state,
        &options,
        &heating,
    )
    .unwrap();
    assert!(normal_only.is_empty());
    let heating = FrictionHeatingOptions {
        relative_velocity: Some([0.0, v, 0.0]),
        ..Default::default()
    };
    let lateral = friction_heating_flux_with(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &state,
        &options,
        &heating,
    )
    .unwrap();
    let lateral_total: f64 = lateral.iter().map(|(_, q)| *q).sum();
    assert!((lateral_total - expected).abs() < 1e-9);

    // No heating when the switch is off or before any slip.
    let off = ThermalContactOptions {
        friction_heating: false,
        ..options.clone()
    };
    assert!(
        friction_heating_flux(std::slice::from_ref(&pair), &coords, &u, &state, &off)
            .unwrap()
            .is_empty()
    );
    let mut fresh = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    for entry in &mut fresh.pairs[0] {
        entry.pressure = 25.0;
        entry.tangential_velocity = [v, 0.0, 0.0];
    }
    assert!(
        friction_heating_flux(std::slice::from_ref(&pair), &coords, &u, &fresh, &options)
            .unwrap()
            .is_empty(),
        "stick (no slip history) must not heat"
    );
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn thermal_error_cases() {
    let (pair, coords) = flat_block(0.01, Some(0.3));
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    let temperatures = vec![300.0; coords.len()];
    let bad = vec![f64::NAN; coords.len()];
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &bad,
            &mut state,
            &thermal(1.0)
        ),
        Err(ContactError::NonFiniteTemperature { .. })
    ));
    let short = vec![300.0; 4];
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &short,
            &mut state,
            &thermal(1.0)
        ),
        Err(ContactError::TemperatureOutOfRange { .. })
    ));
    let mut bad_state = ContactState::default();
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &temperatures,
            &mut bad_state,
            &thermal(1.0)
        ),
        Err(ContactError::StateMismatch { .. })
    ));
    let negative = ThermalContactOptions {
        conductance: -1.0,
        gap_conductance: None,
        friction_heating: false,
        table: Vec::new(),
    };
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &temperatures,
            &mut state,
            &negative
        ),
        Err(ContactError::InvalidConductance(_))
    ));
    let bad_gap = ThermalContactOptions {
        conductance: 1.0,
        gap_conductance: Some(f64::NAN),
        friction_heating: false,
        table: Vec::new(),
    };
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &temperatures,
            &mut state,
            &bad_gap
        ),
        Err(ContactError::InvalidConductance(_))
    ));
    let short_u = vec![[0.0; 3]; 2];
    assert!(matches!(
        evaluate_thermal(
            std::slice::from_ref(&pair),
            &coords,
            &short_u,
            &temperatures,
            &mut state,
            &thermal(1.0)
        ),
        Err(ContactError::SizeMismatch { .. })
    ));

    let on = ThermalContactOptions {
        conductance: 0.0,
        gap_conductance: None,
        friction_heating: true,
        table: Vec::new(),
    };
    let bad_eta = FrictionHeatingOptions {
        heat_conversion: 1.5,
        ..Default::default()
    };
    assert!(matches!(
        friction_heating_flux_with(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &state,
            &on,
            &bad_eta
        ),
        Err(ContactError::InvalidHeatConversion(_))
    ));
    let bad_fraction = FrictionHeatingOptions {
        slave_fraction: -0.1,
        ..Default::default()
    };
    assert!(matches!(
        friction_heating_flux_with(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &state,
            &on,
            &bad_fraction
        ),
        Err(ContactError::InvalidSurfaceFraction(_))
    ));
    let bad_velocity = FrictionHeatingOptions {
        relative_velocity: Some([f64::INFINITY, 0.0, 0.0]),
        ..Default::default()
    };
    assert!(matches!(
        friction_heating_flux_with(
            std::slice::from_ref(&pair),
            &coords,
            &u,
            &state,
            &on,
            &bad_velocity
        ),
        Err(ContactError::NonFinite { .. })
    ));
}

// ---------------------------------------------------------------------------
// `*GAP CONDUCTANCE` table (`gapconductances.f`)
// ---------------------------------------------------------------------------

#[test]
fn gap_conductance_table_interpolates_pressure_and_temperature() {
    // Two temperatures (20, 100), two pressures (0, 100) each:
    // h = 10 + 0.1 p at 20 degrees, h = 40 + 0.4 p at 100 degrees.
    let table = vec![
        (10.0, 0.0, 20.0),
        (20.0, 100.0, 20.0),
        (40.0, 0.0, 100.0),
        (80.0, 100.0, 100.0),
    ];
    // Pressure interpolation, single temperature.
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 50.0, 20.0).unwrap() - 15.0).abs()
            < 1e-12
    );
    // Temperature interpolation between the two curves.
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 50.0, 60.0).unwrap() - 37.5).abs()
            < 1e-12
    );
    // Clamping outside the tabulated pressure range.
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, -5.0, 20.0).unwrap() - 10.0).abs()
            < 1e-12
    );
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 500.0, 100.0).unwrap() - 80.0).abs()
            < 1e-12
    );
    // Clamping outside the temperature range.
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 50.0, 0.0).unwrap() - 15.0).abs() < 1e-12
    );
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 50.0, 200.0).unwrap() - 60.0).abs()
            < 1e-12
    );
    assert!(ccx_contact::interpolate_gap_conductance(&[], 0.0, 0.0).is_none());
}

#[test]
fn gap_conductance_table_merges_pressure_grids_like_plmix() {
    // `ccx-thermal`'s `temperature_interpolation_merges_different_pressure_grids`:
    // T = 0:   p = [0, 100]   -> h = [10, 20]
    // T = 100: p = [50, 150]  -> h = [100, 200]
    // Intersection [50, 100], merged abscissae {50, 100}.
    let table = vec![
        (10.0, 0.0, 0.0),
        (20.0, 100.0, 0.0),
        (100.0, 50.0, 100.0),
        (200.0, 150.0, 100.0),
    ];
    let eval = |p, t| ccx_contact::interpolate_gap_conductance(&table, p, t).unwrap();
    assert!((eval(50.0, 50.0) - 57.5).abs() < 1e-12);
    assert!((eval(100.0, 50.0) - 85.0).abs() < 1e-12);
    assert!((eval(75.0, 50.0) - 71.25).abs() < 1e-12);
    // Outside the merged pressure domain `ident` clamps to its endpoints
    // (not to the original curves outside the intersection).
    assert!((eval(0.0, 50.0) - 57.5).abs() < 1e-12);
    assert!((eval(500.0, 50.0) - 85.0).abs() < 1e-12);
    // At a table temperature the ratio is zero (`ident2` picks that set).
    assert!((eval(0.0, 100.0) - 100.0).abs() < 1e-12);
    assert!((eval(50.0, 0.0) - 15.0).abs() < 1e-12);
}

#[test]
fn gap_conductance_table_disjoint_pressure_domains() {
    let table = vec![
        (10.0, 0.0, 0.0),
        (20.0, 10.0, 0.0),
        (30.0, 20.0, 100.0),
        (40.0, 30.0, 100.0),
    ];
    assert!(
        (ccx_contact::interpolate_gap_conductance(&table, 5.0, 0.0).unwrap() - 15.0).abs() < 1e-12
    );
    assert!(ccx_contact::interpolate_gap_conductance(&table, 5.0, 50.0).is_none());
    assert!(ccx_contact::try_interpolate_gap_conductance(&table, 5.0, 50.0).is_err());
}

#[test]
fn gap_conductance_table_sorts_pressure_within_each_temperature_set() {
    // Pressure rows given out of order in each temperature block are sorted
    // before `ident` (and a new temperature starts a new set in
    // `gapconductances.f`).
    let table = vec![
        (10.0, 100.0, 0.0),
        (20.0, 0.0, 0.0),
        (40.0, 50.0, 50.0),
        (30.0, 0.0, 50.0),
    ];
    let eval = |p, t| ccx_contact::interpolate_gap_conductance(&table, p, t).unwrap();
    assert!((eval(50.0, 0.0) - 15.0).abs() < 1e-12);
    assert!((eval(25.0, 50.0) - 35.0).abs() < 1e-12);
    assert!((eval(25.0, 25.0) - 26.25).abs() < 1e-12);
    assert!((eval(-1.0, 0.0) - 20.0).abs() < 1e-12);
    assert!((eval(1.0e6, 50.0) - 40.0).abs() < 1e-12);
    assert!(ccx_contact::try_interpolate_gap_conductance(&table, f64::NAN, 0.0).is_err());
}

#[test]
fn thermal_contact_uses_the_table_at_the_point_pressure() {
    // Mechanical evaluation first, so that the point pressure/area are
    // available through `ContactState::points`.
    let (pair, coords) = flat_block(0.01, None);
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    evaluate_face_to_face_deformed(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &mut state,
        &mechanical(1.0e4, 1.0e4),
    )
    .unwrap();
    let mut temperatures = vec![0.0; coords.len()];
    for (i, _) in coords.iter().enumerate() {
        temperatures[i] = if pair.slave.nodes.contains(&i) {
            400.0
        } else {
            300.0
        };
    }
    let table = vec![
        (0.0, 0.0, 100.0),
        (100.0, 100.0, 100.0),
        (0.0, 0.0, 500.0),
        (1000.0, 100.0, 500.0),
    ];
    let mut options = thermal(0.0);
    options.table = table;
    let blocks = evaluate_thermal(
        std::slice::from_ref(&pair),
        &coords,
        &u,
        &temperatures,
        &mut state,
        &options,
    )
    .unwrap();
    assert!(!blocks.is_empty());
    // Mean temperature ~350 K, pressure ~100 (K=1e4, gap=0.01), table gives
    // h = 50 + 0.5*p at 350 K = 100 at p=100 -> conductance > 0 and the flux
    // is positive (heat flows from the hot slave to the cold master).
    assert!(blocks.iter().all(|b| b.conductance > 0.0));
    assert!(blocks.iter().all(|b| b.heat_flow < 0.0));
    let total: f64 = blocks.iter().map(|b| b.heat_flow).sum();
    assert!(total < 0.0);
}

#[test]
fn friction_heating_uses_the_per_point_pressure() {
    // Ten points of a `Quad4` face; only the point states carry pressure.
    let (pair, coords) = flat_block(0.01, Some(0.3));
    let u = zero_u(coords.len());
    let mut state = ContactState::new_for_face_pairs(std::slice::from_ref(&pair));
    for point in &mut state.points[0][0] {
        point.pressure = 0.0;
        point.area = 0.0;
        point.slip = [0.0; 3];
    }
    // A stale per-node pressure must not produce heat when the point states
    // are known and zero.
    for node in &mut state.pairs[0] {
        node.pressure = 100.0;
        node.slip = [1.0, 0.0, 0.0];
        node.tangential_velocity = [1.0, 0.0, 0.0];
    }
    let options = ThermalContactOptions {
        friction_heating: true,
        ..thermal(0.0)
    };
    let power =
        friction_heating_flux(std::slice::from_ref(&pair), &coords, &u, &state, &options).unwrap();
    assert!(power.is_empty());
}
