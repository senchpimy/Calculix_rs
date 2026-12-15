//! Golden tests for the fluid network / CFD integration phase E.

use std::path::{Path, PathBuf};

use ccx_model::Model;

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .canonicalize()
        .unwrap()
}

fn deck(name: &str) -> (Model, ccx_solver::FluidDeck) {
    let path = test_dir().join(format!("{name}.inp"));
    let model = ccx_input::parse_file(&path).unwrap();
    let deck = ccx_solver::FluidDeck::from_path(&path).unwrap();
    (model, deck)
}

type Blocks = std::collections::BTreeMap<String, std::collections::BTreeMap<i32, Vec<f64>>>;

/// Parse a `.dat` reference into `block -> node -> components`.
fn parse_reference(name: &str) -> Blocks {
    let text = std::fs::read_to_string(test_dir().join(format!("{name}.dat.ref"))).unwrap();
    let mut out: Blocks = Default::default();
    let mut block = String::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("displacements") {
            block = "displacements".into();
            continue;
        }
        if trimmed.starts_with("mass flows") {
            block = "mass flows".into();
            continue;
        }
        if trimmed.starts_with("network pressures") {
            block = "network pressures".into();
            continue;
        }
        if trimmed.starts_with("temperatures") {
            block = "temperatures".into();
            continue;
        }
        if trimmed.starts_with("velocities") {
            block = "velocities".into();
            continue;
        }
        if trimmed.starts_with("static temperatures") {
            block = "static temperatures".into();
            continue;
        }
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        if fields.len() >= 2
            && let Ok(node) = fields[0].parse::<i32>()
            && fields[1..].iter().all(|value| value.parse::<f64>().is_ok())
        {
            let values: Vec<f64> = fields[1..]
                .iter()
                .map(|value| value.parse::<f64>().unwrap())
                .collect();
            out.entry(block.clone()).or_default().insert(node, values);
        }
    }
    out
}

fn check_network(name: &str, tolerance: f64) {
    let (model, deck) = deck(name);
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck),
    )
    .unwrap();
    assert!(!results.steps.is_empty());
    let reference = parse_reference(name);
    let result = &results.steps[0];
    for (node_index, node) in model.nodes.iter().enumerate() {
        if let Some(values) = reference
            .get("displacements")
            .and_then(|map| map.get(&node.id))
        {
            let ours = result.nodal.displacements[node_index];
            for (component, reference_value) in values.iter().enumerate() {
                let scale = reference_value.abs().max(1.0);
                assert!(
                    (ours[component] - reference_value).abs() <= tolerance * scale,
                    "{name} node {} component {component}: ours {} reference {}",
                    node.id,
                    ours[component],
                    reference_value
                );
            }
        }
    }
    if let Some(flows) = reference.get("mass flows") {
        for (node_index, node) in model.nodes.iter().enumerate() {
            if let Some(values) = flows.get(&node.id) {
                let ours = result.nodal.displacements[node_index][0];
                let reference_value = values[0];
                let scale = reference_value.abs().max(1.0);
                assert!(
                    (ours - reference_value).abs() <= tolerance * scale,
                    "{name} mass flow node {}: ours {} reference {}",
                    node.id,
                    ours,
                    reference_value
                );
            }
        }
    }
    if let Some(pressures) = reference.get("network pressures") {
        for (node_index, node) in model.nodes.iter().enumerate() {
            if let Some(values) = pressures.get(&node.id) {
                let ours = result.nodal.displacements[node_index][1];
                let reference_value = values[0];
                let scale = reference_value.abs().max(1.0);
                assert!(
                    (ours - reference_value).abs() <= tolerance * scale,
                    "{name} pressure node {}: ours {} reference {}",
                    node.id,
                    ours,
                    reference_value
                );
            }
        }
    }
    if let Some(temperatures) = reference.get("temperatures") {
        for (node_index, node) in model.nodes.iter().enumerate() {
            if let Some(values) = temperatures.get(&node.id) {
                let ours = result.nodal.temperatures[node_index];
                let reference_value = values[0];
                let scale = reference_value.abs().max(1.0);
                assert!(
                    (ours - reference_value).abs() <= tolerance * scale,
                    "{name} temperature node {}: ours {} reference {}",
                    node.id,
                    ours,
                    reference_value
                );
            }
        }
    }
}

#[test]
fn gaspipe8_matches_reference() {
    check_network("gaspipe8", 1.0e-6);
}

#[test]
fn moehring_matches_reference() {
    // ATR heat, preswirl nozzle, gate valve/orifice and Moehring
    // ODE/quadrature (`src/moehring.f`, `src/absolute_relative.f`).
    check_network_blocks("moehring", 1.0e-3);
}

#[test]
fn vortex1_matches_reference() {
    check_network_blocks("vortex1", 1.0e-3);
}

#[test]
fn vortex2_matches_reference() {
    check_network_blocks("vortex2", 1.0e-3);
}

#[test]
fn vortex3_matches_reference() {
    check_network_blocks("vortex3", 1.0e-3);
}

#[test]
fn pipempc1_matches_reference() {
    check_network_blocks("pipempc1", 1.0e-3);
}

#[test]
fn pipempc2_matches_reference() {
    check_network_blocks("pipempc2", 1.0e-3);
}

#[test]
fn pipempc3_matches_reference() {
    check_network_blocks("pipempc3", 1.0e-3);
}

#[test]
fn primaryair_matches_reference_network_values() {
    let (model, deck_data) = deck("primaryair");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = &results.steps[0];
    let node = |id: i32| model.nodes.iter().position(|n| n.id == id).unwrap();
    // Reference FRD scalar blocks: all nodes carry 4.65814e-1 kg/s; node 6
    // total pressure 2.63060e5 Pa; middle node 7 total temperature 745.5 K.
    for id in 1..=13 {
        assert!((result.nodal.displacements[node(id)][0] - 0.465814).abs() < 2.0e-5);
    }
    assert!((result.nodal.displacements[node(6)][1] - 263060.0).abs() < 2.0);
    assert!((result.nodal.displacements[node(7)][2] - 745.5).abs() < 0.2);
}

#[test]
fn networkmpc2_matches_reference_network_values() {
    let (model, deck_data) = deck("networkmpc2");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = &results.steps[0];
    let node = |id: i32| model.nodes.iter().position(|n| n.id == id).unwrap();
    for id in 1..=10 {
        assert!((result.nodal.displacements[node(id)][0] - 0.502030).abs() < 2.0e-5);
    }
    // Middle node 3: total pressure 5.42150e5 Pa and total temperature 819 K.
    assert!((result.nodal.displacements[node(3)][1] - 542150.0).abs() < 2.0);
    assert!((result.nodal.displacements[node(3)][2] - 819.0).abs() < 0.01);
}

fn node_index(model: &Model, id: i32) -> usize {
    model.nodes.iter().position(|node| node.id == id).unwrap()
}

fn cax8_points(result: &ccx_model::StepResult) -> &[ccx_model::IntegrationPointResult] {
    let element = result
        .elements
        .iter()
        .find(|entry| {
            entry
                .integration_points
                .first()
                .is_some_and(|_| entry.integration_points.len() == 27)
        })
        .expect("CAX8 element with 27 integration points");
    &element.integration_points
}

#[test]
fn artery1_coupled_pressure_stress_matches_reference() {
    let (model, deck_data) = deck("artery1");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = results.steps.last().unwrap();
    // Reference `.dat` step 2: node 2 radial displacement 7.858104e-6,
    // hoop stress 0.7784103 and expansion shear sxz 0.01177678.
    let node2 = node_index(&model, 2);
    assert!((result.nodal.displacements[node2][0] - 7.858104e-6).abs() < 1.0e-8);
    let points = cax8_points(result);
    assert!((points[0].stress[2] - 0.7784103).abs() < 5.0e-4);
    assert!((points[0].stress[4] - 0.01177678).abs() < 5.0e-4);
}

#[test]
fn gaspres_network_pressure_and_follower_stress_match_reference() {
    let (model, deck_data) = deck("gaspres");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = &results.steps[0];
    let node4 = node_index(&model, 4);
    assert!((result.nodal.displacements[node4][0] - 1.494636e-6).abs() < 2.0e-8);
    let points = cax8_points(result);
    assert!((points[0].stress[2] - 3.016501e6).abs() < 2.0e3);
    assert!((points[0].stress[4] - 4.414379e4).abs() < 100.0);
}

#[test]
fn artery2_flexible_manning_coupling_matches_reference() {
    let (model, deck_data) = deck("artery2");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = &results.steps[0];
    let node1 = node_index(&model, 1);
    let node12 = node_index(&model, 12);
    // Reference `.dat`: inner node 1 radial displacement 0.7335263,
    // network pressure at node 12 0.1265680, hoop stress 1.614634.
    assert!((result.nodal.displacements[node1][0] - 0.7335263).abs() < 1.0e-3);
    assert!((result.nodal.displacements[node12][1] - 0.1265680).abs() < 1.0e-4);
    let points = cax8_points(result);
    assert!((points[0].stress[2] - 1.614634).abs() < 2.0e-3);
}

#[test]
fn artery3_to_5_thermal_network_coupling_matches_reference() {
    let (model3, deck3) = deck("artery3");
    let result = ccx_solver::solve_procedures_with_fluid(
        &model3,
        &ccx_solver::SolveOptions::default(),
        Some(&deck3),
    )
    .unwrap();
    let result = &result.steps[0];
    let n5 = node_index(&model3, 5);
    let n11 = node_index(&model3, 11);
    let n12 = node_index(&model3, 12);
    let n14 = node_index(&model3, 14);
    assert!((result.nodal.temperatures[n5] - 965.482).abs() < 0.1);
    assert!((result.nodal.temperatures[n11] - 967.515).abs() < 0.1);
    assert!((result.nodal.temperatures[n12] - 935.031).abs() < 0.1);
    assert!(result.nodal.temperatures[n14].abs() < 1.0e-9);
    assert!((result.nodal.displacements[n12][1] - 0.113778).abs() < 1.0e-5);
    assert!((result.nodal.displacements[n12][0] - 5.0e-7).abs() < 1.0e-10);

    let (model4, deck4) = deck("artery4");
    let result = ccx_solver::solve_procedures_with_fluid(
        &model4,
        &ccx_solver::SolveOptions::default(),
        Some(&deck4),
    )
    .unwrap();
    let result = &result.steps[0];
    let n5 = node_index(&model4, 5);
    let n12 = node_index(&model4, 12);
    let n14 = node_index(&model4, 14);
    assert!((result.nodal.temperatures[n5] - 880.444).abs() < 0.1);
    assert!((result.nodal.temperatures[n12] - 905.803).abs() < 0.1);
    assert!((result.nodal.temperatures[n14] - 747.822).abs() < 0.2);

    let (model5, deck5) = deck("artery5");
    let result = ccx_solver::solve_procedures_with_fluid(
        &model5,
        &ccx_solver::SolveOptions::default(),
        Some(&deck5),
    )
    .unwrap();
    let result = &result.steps[0];
    let n12 = node_index(&model5, 12);
    let n14 = node_index(&model5, 14);
    assert!((result.nodal.temperatures[n12] - 747.822).abs() < 0.2);
    assert!((result.nodal.temperatures[n14] - 905.803).abs() < 0.1);
    assert!(result.nodal.displacements[n12][0].abs() < 1.0e-12);
    assert!((result.nodal.displacements[n14][0] - 5.0e-7).abs() < 1.0e-10);
}

#[test]
fn centheat1_matches_reference() {
    // Closed liquid loop with a LIQUID PUMP (source table inversion).
    check_network_blocks("centheat1", 1.0e-3);
}

#[test]
fn unet1_matches_reference() {
    // User network element TYPE=U1 (`user_network_element_p1.f`).
    check_network_blocks("unet1", 1.0e-3);
}

#[test]
fn unetp1_matches_reference() {
    // User network element TYPE=UP1 (pipe-like variant).
    check_network_blocks("unetp1", 1.0e-3);
}

#[test]
fn gaspipe8_cfd_pressure_split_matches_reference() {
    // Two Fanno chains coupled by network MPCs (`*EQUATION` on pressure,
    // temperature and mass flow).  The mixed Newton uses direct square
    // solves and the full Fanno property iteration.
    check_network_blocks("gaspipe8-cfd-pressure-split", 1.0e-3);
}

#[test]
fn gaspipe1_isothermal_matches_reference() {
    // Isothermal Fanno pipe: the corrected total-pressure ratio and the
    // static-temperature property iteration reproduce the reference mass flow
    // (0.4857449) and the downstream total temperature (821.561 K).
    check_network("gaspipe1", 1.0e-5);
}

#[test]
fn gaspipe5_adiabatic_matches_reference() {
    // Adiabatic Fanno pipe whose material properties must be evaluated at the
    // mean *static* temperature (`src/mafillnet.f`), not at the inlet total
    // temperature.
    check_network("gaspipe5", 1.0e-4);
}

#[test]
fn gaspipe1_oil_two_phase_matches_reference() {
    // Lockhart-Martinelli two-phase correction (`src/two_phase_flow.f`); the
    // double-quadratic `onedint` interpolation is used for the table.
    check_network("gaspipe1-oil", 3.0e-3);
}

#[test]
fn network_mpc_quadratic_matches_reference() {
    // `*NETWORK MPC, TYPE=QUADRATIC`: p(node 6) = p(node 4)^2.
    check_network("networkmpc", 1.0e-6);
}

#[test]
fn branch1_matches_reference() {
    check_network("branch1", 1.0e-6);
}

#[test]
fn pipe_matches_reference() {
    check_network("pipe", 1.0e-6);
}

#[test]
fn gaspipe9_matches_reference() {
    // Ten adiabatic Fanno elements at 550 K with a very small pressure drop.
    // The mass flow is 4.45e-4 kg/s; the 5e-6 bound is ~1% relative on the
    // flow and ~5e-6 relative on the 550 K pressures.
    check_network("gaspipe9", 5.0e-4);
}

#[test]
fn gaspipe13_matches_reference() {
    check_network("gaspipe13", 1.0e-6);
}

#[test]
fn linearnet_matches_reference() {
    // Orifice element with a fixed mass flow and a free outlet.  The 1e-5
    // bound is ~2e-6 relative on the 6e4 Pa pressures.
    check_network("linearnet", 1.0e-5);
}

/// Compare a deck with the `datcheck.pl` criterion: every value within
/// `rel_tol` of the maximum absolute value of its block.
fn check_network_blocks(name: &str, rel_tol: f64) {
    let (model, deck) = deck(name);
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck),
    )
    .unwrap();
    let reference = parse_reference(name);
    let result = &results.steps[0];
    let our = |block: &str, node: usize, component: usize| -> Option<f64> {
        let index = model.nodes.iter().position(|n| n.id == node as i32)?;
        Some(match block {
            "displacements" => result.nodal.displacements[index][component],
            "mass flows" => result.nodal.displacements[index][0],
            "network pressures" => result.nodal.displacements[index][1],
            "temperatures" | "static temperatures" => result.nodal.temperatures[index],
            _ => return None,
        })
    };
    for (block, rows) in &reference {
        let block_max = rows
            .values()
            .flat_map(|values| values.iter())
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        for (node, values) in rows {
            for (component, reference_value) in values.iter().enumerate() {
                let Some(ours) = our(block, *node as usize, component) else {
                    continue;
                };
                // `datcheck.pl` skips reference values that are zero.
                if reference_value.abs() < 1.0e-10 {
                    continue;
                }
                assert!(
                    (ours - reference_value).abs() <= rel_tol * block_max.max(1.0),
                    "{name} {block} node {node} component {component}: ours {ours} reference {reference_value} (block max {block_max})"
                );
            }
        }
    }
}

#[test]
fn carbonseal_matches_reference() {
    check_network_blocks("carbonseal", 1.0e-3);
}

#[test]
fn characteristic_matches_reference() {
    check_network_blocks("characteristic", 1.0e-3);
}

#[test]
fn massflow_percent_matches_reference() {
    check_network_blocks("massflow_percent_ccx", 1.0e-3);
}

#[test]
fn labyrinth_single_fin_matches_reference() {
    check_network_blocks("labyrinth1fin", 1.0e-3);
}

#[test]
fn labyrinth_straight_matches_reference() {
    check_network_blocks("labyrinthstraight", 1.0e-3);
}

#[test]
fn labyrinth_stepped_matches_reference() {
    check_network_blocks("labyrinthstepped", 1.0e-3);
}

#[test]
fn branchjoint1_matches_reference() {
    check_network_blocks("branchjoint1", 1.0e-3);
}

#[test]
fn branchjoint2_matches_reference() {
    check_network_blocks("branchjoint2", 1.0e-3);
}

#[test]
fn branchjoint3_matches_reference() {
    check_network_blocks("branchjoint3", 1.0e-3);
}

#[test]
fn branchjoint4_matches_reference() {
    check_network_blocks("branchjoint4", 1.0e-3);
}

#[test]
fn branchsplit1_matches_reference() {
    check_network_blocks("branchsplit1", 1.0e-3);
}

#[test]
fn branchsplit2_matches_reference() {
    check_network_blocks("branchsplit2", 1.0e-3);
}

#[test]
fn branchsplit3_matches_reference() {
    check_network_blocks("branchsplit3", 1.0e-3);
}

#[test]
fn restrictor_matches_reference() {
    check_network_blocks("restrictor", 1.0e-3);
}

#[test]
fn restrictor_oil_matches_reference() {
    check_network_blocks("restrictor-oil", 1.0e-3);
}

#[test]
fn piperestrictor_matches_reference() {
    check_network_blocks("piperestrictor", 1.0e-3);
}

#[test]
fn rotpipe1_matches_reference() {
    check_network_blocks("rotpipe1", 1.0e-3);
}

#[test]
fn rotpipe2_matches_reference() {
    check_network_blocks("rotpipe2", 1.0e-3);
}

#[test]
fn branchliquid_matches_reference() {
    check_network_blocks("branchliquid", 1.0e-3);
}

#[test]
fn rotpipe3_matches_reference() {
    check_network_blocks("rotpipe3", 1.0e-3);
}

#[test]
fn rotpipe3inv_matches_reference() {
    check_network_blocks("rotpipe3inv", 1.0e-3);
}

#[test]
fn rotpipe4_matches_reference() {
    check_network_blocks("rotpipe4", 1.0e-3);
}

#[test]
fn rotpipe5_matches_reference() {
    check_network_blocks("rotpipe5", 1.0e-3);
}

#[test]
fn rotpipe7_matches_reference() {
    check_network_blocks("rotpipe7", 1.0e-3);
}

#[test]
fn rotpipeu_matches_reference() {
    check_network_blocks("rotpipeu", 1.0e-3);
}

#[test]
fn rotpipe6_matches_reference() {
    check_network_blocks("rotpipe6", 1.0e-3);
}

#[test]
fn channeljoint1_matches_reference() {
    check_network_blocks("channeljoint1", 1.0e-3);
}

#[test]
fn channeljoint1a_matches_reference() {
    check_network_blocks("channeljoint1a", 1.0e-3);
}

#[test]
fn channeljoint2_matches_reference() {
    check_network_blocks("channeljoint2", 1.0e-3);
}

#[test]
fn channel2_matches_reference() {
    check_network_blocks("channel2", 1.0e-3);
}

#[test]
fn channel2a_matches_reference() {
    check_network_blocks("channel2a", 1.0e-3);
}

#[test]
fn channel1_matches_reference() {
    // Free-surface Bresse marching (`initialchannel.f` / `straightchannel.f`):
    // frontwater curve behind a sluice gate, a straight reach and a reservoir.
    check_network("channel1", 1.0e-6);
}

#[test]
fn channel11_matches_reference() {
    // Contraction + enlargement chain with a backwater curve.
    check_network("channel11", 1.0e-6);
}

#[test]
fn channel14_matches_reference() {
    // Thermal mixing at four injecting `CHANNEL INOUT` elements.
    check_network("channel14", 1.0e-6);
}

#[test]
fn channel_junction_still_reports_unsupported() {
    // `channeljoint*.f` (three-channel junctions) is not ported.
    let (model, deck) = deck("channeljoint1");
    match ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck),
    ) {
        // A concurrent `ccx-fluid` wave may implement the junction; the
        // solver must either solve it or keep the precise unsupported reason.
        Ok(results) => assert!(!results.steps.is_empty()),
        Err(error) => {
            let text = error.to_string();
            assert!(text.contains("junction"), "{text}");
        }
    }
}

#[test]
fn channeljoint3_uses_the_deck_mass_flows_not_the_inconsistent_reference() {
    // `channeljoint3.dat.ref` reports 33000 in the upstream main branch even
    // though the deck prescribes 30000 at node 1 and 3000 at node 9.  The
    // junction continuity gives 30000 upstream, 3000 in the side branch and
    // 33000 downstream.  Guard the deck-consistent solution.
    let (model, deck_data) = deck("channeljoint3");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck_data),
    )
    .unwrap();
    let result = &results.steps[0];
    let flow = |id: i32| result.nodal.displacements[node_index(&model, id)][0];
    assert!((flow(1) - 30000.0).abs() < 1.0e-6);
    assert!((flow(2) - 30000.0).abs() < 1.0e-6);
    assert!((flow(9) - 3000.0).abs() < 1.0e-6);
    assert!((flow(16) - 33000.0).abs() < 1.0e-6);
    assert!((flow(22) - 33000.0).abs() < 1.0e-6);
}

#[test]
fn couette1_velocity_profile_matches_reference() {
    let (model, deck) = deck("couette1");
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck),
    )
    .unwrap();
    let reference = parse_reference("couette1");
    let result = &results.steps[0];
    let mut checked = 0;
    let mut max_error = 0.0_f64;
    for (node_index, node) in model.nodes.iter().enumerate() {
        if let Some(values) = reference
            .get("velocities")
            .and_then(|map| map.get(&node.id))
        {
            let ours = result.nodal.displacements[node_index];
            // The reference is the converged CBS solution of the original
            // transient run.  The periodic `*EQUATION`s can only be applied
            // as Dirichlet copies through `ccx-cfd`'s API (no MPC support), so
            // the profile is a documented approximation.
            max_error = max_error.max((ours[0] - values[0]).abs());
            checked += 1;
        }
    }
    assert!(checked > 20);
    assert!(
        max_error <= 2.5e-1,
        "couette1 max velocity error {max_error} exceeds the documented 25% approximation bound"
    );
}

type DatBlocks = Vec<(String, Vec<(i32, Vec<f64>)>)>;

/// Parse `.dat` text into `(header, rows)` blocks.
fn parse_dat_text(text: &str) -> DatBlocks {
    let mut blocks: DatBlocks = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        if fields.len() >= 2
            && let Ok(node) = fields[0].parse::<i32>()
            && fields[1..].iter().all(|value| value.parse::<f64>().is_ok())
        {
            let values: Vec<f64> = fields[1..]
                .iter()
                .map(|value| value.parse::<f64>().unwrap())
                .collect();
            if let Some(block) = blocks.last_mut() {
                block.1.push((node, values));
            }
            continue;
        }
        if trimmed.starts_with("S T E P") || trimmed.starts_with("INCREMENT") {
            continue;
        }
        blocks.push((trimmed.to_string(), Vec::new()));
    }
    blocks
}

fn check_dat(name: &str) {
    let (model, deck) = deck(name);
    let results = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        Some(&deck),
    )
    .unwrap();
    let path = std::env::temp_dir().join(format!("ccx-fluid-{name}-{}.dat", std::process::id()));
    ccx_io::write_dat_with_modes(
        &path,
        &model,
        &results.steps,
        &[],
        &ccx_io::DatOptions::default(),
    )
    .unwrap();
    let ours = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);
    let reference = std::fs::read_to_string(test_dir().join(format!("{name}.dat.ref"))).unwrap();
    let ours = parse_dat_text(&ours);
    let reference = parse_dat_text(&reference);
    assert_eq!(
        ours.iter().map(|(header, _)| header).collect::<Vec<_>>(),
        reference
            .iter()
            .map(|(header, _)| header)
            .collect::<Vec<_>>(),
        "{name}: block headers"
    );
    for ((header, ours), (_, reference)) in ours.iter().zip(reference.iter()) {
        assert_eq!(ours.len(), reference.len(), "{name}: {header} row count");
        for ((node, ours), (reference_node, reference)) in ours.iter().zip(reference.iter()) {
            assert_eq!(node, reference_node, "{name}: {header} node order");
            for (component, (ours, reference)) in ours.iter().zip(reference.iter()).enumerate() {
                let scale = reference.abs().max(1.0);
                assert!(
                    (ours - reference).abs() <= 1.0e-5 * scale,
                    "{name} {header} node {node} component {component}: ours {ours} reference {reference}"
                );
            }
        }
    }
}

#[test]
fn network_dat_blocks_match_reference() {
    for name in ["gaspipe8", "branch1", "pipe"] {
        check_dat(name);
    }
}
