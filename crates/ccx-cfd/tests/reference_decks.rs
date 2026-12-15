//! Reference-deck velocity/stress checks (`cou2d`, `slant`).
//!
//! Both decks are plane channels written with one layer of `F3D8` elements
//! (`z = 0` and `z = 0.1`), a **prescribed linear inlet** (`u = y`), a moving
//! upper plate, a bottom no-slip wall and a whole-plane pressure outlet
//! (`p = 1`).  The analytical solution printed in `test/cou2d.dat.ref` and
//! `test/slant.dat.ref` is the linear Couette profile `u = y`, `v = 0`,
//! `p = 1`, `T = y(1-y)/2 + ...`.
//!
//! The source (`src/compfluidfem.c`) solves the pressure **increment** with a
//! homogeneous pressure-Dirichlet update (`src/applybounp.f`).  This port does
//! the same (`solver::step`, equation (97) of `doc/CalculiX.tex`).  The
//! interior converges to the reference profile; the last element before the
//! pressure outlet still carries a small odd-even correction in the normal
//! velocity (the whole outlet plane is pressure-Dirichlet while its velocity
//! is free).  The tests therefore compare the **interior** nodes against the
//! `.dat.ref` values and separately assert global mass conservation.

use ccx_cfd::{
    CfdBc, CfdMesh, CfdOptions, CfdProperties, CfdResult, CfdSetup, net_outflow,
    solve_steady_advanced,
};
use ccx_model::ElementType;

// ---------------------------------------------------------------------------
// Deck reader (nodes, elements, sets and *BOUNDARY)
// ---------------------------------------------------------------------------

struct Deck {
    coords: Vec<[f64; 3]>,
    connectivity: Vec<Vec<usize>>,
    bcs: Vec<CfdBc>,
}

fn parse_deck(text: &str) -> Deck {
    let mut coords: Vec<(usize, [f64; 3])> = Vec::new();
    let mut elements: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut sets: Vec<(String, Vec<usize>)> = Vec::new();
    let mut raw_bcs: Vec<(String, usize, usize, f64)> = Vec::new();
    let mut block = String::new();
    let mut set_name = String::new();
    let mut node_set_name = String::new();
    let mut set_nodes: Vec<usize> = Vec::new();
    let flush_set =
        |sets: &mut Vec<(String, Vec<usize>)>, name: &mut String, nodes: &mut Vec<usize>| {
            if !name.is_empty() {
                sets.push((std::mem::take(name), std::mem::take(nodes)));
            }
        };
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if trimmed.starts_with('*') {
            flush_set(&mut sets, &mut set_name, &mut set_nodes);
            let mut words = trimmed.split(',');
            block = words.next().unwrap_or("").trim().to_ascii_uppercase();
            if block == "*NSET" {
                for word in words {
                    if let Some(value) = word.trim().strip_prefix("NSET=") {
                        set_name = value.to_ascii_uppercase();
                    }
                }
            } else if block == "*NODE" {
                // `*NODE, NSET=Nall` is an implicit set containing every node.
                for word in words {
                    if let Some(value) = word.trim().strip_prefix("NSET=") {
                        node_set_name = value.to_ascii_uppercase();
                    }
                }
            }
            continue;
        }
        if block == "*NODE" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if fields.len() >= 4
                && let (Ok(id), Ok(x), Ok(y), Ok(z)) = (
                    fields[0].parse::<usize>(),
                    fields[1].parse::<f64>(),
                    fields[2].parse::<f64>(),
                    fields[3].parse::<f64>(),
                )
            {
                coords.push((id, [x, y, z]));
            }
        } else if block == "*ELEMENT" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if let Ok(id) = fields[0].parse::<usize>() {
                let nodes = fields[1..]
                    .iter()
                    .filter_map(|field| field.parse::<usize>().ok())
                    .map(|node| node - 1)
                    .collect();
                elements.push((id, nodes));
            }
        } else if block == "*NSET" {
            for field in trimmed.split(',') {
                if let Ok(node) = field.trim().parse::<usize>() {
                    set_nodes.push(node - 1);
                }
            }
        } else if block == "*BOUNDARY" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if fields.len() >= 4
                && let (Ok(first), Ok(last), Ok(value)) = (
                    fields[1].parse::<usize>(),
                    fields[2].parse::<usize>(),
                    fields[3].parse::<f64>(),
                )
            {
                raw_bcs.push((fields[0].to_ascii_uppercase(), first, last, value));
            } else if fields.len() >= 3
                && let (Ok(first), Ok(value)) =
                    (fields[1].parse::<usize>(), fields[2].parse::<f64>())
            {
                raw_bcs.push((fields[0].to_ascii_uppercase(), first, first, value));
            }
        }
    }
    flush_set(&mut sets, &mut set_name, &mut set_nodes);
    if !node_set_name.is_empty() {
        sets.push((node_set_name, (0..coords.len()).collect()));
    }
    coords.sort_by_key(|(id, _)| *id);
    elements.sort_by_key(|(id, _)| *id);
    let coords: Vec<[f64; 3]> = coords.into_iter().map(|(_, c)| c).collect();
    let mut bcs: Vec<CfdBc> = Vec::new();
    for (target, first, last, value) in raw_bcs {
        let nodes = if let Ok(node) = target.parse::<usize>() {
            vec![node - 1]
        } else {
            sets.iter()
                .find(|(name, _)| *name == target)
                .map(|(_, nodes)| nodes.clone())
                .unwrap_or_default()
        };
        if nodes.is_empty() {
            continue;
        }
        for dof in first..=last {
            match dof {
                1..=3 => push_component(&mut bcs, &nodes, dof - 1, value),
                8 => push_pressure(&mut bcs, &nodes, value),
                11 => push_temperature(&mut bcs, &nodes, value),
                _ => {}
            }
        }
    }
    Deck {
        coords,
        connectivity: elements.into_iter().map(|(_, nodes)| nodes).collect(),
        bcs,
    }
}

fn push_component(bcs: &mut Vec<CfdBc>, nodes: &[usize], component: usize, value: f64) {
    if let Some(CfdBc::VelocityComponent { nodes: existing, .. }) = bcs
        .iter_mut()
        .find(|bc| matches!(bc, CfdBc::VelocityComponent { component: c, value: v, .. } if *c == component && *v == value))
    {
        existing.extend_from_slice(nodes);
    } else {
        bcs.push(CfdBc::VelocityComponent {
            nodes: nodes.to_vec(),
            component,
            value,
        });
    }
}

fn push_pressure(bcs: &mut Vec<CfdBc>, nodes: &[usize], value: f64) {
    if let Some(CfdBc::Pressure {
        nodes: existing, ..
    }) = bcs
        .iter_mut()
        .find(|bc| matches!(bc, CfdBc::Pressure { value: v, .. } if *v == value))
    {
        existing.extend_from_slice(nodes);
    } else {
        bcs.push(CfdBc::Pressure {
            nodes: nodes.to_vec(),
            value,
        });
    }
}

fn push_temperature(bcs: &mut Vec<CfdBc>, nodes: &[usize], value: f64) {
    if let Some(CfdBc::Temperature {
        nodes: existing, ..
    }) = bcs
        .iter_mut()
        .find(|bc| matches!(bc, CfdBc::Temperature { value: v, .. } if *v == value))
    {
        existing.extend_from_slice(nodes);
    } else {
        bcs.push(CfdBc::Temperature {
            nodes: nodes.to_vec(),
            value,
        });
    }
}

// ---------------------------------------------------------------------------
// .dat.ref reader
// ---------------------------------------------------------------------------

#[derive(Default)]
struct Reference {
    velocities: Vec<[f64; 3]>,
    pressures: Vec<f64>,
    temperatures: Vec<f64>,
}

fn parse_reference(text: &str) -> Reference {
    let mut out = Reference::default();
    let mut mode = 0u8;
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.contains("velocities") {
            mode = 1;
            continue;
        }
        if trimmed.contains("static pressures") {
            mode = 2;
            continue;
        }
        if trimmed.contains("static temperatures") {
            mode = 3;
            continue;
        }
        if trimmed.contains("viscous stresses") {
            mode = 0;
            continue;
        }
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        match mode {
            1 if fields.len() >= 4 => {
                if let (Ok(_), Ok(x), Ok(y), Ok(z)) = (
                    fields[0].parse::<usize>(),
                    fields[1].parse::<f64>(),
                    fields[2].parse::<f64>(),
                    fields[3].parse::<f64>(),
                ) {
                    out.velocities.push([x, y, z]);
                }
            }
            2 if fields.len() >= 2 => {
                if let (Ok(_), Ok(p)) = (fields[0].parse::<usize>(), fields[1].parse::<f64>()) {
                    out.pressures.push(p);
                }
            }
            3 if fields.len() >= 2 => {
                if let (Ok(_), Ok(t)) = (fields[0].parse::<usize>(), fields[1].parse::<f64>()) {
                    out.temperatures.push(t);
                }
            }
            _ => {}
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

fn options() -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    }
}

fn solve(deck: &Deck) -> CfdResult {
    solve_with_constraints(deck, &[])
}

fn solve_with_constraints(deck: &Deck, constraints: &[ccx_cfd::CfdConstraint]) -> CfdResult {
    let ne = deck.connectivity.len();
    let mesh = CfdMesh {
        etypes: vec![ElementType::F3D8; ne],
        connectivity: deck.connectivity.clone(),
        coords: deck.coords.clone(),
        thickness: Vec::new(),
    };
    // The velocity/SVF checks do not need the energy equation; leaving the
    // thermal data out also keeps the tests fast.
    let setup = CfdSetup {
        constraints,
        ..CfdSetup::default()
    };
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    solve_steady_advanced(&mesh, &props, &deck.bcs, &options(), &setup).unwrap()
}

/// Solve the same deck with the energy equation enabled.  `cou2d`/`slant`
/// use `*FLUID CONSTANTS 1,1` and `*CONDUCTIVITY 1`.
fn solve_thermal(deck: &Deck) -> CfdResult {
    let ne = deck.connectivity.len();
    let mesh = CfdMesh {
        etypes: vec![ElementType::F3D8; ne],
        connectivity: deck.connectivity.clone(),
        coords: deck.coords.clone(),
        thickness: Vec::new(),
    };
    let setup = CfdSetup {
        thermal: Some(ccx_cfd::CfdThermal {
            conductivity: 1.0,
            specific_heat: 1.0,
            reference_temperature: 0.0,
        }),
        ..CfdSetup::default()
    };
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    solve_steady_advanced(&mesh, &props, &deck.bcs, &options(), &setup).unwrap()
}

/// Maximum velocity difference over the whole domain, and the maximum
/// transverse velocity on the pressure outlet plane (`x = max`).
fn outlet_and_global_error(deck: &Deck, result: &CfdResult, reference: &Reference) -> (f64, f64) {
    let max_x = deck
        .coords
        .iter()
        .map(|c| c[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let mut global = 0.0_f64;
    let mut outlet_v = 0.0_f64;
    for (node, coord) in deck.coords.iter().enumerate() {
        for (a, b) in result.velocities[node]
            .iter()
            .zip(&reference.velocities[node])
        {
            global = global.max((a - b).abs());
        }
        if (coord[0] - max_x).abs() < 1e-12 {
            outlet_v = outlet_v.max(result.velocities[node][1].abs());
        }
    }
    (global, outlet_v)
}

fn max_pressure_error(result: &CfdResult, reference: &Reference) -> f64 {
    result
        .pressures
        .iter()
        .zip(&reference.pressures)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0_f64, f64::max)
}

fn interior_error(
    deck: &Deck,
    result: &CfdResult,
    reference: &Reference,
    margin: f64,
) -> (f64, f64) {
    let max_x = deck
        .coords
        .iter()
        .map(|c| c[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let (mut du, mut dv) = (0.0_f64, 0.0_f64);
    for (node, coord) in deck.coords.iter().enumerate() {
        if coord[0] > max_x - margin {
            continue;
        }
        let reference = reference.velocities[node];
        du = du.max((result.velocities[node][0] - reference[0]).abs());
        dv = dv.max((result.velocities[node][1] - reference[1]).abs());
    }
    (du, dv)
}

#[test]
fn cou2d_interior_matches_the_reference_and_conserves_mass() {
    let deck = parse_deck(include_str!("../../../../test/cou2d.inp"));
    let reference = parse_reference(include_str!("../../../../test/cou2d.dat.ref"));
    let result = solve(&deck);
    assert!(result.converged);
    assert_eq!(result.velocities.len(), reference.velocities.len());

    let (du, dv) = interior_error(&deck, &result, &reference, 1.2);
    assert!(du < 2e-2, "interior |u - u_ref| = {du:e}");
    assert!(dv < 2e-2, "interior |v - v_ref| = {dv:e}");

    // Consistent pressure-outlet treatment: the formerly spurious normal
    // (transverse) velocity in the last element is gone, so the whole domain
    // now matches the linear reference profile.
    let (global, outlet_v) = outlet_and_global_error(&deck, &result, &reference);
    assert!(global < 1e-3, "global velocity error {global:e}");
    assert!(outlet_v < 1e-3, "outlet cross-flow {outlet_v:e}");

    // Mass conservation of the corrected field (the outlet recirculation is
    // mass-neutral).
    let q = net_outflow(
        &CfdMesh {
            etypes: vec![ElementType::F3D8; deck.connectivity.len()],
            connectivity: deck.connectivity.clone(),
            coords: deck.coords.clone(),
            thickness: Vec::new(),
        },
        &result.velocities,
    )
    .unwrap();
    assert!(q.abs() < 1e-3, "net outflow {q:e}");

    // The `SVF` field exists per element/integration point and has the
    // physical Couette shear `sxy = mu du/dy = 1` away from the inlet/outlet.
    assert_eq!(result.stress_points.len(), deck.connectivity.len() * 8);
    let mid = &result.stress_points[40 * 8..41 * 8];
    for point in mid {
        assert!(
            (point.stress[3] - 1.0).abs() < 0.1,
            "interior sxy = {}",
            point.stress[3]
        );
    }

    // Pressure-output stabilisation: the Q1/Q1 odd-even mode is removed and
    // the block matches the uniform reference `p = 1` within datcheck.  It was
    // 0.565..1.368 before wave 9 and 0.955..1.046 before this stabilisation.
    let dp = max_pressure_error(&result, &reference);
    assert!(dp < 1e-3, "pressure max diff {dp:e}");
    for p in &result.pressures {
        assert!(p.is_finite() && (*p - 1.0).abs() < 1e-3, "pressure {p}");
    }
}

#[test]
fn slant_interior_matches_the_reference_and_conserves_mass() {
    let deck = parse_deck(include_str!("../../../../test/slant.inp"));
    let reference = parse_reference(include_str!("../../../../test/slant.dat.ref"));
    let result = solve(&deck);
    assert!(result.converged);
    assert_eq!(result.velocities.len(), reference.velocities.len());

    let (du, dv) = interior_error(&deck, &result, &reference, 1.2);
    assert!(du < 2e-2, "interior |u - u_ref| = {du:e}");
    assert!(dv < 2e-2, "interior |v - v_ref| = {dv:e}");

    let (global, outlet_v) = outlet_and_global_error(&deck, &result, &reference);
    assert!(global < 1e-3, "global velocity error {global:e}");
    assert!(outlet_v < 1e-3, "outlet cross-flow {outlet_v:e}");

    let dp = max_pressure_error(&result, &reference);
    assert!(dp < 1e-3, "pressure max diff {dp:e}");
    for p in &result.pressures {
        assert!(p.is_finite() && (*p - 1.0).abs() < 1e-3, "pressure {p}");
    }

    let q = net_outflow(
        &CfdMesh {
            etypes: vec![ElementType::F3D8; deck.connectivity.len()],
            connectivity: deck.connectivity.clone(),
            coords: deck.coords.clone(),
            thickness: Vec::new(),
        },
        &result.velocities,
    )
    .unwrap();
    assert!(q.abs() < 1e-3, "net outflow {q:e}");
    assert_eq!(result.stress_points.len(), deck.connectivity.len() * 8);
}

#[test]
fn couette5_velocity_now_matches_the_reference_to_print_precision() {
    // Regression guard for the incremental pressure change: the velocity
    // block of `test/couette5.dat.ref` is reproduced to <1e-5 (it was 3.2e-3
    // with the former total-pressure formulation).
    let deck = parse_deck(include_str!("../../../../test/couette5.inp"));
    let reference = parse_reference(include_str!("../../../../test/couette5.dat.ref"));
    let constraints = couette5_constraints();
    let result = solve_with_constraints(&deck, &constraints);
    assert!(result.converged);
    let mut max_diff = 0.0_f64;
    for (a, b) in result.velocities.iter().zip(&reference.velocities) {
        for c in 0..3 {
            max_diff = max_diff.max((a[c] - b[c]).abs());
        }
    }
    assert!(max_diff < 1e-5, "couette5 velocity max diff {max_diff:e}");
}

/// The `*EQUATION` blocks of `couette5` (velocity part only): they tie the two
/// z layers and the x = 0 / x = 0.1 sides together.
fn couette5_constraints() -> Vec<ccx_cfd::CfdConstraint> {
    use ccx_cfd::{CfdConstraint, CfdDof};
    let deck_text = include_str!("../../../../test/couette5.inp");
    let mut out = Vec::new();
    let mut terms: Vec<(usize, usize, f64)> = Vec::new();
    let mut remaining = 0usize;
    for line in deck_text.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("*EQUATION") {
            terms.clear();
            remaining = 0;
            continue;
        }
        if trimmed.is_empty() || trimmed.starts_with("**") || trimmed.starts_with('*') {
            continue;
        }
        if remaining == 0 {
            if let Ok(count) = trimmed.parse::<usize>() {
                remaining = count;
            }
            continue;
        }
        let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
        if fields.len() >= 3
            && let (Ok(node), Ok(dof), Ok(coef)) = (
                fields[0].parse::<usize>(),
                fields[1].parse::<usize>(),
                fields[2].parse::<f64>(),
            )
            && coef != 0.0
        {
            terms.push((node - 1, dof - 1, coef));
        }
        remaining -= 1;
        if remaining == 0
            && let Some(dep) = terms.iter().find(|(_, dof, c)| *c < 0.0 && *dof <= 2)
        {
            let masters = terms
                .iter()
                .filter(|(_, dof, c)| *c > 0.0 && *dof <= 2)
                .map(|(node, dof, coef)| {
                    (
                        CfdDof::Velocity {
                            node: *node,
                            component: *dof,
                        },
                        coef / -dep.2,
                    )
                })
                .collect();
            out.push(CfdConstraint {
                dependent: CfdDof::Velocity {
                    node: dep.0,
                    component: dep.1,
                },
                masters,
                offset: 0.0,
            });
        }
    }
    out
}

#[test]
fn cou2d_temperature_matches_the_reference() {
    let deck = parse_deck(include_str!("../../../../test/cou2d.inp"));
    let reference = parse_reference(include_str!("../../../../test/cou2d.dat.ref"));
    let result = solve_thermal(&deck);
    assert!(result.converged);
    assert_eq!(result.temperatures.len(), reference.temperatures.len());

    let mut max_diff = 0.0_f64;
    for (a, b) in result.temperatures.iter().zip(&reference.temperatures) {
        max_diff = max_diff.max((a - b).abs());
    }
    assert!(
        max_diff < 1e-3,
        "cou2d temperature max diff {max_diff:e} (reference block max 0.125)"
    );

    let peak = result
        .temperatures
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let reference_peak = reference
        .temperatures
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (peak - reference_peak).abs() < 1e-3,
        "peak temperature {peak} vs reference {reference_peak}"
    );
}

#[test]
fn slant_temperature_is_close_to_the_analytic_couette_peak() {
    // The `slant.dat.ref` temperature block is not consistent with its own
    // velocity block: the reference velocity is u = y, whose analytic
    // dissipation mu (du/dy)^2 gives T = y(1-y)/2 (peak 0.125), while the
    // reference temperature peaks at 0.1487 (19 % above the analytic value).
    // The energy equation is therefore checked against the analytic Couette
    // profile instead of that stale block.
    let deck = parse_deck(include_str!("../../../../test/slant.inp"));
    let result = solve_thermal(&deck);
    assert!(result.converged);

    let peak = result
        .temperatures
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (peak - 0.125).abs() < 1e-2,
        "slant peak temperature {peak} vs analytic 0.125"
    );

    // Downstream (x = 5.5) the temperature is fully developed.
    for (node, coord) in deck.coords.iter().enumerate() {
        if (coord[0] - 5.5).abs() > 1e-9 || coord[1] <= 0.0 || coord[1] >= 1.0 {
            continue;
        }
        let analytic = coord[1] * (1.0 - coord[1]) / 2.0;
        assert!(
            (result.temperatures[node] - analytic).abs() < 1e-2,
            "node {node} T = {} vs analytic {analytic}",
            result.temperatures[node]
        );
    }
}
