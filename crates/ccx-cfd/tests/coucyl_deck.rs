//! Pressure checks of the annular Couette decks (`test/coucyl.inp`,
//! `test/couseg.inp`, `test/coucylcent.inp`) through the public local-frame
//! and body-force API.
//!
//! All three decks prescribe `*TRANSFORM,TYPE=C` on every node: local dof 1
//! is radial, dof 2 tangential and dof 3 axial.  `ccx-solver` wires the same
//! translation for the full decks; this test performs it directly with
//! [`CfdLocalFrame`], [`CfdBc::LocalVelocityComponent`] and (for `couseg`)
//! the global reduction of the local periodic `*EQUATION` rows.  `coucylcent`
//! runs in a frame rotating at 4 rad/s with the `CENTRIF` body force, so it
//! must reproduce the inertial pressure rise of `coucyl`.

use std::collections::{HashMap, HashSet};

use ccx_cfd::{
    CfdBc, CfdBodyForce, CfdConstraint, CfdDof, CfdLocalFrame, CfdMesh, CfdOptions, CfdProperties,
    CfdSetup, solve_steady_advanced, solve_steady_with_body_force,
};
use ccx_model::ElementType;

struct Deck {
    coords: Vec<[f64; 3]>,
    connectivity: Vec<Vec<usize>>,
    id_to_index: HashMap<usize, usize>,
    constraints: Vec<CfdConstraint>,
    bcs: Vec<CfdBc>,
    body_force: CfdBodyForce,
    nrad: Vec<usize>,
}

fn add_coef(row: &mut Vec<((usize, usize), f64)>, key: (usize, usize), coef: f64) {
    if coef == 0.0 {
        return;
    }
    if let Some(entry) = row.iter_mut().find(|(existing, _)| *existing == key) {
        entry.1 += coef;
    } else {
        row.push((key, coef));
    }
}

fn parse_deck(text: &str) -> Deck {
    let mut raw_nodes: Vec<(usize, [f64; 3])> = Vec::new();
    let mut raw_elements: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut raw_sets: HashMap<String, Vec<usize>> = HashMap::new();
    let mut raw_equations: Vec<Vec<(usize, usize, f64)>> = Vec::new();
    let mut transform: Option<CfdLocalFrame> = None;
    let mut raw_bcs: Vec<(String, usize, usize, f64)> = Vec::new();
    let mut body_force = CfdBodyForce::default();
    let mut block = String::new();
    let mut set_name = String::new();
    let mut set_nodes: Vec<usize> = Vec::new();
    let mut eq_terms: Vec<(usize, usize, f64)> = Vec::new();
    let mut eq_expected = 0usize;
    let mut transform_line = false;
    let flush_set =
        |sets: &mut HashMap<String, Vec<usize>>, name: &mut String, nodes: &mut Vec<usize>| {
            if !name.is_empty() {
                sets.insert(std::mem::take(name), std::mem::take(nodes));
            }
        };
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if trimmed.starts_with('*') {
            flush_set(&mut raw_sets, &mut set_name, &mut set_nodes);
            transform_line = false;
            let mut words = trimmed.split(',');
            block = words.next().unwrap_or("").trim().to_ascii_uppercase();
            if block == "*NSET" {
                for word in words {
                    if let Some(value) = word.trim().strip_prefix("NSET=") {
                        set_name = value.to_ascii_uppercase();
                    }
                }
            } else if block == "*EQUATION" {
                eq_terms.clear();
                eq_expected = 0;
            } else if block == "*TRANSFORM" {
                transform_line = true;
            }
            continue;
        }
        if transform_line {
            let fields: Vec<f64> = trimmed
                .split(',')
                .filter_map(|f| f.trim().parse::<f64>().ok())
                .collect();
            if fields.len() >= 6 {
                transform = Some(CfdLocalFrame::Cylindrical {
                    origin: [fields[0], fields[1], fields[2]],
                    axis: [
                        fields[3] - fields[0],
                        fields[4] - fields[1],
                        fields[5] - fields[2],
                    ],
                });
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
                raw_nodes.push((id, [x, y, z]));
            }
        } else if block == "*ELEMENT" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if let Ok(id) = fields[0].parse::<usize>() {
                let nodes = fields[1..]
                    .iter()
                    .filter_map(|field| field.parse::<usize>().ok())
                    .collect();
                raw_elements.push((id, nodes));
            }
        } else if block == "*NSET" {
            for field in trimmed.split(',') {
                if let Ok(node) = field.trim().parse::<usize>() {
                    set_nodes.push(node);
                }
            }
        } else if block == "*EQUATION" {
            if eq_expected == 0 {
                if let Ok(count) = trimmed.parse::<usize>() {
                    eq_expected = count;
                }
            } else {
                let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
                for chunk in fields.chunks(3) {
                    if chunk.len() < 3 {
                        break;
                    }
                    if let (Ok(node), Ok(dof), Ok(coef)) = (
                        chunk[0].parse::<usize>(),
                        chunk[1].parse::<usize>(),
                        chunk[2].parse::<f64>(),
                    ) {
                        eq_terms.push((node, dof - 1, coef));
                    }
                }
                if eq_terms.len() >= eq_expected {
                    raw_equations.push(std::mem::take(&mut eq_terms));
                    eq_expected = 0;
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
            }
        } else if block == "*DLOAD" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if fields.len() >= 9 && fields[1].eq_ignore_ascii_case("CENTRIF") {
                let values: Vec<f64> = fields[2..]
                    .iter()
                    .filter_map(|field| field.parse::<f64>().ok())
                    .collect();
                if values.len() >= 7 {
                    body_force = CfdBodyForce {
                        acceleration: [0.0; 3],
                        axis_point: [values[1], values[2], values[3]],
                        axis_direction: [values[4], values[5], values[6]],
                        omega_squared: values[0],
                    };
                }
            }
        }
    }
    flush_set(&mut raw_sets, &mut set_name, &mut set_nodes);
    raw_nodes.sort_by_key(|(id, _)| *id);
    raw_elements.sort_by_key(|(id, _)| *id);
    let id_to_index: HashMap<usize, usize> = raw_nodes
        .iter()
        .enumerate()
        .map(|(index, (id, _))| (*id, index))
        .collect();
    let coords: Vec<[f64; 3]> = raw_nodes.into_iter().map(|(_, c)| c).collect();
    let connectivity: Vec<Vec<usize>> = raw_elements
        .into_iter()
        .map(|(_, nodes)| {
            nodes
                .iter()
                .map(|id| id_to_index[id])
                .collect::<Vec<usize>>()
        })
        .collect();
    let mut sets: HashMap<String, Vec<usize>> = raw_sets
        .into_iter()
        .map(|(name, ids)| {
            let nodes = ids
                .iter()
                .filter_map(|id| id_to_index.get(id).copied())
                .collect();
            (name, nodes)
        })
        .collect();
    // `*NODE,NSET=Nall` names every node in the deck headers.
    sets.insert("NALL".to_string(), (0..coords.len()).collect());

    // Convert the deck *EQUATION rows to global CfdConstraints.  On a
    // transformed node a local velocity component i is row e_i of the frame;
    // the first term selects its largest global component as dependent and
    // already-defined dependents are substituted away (same reduction as
    // `ccx-solver::fluid::cfd_constraints`, needed by `couseg`).  Pressure
    // (dof 8) constraints are scalar and stay global; temperature (dof 11)
    // constraints are ignored for this isothermal test.
    let mut constraints = Vec::new();
    type Dependents = Vec<((usize, usize), Vec<((usize, usize), f64)>)>;
    let mut dependents: Dependents = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for terms in &raw_equations {
        let Some(&(first_node_id, first_dof, first_coef)) = terms.first() else {
            continue;
        };
        if first_coef == 0.0 {
            continue;
        }
        if first_dof == 10 {
            continue;
        }
        if !seen.insert((first_node_id, first_dof)) {
            continue;
        }
        let is_pressure = first_dof == 7;
        let mut row: Vec<((usize, usize), f64)> = Vec::new();
        let mut preferred: Option<(usize, usize)> = None;
        for &(node_id, dof, coef) in terms {
            if coef.abs() <= 1e-12 {
                continue;
            }
            if is_pressure {
                if dof != first_dof {
                    continue;
                }
                let key = (id_to_index[&node_id], 3);
                if preferred.is_none() {
                    preferred = Some(key);
                }
                add_coef(&mut row, key, coef);
                continue;
            }
            if dof > 2 {
                continue;
            }
            let node = id_to_index[&node_id];
            if let Some(frame) = transform {
                let axes = frame.axes_at(coords[node]).unwrap();
                let axis = axes[dof];
                let mut pivot = 0usize;
                for c in 1..3 {
                    if axis[c].abs() > axis[pivot].abs() {
                        pivot = c;
                    }
                }
                if preferred.is_none() {
                    preferred = Some((node, pivot));
                }
                for (component, direction) in axis.iter().enumerate() {
                    add_coef(&mut row, (node, component), coef * direction);
                }
            } else {
                let key = (node, dof);
                if preferred.is_none() {
                    preferred = Some(key);
                }
                add_coef(&mut row, key, coef);
            }
        }
        loop {
            let substitution = row
                .iter()
                .position(|(key, _)| dependents.iter().any(|(dep, _)| dep == key));
            let Some(position) = substitution else {
                break;
            };
            let (removed, coef) = row.remove(position);
            if let Some((_, masters)) = dependents.iter().find(|(dep, _)| *dep == removed) {
                for &(master, master_coef) in masters {
                    add_coef(&mut row, master, coef * master_coef);
                }
            }
        }
        row.retain(|(_, coef)| coef.abs() > 1e-12);
        if row.len() < 2 {
            continue;
        }
        let (pivot_index, pivot) = if let Some(index) =
            preferred.and_then(|key| row.iter().position(|(existing, _)| *existing == key))
        {
            (index, row[index])
        } else {
            // Prefer a remaining global component of the first term's node
            // (never pivot on the other, possibly Dirichlet, node when the
            // preferred component was substituted away).
            let first_node = id_to_index[&first_node_id];
            row.iter()
                .enumerate()
                .filter(|(_, ((node, comp), _))| *node == first_node && *comp != 3)
                .max_by(|a, b| a.1.1.abs().total_cmp(&b.1.1.abs()))
                .or_else(|| {
                    row.iter()
                        .enumerate()
                        .max_by(|a, b| a.1.1.abs().total_cmp(&b.1.1.abs()))
                })
                .map(|(index, term)| (index, *term))
                .unwrap()
        };
        let masters: Vec<((usize, usize), f64)> = row
            .into_iter()
            .enumerate()
            .filter(|(index, _)| *index != pivot_index)
            .map(|(_, (key, coef))| (key, -coef / pivot.1))
            .collect();
        let dependent = if pivot.0.1 == 3 {
            CfdDof::Pressure { node: pivot.0.0 }
        } else {
            CfdDof::Velocity {
                node: pivot.0.0,
                component: pivot.0.1,
            }
        };
        let mut cfd_masters = Vec::with_capacity(masters.len());
        for ((node, component), coef) in &masters {
            let dof = if *component == 3 {
                CfdDof::Pressure { node: *node }
            } else {
                CfdDof::Velocity {
                    node: *node,
                    component: *component,
                }
            };
            cfd_masters.push((dof, *coef));
        }
        dependents.push((pivot.0, masters));
        constraints.push(CfdConstraint {
            dependent,
            masters: cfd_masters,
            offset: 0.0,
        });
    }

    let mut bcs = Vec::new();
    for (target, first, last, value) in raw_bcs {
        let nodes = if let Ok(id) = target.parse::<usize>() {
            id_to_index
                .get(&id)
                .copied()
                .into_iter()
                .collect::<Vec<_>>()
        } else {
            sets.get(&target).cloned().unwrap_or_default()
        };
        if nodes.is_empty() {
            continue;
        }
        for dof in first..=last {
            match dof {
                1..=3 => {
                    if let Some(frame) = transform {
                        bcs.push(CfdBc::LocalVelocityComponent {
                            nodes: nodes.clone(),
                            frame,
                            component: dof - 1,
                            value,
                        });
                    } else {
                        bcs.push(CfdBc::VelocityComponent {
                            nodes: nodes.clone(),
                            component: dof - 1,
                            value,
                        });
                    }
                }
                8 => bcs.push(CfdBc::Pressure {
                    nodes: nodes.clone(),
                    value,
                }),
                _ => {}
            }
        }
    }
    let nrad = sets.get("NRAD").cloned().unwrap_or_default();
    Deck {
        coords,
        connectivity,
        id_to_index,
        constraints,
        bcs,
        body_force,
        nrad,
    }
}

struct Reference {
    velocities: HashMap<usize, [f64; 3]>,
    pressures: HashMap<usize, f64>,
}

fn parse_reference(text: &str) -> Reference {
    let mut out = Reference {
        velocities: HashMap::new(),
        pressures: HashMap::new(),
    };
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
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        match mode {
            1 if fields.len() >= 4 => {
                if let (Ok(id), Ok(x), Ok(y), Ok(z)) = (
                    fields[0].parse::<usize>(),
                    fields[1].parse::<f64>(),
                    fields[2].parse::<f64>(),
                    fields[3].parse::<f64>(),
                ) {
                    out.velocities.insert(id, [x, y, z]);
                }
            }
            2 if fields.len() >= 2 => {
                if let (Ok(id), Ok(p)) = (fields[0].parse::<usize>(), fields[1].parse::<f64>()) {
                    out.pressures.insert(id, p);
                }
            }
            _ => {}
        }
    }
    out
}

fn run_deck(text: &str, reference_text: &str) -> (Deck, ccx_cfd::CfdResult, Reference) {
    let deck = parse_deck(text);
    let reference = parse_reference(reference_text);
    let ne = deck.connectivity.len();
    let mesh = CfdMesh {
        etypes: vec![ElementType::F3D8; ne],
        connectivity: deck.connectivity.clone(),
        coords: deck.coords.clone(),
        thickness: Vec::new(),
    };
    let setup = CfdSetup {
        constraints: &deck.constraints,
        thermal: None,
        ..CfdSetup::default()
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    };
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let result = if deck.body_force.is_zero() {
        solve_steady_advanced(&mesh, &props, &deck.bcs, &opts, &setup).unwrap()
    } else {
        solve_steady_with_body_force(&mesh, &props, &deck.bcs, &opts, &setup, &deck.body_force)
            .unwrap()
    };
    assert!(result.converged);
    (deck, result, reference)
}

fn pressure_error(deck: &Deck, result: &ccx_cfd::CfdResult, reference: &Reference) -> f64 {
    let mut max_p = 0.0_f64;
    for &node in &deck.nrad {
        let id = *deck
            .id_to_index
            .iter()
            .find_map(|(id, index)| (*index == node).then_some(id))
            .unwrap();
        max_p = max_p.max((result.pressures[node] - reference.pressures[&id]).abs());
    }
    max_p
}

#[test]
fn coucyl_deck_pressure_matches_reference() {
    let (deck, result, reference) = run_deck(
        include_str!("../../../../test/coucyl.inp"),
        include_str!("../../../../test/coucyl.dat.ref"),
    );
    // Velocity still matches the reference (< 5e-3 in every component).
    let mut max_v = 0.0_f64;
    for &node in &deck.nrad {
        let id = *deck
            .id_to_index
            .iter()
            .find_map(|(id, index)| (*index == node).then_some(id))
            .unwrap();
        let rv = reference.velocities[&id];
        for c in 0..3 {
            max_v = max_v.max((result.velocities[node][c] - rv[c]).abs());
        }
    }
    assert!(max_v < 5e-3, "coucyl Nrad velocity error {max_v:e}");
    let max_p = pressure_error(&deck, &result, &reference);
    assert!(max_p < 5e-4, "coucyl Nrad pressure error {max_p:e}");
    assert!(
        result.pressures[deck.nrad[4]] > result.pressures[deck.nrad[0]] + 1.4,
        "coucyl pressure must rise ~1.44 outward under centrifugal loading"
    );
}

#[test]
fn couseg_deck_pressure_matches_reference() {
    let (deck, result, reference) = run_deck(
        include_str!("../../../../test/couseg.inp"),
        include_str!("../../../../test/couseg.dat.ref"),
    );
    let max_p = pressure_error(&deck, &result, &reference);
    assert!(max_p < 5e-4, "couseg Nrad pressure error {max_p:e}");
    assert!(
        result.pressures[deck.nrad[4]] > result.pressures[deck.nrad[0]] + 1.4,
        "couseg pressure must rise ~1.44 outward"
    );
}

#[test]
fn coucylcent_deck_pressure_matches_reference() {
    let (deck, result, reference) = run_deck(
        include_str!("../../../../test/coucylcent.inp"),
        include_str!("../../../../test/coucylcent.dat.ref"),
    );
    let max_p = pressure_error(&deck, &result, &reference);
    assert!(max_p < 5e-4, "coucylcent Nrad pressure error {max_p:e}");
    assert!(
        result.pressures[deck.nrad[4]] > result.pressures[deck.nrad[0]] + 1.4,
        "coucylcent pressure must rise ~1.44 outward in the rotating frame"
    );
}
