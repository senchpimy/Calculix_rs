//! Layer-aware `shell3` extrapolation check.
//!
//! Feeding the **reference** `.dat` integration-point stresses through the
//! composite-shell mapping must reproduce the nodal `STRESS` block of
//! `shell3.frd.ref`.  This isolates the block→brick/`A8` mapping from the
//! solver's equivalent-shell stress values.

use std::collections::HashMap;
use std::path::PathBuf;

use ccx_io::extrapolate::nodal_stress_on_mesh;
use ccx_io::{Extrapolation, FrdOptions, build_output_mesh, write_frd_expanded};
use ccx_model::{ElementResult, IntegrationPointResult, Model, NodalResults, StepResult};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn parse_deck() -> Model {
    let path = test_dir().join("shell3.inp");
    ccx_input::parse_file(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn reference(name: &str) -> String {
    std::fs::read_to_string(test_dir().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// `element -> 16 integration-point stresses` from `shell3.dat.ref`.
fn reference_results(model: &Model) -> StepResult {
    let dat = reference("shell3.dat.ref");
    let mut elements: HashMap<usize, Vec<IntegrationPointResult>> = HashMap::new();
    let mut in_stresses = false;
    for line in dat.lines() {
        if line.starts_with(" stresses") {
            in_stresses = true;
            continue;
        }
        if !in_stresses {
            continue;
        }
        let values: Vec<&str> = line.split_whitespace().collect();
        if values.len() < 8 {
            if !elements.is_empty() {
                break;
            }
            continue;
        }
        let Ok(id) = values[0].parse::<i32>() else {
            continue;
        };
        let Some(&index) = model.element_map.get(&id) else {
            continue;
        };
        let mut stress = [0.0; 6];
        for (slot, text) in stress.iter_mut().zip(&values[2..8]) {
            *slot = text.parse().unwrap_or(0.0);
        }
        elements
            .entry(index)
            .or_default()
            .push(IntegrationPointResult {
                point: [0.0; 3],
                strain: [0.0; 6],
                stress,
                energy: 0.0,
            });
    }
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        nodal: NodalResults::default(),
        elements: elements
            .into_iter()
            .map(|(element, integration_points)| ElementResult {
                element,
                integration_points,
            })
            .collect(),
        ..StepResult::default()
    }
}

fn frd_numbers(line: &str) -> Vec<f64> {
    if !line.starts_with(" -1") {
        return Vec::new();
    }
    let mut out = Vec::new();
    if let Ok(id) = line[3..13].trim().parse::<f64>() {
        out.push(id);
    }
    for chunk in line.as_bytes()[13..].chunks(12) {
        let text = std::str::from_utf8(chunk).unwrap_or("").trim();
        if let Ok(value) = text.parse::<f64>() {
            out.push(value);
        }
    }
    out
}

/// Nodal stress block of `shell3.frd.ref`: `node id -> [SXX..SZX]`.
fn reference_frd() -> HashMap<i32, [f64; 6]> {
    let text = reference("shell3.frd.ref");
    let start = text.find(" -4  STRESS").expect("STRESS block");
    let mut out = HashMap::new();
    for line in text[start..].lines().skip(1) {
        if line.trim() == "-3" {
            break;
        }
        if !line.starts_with(" -1") {
            continue;
        }
        let id: i32 = line[3..13].trim().parse().unwrap();
        let mut values = [0.0; 6];
        for (index, value) in values.iter_mut().enumerate() {
            let offset = 13 + 12 * index;
            *value = line[offset..offset + 12].trim().parse().unwrap();
        }
        out.insert(id, values);
    }
    out
}

/// The expanded solver model/result set, written directly, must reproduce the
/// mesh and result-block layout of `shell3.frd.ref`.
#[test]
fn expanded_shell3_writes_the_reference_mesh_and_blocks() {
    let model = parse_deck();
    let (expanded, raw) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &ccx_solver::SolveOptions::default(),
        None,
        &ccx_solver::DeckExtras::default(),
    )
    .expect("solve shell3 expanded");
    let expanded = expanded.expect("expanded shell3 model");
    let path =
        std::env::temp_dir().join(format!("ccx-io-shell3-expanded-{}.frd", std::process::id()));
    write_frd_expanded(&path, &expanded.model, &raw.steps, &FrdOptions::default()).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = reference("shell3.frd.ref");
    assert_eq!(actual.lines().count(), expected.lines().count());
    assert_eq!(
        actual.matches(" -4  STRESS").count(),
        expected.matches(" -4  STRESS").count()
    );
    // The large nodal values of the layer bricks must be present, not zero.
    let maximum = actual
        .lines()
        .filter(|line| line.starts_with(" -1"))
        .flat_map(|line| {
            line.as_bytes()[13..]
                .chunks(12)
                .filter_map(|chunk| std::str::from_utf8(chunk).ok())
                .filter_map(|field| field.trim().parse::<f64>().ok())
        })
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    assert!(maximum > 100.0, "expanded layer stresses are zero");
}

/// Expanded C3D20R layer bricks fed with the reference per-layer integration
/// points must reproduce the `shell3.frd.ref` `STRESS` block.
#[test]
fn expanded_layer_bricks_reproduce_shell3_stress_block() {
    let model = parse_deck();
    let (expanded, raw) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &ccx_solver::SolveOptions::default(),
        None,
        &ccx_solver::DeckExtras::default(),
    )
    .expect("solve shell3 expanded");
    let expanded = expanded.expect("expanded shell3 model");
    let source = reference_results(&model);
    let mut elements = Vec::new();
    for (source_index, mapping) in expanded.mapping.element.iter().enumerate() {
        let Some(source_result) = source.elements.iter().find(|e| e.element == source_index) else {
            continue;
        };
        let layers = mapping.expanded.len();
        if layers == 0 || source_result.integration_points.len() % layers != 0 {
            continue;
        }
        let per_layer = source_result.integration_points.len() / layers;
        for (layer, &slot) in mapping.expanded.iter().enumerate() {
            elements.push(ElementResult {
                element: slot,
                integration_points: source_result.integration_points
                    [layer * per_layer..(layer + 1) * per_layer]
                    .to_vec(),
            });
        }
    }
    let mut result = raw.steps[0].clone();
    result.elements = elements;
    let path =
        std::env::temp_dir().join(format!("ccx-io-shell3-layer-ip-{}.frd", std::process::id()));
    write_frd_expanded(
        &path,
        &expanded.model,
        std::slice::from_ref(&result),
        &FrdOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(path).unwrap();
    let expected = reference("shell3.frd.ref");
    let extract = |text: &str| -> Vec<String> {
        let lines: Vec<&str> = text.lines().collect();
        let start = lines
            .iter()
            .position(|line| line.starts_with(" -4  STRESS"))
            .expect("STRESS block");
        lines[start..]
            .iter()
            .take_while(|line| line.trim() != "-3")
            .map(|line| (*line).to_string())
            .collect()
    };
    let ours = extract(&actual);
    let theirs = extract(&expected);
    assert_eq!(ours.len(), theirs.len());
    let maximum = theirs
        .iter()
        .flat_map(|line| frd_numbers(line))
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    for (index, (ours, theirs)) in ours.iter().zip(&theirs).enumerate() {
        if ours.starts_with(" -4") || ours.starts_with(" -5") {
            assert_eq!(ours, theirs, "descriptor {index}");
            continue;
        }
        let ours = frd_numbers(ours);
        let theirs = frd_numbers(theirs);
        for (a, b) in ours.iter().zip(&theirs) {
            assert!(
                (a - b).abs() / maximum <= 1.0e-3,
                "row {index}: {a:e} vs {b:e}"
            );
        }
    }
}

#[test]
fn reference_layer_stresses_reproduce_shell3_frd() {
    let model = parse_deck();
    let result = reference_results(&model);
    let mesh = build_output_mesh(&model, true);
    let values = nodal_stress_on_mesh(&model, &result, &mesh, Extrapolation::NodalAverage).unwrap();
    let reference = reference_frd();
    let maximum = reference
        .values()
        .flatten()
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    assert!(maximum > 1.0);
    for (id, expected) in reference {
        let slot = mesh.slot_of(id).unwrap_or_else(|| panic!("node {id}"));
        let got = values[slot];
        // FRD order [xx, yy, zz, xy, yz, zx] vs model [xx, yy, zz, xy, xz, yz].
        let mapped = [got[0], got[1], got[2], got[3], got[5], got[4]];
        for (component, (ours, theirs)) in mapped.iter().zip(&expected).enumerate() {
            assert!(
                (ours - theirs).abs() / maximum <= 1.0e-3,
                "node {id} component {component}: {ours:e} vs {theirs:e}"
            );
        }
    }
}
