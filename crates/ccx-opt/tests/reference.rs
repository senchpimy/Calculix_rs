//! Reference-backed tests against the CalculiX regression decks.
//!
//! The decks read here are
//!
//! * `test/opt1.inp`, `test/opt1.frd.ref`, `test/opt1.dat.ref`;
//! * `test/opt2.dat.ref` (empty of design responses: only the mesh
//!   modification displacement is written);
//! * `test/opt3.inp`, `test/opt3.frd.ref`, `test/opt3.dat.ref`;
//! * `test/beam_sens_ps13.inp` and its `.dat.ref`/`.frd.ref`;
//! * `test/sens3d.frd.ref`;
//! * `test/sens_modalstress.inp` and its `.dat.ref`/`.frd.ref`.
//!
//! The FRD stress writer prints the shear components in the order
//! `[sxy, szx, syz]` (`icomptensoro = {0,1,2,3,5,4}` in `frd.c`); the parser
//! below restores the CalculiX stress order `[sxx, syy, szz, sxy, syz, szx]`
//! before calling the kernels.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use ccx_opt::{
    ConstraintGradient, ConstraintSense, ResponseKind, SensitivityFrd,
    gradient_projection_direction, kreisselmeier_steinhauser, normalize_unit_length,
    principal_stresses, von_mises,
};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn read(name: &str) -> String {
    std::fs::read_to_string(test_dir().join(name))
        .unwrap_or_else(|error| panic!("cannot read test/{name}: {error}"))
}

/// Node numbers of `*NSET, NSET=<name>`.
fn parse_node_set(input: &str, name: &str) -> Vec<usize> {
    let lines: Vec<&str> = input.lines().collect();
    let wanted = name.to_ascii_uppercase();
    let mut index = 0;
    while index < lines.len() {
        let upper = lines[index].to_ascii_uppercase().replace(' ', "");
        if upper.starts_with("*NSET") && upper.contains(&format!("NSET={wanted}")) {
            index += 1;
            let mut nodes = Vec::new();
            while index < lines.len() && !lines[index].trim_start().starts_with('*') {
                for token in lines[index].split(',') {
                    let token = token.trim();
                    if !token.is_empty() {
                        nodes.push(token.parse::<usize>().expect("node number"));
                    }
                }
                index += 1;
            }
            return nodes;
        }
        index += 1;
    }
    panic!("set {name} not found");
}

/// One `STRESS` block of a `.frd` file, with the CalculiX component order.
fn parse_stress_blocks(frd: &str) -> Vec<HashMap<usize, [f64; 6]>> {
    let lines: Vec<&str> = frd.lines().collect();
    let mut blocks = Vec::new();
    let mut index = 0;
    while index < lines.len() {
        if lines[index].trim_start().starts_with("-4  STRESS") {
            index += 1;
            let mut block = HashMap::new();
            while index < lines.len() && !lines[index].trim_start().starts_with("-3") {
                let line = lines[index];
                if line.starts_with(" -1") {
                    let node = line[3..13].trim().parse::<usize>().expect("node");
                    let components: Vec<f64> = (0..6)
                        .map(|component| {
                            line[13 + 12 * component..25 + 12 * component]
                                .trim()
                                .parse::<f64>()
                                .expect("stress component")
                        })
                        .collect();
                    // FRD order is [sxx, syy, szz, sxy, szx, syz].
                    block.insert(
                        node,
                        [
                            components[0],
                            components[1],
                            components[2],
                            components[3],
                            components[5],
                            components[4],
                        ],
                    );
                }
                index += 1;
            }
            blocks.push(block);
        } else {
            index += 1;
        }
    }
    blocks
}

/// One two-component `SEN*`/`FEASDIR` block from a `.frd` file.
fn parse_two_component_block(frd: &str, name: &str) -> Vec<(usize, f64, f64)> {
    let lines: Vec<&str> = frd.lines().collect();
    let mut index = 0;
    while index < lines.len() {
        if lines[index]
            .trim_start()
            .starts_with(&format!("-4  {name}"))
        {
            index += 1;
            let mut values = Vec::new();
            while index < lines.len() && !lines[index].trim_start().starts_with("-3") {
                let line = lines[index];
                if line.starts_with(" -1") {
                    let node = line[3..13].trim().parse::<usize>().expect("node");
                    let first = line[13..25].trim().parse::<f64>().expect("DFDN");
                    let second = line[25..37].trim().parse::<f64>().expect("DFDNFIL");
                    values.push((node, first, second));
                }
                index += 1;
            }
            return values;
        }
        index += 1;
    }
    panic!("block {name} not found");
}

/// Function value of a line `MISESSTRESS  value  length  name`.
fn dat_value(dat: &str, key: &str) -> f64 {
    dat.lines()
        .find(|line| line.trim_start().starts_with(key))
        .and_then(|line| line.split_whitespace().nth(1))
        .and_then(|token| token.parse::<f64>().ok())
        .unwrap_or_else(|| panic!("no {key} line in .dat.ref"))
}

/// Gradient length of a line `key value length name`.
fn dat_gradient_length(dat: &str, key: &str) -> f64 {
    dat.lines()
        .find(|line| line.trim_start().starts_with(key))
        .and_then(|line| line.split_whitespace().nth(2))
        .and_then(|token| token.parse::<f64>().ok())
        .unwrap_or_else(|| panic!("no {key} line in .dat.ref"))
}

/// Lagrange multiplier of a constraint in the `L A G R A N G E` block.
fn dat_multiplier(dat: &str, key: &str) -> f64 {
    let mut in_lagrange = false;
    for line in dat.lines() {
        if line.contains("L A G R A N G E") {
            in_lagrange = true;
            continue;
        }
        if in_lagrange && line.contains(key) {
            return line
                .split_whitespace()
                .nth(3)
                .and_then(|token| token.parse::<f64>().ok())
                .unwrap_or_else(|| panic!("no multiplier for {key}"));
        }
    }
    panic!("no Lagrange block in .dat.ref");
}

#[test]
fn sens2d_and_sens3d_report_the_same_strain_energy_reference() {
    // `sens2d.dat.ref` has no header table, only the objective value; it is
    // the 2-D counterpart of `sens3d` and reports the same energy.
    let sens2d = read("sens2d.dat.ref");
    let value_line = sens2d
        .lines()
        .skip_while(|line| !line.contains("OBJECTIVE: STRAIN ENERGY"))
        .find_map(|line| line.trim().parse::<f64>().ok())
        .expect("sens2d strain energy");
    let sens3d = dat_value(&read("sens3d.dat.ref"), "STRAINENERGY");
    assert!((value_line - 0.7242857e8).abs() / value_line < 1e-6);
    assert!((value_line - sens3d).abs() / sens3d < 1e-6);
}

#[test]
fn opt1_mises_response_matches_the_reference() {
    let input = read("opt1.inp");
    let dat = read("opt1.dat.ref");
    let frd = read("opt1.frd.ref");
    let design = parse_node_set(&input, "DESIGNNODES");
    let stresses = parse_stress_blocks(&frd).remove(0);

    let measures: Vec<f64> = design
        .iter()
        .map(|node| von_mises(&stresses[node]).expect("von Mises"))
        .collect();
    let response = kreisselmeier_steinhauser(&measures, 10.0, 100.0).expect("KS response");
    let expected = dat_value(&dat, "MISESSTRESS");
    assert!(
        (response - expected).abs() / expected < 2e-6,
        "opt1 MISESSTRESS {response} vs {expected}"
    );
}

#[test]
fn opt3_mises_response_matches_the_reference() {
    let input = read("opt3.inp");
    let dat = read("opt3.dat.ref");
    let frd = read("opt3.frd.ref");
    let design = parse_node_set(&input, "DESIGNNODES");
    let stresses = parse_stress_blocks(&frd).remove(0);

    let measures: Vec<f64> = design
        .iter()
        .map(|node| von_mises(&stresses[node]).expect("von Mises"))
        .collect();
    let response = kreisselmeier_steinhauser(&measures, 10.0, 100.0).expect("KS response");
    let expected = dat_value(&dat, "MISESSTRESS");
    assert!(
        (response - expected).abs() / expected < 2e-6,
        "opt3 MISESSTRESS {response} vs {expected}"
    );
}

#[test]
fn opt2_has_no_design_response_reference() {
    // `opt2.dat.ref` only contains the mesh-modification step (no *DESIGN
    // RESPONSE); the reference file is empty.  This documents that the deck
    // is the `.equ` mesh update and cannot provide a response value.
    let dat = read("opt2.dat.ref");
    assert!(dat.trim().is_empty());
}

#[test]
fn beam_sens_ps13_principal_stresses_match_the_reference() {
    let input = read("beam_sens_ps13.inp");
    let dat = read("beam_sens_ps13.dat.ref");
    let frd = read("beam_sens_ps13.frd.ref");
    let design = parse_node_set(&input, "VARIABLES");
    let stresses = parse_stress_blocks(&frd).remove(0);

    let mises: Vec<f64> = design
        .iter()
        .map(|node| von_mises(&stresses[node]).expect("von Mises"))
        .collect();
    let ps1: Vec<f64> = design
        .iter()
        .map(|node| principal_stresses(&stresses[node]).expect("principal")[0])
        .collect();
    let ps3: Vec<f64> = design
        .iter()
        .map(|node| principal_stresses(&stresses[node]).expect("principal")[2])
        .collect();

    let checks = [
        (
            "MISESSTRESS",
            kreisselmeier_steinhauser(&mises, 10.0, 150.0).unwrap(),
        ),
        (
            "PS1STRESS",
            kreisselmeier_steinhauser(&ps1, 10.0, 150.0).unwrap(),
        ),
        (
            "PS3STRESS",
            kreisselmeier_steinhauser(&ps3, 10.0, -150.0).unwrap(),
        ),
    ];
    for (key, computed) in checks {
        let expected = dat_value(&dat, key);
        assert!(
            (computed - expected).abs() / expected.abs() < 2e-6,
            "beam_sens_ps13 {key} {computed} vs {expected}"
        );
    }
}

#[test]
fn stress_measure_kinds_use_the_same_principal_convention() {
    // Same test as above, but through the ResponseKind dispatch: PS1/PS3 must
    // pick the largest/smallest principal stress of `calcstress.f`.
    let input = read("beam_sens_ps13.inp");
    let frd = read("beam_sens_ps13.frd.ref");
    let design = parse_node_set(&input, "VARIABLES");
    let stresses = parse_stress_blocks(&frd).remove(0);
    let kind = ResponseKind::Ps1Stress {
        rho: 10.0,
        reference: 150.0,
    };
    let measures: Vec<f64> = design
        .iter()
        .map(|node| kind.stress_measure(&stresses[node]).unwrap())
        .collect();
    let computed = kreisselmeier_steinhauser(&measures, 10.0, 150.0).unwrap();
    let expected = dat_value(&read("beam_sens_ps13.dat.ref"), "PS1STRESS");
    assert!((computed - expected).abs() / expected.abs() < 2e-6);
}

#[test]
fn sens_modalstress_modal_responses_match_the_reference() {
    let input = read("sens_modalstress.inp");
    let dat = read("sens_modalstress.dat.ref");
    let frd = read("sens_modalstress.frd.ref");
    let blocks = parse_stress_blocks(&frd);
    assert_eq!(blocks.len(), 10, "one STRESS block per mode");
    let nodes = 1..=261usize;

    let expected: Vec<f64> = dat
        .lines()
        .filter(|line| line.trim_start().starts_with("MODALSTRESS"))
        .filter_map(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        .collect();
    assert_eq!(expected.len(), 10);

    for (mode, (block, expected)) in blocks.iter().zip(expected.iter()).enumerate() {
        // Nodes absent from the modal stress block carry zero stress.
        let measures: Vec<f64> = nodes
            .clone()
            .map(|node| {
                block
                    .get(&node)
                    .map(|stress| von_mises(stress).expect("von Mises"))
                    .unwrap_or(0.0)
            })
            .collect();
        let response = kreisselmeier_steinhauser(&measures, 10.0, 5.0e7).expect("KS response");
        assert!(
            (response - expected).abs() / expected.abs() < 2e-6,
            "mode {} MODALSTRESS {response} vs {expected}",
            mode + 1
        );
    }
    // Keep the parser honest about the deck source.
    assert!(input.contains("MODALSTRESS"));
}

#[test]
fn sens3d_dfdn_and_dfdnfil_follow_scalesen_flag_one() {
    let frd = read("sens3d.frd.ref");
    let dat = read("sens3d.dat.ref");
    let block = parse_two_component_block(&frd, "SENENER");
    let raw: Vec<f64> = block.iter().map(|(_, first, _)| *first).collect();
    let printed_filtered: Vec<f64> = block.iter().map(|(_, _, second)| *second).collect();

    let normalised = normalize_unit_length(&raw).unwrap();
    for (computed, expected) in normalised.iter().zip(printed_filtered.iter()) {
        assert!(
            (computed - expected).abs() < 2e-6,
            "sens3d DFDNFIL {computed} vs {expected}"
        );
    }

    // `writeobj.f` prints sqrt(sum DFDN²) = sqrt(4) * 1.20714e5.
    let length = raw.iter().map(|value| value * value).sum::<f64>().sqrt();
    let expected = dat_gradient_length(&dat, "STRAINENERGY");
    assert!((length - expected).abs() / expected < 5e-6);
}

#[test]
fn opt1_sensitivity_pairs_follow_the_frd_convention() {
    let frd = read("opt1.frd.ref");
    let dat = read("opt1.dat.ref");

    // SENMASS: DFDN is raw; DFDNFIL is the unit-length copy of the
    // backward-filtered derivative.  Because *FILTER is active, the printed
    // filtered vector is only checked for the unit-length invariant (the
    // filtered raw vector is not stored in the reference file).
    let mass = parse_two_component_block(&frd, "SENMASS");
    let raw: Vec<f64> = mass.iter().map(|(_, first, _)| *first).collect();
    let printed: Vec<f64> = mass.iter().map(|(_, _, second)| *second).collect();
    let printed_norm = printed
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    assert!((printed_norm - 1.0).abs() < 2e-6);
    let length = raw.iter().map(|value| value * value).sum::<f64>().sqrt();
    let expected_length = dat_gradient_length(&dat, "MASS");
    assert!((length - expected_length).abs() / expected_length < 2e-5);

    // SENMISE: same convention.
    let mises = parse_two_component_block(&frd, "SENMISE");
    let printed: Vec<f64> = mises.iter().map(|(_, _, second)| *second).collect();
    let printed_norm = printed
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    assert!((printed_norm - 1.0).abs() < 2e-6);

    // FEASDIR: DFDN is the unit projected gradient, DFDNFIL the
    // max-normalised forward-filtered direction.
    let feasible = parse_two_component_block(&frd, "FEASDIR");
    let raw: Vec<f64> = feasible.iter().map(|(_, first, _)| *first).collect();
    let printed: Vec<f64> = feasible.iter().map(|(_, _, second)| *second).collect();
    let raw_max = raw
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    let filtered_max = printed
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    assert!((raw_max - 1.0).abs() < 1e-12);
    assert!((filtered_max - 1.0).abs() < 1e-12);
    // A uniformly scaled filtered vector is restored by the FRD helper.
    let doubled: Vec<f64> = printed.iter().map(|value| 2.0 * value).collect();
    let pair = SensitivityFrd::from_feasible_direction(&raw, &doubled).unwrap();
    for (computed, expected) in pair.dfdnfil.iter().zip(printed.iter()) {
        assert!((computed - expected).abs() < 1e-12);
    }
}

#[test]
fn opt2_mesh_update_respects_the_feasible_direction_move_limit() {
    // `writeinputdeck2.f` writes `feasdir(2,node) * tinc` as the boundary
    // value of the artificial mesh-update node.  `opt1` requests `tinc=0.1`
    // and the feasible direction is normalised to a maximum of one, so no
    // update may exceed 0.1 and the maximum must reach it.
    let opt1 = read("opt1.inp");
    let mut lines = opt1.lines();
    let mut limit = None;
    while let Some(line) = lines.next() {
        if line.to_ascii_uppercase().starts_with("*FEASIBLE DIRECTION") {
            for candidate in lines.by_ref() {
                let candidate = candidate.trim();
                if candidate.is_empty() || candidate.starts_with("**") {
                    continue;
                }
                limit = candidate.parse::<f64>().ok();
                break;
            }
            break;
        }
    }
    let limit = limit.expect("opt1 move limit");
    assert!((limit - 0.1).abs() < 1e-15);

    let opt2 = read("opt2.inp");
    let mut values = Vec::new();
    let lines: Vec<&str> = opt2.lines().collect();
    for (index, line) in lines.iter().enumerate() {
        if line.trim().to_ascii_uppercase().starts_with("*BOUNDARY")
            && let Some(next) = lines.get(index + 1)
        {
            let fields: Vec<&str> = next.split(',').map(str::trim).collect();
            if let Some(value) = fields.get(3).and_then(|field| field.parse::<f64>().ok()) {
                values.push(value);
            }
        }
    }
    assert!(!values.is_empty());
    let max_abs = values
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    assert!(max_abs <= limit + 1e-12, "max update {max_abs} > {limit}");
    assert!(
        (max_abs - limit).abs() < 1e-12,
        "max update {max_abs} != {limit}"
    );
}

#[test]
fn opt1_reference_mass_is_reproduced_by_the_geometry() {
    // Unit square cross-section and length 8 with the deck's density.
    let value = ccx_opt::total_mass(7.8e-9, &[8.0]).unwrap();
    let expected = dat_value(&read("opt1.dat.ref"), "MASS");
    assert!((value - expected).abs() / expected < 1e-6);
}

/// End-to-end check of the gradient-projection step against the `.dat`
/// Lagrange multiplier and the `FEASDIR` block of `opt1`/`opt3`.
///
/// The filtered, unit-length derivatives in `SENMISE`/`SENMASS` are exactly
/// the inputs of `gradientprojection.c` (the objective is negated for the
/// minimisation).  With one active `LE` mass constraint the analytic
/// multiplier is `-Nᵀb`; the reference `opt1` value is `-0.7683792` and
/// `opt3` is `-0.8502297`.
#[test]
fn opt1_opt3_feasible_direction_matches_gradient_projection() {
    for (deck, reference_multiplier) in [("opt1", -0.768_379_2), ("opt3", -0.850_229_7)] {
        let dat = read(&format!("{deck}.dat.ref"));
        let frd = read(&format!("{deck}.frd.ref"));
        let mises = parse_two_component_block(&frd, "SENMISE");
        let mass = parse_two_component_block(&frd, "SENMASS");
        let feasible = parse_two_component_block(&frd, "FEASDIR");

        let mass_map: HashMap<usize, f64> = mass
            .iter()
            .map(|(node, _, filtered)| (*node, *filtered))
            .collect();
        let nodes: Vec<usize> = feasible.iter().map(|(node, _, _)| *node).collect();
        let objective_descent: Vec<f64> = nodes
            .iter()
            .map(|node| {
                let (_, _, filtered) = mises
                    .iter()
                    .find(|(candidate, _, _)| candidate == node)
                    .expect("Mises node");
                -filtered
            })
            .collect();
        let constraint_gradient: Vec<f64> = nodes.iter().map(|node| mass_map[node]).collect();

        let constraints =
            [
                ConstraintGradient::nonlinear(0.0, constraint_gradient, ConstraintSense::LessEqual)
                    .unwrap(),
            ];
        let result =
            gradient_projection_direction(&objective_descent, &constraints, 1e-12).unwrap();
        assert_eq!(result.active, vec![0]);
        let expected = dat_multiplier(&dat, "MASS");
        assert!(
            (result.multipliers[0] - expected).abs() / expected.abs() < 2e-5,
            "{deck} multiplier {} vs {expected} ({reference_multiplier})",
            result.multipliers[0]
        );

        // The unfiltered projected gradient is the `DFDN` column of FEASDIR.
        for (value, (_, reference, _)) in result.direction.iter().zip(feasible.iter()) {
            assert!(
                (value - reference).abs() < 6e-5,
                "{deck} FEASDIR {value} vs {reference}"
            );
        }
    }
}
