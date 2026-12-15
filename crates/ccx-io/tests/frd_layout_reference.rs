//! End-to-end FRD layout checks for the 1-D/2-D expanded meshes.
//!
//! The mesh itself is checked by `frd_expansion.rs`; this file solves the deck
//! and verifies that the writer emits exactly the block/line layout of the
//! reference `.frd` (including the `NDTEMP` presence rule and the expanded
//! plane/membrane result blocks).

use std::path::PathBuf;

use ccx_io::{
    FrdExtraResult, FrdOptions, ModalMode, ModalSet, write_frd, write_frd_expanded,
    write_frd_with_modes, write_frd_with_outputs,
};
use ccx_model::{
    ElementResult, ElementType, IntegrationPointResult, Model, NodalResults, StepResult,
};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn deck(name: &str) -> Model {
    let path = test_dir().join(format!("{name}.inp"));
    ccx_input::parse_file(&path)
        .unwrap_or_else(|error| panic!("cannot parse {}: {error}", path.display()))
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-frd-layout-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

/// `2C`/`3C` counts and the ordered `-4` block names of an FRD file.
fn signature(text: &str) -> (Option<usize>, Option<usize>, Vec<String>) {
    let mut nodes = None;
    let mut elements = None;
    let mut blocks = Vec::new();
    for line in text.lines() {
        if line.starts_with("    2C") {
            nodes = line[24..36].trim().parse().ok();
            if nodes == Some(0) {
                nodes = None;
            }
        } else if line.starts_with("    3C") {
            elements = line[24..36].trim().parse().ok();
            if elements == Some(0) {
                elements = None;
            }
        } else if line.starts_with(" -4") {
            blocks.push(line.to_string());
        }
    }
    (nodes, elements, blocks)
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .filter_map(|token| token.parse::<f64>().ok())
        .collect()
}

/// Fixed-width numeric fields of an FRD ` -1` record.
fn frd_numbers(line: &str) -> Vec<f64> {
    if !line.starts_with(" -1") {
        return numbers(line);
    }
    let mut out = Vec::new();
    if let Ok(id) = line[3..13].trim().parse::<f64>() {
        out.push(id);
    }
    let bytes = line.as_bytes();
    for chunk in bytes[13..].chunks(12) {
        let text = std::str::from_utf8(chunk).unwrap_or("").trim();
        if let Ok(value) = text.parse::<f64>() {
            out.push(value);
        }
    }
    out
}

/// The `STRESS` block of an FRD file (from `-4  STRESS` to its `-3`).
fn stress_block(text: &str) -> Vec<&str> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.starts_with(" -4  STRESS"))
        .expect("STRESS block");
    let end = lines[start..]
        .iter()
        .position(|line| line.trim() == "-3")
        .map(|offset| start + offset)
        .expect("STRESS end");
    lines[start..=end].to_vec()
}

fn assert_section_forces(name: &str) {
    let model = deck(name);
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .unwrap_or_else(|error| panic!("cannot solve {name}: {error}"));
    let path = temp_path(&format!("{name}-sections.frd"));
    write_frd(&path, &model, &job.steps).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join(format!("{name}.frd.ref"))).unwrap();
    let actual = stress_block(&actual);
    let expected = stress_block(&expected);
    assert_eq!(actual.len(), expected.len(), "{name}: STRESS line count");
    let maximum = expected
        .iter()
        .flat_map(|line| frd_numbers(line))
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    for (index, (ours, theirs)) in actual.iter().zip(&expected).enumerate() {
        if ours.starts_with(" -5") {
            assert_eq!(ours, theirs, "{name}: descriptor line {index}");
            continue;
        }
        let ours = frd_numbers(ours);
        let theirs = frd_numbers(theirs);
        assert_eq!(ours.len(), theirs.len(), "{name}: row {index}");
        for (a, b) in ours.iter().zip(&theirs) {
            if b.abs() < 1.0e-10 || maximum < 1.0e-10 {
                continue;
            }
            assert!(
                (a - b).abs() / maximum <= 1.0e-3,
                "{name}: row {index}: {a:e} vs {b:e}"
            );
        }
    }
}

fn assert_frd_layout(name: &str) {
    let model = deck(name);
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .unwrap_or_else(|error| panic!("cannot solve {name}: {error}"));
    let path = temp_path(&format!("{name}.frd"));
    write_frd(&path, &model, &job.steps).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join(format!("{name}.frd.ref"))).unwrap();

    assert_eq!(
        actual.lines().count(),
        expected.lines().count(),
        "{name}: line count"
    );
    assert_eq!(
        signature(&actual),
        signature(&expected),
        "{name}: mesh counts and result blocks"
    );
}

#[test]
fn target_expansion_decks_match_reference_layout() {
    for name in [
        "truss",
        "oneeltruss",
        "planestress4",
        "beamp",
        "disconnect",
        "zerocoeff",
        "simplebeampipe5",
    ] {
        assert_frd_layout(name);
    }
}

/// `*EL FILE, SECTION FORCES` + `OUTPUT=2D`: the compact beam mesh carries
/// the six section resultants of `map3dto1d2d.f`, not the extrapolated stress
/// tensor (`simplebeam`, `boxprofile2`, `simplebeampipe5`).
#[test]
fn beam_section_forces_match_reference() {
    for name in ["simplebeam", "boxprofile2", "simplebeampipe5"] {
        assert_section_forces(name);
    }
}

/// Lines of one ` -4 <label>` scalar block through its trailing ` -3`.
fn frd_block<'a>(text: &'a str, label: &str) -> Vec<&'a str> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.starts_with(&format!(" -4  {label}")))
        .unwrap_or_else(|| panic!("missing {label} block"));
    let end = lines[start..]
        .iter()
        .position(|line| line.trim() == "-3")
        .map(|offset| start + offset)
        .expect("block end");
    lines[start..=end].to_vec()
}

/// Compare a scalar block with the reference using the `frdcheck.pl`
/// tolerance (`1e-3` of the largest value in the block), keeping node ids
/// exact.
fn assert_scalar_block_close(name: &str, actual: &str, expected: &str, label: &str) {
    let ours = frd_block(actual, label);
    let theirs = frd_block(expected, label);
    assert_eq!(ours.len(), theirs.len(), "{name} {label}: line count");
    let maximum = theirs
        .iter()
        .flat_map(|line| frd_numbers(line))
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    for (index, (ours, theirs)) in ours.iter().zip(&theirs).enumerate() {
        if ours.starts_with(" -4") || ours.starts_with(" -5") {
            assert_eq!(ours, theirs, "{name} {label}: header line {index}");
            continue;
        }
        let ours = frd_numbers(ours);
        let theirs = frd_numbers(theirs);
        assert_eq!(ours.len(), theirs.len(), "{name} {label}: row {index}");
        assert_eq!(ours[0], theirs[0], "{name} {label}: node id row {index}");
        for (a, b) in ours[1..].iter().zip(&theirs[1..]) {
            let difference = (a - b).abs();
            if maximum > 0.0 {
                assert!(
                    difference / maximum <= 1.0e-3,
                    "{name} {label}: row {index}: {a:e} vs {b:e}"
                );
            } else {
                assert!(
                    difference <= 1.0e-12,
                    "{name} {label}: row {index}: {a:e} vs {b:e}"
                );
            }
        }
    }
}

/// Network decks (`primaryair`, `artery3`–`artery5`): the mesh includes
/// `*EQUATION`-only nodes and the scalar blocks are restricted to network
/// nodes (`inum < 0`), with `TOTEMP` for `TT` only.
#[test]
fn network_decks_match_reference() {
    for (name, blocks, node_count, element_count) in [
        (
            "primaryair",
            vec!["TOTEMP", "MAFLOW", "TOPRES"],
            13usize,
            7usize,
        ),
        (
            "artery3",
            vec!["NDTEMP", "TOTEMP", "MAFLOW", "TOPRES"],
            14,
            4,
        ),
        (
            "artery4",
            vec!["NDTEMP", "TOTEMP", "MAFLOW", "TOPRES"],
            14,
            4,
        ),
        (
            "artery5",
            vec!["NDTEMP", "TOTEMP", "MAFLOW", "TOPRES"],
            14,
            4,
        ),
    ] {
        let model = deck(name);
        let fluid = ccx_solver::FluidDeck::from_path(&test_dir().join(format!("{name}.inp"))).ok();
        let job = ccx_solver::solve_procedures_with_fluid(
            &model,
            &ccx_solver::SolveOptions::default(),
            fluid.as_ref(),
        )
        .unwrap_or_else(|error| panic!("cannot solve {name}: {error}"));
        let path = temp_path(&format!("{name}-network.frd"));
        write_frd(&path, &model, &job.steps).unwrap();
        let actual = std::fs::read_to_string(&path).unwrap();
        let expected = std::fs::read_to_string(test_dir().join(format!("{name}.frd.ref"))).unwrap();
        assert_eq!(
            actual.lines().count(),
            expected.lines().count(),
            "{name}: line count"
        );
        let (nodes, elements, actual_blocks) = signature(&actual);
        let (_, _, expected_blocks) = signature(&expected);
        assert_eq!(nodes, Some(node_count), "{name}: coordinate count");
        assert_eq!(elements, Some(element_count), "{name}: element count");
        assert_eq!(actual_blocks, expected_blocks, "{name}: result blocks");
        let labels: Vec<&str> = blocks;
        for label in &labels {
            assert_scalar_block_close(name, &actual, &expected, label);
        }
        if name == "artery3" {
            // Node 14 appears only in `*EQUATION`.
            let totemp = frd_block(&actual, "TOTEMP");
            assert!(
                totemp.iter().any(|line| {
                    let values = frd_numbers(line);
                    values.len() == 2 && values[0] == 14.0 && values[1] == 0.0
                }),
                "artery3: equation-only node 14 missing from TOTEMP"
            );
        }
        if name == "primaryair" {
            assert!(
                !actual.contains(" -4  STTEMP"),
                "primaryair: TS was not requested, STTEMP must not be written"
            );
        }
    }
}

/// `networkmpc2` requests `TT` and `TS`: `TOTEMP` and `STTEMP` are separate
/// blocks and `STTEMP` uses the static temperature supplied through
/// [`FrdExtraResult::network_static_temperature`].
#[test]
fn networkmpc2_static_temperature_matches_reference() {
    let model = deck("networkmpc2");
    let fluid = ccx_solver::FluidDeck::from_path(&test_dir().join("networkmpc2.inp")).ok();
    let job = ccx_solver::solve_procedures_with_fluid(
        &model,
        &ccx_solver::SolveOptions::default(),
        fluid.as_ref(),
    )
    .expect("solve networkmpc2");
    let expected = std::fs::read_to_string(test_dir().join("networkmpc2.frd.ref")).unwrap();
    let statics = frd_block(&expected, "STTEMP");
    let mut static_temperature = vec![0.0; model.nodes.len()];
    for line in &statics[2..statics.len() - 1] {
        let values = frd_numbers(line);
        assert_eq!(values.len(), 2, "STTEMP row: {line}");
        let node = values[0] as i32;
        let index = *model.node_map.get(&node).expect("STTEMP node");
        static_temperature[index] = values[1];
    }
    let result = &job.steps[0];
    let extra = [FrdExtraResult {
        step: result.step,
        increment: result.increment,
        network_static_temperature: Some(static_temperature),
        ..FrdExtraResult::default()
    }];
    let path = temp_path("networkmpc2-network.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &job.steps,
        &[],
        &FrdOptions::default(),
        &[],
        &extra,
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(actual.lines().count(), expected.lines().count());
    let (nodes, elements, actual_blocks) = signature(&actual);
    let (_, _, expected_blocks) = signature(&expected);
    assert_eq!(nodes, Some(10));
    assert_eq!(elements, Some(6));
    assert_eq!(actual_blocks, expected_blocks);
    assert_eq!(frd_block(&actual, "STTEMP"), statics);
    for label in ["TOTEMP", "MAFLOW", "TOPRES"] {
        assert_scalar_block_close("networkmpc2", &actual, &expected, label);
    }
}

/// Expanded planes/membranes now write the C3D* result blocks of the expanded
/// solid, and `NDTEMP` is omitted for a mechanical membrane deck without a
/// temperature field (`membrane1`/`membrane3`).
/// `beamt`: `THE` on `*EL FILE` writes `TOSTRAIN`, `MESTRAIN` and
/// `THSTRAIN` (total = mechanical + thermal).
#[test]
fn beamt_thermal_strain_blocks_match_reference() {
    assert_frd_layout("beamt");
}

#[test]
fn composite_shell_layout_matches_reference() {
    // `shell3` keeps the source-element count (4) in the `3C` header even
    // though it writes one brick per layer (8 records), so compare the line
    // count and result-block list rather than the header count.
    let model = deck("shell3");
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .expect("solve shell3");
    let path = temp_path("shell3-layout.frd");
    write_frd(&path, &model, &job.steps).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join("shell3.frd.ref")).unwrap();
    assert_eq!(actual.lines().count(), expected.lines().count());
    assert_eq!(signature(&actual).2, signature(&expected).2);
    let maximum = stress_block(&actual)
        .iter()
        .flat_map(|line| frd_numbers(line))
        .fold(0.0_f64, |max, value| max.max(value.abs()));
    assert!(
        maximum > 1.0,
        "shell3 layer stresses must not collapse to zero"
    );
}

#[test]
fn plane_and_membrane_layout_matches_reference() {
    for name in [
        "planestrain",
        "planestrain2",
        "planestress4",
        "membrane1",
        "membrane3",
    ] {
        assert_frd_layout(name);
    }
}

/// `boxprofile`: each `*FREQUENCY` mode has the `1PGM`/`1PGK`/`1PHID`/
/// `1PSUBC`/`1PMODE` headers and the `100CL ... MODAL` record of
/// `frdheader.c` before its `DISP` block.
#[test]
fn boxprofile_modal_headers_match_reference() {
    let model = deck("boxprofile");
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .expect("solve boxprofile");
    let dofmap = ccx_solver::DofMap::build(&model);
    let modes: Vec<ModalSet> = job
        .modes
        .iter()
        .map(|set| ModalSet {
            step: set.step,
            time: set.time,
            modes: set
                .modes
                .iter()
                .enumerate()
                .map(|(index, mode)| {
                    let mut displacements = vec![[0.0; 3]; model.nodes.len()];
                    for (node, values) in displacements.iter_mut().enumerate() {
                        for (component, value) in values.iter_mut().enumerate().take(3) {
                            if let Some(dof) = dofmap.dof(node, component) {
                                *value = mode.vector.get(dof).copied().unwrap_or(0.0);
                            }
                        }
                    }
                    ModalMode {
                        eigenvalue: mode.eigenvalue,
                        radians: mode.eigenvalue.max(0.0).sqrt(),
                        frequency: mode.frequency_hz,
                        displacements,
                        participation: set.participation.get(index).copied().unwrap_or([0.0; 6]),
                        effective_mass: set.effective_mass.get(index).copied().unwrap_or([0.0; 6]),
                    }
                })
                .collect(),
            total_effective_mass: set.total_effective_mass,
        })
        .collect();
    let path = temp_path("boxprofile-modal.frd");
    write_frd_with_modes(&path, &model, &job.steps, &modes, &FrdOptions::default()).unwrap();
    let actual = std::fs::read_to_string(path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join("boxprofile.frd.ref")).unwrap();
    assert_eq!(
        actual.lines().count(),
        expected.lines().count(),
        "boxprofile: line count"
    );
    assert_eq!(signature(&actual), signature(&expected));
    for label in [
        "    1PGM",
        "    1PGK",
        "    1PHID",
        "    1PSUBC",
        "    1PMODE",
    ] {
        assert!(
            actual.contains(label),
            "boxprofile: missing modal header {label}"
        );
    }
    assert_eq!(
        actual.matches("MODAL").count(),
        expected.matches("MODAL").count()
    );
}

/// `*EL FILE, DUCT` writes the `DAM` scalar block of `damage1.frd.ref`.
#[test]
fn ductile_damage_block_matches_reference() {
    let model = deck("damage1");
    let expected = std::fs::read_to_string(test_dir().join("damage1.frd.ref")).unwrap();
    let lines: Vec<&str> = expected.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.starts_with(" -4  DAM"))
        .expect("DAM block");
    let end = lines[start..]
        .iter()
        .position(|line| line.trim() == "-3")
        .map(|offset| start + offset)
        .expect("DAM end");
    let expected_block: Vec<&str> = lines[start..=end].to_vec();

    let mut damage = vec![0.0; model.nodes.len()];
    for line in &expected_block[2..expected_block.len() - 1] {
        let values = frd_numbers(line);
        if values.len() == 2 {
            let node = values[0] as i32;
            if let Some(&index) = model.node_map.get(&node) {
                damage[index] = values[1];
            }
        }
    }
    let result = StepResult {
        step: 0,
        increment: 17,
        time: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: vec![[0.0; 3]; model.nodes.len()],
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures: vec![0.0; model.nodes.len()],
        },
        ..StepResult::default()
    };
    let extra = [FrdExtraResult {
        step: 0,
        increment: 17,
        damage: Some(damage),
        ..FrdExtraResult::default()
    }];
    let path = temp_path("damage1-dam.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &[result],
        &[],
        &FrdOptions::default(),
        &[],
        &extra,
    )
    .unwrap();
    let actual = std::fs::read_to_string(path).unwrap();
    let lines: Vec<&str> = actual.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.starts_with(" -4  DAM"))
        .expect("DAM block");
    let end = lines[start..]
        .iter()
        .position(|line| line.trim() == "-3")
        .map(|offset| start + offset)
        .expect("DAM end");
    assert_eq!(&lines[start..=end], &expected_block[..]);
}

/// [`write_frd_expanded`] accepts an already expanded model/result set and
/// writes it without a second expansion pass.
/// Compact `OUTPUT=2D` decks can take their `ERROR` block from the expanded
/// solid without changing the 1-D displacement/stress layout
/// (`simplebeampipe5`).
#[test]
fn compact_beam_error_can_come_from_the_expanded_solid() {
    let model = deck("simplebeampipe5");
    let opts = ccx_solver::SolveOptions::default();
    let (expanded, raw) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &opts,
        None,
        &ccx_solver::DeckExtras::default(),
    )
    .expect("solve simplebeampipe5 expanded");
    let expanded = expanded.expect("expanded B32R model");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &raw);
    let errors = ccx_io::expanded_error_on_source(
        model.nodes.len(),
        &expanded.model,
        &raw.steps[0],
        &expanded.parent,
    );
    let extra = [FrdExtraResult {
        step: raw.steps[0].step,
        increment: raw.steps[0].increment,
        error: Some(errors),
        ..FrdExtraResult::default()
    }];
    let path = temp_path("simplebeampipe5-expanded-error.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &recovered.steps,
        &[],
        &FrdOptions::default(),
        &[],
        &extra,
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join("simplebeampipe5.frd.ref")).unwrap();
    let block = |text: &str| -> Vec<String> {
        let lines: Vec<&str> = text.lines().collect();
        let start = lines
            .iter()
            .position(|line| line.starts_with(" -4  ERROR"))
            .expect("ERROR block");
        lines[start..]
            .iter()
            .take_while(|line| line.trim() != "-3")
            .map(|line| (*line).to_string())
            .collect()
    };
    let ours = block(&actual);
    let theirs = block(&expected);
    assert_eq!(ours.len(), theirs.len());
    for (ours, theirs) in ours.iter().zip(&theirs) {
        if ours.starts_with(" -5") || ours.starts_with(" -4") {
            assert_eq!(ours, theirs);
        }
    }
    assert!(ours.iter().skip(2).all(|line| {
        frd_numbers(line)
            .get(1)
            .is_some_and(|value| value.is_finite())
    }));
}

#[test]
fn expanded_model_and_results_are_written_directly() {
    let mut model = Model::new();
    for (index, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
    .into_iter()
    .enumerate()
    {
        model.add_node(index as i32 + 1, x).unwrap();
    }
    model
        .add_element(7, ElementType::C3D8, (0..8).collect())
        .unwrap();
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        nodal: NodalResults {
            displacements: vec![[1.0, 2.0, 3.0]; 8],
            reactions: vec![[0.0; 3]; 8],
            velocities: vec![[0.0; 3]; 8],
            accelerations: vec![[0.0; 3]; 8],
            temperatures: vec![0.0; 8],
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: (0..8)
                .map(|_| IntegrationPointResult {
                    point: [0.5, 0.5, 0.5],
                    strain: [0.0; 6],
                    stress: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                    energy: 0.0,
                })
                .collect(),
        }],
        ..StepResult::default()
    };
    let path = temp_path("expanded.frd");
    write_frd_expanded(&path, &model, &[result], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(path).unwrap();
    let (nodes, elements, blocks) = signature(&text);
    assert_eq!(nodes, Some(8));
    assert_eq!(elements, Some(1));
    assert!(text.contains(" -1         7    1"));
    assert!(blocks.iter().any(|block| block.starts_with(" -4  DISP")));
}
