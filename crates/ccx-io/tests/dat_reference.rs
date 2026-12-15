//! Reference tests for the `.dat` writer.
//!
//! Two kinds of checks:
//!
//! * `*` format reconstruction: the values of a reference file are parsed back
//!   into a [`ccx_model::StepResult`] and the writer must reproduce the file
//!   line by line. This isolates the layout (headers, component counts,
//!   integration point selection and ordering) from the solver;
//! * end-to-end: the reference deck is parsed and solved, the writer is run
//!   and the numbers are compared with the reference with the `datcheck.pl`
//!   tolerance (1e-3 of the block maximum).
//!
//! The decks covered here are the ones called out by `rust/reports/TRIAGE.md`
//! (F5, F6, F7, F8 and `*SECTION PRINT`).

use std::collections::BTreeMap;
use std::path::PathBuf;

use ccx_io::{
    DatOptions, HarmonicFrequency, HarmonicSet, ModalMode, ModalSet, SectionPrint,
    section_prints_from_deck, write_dat, write_dat_with_harmonics, write_dat_with_sections,
};
use ccx_model::{ElementResult, IntegrationPointResult, Model, NodalResults, StepResult};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn reference(name: &str) -> String {
    let path = test_dir().join(format!("{name}.dat.ref"));
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("cannot read {}: {error}", path.display()))
}

fn deck(name: &str) -> Model {
    let path = test_dir().join(format!("{name}.inp"));
    ccx_input::parse_file(&path)
        .unwrap_or_else(|error| panic!("cannot parse {}: {error}", path.display()))
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-ref-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

// ---------------------------------------------------------------------------
// Reference reconstruction
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Block {
    Displacements,
    Forces,
    Stresses,
    Strains,
    Energy,
    Other,
}

fn block_of(line: &str) -> Block {
    if line.starts_with(" displacements (") {
        Block::Displacements
    } else if line.starts_with(" forces (") {
        Block::Forces
    } else if line.starts_with(" stresses (elem") {
        Block::Stresses
    } else if line.starts_with(" strains (elem") {
        Block::Strains
    } else if line.starts_with(" internal energy density") {
        Block::Energy
    } else {
        Block::Other
    }
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .filter_map(|token| token.parse::<f64>().ok())
        .collect()
}

/// Parse the nodal and integration point blocks of a reference file.
fn reconstruct(model: &Model, reference: &str) -> StepResult {
    let mut displacements = vec![[0.0; 3]; model.nodes.len()];
    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    let mut elements: BTreeMap<usize, ElementResult> = BTreeMap::new();
    let mut block = Block::Other;

    for line in reference.lines() {
        let header = block_of(line);
        if header != Block::Other {
            block = header;
            continue;
        }
        let values = numbers(line);
        if values.is_empty() {
            continue;
        }
        let id = values[0] as i32;
        match block {
            Block::Displacements | Block::Forces => {
                assert_eq!(values.len(), 4, "nodal row: {line}");
                let Some(&index) = model.node_map.get(&id) else {
                    continue;
                };
                let value = [values[1], values[2], values[3]];
                if block == Block::Displacements {
                    displacements[index] = value;
                } else {
                    reactions[index] = value;
                }
            }
            Block::Stresses | Block::Strains | Block::Energy => {
                let Some(&index) = model.element_map.get(&id) else {
                    continue;
                };
                let ip = values[1] as usize;
                let entry = elements.entry(index).or_insert_with(|| ElementResult {
                    element: index,
                    integration_points: Vec::new(),
                });
                while entry.integration_points.len() < ip {
                    entry.integration_points.push(IntegrationPointResult {
                        point: [0.0; 3],
                        strain: [0.0; 6],
                        stress: [0.0; 6],
                        energy: 0.0,
                    });
                }
                let point = &mut entry.integration_points[ip - 1];
                match block {
                    Block::Stresses => point.stress.copy_from_slice(&values[2..8]),
                    Block::Strains => point.strain.copy_from_slice(&values[2..8]),
                    Block::Energy => point.energy = values[2],
                    _ => unreachable!(),
                }
            }
            Block::Other => {}
        }
    }

    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements,
            reactions,
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: vec![0.0; model.nodes.len()],
        },
        elements: elements.into_values().collect(),
        total_force: [0.0; 3],
    }
}

fn assert_reconstructs(name: &str) {
    let model = deck(name);
    let expected = reference(name);
    let result = reconstruct(&model, &expected);
    let path = temp_path(&format!("{name}-reconstructed.dat"));
    write_dat(&path, &model, &[result]).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();

    let actual_lines: Vec<&str> = actual.lines().collect();
    let expected_lines: Vec<&str> = expected.lines().collect();
    assert_eq!(
        actual_lines.len(),
        expected_lines.len(),
        "{name}: line count"
    );
    for (index, (actual, expected)) in actual_lines.iter().zip(&expected_lines).enumerate() {
        assert_eq!(actual, expected, "{name}: line {} differs", index + 1);
    }
}

/// `poi2dturb` only has `*NODE FILE`: no `*NODE PRINT`/`*EL PRINT` request
/// means an empty `.dat` (matches `poi2dturb.dat.ref`, 0 bytes).
#[test]
fn poi2dturb_writes_empty_dat_without_print_requests() {
    let model = deck("poi2dturb");
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    };
    let path = temp_path("poi2dturb-empty.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(actual, reference("poi2dturb"));
    assert!(actual.is_empty(), "poi2dturb.dat must stay empty");
}

/// `planestrain` covers F5 (three components / six stress components for
/// `CPE4`) and F6 (`E,S` request order, strains block).
#[test]
fn planestrain_reference_round_trip() {
    assert_reconstructs("planestrain");
}

/// `planestress2` covers F5 for `CPS8R` (8 rows per element from the
/// two-layer `C3D20R` expansion).
#[test]
fn planestress2_reference_round_trip() {
    assert_reconstructs("planestress2");
}

/// `axial` covers F5 for `CAX8R`.
#[test]
fn axial_reference_round_trip() {
    assert_reconstructs("axial");
}

/// `beammrlin` covers F6 (`strains`) and the `ENER` block plus F7 (the
/// header uses `EALL`, the requested set, not the `B1` of `*ELEMENT`).
#[test]
fn beammrlin_reference_round_trip() {
    assert_reconstructs("beammrlin");
}

/// `beamd2` covers F7: `*EL PRINT,ELSET=EALL` while `*ELEMENT` defines the
/// same 32 elements as `B1`; the header and the selection must use `EALL`.
#[test]
fn beamd2_reference_round_trip() {
    assert_reconstructs("beamd2");
}

// ---------------------------------------------------------------------------
// End-to-end (parse + solve + write)
// ---------------------------------------------------------------------------

fn solve(name: &str) -> (Model, Vec<StepResult>) {
    let model = deck(name);
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .unwrap_or_else(|error| panic!("cannot solve {name}: {error}"));
    (model, job.steps)
}

/// Compare `actual` with `reference` using the `datcheck.pl` semantics:
/// line by line, numeric fields only, tolerance 1e-3 of the block maximum.
fn assert_dat_matches(actual: &str, reference: &str, name: &str) {
    let actual_lines: Vec<&str> = actual.lines().collect();
    let reference_lines: Vec<&str> = reference.lines().collect();
    assert_eq!(
        actual_lines.len(),
        reference_lines.len(),
        "{name}: line count {} != {}",
        actual_lines.len(),
        reference_lines.len()
    );

    // Block maxima of the reference (blocks are separated by blank lines).
    let mut maxima: Vec<f64> = vec![0.0];
    let mut block = 0usize;
    for line in &reference_lines {
        if line.is_empty() {
            block += 1;
            maxima.resize(block + 1, 0.0);
            continue;
        }
        for value in numbers(line) {
            if value.abs() > maxima[block] {
                maxima[block] = value.abs();
            }
        }
    }

    let mut failures = 0usize;
    block = 0;
    for (index, (ours, theirs)) in actual_lines.iter().zip(&reference_lines).enumerate() {
        if ours.is_empty() {
            block += 1;
        }
        let ours = numbers(ours);
        let theirs = numbers(theirs);
        if ours.len() != theirs.len() {
            failures += 1;
            if failures < 10 {
                eprintln!("{name}: line {}: field count differs", index + 1);
            }
            continue;
        }
        for (a, b) in ours.iter().zip(&theirs) {
            let max = maxima[block];
            if b.abs() < 1.0e-10 || max < 1.0e-10 {
                continue;
            }
            let relative = (a - b).abs() / max;
            if relative > 1.0e-3 {
                failures += 1;
                if failures < 10 {
                    eprintln!(
                        "{name}: line {}: {a:e} vs {b:e} ({relative:e} of block max)",
                        index + 1
                    );
                }
            }
        }
    }
    assert_eq!(failures, 0, "{name}: {failures} field(s) outside tolerance");
}

/// `*SECTION PRINT` statistics (`beamp`): total force/moment, centre of
/// gravity and area for the surfaces `S1` and `S2`.
#[test]
fn beamp_section_print_matches_reference() {
    let (model, results) = solve("beamp");
    let sections = section_prints_from_deck(&test_dir().join("beamp.inp")).unwrap();
    assert_eq!(
        sections,
        [
            SectionPrint::statistics(0, "S1"),
            SectionPrint::statistics(0, "S2"),
        ]
    );
    let path = temp_path("beamp.dat");
    write_dat_with_sections(
        &path,
        &model,
        &results,
        &[],
        &sections,
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_dat_matches(&actual, &reference("beamp"), "beamp");
}

/// `*SECTION PRINT, FLUX` (`capacitor`): heat flux at the surface
/// integration points and the total surface flux.
#[test]
fn capacitor_section_flux_matches_reference() {
    let (model, results) = solve("capacitor");
    let sections = section_prints_from_deck(&test_dir().join("capacitor.inp")).unwrap();
    assert_eq!(sections, [SectionPrint::flux(0, "S1")]);
    let path = temp_path("capacitor.dat");
    write_dat_with_sections(
        &path,
        &model,
        &results,
        &[],
        &sections,
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_dat_matches(&actual, &reference("capacitor"), "capacitor");
}

/// `achtelp` requests `S,CENT`; the centrifugal block lists every element of
/// the requested set (`omega^2`, zero when no `*DLOAD, CENTRIF` acts on it).
#[test]
fn achtelp_centrifugal_block_matches_reference() {
    let (model, results) = solve("achtelp");
    let path = temp_path("achtelp.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_dat_matches(&actual, &reference("achtelp"), "achtelp");
}

/// Plane stress (`planestress`, `CPS8R`), plane strain (`planestrain`,
/// `planestrain2`) end to end: the writer has to emit the expanded
/// integration point grid and the strains block.
#[test]
fn plane_decks_match_reference_rows() {
    for name in ["planestress", "planestrain2", "planestrain", "planestress2"] {
        let (model, results) = solve(name);
        let path = temp_path(&format!("{name}.dat"));
        write_dat(&path, &model, &results).unwrap();
        let actual = std::fs::read_to_string(&path).unwrap();
        assert_dat_matches(&actual, &reference(name), name);
    }
}

/// Beam section-point rows: the solver's `ccx_beam::results_section` grid is
/// written one `(element, integration point)` row per point of the expanded
/// solid (`B31` → 8, `B32R` pipe → 16, `B32R` box → 32), matching the
/// reference line counts of `b31`, `simplebeampipe*` and `boxprofile2`.
#[test]
fn beam_section_point_row_counts_match_reference() {
    for name in [
        "b31",
        "simplebeampipe1",
        "simplebeampipe2",
        "simplebeampipe4",
        "simplebeampipe5",
        "boxprofile2",
    ] {
        let (model, results) = solve(name);
        let path = temp_path(&format!("{name}-beams.dat"));
        write_dat(&path, &model, &results).unwrap();
        let actual = std::fs::read_to_string(&path).unwrap();
        let expected = reference(name);
        assert_eq!(
            actual.lines().count(),
            expected.lines().count(),
            "{name}: line count"
        );
    }
}

/// `rot4`: a mechanical step that requests `NT` without any temperature
/// field writes no `temperatures` block (`printoutnode.f`/`ithermal`).
#[test]
fn rot4_omits_temperature_block_without_temperature_field() {
    let (model, results) = solve("rot4");
    let path = temp_path("rot4.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert!(!actual.contains("temperatures for set"));
    assert_eq!(
        actual.lines().count(),
        reference("rot4").lines().count(),
        "rot4: line count"
    );
}

/// `axial` (`CAX8R`): the layout (component count, expanded rows) matches the
/// reference; the axisymmetric solver of `ccx-elements2` does not produce the
/// out-of-plane shear components `sxz`/`syz` yet, so only the line count and
/// the headers are checked here.
#[test]
fn axial_layout_matches_reference() {
    let (model, results) = solve("axial");
    let path = temp_path("axial.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = reference("axial");
    assert_eq!(
        actual.lines().count(),
        expected.lines().count(),
        "axial: line count"
    );
    let headers = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| line.starts_with(' ') && line.contains("for set"))
            .map(str::to_string)
            .collect()
    };
    assert_eq!(headers(&actual), headers(&expected));
}

/// The `.dat` writer must not write anything for a step whose only output is
/// a `*NODE FILE` request (no `*NODE PRINT` / `*EL PRINT` / `*SECTION PRINT`).
#[test]
fn no_dat_output_without_print_requests() {
    let model = Model::new();
    let path = temp_path("empty-section.dat");
    write_dat(&path, &model, &[]).unwrap();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "");
}

/// The convenience writer reads the `*SECTION PRINT` requests from the deck
/// next to the `.dat` file (`<job>.inp`), which is what the CLI does.
#[test]
fn section_print_requests_are_read_from_the_deck() {
    let deck = deck("beamp");
    let results = {
        let job = ccx_solver::solve_procedures(&deck, &ccx_solver::SolveOptions::default())
            .expect("solve beamp");
        job.steps
    };
    let dir = std::env::temp_dir().join(format!("ccx-io-ref-{}-auto", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(test_dir().join("beamp.inp"), dir.join("beamp.inp")).unwrap();
    let path = dir.join("beamp.dat");
    write_dat(&path, &deck, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_dat_matches(&actual, &reference("beamp"), "beamp-auto");
}

/// `*SECTION PRINT` scanning: steps, `SURFACE=`, `FREQUENCY=` and the label
/// aliases of `sectionprints.f`.
#[test]
fn section_print_scan_understands_steps_and_labels() {
    let dir = std::env::temp_dir().join(format!("ccx-io-ref-{}-scan", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("scan.inp");
    std::fs::write(
        &path,
        "*STEP\n*STATIC\n*SECTION PRINT,SURFACE=s1\nSOF,SOM\n*END STEP\n\
         *STEP\n*HEAT TRANSFER,STEADY STATE\n\
         *SECTION PRINT,SURFACE=S2,FREQUENCY=3\nFLUX\n*END STEP\n",
    )
    .unwrap();
    let requests = section_prints_from_deck(&path).unwrap();
    assert_eq!(
        requests,
        [
            SectionPrint::statistics(0, "s1"),
            SectionPrint {
                step: 1,
                surface: "S2".into(),
                flux: true,
                frequency: 3,
            },
        ]
    );
}

/// `dashpot5` requests `U` and `V` at `FREQUENCY=10`: the velocity blocks
/// must be present at every printed increment (`printout.f` format 119).
/// The numbers come from the dynamic driver; this test checks the writer's
/// block layout and cadence.
#[test]
fn dashpot5_velocity_blocks_match_reference() {
    let (model, results) = solve("dashpot5");
    let path = temp_path("dashpot5.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = reference("dashpot5");
    assert_eq!(
        actual.matches(" velocities (vx,vy,vz)").count(),
        expected.matches(" velocities (vx,vy,vz)").count(),
        "dashpot5: velocity block count"
    );
    assert_eq!(actual.lines().count(), expected.lines().count());
    let headers = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| line.contains("displacements (") || line.contains("velocities ("))
            .map(str::to_string)
            .collect()
    };
    assert_eq!(headers(&actual), headers(&expected));
}

/// `dashpot6` has only the displacement request; the writer must not add a
/// velocity block (`../test/dashpot6.dat.ref`).
#[test]
fn dashpot6_has_no_velocity_block() {
    let (model, results) = solve("dashpot6");
    let path = temp_path("dashpot6.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert!(!actual.contains(" velocities "));
    assert_dat_matches(&actual, &reference("dashpot6"), "dashpot6");
}

/// `press_expl_c3d8i` (`*DYNAMIC,EXPLICIT`) checks the output cadence and the
/// `NW` selection; the displacement itself is the explicit-dynamics solver's.
#[test]
fn press_expl_c3d8i_layout_matches_reference() {
    let (model, results) = solve("press_expl_c3d8i");
    let path = temp_path("press_expl_c3d8i.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        actual.lines().count(),
        reference("press_expl_c3d8i").lines().count()
    );
    assert_dat_matches(&actual, &reference("press_expl_c3d8i"), "press_expl_c3d8i");
}

/// `beamdy8` (`*FREQUENCY` + `*STEADY STATE DYNAMICS`): the frequency step
/// has no `*NODE PRINT`, so CalculiX writes only the eigenvalue tables; the
/// mode shapes belong to the later static step's request and must not be
/// printed retroactively.  The steady-state step then has the same 284-line
/// layout as the reference.
#[test]
fn beamdy8_harmonic_layout_matches_reference() {
    let model = deck("beamdy8");
    // The raw-deck steering data of the `*STEADY STATE DYNAMICS` card.
    let mut extras = ccx_solver::DeckExtras::default();
    extras.steady_state.resize(model.steps.len(), None);
    extras.steady_state[1] = Some(ccx_solver::SteadyStateOptions {
        f_min: 12000.0,
        f_max: 14000.0,
        points: 5,
        ..ccx_solver::SteadyStateOptions::default()
    });
    let job = ccx_solver::solve_procedures_with_extras(
        &model,
        &ccx_solver::SolveOptions::default(),
        None,
        &extras,
    )
    .expect("solve beamdy8");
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

    let harmonic: Vec<HarmonicSet> = job
        .harmonic
        .iter()
        .map(|result| {
            let mode_frequencies: Vec<f64> = job
                .modes
                .iter()
                .rev()
                .find(|set| set.step < result.step)
                .map(|set| set.modes.iter().map(|mode| mode.frequency_hz).collect())
                .unwrap_or_default();
            HarmonicSet {
                step: result.step,
                frequencies: result
                    .frequencies
                    .iter()
                    .map(|frequency| {
                        HarmonicFrequency::from_dofs(
                            frequency.frequency,
                            mode_frequencies.clone(),
                            frequency.participation.clone(),
                            &frequency.displacement,
                            model.nodes.len(),
                        )
                    })
                    .collect(),
            }
        })
        .collect();

    let path = temp_path("beamdy8.dat");
    write_dat_with_harmonics(
        &path,
        &model,
        &job.steps,
        &modes,
        &harmonic,
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = reference("beamdy8");
    assert_eq!(
        actual.lines().count(),
        expected.lines().count(),
        "beamdy8: line count"
    );
    assert!(
        !actual.contains("E I G E N V A L U E    N U M B E R"),
        "the frequency step has no *NODE PRINT, so no mode shapes"
    );
}

/// `beamexpdy1`: one output increment (the last one), `N1` selection.
#[test]
fn beamexpdy1_output_cadence_matches_reference() {
    let (model, results) = solve("beamexpdy1");
    let path = temp_path("beamexpdy1.dat");
    write_dat(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        actual.lines().count(),
        reference("beamexpdy1").lines().count()
    );
    let header = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| line.contains("INCREMENT") || line.contains("displacements ("))
            .map(|line| {
                // The explicit driver's last increment number depends on the
                // stable time increment; the writer's cadence and headers are
                // what this test owns.
                if line.contains("INCREMENT") {
                    "INCREMENT".to_string()
                } else {
                    line.to_string()
                }
            })
            .collect()
    };
    assert_eq!(header(&actual), header(&reference("beamexpdy1")));
}
