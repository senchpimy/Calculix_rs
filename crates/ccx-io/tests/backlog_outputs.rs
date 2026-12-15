//! Golden tests for the wave-7 backlog of `ccx-io`:
//!
//! * `*STEADY STATE DYNAMICS` `.dat`/`.frd` blocks (`beamfsh1.dat.ref`);
//! * CFD `VSTRES`/`TURB3DF` and the trailing `*CFD` `.dat` increment banner
//!   (`poi2dturb.frd.ref`, `couette1.dat.ref`);
//! * point-element FRD mesh records (`dashpot5.frd.ref`,
//!   `dashpot6.frd.ref`);
//! * request-driven `CONTACT` FRD blocks (`contact18.frd.ref`).
//!
//! Every expected block is read from `../test`; the neutral structs are fed
//! from the reference values so that the test isolates the writer layout from
//! the solver.

use std::path::PathBuf;

use ccx_io::{
    ContactFrdBlock, ContactFrdNode, DatOptions, FrdExtraResult, FrdOptions, HarmonicFrequency,
    HarmonicSet, build_output_mesh, write_dat_with_harmonics, write_frd_with_harmonics,
    write_frd_with_outputs,
};
use ccx_model::{Model, NodalResults, OutputRequest, StepResult};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn reference(name: &str) -> String {
    let path = test_dir().join(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("cannot read {}: {error}", path.display()))
}

fn deck(name: &str) -> Model {
    let path = test_dir().join(format!("{name}.inp"));
    ccx_input::parse_file(&path)
        .unwrap_or_else(|error| panic!("cannot parse {}: {error}", path.display()))
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-backlog-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .filter_map(|token| token.parse::<f64>().ok())
        .collect()
}

fn zero_result(model: &Model, step: usize, increment: usize, time: f64) -> StepResult {
    StepResult {
        step,
        increment,
        time,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: vec![[0.0; 3]; model.nodes.len()],
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures: vec![0.0; model.nodes.len()],
        },
        ..StepResult::default()
    }
}

// ---------------------------------------------------------------------------
// Harmonic / steady-state dynamics
// ---------------------------------------------------------------------------

/// Parse the first frequency block of `beamfsh1.dat.ref` into a
/// [`HarmonicFrequency`].  The reference values are used as input so that the
/// check covers only the writer.
fn beamfsh1_harmonic(model: &Model) -> HarmonicSet {
    let text = reference("beamfsh1.dat.ref");
    let first = text
        .find("P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y")
        .expect("frequency block");
    let second = text[first + 1..]
        .find("P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y")
        .map(|offset| first + 1 + offset)
        .expect("second frequency block");
    let block = &text[first..second];
    let lines: Vec<&str> = block.lines().collect();

    let frequency = lines[0]
        .split_whitespace()
        .find_map(|token| token.parse::<f64>().ok())
        .expect("excitation frequency");
    let header_row = lines
        .iter()
        .position(|line| line.contains("(CYCLES/TIME)"))
        .expect("mode table header");
    let mut mode_frequencies = Vec::new();
    let mut participation = Vec::new();
    for line in &lines[header_row + 1..] {
        if line.trim().is_empty() {
            continue;
        }
        if line.starts_with(" displacements") {
            break;
        }
        let values = numbers(line);
        if values.len() >= 4 {
            mode_frequencies.push(values[1]);
            participation.push([values[2], values[3]]);
        }
    }

    let mut real = vec![[0.0; 3]; model.nodes.len()];
    let mut imaginary = vec![[0.0; 3]; model.nodes.len()];
    let mut phase = 0usize;
    for line in lines.iter().skip(header_row) {
        if line.starts_with(" displacements") {
            phase += 1;
            continue;
        }
        if phase == 0 || phase > 2 {
            continue;
        }
        let values = numbers(line);
        if values.len() != 4 {
            continue;
        }
        let id = values[0] as i32;
        if let Some(index) = model.nodes.iter().position(|node| node.id == id) {
            let target = if phase == 1 {
                &mut real
            } else {
                &mut imaginary
            };
            target[index] = [values[1], values[2], values[3]];
        }
    }

    HarmonicSet {
        step: 1,
        frequencies: vec![HarmonicFrequency {
            frequency,
            mode_frequencies,
            participation,
            real_displacement: real,
            imaginary_displacement: imaginary,
        }],
    }
}

#[test]
fn harmonic_dat_matches_beamfsh1_first_frequency() {
    let model = deck("beamfsh1");
    let harmonic = beamfsh1_harmonic(&model);
    let path = temp_path("beamfsh1.dat");
    write_dat_with_harmonics(
        &path,
        &model,
        &[],
        &[],
        std::slice::from_ref(&harmonic),
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();

    let expected = reference("beamfsh1.dat.ref");
    let start = expected
        .find("                        S T E P       2")
        .expect("step 2 banner");
    let first = expected
        .find("P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y")
        .expect("frequency block");
    let second = expected[first + 1..]
        .find("P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y")
        .map(|offset| first + 1 + offset)
        .expect("second frequency block");
    // The reference has a blank line before the next frequency block; keep
    // the same trailing blank line in the comparison.
    let expected_block = expected[start..second].trim_end_matches('\n');
    assert_eq!(
        actual.trim_start_matches('\n').trim_end_matches('\n'),
        expected_block,
        "harmonic .dat block differs"
    );
}

#[test]
fn harmonic_frd_writes_real_and_imaginary_displacements() {
    let mut model = deck("beamfsh1");
    // `beamfsh1` only requests `.dat` output; add the `.frd` displacement
    // request so that the DISP/DISPI writer path is exercised.
    model.steps[1].output.node_file.push(OutputRequest {
        keys: vec!["U".to_string()],
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    });
    let harmonic = beamfsh1_harmonic(&model);
    let path = temp_path("beamfsh1.frd");
    write_frd_with_harmonics(
        &path,
        &model,
        &[],
        &[],
        std::slice::from_ref(&harmonic),
        &FrdOptions::default(),
        &[],
        &[],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" -4  DISP        4    1"));
    assert!(text.contains(" -4  DISPI       4    1"));
    // Real block before imaginary block (`src/steadystate.c`).
    assert!(text.find(" -4  DISP ").unwrap() < text.find(" -4  DISPI").unwrap());
    // The response of the source node 100 is written for its expanded
    // nodes (values are cast to float like `frdvector.c`, so only the
    // leading digits are checked).
    let real = frd_block(&text, "DISP");
    assert!(real.contains("2.502"), "real response");
    let imaginary = frd_block(&text, "DISPI");
    assert!(imaginary.contains("-1.022"), "imaginary response");
}

// ---------------------------------------------------------------------------
// CFD blocks
// ---------------------------------------------------------------------------

fn frd_block(text: &str, label: &str) -> String {
    let marker = format!(" -4  {label}");
    let start = text
        .find(&marker)
        .unwrap_or_else(|| panic!("{label} block"));
    let end = text[start..].find(" -3").expect("block end") + start + 3;
    text[start..end].to_string()
}

fn cfd_values(model: &Model, block: &str, width: usize) -> Vec<Vec<f64>> {
    let mut values = vec![vec![0.0; width]; model.nodes.len()];
    for line in block.lines().filter(|line| line.starts_with(" -1")) {
        // `write(13,100) m1,nkold(i),(... )` with `100 format(a3,i10,1p,6e12.5)`:
        // the values are packed in fixed 12-character fields.
        let bytes = line.as_bytes();
        if bytes.len() < 13 {
            continue;
        }
        let id: i32 = line[3..13].trim().parse().unwrap_or(0);
        let Some(index) = model.nodes.iter().position(|node| node.id == id) else {
            continue;
        };
        let mut unpacked = Vec::with_capacity(width);
        for field in 0..width {
            let start = 13 + field * 12;
            let end = (start + 12).min(line.len());
            if start >= line.len() {
                break;
            }
            unpacked.push(line[start..end].trim().parse().unwrap_or(0.0));
        }
        if unpacked.len() == width {
            values[index] = unpacked;
        }
    }
    values
}

/// Trim the 132-character padding of `frdfluidfem.f` so that header and data
/// lines compare with the unpadded structural `frd.c` layout of this writer.
fn trim_block(block: &str) -> String {
    block
        .lines()
        .map(str::trim_end)
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn cfd_vstres_and_turb3df_match_poi2dturb() {
    let model = deck("poi2dturb");
    let reference_text = reference("poi2dturb.frd.ref");
    let stress_block = frd_block(&reference_text, "VSTRES");
    let turbulence_block = frd_block(&reference_text, "TURB3DF");

    let stress: Vec<[f64; 6]> = cfd_values(&model, &stress_block, 6)
        .into_iter()
        .map(|values| {
            [
                values[0], values[1], values[2], values[3], values[4], values[5],
            ]
        })
        .collect();
    let turbulence: Vec<[f64; 5]> = cfd_values(&model, &turbulence_block, 5)
        .into_iter()
        .map(|values| [values[0], values[1], values[2], values[3], values[4]])
        .collect();

    let extra = FrdExtraResult {
        step: 0,
        increment: 1,
        cfd_stress: Some(stress),
        cfd_turbulence: Some(turbulence),
        ..FrdExtraResult::default()
    };
    let result = zero_result(&model, 0, 1, 1.0);
    let path = temp_path("poi2dturb.frd");
    write_frd_with_outputs(
        &path,
        &model,
        std::slice::from_ref(&result),
        &[],
        &FrdOptions::default(),
        &[],
        std::slice::from_ref(&extra),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();

    assert_eq!(
        trim_block(&frd_block(&actual, "VSTRES")),
        trim_block(&stress_block)
    );
    assert_eq!(
        trim_block(&frd_block(&actual, "TURB3DF")),
        trim_block(&turbulence_block)
    );
}

#[test]
fn cfd_blocks_are_request_driven() {
    let mut model = deck("poi2dturb");
    // Drop `TURB,SVF` from the *NODE FILE request.
    for step in &mut model.steps {
        for request in &mut step.output.node_file {
            request.keys.retain(|key| key != "TURB" && key != "SVF");
        }
    }
    let extra = FrdExtraResult {
        step: 0,
        increment: 1,
        cfd_stress: Some(vec![[1.0; 6]; model.nodes.len()]),
        cfd_turbulence: Some(vec![[1.0; 5]; model.nodes.len()]),
        ..FrdExtraResult::default()
    };
    let result = zero_result(&model, 0, 1, 1.0);
    let path = temp_path("poi2dturb-noreq.frd");
    write_frd_with_outputs(
        &path,
        &model,
        std::slice::from_ref(&result),
        &[],
        &FrdOptions::default(),
        &[],
        std::slice::from_ref(&extra),
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(!text.contains("VSTRES"));
    assert!(!text.contains("TURB3DF"));
}

#[test]
fn cfd_svf_dat_header_matches_couette5() {
    let model = deck("couette5");
    let mut result = zero_result(&model, 0, 1, 1.0);
    result.elements = model
        .elements
        .iter()
        .enumerate()
        .map(|(index, _)| ccx_model::ElementResult {
            element: index,
            integration_points: vec![ccx_model::IntegrationPointResult {
                point: [0.0; 3],
                strain: [0.0; 6],
                stress: [0.0; 6],
                energy: 0.0,
            }],
        })
        .collect();
    let path = temp_path("couette5-svf.dat");
    ccx_io::write_dat(&path, &model, std::slice::from_ref(&result)).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text.matches(
            " viscous stresses (elem, integ.pnt.,sxx,syy,sz    z,sxy,sxz,syz) for set EALL and time  0.1000000E+01"
        )
        .count(),
        1,
        "SVF header"
    );
    assert!(text.contains("\n         1   1  0.000000E+00"), "SVF row");
}

#[test]
fn cfd_dat_has_the_trailing_increment_banner() {
    let model = deck("couette1");
    let result = zero_result(&model, 0, 1, 1.0);
    let path = temp_path("couette1.dat");
    ccx_io::write_dat(&path, &model, std::slice::from_ref(&result)).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(
        text.contains("\n                                INCREMENT     1\n\n"),
        "missing CFD increment footer: {text:?}"
    );
    let velocities = text.find(" velocities (vx,vy,vz)").expect("velocity block");
    let increment = text.find("INCREMENT").expect("increment banner");
    assert!(
        velocities < increment,
        "the CFD banner must follow the data (printoutfluidfem.f)"
    );
}

// ---------------------------------------------------------------------------
// Point-element mesh
// ---------------------------------------------------------------------------

#[test]
fn point_elements_match_dashpot_references() {
    for name in ["dashpot5", "dashpot6"] {
        let model = deck(name);
        let mesh = build_output_mesh(&model, true);
        let expected = reference(&format!("{name}.frd.ref"));
        let start = expected.find("    3C").expect("3C header");
        let end = expected[start..].find(" -3").expect("3C end") + start + 3;
        let expected_elements = &expected[start..end];

        let path = temp_path(&format!("{name}.frd"));
        write_frd_with_outputs(&path, &model, &[], &[], &FrdOptions::default(), &[], &[]).unwrap();
        let actual = std::fs::read_to_string(&path).unwrap();
        let actual_start = actual.find("    3C").expect("3C header");
        let actual_end = actual[actual_start..].find(" -3").expect("3C end") + actual_start + 3;
        assert_eq!(
            &actual[actual_start..actual_end],
            expected_elements,
            "{name} element block"
        );
        assert_eq!(
            mesh.elements
                .iter()
                .map(|element| element.code)
                .collect::<Vec<_>>(),
            if name == "dashpot5" {
                vec![11, 1, 11]
            } else {
                vec![11, 1]
            },
            "{name} element codes"
        );

        for line in expected.lines().filter(|line| line.contains("1UMAT")) {
            assert!(
                actual.lines().any(|candidate| candidate == line),
                "{name} missing material line {line:?}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Contact request handling
// ---------------------------------------------------------------------------

#[test]
fn contact_block_is_request_driven_and_inherited() {
    let mut model = deck("contact18");
    let results = [
        zero_result(&model, 0, 1, 1.0e-20),
        zero_result(&model, 1, 296, 2.0e-6),
    ];
    let contact = [
        ContactFrdBlock {
            step: 0,
            increment: 1,
            time: 1.0e-20,
            nodes: vec![ContactFrdNode {
                node: 13,
                values: [-1.0e-5, -2.1e-20, -2.5e-5, 9.996e1, -2.1e-15, -2.5],
            }],
        },
        ContactFrdBlock {
            step: 1,
            increment: 296,
            time: 2.0e-6,
            nodes: vec![ContactFrdNode {
                node: 13,
                values: [-1.9e-5, 1.8e-4, 5.8e-17, 1.923e2, 1.8e1, 5.8e-12],
            }],
        },
    ];
    let path = temp_path("contact18.frd");
    ccx_io::write_frd_with_outputs(
        &path,
        &model,
        &results,
        &[],
        &FrdOptions::default(),
        &contact,
        &[],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches(" -4  CONTACT").count(), 2);
    // The second block is inherited from step 1 (`filab(26)` is persistent
    // across steps) and carries the step-2 increment.
    let lines: Vec<&str> = text.lines().collect();
    let contact_headers = lines
        .iter()
        .enumerate()
        .filter(|(index, line)| {
            line.starts_with("    1PSTEP")
                && line.contains("296")
                && lines
                    .get(index + 2)
                    .is_some_and(|next| next.starts_with(" -4  CONTACT"))
        })
        .count();
    assert_eq!(contact_headers, 1, "inherited step-2 CONTACT block");

    // Without the `*CONTACT FILE` request no block is fabricated.
    for step in &mut model.steps {
        step.contact_file.clear();
    }
    let path = temp_path("contact18-noreq.frd");
    ccx_io::write_frd_with_outputs(
        &path,
        &model,
        &results,
        &[],
        &FrdOptions::default(),
        &contact,
        &[],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(!text.contains(" -4  CONTACT"));
}
