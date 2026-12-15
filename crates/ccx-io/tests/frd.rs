//! Structural and determinism tests for the `.frd` writer.

use std::path::PathBuf;

use ccx_io::{FrdOptions, write_frd, write_frd_with_modes};
use ccx_model::{
    ElementResult, ElementType, IntegrationPointResult, Model, NodalResults, OutputRequest, Step,
    StepOutput, StepResult,
};

fn request() -> OutputRequest {
    OutputRequest {
        keys: Vec::new(),
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    }
}

fn request_with_keys(keys: &[&str]) -> OutputRequest {
    OutputRequest {
        keys: keys.iter().map(|key| (*key).to_string()).collect(),
        ..request()
    }
}

fn step_with_requests(node_file: &[&str], el_file: &[&str]) -> Step {
    Step {
        output: StepOutput {
            node_file: node_file
                .iter()
                .map(|keys| request_with_keys(&[keys]))
                .collect(),
            el_file: el_file
                .iter()
                .map(|keys| request_with_keys(&[keys]))
                .collect(),
            ..StepOutput::default()
        },
        ..Step::default()
    }
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-tests-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn model_with_requests() -> Model {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [1.0, 0.0, 1.0]),
        (6, [0.0, 1.0, 1.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(10, ElementType::C3D6, vec![0, 1, 2, 3, 4, 5])
        .unwrap();
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request()],
            el_print: vec![request()],
            // `write_frd` is request driven: without `*NODE FILE` /
            // `*EL FILE` no result block is written.
            node_file: vec![request_with_keys(&["U", "RF"])],
            el_file: vec![request_with_keys(&["S"])],
        },
        ..Step::default()
    });
    model
}

fn result() -> StepResult {
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
            ],
            reactions: vec![[0.0; 3]; 6],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: vec![IntegrationPointResult {
                point: [0.25, 0.25, 0.25],
                strain: [0.0; 6],
                stress: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                energy: 0.0,
            }],
        }],
        total_force: [0.0; 3],
    }
}

/// Parse the node ids of the node block (`2C` ... ` -3`).
fn parse_node_ids(text: &str) -> Vec<i32> {
    let mut ids = Vec::new();
    let mut in_nodes = false;
    for line in text.lines() {
        if line.starts_with("    2C") {
            in_nodes = true;
            continue;
        }
        if in_nodes {
            if line.trim_start().starts_with("-3") {
                break;
            }
            let id = line[3..13].trim().parse::<i32>().unwrap();
            ids.push(id);
        }
    }
    ids
}

#[test]
fn frd_contains_required_blocks_and_all_entities() {
    let model = model_with_requests();
    let path = temp_path("basic.frd");
    let options = FrdOptions {
        stress_per_integration_point: true,
        ..FrdOptions::default()
    };
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert!(text.starts_with("    1C\n"));
    assert!(text.contains("    2C"));
    assert!(text.contains("    3C"));
    assert!(text.contains(" -4  DISP        4    1"));
    assert!(text.contains(" -4  STRESS      6    1"));
    assert!(text.contains("    1PSTEP"));
    assert!(text.contains("  100CL"));
    assert!(text.ends_with(" 9999\n"));

    let ids = parse_node_ids(&text);
    assert_eq!(ids, vec![1, 2, 3, 4, 5, 6]);

    // Each node appears exactly once in the node block and every node id is
    // also referenced by the connectivity record of the single element.
    let node_block = text.split("    3C").next().unwrap();
    for id in 1..=6 {
        let pattern = format!(" -1{:>10}", id);
        assert_eq!(node_block.matches(&pattern).count(), 1);
    }

    // Element block: type code 1, material 0 (no section in the model).
    assert!(text.contains(" -1        10    2    0    0\n"));
    assert!(text.contains(" -2         1         2         3         4         5         6\n"));

    // Stresses are written per element/integration point (FRD order
    // SXX SYY SZZ SXY SYZ SZX).
    let stress_line = text
        .lines()
        .find(|line| line.starts_with(" -1        10         1"))
        .expect("stress data line");
    assert_eq!(
        stress_line,
        " -1        10         1 1.00000E+00 2.00000E+00 3.00000E+00 4.00000E+00 6.00000E+00 5.00000E+00"
    );
}

#[test]
fn frd_is_deterministic() {
    let model = model_with_requests();
    let first = temp_path("first.frd");
    let second = temp_path("second.frd");
    let options = FrdOptions {
        stress_per_integration_point: true,
        ..FrdOptions::default()
    };
    write_frd_with_modes(&first, &model, &[result()], &[], &options).unwrap();
    write_frd_with_modes(&second, &model, &[result()], &[], &options).unwrap();
    assert_eq!(
        std::fs::read(&first).unwrap(),
        std::fs::read(&second).unwrap()
    );
}

#[test]
fn frd_two_d_uses_three_displacement_components() {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(1, ElementType::CPS3, vec![0, 1, 2])
        .unwrap();
    model.steps.push(step_with_requests(&["U"], &[]));
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 0.5,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[1.0, 2.0, 0.0], [3.0, 4.0, 0.0], [5.0, 6.0, 0.0]],
            reactions: vec![[0.0; 3]; 3],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: vec![IntegrationPointResult {
                point: [0.0; 3],
                strain: [0.0; 6],
                stress: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                energy: 0.0,
            }],
        }],
        total_force: [0.0; 3],
    };
    let path = temp_path("plane.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    // Plane triangles are type 7 and keep three displacement components.
    assert!(text.contains(" -1         1    7    0    0\n"));
    assert!(text.contains(" -1         2 3.00000E+00 4.00000E+00 0.00000E+00\n"));
    assert!(text.contains("  100CL  101 5.00000E-01           3"));
    assert_eq!(parse_node_ids(&text), vec![1, 2, 3]);
}

#[test]
fn frd_empty_results_still_writes_mesh() {
    let model = model_with_requests();
    let path = temp_path("mesh_only.frd");
    write_frd(&path, &model, &[]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("    2C"));
    assert!(text.contains("    3C"));
    assert!(!text.contains("-4  DISP"));
    assert_eq!(parse_node_ids(&text), vec![1, 2, 3, 4, 5, 6]);
}

/// The mesh and DISP blocks of `test/oneel.frd.ref` are reproduced verbatim.
#[test]
fn frd_mesh_and_disp_match_reference() {
    use ccx_model::{Material, Section};

    let reference = std::fs::read_to_string("../../../test/oneel.frd.ref").unwrap();
    let lines: Vec<&str> = reference.lines().collect();

    // Nodes: " -1 <id> <x> <y> <z>" between the 2C header and its -3.
    let start = lines.iter().position(|l| l.starts_with("    2C")).unwrap();
    let mut model = Model::new();
    let mut displacements = Vec::new();
    for line in &lines[start + 1..] {
        if line.trim_start().starts_with("-3") {
            break;
        }
        let id: i32 = line[3..13].trim().parse().unwrap();
        let x = [
            line[13..25].trim().parse::<f64>().unwrap(),
            line[25..37].trim().parse::<f64>().unwrap(),
            line[37..49].trim().parse::<f64>().unwrap(),
        ];
        model.add_node(id, x).unwrap();
        displacements.push([0.0; 3]);
    }
    // A single CPS8 element with material 1.
    model.materials.push(Material {
        name: "EL".into(),
        ..Material::default()
    });
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model
        .add_element(1, ElementType::CPS8, (0..8).collect())
        .unwrap();
    model.steps.push(step_with_requests(&["U"], &[]));

    // Mesh text as written by CCX (2C block through the element -3).
    let element_end = lines
        .iter()
        .enumerate()
        .skip(start)
        .filter(|(_, line)| line.trim_start().starts_with("-3"))
        .nth(1)
        .map(|(index, _)| index)
        .unwrap();
    let expected_mesh = lines[start..=element_end].join("\n");

    // DISP block.
    let disp_start = lines
        .iter()
        .position(|l| l.starts_with(" -4  DISP"))
        .unwrap();
    let pstep = lines[..disp_start]
        .iter()
        .rposition(|l| l.starts_with("    1PSTEP"))
        .unwrap();
    let data_start = disp_start + 5;
    let disp_end = lines[data_start..]
        .iter()
        .position(|l| l.trim_start().starts_with("-3"))
        .map(|offset| data_start + offset)
        .unwrap();
    for (offset, line) in lines[data_start..disp_end].iter().enumerate() {
        let id: i32 = line[3..13].trim().parse().unwrap();
        assert_eq!(id, offset as i32 + 1);
        displacements[offset] = [
            line[13..25].trim().parse().unwrap(),
            line[25..37].trim().parse().unwrap(),
            line[37..49].trim().parse().unwrap(),
        ];
    }
    let expected_disp = lines[pstep..=disp_end].join("\n");

    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements,
            reactions: vec![[0.0; 3]; 8],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    };

    let path = temp_path("reference_oneel.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert!(text.contains(&expected_mesh), "mesh block differs");
    assert!(text.contains(&expected_disp), "DISP block differs");
}

/// `-4` block names in the order they appear in the file.
fn result_blocks(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|line| line.starts_with(" -4  "))
        .map(|line| line[5..].split_whitespace().next().unwrap_or(""))
        .collect()
}

/// The result blocks are selected by the `*NODE FILE` / `*EL FILE` keys, like
/// the `filab` tests in `src/frd.c`.  A deck without those requests gets only
/// the mesh.
#[test]
fn frd_result_blocks_follow_the_file_requests() {
    let path = temp_path("requests.frd");

    let mut model = model_with_requests();
    model.steps[0].output.node_file.clear();
    model.steps[0].output.el_file.clear();
    let options = FrdOptions {
        stress_per_integration_point: true,
        ..FrdOptions::default()
    };
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    assert!(result_blocks(&std::fs::read_to_string(&path).unwrap()).is_empty());

    let mut model = model_with_requests();
    model.steps[0].output.node_file = vec![request_with_keys(&["U"])];
    model.steps[0].output.el_file.clear();
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    assert_eq!(
        result_blocks(&std::fs::read_to_string(&path).unwrap()),
        vec!["DISP"]
    );

    let mut model = model_with_requests();
    model.steps[0].output.node_file = vec![request_with_keys(&["RF"])];
    model.steps[0].output.el_file.clear();
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    assert_eq!(
        result_blocks(&std::fs::read_to_string(&path).unwrap()),
        vec!["FORC"]
    );

    let mut model = model_with_requests();
    model.steps[0].output.node_file.clear();
    model.steps[0].output.el_file = vec![request_with_keys(&["S"])];
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    // `src/noelfiles.f`: a stress request implies the error estimator unless
    // the card carries `NOE`.
    assert_eq!(
        result_blocks(&std::fs::read_to_string(&path).unwrap()),
        vec!["STRESS", "ERROR"]
    );

    let mut model = model_with_requests();
    model.steps[0].output.node_file.clear();
    model.steps[0].output.el_file = vec![request_with_keys(&["S", "NOE"])];
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    assert_eq!(
        result_blocks(&std::fs::read_to_string(&path).unwrap()),
        vec!["STRESS"]
    );

    // Ordering per `src/frd.c`: DISP, STRESS, FORC, ERROR (the error block is
    // written last and is implied by the stress request).
    let model = model_with_requests();
    write_frd_with_modes(&path, &model, &[result()], &[], &options).unwrap();
    assert_eq!(
        result_blocks(&std::fs::read_to_string(&path).unwrap()),
        vec!["DISP", "STRESS", "FORC", "ERROR"]
    );
}

/// The `FORC` block of `test/oneel.frd.ref` is reproduced verbatim from the
/// reactions of the model (`*NODE FILE, RF` in `oneel.inp`).
#[test]
fn frd_forc_block_matches_reference() {
    let reference = std::fs::read_to_string("../../../test/oneel.frd.ref").unwrap();
    let lines: Vec<&str> = reference.lines().collect();

    let start = lines.iter().position(|l| l.starts_with("    2C")).unwrap();
    let mut model = Model::new();
    for line in &lines[start + 1..] {
        if line.trim_start().starts_with("-3") {
            break;
        }
        let id: i32 = line[3..13].trim().parse().unwrap();
        let x = [
            line[13..25].trim().parse::<f64>().unwrap(),
            line[25..37].trim().parse::<f64>().unwrap(),
            line[37..49].trim().parse::<f64>().unwrap(),
        ];
        model.add_node(id, x).unwrap();
    }
    model.steps.push(step_with_requests(&["RF"], &[]));

    let forc_start = lines
        .iter()
        .position(|l| l.starts_with(" -4  FORC"))
        .expect("reference FORC block");
    let forc_end = lines[forc_start..]
        .iter()
        .position(|l| l.trim_start().starts_with("-3"))
        .map(|offset| forc_start + offset)
        .expect("end of FORC block");
    let expected = lines[forc_start..=forc_end].join("\n");

    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    let mut data_lines = 0;
    for line in &lines[forc_start + 5..forc_end] {
        let id: i32 = line[3..13].trim().parse().unwrap();
        reactions[id as usize - 1] = [
            line[13..25].trim().parse().unwrap(),
            line[25..37].trim().parse().unwrap(),
            line[37..49].trim().parse().unwrap(),
        ];
        data_lines += 1;
    }
    assert_eq!(data_lines, model.nodes.len());

    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions,
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    };

    let path = temp_path("reference_oneel_forc.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let actual_start = text.find(" -4  FORC").expect("FORC block");
    let actual_end = text[actual_start..]
        .find("\n -3")
        .map(|offset| actual_start + offset + 4)
        .expect("end of FORC block");
    assert_eq!(&text[actual_start..actual_end], expected);
}

// ---------------------------------------------------------------------------
// Network / CFD blocks and output filters
// ---------------------------------------------------------------------------

fn request_with_selection(
    keys: &[&str],
    node_set: Option<Vec<usize>>,
    element_set: Option<Vec<usize>>,
    frequency: usize,
) -> OutputRequest {
    OutputRequest {
        keys: keys.iter().map(|key| (*key).to_string()).collect(),
        node_set,
        element_set,
        frequency,
        ..request()
    }
}

fn network_model() -> Model {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [0.5, 0.0, 0.0]),
        (3, [1.0, 0.0, 0.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model.add_element(1, ElementType::D, vec![0, 1, 2]).unwrap();
    model.steps.push(Step {
        output: StepOutput {
            node_file: vec![request_with_keys(&["MF", "PT", "PS", "DEPT", "TT", "TS"])],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    model
}

fn network_result() -> StepResult {
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            // [mass flow, pressure/depth, temperature]
            displacements: vec![[10.0, 20.0, 30.0], [40.0, 0.0, 0.0], [50.0, 60.0, 70.0]],
            reactions: vec![[0.0; 3]; 3],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: vec![30.0, 0.0, 70.0],
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    }
}

#[test]
fn network_blocks_follow_frd_c_layout() {
    let model = network_model();
    let path = temp_path("network.frd");
    write_frd(&path, &model, &[network_result()]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    // `src/frd.c`: a genuine three-node network element is type 12 with
    // connectivity `1, 3, 2`.
    assert!(text.contains(" -1         1   12    0    0\n"));
    assert!(text.contains(" -2         1         3         2\n"));

    for header in [
        " -4  TOTEMP      1    1",
        " -5  TT          1    1    0    0",
        " -4  MAFLOW      1    1",
        " -5  MF          1    1    0    0",
        " -4  TOPRES      1    1",
        " -5  PT          1    1    0    0",
        " -4  STPRES      1    1",
        " -5  PS          1    1    0    0",
        " -4  DEPTH       1    1",
        " -5  DEPTH       1    1    0    0",
        " -4  STTEMP      1    1",
        " -5  TS          1    1    0    0",
    ] {
        assert!(text.contains(header), "missing {header}");
    }
    // MAFLOW uses component 0, pressures component 1, temperatures 2.
    assert!(text.contains(" -1         1 1.00000E+01\n"));
    assert!(text.contains(" -1         1 2.00000E+01\n"));
    assert!(text.contains(" -1         1 3.00000E+01\n"));
}

fn cfd_model() -> Model {
    let mut model = Model::new();
    for index in 0..8_i32 {
        let x = [f64::from(index), 0.0, 0.0];
        model.add_node(index + 1, x).unwrap();
    }
    model
        .add_element(1, ElementType::F3D8, (0..8).collect())
        .unwrap();
    model.steps.push(Step {
        output: StepOutput {
            node_file: vec![request_with_keys(&["VF", "PSF", "TSF"])],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    model
}

#[test]
fn cfd_blocks_follow_frdfluidfem_layout() {
    let model = cfd_model();
    let mut result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[1.0, 2.0, 3.0]; 8],
            reactions: vec![[4.0, 0.0, 0.0]; 8],
            velocities: vec![[1.0, 2.0, 3.0]; 8],
            accelerations: vec![[0.0; 3]; 8],
            temperatures: vec![300.0; 8],
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    };
    result.nodal.velocities = result.nodal.displacements.clone();
    let path = temp_path("cfd.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    // `src/frdfluidfem.f` leaves the `2C`/`3C` entity count blank.
    let node_header = text
        .lines()
        .find(|line| line.starts_with("    2C"))
        .unwrap();
    assert_eq!(node_header.len(), 74);
    assert_eq!(&node_header[24..36], "            ");
    assert!(text.contains(" -1         1    1    0    0\n"));
    assert!(text.contains(
        " -2         1         2         3         4         5         6         7         8\n"
    ));

    for header in [
        " -4  V3DF        4    1",
        " -5  V1          1    2    1    0",
        " -4  PS3DF       1    1",
        " -5  PS          1    1    0    0",
        " -4  TS3DF       1    1",
        " -5  TS          1    1    0    0",
    ] {
        assert!(text.contains(header), "missing {header}");
    }
    assert!(text.contains(" -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n"));
    assert!(text.contains(" -1         1 4.00000E+00\n"));
    assert!(text.contains(" -1         1 3.00000E+02\n"));
}

#[test]
fn nset_and_frequency_select_the_frd_records() {
    let mut model = model_with_requests();
    model.steps[0].output.node_file =
        vec![request_with_selection(&["U"], Some(vec![0, 1]), None, 2)];
    model.steps[0].output.el_file.clear();
    let first = StepResult {
        increment: 1,
        time: 0.5,
        ..result()
    };
    let second = StepResult {
        increment: 2,
        time: 1.0,
        ..result()
    };
    let path = temp_path("selection.frd");
    write_frd(&path, &model, &[first, second]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert_eq!(text.matches(" -4  DISP").count(), 1);
    let header = text
        .lines()
        .enumerate()
        .find(|(_, line)| line.starts_with(" -4  DISP"))
        .map(|(index, _)| text.lines().nth(index - 1).unwrap())
        .unwrap();
    assert_eq!(header[24..36].trim(), "2");
    assert!(text.contains(" -1         1 0.00000E+00 0.00000E+00 0.00000E+00\n"));
    assert!(text.contains(" -1         2 1.00000E+00 0.00000E+00 0.00000E+00\n"));
    // Nodes outside NSET are not written to the result block.
    let disp_block = text.split(" -4  DISP").nth(1).unwrap();
    assert!(!disp_block.contains(" -1         3 "));
}

#[test]
fn elset_limits_the_element_derived_nodal_blocks() {
    let mut model = Model::new();
    for index in 0..16_i32 {
        model
            .add_node(index + 1, [f64::from(index), 0.0, 0.0])
            .unwrap();
    }
    model
        .add_element(1, ElementType::C3D8R, (0..8).collect())
        .unwrap();
    model
        .add_element(2, ElementType::C3D8R, (8..16).collect())
        .unwrap();
    model.steps.push(Step {
        output: StepOutput {
            el_file: vec![request_with_selection(&["S"], None, Some(vec![0]), 1)],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let elements = model
        .elements
        .iter()
        .enumerate()
        .map(|(index, _)| ElementResult {
            element: index,
            integration_points: vec![IntegrationPointResult {
                point: [0.0; 3],
                strain: [0.0; 6],
                stress: [1.0, 2.0, 3.0, 0.0, 0.0, 0.0],
                energy: 0.0,
            }],
        })
        .collect();
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; 16],
            reactions: vec![[0.0; 3]; 16],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements,
        total_force: [0.0; 3],
    };
    let path = temp_path("elset.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let header = text
        .lines()
        .enumerate()
        .find(|(_, line)| line.starts_with(" -4  STRESS"))
        .map(|(index, _)| text.lines().nth(index - 1).unwrap())
        .unwrap();
    assert_eq!(header[24..36].trim(), "8");
}
