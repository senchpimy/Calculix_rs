//! Tests for [`write_frd_nodal`] (stresses extrapolated to the nodes).

use std::path::PathBuf;

use ccx_io::{Extrapolation, FrdOptions, write_frd_nodal};
use ccx_model::{
    ElementResult, ElementType, IntegrationPointResult, Model, NodalResults, Section, StepResult,
};

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-frdnodal-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn ip(point: [f64; 3], stress: [f64; 6]) -> IntegrationPointResult {
    IntegrationPointResult {
        point,
        strain: [0.0; 6],
        stress,
        energy: 0.0,
    }
}

fn result(elements: Vec<ElementResult>, displacements: Vec<[f64; 3]>) -> StepResult {
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            reactions: vec![[0.0; 3]; displacements.len()],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            displacements,
            temperatures: Vec::new(),
        },
        elements,
        total_force: [0.0; 3],
    }
}

/// Two unit bricks sharing the `z = 1` face, each with a constant stress.
fn stacked_bricks(first: [f64; 6], second: [f64; 6]) -> (Model, StepResult) {
    let mut nodes = Vec::new();
    for z in [0.0, 1.0] {
        nodes.push([0.0, 0.0, z]);
        nodes.push([1.0, 0.0, z]);
        nodes.push([1.0, 1.0, z]);
        nodes.push([0.0, 1.0, z]);
    }
    let z = 2.0;
    nodes.push([0.0, 0.0, z]);
    nodes.push([1.0, 0.0, z]);
    nodes.push([1.0, 1.0, z]);
    nodes.push([0.0, 1.0, z]);
    let mut model = Model::new();
    for (index, x) in nodes.iter().enumerate() {
        model.add_node(index as i32 + 1, *x).unwrap();
    }
    model.materials.push(ccx_model::Material {
        name: "EL".into(),
        ..ccx_model::Material::default()
    });
    model.sections.push(Section::Solid {
        elements: vec![0, 1],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model
        .add_element(1, ElementType::C3D8R, (0..8).collect())
        .unwrap();
    model
        .add_element(2, ElementType::C3D8R, vec![4, 5, 6, 7, 8, 9, 10, 11])
        .unwrap();
    let result = result(
        vec![
            ElementResult {
                element: 0,
                integration_points: vec![ip([0.5, 0.5, 0.5], first)],
            },
            ElementResult {
                element: 1,
                integration_points: vec![ip([0.5, 0.5, 1.5], second)],
            },
        ],
        vec![[0.0; 3]; 12],
    );
    (model, result)
}

struct StressBlock {
    count: usize,
    nodes: Vec<(i32, [f64; 6])>,
}

fn parse_stress_blocks(text: &str) -> Vec<StressBlock> {
    let lines: Vec<&str> = text.lines().collect();
    let mut blocks = Vec::new();
    for (index, line) in lines.iter().enumerate() {
        if !line.starts_with(" -4  STRESS") {
            continue;
        }
        // The 100CL line immediately precedes the -4 record.
        let header = lines[index - 1];
        assert!(header.starts_with("  100CL"), "missing 100CL header");
        let count: usize = header[24..36].trim().parse().unwrap();
        let mut nodes = Vec::new();
        let mut cursor = index + 1;
        while lines[cursor].starts_with(" -5") {
            cursor += 1;
        }
        while lines[cursor].trim_start() != "-3" {
            let line = lines[cursor];
            let id: i32 = line[3..13].trim().parse().unwrap();
            let mut values = [0.0; 6];
            for (c, value) in values.iter_mut().enumerate() {
                let start = 13 + 12 * c;
                *value = line[start..start + 12].trim().parse().unwrap();
            }
            nodes.push((id, values));
            cursor += 1;
        }
        blocks.push(StressBlock { count, nodes });
    }
    blocks
}

/// Regression: exactly one `STRESS` block, one nodal record per node and the
/// `100CL` count equal to the number of nodes.
#[test]
fn frd_nodal_has_one_stress_block_with_nodal_entries_and_correct_count() {
    let (model, result) = stacked_bricks([100.0; 6], [200.0; 6]);
    let path = temp_path("regression.frd");
    write_frd_nodal(&path, &model, &[result], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert_eq!(text.matches(" -4  STRESS      6    1").count(), 1);
    assert_eq!(text.matches(" -4  DISP").count(), 1);
    assert!(text.ends_with(" 9999\n"));

    let blocks = parse_stress_blocks(&text);
    assert_eq!(blocks.len(), 1);
    assert_eq!(blocks[0].count, 12);
    assert_eq!(blocks[0].nodes.len(), 12);
    assert_eq!(
        blocks[0]
            .nodes
            .iter()
            .map(|(id, _)| *id)
            .collect::<Vec<_>>(),
        (1..=12).collect::<Vec<_>>()
    );
}

#[test]
fn frd_nodal_averages_shared_nodes() {
    let (model, result) = stacked_bricks([10.0; 6], [30.0; 6]);
    let path = temp_path("average.frd");
    write_frd_nodal(&path, &model, &[result], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let blocks = parse_stress_blocks(&text);
    let nodes = &blocks[0].nodes;
    for (id, values) in nodes {
        let want = match id {
            1..=4 => 10.0,
            5..=8 => 20.0,
            _ => 30.0,
        };
        for value in values {
            assert!((value - want).abs() < 1e-5, "node {id}: {value} != {want}");
        }
    }
}

#[test]
fn frd_nodal_writes_frd_component_order() {
    // Model order [xx, yy, zz, xy, xz, yz] must become
    // SXX SYY SZZ SXY SYZ SZX in the file.
    let mut model = Model::new();
    let nodes = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    for (index, x) in nodes.iter().enumerate() {
        model.add_node(index as i32 + 1, *x).unwrap();
    }
    model
        .add_element(1, ElementType::CPS4, (0..4).collect())
        .unwrap();
    let stress = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let result = result(
        vec![ElementResult {
            element: 0,
            integration_points: vec![
                ip([0.2, 0.2, 0.0], stress),
                ip([0.8, 0.2, 0.0], stress),
                ip([0.8, 0.8, 0.0], stress),
                ip([0.2, 0.8, 0.0], stress),
            ],
        }],
        vec![[0.0; 3]; 4],
    );
    let path = temp_path("order.frd");
    write_frd_nodal(&path, &model, &[result], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(
        " -1         1 1.00000E+00 2.00000E+00 3.00000E+00 4.00000E+00 6.00000E+00 5.00000E+00"
    ));
    // A two dimensional model still writes all six components.
    let blocks = parse_stress_blocks(&text);
    assert_eq!(blocks[0].nodes[0].1, [1.0, 2.0, 3.0, 4.0, 6.0, 5.0]);
}

#[test]
fn frd_nodal_options_can_suppress_blocks() {
    let (model, result) = stacked_bricks([1.0; 6], [2.0; 6]);
    let path = temp_path("stress_only.frd");
    write_frd_nodal(
        &path,
        &model,
        &[result],
        &FrdOptions {
            method: Extrapolation::NodalAverage,
            write_displacements: false,
            write_stress: true,
            ..FrdOptions::default()
        },
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(!text.contains(" -4  DISP"));
    assert_eq!(text.matches(" -4  STRESS").count(), 1);

    let (model, result) = stacked_bricks([1.0; 6], [2.0; 6]);
    let path = temp_path("disp_only.frd");
    write_frd_nodal(
        &path,
        &model,
        &[result],
        &FrdOptions {
            method: Extrapolation::NodalAverage,
            write_displacements: true,
            write_stress: false,
            ..FrdOptions::default()
        },
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" -4  DISP"));
    assert!(!text.contains(" -4  STRESS"));
}

#[test]
fn frd_nodal_writes_one_stress_block_per_result() {
    let (model, first) = stacked_bricks([1.0; 6], [2.0; 6]);
    let (_, mut second) = stacked_bricks([3.0; 6], [4.0; 6]);
    second.increment = 2;
    second.time = 2.0;
    let path = temp_path("two_results.frd");
    write_frd_nodal(&path, &model, &[first, second], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches(" -4  STRESS").count(), 2);
    assert_eq!(parse_stress_blocks(&text).len(), 2);
}

#[test]
fn frd_nodal_is_deterministic() {
    let (model, result) = stacked_bricks([1.25; 6], [2.5; 6]);
    let first = temp_path("first.frd");
    let second = temp_path("second.frd");
    write_frd_nodal(
        &first,
        &model,
        std::slice::from_ref(&result),
        &FrdOptions::default(),
    )
    .unwrap();
    write_frd_nodal(&second, &model, &[result], &FrdOptions::default()).unwrap();
    assert_eq!(
        std::fs::read(&first).unwrap(),
        std::fs::read(&second).unwrap()
    );
}

#[test]
fn frd_nodal_reports_extrapolation_errors() {
    let empty = Model::new();
    let path = temp_path("empty.frd");
    let error = write_frd_nodal(
        &path,
        &empty,
        &[StepResult::default()],
        &FrdOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
}
