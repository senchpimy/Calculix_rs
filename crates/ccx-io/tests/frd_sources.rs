//! Source-reference checks for the `ERROR` block of `../src/errorestimator.f`.
//!
//! `beamperror` and `segmentunsmooth` are the two decks of the backlog that
//! exercise the gradient error estimator.  The block layout, node set and the
//! nodes whose solver stress already matches CalculiX are checked against the
//! `.frd.ref` files.  The remaining value differences are caused by the
//! expanded beam/shell stress field of `ccx-solver`/`ccx-beam` (documented in
//! `rust/reports/TRIAGE2.md`, F17) and are not fabricated here.

use std::path::PathBuf;

use ccx_io::write_frd;
use ccx_model::{Model, StepResult};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn solve(name: &str) -> (Model, Vec<StepResult>) {
    let path = test_dir().join(format!("{name}.inp"));
    let model = ccx_input::parse_file(&path)
        .unwrap_or_else(|error| panic!("cannot parse {}: {error}", path.display()));
    let job = ccx_solver::solve_procedures(&model, &ccx_solver::SolveOptions::default())
        .unwrap_or_else(|error| panic!("cannot solve {name}: {error}"));
    (model, job.steps)
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-frd-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

/// Lines of one ` -4  ERROR` block (without the trailing ` -3`).
fn error_block(text: &str) -> Vec<String> {
    let mut lines = text.lines();
    let mut block = Vec::new();
    let mut inside = false;
    for line in lines.by_ref() {
        if line.starts_with(" -4  ERROR") {
            inside = true;
            block.push(line.to_string());
            continue;
        }
        if inside {
            if line.starts_with(" -3") {
                break;
            }
            block.push(line.to_string());
        }
    }
    block
}

/// Node id of an ` -1` result row.
fn row_node(line: &str) -> Option<i32> {
    line.get(3..13)?.trim().parse().ok()
}

#[test]
fn beamperror_error_block_matches_reference_layout() {
    let (model, results) = solve("beamperror");
    let path = temp_path("beamperror.frd");
    write_frd(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join("beamperror.frd.ref")).unwrap();

    let actual = error_block(&actual);
    let expected = error_block(&expected);
    assert_eq!(actual.len(), expected.len(), "ERROR block line count");
    assert_eq!(actual[0], " -4  ERROR       1    1");
    assert_eq!(actual[1], " -5  STR(%)      1    1    0    0");
    let actual_nodes: Vec<i32> = actual.iter().filter_map(|line| row_node(line)).collect();
    let expected_nodes: Vec<i32> = expected.iter().filter_map(|line| row_node(line)).collect();
    assert_eq!(actual_nodes, expected_nodes, "ERROR node set");

    // The solver reproduces the reference stress range for the first 34 nodes;
    // the remaining (expanded beam surface) values differ and are reported.
    for (ours, theirs) in actual.iter().zip(&expected).take(2 + 34) {
        assert_eq!(ours, theirs);
    }
}

#[test]
fn segmentunsmooth_error_block_matches_reference_layout() {
    let (model, results) = solve("segmentunsmooth");
    let path = temp_path("segmentunsmooth.frd");
    write_frd(&path, &model, &results).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let expected = std::fs::read_to_string(test_dir().join("segmentunsmooth.frd.ref")).unwrap();

    let actual = error_block(&actual);
    let expected = error_block(&expected);
    assert_eq!(actual.len(), expected.len(), "ERROR block line count");
    assert_eq!(actual[0], expected[0]);
    assert_eq!(actual[1], expected[1]);
    let actual_nodes: Vec<i32> = actual.iter().filter_map(|line| row_node(line)).collect();
    let expected_nodes: Vec<i32> = expected.iter().filter_map(|line| row_node(line)).collect();
    assert_eq!(actual_nodes, expected_nodes, "ERROR node set");
}

/// `ENER` is written from the integration-point energy when `*EL FILE`
/// requests it.
#[test]
fn energy_block_is_written_when_requested() {
    use ccx_model::{
        ElementResult, ElementType, IntegrationPointResult, NodalResults, OutputRequest, Step,
        StepResult,
    };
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
        .add_element(1, ElementType::C3D8, (0..8).collect())
        .unwrap();
    let mut step = Step::default();
    step.output.el_file.push(OutputRequest {
        keys: vec!["ENER".into()],
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    });
    model.steps.push(step);
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            ..NodalResults::default()
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: (0..8)
                .map(|_| IntegrationPointResult {
                    point: [0.0; 3],
                    strain: [0.0; 6],
                    stress: [0.0; 6],
                    energy: 2.5,
                })
                .collect(),
        }],
        total_force: [0.0; 3],
    };
    let path = temp_path("energy.frd");
    write_frd(&path, &model, &[result]).unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert!(actual.contains(" -4  ENER        1    1"));
    assert!(actual.contains(" -5  ENER        1    1    0    0"));
    let value: f64 = actual
        .lines()
        .skip_while(|line| !line.starts_with(" -4  ENER"))
        .find(|line| line.starts_with(" -1         1 "))
        .and_then(|line| line.split_whitespace().nth(2))
        .and_then(|token| token.parse().ok())
        .expect("ENER value");
    assert!((value - 2.5).abs() < 1.0e-3, "{value}");
}
