//! Golden-format and selection tests for the `.dat` writer.

use std::path::PathBuf;

use ccx_io::{DatOptions, format_e12, format_f6, write_dat, write_dat_with_options};
use ccx_model::{
    ElementResult, ElementType, IntegrationPointResult, Model, NodalResults, OutputRequest, Step,
    StepOutput, StepResult,
};

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-tests-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn request(
    keys: &[&str],
    node_set: Option<Vec<usize>>,
    element_set: Option<Vec<usize>>,
) -> OutputRequest {
    OutputRequest {
        keys: keys.iter().map(|key| key.to_string()).collect(),
        node_set,
        element_set,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    }
}

/// Six nodes, one C3D6: a three dimensional model.
fn wedge_model() -> Model {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, [1.0, 0.0, 1.0]),
        (6, [0.0, 1.0, 1.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(10, ElementType::C3D6, vec![0, 1, 2, 3, 4, 5])
        .unwrap();
    model
}

fn tetra_result(displacements: Vec<[f64; 3]>, reactions: Vec<[f64; 3]>) -> StepResult {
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
            temperatures: Vec::new(),
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: vec![IntegrationPointResult {
                point: [0.25, 0.25, 0.25],
                strain: [0.0; 6],
                stress: [100.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                energy: 0.0,
            }],
        }],
        total_force: [0.0; 3],
    }
}

fn with_node_request(model: &mut Model, keys: &[&str]) {
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request(keys, None, None)],
            ..StepOutput::default()
        },
        ..Step::default()
    });
}

#[test]
fn dat_golden_u_and_rf_blocks() {
    let mut model = wedge_model();
    with_node_request(&mut model, &[]);
    let result = tetra_result(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, -2.5, 3.25],
            [1.0e-6, 0.0, 0.0],
            [-1.0e6, 2.0e-7, 0.0],
            [0.5, 0.25, -1.25],
            [-0.125, 0.0625, -0.0625],
        ],
        vec![
            [-1.0, 0.5, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.25, -0.5, 1.0],
            [0.0, 0.0, -2.0],
        ],
    );

    let path = temp_path("golden.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    let expected = concat!(
        "\n",
        "                        S T E P       1\n",
        "\n\n",
        "                                INCREMENT     1\n",
        "\n\n",
        " displacements (vx,vy,vz) for set NALL and time  0.1000000E+01\n",
        "\n",
        "         1  0.000000E+00  0.000000E+00  0.000000E+00\n",
        "         2  1.000000E+00 -2.500000E+00  3.250000E+00\n",
        "         3  1.000000E-06  0.000000E+00  0.000000E+00\n",
        "         4 -1.000000E+06  2.000000E-07  0.000000E+00\n",
        "         5  5.000000E-01  2.500000E-01 -1.250000E+00\n",
        "         6 -1.250000E-01  6.250000E-02 -6.250000E-02\n",
        "\n",
        " forces (fx,fy,fz) for set NALL and time  0.1000000E+01\n",
        "\n",
        "         1 -1.000000E+00  5.000000E-01  0.000000E+00\n",
        "         2  2.000000E+00  0.000000E+00  0.000000E+00\n",
        "         3  0.000000E+00  0.000000E+00  0.000000E+00\n",
        "         4  0.000000E+00  0.000000E+00  0.000000E+00\n",
        "         5  2.500000E-01 -5.000000E-01  1.000000E+00\n",
        "         6  0.000000E+00  0.000000E+00 -2.000000E+00\n",
    );
    assert_eq!(text, expected);

    // Without the step header the increment block still appears.
    let path_no_header = temp_path("golden_no_header.dat");
    write_dat_with_options(
        &path_no_header,
        &model,
        &[tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6])],
        &DatOptions {
            print_step_header: false,
        },
    )
    .unwrap();
    let text_no_header = std::fs::read_to_string(&path_no_header).unwrap();
    assert!(!text_no_header.contains("S T E P"));
    assert!(text_no_header.contains("INCREMENT     1"));
}

#[test]
fn number_format_edge_cases() {
    assert_eq!(format_e12(0.0), " 0.000000E+00");
    assert_eq!(format_e12(-0.0), "-0.000000E+00");
    assert_eq!(format_e12(-1.2345678), "-1.234568E+00");
    assert_eq!(format_e12(1.0e-120), " 1.000000E-120");
    assert_eq!(format_e12(1.0e120), " 1.000000E+120");
    assert_eq!(format_e12(9.9999999e-7), " 1.000000E-06");

    assert_eq!(format_f6(0.0), " 0.000000");
    assert_eq!(format_f6(-0.0), "-0.000000");
    assert_eq!(format_f6(-2.5), "-2.500000");
    assert_eq!(format_f6(1.0e6), " 1000000.000000");
    assert_eq!(format_f6(1.0e-7), " 0.000000");
}

#[test]
fn plane_models_use_three_dimensional_components() {
    // CalculiX expands plane stress/strain elements to three dimensions
    // (`gen3delem.f`) and `allocation.f` sets `mi(2)=3`, so the reference
    // writes three displacement/force components and six stress components
    // for CPS*/CPE*/CAX* as well (`../test/planestrain.dat.ref`).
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
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request(&[], None, None)],
            el_print: vec![request(&[], None, None)],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 4.0, 0.0]],
            reactions: vec![[0.0, 0.0, 0.0]; 3],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: vec![IntegrationPointResult {
                point: [0.0, 0.0, 0.0],
                strain: [0.0; 6],
                stress: [10.0, -20.0, 30.0, 40.0, 50.0, 60.0],
                energy: 0.0,
            }],
        }],
        total_force: [0.0; 3],
    };

    let path = temp_path("plane.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert!(text.contains(" displacements (vx,vy,vz) for set NALL and time"));
    assert!(text.contains(" forces (fx,fy,fz) for set NALL and time"));
    assert!(
        text.contains(" stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time")
    );
    assert!(text.contains("         2  1.000000E+00  2.000000E+00  0.000000E+00\n"));
    assert!(
        text.contains(
            "         1   1  1.000000E+01 -2.000000E+01  3.000000E+01  4.000000E+01  5.000000E+01  6.000000E+01\n"
        )
    );
}

#[test]
fn requests_print_only_selected_entities() {
    let mut model = wedge_model();
    model.node_sets.insert("PICK".to_string(), vec![1]);
    model.element_sets.insert("PICKE".to_string(), vec![0]);
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request(&["U"], Some(vec![1]), None)],
            el_print: vec![request(&["S"], None, Some(vec![0]))],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let result = tetra_result(
        vec![[1.0; 3], [2.0; 3], [3.0; 3], [4.0; 3], [5.0; 3], [6.0; 3]],
        vec![[0.0; 3]; 6],
    );
    let path = temp_path("selection.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert!(text.contains(" displacements (vx,vy,vz) for set PICK and time"));
    assert!(
        text.contains(
            " stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set PICKE and time"
        )
    );
    assert!(!text.contains(" forces "));
    assert!(text.contains("         2  2.000000E+00  2.000000E+00  2.000000E+00\n"));
    assert!(!text.contains("         1  1.000000E+00"));
    assert!(!text.contains("         3  3.000000E+00"));
    assert!(text.contains("        10   1  1.000000E+02"));
}

#[test]
fn frequency_filters_increments() {
    let mut model = wedge_model();
    let mut req = request(&["U"], None, None);
    req.frequency = 2;
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![req],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    // Increment 1 is neither a multiple of the frequency nor the last
    // increment, so it is not written at all (not even the banner).
    let mut first = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    first.increment = 1;
    let mut second = first.clone();
    second.increment = 2;

    let path = temp_path("frequency.dat");
    write_dat(&path, &model, &[first, second]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(!text.contains("INCREMENT     1"));
    assert!(text.contains("INCREMENT     2"));
    assert!(text.contains(" displacements "));
    assert!(!text.contains(" forces "));
}

#[test]
fn empty_results_write_empty_file() {
    let model = wedge_model();
    let path = temp_path("empty.dat");
    write_dat(&path, &model, &[]).unwrap();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "");
}

/// Rebuild the results of `test/c3d6.dat.ref` from the reference file itself
/// and check that the writer reproduces it byte for byte.
#[test]
fn matches_reference_dat_file() {
    use ccx_model::{Element, ElementResult, IntegrationPointResult};

    let reference = std::fs::read_to_string("../../../test/c3d6.dat.ref").unwrap();
    let lines: Vec<&str> = reference.lines().collect();

    let mut displacements = Vec::new();
    let mut reactions = Vec::new();
    let mut elements: Vec<ElementResult> = Vec::new();
    let mut current: Option<ElementResult> = None;

    for line in &lines {
        if line.starts_with(" displacements") {
            continue;
        }
        if line.starts_with(" forces") {
            continue;
        }
        if line.starts_with(" stresses") {
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.is_empty() {
            continue;
        }
        match tokens.len() {
            // node id + three components
            4 => {
                let id: i32 = tokens[0].parse().unwrap();
                let values = [
                    tokens[1].parse::<f64>().unwrap(),
                    tokens[2].parse::<f64>().unwrap(),
                    tokens[3].parse::<f64>().unwrap(),
                ];
                if displacements.len() < 16 {
                    assert_eq!(id, displacements.len() as i32 + 1);
                    displacements.push(values);
                } else {
                    assert_eq!(id, reactions.len() as i32 + 1);
                    reactions.push(values);
                }
            }
            // element id + integration point + six components
            8 => {
                let id: i32 = tokens[0].parse().unwrap();
                let ip: usize = tokens[1].parse().unwrap();
                let stress = [
                    tokens[2].parse::<f64>().unwrap(),
                    tokens[3].parse::<f64>().unwrap(),
                    tokens[4].parse::<f64>().unwrap(),
                    tokens[5].parse::<f64>().unwrap(),
                    tokens[6].parse::<f64>().unwrap(),
                    tokens[7].parse::<f64>().unwrap(),
                ];
                if current
                    .as_ref()
                    .is_none_or(|entry| entry.element != (id - 7) as usize)
                {
                    if let Some(entry) = current.take() {
                        elements.push(entry);
                    }
                    current = Some(ElementResult {
                        element: (id - 7) as usize,
                        integration_points: Vec::new(),
                    });
                }
                let entry = current.as_mut().unwrap();
                assert_eq!(ip, entry.integration_points.len() + 1);
                entry.integration_points.push(IntegrationPointResult {
                    point: [0.0; 3],
                    strain: [0.0; 6],
                    stress,
                    energy: 0.0,
                });
            }
            _ => {}
        }
    }
    if let Some(entry) = current {
        elements.push(entry);
    }

    let mut model = Model::new();
    for id in 1..=16 {
        model.add_node(id, [0.0; 3]).unwrap();
    }
    for (offset, id) in (7..=12).enumerate() {
        model.elements.push(Element {
            id,
            etype: ElementType::C3D6,
            nodes: vec![0; 6],
            elset: None,
        });
        model.element_map.insert(id, offset);
    }
    model.node_sets.insert("GLOBAL".into(), (0..16).collect());
    model
        .element_sets
        .insert("OUT_CONT".into(), (0..6).collect());
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request(&[], Some((0..16).collect()), None)],
            el_print: vec![request(&[], None, Some((0..6).collect()))],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements,
            reactions,
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements,
        total_force: [0.0; 3],
    };

    let path = temp_path("reference_c3d6.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text, reference);
}

/// Two increments of one step with a coarser output frequency: the last
/// increment must be printed even when it is not a multiple of FREQUENCY
/// (`nonlingeo.c` flushes the remaining `jprint` after the increment loop).
#[test]
fn dat_prints_last_increment_regardless_of_frequency() {
    let mut model = wedge_model();
    let mut req = request(&["S"], None, Some(vec![0]));
    req.frequency = 100;
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![req],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let mut first = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    first.increment = 1;
    let mut last = first.clone();
    last.increment = 2;

    let path = temp_path("frequency_last.dat");
    write_dat(&path, &model, &[first, last]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches("INCREMENT").count(), 1);
    assert_eq!(text.matches("stresses").count(), 1);
    assert!(text.contains("INCREMENT     2"));
}

/// `FREQUENCY=0` suppresses the request completely, even for the last
/// increment (CalculiX does not even register the request).
#[test]
fn dat_frequency_zero_suppresses_output() {
    let mut model = wedge_model();
    let mut node = request(&["U"], None, None);
    node.frequency = 0;
    let mut elem = request(&["S"], None, Some(vec![0]));
    elem.frequency = 0;
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![node],
            el_print: vec![elem],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    let path = temp_path("frequency_zero.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(
        !text.contains("displacements"),
        "unexpected output:\n{text}"
    );
    assert!(!text.contains("stresses"), "unexpected output:\n{text}");
}

/// A frequency of 2 prints increments 2 and 4 (the last) of a four increment
/// step, not increments 1 and 3 only.
#[test]
fn dat_frequency_prints_multiples_and_last() {
    let mut model = wedge_model();
    let mut req = request(&["S"], None, Some(vec![0]));
    req.frequency = 2;
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![req],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let mut results = Vec::new();
    for increment in 1..=3 {
        let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
        result.increment = increment;
        results.push(result);
    }

    let path = temp_path("frequency_two.dat");
    write_dat(&path, &model, &results).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("INCREMENT     2"));
    assert!(text.contains("INCREMENT     3"));
    assert!(!text.contains("INCREMENT     1"));
}

/// A `T3D2`-only model is three dimensional (see `test/truss.dat.ref`, whose
/// stress block has six components); a `T2D2` truss in a mechanical analysis
/// also has three degrees of freedom per node (`allocation.f`), so both write
/// three components.
#[test]
fn truss_models_report_three_components() {
    for (etype, name) in [
        (ElementType::T3D2, "truss3d.dat"),
        (ElementType::T2D2, "truss2d.dat"),
    ] {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
        model.add_element(1, etype, vec![0, 1]).unwrap();
        model.steps.push(Step {
            output: StepOutput {
                node_print: vec![request(&["U"], None, None)],
                ..StepOutput::default()
            },
            ..Step::default()
        });
        let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
        result.nodal.displacements = vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]];
        let path = temp_path(name);
        write_dat(&path, &model, &[result]).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("displacements (vx,vy,vz)"), "{text}");
        assert!(
            text.contains("1  1.000000E+00  2.000000E+00  3.000000E+00"),
            "{text}"
        );
    }
}

/// `E` request: the `strains` block of `printoutint.f` with the same layout
/// as the stresses (six components, engineering shear as stored).
#[test]
fn strains_block_matches_reference_layout() {
    let mut model = wedge_model();
    let mut el = request(&["E"], None, None);
    el.element_set = None;
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![el],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    result.elements = vec![ElementResult {
        element: 0,
        integration_points: vec![
            IntegrationPointResult {
                point: [0.0; 3],
                strain: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                stress: [0.0; 6],
                energy: 0.0,
            },
            IntegrationPointResult {
                point: [0.0; 3],
                strain: [-1.0, -2.0, -3.0, -4.0, -5.0, -6.0],
                stress: [0.0; 6],
                energy: 0.0,
            },
        ],
    }];

    let path = temp_path("strains.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text,
        concat!(
            "\n",
            "                        S T E P       1\n",
            "\n\n",
            "                                INCREMENT     1\n",
            "\n\n",
            " strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz) for set EALL and time  0.1000000E+01\n",
            "\n",
            "        10   1  1.000000E+00  2.000000E+00  3.000000E+00  4.000000E+00  5.000000E+00  6.000000E+00\n",
            "        10   2 -1.000000E+00 -2.000000E+00 -3.000000E+00 -4.000000E+00 -5.000000E+00 -6.000000E+00\n",
        )
    );
}

/// `ENER` request: one value per integration point
/// (`internal energy density`).
#[test]
fn energy_block_matches_reference_layout() {
    let mut model = wedge_model();
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![request(&["ENER"], None, None)],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    result.elements[0].integration_points[0].energy = 12.5;

    let path = temp_path("energy.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(
        " internal energy density (elem, integ.pnt.,energy) for set EALL and time  0.1000000E+01"
    ));
    assert!(text.contains("        10   1  1.250000E+01\n"));
}

/// F7: when the requested element set has the same members as another set
/// (`*ELEMENT,ELSET=B1` vs `*ELSET,ELSET=EALL` in `beamd2`), the conventional
/// all-elements set gives the header `EALL` of the reference.
#[test]
fn requested_element_set_name_matches_reference_convention() {
    let mut model = wedge_model();
    model.element_sets.insert("B1".into(), vec![0]);
    model.element_sets.insert("EALL".into(), vec![0]);
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![request(&["S"], None, Some(vec![0]))],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let path = temp_path("set_name.dat");
    write_dat(
        &path,
        &model,
        &[tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6])],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(
        text.contains("stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time"),
        "{text}"
    );
}

/// F8: `*EL PRINT` `CENT` writes `centrifugal force(element,omega square)`
/// with the `omega^2` of the `*DLOAD, CENTRIF` acting on each element
/// (`printoutelem.f` lines 135-154).
#[test]
fn centrifugal_block_prints_omega_square() {
    let mut model = wedge_model();
    model.steps.push(Step {
        dload: vec![ccx_model::Dload::Centrifugal {
            elements: vec![0],
            omega2: 1234.5,
            point: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
        }],
        output: StepOutput {
            el_print: vec![request(&["CENT"], None, Some(vec![0]))],
            ..StepOutput::default()
        },
        ..Step::default()
    });

    let path = temp_path("cent.dat");
    write_dat(
        &path,
        &model,
        &[tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6])],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text,
        concat!(
            "\n",
            "                        S T E P       1\n",
            "\n\n",
            "                                INCREMENT     1\n",
            "\n\n",
            " centrifugal force(element,omega square) for set EALL and time  0.1000000E+01\n",
            "\n",
            "        10  1.234500E+03\n",
        )
    );
}

/// F3: the `*SECTION PRINT` statistics of a unit cube with a uniform `sxz`
/// on its `z = 1` face. The face has area 1, the mean normal is `(0,0,1)`,
/// the total force is `(50,0,0)` at the centre of gravity `(0.5,0.5,1)`, so
/// the moment about the origin is `(0,50,-25)` and the mean shear force is
/// `50` (`printoutface.f` lines 535-593).
#[test]
fn section_statistics_golden() {
    use ccx_model::{FaceLabel, Surface};

    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [0.0, 0.0, 1.0]),
        (6, [1.0, 0.0, 1.0]),
        (7, [1.0, 1.0, 1.0]),
        (8, [0.0, 1.0, 1.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(1, ElementType::C3D8, vec![0, 1, 2, 3, 4, 5, 6, 7])
        .unwrap();
    model.surfaces.insert(
        "S1".into(),
        Surface {
            name: "S1".into(),
            faces: vec![(0, FaceLabel::S(2))],
            nodes: Vec::new(),
        },
    );
    model.steps.push(Step::default());

    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; 8],
            reactions: vec![[0.0; 3]; 8],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: (0..8)
                .map(|_| IntegrationPointResult {
                    point: [0.0; 3],
                    strain: [0.0; 6],
                    stress: [0.0, 0.0, 0.0, 0.0, 50.0, 0.0],
                    energy: 0.0,
                })
                .collect(),
        }],
        total_force: [0.0; 3],
    };

    let path = temp_path("section_statistics.dat");
    ccx_io::write_dat_with_sections(
        &path,
        &model,
        &[result],
        &[],
        &[ccx_io::SectionPrint::statistics(0, "S1")],
        &DatOptions::default(),
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text,
        concat!(
            "\n",
            "                        S T E P       1\n",
            "\n\n",
            "                                INCREMENT     1\n",
            "\n\n\n\n",
            " statistics for surface set S1 and time  0.1000000E+01\n",
            "\n",
            "   total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)\n",
            "\n",
            "    4.999800E+01  0.000000E+00  0.000000E+00  0.000000E+00  4.999800E+01 -2.499900E+01\n",
            "\n",
            "   center of gravity and mean normal\n",
            "\n",
            "    5.000000E-01  5.000000E-01  1.000000E+00  0.000000E+00  0.000000E+00  1.000000E+00\n",
            "\n",
            "   moment about the center of gravity(mx,my,mz)\n",
            "\n",
            "    0.000000E+00  0.000000E+00  0.000000E+00\n",
            "\n",
            "   area, normal force (+ = tension), shear force (size), torque and bending moment (size)\n",
            "\n",
            "    1.000000E+00  0.000000E+00  4.999800E+01  0.000000E+00  0.000000E+00\n",
        )
    );
}

/// `FLUX` (`printoutface.f`): the heat flux `q = -k grad(T)` projected on the
/// surface normal. A cube rotated 30 degrees about x with the linear
/// temperature field `T = x + 2y + 3z` has the exact gradient `(1,2,3)`; the
/// top face normal is `(0,-0.5,sqrt(3)/2)`, so every surface integration
/// point must report `-(3 sqrt(3)/2 - 1) = -1.598076` and the total flux the
/// same value times the unit area.
#[test]
fn section_flux_uses_the_three_dimensional_gradient() {
    use ccx_model::{FaceLabel, Material, Section, Surface};

    let angle = std::f64::consts::FRAC_PI_6;
    let (s, c) = angle.sin_cos();
    let rotate = |x: [f64; 3]| -> [f64; 3] { [x[0], c * x[1] - s * x[2], s * x[1] + c * x[2]] };
    let corners = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];

    let mut model = Model::new();
    for (index, corner) in corners.iter().enumerate() {
        model.add_node(index as i32 + 1, rotate(*corner)).unwrap();
    }
    model
        .add_element(1, ElementType::C3D8, vec![0, 1, 2, 3, 4, 5, 6, 7])
        .unwrap();
    model.materials.push(Material {
        name: "M".into(),
        conductivity: Some(1.0),
        ..Material::default()
    });
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model.surfaces.insert(
        "S1".into(),
        Surface {
            name: "S1".into(),
            faces: vec![(0, FaceLabel::S(2))],
            nodes: Vec::new(),
        },
    );
    model.steps.push(Step::default());

    // `T = x + 2y + 3z` in the rotated (global) frame: the exact gradient is
    // `(1,2,3)` for the isoparametric hex.
    let temperatures: Vec<f64> = corners
        .iter()
        .map(|corner| {
            let x = rotate(*corner);
            x[0] + 2.0 * x[1] + 3.0 * x[2]
        })
        .collect();
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; 8],
            reactions: vec![[0.0; 3]; 8],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures,
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    };

    let path = temp_path("section_flux.dat");
    ccx_io::write_dat_with_sections(
        &path,
        &model,
        &[result],
        &[],
        &[ccx_io::SectionPrint::flux(0, "S1")],
        &DatOptions::default(),
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text.matches("-1.598076E+00").count(),
        5,
        "expected four flux values and the total:\n{text}"
    );
    assert!(text.contains(" heat flux at the integration points for set S1 and time"));
    assert!(text.contains("        el  fa  int heat flux q and             coordinates\n"));
    assert!(text.contains(" total surface flux (q) for set S1 and time"));
}

/// `*NODE PRINT, V` / `A`: the velocity and acceleration blocks of
/// `printout.f` formats 119/142 with `(i10,1p,3(1x,e13.6))`.
#[test]
fn velocity_and_acceleration_blocks_match_reference_layout() {
    let mut model = wedge_model();
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![request(&["V", "A"], None, None)],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    result.nodal.velocities = vec![
        [0.0, 0.0, 0.0],
        [57.6536e3, 0.0, 0.0],
        [-1.5, 2.5, -3.5],
        [1.0e-6, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    result.nodal.accelerations = vec![
        [0.0, 0.0, 0.0],
        [1.0, -2.0, 3.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ];

    let path = temp_path("velocity.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" velocities (vx,vy,vz) for set NALL and time  0.1000000E+01\n"));
    assert!(text.contains("         2  5.765360E+04  0.000000E+00  0.000000E+00\n"));
    assert!(text.contains("         3 -1.500000E+00  2.500000E+00 -3.500000E+00\n"));
    assert!(text.contains(" accelerations (ax,ay,az) for set NALL and time  0.1000000E+01\n"));
    assert!(text.contains("         2  1.000000E+00 -2.000000E+00  3.000000E+00\n"));
}

/// `*NODE PRINT, TOTALS=YES`: `printout.f` lines 219-226 writes the sum of
/// the selected nodal forces after the per-node rows.
#[test]
fn node_print_totals_writes_the_force_sum() {
    let mut model = wedge_model();
    let mut req = request(&["RF"], Some(vec![1, 4]), None);
    req.totals = true;
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![req],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let mut result = tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6]);
    result.nodal.reactions = vec![
        [99.0, 0.0, 0.0],
        [1.0, 2.0, 3.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [-0.5, 4.0, -1.0],
        [0.0, 0.0, 0.0],
    ];
    let path = temp_path("totals.dat");
    write_dat(&path, &model, &[result]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" total force (fx,fy,fz) for set NALL and time  0.1000000E+01\n\n"));
    assert!(text.contains("        5.000000E-01  6.000000E+00  2.000000E+00\n"));
    assert!(!text.contains(" 9.900000E+01"));
}

/// `*EL PRINT` `TOTALS=YES` is not represented by `OutputRequest` (only the
/// node totals flag is stored); the writer must not invent an element total.
#[test]
fn element_totals_are_not_written_without_data() {
    let mut model = wedge_model();
    let mut req = request(&["S"], None, Some(vec![0]));
    req.totals = true;
    model.steps.push(Step {
        output: StepOutput {
            el_print: vec![req],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let path = temp_path("element_totals.dat");
    write_dat(
        &path,
        &model,
        &[tetra_result(vec![[0.0; 3]; 6], vec![[0.0; 3]; 6])],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(!text.contains("total internal energy"));
}

/// `*EL FILE,NSET=nall` without `FREQUENCY=` inherits the step's output
/// frequency (`dashpot5`: the two `*NODE PRINT,FREQUENCY=10` cards set the
/// global `jprint`; the FRD energy is written every ten increments).
#[test]
fn frd_energy_inherits_the_step_output_frequency() {
    use ccx_io::{FrdOptions, write_frd_with_outputs};
    use ccx_model::{ElementType, Step};

    let mut model = Model::new();
    for id in 1..=2 {
        model.add_node(id, [id as f64, 0.0, 0.0]).unwrap();
    }
    model.add_element(1, ElementType::T3D2, vec![0, 1]).unwrap();
    let mut node_print = request(&["U"], None, None);
    node_print.frequency = 10;
    let mut el_file = request(&["ENER"], None, None);
    el_file.frequency = 1;
    model.steps.push(Step {
        output: StepOutput {
            node_print: vec![node_print],
            el_file: vec![el_file],
            ..StepOutput::default()
        },
        ..Step::default()
    });
    let mut results = Vec::new();
    for increment in [1usize, 2, 3, 10, 20] {
        let mut result = tetra_result(vec![[0.0; 3]; 2], vec![[0.0; 3]; 2]);
        result.increment = increment;
        result.time = increment as f64;
        result.elements = vec![ElementResult {
            element: 0,
            integration_points: vec![IntegrationPointResult {
                point: [0.0; 3],
                strain: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                stress: [2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                energy: 1.0,
            }],
        }];
        results.push(result);
    }
    let path = temp_path("energy_frequency.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &results,
        &[],
        &FrdOptions::default(),
        &[],
        &[],
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches(" -4  ENER").count(), 2, "{text}");
}
