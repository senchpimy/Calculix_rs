//! Integration tests for the INP parser, including real decks from `test/`.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use ccx_input::{ParseError, parse_deck, parse_file, parse_str, parse_str_with_warnings};
use ccx_model::{Dload, ElementType, FaceLabel, Procedure, Section};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn deck(name: &str) -> PathBuf {
    test_dir().join(name)
}

fn parse_real(name: &str) -> ccx_model::Model {
    parse_file(&deck(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// Real decks
// ---------------------------------------------------------------------------

#[test]
fn named_reference_decks_parse() {
    for name in [
        "oneel.inp",
        "c3d6.inp",
        "truss.inp",
        "oneeltruss.inp",
        "cube2.inp",
    ] {
        let model = parse_real(name);
        assert!(!model.nodes.is_empty(), "{name}: no nodes");
        assert!(!model.elements.is_empty(), "{name}: no elements");
        assert!(!model.steps.is_empty(), "{name}: no steps");
    }
}

#[test]
fn at_least_ten_real_decks_parse() {
    let names = [
        "oneel.inp",
        "c3d6.inp",
        "truss.inp",
        "oneeltruss.inp",
        "cube2.inp",
        "planestrain.inp",
        "spring1.inp",
        "spring2.inp",
        "spring6.inp",
        "spring7.inp",
        "beamd3.inp",
        "simplebeam.inp",
        "pret5.inp",
        "rot1.inp",
        "membrane1.inp",
    ];
    assert!(names.len() >= 10);
    for name in names {
        let model = parse_real(name);
        assert!(!model.nodes.is_empty(), "{name}");
        assert!(!model.elements.is_empty(), "{name}");
    }
}

#[test]
fn oneel_deck_details() {
    let model = parse_real("oneel.inp");

    assert_eq!(model.nodes.len(), 8);
    assert_eq!(model.elements.len(), 1);
    assert_eq!(model.elements[0].etype, ElementType::CPE8);
    assert_eq!(model.elements[0].nodes, [0, 1, 2, 3, 4, 5, 6, 7]);
    assert_eq!(model.node_sets["NALL"].len(), 8);
    assert_eq!(model.element_sets["EALL"], [0]);

    assert_eq!(model.materials.len(), 1);
    assert_eq!(model.materials[0].name, "EL");
    let elastic = model.materials[0].elastic.as_ref().unwrap();
    assert_eq!(elastic.young, 210_000.0);
    assert_eq!(elastic.poisson, 0.3);

    assert_eq!(model.sections.len(), 1);
    assert!(matches!(
        &model.sections[0],
        Section::Solid { elements, material: 0, orientation: None, thickness: None, .. } if elements == &[0]
    ));

    // 3,2 / 2,2 / 5,2 / 1,1 (1-based dofs -> 0-based).
    assert_eq!(model.initial_boundary.len(), 4);
    let b = &model.initial_boundary;
    assert_eq!((b[0].node, b[0].first_dof, b[0].last_dof), (0, 1, 1));
    assert_eq!((b[1].node, b[1].first_dof, b[1].last_dof), (1, 1, 1));
    assert_eq!((b[2].node, b[2].first_dof, b[2].last_dof), (4, 1, 1));
    assert_eq!((b[3].node, b[3].first_dof, b[3].last_dof), (0, 0, 0));
    assert!(
        b.iter()
            .all(|entry| !entry.explicit_value && entry.value == 0.0)
    );

    assert_eq!(model.initial_equations.len(), 2);
    assert_eq!(model.steps.len(), 1);
    let step = &model.steps[0];
    // The step inherits the model-level constraints.
    assert_eq!(step.boundary.len(), 4);
    assert_eq!(step.equations.len(), 2);
    assert_eq!(step.cload.len(), 1);
    assert_eq!(step.cload[0].node, 2);
    assert_eq!(step.cload[0].dof, 1);
    assert_eq!(step.cload[0].value, 1.0);

    assert_eq!(step.output.node_file.len(), 1);
    assert_eq!(step.output.node_file[0].keys, ["U", "RF"]);
    assert_eq!(step.output.node_file[0].node_set, None);
    assert_eq!(step.output.el_file.len(), 1);
    assert_eq!(step.output.el_file[0].keys, ["S", "NOE"]);
}

#[test]
fn equation_first_term_is_dependent() {
    let model = parse_real("oneel.inp");
    let equations = &model.initial_equations;

    let first = &equations[0];
    let dependent = first.dependent().unwrap();
    assert_eq!((dependent.node, dependent.dof, dependent.coef), (2, 1, 1.0));
    let masters = first.masters();
    assert_eq!(masters.len(), 1);
    assert_eq!(
        (masters[0].node, masters[0].dof, masters[0].coef),
        (3, 1, -1.0)
    );

    let second = &equations[1];
    assert_eq!(second.dependent().unwrap().node, 3);
    assert_eq!(second.masters()[0].node, 6);
}

#[test]
fn c3d6_deck_details() {
    let model = parse_real("c3d6.inp");

    assert_eq!(model.heading.as_deref(), Some("test C3D6 node load"));
    assert_eq!(model.nodes.len(), 16);
    assert_eq!(model.elements.len(), 6);
    assert!(model.elements.iter().all(|e| e.etype == ElementType::C3D6));
    assert_eq!(model.element_sets["P2"].len(), 6);
    assert_eq!(model.element_sets["OUT_CONT"], [0, 1, 2, 3, 4, 5]);

    assert_eq!(model.orientations.len(), 1);
    let orientation = &model.orientations[0];
    assert_eq!(orientation.name, "S0");
    assert_eq!(orientation.point_a, [1.0, 0.0, 0.0]);
    assert_eq!(orientation.point_b, [0.0, 1.0, 0.0]);

    let material = &model.materials[0];
    assert_eq!(material.name, "M1");
    assert_eq!(material.expansion, Some(6.6e-6));
    assert_eq!(material.density, Some(0.000_733_15));

    // `*MEMBRANE, ELSET=P1` references a set that does not exist in the deck;
    // it is skipped with a warning, the solid section remains.
    assert_eq!(model.sections.len(), 1);
    assert!(matches!(
        &model.sections[0],
        Section::Solid { elements, material: 0, orientation: Some(0), .. } if elements.len() == 6
    ));

    let step = &model.steps[0];
    assert_eq!(step.increments, 100);
    assert_eq!(step.boundary.len(), 4);
    assert_eq!(step.cload.len(), 4);
    assert_eq!(step.output.node_print.len(), 1);
    assert_eq!(
        step.output.node_print[0].node_set.as_ref().unwrap().len(),
        16
    );
    assert_eq!(step.output.el_print.len(), 1);
    assert!(step.output.el_print[0].global);
    assert_eq!(step.output.el_print[0].keys, ["S"]);
}

#[test]
fn truss_deck_and_output_parameters() {
    let model = parse_real("truss.inp");
    assert_eq!(model.nodes.len(), 3);
    assert_eq!(model.elements.len(), 2);
    assert!(model.elements.iter().all(|e| e.etype == ElementType::T3D2));
    // `*SOLID SECTION` data line is the cross-sectional area of a truss.
    assert!(matches!(
        &model.sections[0],
        Section::Solid { thickness: Some(t), .. } if (*t - 0.0625).abs() < 1e-15
    ));

    let step = &model.steps[0];
    assert_eq!(step.boundary.len(), 3);
    assert_eq!(step.output.el_print[0].frequency, 100);
    assert_eq!(step.output.node_file[0].output.as_deref(), Some("3D"));
    assert_eq!(step.output.el_file[0].keys, ["S", "NOE"]);
}

#[test]
fn oneeltruss_has_mixed_sections() {
    let model = parse_real("oneeltruss.inp");
    assert_eq!(model.nodes.len(), 9);
    assert_eq!(model.elements.len(), 3);
    assert_eq!(model.elements[0].etype, ElementType::CPE8);
    assert_eq!(model.elements[1].etype, ElementType::T2D2);
    assert_eq!(model.elements[2].etype, ElementType::T2D2);
    assert_eq!(model.sections.len(), 2);
    // The first `*SOLID SECTION` has no data line (default 1.0), the second
    // one specifies the truss area / plane thickness (0.01).
    assert!(matches!(
        &model.sections[0],
        Section::Solid {
            thickness: None,
            ..
        }
    ));
    assert!(matches!(
        &model.sections[1],
        Section::Solid { thickness: Some(t), .. } if (*t - 0.01).abs() < 1e-15
    ));
    assert_eq!(model.element_sets["ECPE8"], [0]);
    assert_eq!(model.element_sets["ET2D2"], [1, 2]);
}

#[test]
fn cube2_wrapped_c3d20_connectivity() {
    let model = parse_real("cube2.inp");
    assert_eq!(model.nodes.len(), 40);
    assert_eq!(model.elements.len(), 2);
    assert!(model.elements.iter().all(|e| e.etype == ElementType::C3D20));

    // Second line of the record continues after 10 nodes; ids 17..20 come
    // before the mid-side nodes 13..16 as written in the deck.
    assert_eq!(
        model.elements[0].nodes,
        [
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 12, 13, 14, 15
        ]
    );
    assert_eq!(
        model.elements[1].nodes,
        [
            20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 36, 37, 38, 39, 32, 33, 34, 35
        ]
    );
    assert_eq!(model.element_sets["E1"], [0]);
    assert_eq!(model.element_sets["E2"], [1]);

    let step = &model.steps[0];
    assert_eq!(step.procedure, Procedure::Dynamic);
    assert_eq!(step.time_increment, Some(1.0e-2));
    assert_eq!(step.dload.len(), 2);
    match &step.dload[0] {
        Dload::Gravity {
            elements,
            magnitude,
            direction,
        } => {
            assert_eq!(elements, &[0]);
            assert_eq!(*magnitude, 9810.0);
            assert_eq!(*direction, [0.0, 0.0, -1.0]);
        }
        other => panic!("expected gravity, got {other:?}"),
    }
    assert_eq!(step.output.el_file[0].keys, ["ENER"]);
}

#[test]
fn beamd3_dsload_becomes_pressure() {
    let model = parse_real("beamd3.inp");
    let step = &model.steps[0];
    assert_eq!(step.dload.len(), 1);
    match &step.dload[0] {
        Dload::Pressure { faces, magnitude } => {
            assert_eq!(*magnitude, -1.0);
            assert_eq!(faces.len(), 4);
            assert_eq!(faces[0], (28, FaceLabel::S(2)));
            assert_eq!(faces[3], (31, FaceLabel::S(2)));
        }
        other => panic!("expected pressure, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------
// Synthetic decks
// ---------------------------------------------------------------------------

const MESH_2D: &str = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
*ELEMENT, TYPE=CPE4, ELSET=EALL
1, 1, 2, 3, 4
";

#[test]
fn nset_and_elset_generate_and_extension() {
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
3, 2., 0., 0.
4, 3., 0., 0.
5, 4., 0., 0.
6, 5., 0., 0.
*NSET, NSET=ODD, GENERATE
1, 5, 2
*NSET, NSET=EXTRA
ODD
6
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
2, 2, 3
3, 3, 4
*ELSET, ELSET=EG, GENERATE
1, 3
*ELSET, ELSET=EG
3
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.node_sets["ODD"], [0, 2, 4]);
    assert_eq!(model.node_sets["EXTRA"], [0, 2, 4, 5]);
    assert_eq!(model.element_sets["EG"], [0, 1, 2]);
    assert_eq!(model.node_sets["NALL"].len(), 6);
}

#[test]
fn boundary_default_dof_range_depends_on_mesh() {
    let two_d = format!("{MESH_2D}*BOUNDARY\n1\n");
    let model = parse_deck(&two_d).unwrap();
    let boundary = &model.initial_boundary[0];
    assert_eq!((boundary.first_dof, boundary.last_dof), (0, 1));

    let three_d = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 0., 0., 1.
6, 1., 0., 1.
7, 1., 1., 1.
8, 0., 1., 1.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1, 1, 2, 3, 4, 5, 6, 7, 8
*BOUNDARY
1
*BOUNDARY
2, 2
*BOUNDARY, AMPLITUDE=A1
3, 1, 3, 0.25
";
    let model = parse_deck(three_d).unwrap();
    let b = &model.initial_boundary;
    assert_eq!((b[0].first_dof, b[0].last_dof), (0, 2));
    assert_eq!((b[1].first_dof, b[1].last_dof), (1, 1));
    assert_eq!((b[2].first_dof, b[2].last_dof), (0, 2));
    assert_eq!(b[2].value, 0.25);
    assert!(b[2].explicit_value);
    assert!(!b[1].explicit_value);
}

#[test]
fn boundary_sets_are_expanded() {
    let model = parse_deck(&format!("{MESH_2D}*BOUNDARY\nNALL, 1, 2\n")).unwrap();
    assert_eq!(model.initial_boundary.len(), 4);
    assert!(
        model
            .initial_boundary
            .iter()
            .all(|b| b.first_dof == 0 && b.last_dof == 1)
    );
}

#[test]
fn op_new_clears_inherited_lists_and_otherwise_accumulates() {
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*BOUNDARY
1, 1, 3
*EQUATION
2
1, 1, 1., 2, 1, -1.
*STEP
*STATIC
*CLOAD
2, 1, 1.
*END STEP
*STEP
*BOUNDARY, OP=NEW
2, 2, 2
*END STEP
*STEP
*CLOAD, OP=NEW
1, 2, 3.
*END STEP
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.steps.len(), 3);

    // Step 1 inherits model-level boundary/equation.
    let first = &model.steps[0];
    assert_eq!(first.boundary.len(), 1);
    assert_eq!(
        (first.boundary[0].first_dof, first.boundary[0].last_dof),
        (0, 2)
    );
    assert_eq!(first.equations.len(), 1);
    assert_eq!(first.cload.len(), 1);

    // OP=NEW in step 2 drops the inherited boundary but keeps loads/equations.
    let second = &model.steps[1];
    assert_eq!(second.boundary.len(), 1);
    assert_eq!(second.boundary[0].node, 1);
    assert_eq!(second.boundary[0].first_dof, 1);
    assert_eq!(second.cload.len(), 1);
    assert_eq!(second.equations.len(), 1);

    // OP=NEW on *CLOAD clears inherited loads in step 3.
    let third = &model.steps[2];
    assert_eq!(third.boundary.len(), 1);
    assert_eq!(third.cload.len(), 1);
    assert_eq!(third.cload[0].node, 0);
    assert_eq!(third.cload[0].value, 3.0);
}

#[test]
fn dsload_uses_surface_faces() {
    let deck = format!(
        "{MESH_2D}\
*SURFACE, TYPE=ELEMENT, NAME=TOP
EALL, S3
1, S4
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP
*STATIC
*DSLOAD
TOP, P, 5.0
*END STEP
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(
        model.surfaces["TOP"].faces,
        [(0, FaceLabel::S(3)), (0, FaceLabel::S(4))]
    );
    match &model.steps[0].dload[0] {
        Dload::Pressure { faces, magnitude } => {
            assert_eq!(faces.len(), 2);
            assert_eq!(*magnitude, 5.0);
        }
        other => panic!("expected pressure, got {other:?}"),
    }
}

#[test]
fn dload_labels_produce_all_variants() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 0., 0., 1.
6, 1., 0., 1.
7, 1., 1., 1.
8, 0., 1., 1.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1, 1, 2, 3, 4, 5, 6, 7, 8
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP
*STATIC
*DLOAD
EALL, P5, 100.
EALL, GRAV, 9.81, 0., 1., 0.
EALL, BX, 2.5
EALL, CENTRIF, 4., 1., 2., 3., 0., 0., 1.
*END STEP
";
    let model = parse_deck(deck).unwrap();
    let loads = &model.steps[0].dload;
    assert_eq!(loads.len(), 4);
    assert!(matches!(
        &loads[0],
        Dload::Pressure { faces, magnitude: 100.0 }
            if faces == &[(0, FaceLabel::P(5))]
    ));
    assert!(matches!(
        &loads[1],
        Dload::Gravity { magnitude: 9.81, direction, .. } if *direction == [0.0, 1.0, 0.0]
    ));
    assert!(matches!(
        &loads[2],
        Dload::BodyForce { magnitude: 2.5, direction, .. } if *direction == [1.0, 0.0, 0.0]
    ));
    assert!(matches!(
        &loads[3],
        Dload::Centrifugal { omega2: 4.0, point, axis, .. }
            if *point == [1.0, 2.0, 3.0] && *axis == [0.0, 0.0, 1.0]
    ));
}

#[test]
fn output_requests_are_preserved_per_data_line() {
    let deck = format!(
        "{MESH_2D}\
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP
*STATIC
*NODE FILE, NSET=NALL, FREQUENCY=5, OUTPUT=3D
U
RF
*EL PRINT, ELSET=EALL, GLOBAL=YES, TOTALS=YES
S
E
*NODE PRINT
*END STEP
"
    );
    let model = parse_deck(&deck).unwrap();
    let output = &model.steps[0].output;
    assert_eq!(output.node_file.len(), 2);
    assert_eq!(output.node_file[0].keys, ["U"]);
    assert_eq!(output.node_file[1].keys, ["RF"]);
    assert!(output.node_file.iter().all(|r| r.frequency == 5));
    assert_eq!(output.node_file[0].output.as_deref(), Some("3D"));
    assert_eq!(output.node_file[0].node_set.as_ref().unwrap().len(), 4);

    assert_eq!(output.el_print.len(), 2);
    assert_eq!(output.el_print[0].keys, ["S"]);
    assert_eq!(output.el_print[1].keys, ["E"]);
    assert!(output.el_print[0].global);
    assert!(output.el_print[0].totals);
    assert_eq!(output.el_print[0].element_set.as_ref().unwrap(), &[0]);

    assert_eq!(output.node_print.len(), 1);
    assert!(output.node_print[0].keys.is_empty());
    assert_eq!(output.node_print[0].frequency, 1);
}

#[test]
fn initial_temperature_and_physical_constants() {
    let deck = format!(
        "{MESH_2D}\
*INITIAL CONDITIONS, TYPE=TEMPERATURE
NALL, 20.
2, 30.
*PHYSICAL CONSTANTS, ABSOLUTE ZERO=-273.15, STEFAN BOLTZMANN=5.67e-8, NEWTON GRAVITY=6.674e-11
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.initial_temperature.len(), 5);
    assert_eq!(model.initial_temperature[0], (0, 20.0));
    assert_eq!(model.initial_temperature[4], (1, 30.0));
    let constants = &model.physical_constants;
    assert_eq!(constants.absolute_zero, Some(-273.15));
    assert_eq!(constants.stefan_boltzmann, Some(5.67e-8));
    assert_eq!(constants.newton_gravity, Some(6.674e-11));
}

#[test]
fn unknown_keywords_are_skipped_with_warnings() {
    let deck = format!("{MESH_2D}*SOMETHING STRANGE, FOO=1\n1, 2, 3\nmore data\n");
    let src = deck.as_str();
    let (model, warnings) = parse_str_with_warnings(src, None).unwrap();
    assert_eq!(model.nodes.len(), 4);
    assert!(
        warnings.iter().any(|w| w.contains("SOMETHINGSTRANGE")),
        "warnings: {warnings:?}"
    );
}

#[test]
fn bad_data_reports_file_and_line() {
    let deck = "\
*NODE
1, 0., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 99
";
    let error = parse_deck(deck).unwrap_err();
    assert_eq!(error.line, 4);
    assert_eq!(error.file, None);
    assert!(error.to_string().starts_with("<input>:4:"), "{error}");
    assert!(error.to_string().contains("99"));
}

#[test]
fn unknown_set_in_boundary_is_an_error() {
    let deck = format!("{MESH_2D}*BOUNDARY\nNOSUCHSET, 1, 2\n");
    let error: ParseError = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("unknown node set"), "{error}");
}

#[test]
fn include_files_are_resolved_relative_to_the_including_file() {
    let dir = unique_temp_dir("include");
    std::fs::create_dir_all(dir.join("sub")).unwrap();

    let main = dir.join("main.inp");
    std::fs::write(
        &main,
        "\
*NODE, NSET=NALL
1, 0., 0., 0.
*INCLUDE, INPUT=sub/part.inp
*STEP
*STATIC
*END STEP
",
    )
    .unwrap();
    std::fs::write(
        dir.join("sub/part.inp"),
        "\
*NODE
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
*INCLUDE, INPUT=nested.inp
",
    )
    .unwrap();
    std::fs::write(dir.join("sub/nested.inp"), "*NSET, NSET=FROMNESTED\n2\n").unwrap();

    let model = parse_file(&main).unwrap();
    assert_eq!(model.nodes.len(), 2);
    assert_eq!(model.elements.len(), 1);
    assert_eq!(model.node_sets["FROMNESTED"], [1]);
    assert_eq!(model.steps.len(), 1);

    // The same resolution works for in-memory input with a base directory.
    let src = std::fs::read_to_string(&main).unwrap();
    let model = parse_str(&src, Some(&dir)).unwrap();
    assert_eq!(model.nodes.len(), 2);

    // And an include without a base directory is a clean error.
    let error = parse_str(&src, None).unwrap_err();
    assert!(error.to_string().contains("*INCLUDE"), "{error}");

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn sections_resolve_forward_material_references() {
    let deck = format!(
        "{MESH_2D}\
*SOLID SECTION, ELSET=EALL, MATERIAL=LATER
*MATERIAL, NAME=LATER
*ELASTIC
70000., 0.33
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.sections.len(), 1);
    assert_eq!(model.sections[0].material(), 0);
    assert_eq!(model.materials[0].elastic.as_ref().unwrap().young, 70_000.0);
}

#[test]
fn beam_and_shell_sections_keep_thickness() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 0., 0., 1.
3, 0., 0., 2.
*ELEMENT, TYPE=B32, ELSET=EALL
1, 1, 2, 3
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*BEAM SECTION, ELSET=EALL, MATERIAL=M, SECTION=RECT
0.1, 0.2
0., 0., 1.
*SHELL SECTION, ELSET=EALL, MATERIAL=M, OFFSET=0.
0.05
*MEMBRANE SECTION, ELSET=EALL, MATERIAL=M
0.02
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.sections.len(), 3);
    match &model.sections[0] {
        Section::Beam { thickness, .. } => assert_eq!(*thickness, [0.1, 0.2]),
        other => panic!("expected beam section, got {other:?}"),
    }
    match &model.sections[1] {
        Section::Shell { thickness, .. } => assert_eq!(*thickness, 0.05),
        other => panic!("expected shell section, got {other:?}"),
    }
    match &model.sections[2] {
        Section::Membrane { thickness, .. } => assert_eq!(*thickness, 0.02),
        other => panic!("expected membrane section, got {other:?}"),
    }
}

#[test]
fn procedures_and_increments() {
    let deck = format!(
        "{MESH_2D}\
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP, NAME=One, INC=7
*FREQUENCY
2, 0., 1000.
*END STEP
*STEP
*BUCKLE
4
*END STEP
*STEP
*HEAT TRANSFER
*END STEP
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.steps.len(), 3);
    assert_eq!(model.steps[0].name.as_deref(), Some("One"));
    assert_eq!(model.steps[0].increments, 7);
    assert_eq!(model.steps[0].procedure, Procedure::Frequency);
    assert_eq!(model.steps[1].procedure, Procedure::Buckle);
    assert_eq!(model.steps[2].procedure, Procedure::HeatTransfer);
}

#[test]
fn static_period_is_stored() {
    let deck = format!(
        "{MESH_2D}\
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP
*STATIC
0.1, 2.5, 1e-5, 0.2
*END STEP
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.steps[0].time_increment, Some(2.5));
}

#[test]
fn dload_op_new_clears_inherited_loads() {
    let deck = format!(
        "{MESH_2D}\
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=EALL, MATERIAL=M
*STEP
*STATIC
*DLOAD
EALL, P1, 1.0
*END STEP
*STEP
*DLOAD, OP=NEW
EALL, P2, 2.0
*END STEP
*STEP
*DLOAD
EALL, P3, 3.0
*END STEP
"
    );
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.steps[0].dload.len(), 1);
    assert_eq!(model.steps[1].dload.len(), 1);
    assert!(matches!(
        &model.steps[1].dload[0],
        Dload::Pressure { faces, magnitude: 2.0 } if faces[0].1 == FaceLabel::P(2)
    ));
    // No OP=NEW in the third step: the step-2 load is inherited.
    assert_eq!(model.steps[2].dload.len(), 2);
}

#[test]
fn spring_and_mass_sections() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=SPRINGA, ELSET=ESP
1, 1, 2
*ELEMENT, TYPE=MASS, ELSET=EM
2, 2
*SPRING, ELSET=ESP, DOF=2
1000.
*MASS, ELSET=EM
0.5
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.sections.len(), 2);
    match &model.sections[0] {
        Section::Discrete {
            elements,
            kind,
            value,
            dof,
            ..
        } => {
            assert_eq!(elements, &[0]);
            assert_eq!(*kind, ccx_model::DiscreteKind::Spring);
            assert_eq!(*value, 1000.0);
            assert_eq!(*dof, Some(1));
        }
        other => panic!("expected spring section, got {other:?}"),
    }
    match &model.sections[1] {
        Section::Discrete {
            elements,
            kind,
            value,
            ..
        } => {
            assert_eq!(elements, &[1]);
            assert_eq!(*kind, ccx_model::DiscreteKind::Mass);
            assert_eq!(*value, 0.5);
        }
        other => panic!("expected mass section, got {other:?}"),
    }
}

#[test]
fn orthotropic_elastic_keeps_first_two_values() {
    let deck = format!(
        "{MESH_2D}\
*MATERIAL, NAME=ORTHO
*ELASTIC, TYPE=ORTHOTROPIC
1.0e9, 0.25, 2.0e9
0.3, 0.4, 0.5
*ELASTIC, TYPE=ENGINEERING CONSTANTS
7.0e8, 0.2
"
    );
    let model = parse_deck(&deck).unwrap();
    let elastic = model.materials[0].elastic.as_ref().unwrap();
    assert_eq!(elastic.kind, ccx_model::ElasticType::EngineeringConstants);
    assert_eq!(elastic.young, 7.0e8);
    assert_eq!(elastic.poisson, 0.2);
    assert_eq!(elastic.table.len(), 1);
}

#[test]
fn heading_joins_following_lines() {
    let deck = format!("*HEADING\nfirst line\nsecond line\n{MESH_2D}");
    let model = parse_deck(&deck).unwrap();
    assert_eq!(model.heading.as_deref(), Some("first line\nsecond line"));
}

#[test]
fn orientation_rotation_is_optional() {
    // `../src/orientations.f` reads the six axis components from the first
    // data line and, if present, `axis, angle` from a *second* line.  A
    // seventh value on the first line is not read.
    let deck = format!(
        "{MESH_2D}\
*ORIENTATION, NAME=ROT, SYSTEM=RECTANGULAR
1., 0., 0., 0., 1., 0.
3, 45.
*ORIENTATION, NAME=PLAIN
1., 0., 0., 0., 1., 0.
"
    );
    let model = parse_deck(&deck).unwrap();
    let orientation = &model.orientations[0];
    assert_eq!(orientation.name, "ROT");
    assert_eq!(orientation.rotation_deg, 45.0);
    assert_eq!(model.orientations[1].rotation_deg, 0.0);
}

#[test]
fn no_panic_on_empty_or_garbage_input() {
    assert!(parse_deck("").unwrap().nodes.is_empty());
    assert!(parse_deck("** only a comment\n").unwrap().nodes.is_empty());
    // Unknown keyword with junk data is skipped.
    assert!(parse_deck("*NONSENSE\n@@@ ###\n").is_ok());
    // Known keyword with bad numeric data is an error, not a panic.
    assert!(parse_deck("*NODE\n1, x, y, z\n").is_err());
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn unique_temp_dir(tag: &str) -> PathBuf {
    static COUNTER: AtomicU64 = AtomicU64::new(0);
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("ccx-input-{tag}-{}-{id}", std::process::id()))
}
