//! End-to-end tests of the `ccx-expand` static integration.

use std::path::PathBuf;

use ccx_model::{ElementType, Model, Section};
use ccx_solver::{DeckExtras, SolveOptions};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn parse(name: &str) -> Model {
    let path = test_dir().join(name).with_extension("inp");
    ccx_input::parse_file(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn options(expand: bool) -> SolveOptions {
    SolveOptions {
        expand_1d2d: expand,
        ..SolveOptions::default()
    }
}

#[test]
fn plane_model_is_expanded_and_recovered_to_the_source_mesh() {
    let model = parse("planestress4");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("planestress4 must use the expansion");
    assert!(expanded.model.nodes.len() > model.nodes.len());
    assert!(
        expanded
            .model
            .elements
            .iter()
            .all(|element| { matches!(element.etype.family(), ccx_model::ElementFamily::Solid3D) })
    );
    assert_eq!(job.steps.len(), 1);

    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    assert_eq!(
        recovered.steps[0].nodal.displacements.len(),
        model.nodes.len()
    );
    assert_eq!(recovered.steps[0].elements.len(), model.elements.len());
}

#[test]
fn no_expand_keeps_the_equivalent_element_path() {
    let model = parse("planestress4");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(false),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    assert!(expanded.is_none());
    assert_eq!(job.steps[0].nodal.displacements.len(), model.nodes.len());
}

#[test]
fn truss_uses_the_expanded_hinge_constraints() {
    // The cyclic `gen3dtruss.f` pair is eliminated jointly.  `truss` must run
    // on the expanded solids and reproduce the reference axial stress
    // `sxz = 5.656854` of `truss.dat.ref`.
    let model = parse("truss");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("truss must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    let point = &recovered.steps[0]
        .elements
        .iter()
        .find(|entry| entry.element == 0)
        .expect("element 0 result")
        .integration_points[0];
    assert!(
        (point.stress[4] - 5.656_854).abs() < 0.05,
        "sxz {} vs reference 5.656854",
        point.stress[4]
    );
}

#[test]
fn pure_b31_keeps_the_equivalent_beam_path() {
    // The reference `C3D8IB` field is not the port's generic `C3D8I`; the
    // documented best path for a pure B31 deck is the equivalent beam.
    let model = parse("b31");
    let (expanded, _) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    assert!(expanded.is_none());
}

#[test]
fn solid_only_models_are_bit_identical_with_or_without_the_flag() {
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
    .iter()
    .enumerate()
    {
        model.add_node((index + 1) as i32, *x).unwrap();
    }
    model.elements.push(ccx_model::Element {
        id: 1,
        etype: ElementType::C3D8,
        nodes: (0..8).collect(),
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.materials.push(ccx_model::Material {
        name: "MAT".into(),
        elastic: Some(ccx_model::Elastic {
            kind: ccx_model::ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        ..ccx_model::Material::default()
    });
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    // Clamp one face and load the opposite one.
    model.initial_boundary = (0..4)
        .map(|node| ccx_model::Boundary {
            node,
            first_dof: 0,
            last_dof: 2,
            value: 0.0,
            explicit_value: true,
        })
        .collect();
    model.steps.push(ccx_model::Step {
        procedure: ccx_model::Procedure::Static,
        cload: vec![ccx_model::Cload {
            node: 4,
            dof: 0,
            value: 1.0,
        }],
        ..ccx_model::Step::default()
    });
    let (expanded_on, on) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .unwrap();
    let (expanded_off, off) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(false),
        None,
        &DeckExtras::default(),
    )
    .unwrap();
    assert!(expanded_on.is_none());
    assert!(expanded_off.is_none());
    assert_eq!(on, off);
}

#[test]
fn modal_step_is_expanded_and_modes_are_recovered() {
    // `boxprofile` is a `B32R` cantilever with a static and a frequency step.
    // The expanded path must keep the beam mesh on the source numbering and
    // recover the requested modes; the first reference frequency is
    // 33.93402 cycles/time (`boxprofile.dat.ref`).
    let model = parse("boxprofile");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("boxprofile must use the expansion");
    assert!(!job.modes.is_empty());
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    assert_eq!(recovered.modes.len(), job.modes.len());
    let dofmap = ccx_solver::DofMap::build(&model);
    for (expanded_set, recovered_set) in job.modes.iter().zip(&recovered.modes) {
        assert_eq!(recovered_set.modes.len(), expanded_set.modes.len());
        for (expanded_mode, recovered_mode) in expanded_set.modes.iter().zip(&recovered_set.modes) {
            assert_eq!(recovered_mode.eigenvalue, expanded_mode.eigenvalue);
            assert_eq!(recovered_mode.vector.len(), dofmap.ndof);
        }
    }
    let first = recovered.modes[0].modes[0].frequency_hz;
    assert!(
        (first - 33.934_02).abs() / 33.934_02 < 0.01,
        "first frequency {first} vs reference 33.93402"
    );
}

#[test]
fn b32r_print_scheme_uses_fifty_expanded_solid_points() {
    // `simplebeam` is a single `B32R` RECT element.  CalculiX prints the
    // expanded `C3D20RB` at the 2×5×5 `gauss3d13` rule (50 rows); the lateral
    // `sxx` of the first row (-1.355184e2 in `simplebeam.dat.ref`) proves the
    // values come from the solid, not from the equivalent Timoshenko beam
    // (which reports zero lateral stress).
    let model = parse("simplebeam");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("simplebeam must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    let points = &recovered.steps[0]
        .elements
        .iter()
        .find(|entry| entry.element == 0)
        .expect("element 0 result")
        .integration_points;
    assert_eq!(points.len(), 50);
    let first = &points[0];
    assert!(
        (first.stress[0] + 135.5184).abs() < 5.0,
        "sxx {} vs reference -135.5184",
        first.stress[0]
    );
    assert!(
        (first.stress[2] - 468.5125).abs() < 10.0,
        "szz {} vs reference 468.5125",
        first.stress[2]
    );
}

#[test]
fn membranes_and_mixed_axisymmetric_models_use_the_expansion() {
    // `membrane1` is a nonlinear M3D4 patch that the equivalent membrane
    // driver rejects; the expanded solids solve it.
    let membrane = parse("membrane1");
    let (expanded, _) = ccx_solver::solve_procedures_with_extras_expanded(
        &membrane,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("membrane solve");
    assert!(expanded.is_some());

    // `axiplane` mixes CAX8 and CPS8; the sector expansion replaces the flat
    // plane-stress element and connects it to the axisymmetric sector.
    let axiplane = parse("axiplane");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &axiplane,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("axiplane solve");
    let expanded = expanded.expect("axiplane must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&axiplane, &expanded, &job);
    // `printoutint.f` writes tensor shear; the CPS8 expansion uses the
    // engineering value, so the recovery halves `exy` to -2.4748e-5 for the
    // first point of element 2 (`axiplane.dat.ref`).
    let point = &recovered.steps[0]
        .elements
        .iter()
        .find(|entry| entry.element == 1)
        .expect("element 2 result")
        .integration_points[0];
    assert!(
        (point.strain[3] + 2.474_822e-5).abs() < 1.0e-7,
        "exy {} vs reference -2.474822e-5",
        point.strain[3]
    );
}

#[test]
fn expanded_frd_contract_matches_ccx_io_expansion() {
    // Contract for `ccx-cli`: the returned model must use exactly the
    // `ccx_io::build_output_mesh` ids/coordinates/connectivity, and the
    // results must be the expanded nodal values so the writer can extrapolate
    // them without the owner-copy collapse of the source mesh.
    for deck in ["boxprofile", "membrane1"] {
        let model = parse(deck);
        let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
            &model,
            &options(true),
            None,
            &DeckExtras::default(),
        )
        .expect("solve");
        let expanded = expanded.expect("deck must use the expansion");
        let (output_model, output_job) =
            ccx_solver::expand_integration::expanded_frd_output(&model, &expanded, &job)
                .unwrap_or_else(|| panic!("{deck}: no 3-D output"));
        let mesh = ccx_io::build_output_mesh(&model, true);
        assert_eq!(output_model.nodes.len(), mesh.nodes.len(), "{deck}");
        for (node, out) in output_model.nodes.iter().zip(&mesh.nodes) {
            assert_eq!(node.id, out.id, "{deck}: node id");
            assert_eq!(node.x, out.x, "{deck}: node coordinate");
        }
        let mut got: Vec<(i32, Vec<i32>)> = output_model
            .elements
            .iter()
            .map(|element| {
                (
                    element.id,
                    element
                        .nodes
                        .iter()
                        .map(|&node| output_model.nodes[node].id)
                        .collect(),
                )
            })
            .collect();
        let mut expected: Vec<(i32, Vec<i32>)> = mesh
            .elements
            .iter()
            .map(|element| (element.id, element.nodes.clone()))
            .collect();
        got.sort_by_key(|entry| entry.0);
        expected.sort_by_key(|entry| entry.0);
        assert_eq!(got, expected, "{deck}: expanded FRD connectivity");
        let path = std::env::temp_dir().join(format!("ccx_expand_{deck}.frd"));
        ccx_io::write_frd(&path, &output_model, &output_job.steps)
            .unwrap_or_else(|error| panic!("{deck}: {error}"));
        let _ = std::fs::remove_file(path);
    }
}

#[test]
fn shell7rot_drilling_projection_matches_reference() {
    // The rotated shell prescribes rotations 4/5 at node 15.  `gen3dboun.f`
    // removes the component along the source nodal normal before the value
    // reaches the expanded knot; without it the deck is 51 % off, with the
    // projection `frdcheck` is within 0.62 %.  Reference node 15:
    // `u_y = 2.24971e-3`, `u_z = -2.24971e-3` (`shell7rot.frd.ref`).
    let model = parse("shell7rot");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("shell7rot must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    let node = model
        .nodes
        .iter()
        .position(|node| node.id == 15)
        .expect("node 15");
    let value = recovered.steps[0].nodal.displacements[node];
    let reference = 2.249_71e-3;
    assert!(
        (value[1] - reference).abs() / reference < 0.02,
        "u_y {} vs reference {reference}",
        value[1]
    );
    assert!(
        (value[2] + reference).abs() / reference < 0.02,
        "u_z {} vs reference {}",
        value[2],
        -reference
    );
}

#[test]
fn b31_nodal_thickness_keeps_the_best_path_and_documents_the_hook() {
    // `b31nodthi` sets a different thickness at nodes 10/11 for element 10.
    // `ccx-expand` already puts that thickness into the expanded geometry,
    // but the equivalent-beam recovery constructs `BeamSectionProps` from the
    // constant `*BEAM SECTION` line in `elements.rs` (no model access), so
    // the recovery cannot use the nodal values.  Propagating them requires a
    // `beam_props(model, element)` hook in `ccx-elements`/`elements.rs`; until
    // then the equivalent path (3.97 %) is the best path.
    let model = parse("b31nodthi");
    assert!(!model.nodal_thickness.is_empty());
    let (expanded, _) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    assert!(expanded.is_none());
}

#[test]
fn shell_layer_blocks_split_the_expanded_bricks() {
    // `shell3` is a two-layer composite `S8R`; `gen3dfrom2d.f` creates one
    // C3D20R per layer.  Build a synthetic step result (the full shell3 solve
    // currently falls back on the port's reduced C3D20R) and check that the
    // layer API returns 8 points per block and both layer indices.
    let model = parse("shell3");
    let expanded = ccx_expand::expand(&model).expect("expand");
    let mut step = ccx_model::StepResult::default();
    for (slot, _) in expanded.model.elements.iter().enumerate() {
        step.elements.push(ccx_model::ElementResult {
            element: slot,
            integration_points: (0..8)
                .map(|_| ccx_model::IntegrationPointResult {
                    point: [0.0; 3],
                    strain: [0.0; 6],
                    stress: [0.0; 6],
                    energy: 0.0,
                })
                .collect(),
        });
    }
    let blocks = ccx_solver::expand_integration::shell_layer_blocks(&model, &expanded, &step);
    assert!(!blocks.is_empty());
    for (element, source) in model.elements.iter().enumerate() {
        let layers: Vec<_> = blocks
            .iter()
            .filter(|block| block.element == element)
            .collect();
        if layers.is_empty() {
            continue;
        }
        assert_eq!(layers.len(), 2, "element {element} layers");
        assert_eq!(layers[0].layer, 0);
        assert_eq!(layers[1].layer, 1);
        for block in layers {
            assert_eq!(
                block.points.len(),
                ccx_shell::points_per_layer(&source.etype)
            );
        }
    }
}

#[test]
fn rot2_moment_uses_the_mean_rotation_angle() {
    // `rot2` loads a moment 6 on node 30 (interior merged section).  The
    // rigid knot used to over-stiffen it (27.7 %); `gen3dforc.f`'s
    // mean-rotation angle brings the tip to 4.99e-2 (reference 4.992431e-2).
    let model = parse("rot2");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("rot2 must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    let node = model
        .nodes
        .iter()
        .position(|node| node.id == 5)
        .expect("node 5");
    let value = recovered.steps[1].nodal.displacements[node][1];
    let reference = 4.992_431e-2;
    assert!(
        (value - reference).abs() / reference < 0.02,
        "tip u_y {value} vs reference {reference}"
    );
}

#[test]
fn membrane2_and_truss2_reach_a_numerical_comparison() {
    // `membrane2` (M3D3, NLGEOM) used to be singular because coplanar
    // membranes were not merged at the shared centre node.  `truss2` (T3D3)
    // cannot step `*CONTROLS` in this port, so its expanded quadratic truss
    // runs linearly with an explicit warning; both must produce steps instead
    // of a solver error.
    for deck in ["membrane2", "truss2"] {
        let model = parse(deck);
        // The CLI forwards the parsed `*STATIC` schedule; use the same here so
        // the nonlinear membrane/truss ramp matches the driver contract.
        let extras = DeckExtras {
            static_schedule: model
                .steps
                .iter()
                .map(|step| {
                    step.static_schedule
                        .map(|schedule| ccx_solver::StaticSchedule {
                            initial: schedule.initial,
                            period: schedule.period,
                            min_increment: schedule.min_increment,
                            max_increment: schedule.max_increment,
                            direct: schedule.direct,
                        })
                })
                .collect(),
            ..DeckExtras::default()
        };
        let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
            &model,
            &options(true),
            None,
            &extras,
        )
        .unwrap_or_else(|error| panic!("{deck}: {error}"));
        let expanded = expanded.unwrap_or_else(|| panic!("{deck} must use the expansion"));
        assert!(!job.steps.is_empty(), "{deck}: no step result");
        assert!(!expanded.model.elements.is_empty());
    }
}

#[test]
fn b32_expanded_solid_results_recover_the_junction_shear() {
    // `beamlin` element 2 is a 10x10 -> 5x5 section change.  The reference
    // C3D20 prints a junction `sxy` of 40.43; the equivalent Timoshenko
    // recovery reports zero.  B32 now keeps the expanded solid result.
    let model = parse("beamlin");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("beamlin must use the expansion");
    let recovered = ccx_solver::expand_integration::recover_job(&model, &expanded, &job);
    let max_shear = recovered.steps[0]
        .elements
        .iter()
        .flat_map(|entry| &entry.integration_points)
        .map(|point| point.stress[4].abs())
        .fold(0.0f64, f64::max);
    assert!(max_shear > 10.0, "max |sxy| {max_shear}");
}

#[test]
fn composite_shell3_uses_the_expanded_path_without_orphan_knots() {
    // The per-layer composite expansion used to create a knot on the three
    // unused base nodes of each group.  Its orphan expansion node (id 212)
    // was a singular pivot, so shell3 fell back.  Composite groups now carry
    // no knot: the reference SPC is distributed to the real layer nodes.
    let model = parse("shell3");
    let (expanded, job) = ccx_solver::solve_procedures_with_extras_expanded(
        &model,
        &options(true),
        None,
        &DeckExtras::default(),
    )
    .expect("solve");
    let expanded = expanded.expect("shell3 must use the expanded path");
    assert!(!job.steps.is_empty());
    // Every generated node must belong to an element or be an MPC/BC node.
    let mut in_element = vec![false; expanded.model.nodes.len()];
    for element in &expanded.model.elements {
        for &node in &element.nodes {
            in_element[node] = true;
        }
    }
    for (index, used) in in_element.iter().enumerate() {
        if *used {
            continue;
        }
        let has_mpc = expanded
            .mpc
            .iter()
            .any(|equation| equation.terms.iter().any(|term| term.node == index));
        let has_bc = expanded
            .model
            .initial_boundary
            .iter()
            .any(|boundary| boundary.node == index);
        assert!(has_mpc || has_bc, "orphan node {index}");
    }
}
