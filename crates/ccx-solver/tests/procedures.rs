//! Procedure-driver tests: heat-transfer mapping, dynamic integration and
//! the documented `*BUCKLE` limitation.
//!
//! The decks are built programmatically because `ccx-solver` does not depend
//! on `ccx-input`; the CLI golden tests exercise the parser-to-writer path on
//! the original `../test` decks.

use ccx_model::{
    Boundary, Cload, Dflux, DynamicOptions, Elastic, ElasticType, Element, ElementType, Equation,
    HeatLabel, HeatTransferOptions, Material, Model, Procedure, Section, Step,
};
use ccx_solver::{SolveError, SolveOptions, solve_heat_step, solve_procedures};

fn add_cube(model: &mut Model) -> Vec<usize> {
    let coords = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let mut indices = Vec::new();
    for (i, x) in coords.iter().enumerate() {
        indices.push(model.add_node((i + 1) as i32, *x).unwrap());
    }
    // `ElementType::nodes()` reports a wrong count for C3D8 in `ccx-model`,
    // so the element is pushed directly (same workaround as the crate tests).
    model.elements.push(Element {
        id: 1,
        etype: ElementType::C3D8,
        nodes: indices.clone(),
        elset: None,
    });
    model.element_map.insert(1, 0);
    indices
}

fn add_solid_material(model: &mut Model, density: Option<f64>, conductivity: Option<f64>) {
    model.materials.push(Material {
        name: "EL".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        density,
        conductivity,
        ..Material::default()
    });
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
}

#[test]
fn heat_transfer_maps_dflux_and_boundaries_to_the_heat_model() {
    let mut model = Model::new();
    let nodes = add_cube(&mut model);
    add_solid_material(&mut model, None, Some(50.0));
    let mut step = Step {
        procedure: Procedure::HeatTransfer,
        heat_transfer: Some(HeatTransferOptions {
            steady: true,
            dt: Some(1.0),
            period: 1.0,
            ..HeatTransferOptions::default()
        }),
        ..Step::default()
    };
    for &node in nodes.iter().take(4) {
        step.boundary.push(Boundary {
            node,
            first_dof: 10,
            last_dof: 10,
            value: 0.0,
            explicit_value: true,
        });
    }
    step.dflux.push(Dflux {
        elements: vec![0],
        // Face S2 is z = 1 for the C3D8 node order.
        label: HeatLabel::Face {
            letter: 'S',
            number: 2,
        },
        magnitude: -100.0,
        amplitude: None,
    });
    model.steps.push(step);

    let results = solve_heat_step(&model, 0, 0.0).expect("heat step");
    assert_eq!(results.len(), 1, "steady state is one increment");
    let result = &results[0];
    assert_eq!(result.increment, 1);
    assert_eq!(result.time, 1.0, "steady result carries the step end time");
    for temperature in result.nodal.temperatures.iter().take(4) {
        assert!(temperature.abs() < 1e-12);
    }
    for (node, temperature) in result.nodal.temperatures.iter().enumerate().skip(4) {
        assert!(
            (temperature + 2.0).abs() < 1e-9,
            "node {node}: {temperature}"
        );
    }
    let points = &result.elements[0].integration_points;
    assert_eq!(points.len(), 8, "C3D8 uses the 2x2x2 stiffness rule");
    for point in points {
        assert!(
            (point.stress[2] - 100.0).abs() < 1e-8,
            "qz={}",
            point.stress[2]
        );
        assert!(point.stress[0].abs() < 1e-8);
        assert!(point.stress[1].abs() < 1e-8);
    }
    // `RFL` is the internal conduction flux: it equals the applied flux at
    // the loaded nodes and the reaction at the prescribed ones.
    let reaction: f64 = result.nodal.reactions.iter().take(4).map(|r| r[0]).sum();
    let applied: f64 = result.nodal.reactions.iter().skip(4).map(|r| r[0]).sum();
    assert!((reaction + applied).abs() < 1e-8);
    assert!((applied + 100.0).abs() < 1e-8);
}

fn dyncube_model() -> Model {
    use ccx_model::MpcTerm;
    let mut model = Model::new();
    let nodes = add_cube(&mut model);
    add_solid_material(&mut model, Some(1.0), None);
    // Tie every dof of nodes 2..8 to node 1: the only free motion is a rigid
    // translation, K u = 0, and the mass is 1.
    for &node in nodes.iter().skip(1) {
        for dof in 0..3 {
            model.initial_equations.push(Equation {
                terms: vec![
                    MpcTerm {
                        node,
                        dof,
                        coef: 1.0,
                    },
                    MpcTerm {
                        node: 0,
                        dof,
                        coef: -1.0,
                    },
                ],
            });
        }
    }
    let mut step = Step {
        procedure: Procedure::Dynamic,
        dynamic: Some(DynamicOptions {
            alpha: -0.05,
            dt: Some(1.0),
            period: 3.0,
            explicit: false,
            direct: Some(true),
        }),
        ..Step::default()
    };
    step.cload.push(Cload {
        node: 0,
        dof: 0,
        value: 1.0,
    });
    model.steps.push(step);
    model
}

#[test]
fn dynamic_rigid_body_matches_the_analytic_constant_acceleration() {
    let model = dyncube_model();
    let job = solve_procedures(&model, &SolveOptions::default()).expect("dynamic job");
    assert_eq!(job.steps.len(), 3);
    for result in &job.steps {
        assert_eq!(result.nodal.displacements.len(), 8);
        // u = F t^2 / (2 m) with F = 1, m = 1.
        let expected = 0.5 * result.time * result.time;
        assert!(
            (result.nodal.displacements[0][0] - expected).abs() < 1e-10,
            "time {}: u={} expected {expected}",
            result.time,
            result.nodal.displacements[0][0]
        );
        // Every tied node follows node 1.
        for displacement in result.nodal.displacements.iter().skip(1) {
            assert!((displacement[0] - expected).abs() < 1e-10);
        }
    }
}

#[test]
fn buckle_reports_the_documented_limitation() {
    let mut model = Model::new();
    add_cube(&mut model);
    add_solid_material(&mut model, Some(1.0), None);
    model.steps.push(Step {
        procedure: Procedure::Buckle,
        ..Step::default()
    });
    let error = solve_procedures(&model, &SolveOptions::default()).expect_err("buckle");
    assert!(matches!(error, SolveError::UnsupportedBuckling), "{error}");
}

/// Regression for the axisymmetric `MASS` dof handling (`mass1`/`mass3`).
///
/// `MASS` must not create dofs on its own (`mastruct.c`); on the `CAX8R`
/// node of `mass3` the mass therefore acts on the two active dofs instead of
/// introducing a singular third one.  `mass1` covers the 3-D `C3D20R` case
/// where the surrounding elements provide all three translations.
#[test]
fn mass_decks_solve_without_spurious_mass_dofs() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test");
    for name in ["mass1", "mass3"] {
        let deck = root.join(format!("{name}.inp"));
        let model = ccx_input::parse_file(&deck).expect("parse mass deck");
        let job = solve_procedures(&model, &SolveOptions::default())
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert!(!job.steps.is_empty(), "{name} produced no results");
        let displacements = &job.steps.last().unwrap().nodal.displacements;
        assert!(
            displacements
                .iter()
                .flatten()
                .all(|value| value.is_finite()),
            "{name} produced non-finite displacements"
        );
    }
}
