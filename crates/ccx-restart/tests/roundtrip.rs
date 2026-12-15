//! Round-trip tests for the restart format.
//!
//! * [`hand_built_model_covers_every_field`] constructs a model that exercises
//!   every `Model`/`Step`/`Material`/`Section` variant and compares the read
//!   back [`RestartFile`] with the original.
//! * [`real_decks_round_trip`] parses actual CalculiX decks from `../test`
//!   with `ccx-input` and compares the full model after a round trip.
//! * [`writing_is_deterministic`] checks byte-identical output.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use ccx_input::parse_file;
use ccx_model::{
    Adjust, Amplitude, BeamShape, Boundary, BucklingOptions, Cflux, Cload, ComplexFrequencyKind,
    ComplexFrequencyOptions, ContactPair, ContactPrintRequest, ContactTotals, ContactType,
    CoupledOptions, Coupling, CouplingKind, CreepKind, CreepLaw, CyclicModeSelection,
    DamageCriterion, DamageEvolution, DamageInitiation, DataTableKind, Dflux, DiscreteKind,
    Distribution, DistributionRow, Dload, DynamicOptions, Elastic, ElasticType, ElementResult,
    ElementType, Equation, ExpansionOrigin, ExpansionProvenance, FaceLabel, Field, Film,
    FrequencyOptions, Friction, GapConductance, GapDefinition, GapEntry, GapHeatGeneration,
    HardeningKind, HeatLabel, HeatTransferOptions, Hyperelastic, HyperelasticBase,
    HyperelasticKind, InitialSolution, InitialTensor, IntegrationPointResult, Material,
    ModalDamping, ModeDamping, Model, ModelChange, ModelChangeKind, MohrCoulomb,
    MohrCoulombHardening, MohrCoulombHardeningRow, MohrCoulombRow, MpcDefinition, MpcTerm,
    NetworkMpc, NodalResults, Orientation, OutputOptions, OutputRequest, PhysicalConstants,
    PlasticTable, PressureOverclosure, PretensionSection, Procedure, Radiate, RateDependent,
    RestartOptions, RigidBody, Section, SectionControls, SectionPrintRequest, ShellLayer, Step,
    StepOutput, StepResult, SubstructureOptions, Surface, SurfaceBehavior, SurfaceInteraction,
    TemperatureLoad, Tie, Transform, TransformF, TransformKind, UserElementDef, UserMaterial,
    UserMaterialKind, ViscoOptions,
};
use ccx_restart::{FORMAT_VERSION, RestartFile, read_restart, write_restart};

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-restart-tests-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn round_trip(state: &RestartFile, name: &str) -> RestartFile {
    let path = temp_path(name);
    write_restart(&path, state).expect("write restart");
    read_restart(&path).expect("read restart")
}

// ---------------------------------------------------------------------------
// Hand-built model
// ---------------------------------------------------------------------------

fn plastic_table(hardening: HardeningKind) -> PlasticTable {
    PlasticTable {
        yield_stress: vec![(0.0, 200.0), (0.02, 250.0)],
        hardening,
        temperatures: vec![20.0, 300.0],
        curves: vec![
            vec![(0.0, 200.0), (0.02, 250.0)],
            vec![(0.0, 150.0), (0.05, 180.0)],
        ],
    }
}

fn materials() -> Vec<Material> {
    let first = Material {
        name: "STEEL".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: vec![vec![210_000.0, 0.3, 20.0], vec![200_000.0, 0.31, 500.0]],
        }),
        density: Some(7.85e-9),
        expansion: Some(1.2e-5),
        expansion_zero: Some(293.0),
        conductivity: Some(0.05),
        specific_heat: Some(4.5e8),
        damping: Some((0.02, 1.0e-5)),
        damping_structural: Some(0.01),
        expansion_kind: Some(DataTableKind::Orthotropic),
        expansion_table: vec![(1.2e-5, 20.0), (1.3e-5, 300.0)],
        expansion_table_rows: vec![vec![1.2e-5, 1.3e-5, 1.4e-5, 20.0]],
        conductivity_table: vec![(0.05, 20.0), (0.04, 400.0)],
        conductivity_table_rows: vec![vec![0.05, 0.04, 0.03, 20.0]],
        specific_heat_table: vec![(4.5e8, 20.0), (5.0e8, 400.0)],
        plastic: Some(plastic_table(HardeningKind::JohnsonCook)),
        mohr_coulomb: Some(MohrCoulomb {
            friction_angle: 20.0,
            dilation_angle: 10.0,
            cohesion: 5.0,
            table: vec![MohrCoulombRow {
                friction_angle: 20.0,
                dilation_angle: 10.0,
                temperature: 293.0,
            }],
            hardening: Some(MohrCoulombHardening {
                rows: vec![MohrCoulombHardeningRow {
                    cohesion: 5.0,
                    plastic_strain: 0.0,
                    temperature: 293.0,
                }],
            }),
        }),
        hyperelastic: Some(Hyperelastic {
            model: HyperelasticKind::Option2(HyperelasticBase::Ogden),
            constants: vec![(1.0, 20.0), (2.0, 400.0)],
            table: vec![vec![1.0, 2.0], vec![1.5, 2.5]],
            temperatures: vec![20.0, 400.0],
        }),
        creep: Some(CreepLaw {
            law: CreepKind::User,
            constants: vec![1.0e-5, 3.0, 0.5],
            table: vec![vec![1.0e-5, 3.0, 0.5, 20.0]],
        }),
        cyclic_hardening: Some(plastic_table(HardeningKind::Kinematic)),
        user_material: Some(UserMaterial {
            kind: UserMaterialKind::Mechanical,
            constants: 7,
            table: vec![vec![1.0, 2.0, 3.0, 20.0]],
        }),
        johnson_cook: Some(vec![300.0, 500.0, 0.3, 1.0, 1500.0, 20.0]),
        rate_dependent: Some(RateDependent {
            johnson_cook: true,
            c: 0.014,
            reference_strain_rate: 1.0,
            temperatures: vec![20.0, 400.0],
            table: vec![vec![0.014, 1.0, 20.0], vec![0.02, 2.0, 400.0]],
        }),
        damage_initiation: Some(DamageInitiation {
            criterion: DamageCriterion::JohnsonCook,
            limit: 1.0,
            constants: vec![0.1, 0.2, 0.3, 0.4, 0.5, 1500.0, 20.0, 1.0],
            temperatures: vec![20.0, 400.0],
            table: vec![vec![0.1, 0.2, 0.3], vec![0.2, 0.3, 0.4]],
        }),
        damage_evolution: Some(DamageEvolution {
            kind: Some("ENERGY".to_string()),
            parameters: vec![
                ("TYPE".to_string(), "ENERGY".to_string()),
                ("KEY".to_string(), "VALUE WITH SPACE".to_string()),
            ],
            table: vec![vec![1.0, 2.0], vec![3.0, 4.0]],
        }),
    };

    let second = Material {
        name: "ORTHO".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Orthotropic,
            young: 1000.0,
            poisson: 0.1,
            table: vec![],
        }),
        expansion_kind: Some(DataTableKind::Isotropic),
        expansion_table: vec![(1.0e-6, 0.0)],
        conductivity_table: vec![(2.0, 0.0)],
        specific_heat_table: vec![(3.0, 0.0)],
        hyperelastic: Some(Hyperelastic {
            model: HyperelasticKind::Option3(HyperelasticBase::ReducedPolynomial),
            constants: vec![(4.0, 20.0)],
            table: vec![vec![4.0]],
            temperatures: vec![20.0],
        }),
        creep: Some(CreepLaw {
            law: CreepKind::Unknown("BAILEY-NORTON".to_string()),
            constants: vec![],
            table: vec![],
        }),
        plastic: Some(plastic_table(HardeningKind::Combined)),
        rate_dependent: Some(RateDependent {
            johnson_cook: false,
            c: 0.0,
            reference_strain_rate: 0.0,
            temperatures: vec![],
            table: vec![],
        }),
        damage_initiation: Some(DamageInitiation {
            criterion: DamageCriterion::RiceTracey,
            limit: 0.5,
            constants: vec![1.0e-4],
            temperatures: vec![20.0],
            table: vec![vec![1.0e-4]],
        }),
        ..Default::default()
    };

    let third = Material {
        name: "ENGINEERING".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::EngineeringConstants,
            young: 5.0,
            poisson: 0.2,
            table: vec![vec![1.0]],
        }),
        conductivity: Some(1.0),
        specific_heat: Some(2.0),
        expansion_kind: Some(DataTableKind::Anisotropic),
        expansion_table_rows: vec![vec![1.0, 2.0, 3.0, 0.0]],
        conductivity_table_rows: vec![vec![1.0, 2.0, 3.0, 0.0]],
        hyperelastic: Some(Hyperelastic {
            model: HyperelasticKind::Unknown("MY MODEL".to_string()),
            constants: vec![],
            table: vec![],
            temperatures: vec![],
        }),
        creep: Some(CreepLaw {
            law: CreepKind::Norton,
            constants: vec![1.0, 2.0, 3.0],
            table: vec![],
        }),
        plastic: Some(plastic_table(HardeningKind::User)),
        ..Default::default()
    };

    let mut list = vec![first, second, third];
    // Cover the remaining `HyperelasticKind` variants and the default
    // (isotropic) hardening of `PlasticTable`.
    for (index, model) in [
        HyperelasticKind::ArrudaBoyce,
        HyperelasticKind::MooneyRivlin,
        HyperelasticKind::NeoHooke,
        HyperelasticKind::Ogden,
        HyperelasticKind::Polynomial,
        HyperelasticKind::ReducedPolynomial,
        HyperelasticKind::VanDerWaals,
        HyperelasticKind::Yeoh,
    ]
    .into_iter()
    .enumerate()
    {
        list.push(Material {
            name: format!("HYPER{index}"),
            hyperelastic: Some(Hyperelastic {
                model,
                constants: vec![],
                table: vec![],
                temperatures: vec![],
            }),
            plastic: if index == 0 {
                Some(plastic_table(HardeningKind::Isotropic))
            } else {
                None
            },
            ..Default::default()
        });
    }
    list
}

fn sections() -> Vec<Section> {
    let layer = ShellLayer {
        thickness: 0.5,
        material: 0,
        orientation: Some(1),
    };
    let mut list = vec![
        Section::Solid {
            elements: vec![0, 1],
            material: 0,
            orientation: Some(0),
            thickness: Some(2.0),
        },
        Section::Solid {
            elements: vec![2],
            material: 1,
            orientation: None,
            thickness: None,
        },
        Section::Shell {
            elements: vec![1],
            material: 0,
            orientation: Some(1),
            thickness: 1.0,
            offset: 0.1,
            nodal_thickness: true,
            layers: vec![
                layer.clone(),
                ShellLayer {
                    thickness: 0.25,
                    material: 2,
                    orientation: None,
                },
            ],
        },
        Section::Membrane {
            elements: vec![2],
            material: 2,
            thickness: 0.3,
            orientation: None,
            offset: -0.2,
            nodal_thickness: false,
            layers: vec![layer],
        },
        Section::Beam {
            elements: vec![3],
            material: 0,
            orientation: Some(0),
            thickness: [0.1, 0.2],
            shape: Some(BeamShape::Rectangular {
                width: 0.1,
                height: 0.2,
            }),
            normal: Some([0.0, 1.0, 0.0]),
            offset: [0.0, 0.5],
            nodal_thickness: true,
            general_props: Some(vec![1.0, 2.0, 3.0, 4.0, 5.0]),
        },
        Section::Beam {
            elements: vec![3],
            material: 0,
            orientation: None,
            thickness: [0.0, 0.0],
            shape: Some(BeamShape::Circular { radius: 0.05 }),
            normal: None,
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        Section::Beam {
            elements: vec![3],
            material: 1,
            orientation: None,
            thickness: [0.0, 0.0],
            shape: Some(BeamShape::Pipe {
                outer: 0.1,
                inner: 0.08,
            }),
            normal: None,
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        Section::Beam {
            elements: vec![3],
            material: 1,
            orientation: None,
            thickness: [0.0, 0.0],
            shape: Some(BeamShape::Box {
                width: 0.2,
                height: 0.3,
                t: [0.01, 0.02, 0.03, 0.04],
            }),
            normal: None,
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        Section::Beam {
            elements: vec![3],
            material: 2,
            orientation: None,
            thickness: [0.0, 0.0],
            shape: Some(BeamShape::General {
                area: 1.0,
                i11: 2.0,
                i12: 0.1,
                i22: 3.0,
                j: 4.0,
            }),
            normal: Some([1.0, 0.0, 0.0]),
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        Section::Beam {
            elements: vec![3],
            material: 2,
            orientation: None,
            thickness: [0.2, 0.3],
            shape: None,
            normal: None,
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        Section::Fluid {
            elements: vec![0],
            material: 2,
            kind: Some("PIPE".to_string()),
            constants: vec![1.0, 2.0, 3.0, 4.0],
            liquid: true,
            manning: false,
        },
        Section::User {
            elements: vec![1],
            material: 0,
            constants: vec![9.0, 8.0],
        },
        Section::Discrete {
            elements: vec![3],
            material: 0,
            kind: DiscreteKind::Spring,
            value: 123.0,
            dof: Some(2),
            dof2: None,
        },
        Section::Discrete {
            elements: vec![3],
            material: 0,
            kind: DiscreteKind::Mass,
            value: 0.5,
            dof: None,
            dof2: None,
        },
    ];
    // Keep the compiler honest about `list` mutation in future edits.
    list.shrink_to_fit();
    list
}

fn output_request(keys: &[&str], frequency: usize) -> OutputRequest {
    OutputRequest {
        keys: keys.iter().map(|k| k.to_string()).collect(),
        node_set: Some(vec![0, 2]),
        element_set: None,
        node_set_name: Some("N1".to_string()),
        element_set_name: None,
        frequency,
        global: true,
        output: Some("3D".to_string()),
        totals: true,
    }
}

fn steps() -> Vec<Step> {
    let double_term = Equation {
        terms: vec![
            MpcTerm {
                node: 3,
                dof: 1,
                coef: 1.0,
            },
            MpcTerm {
                node: 0,
                dof: 1,
                coef: -1.0,
            },
        ],
    };

    let mut static_step = Step {
        name: Some("static step".to_string()),
        procedure: Procedure::Static,
        increments: 3,
        time_increment: Some(0.25),
        nlgeom: Some(true),
        perturbation: true,
        max_increment: Some(10),
        amplitude_step: true,
        boundary: vec![
            Boundary {
                node: 0,
                first_dof: 0,
                last_dof: 2,
                value: 0.0,
                explicit_value: false,
            },
            Boundary {
                node: 1,
                first_dof: 1,
                last_dof: 1,
                value: 0.5,
                explicit_value: true,
            },
        ],
        cload: vec![Cload {
            node: 2,
            dof: 2,
            value: -10.0,
        }],
        dload: vec![
            Dload::Pressure {
                faces: vec![
                    (0, FaceLabel::S(1)),
                    (1, FaceLabel::P(2)),
                    (2, FaceLabel::ShellFace(-1)),
                ],
                magnitude: 0.5,
            },
            Dload::Gravity {
                elements: vec![0, 1],
                magnitude: 9.81,
                direction: [0.0, -1.0, 0.0],
            },
            Dload::BodyForce {
                elements: vec![2],
                direction: [1.0, 0.0, 0.0],
                magnitude: 2.0,
            },
            Dload::Centrifugal {
                elements: vec![0],
                omega2: 100.0,
                point: [1.0, 2.0, 3.0],
                axis: [0.0, 0.0, 1.0],
            },
        ],
        equations: vec![double_term.clone()],
        output: StepOutput {
            node_print: vec![output_request(&["U", "RF"], 1)],
            el_print: vec![output_request(&[], 2)],
            node_file: vec![output_request(&["U"], 1)],
            el_file: vec![output_request(&["S", "NOE"], 1)],
        },
        boundary_amplitude: BTreeMap::from([
            ((0, 0), "AMP1".to_string()),
            ((1, 1), "AMP 2".to_string()),
        ]),
        cload_amplitude: BTreeMap::from([((2, 2), "AMP1".to_string())]),
        dload_amplitude: vec![
            Some("AMP1".to_string()),
            None,
            Some("AMP 2".to_string()),
            None,
        ],
        temperature: vec![
            TemperatureLoad {
                values: vec![(0, 20.0), (1, 100.0)],
                amplitude: Some("TAMP".to_string()),
            },
            TemperatureLoad {
                values: vec![],
                amplitude: None,
            },
        ],
        dflux: vec![
            Dflux {
                elements: vec![0, 1],
                label: HeatLabel::Face {
                    letter: 'S',
                    number: 2,
                },
                magnitude: 5.0,
                amplitude: Some("FAMP".to_string()),
            },
            Dflux {
                elements: vec![2],
                label: HeatLabel::Body,
                magnitude: 1.0,
                amplitude: None,
            },
            Dflux {
                elements: vec![3],
                label: HeatLabel::All,
                magnitude: 0.0,
                amplitude: None,
            },
        ],
        cflux: vec![Cflux {
            node: 4,
            dof: 10,
            magnitude: 3.0,
        }],
        film: vec![
            Film {
                elements: vec![0],
                label: HeatLabel::Face {
                    letter: 'F',
                    number: 3,
                },
                sink_temperature: 300.0,
                coefficient: 0.02,
                sink_node: Some(1),
                amplitude: Some("FILMAMP".to_string()),
            },
            Film {
                elements: vec![1],
                label: HeatLabel::All,
                sink_temperature: 0.0,
                coefficient: 1.0,
                sink_node: None,
                amplitude: None,
            },
        ],
        radiate: vec![
            Radiate {
                elements: vec![0],
                label: HeatLabel::Face {
                    letter: 'R',
                    number: 4,
                },
                sink_temperature: 400.0,
                emissivity: 0.8,
                sink_node: Some(2),
                cavity: Some(1),
                amplitude: Some("RADAMP".to_string()),
            },
            Radiate {
                elements: vec![1],
                label: HeatLabel::All,
                sink_temperature: 0.0,
                emissivity: 0.5,
                sink_node: None,
                cavity: None,
                amplitude: None,
            },
        ],
        output_options: Some(OutputOptions {
            frequency: Some(2),
            frequency_f: Some(3),
        }),
        restart: Some(RestartOptions {
            read: true,
            write: true,
            step: Some(2),
            frequency: Some(4),
            overlay: true,
        }),
        buckle: Some(BucklingOptions {
            nev: 2,
            tol: 1.0e-3,
            ncv: 8,
            mxiter: 250,
        }),
        no_analysis: true,
        section_print: vec![
            SectionPrintRequest {
                name: "SEC1".to_string(),
                surface: "SURF1".to_string(),
                labels: vec!["SOF".to_string(), "SOM".to_string(), "SOAREA".to_string()],
                frequency: Some(2),
            },
            SectionPrintRequest {
                name: String::new(),
                surface: "NODESURF".to_string(),
                labels: vec![],
                frequency: None,
            },
        ],
        modal_damping: Some(ModalDamping {
            rayleigh: true,
            alpha: Some(0.01),
            beta: Some(0.02),
            modes: vec![
                ModeDamping {
                    lowest: 1,
                    highest: 3,
                    ratio: 0.05,
                },
                ModeDamping {
                    lowest: 4,
                    highest: 4,
                    ratio: 0.1,
                },
            ],
        }),
        contact_file: vec![output_request(&["CDIS", "CSTR"], 3)],
        contact_print: vec![
            ContactPrintRequest {
                keys: vec!["CDIS".to_string(), "CF".to_string()],
                slave_surface: Some("SURF1".to_string()),
                master_surface: Some("NODESURF".to_string()),
                node_set_name: Some("NALL".to_string()),
                node_set: Some(vec![0, 1]),
                frequency: 1,
                frequency_f: Some(5),
                totals: ContactTotals::Yes,
                time_points: Some("TP1".to_string()),
            },
            ContactPrintRequest {
                keys: vec![],
                slave_surface: None,
                master_surface: None,
                node_set_name: None,
                node_set: None,
                frequency: 2,
                frequency_f: None,
                totals: ContactTotals::Only,
                time_points: None,
            },
            ContactPrintRequest {
                totals: ContactTotals::None,
                ..Default::default()
            },
        ],
        ..Default::default()
    };
    static_step.boundary_amplitude.insert((2, 0), String::new());

    let mut frequency_step = Step {
        name: None,
        procedure: Procedure::Frequency,
        increments: 1,
        frequency: Some(FrequencyOptions {
            nev: Some(10),
            lower: 1.0,
            upper: 1000.0,
        }),
        equations: vec![double_term.clone()],
        ..Default::default()
    };
    frequency_step.dload_amplitude.push(None);

    let dynamic_step = Step {
        name: Some("dynamic".to_string()),
        procedure: Procedure::Dynamic,
        dynamic: Some(DynamicOptions {
            alpha: -0.05,
            dt: Some(1.0e-4),
            period: 0.01,
            explicit: true,
            direct: Some(false),
        }),
        ..Default::default()
    };

    let buckle_step = Step {
        procedure: Procedure::Buckle,
        buckling: Some(BucklingOptions {
            nev: 4,
            tol: 1.0e-4,
            ncv: 12,
            mxiter: 500,
        }),
        ..Default::default()
    };

    let heat_step = Step {
        procedure: Procedure::HeatTransfer,
        heat_transfer: Some(HeatTransferOptions {
            steady: false,
            dt: Some(0.5),
            period: 10.0,
            frequency: false,
            modal_dynamic: false,
            storage: false,
            nev: None,
        }),
        ..Default::default()
    };

    let coupled_step = Step {
        procedure: Procedure::CoupledTemperatureDisplacement,
        coupled: Some(CoupledOptions {
            alpha: -0.1,
            dt: Some(0.05),
            period: 2.0,
            steady: true,
            compressible: true,
            direct: Some(false),
            thermal_dt: Some(0.01),
            min_increment: 1.0e-6,
            max_increment: 0.5,
            max_temperature_change: Some(20.0),
            time_reset: true,
            total_time_at_start: Some(3.5),
            solver: Some("SPOOLES".to_string()),
        }),
        ..Default::default()
    };

    let visco_step = Step {
        procedure: Procedure::Other,
        visco: Some(ViscoOptions {
            dt: Some(1.0e-3),
            period: 10.0,
            min_increment: 1.0e-8,
            max_increment: 1.0,
            direct: true,
            solver: Some("ITERATIVE SCALING".to_string()),
            cetol: Some(1.0e-4),
        }),
        ..Default::default()
    };

    let other_step = Step {
        name: Some("".to_string()),
        procedure: Procedure::Other,
        substructure: Some(SubstructureOptions {
            solver: Some("SPOOLES".to_string()),
        }),
        ..Default::default()
    };

    vec![
        static_step,
        frequency_step,
        dynamic_step,
        buckle_step,
        heat_step,
        coupled_step,
        visco_step,
        other_step,
    ]
}

fn hand_built() -> RestartFile {
    let mut model = ccx_model::Model::new();
    model.heading = Some("hand built restart model\nsecond heading line".to_string());
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(10, ElementType::C3D4, vec![0, 1, 2, 3])
        .unwrap();
    model
        .add_element(11, ElementType::S4, vec![0, 1, 2, 3])
        .unwrap();
    model
        .add_element(
            12,
            ElementType::Unsupported("C3D8T".to_string()),
            vec![0, 1, 2, 3, 0, 1, 2, 3],
        )
        .unwrap();
    model.add_element(13, ElementType::B31, vec![0, 1]).unwrap();
    model.elements[0].elset = Some("EALL".to_string());

    model.node_sets = BTreeMap::from([
        ("NALL".to_string(), vec![0, 1, 2, 3]),
        ("NONE".to_string(), vec![]),
    ]);
    model.element_sets = BTreeMap::from([
        ("EALL".to_string(), vec![0, 1, 2, 3]),
        ("EBEAM".to_string(), vec![3]),
    ]);

    model.materials = materials();
    model.sections = sections();
    model.orientations = vec![
        Orientation {
            name: "OR1".to_string(),
            point_a: [1.0, 0.0, 0.0],
            point_b: [0.0, 1.0, 0.0],
            rotation_deg: 30.0,
            distribution: None,
        },
        Orientation {
            name: "OR 2".to_string(),
            point_a: [0.0, 0.0, 1.0],
            point_b: [1.0, 0.0, 0.0],
            rotation_deg: -45.0,
            distribution: Some("DIST1".to_string()),
        },
    ];
    model.distributions = vec![
        Distribution {
            name: "DIST1".to_string(),
            rows: vec![
                DistributionRow {
                    elset: None,
                    values: [1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
                },
                DistributionRow {
                    elset: Some("EALL".to_string()),
                    values: [0.0, 1.0, 0.0, -1.0, 0.0, 0.0],
                },
            ],
        },
        Distribution {
            name: "DIST2".to_string(),
            rows: vec![],
        },
    ];
    model.surfaces = BTreeMap::from([
        (
            "SURF1".to_string(),
            Surface {
                name: "SURF1".to_string(),
                faces: vec![
                    (0, FaceLabel::S(1)),
                    (1, FaceLabel::P(3)),
                    (2, FaceLabel::ShellFace(1)),
                    (3, FaceLabel::ShellFace(-1)),
                ],
                nodes: vec![0, 1, 2],
            },
        ),
        (
            "NODESURF".to_string(),
            Surface {
                name: "NODESURF".to_string(),
                faces: vec![],
                nodes: vec![2, 3],
            },
        ),
    ]);

    model.initial_boundary = vec![Boundary {
        node: 0,
        first_dof: 0,
        last_dof: 1,
        value: 0.0,
        explicit_value: false,
    }];
    model.initial_boundary_amplitude = BTreeMap::from([((0, 0), "IBAMP".to_string())]);
    model.initial_equations = vec![Equation {
        terms: vec![
            MpcTerm {
                node: 2,
                dof: 2,
                coef: 1.0,
            },
            MpcTerm {
                node: 3,
                dof: 2,
                coef: -1.0,
            },
        ],
    }];
    model.steps = steps();

    model.physical_constants = PhysicalConstants {
        absolute_zero: Some(-273.15),
        stefan_boltzmann: Some(5.67e-8),
        newton_gravity: Some(9.81),
    };
    model.initial_temperature = vec![(0, 20.0), (1, 25.5)];
    model.initial_temperature_gradient = vec![(0, [1.0, -1.0]), (3, [0.0, 0.0])];
    model.initial_velocity = vec![(0, 0, 1.0), (1, 1, -2.0), (2, 2, 0.0)];
    model.initial_stress = vec![InitialTensor {
        element: 0,
        integration_point: 1,
        values: [1.0, 2.0, 3.0, 0.1, 0.2, 0.3],
    }];
    model.initial_plastic_strain = vec![InitialTensor {
        element: 1,
        integration_point: 2,
        values: [0.01, 0.02, 0.03, 0.0, 0.0, 0.0],
    }];
    model.initial_displacement = vec![(0, 0, 1.0e-4), (1, 1, -2.0e-4), (2, 2, 0.0)];
    model.initial_pressure = vec![(0, 101_325.0), (1, 0.0)];
    model.initial_total_pressure = vec![(2, 2.0e5)];
    model.initial_mass_flow = vec![(3, 0.125)];
    model.initial_turbulence = vec![(0, vec![1.0, 2.0, 3.0]), (1, vec![])];
    model.initial_solution = Some(InitialSolution { user: true });
    model.initial_stress_user = true;

    model.amplitudes = vec![
        Amplitude {
            name: "AMP1".to_string(),
            points: vec![(0.0, 0.0), (1.0, 1.0), (2.0, 0.5)],
            total_time: true,
            user: false,
            shift: [0.5, -0.5],
        },
        Amplitude {
            name: "AMP 2".to_string(),
            points: vec![],
            total_time: false,
            user: true,
            shift: [0.0, 0.0],
        },
    ];

    model.transforms = vec![
        Transform {
            name: "T1".to_string(),
            kind: TransformKind::Rectangular,
            params: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            nodes: vec![0, 1],
        },
        Transform {
            name: "T2".to_string(),
            kind: TransformKind::Cylindrical,
            params: [0.0; 6],
            nodes: vec![],
        },
    ];

    model.couplings = vec![
        Coupling {
            name: "C1".to_string(),
            kind: CouplingKind::Kinematic,
            nodes: vec![0, 1, 2],
            ref_node: 3,
            dofs: vec![0, 1, 2],
            surface: Some("SURF1".to_string()),
            orientation: Some(0),
            cyclic_symmetry: true,
        },
        Coupling {
            name: "C2".to_string(),
            kind: CouplingKind::Distributing,
            nodes: vec![],
            ref_node: 0,
            dofs: vec![],
            surface: None,
            orientation: None,
            cyclic_symmetry: false,
        },
    ];

    model.rigid_bodies = vec![
        RigidBody {
            nset: Some("NALL".to_string()),
            elset: None,
            ref_node: Some(0),
            rot_node: Some(1),
        },
        RigidBody {
            nset: None,
            elset: Some("EALL".to_string()),
            ref_node: None,
            rot_node: None,
        },
    ];

    model.contact_pairs = vec![
        ContactPair {
            slave_surface: "SURF1".to_string(),
            master_surface: "NODESURF".to_string(),
            interaction: "INT1".to_string(),
            kind: ContactType::NodeToSurface,
            small_sliding: true,
            adjust: Some(0.01),
            adjust_set: None,
            linear: false,
        },
        ContactPair {
            slave_surface: "NODESURF".to_string(),
            master_surface: "SURF1".to_string(),
            interaction: "INT2".to_string(),
            kind: ContactType::Mortar,
            small_sliding: false,
            adjust: None,
            adjust_set: Some("NALL".to_string()),
            linear: true,
        },
        ContactPair {
            slave_surface: "SURF1".to_string(),
            master_surface: "SURF1".to_string(),
            interaction: "INT1".to_string(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        },
        ContactPair {
            slave_surface: "NODESURF".to_string(),
            master_surface: "NODESURF".to_string(),
            interaction: "INT2".to_string(),
            kind: ContactType::Massless,
            small_sliding: true,
            adjust: Some(-0.5),
            adjust_set: None,
            linear: true,
        },
    ];

    model.interactions = vec![
        SurfaceInteraction {
            name: "INT1".to_string(),
            friction: Some(Friction {
                coefficient: 0.2,
                stick_slope: Some(1.0e5),
            }),
            gap_conductance: Some(GapConductance {
                table: vec![(1.0, 0.0, 20.0), (2.0, 10.0, 30.0)],
                user: true,
            }),
            contact_damping: None,
            surface_behavior: Some(SurfaceBehavior {
                pressure_overclosure: PressureOverclosure::Exponential,
                k: Some(1.0e4),
                p0: Some(12.0),
                c0: Some(0.01),
                tension: Some(0.0),
                c0coef: Some(2.5),
                table: vec![vec![1.0, 0.0, 20.0], vec![2.0, 0.1, 30.0]],
            }),
        },
        SurfaceInteraction {
            name: "INT2".to_string(),
            friction: None,
            gap_conductance: None,
            contact_damping: None,
            surface_behavior: None,
        },
        SurfaceInteraction {
            name: "INT3".to_string(),
            friction: Some(Friction {
                coefficient: 0.0,
                stick_slope: None,
            }),
            gap_conductance: Some(GapConductance {
                table: vec![],
                user: false,
            }),
            contact_damping: None,
            surface_behavior: Some(SurfaceBehavior {
                pressure_overclosure: PressureOverclosure::Tabular,
                k: None,
                p0: None,
                c0: None,
                tension: None,
                c0coef: None,
                table: vec![vec![0.0, 0.0], vec![10.0, 0.01]],
            }),
        },
        SurfaceInteraction {
            name: "INT4".to_string(),
            friction: None,
            gap_conductance: None,
            contact_damping: None,
            surface_behavior: Some(SurfaceBehavior {
                pressure_overclosure: PressureOverclosure::Linear,
                ..Default::default()
            }),
        },
        SurfaceInteraction {
            name: "INT5".to_string(),
            friction: None,
            gap_conductance: None,
            contact_damping: None,
            surface_behavior: Some(SurfaceBehavior {
                pressure_overclosure: PressureOverclosure::Tied,
                ..Default::default()
            }),
        },
        SurfaceInteraction {
            name: "INT6".to_string(),
            friction: None,
            gap_conductance: None,
            contact_damping: None,
            surface_behavior: Some(SurfaceBehavior {
                pressure_overclosure: PressureOverclosure::Hard,
                ..Default::default()
            }),
        },
    ];

    model.nodal_thickness = vec![(0, [0.1, 0.2]), (2, [0.3, 0.4])];

    model.gaps = vec![
        GapDefinition {
            elset: "GAPSET".to_string(),
            elements: vec![0, 1],
            entries: vec![
                GapEntry {
                    clearance: 0.01,
                    normal: [0.0, 1.0, 0.0],
                    spring_constant: 1.0e8,
                    infinite_clearance_force: 1.0e-3,
                    raw: vec![0.01, 0.0, 1.0, 0.0, 1.0e8, 1.0e-3],
                },
                GapEntry::default(),
            ],
        },
        GapDefinition {
            elset: "EMPTY".to_string(),
            elements: vec![],
            entries: vec![],
        },
    ];
    model.gap_heat_generation = vec![
        GapHeatGeneration {
            interaction: "INT1".to_string(),
            user: false,
            conversion_factor: 0.5,
            weighting_factor: 0.25,
            differential_velocity: -0.01,
        },
        GapHeatGeneration {
            interaction: "INT2".to_string(),
            user: true,
            conversion_factor: 1.0,
            weighting_factor: 1.0,
            differential_velocity: 2.0,
        },
    ];

    model.network_mpcs = vec![NetworkMpc {
        kind: "NETWORK".to_string(),
        terms: vec![
            MpcTerm {
                node: 0,
                dof: 10,
                coef: 1.0,
            },
            MpcTerm {
                node: 1,
                dof: 10,
                coef: -1.0,
            },
        ],
    }];

    model.user_elements = vec![UserElementDef {
        kind: "U1".to_string(),
        nodes: 4,
        integration_points: 8,
        max_dof: 3,
    }];

    model.fields = vec![Field {
        variable: 1,
        values: vec![(0, 1.5), (1, 2.5)],
    }];

    model.section_controls = vec![
        SectionControls {
            name: Some("SC1".to_string()),
            parameters: vec![
                ("HOURGLASS".to_string(), "STIFFNESS".to_string()),
                ("KEY".to_string(), "VALUE WITH SPACE".to_string()),
            ],
        },
        SectionControls {
            name: None,
            parameters: vec![],
        },
    ];

    model.transform_f = vec![
        TransformF {
            surface: Some("SURF1".to_string()),
            kind: TransformKind::Cylindrical,
            params: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
        },
        TransformF {
            surface: None,
            kind: TransformKind::Rectangular,
            params: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        },
    ];

    model.mpcs = vec![
        MpcDefinition {
            label: "BEAM".to_string(),
            nodes: vec![0, 1, 2],
            references: vec!["1".to_string(), "2".to_string(), "NSET".to_string()],
            nonlinear: true,
        },
        MpcDefinition {
            label: "MEANROT".to_string(),
            nodes: vec![],
            references: vec![],
            nonlinear: false,
        },
    ];

    model.ties = vec![
        Tie {
            name: "TIE1".to_string(),
            position_tolerance: Some(0.05),
            adjust: true,
            cyclic_symmetry: false,
            multistage: false,
            slave_surface: "SURF1".to_string(),
            master_surface: "NODESURF".to_string(),
        },
        Tie {
            name: "TIE2".to_string(),
            position_tolerance: None,
            adjust: false,
            cyclic_symmetry: true,
            multistage: true,
            slave_surface: "NODESURF".to_string(),
            master_surface: "SURF1".to_string(),
        },
    ];

    model.adjust = vec![
        Adjust {
            nset: Some("NALL".to_string()),
            surface: None,
            value: Some(0.01),
            nodes: vec![0, 1],
        },
        Adjust {
            nset: None,
            surface: Some("SURF1".to_string()),
            value: None,
            nodes: vec![],
        },
    ];

    model.distributing_couplings = vec![
        ccx_model::DistributingCoupling {
            elset: "EALL".to_string(),
            element: Some(3),
            ref_node: Some(0),
            weights: vec![(1, 0.25), (2, 0.75)],
        },
        ccx_model::DistributingCoupling {
            elset: "EBEAM".to_string(),
            element: None,
            ref_node: None,
            weights: vec![],
        },
    ];

    model.pretension_sections = vec![
        PretensionSection {
            surface: Some("SURF1".to_string()),
            element: None,
            node: Some(3),
            normal: [0.0, 1.0, 0.0],
        },
        PretensionSection {
            surface: None,
            element: Some(3),
            node: None,
            normal: [0.0, 0.0, 0.0],
        },
    ];

    model.changes = vec![
        ModelChange {
            step: 1,
            kind: ModelChangeKind::Material {
                name: "STEEL".to_string(),
            },
        },
        ModelChange {
            step: 2,
            kind: ModelChangeKind::SolidSection {
                elset: "EALL".to_string(),
                material: "ORTHO".to_string(),
                orientation: Some("OR1".to_string()),
                thickness: Some(1.5),
            },
        },
        ModelChange {
            step: 2,
            kind: ModelChangeKind::Plastic {
                material: "STEEL".to_string(),
                table: plastic_table(HardeningKind::Kinematic),
            },
        },
        ModelChange {
            step: 2,
            kind: ModelChangeKind::Friction {
                interaction: "INT1".to_string(),
                friction: Friction {
                    coefficient: 0.25,
                    stick_slope: Some(100.0),
                },
            },
        },
        ModelChange {
            step: 3,
            kind: ModelChangeKind::SurfaceBehavior {
                interaction: "INT2".to_string(),
                behavior: SurfaceBehavior {
                    pressure_overclosure: PressureOverclosure::Linear,
                    k: Some(1000.0),
                    ..Default::default()
                },
            },
        },
        ModelChange {
            step: 3,
            kind: ModelChangeKind::ContactType {
                kind: ContactType::Massless,
            },
        },
        ModelChange {
            step: 4,
            kind: ModelChangeKind::Element {
                references: vec!["10".to_string(), "EALL".to_string()],
                elements: vec![0, 1, 2],
                add: true,
                strain_free: false,
            },
        },
        ModelChange {
            step: 4,
            kind: ModelChangeKind::ContactPair {
                slave_surface: "SURF1".to_string(),
                master_surface: "NODESURF".to_string(),
                add: false,
            },
        },
        ModelChange {
            step: 5,
            kind: ModelChangeKind::Other {
                keyword: "CHANGE PLASTIC".to_string(),
                parameters: vec![
                    ("MATERIAL".to_string(), "STEEL".to_string()),
                    ("KEY".to_string(), "VALUE WITH SPACE".to_string()),
                ],
            },
        },
    ];

    model.restart = Some(RestartOptions {
        read: false,
        write: true,
        step: None,
        frequency: Some(1),
        overlay: false,
    });
    model.restart_read = Some(RestartOptions {
        read: true,
        write: false,
        step: Some(3),
        frequency: None,
        overlay: true,
    });

    let result = StepResult {
        step: 0,
        increment: 2,
        time: 0.5,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0, 0.0, 0.0], [1.0e-3, -2.0e-3, 3.0e-3], [0.0; 3]],
            reactions: vec![[0.0; 3], [5.0, -5.0, 0.0], [0.0; 3]],
            velocities: vec![[1.0, 2.0, 3.0], [0.0; 3], [-1.0e-3, 0.0, 1.0e-3]],
            accelerations: vec![[-0.5, 0.0, 0.5], [1.0, 1.0, 1.0]],
            temperatures: vec![20.0, 21.5, 22.5],
        },
        elements: vec![ElementResult {
            element: 0,
            integration_points: vec![
                IntegrationPointResult {
                    point: [0.25, 0.25, 0.25],
                    strain: [1.0e-4, -2.0e-4, 3.0e-4, 0.0, 0.0, 0.0],
                    stress: [1.0, 2.0, 3.0, 0.5, 0.0, -0.5],
                    energy: 0.125,
                },
                IntegrationPointResult {
                    point: [0.75, 0.75, 0.75],
                    strain: [0.0; 6],
                    stress: [0.0; 6],
                    energy: 0.0,
                },
            ],
        }],
        total_force: [1.0, 2.0, 3.0],
    };
    let mut second_result = result.clone();
    second_result.step = 1;
    second_result.increment = 1;
    second_result.time = 1.0;
    second_result.load_factor = 0.5;
    second_result.total_force = [-1.0, -2.0, -3.0];
    let results = vec![result, second_result];

    RestartFile {
        version: FORMAT_VERSION,
        model,
        results,
        next_step: 1,
        time: 0.5,
    }
}

#[test]
fn hand_built_model_covers_every_field() {
    let state = hand_built();
    let back = round_trip(&state, "hand-built.rsta");
    assert_eq!(back, state);
}

#[test]
fn empty_results_round_trip() {
    let mut state = hand_built();
    state.results.clear();
    state.next_step = 0;
    state.time = -0.0;
    let back = round_trip(&state, "empty-results.rsta");
    assert_eq!(back, state);
    assert_eq!(back.time.to_bits(), (-0.0f64).to_bits());
    assert!(back.results.is_empty());
}

#[test]
fn default_model_round_trip() {
    let state = RestartFile {
        version: FORMAT_VERSION,
        model: ccx_model::Model::default(),
        results: vec![],
        next_step: 0,
        time: 0.0,
    };
    assert_eq!(round_trip(&state, "default-model.rsta"), state);
}

// ---------------------------------------------------------------------------
// Real decks
// ---------------------------------------------------------------------------

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

#[test]
fn real_decks_round_trip() {
    for deck in [
        "oneel.inp",
        "beam8p.inp",
        "ax6.inp",
        // Wave-5 feature decks: ties, surface behaviour/contact, couplings,
        // pre-tension, model changes, multi-step output and dynamics.
        "contact5.inp",
        "beamptied1.inp",
        "coupling13.inp",
        "beamnoan.inp",
        "changesolidsection.inp",
        "pret1.inp",
        "beamd2.inp",
        "largerot1.inp",
        "dyncube.inp",
    ] {
        let path = test_dir().join(deck);
        let model = parse_file(&path).unwrap_or_else(|e| panic!("parse {deck}: {e}"));
        let state = RestartFile {
            version: FORMAT_VERSION,
            model,
            results: vec![],
            next_step: 0,
            time: 1.25,
        };
        let back = round_trip(&state, &format!("{deck}.rsta"));
        assert_eq!(back, state, "round trip of {deck}");
        assert_eq!(
            back.model.elements.len(),
            state.model.elements.len(),
            "elements of {deck}"
        );
    }
}

#[test]
fn feature_decks_capture_new_fields() {
    let parse = |deck: &str| {
        parse_file(&test_dir().join(deck)).unwrap_or_else(|e| panic!("parse {deck}: {e}"))
    };

    let tied = parse("beamptied1.inp");
    assert!(!tied.ties.is_empty(), "beamptied1 must define *TIE");
    let back = round_trip(
        &RestartFile {
            version: FORMAT_VERSION,
            model: tied.clone(),
            results: vec![],
            next_step: 0,
            time: 0.0,
        },
        "beamptied1-feature.rsta",
    );
    assert_eq!(back.model.ties, tied.ties);

    let changed = parse("changesolidsection.inp");
    assert!(
        !changed.changes.is_empty(),
        "changesolidsection must define *CHANGE SOLID SECTION"
    );

    let pretension = parse("pret1.inp");
    assert!(
        !pretension.pretension_sections.is_empty(),
        "pret1 must define *PRE-TENSION SECTION"
    );

    let no_analysis = parse("beamnoan.inp");
    assert!(
        no_analysis.steps.iter().any(|step| step.no_analysis),
        "beamnoan must contain a *NO ANALYSIS step"
    );

    let contact = parse("contact5.inp");
    assert!(
        !contact.contact_pairs.is_empty(),
        "contact5 must define *CONTACT PAIR"
    );
    assert!(
        contact
            .interactions
            .iter()
            .any(|interaction| interaction.surface_behavior.is_some()),
        "contact5 must define *SURFACE BEHAVIOR"
    );

    let coupling = parse("coupling13.inp");
    assert!(
        !coupling.couplings.is_empty() || !coupling.distributing_couplings.is_empty(),
        "coupling13 must define a coupling"
    );
}

#[test]
fn wave11_feature_decks_round_trip() {
    // Decks that exercise the fields added in format v3: rate-dependent
    // plasticity and damage (`anipla2`, `damage1`), gaps (`gap`, `gap2`),
    // thermo-mechanical plasticity (`beamheatplas`), explicit dynamics
    // (`dyncubeexp`), model changes with the `modelchel*` family, residual
    // stress (`resstress2`) and contact (`contact13`).
    for deck in [
        "anipla2.inp",
        "beamcr.inp",
        "beam8pjc.inp",
        "damage1.inp",
        "gap.inp",
        "gap2.inp",
        "beamheatplas.inp",
        "dyncubeexp.inp",
        "modelchel.inp",
        "modelchel2.inp",
        "modelchel3.inp",
        "resstress2.inp",
        "contact13.inp",
    ] {
        let path = test_dir().join(deck);
        let model = parse_file(&path).unwrap_or_else(|e| panic!("parse {deck}: {e}"));
        let state = RestartFile {
            version: FORMAT_VERSION,
            model,
            results: vec![],
            next_step: 0,
            time: 0.5,
        };
        let back = round_trip(&state, &format!("{deck}.rsta"));
        assert_eq!(back, state, "round trip of {deck}");
    }
}

#[test]
fn wave11_decks_populate_the_new_fields() {
    let parse = |deck: &str| {
        parse_file(&test_dir().join(deck)).unwrap_or_else(|e| panic!("parse {deck}: {e}"))
    };

    let anipla2 = parse("anipla2.inp");
    assert!(
        anipla2
            .materials
            .iter()
            .any(|material| material.plastic.is_some()),
        "anipla2 must define *PLASTIC"
    );

    let beamcr = parse("beamcr.inp");
    assert!(
        beamcr.steps.iter().any(|step| step.visco.is_some()),
        "beamcr must define *VISCO"
    );

    let damage = parse("damage1.inp");
    assert!(
        damage
            .materials
            .iter()
            .any(|material| material.damage_initiation.is_some()),
        "damage1 must define *DAMAGE INITIATION"
    );

    let rate_dependent = parse("beam8pjc.inp");
    assert!(
        rate_dependent
            .materials
            .iter()
            .any(|material| material.rate_dependent.is_some()),
        "beam8pjc must define *RATE DEPENDENT"
    );

    let gap = parse("gap.inp");
    assert!(!gap.gaps.is_empty(), "gap must define *GAP");

    let gap2 = parse("gap2.inp");
    assert!(!gap2.gaps.is_empty(), "gap2 must define *GAP");

    let heat_plas = parse("beamheatplas.inp");
    assert!(
        heat_plas
            .materials
            .iter()
            .any(|material| material.plastic.is_some()),
        "beamheatplas must define *PLASTIC"
    );
    assert!(
        heat_plas.steps.iter().any(|step| step.coupled.is_some()),
        "beamheatplas must define *COUPLED TEMPERATURE-DISPLACEMENT"
    );

    let explicit = parse("dyncubeexp.inp");
    assert!(
        explicit.steps.iter().any(|step| step
            .dynamic
            .as_ref()
            .is_some_and(|dynamic| dynamic.explicit)),
        "dyncubeexp must define an explicit *DYNAMIC step"
    );

    let contact = parse("contact13.inp");
    assert!(
        !contact.contact_pairs.is_empty() || !contact.interactions.is_empty(),
        "contact13 must define contact"
    );

    let residual = parse("resstress2.inp");
    assert!(
        !residual.initial_stress.is_empty() || residual.initial_stress_user,
        "resstress2 must define an initial stress"
    );
}

#[test]
fn expansion_origins_round_trip() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model
        .add_element(1, ElementType::C3D8, vec![0, 1, 0, 1, 0, 1, 0, 1])
        .unwrap();
    model.set_expansion_origin(
        0,
        ExpansionOrigin {
            provenance: ExpansionProvenance::Membrane,
            source_element: 4,
            thickness: 0.01,
            normal: Some([0.0, 0.0, 1.0]),
            offset: 0.25,
        },
    );
    model.set_expansion_origin(1, ExpansionOrigin::new(ExpansionProvenance::Plane, 9, 2.0));
    let state = RestartFile {
        version: FORMAT_VERSION,
        model,
        results: vec![],
        next_step: 0,
        time: 0.0,
    };
    let back = round_trip(&state, "expansion-origins.rsta");
    assert_eq!(back.model.expansion_origins, state.model.expansion_origins);
    let membrane = back.model.expansion_origin(0).expect("membrane origin");
    assert_eq!(membrane.provenance, ExpansionProvenance::Membrane);
    assert_eq!(membrane.source_element, 4);
    assert_eq!(membrane.thickness, 0.01);
    assert_eq!(membrane.normal, Some([0.0, 0.0, 1.0]));
    assert_eq!(membrane.offset, 0.25);
    let plane = back.model.expansion_origin(1).expect("plane origin");
    assert_eq!(plane.provenance, ExpansionProvenance::Plane);
    assert_eq!(plane.normal, None);
}

#[test]
fn complex_frequency_and_cyclic_modes_round_trip() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_element(1, ElementType::T3D2, vec![0, 1]).unwrap();
    model.steps.push(Step {
        procedure: Procedure::Other,
        complex_frequency: Some(ComplexFrequencyOptions {
            kind: ComplexFrequencyKind::Coriolis,
            nev: 14,
            parameters: vec![
                ("CORIOLIS".to_string(), String::new()),
                ("STORAGE".to_string(), "YES".to_string()),
            ],
        }),
        cyclic_mode_selection: Some(CyclicModeSelection { nmin: 2, nmax: 4 }),
        ..Step::default()
    });
    let state = RestartFile {
        version: FORMAT_VERSION,
        model,
        results: vec![],
        next_step: 0,
        time: 0.0,
    };
    let back = round_trip(&state, "complex-frequency.rsta");
    assert_eq!(
        back.model.steps[0].complex_frequency,
        state.model.steps[0].complex_frequency
    );
    assert_eq!(
        back.model.steps[0].cyclic_mode_selection,
        Some(CyclicModeSelection { nmin: 2, nmax: 4 })
    );
    let complex = back.model.steps[0]
        .complex_frequency
        .as_ref()
        .expect("complex frequency");
    assert_eq!(complex.kind, ComplexFrequencyKind::Coriolis);
    assert_eq!(complex.nev, 14);
}

// ---------------------------------------------------------------------------
// Determinism
// ---------------------------------------------------------------------------

#[test]
fn writing_is_deterministic() {
    let state = hand_built();
    let first = temp_path("det-1.rsta");
    let second = temp_path("det-2.rsta");
    write_restart(&first, &state).unwrap();
    write_restart(&second, &state).unwrap();
    let bytes_a = std::fs::read(&first).unwrap();
    let bytes_b = std::fs::read(&second).unwrap();
    assert_eq!(bytes_a, bytes_b);

    // Reading and writing again must reproduce the same bytes: no derived
    // field may leak into the serialisation.
    let canonical = temp_path("det-3.rsta");
    write_restart(&canonical, &read_restart(&first).unwrap()).unwrap();
    assert_eq!(std::fs::read(&canonical).unwrap(), bytes_a);
}

#[test]
fn restart_paths_use_rsta_and_rstr() {
    let (write, read) = ccx_restart::restart_paths(Path::new("/tmp/job.inp"));
    assert_eq!(write, PathBuf::from("/tmp/job.rsta"));
    assert_eq!(read, PathBuf::from("/tmp/job.rstr"));
    let (write, read) = ccx_restart::restart_paths(Path::new("job"));
    assert_eq!(write, PathBuf::from("job.rsta"));
    assert_eq!(read, PathBuf::from("job.rstr"));
}
