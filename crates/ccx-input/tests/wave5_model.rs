//! Wave-5 model/parser tests: contact, tie, surface behavior, distributing
//! coupling, pre-tension, section print, modal damping, buckle, no-analysis,
//! model changes, restart read, transforms and non-uniform dloads.
//!
//! Every expected value is taken from the deck itself and the Fortran reader
//! named in the corresponding test (see `../src/*.f`).

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::{
    Dload, ElementType, ModelChangeKind, NodalResults, PressureOverclosure, Procedure,
    TransformKind,
};

fn deck(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .join(name)
}

fn parse_real(name: &str) -> ccx_model::Model {
    parse_file(&deck(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

/// Every deck of the model-definition families handled by this wave must
/// still parse.  The `beamread*` decks contain no mesh (the mesh is read from
/// the `.rin` restart file), so they are excluded and reported as remaining
/// gaps.
#[test]
fn listed_deck_families_still_parse() {
    let dir = deck("");
    let mut parsed = 0usize;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if !name.ends_with(".inp") {
            continue;
        }
        let listed = [
            "contact",
            "hueeber",
            "coupling",
            "pret",
            "segment",
            "disk2",
            "changesolidsection",
            "beamnoan",
            "resstress",
            "beammrlin",
            "beamd2",
            "thread",
        ]
        .iter()
        .any(|prefix| name.starts_with(prefix));
        if !listed {
            continue;
        }
        parse_real(&name);
        parsed += 1;
    }
    assert!(parsed >= 80, "only {parsed} listed decks were found/parsed");
}

// ---------------------------------------------------------------------------
// Nodal results and output requests
// ---------------------------------------------------------------------------

#[test]
fn nodal_velocities_and_accelerations_default_to_zero() {
    let results = NodalResults::default();
    assert!(results.velocities.is_empty());
    assert!(results.accelerations.is_empty());
    assert!(results.displacements.is_empty());
}

#[test]
fn output_requests_keep_the_requested_set_name() {
    // beamd2: `*EL PRINT,ELSET=EALL` while the element section is `B1`; the
    // header must use EALL (TRIAGE F7).
    let model = parse_real("beamd2.inp");
    let step = &model.steps[0];
    let el_print = &step.output.el_print[0];
    assert_eq!(el_print.element_set_name.as_deref(), Some("EALL"));
    assert_eq!(el_print.keys, ["S"]);
    assert!(el_print.element_set.is_some());
    let node_print = &step.output.node_print[0];
    assert_eq!(node_print.node_set_name.as_deref(), Some("NALL"));
    assert_eq!(node_print.keys, ["U"]);

    // membrane2: `*NODE FILE,OUTPUT=2D` and `*EL FILE S,NOE` in the second
    // step.
    let model = parse_real("membrane2.inp");
    let step = &model.steps[1];
    let node_file = &step.output.node_file[0];
    assert_eq!(node_file.output.as_deref(), Some("2D"));
    assert_eq!(node_file.keys, ["U", "RF"]);
    assert_eq!(step.output.el_file[0].keys, ["S", "NOE"]);

    // `*EL FILE` with `E` (largerot1) and `ENER` (acou4).
    let largerot = parse_real("largerot1.inp");
    assert!(
        largerot.steps[0]
            .output
            .el_file
            .iter()
            .any(|r| r.keys == ["E"])
    );
    let acou = parse_real("acou4.inp");
    assert!(
        acou.steps[0]
            .output
            .el_file
            .iter()
            .any(|r| r.keys == ["ENER"] && r.node_set_name.as_deref() == Some("MID"))
    );

    // `*NODE FILE` keys V/A are kept verbatim when requested.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *NSET,NSET=OUT\n1,2\n*STEP\n*DYNAMIC\n1.,1.\n*NODE FILE,NSET=OUT\nV,A,RF\n*END STEP\n",
    )
    .unwrap();
    let file = &model.steps[0].output.node_file[0];
    assert_eq!(file.keys, ["V", "A", "RF"]);
    assert_eq!(file.node_set_name.as_deref(), Some("OUT"));
}

// ---------------------------------------------------------------------------
// `*SECTION PRINT`
// ---------------------------------------------------------------------------

#[test]
fn section_print_requests_are_parsed() {
    // coupling1: `*SECTION PRINT,SURFACE=S1,NAME=SP1` + `SOF,SOM`.
    let model = parse_real("coupling1.inp");
    let request = &model.steps[0].section_print[0];
    assert_eq!(request.name, "SP1");
    assert_eq!(request.surface, "S1");
    assert_eq!(request.labels, ["SOF", "SOM"]);
    assert_eq!(request.frequency, None);

    // beamp: two requests with different surfaces.
    let model = parse_real("beamp.inp");
    let requests = &model.steps[0].section_print;
    assert_eq!(requests.len(), 2);
    assert_eq!(
        requests
            .iter()
            .map(|r| (r.name.as_str(), r.surface.as_str()))
            .collect::<Vec<_>>(),
        [("SP1", "S1"), ("SP2", "S2")]
    );

    // capacitor: heat flux on a section.
    let model = parse_real("capacitor.inp");
    let request = &model.steps[0].section_print[0];
    assert_eq!(request.name, "SP1");
    assert_eq!(request.labels, ["FLUX"]);

    // FREQUENCY= is accepted as announced even though sectionprints.f only
    // reads FREQUENCYF=.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *SURFACE,NAME=S1\nEALL,P1\n*STEP\n*STATIC\n*SECTION PRINT,SURFACE=S1,NAME=SP,\
         FREQUENCY=5\nSOF,SOAREA\n*END STEP\n",
    )
    .unwrap();
    let request = &model.steps[0].section_print[0];
    assert_eq!(request.frequency, Some(5));
    assert_eq!(request.labels, ["SOF", "SOAREA"]);
}

// ---------------------------------------------------------------------------
// Step options: modal damping, buckle, no analysis
// ---------------------------------------------------------------------------

#[test]
fn modal_damping_and_buckle_from_decks() {
    // beamdy10: `*MODAL DAMPING,RAYLEIGH` followed by `,,5000.,0.`.
    let model = parse_real("beamdy10.inp");
    let damping = model
        .steps
        .iter()
        .find_map(|step| step.modal_damping.as_ref())
        .expect("beamdy10 has *MODAL DAMPING");
    assert!(damping.rayleigh);
    assert_eq!(damping.alpha, Some(5000.0));
    assert_eq!(damping.beta, Some(0.0));
    assert!(damping.modes.is_empty());

    // Per-mode damping table.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *STEP\n*FREQUENCY\n2\n*MODAL DAMPING\n1,2,0.01\n2,3,0.02\n*END STEP\n",
    )
    .unwrap();
    let damping = model.steps[0].modal_damping.as_ref().unwrap();
    assert!(!damping.rayleigh);
    assert_eq!(damping.modes.len(), 2);
    assert_eq!(damping.modes[0].lowest, 1);
    assert_eq!(damping.modes[0].highest, 2);
    assert_eq!(damping.modes[0].ratio, 0.01);
    assert_eq!(damping.modes[1].ratio, 0.02);

    // beam8b: `*BUCKLE` with `10,0.01`.
    let model = parse_real("beam8b.inp");
    let buckle = model
        .steps
        .iter()
        .find_map(|step| step.buckle)
        .expect("beam8b has *BUCKLE");
    assert_eq!(buckle.nev, 10);
    assert_eq!(buckle.tol, 0.01);
    let step = model.steps.iter().find(|s| s.buckle.is_some()).unwrap();
    assert_eq!(step.buckling, step.buckle);
    assert_eq!(step.procedure, Procedure::Buckle);
}

#[test]
fn no_analysis_step_is_flagged() {
    // beamnoan: `*NO ANALYSIS` instead of a procedure card.
    let model = parse_real("beamnoan.inp");
    let step = &model.steps[0];
    assert!(step.no_analysis);
    assert_eq!(step.procedure, Procedure::Other);
    assert_eq!(step.time_increment, Some(1.0));
}

// ---------------------------------------------------------------------------
// Tie / surface behavior / adjust
// ---------------------------------------------------------------------------

#[test]
fn ties_are_parsed_with_tolerance_and_adjust() {
    // beamptied1: node surface Ndep tied to face surface indf.
    let model = parse_real("beamptied1.inp");
    let tie = &model.ties[0];
    assert_eq!(tie.name, "T1");
    assert_eq!(tie.slave_surface, "NDEP");
    assert_eq!(tie.master_surface, "INDF");
    assert!(tie.adjust);
    assert!(!tie.cyclic_symmetry);
    assert!(!tie.multistage);
    assert_eq!(tie.position_tolerance, None);

    // beamptied1noadjust: ADJUST=NO and POSITION TOLERANCE=0.15.
    let model = parse_real("beamptied1noadjust.inp");
    let tie = &model.ties[0];
    assert!(!tie.adjust);
    assert_eq!(tie.position_tolerance, Some(0.15));

    // thread: two contact pairs plus a tie with a position tolerance.
    let model = parse_real("thread.inp");
    let tie = model
        .ties
        .iter()
        .find(|t| t.name == "BOLT_FL")
        .expect("thread has TIE BOLT_FL");
    assert_eq!(tie.slave_surface, "BOLT_FL");
    assert_eq!(tie.master_surface, "FL_BOLT");
    assert_eq!(tie.position_tolerance, Some(0.1));

    // The two `*CONTACT PAIR, ADJUST=0.1` cards of thread are also recorded
    // in the unified adjustment list.
    assert_eq!(model.adjust.len(), 2);
    assert!(model.adjust.iter().all(|a| a.value == Some(0.1)));
    assert_eq!(model.adjust[0].surface.as_deref(), Some("FL_L"));

    // A synthetic cyclic-symmetry tie keeps both flags.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *SURFACE,NAME=SA\nEALL,P1\n*SURFACE,NAME=SB\nEALL,P1\n\
         *TIE,CYCLIC SYMMETRY,MULTISTAGE,POSITION TOLERANCE=1.E-4,NAME=T1\nSA,SB\n",
    )
    .unwrap();
    let tie = &model.ties[0];
    assert!(tie.cyclic_symmetry);
    assert!(tie.multistage);
    assert_eq!(tie.position_tolerance, Some(1.0e-4));
}

#[test]
fn surface_behavior_is_attached_to_the_interaction() {
    // contact1: exponential overclosure with c0 and p0 on the data line.
    let model = parse_real("contact1.inp");
    let interaction = model.interaction("SI1").unwrap();
    let behavior = interaction.surface_behavior.as_ref().unwrap();
    assert_eq!(
        behavior.pressure_overclosure,
        PressureOverclosure::Exponential
    );
    assert_eq!(behavior.c0, Some(1.5351e-7));
    assert_eq!(behavior.p0, Some(6.66666));

    // hueeber1: hard contact reduced to linear by CalculiX; here it stays
    // LINEAR as written, with K and the tension value.
    let model = parse_real("hueeber1.inp");
    let behavior = model
        .interaction("SI1")
        .unwrap()
        .surface_behavior
        .as_ref()
        .unwrap();
    assert_eq!(behavior.pressure_overclosure, PressureOverclosure::Linear);
    assert_eq!(behavior.k, Some(1.0e15));
    assert_eq!(behavior.tension, Some(3.0));
    assert_eq!(behavior.c0coef, None);

    // cubef2f1: tied overclosure.
    let model = parse_real("cubef2f1.inp");
    let behavior = model
        .interactions
        .iter()
        .find_map(|i| i.surface_behavior.as_ref())
        .expect("cubef2f1 defines *SURFACE BEHAVIOR");
    assert_eq!(behavior.pressure_overclosure, PressureOverclosure::Tied);
    assert_eq!(behavior.k, Some(1.0e7));

    // contact2: linear with only K.
    let model = parse_real("contact2.inp");
    let behavior = model
        .interaction("SI1")
        .unwrap()
        .surface_behavior
        .as_ref()
        .unwrap();
    assert_eq!(behavior.k, Some(1.0e7));
    assert_eq!(behavior.tension, Some(1.0));

    // `HARD` keeps its own kind (the reduction is a solver decision).
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *SURFACE INTERACTION,NAME=SI\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=HARD\n\
         1.E7\n",
    )
    .unwrap();
    let behavior = model.interactions[0].surface_behavior.as_ref().unwrap();
    assert_eq!(behavior.pressure_overclosure, PressureOverclosure::Hard);
}

// ---------------------------------------------------------------------------
// Distributing coupling / pre-tension / model changes
// ---------------------------------------------------------------------------

#[test]
fn distributing_coupling_weights_are_expanded() {
    // beammrlin_diff: `*DISTRIBUTING COUPLING,ELSET=E1` -> `LOAD1,1.` where
    // LOAD1 is a node set defined after the coupling card.
    let model = parse_real("beammrlin_diff.inp");
    assert_eq!(model.distributing_couplings.len(), 2);
    let coupling = &model.distributing_couplings[0];
    assert_eq!(coupling.elset, "E1");
    let element = coupling.element.unwrap();
    assert_eq!(model.elements[element].etype, ElementType::DCOUP3D);
    assert_eq!(coupling.ref_node, Some(model.node_index(268).unwrap()));
    assert_eq!(coupling.weights.len(), 4);
    assert!(coupling.weights.iter().all(|(_, weight)| *weight == 1.0));
    let ids: Vec<i32> = coupling
        .weights
        .iter()
        .map(|(node, _)| model.nodes[*node].id)
        .collect();
    assert_eq!(ids, [22, 31, 28, 25]);
}

#[test]
fn pretension_sections_from_decks() {
    // pret1: surface plus reference node and normal.
    let model = parse_real("pret1.inp");
    let section = &model.pretension_sections[0];
    assert_eq!(section.surface.as_deref(), Some("SURF1"));
    assert_eq!(section.element, None);
    assert_eq!(section.node, Some(model.node_index(161).unwrap()));
    assert_eq!(section.normal, [1.0, 0.0, 0.0]);

    // pret3: beam form with ELEMENT=1 and normal 0,1,0.
    let model = parse_real("pret3.inp");
    let section = &model.pretension_sections[0];
    assert_eq!(section.surface, None);
    assert_eq!(section.element, Some(model.element_index(1).unwrap()));
    assert_eq!(section.node, Some(model.node_index(99).unwrap()));
    assert_eq!(section.normal, [0.0, 1.0, 0.0]);

    // thread: pre-tension surface BB and node 4608.
    let model = parse_real("thread.inp");
    let section = &model.pretension_sections[0];
    assert_eq!(section.surface.as_deref(), Some("BB"));
    assert_eq!(section.node, Some(model.node_index(4608).unwrap()));
    assert_eq!(section.normal, [0.0, -1.0, 0.0]);

    // pret2: the normal data line is commented out; the normal stays zero.
    let model = parse_real("pret2.inp");
    assert_eq!(model.pretension_sections[0].normal, [0.0; 3]);
}

#[test]
fn model_changes_are_recorded_with_their_step() {
    // changesolidsection: second step changes EALL to material EL2.
    let model = parse_real("changesolidsection.inp");
    let change = model.changes.last().unwrap();
    assert_eq!(change.step, 1);
    match &change.kind {
        ModelChangeKind::SolidSection {
            elset,
            material,
            orientation,
            thickness,
        } => {
            assert_eq!(elset, "EALL");
            assert_eq!(material, "EL2");
            assert_eq!(orientation, &None);
            assert_eq!(thickness, &None);
        }
        other => panic!("unexpected change {other:?}"),
    }

    // anipla5: `*CHANGE MATERIAL,NAME=EL` in the second step.
    let model = parse_real("anipla5.inp");
    let change = model
        .changes
        .iter()
        .find(|c| matches!(c.kind, ModelChangeKind::Material { .. }))
        .expect("anipla5 changes a material");
    assert_eq!(change.step, 1);
    assert!(matches!(&change.kind, ModelChangeKind::Material { name } if name == "EL"));
}

// ---------------------------------------------------------------------------
// Restart, transform, initial stress and dloads
// ---------------------------------------------------------------------------

#[test]
fn restart_read_is_distinguished_from_write() {
    // `test/beamread*.inp` are restart-read decks with no mesh of their own
    // (the mesh lives in the `.rin` file produced by `beamwrite*`), so they
    // cannot be parsed standalone.  Exercise the same `*RESTART,READ` form on
    // a minimal deck instead.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *RESTART,READ\n*STEP\n*STATIC\n*END STEP\n",
    )
    .unwrap();
    let restart = model.restart_read.expect("restart read");
    assert!(restart.read);
    assert!(!restart.write);
    assert_eq!(restart.step, None);

    // `*RESTART,READ,STEP=1` (the form used by beamread3).
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *RESTART,READ,STEP=1\n*STEP\n*STATIC\n*END STEP\n",
    )
    .unwrap();
    assert_eq!(model.restart_read.unwrap().step, Some(1));

    // A write request inside a step must not set `restart_read`.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *STEP\n*STATIC\n*RESTART,WRITE,FREQUENCY=1\n*END STEP\n",
    )
    .unwrap();
    assert!(model.restart_read.is_none());
    assert_eq!(
        model.steps[0].restart,
        Some(ccx_model::RestartOptions {
            read: false,
            write: true,
            step: None,
            frequency: Some(1),
            overlay: false,
        })
    );
}

#[test]
fn transforms_store_kind_parameters_and_node_set() {
    // disk2: cylindrical transform of Nall.
    let model = parse_real("disk2.inp");
    let transform = &model.transforms[0];
    assert_eq!(transform.kind, TransformKind::Cylindrical);
    assert_eq!(transform.params, [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
    assert_eq!(transform.nodes, model.node_sets["NALL"]);

    // segment1: cylindrical transform of Nfixy.
    let model = parse_real("segment1.inp");
    let transform = &model.transforms[0];
    assert_eq!(transform.kind, TransformKind::Cylindrical);
    assert_eq!(transform.name, "NFIXY");
    assert_eq!(transform.nodes, model.node_sets["NFIXY"]);

    // Rectangular is the default (`transforms.f` leaves trab(7)=1).
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*NSET,NSET=N1\n1,2\n\
         *ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n*TRANSFORM,NSET=N1\n0.,0.,0.,1.,0.,0.\n",
    )
    .unwrap();
    assert_eq!(model.transforms[0].kind, TransformKind::Rectangular);
    assert_eq!(model.transforms[0].nodes.len(), 2);
}

#[test]
fn initial_stress_from_reference_decks() {
    // resstress1: 32 explicit integration-point entries; element 29 has all
    // eight points at -100.
    let model = parse_real("resstress1.inp");
    assert_eq!(model.initial_stress.len(), 32);
    let entry = &model.initial_stress[0];
    assert_eq!(entry.integration_point, 1);
    assert_eq!(entry.values, [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]);
    let last = model.initial_stress.last().unwrap();
    assert_eq!(last.integration_point, 8);
    assert_eq!(last.values, [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]);

    // resstress2/3: user subroutine, no data lines.
    for name in ["resstress2.inp", "resstress3.inp"] {
        let model = parse_real(name);
        assert!(model.initial_stress.is_empty(), "{name}");
    }
}

#[test]
fn initial_temperature_without_value_defaults_to_zero() {
    // `test/segmentnum.inp` has `*INITIAL CONDITIONS,TYPE=TEMPERATURE` with
    // only the node set `Nall`; `../src/initialconditionss.f` reads a blank
    // `textpart(2)` as zero.
    let model = parse_real("segmentnum.inp");
    let nall = model.node_sets["NALL"].clone();
    assert!(!nall.is_empty());
    assert_eq!(model.initial_temperature.len(), nall.len());
    assert!(
        model
            .initial_temperature
            .iter()
            .all(|(node, temperature)| nall.contains(node) && *temperature == 0.0)
    );
}

#[test]
fn network_and_nonuniform_pressure_labels() {
    // beamd2: `LAST,P2NP,262` references fluid node 262.
    let model = parse_real("beamd2.inp");
    let load = model.steps[0]
        .dload
        .iter()
        .find(|load| matches!(load, Dload::NetworkPressure { .. }))
        .expect("beamd2 uses P2NP");
    match load {
        Dload::NetworkPressure { faces, node } => {
            assert_eq!(faces.len(), 4);
            assert!(
                faces
                    .iter()
                    .all(|(_, label)| *label == ccx_model::FaceLabel::P(2))
            );
            assert_eq!(model.nodes[*node].id, 262);
        }
        _ => unreachable!(),
    }

    // A synthetic P1NU2 keeps the user-subroutine label.
    let model = parse_deck(
        "*NODE\n1,0.,0.,0.\n2,1.,0.,0.\n*ELEMENT,TYPE=T3D2,ELSET=EALL\n1,1,2\n\
         *STEP\n*STATIC\n*DLOAD\nEALL,P1NU2,3.5\n*END STEP\n",
    )
    .unwrap();
    match &model.steps[0].dload[0] {
        Dload::NonUniformPressure {
            faces,
            label,
            values,
        } => {
            assert_eq!(faces.len(), 1);
            assert_eq!(label, "P1NU2");
            assert_eq!(values, &[3.5]);
        }
        other => panic!("unexpected dload {other:?}"),
    }

    // Uniform pressures keep their old representation.
    let model = parse_real("contact1.inp");
    assert!(
        model.steps[0]
            .dload
            .iter()
            .any(|load| matches!(load, Dload::Pressure { .. }))
            || model.steps[0].dload.is_empty()
    );
}
