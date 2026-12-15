//! Parser regressions for wave 6: `*FLUID SECTIONS`, blank Fortran numeric
//! fields, non-isotropic `*ELASTIC`, `*MPC`, the contact request/change cards,
//! `*TRANSFORMF` and the initial-temperature gradients.
//!
//! Every expectation is taken from the deck and from the Fortran reader quoted
//! in the test.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file, parse_file_with_warnings};
use ccx_model::{
    ContactTotals, ContactType, ElasticType, HeatLabel, Model, ModelChangeKind, Section,
};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

fn fluid_section(model: &Model, elset: &str) -> (String, Vec<f64>) {
    let first = model.element_set(elset).expect("element set")[0];
    let section = model.section_of(first).expect("section");
    let Section::Fluid {
        kind, constants, ..
    } = &model.sections[section]
    else {
        panic!("{elset} is not a fluid section");
    };
    (kind.clone().unwrap_or_default(), constants.clone())
}

// ---------------------------------------------------------------------------
// 1. `*FLUID SECTIONS` (plural) and blanks in numeric data lines
// ---------------------------------------------------------------------------

#[test]
fn plural_fluid_sections_is_parsed() {
    // `gaspipe-fanno9` and `massflow_percent_ccx` use `*FLUID SECTIONS`,
    // which `../src/calinput.f` accepts because it compares only the first
    // 13 characters (`*FLUIDSECTION`).
    for (name, elset, expected_kind) in [
        ("gaspipe-fanno9.inp", "PIPE7", "GASPIPE FANNO ADIABATIC"),
        ("gaspipe-fanno9.inp", "INLET1", "INOUT"),
        ("massflow_percent_ccx.inp", "ORIFICE1", "ORIFICE"),
        (
            "massflow_percent_ccx.inp",
            "MASSFLOWPERCENT1",
            "MASSFLOWPERCENT",
        ),
    ] {
        let path = test_dir().join(name);
        let (model, warnings) = parse_file_with_warnings(&path)
            .unwrap_or_else(|e| panic!("failed to parse {name}: {e}"));
        assert!(
            !warnings
                .iter()
                .any(|warning| warning.to_ascii_uppercase().contains("FLUIDSECTIONS")),
            "{name}: plural keyword was not recognised: {warnings:#?}"
        );
        let (kind, constants) = fluid_section(&model, elset);
        assert_eq!(kind, expected_kind, "{name} / {elset}");
        // `INOUT` sections carry no property line; the others do.
        if expected_kind != "INOUT" {
            assert!(!constants.is_empty(), "{name} / {elset}");
        }
    }
}

#[test]
fn blank_fluid_constants_are_fortran_zeros() {
    // `chanson1`:
    //   *FLUID SECTION,ELSET=E2,TYPE=CHANNEL SLUICE GATE,MATERIAL=WATER
    //   3.5,0.,,0.02443,2.e-3,10.
    // The third field is blank and reads as zero; dropping it would shift
    // every following property.
    let model = parse_real("chanson1.inp");
    let (kind, constants) = fluid_section(&model, "E2");
    assert_eq!(kind, "CHANNEL SLUICE GATE");
    assert_eq!(constants, [3.5, 0.0, 0.0, 0.02443, 2.0e-3, 10.0]);

    let (_, constants) = fluid_section(&model, "E5");
    assert_eq!(constants, [3.5, 0.0, 0.0, 0.02443, 2.0e-3]);

    // Same rule for `*USER SECTION` and every fixed-field material table.
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,0.,1.,0.
*ELEMENT, TYPE=US3, ELSET=E1
1,1,2,3
*USER SECTION, ELSET=E1
1.,,2.
",
    )
    .unwrap();
    let Section::User { constants, .. } = &model.sections[0] else {
        panic!("expected a user section");
    };
    assert_eq!(constants, &[1.0, 0.0, 2.0]);
}

// ---------------------------------------------------------------------------
// 2. `*ELASTIC` type mapping
// ---------------------------------------------------------------------------

#[test]
fn elastic_types_are_distinguished() {
    // `../src/elastics.f`: TYPE=ORTHO -> ityp=9, TYPE=ANISOTROPIC/ANISO ->
    // ityp=21, TYPE=ENGINEERING CONSTANTS -> engineering constants.
    let model = parse_real("anipla.inp");
    let elastic = model.materials[0].elastic.as_ref().expect("elastic");
    assert_eq!(elastic.kind, ElasticType::Orthotropic);
    assert_eq!(elastic.young, 500_000.0);
    assert_eq!(elastic.table.len(), 2, "ORTHO constants span two lines");

    let model = parse_real("aniso.inp");
    let elastic = model.materials[0].elastic.as_ref().expect("elastic");
    assert_eq!(elastic.kind, ElasticType::Anisotropic);
    assert_eq!(elastic.table.iter().map(Vec::len).sum::<usize>(), 21);

    let model = parse_real("shell4.inp");
    assert!(
        model.materials.iter().any(|material| {
            material
                .elastic
                .as_ref()
                .is_some_and(|e| e.kind == ElasticType::EngineeringConstants)
        }),
        "shell4 has an ENGINEERING CONSTANTS material"
    );

    // Prefix matching of the original: `TYPE=ORTHOTROPIC` is still ORTHO.
    assert_eq!(ElasticType::parse("ORTHOTROPIC"), ElasticType::Orthotropic);
    assert_eq!(ElasticType::parse("anisotropic"), ElasticType::Anisotropic);
    assert_eq!(
        ElasticType::parse("engineering constants"),
        ElasticType::EngineeringConstants
    );
    assert_eq!(ElasticType::parse("ISO"), ElasticType::Isotropic);
}

// ---------------------------------------------------------------------------
// 3. `*MPC`
// ---------------------------------------------------------------------------

fn node_id(model: &Model, index: usize) -> i32 {
    model.nodes[index].id
}

#[test]
fn mpc_beam_end_release_definition_is_stored() {
    // `beammpc`:
    //   *MPC
    //   BEAM,105,125
    let model = parse_real("beammpc.inp");
    let mpc = model
        .mpcs
        .iter()
        .find(|mpc| mpc.label == "BEAM")
        .expect("BEAM MPC");
    assert_eq!(
        mpc.nodes
            .iter()
            .map(|&n| node_id(&model, n))
            .collect::<Vec<_>>(),
        [105, 125]
    );
    assert_eq!(mpc.references, ["105", "125"]);
    // `mpcs.f`: every label except MEANROT turns geometric nonlinearity on.
    assert!(mpc.nonlinear);

    // `beamplane`: PLANE,Nplane expands the node set.
    let model = parse_real("beamplane.inp");
    let mpc = model
        .mpcs
        .iter()
        .find(|mpc| mpc.label == "PLANE")
        .expect("PLANE MPC");
    assert_eq!(mpc.references, ["Nplane"]);
    assert_eq!(mpc.nodes.len(), model.node_sets["NPLANE"].len());
    assert!(mpc.nonlinear);

    // `beammr`: MEANROT keeps the final rotation-vector node.
    let model = parse_real("beammr.inp");
    let mpc = model
        .mpcs
        .iter()
        .find(|mpc| mpc.label == "MEANROT")
        .expect("MEANROT MPC");
    assert!(!mpc.nonlinear);
    assert_eq!(node_id(&model, *mpc.nodes.last().unwrap()), 262);
}

#[test]
fn mpc_label_parameter_is_accepted() {
    // `*MPC, BEAM` is the parameter spelling of the same definition.
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
*MPC, BEAM
1, 2
",
    )
    .unwrap();
    assert_eq!(model.mpcs.len(), 1);
    assert_eq!(model.mpcs[0].label, "BEAM");
    assert_eq!(model.mpcs[0].nodes, [0, 1]);
    assert!(model.mpcs[0].nonlinear);
}

// ---------------------------------------------------------------------------
// 4. Contact file/print requests and the contact change cards
// ---------------------------------------------------------------------------

#[test]
fn contact_file_and_print_requests_are_stored() {
    // `beamcontact`: `*CONTACT FILE,FREQUENCY=10` / `CDIS,CSTRE`.
    let model = parse_real("beamcontact.inp");
    let request = model
        .steps
        .iter()
        .flat_map(|step| &step.contact_file)
        .find(|request| request.has("CDIS"))
        .expect("CONTACT FILE request");
    assert_eq!(request.frequency, 10);
    assert!(request.has("CSTRE"));
    assert_eq!(request.keys, ["CDIS", "CSTRE"]);

    // `contact5`: `*CONTACT PRINT,SLAVE=Sslav,MASTER=Smast,FREQUENCY=10`.
    let model = parse_real("contact5.inp");
    let request = model
        .steps
        .iter()
        .flat_map(|step| &step.contact_print)
        .find(|request| request.frequency == 10)
        .expect("CONTACT PRINT request");
    assert_eq!(request.slave_surface.as_deref(), Some("SSLAV"));
    assert_eq!(request.master_surface.as_deref(), Some("SMAST"));
    assert_eq!(request.keys, ["CF"]);

    // `contact18`: `*CONTACT PRINT,FREQUENCY=1000` / `CELS`.
    let model = parse_real("contact18.inp");
    let request = model
        .steps
        .iter()
        .flat_map(|step| &step.contact_print)
        .find(|request| request.has("CELS"))
        .expect("CELS request");
    assert_eq!(request.frequency, 1000);
    assert_eq!(request.totals, ContactTotals::None);
}

#[test]
fn contact_change_cards_are_recorded() {
    // `changefric`: the following `*FRICTION` edits interaction SI1.
    let model = parse_real("changefric.inp");
    assert!(model.changes.iter().any(|change| matches!(
        &change.kind,
        ModelChangeKind::Friction { interaction, .. } if interaction == "SI1"
    )));
    let interaction = model.interaction("SI1").expect("SI1");
    assert_eq!(interaction.friction.unwrap().coefficient, 0.2);

    // `changesurfbeh`: the following `*SURFACE BEHAVIOR` edits SI1.
    let model = parse_real("changesurfbeh.inp");
    assert!(model.changes.iter().any(|change| matches!(
        &change.kind,
        ModelChangeKind::SurfaceBehavior { interaction, .. } if interaction == "SI1"
    )));
    assert_eq!(
        model
            .interaction("SI1")
            .unwrap()
            .surface_behavior
            .as_ref()
            .unwrap()
            .k,
        Some(1.0e9)
    );

    // `changecontacttype2`: `TO MASSLESS`.
    let model = parse_real("changecontacttype2.inp");
    assert!(model.changes.iter().any(|change| matches!(
        change.kind,
        ModelChangeKind::ContactType {
            kind: ContactType::Massless
        }
    )));
}

// ---------------------------------------------------------------------------
// 5. `*MODEL CHANGE`
// ---------------------------------------------------------------------------

#[test]
fn model_change_elements_and_contact_pairs_are_stored() {
    // `modelchel2`: remove then re-add elements 29..32.
    let model = parse_real("modelchel2.inp");
    let element_changes: Vec<_> = model
        .changes
        .iter()
        .filter_map(|change| match &change.kind {
            ModelChangeKind::Element { elements, add, .. } => Some((*add, elements.clone())),
            _ => None,
        })
        .collect();
    assert_eq!(element_changes.len(), 2);
    let ids = |indices: &[usize]| {
        indices
            .iter()
            .map(|&index| model.elements[index].id)
            .collect::<Vec<_>>()
    };
    assert_eq!(ids(&element_changes[0].1), [29, 30, 31, 32]);
    assert!(!element_changes[0].0);
    assert_eq!(ids(&element_changes[1].1), [29, 30, 31, 32]);
    assert!(element_changes[1].0);

    // `contact13`: remove and re-add the Sslav/Smast pair.
    let model = parse_real("contact13.inp");
    let pairs: Vec<_> = model
        .changes
        .iter()
        .filter_map(|change| match &change.kind {
            ModelChangeKind::ContactPair {
                slave_surface,
                master_surface,
                add,
            } => Some((slave_surface.as_str(), master_surface.as_str(), *add)),
            _ => None,
        })
        .collect();
    assert_eq!(pairs, [("SSLAV", "SMAST", false), ("SSLAV", "SMAST", true)]);

    // Every change records the step that contained the card.
    for change in &model.changes {
        assert!(change.step < model.steps.len());
    }
}

// ---------------------------------------------------------------------------
// 6. `*TRANSFORMF`
// ---------------------------------------------------------------------------

#[test]
fn transformf_is_stored() {
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,0.,1.,0.
*ELEMENT, TYPE=CPS3, ELSET=E1
1,1,2,3
*SURFACE, NAME=S1, TYPE=ELEMENT
1, S1
*TRANSFORMF, SURFACE=S1, TYPE=CYLINDRICAL
0.,0.,0., 0.,0.,1.
",
    )
    .unwrap();
    assert_eq!(model.transform_f.len(), 1);
    let transform = &model.transform_f[0];
    assert_eq!(transform.surface.as_deref(), Some("S1"));
    assert_eq!(transform.kind, ccx_model::TransformKind::Cylindrical);
    assert_eq!(transform.params, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
}

// ---------------------------------------------------------------------------
// 7. Initial-temperature gradients and `*DFLUX, BF`
// ---------------------------------------------------------------------------

#[test]
fn initial_temperature_gradients_are_stored() {
    // `lin_stat_th_gradient`: `Set-1, 0., 0.` (temperature and first
    // gradient zero, second gradient absent).
    let model = parse_real("lin_stat_th_gradient.inp");
    assert!(!model.initial_temperature_gradient.is_empty());
    for (node, gradient) in &model.initial_temperature_gradient {
        assert_eq!(*gradient, [0.0, 0.0]);
        assert!(model.initial_temperature.iter().any(|(n, _)| n == node));
    }

    // Blank gradient fields keep their Fortran positions.
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
*INITIAL CONDITIONS, TYPE=TEMPERATURE
1, 300., , 2.
",
    )
    .unwrap();
    assert_eq!(model.initial_temperature, [(0, 300.0)]);
    assert_eq!(model.initial_temperature_gradient, [(0, [0.0, 2.0])]);
}

#[test]
fn dflux_body_flux_is_stored() {
    // `beamhtbf`: `*DFLUX` / `LAST,BF,7.8E2`.
    let model = parse_real("beamhtbf.inp");
    let dflux = model
        .steps
        .iter()
        .flat_map(|step| &step.dflux)
        .find(|dflux| dflux.label == HeatLabel::Body)
        .expect("body flux");
    assert_eq!(dflux.magnitude, 780.0);
}
