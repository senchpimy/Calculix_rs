//! TRIAGE8 parser review: `*RADIATE, ENVNODE`, partial restart decks and the
//! parse representation of the cards that remain Unsupported for solver or
//! material reasons (`*USER MATERIAL`, `*DAMAGE EVOLUTION`, `*MODEL CHANGE`).
//!
//! Sources: `../src/radiates.f`, `../src/restarts.f`,
//! `../src/usermaterials.f`, `../src/modelchanges.f`.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file, parse_file_with_warnings};
use ccx_model::{Model, ModelChangeKind, UserMaterialKind};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// `*RADIATE, ENVNODE`
// ---------------------------------------------------------------------------

#[test]
fn radiate_envnode_uses_the_node_temperature() {
    // `channel2a`:
    //   *RADIATE,ENVNODE
    //   7,R1,6,1.
    //   8,R1,8,1.
    // `radiates.f` reads field 3 as an integer node id, not a temperature.
    let model = parse_real("channel2a.inp");
    let radiate = &model.steps[0].radiate;
    assert_eq!(radiate.len(), 2);
    for (load, node_id) in radiate.iter().zip([6, 8]) {
        assert_eq!(load.sink_node, Some(model.node_index(node_id).unwrap()));
        assert_eq!(load.sink_temperature, 0.0);
        assert_eq!(load.emissivity, 1.0);
    }

    // `axrad` has no ENVNODE: field 3 remains the sink temperature.
    let model = parse_real("axrad.inp");
    let load = model
        .steps
        .iter()
        .flat_map(|step| &step.radiate)
        .next()
        .expect("axrad radiate");
    assert_eq!(load.sink_node, None);
    assert_eq!(load.sink_temperature, 300.0);
    assert_eq!(load.emissivity, 0.8);

    // `furnace`: same numeric form, many faces.
    let model = parse_real("furnace.inp");
    let loads: Vec<_> = model.steps.iter().flat_map(|step| &step.radiate).collect();
    assert!(!loads.is_empty());
    // `furnace` has several `*RADIATE` groups (1000 K and 300 K), all with a
    // numeric sink temperature.
    assert!(loads.iter().all(|load| load.sink_node.is_none()));
    assert!(loads.iter().any(|load| load.sink_temperature == 1000.0));
}

// ---------------------------------------------------------------------------
// Partial `*RESTART, READ` decks
// ---------------------------------------------------------------------------

#[test]
fn restart_read_partial_decks_parse_without_the_restart_mesh() {
    // `beamread*` only contain the continuation loads; elements 29–32 come
    // from the `.rin` file.  The parser must not abort on those ids.
    for name in ["beamread.inp", "beamread2.inp", "beamread4.inp"] {
        let path = test_dir().join(name);
        let (model, warnings) = parse_file_with_warnings(&path)
            .unwrap_or_else(|e| panic!("failed to parse {name}: {e}"));
        assert!(model.restart_read.is_some(), "{name}");
        assert!(
            warnings
                .iter()
                .any(|warning| warning.contains("RESTART, READ")),
            "{name}: {warnings:#?}"
        );
        // No mesh in the partial deck: the continuation loads are skipped.
        assert!(model.elements.is_empty(), "{name}");
    }
}

// ---------------------------------------------------------------------------
// Parse representation of solver/material Unsupported cards
// ---------------------------------------------------------------------------

#[test]
fn external_user_material_constants_are_stored() {
    // `beamabq` defines material `ABAQUS` with `*USER MATERIAL`; whether the
    // routine exists is a `ccx-material` question, not a parse failure.
    let model = parse_real("beamabq.inp");
    let material = model
        .materials
        .iter()
        .find(|material| material.name == "ABAQUS")
        .expect("ABAQUS material");
    let user = material.user_material.as_ref().expect("*USER MATERIAL");
    assert_eq!(user.kind, UserMaterialKind::Mechanical);
    assert_eq!(user.constants, 2);
    assert_eq!(user.table.first(), Some(&vec![210_000.0, 0.3]));

    // `crackIIcum` uses the same layout with eight constants and no
    // `*ELASTIC`; the parser keeps them verbatim.
    let model = parse_real("crackIIcum.inp");
    let material = model
        .materials
        .iter()
        .find(|material| material.name == "CRACK")
        .expect("CRACK material");
    let user = material.user_material.as_ref().expect("*USER MATERIAL");
    assert_eq!(user.constants, 8);
    assert_eq!(user.table.len(), 2);
}

#[test]
fn damage_evolution_is_stored_verbatim() {
    // No reference deck of this tree carries `*DAMAGE EVOLUTION`; the
    // Abaqus-compatible card is additive.  The real `damage1/2` decks use
    // `*DAMAGE INITIATION`, which is also parsed.
    let model = parse_deck(
        "\
*MATERIAL,NAME=EL
*ELASTIC
210000.,.3
*DAMAGE INITIATION,CRITERION=JOHNSON COOK
1.,1.,-1.,0.,1.,1000.,500.,1.E-2,
0.045,293.
*DAMAGE EVOLUTION,TYPE=ENERGY,SOFTENING=LINEAR
2.5e-3,0.0
",
    )
    .unwrap();
    let material = &model.materials[0];
    assert!(material.damage_initiation.is_some());
    let evolution = material.damage_evolution.as_ref().expect("evolution");
    assert_eq!(evolution.kind.as_deref(), Some("ENERGY"));
    assert!(
        evolution
            .parameters
            .iter()
            .any(|(key, value)| key == "SOFTENING" && value == "LINEAR")
    );
    assert_eq!(evolution.table, [vec![2.5e-3, 0.0]]);

    // The real damage decks parse their initiation criterion too.
    for name in ["damage1.inp", "damage2.inp"] {
        let model = parse_real(name);
        assert!(
            model
                .materials
                .iter()
                .any(|material| material.damage_initiation.is_some()),
            "{name}"
        );
    }
}

#[test]
fn model_change_is_fully_represented() {
    // `contactdeleteelement` removes an element set; the parser resolves the
    // set to element indices.  Birth/death itself is the solver's job
    // (`TRIAGE8` Unsupported, owner `ccx-solver`).
    let model = parse_real("contactdeleteelement.inp");
    let change = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::Element {
                references,
                elements,
                add,
                ..
            } => Some((references, elements, *add)),
            _ => None,
        })
        .expect("element model change");
    assert_eq!(change.0.as_slice(), ["Set-1"]);
    assert_eq!(change.1.len(), 5);
    assert!(!change.2);

    // Contact-pair birth/death is represented with both surfaces.
    let model = parse_real("contact13.inp");
    assert!(model.changes.iter().any(|change| matches!(
        &change.kind,
        ModelChangeKind::ContactPair { slave_surface, master_surface, .. }
            if slave_surface == "SSLAV" && master_surface == "SMAST"
    )));
}
