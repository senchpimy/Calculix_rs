//! `Model::expansion_origins` is an additive side table filled by
//! `ccx-expand`, never by the INP parser.
//!
//! Source: `../src/gen3delem.f` (`B*`/`S*`/`T*`/`M3D*`/plane → `C3D* L`).
//! The parser sees only the unexpanded deck, so every parsed model must leave
//! the table empty; the provenance is set later by the expansion crate.

use std::path::{Path, PathBuf};

use ccx_input::parse_file;
use ccx_model::{ExpansionOrigin, ExpansionProvenance, Model};

fn deck(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .join(name)
}

fn parse_real(name: &str) -> Model {
    parse_file(&deck(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

#[test]
fn parsed_decks_never_have_expansion_origins() {
    // Native 3-D, membranes, shells and beams: all empty until expansion.
    for name in [
        "oneel.inp",
        "membrane2.inp",
        "shellnor.inp",
        "beam8p.inp",
        "truss2.inp",
    ] {
        let model = parse_real(name);
        assert!(
            model.expansion_origins.is_empty(),
            "{name} must not carry expansion provenance"
        );
        for element in 0..model.elements.len() {
            assert_eq!(model.expansion_origin(element), None, "{name} #{element}");
        }
    }
}

#[test]
fn expansion_hook_records_source_thickness_and_normal() {
    let mut model = parse_real("membrane2.inp");
    let source = 0;
    let slot = model.elements.len();
    model
        .add_element(
            model.elements.last().map_or(1, |element| element.id + 1),
            ccx_model::ElementType::C3D8,
            vec![0, 1, 2, 3, 0, 1, 2, 3],
        )
        .unwrap();
    model.set_expansion_origin(
        slot,
        ExpansionOrigin {
            provenance: ExpansionProvenance::Membrane,
            source_element: source,
            thickness: 0.01,
            normal: Some([0.0, 0.0, 1.0]),
            offset: 0.0,
        },
    );
    let origin = model.expansion_origin(slot).expect("origin");
    assert_eq!(origin.provenance, ExpansionProvenance::Membrane);
    assert_eq!(origin.source_element, source);
    assert_eq!(origin.thickness, 0.01);
    assert_eq!(origin.normal, Some([0.0, 0.0, 1.0]));
    assert_eq!(
        model.expansion_provenance(slot),
        Some(ExpansionProvenance::Membrane)
    );
}
