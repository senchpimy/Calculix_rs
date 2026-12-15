//! Fluid element connectivity: one-dimensional networks (`TYPE=D`) and 3D
//! CFD bricks (`TYPE=F3D8`).
//!
//! References: `../src/elements.f` (`nope`/`nopeexp`; a `D` network element
//! has three connectivity entries and accepts node `0` at `j=2`/`j=4`) and
//! `../src/fluidsections.f`.

use std::path::{Path, PathBuf};

use ccx_input::parse_file;
use ccx_model::{ElementFamily, ElementType, MISSING_NODE, Model};

fn deck(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .join(name)
}

fn parse_real(name: &str) -> Model {
    let model = parse_file(&deck(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"));
    model
        .validate()
        .unwrap_or_else(|e| panic!("invalid model for {name}: {e}"));
    model
}

fn count(model: &Model, etype: ElementType) -> usize {
    model
        .elements
        .iter()
        .filter(|element| element.etype == etype)
        .count()
}

#[test]
fn network_decks_use_the_three_entry_d_element() {
    for (name, elements) in [
        ("channel1.inp", 5),
        ("pipe.inp", 13),
        ("gaspipe8.inp", 3),
        ("labyrinthstepped.inp", 3),
    ] {
        let model = parse_real(name);
        assert_eq!(count(&model, ElementType::D), elements, "{name}");
        for element in &model.elements {
            assert_eq!(element.etype, ElementType::D, "{name}");
            assert_eq!(element.etype.family(), ElementFamily::Fluid, "{name}");
            assert!(element.etype.is_fluid(), "{name}");
            assert_eq!(element.nodes.len(), 3, "{name} element {}", element.id);
        }
    }
}

#[test]
fn network_corner_node_zero_is_the_missing_sentinel() {
    // channel1: 1,0,1,2 ... 6,10,11,0
    let model = parse_real("channel1.inp");
    let first = model
        .elements
        .iter()
        .find(|element| element.id == 1)
        .expect("channel1 element 1");
    assert_eq!(first.nodes[0], MISSING_NODE);
    assert_ne!(first.nodes[1], MISSING_NODE);
    assert_ne!(first.nodes[2], MISSING_NODE);
    let last = model
        .elements
        .iter()
        .find(|element| element.id == 6)
        .expect("channel1 element 6");
    assert_eq!(last.nodes[2], MISSING_NODE);

    // gaspipe8/labyrinthstepped: 1,0,1,2 and 3,4,5,0.
    for name in ["gaspipe8.inp", "labyrinthstepped.inp"] {
        let model = parse_real(name);
        let one = model
            .elements
            .iter()
            .find(|element| element.id == 1)
            .expect("element 1");
        assert_eq!(one.nodes[0], MISSING_NODE, "{name}");
        let three = model
            .elements
            .iter()
            .find(|element| element.id == 3)
            .expect("element 3");
        assert_eq!(three.nodes[2], MISSING_NODE, "{name}");
    }
}

#[test]
fn every_deck_with_fluid_elements_parses() {
    let dir = deck("");
    let mut parsed = 0usize;
    let mut failures = Vec::new();
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().and_then(|ext| ext.to_str()) != Some("inp") {
            continue;
        }
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        let text = std::fs::read_to_string(&path).unwrap();
        let has_fluid = text.lines().any(|line| {
            let line = line.trim_start();
            if line.starts_with("**") {
                return false;
            }
            let upper = line.to_ascii_uppercase().replace(' ', "");
            upper.starts_with("*ELEMENT")
                && (upper.contains("TYPE=D,")
                    || upper.ends_with("TYPE=D")
                    || upper.contains("TYPE=DCOUP3D")
                    || upper.contains("TYPE=F3D"))
        });
        if !has_fluid {
            continue;
        }
        match parse_file(&path) {
            Ok(model) => {
                if let Err(error) = model.validate() {
                    failures.push(format!("{name}: validate: {error}"));
                } else {
                    parsed += 1;
                }
            }
            Err(error) => failures.push(format!("{name}: {error}")),
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
    assert!(parsed >= 130, "only {parsed} fluid-element decks parsed");
}

#[test]
fn dcoup3d_is_a_one_node_point_element() {
    for name in ["distcoup.inp", "beammrlin_diff.inp"] {
        let model = parse_real(name);
        let couplings: Vec<_> = model
            .elements
            .iter()
            .filter(|element| element.etype == ElementType::DCOUP3D)
            .collect();
        assert!(!couplings.is_empty(), "{name}");
        for element in couplings {
            assert_eq!(element.etype.family(), ElementFamily::Point, "{name}");
            assert!(!element.etype.is_fluid(), "{name}");
            assert_eq!(element.nodes.len(), 1, "{name} element {}", element.id);
        }
        assert!(!model.distributing_couplings.is_empty(), "{name}");
    }
}

#[test]
fn cfd_decks_use_f3d8() {
    for name in ["couette1.inp", "coucyl.inp"] {
        let model = parse_real(name);
        let cfd = count(&model, ElementType::F3D8);
        assert!(cfd > 0, "{name}");
        assert_eq!(
            cfd,
            model
                .elements
                .iter()
                .filter(|element| element.etype == ElementType::F3D8)
                .count()
        );
        for element in &model.elements {
            assert_eq!(element.etype, ElementType::F3D8, "{name}");
            assert_eq!(element.etype.nodes(), 8, "{name}");
            assert_eq!(element.etype.family(), ElementFamily::Fluid, "{name}");
            assert_eq!(element.nodes.len(), 8, "{name} element {}", element.id);
            assert!(
                element.nodes.iter().all(|&node| node != MISSING_NODE),
                "{name} element {}",
                element.id
            );
        }
        assert!(model.is_three_dimensional(), "{name}");
    }
}
