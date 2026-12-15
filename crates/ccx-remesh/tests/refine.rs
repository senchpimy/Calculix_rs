//! Tests of the red refinement routines.

mod common;

use ccx_model::{ElementType, Model, Section};
use ccx_remesh::{
    ElementError, ErrorEstimate, RemeshError, element_volume, refine, refine_uniform,
};
use common::*;
use std::collections::BTreeSet;

fn estimate(model: &Model, relative: &[f64]) -> ErrorEstimate {
    assert_eq!(relative.len(), model.elements.len());
    ErrorEstimate {
        elements: relative
            .iter()
            .enumerate()
            .map(|(element, &relative)| ElementError {
                element,
                absolute: relative,
                relative,
            })
            .collect(),
        global: 0.0,
        relative_global: relative.iter().fold(0.0_f64, |m, r| m.max(*r)),
    }
}

fn check_valid(model: &Model) {
    let mut node_ids = BTreeSet::new();
    for node in &model.nodes {
        assert!(node_ids.insert(node.id), "duplicate node id {}", node.id);
    }
    let mut element_ids = BTreeSet::new();
    for (index, element) in model.elements.iter().enumerate() {
        assert!(element_ids.insert(element.id), "duplicate element id");
        assert_eq!(element.nodes.len(), element.etype.nodes());
        for &n in &element.nodes {
            assert!(n < model.nodes.len(), "dangling node index");
        }
        let volume = element_volume(model, index).unwrap();
        assert!(volume > 0.0, "element {index} volume {volume}");
    }
    assert_eq!(model.element_map.len(), model.elements.len());
    assert_eq!(model.node_map.len(), model.nodes.len());
    model.validate().unwrap();
}

fn total_volume(model: &Model) -> f64 {
    (0..model.elements.len())
        .map(|e| element_volume(model, e).unwrap())
        .sum()
}

#[test]
fn tetrahedron_red_split_1_to_8() {
    let model = unit_tet();
    let refined = refine_uniform(&model, 1).unwrap();
    assert_eq!(refined.elements.len(), 8);
    assert_eq!(refined.nodes.len(), 10); // 4 corners + 6 edge midpoints
    assert!(
        refined
            .elements
            .iter()
            .all(|e| e.etype == ElementType::C3D4)
    );
    check_valid(&refined);
    assert!((total_volume(&refined) - 1.0 / 6.0).abs() < 1e-14);
    // Deterministic id layout: node ids 5..=10, element ids 2..=9.
    assert_eq!(
        refined.nodes.iter().map(|n| n.id).collect::<Vec<_>>(),
        (1..=10).collect::<Vec<_>>()
    );
    assert_eq!(
        refined.elements.iter().map(|e| e.id).collect::<Vec<_>>(),
        (2..=9).collect::<Vec<_>>()
    );
    // Edge midpoints are at the expected positions, in edge-creation order.
    let expected = [
        [0.5, 0.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ];
    for (node, want) in refined.nodes[4..].iter().zip(expected) {
        for k in 0..3 {
            assert!((node.x[k] - want[k]).abs() < 1e-15);
        }
    }
}

#[test]
fn hexahedron_red_split_1_to_8() {
    let model = unit_hex();
    let refined = refine_uniform(&model, 1).unwrap();
    assert_eq!(refined.elements.len(), 8);
    // 8 corners + 12 edge midpoints + 6 face centres + 1 body centre.
    assert_eq!(refined.nodes.len(), 27);
    assert!(
        refined
            .elements
            .iter()
            .all(|e| e.etype == ElementType::C3D8)
    );
    check_valid(&refined);
    assert!((total_volume(&refined) - 1.0).abs() < 1e-14);
    assert!((refined.nodes[26].x[0] - 0.5).abs() < 1e-15);
    assert!((refined.nodes[26].x[1] - 0.5).abs() < 1e-15);
    assert!((refined.nodes[26].x[2] - 0.5).abs() < 1e-15);
}

#[test]
fn two_uniform_levels_conserve_the_volume() {
    let refined = refine_uniform(&unit_hex(), 2).unwrap();
    assert_eq!(refined.elements.len(), 64);
    check_valid(&refined);
    assert!((total_volume(&refined) - 1.0).abs() < 1e-12);

    let tets = refine_uniform(&unit_tet(), 2).unwrap();
    assert_eq!(tets.elements.len(), 64);
    check_valid(&tets);
    assert!((total_volume(&tets) - 1.0 / 6.0).abs() < 1e-13);
}

#[test]
fn refinement_is_deterministic() {
    let model = hex_grid(2);
    let a = refine_uniform(&model, 1).unwrap();
    let b = refine_uniform(&model, 1).unwrap();
    assert_eq!(a, b);
    let c = refine_uniform(&model, 1).unwrap();
    assert_eq!(a.nodes, c.nodes);
    assert_eq!(a.elements, c.elements);
}

#[test]
fn only_elements_above_the_target_are_refined() {
    let model = model_from_cells(
        ElementType::C3D4,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [10.0, 0.0, 0.0],
            [11.0, 0.0, 0.0],
            [10.0, 1.0, 0.0],
            [10.0, 0.0, 1.0],
        ],
        &[vec![0, 1, 2, 3], vec![4, 5, 6, 7]],
    );
    let estimate = estimate(&model, &[0.5, 0.01]);
    let refined = refine(&model, &estimate, 0.1).unwrap();
    assert_eq!(refined.elements.len(), 9, "8 children + 1 untouched");
    check_valid(&refined);
    // The second element is still present with its original id.
    let kept = refined.elements.iter().find(|e| e.id == 2).unwrap();
    assert_eq!(kept.nodes, vec![4, 5, 6, 7]);
    // The first element's children start at id 3.
    assert_eq!(refined.elements[0].id, 3);
}

#[test]
fn nothing_is_refined_below_the_target() {
    let model = unit_tet();
    let estimate = estimate(&model, &[0.01]);
    let refined = refine(&model, &estimate, 0.1).unwrap();
    assert_eq!(model, refined);
}

#[test]
fn materials_and_elsets_are_preserved() {
    let mut model = model_from_cells(
        ElementType::C3D4,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [5.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
            [5.0, 1.0, 0.0],
            [5.0, 0.0, 1.0],
        ],
        &[vec![0, 1, 2, 3], vec![4, 5, 6, 7]],
    );
    model.materials.push(steel("SECOND"));
    model.materials[1].elastic.as_mut().unwrap().young = 1000.0;
    model.sections = vec![
        Section::Solid {
            elements: vec![0],
            material: 1,
            orientation: None,
            thickness: Some(1.0),
        },
        Section::Solid {
            elements: vec![1],
            material: 0,
            orientation: None,
            thickness: Some(1.0),
        },
    ];
    model.elements[0].elset = Some("LEFT".to_string());
    model.elements[1].elset = Some("RIGHT".to_string());
    model.element_sets.clear();
    model.element_sets.insert("LEFT".to_string(), vec![0]);
    model.element_sets.insert("RIGHT".to_string(), vec![1]);

    let refined = refine_uniform(&model, 1).unwrap();
    check_valid(&refined);
    let left = refined.element_sets.get("LEFT").unwrap();
    let right = refined.element_sets.get("RIGHT").unwrap();
    assert_eq!(left.len(), 8);
    assert_eq!(right.len(), 8);
    for &e in left {
        assert_eq!(refined.elements[e].elset.as_deref(), Some("LEFT"));
        assert_eq!(refined.material_of(e), Some(1));
    }
    for &e in right {
        assert_eq!(refined.elements[e].elset.as_deref(), Some("RIGHT"));
        assert_eq!(refined.material_of(e), Some(0));
    }
    // Sections were remapped: each covers exactly the eight children.
    assert_eq!(refined.sections[0].elements(), left.as_slice());
    assert_eq!(refined.sections[1].elements(), right.as_slice());
}

#[test]
fn volumetric_loads_follow_the_children_and_faces_do_not() {
    use ccx_model::{Dload, Step};
    let mut model = unit_hex();
    model.steps.push(Step {
        dload: vec![
            Dload::Gravity {
                elements: vec![0],
                magnitude: 9.81,
                direction: [0.0, 0.0, -1.0],
            },
            Dload::Pressure {
                faces: vec![(0, ccx_model::FaceLabel::S(1))],
                magnitude: -1.0,
            },
        ],
        ..Default::default()
    });
    let refined = refine_uniform(&model, 1).unwrap();
    match &refined.steps[0].dload[0] {
        Dload::Gravity { elements, .. } => assert_eq!(elements.len(), 8),
        _ => panic!("wrong variant"),
    }
    match &refined.steps[0].dload[1] {
        Dload::Pressure { faces, .. } => assert!(faces.is_empty()),
        _ => panic!("wrong variant"),
    }
}

#[test]
fn refinement_errors_are_reported() {
    let model = unit_tet();
    let estimate = estimate(&model, &[0.5]);
    assert!(matches!(
        refine(&model, &estimate, 0.0),
        Err(RemeshError::InvalidTarget(_))
    ));
    assert!(matches!(
        refine(&model, &estimate, 1.5),
        Err(RemeshError::InvalidTarget(_))
    ));

    let wrong_size = ErrorEstimate::default();
    assert!(matches!(
        refine(&model, &wrong_size, 0.5),
        Err(RemeshError::EstimateSizeMismatch { .. })
    ));

    let mut out_of_range = estimate.clone();
    out_of_range.elements[0].element = 5;
    assert!(matches!(
        refine(&model, &out_of_range, 0.5),
        Err(RemeshError::EstimateOutOfRange(5))
    ));

    // Unsupported element type (wedge) and quadratic tetrahedron.
    let wedge = model_from_cells(
        ElementType::C3D6,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        &[vec![0, 1, 2, 3, 4, 5]],
    );
    assert!(matches!(
        refine_uniform(&wedge, 1),
        Err(RemeshError::UnsupportedElement { .. })
    ));

    let mut quadratic = unit_tet();
    quadratic.elements[0].etype = ElementType::C3D10;
    assert!(matches!(
        refine_uniform(&quadratic, 1),
        Err(RemeshError::UnsupportedElement { .. })
    ));

    assert!(matches!(
        refine_uniform(&model, 11),
        Err(RemeshError::TooManyLevels(11, 10))
    ));
    assert_eq!(refine_uniform(&model, 0).unwrap(), model);
}

#[test]
fn identifier_overflow_is_reported() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_node(3, [0.0, 1.0, 0.0]).unwrap();
    model.add_node(i32::MAX, [0.0, 0.0, 1.0]).unwrap();
    model
        .add_element(1, ElementType::C3D4, vec![0, 1, 2, 3])
        .unwrap();
    model.materials.push(steel("STEEL"));
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: Some(1.0),
    });
    assert!(matches!(
        refine_uniform(&model, 1),
        Err(RemeshError::IdOverflow)
    ));
}

#[test]
fn node_sets_and_boundary_conditions_survive() {
    use ccx_model::Boundary;
    let mut model = unit_hex();
    model.node_sets.insert("FIX".to_string(), vec![0, 1, 2, 3]);
    model.initial_boundary.push(Boundary {
        node: 0,
        first_dof: 0,
        last_dof: 2,
        value: 0.0,
        explicit_value: true,
    });
    let refined = refine_uniform(&model, 1).unwrap();
    assert_eq!(refined.node_sets.get("FIX").unwrap(), &vec![0, 1, 2, 3]);
    assert_eq!(refined.initial_boundary[0].node, 0);
}
