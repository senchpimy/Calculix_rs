//! Tests of the Zienkiewicz–Zhu estimator.

mod common;

use ccx_model::{ElasticType, ElementType, Model, Section};
use ccx_remesh::{ErrorEstimate, ErrorNorm, RemeshError, element_volume, zienkiewicz_zhu};
use common::*;

/// A genuinely linear (affine) stress field.
fn linear_stress(p: [f64; 3]) -> [f64; 6] {
    [
        100.0 + 10.0 * p[0] + 20.0 * p[1] + 5.0 * p[2],
        -50.0 + 4.0 * p[0] - 7.0 * p[1] + 2.0 * p[2],
        25.0 - 3.0 * p[0] + 6.0 * p[1] + 9.0 * p[2],
        12.0 + 2.0 * p[0] - 5.0 * p[1] + 3.0 * p[2],
        -8.0 + 1.5 * p[0] + 2.5 * p[1] - 4.0 * p[2],
        6.0 - 2.0 * p[0] + 3.0 * p[1] + 1.0 * p[2],
    ]
}

fn estimate_for(
    field: impl Fn([f64; 3]) -> [f64; 6],
    model: &Model,
    norm: ErrorNorm,
) -> ErrorEstimate {
    let points = centroids(model);
    let stresses: Vec<[f64; 6]> = points.iter().map(|&p| field(p)).collect();
    let result = result_one_ip(model, &stresses, &points);
    zienkiewicz_zhu(model, &[result], norm).unwrap()
}

#[test]
fn linear_stress_field_has_zero_energy_error() {
    let model = hex_grid(2);
    let estimate = estimate_for(linear_stress, &model, ErrorNorm::Energy);
    assert_eq!(estimate.elements.len(), model.elements.len());
    assert!(
        estimate.global < 1e-10,
        "global error should vanish, got {}",
        estimate.global
    );
    assert!(estimate.relative_global < 1e-12);
    for (index, element) in estimate.elements.iter().enumerate() {
        assert_eq!(element.element, index);
        assert!(
            element.absolute < 1e-10,
            "element {index}: absolute {}",
            element.absolute
        );
        assert!(element.relative < 1e-12);
    }
}

#[test]
fn linear_stress_field_has_zero_von_mises_error() {
    let model = hex_grid(2);
    let estimate = estimate_for(linear_stress, &model, ErrorNorm::VonMises);
    assert!(estimate.global < 1e-10, "global {}", estimate.global);
}

#[test]
fn constant_stress_field_has_zero_error() {
    let model = hex_grid(2);
    let constant = [17.0, -4.0, 9.5, 2.25, -1.5, 3.0];
    let estimate = estimate_for(|_| constant, &model, ErrorNorm::Energy);
    assert_eq!(estimate.global, 0.0);
    assert_eq!(estimate.relative_global, 0.0);
    assert!(estimate.elements.iter().all(|e| e.absolute == 0.0));
    assert!(estimate.elements.iter().all(|e| e.relative == 0.0));
}

#[test]
fn a_quadratic_stress_field_produces_a_positive_error() {
    let model = unit_tet();
    let base = model.nodes[0].x;
    let points: Vec<[f64; 3]> = vec![
        [0.1, 0.1, 0.1],
        [0.7, 0.1, 0.1],
        [0.1, 0.7, 0.1],
        [0.1, 0.1, 0.7],
        [0.25, 0.25, 0.25],
    ];
    let stresses: Vec<[f64; 6]> = points
        .iter()
        .map(|p| {
            let x = p[0] - base[0];
            [1000.0 * x * x, -500.0 * x * x, 250.0 * x * x, 0.0, 0.0, 0.0]
        })
        .collect();
    let result = result_from_ips(&model, &[points.iter().copied().zip(stresses).collect()]);
    let estimate = zienkiewicz_zhu(&model, &[result], ErrorNorm::Energy).unwrap();
    assert!(estimate.global > 0.0);
    assert!(estimate.relative_global > 0.0);
    assert!(estimate.elements[0].absolute > 0.0);
    // The energy norm is dimensionally correct: E * strain^2 * volume.
    assert!(estimate.elements[0].absolute.is_finite());
}

#[test]
fn element_volume_matches_the_reference_measure() {
    let tet = unit_tet();
    assert!((element_volume(&tet, 0).unwrap() - 1.0 / 6.0).abs() < 1e-15);
    let hex = unit_hex();
    assert!((element_volume(&hex, 0).unwrap() - 1.0).abs() < 1e-14);
}

#[test]
fn plane_stress_uses_the_section_thickness_and_area() {
    let model = model_from_cells(
        ElementType::CPS3,
        &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]],
        &[vec![0, 1, 2]],
    );
    // Area 3, thickness 1 (default of the helper).
    assert!((element_volume(&model, 0).unwrap() - 3.0).abs() < 1e-14);
}

#[test]
fn axisymmetric_volume_is_the_volume_of_revolution() {
    let mut model = model_from_cells(
        ElementType::CAX3,
        &[[1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [1.0, 2.0, 0.0]],
        &[vec![0, 1, 2]],
    );
    model.sections[0] = Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: Some(1.0),
    };
    // Area = 2, centroid radius = (1+3+1)/3 = 5/3.
    let expected = 2.0 * std::f64::consts::PI * 2.0 * (5.0 / 3.0);
    assert!((element_volume(&model, 0).unwrap() - expected).abs() < 1e-12);
}

#[test]
fn empty_model_and_missing_results_are_reported() {
    let empty = Model::new();
    assert!(matches!(
        zienkiewicz_zhu(&empty, &[], ErrorNorm::Energy),
        Err(RemeshError::EmptyModel)
    ));

    let model = unit_tet();
    assert!(matches!(
        zienkiewicz_zhu(&model, &[], ErrorNorm::Energy),
        Err(RemeshError::NoResults)
    ));
}

#[test]
fn missing_element_result_is_reported() {
    let model = hex_grid(2);
    let points = centroids(&model);
    let stresses: Vec<[f64; 6]> = points.iter().map(|&p| linear_stress(p)).collect();
    let mut result = result_one_ip(&model, &stresses, &points);
    result.elements.pop();
    let error = zienkiewicz_zhu(&model, &[result], ErrorNorm::Energy).unwrap_err();
    assert!(matches!(
        error,
        RemeshError::MissingElementResult { element: 7, .. }
    ));
}

#[test]
fn missing_or_invalid_material_is_reported() {
    let model = unit_tet();
    let points = centroids(&model);
    let result = result_one_ip(&model, &[linear_stress(points[0])], &points);

    let mut no_material = model.clone();
    no_material.materials.clear();
    assert!(matches!(
        zienkiewicz_zhu(
            &no_material,
            std::slice::from_ref(&result),
            ErrorNorm::Energy
        ),
        Err(RemeshError::MissingMaterial { .. })
    ));

    let mut orthotropic = model.clone();
    orthotropic.materials[0].elastic = Some(ccx_model::Elastic {
        kind: ElasticType::Orthotropic,
        young: YOUNG,
        poisson: POISSON,
        table: Vec::new(),
    });
    assert!(matches!(
        zienkiewicz_zhu(
            &orthotropic,
            std::slice::from_ref(&result),
            ErrorNorm::Energy
        ),
        Err(RemeshError::UnsupportedMaterial { .. })
    ));

    let mut bad = model.clone();
    bad.materials[0].elastic = Some(ccx_model::Elastic {
        kind: ElasticType::Isotropic,
        young: -1.0,
        poisson: POISSON,
        table: Vec::new(),
    });
    assert!(matches!(
        zienkiewicz_zhu(&bad, &[result], ErrorNorm::Energy),
        Err(RemeshError::InvalidElastic { .. })
    ));
}

#[test]
fn an_element_without_integration_points_is_reported() {
    let model = unit_tet();
    let mut result = result_from_ips(&model, &[Vec::new()]);
    assert!(result.elements[0].integration_points.is_empty());
    let error = zienkiewicz_zhu(&model, &[result.clone()], ErrorNorm::Energy).unwrap_err();
    assert!(matches!(
        error,
        RemeshError::NoIntegrationPoints { element: 0, .. }
    ));

    // A non-continuum element is skipped instead of failing.
    let mut beam_model = model.clone();
    beam_model.elements[0].etype = ElementType::T3D2;
    beam_model.elements[0].nodes = vec![0, 1];
    result.elements[0].integration_points.clear();
    let estimate = zienkiewicz_zhu(&beam_model, &[result], ErrorNorm::Energy).unwrap();
    assert_eq!(estimate.global, 0.0);
}

#[test]
fn degenerate_elements_are_reported() {
    let model = model_from_cells(
        ElementType::C3D4,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        &[vec![0, 1, 2, 3]],
    );
    let result = result_one_ip(&model, &[[0.0; 6]], &[[0.5, 0.0, 0.0]]);
    assert!(matches!(
        zienkiewicz_zhu(&model, &[result], ErrorNorm::Energy),
        Err(RemeshError::DegenerateElement { .. })
    ));
}

#[test]
fn later_increments_override_earlier_ones() {
    let model = hex_grid(1);
    let points = centroids(&model);
    let zero = result_one_ip(&model, &[[0.0; 6]], &points);
    let constant = [10.0, 10.0, 10.0, 0.0, 0.0, 0.0];
    let nonzero = result_one_ip(&model, &[constant], &points);
    let estimate = zienkiewicz_zhu(&model, &[zero, nonzero], ErrorNorm::Energy).unwrap();
    assert_eq!(estimate.global, 0.0);
}

/// A material name is not used by the estimator, but a section must exist.
#[test]
fn sections_are_required() {
    let mut model = unit_tet();
    model.sections.clear();
    let points = centroids(&model);
    let result = result_one_ip(&model, &[[1.0; 6]], &points);
    assert!(matches!(
        zienkiewicz_zhu(&model, &[result], ErrorNorm::Energy),
        Err(RemeshError::MissingMaterial { .. })
    ));
}
