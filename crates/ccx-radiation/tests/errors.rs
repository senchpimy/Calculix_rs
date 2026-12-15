//! Error handling of the public API.

mod common;

use ccx_radiation::{
    RadiationError, SurfacePatch, ViewFactorOptions, check_reciprocity, radiosity, solve_enclosure,
    view_factors,
};
use common::{rectangle, unit_cube};

fn options(samples: usize) -> ViewFactorOptions {
    ViewFactorOptions {
        samples,
        seed: 1,
        min_factor: 0.0,
    }
}

fn triangle(coords: Vec<[f64; 3]>, emissivity: f64) -> SurfacePatch {
    SurfacePatch::new(coords, emissivity, 300.0)
}

#[test]
fn degenerate_patch_is_rejected() {
    let patch = triangle(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], 0.8);
    let err = view_factors(&[patch], &options(10)).unwrap_err();
    assert!(
        matches!(err, RadiationError::DegeneratePatch { .. }),
        "{err:?}"
    );
}

#[test]
fn zero_area_patch_is_rejected() {
    // Three collinear points.
    let patch = triangle(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], 0.8);
    let err = view_factors(&[patch], &options(10)).unwrap_err();
    assert!(matches!(err, RadiationError::ZeroArea { .. }), "{err:?}");
}

#[test]
fn non_planar_patch_is_rejected() {
    let patch = triangle(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.3],
            [0.0, 1.0, 0.0],
        ],
        0.8,
    );
    let err = view_factors(&[patch], &options(10)).unwrap_err();
    assert!(
        matches!(err, RadiationError::NonPlanarPatch { .. }),
        "{err:?}"
    );
}

#[test]
fn emissivity_outside_unit_interval_is_rejected() {
    for emissivity in [0.0, -0.2, 1.5, f64::NAN] {
        let patch = rectangle(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            emissivity,
            300.0,
        );
        let err = view_factors(&[patch], &options(10)).unwrap_err();
        assert!(
            matches!(err, RadiationError::InvalidEmissivity { .. }),
            "{err:?}"
        );
    }
    // radiosity validates its own arrays.
    let err = radiosity(&[0.0], &[300.0], &[vec![0.0]], &[1.0], 5.67e-8).unwrap_err();
    assert!(matches!(err, RadiationError::InvalidEmissivity { .. }));
}

#[test]
fn negative_temperature_is_rejected() {
    let patch = rectangle(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        0.8,
        -10.0,
    );
    let err = solve_enclosure(&[patch], 5.67e-8, &options(10)).unwrap_err();
    assert!(
        matches!(err, RadiationError::InvalidTemperature { .. }),
        "{err:?}"
    );
}

#[test]
fn sampling_options_are_validated() {
    let patches = unit_cube(0.8, 300.0);
    let err = view_factors(&patches, &options(0)).unwrap_err();
    assert!(matches!(err, RadiationError::NoSamples));

    let err = view_factors(
        &patches,
        &ViewFactorOptions {
            samples: 10,
            seed: 0,
            min_factor: -1.0,
        },
    )
    .unwrap_err();
    assert!(matches!(err, RadiationError::InvalidMinFactor(_)));
}

#[test]
fn invalid_sigma_is_rejected() {
    for sigma in [0.0, -1.0, f64::NAN] {
        let err = radiosity(&[0.8], &[300.0], &[vec![0.0]], &[1.0], sigma).unwrap_err();
        assert!(matches!(err, RadiationError::InvalidSigma(_)), "{err:?}");
    }
}

#[test]
fn inconsistent_dimensions_are_rejected() {
    let f = vec![vec![0.0, 1.0], vec![1.0, 0.0]];
    let err = radiosity(&[0.8], &[300.0, 300.0], &f, &[1.0, 1.0], 5.67e-8).unwrap_err();
    assert!(matches!(
        err,
        RadiationError::DimensionMismatch {
            what: "temperatures",
            ..
        }
    ));

    let err = radiosity(&[0.8, 0.8], &[300.0, 300.0], &f, &[1.0], 5.67e-8).unwrap_err();
    assert!(matches!(
        err,
        RadiationError::DimensionMismatch { what: "areas", .. }
    ));

    let ragged = vec![vec![0.0, 1.0], vec![1.0]];
    let err = radiosity(&[0.8, 0.8], &[300.0, 300.0], &ragged, &[1.0, 1.0], 5.67e-8).unwrap_err();
    assert!(matches!(err, RadiationError::NonSquareMatrix { .. }));

    let err = radiosity(&[0.8, 0.8], &[300.0], &f, &[1.0, 1.0], 5.67e-8).unwrap_err();
    assert!(matches!(err, RadiationError::DimensionMismatch { .. }));
}

#[test]
fn node_count_mismatch_is_rejected() {
    let mut patch = rectangle(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        0.8,
        300.0,
    );
    patch.nodes = vec![1, 2, 3];
    let err = view_factors(&[patch], &options(10)).unwrap_err();
    assert!(matches!(err, RadiationError::NodeCountMismatch { .. }));
}

#[test]
fn check_reciprocity_detects_violations() {
    let areas = [1.0, 2.0];
    let reciprocal = vec![vec![0.0, 0.5], vec![0.25, 0.0]];
    // A1 F12 = 0.5, A2 F21 = 0.5
    assert!(check_reciprocity(&reciprocal, &areas, 1e-12));

    let broken = vec![vec![0.0, 0.5], vec![0.5, 0.0]];
    assert!(!check_reciprocity(&broken, &areas, 1e-12));

    // Malformed input is reported as "not reciprocal" rather than panicking.
    assert!(!check_reciprocity(&[vec![0.0, 0.5]], &areas, 1e-12));
    assert!(!check_reciprocity(&reciprocal, &[1.0], 1e-12));
    assert!(!check_reciprocity(&reciprocal, &areas, -1.0));
}
