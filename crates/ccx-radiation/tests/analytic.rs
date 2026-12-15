//! Analytic view factor checks against closed forms.

mod common;

use ccx_radiation::{SurfacePatch, ViewFactorOptions, view_factors, view_factors_monte_carlo};
use common::{rectangle, square_z};

/// Closed form for two identical, aligned, parallel rectangles
/// (`Incropera`, Table 13.2; see `view::parallel_rectangles`).
fn parallel_rectangles(a: f64, b: f64) -> f64 {
    let term = ((1.0 + a * a) * (1.0 + b * b) / (1.0 + a * a + b * b)).sqrt();
    2.0 / (std::f64::consts::PI * a * b)
        * (term.ln()
            + a * (1.0 + b * b).sqrt() * (a / (1.0 + b * b).sqrt()).atan()
            + b * (1.0 + a * a).sqrt() * (b / (1.0 + a * a).sqrt()).atan()
            - a * a.atan()
            - b * b.atan())
}

/// View factor between two perpendicular rectangles of dimensions
/// `1 x w` and `1 x h` sharing the edge of length one
/// (`Incropera`, Table 13.2, perpendicular rectangles with a common edge).
fn perpendicular_rectangles(w: f64, h: f64) -> f64 {
    let f = |w: f64, h: f64| {
        1.0 / (std::f64::consts::PI * w)
            * (w * (1.0 / w).atan() + h * (1.0 / h).atan()
                - (w * w + h * h).sqrt() * (1.0 / (w * w + h * h).sqrt()).atan()
                + 0.25
                    * (((1.0 + w * w) * (1.0 + h * h) / (1.0 + w * w + h * h))
                        * (w * w * (1.0 + w * w + h * h) / ((1.0 + w * w) * (w * w + h * h)))
                            .powf(w * w)
                        * (h * h * (1.0 + w * w + h * h) / ((1.0 + h * h) * (w * w + h * h)))
                            .powf(h * h))
                    .ln())
    };
    f(w, h)
}

fn small_options(samples: usize) -> ViewFactorOptions {
    ViewFactorOptions {
        samples,
        seed: 20261117,
        min_factor: 0.0,
    }
}

#[test]
fn infinite_parallel_plates_have_unit_view_factor() {
    // A gap six orders of magnitude smaller than the plate size is the
    // numerical limit of the infinite-plate model; the analytic shortcut is
    // used, so the result is the closed form.
    let gap = 1e-6;
    let patches = vec![
        SurfacePatch::new(square_z(0.0, [0.5, 0.5], 0.0, true), 1.0, 400.0),
        SurfacePatch::new(square_z(gap, [0.5, 0.5], 0.0, false), 1.0, 400.0),
    ];
    let f = view_factors(&patches, &small_options(1000)).unwrap();
    assert_eq!(f.len(), 2);
    assert!((f[0][1] - 1.0).abs() < 1e-14);
    assert!((f[1][0] - 1.0).abs() < 1e-14);
    assert_eq!(f[0][0], 0.0);
    assert_eq!(f[1][1], 0.0);
}

#[test]
fn analytic_shortcut_matches_closed_form() {
    let distance = 0.5;
    let patches = vec![
        SurfacePatch::new(square_z(0.0, [0.5, 0.5], 0.0, true), 0.8, 400.0),
        SurfacePatch::new(square_z(distance, [0.5, 0.5], 0.0, false), 0.8, 300.0),
    ];
    let f = view_factors(&patches, &small_options(10)).unwrap();
    let expected = parallel_rectangles(1.0 / distance, 1.0 / distance);
    assert!((f[0][1] - expected).abs() < 1e-14);
    assert_eq!(f[0][1], f[1][0]);
}

#[test]
fn finite_parallel_squares_match_analytic_within_two_percent() {
    // The tiny in-plane rotation keeps the analytic shortcut from applying so
    // that this test exercises the Monte Carlo estimator itself.
    let distance = 1.0;
    let patches = vec![
        SurfacePatch::new(square_z(0.0, [0.5, 0.5], 0.0, true), 0.8, 400.0),
        SurfacePatch::new(square_z(distance, [0.5, 0.5], 1e-6, false), 0.8, 300.0),
    ];
    let expected = parallel_rectangles(1.0 / distance, 1.0 / distance);
    assert!((expected - 0.199_824_895_698).abs() < 1e-9);

    let f = view_factors_monte_carlo(&patches, &small_options(300_000)).unwrap();
    let error = (f[0][1] - expected).abs() / expected;
    assert!(
        error < 0.02,
        "F12 = {} vs {} ({:.3}%)",
        f[0][1],
        expected,
        error * 100.0
    );
    // Reciprocity: equal areas, so F12 must equal F21.
    assert!((f[0][1] - f[1][0]).abs() < 1e-12);
}

#[test]
fn perpendicular_plates_match_analytic_within_two_percent() {
    // Plate 1: x,y in [0,1] at z = 0, normal +z.
    let plate1 = rectangle(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        0.8,
        500.0,
    );
    // Plate 2: x,z in [0,1] at y = 0, normal +y (faces plate 1).
    let plate2 = rectangle(
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        0.8,
        500.0,
    );
    assert!((plate1.normal().unwrap()[2] - 1.0).abs() < 1e-15);
    assert!((plate2.normal().unwrap()[1] - 1.0).abs() < 1e-15);

    let expected = perpendicular_rectangles(1.0, 1.0);
    assert!((expected - 0.200_043_776).abs() < 1e-9);

    let patches = vec![plate1, plate2];
    let f = view_factors_monte_carlo(&patches, &small_options(300_000)).unwrap();
    let error = (f[0][1] - expected).abs() / expected;
    assert!(
        error < 0.02,
        "F12 = {} vs {} ({:.3}%)",
        f[0][1],
        expected,
        error * 100.0
    );
    assert!((f[0][1] - f[1][0]).abs() < 1e-12);
}

#[test]
fn coplanar_patches_do_not_see_each_other() {
    // Two triangles in the same plane: no ray leaving the positive normal side
    // of one can hit the other.
    let patches = vec![
        SurfacePatch::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            0.9,
            300.0,
        ),
        SurfacePatch::new(
            vec![[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0]],
            0.9,
            300.0,
        ),
    ];
    let f = view_factors_monte_carlo(&patches, &small_options(10_000)).unwrap();
    assert_eq!(f[0][1], 0.0);
    assert_eq!(f[1][0], 0.0);
}
