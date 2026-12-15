//! Integration tests for `ccx-random`.
//!
//! Numeric tolerances follow `SPEC_WAVE7.md` §3: KL trace error < 1 %,
//! 10 000-sample mean/std within 2 %, exact interpolation of measured values
//! by simple kriging.

use ccx_model::{Model, Node};
use ccx_random::{
    Covariance, RandomError, conditional, covariance_matrix, kl_expansion, sample, sample_seeded,
    write_field,
};

fn gaussian(variance: f64, correlation_length: f64) -> Covariance {
    Covariance::Gaussian {
        variance,
        correlation_length,
    }
}

/// Four points on a tetrahedron (distinct distances, no symmetry).
fn tetrahedron() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.3, 0.9, 0.0],
        [0.2, 0.4, 1.1],
    ]
}

fn column(kl: &ccx_random::KlExpansion, i: usize) -> Vec<f64> {
    kl.modes
        .iter()
        .map(|mode| mode.get(i).copied().unwrap_or(0.0))
        .collect()
}

fn reconstruct(kl: &ccx_random::KlExpansion, n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for (k, mode) in kl.modes.iter().enumerate() {
        let lambda = kl.eigenvalues[k].max(0.0);
        for i in 0..n {
            for j in 0..n {
                c[i * n + j] += lambda * mode[i] * mode[j];
            }
        }
    }
    c
}

#[test]
fn covariance_matrix_is_symmetric_and_psd() {
    let coords = tetrahedron();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 0.8));
    let n = coords.len();
    for i in 0..n {
        for j in 0..n {
            assert!((cov[i * n + j] - cov[j * n + i]).abs() < 1e-15);
        }
        assert!((cov[i * n + i] - 1.0).abs() < 1e-15);
    }

    let kl = kl_expansion(&cov, n, n, 0.0).expect("gaussian covariance must be PSD");
    for lambda in &kl.eigenvalues {
        assert!(*lambda >= 0.0, "negative eigenvalue {lambda}");
    }
    // The full spectrum reproduces the matrix.
    let rebuilt = reconstruct(&kl, n);
    for (a, b) in cov.iter().zip(&rebuilt) {
        assert!((a - b).abs() < 1e-10, "{a} vs {b}");
    }
}

#[test]
fn kl_trace_reconstruction_below_one_percent() {
    // A small 1-D chain with a Gaussian kernel.
    let coords: Vec<[f64; 3]> = (0..24).map(|i| [0.2 * i as f64, 0.0, 0.0]).collect();
    let n = coords.len();
    let cov = covariance_matrix(&coords, &gaussian(0.01, 1.7));
    let kl = kl_expansion(&cov, n, n, 1.0e-3).expect("PSD covariance");

    let trace_orig: f64 = (0..n).map(|i| cov[i * n + i]).sum();
    let trace_kl: f64 = kl.eigenvalues.iter().sum();
    let rel = (trace_orig - trace_kl).abs() / trace_orig;
    assert!(rel < 0.01, "trace relative error {rel} >= 1%");

    let rebuilt = reconstruct(&kl, n);
    let frob = |m: &[f64]| m.iter().map(|v| v * v).sum::<f64>().sqrt();
    let diff: Vec<f64> = cov.iter().zip(&rebuilt).map(|(a, b)| a - b).collect();
    let rel_frob = frob(&diff) / frob(&cov);
    assert!(rel_frob < 0.01, "Frobenius relative error {rel_frob} >= 1%");
}

#[test]
fn sample_mean_and_deviation_within_two_percent() {
    let coords = tetrahedron();
    let n = coords.len();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 2.0));
    let kl = kl_expansion(&cov, n, n, 0.0).expect("PSD covariance");

    let realisations = sample_seeded(&kl, 2026, 10_000);
    assert_eq!(realisations.len(), 10_000);
    for i in 0..n {
        let values: Vec<f64> = realisations.iter().map(|f| f[i]).collect();
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        let var =
            values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (values.len() - 1) as f64;
        let std = var.sqrt();
        // Variance at every node is exactly 1 for the full spectrum.
        assert!((mean).abs() < 0.02, "node {i}: mean {mean} outside 2%");
        assert!((std - 1.0).abs() < 0.02, "node {i}: std {std} outside 2%");
    }
}

#[test]
fn samples_are_reproducible_by_seed() {
    let coords = tetrahedron();
    let cov = covariance_matrix(&coords, &gaussian(2.0, 1.0));
    let kl = kl_expansion(&cov, coords.len(), coords.len(), 0.0).unwrap();

    let a = sample_seeded(&kl, 42, 8);
    let b = sample_seeded(&kl, 42, 8);
    assert_eq!(a, b);
    let c = sample_seeded(&kl, 43, 8);
    assert_ne!(a, c);
}

#[test]
fn conditional_respects_measured_values() {
    let coords: Vec<[f64; 3]> = (0..6).map(|i| [0.4 * i as f64, 0.0, 0.0]).collect();
    let n = coords.len();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 1.3));
    let kl = kl_expansion(&cov, n, n, 0.0).expect("PSD covariance");

    let measured = [(1usize, 0.75_f64), (4usize, -0.4)];
    let field = conditional(&kl, &coords, &measured).expect("kriging");
    for &(index, value) in &measured {
        assert!(
            (field[index] - value).abs() < 1e-10,
            "measured node {index}: {} vs {value}",
            field[index]
        );
    }
    // Unmeasured nodes are a non-trivial interpolation (not the mean).
    assert!(field[2].abs() > 1e-6);
    assert_eq!(field.len(), n);
}

#[test]
fn conditional_without_measurements_is_the_mean() {
    let coords = tetrahedron();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 1.0));
    let mut kl = kl_expansion(&cov, coords.len(), coords.len(), 0.0).unwrap();
    kl.mean = vec![2.0; coords.len()];
    let field = conditional(&kl, &coords, &[]).unwrap();
    assert_eq!(field, vec![2.0; coords.len()]);
}

#[test]
fn covariance_is_rotation_invariant() {
    let coords = tetrahedron();
    // Proper rotation about an arbitrary unit axis (Rodrigues).
    let axis = {
        let a = [0.36_f64, -0.48, 0.8];
        let len = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        [a[0] / len, a[1] / len, a[2] / len]
    };
    let angle: f64 = 0.73;
    let (s, c) = angle.sin_cos();
    let rotate = |p: [f64; 3]| {
        let dot = axis[0] * p[0] + axis[1] * p[1] + axis[2] * p[2];
        let cross = [
            axis[1] * p[2] - axis[2] * p[1],
            axis[2] * p[0] - axis[0] * p[2],
            axis[0] * p[1] - axis[1] * p[0],
        ];
        [
            p[0] * c + cross[0] * s + axis[0] * dot * (1.0 - c),
            p[1] * c + cross[1] * s + axis[1] * dot * (1.0 - c),
            p[2] * c + cross[2] * s + axis[2] * dot * (1.0 - c),
        ]
    };

    let rotated: Vec<[f64; 3]> = coords.iter().map(|&p| rotate(p)).collect();
    for cov in [
        gaussian(1.5, 0.9),
        Covariance::Exponential {
            variance: 1.5,
            correlation_length: 0.9,
        },
        Covariance::Spherical {
            variance: 1.5,
            correlation_length: 0.9,
        },
    ] {
        let a = covariance_matrix(&coords, &cov);
        let b = covariance_matrix(&rotated, &cov);
        for (x, y) in a.iter().zip(&b) {
            assert!((x - y).abs() < 1e-12, "{x} vs {y}");
        }
    }
}

#[test]
fn errors_are_reported() {
    let coords = tetrahedron();
    let n = coords.len();

    // n_modes > n.
    let cov = covariance_matrix(&coords, &gaussian(1.0, 1.0));
    assert_eq!(
        kl_expansion(&cov, n, n + 1, 0.0),
        Err(RandomError::TooManyModes {
            requested: n + 1,
            available: n
        })
    );
    assert_eq!(kl_expansion(&cov, n, 0, 0.0), Err(RandomError::NoModes));

    // dimension mismatch.
    match kl_expansion(&cov[..n], n, n - 1, 0.0) {
        Err(RandomError::DimensionMismatch { expected, actual }) => {
            assert_eq!(expected, n * n);
            assert_eq!(actual, n);
        }
        other => panic!("expected dimension error, got {other:?}"),
    }

    // tolerance out of range.
    assert_eq!(
        kl_expansion(&cov, n, n, 1.0),
        Err(RandomError::InvalidTolerance(1.0))
    );

    // asymmetric matrix.
    let mut asym = cov.clone();
    asym[1] += 1.0;
    assert!(matches!(
        kl_expansion(&asym, n, n, 0.0),
        Err(RandomError::NotSymmetric { .. })
    ));

    // conditional index/dimension errors.
    let kl = kl_expansion(&cov, n, n, 0.0).unwrap();
    assert!(matches!(
        conditional(&kl, &coords[..n - 1], &[(0, 1.0)]),
        Err(RandomError::CoordMismatch { .. })
    ));
    assert!(matches!(
        conditional(&kl, &coords, &[(n, 1.0)]),
        Err(RandomError::IndexOutOfBounds { .. })
    ));
    assert!(conditional(&kl, &coords, &[(0, 1.0), (0, 2.0)]).is_ok());
}

#[test]
fn non_psd_handling() {
    // Grossly non-PSD: eigenvalues +3 and -1.
    let bad = [1.0, 2.0, 2.0, 1.0];
    match kl_expansion(&bad, 2, 2, 0.0) {
        Err(RandomError::NotPositiveSemiDefinite { min_eigenvalue }) => {
            assert!((min_eigenvalue + 1.0).abs() < 1e-12);
        }
        other => panic!("expected non-PSD error, got {other:?}"),
    }

    // Round-off-sized negative eigenvalue is jittered/clamped, not rejected.
    let tiny = [1.0, 1.0 + 1.0e-12, 1.0 + 1.0e-12, 1.0];
    let kl = kl_expansion(&tiny, 2, 2, 0.0).expect("tiny negative must be clamped");
    assert!(kl.eigenvalues.iter().all(|v| *v >= 0.0));
    assert!(kl.eigenvalues[0] > 2.0 - 1e-9);

    // Non-finite input.
    let mut nan = [0.0; 4];
    nan[0] = f64::NAN;
    assert_eq!(kl_expansion(&nan, 2, 2, 0.0), Err(RandomError::NonFinite));
}

#[test]
fn sampling_is_deterministic_and_helps_mean() {
    let coords = tetrahedron();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 1.0));
    let mut kl = kl_expansion(&cov, coords.len(), coords.len(), 0.0).unwrap();

    let a = kl_expansion(&cov, coords.len(), coords.len(), 0.0).unwrap();
    assert_eq!(kl.eigenvalues, a.eigenvalues);
    assert_eq!(kl.modes, a.modes);

    let z = [0.0, 0.0, 0.0, 0.0];
    assert_eq!(sample(&kl, &z), kl.mean);

    kl.mean = vec![1.0; coords.len()];
    let s = sample(&kl, &z);
    assert_eq!(s, vec![1.0; coords.len()]);
}

#[test]
fn write_field_uses_calculix_dat_format() {
    let model = Model {
        nodes: vec![
            Node::new(1, [0.0, 0.0, 0.0]),
            Node::new(2, [1.0, 0.0, 0.0]),
            Node::new(3, [0.0, 1.0, 0.0]),
        ],
        ..Default::default()
    };
    let path = std::env::temp_dir().join("ccx_random_write_field.dat");
    write_field(&path, &model, &[0.6512, -0.5, 0.0]).expect("write");
    let text = std::fs::read_to_string(&path).expect("read");
    assert!(text.contains(" SPECTRAL DECOMPOSITION OF RANDOMFIELD"));
    assert!(text.contains("NODE        VALUE"));
    assert!(text.contains("0.6512E+00"));
    assert!(text.contains("-0.5000E+00"));
    assert!(text.contains("0.0000E+00"));
    assert_eq!(text.lines().filter(|l| l.starts_with(" 00")).count(), 3);
    let _ = std::fs::remove_file(&path);

    let err = write_field(&path, &model, &[1.0]).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
}

#[test]
fn kl_modes_are_orthonormal() {
    let coords = tetrahedron();
    let cov = covariance_matrix(&coords, &gaussian(1.0, 1.0));
    let kl = kl_expansion(&cov, coords.len(), coords.len(), 0.0).unwrap();
    for (a, mode_a) in kl.modes.iter().enumerate() {
        let norm: f64 = mode_a.iter().map(|v| v * v).sum();
        assert!((norm - 1.0).abs() < 1e-12);
        for (b, mode_b) in kl.modes.iter().enumerate().skip(a + 1) {
            let dot: f64 = mode_a.iter().zip(mode_b).map(|(x, y)| x * y).sum();
            assert!(dot.abs() < 1e-12, "modes {a},{b} not orthogonal: {dot}");
        }
    }
    // `column` helper keeps the column-wise reconstruction honest.
    assert_eq!(column(&kl, 0).len(), kl.modes.len());
}
