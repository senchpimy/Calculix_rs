//! Rotating-frame tests: spin softening, the Coriolis gyroscopic matrix, the
//! centrifugal load, the gyroscopic frequency split and error paths.

use ccx_dynamics::{DynError, EigenOptions, RotatingFrameOptions, complex_eigen, rotating_frame};

#[test]
fn spin_softening_only_affects_the_transverse_plane() {
    // One node at the origin, K = M = I, spin about z.
    let k = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let m = k.clone();
    let opts = RotatingFrameOptions {
        omega: 0.1,
        axis: [0.0, 0.0, 1.0],
    };
    let frame = rotating_frame(&k, &m, 3, &[[0.0, 0.0, 0.0]], &opts).unwrap();
    // K_eff = diag(1 − Ω², 1 − Ω², 1).
    assert!((frame.stiffness[0] - (1.0 - 0.01)).abs() < 1e-14);
    assert!((frame.stiffness[4] - (1.0 - 0.01)).abs() < 1e-14);
    assert!((frame.stiffness[8] - 1.0).abs() < 1e-14);
    // G = 2 [Ω]× for Ω = 0.1 about z: G[0,1] = −0.2, G[1,0] = +0.2.
    assert!((frame.gyroscopic[1] + 0.2).abs() < 1e-14);
    assert!((frame.gyroscopic[3] - 0.2).abs() < 1e-14);
    assert!(frame.gyroscopic[0].abs() < 1e-14);
    // Antisymmetric.
    for i in 0..3 {
        for j in 0..3 {
            assert!((frame.gyroscopic[i * 3 + j] + frame.gyroscopic[j * 3 + i]).abs() < 1e-14);
        }
    }
}

#[test]
fn centrifugal_load_is_omega_squared_m_r_perp() {
    // Node at (2,0,0), m = 1, Ω = 0.1 -> f = Ω² m r = (0.02, 0, 0).
    let k = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let m = k.clone();
    let opts = RotatingFrameOptions {
        omega: 0.1,
        axis: [0.0, 0.0, 1.0],
    };
    let frame = rotating_frame(&k, &m, 3, &[[2.0, 0.0, 0.0]], &opts).unwrap();
    assert!((frame.centrifugal_force[0] - 0.02).abs() < 1e-15);
    assert!(frame.centrifugal_force[1].abs() < 1e-15);
    assert!(frame.centrifugal_force[2].abs() < 1e-15);
}

#[test]
fn coriolis_splits_the_isotropic_frequency_by_two_omega() {
    // Isotropic 2-D oscillator, M = I, K = I, Ω = 0.1:
    // ω± = 1 ± Ω, so the split is exactly 2Ω = 0.2.
    let k = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let m = k.clone();
    let opts = RotatingFrameOptions {
        omega: 0.1,
        axis: [0.0, 0.0, 1.0],
    };
    let frame = rotating_frame(&k, &m, 3, &[[0.0, 0.0, 0.0]], &opts).unwrap();
    let modes = complex_eigen(
        &frame.stiffness,
        &m,
        &[0.0; 9],
        Some(&frame.gyroscopic),
        3,
        6,
        &EigenOptions::default(),
    )
    .unwrap();

    let mut positive: Vec<f64> = modes
        .iter()
        .map(|mode| mode.eigenvalue[1])
        .filter(|im| *im > 1e-6)
        .collect();
    positive.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(positive.len(), 3, "modes {positive:?}");
    // z mode (no Coriolis coupling) and the two split transverse modes.
    assert!((positive[0] - 0.9).abs() < 1e-6, "modes {positive:?}");
    assert!((positive[1] - 1.0).abs() < 1e-6, "modes {positive:?}");
    assert!((positive[2] - 1.1).abs() < 1e-6, "modes {positive:?}");
    let split = positive[2] - positive[0];
    assert!((split - 0.2).abs() < 1e-6, "split = {split}");
}

#[test]
fn axis_is_normalised() {
    let k = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let m = k.clone();
    let unit = rotating_frame(
        &k,
        &m,
        3,
        &[[0.0, 0.0, 0.0]],
        &RotatingFrameOptions {
            omega: 0.1,
            axis: [0.0, 0.0, 1.0],
        },
    )
    .unwrap();
    let scaled = rotating_frame(
        &k,
        &m,
        3,
        &[[0.0, 0.0, 0.0]],
        &RotatingFrameOptions {
            omega: 0.1,
            axis: [0.0, 0.0, 5.0],
        },
    )
    .unwrap();
    assert_eq!(unit.gyroscopic, scaled.gyroscopic);
    assert_eq!(unit.stiffness, scaled.stiffness);
}

#[test]
fn invalid_inputs_are_reported() {
    let k = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let good = RotatingFrameOptions {
        omega: 0.1,
        axis: [0.0, 0.0, 1.0],
    };
    assert!(matches!(
        rotating_frame(&k, &k, 0, &[], &good),
        Err(DynError::EmptySystem)
    ));
    assert!(matches!(
        rotating_frame(&[1.0], &[1.0], 1, &[[0.0, 0.0, 0.0]], &good),
        Err(DynError::Dimension { .. })
    ));
    assert!(matches!(
        rotating_frame(&k, &k, 3, &[], &good),
        Err(DynError::Length { name: "coords", .. })
    ));
    assert!(matches!(
        rotating_frame(
            &k,
            &k,
            3,
            &[[0.0, 0.0, 0.0]],
            &RotatingFrameOptions {
                omega: f64::NAN,
                axis: [0.0, 0.0, 1.0]
            }
        ),
        Err(DynError::InvalidRotation { name: "omega", .. })
    ));
    assert!(matches!(
        rotating_frame(
            &k,
            &k,
            3,
            &[[0.0, 0.0, 0.0]],
            &RotatingFrameOptions {
                omega: 0.1,
                axis: [0.0, 0.0, 0.0]
            }
        ),
        Err(DynError::InvalidRotation { name: "axis", .. })
    ));
}
