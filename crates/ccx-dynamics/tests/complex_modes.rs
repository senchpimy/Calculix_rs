//! Complex eigenpairs: damped SDOF, an undamped pair, a non-proportionally
//! damped two-DOF system, and error paths.

use ccx_dynamics::{DynError, EigenOptions, complex_eigen};

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

#[test]
fn damped_sdof_matches_the_analytic_eigenvalue() {
    // m = 1, k = 4, c = 0.4 -> ω = 2, ζ = 0.1.
    let modes =
        complex_eigen(&[4.0], &[1.0], &[0.4], None, 1, 2, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), 2);

    let omega = 2.0;
    let zeta: f64 = 0.1;
    let expected_re = -zeta * omega;
    let expected_im = omega * (1.0 - zeta * zeta).sqrt();

    let mut found_positive = false;
    let mut found_negative = false;
    for mode in &modes {
        assert!(
            close(mode.eigenvalue[0], expected_re, 1e-10),
            "real part {} expected {expected_re}",
            mode.eigenvalue[0]
        );
        if close(mode.eigenvalue[1], expected_im, 1e-10) {
            found_positive = true;
        }
        if close(mode.eigenvalue[1], -expected_im, 1e-10) {
            found_negative = true;
        }
        // Eigenvector satisfies (s² m + s c + k) φ = 0.
        let s = [mode.eigenvalue[0], mode.eigenvalue[1]];
        let phi = mode.vector[0];
        // s² = (re²-im², 2 re im)
        let s2 = [s[0] * s[0] - s[1] * s[1], 2.0 * s[0] * s[1]];
        let residual = [s2[0] + 0.4 * s[0] + 4.0, s2[1] + 0.4 * s[1]];
        let value = [
            residual[0] * phi[0] - residual[1] * phi[1],
            residual[0] * phi[1] + residual[1] * phi[0],
        ];
        assert!(value[0].hypot(value[1]) < 1e-8);
    }
    assert!(found_positive && found_negative);
}

#[test]
fn undamped_modes_are_pure_imaginary() {
    // Two uncoupled oscillators ω = 1 and 3, plus a zero (rigid) mode.
    let k = vec![1.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 0.0];
    let m = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let modes = complex_eigen(&k, &m, &[0.0; 9], None, 3, 6, &EigenOptions::default()).unwrap();
    let mut frequencies: Vec<f64> = modes.iter().map(|mode| mode.eigenvalue[1].abs()).collect();
    frequencies.sort_by(|a, b| a.partial_cmp(b).unwrap());
    frequencies.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let expected = [0.0, 1.0, 3.0];
    assert_eq!(
        frequencies.len(),
        expected.len(),
        "frequencies {frequencies:?}"
    );
    for (found, want) in frequencies.iter().zip(expected) {
        assert!((found - want).abs() < 1e-9, "found {found}, want {want}");
    }
    // All real parts are zero.
    assert!(modes.iter().all(|mode| mode.eigenvalue[0].abs() < 1e-9));
}

#[test]
fn non_proportional_damping_produces_complex_modes() {
    // K = I, M = I, C non-proportional (but symmetric).
    let k = vec![4.0, 0.0, 0.0, 9.0];
    let m = vec![1.0, 0.0, 0.0, 1.0];
    let c = vec![0.6, 0.2, 0.2, 1.2];
    let modes = complex_eigen(&k, &m, &c, None, 2, 4, &EigenOptions::default()).unwrap();
    assert_eq!(modes.len(), 4);
    // Every eigenpair satisfies (s²M + sC + K)φ = 0.
    for mode in &modes {
        for i in 0..2 {
            let mut re = 0.0;
            let mut im = 0.0;
            let s = mode.eigenvalue;
            let s2 = [s[0] * s[0] - s[1] * s[1], 2.0 * s[0] * s[1]];
            for j in 0..2 {
                // (s² δ_ij + s C_ij + K_ij) φ_j
                let a = if i == j { 1.0 } else { 0.0 };
                let real = s2[0] * a + s[0] * c[i * 2 + j] + k[i * 2 + j];
                let imag = s2[1] * a + s[1] * c[i * 2 + j];
                re += real * mode.vector[j][0] - imag * mode.vector[j][1];
                im += real * mode.vector[j][1] + imag * mode.vector[j][0];
            }
            assert!(re.hypot(im) < 1e-8, "residual {re} + {im}i at dof {i}");
        }
    }
    // Two conjugate pairs: eigenvalues come in conjugate pairs.
    for mode in &modes {
        let conjugate = modes.iter().any(|other| {
            (other.eigenvalue[0] - mode.eigenvalue[0]).abs() < 1e-9
                && (other.eigenvalue[1] + mode.eigenvalue[1]).abs() < 1e-9
        });
        assert!(conjugate);
    }
}

#[test]
fn invalid_inputs_are_reported() {
    let k = vec![1.0];
    let m = vec![1.0];
    let c = vec![0.1];
    assert!(matches!(
        complex_eigen(&k, &m, &c, None, 0, 1, &EigenOptions::default()),
        Err(DynError::EmptySystem)
    ));
    assert!(matches!(
        complex_eigen(&k, &m, &c, None, 1, 3, &EigenOptions::default()),
        Err(DynError::TooManyModes { requested: 3, n: 2 })
    ));
    assert!(matches!(
        complex_eigen(
            &k,
            &m,
            &c,
            None,
            1,
            1,
            &EigenOptions {
                max_iter: 0,
                tol: 0.0
            }
        ),
        Err(DynError::InvalidTolerance { .. })
    ));
    assert!(matches!(
        complex_eigen(&[1.0], &m, &c, None, 2, 1, &EigenOptions::default()),
        Err(DynError::Dimension { matrix: "K", .. })
    ));
    assert!(matches!(
        complex_eigen(&[1.0], &[0.0], &c, None, 1, 1, &EigenOptions::default()),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    assert!(matches!(
        complex_eigen(
            &[1.0, 0.0, 0.0, 1.0],
            &[1.0, 1.0, 1.0, 1.0],
            &[0.0; 4],
            None,
            2,
            1,
            &EigenOptions::default()
        ),
        Err(DynError::NotPositiveDefinite { matrix: "M", .. })
    ));
    // Gyroscopic matrix with the wrong length.
    assert!(matches!(
        complex_eigen(
            &k,
            &m,
            &c,
            Some(&[1.0, 2.0]),
            1,
            1,
            &EigenOptions::default()
        ),
        Err(DynError::Dimension { matrix: "G", .. })
    ));
    // nev == 0 is allowed.
    assert!(
        complex_eigen(&k, &m, &c, None, 1, 0, &EigenOptions::default())
            .unwrap()
            .is_empty()
    );
}
