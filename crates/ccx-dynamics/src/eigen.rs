//! Generalized symmetric eigenvalue problem `K φ = λ M φ`.
//!
//! This follows the solution strategy described in `doc/CalculiX.tex`
//! (frequency analysis) and implemented in `src/arpack.c`:
//!
//! * the modes are normalised with respect to the mass matrix, i.e. the
//!   generalized mass `φᵀ M φ` is one (`doc/CalculiX.tex`: "All output of the
//!   eigenmodes is normalized by means of the mass matrix, i.e. the
//!   generalized mass is one");
//! * the eigenvalue is the square of the angular eigenfrequency, and the
//!   reported frequency is `sqrt(λ) / (2π)` cycles per unit time, exactly as
//!   `src/arpack.c` computes `freq=sqrt(d[j])/6.283185308`.
//!
//! CalculiX itself solves the inverse problem with ARPACK (`src/arpack.c`,
//! `src/arpackbu.c`, `src/arpackcs.c`).  For the dense matrices handled by
//! this crate the SPEC explicitly allows a simpler direct route:
//! Cholesky of `M`, reduction to the standard symmetric problem
//! `L⁻¹ K L⁻ᵀ y = λ y`, and a cyclic Jacobi iteration with deflation.

use crate::DynError;
use crate::dense::{
    cholesky, dot, invert_lower, mat_mul, mat_mul_transpose_right, mat_vec, solve_upper_transpose,
    validate_square,
};

/// Tuning knobs for [`generalized_eigen`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EigenOptions {
    /// Maximum number of Jacobi sweeps.  Default: 1000.
    pub max_iter: usize,
    /// Relative convergence tolerance on the off-diagonal entries of the
    /// reduced matrix.  Default: 1e-10.
    pub tol: f64,
}

impl Default for EigenOptions {
    fn default() -> Self {
        Self {
            max_iter: 1000,
            tol: 1e-10,
        }
    }
}

/// One vibration mode.
#[derive(Debug, Clone, PartialEq)]
pub struct Mode {
    /// Eigenvalue `λ = ω²` of `K φ = λ M φ`.
    pub eigenvalue: f64,
    /// Natural frequency in cycles per unit time, `sqrt(λ) / (2π)`.
    pub frequency_hz: f64,
    /// Mass-normalised eigenvector (`φᵀ M φ = 1`), length `n`.
    pub vector: Vec<f64>,
}

/// Solve the generalized symmetric eigenproblem `K φ = λ M φ`.
///
/// `k` and `m` are `n x n` symmetric row-major matrices.  `m` must be
/// positive definite (a Cholesky factorisation is used); `k` must be
/// positive semi-definite.  A singular `k` is allowed and yields zero
/// eigenvalues (rigid-body modes).  The returned modes are sorted by
/// ascending eigenvalue, and at most `nev` are returned (all `n` when
/// `nev >= n`).
///
/// # Errors
///
/// * mismatched array lengths or non-finite values ([`DynError::Dimension`],
///   [`DynError::NonFinite`]);
/// * genuinely asymmetric `k`/`m` ([`DynError::NotSymmetric`]);
/// * `m` not positive definite ([`DynError::NotPositiveDefinite`]);
/// * `nev > n` ([`DynError::TooManyModes`]), `n == 0`
///   ([`DynError::EmptySystem`]);
/// * a significantly negative eigenvalue, i.e. an indefinite `k`
///   ([`DynError::IndefiniteStiffness`]);
/// * Jacobi not converging within `opts.max_iter` sweeps
///   ([`DynError::EigenNotConverged`]).
pub fn generalized_eigen(
    k: &[f64],
    m: &[f64],
    n: usize,
    nev: usize,
    opts: &EigenOptions,
) -> Result<Vec<Mode>, DynError> {
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    if !opts.tol.is_finite() || opts.tol <= 0.0 {
        return Err(DynError::InvalidTolerance { tol: opts.tol });
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;
    if nev > n {
        return Err(DynError::TooManyModes { requested: nev, n });
    }
    if nev == 0 {
        return Ok(Vec::new());
    }

    // M = L Lᵀ; transform to the standard problem A = L⁻¹ K L⁻ᵀ.
    let l = cholesky(m, n, "M")?;
    let linv = invert_lower(&l, n);
    let mut a = mat_mul_transpose_right(&mat_mul(&linv, k, n), &linv, n);
    // Remove the round-off asymmetry of the two matrix products.
    for i in 0..n {
        for j in 0..i {
            let average = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = average;
            a[j * n + i] = average;
        }
    }

    let (eigenvalues, eigenvectors, residual) = jacobi(&mut a, n, opts)?;

    // Sort ascending; `sort_by` is stable, so degenerate eigenvalues keep a
    // deterministic order.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        eigenvalues[i]
            .partial_cmp(&eigenvalues[j])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let scale = eigenvalues
        .iter()
        .fold(0.0_f64, |acc, &v| acc.max(v.abs()))
        .max(1.0);
    let negative_tolerance = opts.tol * scale;
    let mut modes = Vec::with_capacity(nev);
    for &column in order.iter().take(nev) {
        let mut eigenvalue = eigenvalues[column];
        if !eigenvalue.is_finite() {
            return Err(DynError::EigenNotConverged {
                sweeps: opts.max_iter,
                residual,
            });
        }
        if eigenvalue < -negative_tolerance {
            return Err(DynError::IndefiniteStiffness { eigenvalue });
        }
        if eigenvalue < 0.0 {
            eigenvalue = 0.0;
        }

        // Back-transform y to φ: φ = L⁻ᵀ y.
        let mut vector: Vec<f64> = (0..n).map(|i| eigenvectors[i * n + column]).collect();
        solve_upper_transpose(&l, n, &mut vector);

        // Mass-normalise: φᵀ M φ = 1 (CalculiX convention).
        let mass = dot(&vector, &mat_vec(m, n, &vector));
        if !mass.is_finite() || mass <= 0.0 {
            return Err(DynError::NotPositiveDefinite {
                matrix: "M",
                dof: column,
                pivot: mass,
            });
        }
        let factor = 1.0 / mass.sqrt();
        for value in &mut vector {
            *value *= factor;
        }
        // Deterministic sign: largest component positive.  CalculiX leaves the
        // sign free; fixing it makes output reproducible.
        let largest = vector
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                a.abs()
                    .partial_cmp(&b.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|(index, _)| index)
            .unwrap_or(0);
        if vector[largest] < 0.0 {
            for value in &mut vector {
                *value = -*value;
            }
        }

        modes.push(Mode {
            eigenvalue,
            frequency_hz: eigenvalue.sqrt() / std::f64::consts::TAU,
            vector,
        });
    }
    Ok(modes)
}

/// Cyclic Jacobi iteration on a symmetric `n x n` matrix.
///
/// Returns the eigenvalues (diagonal), the eigenvector matrix with the
/// eigenvectors in its columns (row-major), and the final largest
/// off-diagonal magnitude.  Each outer iteration is one cyclic sweep over all
/// `p < q`.  The rotation zeroes the selected entry; other off-diagonals are
/// updated in the same sweep, so the sweep is repeated until they are all
/// below the tolerance.  Requiring the tolerance on two consecutive sweeps
/// lets the quadratic Jacobi convergence polish the eigenvectors as well.
fn jacobi(
    a: &mut [f64],
    n: usize,
    opts: &EigenOptions,
) -> Result<(Vec<f64>, Vec<f64>, f64), DynError> {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let scale = a.iter().fold(0.0_f64, |acc, &value| acc.max(value.abs()));
    let threshold = scale * opts.tol;

    let off_diagonal = |a: &[f64]| {
        let mut worst = 0.0_f64;
        for i in 0..n {
            for j in (i + 1)..n {
                worst = worst.max(a[i * n + j].abs());
            }
        }
        worst
    };

    let mut residual = off_diagonal(a);
    let mut sweeps = 0;
    let mut stable = 0;
    while sweeps < opts.max_iter {
        if residual <= threshold {
            // Require the criterion twice: the sweep that reaches it also
            // drives the off-diagonals far below the threshold (quadratic
            // convergence), which materially improves the eigenvectors.
            stable += 1;
            if stable >= 2 {
                break;
            }
        } else {
            stable = 0;
        }
        for p in 0..n.saturating_sub(1) {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (1.0 + theta * theta).sqrt())
                } else {
                    -1.0 / (-theta + (1.0 + theta * theta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    let new_p = c * akp - s * akq;
                    let new_q = s * akp + c * akq;
                    a[k * n + p] = new_p;
                    a[p * n + k] = new_p;
                    a[k * n + q] = new_q;
                    a[q * n + k] = new_q;
                }
                a[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                a[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
        sweeps += 1;
        residual = off_diagonal(a);
    }

    if residual > threshold {
        return Err(DynError::EigenNotConverged { sweeps, residual });
    }
    let eigenvalues = (0..n).map(|i| a[i * n + i]).collect();
    Ok((eigenvalues, v, residual))
}
