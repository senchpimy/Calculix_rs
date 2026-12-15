//! Fixed-interface eigenproblem for the Craig-Bampton reduction.
//!
//! Craig-Bampton needs the eigenvectors of the *constrained* (internal)
//! problem
//!
//! ```text
//! K_ii Φ = M_ii Φ Λ
//! ```
//!
//! with the interface degrees of freedom held fixed.  The modes are
//! normalised with respect to the mass matrix, `Φᵀ M_ii Φ = I`, which is
//! CalculiX's eigenmode convention: `doc/CalculiX.tex` (frequency analysis)
//! states "All output of the eigenmodes is normalized by means of the mass
//! matrix, i.e. the generalized mass is one", and `src/arpack.c` computes the
//! frequency as `sqrt(λ)/(2π)`.
//!
//! CalculiX solves the global problem with ARPACK (`src/arpack.c`); the
//! substructure matrices handled here are small and dense, so the SPEC allows
//! a direct dense route: Cholesky of `M_ii`, reduction to the standard
//! symmetric problem `L⁻¹ K_ii L⁻ᵀ y = λ y` by two triangular solves, cyclic
//! Jacobi, and back-transformation.  This mirrors
//! `ccx-dynamics::eigen::generalized_eigen` and keeps the mass normalisation
//! and deterministic sign convention of that module.
//!
//! The reduction uses `O(n³)` work (two `n³/2` triangular solves) instead of
//! materialising `L⁻¹` and performing two dense products (`~7n³/3`), which is
//! the dominant saving for a few hundred internal dofs.
//!
//! Limitation: all `n` eigenpairs are computed even when only the lowest
//! `modes` are requested (`O(n³)` with the cyclic Jacobi constant), which is
//! acceptable for superelement partitions up to a few hundred dofs but not
//! for large internal meshes; a shift-invert/subspace iteration would be the
//! next step if Craig-Bampton is used at plant scale.

use crate::SubstructureError;
use crate::dense::{
    cholesky, dot, mat_vec, solve_lower_rows, solve_right_lower_transpose, solve_upper_transpose,
};

/// One mass-normalised fixed-interface mode.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct InternalMode {
    /// Eigenvalue `λ = ω²` of `K_ii φ = λ M_ii φ`.
    pub eigenvalue: f64,
    /// Eigenvector with `φᵀ M_ii φ = 1`, length `n`.
    pub vector: Vec<f64>,
}

/// Maximum number of Jacobi sweeps.
const MAX_SWEEPS: usize = 1000;
/// Relative convergence tolerance on the off-diagonal entries.
const JACOBI_TOL: f64 = 1e-12;

/// Solve `K φ = λ M φ` for the lowest `nev` eigenpairs.
///
/// `k` and `m` are `n x n` symmetric row-major matrices; `m` must be positive
/// definite.  Eigenvalues are clamped at zero when they are negative only by
/// round-off; a significantly negative eigenvalue is reported as
/// [`SubstructureError::IndefiniteStiffness`].  The result is sorted by
/// ascending eigenvalue and is deterministic (including the eigenvector
/// sign).
pub(crate) fn generalized_eigen(
    k: &[f64],
    m: &[f64],
    n: usize,
    nev: usize,
) -> Result<Vec<InternalMode>, SubstructureError> {
    if n == 0 {
        return Ok(Vec::new());
    }
    if nev > n {
        return Err(SubstructureError::TooManyModes {
            requested: nev,
            available: n,
        });
    }
    if nev == 0 {
        return Ok(Vec::new());
    }

    // M = L Lᵀ, then A = L⁻¹ K L⁻ᵀ is symmetric.  Two triangular solves
    // replace an explicit `L⁻¹` and two dense products: same `O(n³)` result,
    // roughly a third of the work and one fewer `n x n` temporary.
    let l = cholesky(m, n, "M_ii")?;
    let kl = solve_lower_rows(&l, n, k);
    let mut a = solve_right_lower_transpose(&l, n, &kl);
    crate::dense::symmetrize(&mut a, n);

    let (eigenvalues, eigenvectors, residual) = jacobi(&mut a, n)?;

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
    let negative_tolerance = JACOBI_TOL * scale;

    let mut modes = Vec::with_capacity(nev);
    for &column in order.iter().take(nev) {
        let mut eigenvalue = eigenvalues[column];
        if !eigenvalue.is_finite() {
            return Err(SubstructureError::EigenNotConverged {
                sweeps: MAX_SWEEPS,
                residual,
            });
        }
        if eigenvalue < -negative_tolerance {
            return Err(SubstructureError::IndefiniteStiffness { eigenvalue });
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
            return Err(SubstructureError::NotPositiveDefinite {
                matrix: "M_ii",
                dof: column,
                pivot: mass,
            });
        }
        let factor = 1.0 / mass.sqrt();
        for value in &mut vector {
            *value *= factor;
        }
        // Deterministic sign: first largest-magnitude component positive.
        let mut largest = 0;
        for (index, value) in vector.iter().enumerate() {
            if value.abs() > vector[largest].abs() {
                largest = index;
            }
        }
        if vector[largest] < 0.0 {
            for value in &mut vector {
                *value = -*value;
            }
        }

        modes.push(InternalMode { eigenvalue, vector });
    }
    Ok(modes)
}

/// Cyclic Jacobi iteration on a symmetric `n x n` matrix.
///
/// Returns the eigenvalues (diagonal), the eigenvector matrix with the
/// eigenvectors in its columns (row-major), and the final largest
/// off-diagonal magnitude.
fn jacobi(a: &mut [f64], n: usize) -> Result<(Vec<f64>, Vec<f64>, f64), SubstructureError> {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let scale = a.iter().fold(0.0_f64, |acc, &value| acc.max(value.abs()));
    let threshold = scale * JACOBI_TOL;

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
    while sweeps < MAX_SWEEPS {
        if residual <= threshold {
            // Two consecutive satisfied sweeps let the quadratic convergence
            // polish the eigenvectors as well.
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
        return Err(SubstructureError::EigenNotConverged { sweeps, residual });
    }
    let eigenvalues = (0..n).map(|i| a[i * n + i]).collect();
    Ok((eigenvalues, v, residual))
}
