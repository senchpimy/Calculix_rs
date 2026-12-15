//! Small dense row-major matrix kernels.
//!
//! The crate keeps its own minimal dense linear-algebra layer: the SPEC
//! forbids pulling in an external algebra crate, and substructure matrices in
//! CalculiX are symmetric and typically small (the original superelement
//! format even limits a superelement to 256 nodes, `doc/CalculiX.tex`
//! §"Substructure (Superelement)").
//!
//! All matrices are `n x n` row-major `Vec<f64>`; general rectangular helpers
//! take explicit shapes.  This is a deliberate limitation: the algorithms are
//! `O(n^3)` in time and `O(n^2)` in memory, which is fine for the small
//! interface/internal partitions of a superelement but not for plant-size
//! models.  CalculiX itself works on the sparse skyline/LU representation
//! (`src/mafillsmmatrix.f`, `src/writesubmatrix.f`); the dense port is only a
//! numerical reference and a building block for future sparse work.

use crate::SubstructureError;

/// Dot product of two slices of equal length.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// `y = A x` for an `n x n` row-major `A`.
pub(crate) fn mat_vec(a: &[f64], n: usize, x: &[f64]) -> Vec<f64> {
    (0..n).map(|i| dot(&a[i * n..(i + 1) * n], x)).collect()
}

/// `C = A B` for `A` (`m x p`) and `B` (`p x q`), both row-major.
pub(crate) fn mat_mul(a: &[f64], m: usize, p: usize, b: &[f64], q: usize) -> Vec<f64> {
    let mut c = vec![0.0; m * q];
    for i in 0..m {
        for k in 0..p {
            let aik = a[i * p + k];
            if aik == 0.0 {
                continue;
            }
            let brow = &b[k * q..(k + 1) * q];
            let crow = &mut c[i * q..(i + 1) * q];
            for (c_ij, b_kj) in crow.iter_mut().zip(brow) {
                *c_ij += aik * b_kj;
            }
        }
    }
    c
}

/// `C = Aᵀ B` for `A` (`m x p`) and `B` (`m x q`), both row-major.
pub(crate) fn mat_tmul(a: &[f64], m: usize, p: usize, b: &[f64], q: usize) -> Vec<f64> {
    let mut c = vec![0.0; p * q];
    for i in 0..m {
        let arow = &a[i * p..(i + 1) * p];
        let brow = &b[i * q..(i + 1) * q];
        for r in 0..p {
            let air = arow[r];
            if air == 0.0 {
                continue;
            }
            for s in 0..q {
                c[r * q + s] += air * brow[s];
            }
        }
    }
    c
}

/// Dense projection `Tᵀ A T`, where `A` is `n x n` and `T` is `n x nr`.
///
/// This is the single place where the reduced matrices of both reduction
/// methods are formed; it is the direct transcription of the Galerkin
/// statement `K_r = Tᵀ K T`, `M_r = Tᵀ M T` (see [`crate::guyan`]).
pub(crate) fn project(a: &[f64], n: usize, t: &[f64], nr: usize) -> Vec<f64> {
    let at = mat_mul(a, n, n, t, nr);
    mat_tmul(t, n, nr, &at, nr)
}

/// Symmetrise an `n x n` matrix in place by averaging `(i,j)` and `(j,i)`.
///
/// `Tᵀ A T` is symmetric in exact arithmetic; the averaging removes the
/// round-off asymmetry of the two matrix products so that downstream
/// eigen-solvers and [`crate::check_orthogonality`] see an exactly symmetric
/// matrix.
pub(crate) fn symmetrize(a: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let average = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = average;
            a[j * n + i] = average;
        }
    }
}

/// Validate that `a` is a finite, symmetric `n x n` row-major matrix.
///
/// The symmetry tolerance is relative to the largest absolute entry, exactly
/// like `ccx-dynamics::dense::validate_square`.  CalculiX only ever assembles
/// symmetric stiffness/mass matrices (`src/mafillsmmatrix.f`,
/// `src/mafillsm.f`), so an asymmetric input is a caller error.
pub(crate) fn validate_symmetric(
    matrix: &'static str,
    a: &[f64],
    n: usize,
) -> Result<(), SubstructureError> {
    let expected = n
        .checked_mul(n)
        .ok_or(SubstructureError::DimensionMismatch {
            name: matrix,
            expected: usize::MAX,
            got: a.len(),
        })?;
    if a.len() != expected {
        return Err(SubstructureError::DimensionMismatch {
            name: matrix,
            expected,
            got: a.len(),
        });
    }
    if let Some(index) = a.iter().position(|v| !v.is_finite()) {
        return Err(SubstructureError::NonFinite { matrix, index });
    }
    let scale = a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let tolerance = scale * 1e-9;
    for i in 0..n {
        for j in 0..i {
            if (a[i * n + j] - a[j * n + i]).abs() > tolerance {
                return Err(SubstructureError::NotSymmetric {
                    matrix,
                    row: i,
                    col: j,
                });
            }
        }
    }
    Ok(())
}

/// Cholesky factorisation `A = L Lᵀ` of a symmetric positive-definite matrix.
///
/// Returns the lower-triangular factor in a full row-major array; the upper
/// triangle stays zero.  A non-positive pivot is reported as
/// [`SubstructureError::NotPositiveDefinite`].  Required for the
/// mass-normalised internal modes (`M_ii = L Lᵀ`, see [`crate::eigen`]).
pub(crate) fn cholesky(
    a: &[f64],
    n: usize,
    matrix: &'static str,
) -> Result<Vec<f64>, SubstructureError> {
    let max_diag = (0..n).fold(0.0_f64, |m, i| m.max(a[i * n + i].abs()));
    let threshold = max_diag * 1e-13;
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut diag = a[j * n + j];
        for k in 0..j {
            diag -= l[j * n + k] * l[j * n + k];
        }
        if !diag.is_finite() || diag <= threshold {
            return Err(SubstructureError::NotPositiveDefinite {
                matrix,
                dof: j,
                pivot: diag,
            });
        }
        let pivot = diag.sqrt();
        l[j * n + j] = pivot;
        for i in (j + 1)..n {
            let mut value = a[i * n + j];
            for k in 0..j {
                value -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = value / pivot;
        }
    }
    Ok(l)
}

/// Solve `L X = RHS` for a lower-triangular `L` (`n x n`) and a general
/// `n x n` right-hand side, both row-major.
///
/// The row-wise forward substitution is cache friendly and costs `n³/2`
/// operations.  It replaces forming `L⁻¹` explicitly when reducing the
/// generalised eigenproblem to standard form (`L⁻¹ K L⁻ᵀ`, see
/// [`crate::eigen`]).
pub(crate) fn solve_lower_rows(l: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
    let mut x = vec![0.0; n * n];
    for i in 0..n {
        let inv = 1.0 / l[i * n + i];
        for j in 0..n {
            let mut value = rhs[i * n + j];
            for k in 0..i {
                value -= l[i * n + k] * x[k * n + j];
            }
            x[i * n + j] = value * inv;
        }
    }
    x
}

/// Solve `X Lᵀ = RHS` for a lower-triangular `L`, both row-major.
///
/// This is the right multiplication by `L⁻ᵀ` without forming the inverse; it
/// costs `n³/2` operations and is the second half of the `L⁻¹ K L⁻ᵀ`
/// reduction.
pub(crate) fn solve_right_lower_transpose(l: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
    let mut x = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut value = rhs[i * n + j];
            for k in 0..j {
                value -= x[i * n + k] * l[j * n + k];
            }
            x[i * n + j] = value / l[j * n + j];
        }
    }
    x
}

/// Solve `Lᵀ x = b` in place.
pub(crate) fn solve_upper_transpose(l: &[f64], n: usize, b: &mut [f64]) {
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= l[k * n + i] * b[k];
        }
        b[i] = value / l[i * n + i];
    }
}

/// LU factorisation with scaled partial pivoting.
///
/// Returns `(lu, piv)` where `piv[k]` is the row swapped into position `k`
/// at elimination step `k` (identity when no swap was needed).  A pivot that
/// is negligible relative to its row scale is returned as `Err(dof)`.  Used
/// to solve `K_ii Ψ = -K_ib` for the static condensation; unlike Cholesky it
/// does not require positive definiteness, so a general (possibly indefinite)
/// superelement stiffness is accepted as long as `K_ii` is invertible.
pub(crate) fn lu_factor(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<usize>), usize> {
    let mut lu = a.to_vec();
    let mut piv = (0..n).collect::<Vec<_>>();
    // Row equilibration for *scaled* partial pivoting: choose the pivot with
    // the largest |entry|/max|row| ratio.  This keeps the choice independent
    // of the physical units of the row (translational vs rotational dofs, or
    // a user-scaled superelement), unlike plain absolute pivoting.
    let mut row_scale = vec![0.0_f64; n];
    for (i, scale) in row_scale.iter_mut().enumerate() {
        *scale = lu[i * n..(i + 1) * n]
            .iter()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
    }
    if row_scale.iter().all(|&s| s == 0.0) {
        return Err(0);
    }
    for k in 0..n {
        let mut pivot = usize::MAX;
        let mut best = -1.0_f64;
        for i in k..n {
            if row_scale[i] == 0.0 {
                continue;
            }
            let ratio = lu[i * n + k].abs() / row_scale[i];
            if ratio > best {
                best = ratio;
                pivot = i;
            }
        }
        if pivot == usize::MAX || !best.is_finite() || best <= 1e-14 {
            return Err(k);
        }
        if pivot != k {
            for j in 0..n {
                lu.swap(k * n + j, pivot * n + j);
            }
            row_scale.swap(k, pivot);
            // Record the *current* row position swapped into `k`.  Applying
            // these swaps to the right-hand side in the same order (see
            // [`lu_solve`]) reproduces the row permutation.  Keeping the
            // accumulated permutation in `piv` instead (the previous
            // `piv.swap(k, pivot)`) and replaying it as swaps composes the
            // permutation with its inverse whenever two pivots cross, which
            // silently returned a wrong back-substitution for larger
            // matrices.
            piv[k] = pivot;
        }
        let diagonal = lu[k * n + k];
        for i in (k + 1)..n {
            let factor = lu[i * n + k] / diagonal;
            lu[i * n + k] = factor;
            if factor == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                lu[i * n + j] -= factor * lu[k * n + j];
            }
        }
    }
    Ok((lu, piv))
}

/// Solve `A x = b` using the factors from [`lu_factor`].
pub(crate) fn lu_solve(lu: &[f64], piv: &[usize], n: usize, b: &mut [f64]) {
    for (k, &pivot) in piv.iter().enumerate().take(n) {
        if pivot != k {
            b.swap(k, pivot);
        }
    }
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value -= lu[i * n + k] * b[k];
        }
        b[i] = value;
    }
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= lu[i * n + k] * b[k];
        }
        b[i] = value / lu[i * n + i];
    }
}

/// Extract the `rows x cols` submatrix of an `n x n` row-major matrix.
pub(crate) fn gather(a: &[f64], n: usize, rows: &[usize], cols: &[usize]) -> Vec<f64> {
    let mut sub = vec![0.0; rows.len() * cols.len()];
    for (r, &row) in rows.iter().enumerate() {
        for (c, &col) in cols.iter().enumerate() {
            sub[r * cols.len() + c] = a[row * n + col];
        }
    }
    sub
}

/// Extract one column of a row-major `n x cols` matrix.
pub(crate) fn column(a: &[f64], n: usize, cols: usize, col: usize) -> Vec<f64> {
    (0..n).map(|row| a[row * cols + col]).collect()
}
