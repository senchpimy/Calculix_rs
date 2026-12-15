//! Small dense row-major matrix kernels.
//!
//! The crate deliberately keeps its own tiny dense linear-algebra layer: the
//! SPEC forbids pulling in an external algebra crate, and the routines are
//! only used on the reduced dense matrices handed over by the caller.  All
//! loops are written for clarity and cache locality, not for peak
//! performance.

use crate::DynError;

/// Dot product of two equally long slices (short slices are zero-padded).
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Matrix-vector product `y = A x` with `A` stored row-major as `n x n`.
pub(crate) fn mat_vec(a: &[f64], n: usize, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; n];
    for (i, yi) in y.iter_mut().enumerate() {
        let row = &a[i * n..(i + 1) * n];
        *yi = dot(row, x);
    }
    y
}

/// Dense matrix product `C = A B`, both `n x n` row-major.
pub(crate) fn mat_mul(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik == 0.0 {
                continue;
            }
            let brow = &b[k * n..(k + 1) * n];
            let crow = &mut c[i * n..(i + 1) * n];
            for (c_ij, b_kj) in crow.iter_mut().zip(brow) {
                *c_ij += aik * b_kj;
            }
        }
    }
    c
}

/// Dense product `C = A Bᵀ`, both `n x n` row-major.
pub(crate) fn mat_mul_transpose_right(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let arow = &a[i * n..(i + 1) * n];
            let brow = &b[j * n..(j + 1) * n];
            c[i * n + j] = dot(arow, brow);
        }
    }
    c
}

/// Validate that `a` is a finite, symmetric `n x n` row-major matrix.
///
/// The symmetry tolerance is relative to the largest absolute entry.  It only
/// catches truly asymmetric input (typos, transposed assembly); round-off
/// asymmetry is symmetrised by the eigensolver.
pub(crate) fn validate_square(matrix: &'static str, a: &[f64], n: usize) -> Result<(), DynError> {
    let expected = n.checked_mul(n).ok_or(DynError::Dimension {
        matrix,
        n,
        expected: usize::MAX,
        got: a.len(),
    })?;
    if a.len() != expected {
        return Err(DynError::Dimension {
            matrix,
            n,
            expected,
            got: a.len(),
        });
    }
    if let Some(index) = a.iter().position(|v| !v.is_finite()) {
        return Err(DynError::NonFinite { matrix, index });
    }
    let scale = a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let tol = scale * 1e-9;
    for i in 0..n {
        for j in 0..i {
            if (a[i * n + j] - a[j * n + i]).abs() > tol {
                return Err(DynError::NotSymmetric {
                    matrix,
                    row: i,
                    col: j,
                });
            }
        }
    }
    Ok(())
}

/// Validate that `a` is a finite `n x n` row-major matrix without requiring
/// symmetry.
///
/// Used for the damping and gyroscopic matrices, which are not symmetric in
/// general (the Coriolis matrix is antisymmetric).
pub(crate) fn validate_square_any(
    matrix: &'static str,
    a: &[f64],
    n: usize,
) -> Result<(), DynError> {
    let expected = n.checked_mul(n).ok_or(DynError::Dimension {
        matrix,
        n,
        expected: usize::MAX,
        got: a.len(),
    })?;
    if a.len() != expected {
        return Err(DynError::Dimension {
            matrix,
            n,
            expected,
            got: a.len(),
        });
    }
    if let Some(index) = a.iter().position(|v| !v.is_finite()) {
        return Err(DynError::NonFinite { matrix, index });
    }
    Ok(())
}

/// Validate the length and finiteness of a vector.
pub(crate) fn validate_vector(
    name: &'static str,
    v: &[f64],
    expected: usize,
) -> Result<(), DynError> {
    if v.len() != expected {
        return Err(DynError::Length {
            name,
            expected,
            got: v.len(),
        });
    }
    if let Some(index) = v.iter().position(|value| !value.is_finite()) {
        return Err(DynError::NonFiniteVector { name, index });
    }
    Ok(())
}

/// Cholesky factorisation `A = L Lᵀ` of a symmetric positive-definite matrix.
///
/// Returns the lower-triangular factor `L` in a full row-major array (the
/// upper triangle is left at zero).  A non-positive pivot is reported as
/// [`DynError::NotPositiveDefinite`].
pub(crate) fn cholesky(a: &[f64], n: usize, matrix: &'static str) -> Result<Vec<f64>, DynError> {
    let max_diag = (0..n).fold(0.0_f64, |m, i| m.max(a[i * n + i].abs()));
    let threshold = max_diag * 1e-13;
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut diag = a[j * n + j];
        for k in 0..j {
            diag -= l[j * n + k] * l[j * n + k];
        }
        if !diag.is_finite() || diag <= threshold {
            return Err(DynError::NotPositiveDefinite {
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

/// Inverse of a lower-triangular matrix from [`cholesky`].
pub(crate) fn invert_lower(l: &[f64], n: usize) -> Vec<f64> {
    let mut inv = vec![0.0; n * n];
    for j in 0..n {
        inv[j * n + j] = 1.0 / l[j * n + j];
        for i in (j + 1)..n {
            let mut sum = 0.0;
            for k in j..i {
                sum += l[i * n + k] * inv[k * n + j];
            }
            inv[i * n + j] = -sum / l[i * n + i];
        }
    }
    inv
}

/// Solve `L y = b` in place, overwriting `b` with `y`.
pub(crate) fn solve_lower(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value -= l[i * n + k] * b[k];
        }
        b[i] = value / l[i * n + i];
    }
}

/// Solve `Lᵀ x = b` in place, overwriting `b` with `x`.
pub(crate) fn solve_upper_transpose(l: &[f64], n: usize, b: &mut [f64]) {
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= l[k * n + i] * b[k];
        }
        b[i] = value / l[i * n + i];
    }
}

/// Solve `M x = b` in place from the Cholesky factor `L` of `M = L Lᵀ`.
pub(crate) fn solve_mass(l: &[f64], n: usize, b: &mut [f64]) {
    solve_lower(l, n, b);
    solve_upper_transpose(l, n, b);
}

/// Solve `M X = R` in place, where the columns of the `n x n` row-major
/// matrix `R` are the right-hand sides and `L` is the Cholesky factor of `M`.
pub(crate) fn solve_mass_columns(l: &[f64], n: usize, r: &mut [f64]) {
    for column in 0..n {
        let mut rhs: Vec<f64> = (0..n).map(|row| r[row * n + column]).collect();
        solve_mass(l, n, &mut rhs);
        for row in 0..n {
            r[row * n + column] = rhs[row];
        }
    }
}

/// LU factorisation with partial pivoting.
///
/// Returns `(lu, piv)` where `piv[k]` is the row swapped into position `k`.
/// A zero (or numerically zero) pivot is returned as `Err(dof)`.
pub(crate) fn lu_factor(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<usize>), usize> {
    let mut lu = a.to_vec();
    let mut piv = (0..n).collect::<Vec<_>>();
    let scale = lu.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let threshold = scale * 1e-14;
    if scale == 0.0 {
        return Err(0);
    }
    for k in 0..n {
        let mut pivot = k;
        let mut best = lu[k * n + k].abs();
        for i in (k + 1)..n {
            let candidate = lu[i * n + k].abs();
            if candidate > best {
                best = candidate;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= threshold {
            return Err(k);
        }
        if pivot != k {
            for j in 0..n {
                lu.swap(k * n + j, pivot * n + j);
            }
            piv.swap(k, pivot);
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
///
/// `piv[k]` is the original row index that ended up in row `k` after the
/// partial pivoting of [`lu_factor`], so the right-hand side is gathered as
/// `b[k] = b_orig[piv[k]]` before the triangular solves.  (Swapping
/// sequentially instead, `b.swap(k, piv[k])`, is wrong once a permutation
/// consists of more than one transposition: it undoes earlier swaps.)
pub(crate) fn lu_solve(lu: &[f64], piv: &[usize], n: usize, b: &mut [f64]) {
    let mut permuted = vec![0.0; n];
    for k in 0..n {
        permuted[k] = b[piv[k]];
    }
    b.copy_from_slice(&permuted);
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
