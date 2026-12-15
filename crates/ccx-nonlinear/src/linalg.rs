//! Small dense linear-algebra helpers.
//!
//! The crate deliberately does not depend on a linear-algebra library: the
//! reference implementation solves its global system with SPOOLES/PARDISO,
//! neither of which is available here.  A dense Gaussian elimination with
//! partial pivoting is exact enough for the small systems handled by this
//! driver and keeps the crate dependency-free.

use crate::error::NlError;

/// Euclidean dot product.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Infinity norm `max_i |v_i|` (the norm used by CalculiX for `ram`, `cam`
/// and `uam`).
pub(crate) fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()))
}

/// Euclidean norm, used for the arc-length constraint.
pub(crate) fn euclidean_norm(v: &[f64]) -> f64 {
    dot(v, v).sqrt()
}

/// Solve `a x = b` for a row-major `n x n` matrix `a`.
///
/// Gaussian elimination with partial pivoting.  A pivot is declared singular
/// when its magnitude is below `64 * f64::EPSILON` times the largest entry of
/// the original matrix; the same threshold is used by
/// `ccx-material`'s dense Newton solver.
///
/// # Errors
/// [`NlError::SingularJacobian`] when a pivot vanishes, and
/// [`NlError::DimensionMismatch`] when `a` is not `n * n` or `b` is not `n`.
pub(crate) fn solve_dense(
    a: &[f64],
    b: &[f64],
    n: usize,
    iteration: usize,
) -> Result<Vec<f64>, NlError> {
    if a.len() != n * n {
        return Err(NlError::DimensionMismatch {
            context: "the tangent matrix",
            expected: n * n,
            found: a.len(),
        });
    }
    if b.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the right-hand side",
            expected: n,
            found: b.len(),
        });
    }

    let mut m = a.to_vec();
    let mut rhs = b.to_vec();
    let scale = m.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()));
    if !scale.is_finite() {
        return Err(NlError::NonFinite {
            context: "the tangent matrix",
        });
    }
    let threshold = 64.0 * f64::EPSILON * scale.max(f64::MIN_POSITIVE);

    for col in 0..n {
        let mut pivot = col;
        let mut pivot_value = m[col * n + col].abs();
        for row in (col + 1)..n {
            let value = m[row * n + col].abs();
            if value > pivot_value {
                pivot = row;
                pivot_value = value;
            }
        }
        if !pivot_value.is_finite() || pivot_value <= threshold {
            return Err(NlError::SingularJacobian { iteration });
        }
        if pivot != col {
            for k in 0..n {
                m.swap(col * n + k, pivot * n + k);
            }
            rhs.swap(col, pivot);
        }

        let diagonal = m[col * n + col];
        for row in (col + 1)..n {
            let factor = m[row * n + col] / diagonal;
            if factor == 0.0 {
                continue;
            }
            m[row * n + col] = 0.0;
            for k in (col + 1)..n {
                m[row * n + k] -= factor * m[col * n + k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }

    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = rhs[row];
        for col in (row + 1)..n {
            sum -= m[row * n + col] * x[col];
        }
        let diagonal = m[row * n + row];
        if diagonal == 0.0 || !diagonal.is_finite() {
            return Err(NlError::SingularJacobian { iteration });
        }
        x[row] = sum / diagonal;
    }
    Ok(x)
}
