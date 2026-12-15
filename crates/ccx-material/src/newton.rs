//! Dense Newton-Raphson driver with partial pivoting.
//!
//! This is a numerical utility used by material-point iterations (and
//! available to callers that need a small dense nonlinear solve).  The
//! convergence test is relative to the initial residual:
//!
//! ```text
//! ||r_k||_inf <= tol * max(1, ||r_0||_inf)
//! ```
//!
//! The linear system `J dx = -r` is solved by Gaussian elimination with
//! partial pivoting.

use crate::error::MaterialError;

/// Options for [`newton_raphson`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOptions {
    /// Maximum number of iterations.
    pub max_iter: usize,
    /// Relative residual tolerance.
    pub tol: f64,
}

impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            max_iter: 50,
            tol: 1.0e-10,
        }
    }
}

/// Result of a converged [`newton_raphson`] call.
#[derive(Debug, Clone, PartialEq)]
pub struct NewtonResult {
    /// Solution vector.
    pub x: Vec<f64>,
    /// Number of iterations performed (zero if the initial guess converged).
    pub iterations: usize,
    /// Relative residual `||r||_inf / max(1, ||r_0||_inf)`.
    pub residual: f64,
}

/// Solve a nonlinear system `r(x) = 0` with a dense Newton iteration.
///
/// `eval(x)` must return the residual vector and the Jacobian in row-major
/// order (`J[i * n + j] = d r_i / d x_j`).
///
/// # Errors
/// * [`MaterialError::DimensionMismatch`] when the residual or Jacobian sizes
///   do not match `x0`;
/// * [`MaterialError::InvalidParameter`] for `max_iter == 0` or a non-positive
///   tolerance;
/// * [`MaterialError::NonFinite`] when `eval` returns non-finite values;
/// * [`MaterialError::SingularJacobian`] when a pivot vanishes;
/// * [`MaterialError::NotConverged`] when the iteration limit is reached.
pub fn newton_raphson<F>(
    x0: &[f64],
    opts: &NewtonOptions,
    mut eval: F,
) -> Result<NewtonResult, MaterialError>
where
    F: FnMut(&[f64]) -> Result<(Vec<f64>, Vec<f64>), MaterialError>,
{
    let n = x0.len();
    if n == 0 {
        return Err(MaterialError::DimensionMismatch {
            expected: 1,
            found: 0,
        });
    }
    if opts.max_iter == 0 {
        return Err(MaterialError::invalid(
            "max_iter",
            opts.max_iter as f64,
            "must be at least one",
        ));
    }
    if !opts.tol.is_finite() || opts.tol <= 0.0 {
        return Err(MaterialError::invalid(
            "tol",
            opts.tol,
            "must be finite and strictly positive",
        ));
    }

    let mut x = x0.to_vec();
    let (mut residual, mut jacobian) = eval(&x)?;
    check_sizes(n, &residual, &jacobian)?;
    check_finite(&residual, &jacobian)?;

    let norm0 = inf_norm(&residual);
    let scale = norm0.max(1.0);
    let mut relative = norm0 / scale;
    if relative <= opts.tol {
        return Ok(NewtonResult {
            x,
            iterations: 0,
            residual: relative,
        });
    }

    for iteration in 1..=opts.max_iter {
        let mut rhs = vec![0.0; n];
        for i in 0..n {
            rhs[i] = -residual[i];
        }
        let step = solve_dense(&jacobian, &rhs, n, iteration)?;

        for i in 0..n {
            x[i] += step[i];
        }

        let (r_new, j_new) = eval(&x)?;
        check_sizes(n, &r_new, &j_new)?;
        check_finite(&r_new, &j_new)?;

        residual = r_new;
        jacobian = j_new;
        relative = inf_norm(&residual) / scale;
        if relative <= opts.tol {
            return Ok(NewtonResult {
                x,
                iterations: iteration,
                residual: relative,
            });
        }
    }

    Err(MaterialError::NotConverged {
        iterations: opts.max_iter,
        residual: relative,
    })
}

fn check_sizes(n: usize, residual: &[f64], jacobian: &[f64]) -> Result<(), MaterialError> {
    if residual.len() != n {
        return Err(MaterialError::DimensionMismatch {
            expected: n,
            found: residual.len(),
        });
    }
    if jacobian.len() != n * n {
        return Err(MaterialError::DimensionMismatch {
            expected: n * n,
            found: jacobian.len(),
        });
    }
    Ok(())
}

fn check_finite(residual: &[f64], jacobian: &[f64]) -> Result<(), MaterialError> {
    if residual.iter().any(|v| !v.is_finite()) {
        return Err(MaterialError::NonFinite {
            context: "the residual",
        });
    }
    if jacobian.iter().any(|v| !v.is_finite()) {
        return Err(MaterialError::NonFinite {
            context: "the Jacobian",
        });
    }
    Ok(())
}

fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()))
}

/// Solve `A x = b` in place with Gaussian elimination and partial pivoting.
///
/// `a` is row-major `n x n`.
fn solve_dense(
    a: &[f64],
    b: &[f64],
    n: usize,
    iteration: usize,
) -> Result<Vec<f64>, MaterialError> {
    let mut m = a.to_vec();
    let mut rhs = b.to_vec();

    let scale = m.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()));
    let threshold = f64::EPSILON * 64.0 * scale.max(f64::MIN_POSITIVE);

    for col in 0..n {
        // Partial pivoting: largest absolute entry in the current column.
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
            return Err(MaterialError::SingularJacobian { iteration });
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

    // Back substitution.
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = rhs[row];
        for col in (row + 1)..n {
            sum -= m[row * n + col] * x[col];
        }
        x[row] = sum / m[row * n + row];
    }
    Ok(x)
}
