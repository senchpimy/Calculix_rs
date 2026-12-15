//! Linear solvers for the reduced symmetric positive definite system.
//!
//! Small systems use a dense Cholesky factorisation; large ones a
//! Jacobi-preconditioned conjugate gradient method.  Both report
//! [`SolveError::Singular`] instead of silently returning garbage when a
//! pivot is non-positive or the iteration breaks down.

use crate::SolveError;
use crate::sparse::Preconditioner;

/// Maximum number of conjugate-gradient iterations.
pub const CG_MAX_ITERATIONS: usize = 200_000;

/// Solve `A x = b` with a dense Cholesky factorisation.
///
/// `a` is the row-major `n x n` matrix and is overwritten by its factor.  `b`
/// is overwritten with the solution.
pub fn solve_dense(a: &mut [f64], n: usize, b: &mut [f64]) -> Result<(), SolveError> {
    if n == 0 {
        return Ok(());
    }
    if a.len() < n * n || b.len() < n {
        return Err(SolveError::Singular { dof: 0 });
    }
    let scale = (0..n).map(|i| a[i * n + i].abs()).fold(0.0_f64, f64::max);
    if scale <= 0.0 || !scale.is_finite() {
        return Err(SolveError::Singular { dof: 0 });
    }
    let threshold = scale * 1e-14;
    for j in 0..n {
        let mut diag = a[j * n + j];
        for k in 0..j {
            diag -= a[j * n + k] * a[j * n + k];
        }
        if !diag.is_finite() || diag <= threshold {
            return Err(SolveError::Singular { dof: j });
        }
        let pivot = diag.sqrt();
        a[j * n + j] = pivot;
        for i in (j + 1)..n {
            let mut value = a[i * n + j];
            for k in 0..j {
                value -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = value / pivot;
        }
    }
    // Forward substitution: L y = b.
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value -= a[i * n + k] * b[k];
        }
        b[i] = value / a[i * n + i];
    }
    // Back substitution: L^T x = y.
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= a[k * n + i] * b[k];
        }
        b[i] = value / a[i * n + i];
    }
    Ok(())
}

/// Convergence diagnostics of the iterative solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CgStats {
    /// Number of conjugate-gradient iterations performed.
    pub iterations: usize,
    /// Final relative residual `||b - A x||₂ / ||b||₂`.
    pub residual: f64,
}

/// Solution and diagnostics returned by [`solve_cg_with_stats`].
#[derive(Debug, Clone, PartialEq)]
pub struct CgResult {
    /// Solution vector.
    pub solution: Vec<f64>,
    /// Iteration count and final relative residual.
    pub stats: CgStats,
}

/// Solve `A x = b` with Jacobi-preconditioned conjugate gradients.
///
/// `matvec` computes the product `A * v`; `diag` is the (positive)
/// preconditioner diagonal.  The relative residual is driven below `tolerance`.
pub fn solve_cg<F>(
    matvec: F,
    diag: &[f64],
    b: &[f64],
    tolerance: f64,
) -> Result<Vec<f64>, SolveError>
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    Ok(solve_cg_with_stats(matvec, diag, b, tolerance)?.solution)
}

/// Iterative solve with an observable iteration count and final residual.
///
/// This is the additive API behind [`solve_cg`]: the convergence diagnostics
/// let callers (and `ccx-bench`) tune the tolerance and preconditioner without
/// recomputing the residual independently.
pub fn solve_cg_with_stats<F>(
    matvec: F,
    diag: &[f64],
    b: &[f64],
    tolerance: f64,
) -> Result<CgResult, SolveError>
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    solve_cg_with_stats_limit(matvec, diag, b, tolerance, CG_MAX_ITERATIONS)
}

/// Iterative solve with a caller-supplied iteration cap.
///
/// Used by the linear driver to attempt Jacobi-CG on large three-dimensional
/// systems with a bounded budget and fall back to the sparse direct factor
/// when convergence is too slow.
pub fn solve_cg_with_stats_limit<F>(
    matvec: F,
    diag: &[f64],
    b: &[f64],
    tolerance: f64,
    max_iterations: usize,
) -> Result<CgResult, SolveError>
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    let n = b.len();
    if n == 0 {
        return Ok(CgResult {
            solution: Vec::new(),
            stats: CgStats {
                iterations: 0,
                residual: 0.0,
            },
        });
    }
    if diag.len() != n {
        return Err(SolveError::Singular { dof: 0 });
    }
    let bnorm = dot(b, b).sqrt();
    let mut x = vec![0.0; n];
    if bnorm == 0.0 {
        return Ok(CgResult {
            solution: x,
            stats: CgStats {
                iterations: 0,
                residual: 0.0,
            },
        });
    }
    let target = tolerance.max(0.0) * bnorm;
    let ax = matvec(&x);
    let mut r: Vec<f64> = b.iter().zip(&ax).map(|(bi, ai)| bi - ai).collect();
    let initial = norm(&r);
    if initial <= target {
        return Ok(CgResult {
            solution: x,
            stats: CgStats {
                iterations: 0,
                residual: initial / bnorm,
            },
        });
    }
    let mut z = precondition(&r, diag);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    for iteration in 0..max_iterations.max(1) {
        let ap = matvec(&p);
        let pap = dot(&p, &ap);
        if !pap.is_finite() || pap <= 0.0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let alpha = rz / pap;
        if !alpha.is_finite() {
            return Err(SolveError::Singular { dof: 0 });
        }
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let residual = norm(&r);
        if residual <= target {
            return Ok(CgResult {
                solution: x,
                stats: CgStats {
                    iterations: iteration + 1,
                    residual: residual / bnorm,
                },
            });
        }
        z = precondition(&r, diag);
        let rz_new = dot(&r, &z);
        if !rz_new.is_finite() || rz_new <= 0.0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let beta = rz_new / rz;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    let residual = norm(&r) / bnorm;
    Err(SolveError::NotConverged {
        iterations: max_iterations.max(1),
        residual,
    })
}

/// CG on a symmetric lower-triangle matrix storage.
pub fn solve_cg_lower_limit(
    matrix: &crate::sparse::LowerSymmetric,
    precond: Option<&dyn Preconditioner>,
    diag: &[f64],
    b: &[f64],
    tolerance: f64,
    max_iterations: usize,
) -> Result<CgResult, SolveError> {
    let n = b.len();
    if n == 0 {
        return Ok(CgResult {
            solution: Vec::new(),
            stats: CgStats { iterations: 0, residual: 0.0 },
        });
    }
    if precond.is_none() && diag.len() != n {
        return Err(SolveError::Singular { dof: 0 });
    }
    let bnorm = dot(b, b).sqrt();
    let mut x = vec![0.0; n];
    if bnorm == 0.0 || !bnorm.is_finite() {
        return Ok(CgResult {
            solution: x,
            stats: CgStats { iterations: 0, residual: 0.0 },
        });
    }
    let target = tolerance.max(0.0) * bnorm;
    let mut r = b.to_vec();
    let mut z = vec![0.0; n];
    if let Some(precond) = precond {
        precond.apply_into(&r, &mut z);
    } else {
        for i in 0..n {
            let d = diag[i];
            z[i] = if d > 0.0 && d.is_finite() { r[i] / d } else { r[i] };
        }
    }
    let mut p = z.clone();
    let mut ap = vec![0.0; n];
    let mut rz = dot(&r, &z);
    for iteration in 0..max_iterations.max(1) {
        matrix.mul_into(&p, &mut ap);
        let pap = dot(&p, &ap);
        if !pap.is_finite() || pap <= 0.0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let alpha = rz / pap;
        if !alpha.is_finite() {
            return Err(SolveError::Singular { dof: 0 });
        }
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let residual = norm(&r);
        if residual <= target {
            return Ok(CgResult {
                solution: x,
                stats: CgStats { iterations: iteration + 1, residual: residual / bnorm },
            });
        }
        if let Some(precond) = precond {
            precond.apply_into(&r, &mut z);
        } else {
            for i in 0..n {
                let d = diag[i];
                z[i] = if d > 0.0 && d.is_finite() { r[i] / d } else { r[i] };
            }
        }
        let rz_new = dot(&r, &z);
        if !rz_new.is_finite() || rz_new <= 0.0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let beta = rz_new / rz;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    let residual = norm(&r) / bnorm;
    Err(SolveError::NotConverged { iterations: max_iterations.max(1), residual })
}

/// Solve `A x = b` with the optional CubeCL GPU backend.
///
/// This is the opt-in GPU entry point alongside the CPU reference
/// [`solve_cg`].  It uploads the assembled CSR matrix, solves in single
/// precision (`f32`; WGSL has no `f64`) and returns the solution converted
/// back to `f64`.  The `gpu` feature (wgpu runtime) or `gpu-cpu` feature
/// (cubecl CPU runtime) must be enabled; the default build does not expose
/// this function.
///
/// The tolerance is clamped to `1e-6` by the backend, the practical limit of
/// the `f32` device path.  The CPU Jacobi-CG remains the numerical reference.
#[cfg(any(feature = "gpu", feature = "gpu-cpu"))]
pub fn solve_cg_gpu(
    matrix: &crate::sparse::SparseMatrix,
    diag: &[f64],
    b: &[f64],
    tolerance: f64,
) -> Result<CgResult, crate::gpu::GpuError> {
    let solver = crate::gpu::GpuCgSolver::new(matrix, diag)?;
    let (solution, stats) = solver.solve(b, tolerance)?;
    Ok(CgResult { solution, stats })
}

fn precondition(r: &[f64], diag: &[f64]) -> Vec<f64> {
    r.iter()
        .zip(diag)
        .map(
            |(&ri, &d)| {
                if d > 0.0 && d.is_finite() { ri / d } else { ri }
            },
        )
        .collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(v: &[f64]) -> f64 {
    dot(v, v).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dense_cholesky_2x2() {
        let mut a = vec![4.0, 1.0, 1.0, 3.0];
        let mut b = vec![1.0, 2.0];
        solve_dense(&mut a, 2, &mut b).unwrap();
        assert!((b[0] - 1.0 / 11.0).abs() < 1e-14);
        assert!((b[1] - 7.0 / 11.0).abs() < 1e-14);
    }

    #[test]
    fn dense_cholesky_detects_singular() {
        let mut a = vec![1.0, 1.0, 1.0, 1.0];
        let mut b = vec![1.0, 1.0];
        assert!(matches!(
            solve_dense(&mut a, 2, &mut b),
            Err(SolveError::Singular { .. })
        ));
    }

    #[test]
    fn cg_solves_spd_system() {
        // A = [[4,1],[1,3]], matvec by hand.
        let a = [4.0, 1.0, 1.0, 3.0];
        let matvec = |v: &[f64]| vec![a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]];
        let x = solve_cg(matvec, &[4.0, 3.0], &[1.0, 2.0], 1e-14).unwrap();
        assert!((x[0] - 1.0 / 11.0).abs() < 1e-12);
        assert!((x[1] - 7.0 / 11.0).abs() < 1e-12);
    }

    #[test]
    fn cg_stats_report_iterations_and_residual() {
        let a = [4.0, 1.0, 1.0, 3.0];
        let matvec = |v: &[f64]| vec![a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]];
        let b = [1.0, 2.0];
        let result = solve_cg_with_stats(matvec, &[4.0, 3.0], &b, 1e-14).unwrap();
        // The same solution as the plain wrapper, bit for bit.
        let plain = solve_cg(matvec, &[4.0, 3.0], &b, 1e-14).unwrap();
        assert_eq!(result.solution, plain);
        assert!(result.stats.iterations >= 1);
        assert!(result.stats.residual <= 1e-12);
        // Residual is the true relative 2-norm residual of the returned vector.
        let ax = matvec(&result.solution);
        let r: Vec<f64> = b.iter().zip(&ax).map(|(bi, ai)| bi - ai).collect();
        let true_residual = r.iter().map(|v| v * v).sum::<f64>().sqrt()
            / b.iter().map(|v| v * v).sum::<f64>().sqrt();
        assert!((true_residual - result.stats.residual).abs() < 1e-15);
    }

    #[test]
    fn cg_stats_zero_rhs_needs_no_iteration() {
        let matvec = |v: &[f64]| v.to_vec();
        let result = solve_cg_with_stats(matvec, &[1.0, 1.0], &[0.0, 0.0], 1e-12).unwrap();
        assert_eq!(result.solution, vec![0.0, 0.0]);
        assert_eq!(result.stats.iterations, 0);
        assert_eq!(result.stats.residual, 0.0);
    }
}
