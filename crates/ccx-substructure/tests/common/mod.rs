//! Shared numerical helpers for the integration tests.
//!
//! The tests deliberately avoid a dependency on any other workspace crate:
//! the reference eigenvalue solver below is an independent Jacobi
//! implementation so that the comparison does not share code with the crate
//! under test.
//!
//! Each integration test binary compiles this module independently, so not
//! every helper is used by every binary.
#![allow(dead_code)]

/// Largest absolute entry of a slice (zero for an empty slice).
pub fn max_abs(a: &[f64]) -> f64 {
    a.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
}

/// Dense `n x n` matrix product, row-major.
pub fn mat_mul(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            for j in 0..n {
                c[i * n + j] += aik * b[k * n + j];
            }
        }
    }
    c
}

/// `Tᵀ A T` with `A` `n x n` and `T` `n x nr`, both row-major.
pub fn project(a: &[f64], t: &[f64], n: usize, nr: usize) -> Vec<f64> {
    let mut at = vec![0.0; n * nr];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            for j in 0..nr {
                at[i * nr + j] += aik * t[k * nr + j];
            }
        }
    }
    let mut result = vec![0.0; nr * nr];
    for i in 0..nr {
        for k in 0..n {
            let tk = t[k * nr + i];
            for j in 0..nr {
                result[i * nr + j] += tk * at[k * nr + j];
            }
        }
    }
    result
}

/// Solve `A x = b` by Gaussian elimination with partial pivoting.
pub fn solve_linear(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut lu = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let mut pivot = k;
        for i in (k + 1)..n {
            if lu[i * n + k].abs() > lu[pivot * n + k].abs() {
                pivot = i;
            }
        }
        if pivot != k {
            for j in 0..n {
                lu.swap(k * n + j, pivot * n + j);
            }
            x.swap(k, pivot);
        }
        for i in (k + 1)..n {
            let factor = lu[i * n + k] / lu[k * n + k];
            for j in k..n {
                lu[i * n + j] -= factor * lu[k * n + j];
            }
            x[i] -= factor * x[k];
        }
    }
    for i in (0..n).rev() {
        let mut value = x[i];
        for j in (i + 1)..n {
            value -= lu[i * n + j] * x[j];
        }
        x[i] = value / lu[i * n + i];
    }
    x
}

/// Solve `A X = B` by Gaussian elimination with partial pivoting for `m`
/// right-hand sides.  `a` is `n x n`, `b` is `n x m`; the result is `n x m`,
/// both row-major.  This is the independent reference used to form Schur
/// complements without sharing the crate's LU implementation.
pub fn solve_linear_multi(a: &[f64], b: &[f64], n: usize, m: usize) -> Vec<f64> {
    let mut lu = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let mut pivot = k;
        for i in (k + 1)..n {
            if lu[i * n + k].abs() > lu[pivot * n + k].abs() {
                pivot = i;
            }
        }
        if pivot != k {
            for j in 0..n {
                lu.swap(k * n + j, pivot * n + j);
            }
            for j in 0..m {
                x.swap(k * m + j, pivot * m + j);
            }
        }
        for i in (k + 1)..n {
            let factor = lu[i * n + k] / lu[k * n + k];
            for j in k..n {
                lu[i * n + j] -= factor * lu[k * n + j];
            }
            for j in 0..m {
                x[i * m + j] -= factor * x[k * m + j];
            }
        }
    }
    for i in (0..n).rev() {
        for j in 0..m {
            let mut value = x[i * m + j];
            for p in (i + 1)..n {
                value -= lu[i * n + p] * x[p * m + j];
            }
            x[i * m + j] = value / lu[i * n + i];
        }
    }
    x
}

/// Eigenvalues of the generalized symmetric problem `K φ = λ M φ`, sorted
/// ascending.  `M` must be positive definite.
pub fn generalized_eigenvalues(k: &[f64], m: &[f64], n: usize) -> Vec<f64> {
    // Cholesky M = L Lᵀ.
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut diag = m[j * n + j];
        for p in 0..j {
            diag -= l[j * n + p] * l[j * n + p];
        }
        let pivot = diag.sqrt();
        l[j * n + j] = pivot;
        for i in (j + 1)..n {
            let mut value = m[i * n + j];
            for p in 0..j {
                value -= l[i * n + p] * l[j * n + p];
            }
            l[i * n + j] = value / pivot;
        }
    }
    // L⁻¹ (lower triangular).
    let mut inv = vec![0.0; n * n];
    for j in 0..n {
        inv[j * n + j] = 1.0 / l[j * n + j];
        for i in (j + 1)..n {
            let mut sum = 0.0;
            for p in j..i {
                sum += l[i * n + p] * inv[p * n + j];
            }
            inv[i * n + j] = -sum / l[i * n + i];
        }
    }
    // A = L⁻¹ K L⁻ᵀ.
    let kl = mat_mul(&inv, k, n);
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = 0.0;
            for p in 0..n {
                sum += kl[i * n + p] * inv[j * n + p];
            }
            a[i * n + j] = sum;
        }
    }
    for i in 0..n {
        for j in 0..i {
            let average = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = average;
            a[j * n + i] = average;
        }
    }

    // Cyclic Jacobi.
    let mut eigenvector = vec![0.0; n * n];
    for i in 0..n {
        eigenvector[i * n + i] = 1.0;
    }
    for _ in 0..200 {
        let mut off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                off = off.max(a[p * n + q].abs());
            }
        }
        if off < 1e-14 {
            break;
        }
        for p in 0..n.saturating_sub(1) {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (1.0 + theta * theta).sqrt())
                } else {
                    -1.0 / (-theta + (1.0 + theta * theta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let (app, aqq) = (a[p * n + p], a[q * n + q]);
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[p * n + k] = a[k * n + p];
                    a[k * n + q] = s * akp + c * akq;
                    a[q * n + k] = a[k * n + q];
                }
                a[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                a[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;
                for k in 0..n {
                    let vkp = eigenvector[k * n + p];
                    let vkq = eigenvector[k * n + q];
                    eigenvector[k * n + p] = c * vkp - s * vkq;
                    eigenvector[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut values: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    values
}

/// Consistent axial bar: `nnode` nodes, unit `EA`, unit density, unit length.
///
/// Returns the free-free stiffness and mass matrices and the element length.
pub fn axial_bar(nnode: usize) -> (Vec<f64>, Vec<f64>, f64) {
    let ne = nnode - 1;
    let h = 1.0 / ne as f64;
    let mut k = vec![0.0; nnode * nnode];
    let mut m = vec![0.0; nnode * nnode];
    let ke = [1.0 / h, -1.0 / h, -1.0 / h, 1.0 / h];
    let me = h / 6.0 * 2.0;
    let mc = h / 6.0;
    for e in 0..ne {
        for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            k[(e + i) * nnode + e + j] += ke[i * 2 + j];
            m[(e + i) * nnode + e + j] += if i == j { me } else { mc };
        }
    }
    (k, m, h)
}

/// Submatrix `rows x cols` of an `n x n` row-major matrix.
pub fn gather(a: &[f64], n: usize, rows: &[usize], cols: &[usize]) -> Vec<f64> {
    let mut sub = vec![0.0; rows.len() * cols.len()];
    for (r, &row) in rows.iter().enumerate() {
        for (c, &col) in cols.iter().enumerate() {
            sub[r * cols.len() + c] = a[row * n + col];
        }
    }
    sub
}

/// Relative difference between two scalars, using the larger magnitude as
/// the denominator.
pub fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1e-30)
}

/// Estimate the 2-norm condition number of a symmetric positive-definite
/// matrix by power iteration (`λ_max`) and inverse iteration (`λ_min`).
///
/// Deterministic start vector; `iterations` should be a few dozen.  Used to
/// document the conditioning of the large regression matrices, so that a
/// `1e-10` agreement is meaningful (`cond * eps` must be far below it).
pub fn condition_estimate(a: &[f64], n: usize, iterations: usize) -> f64 {
    let mut v: Vec<f64> = (0..n).map(|i| 1.0 + (i % 7) as f64 * 0.125).collect();
    let initial_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in &mut v {
        *x /= initial_norm;
    }
    let mut lambda_max = 0.0;
    for _ in 0..iterations {
        let mut w = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                w[i] += a[i * n + j] * v[j];
            }
        }
        lambda_max = v.iter().zip(&w).map(|(x, y)| x * y).sum::<f64>();
        let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut w {
            *x /= norm;
        }
        v = w;
    }
    // Inverse iteration converges to the smallest eigenvalue of an SPD
    // matrix.  Starting from the dominant eigenvector, any missing component
    // in the lowest mode is amplified by λ_max/λ_min at each step.
    let mut lambda_min = 0.0;
    for _ in 0..iterations {
        let solved = solve_linear_multi(a, &v, n, 1);
        let norm = solved.iter().map(|x| x * x).sum::<f64>().sqrt();
        v = solved.iter().map(|x| x / norm).collect();
        let mut w = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                w[i] += a[i * n + j] * v[j];
            }
        }
        lambda_min = v.iter().zip(&w).map(|(x, y)| x * y).sum::<f64>();
    }
    lambda_max / lambda_min.max(f64::MIN_POSITIVE)
}
