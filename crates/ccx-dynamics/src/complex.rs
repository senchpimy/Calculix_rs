//! Complex eigenpairs of the quadratic pencil `λ² M + λ (C + G) + K`.
//!
//! CalculiX (`*COMPLEX FREQUENCY,CORIOLIS`) reduces the problem to the
//! non-Hermitian quadratic eigenvalue problem and solves it with a Newton
//! iteration on the reduced modal space (`src/coriolissolve.f`).  The
//! governing equation is (`doc/CalculiX.tex`, "Complex frequency analysis")
//!
//! ```text
//! M Ü + C U̇ + K U = 0
//! ```
//!
//! with the Coriolis matrix contained in `C`.  Assuming `U = φ e^{s t}` gives
//!
//! ```text
//! (s² M + s (C + G) + K) φ = 0.
//! ```
//!
//! This module solves the equivalent **state-space** (companion) problem
//!
//! ```text
//!        [  0        I    ] [φ]       [φ]
//!        [ −M⁻¹K  −M⁻¹(C+G)] [ψ]  = s  [ψ],      ψ = s φ,
//! ```
//!
//! whose eigenvalues are the complex frequencies `s`.  The companion matrix
//! is reduced to upper Hessenberg form and its eigenvalues are obtained with
//! the Francis double-shift QR algorithm (`hqr`, the classic EISPACK/Numerical
//! Recipes routine); the eigenvectors follow from inverse iteration on
//! `A − s I`.  For the proportional-damping case this reproduces the textbook
//! result
//!
//! ```text
//! s = −ζω ± i ω√(1−ζ²).
//! ```
//!
//! Unlike `src/coriolissolve.f`, which starts from the undamped modes, the
//! dense route used here needs no initial guesses.  The physical mode shape
//! (upper half of the state vector) is returned.

use crate::DynError;
use crate::dense::{cholesky, solve_mass_columns, validate_square, validate_square_any};
use crate::eigen::EigenOptions;

/// One complex eigenpair of the quadratic pencil.
#[derive(Debug, Clone, PartialEq)]
pub struct ComplexMode {
    /// Complex eigenvalue `[re, im]` (complex angular frequency `s`).
    pub eigenvalue: [f64; 2],
    /// Complex displacement mode shape `[re, im]` per degree of freedom,
    /// normalised to unit Euclidean norm.
    pub vector: Vec<[f64; 2]>,
}

type C = [f64; 2];

#[inline]
fn csub(a: C, b: C) -> C {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn cmul(a: C, b: C) -> C {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

#[inline]
fn cdiv(a: C, b: C) -> C {
    let d = b[0] * b[0] + b[1] * b[1];
    [
        (a[0] * b[0] + a[1] * b[1]) / d,
        (a[1] * b[0] - a[0] * b[1]) / d,
    ]
}

#[inline]
fn cabs(a: C) -> f64 {
    a[0].hypot(a[1])
}

#[inline]
fn idx(i: isize, j: isize, n: usize) -> usize {
    i as usize * n + j as usize
}

/// Solve the quadratic eigenvalue problem
/// `(λ² M + λ (C + G) + K) φ = 0` through its state-space linearisation.
///
/// * `k`, `m`: `n x n` symmetric row-major stiffness and mass matrices; `m`
///   must be positive definite.
/// * `c`: `n x n` damping matrix (may be non-symmetric, e.g. an already
///   assembled Coriolis matrix).
/// * `gyro`: optional `n x n` gyroscopic/Coriolis matrix, added to `c`.
/// * `nev`: number of eigenpairs to return (`1..=2n`).  They are sorted by
///   ascending `|Im(s)|`, then real part, then imaginary part, which puts the
///   vibration modes in ascending frequency order and keeps conjugate pairs
///   adjacent.
///
/// Returns `nev` [`ComplexMode`]s.  A negative or zero eigenvalue of `k` is
/// allowed: unstable/rigid modes are reported as such rather than rejected.
///
/// # Errors
///
/// * `n == 0` ([`DynError::EmptySystem`]);
/// * `nev > 2n` ([`DynError::TooManyModes`]);
/// * invalid tolerance ([`DynError::InvalidTolerance`]);
/// * mismatched/non-finite matrices ([`DynError::Dimension`],
///   [`DynError::NonFinite`]);
/// * asymmetric `K`/`M` ([`DynError::NotSymmetric`]);
/// * non-positive-definite `M` ([`DynError::NotPositiveDefinite`]);
/// * QR non-convergence ([`DynError::EigenNotConverged`]).
pub fn complex_eigen(
    k: &[f64],
    m: &[f64],
    c: &[f64],
    gyro: Option<&[f64]>,
    n: usize,
    nev: usize,
    opts: &EigenOptions,
) -> Result<Vec<ComplexMode>, DynError> {
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    if !opts.tol.is_finite() || opts.tol <= 0.0 {
        return Err(DynError::InvalidTolerance { tol: opts.tol });
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;
    validate_square_any("C", c, n)?;
    if let Some(g) = gyro {
        validate_square_any("G", g, n)?;
    }
    let size = 2 * n;
    if nev > size {
        return Err(DynError::TooManyModes {
            requested: nev,
            n: size,
        });
    }
    if nev == 0 {
        return Ok(Vec::new());
    }

    // M⁻¹ K and M⁻¹ (C + G) via the Cholesky factor of M.
    let l = cholesky(m, n, "M")?;
    let mut minv_k = k.to_vec();
    let mut damping = c.to_vec();
    if let Some(g) = gyro {
        for (value, extra) in damping.iter_mut().zip(g) {
            *value += extra;
        }
    }
    solve_mass_columns(&l, n, &mut minv_k);
    let mut minv_c = damping;
    solve_mass_columns(&l, n, &mut minv_c);

    // Companion matrix A = [[0, I], [−M⁻¹K, −M⁻¹C]].
    let mut a = vec![0.0; size * size];
    for i in 0..n {
        a[i * size + n + i] = 1.0;
        for j in 0..n {
            a[(n + i) * size + j] = -minv_k[i * n + j];
            a[(n + i) * size + n + j] = -minv_c[i * n + j];
        }
    }
    // Keep the companion matrix for the eigenvector inverse iteration; `hqr`
    // overwrites its working copy with the real Schur form.
    let companion = a.clone();

    hessenberg(&mut a, size);
    let eigenvalues = hqr(&mut a, size, opts.max_iter)?;

    let mut order: Vec<usize> = (0..size).collect();
    order.sort_by(|&i, &j| {
        let (si, sj) = (eigenvalues[i], eigenvalues[j]);
        si[1]
            .abs()
            .partial_cmp(&sj[1].abs())
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(
                si[0]
                    .partial_cmp(&sj[0])
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
            .then(
                si[1]
                    .partial_cmp(&sj[1])
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
    });

    let mut modes = Vec::with_capacity(nev);
    for &which in order.iter().take(nev) {
        let eigenvalue = eigenvalues[which];
        let state = inverse_iteration(&companion, size, eigenvalue)?;
        // Physical displacement part, unit 2-norm, deterministic phase.
        let mut vector: Vec<C> = state[..n].to_vec();
        if eigenvalue[1].abs() <= 1e-12 * (1.0 + eigenvalue[0].abs()) {
            for value in &mut vector {
                value[1] = 0.0;
            }
        }
        let norm = vector
            .iter()
            .map(|v| v[0] * v[0] + v[1] * v[1])
            .sum::<f64>()
            .sqrt();
        if !norm.is_finite() || norm == 0.0 {
            return Err(DynError::SingularMatrix {
                matrix: "A − sI",
                dof: which,
            });
        }
        for value in &mut vector {
            *value = [value[0] / norm, value[1] / norm];
        }
        // Rotate the arbitrary phase so the largest component is real and
        // positive, mirroring the deterministic sign convention of
        // `generalized_eigen`.
        if let Some((kmax, _)) = vector.iter().enumerate().max_by(|(_, a), (_, b)| {
            cabs(**a)
                .partial_cmp(&cabs(**b))
                .unwrap_or(std::cmp::Ordering::Equal)
        }) {
            let pivot = vector[kmax];
            let magnitude = cabs(pivot);
            if magnitude > 0.0 {
                let phase = [pivot[0] / magnitude, -pivot[1] / magnitude];
                for value in &mut vector {
                    *value = cmul(*value, phase);
                }
            }
        }
        modes.push(ComplexMode { eigenvalue, vector });
    }
    Ok(modes)
}

/// In-place reduction to upper Hessenberg form (`elmhes`).
fn hessenberg(a: &mut [f64], n: usize) {
    let ni = n as isize;
    for m in 1..ni - 1 {
        let mut x = 0.0_f64;
        let mut i = m;
        for j in m..ni {
            let value = a[idx(j, m - 1, n)];
            if value.abs() > x.abs() {
                x = value;
                i = j;
            }
        }
        if i != m {
            for j in (m - 1)..ni {
                a.swap(idx(i, j, n), idx(m, j, n));
            }
            for j in 0..ni {
                a.swap(idx(j, i, n), idx(j, m, n));
            }
        }
        if x != 0.0 {
            for i2 in (m + 1)..ni {
                let mut y = a[idx(i2, m - 1, n)];
                if y != 0.0 {
                    y /= x;
                    a[idx(i2, m - 1, n)] = y;
                    for j in m..ni {
                        a[idx(i2, j, n)] -= y * a[idx(m, j, n)];
                    }
                    for j in 0..ni {
                        a[idx(j, m, n)] += y * a[idx(j, i2, n)];
                    }
                }
            }
        }
    }
}

/// Eigenvalues of an upper-Hessenberg matrix by the Francis double-shift QR
/// algorithm.
///
/// This is the classic `hqr` (EISPACK `hqr` / Numerical Recipes) with the
/// same shift strategy and deflation test.  Returns `(re, im)` pairs.
fn hqr(a: &mut [f64], n: usize, max_iter: usize) -> Result<Vec<C>, DynError> {
    let ni = n as isize;
    let mut eigenvalues = vec![[0.0, 0.0]; n];
    let anorm: f64 = (0..ni)
        .map(|i| {
            let start = if i - 1 > 0 { i - 1 } else { 0 };
            (start..ni).map(|j| a[idx(i, j, n)].abs()).sum::<f64>()
        })
        .sum();

    let mut t = 0.0_f64;
    let mut nn = ni - 1;
    while nn >= 0 {
        let mut its = 0usize;
        loop {
            // Find a small sub-diagonal element.
            let mut l = nn;
            while l > 0 {
                let s = a[idx(l - 1, l - 1, n)].abs() + a[idx(l, l, n)].abs();
                let s = if s == 0.0 { anorm } else { s };
                if a[idx(l, l - 1, n)].abs() + s == s {
                    a[idx(l, l - 1, n)] = 0.0;
                    break;
                }
                l -= 1;
            }

            let x0 = a[idx(nn, nn, n)];
            if l == nn {
                eigenvalues[nn as usize] = [x0 + t, 0.0];
                nn -= 1;
                break;
            }

            let y0 = a[idx(nn - 1, nn - 1, n)];
            let w = a[idx(nn, nn - 1, n)] * a[idx(nn - 1, nn, n)];
            if l == nn - 1 {
                let p = 0.5 * (y0 - x0);
                let q = p * p + w;
                let mut z = q.abs().sqrt();
                let x = x0 + t;
                if q >= 0.0 {
                    z = p + z.copysign(p);
                    eigenvalues[(nn - 1) as usize] = [x + z, 0.0];
                    eigenvalues[nn as usize] = [if z != 0.0 { x - w / z } else { x }, 0.0];
                } else {
                    eigenvalues[(nn - 1) as usize] = [x + p, -z];
                    eigenvalues[nn as usize] = [x + p, z];
                }
                nn -= 2;
                break;
            }

            if its >= max_iter {
                return Err(DynError::EigenNotConverged {
                    sweeps: its,
                    residual: a[idx(nn, nn - 1, n)].abs(),
                });
            }
            let mut x = x0;
            let mut y = y0;
            let mut w_shift = w;
            if its == 10 || its == 20 {
                t += x;
                for i in 0..=nn {
                    a[idx(i, i, n)] -= x;
                }
                let s = a[idx(nn, nn - 1, n)].abs() + a[idx(nn - 1, nn - 2, n)].abs();
                y = 0.75 * s;
                x = y;
                w_shift = -0.4375 * s * s;
            }
            its += 1;

            // Look for a single small sub-diagonal element (Francis).
            let mut m = nn - 2;
            let mut p;
            let mut q;
            let mut r;
            loop {
                let z = a[idx(m, m, n)];
                let rs = x - z;
                let ss = y - z;
                p = (rs * ss - w_shift) / a[idx(m + 1, m, n)] + a[idx(m, m + 1, n)];
                q = a[idx(m + 1, m + 1, n)] - z - rs - ss;
                r = a[idx(m + 2, m + 1, n)];
                let s = p.abs() + q.abs() + r.abs();
                p /= s;
                q /= s;
                r /= s;
                if m == l {
                    break;
                }
                let u = a[idx(m, m - 1, n)].abs() * (q.abs() + r.abs());
                let v = p.abs()
                    * (a[idx(m - 1, m - 1, n)].abs() + z.abs() + a[idx(m + 1, m + 1, n)].abs());
                if u + v == v {
                    break;
                }
                m -= 1;
            }

            for i in (m + 2)..=nn {
                a[idx(i, i - 2, n)] = 0.0;
                if i != m + 2 {
                    a[idx(i, i - 3, n)] = 0.0;
                }
            }

            let mut k = m;
            while k < nn {
                let mut x_scale = 1.0;
                if k != m {
                    p = a[idx(k, k - 1, n)];
                    q = a[idx(k + 1, k - 1, n)];
                    r = if k != nn - 1 {
                        a[idx(k + 2, k - 1, n)]
                    } else {
                        0.0
                    };
                    let scale = p.abs() + q.abs() + r.abs();
                    if scale != 0.0 {
                        p /= scale;
                        q /= scale;
                        r /= scale;
                    }
                    x_scale = scale;
                }
                let s = (p * p + q * q + r * r).sqrt().copysign(p);
                if s != 0.0 {
                    if k == m {
                        if l != m {
                            a[idx(k, k - 1, n)] = -a[idx(k, k - 1, n)];
                        }
                    } else {
                        a[idx(k, k - 1, n)] = -s * x_scale;
                    }
                    p += s;
                    let xx = p / s;
                    let yy = q / s;
                    let zz = r / s;
                    q /= p;
                    r /= p;
                    for j in k..=nn {
                        let mut pp = a[idx(k, j, n)] + q * a[idx(k + 1, j, n)];
                        if k != nn - 1 {
                            pp += r * a[idx(k + 2, j, n)];
                            a[idx(k + 2, j, n)] -= pp * zz;
                        }
                        a[idx(k + 1, j, n)] -= pp * yy;
                        a[idx(k, j, n)] -= pp * xx;
                    }
                    let mmin = if nn < k + 3 { nn } else { k + 3 };
                    for i in l..=mmin {
                        let mut pp = xx * a[idx(i, k, n)] + yy * a[idx(i, k + 1, n)];
                        if k != nn - 1 {
                            pp += zz * a[idx(i, k + 2, n)];
                            a[idx(i, k + 2, n)] -= pp * r;
                        }
                        a[idx(i, k + 1, n)] -= pp * q;
                        a[idx(i, k, n)] -= pp;
                    }
                }
                k += 1;
            }

            if l >= nn - 1 {
                break;
            }
        }
    }
    Ok(eigenvalues)
}

/// Complex LU factorisation with partial pivoting.
fn clu_factor(a: &mut [C], n: usize) -> Result<Vec<usize>, usize> {
    let mut piv: Vec<usize> = (0..n).collect();
    let scale = a.iter().fold(0.0_f64, |m, v| m.max(cabs(*v)));
    let threshold = scale * 1e-14;
    if scale == 0.0 {
        return Err(0);
    }
    for k in 0..n {
        let mut pivot = k;
        let mut best = cabs(a[k * n + k]);
        for i in (k + 1)..n {
            let candidate = cabs(a[i * n + k]);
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
                a.swap(k * n + j, pivot * n + j);
            }
            piv.swap(k, pivot);
        }
        let diagonal = a[k * n + k];
        for i in (k + 1)..n {
            let factor = cdiv(a[i * n + k], diagonal);
            a[i * n + k] = factor;
            for j in (k + 1)..n {
                a[i * n + j] = csub(a[i * n + j], cmul(factor, a[k * n + j]));
            }
        }
    }
    Ok(piv)
}

fn clu_solve(lu: &[C], piv: &[usize], n: usize, b: &mut [C]) {
    for k in 0..n {
        if piv[k] != k {
            b.swap(k, piv[k]);
        }
    }
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value = csub(value, cmul(lu[i * n + k], b[k]));
        }
        b[i] = value;
    }
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value = csub(value, cmul(lu[i * n + k], b[k]));
        }
        b[i] = cdiv(value, lu[i * n + i]);
    }
}

/// Eigenvector by a few steps of inverse iteration on `A − (s + δ) I`.
fn inverse_iteration(a: &[f64], n: usize, eigenvalue: C) -> Result<Vec<C>, DynError> {
    let scale = a.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(1.0);
    let delta = 1e-10 * scale;
    let shift = [eigenvalue[0] + delta, eigenvalue[1]];
    let mut matrix: Vec<C> = a
        .iter()
        .enumerate()
        .map(|(index, &value)| {
            if index / n == index % n {
                csub([value, 0.0], shift)
            } else {
                [value, 0.0]
            }
        })
        .collect();
    let piv = clu_factor(&mut matrix, n).map_err(|dof| DynError::SingularMatrix {
        matrix: "A − sI",
        dof,
    })?;

    let mut v: Vec<C> = (0..n)
        .map(|i| [1.0 + 0.1 * i as f64, 0.05 * (i + 1) as f64])
        .collect();
    normalize(&mut v);
    for _ in 0..8 {
        let mut rhs = v.clone();
        clu_solve(&matrix, &piv, n, &mut rhs);
        let norm = rhs.iter().map(|z| cabs(*z)).fold(0.0_f64, f64::max);
        if !norm.is_finite() || norm == 0.0 {
            return Err(DynError::SingularMatrix {
                matrix: "A − sI",
                dof: 0,
            });
        }
        for value in &mut rhs {
            *value = [value[0] / norm, value[1] / norm];
        }
        v = rhs;
    }
    normalize(&mut v);
    Ok(v)
}

fn normalize(v: &mut [C]) {
    let norm = v.iter().map(|z| cabs(*z)).fold(0.0_f64, f64::max);
    if norm > 0.0 {
        for value in v.iter_mut() {
            *value = [value[0] / norm, value[1] / norm];
        }
    }
}
