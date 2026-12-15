//! `ccx-random` — random fields for the CalculiX Rust port.
//!
//! This crate implements the covariance/KL machinery used by CalculiX'
//! robust-design random fields, plus a few standard covariance families.
//!
//! # Sources and conventions
//!
//! * `../src/autocovmatrix.f` defines the covariance actually used by
//!   CalculiX: for design variables `i`, `j` at distance `d`,
//!
//!   ```text
//!   C(i,j) = sigma_i * sigma_j * exp(-(d / corrlen)^2)
//!   ```
//!
//!   i.e. a **Gaussian** covariance with variance `sigma^2` on the diagonal.
//!   This is [`Covariance::Gaussian`]. The Fortran routine is fed by
//!   `../src/randomfieldmain.c`, which reads the number of requested
//!   eigenvectors, the standard deviation (`physcon(12)`) and the correlation
//!   length (`physcon(13)`) from `*RANDOM FIELD` (`../src/randomfields.f`).
//! * `../src/mastructrand.c` only stores entries within `5 * corrlen` as a
//!   sparsity pattern; the covariance value itself is never truncated, so
//!   distances larger than five correlation lengths are still correlated (the
//!   Gaussian value is simply tiny). [`covariance_matrix`] therefore stores the
//!   full dense matrix.
//! * `../src/randomfieldmain.c` computes the spectral decomposition and keeps
//!   adding modes until `sum(lambda) / trace >= reliability` (the requested
//!   accuracy of `*ROBUST DESIGN,RANDOM FIELD ONLY`). `writerandomfield.f`
//!   prints one line per mode as `(1x,i3.3,6x,e13.4,e13.4)` with the mode
//!   number, eigenvalue and cumulative reliability.
//! * `../src/randomval.f` draws standard normal variates with the polar
//!   Box–Muller transform (uniforms in `[-1,1]`, reject `rsq >= 1` or
//!   `rsq <= 0`, `fac = sqrt(-2 ln(rsq) / rsq)`, return `v1 * fac`). Our
//!   [`Xoshiro256`] generator uses exactly that transformation.
//!
//! # Covariance families
//!
//! All families are expressed as a function of the Euclidean distance `h`
//! (`h >= 0`); `sigma^2` is the variance (sill) and `L` the correlation
//! length:
//!
//! | variant | `C(h)` |
//! |---|---|
//! | [`Covariance::Exponential`] | `sigma^2 * exp(-h / L)` |
//! | [`Covariance::Gaussian`] | `sigma^2 * exp(-(h / L)^2)` (CalculiX) |
//! | [`Covariance::Spherical`] | `sigma^2 * (1 - 3h/(2L) + h^3/(2L^3))` for `h <= L`, `0` otherwise |
//! | [`Covariance::Nugget`] | `sigma^2 + nugget` for `h == 0`, `0` otherwise |
//!
//! The first three are standard positive-definite covariance kernels on
//! `R^3`; the nugget model describes pure measurement/white noise (a diagonal
//! covariance). Only the Gaussian one is used by CalculiX itself.
//!
//! # KL expansion
//!
//! For a covariance matrix `C = Phi Lambda Phi^T` (eigenvalues sorted in
//! descending order) the Karhunen–Loève field is
//!
//! ```text
//! f(x) = mean(x) + sum_k sqrt(lambda_k) * xi_k * phi_k(x),   xi_k ~ N(0,1)
//! ```
//!
//! `kl_expansion` keeps the smallest number of modes whose cumulative
//! eigenvalue fraction reaches `1 - tol` (capped by `n_modes`), mirroring the
//! CalculiX reliability loop. Tiny negative eigenvalues caused by rounding are
//! clamped to zero (a controlled diagonal jitter); a covariance whose most
//! negative eigenvalue is materially negative is rejected with
//! [`RandomError::NotPositiveSemiDefinite`].
//!
//! # Conditional field (simple kriging)
//!
//! Given measurements `y_a` at nodes `i_a`, the conditional mean is
//!
//! ```text
//! E[f | y] = mean + K(x, i) K(i, i)^-1 (y - mean(i))
//! ```
//!
//! where the prior covariance `K` is reconstructed from the retained KL
//! modes, `K_ab = sum_k lambda_k phi_k(a) phi_k(b)`. With the full spectrum
//! (`tol == 0`) this is the exact prior covariance of the KL field and the
//! conditional mean reproduces the measured values. The `coords` argument
//! fixes the node ordering and is validated against the KL dimension.

#![forbid(unsafe_code)]

use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::Path;

use ccx_model::Model;
use thiserror::Error;

/// Covariance (kernel) family for a random field.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Covariance {
    /// `C(h) = variance * exp(-h / correlation_length)`.
    Exponential {
        variance: f64,
        correlation_length: f64,
    },
    /// `C(h) = variance * exp(-(h / correlation_length)^2)` — the kernel used
    /// by CalculiX (`../src/autocovmatrix.f`).
    Gaussian {
        variance: f64,
        correlation_length: f64,
    },
    /// Compact-support spherical model:
    /// `C(h) = variance * (1 - 3h/(2L) + h^3/(2L^3))` for `h <= L`, else `0`.
    Spherical {
        variance: f64,
        correlation_length: f64,
    },
    /// Pure nugget (white noise): `C(0) = variance + nugget`, `C(h>0) = 0`.
    Nugget { variance: f64, nugget: f64 },
}

impl Covariance {
    /// Covariance at separation `distance` (`>= 0`, the absolute value is
    /// used). A non-positive correlation length yields `NaN`, mirroring the
    /// Fortran division by `corrlen`.
    pub fn value(&self, distance: f64) -> f64 {
        let h = distance.abs();
        match *self {
            Covariance::Exponential {
                variance,
                correlation_length,
            } => variance * (-h / correlation_length).exp(),
            Covariance::Gaussian {
                variance,
                correlation_length,
            } => variance * (-(h / correlation_length).powi(2)).exp(),
            Covariance::Spherical {
                variance,
                correlation_length,
            } => {
                if h <= 0.0 {
                    variance
                } else if h >= correlation_length {
                    0.0
                } else {
                    let r = h / correlation_length;
                    variance * (1.0 - 1.5 * r + 0.5 * r * r * r)
                }
            }
            Covariance::Nugget { variance, nugget } => {
                if h == 0.0 {
                    variance + nugget
                } else {
                    0.0
                }
            }
        }
    }

    /// Variance of the field, i.e. `C(0)` (total sill).
    pub fn variance(&self) -> f64 {
        self.value(0.0)
    }

    /// Correlation length, when the family has one.
    pub fn correlation_length(&self) -> Option<f64> {
        match *self {
            Covariance::Exponential {
                correlation_length, ..
            }
            | Covariance::Gaussian {
                correlation_length, ..
            }
            | Covariance::Spherical {
                correlation_length, ..
            } => Some(correlation_length),
            Covariance::Nugget { .. } => None,
        }
    }

    /// Whether the parameters describe a usable kernel (finite, non-negative
    /// variance and a positive correlation length).
    pub fn is_valid(&self) -> bool {
        let var = self.variance();
        if !var.is_finite() || var < 0.0 {
            return false;
        }
        match self.correlation_length() {
            Some(l) => l.is_finite() && l > 0.0,
            None => true,
        }
    }
}

/// Errors produced while building or sampling a random field.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum RandomError {
    #[error("the field has no points")]
    EmptyField,
    #[error("covariance must be an n x n matrix with n = {expected}, got {actual} entries")]
    DimensionMismatch { expected: usize, actual: usize },
    #[error("covariance matrix is not symmetric at ({row}, {col}): {left} vs {right}")]
    NotSymmetric {
        row: usize,
        col: usize,
        left: f64,
        right: f64,
    },
    #[error(
        "covariance matrix is not positive semi-definite (minimum eigenvalue {min_eigenvalue:e})"
    )]
    NotPositiveSemiDefinite { min_eigenvalue: f64 },
    #[error("covariance contains a non-finite entry")]
    NonFinite,
    #[error("requested {requested} modes but only {available} are available")]
    TooManyModes { requested: usize, available: usize },
    #[error("at least one mode must be requested")]
    NoModes,
    #[error("energy tolerance must satisfy 0 <= tol < 1, got {0}")]
    InvalidTolerance(f64),
    #[error("coordinate count {coords} does not match the field dimension {field}")]
    CoordMismatch { coords: usize, field: usize },
    #[error("measured node index {index} is out of bounds for a field of size {len}")]
    IndexOutOfBounds { index: usize, len: usize },
    #[error("kriging system is singular")]
    SingularSystem,
}

/// Truncated Karhunen–Loève expansion of a covariance matrix.
///
/// `eigenvalues[k]` is `lambda_k` (descending) and `modes[k][i]` is the value
/// of eigenvector `k` at point `i`. `mean` has one entry per point.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct KlExpansion {
    pub eigenvalues: Vec<f64>,
    pub modes: Vec<Vec<f64>>,
    pub mean: Vec<f64>,
}

/// Dense covariance matrix, row-major (`m[i * n + j]`).
///
/// The matrix is symmetric by construction. CalculiX' (`*RANDOM FIELD`)
/// family is [`Covariance::Gaussian`] with the distance in length units:
/// `coords` are the coordinates of the design variables.
pub fn covariance_matrix(coords: &[[f64; 3]], cov: &Covariance) -> Vec<f64> {
    let n = coords.len();
    let mut m = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let d = distance(coords[i], coords[j]);
            let value = cov.value(d);
            m[i * n + j] = value;
            m[j * n + i] = value;
        }
    }
    m
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Spectral (Jacobi) decomposition of a dense symmetric covariance matrix.
///
/// * `cov` is row-major `n x n`.
/// * `n_modes` is the maximum number of modes to retain (`1..=n`).
/// * `tol` is the discarded energy fraction: modes are kept until the
///   cumulative eigenvalue fraction reaches `1 - tol` (unless `n_modes` is
///   reached first). This is the inverse of the CalculiX reliability input.
///
/// Small negative eigenvalues due to floating point noise are clamped to zero
/// ("controlled jitter"); a materially non-PSD matrix is an error.
pub fn kl_expansion(
    cov: &[f64],
    n: usize,
    n_modes: usize,
    tol: f64,
) -> Result<KlExpansion, RandomError> {
    if n == 0 {
        return Err(RandomError::EmptyField);
    }
    if cov.len() != n * n {
        return Err(RandomError::DimensionMismatch {
            expected: n * n,
            actual: cov.len(),
        });
    }
    if n_modes == 0 {
        return Err(RandomError::NoModes);
    }
    if n_modes > n {
        return Err(RandomError::TooManyModes {
            requested: n_modes,
            available: n,
        });
    }
    if !(0.0..1.0).contains(&tol) {
        return Err(RandomError::InvalidTolerance(tol));
    }
    if cov.iter().any(|v| !v.is_finite()) {
        return Err(RandomError::NonFinite);
    }

    // Symmetry check with a relative tolerance, then symmetrise exactly to
    // remove the harmless asymmetry introduced by the caller's round-off.
    for i in 0..n {
        for j in 0..i {
            let a = cov[i * n + j];
            let b = cov[j * n + i];
            let scale = 1.0 + a.abs().max(b.abs());
            if (a - b).abs() > 1.0e-10 * scale {
                return Err(RandomError::NotSymmetric {
                    row: i,
                    col: j,
                    left: a,
                    right: b,
                });
            }
        }
    }
    let mut a = cov.to_vec();
    for i in 0..n {
        for j in 0..i {
            let s = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = s;
            a[j * n + i] = s;
        }
    }

    let (mut values, flat) = jacobi_eigen(&mut a, n);

    // Descending order, deterministic tie-break by original index.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&p, &q| values[q].total_cmp(&values[p]).then_with(|| p.cmp(&q)));
    let ordered: Vec<f64> = order.iter().map(|&p| values[p]).collect();
    values = ordered;
    let mut modes: Vec<Vec<f64>> = order
        .iter()
        .map(|&p| (0..n).map(|i| flat[i * n + p]).collect())
        .collect();

    // Sign convention: largest-magnitude component positive.
    for mode in &mut modes {
        let (idx, _) = mode
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
            .unwrap_or((0, &0.0));
        if mode[idx] < 0.0 {
            for v in mode.iter_mut() {
                *v = -*v;
            }
        }
    }

    let max_abs = values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if max_abs == 0.0 {
        // Zero covariance: one (zero) mode keeps the API shape usable.
        return Ok(KlExpansion {
            eigenvalues: vec![0.0],
            modes: vec![vec![0.0; n]],
            mean: vec![0.0; n],
        });
    }

    // Controlled jitter: only round-off-sized negative eigenvalues are
    // accepted and clamped to zero.
    let min_eigenvalue = values.last().copied().unwrap_or(0.0);
    if min_eigenvalue < -1.0e-8 * max_abs {
        return Err(RandomError::NotPositiveSemiDefinite { min_eigenvalue });
    }
    for v in &mut values {
        if *v < 0.0 {
            *v = 0.0;
        }
    }

    let trace: f64 = values.iter().sum();
    let target = trace * (1.0 - tol);
    let mut keep = 0;
    let mut accumulated = 0.0;
    for v in values.iter().take(n_modes) {
        accumulated += *v;
        keep += 1;
        if accumulated >= target {
            break;
        }
    }
    // With a zero trace the loop above keeps one mode; never keep none.
    keep = keep.max(1).min(n_modes);

    Ok(KlExpansion {
        eigenvalues: values[..keep].to_vec(),
        modes: modes[..keep].to_vec(),
        mean: vec![0.0; n],
    })
}

/// Cyclic Jacobi eigensolver for a symmetric row-major matrix.
///
/// Returns eigenvalues and eigenvectors stored row-major by column
/// (`vectors[i * n + k]` is component `i` of eigenvector `k`).
fn jacobi_eigen(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i * n + i] * a[i * n + i];
            for j in i + 1..n {
                off += a[i * n + j] * a[i * n + j];
            }
        }
        if off <= 1.0e-30 * diag.max(1.0) {
            break;
        }

        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    1.0 / (tau - (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    let np = c * akp - s * akq;
                    let nq = s * akp + c * akq;
                    a[k * n + p] = np;
                    a[p * n + k] = np;
                    a[k * n + q] = nq;
                    a[q * n + k] = nq;
                }

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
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
    }

    let values = (0..n).map(|i| a[i * n + i]).collect();
    (values, v)
}

/// One realisation from a KL expansion: `mean + sum sqrt(lambda_k) xi_k phi_k`.
///
/// `std_normal` supplies the standard normal coordinates `xi`. Extra entries
/// are ignored and missing entries are treated as zero.
pub fn sample(kl: &KlExpansion, std_normal: &[f64]) -> Vec<f64> {
    let mut out = kl.mean.clone();
    let count = kl.modes.len().min(std_normal.len());
    for k in 0..count {
        let lambda = kl.eigenvalues.get(k).copied().unwrap_or(0.0);
        if lambda <= 0.0 {
            continue;
        }
        let amp = lambda.sqrt() * std_normal[k];
        let mode = &kl.modes[k];
        for (i, value) in out.iter_mut().enumerate() {
            *value += amp * mode.get(i).copied().unwrap_or(0.0);
        }
    }
    out
}

/// `n_realisations` independent realisations from `kl`, driven by a
/// deterministic RNG seeded with `seed`.
///
/// The same seed always yields the identical sequence. Each call constructs a
/// fresh generator, so calls do not share state.
pub fn sample_seeded(kl: &KlExpansion, seed: u64, n_realisations: usize) -> Vec<Vec<f64>> {
    let mut rng = Xoshiro256::from_seed(seed);
    (0..n_realisations)
        .map(|_| {
            let z: Vec<f64> = (0..kl.modes.len()).map(|_| rng.next_normal()).collect();
            sample(kl, &z)
        })
        .collect()
}

/// Conditional mean (simple kriging) of the field given measured values.
///
/// `coords` must have one entry per field point; `measured` pairs are
/// `(node index, value)`. The prior covariance is reconstructed from the
/// retained KL modes:
///
/// ```text
/// C_ij = sum_k lambda_k phi_k(i) phi_k(j)
/// ```
///
/// The returned vector is the conditional expectation at every point. With
/// the full spectrum (`tol == 0`) measured values are reproduced exactly.
pub fn conditional(
    kl: &KlExpansion,
    coords: &[[f64; 3]],
    measured: &[(usize, f64)],
) -> Result<Vec<f64>, RandomError> {
    let n = kl.mean.len();
    if coords.len() != n {
        return Err(RandomError::CoordMismatch {
            coords: coords.len(),
            field: n,
        });
    }
    if measured.is_empty() {
        return Ok(kl.mean.clone());
    }

    // Last value wins for duplicate indices; keep the first-seen order so the
    // result is independent of hash iteration order.
    let mut indices: Vec<usize> = Vec::new();
    let mut values: Vec<f64> = Vec::new();
    for &(index, value) in measured {
        if index >= n {
            return Err(RandomError::IndexOutOfBounds { index, len: n });
        }
        if let Some(pos) = indices.iter().position(|&i| i == index) {
            values[pos] = value;
        } else {
            indices.push(index);
            values.push(value);
        }
    }

    let m = indices.len();
    // Prior covariance from the KL modes (n x n).
    let mut covariance = vec![0.0; n * n];
    for k in 0..kl.modes.len() {
        let lambda = kl.eigenvalues.get(k).copied().unwrap_or(0.0);
        if lambda <= 0.0 {
            continue;
        }
        let mode = &kl.modes[k];
        for i in 0..n {
            let li = lambda * mode.get(i).copied().unwrap_or(0.0);
            for j in 0..n {
                covariance[i * n + j] += li * mode.get(j).copied().unwrap_or(0.0);
            }
        }
    }

    // Kriging matrix K (m x m) and right-hand side B (m x n).
    let mut k_mat = vec![0.0; m * m];
    for a in 0..m {
        for b in 0..m {
            k_mat[a * m + b] = covariance[indices[a] * n + indices[b]];
        }
    }
    let mut rhs = vec![0.0; m * n];
    for a in 0..m {
        for j in 0..n {
            rhs[a * n + j] = covariance[indices[a] * n + j];
        }
    }

    let solution = solve_many(&mut k_mat, &mut rhs, m, n)?;

    let residual: Vec<f64> = (0..m)
        .map(|a| values[a] - kl.mean.get(indices[a]).copied().unwrap_or(0.0))
        .collect();

    let mut out = kl.mean.clone();
    for j in 0..n {
        let mut delta = 0.0;
        for a in 0..m {
            delta += residual[a] * solution[a * n + j];
        }
        out[j] += delta;
    }
    Ok(out)
}

/// Solve `A X = B` for `X` (both row-major, `A` is `m x m`, `B` is `m x nrhs`)
/// with partial-pivoting Gaussian elimination.
fn solve_many(
    a: &mut [f64],
    b: &mut [f64],
    m: usize,
    nrhs: usize,
) -> Result<Vec<f64>, RandomError> {
    if m == 0 {
        return Ok(Vec::new());
    }
    let scale = a.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    let pivot_tol = 1.0e-14 * scale.max(1.0);

    for col in 0..m {
        let mut pivot = col;
        let mut best = a[col * m + col].abs();
        for row in col + 1..m {
            let candidate = a[row * m + col].abs();
            if candidate > best {
                best = candidate;
                pivot = row;
            }
        }
        if best <= pivot_tol {
            return Err(RandomError::SingularSystem);
        }
        if pivot != col {
            for j in 0..m {
                a.swap(col * m + j, pivot * m + j);
            }
            for j in 0..nrhs {
                b.swap(col * nrhs + j, pivot * nrhs + j);
            }
        }

        let diag = a[col * m + col];
        for row in col + 1..m {
            let factor = a[row * m + col] / diag;
            if factor == 0.0 {
                continue;
            }
            a[row * m + col] = 0.0;
            for j in col + 1..m {
                a[row * m + j] -= factor * a[col * m + j];
            }
            for j in 0..nrhs {
                b[row * nrhs + j] -= factor * b[col * nrhs + j];
            }
        }
    }

    // Back substitution.
    let mut x = vec![0.0; m * nrhs];
    for row in (0..m).rev() {
        for j in 0..nrhs {
            let mut sum = b[row * nrhs + j];
            for k in row + 1..m {
                sum -= a[row * m + k] * x[k * nrhs + j];
            }
            x[row * nrhs + j] = sum / a[row * m + row];
        }
    }
    Ok(x)
}

/// Write a nodal random field as a CalculiX-style `.dat` table.
///
/// `values` holds one value per node of `model`, in `model.nodes` order. The
/// numeric line format is the one used by `../src/writerandomfield.f`:
///
/// ```text
/// (1x, i3.3, 6x, e13.4)
/// ```
///
/// i.e. a blank, a three-digit mode/row number, six spaces and a Fortran
/// `e13.4` value (`0.6512E+00`). The original routine prints one line per
/// mode with its eigenvalue and cumulative reliability; here the row number is
/// the 1-based node ordinal (the design-variable order) and the value is the
/// field. The header is `SPECTRAL DECOMPOSITION OF RANDOMFIELD` followed by a
/// `NODE        VALUE` column line, so the file is a valid CalculiX `.dat`
/// fragment.
pub fn write_field(path: &Path, model: &Model, values: &[f64]) -> io::Result<()> {
    if values.len() != model.nodes.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "write_field: {} values for {} nodes",
                values.len(),
                model.nodes.len()
            ),
        ));
    }
    let mut out = String::new();
    out.push_str("\n SPECTRAL DECOMPOSITION OF RANDOMFIELD\n");
    out.push_str("NODE        VALUE\n\n");
    for (i, value) in values.iter().enumerate() {
        let _ = writeln!(out, " {:03}      {}", i + 1, fortran_e13_4(*value));
    }
    fs::write(path, out)
}

/// Fortran `E13.4` formatting: `0.ddddE+ee`, right-aligned to 13 columns.
fn fortran_e13_4(value: f64) -> String {
    if !value.is_finite() {
        return format!("{value:>13}");
    }
    if value == 0.0 {
        return format!("{:>13}", "0.0000E+00");
    }
    let sign = if value < 0.0 { "-" } else { "" };
    let magnitude = value.abs();
    let mut exponent = magnitude.log10().floor() as i32 + 1;
    let mantissa = magnitude / 10f64.powi(exponent);
    let mut digits = (mantissa * 10_000.0).round() as i64;
    if digits >= 10_000 {
        digits /= 10;
        exponent += 1;
    }
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let text = format!(
        "{sign}0.{digits:04}E{exp_sign}{:02}",
        exponent.unsigned_abs()
    );
    format!("{text:>13}")
}

/// Deterministic `xoshiro256**` generator, seeded through SplitMix64.
///
/// Own implementation (no external dependency) so random field generation is
/// reproducible and independent of the platform's `rand` implementation.
#[derive(Debug, Clone)]
struct Xoshiro256 {
    state: [u64; 4],
}

impl Xoshiro256 {
    fn from_seed(seed: u64) -> Self {
        let mut z = seed;
        let mut state = [0u64; 4];
        for slot in &mut state {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            *slot = x ^ (x >> 31);
        }
        // All-zero state is forbidden for xoshiro; SplitMix cannot produce it
        // in practice, guard defensively.
        if state == [0; 4] {
            state = [1, 0, 0, 0];
        }
        Self { state }
    }

    fn next_u64(&mut self) -> u64 {
        let result = self.state[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.state[1] << 17;
        self.state[2] ^= self.state[0];
        self.state[3] ^= self.state[1];
        self.state[1] ^= self.state[2];
        self.state[0] ^= self.state[3];
        self.state[2] ^= t;
        self.state[3] = self.state[3].rotate_left(45);
        result
    }

    /// Uniform in `[0, 1)` with 53 random bits.
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Standard normal via the polar Box–Muller transform of
    /// `../src/randomval.f`.
    fn next_normal(&mut self) -> f64 {
        loop {
            let v1 = 2.0 * self.next_f64() - 1.0;
            let v2 = 2.0 * self.next_f64() - 1.0;
            let rsq = v1 * v1 + v2 * v2;
            if rsq >= 1.0 || rsq <= 0.0 {
                continue;
            }
            let fac = (-2.0 * rsq.ln() / rsq).sqrt();
            return v1 * fac;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn covariance_at_zero_is_variance() {
        let covs = [
            Covariance::Exponential {
                variance: 4.0,
                correlation_length: 2.0,
            },
            Covariance::Gaussian {
                variance: 4.0,
                correlation_length: 2.0,
            },
            Covariance::Spherical {
                variance: 4.0,
                correlation_length: 2.0,
            },
            Covariance::Nugget {
                variance: 3.0,
                nugget: 1.0,
            },
        ];
        for cov in covs {
            assert!((cov.value(0.0) - cov.variance()).abs() < 1e-15);
        }
    }

    #[test]
    fn gaussian_matches_calculix_formula() {
        let cov = Covariance::Gaussian {
            variance: 0.01,
            correlation_length: 2.0,
        };
        let expected = 0.01 * (-(3.5_f64 / 2.0).powi(2)).exp();
        assert!((cov.value(3.5) - expected).abs() < 1e-16);
    }

    #[test]
    fn spherical_has_compact_support() {
        let cov = Covariance::Spherical {
            variance: 1.0,
            correlation_length: 2.0,
        };
        assert!((cov.value(0.0) - 1.0).abs() < 1e-15);
        assert!((cov.value(2.0)).abs() < 1e-15);
        assert_eq!(cov.value(2.5), 0.0);
        assert!((cov.value(1.0) - (1.0 - 0.75 + 0.0625)).abs() < 1e-15);
    }

    #[test]
    fn nugget_is_white_noise() {
        let cov = Covariance::Nugget {
            variance: 3.0,
            nugget: 0.5,
        };
        assert_eq!(cov.value(0.0), 3.5);
        assert_eq!(cov.value(1e-12), 0.0);
    }

    #[test]
    fn fortran_format_matches_reference_style() {
        assert_eq!(fortran_e13_4(0.6512), "   0.6512E+00");
        assert_eq!(fortran_e13_4(-0.6512), "  -0.6512E+00");
        assert_eq!(fortran_e13_4(0.0), "   0.0000E+00");
        assert_eq!(fortran_e13_4(12.5), "   0.1250E+02");
    }
}
