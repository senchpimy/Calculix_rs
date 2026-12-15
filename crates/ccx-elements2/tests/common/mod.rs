//! Shared helpers for the integration tests.
//!
//! Not every test file uses every helper; keep the allow attributes local.
#![allow(dead_code)]

use ccx_model::{Elastic, ElasticType, Material};

/// Steel-like material used across the tests.
pub fn steel() -> Material {
    Material {
        name: "STEEL".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        density: Some(7.8e-9),
        ..Material::default()
    }
}

/// Assemble dense element matrices into a global matrix.
///
/// `blocks` contains, per element, the global dof numbers of its local dofs
/// (in local order) and the local matrix.
pub fn assemble(n: usize, blocks: &[(Vec<usize>, Vec<f64>)]) -> Vec<f64> {
    let mut k = vec![0.0; n * n];
    for (map, ke) in blocks {
        let m = map.len();
        assert_eq!(ke.len(), m * m);
        for i in 0..m {
            for j in 0..m {
                k[map[i] * n + map[j]] += ke[i * m + j];
            }
        }
    }
    k
}

/// `k * u`.
pub fn matvec(k: &[f64], u: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            out[i] += k[i * n + j] * u[j];
        }
    }
    out
}

/// Solve `K u = f` by Gauss elimination with partial pivoting.
///
/// The matrices in these tests are small (a few dozen dofs). Panics on a
/// singular system, which is exactly what a test wants.
pub fn solve(k: &[f64], f: &[f64], n: usize) -> Vec<f64> {
    let mut a = k.to_vec();
    let mut b = f.to_vec();
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col * n + col].abs();
        for r in (col + 1)..n {
            let v = a[r * n + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        assert!(best > 1e-300, "singular system at column {col}");
        if piv != col {
            for j in 0..n {
                a.swap(col * n + j, piv * n + j);
            }
            b.swap(col, piv);
        }
        let pivot = a[col * n + col];
        for r in (col + 1)..n {
            let factor = a[r * n + col] / pivot;
            if factor == 0.0 {
                continue;
            }
            for j in col..n {
                a[r * n + j] -= factor * a[col * n + j];
            }
            b[r] -= factor * b[col];
        }
    }
    let mut u = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i * n + j] * u[j];
        }
        u[i] = s / a[i * n + i];
    }
    u
}

/// Sum of the diagonal block of one displacement component of a mass
/// matrix (i.e. the total mass).
pub fn component_mass(m: &[f64], nnode: usize, dofs: usize, comp: usize) -> f64 {
    let ndof = nnode * dofs;
    let mut s = 0.0;
    for a in 0..nnode {
        for b in 0..nnode {
            s += m[(a * dofs + comp) * ndof + (b * dofs + comp)];
        }
    }
    s
}

/// Relative error between two numbers (`|a-b|/max(|b|, tiny)`).
pub fn rel_err(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// Numerical rank of a dense square matrix (Gaussian elimination with
/// partial pivoting). Entries smaller than `1e-9 * max|a|` are treated as
/// zero, which separates the physical zero modes from round-off.
pub fn matrix_rank(a: &[f64], n: usize) -> usize {
    let mut m = a.to_vec();
    let scale = m.iter().fold(0.0_f64, |s, v| s.max(v.abs())).max(1.0);
    let tol = 1e-9 * scale;
    let mut row = 0usize;
    for col in 0..n {
        let mut piv = row;
        let mut best = 0.0_f64;
        for r in row..n {
            let v = m[r * n + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best <= tol {
            continue;
        }
        if piv != row {
            for j in 0..n {
                m.swap(row * n + j, piv * n + j);
            }
        }
        let pivot = m[row * n + col];
        for r in (row + 1)..n {
            let factor = m[r * n + col] / pivot;
            if factor == 0.0 {
                continue;
            }
            for j in col..n {
                m[r * n + j] -= factor * m[row * n + j];
            }
        }
        row += 1;
        if row == n {
            break;
        }
    }
    row
}
