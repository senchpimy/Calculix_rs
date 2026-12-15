//! Minimal sparse linear algebra for the pressure Poisson equation.
//!
//! Only a symmetric positive definite CSR matrix and a Jacobi-preconditioned
//! conjugate-gradient solver are needed; adding an external linear algebra
//! crate for this would violate the porting rules.

/// Compressed sparse row matrix with symmetric storage.
#[derive(Debug, Clone)]
pub(crate) struct Csr {
    /// Row pointers (`n + 1` entries).
    pub(crate) start: Vec<usize>,
    /// Column indices.
    pub(crate) col: Vec<usize>,
    /// Non-zero values.
    pub(crate) val: Vec<f64>,
    /// Diagonal entries.
    pub(crate) diag: Vec<f64>,
}

impl Csr {
    /// Build a CSR matrix from per-row `(column, value)` lists.
    ///
    /// Duplicate entries are summed and explicit zeros are dropped.
    pub(crate) fn from_rows(rows: Vec<Vec<(usize, f64)>>) -> Self {
        let n = rows.len();
        let mut start = Vec::with_capacity(n + 1);
        let mut col = Vec::new();
        let mut val = Vec::new();
        let mut diag = vec![0.0; n];
        start.push(0);
        for (i, mut row) in rows.into_iter().enumerate() {
            row.sort_by_key(|&(j, _)| j);
            let mut k = 0;
            while k < row.len() {
                let j = row[k].0;
                let mut sum = row[k].1;
                k += 1;
                while k < row.len() && row[k].0 == j {
                    sum += row[k].1;
                    k += 1;
                }
                if sum != 0.0 {
                    if i == j {
                        diag[i] = sum;
                    }
                    col.push(j);
                    val.push(sum);
                }
            }
            start.push(col.len());
        }
        Self {
            start,
            col,
            val,
            diag,
        }
    }

    /// `y = A x`.
    pub(crate) fn mul(&self, x: &[f64], y: &mut [f64]) {
        for (i, yi) in y.iter_mut().enumerate() {
            let mut s = 0.0;
            for k in self.start[i]..self.start[i + 1] {
                s += self.val[k] * x[self.col[k]];
            }
            *yi = s;
        }
    }

    /// Iterate over `(column, value)` of row `i`.
    pub(crate) fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.start[i]..self.start[i + 1]).map(|k| (self.col[k], self.val[k]))
    }
}

/// Jacobi-preconditioned conjugate gradient.
///
/// Solves `A x = b` in place, starting from the supplied `x`.  Returns the
/// number of iterations on success and the final relative residual on
/// failure.
pub(crate) fn conjugate_gradient(
    a: &Csr,
    b: &[f64],
    x: &mut [f64],
    rtol: f64,
    max_iter: usize,
) -> Result<usize, f64> {
    let n = b.len();
    let mut r = vec![0.0; n];
    a.mul(x, &mut r);
    for (ri, bi) in r.iter_mut().zip(b) {
        *ri = *bi - *ri;
    }
    let bnorm = b.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
    let mut rel = r.iter().map(|v| v * v).sum::<f64>().sqrt() / bnorm;
    if rel <= rtol {
        return Ok(0);
    }
    // z = M^-1 r with the Jacobi preconditioner.
    let mut z = vec![0.0; n];
    for i in 0..n {
        z[i] = if a.diag[i] != 0.0 {
            r[i] / a.diag[i]
        } else {
            r[i]
        };
    }
    let mut p = z.clone();
    let mut rz = r.iter().zip(&z).map(|(ri, zi)| ri * zi).sum::<f64>();
    let mut ap = vec![0.0; n];
    for it in 0..max_iter {
        a.mul(&p, &mut ap);
        let pap = p.iter().zip(&ap).map(|(pi, api)| pi * api).sum::<f64>();
        if pap <= 0.0 || !pap.is_finite() {
            return Err(rel);
        }
        let alpha = rz / pap;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        rel = r.iter().map(|v| v * v).sum::<f64>().sqrt() / bnorm;
        if rel <= rtol {
            return Ok(it + 1);
        }
        for i in 0..n {
            z[i] = if a.diag[i] != 0.0 {
                r[i] / a.diag[i]
            } else {
                r[i]
            };
        }
        let rz_new = r.iter().zip(&z).map(|(ri, zi)| ri * zi).sum::<f64>();
        let beta = rz_new / rz;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    Err(rel)
}
