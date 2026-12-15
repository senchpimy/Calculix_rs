//! Sparse symmetric (complex) linear algebra for the electromagnetic system.
//!
//! The assembled electromagnetic operator is symmetric in exact arithmetic
//! (this is why `../doc/CalculiX.tex` introduces `V = dv/dt`: "This guarantees
//! that the resulting matrices will be symmetric"), so it is stored as a
//! skyline (profile) matrix and factorised as `L D L^T` without pivoting.
//! The unknown ordering is produced by a reverse Cuthill-McKee pass, which
//! keeps the profile small for the regular meshes used by the tests.

use crate::complex::Complex;

/// Lower-triangular skyline storage of a complex symmetric matrix.
///
/// Row `i` holds the entries of columns `lo[i] ..= i`.
#[derive(Debug, Clone)]
pub(crate) struct Skyline {
    n: usize,
    lo: Vec<usize>,
    a: Vec<Vec<Complex>>,
}

impl Skyline {
    /// Allocate a zeroed matrix with the given row profile.
    pub(crate) fn with_profile(lo: Vec<usize>) -> Self {
        let n = lo.len();
        let a = lo
            .iter()
            .enumerate()
            .map(|(i, &l)| vec![Complex::ZERO; i - l + 1])
            .collect();
        Self { n, lo, a }
    }

    /// Number of stored entries (including the diagonal).
    pub(crate) fn nnz(&self) -> usize {
        self.a.iter().map(Vec::len).sum()
    }

    /// Number of equations.
    pub(crate) fn n(&self) -> usize {
        self.n
    }

    /// Adds `value` to entry `(i, j)`, which must be inside the profile.
    pub(crate) fn add(&mut self, i: usize, j: usize, value: Complex) {
        let (r, c) = if i >= j { (i, j) } else { (j, i) };
        debug_assert!(c >= self.lo[r], "add outside the skyline profile");
        self.a[r][c - self.lo[r]] += value;
    }

    /// Entry `(i, j)` of the symmetric matrix.
    pub(crate) fn get(&self, i: usize, j: usize) -> Complex {
        let (r, c) = if i >= j { (i, j) } else { (j, i) };
        if c < self.lo[r] {
            Complex::ZERO
        } else {
            self.a[r][c - self.lo[r]]
        }
    }

    /// Zeros entry `(i, j)` of the symmetric matrix.
    pub(crate) fn set_zero(&mut self, i: usize, j: usize) {
        let (r, c) = if i >= j { (i, j) } else { (j, i) };
        if c >= self.lo[r] {
            self.a[r][c - self.lo[r]] = Complex::ZERO;
        }
    }

    /// Sets the diagonal entry of row `i`.
    pub(crate) fn set_diagonal(&mut self, i: usize, value: Complex) {
        let l = self.lo[i];
        self.a[i][i - l] = value;
    }

    /// `y = A x` using the symmetric storage.
    pub(crate) fn mul_vec(&self, x: &[Complex]) -> Vec<Complex> {
        let mut y = vec![Complex::ZERO; self.n];
        for i in 0..self.n {
            let l = self.lo[i];
            let row = &self.a[i];
            for (k, &aij) in row.iter().enumerate() {
                let j = l + k;
                y[i] += aij * x[j];
                if j != i {
                    y[j] += aij * x[i];
                }
            }
        }
        y
    }

    /// In-place `L D L^T` factorisation without pivoting.
    ///
    /// On success the strict lower part holds `L` and the returned vector the
    /// diagonal `D`. On failure the equation index of the offending pivot is
    /// returned together with the factorisation state (which must be
    /// discarded).
    pub(crate) fn factor(&mut self) -> Result<Vec<Complex>, usize> {
        let n = self.n;
        let mut d = vec![Complex::ZERO; n];
        let mut max_diag: f64 = 0.0;
        for i in 0..n {
            max_diag = max_diag.max(self.get(i, i).abs());
        }
        let floor = if max_diag > 0.0 {
            max_diag * 1e-13
        } else {
            0.0
        };
        for i in 0..n {
            let lo_i = self.lo[i];
            for j in lo_i..i {
                let lo_j = self.lo[j];
                let k0 = if lo_i > lo_j { lo_i } else { lo_j };
                let mut sum = self.a[i][j - lo_i];
                {
                    let row_i = &self.a[i];
                    let row_j = &self.a[j];
                    for k in k0..j {
                        sum -= row_i[k - lo_i] * d[k] * row_j[k - lo_j];
                    }
                }
                self.a[i][j - lo_i] = sum / d[j];
            }
            let mut diag = self.a[i][i - lo_i];
            {
                let row_i = &self.a[i];
                for k in lo_i..i {
                    let l = row_i[k - lo_i];
                    diag -= l * d[k] * l;
                }
            }
            self.a[i][i - lo_i] = diag;
            if !diag.is_finite() || diag.abs() <= floor {
                // A pivot below round-off of the largest diagonal entry means
                // the matrix is rank deficient.
                return Err(i);
            }
            d[i] = diag;
        }
        Ok(d)
    }

    /// Solves `A x = b` with the factors produced by [`Skyline::factor`].
    pub(crate) fn solve_factored(&self, d: &[Complex], b: &[Complex]) -> Vec<Complex> {
        let mut x = b.to_vec();
        for i in 0..self.n {
            let l = self.lo[i];
            let row = &self.a[i];
            let mut acc = x[i];
            for (k, &lij) in row.iter().enumerate().take(i - l) {
                acc -= lij * x[l + k];
            }
            x[i] = acc;
        }
        for (xi, di) in x.iter_mut().zip(d.iter()) {
            *xi = *xi / *di;
        }
        for i in (0..self.n).rev() {
            let l = self.lo[i];
            let xi = x[i];
            let row = &self.a[i];
            for (k, &lij) in row.iter().enumerate().take(i - l) {
                x[l + k] -= lij * xi;
            }
        }
        x
    }
}

/// Reverse Cuthill-McKee ordering of an undirected graph.
///
/// `adj` holds the node adjacency (a node may list itself; duplicates are
/// ignored by the caller). Returns the new sequence of old node indices.
pub(crate) fn rcm(n: usize, adj: &[Vec<usize>]) -> Vec<usize> {
    let mut degree: Vec<usize> = adj.iter().map(Vec::len).collect();
    for d in degree.iter_mut() {
        *d = d.saturating_sub(1); // ignore self loops if present
    }
    let mut visited = vec![false; n];
    let mut order: Vec<usize> = Vec::with_capacity(n);

    // Start with the lowest-degree node of each connected component, as in
    // the classic RCM algorithm.
    let mut starts: Vec<usize> = (0..n).collect();
    starts.sort_by_key(|&i| (degree[i], i));
    for start in starts {
        if visited[start] {
            continue;
        }
        // BFS levels.
        let mut level = vec![usize::MAX; n];
        level[start] = 0;
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(start);
        visited[start] = true;
        let mut component = Vec::new();
        while let Some(u) = queue.pop_front() {
            component.push(u);
            let mut nbrs: Vec<usize> = adj[u].iter().copied().filter(|&v| v != u).collect();
            nbrs.sort_by_key(|&v| (degree[v], v));
            nbrs.dedup();
            for v in nbrs {
                if !visited[v] {
                    visited[v] = true;
                    level[v] = level[u] + 1;
                    queue.push_back(v);
                }
            }
        }
        component.sort_by_key(|&i| (level[i], degree[i], i));
        order.extend(component);
    }
    order.reverse();
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_factor_solve(a: &[[Complex; 3]; 3], b: &[Complex; 3]) -> [Complex; 3] {
        // Gauss elimination with partial pivoting, independent of Skyline.
        let n = 3;
        let mut m = [[Complex::ZERO; 4]; 3];
        for i in 0..n {
            for j in 0..n {
                m[i][j] = a[i][j];
            }
            m[i][3] = b[i];
        }
        for c in 0..n {
            let mut p = c;
            for r in c + 1..n {
                if m[r][c].abs() > m[p][c].abs() {
                    p = r;
                }
            }
            m.swap(c, p);
            for r in c + 1..n {
                let f = m[r][c] / m[c][c];
                for k in c..4 {
                    m[r][k] -= f * m[c][k];
                }
            }
        }
        let mut x = [Complex::ZERO; 3];
        for i in (0..n).rev() {
            let mut s = m[i][3];
            for j in i + 1..n {
                s -= m[i][j] * x[j];
            }
            x[i] = s / m[i][i];
        }
        x
    }

    #[test]
    fn solves_small_system() {
        let mut m = Skyline::with_profile(vec![0, 0, 1]);
        let a = [
            [
                Complex::new(4.0, 1.0),
                Complex::new(1.0, -1.0),
                Complex::ZERO,
            ],
            [
                Complex::new(1.0, -1.0),
                Complex::new(5.0, 0.5),
                Complex::new(2.0, 0.0),
            ],
            [
                Complex::ZERO,
                Complex::new(2.0, 0.0),
                Complex::new(6.0, -2.0),
            ],
        ];
        for (i, row) in a.iter().enumerate() {
            for (j, value) in row.iter().enumerate().take(i + 1) {
                if *value != Complex::ZERO {
                    m.add(i, j, *value);
                }
            }
        }
        let b = [
            Complex::new(1.0, 0.0),
            Complex::new(0.0, 1.0),
            Complex::new(2.0, 2.0),
        ];
        let d = m.factor().unwrap();
        let x = m.solve_factored(&d, &b);
        for i in 0..3 {
            let exact = dense_factor_solve(&a, &b);
            assert!((x[i].re - exact[i].re).abs() < 1e-12, "row {i}");
            assert!((x[i].im - exact[i].im).abs() < 1e-12, "row {i}");
        }
    }

    #[test]
    fn detects_singular_system() {
        // Second equation is a copy of the first one.
        let lo = vec![0, 0];
        let mut m = Skyline::with_profile(lo);
        m.add(0, 0, Complex::ONE);
        m.add(1, 0, Complex::ONE);
        m.add(1, 1, Complex::ONE);
        assert!(m.factor().is_err());
    }

    #[test]
    fn rcm_keeps_the_bandwidth_of_a_chain() {
        let n = 20;
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for i in 0..n - 1 {
            adj[i].push(i + 1);
            adj[i + 1].push(i);
        }
        let order = rcm(n, &adj);
        assert_eq!(order.len(), n);
        let mut rank = vec![0usize; n];
        for (new, &old) in order.iter().enumerate() {
            rank[old] = new;
        }
        let bandwidth = (0..n - 1).map(|i| rank[i].abs_diff(rank[i + 1])).max();
        assert_eq!(bandwidth, Some(1), "chain profile: {order:?}");
    }

    #[test]
    fn rcm_visits_every_node_of_disconnected_graphs() {
        let adj = vec![vec![0usize], vec![1], vec![2]];
        let mut order = rcm(3, &adj);
        order.sort_unstable();
        assert_eq!(order, vec![0, 1, 2]);
    }
}
