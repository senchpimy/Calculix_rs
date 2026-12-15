//! Sparse direct solution of symmetric positive definite systems.
//!
//! The global stiffness matrix is symmetric positive definite after the
//! boundary conditions and multi-point constraints have been eliminated (the
//! remaining rigid-body modes must be constrained by the deck).  For such
//! systems an `L D Lᵀ` factorisation needs no pivoting: the pivots of an SPD
//! matrix are strictly positive, and a non-positive pivot therefore proves
//! that the reduced system is singular (or indefinite) and is reported as
//! [`SolveError::Singular`].
//!
//! # Algorithm
//!
//! 1. The fill-reducing order is computed with **nested dissection** on the
//!    graph of the matrix (see [`nested_dissection`]).  Nested dissection is
//!    used because it produces the `O(n^{4/3})` fill of an optimal ordering on
//!    three-dimensional meshes with an `O(n log n)` setup cost; the
//!    bandwidth-oriented [`reverse_cuthill_mckee`] and the exact
//!    [`minimum_degree`] heuristic are also provided and tested on small
//!    graphs, where their bookkeeping is affordable.
//! 2. The matrix is factorised with a left-looking column `L D Lᵀ` algorithm.
//!    The sparsity pattern of `L` is computed on the fly: column `j` receives
//!    the contributions of all previously computed columns `k` with
//!    `L(j,k) ≠ 0` and of the original column `j`.
//! 3. The factor is applied with a forward substitution, a diagonal scaling
//!    and a backward substitution.
//!
//! `solve_ldlt` reads the symmetric matrix through [`SparseMatrix::row`], so
//! it does not care that both triangles are stored.
//!
//! # Original sources
//!
//! CalculiX delegates the direct solution to SPOOLES (`src/spooles.c`),
//! PARDISO (`src/pardiso.c`) or PaStiX (`src/pastix.c`); all of them perform
//! an `L D Lᵀ`/`L Lᵀ` factorisation with a fill-reducing ordering and no
//! pivoting for the symmetric stiffness matrix.  This module reproduces that
//! contract (ordering + unpivoted factorisation + singularity detection)
//! without the external libraries.

use std::cmp::Reverse;
use std::collections::{BTreeSet, BinaryHeap};

use crate::{SolveError, sparse::SparseMatrix};

/// Relative pivot threshold used to declare a system singular.
///
/// A pivot smaller than `max|A_ii| * PIVOT_TOLERANCE` is treated as zero.  It
/// matches the threshold of the dense Cholesky path in [`crate::solve::solve_dense`], so
/// both direct solvers detect the same rigid-body mechanisms.
pub const PIVOT_TOLERANCE: f64 = 1e-14;

/// Symmetric adjacency (excluding the diagonal) of the matrix pattern.
fn adjacency(matrix: &SparseMatrix) -> Vec<Vec<usize>> {
    let n = matrix.n();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, neighbours) in adj.iter_mut().enumerate() {
        for (j, value) in matrix.row(i) {
            if j != i && value != 0.0 {
                neighbours.push(j);
            }
        }
        neighbours.sort_unstable();
        neighbours.dedup();
    }
    adj
}

/// Reverse Cuthill–McKee ordering.
///
/// Returns a permutation `perm` with `perm[new] = old`: the matrix is
/// reordered so that the new index `k` refers to the old unknown `perm[k]`.
/// Every connected component is started from a pseudo-peripheral node (two
/// breadth-first searches), the levels are ordered by increasing degree and
/// the resulting sequence is reversed, as in the classical RCM algorithm.
pub fn reverse_cuthill_mckee(n: usize, adjacency: &[Vec<usize>]) -> Vec<usize> {
    let mut visited = vec![false; n];
    let mut stamp = vec![0u32; n];
    let mut counter = 0u32;
    let mut perm = Vec::with_capacity(n);

    for start in 0..n {
        if visited[start] {
            continue;
        }
        // Pseudo-peripheral node: two BFS searches, each ending at the last
        // node of the deepest level.
        counter += 1;
        let first = bfs_farthest(adjacency, start, &mut stamp, counter);
        counter += 1;
        let root = bfs_farthest(adjacency, first, &mut stamp, counter);

        // Level structure from the pseudo-peripheral root.
        let mut levels: Vec<Vec<usize>> = Vec::new();
        let mut frontier = vec![root];
        visited[root] = true;
        while !frontier.is_empty() {
            let mut next = Vec::new();
            for &node in &frontier {
                for &other in &adjacency[node] {
                    if !visited[other] {
                        visited[other] = true;
                        next.push(other);
                    }
                }
            }
            levels.push(frontier);
            frontier = next;
        }
        let mut component = Vec::new();
        for mut level in levels {
            level.sort_unstable_by_key(|&node| (adjacency[node].len(), node));
            component.extend(level);
        }
        component.reverse();
        perm.extend(component);
    }
    perm
}

/// Breadth-first search returning the last node of the deepest level.
fn bfs_farthest(adjacency: &[Vec<usize>], start: usize, stamp: &mut [u32], mark: u32) -> usize {
    let mut last = start;
    let mut frontier = vec![start];
    stamp[start] = mark;
    while !frontier.is_empty() {
        last = *frontier.last().unwrap_or(&start);
        let mut next = Vec::new();
        for &node in &frontier {
            for &other in &adjacency[node] {
                if stamp[other] != mark {
                    stamp[other] = mark;
                    next.push(other);
                }
            }
        }
        frontier = next;
    }
    last
}

/// Minimum degree ordering.
///
/// At every step the active node with the smallest current degree is
/// eliminated; its active neighbours are connected pairwise, which models the
/// fill created by the elimination.  Ties are broken by node number so the
/// ordering is deterministic.
///
/// This is the classical exact minimum-degree heuristic.  On large
/// three-dimensional meshes the bookkeeping of the fill edges dominates, so
/// [`solve_ldlt`] uses [`nested_dissection`] instead; minimum degree remains a
/// reference ordering and is tested on small graphs.
pub fn minimum_degree(n: usize, adjacency: &[Vec<usize>]) -> Vec<usize> {
    let mut adj: Vec<BTreeSet<usize>> = adjacency
        .iter()
        .map(|neighbours| neighbours.iter().copied().collect())
        .collect();
    let mut heap: BinaryHeap<Reverse<(usize, usize)>> = (0..n)
        .map(|node| Reverse((adj[node].len(), node)))
        .collect();
    let mut eliminated = vec![false; n];
    let mut order = Vec::with_capacity(n);

    while let Some(Reverse((degree, node))) = heap.pop() {
        if eliminated[node] || degree != adj[node].len() {
            continue;
        }
        eliminated[node] = true;
        order.push(node);
        let neighbours: Vec<usize> = adj[node].iter().copied().collect();
        for (position, &a) in neighbours.iter().enumerate() {
            adj[a].remove(&node);
            for &b in &neighbours[position + 1..] {
                if adj[a].insert(b) {
                    adj[b].insert(a);
                    heap.push(Reverse((adj[a].len(), a)));
                    heap.push(Reverse((adj[b].len(), b)));
                }
            }
        }
        adj[node].clear();
        for &a in &neighbours {
            heap.push(Reverse((adj[a].len(), a)));
        }
    }
    order
}

/// Graphs up to this size are ordered directly inside the nested dissection.
const DISSECTION_LEAF: usize = 16;

/// Nested-dissection ordering.
///
/// The graph is split recursively: a breadth-first search from a
/// pseudo-peripheral node of the current subgraph is used, the middle BFS
/// level is removed as a separator and the two sides are ordered recursively
/// before the separator.  Disconnected subgraphs are split into components
/// first.  For three-dimensional meshes the separator is a surface
/// (`O(n^{2/3})` nodes), which gives the `O(n^{4/3})` fill of an optimal nested
/// dissection — much less than RCM/MD's natural-order fill at this size — at
/// `O(n log n)` ordering cost.
///
/// Returns `perm` with `perm[new] = old`.
pub fn nested_dissection(n: usize, adjacency: &[Vec<usize>]) -> Vec<usize> {
    struct Dissection<'a> {
        adjacency: &'a [Vec<usize>],
        member: Vec<u32>,
        seen: Vec<u32>,
        stamp: u32,
        order: Vec<usize>,
    }

    impl Dissection<'_> {
        fn next_stamp(&mut self) -> u32 {
            self.stamp += 1;
            self.stamp
        }

        fn bfs_levels(&mut self, root: usize, member: u32, seen: u32) -> Vec<Vec<usize>> {
            let mut levels = Vec::new();
            let mut frontier = vec![root];
            self.seen[root] = seen;
            while !frontier.is_empty() {
                let mut next = Vec::new();
                for &node in &frontier {
                    for &other in &self.adjacency[node] {
                        if self.member[other] == member && self.seen[other] != seen {
                            self.seen[other] = seen;
                            next.push(other);
                        }
                    }
                }
                levels.push(frontier);
                frontier = next;
            }
            levels
        }

        fn dissect(&mut self, nodes: &[usize]) {
            if nodes.len() <= DISSECTION_LEAF {
                self.order.extend_from_slice(nodes);
                return;
            }
            let member = self.next_stamp();
            for &node in nodes {
                self.member[node] = member;
            }
            // Pseudo-peripheral start: two BFS searches.
            let seen = self.next_stamp();
            let levels = self.bfs_levels(nodes[0], member, seen);
            let first = *levels
                .last()
                .and_then(|level| level.last())
                .unwrap_or(&nodes[0]);
            let seen = self.next_stamp();
            let mut levels = self.bfs_levels(first, member, seen);
            let covered: usize = levels.iter().map(Vec::len).sum();
            if covered < nodes.len() {
                // Disconnected subgraph: order every component separately.
                let component: Vec<usize> = levels.iter().flatten().copied().collect();
                let rest: Vec<usize> = nodes
                    .iter()
                    .copied()
                    .filter(|&node| self.seen[node] != seen)
                    .collect();
                self.dissect(&component);
                self.dissect(&rest);
                return;
            }
            let middle = levels.len() / 2;
            let left: Vec<usize> = levels[..middle].iter().flatten().copied().collect();
            let right: Vec<usize> = levels[middle + 1..].iter().flatten().copied().collect();
            let separator = std::mem::take(&mut levels[middle]);
            // Order both sides first and then the separator graph itself.
            // The separator of a 3-D mesh is a 2-D surface; leaving it in BFS
            // order creates a large, badly ordered block that dominates the
            // fill of the factorisation.  Recursing into it applies the same
            // nested dissection to that surface.
            self.dissect(&left);
            self.dissect(&right);
            self.dissect(&separator);
        }
    }

    let mut dissection = Dissection {
        adjacency,
        member: vec![0; n],
        seen: vec![0; n],
        stamp: 0,
        order: Vec::with_capacity(n),
    };
    dissection.dissect(&(0..n).collect::<Vec<_>>());
    dissection.order
}

/// Solve `A x = b` with a sparse `L D Lᵀ` factorisation without pivoting.
///
/// `matrix` must be finished (see [`SparseMatrix::finish`]) and symmetric
/// positive definite; `b` is overwritten with the solution.  Boundary
/// conditions must already be applied (the caller solves the reduced system).
///
/// # Errors
///
/// [`SolveError::Singular`] when a pivot is not finite or not larger than
/// [`PIVOT_TOLERANCE`] times the largest absolute diagonal entry, or when `b`
/// is shorter than the matrix dimension.
pub fn solve_ldlt(matrix: &SparseMatrix, b: &mut [f64]) -> Result<(), SolveError> {
    Factorization::factor(matrix)?.solve(b)
}

/// Reusable sparse `L D Lᵀ` factorisation.
///
/// The ordering and the factor are built once; [`Factorization::solve`] only
/// performs the three triangular passes.  A modified-Newton loop reuses the
/// factor as long as the tangent is (piecewise) constant, which avoids the
/// dominant `O(n³)`/fill cost on every iteration.
pub struct Factorization {
    n: usize,
    perm: Vec<usize>,
    l_columns: Vec<Vec<(usize, f64)>>,
    l_rows: Vec<Vec<(usize, f64)>>,
    pivots: Vec<f64>,
}

impl Factorization {
    /// Factor a symmetric sparse matrix.
    ///
    /// # Errors
    /// [`SolveError::Singular`] when a pivot is non-finite or below
    /// [`PIVOT_TOLERANCE`] times the largest diagonal entry.
    pub fn factor(matrix: &SparseMatrix) -> Result<Self, SolveError> {
        Self::factor_shifted(matrix, 0.0)
    }

    /// Factor with a diagonal shift `relative * max|A_ii|`.
    ///
    /// Used as a fallback for a fully detached open gap, where the reduced
    /// tangent has a zero row/column and no stored diagonal entry.
    pub fn factor_regularized(matrix: &SparseMatrix, relative: f64) -> Result<Self, SolveError> {
        Self::factor_shifted(matrix, relative)
    }

    fn factor_shifted(matrix: &SparseMatrix, relative: f64) -> Result<Self, SolveError> {
        let n = matrix.n();
        if n == 0 {
            return Ok(Self {
                n: 0,
                perm: Vec::new(),
                l_columns: Vec::new(),
                l_rows: Vec::new(),
                pivots: Vec::new(),
            });
        }
        let graph = adjacency(matrix);
        let perm = nested_dissection(n, &graph);
        let mut position = vec![usize::MAX; n];
        for (new, &old) in perm.iter().enumerate() {
            position[old] = new;
        }
        if position.contains(&usize::MAX) {
            return Err(SolveError::Singular { dof: 0 });
        }
        let diagonal = matrix.diagonal();
        let scale = diagonal
            .iter()
            .fold(0.0_f64, |acc, value| acc.max(value.abs()));
        if !scale.is_finite() || scale <= 0.0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let threshold = scale * PIVOT_TOLERANCE;
        let shift = if relative.is_finite() && relative > 0.0 {
            relative * scale
        } else {
            0.0
        };
        let mut column_a: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for old_row in 0..n {
            let row = position[old_row];
            for (old_column, value) in matrix.row(old_row) {
                if old_column <= old_row || value == 0.0 {
                    continue;
                }
                let column = position[old_column];
                let (low, high) = if row < column {
                    (row, column)
                } else {
                    (column, row)
                };
                column_a[low].push((high, value));
            }
        }
        let mut l_columns: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        let mut l_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        let mut pivots = vec![0.0; n];
        let mut work = vec![0.0; n];
        let mut mark = vec![usize::MAX; n];
        let mut pattern: Vec<usize> = Vec::new();
        for j in 0..n {
            pattern.clear();
            mark[j] = j;
            work[j] = diagonal[perm[j]] + shift;
            pattern.push(j);
            for &(k, l_jk) in &l_rows[j] {
                let scaled = l_jk * pivots[k];
                let column = &l_columns[k];
                let start = column.partition_point(|&(i, _)| i < j);
                for &(i, l_ik) in &column[start..] {
                    if mark[i] != j {
                        mark[i] = j;
                        work[i] = 0.0;
                        pattern.push(i);
                    }
                    work[i] -= scaled * l_ik;
                }
            }
            let original = std::mem::take(&mut column_a[j]);
            for &(i, value) in &original {
                if mark[i] != j {
                    mark[i] = j;
                    work[i] = 0.0;
                    pattern.push(i);
                }
                work[i] += value;
            }
            let pivot = work[j];
            if !pivot.is_finite() || pivot <= threshold {
                return Err(SolveError::Singular { dof: perm[j] });
            }
            pivots[j] = pivot;
            pattern.sort_unstable();
            for &i in &pattern {
                if i <= j {
                    continue;
                }
                let value = work[i] / pivot;
                if value != 0.0 {
                    l_columns[j].push((i, value));
                    l_rows[i].push((j, value));
                }
            }
        }
        Ok(Self {
            n,
            perm,
            l_columns,
            l_rows,
            pivots,
        })
    }

    /// Solve `A x = b` with the stored factor (`b` is overwritten).
    pub fn solve(&self, b: &mut [f64]) -> Result<(), SolveError> {
        let n = self.n;
        if b.len() < n {
            return Err(SolveError::Singular { dof: b.len() });
        }
        if n == 0 {
            return Ok(());
        }
        let mut y = vec![0.0; n];
        for j in 0..n {
            let mut sum = b[self.perm[j]];
            for &(k, l_jk) in &self.l_rows[j] {
                sum -= l_jk * y[k];
            }
            y[j] = sum;
        }
        for j in 0..n {
            y[j] /= self.pivots[j];
        }
        let mut z = vec![0.0; n];
        for j in (0..n).rev() {
            let mut sum = y[j];
            for &(i, l_ij) in &self.l_columns[j] {
                sum -= l_ij * z[i];
            }
            z[j] = sum;
        }
        for j in 0..n {
            b[self.perm[j]] = z[j];
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn path_adjacency(n: usize) -> Vec<Vec<usize>> {
        (0..n)
            .map(|i| {
                let mut neighbours = Vec::new();
                if i > 0 {
                    neighbours.push(i - 1);
                }
                if i + 1 < n {
                    neighbours.push(i + 1);
                }
                neighbours
            })
            .collect()
    }

    #[test]
    fn rcm_is_a_permutation_and_keeps_path_order() {
        let n = 12;
        let adjacency = path_adjacency(n);
        let perm = reverse_cuthill_mckee(n, &adjacency);
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..n).collect::<Vec<_>>());
        // RCM reverses the path: consecutive unknowns stay adjacent.
        for window in perm.windows(2) {
            assert_eq!(window[0].abs_diff(window[1]), 1);
        }
    }

    #[test]
    fn rcm_reduces_the_bandwidth_of_a_grid() {
        // 6 x 6 five-point grid, but with a scrambled node numbering so the
        // natural order has a large bandwidth.  RCM must recover a narrow
        // band (<= 10 for this graph).
        let side = 6;
        let n = side * side;
        let label = |node: usize| (node * 11 + 5) % n;
        let mut adjacency = vec![Vec::new(); n];
        for row in 0..side {
            for column in 0..side {
                let node = row * side + column;
                if column + 1 < side {
                    let a = label(node);
                    let b = label(node + 1);
                    adjacency[a].push(b);
                    adjacency[b].push(a);
                }
                if row + 1 < side {
                    let a = label(node);
                    let b = label(node + side);
                    adjacency[a].push(b);
                    adjacency[b].push(a);
                }
            }
        }
        let bandwidth = |perm: &[usize]| {
            let mut position = vec![0; n];
            for (new, &old) in perm.iter().enumerate() {
                position[old] = new;
            }
            let mut width = 0;
            for (node, neighbours) in adjacency.iter().enumerate() {
                for &other in neighbours {
                    width = width.max(position[node].abs_diff(position[other]));
                }
            }
            width
        };
        let natural: Vec<usize> = (0..n).collect();
        let rcm = reverse_cuthill_mckee(n, &adjacency);
        let mut sorted = rcm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, natural);
        assert!(bandwidth(&rcm) < bandwidth(&natural));
        assert!(bandwidth(&rcm) <= 10);
    }

    #[test]
    fn minimum_degree_is_a_permutation() {
        let n = 20;
        let adjacency = path_adjacency(n);
        let perm = minimum_degree(n, &adjacency);
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..n).collect::<Vec<_>>());
    }

    #[test]
    fn nested_dissection_is_a_permutation() {
        // 8 x 8 five-point grid plus one isolated node.
        let side = 8;
        let n = side * side + 1;
        let mut adjacency = vec![Vec::new(); n];
        for row in 0..side {
            for column in 0..side {
                let node = row * side + column;
                if column + 1 < side {
                    adjacency[node].push(node + 1);
                    adjacency[node + 1].push(node);
                }
                if row + 1 < side {
                    adjacency[node].push(node + side);
                    adjacency[node + side].push(node);
                }
            }
        }
        let perm = nested_dissection(n, &adjacency);
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..n).collect::<Vec<_>>());
    }

    #[test]
    fn ldlt_solves_a_small_spd_system() {
        // A = [[4,1,0],[1,3,1],[0,1,2]].
        let mut a = SparseMatrix::new(3);
        a.add(0, 0, 4.0);
        a.add(1, 1, 3.0);
        a.add(2, 2, 2.0);
        a.add(0, 1, 1.0);
        a.add(1, 2, 1.0);
        a.finish();
        let mut b = vec![1.0, 2.0, 3.0];
        solve_ldlt(&a, &mut b).unwrap();
        let residual = a.mul(&b);
        for (actual, expected) in residual.iter().zip([1.0, 2.0, 3.0]) {
            assert!((actual - expected).abs() < 1e-13);
        }
    }

    #[test]
    fn ldlt_reports_singular_systems() {
        // Duplicate row/column: rank deficient.
        let mut a = SparseMatrix::new(2);
        a.add(0, 0, 1.0);
        a.add(1, 1, 1.0);
        a.add(0, 1, 1.0);
        a.finish();
        let mut b = vec![1.0, 1.0];
        assert!(matches!(
            solve_ldlt(&a, &mut b),
            Err(SolveError::Singular { .. })
        ));
        // A zero row is detected as well.
        let mut zero = SparseMatrix::new(2);
        zero.add(0, 0, 2.0);
        zero.finish();
        let mut b = vec![1.0, 1.0];
        assert!(matches!(
            solve_ldlt(&zero, &mut b),
            Err(SolveError::Singular { .. })
        ));
    }
}
