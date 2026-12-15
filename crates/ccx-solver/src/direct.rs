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
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Barrier, Mutex, RwLock};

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
            if levels.len() <= 1 {
                self.order.extend_from_slice(nodes);
                return;
            }
            // Prefer the smallest separator level in the middle range while
            // keeping both sides reasonably balanced.
            let total = covered;
            let mut prefix = 0usize;
            let mut middle = levels.len() / 2;
            let mut best_size = usize::MAX;
            for index in 1..levels.len() {
                prefix += levels[index - 1].len();
                let right = total - prefix - levels[index].len();
                if prefix.max(right) * 4 <= total * 3 && levels[index].len() < best_size {
                    best_size = levels[index].len();
                    middle = index;
                }
            }
            let left: Vec<usize> = levels[..middle].iter().flatten().copied().collect();
            let right: Vec<usize> = levels[middle + 1..].iter().flatten().copied().collect();
            let separator = std::mem::take(&mut levels[middle]);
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
    /// Upper-triangle column pointers of the permuted `A` pattern, reused for
    /// the symbolic elimination-tree computation only; not kept after `factor`.
    l_indptr: Vec<usize>,
    /// Row indices of the lower-triangular factor `L` in CSC order (each
    /// column `j` holds its rows `i > j`, sorted by row).
    l_indices: Vec<u32>,
    /// Numerical values of `L`, aligned with [`Factorization::l_indices`].
    l_values: Vec<f64>,
    pivots: Vec<f64>,
}

impl Factorization {
    /// Factor a symmetric sparse matrix.
    ///
    /// # Errors
    /// [`SolveError::Singular`] when a pivot is non-finite or below
    /// [`PIVOT_TOLERANCE`] times the largest diagonal entry.
    pub fn factor(matrix: &SparseMatrix) -> Result<Self, SolveError> {
        Self::factor_with_order(matrix, 0.0, None)
    }

    /// Matrix dimension of this factorisation.
    pub fn n(&self) -> usize {
        self.n
    }

    /// Refactor on a matrix with the same dimension, reusing the previous
    /// fill-reducing ordering.  Used by the nonlinear Newton loop where the
    /// sparsity pattern changes only slightly between iterations.
    pub fn refactor(&mut self, matrix: &SparseMatrix, relative: f64) -> Result<(), SolveError> {
        if self.n == 0 || self.n != matrix.n() {
            *self = Self::factor_with_order(matrix, relative, None)?;
            return Ok(());
        }
        let perm = std::mem::take(&mut self.perm);
        *self = Self::factor_with_order(matrix, relative, Some(perm))?;
        Ok(())
    }

    /// Factor with a diagonal shift `relative * max|A_ii|`.
    ///
    /// Used as a fallback for a fully detached open gap, where the reduced
    /// tangent has a zero row/column and no stored diagonal entry.
    pub fn factor_regularized(matrix: &SparseMatrix, relative: f64) -> Result<Self, SolveError> {
        Self::factor_with_order(matrix, relative, None)
    }

    fn factor_with_order(
        matrix: &SparseMatrix,
        relative: f64,
        order: Option<Vec<usize>>,
    ) -> Result<Self, SolveError> {
        let n = matrix.n();
        if n == 0 {
            return Ok(Self {
                n: 0,
                perm: Vec::new(),
                l_indptr: Vec::new(),
                l_indices: Vec::new(),
                l_values: Vec::new(),
                pivots: Vec::new(),
            });
        }
        let perm = match order {
            Some(perm) if perm.len() == n => perm,
            _ => {
                let graph = adjacency(matrix);
                nested_dissection(n, &graph)
            }
        };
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

        // Build the permuted upper triangle in compressed column form:
        // column k contains the entries (i, k) with i < k plus the diagonal
        // kept separately.  All pattern storage below is flat CSR/CSC instead
        // of one heap Vec per row/column.
        let mut counts = vec![0usize; n];
        for old_row in 0..n {
            let new_row = position[old_row];
            for (old_column, value) in matrix.row(old_row) {
                if old_column <= old_row || value == 0.0 {
                    continue;
                }
                let new_column = position[old_column];
                let high = new_row.max(new_column);
                counts[high] += 1;
            }
        }
        let mut ap = Vec::with_capacity(n + 1);
        ap.push(0);
        let mut total_entries = 0usize;
        for &count in &counts {
            total_entries += count;
            ap.push(total_entries);
        }
        let mut ai = vec![0usize; total_entries];
        let mut ax = vec![0.0f64; total_entries];
        let mut cursor = ap[..n].to_vec();
        for old_row in 0..n {
            let new_row = position[old_row];
            for (old_column, value) in matrix.row(old_row) {
                if old_column <= old_row || value == 0.0 {
                    continue;
                }
                let new_column = position[old_column];
                let (low, high) = if new_row < new_column {
                    (new_row, new_column)
                } else {
                    (new_column, new_row)
                };
                let slot = cursor[high];
                ai[slot] = low;
                ax[slot] = value;
                cursor[high] = slot + 1;
            }
        }

        // Symbolic factorization (elimination tree + column counts of L).
        let mut parent = vec![usize::MAX; n];
        let mut flag = vec![usize::MAX; n];
        let mut lnz = vec![0usize; n];
        for k in 0..n {
            parent[k] = usize::MAX;
            flag[k] = k;
            lnz[k] = 0;
            for &entry in &ai[ap[k]..ap[k + 1]] {
                let mut i = entry;
                if i < k {
                    while flag[i] != k {
                        if parent[i] == usize::MAX {
                            parent[i] = k;
                        }
                        lnz[i] += 1;
                        flag[i] = k;
                        i = parent[i];
                    }
                }
            }
        }
        let mut l_indptr = Vec::with_capacity(n + 1);
        l_indptr.push(0);
        let mut l_nnz = 0usize;
        for &count in &lnz {
            l_nnz += count;
            l_indptr.push(l_nnz);
        }
        let mut l_indices = vec![0u32; l_nnz];
        let mut l_values = vec![0.0f64; l_nnz];
        lnz.fill(0);

        // Symbolic fill pattern of L: every `(k, i)` whose elimination-tree
        // path reaches k is an entry L(k, i).  Building it once in sorted row
        // order lets the numerical phase update contiguous row runs with a
        // vectorisable slice loop instead of a scatter per entry.
        let mut pattern = vec![0usize; n];
        let mut stack = vec![0usize; n];
        let mut fill_counts = vec![0usize; n];
        flag.fill(usize::MAX);
        for k in 0..n {
            flag[k] = k;
            let mut top = n;
            for &i in &ai[ap[k]..ap[k + 1]] {
                let mut node = i;
                let mut len = 0usize;
                while flag[node] != k {
                    stack[len] = node;
                    len += 1;
                    flag[node] = k;
                    node = parent[node];
                }
                while len > 0 {
                    len -= 1;
                    top -= 1;
                    pattern[top] = stack[len];
                }
            }
            for &i in &pattern[top..n] {
                let slot = l_indptr[i] + fill_counts[i];
                l_indices[slot] = k as u32;
                fill_counts[i] += 1;
            }
        }

        // Compress each column of L into contiguous row runs.  Most entries
        // of a sparse 3-D factor are consecutive rows, so the numerical
        // update becomes a contiguous slice FMA for each run.
        let mut run_ptr = Vec::with_capacity(n + 1);
        let mut run_starts: Vec<u32> = Vec::new();
        let mut run_ends: Vec<u32> = Vec::new();
        run_ptr.push(0);
        for i in 0..n {
            let col_start = l_indptr[i];
            let col_end = l_indptr[i + 1];
            if col_start == col_end {
                run_ptr.push(run_starts.len());
                continue;
            }
            let mut run_start = col_start;
            for index in (col_start + 1)..col_end {
                if l_indices[index] != l_indices[index - 1] + 1 {
                    run_starts.push(run_start as u32);
                    run_ends.push(index as u32);
                    run_start = index;
                }
            }
            run_starts.push(run_start as u32);
            run_ends.push(col_end as u32);
            run_ptr.push(run_starts.len());
        }

        // Parallel numerical LDL^T for large factors.  Columns are grouped by
        // elimination-tree height: columns at the same height have disjoint
        // descendant subtrees, so they read only already-factored columns and
        // write only their own row entries.  Workers return those entries and
        // the main thread merges them into the shared columns between levels.
        let threads = if n >= 20_000 {
            std::thread::available_parallelism()
                .map(|value| value.get())
                .unwrap_or(1)
                .min(8)
        } else {
            1
        };
        if threads > 1 {
            let mut height = vec![0u32; n];
            for i in 0..n {
                let p = parent[i];
                if p != usize::MAX && height[i] + 1 > height[p] {
                    height[p] = height[i] + 1;
                }
            }
            let max_height = height.iter().copied().max().unwrap_or(0) as usize;
            let mut levels: Vec<Vec<usize>> = vec![Vec::new(); max_height + 1];
            for i in 0..n {
                levels[height[i] as usize].push(i);
            }
            struct NumericState {
                values: Vec<f64>,
                counts: Vec<u32>,
                pivots: Vec<f64>,
            }
            let state = RwLock::new(NumericState {
                values: l_values,
                counts: vec![0u32; n],
                pivots: vec![0.0f64; n],
            });
            type WorkerOutput = (Vec<(u32, f64)>, Vec<(u32, f64)>);
            let outputs: Vec<Mutex<WorkerOutput>> = (0..threads)
                .map(|_| Mutex::new((Vec::new(), Vec::new())))
                .collect();
            let barrier = Barrier::new(threads + 1);
            let task_index = AtomicUsize::new(0);
            let failed = AtomicBool::new(false);
            let failed_dof = AtomicUsize::new(0);
            let run_ptr_ref = &run_ptr;
            let run_starts_ref = &run_starts;
            let run_ends_ref = &run_ends;
            let l_indptr_ref = &l_indptr;
            let l_indices_ref = &l_indices;
            let parent_ref = &parent;
            let ap_ref = &ap;
            let ai_ref = &ai;
            let ax_ref = &ax;
            let diagonal_ref = &diagonal;
            let perm_ref = &perm;
            let levels_ref = &levels;
            let state_ref = &state;
            let outputs_ref = &outputs;
            let barrier_ref = &barrier;
            let task_index_ref = &task_index;
            let failed_ref = &failed;
            let failed_dof_ref = &failed_dof;
            std::thread::scope(|scope| {
                for output_slot in outputs_ref.iter() {
                    scope.spawn(move || {
                        let mut y = vec![0.0f64; n];
                        let mut flag = vec![usize::MAX; n];
                        let mut pattern = vec![0usize; n];
                        let mut stack = vec![0usize; n];
                        let mut entries = Vec::new();
                        let mut pivots = Vec::new();
                        for tasks in levels_ref {
                            barrier_ref.wait();
                            entries.clear();
                            pivots.clear();
                            loop {
                                let index = task_index_ref.fetch_add(1, Ordering::Relaxed);
                                if index >= tasks.len() {
                                    break;
                                }
                                let k = tasks[index];
                                flag[k] = k;
                                let mut top = n;
                                for (&i, &value) in ai_ref[ap_ref[k]..ap_ref[k + 1]]
                                    .iter()
                                    .zip(&ax_ref[ap_ref[k]..ap_ref[k + 1]])
                                {
                                    y[i] += value;
                                    let mut len = 0usize;
                                    let mut node = i;
                                    while flag[node] != k {
                                        stack[len] = node;
                                        len += 1;
                                        flag[node] = k;
                                        node = parent_ref[node];
                                    }
                                    while len > 0 {
                                        len -= 1;
                                        top -= 1;
                                        pattern[top] = stack[len];
                                    }
                                }
                                let guard = state_ref.read().unwrap();
                                let mut d_k = diagonal_ref[perm_ref[k]] + shift;
                                for &i in &pattern[top..n] {
                                    let yi = y[i];
                                    y[i] = 0.0;
                                    let count = guard.counts[i] as usize;
                                    if count > 0 {
                                        let limit = l_indptr_ref[i] + count;
                                        let values = &guard.values;
                                        for seg in run_ptr_ref[i]..run_ptr_ref[i + 1] {
                                            let run_start = run_starts_ref[seg] as usize;
                                            if run_start >= limit {
                                                break;
                                            }
                                            let run_end =
                                                (run_ends_ref[seg] as usize).min(limit);
                                            let row0 = l_indices_ref[run_start] as usize;
                                            let len = run_end - run_start;
                                            let vals = &values[run_start..run_end];
                                            for (slot, value) in
                                                y[row0..row0 + len].iter_mut().zip(vals)
                                            {
                                                *slot -= *value * yi;
                                            }
                                        }
                                    }
                                    let l_ki = yi / guard.pivots[i];
                                    d_k -= l_ki * yi;
                                    entries.push((i as u32, l_ki));
                                }
                                drop(guard);
                                if !d_k.is_finite() || d_k <= threshold {
                                    failed_ref.store(true, Ordering::Relaxed);
                                    failed_dof_ref.store(perm_ref[k], Ordering::Relaxed);
                                    d_k = 1.0;
                                }
                                pivots.push((k as u32, d_k));
                            }
                            if !entries.is_empty() || !pivots.is_empty() {
                                let mut output = output_slot.lock().unwrap();
                                output.0.extend_from_slice(&entries);
                                output.1.extend_from_slice(&pivots);
                            }
                            barrier_ref.wait();
                        }
                    });
                }
                for _ in levels.iter() {
                    task_index.store(0, Ordering::Relaxed);
                    barrier.wait();
                    barrier.wait();
                    let mut guard = state.write().unwrap();
                    for output in outputs_ref {
                        let mut output = output.lock().unwrap();
                        for &(k, pivot) in &output.1 {
                            guard.pivots[k as usize] = pivot;
                        }
                        for &(i, value) in &output.0 {
                            let count = guard.counts[i as usize] as usize;
                            let slot = l_indptr_ref[i as usize] + count;
                            guard.values[slot] = value;
                            guard.counts[i as usize] = (count + 1) as u32;
                        }
                        output.0.clear();
                        output.1.clear();
                    }
                }
            });
            if failed.load(Ordering::Relaxed) {
                return Err(SolveError::Singular {
                    dof: failed_dof.load(Ordering::Relaxed),
                });
            }
            let state = state.into_inner().unwrap();
            return Ok(Self {
                n,
                perm,
                l_indptr,
                l_indices,
                l_values: state.values,
                pivots: state.pivots,
            });
        }

        // Numerical LDL^T (Tim Davis' concise sparse LDL algorithm).
        let mut pivots = vec![0.0f64; n];
        let mut y = vec![0.0f64; n];
        lnz.fill(0);
        flag.fill(usize::MAX);
        for k in 0..n {
            flag[k] = k;
            let mut top = n;
            for (&i, &value) in ai[ap[k]..ap[k + 1]]
                .iter()
                .zip(&ax[ap[k]..ap[k + 1]])
            {
                y[i] += value;
                let mut len = 0usize;
                let mut node = i;
                while flag[node] != k {
                    stack[len] = node;
                    len += 1;
                    flag[node] = k;
                    node = parent[node];
                }
                while len > 0 {
                    len -= 1;
                    top -= 1;
                    pattern[top] = stack[len];
                }
            }
            pivots[k] = diagonal[perm[k]] + shift;
            for &i in &pattern[top..n] {
                let yi = y[i];
                y[i] = 0.0;
                let count = lnz[i];
                if count > 0 {
                    let limit = l_indptr[i] + count;
                    for seg in run_ptr[i]..run_ptr[i + 1] {
                        let run_start = run_starts[seg] as usize;
                        if run_start >= limit {
                            break;
                        }
                        let run_end = (run_ends[seg] as usize).min(limit);
                        let row0 = l_indices[run_start] as usize;
                        let len = run_end - run_start;
                        let values = &l_values[run_start..run_end];
                        for (slot, value) in y[row0..row0 + len].iter_mut().zip(values) {
                            *slot -= *value * yi;
                        }
                    }
                }
                let l_ki = yi / pivots[i];
                pivots[k] -= l_ki * yi;
                let slot = l_indptr[i] + count;
                l_values[slot] = l_ki;
                lnz[i] = count + 1;
            }
            if !pivots[k].is_finite() || pivots[k] <= threshold {
                return Err(SolveError::Singular { dof: perm[k] });
            }
        }
        Ok(Self {
            n,
            perm,
            l_indptr,
            l_indices,
            l_values,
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
            y[j] = b[self.perm[j]];
        }
        // Forward substitution L y = P b using column-oriented L.
        for j in 0..n {
            let yj = y[j];
            let start = self.l_indptr[j];
            let end = self.l_indptr[j + 1];
            for (&row, &value) in self.l_indices[start..end]
                .iter()
                .zip(&self.l_values[start..end])
            {
                y[row as usize] -= value * yj;
            }
        }
        for j in 0..n {
            y[j] /= self.pivots[j];
        }
        // Backward substitution L^T z = D^-1 y.
        for j in (0..n).rev() {
            let mut sum = y[j];
            let start = self.l_indptr[j];
            let end = self.l_indptr[j + 1];
            for (&row, &value) in self.l_indices[start..end]
                .iter()
                .zip(&self.l_values[start..end])
            {
                sum -= value * y[row as usize];
            }
            y[j] = sum;
        }
        for j in 0..n {
            b[self.perm[j]] = y[j];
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
