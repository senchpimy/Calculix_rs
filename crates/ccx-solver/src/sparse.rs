//! Minimal symmetric sparse matrix used for the global stiffness matrix.
//!
//! Assembly can use arbitrary triplets ([`SparseMatrix::add`], sorted/summed by
//! [`SparseMatrix::finish`]) or the direct finite-element path
//! ([`SymmetricPatternBuilder`] -> [`SymmetricAssembler`]), which builds the
//! upper-triangle CSR pattern from connectivity and scatters values without a
//! global triplet sort.  Only the symmetric part is stored conceptually; the
//! finished matrix is exactly symmetric and matrix-vector products use the
//! full (both-triangle) representation.


/// Lower-triangular symmetric matrix storage used by the CG kernel.
///
/// The matrix is symmetric, so storing only the strict lower triangle plus
/// the diagonal halves the memory traffic of each matrix-vector product.
pub struct LowerSymmetric {
    n: usize,
    row_ptr: Vec<usize>,
    /// Strict lower column indices (`< row`), sorted ascending per row.
    columns: Vec<u32>,
    values: Vec<f64>,
    diagonal: Vec<f64>,
}

impl LowerSymmetric {
    /// Extract the lower triangle of a finished symmetric matrix.
    pub fn from_matrix(matrix: &SparseMatrix) -> Self {
        let n = matrix.n();
        let (indptr, indices, values) = matrix.csr();
        let mut counts = vec![0usize; n];
        let mut diagonal = vec![0.0f64; n];
        for i in 0..n {
            let start = indptr[i];
            let end = indptr[i + 1];
            for k in start..end {
                let j = indices[k];
                if j < i {
                    counts[i] += 1;
                } else if j == i {
                    diagonal[i] = values[k];
                }
            }
        }
        let mut row_ptr = Vec::with_capacity(n + 1);
        row_ptr.push(0);
        let mut total = 0usize;
        for &count in &counts {
            total += count;
            row_ptr.push(total);
        }
        let mut columns = vec![0u32; total];
        let mut lower_values = vec![0.0f64; total];
        for i in 0..n {
            let mut slot = row_ptr[i];
            let start = indptr[i];
            let end = indptr[i + 1];
            for k in start..end {
                let j = indices[k];
                if j < i {
                    columns[slot] = j as u32;
                    lower_values[slot] = values[k];
                    slot += 1;
                }
            }
        }
        Self {
            n,
            row_ptr,
            columns,
            values: lower_values,
            diagonal,
        }
    }

    /// Diagonal entries of the matrix.
    pub fn diagonal(&self) -> Vec<f64> {
        self.diagonal.clone()
    }

    /// Matrix-vector product `y = A x` from the lower triangle.
    pub fn mul_into(&self, x: &[f64], y: &mut [f64]) {
        let n = self.n;
        if x.len() < n || y.len() < n {
            return;
        }
        y[..n].fill(0.0);
        for i in 0..n {
            let xi = x[i];
            let mut sum = self.diagonal[i] * xi;
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            for k in start..end {
                let j = self.columns[k] as usize;
                let value = self.values[k];
                sum += value * x[j];
                y[j] += value * xi;
            }
            y[i] += sum;
        }
    }
}

/// A symmetric preconditioner applying `M^-1 r -> z`.
pub trait Preconditioner {
    fn apply_into(&self, r: &[f64], z: &mut [f64]);
}

/// Zero-fill incomplete Cholesky preconditioner for symmetric CSR matrices.
///
/// The sparsity pattern of the lower-triangular factor is the lower triangle
/// of `A` itself (no fill outside that pattern).  This is a much stronger
/// preconditioner than Jacobi for large 3-D elasticity systems while costing
/// only one triangular sweep in each direction per CG iteration.
pub struct IncompleteCholesky {
    n: usize,
    row_ptr: Vec<usize>,
    columns: Vec<u32>,
    /// Strictly lower-triangular values of `L`.
    values: Vec<f64>,
    diagonal: Vec<f64>,
}

impl Preconditioner for IncompleteCholesky {
    fn apply_into(&self, r: &[f64], z: &mut [f64]) {
        IncompleteCholesky::apply_into(self, r, z);
    }
}

impl IncompleteCholesky {
    /// Build `L` from the lower triangle of a finished symmetric matrix.
    /// Returns `None` if a non-positive pivot is encountered.
    pub fn build(matrix: &SparseMatrix) -> Option<Self> {
        let n = matrix.n();
        let (indptr, indices, values) = matrix.csr();
        if indptr.len() < n + 1 {
            return None;
        }
        let mut counts = vec![0usize; n];
        let mut diagonal = vec![0.0f64; n];
        for i in 0..n {
            let start = indptr[i];
            let end = indptr[i + 1];
            for k in start..end {
                let j = indices[k];
                if j < i {
                    counts[i] += 1;
                } else if j == i {
                    diagonal[i] = values[k];
                }
            }
        }
        let mut row_ptr = Vec::with_capacity(n + 1);
        row_ptr.push(0);
        let mut total = 0usize;
        for &count in &counts {
            total += count;
            row_ptr.push(total);
        }
        let mut columns = vec![0u32; total];
        let mut l_values = vec![0.0f64; total];
        for i in 0..n {
            let mut slot = row_ptr[i];
            let start = indptr[i];
            let end = indptr[i + 1];
            for k in start..end {
                let j = indices[k];
                if j < i {
                    columns[slot] = j as u32;
                    l_values[slot] = values[k];
                    slot += 1;
                }
            }
        }
        let mut l_diagonal = vec![0.0f64; n];
        for i in 0..n {
            let start = row_ptr[i];
            let end = row_ptr[i + 1];
            let mut d = diagonal[i];
            let len = end - start;
            let cols = &columns[start..end];
            for p in 0..len {
                let j = cols[p] as usize;
                let l_ij = l_values[start + p] / l_diagonal[j];
                l_values[start + p] = l_ij;
                d -= l_ij * l_ij;
                if !d.is_finite() {
                    return None;
                }
                for q in (p + 1)..len {
                    let m = cols[q] as usize;
                    let rs = row_ptr[m];
                    let re = row_ptr[m + 1];
                    if let Ok(pos) = columns[rs..re].binary_search(&(j as u32)) {
                        let l_mj = l_values[rs + pos];
                        l_values[start + q] -= l_ij * l_mj;
                    }
                }
            }
            if !d.is_finite() || d <= 0.0 {
                return None;
            }
            l_diagonal[i] = d.sqrt();
        }
        Some(Self {
            n,
            row_ptr,
            columns,
            values: l_values,
            diagonal: l_diagonal,
        })
    }

    /// Apply `M^-1 = L^-T L^-1` to `r`, writing the result into `z`.
    pub fn apply_into(&self, r: &[f64], z: &mut [f64]) {
        let n = self.n;
        if z.len() < n || r.len() < n {
            return;
        }
        z[..n].copy_from_slice(&r[..n]);
        // Forward substitution L y = r.
        for i in 0..n {
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            let mut sum = z[i];
            for (&column, &value) in self.columns[start..end]
                .iter()
                .zip(&self.values[start..end])
            {
                sum -= value * z[column as usize];
            }
            z[i] = sum / self.diagonal[i];
        }
        // Backward substitution L^T x = y, scattering into earlier rows.
        for i in (0..n).rev() {
            let zi = z[i] / self.diagonal[i];
            z[i] = zi;
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            for (&column, &value) in self.columns[start..end]
                .iter()
                .zip(&self.values[start..end])
            {
                z[column as usize] -= value * zi;
            }
        }
    }
}

/// Sparse upper-triangle pattern builder for finite-element assembly.
///
/// Callers add element dof lists once; [`SymmetricPatternBuilder::build`]
/// sorts and deduplicates each row's upper-triangle columns and returns a
/// [`SymmetricAssembler`] that scatters element matrices directly into CSR
/// storage.  This avoids materialising and globally sorting one triplet per
/// element entry (the dominant memory and time cost of `SparseMatrix::add`).
pub struct SymmetricPatternBuilder {
    n: usize,
    rows: Vec<Vec<usize>>,
}

impl SymmetricPatternBuilder {
    /// Empty `n x n` pattern.
    pub fn new(n: usize) -> Self {
        Self {
            n,
            rows: vec![Vec::new(); n],
        }
    }

    /// Register all upper-triangle dof pairs of one element.
    pub fn add_element(&mut self, dofs: &[usize]) {
        for (a, &da) in dofs.iter().enumerate() {
            if da >= self.n {
                continue;
            }
            for &db in &dofs[a..] {
                if db >= self.n {
                    continue;
                }
                let (row, column) = if da <= db { (da, db) } else { (db, da) };
                self.rows[row].push(column);
            }
        }
    }

    /// Finish the pattern and allocate the value storage.
    pub fn build(mut self) -> SymmetricAssembler {
        let mut row_ptr = Vec::with_capacity(self.n + 1);
        let mut columns = Vec::new();
        row_ptr.push(0);
        for row in &mut self.rows {
            row.sort_unstable();
            row.dedup();
            columns.append(row);
            row_ptr.push(columns.len());
        }
        let nnz = columns.len();
        SymmetricAssembler {
            n: self.n,
            row_ptr,
            columns,
            values: vec![0.0; nnz],
            touched: vec![false; nnz],
        }
    }
}

/// Direct CSR accumulator over a symmetric upper-triangle pattern.
pub struct SymmetricAssembler {
    n: usize,
    /// Upper-triangle row pointers (`len == n + 1`).
    row_ptr: Vec<usize>,
    /// Upper-triangle column indices (`column >= row`, sorted per row).
    columns: Vec<usize>,
    /// Upper-triangle accumulated values.
    values: Vec<f64>,
    /// Whether any nonzero local contribution reached an entry.  Untouched
    /// pattern entries (for example from an element that later failed) are
    /// dropped from the finished matrix, preserving the triplet semantics.
    touched: Vec<bool>,
}

impl SymmetricAssembler {
    /// Add an element matrix (`size x size` active block at `stride` row
    /// stride) into its global dof positions.
    pub fn add_element_matrix(&mut self, dofs: &[usize], local: &[f64], stride: usize) {
        let size = dofs.len();
        for a in 0..size {
            let row_index = a * stride;
            for b in a..size {
                let value = local[row_index + b];
                if value != 0.0 {
                    self.add(dofs[a], dofs[b], value);
                }
            }
        }
    }

    /// Add one symmetric entry `(i, j)`.
    pub fn add(&mut self, i: usize, j: usize, value: f64) {
        if i >= self.n || j >= self.n || !value.is_finite() {
            return;
        }
        let (row, column) = if i <= j { (i, j) } else { (j, i) };
        let start = self.row_ptr[row];
        let end = self.row_ptr[row + 1];
        let Ok(offset) = self.columns[start..end].binary_search(&column) else {
            return;
        };
        let index = start + offset;
        self.values[index] += value;
        if value != 0.0 {
            self.touched[index] = true;
        }
    }

    /// Number of structural entries in the finished full-symmetric matrix.
    pub fn nnz(&self) -> usize {
        let mut total = 0usize;
        for index in 0..self.values.len() {
            if self.touched[index] {
                total += 1;
                let row = self.row_of(index);
                if self.columns[index] != row {
                    total += 1;
                }
            }
        }
        total
    }

    fn row_of(&self, index: usize) -> usize {
        match self.row_ptr.binary_search(&index) {
            Ok(row) => row,
            Err(row) => row.saturating_sub(1),
        }
    }

    /// Expand the accumulated upper triangle into a finished full-symmetric
    /// CSR matrix whose rows have ascending column indices.
    pub fn finish(self) -> SparseMatrix {
        let n = self.n;
        let mut indptr = vec![0usize; n + 1];
        for row in 0..n {
            for index in self.row_ptr[row]..self.row_ptr[row + 1] {
                if !self.touched[index] {
                    continue;
                }
                let column = self.columns[index];
                indptr[row + 1] += 1;
                if row != column {
                    indptr[column + 1] += 1;
                }
            }
        }
        for row in 0..n {
            indptr[row + 1] += indptr[row];
        }
        let nnz = indptr[n];
        let mut indices = vec![0usize; nnz];
        let mut values = vec![0.0f64; nnz];
        let mut cursor = indptr[..n].to_vec();
        for row in 0..n {
            for index in self.row_ptr[row]..self.row_ptr[row + 1] {
                if !self.touched[index] {
                    continue;
                }
                let column = self.columns[index];
                let value = self.values[index];
                let slot = cursor[row];
                indices[slot] = column;
                values[slot] = value;
                cursor[row] = slot + 1;
                if row != column {
                    let slot = cursor[column];
                    indices[slot] = row;
                    values[slot] = value;
                    cursor[column] = slot + 1;
                }
            }
        }
        SparseMatrix {
            n,
            triplets: Vec::new(),
            unsymmetric: Vec::new(),
            indptr,
            indices,
            values,
            finished: true,
        }
    }
}

/// A square sparse matrix in CSR form, built from triplets.
#[derive(Debug, Clone, Default)]
pub struct SparseMatrix {
    n: usize,
    /// Pending symmetric triplets (`row <= column`) before
    /// [`SparseMatrix::finish`] is called.  Only one triangle is stored during
    /// assembly; `finish` expands it into the full symmetric CSR layout.
    triplets: Vec<(usize, usize, f64)>,
    /// Directional (potentially non-symmetric) entries added through
    /// [`SparseMatrix::add_unsymmetric`].
    unsymmetric: Vec<(usize, usize, f64)>,
    /// CSR row pointers (`len == n + 1` after `finish`).
    indptr: Vec<usize>,
    /// CSR column indices.
    indices: Vec<usize>,
    /// CSR values.
    values: Vec<f64>,
    finished: bool,
}

impl SparseMatrix {
    /// Create an empty `n x n` matrix.
    pub fn new(n: usize) -> Self {
        Self {
            n,
            triplets: Vec::new(),
            unsymmetric: Vec::new(),
            indptr: vec![0; n + 1],
            indices: Vec::new(),
            values: Vec::new(),
            finished: false,
        }
    }

    /// Create an empty `n x n` matrix with room for `triplets` pending
    /// symmetric entries.
    ///
    /// The assembly routines know an upper bound from the element dof counts,
    /// so pre-sizing avoids the repeated growth/copy of the triplet vector.
    pub fn with_capacity(n: usize, triplets: usize) -> Self {
        Self {
            n,
            triplets: Vec::with_capacity(triplets),
            unsymmetric: Vec::new(),
            indptr: vec![0; n + 1],
            indices: Vec::new(),
            values: Vec::new(),
            finished: false,
        }
    }

    /// Reserve room for `additional` more symmetric triplets.
    pub fn reserve(&mut self, additional: usize) {
        self.triplets.reserve(additional);
    }

    /// Matrix dimension.
    pub fn n(&self) -> usize {
        self.n
    }

    /// Number of stored (structural) entries; only meaningful after `finish`.
    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Compressed sparse row storage as `(row_ptr, column_indices, values)`.
    ///
    /// `row_ptr` has `n + 1` entries; row `i` is the slice
    /// `row_ptr[i]..row_ptr[i + 1]`.  Before [`SparseMatrix::finish`] the
    /// slices are empty.  This is the representation consumed by the optional
    /// GPU backend (`crate::gpu`).
    pub fn csr(&self) -> (&[usize], &[usize], &[f64]) {
        (&self.indptr, &self.indices, &self.values)
    }

    /// True once triplet assembly has been flushed into CSR.
    pub fn is_finished(&self) -> bool {
        self.finished
    }

    /// Add `value` to entry `(i, j)`.  The symmetric entry `(j, i)` is implied
    /// and materialised by [`SparseMatrix::finish`].  Out-of-range indices are
    /// ignored (the solver never produces them, but this keeps the operation
    /// panic-free).
    pub fn add(&mut self, i: usize, j: usize, value: f64) {
        if i >= self.n || j >= self.n || !value.is_finite() {
            return;
        }
        if i <= j {
            self.triplets.push((i, j, value));
        } else {
            self.triplets.push((j, i, value));
        }
    }

    /// Add only one direction of an entry.  Used for tests and when the caller
    /// already provides both triangles.
    pub fn add_unsymmetric(&mut self, i: usize, j: usize, value: f64) {
        if i >= self.n || j >= self.n || !value.is_finite() {
            return;
        }
        self.unsymmetric.push((i, j, value));
    }

    /// Sort/sum the triplets into CSR storage.
    pub fn finish(&mut self) {
        if self.finished {
            return;
        }
        self.indptr = vec![0; self.n + 1];
        self.indices.clear();
        self.values.clear();
        if self.unsymmetric.is_empty() {
            self.finish_symmetric();
        } else {
            self.finish_general();
        }
        self.triplets = Vec::new();
        self.unsymmetric = Vec::new();
        self.finished = true;
    }

    /// Fast path for the (overwhelmingly common) symmetric matrix: sort only
    /// the upper triangle, sum duplicates, then emit both triangles directly
    /// into CSR without materialising a second full triplet list.
    fn finish_symmetric(&mut self) {
        self.triplets.sort_unstable_by_key(|&(r, c, _)| (r, c));
        // First pass: sum duplicate upper-triangle entries in place.
        let mut unique = 0usize;
        for index in 0..self.triplets.len() {
            let (r, c, value) = self.triplets[index];
            if unique > 0 {
                let (lr, lc, last) = &mut self.triplets[unique - 1];
                if *lr == r && *lc == c {
                    *last += value;
                    continue;
                }
            }
            self.triplets[unique] = (r, c, value);
            unique += 1;
        }
        self.triplets.truncate(unique);
        // Count row lengths (both triangles).
        for &(r, c, _) in &self.triplets {
            self.indptr[r + 1] += 1;
            if r != c {
                self.indptr[c + 1] += 1;
            }
        }
        for row in 0..self.n {
            self.indptr[row + 1] += self.indptr[row];
        }
        let nnz = self.indptr[self.n];
        self.indices.resize(nnz, 0);
        self.values.resize(nnz, 0.0);
        let mut cursor = self.indptr[..self.n].to_vec();
        for &(r, c, value) in &self.triplets {
            self.indices[cursor[r]] = c;
            self.values[cursor[r]] = value;
            cursor[r] += 1;
            if r != c {
                self.indices[cursor[c]] = r;
                self.values[cursor[c]] = value;
                cursor[c] += 1;
            }
        }
    }

    /// General path used when directional entries were added: expand the
    /// symmetric triplets into both triangles, merge the unsymmetric entries,
    /// sort and sum everything exactly like the original triplet assembly.
    fn finish_general(&mut self) {
        let upper: Vec<(usize, usize, f64)> = std::mem::take(&mut self.triplets);
        let mut all = Vec::with_capacity(2 * upper.len() + self.unsymmetric.len());
        for (r, c, value) in upper {
            all.push((r, c, value));
            if r != c {
                all.push((c, r, value));
            }
        }
        all.append(&mut self.unsymmetric);
        all.sort_unstable_by_key(|&(r, c, _)| (r, c));
        let mut last: Option<(usize, usize)> = None;
        for &(r, c, v) in &all {
            if let Some((lr, lc)) = last
                && lr == r
                && lc == c
            {
                if let Some(last_val) = self.values.last_mut() {
                    *last_val += v;
                }
                continue;
            }
            self.indices.push(c);
            self.values.push(v);
            self.indptr[r + 1] += 1;
            last = Some((r, c));
        }
        for row in 0..self.n {
            self.indptr[row + 1] += self.indptr[row];
        }
    }

    /// Iterate over one row as `(column, value)` pairs.
    pub fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let start = self.indptr.get(i).copied().unwrap_or(0);
        let end = self.indptr.get(i + 1).copied().unwrap_or(start);
        self.indices[start..end]
            .iter()
            .copied()
            .zip(self.values[start..end].iter().copied())
    }

    /// Diagonal entries.
    pub fn diagonal(&self) -> Vec<f64> {
        let mut diag = vec![0.0; self.n];
        for (i, value) in diag.iter_mut().enumerate() {
            for (j, v) in self.row(i) {
                if j == i {
                    *value = v;
                }
            }
        }
        diag
    }

    /// Add `relative * max(diagonal)` to every diagonal entry.
    ///
    /// Used only for `*PRE-TENSION SECTION` models: the cut releases a
    /// zero-energy interface mode because `ccx-fem` has no hourglass control
    /// for reduced-integration solids.  The mode is orthogonal to the applied
    /// pre-tension load, so the solution in the loaded subspace is unchanged.
    pub fn regularize_diagonal(&mut self, relative: f64) {
        if !self.finished || relative <= 0.0 {
            return;
        }
        let Some(max) = self
            .diagonal()
            .iter()
            .map(|value| value.abs())
            .fold(None, |acc: Option<f64>, value| {
                Some(acc.map_or(value, |m| m.max(value)))
            })
        else {
            return;
        };
        let max = if !max.is_finite() || max <= 0.0 {
            1.0
        } else {
            max
        };
        let epsilon = relative * max;
        for i in 0..self.n {
            let start = self.indptr[i];
            let end = self.indptr[i + 1];
            for slot in start..end {
                if self.indices[slot] == i {
                    self.values[slot] += epsilon;
                    break;
                }
            }
        }
    }

    /// Add a relative diagonal floor to **every** row, inserting the
    /// diagonal entry when the assembled matrix has none.
    ///
    /// [`SparseMatrix::regularize_diagonal`] only shifts existing diagonal
    /// entries; an expanded interface dof can have an entirely empty row and
    /// still produce a zero pivot.  This variant rebuilds the CSR arrays with
    /// the missing diagonal entries included.
    pub fn regularize_all_diagonal(&mut self, relative: f64) {
        if !self.finished || relative <= 0.0 {
            return;
        }
        let Some(max) = self
            .diagonal()
            .iter()
            .map(|value| value.abs())
            .fold(None, |acc: Option<f64>, value| {
                Some(acc.map_or(value, |m| m.max(value)))
            })
        else {
            return;
        };
        let max = if !max.is_finite() || max <= 0.0 {
            1.0
        } else {
            max
        };
        let epsilon = relative * max;
        let mut indptr = Vec::with_capacity(self.n + 1);
        let mut indices = Vec::with_capacity(self.indices.len() + self.n);
        let mut values = Vec::with_capacity(self.values.len() + self.n);
        indptr.push(0);
        for i in 0..self.n {
            let start = self.indptr[i];
            let end = self.indptr[i + 1];
            let mut had_diagonal = false;
            for slot in start..end {
                let column = self.indices[slot];
                let mut value = self.values[slot];
                if column == i {
                    had_diagonal = true;
                    value += epsilon;
                }
                indices.push(column);
                values.push(value);
            }
            if !had_diagonal {
                // Keep the CSR row sorted: insert the diagonal before the
                // first column greater than `i`.
                let row_start = *indptr.last().unwrap_or(&0);
                let insert_at = (row_start..indices.len())
                    .find(|&slot| indices[slot] > i)
                    .unwrap_or(indices.len());
                indices.insert(insert_at, i);
                values.insert(insert_at, epsilon);
            }
            indptr.push(indices.len());
        }
        self.indptr = indptr;
        self.indices = indices;
        self.values = values;
    }

    /// Matrix-vector product `y = A x` using a caller-owned result buffer.
    ///
    /// This is the hot CG kernel: iterating the CSR index/value slices directly
    /// avoids the per-entry iterator overhead and repeated bounds checks of
    /// the generic [`SparseMatrix::row`] iterator.
    pub fn mul_into(&self, x: &[f64], y: &mut [f64]) {
        let n = self.n;
        if y.len() < n {
            return;
        }
        if x.len() >= n {
            let x = &x[..n];
            for i in 0..n {
                let start = self.indptr[i];
                let end = self.indptr[i + 1];
                let indices = &self.indices[start..end];
                let values = &self.values[start..end];
                let mut sum = 0.0;
                for k in 0..indices.len() {
                    sum += values[k] * x[indices[k]];
                }
                y[i] = sum;
            }
        } else {
            for i in 0..n {
                let start = self.indptr[i];
                let end = self.indptr[i + 1];
                let indices = &self.indices[start..end];
                let values = &self.values[start..end];
                let mut sum = 0.0;
                for k in 0..indices.len() {
                    if let Some(xj) = x.get(indices[k]) {
                        sum += values[k] * xj;
                    }
                }
                y[i] = sum;
            }
        }
    }

    /// Matrix-vector product `y = A x`.
    ///
    /// # Panics
    /// Never: a short `x` is treated as zero-padded, which keeps callers free
    /// of ad-hoc length checks.
    pub fn mul(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.n];
        self.mul_into(x, &mut y);
        y
    }

    /// Extract the dense submatrix `A[rows, rows]` for the given global dof
    /// list, returned row-major (`rows.len()^2` values).
    pub fn dense_submatrix(&self, rows: &[usize]) -> Vec<f64> {
        let m = rows.len();
        let mut local = vec![usize::MAX; self.n];
        for (k, &g) in rows.iter().enumerate() {
            if g < self.n {
                local[g] = k;
            }
        }
        let mut dense = vec![0.0; m * m];
        for (k, &g) in rows.iter().enumerate() {
            if g >= self.n {
                continue;
            }
            for (j, v) in self.row(g) {
                let lj = local[j];
                if lj != usize::MAX {
                    dense[k * m + lj] += v;
                }
            }
        }
        dense
    }

    /// Maximum absolute diagonal entry (used for singularity thresholds).
    pub fn max_abs_diagonal(&self) -> f64 {
        self.diagonal()
            .iter()
            .fold(0.0_f64, |acc, v| acc.max(v.abs()))
    }

    /// Check exact structural/value symmetry.  Primarily used by tests.
    pub fn is_symmetric(&self, tol: f64) -> bool {
        for i in 0..self.n {
            for (j, v) in self.row(i) {
                let mut transposed = 0.0;
                for (k, w) in self.row(j) {
                    if k == i {
                        transposed = w;
                        break;
                    }
                }
                if (v - transposed).abs() > tol {
                    return false;
                }
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triplet_assembly_and_matvec() {
        let mut k = SparseMatrix::new(3);
        k.add(0, 0, 2.0);
        k.add(1, 1, 3.0);
        k.add(2, 2, 4.0);
        k.add(0, 1, -1.0);
        k.add(1, 2, 0.5);
        k.finish();
        assert!(k.is_symmetric(1e-15));
        assert_eq!(k.nnz(), 7);
        let y = k.mul(&[1.0, 2.0, 3.0]);
        assert!((y[0] - 0.0).abs() < 1e-14);
        assert!((y[1] - 6.5).abs() < 1e-14);
        assert!((y[2] - 13.0).abs() < 1e-14);
    }

    #[test]
    fn duplicate_entries_are_summed() {
        let mut k = SparseMatrix::new(2);
        k.add(0, 0, 1.0);
        k.add(0, 0, 2.5);
        k.finish();
        assert_eq!(k.nnz(), 1);
        assert!((k.diagonal()[0] - 3.5).abs() < 1e-15);
    }

    #[test]
    fn dense_submatrix_extraction() {
        let mut k = SparseMatrix::new(4);
        for i in 0..4 {
            k.add(i, i, (i + 1) as f64);
        }
        k.add(1, 3, 7.0);
        k.finish();
        let sub = k.dense_submatrix(&[1, 3]);
        assert_eq!(sub, vec![2.0, 7.0, 7.0, 4.0]);
    }

    #[test]
    fn lower_triangle_add_is_normalised_to_the_upper_triangle() {
        let mut k = SparseMatrix::with_capacity(3, 3);
        k.add(2, 0, 5.0);
        k.add(1, 1, 2.0);
        k.finish();
        assert_eq!(k.nnz(), 3);
        assert!(k.is_symmetric(0.0));
        assert_eq!(
            k.dense_submatrix(&[0, 1, 2]),
            vec![0.0, 0.0, 5.0, 0.0, 2.0, 0.0, 5.0, 0.0, 0.0]
        );
    }

    #[test]
    fn unsymmetric_entries_are_preserved_in_the_general_path() {
        let mut k = SparseMatrix::new(2);
        k.add(0, 1, 3.0);
        k.add_unsymmetric(0, 1, -1.0);
        k.add_unsymmetric(1, 0, 4.0);
        k.finish();
        let dense = k.dense_submatrix(&[0, 1]);
        assert_eq!(dense, vec![0.0, 2.0, 7.0, 0.0]);
        assert!(!k.is_symmetric(1e-12));
    }

    #[test]
    fn pattern_assembler_matches_triplet_assembly() {
        let elements = [vec![0usize, 1, 2], vec![1, 2, 3], vec![2, 3, 4]];
        let mut pattern = SymmetricPatternBuilder::new(5);
        for dofs in &elements {
            pattern.add_element(dofs);
        }
        let mut csr = pattern.build();
        let mut triplets = SparseMatrix::with_capacity(5, 32);
        for (index, dofs) in elements.iter().enumerate() {
            let n = dofs.len();
            for a in 0..n {
                for b in a..n {
                    let value = (index as f64 + 1.0) * (a as f64 + 1.0) + b as f64 * 0.5;
                    csr.add(dofs[a], dofs[b], value);
                    triplets.add(dofs[a], dofs[b], value);
                }
            }
        }
        let csr = csr.finish();
        triplets.finish();
        assert_eq!(csr.nnz(), triplets.nnz());
        assert_eq!(csr.csr(), triplets.csr());
        let mut pattern = SymmetricPatternBuilder::new(2);
        pattern.add_element(&[0, 1]);
        assert_eq!(pattern.build().finish().nnz(), 0);
    }

    #[test]
    fn regularize_all_diagonal_inserts_missing_diagonal_entries() {
        let mut k = SparseMatrix::new(3);
        k.add(0, 1, 4.0);
        k.add(1, 2, 1.0);
        k.finish();
        assert_eq!(k.diagonal(), vec![0.0, 0.0, 0.0]);
        k.regularize_all_diagonal(1.0e-6);
        let diagonal = k.diagonal();
        assert!(diagonal.iter().all(|value| *value > 0.0), "{diagonal:?}");
        let dense = k.dense_submatrix(&[0, 1, 2]);
        for i in 0..3 {
            for j in 0..3 {
                assert!((dense[i * 3 + j] - dense[j * 3 + i]).abs() < 1e-15);
            }
        }
    }
}
