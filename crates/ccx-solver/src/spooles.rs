//! FFI binding to the system SPOOLES sparse direct solver.
//!
//! This follows the same factor/solve sequence as CalculiX `src/spooles.c`
//! for a real symmetric matrix: graph ordering with the best of nested
//! dissection and multisection, symbolic factorization, numeric frontal
//! factorization and a dense-matrix RHS solve.

#![allow(unsafe_code)]
#![allow(clippy::upper_case_acronyms)]

use std::ffi::c_void;
use std::ptr::null_mut;

use crate::{SolveError, sparse::SparseMatrix};

#[repr(C)]
struct Graph {
    _private: [u8; 0],
}
#[repr(C)]
struct ETree {
    _private: [u8; 0],
}
#[repr(C)]
struct IV {
    _private: [u8; 0],
}
#[repr(C)]
struct IVL {
    _private: [u8; 0],
}
#[repr(C)]
struct InpMtx {
    _private: [u8; 0],
}
#[repr(C)]
struct FrontMtx {
    _private: [u8; 0],
}
#[repr(C)]
struct SubMtxManager {
    _private: [u8; 0],
}
#[repr(C)]
struct ChvManager {
    _private: [u8; 0],
}
#[repr(C)]
struct Chv {
    _private: [u8; 0],
}
#[repr(C)]
struct DenseMtx {
    _private: [u8; 0],
}

const SPOOLES_REAL: i32 = 1;
const INPMTX_BY_ROWS: i32 = 1;
const INPMTX_BY_CHEVRONS: i32 = 3;
const INPMTX_BY_VECTORS: i32 = 3;
const FRONTMTX_DENSE_FRONTS: i32 = 0;
const SPOOLES_PIVOTING: i32 = 1;
const NO_LOCK: i32 = 0;
const DEBUG_LVL: i32 = 0;
const RNDSEED: i32 = 7892713;
const MAGIC_DTOL: f64 = 0.0;
const MAGIC_TAU: f64 = 100.0;
const TUNE_MAXZEROS: i32 = 1000;
const TUNE_MAXDOMAINSIZE: i32 = 800;
const TUNE_MAXSIZE: i32 = 64;

#[link(name = "spooles")]
unsafe extern "C" {
    fn Graph_new() -> *mut Graph;
    fn Graph_init2(
        g: *mut Graph,
        kind: i32,
        nvtx: i32,
        nvbnd: i32,
        nedges: i32,
        totvwght: i32,
        totewght: i32,
        adjIVL: *mut IVL,
        vwghts: *mut i32,
        ewghtIVL: *mut IVL,
    );
    fn Graph_free(g: *mut Graph);

    fn InpMtx_new() -> *mut InpMtx;
    fn InpMtx_init(mtx: *mut InpMtx, coord: i32, input_mode: i32, maxnent: i32, maxnvec: i32);
    fn InpMtx_inputRealEntry(mtx: *mut InpMtx, row: i32, col: i32, value: f64);
    fn InpMtx_fullAdjacency(mtx: *mut InpMtx) -> *mut IVL;
    fn InpMtx_permute(mtx: *mut InpMtx, row_perm: *mut i32, col_perm: *mut i32);
    fn InpMtx_mapToUpperTriangle(mtx: *mut InpMtx);
    fn InpMtx_changeCoordType(mtx: *mut InpMtx, coord: i32);
    fn InpMtx_changeStorageMode(mtx: *mut InpMtx, mode: i32);
    fn InpMtx_free(mtx: *mut InpMtx);

    fn IVL_tsize(ivl: *mut IVL) -> i32;
    fn IVL_free(ivl: *mut IVL);
    fn IV_entries(iv: *mut IV) -> *mut i32;
    fn IV_free(iv: *mut IV);

    fn orderViaBestOfNDandMS(
        graph: *mut Graph,
        maxdomainsize: i32,
        maxzeros: i32,
        maxsize: i32,
        seed: i32,
        msglvl: i32,
        msg_file: *mut c_void,
    ) -> *mut ETree;
    fn ETree_oldToNewVtxPerm(etree: *mut ETree) -> *mut IV;
    fn ETree_newToOldVtxPerm(etree: *mut ETree) -> *mut IV;
    fn ETree_permuteVertices(etree: *mut ETree, perm: *mut IV);
    fn ETree_free(etree: *mut ETree);

    fn SymbFac_initFromInpMtx(etree: *mut ETree, mtx: *mut InpMtx) -> *mut IVL;

    fn FrontMtx_new() -> *mut FrontMtx;
    fn FrontMtx_init(
        front: *mut FrontMtx,
        etree: *mut ETree,
        symbfac: *mut IVL,
        kind: i32,
        symmetry: i32,
        sparsity: i32,
        pivoting: i32,
        lock: i32,
        myid: i32,
        owners: *mut IV,
        manager: *mut SubMtxManager,
        msglvl: i32,
        msg_file: *mut c_void,
    );
    fn FrontMtx_factorInpMtx(
        front: *mut FrontMtx,
        mtx: *mut InpMtx,
        tau: f64,
        droptol: f64,
        chvmanager: *mut ChvManager,
        perror: *mut i32,
        cpus: *mut f64,
        stats: *mut i32,
        msglvl: i32,
        msg_file: *mut c_void,
    ) -> *mut Chv;
    fn FrontMtx_postProcess(front: *mut FrontMtx, msglvl: i32, msg_file: *mut c_void);
    fn FrontMtx_solve(
        front: *mut FrontMtx,
        solution: *mut DenseMtx,
        rhs: *mut DenseMtx,
        manager: *mut SubMtxManager,
        cpus: *mut f64,
        msglvl: i32,
        msg_file: *mut c_void,
    );
    fn FrontMtx_free(front: *mut FrontMtx);

    fn SubMtxManager_new() -> *mut SubMtxManager;
    fn SubMtxManager_init(manager: *mut SubMtxManager, lock: i32, mode: i32);
    fn SubMtxManager_free(manager: *mut SubMtxManager);

    fn ChvManager_new() -> *mut ChvManager;
    fn ChvManager_init(manager: *mut ChvManager, lock: i32, mode: i32);
    fn ChvManager_free(manager: *mut ChvManager);

    fn DenseMtx_new() -> *mut DenseMtx;
    fn DenseMtx_init(
        mtx: *mut DenseMtx,
        kind: i32,
        rowid: i32,
        colid: i32,
        nrow: i32,
        ncol: i32,
        inc1: i32,
        inc2: i32,
    );
    fn DenseMtx_zero(mtx: *mut DenseMtx);
    fn DenseMtx_setRealEntry(mtx: *mut DenseMtx, row: i32, col: i32, value: f64);
    fn DenseMtx_permuteRows(mtx: *mut DenseMtx, perm: *mut IV);
    fn DenseMtx_entries(mtx: *mut DenseMtx) -> *mut f64;
    fn DenseMtx_free(mtx: *mut DenseMtx);
}

/// Check whether a finished CSR matrix is symmetric within round-off.
fn matrix_is_symmetric(matrix: &SparseMatrix) -> bool {
    let (indptr, indices, values) = matrix.csr();
    let n = matrix.n();
    if indptr.len() < n + 1 {
        return false;
    }
    for row in 0..n {
        for k in indptr[row]..indptr[row + 1] {
            let col = indices[k];
            if col > row {
                let start = indptr[col];
                let end = indptr[col + 1];
                let Ok(pos) = indices[start..end].binary_search(&row) else {
                    return false;
                };
                let other = values[start + pos];
                let value = values[k];
                if (value - other).abs() > 1.0e-10 * (1.0 + value.abs().max(other.abs())) {
                    return false;
                }
            }
        }
    }
    true
}

/// Reusable SPOOLES factorisation of a real symmetric sparse matrix.
pub struct SpoolesFactor {
    n: usize,
    front: *mut FrontMtx,
    manager: *mut SubMtxManager,
    etree: *mut ETree,
    old_to_new: *mut IV,
    new_to_old: *mut IV,
}

unsafe impl Send for SpoolesFactor {}

impl SpoolesFactor {
    /// Matrix dimension of this factorisation.
    pub fn n(&self) -> usize {
        self.n
    }

    /// Factor a finished real matrix, choosing symmetric or nonsymmetric
    /// SPOOLES input from the matrix values.
    pub fn factor_auto(matrix: &SparseMatrix) -> Result<Self, SolveError> {
        let n = matrix.n();
        if n == 0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let symmetric = matrix_is_symmetric(matrix);
        let map: Vec<usize> = (0..n).collect();
        Self::factor_mapped(matrix, &map, n, symmetric)
    }

    /// Factor the principal submatrix on `indep` without materialising a
    /// separate reduced sparse matrix.
    pub fn factor_subset(matrix: &SparseMatrix, indep: &[usize]) -> Result<Self, SolveError> {
        if indep.is_empty() || matrix.n() < *indep.iter().max().unwrap_or(&0usize) + 1 {
            return Err(SolveError::Singular { dof: 0 });
        }
        let mut map = vec![usize::MAX; matrix.n()];
        for (local, &global) in indep.iter().enumerate() {
            map[global] = local;
        }
        Self::factor_mapped(matrix, &map, indep.len(), true)
    }

    fn factor_mapped(
        matrix: &SparseMatrix,
        map: &[usize],
        n: usize,
        symmetric: bool,
    ) -> Result<Self, SolveError> {
        if n == 0 {
            return Err(SolveError::Singular { dof: 0 });
        }
        if n > i32::MAX as usize {
            return Err(SolveError::InvalidOption {
                name: "SPOOLES size",
                detail: "matrix dimension exceeds 32-bit SPOOLES indexing".to_string(),
            });
        }
        let size = n as i32;
        let (indptr, indices, values) = matrix.csr();
        if indptr.len() < matrix.n() + 1 || map.len() < matrix.n() {
            return Err(SolveError::Singular { dof: 0 });
        }
        // Count the lower triangle (including diagonal): the opposite triangle
        // is implicit for a symmetric SPOOLES input matrix.
        let mut nent = 0usize;
        for row in 0..matrix.n() {
            let local_row = map[row];
            if local_row == usize::MAX {
                continue;
            }
            for k in indptr[row]..indptr[row + 1] {
                let local_col = map[indices[k]];
                if local_col != usize::MAX && (!symmetric || local_col <= local_row) {
                    nent += 1;
                }
            }
        }
        if nent > i32::MAX as usize {
            return Err(SolveError::InvalidOption {
                name: "SPOOLES entries",
                detail: "matrix entries exceed 32-bit SPOOLES indexing".to_string(),
            });
        }

        unsafe {
            let mtx = InpMtx_new();
            InpMtx_init(mtx, INPMTX_BY_ROWS, SPOOLES_REAL, nent as i32, size);
            for row in 0..matrix.n() {
                let local_row = map[row];
                if local_row == usize::MAX {
                    continue;
                }
                for k in indptr[row]..indptr[row + 1] {
                    let local_col = map[indices[k]];
                    if local_col != usize::MAX && (!symmetric || local_col <= local_row) {
                        InpMtx_inputRealEntry(
                            mtx,
                            local_row as i32,
                            local_col as i32,
                            values[k],
                        );
                    }
                }
            }
            InpMtx_changeStorageMode(mtx, INPMTX_BY_VECTORS);

            let graph = Graph_new();
            let adj = InpMtx_fullAdjacency(mtx);
            let nedges = IVL_tsize(adj);
            Graph_init2(
                graph,
                0,
                size,
                0,
                nedges,
                size,
                nedges,
                adj,
                null_mut(),
                null_mut(),
            );
            let etree = orderViaBestOfNDandMS(
                graph,
                TUNE_MAXDOMAINSIZE,
                TUNE_MAXZEROS,
                TUNE_MAXSIZE,
                RNDSEED,
                DEBUG_LVL,
                null_mut(),
            );
            let old_to_new = ETree_oldToNewVtxPerm(etree);
            let new_to_old = ETree_newToOldVtxPerm(etree);
            let old_to_new_entries = IV_entries(old_to_new);
            ETree_permuteVertices(etree, old_to_new);
            InpMtx_permute(mtx, old_to_new_entries, old_to_new_entries);
            if symmetric {
                InpMtx_mapToUpperTriangle(mtx);
            }
            InpMtx_changeCoordType(mtx, INPMTX_BY_CHEVRONS);
            InpMtx_changeStorageMode(mtx, INPMTX_BY_VECTORS);
            let symbfac = SymbFac_initFromInpMtx(etree, mtx);

            let front = FrontMtx_new();
            let manager = SubMtxManager_new();
            SubMtxManager_init(manager, NO_LOCK, 0);
            FrontMtx_init(
                front,
                etree,
                symbfac,
                SPOOLES_REAL,
                if symmetric { 0 } else { 2 },
                FRONTMTX_DENSE_FRONTS,
                SPOOLES_PIVOTING,
                NO_LOCK,
                0,
                null_mut(),
                manager,
                DEBUG_LVL,
                null_mut(),
            );
            let chvmanager = ChvManager_new();
            ChvManager_init(chvmanager, NO_LOCK, 1);
            let mut error = 0i32;
            let mut cpus = [0.0f64; 10];
            let mut stats = [0i32; 20];
            let root = FrontMtx_factorInpMtx(
                front,
                mtx,
                MAGIC_TAU,
                MAGIC_DTOL,
                chvmanager,
                &mut error,
                cpus.as_mut_ptr(),
                stats.as_mut_ptr(),
                DEBUG_LVL,
                null_mut(),
            );
            ChvManager_free(chvmanager);
            InpMtx_free(mtx);
            Graph_free(graph);
            IVL_free(symbfac);

            if !root.is_null() || error >= 0 || front.is_null() {
                FrontMtx_free(front);
                SubMtxManager_free(manager);
                IV_free(new_to_old);
                IV_free(old_to_new);
                ETree_free(etree);
                return Err(SolveError::Singular { dof: 0 });
            }
            FrontMtx_postProcess(front, DEBUG_LVL, null_mut());
            Ok(Self {
                n,
                front,
                manager,
                etree,
                old_to_new,
                new_to_old,
            })
        }
    }

    /// Solve `A x = b`, overwriting `b` with `x`.
    pub fn solve(&self, b: &mut [f64]) -> Result<(), SolveError> {
        let n = self.n;
        if b.len() < n {
            return Err(SolveError::Singular { dof: b.len() });
        }
        unsafe {
            let rhs = DenseMtx_new();
            DenseMtx_init(rhs, SPOOLES_REAL, 0, 0, n as i32, 1, 1, n as i32);
            DenseMtx_zero(rhs);
            for (i, &value) in b[..n].iter().enumerate() {
                DenseMtx_setRealEntry(rhs, i as i32, 0, value);
            }
            DenseMtx_permuteRows(rhs, self.old_to_new);
            let solution = DenseMtx_new();
            DenseMtx_init(solution, SPOOLES_REAL, 0, 0, n as i32, 1, 1, n as i32);
            DenseMtx_zero(solution);
            let mut cpus = [0.0f64; 10];
            FrontMtx_solve(
                self.front,
                solution,
                rhs,
                self.manager,
                cpus.as_mut_ptr(),
                DEBUG_LVL,
                null_mut(),
            );
            DenseMtx_permuteRows(solution, self.new_to_old);
            let entries = DenseMtx_entries(solution);
            if entries.is_null() {
                DenseMtx_free(solution);
                DenseMtx_free(rhs);
                return Err(SolveError::Singular { dof: 0 });
            }
            std::ptr::copy_nonoverlapping(entries, b.as_mut_ptr(), n);
            DenseMtx_free(solution);
            DenseMtx_free(rhs);
        }
        Ok(())
    }
}

impl Drop for SpoolesFactor {
    fn drop(&mut self) {
        unsafe {
            FrontMtx_free(self.front);
            IV_free(self.new_to_old);
            IV_free(self.old_to_new);
            SubMtxManager_free(self.manager);
            ETree_free(self.etree);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::needless_range_loop)]
    fn spooles_solves_nonsymmetric_small() {
        let mut m = SparseMatrix::new(3);
        let a = [[4.0, 2.0, 0.0], [1.0, 5.0, 1.0], [0.0, 2.0, 6.0]];
        for i in 0..3 {
            for j in 0..3 {
                m.add_unsymmetric(i, j, a[i][j]);
            }
        }
        m.finish();
        let x = [1.0, -2.0, 3.0];
        let mut b = vec![0.0; 3];
        for i in 0..3 {
            for j in 0..3 { b[i] += a[i][j] * x[j]; }
        }
        let factor = SpoolesFactor::factor_auto(&m).expect("factor");
        factor.solve(&mut b).expect("solve");
        for i in 0..3 { assert!((b[i]-x[i]).abs() < 1e-9, "{b:?}"); }
    }
}
