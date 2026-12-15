//! Dense-Cholesky vs sparse-direct crossover.
//!
//! The solver threshold `SolveOptions::max_dense_dofs` is chosen from this
//! measurement: the same reduced `K q = b` system is solved both with the
//! dense Cholesky path (including forming the dense reduced matrix) and with
//! the sparse direct `L D Lᵀ` path (including forming the sparse reduced
//! matrix).  The crossover is where the two curves meet; above it the sparse
//! path is faster and uses far less memory.

use std::time::Instant;

use ccx_solver::{
    ReducedSystem, assemble_loads, assemble_stiffness, build_constraints, direct::solve_ldlt,
    solve::solve_dense,
};

use crate::BenchError;
use crate::mesh::{clamp_left_and_load, structured_hex};
use crate::stats::{BenchConfig, Stats, bench};

/// One crossover measurement.
#[derive(Debug, Clone)]
pub struct CrossoverRow {
    /// Case label (`cross-8`, ...).
    pub name: String,
    /// Reduced unknowns.
    pub reduced: usize,
    /// Dense Cholesky path (matrix + factorisation).
    pub dense: Stats,
    /// Sparse direct path (matrix + factorisation).
    pub sparse: Stats,
}

impl CrossoverRow {
    /// Dense time divided by sparse time (`> 1` means sparse is faster).
    pub fn dense_over_sparse(&self) -> f64 {
        self.dense.median / self.sparse.median.max(f64::MIN_POSITIVE)
    }
}

/// Cube sizes measured by `--quick`.
pub fn quick_sizes() -> &'static [usize] {
    &[3, 4, 5, 6]
}

/// Cube sizes measured by a full run (straddles the crossover).
pub fn full_sizes() -> &'static [usize] {
    &[3, 4, 5, 6, 7, 8, 9]
}

/// Run the crossover group for the given cube sizes.
pub fn run(cfg: &BenchConfig, sizes: &[usize]) -> Result<Vec<CrossoverRow>, BenchError> {
    let mut rows = Vec::with_capacity(sizes.len());
    for &size in sizes {
        let mut model = structured_hex(size, size, size);
        clamp_left_and_load(&mut model, 2);
        let system = assemble_stiffness(&model)?;
        let dofmap = &system.dofmap;
        let matrix = &system.stiffness;
        let step = model
            .steps
            .first()
            .ok_or_else(|| BenchError::Other("crossover case has no step".to_string()))?;
        let f = assemble_loads(&model, dofmap, step)?;
        let constraints = build_constraints(&model, dofmap, step)?;
        let reduced = ReducedSystem::build(dofmap, &constraints);
        let n = reduced.len();
        if n == 0 {
            return Err(BenchError::Other(format!("cross-{size}: no unknowns")));
        }

        // Validate both paths once before timing them.
        {
            let mut a = reduced.dense_matrix(matrix);
            let mut b = reduced.reduced_rhs(matrix, &f);
            solve_dense(&mut a, n, &mut b)?;
            let a = reduced.reduced_sparse(matrix);
            let mut b = reduced.reduced_rhs(matrix, &f);
            solve_ldlt(&a, &mut b)?;
        }

        let dense = bench(cfg, || {
            let start = Instant::now();
            let mut a = reduced.dense_matrix(matrix);
            let mut b = reduced.reduced_rhs(matrix, &f);
            if solve_dense(&mut a, n, &mut b).is_err() {
                return f64::NAN;
            }
            start.elapsed().as_nanos() as f64
        })
        .stats;
        let sparse = bench(cfg, || {
            let start = Instant::now();
            let a = reduced.reduced_sparse(matrix);
            let mut b = reduced.reduced_rhs(matrix, &f);
            if solve_ldlt(&a, &mut b).is_err() {
                return f64::NAN;
            }
            start.elapsed().as_nanos() as f64
        })
        .stats;

        rows.push(CrossoverRow {
            name: format!("cross-{size}"),
            reduced: n,
            dense,
            sparse,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossover_grows_and_reports_both_paths() {
        let cfg = BenchConfig {
            runs: 3,
            warmup: 1,
            min_sample_ns: 0,
        };
        let rows = run(&cfg, &[4, 5]).unwrap();
        assert_eq!(rows.len(), 2);
        assert!(rows[1].reduced > rows[0].reduced);
        for row in &rows {
            assert!(row.dense.median > 0.0);
            assert!(row.sparse.median > 0.0);
            assert!(row.dense_over_sparse().is_finite());
        }
    }
}
