//! Solver scaling on the assembly meshes.
//!
//! The benchmark reproduces the linear static path of `ccx-solver` from its
//! public API: assemble `K`, build the step load vector, eliminate the clamped
//! face with [`ccx_solver::build_constraints`] and
//! [`ccx_solver::ReducedSystem`], then follow the same threshold logic as
//! `solve()`:
//!
//! * `n <= max_dense_dofs` (default 256) — dense Cholesky;
//! * `n <= max_direct_dofs` (default 250000) — sparse direct `L D Lᵀ`;
//! * otherwise — Jacobi-preconditioned CG.
//!
//! The residual is recomputed independently from the reduced matrix, so it is
//! a verification of the reported solution and not a value copied from the
//! solver.  CG iteration counts come from [`solve_cg_with_stats`].

use std::time::Instant;

use ccx_solver::{
    ReducedSystem, SolveOptions, assemble_loads, assemble_stiffness, build_constraints,
    direct::solve_ldlt,
    solve::{solve_cg_with_stats, solve_dense},
};

use crate::BenchError;
use crate::assembly::{Case, MeshKind};
use crate::mesh::clamp_left_and_load;
use crate::stats::{BenchConfig, Stats, summarize};

/// Which solver path was exercised.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolvePath {
    /// Dense Cholesky (`n <= max_dense_dofs`).
    Dense,
    /// Sparse direct `L D Lᵀ` (`n <= max_direct_dofs`).
    SparseDirect,
    /// Jacobi-preconditioned CG (forced by a zero direct threshold).
    ConjugateGradient,
}

impl SolvePath {
    /// Label used in the report.
    pub fn label(self) -> &'static str {
        match self {
            SolvePath::Dense => "dense Cholesky",
            SolvePath::SparseDirect => "sparse direct LDL^T",
            SolvePath::ConjugateGradient => "Jacobi CG",
        }
    }
}

/// One row of the solver table.
#[derive(Debug, Clone)]
pub struct SolveRow {
    /// Case name (suffix `-cg` marks the forced iterative run).
    pub name: String,
    /// Mesh family.
    pub kind: MeshKind,
    /// Global dofs.
    pub dofs: usize,
    /// Reduced unknowns after elimination.
    pub reduced: usize,
    /// Path selected by the thresholds.
    pub path: SolvePath,
    /// Time to form the reduced matrix and right-hand side.
    pub matrix: Stats,
    /// Time of the factorisation/solve only.
    pub solve: Stats,
    /// Relative infinity-norm residual of `K u = f` on the reduced system.
    pub residual: f64,
    /// CG iteration count, when the public API reports it (it does not).
    pub iterations: Option<usize>,
}

impl SolveRow {
    /// Total reduced-system time (matrix + solve medians), in nanoseconds.
    pub fn total_ns(&self) -> f64 {
        self.matrix.median + self.solve.median
    }
}

/// Run the solver group on `cases`, plus one forced-CG case.
pub fn run(cfg: &BenchConfig, cases: &[Case]) -> Result<Vec<SolveRow>, BenchError> {
    let mut rows = Vec::with_capacity(cases.len() + 1);
    for case in cases {
        rows.push(solve_one(cfg, case, false)?);
    }
    // Force CG on a medium cube so the iterative fallback is measured without
    // needing more than 250k dofs.
    let cg_case = cases
        .iter()
        .find(|case| case.kind == MeshKind::Cube && case.size >= 10)
        .or_else(|| cases.iter().rev().find(|case| case.kind == MeshKind::Cube));
    if let Some(case) = cg_case {
        rows.push(solve_one(cfg, case, true)?);
    }
    Ok(rows)
}

fn solve_one(cfg: &BenchConfig, case: &Case, force_cg: bool) -> Result<SolveRow, BenchError> {
    let mut model = case.model.clone();
    let load_dof = match case.kind {
        MeshKind::Cube => 2,
        MeshKind::Plate => 1,
    };
    clamp_left_and_load(&mut model, load_dof);

    let mut opts = SolveOptions::default();
    if force_cg {
        opts.max_direct_dofs = 0;
    }

    let system = assemble_stiffness(&model)?;
    let dofmap = &system.dofmap;
    let matrix = &system.stiffness;
    let step = model
        .steps
        .first()
        .ok_or_else(|| BenchError::Other("case has no step".to_string()))?;
    let f = assemble_loads(&model, dofmap, step)?;
    let constraints = build_constraints(&model, dofmap, step)?;
    let reduced = ReducedSystem::build(dofmap, &constraints);
    let n = reduced.len();
    if n == 0 {
        return Err(BenchError::Other(format!("{}: no unknowns", case.name)));
    }
    let path = if n <= opts.max_dense_dofs && !force_cg {
        SolvePath::Dense
    } else if n <= opts.max_direct_dofs && !force_cg {
        SolvePath::SparseDirect
    } else {
        SolvePath::ConjugateGradient
    };

    let runs = cfg.runs.max(1);
    let mut matrix_samples = Vec::with_capacity(runs);
    let mut solve_samples = Vec::with_capacity(runs);
    let mut last_q: Vec<f64> = Vec::new();
    let mut iterations: Option<usize> = None;

    for run in 0..(cfg.warmup + runs) {
        let (q, matrix_ns, solve_ns) = match path {
            SolvePath::Dense => {
                let start = Instant::now();
                let mut a = reduced.dense_matrix(matrix);
                let mut b = reduced.reduced_rhs(matrix, &f);
                let matrix_ns = start.elapsed().as_nanos() as f64;
                let start = Instant::now();
                solve_dense(&mut a, n, &mut b)?;
                (b, matrix_ns, start.elapsed().as_nanos() as f64)
            }
            SolvePath::SparseDirect => {
                let start = Instant::now();
                let a = reduced.reduced_sparse(matrix);
                let mut b = reduced.reduced_rhs(matrix, &f);
                let matrix_ns = start.elapsed().as_nanos() as f64;
                let start = Instant::now();
                solve_ldlt(&a, &mut b)?;
                (b, matrix_ns, start.elapsed().as_nanos() as f64)
            }
            SolvePath::ConjugateGradient => {
                let start = Instant::now();
                let b = reduced.reduced_rhs(matrix, &f);
                let diag = reduced.jacobi_diagonal(matrix);
                let matrix_ns = start.elapsed().as_nanos() as f64;
                let start = Instant::now();
                let result =
                    solve_cg_with_stats(|v| reduced.matvec(matrix, v), &diag, &b, opts.tolerance)?;
                iterations = Some(result.stats.iterations);
                (
                    result.solution,
                    matrix_ns,
                    start.elapsed().as_nanos() as f64,
                )
            }
        };
        last_q = q;
        if run >= cfg.warmup {
            matrix_samples.push(matrix_ns);
            solve_samples.push(solve_ns);
        }
    }

    let residual = reduced_residual(&reduced, matrix, &f, &last_q);

    Ok(SolveRow {
        name: if force_cg {
            format!("{}-cg", case.name)
        } else {
            case.name.clone()
        },
        kind: case.kind,
        dofs: dofmap.ndof,
        reduced: n,
        path,
        matrix: summarize(&matrix_samples),
        solve: summarize(&solve_samples),
        residual,
        iterations,
    })
}

/// Relative infinity-norm residual `||A q - b|| / ||b||` of the reduced system.
fn reduced_residual(
    reduced: &ReducedSystem,
    matrix: &ccx_solver::SparseMatrix,
    f: &[f64],
    q: &[f64],
) -> f64 {
    let a = reduced.reduced_sparse(matrix);
    let b = reduced.reduced_rhs(matrix, f);
    let r = a.mul(q);
    let mut max_r = 0.0_f64;
    let mut max_b = 0.0_f64;
    for (ri, bi) in r.iter().zip(&b) {
        max_r = max_r.max((ri - bi).abs());
        max_b = max_b.max(bi.abs());
    }
    if max_b > 0.0 { max_r / max_b } else { max_r }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::cube_cases;

    #[test]
    fn paths_follow_the_documented_thresholds() {
        let cfg = BenchConfig {
            runs: 5,
            warmup: 1,
            min_sample_ns: 0,
        };
        // cube-3 has 81 dofs; cube-4 has 192. Both are dense, and the forced
        // CG row keeps the unit test fast even in a debug build.
        let cases = cube_cases(&[3, 4]);
        let rows = run(&cfg, &cases).unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].path, SolvePath::Dense);
        assert_eq!(rows[2].name, "cube-4-cg");
        assert_eq!(rows[2].path, SolvePath::ConjugateGradient);
        for row in &rows {
            assert!(
                row.residual < 1.0e-8,
                "{} residual {}",
                row.name,
                row.residual
            );
            assert!(row.solve.median > 0.0);
            assert!(row.matrix.median > 0.0);
        }
    }
}
