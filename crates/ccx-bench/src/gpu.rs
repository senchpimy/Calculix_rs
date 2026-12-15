//! Optional GPU benchmark group (`--gpu`, requires the `gpu` feature).
//!
//! The same reduced `K q = b` system is solved with the CPU Jacobi-CG
//! reference (`f64`) and with the CubeCL `f32` device solver.  The GPU matrix
//! is uploaded once outside the timed region, so the reported time is the
//! solve itself (RHS upload, kernels and final read-back); setup cost is
//! reported separately.  Accuracy is the relative infinity-norm difference
//! between the GPU and CPU solutions.

use std::time::Instant;

use ccx_solver::gpu::GpuCgSolver;
use ccx_solver::{
    ReducedSystem, SparseMatrix, assemble_loads, assemble_stiffness, build_constraints,
    solve::solve_cg_with_stats,
};

use crate::BenchError;
use crate::assembly::{Case, MeshKind, cube_cases};
use crate::mesh::clamp_left_and_load;
use crate::stats::{BenchConfig, Stats, summarize};

/// One row of the GPU table.
#[derive(Debug, Clone)]
pub struct GpuRow {
    /// Case name (`cube-15-gpu`).
    pub name: String,
    /// Reduced unknowns.
    pub reduced: usize,
    /// CPU Jacobi-CG time (`f64`, reference).
    pub cpu: Stats,
    /// GPU Jacobi-CG time (`f32`).
    pub gpu: Stats,
    /// Matrix/diagonal upload time, measured once.
    pub setup_ns: f64,
    /// Relative infinity-norm difference to the CPU solution.
    pub rel_error: f64,
    /// CPU CG iterations.
    pub cpu_iterations: usize,
    /// GPU CG iterations.
    pub gpu_iterations: usize,
    /// CPU final relative residual.
    pub cpu_residual: f64,
    /// GPU final relative residual.
    pub gpu_residual: f64,
}

impl GpuRow {
    /// CPU/GPU speedup (`> 1` means the GPU path is faster).
    pub fn speedup(&self) -> f64 {
        if self.gpu.median > 0.0 {
            self.cpu.median / self.gpu.median
        } else {
            f64::INFINITY
        }
    }
}

/// Run the GPU group on one `C3D8` cube of the requested size.
pub fn run(cfg: &BenchConfig, size: usize) -> Result<Vec<GpuRow>, BenchError> {
    let case: Case = cube_cases(&[size])
        .pop()
        .ok_or_else(|| BenchError::Other("GPU benchmark needs a case".to_string()))?;
    let mut model = case.model.clone();
    let load_dof = match case.kind {
        MeshKind::Cube => 2,
        MeshKind::Plate => 1,
    };
    clamp_left_and_load(&mut model, load_dof);

    let system = assemble_stiffness(&model)?;
    let dofmap = &system.dofmap;
    let matrix = &system.stiffness;
    let step = model
        .steps
        .first()
        .ok_or_else(|| BenchError::Other("GPU case has no step".to_string()))?;
    let f = assemble_loads(&model, dofmap, step)?;
    let constraints = build_constraints(&model, dofmap, step)?;
    let reduced = ReducedSystem::build(dofmap, &constraints);
    let n = reduced.len();
    if n == 0 {
        return Err(BenchError::Other(format!("{}: no unknowns", case.name)));
    }
    let b = reduced.reduced_rhs(matrix, &f);
    let diag = reduced.jacobi_diagonal(matrix);
    let reduced_matrix: SparseMatrix = reduced.reduced_sparse(matrix);

    // CPU reference solution and timing.
    let cpu_ref = solve_cg_with_stats(|v| reduced.matvec(matrix, v), &diag, &b, 1.0e-12)?;
    let mut cpu_samples = Vec::with_capacity(cfg.runs.max(1));
    for run in 0..(cfg.warmup + cfg.runs.max(1)) {
        let start = Instant::now();
        let result = solve_cg_with_stats(|v| reduced.matvec(matrix, v), &diag, &b, 1.0e-12)?;
        let elapsed = start.elapsed().as_nanos() as f64;
        if run >= cfg.warmup {
            cpu_samples.push(elapsed);
        }
        std::hint::black_box(result);
    }

    // GPU setup is outside the timed loop: the assembled matrix and diagonal
    // are uploaded once and reused for every solve.
    let start = Instant::now();
    let gpu_solver = GpuCgSolver::new(&reduced_matrix, &diag)?;
    let setup_ns = start.elapsed().as_nanos() as f64;

    let mut gpu_samples = Vec::with_capacity(cfg.runs.max(1));
    let mut gpu_last = Vec::new();
    let mut gpu_iterations = 0;
    let mut gpu_residual = 0.0;
    for run in 0..(cfg.warmup + cfg.runs.max(1)) {
        let start = Instant::now();
        let (solution, stats) = gpu_solver.solve(&b, 1.0e-6)?;
        let elapsed = start.elapsed().as_nanos() as f64;
        if run >= cfg.warmup {
            gpu_samples.push(elapsed);
        }
        gpu_last = solution;
        gpu_iterations = stats.iterations;
        gpu_residual = stats.residual;
    }

    let scale = cpu_ref
        .solution
        .iter()
        .fold(0.0f64, |a, v| a.max(v.abs()))
        .max(1.0);
    let rel_error = gpu_last
        .iter()
        .zip(&cpu_ref.solution)
        .map(|(g, c)| (g - c).abs())
        .fold(0.0f64, f64::max)
        / scale;

    // Independent residual of the GPU solution on the CPU matrix.
    let ax = reduced_matrix.mul(&gpu_last);
    let max_r = ax
        .iter()
        .zip(&b)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    let max_b = b.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1.0);
    let verified_residual = max_r / max_b;

    Ok(vec![GpuRow {
        name: format!("{}-gpu", case.name),
        reduced: n,
        cpu: summarize(&cpu_samples),
        gpu: summarize(&gpu_samples),
        setup_ns,
        rel_error: rel_error.max(verified_residual),
        cpu_iterations: cpu_ref.stats.iterations,
        gpu_iterations,
        cpu_residual: cpu_ref.stats.residual,
        gpu_residual,
    }])
}

/// Markdown section for the optional GPU group.
pub fn section(rows: &[GpuRow]) -> crate::report::Section {
    let mut section = crate::report::Section::new(
        "10. GPU solver (CubeCL)",
        &[
            "case",
            "reduced",
            "CPU CG [ms]",
            "sd [ms]",
            "GPU CG [ms]",
            "sd [ms]",
            "speedup",
            "setup [ms]",
            "rel. error",
            "CPU iters",
            "GPU iters",
            "GPU residual",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.reduced.to_string(),
            &format!("{:.3}", row.cpu.median / 1.0e6),
            &format!("{:.3}", row.cpu.stddev / 1.0e6),
            &format!("{:.3}", row.gpu.median / 1.0e6),
            &format!("{:.3}", row.gpu.stddev / 1.0e6),
            &format!("{:.3}", row.speedup()),
            &format!("{:.3}", row.setup_ns / 1.0e6),
            &format!("{:.2e}", row.rel_error),
            &row.cpu_iterations.to_string(),
            &row.gpu_iterations.to_string(),
            &format!("{:.2e}", row.gpu_residual),
        ]);
    }
    section.note(
        "Optional `--gpu` group, built with `--features gpu` (CubeCL 0.11.4, \
         wgpu/WGSL). The CPU reference is the `f64` Jacobi-CG of \
         `ccx_solver::solve`; the device path computes in `f32` because WGSL \
         has no `f64`. The matrix and diagonal are uploaded once (`setup`), \
         while the reported solve time includes the RHS upload and the final \
         read-back. `rel. error` is the relative infinity norm against the CPU \
         solution, also bounded below by the independently recomputed GPU \
         residual on the CPU matrix.",
    );
    section
}

/// JSON entries for the optional GPU group.
pub fn entries(rows: &[GpuRow]) -> Vec<crate::report::JsonEntry> {
    rows.iter()
        .map(|row| {
            crate::report::JsonEntry::new(
                "gpu",
                format!("solve-{}", row.name),
                row.gpu.median,
                row.gpu.stddev,
                "ns",
                row.gpu.samples,
            )
            .with("reduced", row.reduced.to_string())
            .with("cpu_ns", format!("{:.1}", row.cpu.median))
            .with("speedup", format!("{:.3}", row.speedup()))
            .with("setup_ns", format!("{:.1}", row.setup_ns))
            .with("rel_error", format!("{:.3e}", row.rel_error))
            .with("cpu_iterations", row.cpu_iterations.to_string())
            .with("gpu_iterations", row.gpu_iterations.to_string())
            .with("cpu_residual", format!("{:.3e}", row.cpu_residual))
            .with("gpu_residual", format!("{:.3e}", row.gpu_residual))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::BenchConfig;

    #[test]
    fn gpu_group_solves_a_small_cube() {
        let cfg = BenchConfig {
            runs: 1,
            warmup: 0,
            min_sample_ns: 0,
        };
        let rows = run(&cfg, 4).unwrap();
        assert_eq!(rows.len(), 1);
        assert!(rows[0].reduced > 0);
        assert!(rows[0].rel_error < 1.0e-3, "error {}", rows[0].rel_error);
        assert!(rows[0].gpu_iterations > 0);
        assert!(rows[0].speedup() > 0.0);
    }
}
