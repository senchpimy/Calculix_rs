//! Optional CubeCL GPU backend for the Jacobi-preconditioned conjugate-gradient
//! solver.
//!
//! This module is compiled only with the non-default `gpu` feature
//! (`gpu-cpu` selects cubecl's CPU runtime instead of wgpu).  The CPU path in
//! [`crate::solve`] remains the default and the numerical reference.
//!
//! # Kernels
//!
//! * [`spmv_kernel`] — `y = A x` on the assembled CSR storage, one row per
//!   unit.
//! * [`dot_kernel`] — `a · b` with a cube-wide shared-memory reduction.
//! * [`jacobi_kernel`] — `z = M⁻¹ r` for the Jacobi diagonal.
//! * [`update_xr_kernel`] / [`update_p_kernel`] — the two AXPY updates of the
//!   CG recurrence.
//!
//! All vectors stay resident in device buffers for the whole solve; only the
//! two dot products are read back per iteration and the final solution is
//! copied to the host.
//!
//! # Precision
//!
//! WGSL (the shader language behind the `wgpu` runtime used by the default
//! `gpu` feature) has **no `f64` type**.  The device path therefore computes
//! in `f32` and converts the assembled `f64` stiffness and load vectors on the
//! host.  Expect roughly 7 decimal digits of accuracy: a good GPU relative
//! residual is `1e-6`..`1e-5`, and the solution agrees with the `f64` CPU CG
//! to about `1e-4`..`1e-3` relative in the infinity norm.  The solve
//! tolerance is clamped to `1e-6` because a tighter `f32` target is below the
//! representable residual.  The generic cubecl CPU runtime can execute `f64`
//! kernels, but this module deliberately exposes the portable `f32` subset;
//! the `f64` CPU solver is the reference implementation.
//!
//! # Safety
//!
//! CubeCL's launch API takes buffer handles whose length is only checked at
//! runtime; constructing the arguments is therefore `unsafe`.  Every call is
//! localised here and the lengths come from the validated CSR/vector shapes,
//! so the only invariant is the one [`SparseMatrix::csr`] guarantees.
//!
//! # Running the GPU tests and benchmark
//!
//! ```text
//! # default build: no CubeCL dependency, CPU tests only
//! cargo test -p ccx-solver
//!
//! # CubeCL/wgpu kernel tests (Vulkan/Metal/DX12/WebGPU driver required)
//! cargo test -p ccx-solver --features gpu
//!
//! # optional benchmark group; `--quick` keeps it to cube-6
//! cargo run --release -p ccx-bench --features gpu -- --quick --gpu --skip-e2e
//! ```
//!
//! `gpu-cpu` (cubecl's LLVM CPU runtime) is an alternative backend for hosts
//! without a usable GPU driver; it needs LLVM at build time and is not part of
//! the default `gpu` feature.  It compiles the same kernels but the exposed
//! solver still uses `f32` for parity with the portable path.

#![allow(unsafe_code)]

use core::mem::size_of;

use cubecl::prelude::*;
use cubecl::server::Handle;

use crate::solve::{CG_MAX_ITERATIONS, CgStats};
use crate::sparse::SparseMatrix;

/// Number of units in the dot-product reduction cube.
const DOT_BLOCK: usize = 256;
/// Number of units per SpMV cube.
const SPMV_BLOCK: usize = 128;

/// Errors produced by the GPU backend.
#[derive(Debug, thiserror::Error)]
pub enum GpuError {
    /// The matrix has no rows.
    #[error("GPU solve requires a non-empty matrix")]
    EmptyMatrix,
    /// A matrix dimension or index does not fit cubecl's 32-bit indexing.
    #[error("GPU backend supports at most u32::MAX rows/entries (matrix has {n} rows)")]
    TooLarge {
        /// Matrix dimension.
        n: usize,
    },
    /// A vector length does not match the factorised matrix.
    #[error("vector length {actual} does not match matrix dimension {expected}")]
    Dimension {
        /// Expected length.
        expected: usize,
        /// Actual length.
        actual: usize,
    },
    /// The device/runtime reported an error (allocation, compilation, launch).
    #[error("GPU runtime error: {0}")]
    Runtime(String),
    /// The preconditioned system broke down.
    #[error("GPU CG breakdown at iteration {iteration}")]
    Breakdown {
        /// Iteration where the non-positive or non-finite scalar appeared.
        iteration: usize,
    },
    /// The iteration budget was exhausted.
    #[error("GPU CG did not converge in {iterations} iterations (relative residual {residual:e})")]
    NotConverged {
        /// Iterations performed.
        iterations: usize,
        /// Final relative residual.
        residual: f64,
    },
}

impl From<cubecl::server::ServerError> for GpuError {
    fn from(error: cubecl::server::ServerError) -> Self {
        GpuError::Runtime(error.to_string())
    }
}

/// Sparse matrix-vector product, one row per unit.
#[cube(launch)]
fn spmv_kernel(row_ptr: &[u32], columns: &[u32], values: &[f32], x: &[f32], y: &mut [f32]) {
    let row = ABSOLUTE_POS;
    if row + 1 < row_ptr.len() {
        let start = row_ptr[row] as usize;
        let end = row_ptr[row + 1] as usize;
        let mut sum = 0.0f32;
        for k in start..end {
            sum += values[k] * x[columns[k] as usize];
        }
        y[row] = sum;
    }
}

/// Dot product `a · b`, reduced across a single 256-unit cube.
#[cube(launch)]
fn dot_kernel(a: &[f32], b: &[f32], out: &mut [f32], #[comptime] block: usize) {
    let tid = UNIT_POS as usize;
    let mut sum = 0.0f32;
    let mut i = tid;
    while i < a.len() {
        sum += a[i] * b[i];
        i += block;
    }
    let mut shared = Shared::new_slice(block);
    shared[tid] = sum;
    sync_cube();
    // CubeCL cannot lower a runtime `while` containing `sync_cube` on WGSL;
    // the number of reduction levels is fixed by `DOT_BLOCK`.
    #[unroll]
    for level in 0..8 {
        let stride = block >> (level + 1);
        if tid < stride {
            let left = shared[tid];
            let right = shared[tid + stride];
            shared[tid] = left + right;
        }
        sync_cube();
    }
    if tid == 0 {
        out[0] = shared[0];
    }
}

/// Jacobi preconditioner: `z = r / diag`, with a safe identity fallback for
/// non-positive diagonals (the CPU path does the same).
#[cube(launch)]
fn jacobi_kernel(r: &[f32], diag: &[f32], z: &mut [f32]) {
    let i = ABSOLUTE_POS;
    if i < z.len() {
        let d = diag[i];
        if d > 0.0f32 {
            z[i] = r[i] / d;
        } else {
            z[i] = r[i];
        }
    }
}

/// `x += alpha p`, `r -= alpha Ap`.
#[cube(launch)]
fn update_xr_kernel(x: &mut [f32], r: &mut [f32], p: &[f32], ap: &[f32], alpha: f32) {
    let i = ABSOLUTE_POS;
    if i < x.len() {
        x[i] += alpha * p[i];
        r[i] -= alpha * ap[i];
    }
}

/// `p = z + beta p`; `beta = 0` copies `z` into `p`.
#[cube(launch)]
fn update_p_kernel(p: &mut [f32], z: &[f32], beta: f32) {
    let i = ABSOLUTE_POS;
    if i < p.len() {
        p[i] = z[i] + beta * p[i];
    }
}

/// Device-resident Jacobi-CG solver for one assembled CSR matrix.
///
/// The matrix (indices + `f32` values) and the diagonal are uploaded once by
/// [`GpuCgSolver::new`]; each call to [`GpuCgSolver::solve`] only uploads the
/// right-hand side and copies the final solution back.  This is the API the
/// benchmark uses to separate setup cost from solve cost.
pub struct GpuCgSolver {
    client: Client,
    n: usize,
    nnz: usize,
    row_ptr: Handle,
    columns: Handle,
    values: Handle,
    diag: Handle,
}

impl GpuCgSolver {
    /// Build a solver on cubecl's default runtime (`wgpu` for the `gpu`
    /// feature, CPU for `gpu-cpu`) and upload the matrix and diagonal.
    pub fn new(matrix: &SparseMatrix, diag: &[f64]) -> Result<Self, GpuError> {
        Self::with_client(cubecl::Device::default().client(), matrix, diag)
    }

    /// Build a solver on an explicit cubecl client (used by tests to choose a
    /// backend).
    pub fn with_client(
        client: Client,
        matrix: &SparseMatrix,
        diag: &[f64],
    ) -> Result<Self, GpuError> {
        let n = matrix.n();
        if n == 0 {
            return Err(GpuError::EmptyMatrix);
        }
        if !matrix.is_finished() {
            return Err(GpuError::Runtime(
                "matrix has not been finalised into CSR storage".to_string(),
            ));
        }
        if n > u32::MAX as usize {
            return Err(GpuError::TooLarge { n });
        }
        let (indptr, indices, values) = matrix.csr();
        if indptr.len() != n + 1
            || indices.len() != values.len()
            || indptr.last().copied() != Some(indices.len())
        {
            return Err(GpuError::Runtime(
                "inconsistent CSR storage (row_ptr/indices/values)".to_string(),
            ));
        }
        if indices.len() > u32::MAX as usize {
            return Err(GpuError::TooLarge { n });
        }
        if diag.len() != n {
            return Err(GpuError::Dimension {
                expected: n,
                actual: diag.len(),
            });
        }
        let row_ptr: Vec<u32> = indptr.iter().map(|&i| i as u32).collect();
        let columns: Vec<u32> = indices.iter().map(|&i| i as u32).collect();
        let values: Vec<f32> = values.iter().map(|&v| v as f32).collect();
        let diag: Vec<f32> = diag.iter().map(|&v| v as f32).collect();
        let nnz = values.len();
        Ok(Self {
            row_ptr: client.create_from_slice(u32::as_bytes(&row_ptr)),
            columns: client.create_from_slice(u32::as_bytes(&columns)),
            values: client.create_from_slice(f32::as_bytes(&values)),
            diag: client.create_from_slice(f32::as_bytes(&diag)),
            nnz,
            client,
            n,
        })
    }

    /// Matrix dimension.
    pub fn n(&self) -> usize {
        self.n
    }

    /// Compute `y = A x` on the device and copy the result back.
    pub fn matvec(&self, x: &[f64]) -> Result<Vec<f64>, GpuError> {
        if x.len() != self.n {
            return Err(GpuError::Dimension {
                expected: self.n,
                actual: x.len(),
            });
        }
        let x: Vec<f32> = x.iter().map(|&v| v as f32).collect();
        let x = self.client.create_from_slice(f32::as_bytes(&x));
        let y = self.spmv(&x)?;
        Ok(self.read_vector(&y)?.into_iter().map(f64::from).collect())
    }

    /// Compute `a · b` on the device.
    pub fn dot(&self, a: &[f64], b: &[f64]) -> Result<f64, GpuError> {
        if a.len() != self.n || b.len() != self.n {
            return Err(GpuError::Dimension {
                expected: self.n,
                actual: a.len().min(b.len()),
            });
        }
        let a: Vec<f32> = a.iter().map(|&v| v as f32).collect();
        let b: Vec<f32> = b.iter().map(|&v| v as f32).collect();
        let a = self.client.create_from_slice(f32::as_bytes(&a));
        let b = self.client.create_from_slice(f32::as_bytes(&b));
        Ok(f64::from(self.dot_handles(&a, &b)?))
    }

    /// Apply the Jacobi preconditioner on the device.
    pub fn jacobi(&self, r: &[f64]) -> Result<Vec<f64>, GpuError> {
        if r.len() != self.n {
            return Err(GpuError::Dimension {
                expected: self.n,
                actual: r.len(),
            });
        }
        let r: Vec<f32> = r.iter().map(|&v| v as f32).collect();
        let r = self.client.create_from_slice(f32::as_bytes(&r));
        let z = self.client.empty(self.n * size_of::<f32>());
        self.launch_1d(self.n, |count, dim| {
            unsafe {
                jacobi_kernel::launch(
                    &self.client,
                    count,
                    dim,
                    BufferArg::from_raw_parts(r, self.n),
                    BufferArg::from_raw_parts(self.diag.clone(), self.n),
                    BufferArg::from_raw_parts(z.clone(), self.n),
                )
            };
        });
        Ok(self.read_vector(&z)?.into_iter().map(f64::from).collect())
    }

    /// Solve `A x = b` with Jacobi-preconditioned CG in `f32`.
    ///
    /// Returns the solution as `f64` plus the observed iteration count and
    /// relative residual.  `tolerance` is clamped to `1e-6`, the practical
    /// limit of the single-precision device path.
    pub fn solve(&self, b: &[f64], tolerance: f64) -> Result<(Vec<f64>, CgStats), GpuError> {
        if b.len() != self.n {
            return Err(GpuError::Dimension {
                expected: self.n,
                actual: b.len(),
            });
        }
        let n = self.n;
        let tol = tolerance.max(1e-6);
        let b32: Vec<f32> = b.iter().map(|&v| v as f32).collect();
        let b_dev = self.client.create_from_slice(f32::as_bytes(&b32));
        let zeros = vec![0.0f32; n];
        let x = self.client.create_from_slice(f32::as_bytes(&zeros));
        let r = self.client.empty(n * size_of::<f32>());
        let z = self.client.empty(n * size_of::<f32>());
        let p = self.client.empty(n * size_of::<f32>());
        let ap = self.client.empty(n * size_of::<f32>());

        // r = b, z = M⁻¹ r, p = z.
        self.copy(&r, &b_dev)?;
        self.precondition_handle(&r, &z)?;
        self.update_p(&p, &z, 0.0)?;

        let bnorm = self.dot_handles(&b_dev, &b_dev)?.sqrt();
        if bnorm == 0.0 {
            return Ok((
                vec![0.0; n],
                CgStats {
                    iterations: 0,
                    residual: 0.0,
                },
            ));
        }
        let target = (tol as f32) * bnorm;
        let mut residual = self.dot_handles(&r, &r)?.sqrt();
        if residual <= target {
            return Ok((
                self.read_vector(&x)?.into_iter().map(f64::from).collect(),
                CgStats {
                    iterations: 0,
                    residual: f64::from(residual / bnorm),
                },
            ));
        }
        let mut rz = self.dot_handles(&r, &z)?;
        for iteration in 0..CG_MAX_ITERATIONS {
            self.spmv_into(&p, &ap)?;
            let pap = self.dot_handles(&p, &ap)?;
            if !pap.is_finite() || pap <= 0.0 {
                return Err(GpuError::Breakdown { iteration });
            }
            let alpha = rz / pap;
            if !alpha.is_finite() {
                return Err(GpuError::Breakdown { iteration });
            }
            self.update_xr(&x, &r, &p, &ap, alpha)?;
            residual = self.dot_handles(&r, &r)?.sqrt();
            if residual <= target {
                let solution = self
                    .read_vector(&x)?
                    .into_iter()
                    .map(f64::from)
                    .collect::<Vec<_>>();
                return Ok((
                    solution,
                    CgStats {
                        iterations: iteration + 1,
                        residual: f64::from(residual / bnorm),
                    },
                ));
            }
            self.precondition_handle(&r, &z)?;
            let rz_new = self.dot_handles(&r, &z)?;
            if !rz_new.is_finite() || rz_new <= 0.0 {
                return Err(GpuError::Breakdown { iteration });
            }
            let beta = rz_new / rz;
            self.update_p(&p, &z, beta)?;
            rz = rz_new;
        }
        Err(GpuError::NotConverged {
            iterations: CG_MAX_ITERATIONS,
            residual: f64::from(residual / bnorm),
        })
    }

    fn launch_1d(&self, n: usize, launch: impl FnOnce(CubeCount, CubeDim)) {
        let block = SPMV_BLOCK.min(n.max(1));
        let count = n.div_ceil(block) as u32;
        launch(
            CubeCount::Static(count, 1, 1),
            CubeDim::new_1d(block as u32),
        );
    }

    fn spmv(&self, x: &Handle) -> Result<Handle, GpuError> {
        let y = self.client.empty(self.n * size_of::<f32>());
        self.spmv_into(x, &y)?;
        Ok(y)
    }

    fn spmv_into(&self, x: &Handle, y: &Handle) -> Result<(), GpuError> {
        self.launch_1d(self.n, |count, dim| {
            unsafe {
                spmv_kernel::launch(
                    &self.client,
                    count,
                    dim,
                    BufferArg::from_raw_parts(self.row_ptr.clone(), self.n + 1),
                    BufferArg::from_raw_parts(self.columns.clone(), self.values_len()),
                    BufferArg::from_raw_parts(self.values.clone(), self.values_len()),
                    BufferArg::from_raw_parts(x.clone(), self.n),
                    BufferArg::from_raw_parts(y.clone(), self.n),
                )
            };
        });
        Ok(())
    }

    fn values_len(&self) -> usize {
        self.nnz
    }

    fn dot_handles(&self, a: &Handle, b: &Handle) -> Result<f32, GpuError> {
        let out = self.client.empty(size_of::<f32>());
        unsafe {
            dot_kernel::launch(
                &self.client,
                CubeCount::Static(1, 1, 1),
                CubeDim::new_1d(DOT_BLOCK as u32),
                BufferArg::from_raw_parts(a.clone(), self.n),
                BufferArg::from_raw_parts(b.clone(), self.n),
                BufferArg::from_raw_parts(out.clone(), 1),
                DOT_BLOCK,
            )
        };
        self.read_scalar(&out)
    }

    fn precondition_handle(&self, r: &Handle, z: &Handle) -> Result<(), GpuError> {
        self.launch_1d(self.n, |count, dim| {
            unsafe {
                jacobi_kernel::launch(
                    &self.client,
                    count,
                    dim,
                    BufferArg::from_raw_parts(r.clone(), self.n),
                    BufferArg::from_raw_parts(self.diag.clone(), self.n),
                    BufferArg::from_raw_parts(z.clone(), self.n),
                )
            };
        });
        Ok(())
    }

    fn copy(&self, dst: &Handle, src: &Handle) -> Result<(), GpuError> {
        // `update_p(dst, src, 0)` is exactly `dst = src` and avoids a second
        // kernel just for the initial residual.
        self.update_p(dst, src, 0.0)
    }

    fn update_xr(
        &self,
        x: &Handle,
        r: &Handle,
        p: &Handle,
        ap: &Handle,
        alpha: f32,
    ) -> Result<(), GpuError> {
        self.launch_1d(self.n, |count, dim| {
            unsafe {
                update_xr_kernel::launch(
                    &self.client,
                    count,
                    dim,
                    BufferArg::from_raw_parts(x.clone(), self.n),
                    BufferArg::from_raw_parts(r.clone(), self.n),
                    BufferArg::from_raw_parts(p.clone(), self.n),
                    BufferArg::from_raw_parts(ap.clone(), self.n),
                    alpha,
                )
            };
        });
        Ok(())
    }

    fn update_p(&self, p: &Handle, z: &Handle, beta: f32) -> Result<(), GpuError> {
        self.launch_1d(self.n, |count, dim| {
            unsafe {
                update_p_kernel::launch(
                    &self.client,
                    count,
                    dim,
                    BufferArg::from_raw_parts(p.clone(), self.n),
                    BufferArg::from_raw_parts(z.clone(), self.n),
                    beta,
                )
            };
        });
        Ok(())
    }

    fn read_scalar(&self, handle: &Handle) -> Result<f32, GpuError> {
        let bytes = self.client.read_one(handle.clone())?;
        let values = f32::from_bytes(&bytes);
        values
            .first()
            .copied()
            .ok_or_else(|| GpuError::Runtime("empty scalar read-back".to_string()))
    }

    fn read_vector(&self, handle: &Handle) -> Result<Vec<f32>, GpuError> {
        let bytes = self.client.read_one(handle.clone())?;
        Ok(f32::from_bytes(&bytes).to_vec())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::{solve_cg_gpu, solve_cg_with_stats};

    /// Symmetric positive-definite tridiagonal system `2 x_i - x_{i±1} = b_i`.
    fn tridiagonal(n: usize) -> (SparseMatrix, Vec<f64>, Vec<f64>) {
        let mut matrix = SparseMatrix::with_capacity(n, 3 * n);
        for i in 0..n {
            matrix.add(i, i, 2.0);
            if i + 1 < n {
                matrix.add(i, i + 1, -0.5);
            }
        }
        matrix.finish();
        let diag = matrix.diagonal();
        let b = (0..n).map(|i| 1.0 + i as f64 * 0.25).collect();
        (matrix, diag, b)
    }

    #[test]
    fn spmv_dot_and_jacobi_match_the_cpu_reference() {
        let (matrix, diag, _) = tridiagonal(64);
        let solver = GpuCgSolver::new(&matrix, &diag).unwrap();
        let x: Vec<f64> = (0..64).map(|i| ((i as f64) * 0.37).sin() + 0.5).collect();
        let y_gpu = solver.matvec(&x).unwrap();
        let y_cpu = matrix.mul(&x);
        let scale = y_cpu.iter().fold(0.0f64, |a, v| a.max(v.abs())).max(1.0);
        for (gpu, cpu) in y_gpu.iter().zip(&y_cpu) {
            assert!(
                (gpu - cpu).abs() <= 2.0e-5 * scale,
                "SpMV mismatch: gpu={gpu} cpu={cpu}"
            );
        }

        let dot_gpu = solver.dot(&x, &y_cpu).unwrap();
        let dot_cpu: f64 = x.iter().zip(&y_cpu).map(|(a, b)| a * b).sum();
        assert!((dot_gpu - dot_cpu).abs() <= 1.0e-4 * dot_cpu.abs().max(1.0));

        let z_gpu = solver.jacobi(&x).unwrap();
        let z_cpu: Vec<f64> = x
            .iter()
            .zip(&diag)
            .map(|(&r, &d)| if d > 0.0 { r / d } else { r })
            .collect();
        for (gpu, cpu) in z_gpu.iter().zip(&z_cpu) {
            assert!((gpu - cpu).abs() <= 2.0e-6 * cpu.abs().max(1.0));
        }
    }

    #[test]
    fn gpu_cg_matches_the_cpu_cg_solution() {
        let (matrix, diag, b) = tridiagonal(128);
        let cpu = solve_cg_with_stats(|v| matrix.mul(v), &diag, &b, 1.0e-12).unwrap();
        let gpu = solve_cg_gpu(&matrix, &diag, &b, 1.0e-6).unwrap();
        let scale = cpu
            .solution
            .iter()
            .fold(0.0f64, |a, v| a.max(v.abs()))
            .max(1.0);
        for (gpu, cpu) in gpu.solution.iter().zip(&cpu.solution) {
            assert!(
                (gpu - cpu).abs() <= 2.0e-4 * scale,
                "CG mismatch: gpu={gpu} cpu={cpu}"
            );
        }
        assert!(
            gpu.stats.residual <= 1.0e-5,
            "residual {}",
            gpu.stats.residual
        );
        assert!(gpu.stats.iterations > 0);
        // The independent residual of the returned vector must also be small.
        let ax = matrix.mul(&gpu.solution);
        let r = ax
            .iter()
            .zip(&b)
            .map(|(a, b)| a - b)
            .fold(0.0f64, |m, v| m.max(v.abs()));
        let bscale = b.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1.0);
        assert!(r / bscale <= 1.0e-4, "true residual {}", r / bscale);
    }
}
