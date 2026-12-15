//! Global stiffness assembly scaling.
//!
//! The meshes are the structured `C3D8` cubes and `CPS4` plates of
//! [`crate::mesh`]; each sample is a complete `assemble_stiffness` call,
//! including triplet construction, `finish()` sorting/summing and the final
//! CSR matrix.  The reported nnz is the stored (both-triangle) entry count of
//! the resulting [`ccx_solver::SparseMatrix`].

use ccx_model::Model;

use crate::BenchError;
use crate::mesh::{structured_hex, structured_quad};
use crate::stats::{BenchConfig, Stats, bench};

/// Mesh family of an assembly/solver case.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeshKind {
    /// Structured hexahedral cube (`C3D8`).
    Cube,
    /// Structured quadrilateral plate (`CPS4`).
    Plate,
}

impl MeshKind {
    /// Human-readable label.
    pub fn label(self) -> &'static str {
        match self {
            MeshKind::Cube => "C3D8 cube",
            MeshKind::Plate => "CPS4 plate",
        }
    }
}

/// One synthetic assembly/solver case.
#[derive(Debug, Clone)]
pub struct Case {
    /// Display name (`cube-10`, `plate-40`, ...).
    pub name: String,
    /// Mesh family.
    pub kind: MeshKind,
    /// Grid dimension (element count per direction).
    pub size: usize,
    /// Model, already with one default static step.
    pub model: Model,
}

/// Build the cube cases for the requested sizes.
pub fn cube_cases(sizes: &[usize]) -> Vec<Case> {
    sizes
        .iter()
        .map(|&n| Case {
            name: format!("cube-{n}"),
            kind: MeshKind::Cube,
            size: n,
            model: structured_hex(n, n, n),
        })
        .collect()
}

/// Build the plate cases for the requested sizes.
pub fn plate_cases(sizes: &[usize]) -> Vec<Case> {
    sizes
        .iter()
        .map(|&n| Case {
            name: format!("plate-{n}"),
            kind: MeshKind::Plate,
            size: n,
            model: structured_quad(n, n),
        })
        .collect()
}

/// Cases used by the full run.
pub fn full_cases() -> Vec<Case> {
    let mut cases = cube_cases(&[5, 10, 15, 20]);
    cases.extend(plate_cases(&[20, 40, 60, 80]));
    cases
}

/// Cases used by `--quick` (small enough for a CI run).
pub fn quick_cases() -> Vec<Case> {
    let mut cases = cube_cases(&[3, 4, 5]);
    cases.extend(plate_cases(&[10, 15, 20]));
    cases
}

/// One row of the assembly table.
#[derive(Debug, Clone)]
pub struct AssemblyRow {
    /// Case name.
    pub name: String,
    /// Mesh family.
    pub kind: MeshKind,
    /// Number of elements.
    pub elements: usize,
    /// Number of nodes.
    pub nodes: usize,
    /// Global dofs (`DofMap::build`).
    pub dofs: usize,
    /// Stored matrix entries (both triangles).
    pub nnz: usize,
    /// Assembly wall time.
    pub time: Stats,
}

impl AssemblyRow {
    /// Assembly time per element, in nanoseconds (median based).
    pub fn ns_per_element(&self) -> f64 {
        if self.elements == 0 {
            0.0
        } else {
            self.time.median / self.elements as f64
        }
    }

    /// Elements assembled per second (median based).
    pub fn elements_per_second(&self) -> f64 {
        if self.time.median > 0.0 {
            self.elements as f64 * 1.0e9 / self.time.median
        } else {
            f64::INFINITY
        }
    }
}

/// Run the assembly scaling group.
pub fn run(cfg: &BenchConfig, cases: &[Case]) -> Result<Vec<AssemblyRow>, BenchError> {
    let mut rows = Vec::with_capacity(cases.len());
    for case in cases {
        let system = ccx_solver::assemble_stiffness(&case.model)?;
        let dofs = system.dofmap.ndof;
        let nnz = system.stiffness.nnz();
        drop(system);
        let time = bench(cfg, || {
            ccx_solver::assemble_stiffness(&case.model).expect("validated assembly")
        })
        .stats;
        rows.push(AssemblyRow {
            name: case.name.clone(),
            kind: case.kind,
            elements: case.model.elements.len(),
            nodes: case.model.nodes.len(),
            dofs,
            nnz,
            time,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn full_cases_have_the_expected_sizes() {
        let cases = full_cases();
        assert_eq!(cases.len(), 8);
        assert_eq!(cases[0].name, "cube-5");
        assert_eq!(cases[0].model.elements.len(), 125);
        assert_eq!(cases[3].model.elements.len(), 8000);
        assert_eq!(cases[4].name, "plate-20");
        assert_eq!(cases[7].model.elements.len(), 6400);
    }

    #[test]
    fn quick_cases_are_small() {
        let cases = quick_cases();
        assert!(cases.iter().all(|c| c.model.elements.len() <= 400));
    }

    #[test]
    fn assembly_rows_are_consistent() {
        let cfg = BenchConfig {
            runs: 5,
            warmup: 1,
            min_sample_ns: 500_000,
        };
        let rows = run(&cfg, &cube_cases(&[2, 3])).unwrap();
        assert_eq!(rows.len(), 2);
        for row in &rows {
            assert_eq!(row.dofs, row.nodes * 3);
            assert!(row.nnz > row.dofs, "matrix must have off-diagonal entries");
            assert!(row.ns_per_element() > 0.0);
            assert!(row.elements_per_second().is_finite());
        }
        // More elements must cost more in total.
        assert!(rows[1].time.median > rows[0].time.median);
    }
}
