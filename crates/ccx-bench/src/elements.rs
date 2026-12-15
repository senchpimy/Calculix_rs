//! Per-element throughput of every supported family.
//!
//! Each element is evaluated through the public solver dispatch
//! (`ccx_solver::element_stiffness` / `ccx_solver::element_results`), i.e. the
//! exact code path used during assembly and result recovery, on a distorted
//! single-element model.  Stiffness and results are timed separately and also
//! together (the "combined" column is the cost of one stiffness + one result
//! evaluation, which is what a nonlinear iteration effectively pays).

use ccx_model::ElementType;

use crate::BenchError;
use crate::mesh::single_element;
use crate::stats::{BenchConfig, Stats, bench};

/// One row of the element throughput table.
#[derive(Debug, Clone)]
pub struct ElementRow {
    /// Element type label (`C3D8`, ...).
    pub name: String,
    /// Element type.
    pub etype: ElementType,
    /// Dofs per node used by the dispatch.
    pub dofs_per_node: usize,
    /// Number of integration points returned by the result routine.
    pub integration_points: usize,
    /// Stiffness evaluation time.
    pub stiffness: Stats,
    /// Result (strain/stress/energy) evaluation time.
    pub results: Stats,
    /// One stiffness + one result evaluation.
    pub combined: Stats,
}

impl ElementRow {
    /// Combined evaluations per second (median based).
    pub fn evaluations_per_second(&self) -> f64 {
        1.0e9 / self.combined.median.max(f64::MIN_POSITIVE)
    }
}

/// Element families benchmarked in the report, in display order.
pub const FAMILIES: &[ElementType] = &[
    ElementType::C3D8,
    ElementType::C3D8I,
    ElementType::C3D20,
    ElementType::C3D20R,
    ElementType::C3D4,
    ElementType::C3D6,
    ElementType::C3D10,
    ElementType::C3D15,
    ElementType::CPS4,
    ElementType::CPE4,
    ElementType::CPS8,
    ElementType::CPE8,
    ElementType::CAX4,
    ElementType::CAX8,
    ElementType::M3D4,
    ElementType::B31,
    ElementType::B32,
    ElementType::S4,
    ElementType::S8,
    ElementType::T3D2,
];

/// Run the element throughput group.
pub fn run(cfg: &BenchConfig) -> Result<Vec<ElementRow>, BenchError> {
    let mut rows = Vec::with_capacity(FAMILIES.len());
    for etype in FAMILIES {
        let model = single_element(etype.clone())?;
        let dofs = ccx_solver::element_dofs_per_node(&model, &model.elements[0]);
        let ndof = model.nodes.len() * dofs;
        let u: Vec<f64> = (0..ndof)
            .map(|i| 1.0e-4 * ((i as f64) * 0.37 + 0.1).sin())
            .collect();

        // Validate once: the benchmark closures can then use `expect`.
        let stiffness_len = ccx_solver::element_stiffness(&model, 0)?.len();
        let first_results = ccx_solver::element_results(&model, 0, &u)?;
        if stiffness_len != ndof * ndof || first_results.is_empty() {
            return Err(BenchError::Other(format!(
                "{etype:?}: inconsistent element routine output"
            )));
        }
        let integration_points = first_results.len();
        drop(first_results);

        let stiffness = bench(cfg, || {
            ccx_solver::element_stiffness(&model, 0).expect("validated stiffness")
        })
        .stats;
        let results = bench(cfg, || {
            ccx_solver::element_results(&model, 0, &u).expect("validated results")
        })
        .stats;
        let combined = bench(cfg, || {
            let k = ccx_solver::element_stiffness(&model, 0).expect("validated stiffness");
            let r = ccx_solver::element_results(&model, 0, &u).expect("validated results");
            (k.len(), r.len())
        })
        .stats;

        rows.push(ElementRow {
            name: etype.name().to_string(),
            etype: etype.clone(),
            dofs_per_node: dofs,
            integration_points,
            stiffness,
            results,
            combined,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_family_has_a_supported_type() {
        assert_eq!(FAMILIES.len(), 20);
        for etype in FAMILIES {
            assert!(
                ccx_solver::is_supported(etype),
                "{etype:?} should be supported"
            );
        }
    }

    #[test]
    fn quick_run_produces_one_row_per_family() {
        let cfg = BenchConfig {
            runs: 5,
            warmup: 1,
            min_sample_ns: 200_000,
        };
        let rows = run(&cfg).unwrap();
        assert_eq!(rows.len(), FAMILIES.len());
        for row in &rows {
            assert!(row.stiffness.median > 0.0, "{} stiffness", row.name);
            assert!(row.results.median > 0.0, "{} results", row.name);
            assert!(row.combined.median > 0.0, "{} combined", row.name);
            // The combined batch can be slightly faster than the separate
            // medians because the allocator reuses the previous Vec; only the
            // order of magnitude is asserted.
            assert!(row.combined.median >= 0.5 * row.stiffness.median);
            assert!(row.evaluations_per_second().is_finite());
            assert!(row.integration_points > 0);
        }
    }
}
