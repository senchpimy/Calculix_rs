//! Result-file I/O throughput: `.dat`, `.frd` and restart files.
//!
//! A synthetic job with a configurable number of nodes, elements and
//! increments is written to a temporary directory.  Writes go through the
//! real public writers (`ccx_io::write_dat_with_sections`,
//! `ccx_io::write_frd_with_modes`, `ccx_restart::write_restart`).  For the
//! restart file the real parser (`ccx_restart::read_restart`) is timed; for
//! `.dat`/`.frd` the port has no reader, so the read column is a raw
//! filesystem read and is marked as such.

use std::path::{Path, PathBuf};

use ccx_io::{DatOptions, FrdOptions, write_dat_with_sections, write_frd_with_modes};
use ccx_model::{
    ElementResult, IntegrationPointResult, Model, NodalResults, OutputRequest, Step, StepResult,
};
use ccx_restart::{FORMAT_VERSION, RestartFile, read_restart, write_restart};

use crate::BenchError;
use crate::stats::{BenchConfig, Stats, bench};

/// Synthetic I/O workload.
#[derive(Debug)]
pub struct IoCase {
    /// Mesh and step requests.
    pub model: Model,
    /// Three (or `increments`) result increments.
    pub results: Vec<StepResult>,
    /// Number of nodes.
    pub nodes: usize,
    /// Number of elements with element results.
    pub elements: usize,
    /// Number of increments.
    pub increments: usize,
}

fn output_request(keys: &[&str]) -> OutputRequest {
    OutputRequest {
        keys: keys.iter().map(|k| k.to_string()).collect(),
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    }
}

/// Build a deterministic synthetic result job.
///
/// `nodes` nodes are created; `elements` `C3D8` elements connect groups of
/// eight consecutive nodes (the geometry is irrelevant for the writers, and
/// the provided element results are what gets serialised).  Each increment
/// carries six stress components at eight integration points per element.
pub fn synthetic(nodes: usize, elements: usize, increments: usize) -> Result<IoCase, BenchError> {
    if nodes == 0 || increments == 0 {
        return Err(BenchError::Other(
            "synthetic I/O case needs at least one node and one increment".to_string(),
        ));
    }
    if elements * 8 > nodes {
        return Err(BenchError::Other(format!(
            "synthetic I/O case needs at least {} nodes for {elements} elements",
            elements * 8
        )));
    }
    let mut model = Model::new();
    for i in 0..nodes {
        let x = [
            (i % 100) as f64 * 0.01,
            ((i / 100) % 100) as f64 * 0.01,
            (i / 10_000) as f64 * 0.01,
        ];
        model.add_node((i + 1) as i32, x)?;
    }
    let mut element_indices = Vec::with_capacity(elements);
    for e in 0..elements {
        let nodes: Vec<usize> = (0..8).map(|k| e * 8 + k).collect();
        element_indices.push(model.add_element(
            (e + 1) as i32,
            ccx_model::ElementType::C3D8,
            nodes,
        )?);
    }
    model.materials.push(crate::mesh::steel());
    model.sections.push(ccx_model::Section::Solid {
        elements: element_indices,
        material: 0,
        orientation: None,
        thickness: None,
    });
    let mut step = Step::default();
    step.output.node_print.push(output_request(&["U"]));
    step.output.el_print.push(output_request(&["S"]));
    step.output.node_file.push(output_request(&["U"]));
    step.output.el_file.push(output_request(&["S", "NOE"]));
    model.steps.push(step);

    let mut results = Vec::with_capacity(increments);
    for increment in 1..=increments {
        let factor = increment as f64;
        let displacements: Vec<[f64; 3]> = (0..nodes)
            .map(|i| {
                let v = 1.0e-3 * ((i as f64) * 0.013 + factor).sin();
                [v, 0.5 * v, -0.25 * v]
            })
            .collect();
        let element_results: Vec<ElementResult> = (0..elements)
            .map(|element| {
                let integration_points: Vec<IntegrationPointResult> = (0..8)
                    .map(|ip| {
                        let base = (element * 8 + ip) as f64;
                        let strain = [
                            1.0e-4 * (base * 0.01 + factor).sin(),
                            8.0e-5 * (base * 0.02 + factor).cos(),
                            -3.0e-5 * (base * 0.03 + factor).sin(),
                            5.0e-5 * (base * 0.04 + factor).cos(),
                            2.0e-5 * (base * 0.05 + factor).sin(),
                            -4.0e-5 * (base * 0.06 + factor).cos(),
                        ];
                        IntegrationPointResult {
                            point: [base * 0.001, base * 0.002, base * 0.003],
                            strain,
                            stress: strain.map(|e| 210_000.0 * e),
                            energy: 0.5 * strain.iter().map(|e| e * e).sum::<f64>(),
                        }
                    })
                    .collect();
                ElementResult {
                    element,
                    integration_points,
                }
            })
            .collect();
        results.push(StepResult {
            step: 0,
            increment,
            time: factor,
            load_factor: factor / increments as f64,
            nodal: NodalResults {
                displacements,
                reactions: vec![[0.0; 3]; nodes],
                velocities: Vec::new(),
                accelerations: Vec::new(),
                temperatures: vec![0.0; nodes],
            },
            elements: element_results,
            total_force: [0.0; 3],
        });
    }
    Ok(IoCase {
        model,
        results,
        nodes,
        elements,
        increments,
    })
}

/// One line of the I/O table.
#[derive(Debug, Clone)]
pub struct IoRow {
    /// File kind (`.dat`, `.frd`, restart).
    pub format: String,
    /// `write`, `read (parse)` or `read (raw)`.
    pub operation: String,
    /// File size in bytes.
    pub bytes: u64,
    /// Wall time.
    pub time: Stats,
}

impl IoRow {
    /// Throughput in MB/s (10^6 bytes, median based).
    pub fn mb_per_second(&self) -> f64 {
        if self.time.median <= 0.0 {
            0.0
        } else {
            self.bytes as f64 / 1.0e6 / (self.time.median / 1.0e9)
        }
    }

    /// File size in MB (10^6 bytes).
    pub fn mb(&self) -> f64 {
        self.bytes as f64 / 1.0e6
    }
}

fn metadata_len(path: &Path) -> u64 {
    std::fs::metadata(path).map(|m| m.len()).unwrap_or(0)
}

/// Run the I/O group on `case`, using `dir` for the temporary files.
pub fn run(cfg: &BenchConfig, case: &IoCase, dir: &Path) -> Result<Vec<IoRow>, BenchError> {
    std::fs::create_dir_all(dir)?;
    let dat = dir.join("bench.dat");
    let frd = dir.join("bench.frd");
    let restart = dir.join("bench.rst");
    let mut rows = Vec::new();

    let dat_stats = bench(cfg, || {
        write_dat_with_sections(
            &dat,
            &case.model,
            &case.results,
            &[],
            &[],
            &DatOptions::default(),
        )
        .expect("validated .dat write")
    })
    .stats;
    rows.push(IoRow {
        format: ".dat".to_string(),
        operation: "write".to_string(),
        bytes: metadata_len(&dat),
        time: dat_stats,
    });

    let frd_stats = bench(cfg, || {
        write_frd_with_modes(
            &frd,
            &case.model,
            &case.results,
            &[],
            &FrdOptions::default(),
        )
        .expect("validated .frd write")
    })
    .stats;
    rows.push(IoRow {
        format: ".frd".to_string(),
        operation: "write".to_string(),
        bytes: metadata_len(&frd),
        time: frd_stats,
    });

    let state = RestartFile {
        version: FORMAT_VERSION,
        model: case.model.clone(),
        results: case.results.clone(),
        next_step: 0,
        time: case.increments as f64,
    };
    let restart_stats = bench(cfg, || {
        write_restart(&restart, &state).expect("validated restart write")
    })
    .stats;
    rows.push(IoRow {
        format: "restart".to_string(),
        operation: "write".to_string(),
        bytes: metadata_len(&restart),
        time: restart_stats,
    });

    // `.dat` / `.frd`: no parser in the port, so time the raw file read.
    let dat_read = bench(cfg, || std::fs::read(&dat).expect("validated .dat read")).stats;
    rows.push(IoRow {
        format: ".dat".to_string(),
        operation: "read (raw)".to_string(),
        bytes: metadata_len(&dat),
        time: dat_read,
    });
    let frd_read = bench(cfg, || std::fs::read(&frd).expect("validated .frd read")).stats;
    rows.push(IoRow {
        format: ".frd".to_string(),
        operation: "read (raw)".to_string(),
        bytes: metadata_len(&frd),
        time: frd_read,
    });

    // Restart: full parse (the real read path).
    let restart_read = bench(cfg, || {
        read_restart(&restart).expect("validated restart read")
    })
    .stats;
    rows.push(IoRow {
        format: "restart".to_string(),
        operation: "read (parse)".to_string(),
        bytes: metadata_len(&restart),
        time: restart_read,
    });

    Ok(rows)
}

/// Default file names used by the full run (kept together for the report).
pub fn default_dir() -> PathBuf {
    std::env::temp_dir().join(format!("ccx-bench-io-{}", std::process::id()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn synthetic_case_shapes() {
        let case = synthetic(400, 20, 3).unwrap();
        assert_eq!(case.model.nodes.len(), 400);
        assert_eq!(case.model.elements.len(), 20);
        assert_eq!(case.results.len(), 3);
        assert_eq!(case.results[0].nodal.displacements.len(), 400);
        assert_eq!(case.results[0].elements.len(), 20);
        assert_eq!(case.results[0].elements[0].integration_points.len(), 8);
    }

    #[test]
    fn invalid_dimensions_are_rejected() {
        assert!(synthetic(0, 0, 1).is_err());
        assert!(synthetic(10, 2, 1).is_err());
    }

    #[test]
    fn writes_and_reads_all_formats() {
        let cfg = BenchConfig {
            runs: 5,
            warmup: 1,
            min_sample_ns: 100_000,
        };
        let case = synthetic(300, 10, 2).unwrap();
        let dir = std::env::temp_dir().join(format!(
            "ccx-bench-io-test-{}-{}",
            std::process::id(),
            std::thread::current().name().unwrap_or("main")
        ));
        let rows = run(&cfg, &case, &dir).unwrap();
        assert_eq!(rows.len(), 6);
        for row in &rows {
            assert!(row.bytes > 0, "{} {}", row.format, row.operation);
            assert!(row.time.median > 0.0, "{} {}", row.format, row.operation);
            assert!(row.mb_per_second().is_finite());
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
