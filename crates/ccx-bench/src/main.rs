//! `ccx-bench` — run every benchmark group and write the report.
//!
//! Usage:
//!
//! ```text
//! cargo run --release -p ccx-bench -- [OPTIONS]
//!
//!   --quick              small sizes for CI (no report file by default)
//!   --json <path>        write machine-readable measurements
//!   --report <path>      write the Markdown report (default: reports/BENCHMARKS.md
//!                        for a full run, none for --quick)
//!   --gpu                extra GPU group (requires --features gpu)
//!   --runs <n>           timed runs per measurement (clamped to >= 5)
//!   --skip-e2e           skip the ccx-rs deck runs
//!   --ccx-rs <path>      explicit ccx-rs binary (default: target/release/ccx-rs)
//!   --timeout <seconds>  override every end-to-end deck timeout
//!   -h, --help           show this help
//! ```

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

use ccx_bench::assembly::{self, Case};
use ccx_bench::crossover;
use ccx_bench::e2e;
use ccx_bench::elements;
use ccx_bench::io_bench;
use ccx_bench::report::{JsonEntry, Report, Section};
use ccx_bench::solver::{self, SolvePath};
use ccx_bench::stats::{BenchConfig, loglog_slope};
use ccx_bench::{BenchError, Result};

struct Args {
    quick: bool,
    json: Option<PathBuf>,
    report: Option<PathBuf>,
    runs: Option<usize>,
    skip_e2e: bool,
    gpu: bool,
    ccx_rs: Option<PathBuf>,
    timeout: Option<u64>,
    help: bool,
}

fn usage() -> String {
    concat!(
        "ccx-bench — CalculiX Rust port performance harness\n\n",
        "USAGE:\n    cargo run --release -p ccx-bench -- [OPTIONS]\n\n",
        "OPTIONS:\n",
        "    --quick              small sizes for CI (no report file by default)\n",
        "    --json <path>        write machine-readable measurements\n",
        "    --report <path>      write the Markdown report\n",
        "    --runs <n>           timed runs per measurement (clamped to >= 5)\n",
        "    --skip-e2e           skip the ccx-rs deck runs\n",
        "    --gpu                extra CubeCL GPU group (requires --features gpu)\n",
        "    --ccx-rs <path>      explicit ccx-rs binary\n",
        "    --timeout <seconds>  override every end-to-end deck timeout\n",
        "    -h, --help           show this help\n"
    )
    .to_string()
}

fn parse_args() -> Result<Args> {
    let mut args = Args {
        quick: false,
        json: None,
        report: None,
        runs: None,
        skip_e2e: false,
        gpu: false,
        ccx_rs: None,
        timeout: None,
        help: false,
    };
    let mut iter = std::env::args_os().skip(1);
    while let Some(arg) = iter.next() {
        let text = arg.to_string_lossy().to_string();
        match text.as_str() {
            "-h" | "--help" => args.help = true,
            "--quick" => args.quick = true,
            "--skip-e2e" => args.skip_e2e = true,
            "--gpu" => args.gpu = true,
            "--json" => {
                let value = iter
                    .next()
                    .ok_or_else(|| BenchError::Other("--json needs a path".to_string()))?;
                args.json = Some(PathBuf::from(value));
            }
            "--report" => {
                let value = iter
                    .next()
                    .ok_or_else(|| BenchError::Other("--report needs a path".to_string()))?;
                args.report = Some(PathBuf::from(value));
            }
            "--runs" => {
                let value = iter
                    .next()
                    .ok_or_else(|| BenchError::Other("--runs needs a number".to_string()))?;
                let value = value
                    .to_string_lossy()
                    .parse::<usize>()
                    .map_err(|_| BenchError::Other("--runs expects an integer >= 5".to_string()))?;
                args.runs = Some(value);
            }
            "--ccx-rs" => {
                let value = iter
                    .next()
                    .ok_or_else(|| BenchError::Other("--ccx-rs needs a path".to_string()))?;
                args.ccx_rs = Some(PathBuf::from(value));
            }
            "--timeout" => {
                let value = iter
                    .next()
                    .ok_or_else(|| BenchError::Other("--timeout needs seconds".to_string()))?;
                let value = value.to_string_lossy().parse::<u64>().map_err(|_| {
                    BenchError::Other("--timeout expects an integer number of seconds".to_string())
                })?;
                args.timeout = Some(value);
            }
            other => {
                return Err(BenchError::Other(format!(
                    "unknown option '{other}'\n\n{}",
                    usage()
                )));
            }
        }
    }
    Ok(args)
}

fn run_command(program: &str, args: &[&str]) -> Option<String> {
    let output = Command::new(program).args(args).output().ok()?;
    if !output.status.success() {
        return None;
    }
    Some(String::from_utf8_lossy(&output.stdout).trim().to_string())
}

/// Current UTC date as `YYYY-MM-DD` (no external date crate).
fn current_date() -> String {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0) as i64;
    let days = seconds.div_euclid(86_400);
    // Howard Hinnant's civil_from_days.
    let z = days + 719_468;
    let era = (if z >= 0 { z } else { z - 146_096 }) / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = mp + if mp < 10 { 3 } else { -9 };
    let y = y + if m <= 2 { 1 } else { 0 };
    format!("{y:04}-{m:02}-{d:02}")
}

fn os_pretty_name() -> String {
    std::fs::read_to_string("/etc/os-release")
        .ok()
        .and_then(|text| {
            text.lines()
                .find_map(|line| line.strip_prefix("PRETTY_NAME="))
                .map(|value| value.trim_matches('"').to_string())
        })
        .unwrap_or_else(|| std::env::consts::OS.to_string())
}

fn cpu_model() -> String {
    std::fs::read_to_string("/proc/cpuinfo")
        .ok()
        .and_then(|text| {
            text.lines().find_map(|line| {
                let (key, value) = line.split_once(':')?;
                (key.trim() == "model name").then(|| value.trim().to_string())
            })
        })
        .unwrap_or_else(|| "unknown".to_string())
}

fn total_memory() -> String {
    std::fs::read_to_string("/proc/meminfo")
        .ok()
        .and_then(|text| {
            text.lines().find_map(|line| {
                let rest = line.strip_prefix("MemTotal:")?;
                let kb = rest.split_whitespace().next()?.parse::<u64>().ok()?;
                Some(format!("{:.1} GiB", kb as f64 / 1024.0 / 1024.0))
            })
        })
        .unwrap_or_else(|| "unknown".to_string())
}

fn rust_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .nth(2)
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."))
}

fn build_meta(args: &Args, cfg: &BenchConfig) -> BTreeMap<String, String> {
    let mut meta = BTreeMap::new();
    meta.insert("benchmark".to_string(), "ccx-bench".to_string());
    meta.insert("date".to_string(), current_date());
    meta.insert(
        "git_commit".to_string(),
        run_command(
            "git",
            &[
                "-C",
                rust_root().to_string_lossy().as_ref(),
                "rev-parse",
                "--short",
                "HEAD",
            ],
        )
        .unwrap_or_else(|| "unknown".to_string()),
    );
    meta.insert(
        "rustc".to_string(),
        run_command("rustc", &["--version"]).unwrap_or_else(|| "unknown".to_string()),
    );
    meta.insert(
        "profile".to_string(),
        if cfg!(debug_assertions) {
            "debug (timings are NOT representative; use --release)"
        } else {
            "release (opt-level=3, debug=false)"
        }
        .to_string(),
    );
    meta.insert("os".to_string(), os_pretty_name());
    meta.insert(
        "kernel".to_string(),
        run_command("uname", &["-sr"]).unwrap_or_else(|| "unknown".to_string()),
    );
    meta.insert(
        "arch".to_string(),
        format!("{} / {}", std::env::consts::OS, std::env::consts::ARCH),
    );
    meta.insert("cpu".to_string(), cpu_model());
    meta.insert(
        "logical_cpus".to_string(),
        std::thread::available_parallelism()
            .map(|n| n.get().to_string())
            .unwrap_or_else(|_| "unknown".to_string()),
    );
    meta.insert("memory".to_string(), total_memory());
    meta.insert(
        "mode".to_string(),
        if args.quick { "quick" } else { "full" }.to_string(),
    );
    meta.insert("runs_per_measurement".to_string(), cfg.runs.to_string());
    meta.insert("warmup_batches".to_string(), cfg.warmup.to_string());
    meta.insert("threads".to_string(), "1 (single-threaded)".to_string());
    meta.insert("timer".to_string(), "std::time::Instant".to_string());
    meta.insert(
        "rss_source".to_string(),
        "/proc/self/status VmHWM; child /proc/<pid>/status VmHWM".to_string(),
    );
    meta.insert(
        "command".to_string(),
        std::env::args().collect::<Vec<_>>().join(" "),
    );
    meta.insert(
        "build_command".to_string(),
        "cargo build --release -p ccx-cli -p ccx-bench".to_string(),
    );
    meta.insert(
        "run_command".to_string(),
        format!(
            "cargo run --release -p ccx-bench -- {}",
            std::env::args().skip(1).collect::<Vec<_>>().join(" ")
        ),
    );
    meta
}

fn ms(ns: f64) -> String {
    format!("{:.3}", ns / 1.0e6)
}

fn num(value: f64, decimals: usize) -> String {
    format!("{value:.decimals$}")
}

fn sci(value: f64) -> String {
    format!("{value:.3e}")
}

fn mb(bytes: u64) -> String {
    format!("{:.2}", bytes as f64 / 1.0e6)
}

fn element_section(rows: &[elements::ElementRow]) -> Section {
    let mut section = Section::new(
        "1. Element throughput",
        &[
            "family",
            "dof/node",
            "IPs",
            "stiffness [ns]",
            "sd [ns]",
            "results [ns]",
            "sd [ns]",
            "combined [ns]",
            "sd [ns]",
            "evaluations/s",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.dofs_per_node.to_string(),
            &row.integration_points.to_string(),
            &num(row.stiffness.median, 1),
            &num(row.stiffness.stddev, 1),
            &num(row.results.median, 1),
            &num(row.results.stddev, 1),
            &num(row.combined.median, 1),
            &num(row.combined.stddev, 1),
            &num(row.evaluations_per_second(), 0),
        ]);
    }
    section.note(
        "One stiffness and one result evaluation on a distorted single element, \
         through `ccx_solver::element_stiffness` / `element_results`. \
         `combined` is the median of one stiffness + one result call; \
         `evaluations/s` uses that value. Each element call allocates fresh \
         output vectors (the public API returns `Vec<f64>`), so these numbers \
         include allocation and are an upper bound on pure arithmetic cost.",
    );
    section
}

fn assembly_section(rows: &[assembly::AssemblyRow]) -> Section {
    let mut section = Section::new(
        "2. Assembly scaling",
        &[
            "case",
            "elements",
            "nodes",
            "dofs",
            "nnz",
            "median [ms]",
            "sd [ms]",
            "ns/element",
            "elem/s",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.elements.to_string(),
            &row.nodes.to_string(),
            &row.dofs.to_string(),
            &row.nnz.to_string(),
            &ms(row.time.median),
            &ms(row.time.stddev),
            &num(row.ns_per_element(), 1),
            &num(row.elements_per_second(), 0),
        ]);
    }
    section.note(
        "`ccx_solver::assemble_stiffness` on structured `C3D8` cubes and `CPS4` \
         plates. Each sample allocates a triplet list, sorts/sums it in \
         `SparseMatrix::finish` and builds the CSR matrix. `nnz` counts both \
         triangles (the matrix is stored full-symmetric).",
    );
    section
}

fn solver_section(rows: &[solver::SolveRow]) -> Section {
    let mut section = Section::new(
        "3. Solver scaling",
        &[
            "case",
            "dofs",
            "reduced",
            "path",
            "matrix [ms]",
            "sd [ms]",
            "solve [ms]",
            "sd [ms]",
            "total [ms]",
            "residual",
            "CG iters",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.dofs.to_string(),
            &row.reduced.to_string(),
            row.path.label(),
            &ms(row.matrix.median),
            &ms(row.matrix.stddev),
            &ms(row.solve.median),
            &ms(row.solve.stddev),
            &ms(row.total_ns()),
            &sci(row.residual),
            &row.iterations
                .map(|i| i.to_string())
                .unwrap_or_else(|| "n/a".to_string()),
        ]);
    }
    section.note(
        "Thresholds follow `SolveOptions::default()`: `reduced <= 256` uses \
         dense Cholesky, `reduced <= 250000` uses sparse direct `L D Lᵀ`, \
         otherwise Jacobi-preconditioned CG. The `-cg` row forces the iterative \
         path by setting `max_direct_dofs = 0`. `matrix` is the time to form \
         the reduced matrix and RHS; `solve` is factorisation/CG only. The \
         residual is recomputed independently as `||A q - b||∞ / ||b||∞`.",
    );
    section.note(
        "CG iteration counts come from `ccx_solver::solve::solve_cg_with_stats` \
         (additive API), so the iterative path is directly tunable.",
    );
    section
}

fn io_section(
    rows: &[io_bench::IoRow],
    nodes: usize,
    elements: usize,
    increments: usize,
) -> Section {
    let mut section = Section::new(
        "4. Result-file I/O",
        &[
            "file",
            "operation",
            "size [MB]",
            "median [ms]",
            "sd [ms]",
            "MB/s",
        ],
    );
    for row in rows {
        section.push(&[
            &row.format,
            &row.operation,
            &mb(row.bytes),
            &ms(row.time.median),
            &ms(row.time.stddev),
            &num(row.mb_per_second(), 1),
        ]);
    }
    section.note(format!(
        "Synthetic job: {nodes} nodes, {elements} `C3D8` elements with 8 integration \
         points and six stress components, {increments} increments. `.dat`/`.frd` use \
         `BufWriter`; the restart file is the port's deterministic text format. \
         The port has no `.dat`/`.frd` reader, so their read row is a raw \
         filesystem read (`std::fs::read`); restart read is the real parser."
    ));
    section
}

fn e2e_section(rows: &[e2e::DeckRow]) -> Section {
    let mut section = Section::new(
        "5. End-to-end decks",
        &[
            "deck",
            "feature",
            "status",
            "wall [ms]",
            "peak RSS [MB]",
            ".dat [MB]",
            ".frd [MB]",
            "note",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.feature,
            &row.status,
            &num(row.wall_ms, 1),
            &num(row.rss_mb, 1),
            &mb(row.dat_bytes),
            &mb(row.frd_bytes),
            row.note.as_deref().unwrap_or(""),
        ]);
    }
    section.note(
        "`ccx-rs <deck>` in a temporary copy of the deck (nothing is written to \
         `../test`). Wall clock includes parsing, solving and `.dat`/`.frd` \
         output. Peak RSS of the child is sampled from `/proc/<pid>/status` \
         (`VmHWM`). Decks that exceed their timeout are killed and reported as \
         `timeout`; failures are reported with the last stderr line. A RSS of \
         `0.0` means the child finished before the 2 ms `/proc` sample (the very \
         small decks); the larger decks show meaningful occupancy.",
    );
    section
}

fn crossover_section(rows: &[crossover::CrossoverRow]) -> Section {
    let mut section = Section::new(
        "8. Dense/sparse crossover",
        &[
            "case",
            "reduced dofs",
            "dense [ms]",
            "sd [ms]",
            "sparse [ms]",
            "sd [ms]",
            "dense/sparse",
        ],
    );
    for row in rows {
        section.push(&[
            &row.name,
            &row.reduced.to_string(),
            &ms(row.dense.median),
            &ms(row.dense.stddev),
            &ms(row.sparse.median),
            &ms(row.sparse.stddev),
            &num(row.dense_over_sparse(), 2),
        ]);
    }
    section.note(
        "Same reduced `K q = b` system solved with both direct paths, including \
         forming the dense or sparse reduced matrix. `dense/sparse > 1` means \
         the sparse path is faster. `SolveOptions::max_dense_dofs` defaults to \
         256, just below the measured crossover on structured cubes; each \
         dense factor needs `8 n²` bytes (0.5 MB at the threshold, 288 MB at \
         the old 6000 default).",
    );
    section
}

fn complexity_section(
    assembly_rows: &[assembly::AssemblyRow],
    solver_rows: &[solver::SolveRow],
    e2e_rows: &[e2e::DeckRow],
) -> Section {
    let mut section = Section::new(
        "6. Scaling / complexity",
        &["quantity", "fit", "observed range", "interpretation"],
    );
    for (kind, label) in [
        (assembly::MeshKind::Cube, "C3D8 cube"),
        (assembly::MeshKind::Plate, "CPS4 plate"),
    ] {
        let assembly_points: Vec<(f64, f64)> = assembly_rows
            .iter()
            .filter(|r| r.kind == kind)
            .map(|r| (r.elements as f64, r.time.median))
            .collect();
        let slope = loglog_slope(&assembly_points);
        let range = assembly_rows
            .iter()
            .filter(|r| r.kind == kind)
            .fold((usize::MAX, 0usize), |(lo, hi), r| {
                (lo.min(r.elements), hi.max(r.elements))
            });
        section.push(&[
            &format!("{label} assembly vs elements"),
            &slope
                .map(|s| format!("n^{s:.2}"))
                .unwrap_or_else(|| "n/a".to_string()),
            &format!("{}..{} elements", range.0, range.1),
            "expected ~n (linear scatter + sort of a few hundred nonzeros/element)",
        ]);
    }

    for path in [
        SolvePath::Dense,
        SolvePath::SparseDirect,
        SolvePath::ConjugateGradient,
    ] {
        for (kind, kind_label) in [
            (assembly::MeshKind::Cube, "C3D8 cube"),
            (assembly::MeshKind::Plate, "CPS4 plate"),
        ] {
            let points: Vec<(f64, f64)> = solver_rows
                .iter()
                .filter(|r| r.path == path && r.kind == kind)
                .map(|r| (r.reduced as f64, r.total_ns()))
                .collect();
            if points.is_empty() {
                continue;
            }
            let slope = loglog_slope(&points);
            section.push(&[
                &format!("{kind_label} {} vs reduced dofs", path.label()),
                &slope
                    .map(|s| format!("n^{s:.2}"))
                    .unwrap_or_else(|| "n/a (single point)".to_string()),
                &format!(
                    "{}..{} dofs",
                    points.first().map_or(0.0, |p| p.0),
                    points.last().map_or(0.0, |p| p.0)
                ),
                match path {
                    SolvePath::Dense => "expected ~n^2..n^3 (dense factorisation)",
                    SolvePath::SparseDirect => {
                        "expected ~n^1.5..n^2 for 3-D sparse direct fill; a larger \
                         exponent flags fill/ordering growth (nested dissection now \
                         also orders the separator surface itself)"
                    }
                    SolvePath::ConjugateGradient => {
                        "expected ~n per iteration; iteration count is reported in \
                         the CG iters column"
                    }
                },
            ]);
        }
    }

    let timeouts: Vec<&str> = e2e_rows
        .iter()
        .filter(|r| r.status == "timeout")
        .map(|r| r.name.as_str())
        .collect();
    section.push(&[
        "pathological decks",
        &if timeouts.is_empty() {
            "none".to_string()
        } else {
            timeouts.join(", ")
        },
        &format!("{} deck(s) timed out", timeouts.len()),
        if timeouts.contains(&"beamdy7") {
            "beamdy7 confirms the timeout noted in reports/TRIAGE.md"
        } else {
            "no confirmed TRIAGE timeout in this run"
        },
    ]);
    section.note(
        "Slopes are least-squares fits of `ln(time)` against `ln(size)` over the \
         measured cases; they are indicative (two to four points per family) and \
         include allocation/factorisation overhead.",
    );
    section
}

fn opportunities_section(
    elements_rows: &[elements::ElementRow],
    assembly_rows: &[assembly::AssemblyRow],
    solver_rows: &[solver::SolveRow],
    io_rows: &[io_bench::IoRow],
    e2e_rows: &[e2e::DeckRow],
) -> Section {
    let mut section = Section::new("7. Optimization opportunities", &["finding", "evidence"]);

    if let Some(c3d8) = elements_rows.iter().find(|r| r.name == "C3D8")
        && let Some(cube) = assembly_rows
            .iter()
            .find(|r| r.name == "cube-20")
            .or_else(|| {
                assembly_rows
                    .iter()
                    .rev()
                    .find(|r| r.kind == assembly::MeshKind::Cube)
            })
    {
        let ratio = cube.ns_per_element() / c3d8.stiffness.median.max(f64::MIN_POSITIVE);
        section.push(&[
            "Assembly per-element overhead",
            &format!(
                "cube assembly is {ratio:.2}x the raw C3D8 stiffness call \
                 ({:.0} ns vs {:.0} ns per element): after the scratch-buffer \
                 work, the remaining overhead is the triplet scatter and the \
                 final sort/sum of the upper-triangle entries. A CSR pattern \
                 built from the mesh connectivity (no global sort) is the next \
                 step.",
                cube.ns_per_element(),
                c3d8.stiffness.median
            ),
        ]);
    }

    let dense_best = solver_rows
        .iter()
        .filter(|r| r.path == SolvePath::Dense)
        .map(|r| r.total_ns() / r.reduced as f64)
        .fold(f64::INFINITY, f64::min);
    let direct_best = solver_rows
        .iter()
        .filter(|r| r.path == SolvePath::SparseDirect)
        .map(|r| r.total_ns() / r.reduced as f64)
        .fold(f64::INFINITY, f64::min);
    if dense_best.is_finite() && direct_best.is_finite() && dense_best > direct_best {
        section.push(&[
            "Dense threshold",
            &format!(
                "cheapest remaining dense solve costs {dense_best:.1} ns/unknown vs \
                 {direct_best:.1} ns/unknown for sparse direct; the default was \
                 lowered to `max_dense_dofs = 256` (see section 8), which keeps \
                 the dense factor at or below 0.5 MB."
            ),
        ]);
    }

    if let Some(fastest) = io_rows
        .iter()
        .filter(|r| r.operation == "write")
        .max_by(|a, b| a.mb_per_second().total_cmp(&b.mb_per_second()))
    {
        section.push(&[
            "I/O formatting is not the bottleneck",
            &format!(
                "fastest writer is {} at {:.1} MB/s; `.dat` uses per-field \
                 formatting (`format_e13`) and is the slowest text path. \
                 Writing through a larger reusable buffer or precomputed \
                 integer/float formatters is the next gain.",
                fastest.format,
                fastest.mb_per_second()
            ),
        ]);
    }

    if solver_rows
        .iter()
        .any(|r| r.path == SolvePath::ConjugateGradient)
    {
        section.push(&[
            "CG iteration counts are observable",
            "`solve_cg_with_stats` returns the iteration count and the final \
             relative residual, so the benchmark reports them directly and the \
             tolerance/preconditioner can be tuned from measurements.",
        ]);
    }

    if io_rows.iter().any(|r| r.operation == "read (raw)") {
        section.push(&[
            "No `.dat` / `.frd` reader",
            "read throughput for those formats is raw filesystem I/O because \
             the port has no parser; restart has a real parser and is measured \
             end to end.",
        ]);
    }

    if let Some(slow) = e2e_rows
        .iter()
        .filter(|r| r.status == "timeout")
        .max_by(|a, b| a.wall_ms.total_cmp(&b.wall_ms))
    {
        section.push(&[
            "Confirmed pathological deck",
            &format!(
                "{} timed out after {:.0} ms; TRIAGE.md already lists beamdy7 \
                 as a >1200 s case. Profile the frequency/dynamic step before \
                 changing solver thresholds.",
                slow.name, slow.wall_ms
            ),
        ]);
    }

    section.push(&[
        "Element assembly scratch path",
        "`element_stiffness_into` reuses the caller buffer and the `ccx-fem` \
         hot routines evaluate shapes, B matrices and `Bᵀ D B` into fixed \
         scratch storage. Assembly also pre-sizes the upper-triangle triplets \
         and builds the section map once, so per-element allocation and \
         `O(elements²)` section lookup are gone.",
    ]);
    section
}

#[allow(
    clippy::too_many_arguments,
    reason = "the report builder takes each benchmark group's rows explicitly"
)]
fn build_report(
    args: &Args,
    cfg: &BenchConfig,
    element_rows: &[elements::ElementRow],
    assembly_rows: &[assembly::AssemblyRow],
    solver_rows: &[solver::SolveRow],
    crossover_rows: &[crossover::CrossoverRow],
    io_rows: &[io_bench::IoRow],
    io_shape: (usize, usize, usize),
    e2e_rows: &[e2e::DeckRow],
    gpu_section: Option<Section>,
    gpu_entries: Vec<JsonEntry>,
) -> Report {
    let mut report = Report {
        meta: build_meta(args, cfg),
        sections: Vec::new(),
        entries: Vec::new(),
    };
    report.sections.push(element_section(element_rows));
    report.sections.push(assembly_section(assembly_rows));
    report.sections.push(solver_section(solver_rows));
    report
        .sections
        .push(io_section(io_rows, io_shape.0, io_shape.1, io_shape.2));
    report.sections.push(e2e_section(e2e_rows));
    report
        .sections
        .push(complexity_section(assembly_rows, solver_rows, e2e_rows));
    report.sections.push(opportunities_section(
        element_rows,
        assembly_rows,
        solver_rows,
        io_rows,
        e2e_rows,
    ));
    report.sections.push(crossover_section(crossover_rows));
    if let Some(section) = gpu_section {
        report.sections.push(section);
    }

    for row in element_rows {
        report.entries.push(
            JsonEntry::new(
                "elements",
                format!("combined-{}", row.name),
                row.combined.median,
                row.combined.stddev,
                "ns/op",
                row.combined.samples,
            )
            .with("dofs_per_node", row.dofs_per_node.to_string())
            .with("integration_points", row.integration_points.to_string())
            .with(
                "evaluations_per_second",
                num(row.evaluations_per_second(), 1),
            ),
        );
    }
    for row in assembly_rows {
        report.entries.push(
            JsonEntry::new(
                "assembly",
                format!("assemble-{}", row.name),
                row.time.median,
                row.time.stddev,
                "ns",
                row.time.samples,
            )
            .with("elements", row.elements.to_string())
            .with("nodes", row.nodes.to_string())
            .with("dofs", row.dofs.to_string())
            .with("nnz", row.nnz.to_string())
            .with("ns_per_element", num(row.ns_per_element(), 1)),
        );
    }
    for row in solver_rows {
        report.entries.push(
            JsonEntry::new(
                "solver",
                format!("solve-{}", row.name),
                row.solve.median,
                row.solve.stddev,
                "ns",
                row.solve.samples,
            )
            .with("dofs", row.dofs.to_string())
            .with("reduced", row.reduced.to_string())
            .with("path", row.path.label())
            .with("matrix_ns", num(row.matrix.median, 1))
            .with("total_ns", num(row.total_ns(), 1))
            .with("residual", sci(row.residual))
            .with(
                "cg_iterations",
                row.iterations
                    .map(|i| i.to_string())
                    .unwrap_or_else(|| "n/a".to_string()),
            ),
        );
    }
    for row in crossover_rows {
        report.entries.push(
            JsonEntry::new(
                "crossover",
                format!("dense-{}", row.name),
                row.dense.median,
                row.dense.stddev,
                "ns",
                row.dense.samples,
            )
            .with("reduced", row.reduced.to_string())
            .with("path", "dense Cholesky"),
        );
        report.entries.push(
            JsonEntry::new(
                "crossover",
                format!("sparse-{}", row.name),
                row.sparse.median,
                row.sparse.stddev,
                "ns",
                row.sparse.samples,
            )
            .with("reduced", row.reduced.to_string())
            .with("path", "sparse direct LDL^T"),
        );
    }
    for row in io_rows {
        report.entries.push(
            JsonEntry::new(
                "io",
                format!(
                    "{}-{}",
                    row.format.trim_start_matches('.'),
                    row.operation.replace(' ', "_")
                ),
                row.time.median,
                row.time.stddev,
                "ns",
                row.time.samples,
            )
            .with("format", row.format.clone())
            .with("operation", row.operation.clone())
            .with("bytes", row.bytes.to_string())
            .with("mb_per_second", num(row.mb_per_second(), 1)),
        );
    }
    for row in e2e_rows {
        report.entries.push(
            JsonEntry::new(
                "e2e",
                format!("deck-{}", row.name),
                row.wall_ms,
                0.0,
                "ms",
                1,
            )
            .with("status", row.status.clone())
            .with("rss_mb", num(row.rss_mb, 1))
            .with("dat_bytes", row.dat_bytes.to_string())
            .with("frd_bytes", row.frd_bytes.to_string())
            .with("note", row.note.clone().unwrap_or_default()),
        );
    }
    report.entries.extend(gpu_entries);
    report
}

fn write_report(path: &Path, report: &Report) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::write(path, report.to_markdown())?;
    Ok(())
}

#[cfg(feature = "gpu")]
fn run_gpu_group(cfg: &BenchConfig, quick: bool) -> Result<(Option<Section>, Vec<JsonEntry>)> {
    eprintln!("[gpu] CubeCL Jacobi-CG ...");
    let size = if quick { 6 } else { 15 };
    let rows = ccx_bench::gpu::run(cfg, size)?;
    Ok((
        Some(ccx_bench::gpu::section(&rows)),
        ccx_bench::gpu::entries(&rows),
    ))
}

#[cfg(not(feature = "gpu"))]
fn run_gpu_group(_cfg: &BenchConfig, _quick: bool) -> Result<(Option<Section>, Vec<JsonEntry>)> {
    Err(BenchError::Other(
        "--gpu requires a build with `--features gpu`".to_string(),
    ))
}

fn run(args: &Args) -> Result<()> {
    let cfg = if args.quick {
        BenchConfig::quick()
    } else {
        BenchConfig::default()
    };
    let cfg = match args.runs {
        Some(runs) => cfg.with_runs(runs),
        None => cfg.with_runs(cfg.runs),
    };
    eprintln!(
        "ccx-bench: {} mode, {} runs, warmup {}",
        if args.quick { "quick" } else { "full" },
        cfg.runs,
        cfg.warmup
    );

    let cases: Vec<Case> = if args.quick {
        assembly::quick_cases()
    } else {
        assembly::full_cases()
    };

    eprintln!("[1/6] element throughput ...");
    let element_rows = elements::run(&cfg)?;

    eprintln!("[2/6] assembly scaling ...");
    let assembly_rows = assembly::run(&cfg, &cases)?;

    eprintln!("[3/6] solver scaling ...");
    let solver_rows = solver::run(&cfg, &cases)?;

    eprintln!("[4/6] dense/sparse crossover ...");
    let crossover_rows = crossover::run(
        &cfg,
        if args.quick {
            crossover::quick_sizes()
        } else {
            crossover::full_sizes()
        },
    )?;

    eprintln!("[5/6] result-file I/O ...");
    let (nodes, mesh_elements, increments) = if args.quick {
        (5_000, 300, 3)
    } else {
        (50_000, 3_000, 3)
    };
    let io_case = io_bench::synthetic(nodes, mesh_elements, increments)?;
    let io_dir = io_bench::default_dir();
    let io_rows = io_bench::run(&cfg, &io_case, &io_dir)?;
    std::fs::remove_dir_all(&io_dir).ok();

    eprintln!("[6/6] end-to-end decks ...");
    let e2e_rows = if args.skip_e2e {
        Vec::new()
    } else {
        let deck_dir = std::env::temp_dir().join(format!("ccx-bench-decks-{}", std::process::id()));
        let rows = e2e::run(&deck_dir, args.quick, args.ccx_rs.as_deref(), args.timeout)?;
        std::fs::remove_dir_all(&deck_dir).ok();
        rows
    };

    let (gpu_section, gpu_entries) = if args.gpu {
        run_gpu_group(&cfg, args.quick)?
    } else {
        (None, Vec::new())
    };

    let report = build_report(
        args,
        &cfg,
        &element_rows,
        &assembly_rows,
        &solver_rows,
        &crossover_rows,
        &io_rows,
        (nodes, mesh_elements, increments),
        &e2e_rows,
        gpu_section,
        gpu_entries,
    );

    println!("{}", report.to_markdown());

    let report_path = args.report.clone().or_else(|| {
        if args.quick {
            None
        } else {
            Some(rust_root().join("reports").join("BENCHMARKS.md"))
        }
    });
    if let Some(path) = report_path {
        write_report(&path, &report)?;
        eprintln!("report written to {}", path.display());
    }
    if let Some(path) = &args.json {
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(path, report.to_json())?;
        eprintln!("json written to {}", path.display());
    }
    Ok(())
}

fn main() -> std::process::ExitCode {
    let args = match parse_args() {
        Ok(args) => args,
        Err(error) => {
            eprintln!("{error}");
            return std::process::ExitCode::FAILURE;
        }
    };
    if args.help {
        print!("{}", usage());
        return std::process::ExitCode::SUCCESS;
    }
    match run(&args) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("ccx-bench failed: {error}");
            std::process::ExitCode::FAILURE
        }
    }
}
