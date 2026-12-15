//! `ccx-regression` — run the CalculiX test decks through `ccx-rs` and
//! compare the results with the reference files.
//!
//! ```text
//! ccx-regression --test-dir ../test --binary target/debug/ccx-rs
//! ```
//!
//! Options:
//!   `--test-dir <dir>`   directory with `*.inp` / `*.dat.ref` / `*.frd.ref`
//!   `--binary <file>`    path to the `ccx-rs` executable
//!   `--filter <text>`    only run decks whose name contains `<text>`
//!   `--jobs <n>`         number of decks solved concurrently
//!   `--keep-output`      keep the per-case working directories
//!   `--work-dir <dir>`   parent of the per-case working directories
//!   `--timeout <secs>`   per-case timeout (default: 120)
//!   `--report <file>`    also write a markdown report
//!   `--json <file>`      also write a JSON report
//!   `-h, --help`         print this help
//!   `-V, --version`      print the version
//!
//! The process exits non-zero when at least one case failed or a harness
//! error occurred.  Unsupported decks and decks without a reference are
//! reported but (for unsupported ones) do not make the run fail.

#![forbid(unsafe_code)]

use std::path::PathBuf;
use std::process::ExitCode;

use anyhow::{Context, Result, bail};

use ccx_regression::{DEFAULT_TIMEOUT, Status, SuiteOptions, run_suite, write_json, write_report};

const VERSION: &str = env!("CARGO_PKG_VERSION");

struct Args {
    options: SuiteOptions,
    report: Option<PathBuf>,
    json: Option<PathBuf>,
}

fn usage() -> String {
    format!(
        "ccx-regression {VERSION} — CalculiX Rust port regression suite\n\
         \n\
         USAGE:\n    ccx-regression [OPTIONS]\n\
         \n\
         OPTIONS:\n\
         \x20   --test-dir <dir>   directory with *.inp / *.dat.ref / *.frd.ref (default: ../test)\n\
         \x20   --binary <file>    ccx-rs executable (default: target/debug/ccx-rs)\n\
         \x20   --filter <text>    only run decks whose name contains <text>\n\
         \x20   --jobs <n>         decks solved concurrently (default: available parallelism)\n\
         \x20   --keep-output      keep the per-case working directories\n\
         \x20   --work-dir <dir>   parent of the per-case working directories\n\
         \x20   --timeout <secs>   per-case timeout in seconds (default: 120)\n\
         \x20   --report <file>    also write a markdown report\n\
         \x20   --json <file>      also write a JSON report\n\
         \x20   -h, --help         print this help\n\
         \x20   -V, --version      print the version\n"
    )
}

fn parse_args() -> Result<Option<Args>> {
    let default_jobs = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut test_dir = PathBuf::from("../test");
    let mut binary = PathBuf::from("target/debug/ccx-rs");
    let mut work_dir = std::env::temp_dir().join("ccx-regression-work");
    let mut filter: Option<String> = None;
    let mut jobs = default_jobs;
    let mut keep_output = false;
    let mut timeout = DEFAULT_TIMEOUT;
    let mut report: Option<PathBuf> = None;
    let mut json: Option<PathBuf> = None;

    let mut args = std::env::args_os().skip(1);
    while let Some(arg) = args.next() {
        let text = arg.to_string_lossy().into_owned();
        let mut value = |name: &str| -> Result<String> {
            args.next()
                .map(|value| value.to_string_lossy().into_owned())
                .with_context(|| format!("{name} requires a value"))
        };
        match text.as_str() {
            "-h" | "--help" => {
                print!("{}", usage());
                return Ok(None);
            }
            "-V" | "--version" => {
                println!("ccx-regression {VERSION}");
                return Ok(None);
            }
            "--test-dir" => test_dir = PathBuf::from(value("--test-dir")?),
            "--binary" => binary = PathBuf::from(value("--binary")?),
            "--work-dir" => work_dir = PathBuf::from(value("--work-dir")?),
            "--filter" => filter = Some(value("--filter")?),
            "--report" => report = Some(PathBuf::from(value("--report")?)),
            "--json" => json = Some(PathBuf::from(value("--json")?)),
            "--jobs" => {
                let raw = value("--jobs")?;
                jobs = raw
                    .parse::<usize>()
                    .with_context(|| format!("invalid --jobs value '{raw}'"))?;
                if jobs == 0 {
                    bail!("--jobs must be at least 1");
                }
            }
            "--keep-output" => keep_output = true,
            "--timeout" => {
                let raw = value("--timeout")?;
                let seconds = raw
                    .parse::<f64>()
                    .with_context(|| format!("invalid --timeout value '{raw}'"))?;
                if !seconds.is_finite() || seconds <= 0.0 {
                    bail!("--timeout must be a positive number of seconds");
                }
                timeout = std::time::Duration::from_secs_f64(seconds);
            }
            other => bail!("unknown option '{other}'\n\n{}", usage()),
        }
    }

    Ok(Some(Args {
        options: SuiteOptions {
            test_dir,
            binary,
            work_dir,
            filter,
            jobs,
            keep_output,
            timeout,
        },
        report,
        json,
    }))
}

fn run(args: &Args) -> Result<bool> {
    let mut options = args.options.clone();
    options.binary = resolve_binary(&options.binary, &options.test_dir);
    let report = run_suite(&options)?;

    println!(
        "ccx-regression: {} cases ({} passed, {} failed, {} unsupported, {} errors)",
        report.total(),
        report.passed,
        report.failed,
        report.unsupported,
        report.errors
    );

    for case in &report.cases {
        match &case.status {
            Status::Pass => {}
            Status::Unsupported(reason) => {
                println!("  unsupported  {} ({reason})", case.name);
            }
            Status::MissingReference => {
                println!("  missing-ref  {}", case.name);
            }
            Status::Error(error) => {
                println!("  error        {} ({error})", case.name);
            }
            Status::Fail => {
                println!(
                    "  FAIL         {} ({} deviations)",
                    case.name,
                    case.deviations.len()
                );
                for deviation in case.deviations.iter().take(3) {
                    println!(
                        "      block '{}' line {}: ours {}, reference {}, relative {:.6e}",
                        deviation.block,
                        deviation.line,
                        deviation.ours,
                        deviation.reference,
                        deviation.relative
                    );
                }
            }
        }
    }

    if let Some(path) = &args.report {
        write_report(&report, path)
            .with_context(|| format!("failed to write '{}'", path.display()))?;
        println!("wrote {}", path.display());
    }
    if let Some(path) = &args.json {
        write_json(&report, path)
            .with_context(|| format!("failed to write '{}'", path.display()))?;
        println!("wrote {}", path.display());
    }

    Ok(report.is_success())
}

fn resolve_binary(given: &std::path::Path, test_dir: &std::path::Path) -> PathBuf {
    if given.is_file() {
        return given.to_path_buf();
    }
    let mut candidates = vec![
        PathBuf::from("target/debug/ccx-rs"),
        PathBuf::from("../target/debug/ccx-rs"),
        PathBuf::from("../../target/debug/ccx-rs"),
    ];
    if let Some(parent) = test_dir.parent() {
        candidates.push(parent.join("target/debug/ccx-rs"));
    }
    for candidate in candidates {
        if candidate.is_file() {
            eprintln!(
                "ccx-regression: '{}' not found, using '{}'",
                given.display(),
                candidate.display()
            );
            return candidate;
        }
    }
    given.to_path_buf()
}

fn main() -> ExitCode {
    match parse_args() {
        Ok(None) => ExitCode::SUCCESS,
        Ok(Some(args)) => match run(&args) {
            Ok(true) => ExitCode::SUCCESS,
            Ok(false) => ExitCode::FAILURE,
            Err(error) => {
                eprintln!("ccx-regression: error: {error:#}");
                ExitCode::FAILURE
            }
        },
        Err(error) => {
            eprintln!("ccx-regression: error: {error:#}");
            ExitCode::FAILURE
        }
    }
}
