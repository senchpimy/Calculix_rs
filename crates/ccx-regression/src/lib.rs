//! Regression harness for the CalculiX Rust port.
//!
//! This crate is a faithful re-implementation of the comparison scripts
//! shipped with CalculiX (`../test/compare`, `../test/datcheck.pl` and
//! `../test/frdcheck.pl`).  It runs a set of INP decks through the `ccx-rs`
//! binary in isolated temporary directories and compares the produced `.dat`
//! and `.frd` files with the reference files of `../test`.
//!
//! The numerical criteria are transcribed from the original Perl scripts:
//!
//! * `.dat` files are compared block by block, blocks being separated by
//!   empty lines.  For every block the maximum absolute value of the fields
//!   that contain a decimal point is computed; a field fails when the error
//!   relative to that maximum exceeds `1e-3`.  The "participation factors"
//!   blocks of a frequency analysis are skipped.
//! * `.frd` files are compared line by line in the fixed-width 12-character
//!   format of the `-1`/`-2` records, only for lines following a `-5`
//!   component header and before the next `-3` terminator.  The reference
//!   maximum is again taken per component block.
//!
//! Decks using element types or procedures that the port does not implement
//! are classified as [`Status::Unsupported`] and are *not* counted as
//! failures.
//!
//! ```
//! let ours = "     1  1.000000E+00  0.000000E+00\n";
//! let reference = "     1  1.000000E+00  0.000000E+00\n";
//! assert!(ccx_regression::compare_dat(ours, reference).is_ok());
//! ```

#![forbid(unsafe_code)]

mod compare;
mod features;
mod report;
mod suite;

// The crate contract declares these dependencies; the harness itself drives
// the `ccx-rs` binary, so they are not referenced by the implementation.
use ccx_io as _;
use ccx_solver as _;

use std::path::{Path, PathBuf};

pub use compare::{TOLERANCE, compare_dat, compare_frd};
pub use report::{write_json, write_report};
pub use suite::{discover_decks, run_suite, unsupported_reason};

/// Result of running one deck.
#[derive(Debug, Clone, PartialEq)]
pub enum Status {
    /// Results agree with the reference.
    Pass,
    /// At least one numerical comparison failed.
    Fail,
    /// The deck needs an element or procedure the port does not implement.
    Unsupported(String),
    /// No `.dat.ref` (or `.frd.ref`) exists for the deck.
    MissingReference,
    /// The harness could not run the deck or the binary failed.
    Error(String),
}

impl Status {
    /// Short machine-readable name used by [`write_json`].
    pub fn kind(&self) -> &'static str {
        match self {
            Status::Pass => "pass",
            Status::Fail => "fail",
            Status::Unsupported(_) => "unsupported",
            Status::MissingReference => "missing_reference",
            Status::Error(_) => "error",
        }
    }

    /// Human-readable text of the status.
    pub fn message(&self) -> String {
        match self {
            Status::Pass => "pass".to_string(),
            Status::Fail => "fail".to_string(),
            Status::Unsupported(reason) => format!("unsupported: {reason}"),
            Status::MissingReference => "missing reference".to_string(),
            Status::Error(error) => format!("error: {error}"),
        }
    }
}

impl std::fmt::Display for Status {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message())
    }
}

/// One field whose deviation exceeds the tolerance.
///
/// `block` names the data block (the last descriptive header line of the
/// reference file, or `size`/`NaN` for the checks copied from the shell
/// driver).  `line` is the 1-based line number in the reference file.
/// `relative` is the dimensionless error `|ours - reference| / block_max`
/// (not a percentage); the markdown report prints it as a percentage like
/// `datcheck.pl`.
#[derive(Debug, Clone, PartialEq)]
pub struct Deviation {
    pub block: String,
    pub line: usize,
    pub ours: f64,
    pub reference: f64,
    pub relative: f64,
}

/// Summary of one deck.
#[derive(Debug, Clone, PartialEq)]
pub struct CaseReport {
    pub name: String,
    pub status: Status,
    pub deviations: Vec<Deviation>,
    pub duration_ms: u128,
}

/// Summary of a whole suite run.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SuiteReport {
    /// Cases sorted by name (deterministic).
    pub cases: Vec<CaseReport>,
    pub passed: usize,
    pub failed: usize,
    pub unsupported: usize,
    /// Harness failures: [`Status::Error`] and [`Status::MissingReference`].
    pub errors: usize,
}

impl SuiteReport {
    /// Build the aggregate counters from `cases` (`cases` is left untouched).
    pub fn from_cases(mut cases: Vec<CaseReport>) -> SuiteReport {
        cases.sort_by(|a, b| a.name.cmp(&b.name));
        let mut report = SuiteReport {
            cases,
            ..SuiteReport::default()
        };
        for case in &report.cases {
            match &case.status {
                Status::Pass => report.passed += 1,
                Status::Fail => report.failed += 1,
                Status::Unsupported(_) => report.unsupported += 1,
                Status::MissingReference | Status::Error(_) => report.errors += 1,
            }
        }
        report
    }

    /// Total number of cases.
    pub fn total(&self) -> usize {
        self.cases.len()
    }

    /// True when no case failed and no harness error occurred.
    pub fn is_success(&self) -> bool {
        self.failed == 0 && self.errors == 0
    }
}

/// Options of [`run_suite`].
#[derive(Debug, Clone, PartialEq)]
pub struct SuiteOptions {
    /// Directory containing `*.inp` and the `*.dat.ref` / `*.frd.ref` files.
    /// It is only ever read, never written.
    pub test_dir: PathBuf,
    /// Path to the `ccx-rs` executable.
    pub binary: PathBuf,
    /// Directory under which the isolated per-case working directories are
    /// created.  Created on demand.
    pub work_dir: PathBuf,
    /// Only run decks whose name (without extension) contains this string
    /// (case insensitive).
    pub filter: Option<String>,
    /// Number of decks solved concurrently (at least 1).
    pub jobs: usize,
    /// Keep the per-case working directories instead of deleting them.
    pub keep_output: bool,
    /// Maximum wall-clock time of one `ccx-rs` execution.
    ///
    /// A deck exceeding it is killed and reported as [`Status::Error`], so a
    /// single hanging case cannot stall the whole suite.  The default is
    /// [`DEFAULT_TIMEOUT`].
    pub timeout: std::time::Duration,
}

/// Default per-case timeout (120 s).
pub const DEFAULT_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(120);

impl SuiteOptions {
    /// Options with a work directory inside the system temporary folder.
    pub fn new(test_dir: impl Into<PathBuf>, binary: impl Into<PathBuf>) -> Self {
        let work_dir = std::env::temp_dir().join("ccx-regression-work");
        Self {
            test_dir: test_dir.into(),
            binary: binary.into(),
            work_dir,
            filter: None,
            jobs: 1,
            keep_output: false,
            timeout: DEFAULT_TIMEOUT,
        }
    }
}

/// Errors reported by [`run_suite`].
#[derive(Debug)]
pub enum RegressionError {
    TestDirNotFound(PathBuf),
    BinaryNotFound(PathBuf),
    Read {
        path: PathBuf,
        source: std::io::Error,
    },
    Write {
        path: PathBuf,
        source: std::io::Error,
    },
}

impl std::fmt::Display for RegressionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RegressionError::TestDirNotFound(path) => {
                write!(f, "test directory '{}' does not exist", path.display())
            }
            RegressionError::BinaryNotFound(path) => write!(
                f,
                "ccx-rs binary '{}' does not exist or is not a file",
                path.display()
            ),
            RegressionError::Read { path, source } => {
                write!(f, "failed to read '{}': {source}", path.display())
            }
            RegressionError::Write { path, source } => {
                write!(f, "failed to write '{}': {source}", path.display())
            }
        }
    }
}

impl std::error::Error for RegressionError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            RegressionError::Read { source, .. } | RegressionError::Write { source, .. } => {
                Some(source)
            }
            _ => None,
        }
    }
}

impl RegressionError {
    pub(crate) fn read(path: &Path, source: std::io::Error) -> Self {
        RegressionError::Read {
            path: path.to_path_buf(),
            source,
        }
    }

    pub(crate) fn write(path: &Path, source: std::io::Error) -> Self {
        RegressionError::Write {
            path: path.to_path_buf(),
            source,
        }
    }
}
