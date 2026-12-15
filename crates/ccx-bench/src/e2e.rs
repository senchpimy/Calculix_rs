//! End-to-end runs of the `ccx-rs` CLI on real decks from `../test`.
//!
//! The decks are **copied** to a temporary directory first; nothing is ever
//! written into `test/`.  Each deck is run as a child process so the measured
//! wall clock includes the whole `inp -> solver -> dat/frd` pipeline and the
//! peak RSS can be sampled from `/proc/<pid>/status` (`VmHWM`).
//!
//! If the `ccx-rs` binary has not been built the group does not fail: every
//! deck is listed as `skipped` with the exact build command in the report.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

use crate::BenchError;

/// One deck of the end-to-end selection.
#[derive(Debug, Clone, Copy)]
pub struct DeckSpec {
    /// Deck base name (without `.inp`).
    pub name: &'static str,
    /// Timeout in seconds.
    pub timeout_s: u64,
    /// Included in `--quick`.
    pub quick: bool,
    /// Feature highlighted by the deck (shown in the report).
    pub feature: &'static str,
}

/// Selected decks covering solids, trusses, beams, shells, axisymmetric,
/// springs, contact and a larger refined contact mesh.
pub const DECKS: &[DeckSpec] = &[
    DeckSpec {
        name: "c3d6",
        timeout_s: 60,
        quick: true,
        feature: "C3D6 wedge",
    },
    DeckSpec {
        name: "truss",
        timeout_s: 30,
        quick: true,
        feature: "T3D2 truss",
    },
    DeckSpec {
        name: "b31",
        timeout_s: 30,
        quick: true,
        feature: "B31 beam",
    },
    DeckSpec {
        name: "shell3",
        timeout_s: 30,
        quick: true,
        feature: "S3/S4 shell",
    },
    DeckSpec {
        name: "axial",
        timeout_s: 30,
        quick: true,
        feature: "CAX4 axisymmetric",
    },
    DeckSpec {
        name: "oneel20df",
        timeout_s: 60,
        quick: true,
        feature: "C3D20 solid",
    },
    DeckSpec {
        name: "spring3",
        timeout_s: 60,
        quick: true,
        feature: "spring + frequency",
    },
    DeckSpec {
        name: "contact3",
        timeout_s: 90,
        quick: false,
        feature: "node-to-surface contact",
    },
    DeckSpec {
        name: "beampiso",
        timeout_s: 120,
        quick: false,
        feature: "beam + NLGEOM",
    },
    DeckSpec {
        name: "contact4tetrefine",
        timeout_s: 180,
        quick: false,
        feature: "refined C3D4 contact",
    },
    DeckSpec {
        name: "beamdy7",
        timeout_s: 20,
        quick: false,
        feature: "pathological dynamic/frequency deck",
    },
];

/// Result of one deck.
#[derive(Debug, Clone)]
pub struct DeckRow {
    /// Deck name.
    pub name: String,
    /// Feature label.
    pub feature: String,
    /// `ok`, `error`, `timeout` or `skipped`.
    pub status: String,
    /// Wall-clock time in milliseconds (0 when skipped).
    pub wall_ms: f64,
    /// Peak resident set size in MB (0 when unavailable).
    pub rss_mb: f64,
    /// `.dat` size in bytes.
    pub dat_bytes: u64,
    /// `.frd` size in bytes.
    pub frd_bytes: u64,
    /// Failure/skip explanation.
    pub note: Option<String>,
}

/// Locate the `ccx-rs` binary: explicit path, `CCX_RS` env var, then the
/// release/debug target directories of this workspace.
pub fn resolve_ccx_rs(explicit: Option<&Path>) -> Option<PathBuf> {
    if let Some(path) = explicit {
        return path.is_file().then(|| path.to_path_buf());
    }
    if let Ok(path) = std::env::var("CCX_RS") {
        let path = PathBuf::from(path);
        if path.is_file() {
            return Some(path);
        }
    }
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let rust_root = manifest.ancestors().nth(2)?;
    for profile in ["release", "debug"] {
        let candidate = rust_root.join("target").join(profile).join("ccx-rs");
        if candidate.is_file() {
            return Some(candidate);
        }
    }
    None
}

/// Parse the `VmHWM:` line of a `/proc/<pid>/status` file (kB).
fn parse_vm_hwm(text: &str) -> Option<u64> {
    text.lines().find_map(|line| {
        let rest = line.strip_prefix("VmHWM:")?;
        rest.split_whitespace().next()?.parse::<u64>().ok()
    })
}

fn read_vm_hwm(pid: u32) -> Option<u64> {
    let text = fs::read_to_string(format!("/proc/{pid}/status")).ok()?;
    parse_vm_hwm(&text)
}

/// Peak resident set size of the current process in MB.
pub fn own_peak_rss_mb() -> f64 {
    read_vm_hwm(std::process::id())
        .map(|kb| kb as f64 / 1024.0)
        .unwrap_or(0.0)
}

fn test_deck_dir() -> PathBuf {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let rust_root = manifest
        .ancestors()
        .nth(2)
        .expect("crate lives under rust/crates/ccx-bench");
    rust_root.parent().unwrap_or(rust_root).join("test")
}

/// Copy the selected decks to `dir` and run them with `ccx-rs`.
///
/// A missing binary or a missing deck becomes a `skipped` row; individual deck
/// failures are recorded with their last stderr line.
pub fn run(
    dir: &Path,
    quick: bool,
    explicit_binary: Option<&Path>,
    timeout_override: Option<u64>,
) -> Result<Vec<DeckRow>, BenchError> {
    fs::create_dir_all(dir)?;
    let binary = resolve_ccx_rs(explicit_binary);
    let decks: Vec<&DeckSpec> = DECKS.iter().filter(|d| !quick || d.quick).collect();
    let mut rows = Vec::with_capacity(decks.len());
    let source_dir = test_deck_dir();

    for deck in decks {
        let source = source_dir.join(format!("{}.inp", deck.name));
        if !source.is_file() {
            rows.push(DeckRow {
                name: deck.name.to_string(),
                feature: deck.feature.to_string(),
                status: "skipped".to_string(),
                wall_ms: 0.0,
                rss_mb: 0.0,
                dat_bytes: 0,
                frd_bytes: 0,
                note: Some(format!("deck not found at {}", source.display())),
            });
            continue;
        }
        let input = dir.join(format!("{}.inp", deck.name));
        fs::copy(&source, &input)?;

        let Some(binary) = binary.as_deref() else {
            rows.push(DeckRow {
                name: deck.name.to_string(),
                feature: deck.feature.to_string(),
                status: "skipped".to_string(),
                wall_ms: 0.0,
                rss_mb: 0.0,
                dat_bytes: 0,
                frd_bytes: 0,
                note: Some(
                    "ccx-rs binary not found; run `cargo build --release -p ccx-cli`".to_string(),
                ),
            });
            continue;
        };

        let stderr_path = dir.join(format!("{}.stderr", deck.name));
        let stderr = fs::File::create(&stderr_path)?;
        let mut child = Command::new(binary)
            .arg(&input)
            .current_dir(dir)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::from(stderr))
            .spawn()
            .map_err(|error| {
                BenchError::Other(format!("failed to spawn {}: {error}", binary.display()))
            })?;
        let pid = child.id();
        let start = Instant::now();
        let timeout = Duration::from_secs(timeout_override.unwrap_or(deck.timeout_s).max(1));
        let mut peak_kb = read_vm_hwm(pid).unwrap_or(0);
        let mut timed_out = false;
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break Some(status);
            }
            if let Some(kb) = read_vm_hwm(pid) {
                peak_kb = peak_kb.max(kb);
            }
            if start.elapsed() >= timeout {
                child.kill().ok();
                let _ = child.wait();
                timed_out = true;
                break None;
            }
            thread::sleep(Duration::from_millis(2));
        };
        let wall_ms = start.elapsed().as_secs_f64() * 1000.0;

        let base = input.with_extension("");
        let dat_bytes = fs::metadata(base.with_extension("dat"))
            .map(|m| m.len())
            .unwrap_or(0);
        let frd_bytes = fs::metadata(base.with_extension("frd"))
            .map(|m| m.len())
            .unwrap_or(0);
        let (status_label, note) = if timed_out {
            (
                "timeout".to_string(),
                Some(format!("killed after {} s", timeout.as_secs())),
            )
        } else if status.as_ref().is_some_and(|s| s.success()) {
            ("ok".to_string(), None)
        } else {
            let message = fs::read_to_string(&stderr_path).unwrap_or_default();
            let last = message
                .lines()
                .rev()
                .find(|line| !line.trim().is_empty())
                .unwrap_or("process failed without stderr")
                .trim()
                .to_string();
            ("error".to_string(), Some(last))
        };

        rows.push(DeckRow {
            name: deck.name.to_string(),
            feature: deck.feature.to_string(),
            status: status_label,
            wall_ms,
            rss_mb: peak_kb as f64 / 1024.0,
            dat_bytes,
            frd_bytes,
            note,
        });
    }
    Ok(rows)
}

/// Write a short one-line diagnostic to stderr (used by the binary only).
pub fn log_skip(message: &str) {
    let _ = writeln!(std::io::stderr(), "{message}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deck_selection_is_complete_and_unique() {
        let names: std::collections::BTreeSet<&str> = DECKS.iter().map(|d| d.name).collect();
        assert_eq!(names.len(), DECKS.len());
        for required in [
            "c3d6",
            "truss",
            "b31",
            "shell3",
            "axial",
            "oneel20df",
            "spring3",
            "contact3",
            "beampiso",
            "contact4tetrefine",
        ] {
            assert!(names.contains(required), "missing deck {required}");
        }
        assert!(DECKS.iter().filter(|d| d.quick).count() >= 5);
    }

    #[test]
    fn vm_hwm_parser_handles_status_text() {
        let text = "Name:\tccx-rs\nVmPeak:\t  1000 kB\nVmHWM:\t   512 kB\n";
        assert_eq!(parse_vm_hwm(text), Some(512));
        assert_eq!(parse_vm_hwm("no hwm here"), None);
        assert!(own_peak_rss_mb() > 0.0);
    }

    #[test]
    fn missing_binary_is_reported_as_skipped() {
        let dir = std::env::temp_dir().join(format!("ccx-bench-decks-test-{}", std::process::id()));
        let rows = run(&dir, true, Some(Path::new("/nonexistent/ccx-rs")), Some(1)).unwrap();
        assert!(!rows.is_empty());
        assert!(rows.iter().all(|r| r.status == "skipped"));
        fs::remove_dir_all(&dir).ok();
    }
}
