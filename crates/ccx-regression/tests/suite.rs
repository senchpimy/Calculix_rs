//! End-to-end suite runs against the real `ccx-rs` binary.
//!
//! These tests exercise the harness (discovery, isolated working directories,
//! subprocess execution, `.dat`/`.frd` comparison and deterministic reports)
//! against three decks of the original test suite.  They assert that the
//! status returned by [`run_suite`] is *consistent* with comparing the files
//! the binary produced, rather than asserting that the port is numerically
//! complete: the port is still under construction, and a numerical mismatch
//! is a pass/fail result of the harness, not a harness error.

mod common;

use std::path::{Path, PathBuf};

use ccx_regression::{Status, SuiteOptions, SuiteReport, compare_dat, compare_frd, run_suite};
use common::{TempDir, ccx_rs_binary, file_hash, original_test_dir};

/// The three decks required by the wave-5 contract.
const DECKS: &[&str] = &["oneel", "truss", "c3d6"];

fn copy_case(source: &Path, destination: &Path, stem: &str) -> bool {
    let mut copied = false;
    for suffix in ["inp", "dat.ref", "frd.ref"] {
        let name = format!("{stem}.{suffix}");
        let from = source.join(&name);
        if from.is_file() {
            std::fs::copy(&from, destination.join(&name)).expect("copy reference file");
            copied = true;
        }
    }
    copied
}

fn run(decks_dir: &Path, work_dir: &Path, binary: &Path, keep_output: bool) -> SuiteReport {
    run_suite(&SuiteOptions {
        test_dir: decks_dir.to_path_buf(),
        binary: binary.to_path_buf(),
        work_dir: work_dir.to_path_buf(),
        filter: None,
        jobs: 3,
        keep_output,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite")
}

fn read(path: &Path) -> String {
    String::from_utf8_lossy(&std::fs::read(path).expect("read output file")).into_owned()
}

fn required_binary() -> Option<PathBuf> {
    let binary = ccx_rs_binary();
    if binary.is_none() {
        eprintln!(
            "skipping suite test: build the solver with `cargo build -p ccx-cli` \
             or set CCX_RS_BIN"
        );
    }
    binary
}

#[test]
fn three_known_decks_are_run_and_compared() {
    let Some(binary) = required_binary() else {
        return;
    };
    let source = original_test_dir();
    if !source.is_dir() {
        eprintln!("skipping suite test: {} not found", source.display());
        return;
    }

    let decks_dir = TempDir::new("decks");
    for stem in DECKS {
        assert!(
            copy_case(&source, decks_dir.path(), stem),
            "reference files for '{stem}' not found in {}",
            source.display()
        );
    }
    let work = TempDir::new("work");

    // The original test tree must not be touched by the run.
    let watched: Vec<PathBuf> = [
        "oneel.inp",
        "oneel.dat.ref",
        "truss.frd.ref",
        "c3d6.dat.ref",
    ]
    .iter()
    .map(|name| source.join(name))
    .collect();
    let before: Vec<u64> = watched.iter().map(|path| file_hash(path)).collect();

    let report = run(decks_dir.path(), work.path(), &binary, true);

    let after: Vec<u64> = watched.iter().map(|path| file_hash(path)).collect();
    assert_eq!(before, after, "../test was modified by the suite");

    assert_eq!(report.cases.len(), DECKS.len());
    let mut expected_names: Vec<&str> = DECKS.to_vec();
    expected_names.sort_unstable();
    let names: Vec<&str> = report.cases.iter().map(|case| case.name.as_str()).collect();
    assert_eq!(names, expected_names, "reports must be sorted by name");
    assert_eq!(
        report.passed + report.failed + report.unsupported + report.errors,
        3
    );

    for case in &report.cases {
        assert!(
            matches!(
                case.status,
                Status::Pass | Status::Fail | Status::MissingReference
            ),
            "{}: unexpected status {}",
            case.name,
            case.status
        );
        let case_dir = work.path().join(format!(
            "{}-{}-{}",
            std::process::id(),
            expected_names
                .iter()
                .position(|name| *name == case.name)
                .expect("case in sorted deck list"),
            case.name
        ));

        if case.status == Status::MissingReference {
            // The deck writes a `-5` block in its `.frd` file but no reference
            // exists, exactly the condition `../test/compare` flags.
            let frd_reference = decks_dir.path().join(format!("{}.frd.ref", case.name));
            assert!(!frd_reference.is_file(), "{}", case.name);
            let frd = read(&case_dir.join(format!("{}.frd", case.name)));
            assert!(
                frd.lines().any(|line| line.starts_with(" -5")),
                "{}: missing reference but no -5 block",
                case.name
            );
            continue;
        }

        // Recompute the comparison from the files left on disk and check that
        // `run_suite` reported exactly the same result.
        let dat_actual = read(&case_dir.join(format!("{}.dat", case.name)));
        let dat_reference = read(&decks_dir.path().join(format!("{}.dat.ref", case.name)));
        let dat_result = compare_dat(&dat_actual, &dat_reference);
        let mut expected_deviations = dat_result.clone().err().unwrap_or_default();

        let frd_reference = decks_dir.path().join(format!("{}.frd.ref", case.name));
        if frd_reference.is_file() {
            let frd_actual = read(&case_dir.join(format!("{}.frd", case.name)));
            let frd_reference = read(&frd_reference);
            let frd_result = compare_frd(&frd_actual, &frd_reference);
            expected_deviations.extend(frd_result.err().unwrap_or_default());
        }

        let expected_status = if expected_deviations.is_empty() {
            Status::Pass
        } else {
            Status::Fail
        };
        assert_eq!(case.status, expected_status, "{}", case.name);
        assert_eq!(case.deviations, expected_deviations, "{}", case.name);
    }

    // The copied deck directory is read-only for the harness, too.
    for stem in DECKS {
        assert!(decks_dir.path().join(format!("{stem}.inp")).is_file());
        assert!(!decks_dir.path().join(format!("{stem}.dat")).exists());
        assert!(!decks_dir.path().join(format!("{stem}.frd")).exists());
    }
}

#[test]
fn without_keep_output_the_case_directories_are_removed() {
    let Some(binary) = required_binary() else {
        return;
    };
    let source = original_test_dir();
    if !source.is_dir() {
        return;
    }
    let decks_dir = TempDir::new("decks-clean");
    for stem in DECKS {
        assert!(copy_case(&source, decks_dir.path(), stem));
    }
    let work = TempDir::new("work-clean");
    let report = run(decks_dir.path(), work.path(), &binary, false);
    assert_eq!(report.cases.len(), DECKS.len());
    let leftovers: Vec<_> = std::fs::read_dir(work.path())
        .expect("read work dir")
        .collect();
    assert!(
        leftovers.is_empty(),
        "temporary directories were not removed"
    );
}

#[test]
fn keep_output_preserves_the_case_directories() {
    let Some(binary) = required_binary() else {
        return;
    };
    let source = original_test_dir();
    if !source.is_dir() {
        return;
    }
    let decks_dir = TempDir::new("decks-keep");
    assert!(copy_case(&source, decks_dir.path(), "truss"));
    let work = TempDir::new("work-keep");
    let report = run(decks_dir.path(), work.path(), &binary, true);
    assert_eq!(report.cases.len(), 1);
    let entries: Vec<_> = std::fs::read_dir(work.path())
        .expect("read work dir")
        .collect();
    assert_eq!(entries.len(), 1);
    let case_dir = entries[0].as_ref().expect("entry").path();
    assert!(case_dir.join("truss.dat").is_file());
    assert!(case_dir.join("truss.frd").is_file());
    let dat = std::fs::read_to_string(case_dir.join("truss.dat")).expect("read dat");
    assert!(dat.contains("stresses"), "{dat}");
}

#[test]
fn include_files_are_copied_into_the_case_directory() {
    let Some(binary) = required_binary() else {
        return;
    };
    let decks_dir = TempDir::new("include-decks");
    decks_dir.write(
        "sub/mesh.inp",
        "*NODE, NSET=NALL\n1, 0., 0., 0.\n2, 1., 0., 0.\n\
         *ELEMENT, TYPE=T3D2, ELSET=EALL\n1, 1, 2\n",
    );
    decks_dir.write(
        "inc.inp",
        "*INCLUDE, INPUT=sub/mesh.inp\n\
         *MATERIAL, NAME=EL\n*ELASTIC\n1E7, .3\n\
         *SOLID SECTION, ELSET=EALL, MATERIAL=EL\n.01\n\
         *BOUNDARY\n1, 1, 3\n2, 2, 3\n\
         *STEP\n*STATIC\n*CLOAD\n2, 1, 1.\n*END STEP\n",
    );
    decks_dir.write("inc.dat.ref", "");

    let work = TempDir::new("work-include");
    let report = run(decks_dir.path(), work.path(), &binary, true);
    assert_eq!(report.cases.len(), 1);
    let case_dir = work.path().join(format!("{}-0-inc", std::process::id()));
    assert!(case_dir.join("inc.inp").is_file());
    assert!(case_dir.join("sub/mesh.inp").is_file());
    // The copied deck must be self contained.
    ccx_input::parse_file(&case_dir.join("inc.inp")).expect("parse copied deck");
}

#[test]
fn frd_output_without_a_reference_is_a_missing_reference() {
    let Some(binary) = required_binary() else {
        return;
    };
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
*MATERIAL, NAME=EL
*ELASTIC
1E7, .3
*SOLID SECTION, ELSET=EALL, MATERIAL=EL
.01
*BOUNDARY
1, 1, 3
2, 2, 3
*STEP
*STATIC
*CLOAD
2, 1, 1.
*NODE FILE
U
*END STEP
";
    let decks_dir = TempDir::new("frd-only");
    decks_dir.write("noderef.inp", deck);
    decks_dir.write("noderef.dat.ref", "");
    let work = TempDir::new("work-frd-only");
    let report = run(decks_dir.path(), work.path(), &binary, true);
    assert_eq!(report.cases.len(), 1);
    assert_eq!(report.cases[0].status, Status::MissingReference);
    assert_eq!(report.errors, 1);

    let case_dir = work
        .path()
        .join(format!("{}-0-noderef", std::process::id()));
    let frd = read(&case_dir.join("noderef.frd"));
    assert!(frd.lines().any(|line| line.starts_with(" -5")), "{frd}");
}

#[test]
fn a_hanging_case_is_killed_by_the_timeout() {
    use std::os::unix::fs::PermissionsExt;

    let decks_dir = TempDir::new("timeout-decks");
    decks_dir.write(
        "hang.inp",
        "*NODE, NSET=NALL\n1, 0., 0., 0.\n2, 1., 0., 0.\n\
         *ELEMENT, TYPE=T3D2, ELSET=EALL\n1, 1, 2\n\
         *MATERIAL, NAME=EL\n*ELASTIC\n1E7, .3\n\
         *SOLID SECTION, ELSET=EALL, MATERIAL=EL\n.01\n\
         *STEP\n*STATIC\n*CLOAD\n2, 1, 1.\n*END STEP\n",
    );
    decks_dir.write("hang.dat.ref", "");
    let work = TempDir::new("timeout-work");
    let binary = work.path().join("hang-binary");
    std::fs::write(&binary, "#!/bin/sh\nsleep 30\n").expect("write script");
    std::fs::set_permissions(&binary, std::fs::Permissions::from_mode(0o755))
        .expect("make script executable");

    let started = std::time::Instant::now();
    let report = run_suite(&SuiteOptions {
        test_dir: decks_dir.path().to_path_buf(),
        binary,
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 1,
        keep_output: false,
        timeout: std::time::Duration::from_millis(200),
    })
    .expect("run suite");

    assert_eq!(report.cases.len(), 1);
    assert!(
        matches!(&report.cases[0].status, Status::Error(message) if message.contains("timeout")),
        "{}",
        report.cases[0].status
    );
    assert_eq!(report.errors, 1);
    assert!(
        started.elapsed() < std::time::Duration::from_secs(10),
        "the hanging case was not killed"
    );
}

#[test]
fn runs_are_deterministic() {
    let Some(binary) = required_binary() else {
        return;
    };
    let source = original_test_dir();
    if !source.is_dir() {
        return;
    }
    let decks_dir = TempDir::new("decks-determinism");
    for stem in DECKS {
        assert!(copy_case(&source, decks_dir.path(), stem));
    }
    let work_a = TempDir::new("work-a");
    let work_b = TempDir::new("work-b");
    let first = run(decks_dir.path(), work_a.path(), &binary, false);
    let second = run(decks_dir.path(), work_b.path(), &binary, false);

    let summary = |report: &SuiteReport| -> Vec<(String, Status, Vec<String>)> {
        report
            .cases
            .iter()
            .map(|case| {
                (
                    case.name.clone(),
                    case.status.clone(),
                    case.deviations
                        .iter()
                        .map(|deviation| {
                            format!(
                                "{}:{}:{:.6e}:{:.6e}",
                                deviation.block,
                                deviation.line,
                                deviation.ours,
                                deviation.reference
                            )
                        })
                        .collect(),
                )
            })
            .collect()
    };
    assert_eq!(summary(&first), summary(&second));
    assert_eq!(
        (first.passed, first.failed, first.unsupported, first.errors),
        (
            second.passed,
            second.failed,
            second.unsupported,
            second.errors
        )
    );
}
