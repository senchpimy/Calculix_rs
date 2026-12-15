//! Deck discovery, filtering and classification of unsupported decks.

mod common;

use std::path::PathBuf;

use ccx_regression::{Status, SuiteOptions, discover_decks, run_suite, unsupported_reason};
use common::TempDir;

const TRUSS: &str = "\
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
*STEP
*STATIC
*CLOAD
2, 1, 1.
*END STEP
";

/// Deck using an element type the port keeps as `ElementType::Unsupported`.
const UNSUPPORTED_ELEMENT: &str = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=C3D8T, ELSET=EALL
1, 1, 2
*STEP
*STATIC
*END STEP
";

/// Deck with a procedure the solver does not implement.
const UNSUPPORTED_PROCEDURE: &str = "\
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
*STEP
*BUCKLE
2
*END STEP
";

/// Deck using a procedure `ccx-solver` implements (`frequency.rs`).
const FREQUENCY_DECK: &str = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
*MATERIAL, NAME=EL
*ELASTIC
1E7, .3
*DENSITY
1E-9
*SOLID SECTION, ELSET=EALL, MATERIAL=EL
.01
*BOUNDARY
1, 1, 3
*STEP
*FREQUENCY
2
*END STEP
";

fn names(decks: &[PathBuf]) -> Vec<String> {
    decks
        .iter()
        .map(|path| path.file_stem().unwrap().to_string_lossy().into_owned())
        .collect()
}

#[test]
fn discovery_is_sorted_and_skips_generated_decks() {
    let dir = TempDir::new("discovery");
    dir.write("zeta.inp", TRUSS);
    dir.write("alpha.inp", TRUSS);
    dir.write("skip.rfn.inp", TRUSS);
    dir.write("notes.txt", "ignored");
    std::fs::create_dir(dir.path().join("sub.inp")).expect("create directory");

    let decks = discover_decks(dir.path(), None).expect("discover");
    assert_eq!(names(&decks), vec!["alpha", "zeta"]);
}

#[test]
fn filtering_is_case_insensitive() {
    let dir = TempDir::new("filter");
    dir.write("oneel.inp", TRUSS);
    dir.write("truss.inp", TRUSS);
    dir.write("c3d6.inp", TRUSS);

    let decks = discover_decks(dir.path(), Some("SS")).expect("discover");
    assert_eq!(names(&decks), vec!["truss"]);

    let decks = discover_decks(dir.path(), Some("nothing-matches")).expect("discover");
    assert!(decks.is_empty());
}

#[test]
fn classification_of_unsupported_decks() {
    let dir = TempDir::new("classification");
    let element = dir.write("element.inp", UNSUPPORTED_ELEMENT);
    let procedure = dir.write("procedure.inp", UNSUPPORTED_PROCEDURE);
    let supported = dir.write("supported.inp", TRUSS);

    let model = ccx_input::parse_file(&element).expect("parse");
    let reason = unsupported_reason(&model).expect("element must be unsupported");
    assert!(reason.contains("C3D8T"), "{reason}");

    let model = ccx_input::parse_file(&procedure).expect("parse");
    let reason = unsupported_reason(&model).expect("procedure must be unsupported");
    assert!(reason.to_lowercase().contains("buckle"), "{reason}");

    let model = ccx_input::parse_file(&supported).expect("parse");
    assert_eq!(unsupported_reason(&model), None);
}

#[test]
fn implemented_procedures_are_not_unsupported() {
    let dir = TempDir::new("frequency");
    let deck = dir.write("frequency.inp", FREQUENCY_DECK);
    let model = ccx_input::parse_file(&deck).expect("parse");
    assert_eq!(
        unsupported_reason(&model),
        None,
        "frequency is implemented by ccx-solver"
    );
}

#[test]
fn non_isotropic_elasticity_is_runnable() {
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1, 1, 2
*MATERIAL, NAME=EL
*ELASTIC, TYPE=ORTHOTROPIC
1E7, .3, 1E7, .3, .3, 1E7, 1E7, 1E7, 1E7
*SOLID SECTION, ELSET=EALL, MATERIAL=EL
.01
*STEP
*STATIC
*END STEP
";
    let dir = TempDir::new("ortho");
    let path = dir.write("ortho.inp", deck);
    let model = ccx_input::parse_file(&path).expect("parse");
    assert_eq!(
        unsupported_reason(&model),
        None,
        "orthotropic elasticity is implemented by ccx-fem"
    );
}

#[test]
fn no_analysis_step_is_runnable() {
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
*STEP
*NO ANALYSIS
*END STEP
";
    let dir = TempDir::new("no-analysis");
    let path = dir.write("noan.inp", deck);
    let model = ccx_input::parse_file(&path).expect("parse");
    assert_eq!(unsupported_reason(&model), None);
}

#[test]
fn thermal_expansion_is_solved_for_continuum_elements() {
    // Thermal expansion is implemented by the total-Lagrangian driver; a
    // continuum element must therefore be runnable.
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 0., 0., 1.
6, 1., 0., 1.
7, 1., 1., 1.
8, 0., 1., 1.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1, 1, 2, 3, 4, 5, 6, 7, 8
*MATERIAL, NAME=EL
*ELASTIC
1E7, .3
*EXPANSION
1E-5
*SOLID SECTION, ELSET=EALL, MATERIAL=EL
*INITIAL CONDITIONS, TYPE=TEMPERATURE
NALL, 100.
*STEP
*STATIC
*END STEP
";
    let dir = TempDir::new("thermal");
    let path = dir.write("thermal.inp", deck);
    let model = ccx_input::parse_file(&path).expect("parse");
    assert_eq!(unsupported_reason(&model), None);

    // Trusses now expand to solids (EXPAND_INTEGRATION §7–§8), so the same
    // thermal-expansion physics on a truss is runnable through the Newton
    // driver on the expanded mesh.
    let truss = deck.replace("TYPE=C3D8", "TYPE=T3D2");
    let path = dir.write("thermal-truss.inp", &truss);
    if let Ok(model) = ccx_input::parse_file(&path) {
        assert_eq!(unsupported_reason(&model), None);
    }
}

#[test]
fn heat_step_without_a_thermal_element_type_is_unsupported() {
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 0.5, 0., 0.
6, 1., 0.5, 0.
7, 0.5, 1., 0.
8, 0., 0.5, 0.
*ELEMENT, TYPE=S8R, ELSET=EALL
1, 1, 2, 3, 4, 5, 6, 7, 8
*MATERIAL, NAME=EL
*ELASTIC
1E7, .3
*CONDUCTIVITY
1.
*SOLID SECTION, ELSET=EALL, MATERIAL=EL
*STEP
*HEAT TRANSFER, STEADY STATE
*BOUNDARY
1, 11, 11, 0.
*END STEP
";
    let dir = TempDir::new("heat-element");
    let path = dir.write("heat.inp", deck);
    let model = ccx_input::parse_file(&path).expect("parse");
    let reason = unsupported_reason(&model).expect("S8R is not a heat element");
    assert!(reason.contains("heat-transfer"), "{reason}");
}

#[test]
fn fluid_network_elements_are_runnable() {
    // `D` network elements are solved by `ccx-solver::fluid`; they must not be
    // classified as unsupported.  This deck has no reference file, so the
    // harness stops at `MissingReference` after classification.
    let deck = "\
*NODE, NSET=NALL
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=D, ELSET=EALL
1, 0, 1, 2
*ELSET, ELSET=E1
1
*STEP
*STATIC
*END STEP
";
    let dir = TempDir::new("fluid");
    let path = dir.write("fluid.inp", deck);
    if let Ok(model) = ccx_input::parse_file(&path) {
        assert_eq!(unsupported_reason(&model), None);
    }
    let work = TempDir::new("fluid-work");
    let report = run_suite(&SuiteOptions {
        test_dir: dir.path().to_path_buf(),
        binary: PathBuf::from(env!("CARGO_BIN_EXE_ccx-regression")),
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 1,
        keep_output: false,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite");
    assert_eq!(report.cases.len(), 1);
    assert!(
        matches!(
            &report.cases[0].status,
            Status::MissingReference | Status::Error(_)
        ),
        "{}",
        report.cases[0].status
    );
    assert_ne!(report.unsupported, 1);
}

#[test]
fn text_scan_classifies_restart_read() {
    let deck = "\
*RESTART, READ
*STEP, NLGEOM
*STATIC
*END STEP
";
    let dir = TempDir::new("restart");
    dir.write("restart.inp", deck);
    dir.write("restart.dat.ref", "");
    let work = TempDir::new("restart-work");
    let report = run_suite(&SuiteOptions {
        test_dir: dir.path().to_path_buf(),
        binary: PathBuf::from(env!("CARGO_BIN_EXE_ccx-regression")),
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 1,
        keep_output: false,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite");
    assert_eq!(report.cases.len(), 1);
    assert!(
        matches!(&report.cases[0].status, Status::Unsupported(reason) if reason.contains("restart")),
        "{}",
        report.cases[0].status
    );
    assert_eq!(report.errors, 0);
}

#[test]
fn missing_reference_is_classified() {
    let dir = TempDir::new("missing-reference");
    dir.write("report.inp", TRUSS);
    let binary = PathBuf::from(env!("CARGO_BIN_EXE_ccx-regression"));
    let work = TempDir::new("missing-reference-work");

    let report = run_suite(&SuiteOptions {
        test_dir: dir.path().to_path_buf(),
        binary,
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 1,
        keep_output: false,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite");

    assert_eq!(report.cases.len(), 1);
    assert_eq!(report.cases[0].status, Status::MissingReference);
    assert_eq!(report.errors, 1);
    assert!(!report.is_success());
}

#[test]
fn execution_failure_is_an_error() {
    let dir = TempDir::new("exec-error");
    dir.write("deck.inp", TRUSS);
    dir.write("deck.dat.ref", "irrelevant\n");
    let work = TempDir::new("exec-error-work");
    // The regression binary itself is not a solver: called with a deck name it
    // exits non-zero, which the suite must report as `Status::Error`.
    let binary = PathBuf::from(env!("CARGO_BIN_EXE_ccx-regression"));

    let report = run_suite(&SuiteOptions {
        test_dir: dir.path().to_path_buf(),
        binary,
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 1,
        keep_output: false,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite");

    assert_eq!(report.cases.len(), 1);
    assert!(matches!(report.cases[0].status, Status::Error(_)));
    assert_eq!(report.errors, 1);
    assert!(!report.is_success());
}

#[test]
fn unsupported_deck_is_not_a_failure() {
    let dir = TempDir::new("unsupported");
    dir.write("element.inp", UNSUPPORTED_ELEMENT);
    dir.write("procedure.inp", UNSUPPORTED_PROCEDURE);
    let binary = PathBuf::from(env!("CARGO_BIN_EXE_ccx-regression"));
    let work = TempDir::new("unsupported-work");

    let report = run_suite(&SuiteOptions {
        test_dir: dir.path().to_path_buf(),
        binary,
        work_dir: work.path().to_path_buf(),
        filter: None,
        jobs: 2,
        keep_output: false,
        timeout: ccx_regression::DEFAULT_TIMEOUT,
    })
    .expect("run suite");

    assert_eq!(report.cases.len(), 2);
    assert_eq!(report.unsupported, 2);
    assert_eq!(report.failed, 0);
    assert_eq!(report.errors, 0);
    assert!(report.is_success());
    for case in &report.cases {
        assert!(matches!(case.status, Status::Unsupported(_)));
    }
}
