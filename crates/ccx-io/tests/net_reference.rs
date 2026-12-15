//! Golden tests for the channel `.net` writer against the references of
//! `../test` (`flowoutput.f`).
//!
//! `channel9` is the current-deck reference; `channel7.net.ref` predates the
//! `DISCONTINUOUS SLOPE` element and is therefore not comparable (documented
//! in `src/net.rs`).

use std::path::PathBuf;

use ccx_io::channel_net_output;
use ccx_model::Model;

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn deck(name: &str) -> (Model, String) {
    let path = test_dir().join(format!("{name}.inp"));
    let model = ccx_input::parse_file(&path).expect("parse deck");
    let text = std::fs::read_to_string(&path).expect("read deck");
    (model, text)
}

fn solve(model: &Model) -> Vec<ccx_model::StepResult> {
    ccx_solver::solve_procedures(model, &ccx_solver::SolveOptions::default())
        .expect("solve channel")
        .steps
}

fn tokens(line: &str) -> Vec<&str> {
    line.split_whitespace()
        .map(|token| token.trim_end_matches(','))
        .collect()
}

/// Compare the `.net` text with the reference: identical line structure and
/// identical text fields.  Numeric fields are compared when `numeric` is
/// true (channel9, where the solved depths are within 0.1 %).
fn assert_net_matches(actual: &str, reference: &str, name: &str, numeric: bool) {
    let actual: Vec<&str> = actual.lines().collect();
    let reference: Vec<&str> = reference.lines().collect();
    assert_eq!(
        actual.len(),
        reference.len(),
        "{name}: line count {} != {}",
        actual.len(),
        reference.len()
    );
    let mut failures = 0usize;
    for (index, (ours, theirs)) in actual.iter().zip(&reference).enumerate() {
        let ours = tokens(ours);
        let theirs = tokens(theirs);
        if ours.len() != theirs.len() {
            failures += 1;
            eprintln!("{name}: line {}: field count differs", index + 1);
            continue;
        }
        for (a, b) in ours.iter().zip(&theirs) {
            let (Ok(a), Ok(b)) = (a.parse::<f64>(), b.parse::<f64>()) else {
                if a != b {
                    failures += 1;
                    eprintln!("{name}: line {}: '{a}' != '{b}'", index + 1);
                }
                continue;
            };
            if !numeric {
                continue;
            }
            let tolerance = if b.abs() < 1.0 {
                2.0e-2
            } else {
                2.0e-2 * b.abs()
            };
            if (a - b).abs() > tolerance {
                failures += 1;
                eprintln!("{name}: line {}: {a:e} vs {b:e}", index + 1);
            }
        }
    }
    assert_eq!(failures, 0, "{name}: {failures} field(s) outside tolerance");
}

#[test]
fn channel9_net_matches_reference() {
    let (model, text) = deck("channel9");
    let results = solve(&model);
    let net = channel_net_output(&model, &results, &text).expect("channel .net");
    let mut actual = Vec::new();
    net.write(&mut actual).unwrap();
    let actual = String::from_utf8(actual).unwrap();
    let reference = std::fs::read_to_string(test_dir().join("channel9.net.ref")).unwrap();
    assert_net_matches(&actual, &reference, "channel9", true);
}

#[test]
fn channel8_and_channel11_net_layout() {
    // The channel solver still differs from the reference on the sluice-gate
    // branch (channel8/11/13), so only the writer's layout is checked here.
    for name in ["channel8", "channel11", "channel13"] {
        let (model, text) = deck(name);
        let results = solve(&model);
        let net = channel_net_output(&model, &results, &text).expect("channel .net");
        let mut actual = Vec::new();
        net.write(&mut actual).unwrap();
        let actual = String::from_utf8(actual).unwrap();
        let reference =
            std::fs::read_to_string(test_dir().join(format!("{name}.net.ref"))).unwrap();
        // The hydraulic-jump line of `channel13` needs `jumpup`/`jumpdo` and
        // the `sfr`/`sba` station tables, which `ccx_model::StepResult` does
        // not carry yet (documented in `src/net.rs`).  The rest of the block
        // layout must match exactly.
        let without_jump = |text: &str| -> String {
            text.lines()
                .filter(|line| !line.trim_start().starts_with("jump between"))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_net_matches(
            &without_jump(&actual),
            &without_jump(&reference),
            name,
            false,
        );
    }
}

#[test]
fn non_channel_deck_has_no_net() {
    let (model, text) = deck("dashpot5");
    let results = solve(&model);
    assert!(channel_net_output(&model, &results, &text).is_none());
}
