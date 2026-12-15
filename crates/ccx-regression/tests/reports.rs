//! Markdown and JSON report snapshots.

mod common;

use ccx_regression::{CaseReport, Deviation, Status, SuiteReport, write_json, write_report};
use common::TempDir;

fn sample_report() -> SuiteReport {
    SuiteReport::from_cases(vec![
        CaseReport {
            name: "b".to_string(),
            status: Status::Fail,
            deviations: vec![Deviation {
                block: " stresses".to_string(),
                line: 7,
                ours: 1.01,
                reference: 1.0,
                relative: 0.005,
            }],
            duration_ms: 5,
        },
        CaseReport {
            name: "a".to_string(),
            status: Status::Pass,
            deviations: Vec::new(),
            duration_ms: 3,
        },
        CaseReport {
            name: "c".to_string(),
            status: Status::Unsupported("element type C3D8T".to_string()),
            deviations: Vec::new(),
            duration_ms: 1,
        },
        CaseReport {
            name: "d".to_string(),
            status: Status::MissingReference,
            deviations: Vec::new(),
            duration_ms: 2,
        },
    ])
}

const EXPECTED_MARKDOWN: &str = "\
# CalculiX regression report

| metric | count |
|--------|------:|
| cases | 4 |
| passed | 1 |
| failed | 1 |
| unsupported | 1 |
| errors | 1 |

| case | status | deviations |
|------|--------|-----------:|
| a | pass | 0 |
| b | fail | 1 |
| c | unsupported: element type C3D8T | 0 |
| d | missing reference | 0 |

## Details

### b

fail
- block ` stresses`, line 7: ours = 1.01e0, reference = 1e0, relative error = 0.500000 %

### d

missing reference
";

#[test]
fn markdown_snapshot_is_deterministic() {
    let dir = TempDir::new("markdown");
    let first = dir.write("first.md", "");
    let second = dir.write("second.md", "");
    let report = sample_report();
    write_report(&report, &first).expect("write report");
    write_report(&report, &second).expect("write report");

    let text = std::fs::read_to_string(&first).expect("read report");
    assert_eq!(text, EXPECTED_MARKDOWN);
    assert_eq!(text, std::fs::read_to_string(&second).expect("read report"));
}

#[test]
fn json_snapshot_is_deterministic() {
    let dir = TempDir::new("json");
    let first = dir.write("first.json", "");
    let second = dir.write("second.json", "");
    let report = sample_report();
    write_json(&report, &first).expect("write json");
    write_json(&report, &second).expect("write json");

    let text = std::fs::read_to_string(&first).expect("read json");
    let expected = r#"{
  "passed": 1,
  "failed": 1,
  "unsupported": 1,
  "errors": 1,
  "cases": [
    {
      "name": "a",
      "status": "pass",
      "detail": null,
      "deviations": [
      ]
    },
    {
      "name": "b",
      "status": "fail",
      "detail": null,
      "deviations": [
        {
          "block": " stresses",
          "line": 7,
          "ours": 1.01,
          "reference": 1,
          "relative": 0.005
        }
      ]
    },
    {
      "name": "c",
      "status": "unsupported",
      "detail": "element type C3D8T",
      "deviations": [
      ]
    },
    {
      "name": "d",
      "status": "missing_reference",
      "detail": null,
      "deviations": [
      ]
    }
  ]
}
"#;
    assert_eq!(text, expected);
    assert_eq!(text, std::fs::read_to_string(&second).expect("read json"));
}

#[test]
fn durations_do_not_affect_the_report() {
    let dir = TempDir::new("determinism");
    let mut first = sample_report();
    let mut second = sample_report();
    for (case, duration) in second.cases.iter_mut().zip([900u128, 800, 700, 600]) {
        case.duration_ms = duration;
    }
    for case in &mut first.cases {
        case.duration_ms = 1;
    }
    let first_md = dir.write("first.md", "");
    let second_md = dir.write("second.md", "");
    write_report(&first, &first_md).expect("write report");
    write_report(&second, &second_md).expect("write report");
    assert_eq!(
        std::fs::read_to_string(&first_md).expect("read"),
        std::fs::read_to_string(&second_md).expect("read")
    );
    let first_json = dir.write("first.json", "");
    let second_json = dir.write("second.json", "");
    write_json(&first, &first_json).expect("write json");
    write_json(&second, &second_json).expect("write json");
    assert_eq!(
        std::fs::read_to_string(&first_json).expect("read"),
        std::fs::read_to_string(&second_json).expect("read")
    );
}

#[test]
fn json_escapes_strings() {
    let dir = TempDir::new("json-escape");
    let path = dir.write("report.json", "");
    let report = SuiteReport::from_cases(vec![CaseReport {
        name: "quote\"back\\slash".to_string(),
        status: Status::Unsupported("line\nbreak".to_string()),
        deviations: Vec::new(),
        duration_ms: 0,
    }]);
    write_json(&report, &path).expect("write json");
    let text = std::fs::read_to_string(&path).expect("read json");
    assert!(text.contains(r#""name": "quote\"back\\slash""#), "{text}");
    assert!(text.contains(r#""detail": "line\nbreak""#), "{text}");
}
