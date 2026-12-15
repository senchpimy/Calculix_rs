//! Synthetic tests of the `frdcheck.pl` transcription.

use ccx_regression::compare_frd;

const HEADER: &str = "\
    1C
    1UUSER
 -4  DISP        4    1
 -5  D1          1    2    1    0
";

fn frd(rows: &str) -> String {
    format!("{HEADER}{rows} -3\n 9999\n")
}

#[test]
fn identical_files_pass() {
    let text = frd(" -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n");
    assert_eq!(compare_frd(&text, &text), Ok(()));
}

#[test]
fn value_outside_tolerance_fails() {
    let reference = frd(" -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n");
    let actual = frd(" -1         1 1.01000E+00 2.00000E+00 3.00000E+00\n");
    let deviations = compare_frd(&actual, &reference).expect_err("must fail");
    assert_eq!(deviations.len(), 1);
    let deviation = &deviations[0];
    assert_eq!(deviation.block, "DISP");
    assert_eq!(deviation.line, 5);
    assert_eq!(deviation.ours, 1.01);
    assert_eq!(deviation.reference, 1.0);
    assert!((deviation.relative - 0.01 / 3.0).abs() < 1e-12);
}

#[test]
fn changes_before_a_component_header_are_ignored() {
    let reference = frd(" -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n");
    let actual = frd(" -1         1 8.00000E+00 9.00000E+00 9.00000E+00\n");
    // The `-1` line is active here, so this must fail...
    assert!(compare_frd(&actual, &reference).is_err());

    // ...but a change in the coordinate block (before the first `-5`) is not
    // compared.
    let reference = "    1C\n -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n -3\n";
    let actual = "    1C\n -1         1 9.00000E+00 2.00000E+00 3.00000E+00\n -3\n";
    assert_eq!(compare_frd(actual, reference), Ok(()));
}

#[test]
fn size_mismatch_is_reported() {
    let reference = frd(" -1         1 1.00000E+00 2.00000E+00 3.00000E+00\n");
    let actual = format!("{HEADER} -3\n");
    let deviations = compare_frd(&actual, &reference).expect_err("must fail");
    assert_eq!(deviations.len(), 1);
    assert_eq!(deviations[0].block, "size");
}

#[test]
fn component_with_zero_max_never_fails() {
    // No field of the block contains a decimal point => maximum zero.
    let reference = " -4  DISP        4    1\n -5  D1          1    2    1    0\n -1         1 1E+00 2E+00\n -3\n";
    let actual = " -4  DISP        4    1\n -5  D1          1    2    1    0\n -1         1 9E+00 9E+00\n -3\n";
    assert_eq!(compare_frd(actual, reference), Ok(()));
}

#[test]
fn real_reference_is_parsed() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test/truss.frd.ref");
    let Ok(reference) = std::fs::read_to_string(&path) else {
        eprintln!(
            "skipping real_reference_is_parsed: {} not found",
            path.display()
        );
        return;
    };
    assert_eq!(compare_frd(&reference, &reference), Ok(()));

    // Perturb the first displacement value (12-character field, so the fixed
    // column layout is preserved).
    let mut lines: Vec<String> = reference.lines().map(str::to_string).collect();
    let index = lines
        .iter()
        .position(|line| line.contains("-1.30000E-07"))
        .expect("displacement row");
    lines[index] = lines[index].replacen("-1.30000E-07", "-1.00000E-06", 1);
    let actual = lines.join("\n") + "\n";
    let deviations = compare_frd(&actual, &reference).expect_err("perturbed value must fail");
    assert_eq!(deviations[0].line, index + 1);
    assert_eq!(deviations[0].block, "DISP");
    assert!(deviations[0].relative > 1e-3);
}
