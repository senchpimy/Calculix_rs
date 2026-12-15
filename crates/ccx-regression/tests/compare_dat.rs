//! Synthetic tests of the `datcheck.pl` transcription.

use ccx_regression::compare_dat;

const HEADER: &str = "\
                        S T E P       1

                                INCREMENT     1

 stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  0.1000000E+01

";

fn dat(rows: &str) -> String {
    format!("{HEADER}{rows}")
}

#[test]
fn identical_files_pass() {
    let text = dat(
        "         1   1  1.000000E+00  0.000000E+00\n         1   2  2.000000E+00  0.000000E+00\n",
    );
    assert_eq!(compare_dat(&text, &text), Ok(()));
}

#[test]
fn value_within_tolerance_passes() {
    // 1.001 differs from 1.0 by exactly 0.1 % of the block maximum (2.0) is
    // 0.05 %, still below the 0.1 % threshold.
    let reference = dat(
        "         1   1  1.000000E+00  0.000000E+00\n         1   2  2.000000E+00  0.000000E+00\n",
    );
    let actual = dat(
        "         1   1  1.001000E+00  0.000000E+00\n         1   2  2.000000E+00  0.000000E+00\n",
    );
    assert_eq!(compare_dat(&actual, &reference), Ok(()));
}

#[test]
fn value_outside_tolerance_fails() {
    let reference = dat(
        "         1   1  1.000000E+00  0.000000E+00\n         1   2  2.000000E+00  0.000000E+00\n",
    );
    // Difference 0.01 with block maximum 2.0 => relative error 0.005.
    let actual = dat(
        "         1   1  1.010000E+00  0.000000E+00\n         1   2  2.000000E+00  0.000000E+00\n",
    );
    let deviations = compare_dat(&actual, &reference).expect_err("must fail");
    assert_eq!(deviations.len(), 1);
    let deviation = &deviations[0];
    assert_eq!(deviation.line, 7);
    assert_eq!(deviation.ours, 1.01);
    assert_eq!(deviation.reference, 1.0);
    assert!((deviation.relative - 0.005).abs() < 1e-12);
    assert!(deviation.block.contains("stresses"));
}

#[test]
fn size_mismatch_is_reported() {
    let reference = dat("         1   1  1.000000E+00  0.000000E+00\n");
    let actual = dat("");
    let deviations = compare_dat(&actual, &reference).expect_err("must fail");
    assert_eq!(deviations.len(), 1);
    assert_eq!(deviations[0].block, "size");
    assert_eq!(deviations[0].ours, 6.0);
    assert_eq!(deviations[0].reference, 7.0);
}

#[test]
fn nan_is_rejected() {
    let reference = dat("         1   1  1.000000E+00  0.000000E+00\n");
    let actual = dat("         1   1         NaN  0.000000E+00\n");
    let deviations = compare_dat(&actual, &reference).expect_err("must fail");
    assert_eq!(deviations.len(), 1);
    assert_eq!(deviations[0].block, "NaN");
    assert_eq!(deviations[0].line, 7);
    assert!(deviations[0].ours.is_nan());
}

#[test]
fn zero_max_block_never_fails() {
    // No field contains a decimal point, so the reference maximum is zero and
    // `datcheck.pl` reports `error2 = 0` regardless of the values.
    let reference = " 1 2 3\n";
    let actual = " 1 2 4\n";
    assert_eq!(compare_dat(actual, reference), Ok(()));
}

#[test]
fn participation_factors_are_ignored() {
    let reference = "\
P A R T I C I P A T I O N   F A C T O R S
    1  1.000000E+00
";
    let actual = "\
P A R T I C I P A T I O N   F A C T O R S
    1  9.000000E+00
";
    assert_eq!(compare_dat(actual, reference), Ok(()));
}

#[test]
fn frequency_participation_factors_are_compared() {
    // `datcheck.pl` sets `$participation` for the generic
    // `P A R T I C I P A T I O N   F A C T O R S` header, but deliberately
    // not for the `... F O R   F R E Q U E N C Y` variant (the first, empty
    // branch shadows the generic pattern).  These blocks are therefore
    // compared.
    let reference = "\
P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y    0.5000000000000E+01

    1  1.000000E+00
";
    let actual = "\
P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y    0.5000000000000E+01

    1  5.000000E+00
";
    assert!(compare_dat(actual, reference).is_err());
}

#[test]
fn first_token_of_unindented_lines_is_skipped() {
    // `datcheck.pl` splits with `split /\s+/`; for a line that does not start
    // with whitespace the first field is the first token and the loop starts
    // at index 1, so the first token is never compared.
    let reference = "1.0 2.0\n";
    let actual = "9.0 2.0\n";
    assert_eq!(compare_dat(actual, reference), Ok(()));
}

#[test]
fn real_reference_is_parsed() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test/truss.dat.ref");
    let Ok(reference) = std::fs::read_to_string(&path) else {
        eprintln!(
            "skipping real_reference_is_parsed: {} not found",
            path.display()
        );
        return;
    };
    assert_eq!(compare_dat(&reference, &reference), Ok(()));

    // Perturb the first stress value of the first data row.
    let mut lines: Vec<String> = reference.lines().map(str::to_string).collect();
    let index = lines
        .iter()
        .position(|line| line.contains("5.656854E+00"))
        .expect("data row");
    lines[index] = lines[index].replacen("5.656854E+00", "5.800000E+00", 1);
    let actual = lines.join("\n") + "\n";
    let deviations = compare_dat(&actual, &reference).expect_err("perturbed value must fail");
    assert_eq!(deviations[0].line, index + 1);
    assert!(
        deviations[0].block.contains("stresses"),
        "{:?}",
        deviations[0]
    );
    assert!(deviations[0].relative > 1e-3);
}
