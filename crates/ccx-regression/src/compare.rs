//! Numerical comparison of `.dat` and `.frd` files.
//!
//! The two functions of this module are direct transcriptions of
//! `../test/datcheck.pl` and `../test/frdcheck.pl`, including their quirks:
//!
//! * `datcheck.pl` splits a line with `split /\s+/`, which keeps one leading
//!   empty field when the line starts with whitespace and therefore skips the
//!   first token of lines that do *not* start with whitespace.  The Rust code
//!   reproduces this (`perl_fields`).
//! * the reference maximum of a `.dat` block only considers fields containing
//!   a decimal point, while the comparison itself uses the raw `$#fieldsref`
//!   field count.
//! * `frdcheck.pl` extracts 12-character fields starting at byte offset 1
//!   (0-based), and counts the number of characters in the set
//!   `[ .eE+-0-9]` to know how many fields a line holds.
//!
//! The shell driver (`../test/compare`) additionally rejects files with a
//! different number of lines and `.dat` files containing `NaN`; both checks
//! are performed here before the numerical comparison.

use crate::Deviation;

/// Relative tolerance of both scripts (`1e-3`, i.e. 0.1 % of the block
/// maximum).
pub const TOLERANCE: f64 = 1.0e-3;

/// Fields below this magnitude are ignored by `datcheck.pl`/`frdcheck.pl`.
const ZERO_FIELD: f64 = 1.0e-10;
/// Smallest block maximum used for the relative comparison.
const ZERO_MAX: f64 = 1.0e-10;
/// Lower bound of the "actual value" term of the `error2` guard.
const ZERO_VALUE: f64 = 1.0e-8;

/// Compare two `.dat` files with the exact semantics of `datcheck.pl`.
///
/// Returns `Ok(())` when all blocks agree, otherwise the list of fields whose
/// deviation relative to the maximum of their block exceeds [`TOLERANCE`].
/// A different line count or an actual file containing `NaN` is reported as a
/// single deviation with block `size` / `NaN` (the checks of
/// `../test/compare`).
pub fn compare_dat(actual: &str, reference: &str) -> Result<(), Vec<Deviation>> {
    let actual_lines: Vec<&str> = actual.lines().collect();
    let reference_lines: Vec<&str> = reference.lines().collect();

    if actual_lines.len() != reference_lines.len() {
        let ours = actual_lines.len() as f64;
        let expected = reference_lines.len() as f64;
        return Err(vec![Deviation {
            block: "size".to_string(),
            line: 0,
            ours,
            reference: expected,
            relative: if expected > 0.0 {
                (ours - expected).abs() / expected
            } else {
                f64::INFINITY
            },
        }]);
    }

    if let Some(index) = actual_lines.iter().position(|line| line.contains("NaN")) {
        return Err(vec![Deviation {
            block: "NaN".to_string(),
            line: index + 1,
            ours: f64::NAN,
            reference: 0.0,
            relative: f64::INFINITY,
        }]);
    }

    // ------------------------------------------------------------------
    // First pass: maximum of every block of the reference file.
    // ------------------------------------------------------------------
    let mut xmax: Vec<f64> = vec![0.0];
    let mut k = 0usize;
    for line in &reference_lines {
        if line.is_empty() {
            k += 1;
            if k >= xmax.len() {
                xmax.resize(k + 1, 0.0);
            }
            xmax[k] = 0.0;
            continue;
        }
        let fields = perl_fields(line);
        // `$n = $#fieldsref` and the loop runs from 1 to $n inclusive.
        let n = fields.len().saturating_sub(1);
        for field in fields.iter().take(n + 1).skip(1) {
            if field.contains('.') {
                let value = number(field).abs();
                if value > xmax[k] {
                    xmax[k] = value;
                }
            }
        }
    }
    let max_of = |block: usize| xmax.get(block).copied().unwrap_or(0.0);

    // ------------------------------------------------------------------
    // Second pass: line-by-line comparison.
    // ------------------------------------------------------------------
    let mut deviations: Vec<Deviation> = Vec::new();
    let mut k = 0usize;
    let mut participation = false;
    let mut header = String::new();

    for (index, reference_line) in reference_lines.iter().enumerate() {
        if reference_line.is_empty() {
            k += 1;
        }

        // Participation factors of a frequency analysis depend on the cyclic
        // sector and are not compared (`datcheck.pl`).
        if reference_line
            .contains("P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y")
        {
            // stays as it is
        } else if reference_line.contains("P A R T I C I P A T I O N   F A C T O R S") {
            participation = true;
        } else if reference_line.contains("T O T A L   E F F E C T I V E   M A S S") {
            participation = false;
        }

        if is_descriptive(reference_line) {
            header = normalise_header(reference_line);
        }

        let reference_fields = perl_fields(reference_line);
        let n = reference_fields.len().saturating_sub(1);

        let Some(actual_line) = actual_lines.get(index) else {
            continue;
        };
        // `/time/` on the actual line: header lines are not compared.
        if actual_line.contains("time") || participation {
            continue;
        }
        let actual_fields = perl_fields(actual_line);
        let block = max_of(k);

        for (i, reference_field) in reference_fields.iter().enumerate().take(n + 1).skip(1) {
            let reference_value = number(reference_field);
            if reference_value.abs() < ZERO_FIELD {
                continue;
            }
            let actual_value = actual_fields.get(i).copied().map_or(0.0, number);
            let error2 = if block > ZERO_MAX {
                ((reference_value - actual_value) / block).abs()
            } else {
                0.0
            };
            if error2 > TOLERANCE && (actual_value > ZERO_VALUE || block > ZERO_VALUE) {
                deviations.push(Deviation {
                    block: if header.is_empty() {
                        format!("block {k}")
                    } else {
                        header.clone()
                    },
                    line: index + 1,
                    ours: actual_value,
                    reference: reference_value,
                    relative: error2,
                });
            }
        }
    }

    if deviations.is_empty() {
        Ok(())
    } else {
        Err(deviations)
    }
}

/// Compare two `.frd` files with the exact semantics of `frdcheck.pl`.
///
/// Only the data lines following a `-5` component header and before the next
/// `-3` terminator are compared, in the fixed-width format of the FRD file.
/// The relative error is taken with respect to the maximum of the component
/// block in the reference file.
pub fn compare_frd(actual: &str, reference: &str) -> Result<(), Vec<Deviation>> {
    let actual_lines: Vec<&str> = actual.lines().collect();
    let reference_lines: Vec<&str> = reference.lines().collect();

    if actual_lines.len() != reference_lines.len() {
        let ours = actual_lines.len() as f64;
        let expected = reference_lines.len() as f64;
        return Err(vec![Deviation {
            block: "size".to_string(),
            line: 0,
            ours,
            reference: expected,
            relative: if expected > 0.0 {
                (ours - expected).abs() / expected
            } else {
                f64::INFINITY
            },
        }]);
    }

    // ------------------------------------------------------------------
    // First pass: maximum of every component block (`k` increases on each
    // `-5` line; the data lines that follow use the last `k`).
    // ------------------------------------------------------------------
    let mut xmax: Vec<f64> = vec![0.0];
    let mut k = 0usize;
    let mut active = false;
    for line in &reference_lines {
        if line.starts_with(" -5") {
            k += 1;
            if k >= xmax.len() {
                xmax.resize(k + 1, 0.0);
            }
            xmax[k] = 0.0;
            active = true;
            continue;
        }
        if line.starts_with(" -3") {
            active = false;
        }
        if active {
            let (fields, n) = frd_fields(line);
            for field in fields.iter().take(n + 1).skip(1) {
                if field.contains('.') {
                    let value = number(field).abs();
                    if value > xmax[k] {
                        xmax[k] = value;
                    }
                }
            }
        }
    }
    let max_of = |block: usize| xmax.get(block).copied().unwrap_or(0.0);

    // ------------------------------------------------------------------
    // Second pass.  `frdcheck.pl` keeps the parsed fields in package globals,
    // so stale values survive when an actual line has fewer fields than the
    // reference line; the persistent vector reproduces that.
    // ------------------------------------------------------------------
    let mut actual_values: Vec<f64> = vec![0.0];
    let mut deviations: Vec<Deviation> = Vec::new();
    let mut block_label = String::from("frd");
    let mut k = 0usize;
    let mut active = false;

    for (index, reference_line) in reference_lines.iter().enumerate() {
        if reference_line.starts_with(" -5") {
            k += 1;
            active = false;
        }
        if reference_line.starts_with(" -3") {
            active = false;
        }
        if let Some(label) = frd_block_label(reference_line) {
            block_label = label;
        }

        let mut n = 0usize;
        let mut reference_values: Vec<f64> = Vec::new();
        if active {
            let (fields, count) = frd_fields(reference_line);
            n = count;
            reference_values = fields.iter().map(|field| number(field)).collect();
        }

        // `while(<FRD>)` reads exactly one actual line per reference line.
        let Some(actual_line) = actual_lines.get(index) else {
            continue;
        };
        if active {
            let (fields, count) = frd_fields(actual_line);
            if actual_values.len() < count + 1 {
                actual_values.resize(count + 1, 0.0);
            }
            for (i, field) in fields.iter().enumerate().take(count + 1).skip(1) {
                actual_values[i] = number(field);
            }

            let block = max_of(k);
            for (i, reference_field) in reference_values.iter().enumerate().take(n + 1).skip(1) {
                let reference_value = *reference_field;
                if reference_value.abs() < ZERO_FIELD {
                    continue;
                }
                let actual_value = actual_values.get(i).copied().unwrap_or(0.0);
                let error2 = if block > ZERO_MAX {
                    ((reference_value - actual_value) / block).abs()
                } else {
                    0.0
                };
                if error2 > TOLERANCE {
                    deviations.push(Deviation {
                        block: block_label.clone(),
                        line: index + 1,
                        ours: actual_value,
                        reference: reference_value,
                        relative: error2,
                    });
                }
            }
        }

        // The line *after* a `-5` line is compared.
        if reference_line.starts_with(" -5") {
            active = true;
        }
    }

    if deviations.is_empty() {
        Ok(())
    } else {
        Err(deviations)
    }
}

// ---------------------------------------------------------------------------
// Perl / FRD parsing helpers
// ---------------------------------------------------------------------------

/// Reproduce Perl's `split /\s+/, $line` (without a limit): a leading empty
/// field is kept, trailing empty fields are dropped and a whitespace-only
/// line yields no field at all.
fn perl_fields(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return Vec::new();
    }
    let mut fields: Vec<&str> = line.split_whitespace().collect();
    if fields.is_empty() {
        return fields;
    }
    if line.chars().next().is_some_and(char::is_whitespace) {
        fields.insert(0, "");
    }
    fields
}

/// Numeric value of a field as Perl would numify it: a leading sign, digits,
/// an optional fractional part and an optional exponent; anything else (a
/// keyword, an empty string, a missing field) is zero.
fn number(field: &str) -> f64 {
    let text = field.trim_start();
    let bytes = text.as_bytes();
    let mut end = 0usize;
    if end < bytes.len() && (bytes[end] == b'+' || bytes[end] == b'-') {
        end += 1;
    }
    let mut has_digits = false;
    while end < bytes.len() && bytes[end].is_ascii_digit() {
        end += 1;
        has_digits = true;
    }
    if end < bytes.len() && bytes[end] == b'.' {
        end += 1;
        while end < bytes.len() && bytes[end].is_ascii_digit() {
            end += 1;
            has_digits = true;
        }
    }
    if has_digits && end < bytes.len() && (bytes[end] == b'e' || bytes[end] == b'E') {
        let mut exponent = end + 1;
        if exponent < bytes.len() && (bytes[exponent] == b'+' || bytes[exponent] == b'-') {
            exponent += 1;
        }
        let mut exponent_digits = false;
        while exponent < bytes.len() && bytes[exponent].is_ascii_digit() {
            exponent += 1;
            exponent_digits = true;
        }
        if exponent_digits {
            end = exponent;
        }
    }
    if !has_digits {
        return 0.0;
    }
    text[..end].parse::<f64>().unwrap_or(0.0)
}

/// A `.dat` line that describes the following block (starts with a letter
/// after the leading blanks), e.g. ` stresses (elem, ...)`.
fn is_descriptive(line: &str) -> bool {
    line.trim_start()
        .chars()
        .next()
        .is_some_and(|c| c.is_ascii_alphabetic())
}

fn normalise_header(line: &str) -> String {
    line.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Characters counted by `tr/ .eE+\-0-9//`.
fn frd_char(byte: u8) -> bool {
    matches!(byte, b' ' | b'.' | b'e' | b'E' | b'+' | b'-' | b'0'..=b'9')
}

/// Split an FRD line the way `frdcheck.pl` does: field `i` (1-based) is the
/// 12-character substring starting at offset `1 + 12*i`, and the number of
/// fields is `(count - 13) / 12` with `count` the number of characters in
/// `[ .eE+-0-9]`.
fn frd_fields(line: &str) -> (Vec<&str>, usize) {
    let bytes = line.as_bytes();
    let count = bytes.iter().filter(|byte| frd_char(**byte)).count();
    let n = if count >= 13 { (count - 13) / 12 } else { 0 };
    let mut fields = Vec::with_capacity(n + 1);
    fields.push("");
    for i in 1..=n {
        let start = 1 + 12 * i;
        if start >= bytes.len() {
            fields.push("");
            continue;
        }
        let end = (start + 12).min(bytes.len());
        fields.push(std::str::from_utf8(&bytes[start..end]).unwrap_or(""));
    }
    (fields, n)
}

/// Label of a `-4` FRD record (` -4  DISP        4    1` -> `DISP`).
fn frd_block_label(line: &str) -> Option<String> {
    if !line.starts_with(" -4") {
        return None;
    }
    line.split_whitespace().nth(1).map(str::to_string)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perl_fields_matches_perl() {
        assert_eq!(perl_fields(" 1 2"), vec!["", "1", "2"]);
        assert_eq!(perl_fields("1 2 "), vec!["1", "2"]);
        assert_eq!(perl_fields("   "), Vec::<&str>::new());
        assert_eq!(perl_fields(" a"), vec!["", "a"]);
        assert_eq!(perl_fields("1, 2"), vec!["1,", "2"]);
    }

    #[test]
    fn number_matches_perl_numification() {
        assert_eq!(number("1.5E+00"), 1.5);
        assert_eq!(number("-1.85714E-06"), -1.85714e-6);
        assert_eq!(number("keywords"), 0.0);
        assert_eq!(number("12abc"), 12.0);
        assert_eq!(number(""), 0.0);
        assert_eq!(number(".5"), 0.5);
    }

    #[test]
    fn frd_field_offsets() {
        let line = " -1         1 1.00000E+00-2.00000E+00 3.00000E+00";
        let (fields, n) = frd_fields(line);
        assert_eq!(n, 3);
        assert_eq!(number(fields[1]), 1.0);
        assert_eq!(number(fields[2]), -2.0);
        assert_eq!(number(fields[3]), 3.0);
    }

    #[test]
    fn block_label_from_minus_four_line() {
        assert_eq!(
            frd_block_label(" -4  DISP        4    1").as_deref(),
            Some("DISP")
        );
        assert_eq!(frd_block_label(" -1         1 0.0"), None);
    }
}
