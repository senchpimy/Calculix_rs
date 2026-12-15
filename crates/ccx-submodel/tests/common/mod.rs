//! Helpers shared by the integration tests.
//!
//! `#![allow(dead_code)]`: every integration test binary compiles this module
//! separately and does not use every helper.
#![allow(dead_code)]

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use ccx_model::{ElementType, Model};

/// Path of a reference deck/result inside `../test` (read-only).
pub fn reference_path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .join(name)
}

/// Unique path in the system temporary directory.
pub fn temp_path(name: &str) -> PathBuf {
    static COUNTER: AtomicUsize = AtomicUsize::new(0);
    let n = COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("ccx-submodel-{}-{}-{name}", std::process::id(), n))
}

pub fn assert_close(actual: f64, expected: f64, eps: f64) {
    assert!(
        (actual - expected).abs() <= eps,
        "expected {expected:.17e}, got {actual:.17e} (|diff| = {:.3e} > {eps:.1e})",
        (actual - expected).abs()
    );
}

pub fn assert_vec_close(actual: [f64; 3], expected: [f64; 3], eps: f64) {
    for k in 0..3 {
        assert_close(actual[k], expected[k], eps);
    }
}

/// Build a model from `(id, coordinates)` and one element with 0-based
/// connectivity.
pub fn build_model(
    nodes: &[(i32, [f64; 3])],
    element: ElementType,
    connectivity: &[usize],
) -> Model {
    let mut model = Model::new();
    for (id, coords) in nodes {
        model.add_node(*id, *coords).expect("valid node id");
    }
    model
        .add_element(1, element, connectivity.to_vec())
        .expect("valid element");
    model
}

/// Format a value like the Fortran `E12.5` fields of the FRD writer
/// (`1.00000E+00`, including the sign and the two exponent digits).
pub fn fortran_e(value: f64) -> String {
    let text = format!("{value:.5E}");
    let (mantissa, exponent) = text.split_once('E').expect("E notation");
    let exponent: i32 = exponent.parse().expect("integer exponent");
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{mantissa}E{sign}{:02}", exponent.abs())
}

/// A `1PSTEP` directory line with the global step in columns 49-60.
pub fn pstep_line(step: i64) -> String {
    let mut line = vec![b' '; 70];
    line[..10].copy_from_slice(b"    1PSTEP");
    write_field(&mut line, 24, 36, &format!("{step}"));
    write_field(&mut line, 36, 48, "1");
    write_ascii(&mut line, 48, 60, &format!("{step}"));
    format!("{}\n", String::from_utf8(line).unwrap())
}

/// A `100C` dataset header with time, record count and step in the columns
/// used by `../src/frdheader.c`.
pub fn dataset_header(time: f64, count: usize, step: usize) -> String {
    let mut line = vec![b' '; 76];
    line[..10].copy_from_slice(b"  100CL  1");
    write_ascii(&mut line, 12, 24, &format!("{time:12.5}"));
    write_ascii(&mut line, 24, 36, &format!("{count}"));
    write_ascii(&mut line, 58, 63, &format!("{step}"));
    line[74] = b'1';
    format!("{}\n", String::from_utf8(line).unwrap())
}

fn write_field(line: &mut [u8], start: usize, end: usize, text: &str) {
    let bytes = text.as_bytes();
    let width = end - start;
    let begin = end - bytes.len().min(width);
    line[start..begin].fill(b' ');
    let take = bytes.len().min(width);
    line[end - take..end].copy_from_slice(&bytes[bytes.len() - take..]);
}

fn write_ascii(line: &mut [u8], start: usize, end: usize, text: &str) {
    let bytes = text.as_bytes();
    let take = bytes.len().min(end - start);
    line[start..start + take].copy_from_slice(&bytes[..take]);
    line[start + take..end].fill(b' ');
}

/// One nodal dataset written by [`frd_text`].
pub struct Dataset {
    pub step: usize,
    pub name: &'static str,
    pub time: f64,
    pub records: Vec<(i32, Vec<f64>)>,
}

/// Render a minimal ASCII FRD file with the given node block and datasets.
pub fn frd_text(nodes: &[(i32, [f64; 3])], datasets: &[Dataset]) -> String {
    let mut out = String::from("    1C\n");
    out.push_str("    2C\n");
    for (id, c) in nodes {
        out.push_str(&format!(
            " -1{id:10}{:>12}{:>12}{:>12}\n",
            fortran_e(c[0]),
            fortran_e(c[1]),
            fortran_e(c[2])
        ));
    }
    out.push_str(" -3\n");
    out.push_str("    3C\n -1         1    1    0    1\n");
    out.push_str(" -2         1         2         3         4\n -3\n");

    for dataset in datasets {
        out.push_str(&pstep_line(dataset.step as i64));
        out.push_str(&dataset_header(
            dataset.time,
            dataset.records.len(),
            dataset.step,
        ));
        out.push_str(&format!(
            " -4  {:<8}{:5}{:5}\n",
            dataset.name,
            if dataset.name == "DISP" { 3 } else { 1 },
            1
        ));
        for (id, values) in &dataset.records {
            out.push_str(&format!(" -1{id:10}"));
            for value in values {
                out.push_str(&format!("{:>12}", fortran_e(*value)));
            }
            out.push('\n');
        }
        out.push_str(" -3\n");
    }
    out.push_str(" 9999\n");
    out
}
