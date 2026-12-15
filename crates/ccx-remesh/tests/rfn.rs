//! Tests of the `.rfn.inp` writer.

mod common;

use ccx_model::Model;
use ccx_remesh::{ElementError, ErrorEstimate, write_rfn_mesh};
use common::*;
use std::io;
use std::path::{Path, PathBuf};

fn estimate(model: &Model, relative: &[f64]) -> ErrorEstimate {
    assert_eq!(relative.len(), model.elements.len());
    ErrorEstimate {
        elements: relative
            .iter()
            .enumerate()
            .map(|(element, &relative)| ElementError {
                element,
                absolute: relative,
                relative,
            })
            .collect(),
        global: 0.0,
        relative_global: 0.0,
    }
}

fn temp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "ccx-remesh-test-{}-{name}.rfn.inp",
        std::process::id()
    ))
}

/// Structural validation shared by our output and the CalculiX reference file.
fn assert_rfn_structure(text: &str) {
    let lines: Vec<&str> = text.lines().collect();
    assert!(!lines.is_empty());
    assert_eq!(lines[0], "*NODE");

    let mut index = 1;
    let mut node_lines = 0;
    while index < lines.len() && !lines[index].starts_with(" *ELEMENT") {
        let line = lines[index].as_bytes();
        assert_eq!(line.len(), 73, "node line length: {:?}", lines[index]);
        assert_eq!(line[10], b',');
        assert_eq!(line[31], b',');
        assert_eq!(line[52], b',');
        // Three e20.13 fields: <sign/blank>0.dddddddddddddE+nn
        for start in [11, 32, 53] {
            assert!(
                line[start] == b' ' || line[start] == b'-',
                "e20.13 sign at {start}"
            );
            assert_eq!(line[start + 1], b'0');
            assert_eq!(line[start + 2], b'.');
            assert_eq!(line[start + 16], b'E');
            assert!(matches!(line[start + 17], b'+' | b'-'));
            assert!(line[start + 18].is_ascii_digit());
            assert!(line[start + 19].is_ascii_digit());
        }
        node_lines += 1;
        index += 1;
    }
    assert!(node_lines > 0, "no nodes written");

    let mut element_lines = 0;
    while index < lines.len() {
        let header = lines[index];
        assert!(
            header.starts_with(" *ELEMENT,PARENT="),
            "unexpected header {header:?}"
        );
        assert!(header.contains(",TYPE=C3D"), "header {header:?}");
        index += 1;
        assert!(index < lines.len(), "missing element data line");
        let data = lines[index].as_bytes();
        assert_eq!(data.len(), 121, "element line length");
        assert_eq!(data[120], b',');
        for field in 0..11 {
            let start = 11 * field;
            assert_eq!(data[start + 10], b',');
            for &byte in &data[start..start + 10] {
                assert!(byte == b' ' || byte.is_ascii_digit());
            }
        }
        element_lines += 1;
        index += 1;
    }
    assert!(element_lines > 0, "no elements written");
}

#[test]
fn writes_a_refined_tetrahedron_in_rfn_format() {
    let model = unit_tet();
    let estimate = estimate(&model, &[0.5]);
    let path = temp_path("tet");
    write_rfn_mesh(&path, &model, &estimate, 0.1).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_rfn_structure(&text);

    assert_eq!(text.lines().next(), Some("*NODE"));
    // Ten nodes, then eight PARENT=1 C3D4 blocks.
    assert_eq!(text.matches(" *ELEMENT,PARENT=1,TYPE=C3D4").count(), 8);
    for id in 1..=10 {
        assert!(
            text.lines().any(|l| l.starts_with(&format!("{id:>10},"))),
            "node {id} missing"
        );
    }
    let _ = std::fs::remove_file(&path);
}

#[test]
fn writes_the_unrefined_mesh_when_nothing_is_marked() {
    let model = unit_hex();
    let estimate = estimate(&model, &[0.01]);
    let path = temp_path("kept");
    write_rfn_mesh(&path, &model, &estimate, 0.5).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_rfn_structure(&text);
    assert_eq!(text.matches(" *ELEMENT,PARENT=1,TYPE=C3D8").count(), 1);
    let _ = std::fs::remove_file(&path);
}

#[test]
fn fortran_numbers_are_written_like_writerefinemesh() {
    // A hexahedron with non-trivial coordinates exercises the e20.13 format.
    let model = model_from_cells(
        ccx_model::ElementType::C3D8,
        &[
            [-1.0, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [1.5, 2.0, 0.0],
            [-1.0, 2.0, 0.0],
            [-1.0, 0.0, 3.25],
            [1.5, 0.0, 3.25],
            [1.5, 2.0, 3.25],
            [-1.0, 2.0, 3.25],
        ],
        &[vec![0, 1, 2, 3, 4, 5, 6, 7]],
    );
    let estimate = estimate(&model, &[0.0]);
    let path = temp_path("format");
    write_rfn_mesh(&path, &model, &estimate, 0.5).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" 0.1500000000000E+01"));
    assert!(text.contains(" 0.3250000000000E+01"));
    assert!(text.contains(" 0.0000000000000E+00"));
    assert!(text.contains("-0.1000000000000E+01"));
    let _ = std::fs::remove_file(&path);
}

#[test]
fn reference_rfn_file_has_the_same_structure() {
    let reference = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test/circ11p.rfn.inp");
    if !reference.exists() {
        eprintln!("skipping: {} not found", reference.display());
        return;
    }
    let text = std::fs::read_to_string(&reference).unwrap();
    // The real file starts with *MODEL CHANGE records written by a different
    // routine; the mesh layout starts at *NODE, as in writerefinemesh.f.
    let start = text.find("*NODE").expect("no *NODE in reference");
    assert_rfn_structure(&text[start..]);
}

#[test]
fn io_and_refinement_errors_are_propagated() {
    let model = unit_tet();
    let estimate = estimate(&model, &[0.5]);

    let missing_dir = Path::new("/nonexistent-ccx-remesh-dir/mesh.rfn.inp");
    let error = write_rfn_mesh(missing_dir, &model, &estimate, 0.1).unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::NotFound);

    let path = temp_path("bad-target");
    let error = write_rfn_mesh(&path, &model, &estimate, 0.0).unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    assert!(!path.exists());
}
