//! Golden tests for the secondary files (`.cvg`, `.sta`, `.12d`, `.mtx`,
//! `.rfn`).
//!
//! The expected text was produced with GNU Fortran 16 from the same `FORMAT`
//! statements as the original CalculiX sources (no reference file for these
//! extensions exists in `../test`).

use std::collections::HashMap;
use std::path::PathBuf;

use ccx_io::{ConvergenceRow, StaRow, write_12d, write_cvg, write_mtx, write_rfn, write_sta};
use ccx_model::{ElementType, Model, StepResult};

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-formats-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn write_and_read(
    path: &PathBuf,
    f: impl FnOnce(&std::path::Path) -> std::io::Result<()>,
) -> String {
    f(path).unwrap();
    std::fs::read_to_string(path).unwrap()
}

// ---------------------------------------------------------------------------
// .cvg
// ---------------------------------------------------------------------------

#[test]
fn cvg_matches_reference_format() {
    let rows = [
        ConvergenceRow {
            step: 1,
            increment: 1,
            iterations: 3,
            residual: 1.0e-12,
        },
        ConvergenceRow {
            step: 1,
            increment: 2,
            iterations: 4,
            residual: 2.5e-3,
        },
    ];
    let path = temp_path("reference.cvg");
    let text = write_and_read(&path, |p| write_cvg(p, &rows));
    let expected = [
        "SUMMARY OF C0NVERGENCE INFORMATION",
        "  STEP   INC  ATT   ITER     CONT.   RESID.        CORR.       RESID.      CORR.",
        "                              EL.    FORCE         DISP        FLUX        TEMP.",
        "                              (#)     (%)           (%)         (%)         (%)",
        "     1     1     1     3        0  0.1000E-11  0.0000E+00  0.0000E+00  0.0000E+00",
        "     1     2     1     4        0  0.2500E-02  0.0000E+00  0.0000E+00  0.0000E+00",
    ]
    .join("\n")
        + "\n";
    assert_eq!(text, expected);
}

// ---------------------------------------------------------------------------
// .sta
// ---------------------------------------------------------------------------

#[test]
fn sta_matches_reference_format() {
    let rows = [
        StaRow {
            step: 1,
            increment: 1,
            time: 1.0,
            dt: 0.1,
            iterations: 3,
        },
        StaRow {
            step: 2,
            increment: 1,
            time: 3.0,
            dt: 0.5,
            iterations: 5,
        },
    ];
    let path = temp_path("reference.sta");
    let text = write_and_read(&path, |p| write_sta(p, &rows));
    let expected = [
        "SUMMARY OF JOB INFORMATION",
        "  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME          INC TIME",
        "     1          1     1     3  0.100000E+01  0.100000E+01  0.100000E+00",
        "     2          1     1     5  0.300000E+01  0.300000E+01  0.500000E+00",
    ]
    .join("\n")
        + "\n";
    assert_eq!(text, expected);
}

// ---------------------------------------------------------------------------
// .12d
// ---------------------------------------------------------------------------

#[test]
fn twelve_d_matches_reference_format() {
    let mut model = Model::new();
    for (id, x) in [
        (3, [0.0, 0.0, 0.0]),
        (4, [1.0, 0.0, 0.0]),
        (5, [1.0, 1.0, 0.0]),
        (6, [0.0, 1.0, 0.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(7, ElementType::CPS4, vec![0, 1, 2, 3])
        .unwrap();
    let path = temp_path("reference.12d");
    let text = write_and_read(&path, |p| write_12d(p, &model, &[] as &[StepResult]));
    let expected = [
        " ELEMENT            7 with label \"CPS4    \" and with nodes:",
        "          3          4          5          6",
        "  is expanded into a \"C3D8  S \" element with topology:",
        "          3          4          5          6",
        "",
        "",
    ]
    .join("\n");
    assert_eq!(text, expected);
}

#[test]
fn twelve_d_lists_every_expanded_element_type() {
    // S4 (C3D8I), S3 (C3D6) and T3D2 (C3D8I) are the other expansion
    // families exercised by the model; a solid element must not appear.
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(1, ElementType::S4, vec![0, 1, 2, 3])
        .unwrap();
    model
        .add_element(2, ElementType::CPS3, vec![0, 1, 2])
        .unwrap();
    model.add_element(3, ElementType::T3D2, vec![0, 1]).unwrap();
    model
        .add_element(4, ElementType::C3D4, vec![0, 1, 2, 3])
        .unwrap();
    let text = write_and_read(&temp_path("families.12d"), |p| {
        write_12d(p, &model, &[] as &[StepResult])
    });
    assert!(text.contains("\"C3D8I L "));
    assert!(text.contains("\"C3D6  S "));
    assert!(text.contains("\"C3D8I B "));
    assert_eq!(text.matches(" ELEMENT ").count(), 3);
    // The solid tetrahedron is not an expanded element.
    assert!(!text.contains(" ELEMENT            4 "));
}

// ---------------------------------------------------------------------------
// .mtx
// ---------------------------------------------------------------------------

#[test]
fn mtx_matches_reference_format() {
    // Row-major matrix (deliberately not symmetric, so a row/column mix-up
    // in the lower-triangle extraction would be detected):
    //   [4 7 2]
    //   [1 5 8]
    //   [3 9 6]
    let matrix = [4.0, 7.0, 2.0, 1.0, 5.0, 8.0, 3.0, 9.0, 6.0];
    let path = temp_path("reference.mtx");
    let text = write_and_read(&path, |p| write_mtx(p, &matrix, 3));
    let expected = [
        "**",
        "** GENERATION OF SUBSTRUCTURE",
        "*USER ELEMENT,NODES=          3,LINEAR",
        "** ELEMENT NODES",
        "**         1,         2,         3,",
        "         1",
        "         2,         1",
        "         3,         1",
        "*MATRIX,TYPE=STIFFNESS",
        " 0.4000000000000E+01,",
        " 0.7000000000000E+01, 0.5000000000000E+01,",
        " 0.2000000000000E+01, 0.8000000000000E+01, 0.6000000000000E+01,",
    ]
    .join("\n")
        + "\n";
    assert_eq!(text, expected);
}

#[test]
fn mtx_rejects_inconsistent_order() {
    let path = temp_path("bad.mtx");
    assert!(write_mtx(&path, &[1.0, 2.0, 3.0], 2).is_err());
    assert!(write_mtx(&path, &[], 0).is_err());
}

// ---------------------------------------------------------------------------
// .rfn
// ---------------------------------------------------------------------------

/// Build the unit tetrahedron with node ids 1..4 and one `C3D4` element.
fn unit_tet() -> Model {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(1, ElementType::C3D4, vec![0, 1, 2, 3])
        .unwrap();
    model
}

type RfnMesh = (HashMap<i32, [f64; 3]>, Vec<(i32, Vec<i32>)>);

fn parse_rfn(text: &str) -> RfnMesh {
    let mut nodes = HashMap::new();
    let mut elements: Vec<(i32, Vec<i32>)> = Vec::new();
    let mut mode = 0;
    for line in text.lines() {
        if line == "*NODE" {
            mode = 1;
            continue;
        }
        if line.starts_with(" *ELEMENT,PARENT=") {
            mode = 2;
            let parent = line
                .split("PARENT=")
                .nth(1)
                .and_then(|s| s.split(',').next())
                .unwrap()
                .parse()
                .unwrap();
            elements.push((parent, Vec::new()));
            continue;
        }
        match mode {
            1 => {
                let parts: Vec<&str> = line.split(',').collect();
                let id: i32 = parts[0].trim().parse().unwrap();
                let x = [
                    parts[1].trim().parse().unwrap(),
                    parts[2].trim().parse().unwrap(),
                    parts[3].trim().parse().unwrap(),
                ];
                nodes.insert(id, x);
            }
            2 => {
                if let Some((_, conn)) = elements.last_mut() {
                    let mut tokens: Vec<i32> = line
                        .split(',')
                        .filter_map(|part| part.trim().parse::<i32>().ok())
                        .collect();
                    if conn.is_empty() {
                        // The first chunk also carries the element id.
                        if !tokens.is_empty() {
                            tokens.remove(0);
                        }
                    }
                    conn.extend(tokens);
                }
            }
            _ => {}
        }
    }
    (nodes, elements)
}

fn tet_volume(nodes: &HashMap<i32, [f64; 3]>, conn: &[i32]) -> f64 {
    let a = nodes[&conn[0]];
    let b = nodes[&conn[1]];
    let c = nodes[&conn[2]];
    let d = nodes[&conn[3]];
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let ad = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    let cross = [
        ac[1] * ad[2] - ac[2] * ad[1],
        ac[2] * ad[0] - ac[0] * ad[2],
        ac[0] * ad[1] - ac[1] * ad[0],
    ];
    (ab[0] * cross[0] + ab[1] * cross[1] + ab[2] * cross[2]) / 6.0
}

#[test]
fn rfn_refines_a_tetrahedron_and_preserves_volume() {
    let model = unit_tet();
    let path = temp_path("refined.rfn");
    write_rfn(&path, &model, &[2.0], 1.0).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    assert!(text.starts_with("*NODE\n"));
    assert_eq!(text.matches("*ELEMENT,PARENT=1,TYPE=C3D4").count(), 8);

    let (nodes, elements) = parse_rfn(&text);
    assert_eq!(nodes.len(), 10, "six edge midpoints are added");
    assert_eq!(elements.len(), 8);
    assert_eq!(elements[0].0, 1);
    let total: f64 = elements.iter().map(|(_, c)| tet_volume(&nodes, c)).sum();
    assert!((total - 1.0 / 6.0).abs() < 1e-12, "volume lost: {total}");
    for (parent, conn) in &elements {
        assert_eq!(*parent, 1);
        assert_eq!(conn.len(), 4);
        assert!(tet_volume(&nodes, conn) > 0.0, "negative child volume");
    }
    // Midpoint of the 1-2 edge is (0.5, 0, 0).
    assert_eq!(nodes[&5], [0.5, 0.0, 0.0]);
    // Child element ids continue after the parent ids.
    assert!(text.contains("\n         2,"));
}

#[test]
fn rfn_keeps_elements_below_target() {
    let model = unit_tet();
    let path = temp_path("unrefined.rfn");
    write_rfn(&path, &model, &[0.5], 1.0).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches(" *ELEMENT,PARENT=0,TYPE=C3D4").count(), 1);
    assert_eq!(text.matches("*ELEMENT").count(), 1);
    let (nodes, elements) = parse_rfn(&text);
    assert_eq!(nodes.len(), 4);
    assert_eq!(elements.len(), 1);
    assert_eq!(elements[0].1, vec![1, 2, 3, 4]);
}

#[test]
fn rfn_passes_non_tetrahedra_through() {
    let mut model = Model::new();
    for (id, x) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [0.0, 0.0, 1.0]),
        (6, [1.0, 0.0, 1.0]),
        (7, [1.0, 1.0, 1.0]),
        (8, [0.0, 1.0, 1.0]),
    ] {
        model.add_node(id, x).unwrap();
    }
    model
        .add_element(1, ElementType::C3D8, (0..8).collect())
        .unwrap();
    let text = write_and_read(&temp_path("hex.rfn"), |p| {
        write_rfn(p, &model, &[10.0], 1.0)
    });
    assert!(text.contains(" *ELEMENT,PARENT=0,TYPE=C3D8"));
    assert!(!text.contains("C3D4"));
}

#[test]
fn rfn_rejects_wrong_error_length() {
    let model = unit_tet();
    let path = temp_path("bad.rfn");
    assert!(write_rfn(&path, &model, &[1.0, 2.0], 1.0).is_err());
}

#[test]
fn formats_are_deterministic() {
    let model = unit_tet();
    let first = temp_path("first.rfn");
    let second = temp_path("second.rfn");
    write_rfn(&first, &model, &[2.0], 1.0).unwrap();
    write_rfn(&second, &model, &[2.0], 1.0).unwrap();
    assert_eq!(
        std::fs::read(&first).unwrap(),
        std::fs::read(&second).unwrap()
    );

    let rows = [ConvergenceRow {
        step: 1,
        increment: 1,
        iterations: 2,
        residual: 1.0,
    }];
    let a = temp_path("a.cvg");
    let b = temp_path("b.cvg");
    write_cvg(&a, &rows).unwrap();
    write_cvg(&b, &rows).unwrap();
    assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());

    let sta = [StaRow {
        step: 1,
        increment: 1,
        time: 1.0,
        dt: 0.25,
        iterations: 2,
    }];
    let a = temp_path("a.sta");
    let b = temp_path("b.sta");
    write_sta(&a, &sta).unwrap();
    write_sta(&b, &sta).unwrap();
    assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());

    let matrix = [2.0, 1.0, 1.0, 3.0];
    let a = temp_path("a.mtx");
    let b = temp_path("b.mtx");
    write_mtx(&a, &matrix, 2).unwrap();
    write_mtx(&b, &matrix, 2).unwrap();
    assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());

    let a = temp_path("a.12d");
    let b = temp_path("b.12d");
    write_12d(&a, &model, &[]).unwrap();
    write_12d(&b, &model, &[]).unwrap();
    assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());
}
