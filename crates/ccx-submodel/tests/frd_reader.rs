//! FRD reader tests against the CalculiX reference files and synthetic decks.

mod common;

use std::fs;
use std::path::Path;

use ccx_submodel::{FrdField, SubmodelError, read_frd_field};

use common::{Dataset, assert_close, frd_text, reference_path, temp_path};

#[test]
fn oneel_reference_displacements_are_read_exactly() {
    let field = read_frd_field(&reference_path("oneel.frd.ref"), 1).expect("oneel step 1");
    assert_eq!(field.step, 1);
    assert_close(field.time, 1.0, 0.0);
    assert_eq!(field.displacements.len(), 8);
    assert!(field.temperatures.is_empty());
    assert!(field.has_displacements());
    assert!(!field.has_temperatures());

    let expected = [
        (1, [0.0, 0.0, 0.0]),
        (2, [-1.85714e-06, 0.0, 0.0]),
        (3, [-1.85714e-06, 4.33333e-06, 0.0]),
        (4, [8.47033e-22, 4.33333e-06, 0.0]),
        (5, [-9.28571e-07, 0.0, 0.0]),
        (6, [-1.85714e-06, 2.16667e-06, 0.0]),
        (7, [-9.28571e-07, 4.33333e-06, 0.0]),
        (8, [1.05879e-22, 2.16667e-06, 0.0]),
    ];
    for (id, values) in expected {
        let actual = field.displacements.get(&id).expect("node present");
        for k in 0..3 {
            assert_close(actual[k], values[k], 1e-18);
        }
    }

    // The FRD file has a second node id order in the element block; node ids
    // must not be renumbered.
    assert!(field.displacements.contains_key(&8));
    assert!(!field.displacements.contains_key(&9));
}

#[test]
fn truss_reference_is_parsed() {
    let field = read_frd_field(&reference_path("truss.frd.ref"), 1).expect("truss step 1");
    assert_eq!(field.displacements.len(), 16);
    assert_eq!(field.step, 1);

    let node13 = field.displacements.get(&13).expect("node 13");
    assert_close(node13[0], 1.11837e-05, 1e-18);
    assert_close(node13[1], 4.24264e-08, 1e-18);
    assert_close(node13[2], -7.0e-08, 1e-18);

    let node4 = field.displacements.get(&4).expect("node 4");
    assert_close(node4[0], -1.3e-07, 1e-18);
    assert_close(node4[2], -7.0e-08, 1e-18);
}

#[test]
fn step_zero_selects_the_last_dataset_and_unknown_steps_fail() {
    let path = reference_path("oneel.frd.ref");
    let last = read_frd_field(&path, 0).expect("step 0 = last step with results");
    assert_eq!(last.step, 1);
    assert_eq!(last.displacements.len(), 8);

    // oneel writes DISP, STRESS and FORC as frames 1..3 of the same global
    // step 1 (the first field of `1PSTEP` is the frame counter, the third is
    // the global step), so there is no step 2 or 3 in the file.
    for step in [2, 3, 99] {
        match read_frd_field(&path, step) {
            Err(SubmodelError::StepNotFound { step: reported }) => assert_eq!(reported, step),
            other => panic!("step {step}: expected StepNotFound, got {other:?}"),
        }
    }
}

#[test]
fn unsorted_nodes_and_multiple_steps_are_resolved_by_pstep() {
    let nodes = [
        (3, [3.0, 0.0, 0.0]),
        (1, [1.0, 0.0, 0.0]),
        (2, [2.0, 0.0, 0.0]),
    ];
    let text = frd_text(
        &nodes,
        &[
            Dataset {
                step: 1,
                name: "DISP",
                time: 0.5,
                records: vec![
                    (3, vec![3.0, 30.0, 300.0]),
                    (1, vec![1.0, 10.0, 100.0]),
                    (2, vec![2.0, 20.0, 200.0]),
                ],
            },
            Dataset {
                step: 1,
                name: "NDTEMP",
                time: 0.5,
                records: vec![(2, vec![22.5]), (3, vec![33.5]), (1, vec![11.5])],
            },
            Dataset {
                step: 2,
                name: "DISP",
                time: 1.0,
                records: vec![
                    (2, vec![-2.0, -20.0, -200.0]),
                    (1, vec![-1.0, -10.0, -100.0]),
                ],
            },
        ],
    );
    let path = temp_path("unsorted.frd");
    fs::write(&path, &text).unwrap();

    let step1 = read_frd_field(&path, 1).unwrap();
    assert_eq!(step1.step, 1);
    assert_close(step1.time, 0.5, 0.0);
    assert_eq!(step1.displacements.len(), 3);
    assert_close(step1.displacements[&1][0], 1.0, 0.0);
    assert_close(step1.displacements[&3][2], 300.0, 0.0);
    assert_eq!(step1.temperatures.len(), 3);
    assert_close(step1.temperatures[&2], 22.5, 0.0);
    assert_close(step1.temperatures[&3], 33.5, 0.0);
    assert_close(step1.temperatures[&1], 11.5, 0.0);

    let step2 = read_frd_field(&path, 2).unwrap();
    assert_eq!(step2.step, 2);
    assert_close(step2.time, 1.0, 0.0);
    assert_eq!(step2.displacements.len(), 2);
    assert_close(step2.displacements[&1][1], -10.0, 0.0);
    assert!(step2.temperatures.is_empty());

    // Reading the same file twice must be deterministic.
    assert_eq!(step1, read_frd_field(&path, 1).unwrap());
    let _ = fs::remove_file(&path);
}

#[test]
fn the_last_dataset_of_a_step_wins() {
    let nodes = [(1, [0.0, 0.0, 0.0])];
    let text = frd_text(
        &nodes,
        &[
            Dataset {
                step: 1,
                name: "DISP",
                time: 0.5,
                records: vec![(1, vec![1.0, 0.0, 0.0])],
            },
            Dataset {
                step: 1,
                name: "DISP",
                time: 0.75,
                records: vec![(1, vec![7.0, 0.0, 0.0])],
            },
        ],
    );
    let path = temp_path("last-wins.frd");
    fs::write(&path, &text).unwrap();
    let field = read_frd_field(&path, 1).unwrap();
    assert_close(field.time, 0.75, 0.0);
    assert_close(field.displacements[&1][0], 7.0, 0.0);
    let _ = fs::remove_file(&path);
}

#[test]
fn truncated_and_malformed_files_are_reported() {
    let nodes = [(1, [0.0, 0.0, 0.0])];
    let good = frd_text(
        &nodes,
        &[Dataset {
            step: 1,
            name: "DISP",
            time: 1.0,
            records: vec![(1, vec![1.0, 2.0, 3.0])],
        }],
    );

    // Missing ` -3` terminator: the dataset block stays open.
    let truncated = good.replace(" -3\n 9999\n", "\n");
    let path = temp_path("truncated.frd");
    fs::write(&path, truncated).unwrap();
    assert!(matches!(
        read_frd_field(&path, 1),
        Err(SubmodelError::Truncated { .. })
    ));

    // A displacement record with only two values.
    let short = good.replace(
        " -1         1 1.00000E+00 2.00000E+00 3.00000E+00",
        " -1         1 1.00000E+00 2.00000E+00",
    );
    fs::write(&path, short).unwrap();
    assert!(matches!(
        read_frd_field(&path, 1),
        Err(SubmodelError::FrdFormat { .. })
    ));

    // A non-numeric value.
    let garbage = good.replace("3.00000E+00", "not-a-number");
    fs::write(&path, garbage).unwrap();
    assert!(matches!(
        read_frd_field(&path, 1),
        Err(SubmodelError::FrdFormat { .. })
    ));

    // Non-numeric node coordinate in the 2C block.
    let bad_node = good.replacen(" -1         1 0.00000E+00", " -1         1 oops", 1);
    fs::write(&path, bad_node).unwrap();
    assert!(matches!(
        read_frd_field(&path, 1),
        Err(SubmodelError::FrdFormat { .. })
    ));

    let _ = fs::remove_file(&path);
}

#[test]
fn missing_file_is_an_io_error() {
    let path = temp_path("does-not-exist.frd");
    match read_frd_field(&path, 1) {
        Err(SubmodelError::Io { path: reported, .. }) => assert_eq!(reported, path),
        other => panic!("expected Io error, got {other:?}"),
    }
}

#[test]
fn reference_files_are_not_modified() {
    let path = reference_path("oneel.frd.ref");
    let before = fs::metadata(&path).unwrap();
    let modified = before.modified().unwrap();
    let len = before.len();
    let _: FrdField = read_frd_field(&path, 1).unwrap();
    let after = fs::metadata(&path).unwrap();
    assert_eq!(after.len(), len);
    assert_eq!(after.modified().unwrap(), modified);
    // Sanity: the test reads from ../test via a relative path that exists.
    assert!(Path::new(&path).is_file());
}

#[test]
fn submodel_reference_temperatures_are_read() {
    let field = read_frd_field(&reference_path("submodeltwobeamtemp.frd.ref"), 1)
        .expect("temperature step");
    assert_eq!(field.temperatures.len(), 40);
    assert!(field.displacements.is_empty());
    assert_close(field.temperatures[&38], 400.0, 0.0);
    assert_close(field.temperatures[&39], 438.82, 1.0e-2);
    assert_close(field.temperatures[&369], 463.611, 1.0e-3);
}

#[test]
fn submodel_reference_with_several_frames_of_the_same_step() {
    // test/submodeltwobeam.frd.ref writes DISP and NDTEMP in two different
    // output frames (PSTEP counter 1 and 2) of the *same* global step 1.
    let field = read_frd_field(&reference_path("submodeltwobeam.frd.ref"), 1).expect("step 1");
    assert_eq!(field.step, 1);
    assert_eq!(field.displacements.len(), 40);
    assert_eq!(field.temperatures.len(), 40);
    assert_close(field.displacements[&38][0], 7.66018e-04, 1e-18);
    assert_close(field.temperatures[&38], 400.0, 0.0);
}

#[test]
fn beamf3submodel_reference_has_two_global_steps() {
    let path = reference_path("beamf3submodel.frd.ref");
    let step1 = read_frd_field(&path, 1).unwrap();
    assert_eq!(step1.step, 1);
    assert_eq!(step1.displacements.len(), 111);
    assert_close(step1.displacements[&34][0], -5.49569e-03, 1e-18);

    let step2 = read_frd_field(&path, 2).unwrap();
    assert_eq!(step2.step, 2);
    assert_eq!(step2.displacements.len(), 111);
    assert_close(step2.displacements[&36][0], 2.94886e+02, 1e-12);
    assert_close(step2.displacements[&36][2], -5.45444e+02, 1e-12);

    // `step = 0` selects the last step of the file.
    let last = read_frd_field(&path, 0).unwrap();
    assert_eq!(last.step, 2);
    assert_eq!(last.displacements, step2.displacements);
}
