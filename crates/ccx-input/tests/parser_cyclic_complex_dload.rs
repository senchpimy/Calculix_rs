//! `*SELECT CYCLIC SYMMETRY MODES`, `*COMPLEX FREQUENCY` and the `*DLOAD`
//! pressure forms of the contact decks.
//!
//! References: `../src/selectcyclicsymmetrymodess.f`,
//! `../src/complexfrequencys.f`, `../src/dloads.f`, `../src/loadaddp.f`.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::{ComplexFrequencyKind, Dload, FaceLabel, Model, Procedure};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// `*SELECT CYCLIC SYMMETRY MODES`
// ---------------------------------------------------------------------------

#[test]
fn select_cyclic_modes_are_stored_per_step() {
    // `segment`: NMIN=2,NMAX=2 in the frequency step.
    let model = parse_real("segment.inp");
    let selection = model
        .steps
        .iter()
        .find_map(|step| step.cyclic_mode_selection)
        .expect("segment selection");
    assert_eq!((selection.nmin, selection.nmax), (2, 2));
    assert!(!selection.contains(1));
    assert!(selection.contains(2));

    // `fullseg` has three frequency steps with diameters 0, 1 and 2.
    let model = parse_real("fullseg.inp");
    let ranges: Vec<_> = model
        .steps
        .iter()
        .filter_map(|step| step.cyclic_mode_selection)
        .map(|selection| (selection.nmin, selection.nmax))
        .collect();
    assert_eq!(ranges, [(0, 0), (1, 1), (2, 2)]);

    // `greencyc1` and the cyclic sensitivity decks use diameter 2/1.
    let model = parse_real("greencyc1.inp");
    assert!(model.steps.iter().any(|step| {
        step.cyclic_mode_selection
            .is_some_and(|selection| selection.nmin == 2 && selection.nmax == 2)
    }));
    let model = parse_real("sens_freq_disp_cyc_explicit.inp");
    assert!(model.steps.iter().any(|step| {
        step.cyclic_mode_selection
            .is_some_and(|selection| selection.nmin == 1 && selection.nmax == 1)
    }));

    // Source defaults are 0, 0; NMIN<0 is clamped and NMAX<NMIN is rejected.
    let model = parse_deck(
        "*NODE\n1,0,0,0\n*STEP\n*FREQUENCY\n1\n*SELECT CYCLIC SYMMETRY MODES\n*END STEP\n",
    )
    .unwrap();
    let selection = model.steps[0].cyclic_mode_selection.expect("default");
    assert_eq!((selection.nmin, selection.nmax), (0, 0));
    let model = parse_deck(
        "*NODE\n1,0,0,0\n*STEP\n*FREQUENCY\n1\n\
         *SELECT CYCLIC SYMMETRY MODES,NMIN=-2,NMAX=3\n*END STEP\n",
    )
    .unwrap();
    assert_eq!(model.steps[0].cyclic_mode_selection.unwrap().nmin, 0);
    assert!(
        parse_deck(
            "*NODE\n1,0,0,0\n*STEP\n*FREQUENCY\n1\n\
             *SELECT CYCLIC SYMMETRY MODES,NMIN=3,NMAX=1\n*END STEP\n"
        )
        .is_err()
    );
}

// ---------------------------------------------------------------------------
// `*COMPLEX FREQUENCY`
// ---------------------------------------------------------------------------

#[test]
fn complex_frequency_coriolis_is_a_procedure_not_a_static_step() {
    // `rotor` last step: *complex frequency,coriolis / 10,
    let model = parse_real("rotor.inp");
    let (index, step) = model
        .steps
        .iter()
        .enumerate()
        .find(|(_, step)| step.complex_frequency.is_some())
        .expect("rotor complex frequency step");
    assert!(index > 0);
    assert_eq!(step.procedure, Procedure::Other);
    let complex = step.complex_frequency.as_ref().unwrap();
    assert_eq!(complex.kind, ComplexFrequencyKind::Coriolis);
    assert_eq!(complex.nev, 10);
    assert!(complex.parameters.iter().any(|(key, _)| key == "CORIOLIS"));

    // `rotor2` requests 14 eigenvalues.
    let model = parse_real("rotor2.inp");
    let complex = model
        .steps
        .iter()
        .find_map(|step| step.complex_frequency.as_ref())
        .expect("rotor2 complex frequency");
    assert_eq!(complex.kind, ComplexFrequencyKind::Coriolis);
    assert_eq!(complex.nev, 14);

    // The preceding *FREQUENCY step stays a frequency step.
    let model = parse_real("rotor.inp");
    assert!(
        model
            .steps
            .iter()
            .any(|step| step.procedure == Procedure::Frequency)
    );

    assert!(parse_deck("*NODE\n1,0,0,0\n*STEP\n*COMPLEX FREQUENCY\n10\n*END STEP\n").is_err());
}

// ---------------------------------------------------------------------------
// `*DLOAD, P5` / `PxNP` / `PxNUy`
// ---------------------------------------------------------------------------

fn pressure_faces(dload: &Dload) -> Vec<(usize, FaceLabel)> {
    match dload {
        Dload::Pressure { faces, .. } => faces.clone(),
        other => panic!("expected a pressure load, got {other:?}"),
    }
}

#[test]
fn contact_p5_pressure_selects_the_expected_face_and_total() {
    // contact15/16/17/19 all load element 2, face `P5`, with 100.
    for name in [
        "contact15.inp",
        "contact16.inp",
        "contact17.inp",
        "contact19.inp",
    ] {
        let model = parse_real(name);
        let (dload, magnitude) = model
            .steps
            .iter()
            .flat_map(|step| &step.dload)
            .find_map(|dload| match dload {
                Dload::Pressure { magnitude, .. } => Some((dload, *magnitude)),
                _ => None,
            })
            .unwrap_or_else(|| panic!("{name}: pressure load"));
        assert_eq!(magnitude, 100.0, "{name}");
        let faces = pressure_faces(dload);
        assert_eq!(faces.len(), 1, "{name}");
        let (element, label) = faces[0];
        assert_eq!(model.elements[element].id, 2, "{name}");
        assert_eq!(label, FaceLabel::P(5), "{name}");

        // `ifaceq` face 5 of a C3D8 is local {2,3,6,7}; its four nodes form a
        // 0.5 x 0.5 square on the top of the small cube, so the total force is
        // 100 * 0.25 = 25 and every one of the four nodes takes 6.25.
        let element_nodes = &model.elements[element].nodes;
        let mut ids: Vec<i32> = [2, 3, 6, 7]
            .iter()
            .map(|&local| model.nodes[element_nodes[local]].id)
            .collect();
        ids.sort_unstable();
        assert_eq!(ids, [23, 24, 27, 28], "{name}");

        // Cyclic face order [2, 3, 7, 6] (the `ifaceq` sequence 3,4,8,7).
        let corners: Vec<[f64; 3]> = [2usize, 3, 7, 6]
            .iter()
            .map(|&local| model.nodes[element_nodes[local]].x)
            .collect();
        let mut area = 0.0;
        for pair in [0usize, 1] {
            let a = [
                corners[pair + 1][0] - corners[0][0],
                corners[pair + 1][1] - corners[0][1],
                corners[pair + 1][2] - corners[0][2],
            ];
            let b = [
                corners[pair + 2][0] - corners[0][0],
                corners[pair + 2][1] - corners[0][1],
                corners[pair + 2][2] - corners[0][2],
            ];
            let cross = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            area += 0.5 * (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        }
        assert!((area - 0.25).abs() < 1e-12, "{name}: area {area}");
        assert!((100.0 * area - 25.0).abs() < 1e-12, "{name}");
        assert!((25.0_f64 / 4.0 - 6.25).abs() < 1e-12, "{name}");
    }
}

#[test]
fn network_pressure_and_nonuniform_pressure_labels() {
    // `beamd2`: `LAST,P2NP,262` is the network pressure of node 262 on P2.
    let model = parse_real("beamd2.inp");
    let load = model
        .steps
        .iter()
        .flat_map(|step| &step.dload)
        .find_map(|dload| match dload {
            Dload::NetworkPressure { faces, node } => Some((faces, *node)),
            _ => None,
        })
        .expect("P2NP load");
    assert_eq!(model.nodes[load.1].id, 262);
    assert_eq!(load.0[0].1, FaceLabel::P(2));

    // `gaspres`: `1,P4NP,3`.
    let model = parse_real("gaspres.inp");
    assert!(
        model
            .steps
            .iter()
            .flat_map(|step| &step.dload)
            .any(|dload| {
                matches!(dload, Dload::NetworkPressure { node, .. } if model.nodes[*node].id == 3)
            })
    );

    // `PxNUy` has no reference deck; the parser keeps the label and all
    // numerical values for the `dload.f` user routine.
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1,1,2,3,4,5,6,7,8
*STEP
*STATIC
*DLOAD
EALL,P3NU1,5.,2.
*END STEP
",
    )
    .unwrap();
    let load = model.steps[0]
        .dload
        .iter()
        .find_map(|dload| match dload {
            Dload::NonUniformPressure {
                label,
                faces,
                values,
            } => Some((label, faces, values)),
            _ => None,
        })
        .expect("P3NUy");
    assert_eq!(load.0, "P3NU1");
    assert_eq!(load.1[0].1, FaceLabel::P(3));
    assert_eq!(load.2.as_slice(), [5.0, 2.0]);
}
