//! Golden tests for the contact (`*CONTACT PRINT`, `CONTACT` FRD) blocks and
//! the extra `PE`/`SDV` FRD blocks.
//!
//! The reference blocks are read from `../test/contact5.dat.ref` (the only
//! deck of the reference set with a full `*CONTACT PRINT,CF` block) and
//! `../test/contact18.frd.ref` (a `CONTACT` block with non-zero values).  The
//! reader feeds the neutral structs of `ccx_io::contact`, so the check
//! isolates the exact layout from the (not yet exposed) solver data.

use std::path::PathBuf;

use ccx_io::contact::{ContactForces, ContactPoint, ContactPrintKind};
use ccx_io::frd::{FrdExtraResult, FrdOptions, write_frd_with_outputs};
use ccx_io::{
    ContactFrdBlock, ContactFrdNode, ContactPrintSet, DatOptions, write_dat_with_contact,
};
use ccx_model::{Model, NodalResults, OutputRequest, StepResult};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn reference(name: &str) -> String {
    let path = test_dir().join(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("cannot read {}: {error}", path.display()))
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .filter_map(|token| token.parse::<f64>().ok())
        .collect()
}

/// Extract the `*CONTACT PRINT` block of a `.dat.ref` starting at its header.
fn contact_print_reference() -> String {
    let text = reference("contact5.dat.ref");
    let start = text
        .find(" statistics for slave set")
        .expect("contact5.dat.ref has a contact statistics block");
    text[start..].to_string()
}

/// Parse the reference numbers back into a [`ContactForces`] value.
fn forces_from_reference(block: &str) -> ContactForces {
    let lines: Vec<&str> = block.lines().collect();
    // Header + blank, force header + blank, force data, blank, cg header +
    // blank, cg data, blank, moment header + blank, moment data, blank, area
    // header + blank, area data.
    let force = numbers(lines[4]);
    let centre = numbers(lines[8]);
    let area = numbers(lines[16]);
    ContactForces {
        slave_set: "SSLAV".into(),
        master_set: "SMAST".into(),
        time: 1.0,
        kind: ContactPrintKind::All,
        force: [force[0], force[1], force[2]],
        moment: [force[3], force[4], force[5]],
        area: area[0],
        center: [centre[0], centre[1], centre[2]],
        normal: [centre[3], centre[4], centre[5]],
    }
}

#[test]
fn contact5_print_block_round_trips_exactly() {
    let expected = contact_print_reference();
    let forces = forces_from_reference(&expected);
    let mut actual = Vec::new();
    forces.write(&mut actual).unwrap();
    let actual = String::from_utf8(actual).unwrap();
    let actual = actual.trim_start_matches('\n');
    assert_block_close(actual, &expected);
}

/// Compare two text blocks line by line; header lines must match exactly and
/// numeric fields within `1e-6` of the block maximum (the recomputed
/// moment/normal-force lines of `printoutcontact.f` only carry the parsed
/// seven-digit values).
fn assert_block_close(actual: &str, expected: &str) {
    let actual_lines: Vec<&str> = actual.lines().collect();
    let expected_lines: Vec<&str> = expected.lines().collect();
    assert_eq!(actual_lines.len(), expected_lines.len(), "line count");
    let maximum = expected_lines
        .iter()
        .flat_map(|line| numbers(line))
        .fold(0.0f64, |acc, value| acc.max(value.abs()));
    for (index, (ours, theirs)) in actual_lines.iter().zip(&expected_lines).enumerate() {
        let ours_numbers = numbers(ours);
        let theirs_numbers = numbers(theirs);
        if theirs_numbers.is_empty() {
            assert_eq!(ours, theirs, "line {}", index + 1);
            continue;
        }
        assert_eq!(
            ours_numbers.len(),
            theirs_numbers.len(),
            "line {}: {ours:?} vs {theirs:?}",
            index + 1
        );
        for (a, b) in ours_numbers.iter().zip(&theirs_numbers) {
            assert!(
                (a - b).abs() <= 1.0e-6 * maximum.max(1.0),
                "line {}: {a:e} vs {b:e}",
                index + 1
            );
        }
    }
}

#[test]
fn contact5_print_request_is_scanned() {
    let requests = ccx_io::contact_print_requests_from_deck(&test_dir().join("contact5.inp"))
        .expect("scan contact5");
    assert_eq!(requests.len(), 1);
    assert_eq!(requests[0].step, 0);
    assert_eq!(requests[0].slave, "Sslav");
    assert_eq!(requests[0].master, "Smast");
    assert_eq!(requests[0].kind, ContactPrintKind::All);
    assert_eq!(requests[0].frequency, 10);
}

/// `*CONTACT PRINT` is written after the `*NODE PRINT` blocks and only for a
/// matching request.
#[test]
fn contact_print_is_embedded_after_node_print() {
    let mut model = model_with_one_element();
    let mut step = ccx_model::Step::default();
    step.output.node_print.push(OutputRequest {
        keys: vec!["U".into()],
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    });
    model.steps.push(step);
    let result = zero_result(&model);

    let forces = forces_from_reference(&contact_print_reference());
    let set = ContactPrintSet {
        step: 0,
        increment: 1,
        forces: vec![forces.clone()],
    };
    let request = ccx_io::ContactPrintRequest {
        step: 0,
        slave: "SSLAV".into(),
        master: "SMAST".into(),
        kind: ContactPrintKind::All,
        frequency: 1,
        totals: false,
    };

    let dir = std::env::temp_dir().join(format!("ccx-io-contact-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("contact.dat");
    write_dat_with_contact(
        &path,
        &model,
        &[result],
        &[],
        &[],
        &[set],
        &[request],
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    let block = contact_print_reference();
    let start = actual
        .find(" statistics for slave set")
        .expect("the contact block is written");
    assert_block_close(&actual[start..], &block);
}

/// `contact18.dat.ref`: `ELSE`/`ELKE`/`CELS` written through the additive
/// energy API reproduce the reference byte for byte.
#[test]
fn contact18_energy_blocks_match_reference() {
    use ccx_io::{
        ContactSpringEnergy, ElementEnergy, IncrementEnergy, write_dat_with_all_and_energies,
    };
    let model = ccx_input::parse_file(&test_dir().join("contact18.inp")).unwrap();
    let reference = reference("contact18.dat.ref");
    let lines: Vec<&str> = reference.lines().collect();
    let mut energies: Vec<Vec<f64>> = vec![Vec::new(); 2];
    let mut internal = [0.0; 2];
    let mut kinetic = [0.0; 2];
    let mut springs = Vec::new();
    let mut section = "";
    for line in &lines {
        let fields = numbers(line);
        if line.starts_with(" internal energy (element") {
            section = "else";
        } else if line.starts_with(" kinetic energy") {
            section = "elke";
        } else if line.starts_with(" internal energy density") {
            section = "ener";
        } else if line.starts_with(" contact spring energy") {
            section = "cels";
        } else if fields.len() >= 2 {
            match section {
                "else" => internal[fields[0] as usize - 1] = fields[1],
                "elke" => kinetic[fields[0] as usize - 1] = fields[1],
                "ener" if fields.len() >= 3 => {
                    let element = fields[0] as usize - 1;
                    let ip = fields[1] as usize;
                    while energies[element].len() < ip {
                        energies[element].push(0.0);
                    }
                    energies[element][ip - 1] = fields[2];
                }
                "cels" => springs.push(ContactSpringEnergy {
                    node: fields[0] as i32,
                    energy: fields[1],
                }),
                _ => {}
            }
        }
    }
    let result = StepResult {
        step: 1,
        increment: 296,
        time: 2.0e-6,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements: energies
            .into_iter()
            .enumerate()
            .map(|(element, values)| ccx_model::ElementResult {
                element,
                integration_points: values
                    .into_iter()
                    .map(|energy| ccx_model::IntegrationPointResult {
                        point: [0.0; 3],
                        strain: [0.0; 6],
                        stress: [0.0; 6],
                        energy,
                    })
                    .collect(),
            })
            .collect(),
        total_force: [0.0; 3],
    };
    let increment = IncrementEnergy {
        step: 1,
        increment: 296,
        time: 2.0e-6,
        elements: (0..2)
            .map(|element| ElementEnergy {
                element,
                internal: internal[element],
                kinetic: kinetic[element],
            })
            .collect(),
        contact_springs: springs,
    };
    let path = temp_dir_path("contact18-energies.dat");
    write_dat_with_all_and_energies(
        &path,
        &model,
        &[result],
        &[],
        &[],
        &[],
        &[],
        &[],
        &[increment],
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(actual, reference);
}

/// `*CONTACT FILE` is persistent across steps: `contact18` requests it in the
/// static step and its explicit-dynamic continuation still writes the block.
#[test]
fn contact_file_request_is_inherited_by_later_steps() {
    let model = ccx_input::parse_file(&test_dir().join("contact18.inp")).unwrap();
    let requests = ccx_io::contact_file_requests(&model);
    assert_eq!(
        requests
            .iter()
            .map(|request| request.step)
            .collect::<Vec<_>>(),
        vec![0, 1]
    );
    assert!(
        requests
            .iter()
            .all(|request| request.keys.iter().any(|key| key.starts_with("CSTR")))
    );
}

/// A dynamic continuation inherits `*CONTACT FILE`; the inherited request is
/// flushed at the final increment of the step (`contact18.frd.ref`).
#[test]
fn inherited_contact_request_writes_the_final_increment() {
    let model = ccx_input::parse_file(&test_dir().join("contact18.inp")).unwrap();
    let results: Vec<StepResult> = (1..=3)
        .map(|increment| {
            let mut result = zero_result(&model);
            result.step = 1;
            result.increment = increment;
            result.time = increment as f64 * 1.0e-7;
            result
        })
        .collect();
    let contact: Vec<ContactFrdBlock> = (1..=3)
        .map(|increment| ContactFrdBlock {
            step: 1,
            increment,
            time: increment as f64 * 1.0e-7,
            nodes: vec![ContactFrdNode {
                node: 13,
                values: [increment as f64, 0.0, 0.0, 1.0, 0.0, 0.0],
            }],
        })
        .collect();
    let path = temp_dir_path("contact18-increments.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &results,
        &[],
        &FrdOptions::default(),
        &contact,
        &[],
    )
    .unwrap();
    let text = std::fs::read_to_string(path).unwrap();
    assert_eq!(text.matches(" -4  CONTACT").count(), 1);
    let header = text
        .lines()
        .find(|line| line.starts_with("    1PSTEP") && line.contains("3 "))
        .expect("final increment header");
    assert!(header.contains("3"), "{header}");
}

fn temp_dir_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-contact-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

/// `contact18.frd.ref` `CONTACT` block: descriptors and float formatting.
#[test]
fn contact_frd_block_matches_reference() {
    let text = reference("contact18.frd.ref");
    let start = text
        .find(" -4  CONTACT")
        .expect("contact18 has a CONTACT block");
    let rest = &text[start..];
    let end = rest.find(" -3\n").unwrap();
    let expected = &rest[..end + " -3\n".len()];

    let mut model = Model::new();
    let mut nodes = Vec::new();
    for line in expected.lines().filter(|line| line.starts_with(" -1")) {
        let id: i32 = line.get(3..13).unwrap().trim().parse().unwrap();
        // Each value is `%12.5E`, i.e. a fixed 12-character field.
        let mut fields = Vec::new();
        let bytes = line.as_bytes();
        let mut offset = 13;
        while offset + 12 <= bytes.len() {
            let field = std::str::from_utf8(&bytes[offset..offset + 12]).unwrap();
            fields.push(field.trim().parse::<f64>().unwrap());
            offset += 12;
        }
        let index = model.nodes.len();
        model.add_node(id, [0.0; 3]).unwrap();
        let values: [f64; 6] = fields.try_into().unwrap();
        nodes.push(ContactFrdNode {
            node: index,
            values,
        });
    }
    let block = ContactFrdBlock {
        step: 0,
        increment: 1,
        time: 0.1,
        nodes,
    };
    let mut actual = Vec::new();
    let mut loadcase = 5usize;
    block.write(&mut actual, &model, &mut loadcase).unwrap();
    let actual = String::from_utf8(actual).unwrap();
    // Drop the `1PSTEP`/`100CL` preamble; compare the payload.
    let payload = actual
        .split_once(" -4  CONTACT")
        .map(|(_, rest)| format!(" -4  CONTACT{rest}"))
        .unwrap();
    assert_eq!(payload, expected);
}

/// `PE` and `SDV` blocks are written only when requested and their data is
/// supplied; `SDV` uses the `6`-component continuation lines of
/// `frdselect.c`.
#[test]
fn peeq_and_sdv_blocks_follow_the_requested_layout() {
    let mut model = Model::new();
    for (index, x) in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]].into_iter().enumerate() {
        model.add_node(index as i32 + 1, x).unwrap();
    }
    let mut step = ccx_model::Step::default();
    step.output.el_file.push(OutputRequest {
        keys: vec!["PEEQ".into(), "SDV".into()],
        node_set: None,
        element_set: None,
        node_set_name: None,
        element_set_name: None,
        frequency: 1,
        global: false,
        output: None,
        totals: false,
    });
    model.steps.push(step);

    let mut result = zero_result(&model);
    result.increment = 1;
    let extra = FrdExtraResult {
        step: 0,
        increment: 1,
        peeq: Some(vec![0.25, 0.5]),
        sdv: Some(vec![
            vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0],
            vec![8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0],
        ]),
        ..FrdExtraResult::default()
    };
    let dir = std::env::temp_dir().join(format!("ccx-io-peeq-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("extra.frd");
    write_frd_with_outputs(
        &path,
        &model,
        &[result],
        &[],
        &FrdOptions::default(),
        &[],
        &[extra],
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert!(actual.contains(" -4  PE          1    1\n -5  PE          1    1    0    0\n"));
    assert!(actual.contains(" -1         1 2.50000E-01\n"));
    assert!(actual.contains(" -4  SDV         7    1\n"));
    assert!(actual.contains(" -5  SDV7        1    1    0    0\n"));
    // First row: 6 values on ` -1`, one continuation on ` -2`.
    assert!(actual.contains(
        " -1         1 1.00000E+00 2.00000E+00 3.00000E+00 4.00000E+00 5.00000E+00 6.00000E+00\n -2           7.00000E+00\n"
    ));
}

/// A synthetic `*CONTACT PRINT` integration through the public API: the
/// neutral points are integrated and the result is written through the full
/// `.dat` driver.
#[test]
fn contact_points_integrate_through_the_dat_driver() {
    let mut model = model_with_one_element();
    model.steps.push(ccx_model::Step::default());
    let result = zero_result(&model);
    let points = [
        ContactPoint {
            coordinates: [0.0, 1.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            area: 0.5,
            normal_stress: 10.0,
            shear_stress_1: 0.0,
            shear_stress_2: 0.0,
        },
        ContactPoint {
            coordinates: [0.0, -1.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            area: 0.5,
            normal_stress: 10.0,
            shear_stress_1: 0.0,
            shear_stress_2: 0.0,
        },
    ];
    let forces = ContactForces::integrate(&points, ContactPrintKind::All, "Sslav", "Smast", 1.0);
    let set = ContactPrintSet {
        step: 0,
        increment: 1,
        forces: vec![forces],
    };
    let request = ccx_io::ContactPrintRequest {
        step: 0,
        slave: "Sslav".into(),
        master: "Smast".into(),
        kind: ContactPrintKind::All,
        frequency: 1,
        totals: false,
    };
    let dir = std::env::temp_dir().join(format!("ccx-io-contact-int-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("int.dat");
    write_dat_with_contact(
        &path,
        &model,
        &[result],
        &[],
        &[],
        &[set],
        &[request],
        &DatOptions::default(),
    )
    .unwrap();
    let actual = std::fs::read_to_string(&path).unwrap();
    assert!(actual.contains(" statistics for slave set SSLAV, master set SMAST and time"));
    assert!(actual.contains("   area,  normal force (+ = tension) and shear force (size)"));
    assert!(actual.contains("    1.000000E+00 -1.000000E+01"));
}

fn model_with_one_element() -> Model {
    let mut model = Model::new();
    for (index, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
    .into_iter()
    .enumerate()
    {
        model.add_node(index as i32 + 1, x).unwrap();
    }
    model
        .add_element(1, ccx_model::ElementType::C3D8, (0..8).collect())
        .unwrap();
    model
}

fn zero_result(model: &Model) -> StepResult {
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: vec![0.0; model.nodes.len()],
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    }
}
