//! Error handling tests: missing files, truncation, checksum corruption,
//! version mismatch and malformed headers.
//!
//! None of these must panic; every case returns a [`RestartError`] variant
//! with the offending path/section in the message.

use std::path::{Path, PathBuf};

use ccx_model::{
    ElementType, Model, ModelChange, ModelChangeKind, RestartOptions, TransformF, TransformKind,
};
use ccx_restart::{
    FORMAT_VERSION, MIN_FORMAT_VERSION, RestartError, RestartFile, read_restart, write_restart,
};

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-restart-errors-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn sample() -> RestartFile {
    let mut model = Model::new();
    model.heading = Some("restart error sample".to_string());
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_element(1, ElementType::T3D2, vec![0, 1]).unwrap();
    model.ties.push(ccx_model::Tie {
        name: "TIE1".to_string(),
        position_tolerance: Some(0.1),
        adjust: true,
        cyclic_symmetry: false,
        multistage: false,
        slave_surface: "S1".to_string(),
        master_surface: "S2".to_string(),
    });
    model.transform_f.push(TransformF {
        surface: Some("S1".to_string()),
        kind: TransformKind::Cylindrical,
        params: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
    });
    model.changes.push(ModelChange {
        step: 0,
        kind: ModelChangeKind::Material {
            name: "STEEL".to_string(),
        },
    });
    model.restart_read = Some(RestartOptions {
        read: true,
        write: false,
        step: Some(1),
        frequency: None,
        overlay: false,
    });
    model.initial_displacement.push((0, 0, 1.0e-3));
    model.initial_pressure.push((1, 2.0e5));
    model.initial_solution = Some(ccx_model::InitialSolution { user: true });
    model.initial_stress_user = true;
    model.gaps.push(ccx_model::GapDefinition {
        elset: "GAPSET".to_string(),
        elements: vec![0],
        entries: vec![ccx_model::GapEntry {
            clearance: 0.01,
            normal: [0.0, 1.0, 0.0],
            spring_constant: 1.0e8,
            infinite_clearance_force: 1.0e-3,
            raw: vec![0.01, 0.0, 1.0, 0.0, 1.0e8, 1.0e-3],
        }],
    });
    model
        .gap_heat_generation
        .push(ccx_model::GapHeatGeneration {
            interaction: "INT1".to_string(),
            user: false,
            conversion_factor: 0.5,
            weighting_factor: 0.25,
            differential_velocity: -0.01,
        });
    RestartFile {
        version: FORMAT_VERSION,
        model,
        results: vec![],
        next_step: 1,
        time: 0.25,
    }
}

fn write_sample(name: &str) -> PathBuf {
    let path = temp_path(name);
    write_restart(&path, &sample()).unwrap();
    path
}

#[test]
fn missing_file_is_io_error() {
    let path = temp_path("does-not-exist.rsta");
    let _ = std::fs::remove_file(&path);
    match read_restart(&path) {
        Err(RestartError::Io { path: reported, .. }) => assert_eq!(reported, path),
        other => panic!("expected Io error, got {other:?}"),
    }
}

#[test]
fn empty_file_is_truncated() {
    let path = temp_path("empty.rsta");
    std::fs::write(&path, b"").unwrap();
    assert!(matches!(
        read_restart(&path),
        Err(RestartError::Truncated { .. })
    ));
}

#[test]
fn truncated_files_never_panic() {
    let source = write_sample("truncation-source.rsta");
    let bytes = std::fs::read(&source).unwrap();
    assert!(bytes.len() > 10);
    let cuts = [
        0,
        1,
        "CALCULIX-RESTART".len(),
        "CALCULIX-RESTART\t1\t16\n".len(),
        bytes.len() / 2,
        bytes.len() - 1,
    ];
    for cut in cuts {
        let path = temp_path(&format!("truncated-{cut}.rsta"));
        std::fs::write(&path, &bytes[..cut]).unwrap();
        match read_restart(&path) {
            Err(RestartError::Truncated { .. }) => {}
            other => panic!("cut at {cut}: expected Truncated, got {other:?}"),
        }
    }
}

#[test]
fn checksum_mismatch_is_detected() {
    let path = write_sample("checksum.rsta");
    let mut bytes = std::fs::read(&path).unwrap();
    // Flip one byte of the `meta` payload (after its section header line).
    let header = b"section\tmeta\t";
    let start = bytes
        .windows(header.len())
        .position(|window| window == header)
        .expect("meta section header");
    let line_end = bytes[start..]
        .iter()
        .position(|&b| b == b'\n')
        .expect("end of section header")
        + start;
    let payload = line_end + 1;
    bytes[payload] ^= 0xFF;
    std::fs::write(&path, &bytes).unwrap();

    match read_restart(&path) {
        Err(RestartError::Checksum {
            section,
            expected,
            found,
            ..
        }) => {
            assert_eq!(section, "meta");
            assert_ne!(expected, found);
        }
        other => panic!("expected Checksum error, got {other:?}"),
    }
}

#[test]
fn corrupt_crc_field_is_format_error() {
    let path = write_sample("bad-crc-field.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    let header_end = text.find('\n').unwrap();
    let header = &text[header_end + 1..];
    let line_end = header.find('\n').unwrap();
    let line = &header[..line_end];
    let crc_start = line.rfind('\t').unwrap() + 1;
    let mut corrupted = String::new();
    corrupted.push_str(&text[..header_end + 1]);
    corrupted.push_str(&line[..crc_start]);
    corrupted.push_str("zzzz");
    corrupted.push_str(&line[crc_start + 4..]);
    corrupted.push_str(&header[line_end..]);
    std::fs::write(&path, corrupted).unwrap();

    assert!(matches!(
        read_restart(&path),
        Err(RestartError::Format { .. })
    ));
}

#[test]
fn version_mismatch_is_reported() {
    let path = write_sample("version.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    let bumped = text.replacen(
        &format!("CALCULIX-RESTART\t{FORMAT_VERSION}\t"),
        "CALCULIX-RESTART\t999\t",
        1,
    );
    assert_ne!(text, bumped);
    std::fs::write(&path, bumped).unwrap();

    match read_restart(&path) {
        Err(RestartError::Version {
            found, expected, ..
        }) => {
            assert_eq!(found, 999);
            assert_eq!(expected, FORMAT_VERSION);
        }
        other => panic!("expected Version error, got {other:?}"),
    }
}

#[test]
fn writing_a_foreign_version_is_refused() {
    let path = temp_path("foreign-version.rsta");
    let mut state = sample();
    state.version = FORMAT_VERSION + 1;
    match write_restart(&path, &state) {
        Err(RestartError::Version {
            found, expected, ..
        }) => {
            assert_eq!(found, FORMAT_VERSION + 1);
            assert_eq!(expected, FORMAT_VERSION);
        }
        other => panic!("expected Version error, got {other:?}"),
    }
    assert!(!path.exists(), "no file must be created on a version error");
}

#[test]
fn bad_magic_is_format_error() {
    let path = write_sample("magic.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::write(
        &path,
        text.replacen("CALCULIX-RESTART", "CALCULIX-RESTAR7", 1),
    )
    .unwrap();
    assert!(matches!(
        read_restart(&path),
        Err(RestartError::Format { .. })
    ));
}

#[test]
fn unknown_section_is_unsupported() {
    let path = write_sample("unknown-section.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    // Same length replacement, so the framing and payload stay intact.
    let mutated = text.replacen("section\tmeta\t", "section\tmet4\t", 1);
    assert_ne!(text, mutated);
    std::fs::write(&path, mutated).unwrap();
    match read_restart(&path) {
        Err(RestartError::Unsupported { what, .. }) => assert!(what.contains("met4")),
        other => panic!("expected Unsupported error, got {other:?}"),
    }
}

#[test]
fn tampered_length_is_detected() {
    let path = write_sample("bad-length.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    let header_end = text.find('\n').unwrap();
    let rest = &text[header_end + 1..];
    let line_end = rest.find('\n').unwrap();
    let parts: Vec<&str> = rest[..line_end].split('\t').collect();
    assert_eq!(parts.len(), 4);
    let length: usize = parts[2].parse().unwrap();
    let new_line = format!("section\t{}\t{}\t{}", parts[1], length + 1, parts[3]);
    let mutated = format!(
        "{}{}\n{}",
        &text[..header_end + 1],
        new_line,
        &rest[line_end + 1..]
    );
    std::fs::write(&path, mutated).unwrap();
    let result = read_restart(&path);
    assert!(
        matches!(
            result,
            Err(RestartError::Truncated { .. })
                | Err(RestartError::Checksum { .. })
                | Err(RestartError::Format { .. })
        ),
        "unexpected result {result:?}"
    );
}

#[test]
fn directory_as_file_is_io_error() {
    let dir = temp_path("directory-instead-of-file");
    std::fs::create_dir_all(&dir).unwrap();
    assert!(matches!(
        read_restart(Path::new(&dir)),
        Err(RestartError::Io { .. })
    ));
}

// ---------------------------------------------------------------------------
// Format version 1 compatibility
// ---------------------------------------------------------------------------

/// Section names introduced in format v2.  A v1 file never contains them.
const V2_SECTIONS: &[&str] = &[
    "distributions",
    "initial_gradient",
    "surface_behavior",
    "ties",
    "adjust",
    "distributing_couplings",
    "pretension",
    "changes",
    "mpcs",
    "transform_f",
    "restart_read",
];

/// Section names introduced in format v3.  A v1/v2 file never contains them.
const V3_SECTIONS: &[&str] = &["initial_extra", "gaps", "gap_heat_generation"];

/// Split a restart text into its header magic and `(name, framed_block)`
/// sections.
fn split_sections(text: &str) -> (&str, Vec<(&str, &str)>) {
    let (header, mut rest) = text.split_once('\n').expect("header line");
    let magic = header.split('\t').next().expect("magic");
    let mut sections = Vec::new();
    while !rest.is_empty() {
        let (line, after_header) = rest.split_once('\n').expect("section header");
        let mut fields = line.split('\t');
        assert_eq!(fields.next(), Some("section"));
        let name = fields.next().expect("section name");
        let length: usize = fields.next().expect("section length").parse().unwrap();
        let block = &rest[..line.len() + 1 + length];
        sections.push((name, block));
        rest = &after_header[length..];
    }
    (magic, sections)
}

/// Rewrite a v3 file as a v1 file by dropping every v2/v3-only section.
fn rewrite_as_v1(text: &str) -> String {
    let (magic, sections) = split_sections(text);
    let kept: Vec<&str> = sections
        .into_iter()
        .filter(|(name, _)| !V2_SECTIONS.contains(name) && !V3_SECTIONS.contains(name))
        .map(|(_, block)| block)
        .collect();
    let mut out = format!("{magic}\t1\t{}\n", kept.len());
    for block in kept {
        out.push_str(block);
    }
    out
}

/// Rewrite a v3 file as a v2 file by dropping every v3-only section.
fn rewrite_as_v2(text: &str) -> String {
    let (magic, sections) = split_sections(text);
    let kept: Vec<&str> = sections
        .into_iter()
        .filter(|(name, _)| !V3_SECTIONS.contains(name))
        .map(|(_, block)| block)
        .collect();
    let mut out = format!("{magic}\t2\t{}\n", kept.len());
    for block in kept {
        out.push_str(block);
    }
    out
}

/// Remove one section by name and update the section count in the header.
fn remove_section(text: &str, target: &str) -> String {
    let (magic, sections) = split_sections(text);
    let kept: Vec<&str> = sections
        .into_iter()
        .filter(|(name, _)| *name != target)
        .map(|(_, block)| block)
        .collect();
    let mut out = format!("{magic}\t{FORMAT_VERSION}\t{}\n", kept.len());
    for block in kept {
        out.push_str(block);
    }
    out
}

#[test]
fn v1_files_decode_with_defaults_for_new_fields() {
    let source = write_sample("v1-source.rsta");
    let text = std::fs::read_to_string(&source).unwrap();
    let v1 = rewrite_as_v1(&text);
    let path = temp_path("v1-file.rsta");
    std::fs::write(&path, v1).unwrap();

    let state = read_restart(&path).expect("v1 file must stay readable");
    assert_eq!(state.version, 1);
    let original = sample();
    // Fields v1 already knew survive.
    assert_eq!(state.model.heading, original.model.heading);
    assert_eq!(state.model.nodes, original.model.nodes);
    assert_eq!(state.model.elements, original.model.elements);
    assert_eq!(state.next_step, original.next_step);
    assert_eq!(state.time, original.time);
    // Fields introduced in v2 fall back to their default.
    assert!(state.model.ties.is_empty());
    assert!(state.model.transform_f.is_empty());
    assert!(state.model.changes.is_empty());
    assert!(state.model.restart_read.is_none());
    assert!(state.model.distributions.is_empty());
    assert!(state.model.mpcs.is_empty());
}

#[test]
fn writing_a_v1_state_upgrades_it_to_v3() {
    let source = write_sample("v1-upgrade-source.rsta");
    let text = std::fs::read_to_string(&source).unwrap();
    let path = temp_path("v1-upgrade-in.rsta");
    std::fs::write(&path, rewrite_as_v1(&text)).unwrap();
    let v1 = read_restart(&path).unwrap();
    assert_eq!(v1.version, 1);

    let upgraded = temp_path("v1-upgrade-out.rsta");
    write_restart(&upgraded, &v1).expect("a v1 state can be written as v3");
    let round = read_restart(&upgraded).unwrap();
    assert_eq!(round.version, FORMAT_VERSION);
    // The fields v1 knew are unchanged; the v2 fields stay empty.
    assert_eq!(round.model.nodes, v1.model.nodes);
    assert!(round.model.ties.is_empty());
}

#[test]
fn v1_upgrade_preserves_the_buckle_alias() {
    use ccx_model::{BucklingOptions, Procedure, Step};

    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_element(1, ElementType::T3D2, vec![0, 1]).unwrap();
    model.steps.push(Step {
        procedure: Procedure::Buckle,
        buckling: Some(BucklingOptions {
            nev: 3,
            tol: 1.0e-4,
            ncv: 10,
            mxiter: 200,
        }),
        buckle: None,
        ..Default::default()
    });
    let state = RestartFile {
        version: FORMAT_VERSION,
        model,
        results: vec![],
        next_step: 0,
        time: 0.0,
    };
    let path = temp_path("v1-buckle-source.rsta");
    write_restart(&path, &state).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();

    let v1_path = temp_path("v1-buckle.rsta");
    std::fs::write(&v1_path, rewrite_as_v1(&text)).unwrap();
    let back = read_restart(&v1_path).unwrap();
    assert_eq!(back.model.steps[0].buckle, back.model.steps[0].buckling);
}

#[test]
fn below_minimum_version_is_rejected() {
    let path = write_sample("version-zero.rsta");
    let text = std::fs::read_to_string(&path).unwrap();
    let mutated = text.replacen(
        &format!("CALCULIX-RESTART\t{FORMAT_VERSION}\t"),
        "CALCULIX-RESTART\t0\t",
        1,
    );
    assert_ne!(text, mutated);
    std::fs::write(&path, mutated).unwrap();
    match read_restart(&path) {
        Err(RestartError::Version { found, minimum, .. }) => {
            assert_eq!(found, 0);
            assert_eq!(minimum, MIN_FORMAT_VERSION);
        }
        other => panic!("expected Version error, got {other:?}"),
    }
}

#[test]
fn missing_new_section_is_truncated() {
    let source = write_sample("missing-new-section-source.rsta");
    let text = std::fs::read_to_string(&source).unwrap();
    for name in V2_SECTIONS.iter().chain(V3_SECTIONS) {
        let path = temp_path(&format!("missing-{name}.rsta"));
        std::fs::write(&path, remove_section(&text, name)).unwrap();
        match read_restart(&path) {
            Err(RestartError::Truncated { message, .. }) => {
                assert!(message.contains(name), "{name}: {message}");
            }
            other => panic!("expected Truncated for {name}, got {other:?}"),
        }
    }
}

#[test]
fn v2_files_decode_v3_fields_as_defaults() {
    let source = write_sample("v2-source.rsta");
    let text = std::fs::read_to_string(&source).unwrap();
    let path = temp_path("v2-file.rsta");
    std::fs::write(&path, rewrite_as_v2(&text)).unwrap();

    let state = read_restart(&path).expect("v2 file must stay readable");
    assert_eq!(state.version, 2);
    let original = sample();
    assert_eq!(state.model.heading, original.model.heading);
    assert_eq!(state.model.nodes, original.model.nodes);
    assert_eq!(state.model.elements, original.model.elements);
    // v2 fields survive, v3 fields fall back to their default.
    assert_eq!(state.model.ties, original.model.ties);
    assert_eq!(state.model.restart_read, original.model.restart_read);
    assert!(state.model.gaps.is_empty());
    assert!(state.model.gap_heat_generation.is_empty());
    assert!(state.model.initial_displacement.is_empty());
    assert!(state.model.initial_pressure.is_empty());
    assert!(state.model.initial_total_pressure.is_empty());
    assert!(state.model.initial_mass_flow.is_empty());
    assert!(state.model.initial_turbulence.is_empty());
    assert!(state.model.initial_solution.is_none());
    assert!(!state.model.initial_stress_user);
}

#[test]
fn new_section_corruption_is_detected() {
    let source = write_sample("new-corruption-source.rsta");
    let text = std::fs::read_to_string(&source).unwrap();
    for name in V2_SECTIONS.iter().chain(V3_SECTIONS) {
        let needle = format!("section\t{name}\t");
        let start = text
            .find(&needle)
            .unwrap_or_else(|| panic!("{name} section"));
        let payload = text[start..].find('\n').unwrap() + start + 1;
        let mut bytes = text.clone().into_bytes();
        bytes[payload] ^= 0xFF;
        let path = temp_path(&format!("corrupt-{name}.rsta"));
        std::fs::write(&path, bytes).unwrap();
        match read_restart(&path) {
            Err(RestartError::Checksum {
                section,
                expected,
                found,
                ..
            }) => {
                assert_eq!(section, *name);
                assert_ne!(expected, found);
            }
            other => panic!("expected Checksum for {name}, got {other:?}"),
        }
    }
}
