//! Golden tests for the `.frd` mesh: the reference decks of `../test` are
//! parsed and expanded exactly like `src/gen3delem.f`, and the resulting node
//! and element records are compared with the `.frd.ref` files.

use std::path::{Path, PathBuf};

use ccx_io::write_frd_with_modes;
use ccx_io::{FrdOptions, build_output_mesh, three_dimensional_output};
use ccx_model::{
    ElementFamily, ElementResult, IntegrationPointResult, Model, NodalResults, StepResult,
};

fn test_dir() -> PathBuf {
    PathBuf::from("../../../test")
}

fn parse(name: &str) -> Model {
    let path = test_dir().join(name).with_extension("inp");
    ccx_input::parse_file(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn reference(name: &str) -> Vec<String> {
    let path = test_dir().join(name).with_extension("frd.ref");
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
        .lines()
        .map(str::to_string)
        .collect()
}

/// Node and element records of a reference file: `(2C header, nodes, 3C
/// header, element records)`.
struct RefMesh {
    node_count: usize,
    nodes: Vec<(i32, [f64; 3])>,
    element_count: usize,
    elements: Vec<(i32, u8, Vec<i32>)>,
}

fn parse_reference_mesh(lines: &[String]) -> RefMesh {
    let mut nodes = Vec::new();
    let mut elements = Vec::new();
    let mut node_count = 0;
    let mut element_count = 0;
    let mut section = 0;
    let mut current: Option<(i32, u8, Vec<i32>)> = None;
    for line in lines {
        if line.starts_with("    2C") {
            node_count = line[24..36].trim().parse().unwrap_or(0);
            section = 1;
            continue;
        }
        if line.starts_with("    3C") {
            element_count = line[24..36].trim().parse().unwrap_or(0);
            section = 2;
            continue;
        }
        if line.trim_start().starts_with("-3") {
            if let Some(element) = current.take() {
                elements.push(element);
            }
            section = 0;
            continue;
        }
        match section {
            1 if line.starts_with(" -1") => {
                let id = line[3..13].trim().parse().unwrap();
                let x = [
                    line[13..25].trim().parse().unwrap(),
                    line[25..37].trim().parse().unwrap(),
                    line[37..49].trim().parse().unwrap(),
                ];
                nodes.push((id, x));
            }
            2 if line.starts_with(" -1") => {
                if let Some(element) = current.take() {
                    elements.push(element);
                }
                let id = line[3..13].trim().parse().unwrap();
                let code = line[13..18].trim().parse().unwrap();
                current = Some((id, code, Vec::new()));
            }
            2 if line.starts_with(" -2") => {
                if let Some((_, _, connectivity)) = current.as_mut() {
                    for chunk in line.as_bytes()[3..].chunks(10) {
                        let text = std::str::from_utf8(chunk).unwrap_or("").trim();
                        if let Ok(id) = text.parse::<i32>() {
                            connectivity.push(id);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    if let Some(element) = current.take() {
        elements.push(element);
    }
    // `src/frdfluidfem.f` writes a blank entity count; use the parsed length.
    if node_count == 0 {
        node_count = nodes.len();
    }
    if element_count == 0 {
        element_count = elements.len();
    }
    RefMesh {
        node_count,
        nodes,
        element_count,
        elements,
    }
}

fn temp_path(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ccx-io-golden-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

/// Assert that the generated `.frd` mesh text equals the reference mesh text
/// (node block through the element terminator), ignoring nothing but the
/// descriptive header lines.
fn assert_mesh_matches(deck: &str) {
    let model = parse(deck);
    let three_d = three_dimensional_output(&model);
    let mesh = build_output_mesh(&model, three_d);

    let lines = reference(deck);
    let expected = parse_reference_mesh(&lines);

    assert_eq!(mesh.nodes.len(), expected.node_count, "{deck}: node count");
    assert_eq!(
        mesh.nodes.iter().map(|node| node.id).collect::<Vec<_>>(),
        expected.nodes.iter().map(|node| node.0).collect::<Vec<_>>(),
        "{deck}: node ids"
    );
    for (node, (_, x)) in mesh.nodes.iter().zip(&expected.nodes) {
        for c in 0..3 {
            // The reference is printed with `%12.5E` (five significant
            // digits), so allow for that rounding only.
            let tolerance = 2.0e-4 * x[c].abs().max(node.x[c].abs()) + 1.0e-9;
            assert!(
                (node.x[c] - x[c]).abs() <= tolerance,
                "{deck}: node {} coordinate {c}: {} vs {}",
                node.id,
                node.x[c],
                x[c]
            );
        }
    }
    // A composite shell writes one brick per layer but CalculiX keeps the
    // source-element count in the `3C` header (shell3), so compare against the
    // records actually present.
    assert_eq!(
        mesh.elements.len(),
        expected.elements.len(),
        "{deck}: element count"
    );
    let _ = expected.element_count;
    assert_eq!(
        mesh.elements
            .iter()
            .map(|element| (element.id, element.code, element.nodes.clone()))
            .collect::<Vec<_>>(),
        expected.elements,
        "{deck}: element type codes/connectivity"
    );
}

#[test]
fn truss_expands_to_c3d8_bricks() {
    assert_mesh_matches("truss");
}

/// `shell3`: a two-layer `S8R` composite expands one `C3D20R` brick per
/// layer (element ids 5..12) with `3·mi(3)` extra nodes per source node;
/// this is the mesh of `shell3.frd.ref`.
#[test]
fn shell3_composite_expands_one_brick_per_layer() {
    assert_mesh_matches("shell3");
    let model = parse("shell3");
    let mesh = build_output_mesh(&model, true);
    assert_eq!(mesh.nodes.len(), 102);
    assert_eq!(mesh.elements.len(), 8);
    assert!(
        mesh.elements.iter().all(|element| element.id > 4),
        "composite layer bricks follow the source element ids"
    );
}

/// `axial`: the CAX sector is fixed at 2° (`τ/90`), independent of the
/// `*SOLID SECTION` thickness (1.57 in the deck).
#[test]
fn axial_uses_the_fixed_two_degree_sector() {
    let model = parse("axial");
    let mesh = build_output_mesh(&model, true);
    let z: Vec<f64> = mesh
        .nodes
        .iter()
        .filter(|node| node.owner == 0)
        .map(|node| node.x[2])
        .collect();
    let expected = 0.1 * (std::f64::consts::TAU / 180.0 / 2.0).sin();
    assert_eq!(z.len(), 3);
    assert!((z.iter().cloned().fold(0.0_f64, f64::min) + expected).abs() < 1.0e-9);
    assert!((z.iter().cloned().fold(0.0_f64, f64::max) - expected).abs() < 1.0e-9);
    assert!(z.iter().any(|value| value.abs() < 1.0e-12));
}

/// `axiplane`: when the model also contains a `CAX*` element, the plane
/// stress/strain thickness is reduced by 180 (`solidsections.f`, axial=180).
#[test]
fn mixed_plane_and_axisymmetric_models_reduce_the_plane_thickness_by_180() {
    let model = parse("axiplane");
    let mesh = build_output_mesh(&model, true);
    // Node 9 (source index 8) belongs to the CPS8 element, thickness
    // 0.00174533 / 180.
    let plane: Vec<f64> = mesh
        .nodes
        .iter()
        .filter(|node| node.owner == 8)
        .map(|node| node.x[2])
        .collect();
    let expected = 0.00174533 / 180.0 / 2.0;
    assert_eq!(plane.len(), 3);
    assert!((plane.iter().cloned().fold(0.0_f64, f64::min) + expected).abs() < 1.0e-12);
    assert!((plane.iter().cloned().fold(0.0_f64, f64::max) - expected).abs() < 1.0e-12);
    // The CAX8 element still uses the fixed 2° sector at r = 2.
    let axisymmetric = mesh
        .nodes
        .iter()
        .filter(|node| node.owner == 0)
        .map(|node| node.x[2].abs())
        .fold(0.0_f64, f64::max);
    let expected_axial = 2.0 * (std::f64::consts::TAU / 180.0 / 2.0).sin();
    assert!((axisymmetric - expected_axial).abs() < 1.0e-9);
}

#[test]
fn oneeltruss_expands_plane_and_truss() {
    assert_mesh_matches("oneeltruss");
}

#[test]
fn planestress4_expands_to_c3d20() {
    assert_mesh_matches("planestress4");
}

#[test]
fn disconnect_expands_beams_and_trusses() {
    assert_mesh_matches("disconnect");
}

#[test]
fn zerocoeff_expands_b31_with_user_normal() {
    assert_mesh_matches("zerocoeff");
}

#[test]
fn boxprofile2_keeps_two_dimensional_beam_order() {
    assert_mesh_matches("boxprofile2");
}

#[test]
fn simplebeampipe5_keeps_two_dimensional_pipe_order() {
    assert_mesh_matches("simplebeampipe5");
}

#[test]
fn oneel_keeps_two_dimensional_quad() {
    assert_mesh_matches("oneel");
}

/// `gen3dnor.f` never merges membrane normals: every incident `M3D*`
/// element has its own 3-node block, so `membrane1`/`membrane3` keep the
/// reference node numbering (32/80 nodes).
#[test]
fn membranes_keep_one_group_per_element() {
    assert_mesh_matches("membrane1");
    assert_mesh_matches("membrane3");
}

#[test]
fn plane_strain_expands_to_c3d8_and_c3d20() {
    assert_mesh_matches("planestrain");
    assert_mesh_matches("planestrain2");
}

/// `gen3dfrom1d.f`: the C3D20(R) corners 2/3/6/7 come from the **third**
/// axial station, not the middle one.  For `simplebeam` (B32R, L=10) the eight
/// brick corners must therefore be four at `z=0` and four at `z=10`.
#[test]
fn b32r_expands_with_third_station_corners() {
    let model = parse("simplebeam");
    let mesh = build_output_mesh(&model, true);
    let element = mesh
        .elements
        .iter()
        .find(|element| element.source == 0)
        .expect("expanded B32R brick");
    assert_eq!(element.code, 4);
    assert_eq!(element.nodes.len(), 20);
    let mut z: Vec<f64> = element.nodes[..8]
        .iter()
        .map(|id| mesh.nodes[mesh.slot_of(*id).unwrap()].x[2])
        .collect();
    z.sort_by(f64::total_cmp);
    assert_eq!(z.iter().filter(|value| value.abs() < 1.0e-10).count(), 4);
    assert_eq!(
        z.iter()
            .filter(|value| (**value - 10.0).abs() < 1.0e-10)
            .count(),
        4
    );
}

#[test]
fn beamperror_keeps_solid_midside_order() {
    // 32 C3D20R elements exercising the CGX midside reordering of
    // `src/frd.c`; no 1-D/2-D expansion involved.
    assert_mesh_matches("beamperror");
}

#[test]
fn segmentunsmooth_keeps_c3d10_order() {
    assert_mesh_matches("segmentunsmooth");
}

#[test]
fn largerot1_keeps_c3d20_order() {
    assert_mesh_matches("largerot1");
}

#[test]
fn dyncube_keeps_c3d8_mesh() {
    assert_mesh_matches("dyncube");
}

/// `src/frdfluidfem.f` writes the F3D8 mesh with blank `2C`/`3C` counts.
#[test]
fn poi2dturb_keeps_the_cfd_f3d8_mesh() {
    assert_mesh_matches("poi2dturb");
}

/// Network `D` elements are written as type 11/12 records even in 3-D output
/// mode (`src/frd.c`), not expanded to channel cross-sections in the main
/// `.frd`.
#[test]
fn channeljoint1a_keeps_the_network_element_mesh() {
    assert_mesh_matches("channeljoint1a");
}

#[test]
fn dyncubeexp_keeps_c3d8_mesh() {
    assert_mesh_matches("dyncubeexp");
}

/// `oneel` requests `S` without `OUTPUT=3D`: the `100CL` record must declare
/// the number of *nodes* (8), not the number of CPE8 integration points (9).
#[test]
fn oneel_stress_block_declares_the_node_count() {
    let model = parse("oneel");
    let nodes = model.nodes.len();
    let mut elements = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let points = (0..9)
            .map(|k| IntegrationPointResult {
                point: [0.0, 0.0, 0.0],
                strain: [0.0; 6],
                stress: [k as f64; 6],
                energy: 0.0,
            })
            .collect();
        elements.push(ElementResult {
            element: index,
            integration_points: points,
        });
        let _ = element;
    }
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; nodes],
            reactions: vec![[0.0; 3]; nodes],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements,
        total_force: [0.0; 3],
    };
    let path = temp_path("oneel_count.frd");
    write_frd_with_modes(
        &path,
        &model,
        &[result],
        &[],
        &FrdOptions {
            stress_per_integration_point: false,
            ..FrdOptions::default()
        },
    )
    .unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let stress_header = text
        .lines()
        .enumerate()
        .find(|(_, line)| line.starts_with(" -4  STRESS"))
        .map(|(index, _)| index)
        .expect("stress block");
    let line = text.lines().nth(stress_header - 1).unwrap();
    assert_eq!(line[24..36].trim(), "8", "100CL count of the stress block");
}

/// The `ERROR` block is implied by a stress request (`src/noelfiles.f`) and
/// declared with one entry per node.
#[test]
fn stress_request_writes_error_block() {
    let model = parse("simplebeampipe5");
    let nodes = model.nodes.len();
    let elements = model
        .elements
        .iter()
        .enumerate()
        .map(|(index, _)| ElementResult {
            element: index,
            integration_points: (0..2)
                .map(|_| IntegrationPointResult {
                    point: [0.0; 3],
                    strain: [0.0; 6],
                    stress: [1.0, 2.0, 3.0, 0.0, 0.0, 0.0],
                    energy: 0.0,
                })
                .collect(),
        })
        .collect();
    let result = StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; nodes],
            reactions: vec![[0.0; 3]; nodes],
            velocities: Vec::new(),
            accelerations: Vec::new(),
            temperatures: Vec::new(),
        },
        elements,
        total_force: [0.0; 3],
    };
    let path = temp_path("error_block.frd");
    write_frd_with_modes(&path, &model, &[result], &[], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" -4  ERROR       1    1"));
    assert!(text.contains(" -5  STR(%)      1    1    0    0"));
}

/// `*HEADING` text is written as a `1U` description line.
#[test]
fn heading_is_written_like_calculix() {
    let model = parse("boxprofile2");
    let path = temp_path("heading.frd");
    write_frd_with_modes(&path, &model, &[], &[], &FrdOptions::default()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.lines().nth(1).unwrap().starts_with("    1UBalken"));
    assert_eq!(text.lines().nth(1).unwrap().len(), 72);
}

#[test]
fn reference_paths_exist() {
    assert!(Path::new(&test_dir().join("truss.inp")).is_file());
}

/// Expanded beam groups must cover exactly the nodes of the expanded brick,
/// so the section-point stress block is written at every generated node
/// (4 nodes per end source node, 4 midside nodes for a 20-node beam).
#[test]
fn expanded_beam_groups_cover_the_brick_connectivity() {
    for deck in ["b31", "boxprofile2", "truss", "oneeltruss"] {
        let model = parse(deck);
        let mesh = build_output_mesh(&model, three_dimensional_output(&model));
        for element in &mesh.elements {
            if model.elements[element.source].etype.family() != ElementFamily::Beam
                && model.elements[element.source].etype.family() != ElementFamily::Truss
            {
                continue; // plane/shell expansion uses 3 nodes per source node
            }
            let groups = &mesh.groups[element.source];
            let mut from_groups: Vec<i32> = groups
                .iter()
                .flat_map(|group| (0..group.count).map(move |k| group.base + k as i32))
                .collect();
            from_groups.sort_unstable();
            let mut connectivity = element.nodes.clone();
            connectivity.sort_unstable();
            assert_eq!(
                from_groups, connectivity,
                "{deck}: element {} group coverage",
                element.id
            );
        }
    }
}
