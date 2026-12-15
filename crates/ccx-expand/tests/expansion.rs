//! Expansion tests: `.frd` reference meshes, node numbering parity with
//! `ccx_io::build_output_mesh`, volume/area conservation, MPC generation and
//! the nodal recovery round-trip.

use std::path::PathBuf;

use ccx_expand::{ExpansionKind, KnotDimension, expand, recover_nodal, recover_results};
use ccx_model::{
    Boundary, Cload, Elastic, ElasticType, ElementType, Material, Model, NodalResults, Section,
};

// ---------------------------------------------------------------------------
// Deck helpers
// ---------------------------------------------------------------------------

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

struct RefMesh {
    nodes: Vec<(i32, [f64; 3])>,
    elements: Vec<(i32, u8, Vec<i32>)>,
}

fn parse_reference_mesh(lines: &[String]) -> RefMesh {
    let mut nodes = Vec::new();
    let mut elements = Vec::new();
    let mut section = 0;
    let mut current: Option<(i32, u8, Vec<i32>)> = None;
    for line in lines {
        if line.starts_with("    2C") {
            section = 1;
            continue;
        }
        if line.starts_with("    3C") {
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
                let id: i32 = line[3..13].trim().parse().unwrap();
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
                let id: i32 = line[3..13].trim().parse().unwrap();
                let code: u8 = line[13..18].trim().parse().unwrap();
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
    RefMesh { nodes, elements }
}

fn frd_code(etype: &ElementType) -> u8 {
    match etype {
        ElementType::C3D8 | ElementType::C3D8R | ElementType::C3D8I => 1,
        ElementType::C3D6 => 2,
        ElementType::C3D4 => 3,
        ElementType::C3D20 | ElementType::C3D20R => 4,
        ElementType::C3D15 => 5,
        ElementType::C3D10 => 6,
        _ => panic!("unexpected expanded type {etype:?}"),
    }
}

fn reorder(etype: &ElementType, kon: Vec<i32>) -> Vec<i32> {
    match etype {
        ElementType::C3D15 if kon.len() >= 15 => {
            let mut out = Vec::with_capacity(15);
            out.extend_from_slice(&kon[0..9]);
            out.push(kon[12]);
            out.extend_from_slice(&kon[13..15]);
            out.extend_from_slice(&kon[9..12]);
            out
        }
        ElementType::C3D20 | ElementType::C3D20R if kon.len() >= 20 => {
            let mut out = Vec::with_capacity(20);
            out.extend_from_slice(&kon[0..10]);
            out.push(kon[10]);
            out.push(kon[11]);
            out.extend_from_slice(&kon[16..19]);
            out.push(kon[19]);
            out.extend_from_slice(&kon[12..16]);
            out
        }
        _ => kon,
    }
}

/// Compare the expanded model against the `.frd` reference mesh.
fn assert_matches_reference(deck: &str) {
    let model = parse(deck);
    let expanded = expand(&model).unwrap_or_else(|e| panic!("{deck}: {e}"));
    let expected = parse_reference_mesh(&reference(deck));

    for (id, x) in &expected.nodes {
        let Some(&index) = expanded.model.node_map.get(id) else {
            panic!("{deck}: reference node {id} missing from the expanded model");
        };
        let got = expanded.model.nodes[index].x;
        for c in 0..3 {
            let tolerance = 2.0e-4 * x[c].abs().max(got[c].abs()) + 1.0e-9;
            assert!(
                (got[c] - x[c]).abs() <= tolerance,
                "{deck}: node {id} coordinate {c}: {} vs {}",
                got[c],
                x[c]
            );
        }
    }

    let mut got_elements = Vec::new();
    for element in &expanded.model.elements {
        // Skip pass-through elements that the reference does not store as
        // structural elements (none in these decks).
        let code = frd_code(&element.etype);
        let mut ids = Vec::with_capacity(element.nodes.len());
        for &node in &element.nodes {
            if node == ccx_model::MISSING_NODE {
                ids.push(0);
            } else {
                ids.push(expanded.model.nodes[node].id);
            }
        }
        got_elements.push((element.id, code, reorder(&element.etype, ids)));
    }
    got_elements.sort_by_key(|e| e.0);
    let mut expected_elements = expected.elements.clone();
    expected_elements.sort_by_key(|e| e.0);
    assert_eq!(
        got_elements, expected_elements,
        "{deck}: element ids, type codes and connectivity"
    );
}

/// Compare the expanded mesh with the numbering produced by `ccx-io`.
fn assert_matches_io(deck: &str) {
    let model = parse(deck);
    let expanded = expand(&model).unwrap();
    let mesh = ccx_io::build_output_mesh(&model, true);

    for out in &mesh.nodes {
        let Some(&index) = expanded.model.node_map.get(&out.id) else {
            panic!("{deck}: ccx-io node {} missing", out.id);
        };
        for c in 0..3 {
            assert!(
                (expanded.model.nodes[index].x[c] - out.x[c]).abs() < 1.0e-12,
                "{deck}: node {} coordinate {c}",
                out.id
            );
        }
    }
    let mut got: Vec<(i32, u8, Vec<i32>)> = Vec::new();
    for element in &expanded.model.elements {
        let mut ids = Vec::new();
        for &node in &element.nodes {
            ids.push(expanded.model.nodes[node].id);
        }
        got.push((
            element.id,
            frd_code(&element.etype),
            reorder(&element.etype, ids),
        ));
    }
    got.sort_by_key(|e| e.0);
    let mut expected: Vec<(i32, u8, Vec<i32>)> = mesh
        .elements
        .iter()
        .map(|e| (e.id, e.code, e.nodes.clone()))
        .collect();
    expected.sort_by_key(|e| e.0);
    assert_eq!(got, expected, "{deck}: element numbering vs ccx-io");
}

// ---------------------------------------------------------------------------
// Reference decks
// ---------------------------------------------------------------------------

#[test]
fn b31_matches_reference() {
    assert_matches_reference("b31");
}

#[test]
fn beamp_matches_reference() {
    assert_matches_reference("beamp");
}

#[test]
fn b32_matches_reference() {
    // `pendel` is a genuine B32 deck whose `.frd` stores the expanded
    // C3D20 mesh (unlike `simplebeam`, which only prints the 1-D mesh).
    assert_matches_reference("pendel");
}

#[test]
fn b32r_matches_reference() {
    // `boxprofile` is a B32R box-section deck with the expanded C3D20R mesh
    // in its `.frd` reference.
    assert_matches_reference("boxprofile");
}

#[test]
fn truss_matches_reference() {
    assert_matches_reference("truss");
}

#[test]
fn oneeltruss_matches_reference() {
    assert_matches_reference("oneeltruss");
}

#[test]
fn planestress4_matches_reference() {
    assert_matches_reference("planestress4");
}

#[test]
fn shell3_composite_matches_reference() {
    assert_matches_reference("shell3");
}

#[test]
fn b31_matches_ccx_io_numbering() {
    assert_matches_io("b31");
}

#[test]
fn beamp_matches_ccx_io_numbering() {
    assert_matches_io("beamp");
}

#[test]
fn truss_matches_ccx_io_numbering() {
    assert_matches_io("truss");
}

#[test]
fn oneeltruss_matches_ccx_io_numbering() {
    assert_matches_io("oneeltruss");
}

#[test]
fn planestress4_matches_ccx_io_numbering() {
    assert_matches_io("planestress4");
}

// ---------------------------------------------------------------------------
// Volume conservation
// ---------------------------------------------------------------------------

/// Volume of the 8 corner nodes of a brick (2x2x2 Gauss on the trilinear map).
fn hex_volume(model: &Model, element: &ccx_model::Element) -> f64 {
    let corners = [
        (-1.0, -1.0, -1.0),
        (1.0, -1.0, -1.0),
        (1.0, 1.0, -1.0),
        (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0),
        (1.0, -1.0, 1.0),
        (1.0, 1.0, 1.0),
        (-1.0, 1.0, 1.0),
    ];
    let x: Vec<[f64; 3]> = element.nodes[..8]
        .iter()
        .map(|&node| model.nodes[node].x)
        .collect();
    let g = 1.0 / 3.0_f64.sqrt();
    let mut volume = 0.0;
    for &xi in &[-g, g] {
        for &et in &[-g, g] {
            for &ze in &[-g, g] {
                let mut dxi = [[0.0; 3]; 8];
                for (i, (x0, y0, z0)) in corners.iter().enumerate() {
                    dxi[i][0] = x0 * (1.0 + et * corners[i].1) * (1.0 + ze * corners[i].2);
                    dxi[i][1] = (1.0 + xi * corners[i].0) * y0 * (1.0 + ze * corners[i].2);
                    dxi[i][2] = (1.0 + xi * corners[i].0) * (1.0 + et * corners[i].1) * z0;
                }
                let mut jac = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        jac[i][j] = (0..8).map(|k| dxi[k][j] * x[k][i]).sum::<f64>() / 8.0;
                    }
                }
                volume += ccx_model::det3(jac);
            }
        }
    }
    volume
}

fn expanded_volume(expanded: &ccx_expand::ExpandedModel) -> f64 {
    expanded
        .model
        .elements
        .iter()
        .filter(|e| e.nodes.len() >= 8)
        .map(|e| hex_volume(&expanded.model, e))
        .sum()
}

#[test]
fn b31_volume_is_conserved() {
    let expanded = expand(&parse("b31")).unwrap();
    let volume = expanded_volume(&expanded);
    // 10 elements of length 1, 0.25 x 0.25 section.
    assert!((volume - 0.625).abs() < 1.0e-10, "volume {volume}");
}

#[test]
fn b32r_volume_matches_simplebeam_reference() {
    // `../test/simplebeam.dat.ref` prints a total volume of 6.250000E-01 for
    // one B32R of length 10 and a 0.25 x 0.25 section.
    let expanded = expand(&parse("simplebeam")).unwrap();
    let volume = expanded_volume(&expanded);
    assert!((volume - 0.625).abs() < 1.0e-10, "volume {volume}");

    // The eight C3D20R corners must be the four nodes at each end; before the
    // `gen3dfrom1d.f` fix corners 2/3 (and 6/7) sat at z = 5.
    let element = expanded
        .model
        .elements
        .iter()
        .find(|e| e.etype == ElementType::C3D20R)
        .expect("expanded C3D20R");
    let mut z_corners: Vec<f64> = element.nodes[..8]
        .iter()
        .map(|&node| expanded.model.nodes[node].x[2])
        .collect();
    z_corners.sort_by(f64::total_cmp);
    assert_eq!(z_corners, [0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0]);
}

#[test]
fn b22_quadratic_connectivity_uses_the_third_station() {
    // No `B22` deck exists in `../test`; build the exact geometry of one
    // quadratic 2-D beam (nodes at z = 0, 5, 10) and check the expansion
    // produced by the `gen3dfrom1d.f` connectivity table.
    let mut model = Model::new();
    for (i, x) in [[0.0, 0.0, 0.0], [0.0, 0.0, 5.0], [0.0, 0.0, 10.0]]
        .iter()
        .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: [0.25, 0.25],
        shape: None,
        normal: None,
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model
        .add_element(1, ElementType::B22, vec![0, 1, 2])
        .unwrap();
    let expanded = expand(&model).unwrap();
    let volume = expanded_volume(&expanded);
    assert!((volume - 0.625).abs() < 1.0e-10, "volume {volume}");
    let element = &expanded.model.elements[0];
    assert_eq!(element.etype, ElementType::C3D20);
    let mut z_corners: Vec<f64> = element.nodes[..8]
        .iter()
        .map(|&node| expanded.model.nodes[node].x[2])
        .collect();
    z_corners.sort_by(f64::total_cmp);
    assert_eq!(z_corners, [0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0]);
}

#[test]
fn truss_volume_is_conserved() {
    let expanded = expand(&parse("truss")).unwrap();
    let volume = expanded_volume(&expanded);
    // Two members of length sqrt(50), square section of area 0.0625.
    let expected = 2.0 * 50.0_f64.sqrt() * 0.0625;
    assert!((volume - expected).abs() < 1.0e-10, "volume {volume}");
}

#[test]
fn planestress4_volume_is_conserved() {
    let expanded = expand(&parse("planestress4")).unwrap();
    let volume = expanded_volume(&expanded);
    // 1.0 x 1.0 plate, nodal thickness between 0.01 and 0.03.  The four
    // quadratic elements give an exact integrated volume of 0.0225.
    let expected = 0.0225;
    assert!((volume - expected).abs() < 1.0e-6, "volume {volume}");
}

#[test]
fn shell3_composite_volume_is_conserved() {
    let expanded = expand(&parse("shell3")).unwrap();
    let volume = expanded_volume(&expanded);
    // 1.0 x 0.1 plate, two layers of 0.01.
    let expected = 1.0 * 0.1 * 0.02;
    assert!((volume - expected).abs() < 1.0e-9, "volume {volume}");
}

// ---------------------------------------------------------------------------
// Knots and MPCs
// ---------------------------------------------------------------------------

#[test]
fn b31_rotational_boundary_generates_a_knot() {
    // `gen3dboun.f` turns the rotational part of `*BOUNDARY` into a knot.
    // b31 clamps node 1 with dofs 1..6, so exactly that node gets a knot and
    // the internal nodes stay continuous (no MPC).
    let expanded = expand(&parse("b31")).unwrap();
    let knot_nodes: Vec<_> = expanded
        .groups
        .iter()
        .filter(|group| group.knot.is_some())
        .map(|group| group.reference_node)
        .collect();
    assert_eq!(knot_nodes, vec![1]);
    assert!(!expanded.mpc.is_empty());
}

#[test]
fn truss_generates_hinge_and_mean_rotation_mpcs() {
    let expanded = expand(&parse("truss")).unwrap();
    let truss_groups = expanded
        .groups
        .iter()
        .filter(|g| g.kind == ExpansionKind::Truss)
        .count();
    assert_eq!(truss_groups, 4);
    // Three hinge equations plus one mean-rotation equation per group.
    assert_eq!(expanded.mpc.len(), 4 * truss_groups);
    for group in expanded
        .groups
        .iter()
        .filter(|g| g.kind == ExpansionKind::Truss)
    {
        assert!(group.knot.is_none());
        assert_eq!(group.nodes.len(), 8);
    }
    // `gen3dtruss.f` writes a dependent hinge dof that is also a master of
    // the mean-rotation MPC.  The expansion eliminates the pair jointly, so
    // the generated set must be acyclic: no dependent dof may appear as a
    // master.
    let dependent: Vec<(usize, usize)> = expanded
        .mpc
        .iter()
        .filter_map(|equation| equation.terms.first().map(|term| (term.node, term.dof)))
        .collect();
    for equation in &expanded.mpc {
        for term in equation.masters() {
            assert!(
                !dependent.contains(&(term.node, term.dof)),
                "cyclic truss MPC: ({}, {}) is both dependent and master",
                term.node,
                term.dof
            );
        }
    }
}

#[test]
fn plane_groups_get_mid_plane_constraints() {
    let expanded = expand(&parse("planestress4")).unwrap();
    assert!(!expanded.mpc.is_empty());
    // Every plane group has a middle node fixed in z (dof 2).
    let mut fixed = 0;
    for group in expanded
        .groups
        .iter()
        .filter(|g| g.kind == ExpansionKind::Plane)
    {
        let mid = group.nodes[1] as usize;
        if let Some(&node) = expanded.model.node_map.get(&(mid as i32))
            && expanded
                .model
                .initial_boundary
                .iter()
                .any(|b| b.node == node && b.first_dof <= 2 && b.last_dof >= 2)
        {
            fixed += 1;
        }
    }
    assert!(fixed > 0);
}

/// Two beams meeting at 90 degrees generate a knot.
#[test]
fn beam_knot_has_rigid_section_mpcs() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_node(3, [1.0, 1.0, 0.0]).unwrap();
    model.materials.push(Material {
        name: "EL".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: 2.1e5,
            poisson: 0.3,
            table: Vec::new(),
        }),
        ..Material::default()
    });
    model.sections.push(Section::Beam {
        elements: vec![0, 1],
        material: 0,
        orientation: None,
        thickness: [0.1, 0.1],
        shape: None,
        normal: Some([0.0, 0.0, 1.0]),
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model.add_element(1, ElementType::B31, vec![0, 1]).unwrap();
    model.add_element(2, ElementType::B31, vec![1, 2]).unwrap();
    let expanded = expand(&model).unwrap();
    let group = expanded.groups.iter().find(|g| g.source_node == 1).unwrap();
    let knot = group.knot.as_ref().expect("knot at the corner");
    assert!(matches!(
        knot.dimension,
        KnotDimension::Line | KnotDimension::Plane
    ));
    // Two beam groups meet at the corner, each with eight dependent nodes
    // and three equations per dependent node.
    assert_eq!(group.dependent_nodes.len(), 8);
    assert_eq!(
        expanded
            .groups
            .iter()
            .filter(|g| g.source_node == 1)
            .map(|g| g.dependent_nodes.len())
            .sum::<usize>(),
        16
    );
    assert_eq!(expanded.mpc.len(), 48);
    // Every knot equation is `u_dependent(dof) - u_reference(dof) + ... = 0`,
    // so a rigid translation is represented exactly (the expansion and
    // rotation terms carry the zero rigid-rotation value).
    let reference = expanded.model.node_map[&group.reference_node];
    for equation in &expanded.mpc {
        let dep = equation.terms[0];
        assert!((dep.coef - 1.0).abs() < 1.0e-15);
        assert!(
            equation
                .terms
                .iter()
                .any(|t| t.node == reference && t.dof == dep.dof && (t.coef + 1.0).abs() < 1.0e-15)
        );
    }
}

// ---------------------------------------------------------------------------
// Recovery round-trip
// ---------------------------------------------------------------------------

fn roundtrip(deck: &str, linear: bool) {
    let model = parse(deck);
    let expanded = expand(&model).unwrap();
    let a = [
        [1.0e-3, 2.0e-4, -1.0e-4],
        [-3.0e-4, 5.0e-4, 2.0e-4],
        [1.0e-4, -2.0e-4, 7.0e-4],
    ];
    let translate = [0.3, -0.2, 0.1];
    let u_expanded: Vec<[f64; 3]> = expanded
        .model
        .nodes
        .iter()
        .map(|node| {
            if linear {
                [
                    translate[0] + a[0][0] * node.x[1] + a[0][1] * node.x[2] + a[0][2] * node.x[0],
                    translate[1] + a[1][0] * node.x[1] + a[1][1] * node.x[2] + a[1][2] * node.x[0],
                    translate[2] + a[2][0] * node.x[1] + a[2][1] * node.x[2] + a[2][2] * node.x[0],
                ]
            } else {
                translate
            }
        })
        .collect();
    let recovered = recover_nodal(&model, &expanded, &u_expanded);
    for (node, value) in model.nodes.iter().zip(&recovered) {
        let expected = if linear {
            [
                translate[0] + a[0][0] * node.x[1] + a[0][1] * node.x[2] + a[0][2] * node.x[0],
                translate[1] + a[1][0] * node.x[1] + a[1][1] * node.x[2] + a[1][2] * node.x[0],
                translate[2] + a[2][0] * node.x[1] + a[2][1] * node.x[2] + a[2][2] * node.x[0],
            ]
        } else {
            translate
        };
        for c in 0..3 {
            assert!(
                (value[c] - expected[c]).abs() < 1.0e-9,
                "{deck}: node {} component {c}: {} vs {}",
                node.id,
                value[c],
                expected[c]
            );
        }
    }
}

#[test]
fn b31_recovery_roundtrip() {
    roundtrip("b31", true);
}

#[test]
fn truss_recovery_roundtrip() {
    roundtrip("truss", true);
}

#[test]
fn planestress4_recovery_roundtrip() {
    roundtrip("planestress4", true);
}

#[test]
fn shell3_recovery_roundtrip_constant() {
    roundtrip("shell3", false);
}

#[test]
fn recover_results_maps_all_vectors() {
    let model = parse("b31");
    let expanded = expand(&model).unwrap();
    let nodal = NodalResults {
        displacements: vec![[1.0, 2.0, 3.0]; expanded.model.nodes.len()],
        reactions: vec![[4.0, 5.0, 6.0]; expanded.model.nodes.len()],
        velocities: vec![[0.1, 0.2, 0.3]; expanded.model.nodes.len()],
        accelerations: vec![[0.4, 0.5, 0.6]; expanded.model.nodes.len()],
        temperatures: vec![7.0; expanded.model.nodes.len()],
    };
    let recovered = recover_results(&model, &expanded, &nodal);
    assert_eq!(recovered.displacements.len(), model.nodes.len());
    assert!(
        recovered
            .displacements
            .iter()
            .all(|u| *u == [1.0, 2.0, 3.0])
    );
    assert!(
        recovered
            .temperatures
            .iter()
            .all(|t| (*t - 7.0).abs() < 1e-12)
    );
}

// ---------------------------------------------------------------------------
// Loads / BCs / pass-through
// ---------------------------------------------------------------------------

#[test]
fn beamp_solids_are_passed_through() {
    let model = parse("beamp");
    let expanded = expand(&model).unwrap();
    assert_eq!(expanded.model.elements.len(), model.elements.len());
    assert!(expanded.groups.is_empty());
    assert!(expanded.mpc.is_empty());
    for (source, mapped) in model.elements.iter().zip(&expanded.mapping.element) {
        assert!(mapped.kind.is_none());
        assert_eq!(mapped.expanded.len(), 1);
        let element = &expanded.model.elements[mapped.expanded[0]];
        assert_eq!(element.etype, source.etype);
    }
}

#[test]
fn clamp_and_load_are_mapped_to_the_expanded_nodes() {
    let mut model = parse("b31");
    let step = model.steps.first_mut().unwrap();
    step.cload = vec![Cload {
        node: 10,
        dof: 0,
        value: 1.0,
    }];
    step.boundary = vec![Boundary {
        node: 0,
        first_dof: 0,
        last_dof: 2,
        value: 0.0,
        explicit_value: true,
    }];
    let expanded = expand(&model).unwrap();
    let step = expanded.model.steps.first().unwrap();
    let total: f64 = step
        .cload
        .iter()
        .filter(|c| c.dof == 0)
        .map(|c| c.value)
        .sum();
    assert!((total - 1.0).abs() < 1.0e-12);
    assert!(!step.boundary.is_empty());
    // All mapped nodes exist.
    for cload in &step.cload {
        assert!(cload.node < expanded.model.nodes.len());
    }
    for boundary in &step.boundary {
        assert!(boundary.node < expanded.model.nodes.len());
    }
}

// ---------------------------------------------------------------------------
// Error cases
// ---------------------------------------------------------------------------

#[test]
fn unknown_connectivity_node_is_an_error() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_element(1, ElementType::B31, vec![0, 42]).unwrap();
    model.materials.push(Material::default());
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: [0.1, 0.1],
        shape: None,
        normal: None,
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    assert!(expand(&model).is_err());
}

#[test]
fn zero_beam_thickness_is_an_error() {
    let mut model = Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.materials.push(Material::default());
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: [0.0, 0.0],
        shape: None,
        normal: None,
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model.add_element(1, ElementType::B31, vec![0, 1]).unwrap();
    assert!(expand(&model).is_err());
}

#[test]
fn missing_section_uses_the_calculix_default() {
    let mut model = Model::new();
    for (i, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model
        .add_element(1, ElementType::CPS4, vec![0, 1, 2, 3])
        .unwrap();
    let expanded = expand(&model).unwrap();
    // Default plane thickness = 1.
    let volume = expanded_volume(&expanded);
    assert!((volume - 1.0).abs() < 1.0e-12, "volume {volume}");
}

// ---------------------------------------------------------------------------
// Axisymmetric and plane-strain geometry
// ---------------------------------------------------------------------------

fn cax4_model() -> Model {
    let mut model = Model::new();
    for (i, x) in [
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        // Ignored by CalculiX for CAX: the sector is fixed at 2 degrees.
        thickness: Some(1.57),
    });
    model
        .add_element(1, ElementType::CAX4, vec![0, 1, 2, 3])
        .unwrap();
    model
}

#[test]
fn axisymmetric_expansion_uses_the_fixed_two_degree_sector() {
    let model = cax4_model();
    let expanded = expand(&model).unwrap();
    let half = std::f64::consts::PI / 180.0;
    // First group starts at id 5 (four original nodes).
    let node = |id: i32| expanded.model.nodes[expanded.model.node_map[&id]].x;
    let bottom = node(5);
    let middle = node(6);
    let top = node(7);
    assert!((bottom[0] - 1.0 * half.cos()).abs() < 1.0e-12);
    assert!((bottom[2] + 1.0 * half.sin()).abs() < 1.0e-12);
    assert!(
        (0..3)
            .map(|c| (middle[c] - [1.0, 0.0, 0.0][c]).abs())
            .sum::<f64>()
            < 1.0e-12
    );
    assert!((top[0] - 1.0 * half.cos()).abs() < 1.0e-12);
    assert!((top[2] - 1.0 * half.sin()).abs() < 1.0e-12);
}

#[test]
fn plane_strain_ties_the_side_planes_to_the_middle_plane() {
    let mut model = Model::new();
    for (i, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: Some(0.2),
    });
    model
        .add_element(1, ElementType::CPE4, vec![0, 1, 2, 3])
        .unwrap();
    let expanded = expand(&model).unwrap();
    // Every face-node z dof has an equation tied to the middle-plane z dof.
    let mut z_equations = 0;
    for equation in &expanded.mpc {
        let dep = equation.terms[0];
        if dep.dof == 2 && equation.terms.len() == 2 {
            let master = equation.terms[1];
            let master_node = expanded.model.nodes[master.node].id;
            if expanded
                .model
                .initial_boundary
                .iter()
                .any(|b| b.node == master.node && b.first_dof <= 2 && b.last_dof >= 2)
            {
                let _ = master_node;
                z_equations += 1;
            }
        }
    }
    assert!(z_equations >= 8, "z equations: {z_equations}");
}

#[test]
fn shell3_recovery_roundtrip_linear() {
    roundtrip("shell3", true);
}

#[test]
fn element_parent_map_is_complete() {
    let model = parse("b31");
    let expanded = expand(&model).unwrap();
    assert_eq!(
        expanded.mapping.element_parent.len(),
        expanded.model.elements.len()
    );
    for (source, entry) in expanded.mapping.element.iter().enumerate() {
        for &slot in &entry.expanded {
            assert_eq!(expanded.mapping.element_parent[slot], source);
        }
    }
}

// ---------------------------------------------------------------------------
// Family coverage
// ---------------------------------------------------------------------------

fn plane_nodes(etype: &ElementType) -> Vec<[f64; 3]> {
    let scale = if matches!(etype.family(), ccx_model::ElementFamily::Axisymmetric) {
        1.0
    } else {
        0.0
    };
    let base = [
        [scale, 0.0, 0.0],
        [1.0 + scale, 0.0, 0.0],
        [1.0 + scale, 1.0, 0.0],
        [scale, 1.0, 0.0],
        [0.5 + scale, 0.0, 0.0],
        [1.0 + scale, 0.5, 0.0],
        [0.5 + scale, 1.0, 0.0],
        [scale, 0.5, 0.0],
        [0.5 + scale, 0.5, 0.0],
    ];
    let n = etype.nodes();
    let mut out: Vec<[f64; 3]> = base[..n].to_vec();
    if n == 3 {
        out = vec![base[0], base[1], base[2]];
    } else if n == 6 {
        out = vec![base[0], base[1], base[2], base[4], base[8], base[7]];
    } else if n == 8 {
        out = base[..8].to_vec();
    }
    out
}

fn minimal_model(etype: ElementType) -> Model {
    let family = etype.family();
    let (coords, section) = match family {
        ccx_model::ElementFamily::Beam | ccx_model::ElementFamily::Truss => {
            let n = etype.nodes();
            let coords = if n == 3 {
                vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]]
            } else {
                vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
            };
            let section = if matches!(family, ccx_model::ElementFamily::Beam) {
                Section::Beam {
                    elements: vec![0],
                    material: 0,
                    orientation: None,
                    thickness: [0.1, 0.1],
                    shape: None,
                    normal: Some([0.0, 0.0, 1.0]),
                    offset: [0.0, 0.0],
                    nodal_thickness: false,
                    general_props: None,
                }
            } else {
                Section::Solid {
                    elements: vec![0],
                    material: 0,
                    orientation: None,
                    thickness: Some(0.01),
                }
            };
            (coords, section)
        }
        ccx_model::ElementFamily::Shell | ccx_model::ElementFamily::Membrane => {
            let coords = plane_nodes(&etype);
            let section = if matches!(family, ccx_model::ElementFamily::Shell) {
                Section::Shell {
                    elements: vec![0],
                    material: 0,
                    orientation: None,
                    thickness: 0.01,
                    offset: 0.0,
                    nodal_thickness: false,
                    layers: Vec::new(),
                }
            } else {
                Section::Membrane {
                    elements: vec![0],
                    material: 0,
                    orientation: None,
                    thickness: 0.01,
                    offset: 0.0,
                    nodal_thickness: false,
                    layers: Vec::new(),
                }
            };
            (coords, section)
        }
        _ => {
            let coords = plane_nodes(&etype);
            (
                coords,
                Section::Solid {
                    elements: vec![0],
                    material: 0,
                    orientation: None,
                    thickness: Some(0.1),
                },
            )
        }
    };
    let mut model = Model::new();
    for (i, x) in coords.iter().enumerate() {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(section);
    model
        .add_element(1, etype.clone(), (0..coords.len()).collect())
        .unwrap();
    model
}

#[test]
fn every_expandable_family_maps_to_the_calculix_target() {
    use ElementType::*;
    let cases = [
        (CPS3, C3D6),
        (CPS4, C3D8),
        (CPS4R, C3D8R),
        (CPS6, C3D15),
        (CPS8, C3D20),
        (CPS8R, C3D20R),
        (CPE3, C3D6),
        (CPE4, C3D8),
        (CPE4R, C3D8R),
        (CPE6, C3D15),
        (CPE8, C3D20),
        (CPE8R, C3D20R),
        (CAX3, C3D6),
        (CAX4, C3D8),
        (CAX4R, C3D8R),
        (CAX6, C3D15),
        (CAX8, C3D20),
        (CAX8R, C3D20R),
        (M3D3, C3D6),
        (M3D4, C3D8),
        (M3D4R, C3D8R),
        (M3D6, C3D15),
        (M3D8, C3D20),
        (M3D8R, C3D20R),
        (S3, C3D6),
        (S4, C3D8I),
        (S4R, C3D8R),
        (S6, C3D15),
        (S8, C3D20),
        (S8R, C3D20R),
        (B31, C3D8I),
        (B31R, C3D8R),
        (B32, C3D20),
        (B32R, C3D20R),
        (T3D2, C3D8I),
        (T3D3, C3D20),
    ];
    for (source, target) in cases {
        let expanded =
            expand(&minimal_model(source.clone())).unwrap_or_else(|e| panic!("{source:?}: {e}"));
        let solid: Vec<_> = expanded
            .model
            .elements
            .iter()
            .filter(|element| element.etype != source)
            .collect();
        assert_eq!(solid.len(), 1, "{source:?}: expanded element count");
        assert_eq!(solid[0].etype, target, "{source:?}");
    }
}

#[test]
fn solid_families_are_passed_through() {
    use ElementType::*;
    let coords = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    for etype in [C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10, C3D15, C3D20, C3D20R] {
        let mut model = Model::new();
        let n = etype.nodes();
        for i in 0..n {
            let x = coords[i % coords.len()];
            model.add_node(i as i32 + 1, x).unwrap();
        }
        model
            .add_element(1, etype.clone(), (0..n).collect())
            .unwrap();
        let expanded = expand(&model).unwrap();
        assert_eq!(expanded.model.elements.len(), 1, "{etype:?}");
        assert_eq!(expanded.model.elements[0].etype, etype);
        assert!(expanded.groups.is_empty());
    }
}

#[test]
fn degenerate_element_is_an_error() {
    let mut model = Model::new();
    for (i, x) in [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        .iter()
        .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: Some(1.0),
    });
    model
        .add_element(1, ElementType::CPS3, vec![0, 1, 2])
        .unwrap();
    assert!(matches!(
        expand(&model),
        Err(ccx_expand::ExpandError::Degenerate { .. })
    ));
}

#[test]
fn shell_layers_get_local_orientation_frames() {
    let expanded = expand(&parse("shell3")).unwrap();
    // One frame per shell element (both layers share the same identity
    // section orientation, so `neworien` reuses it).
    assert_eq!(expanded.model.orientations.len(), 4);
    for orientation in &expanded.model.orientations {
        let matrix = orientation.matrix();
        for i in 0..3 {
            for j in 0..3 {
                let dot = (0..3).map(|k| matrix[k][i] * matrix[k][j]).sum::<f64>();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot - expected).abs() < 1.0e-12);
            }
        }
    }
}

#[test]
fn expanded_beam_is_connected_to_a_solid_node() {
    let mut model = Model::new();
    for (i, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [0.5, 0.0, 2.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    model.materials.push(Material::default());
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model.sections.push(Section::Beam {
        elements: vec![1],
        material: 0,
        orientation: None,
        thickness: [0.1, 0.1],
        shape: None,
        normal: None,
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model
        .add_element(1, ElementType::C3D8, (0..8).collect())
        .unwrap();
    model.add_element(2, ElementType::B31, vec![7, 8]).unwrap();
    let expanded = expand(&model).unwrap();
    // `gen3dconnect.f`: the beam's four corner nodes are tied to the
    // non-expanded solid node in all three directions.
    let connections: Vec<_> = expanded
        .mpc
        .iter()
        .filter(|equation| equation.terms.len() == 5)
        .collect();
    assert_eq!(connections.len(), 3);
    for equation in connections {
        assert!((equation.terms[0].coef - 1.0).abs() < 1.0e-15);
        assert!(equation.terms.iter().any(|t| t.coef == -4.0));
    }
}

#[test]
fn expanded_models_validate() {
    for deck in [
        "b31",
        "beamp",
        "truss",
        "oneeltruss",
        "planestress4",
        "shell3",
    ] {
        let expanded = expand(&parse(deck)).unwrap();
        expanded
            .model
            .validate()
            .unwrap_or_else(|e| panic!("{deck}: {e}"));
        assert_eq!(expanded.parent.len(), expanded.model.nodes.len());
        assert_eq!(expanded.original_ids.len(), expanded.model.nodes.len());
        for (index, parent) in expanded.parent.iter().enumerate() {
            let parent = parent.unwrap_or_else(|| panic!("{deck}: node {index} has no parent"));
            assert!(
                parent < expanded.original_ids.len().max(1) || parent < parse(deck).nodes.len()
            );
        }
    }
}

#[test]
fn shell_pressure_is_mapped_to_the_expanded_layers() {
    let expanded = expand(&parse("shell3")).unwrap();
    let step = expanded.model.steps.first().unwrap();
    let mut layers = 0;
    for dload in &step.dload {
        if let ccx_model::Dload::Pressure { faces, magnitude } = dload {
            // The source pressure magnitude is kept; only the outer layer
            // brick receives it (not every layer interface).
            assert!((*magnitude + 0.1).abs() < 1.0e-15);
            assert!(!faces.is_empty());
            for &(element, face) in faces {
                assert!(element < expanded.model.elements.len());
                // `P` (SPOS) maps to the top face of the expanded brick.
                assert_eq!(face, ccx_model::FaceLabel::S(2));
                assert_eq!(expanded.model.elements[element].etype, ElementType::C3D20R);
                layers += 1;
            }
        }
    }
    // Two source elements with a pressure; each applies to the outer layer
    // brick only (not to every layer interface).
    assert_eq!(layers, 2);
}

#[test]
fn element_sets_cover_all_expanded_layers() {
    let expanded = expand(&parse("shell3")).unwrap();
    let set = expanded.model.element_sets.get("EALL").expect("Eall");
    assert_eq!(set.len(), expanded.model.elements.len());
}

#[test]
fn shell_normal_card_drives_the_expanded_group_normal() {
    // `shellnor` supplies *NORMAL values for element 1 at nodes 1/4/8.  The
    // expansion must use the user normal instead of the geometric one
    // (`gen3dnor.f`, `normals.f`).
    let model = parse("shellnor");
    let expanded = expand(&model).unwrap();
    for (&(element, node), &normal) in &model.shell_normals {
        let local = model.elements[element]
            .nodes
            .iter()
            .position(|&n| n == node)
            .expect("local node");
        let group_index = expanded.mapping.element[element]
            .local_nodes
            .get(local)
            .and_then(|nodes| nodes.first())
            .and_then(|&expanded_node| {
                expanded.groups.iter().position(|group| {
                    expanded
                        .model
                        .nodes
                        .get(expanded_node)
                        .is_some_and(|_| group.elements.contains(&element))
                })
            })
            .or_else(|| {
                expanded
                    .groups
                    .iter()
                    .position(|group| group.elements.contains(&element))
            })
            .expect("group of element");
        let group = &expanded.groups[group_index];
        assert!(
            group.normal[0] * normal[0] + group.normal[1] * normal[1] + group.normal[2] * normal[2]
                > 0.99,
            "element {element} node {node}: group normal {:?} vs *NORMAL {:?}",
            group.normal,
            normal
        );
    }
}

#[test]
fn expanded_elements_record_their_provenance() {
    // Composite shell: one record per layer brick, same source element, the
    // layer thickness and the reference shell normal.
    let shell = expand(&parse("shell3")).unwrap();
    let mut layers = std::collections::BTreeMap::new();
    for (slot, element) in shell.model.elements.iter().enumerate() {
        let origin = shell
            .model
            .expansion_origin(slot)
            .unwrap_or_else(|| panic!("shell3 slot {slot} has no origin"));
        assert_eq!(origin.provenance, ccx_model::ExpansionProvenance::Shell);
        assert!(origin.thickness > 0.0);
        assert!(origin.normal.is_some());
        assert!(origin.source_element < 4);
        let _ = element;
        *layers.entry(origin.source_element).or_insert(0) += 1;
    }
    for count in layers.values() {
        assert_eq!(*count, 2, "composite shell layer count");
    }

    // Membrane: thickness and normal are available for the solver.
    let membrane = expand(&parse("membrane1")).unwrap();
    for (slot, _) in membrane.model.elements.iter().enumerate() {
        let origin = membrane
            .model
            .expansion_origin(slot)
            .expect("membrane origin");
        assert_eq!(origin.provenance, ccx_model::ExpansionProvenance::Membrane);
        assert!((origin.thickness - 0.01).abs() < 1.0e-14);
        assert!(origin.normal.is_some());
    }
}

#[test]
fn composite_knot_ties_every_layer_node() {
    let expanded = expand(&parse("shell3")).unwrap();
    let mut checked = 0;
    for group in expanded.groups.iter().filter(|g| g.composite) {
        let Some(knot) = &group.knot else {
            continue;
        };
        assert_ne!(knot.rotational_node, 0);
        for &id in group.nodes.iter().skip(3) {
            let Some(&index) = expanded.model.node_map.get(&id) else {
                continue;
            };
            assert!(
                expanded
                    .mpc
                    .iter()
                    .any(|equation| equation.terms.iter().any(|term| term.node == index)),
                "composite layer node {id} is not tied by the rigid link"
            );
        }
        checked += 1;
    }
    assert!(checked > 0, "shell3 must generate composite knots");
}
