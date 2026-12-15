//! Interpolation and `*BOUNDARY` generation tests.

mod common;

use ccx_model::{ElementType, Model};
use ccx_submodel::{
    FrdField, SubmodelError, boundary_from_field, interpolate_displacements,
    interpolate_temperatures, read_frd_field,
};

use common::{
    Dataset, assert_close, assert_vec_close, build_model, frd_text, reference_path, temp_path,
};

use std::collections::HashMap;

/// Linear displacement field `u(x) = [1 + 2x, -3 + 0.5y + z, 4 - x + 2z]`
/// and temperature field `T(x) = 10 + x - 2y + 3z`, both exactly
/// representable by the isoparametric interpolation of every supported
/// element.
fn linear_displacement(x: [f64; 3]) -> [f64; 3] {
    [
        1.0 + 2.0 * x[0],
        -3.0 + 0.5 * x[1] + x[2],
        4.0 - x[0] + 2.0 * x[2],
    ]
}

fn linear_temperature(x: [f64; 3]) -> f64 {
    10.0 + x[0] - 2.0 * x[1] + 3.0 * x[2]
}

fn field_from_nodes(nodes: &[(i32, [f64; 3])]) -> FrdField {
    let mut displacements = HashMap::new();
    let mut temperatures = HashMap::new();
    for (id, x) in nodes {
        displacements.insert(*id, linear_displacement(*x));
        temperatures.insert(*id, linear_temperature(*x));
    }
    FrdField {
        step: 1,
        time: 1.0,
        displacements,
        temperatures,
    }
}

fn unit_hex_nodes() -> Vec<(i32, [f64; 3])> {
    vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [0.0, 0.0, 1.0]),
        (6, [1.0, 0.0, 1.0]),
        (7, [1.0, 1.0, 1.0]),
        (8, [0.0, 1.0, 1.0]),
    ]
}

#[test]
fn linear_field_on_c3d8_is_exact_at_interior_query_nodes() {
    // The element uses nodes 1..8; nodes 101/102 are only query points and
    // are not referenced by any element.
    let mut nodes = unit_hex_nodes();
    nodes.push((101, [0.3, 0.4, 0.6]));
    nodes.push((102, [0.9, 0.1, 0.2]));
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = field_from_nodes(&unit_hex_nodes());

    let displacements = interpolate_displacements(&model, &field, 1e-10).unwrap();
    let temperatures = interpolate_temperatures(&model, &field, 1e-10).unwrap();
    assert_eq!(displacements.len(), model.nodes.len());
    assert_eq!(temperatures.len(), model.nodes.len());

    for (index, (_, x)) in nodes.iter().enumerate() {
        assert_vec_close(displacements[index], linear_displacement(*x), 1e-12);
        assert_close(
            temperatures[index].expect("inside the mesh"),
            linear_temperature(*x),
            1e-12,
        );
    }
}

#[test]
fn linear_field_on_cps4_is_exact() {
    let nodes = vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [2.0, 0.0, 0.0]),
        (3, [2.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (101, [0.3, 0.7, 0.0]),
        (102, [1.9, 0.05, 0.0]),
        (103, [0.5, 0.5, 5.0]), // z is ignored for 2D elements
    ];
    let model = build_model(&nodes, ElementType::CPS4, &[0, 1, 2, 3]);
    let field = field_from_nodes(&nodes[..4]);

    let displacements = interpolate_displacements(&model, &field, 1e-10).unwrap();
    let temperatures = interpolate_temperatures(&model, &field, 1e-10).unwrap();
    for (index, (_, x)) in nodes.iter().enumerate() {
        let expected = linear_displacement([x[0], x[1], 0.0]);
        assert_vec_close(displacements[index], expected, 1e-12);
        assert_close(
            temperatures[index].expect("inside the mesh"),
            linear_temperature([x[0], x[1], 0.0]),
            1e-12,
        );
    }
}

#[test]
fn reference_oneel_field_is_reproduced_at_the_mesh_nodes() {
    // Build the C3D8 of test/oneel.frd.ref and interpolate the reference
    // displacements at its own nodes: the isoparametric shape functions must
    // return the nodal values (Kronecker delta property).
    let nodes = unit_hex_nodes();
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = read_frd_field(&reference_path("oneel.frd.ref"), 1).unwrap();
    let displacements = interpolate_displacements(&model, &field, 1e-12).unwrap();
    for (index, (id, _)) in nodes.iter().enumerate() {
        let expected = field.displacements[id];
        assert_vec_close(displacements[index], expected, 1e-18);

        // Determinism: a second call gives bit-identical values.
        let again = interpolate_displacements(&model, &field, 1e-12).unwrap();
        assert_eq!(again[index], displacements[index]);
    }
}

#[test]
fn nodes_outside_the_mesh_are_reported_not_zeroed() {
    let mut nodes = unit_hex_nodes();
    nodes.push((101, [2.0, 0.5, 0.5]));
    nodes.push((102, [0.5, 0.5, -0.5]));
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = field_from_nodes(&unit_hex_nodes());

    let displacements = interpolate_displacements(&model, &field, 1e-9).unwrap();
    let temperatures = interpolate_temperatures(&model, &field, 1e-9).unwrap();
    for index in [8, 9] {
        assert_eq!(displacements[index], [-1.0; 3]);
        assert_eq!(temperatures[index], None);
    }

    match boundary_from_field(&model, &field, 1e-9) {
        Err(SubmodelError::NodeOutsideMesh { node, .. }) => assert_eq!(node, 101),
        other => panic!("expected NodeOutsideMesh, got {other:?}"),
    }
}

#[test]
fn tolerance_accepts_a_point_slightly_outside_but_not_far_away() {
    let mut nodes = unit_hex_nodes();
    nodes.push((101, [1.0 + 1e-9, 0.5, 0.5]));
    nodes.push((102, [1.0 + 1e-3, 0.5, 0.5]));
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = field_from_nodes(&unit_hex_nodes());

    let close = interpolate_displacements(&model, &field, 1e-6).unwrap();
    // Controlled extrapolation within the tolerance follows the linear field.
    assert_vec_close(close[8], linear_displacement(nodes[8].1), 1e-8);
    assert_eq!(close[9], [-1.0; 3]);
}

#[test]
fn temperatures_are_interpolated_and_required() {
    let nodes = unit_hex_nodes();
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = field_from_nodes(&nodes);
    let temperatures = interpolate_temperatures(&model, &field, 0.0).unwrap();
    for (index, (_, x)) in nodes.iter().enumerate() {
        assert_close(temperatures[index].unwrap(), linear_temperature(*x), 1e-12);
    }

    let without_temperature = FrdField {
        temperatures: HashMap::new(),
        ..field
    };
    assert!(matches!(
        interpolate_temperatures(&model, &without_temperature, 0.0),
        Err(SubmodelError::NoTemperatures { step: 1 })
    ));
}

#[test]
fn missing_nodal_data_is_an_error() {
    let nodes = unit_hex_nodes();
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let mut field = field_from_nodes(&nodes);
    field.displacements.remove(&7);
    match interpolate_displacements(&model, &field, 0.0) {
        Err(SubmodelError::MissingDisplacement { node, .. }) => assert_eq!(node, 7),
        other => panic!("expected MissingDisplacement, got {other:?}"),
    }
}

#[test]
fn boundary_from_field_prescribes_dofs_1_to_3_with_the_interpolated_values() {
    let nodes = vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [2.0, 0.0, 0.0]),
        (3, [2.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
    ];
    let model = build_model(&nodes, ElementType::CPS4, &[0, 1, 2, 3]);
    let field = field_from_nodes(&nodes);

    let boundaries = boundary_from_field(&model, &field, 0.0).unwrap();
    assert_eq!(boundaries.len(), 3 * nodes.len());
    for (node_index, (_, x)) in nodes.iter().enumerate() {
        let expected = linear_displacement([x[0], x[1], 0.0]);
        for dof in 0..3 {
            let boundary = boundaries[node_index * 3 + dof];
            assert_eq!(boundary.node, node_index);
            assert_eq!(boundary.first_dof, dof);
            assert_eq!(boundary.last_dof, dof);
            assert!(boundary.explicit_value);
            assert_close(boundary.value, expected[dof], 1e-12);
        }
    }
}

#[test]
fn c3d4_and_c3d6_are_located_and_interpolated() {
    // C3D4 with an interior query node.
    let tet_nodes = vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (101, [0.2, 0.3, 0.1]),
    ];
    let tet_model = build_model(&tet_nodes, ElementType::C3D4, &[0, 1, 2, 3]);
    let tet_field = field_from_nodes(&tet_nodes[..4]);
    let tet = interpolate_displacements(&tet_model, &tet_field, 1e-12).unwrap();
    assert_vec_close(tet[4], linear_displacement(tet_nodes[4].1), 1e-12);

    // C3D6 (wedge) with an interior query node, unit prism.
    let wedge_nodes = vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, [1.0, 0.0, 1.0]),
        (6, [0.0, 1.0, 1.0]),
        (101, [0.2, 0.3, 0.4]),
    ];
    let wedge_model = build_model(&wedge_nodes, ElementType::C3D6, &[0, 1, 2, 3, 4, 5]);
    let wedge_field = field_from_nodes(&wedge_nodes[..6]);
    let wedge = interpolate_displacements(&wedge_model, &wedge_field, 1e-12).unwrap();
    assert_vec_close(wedge[6], linear_displacement(wedge_nodes[6].1), 1e-12);
}

#[test]
fn quadratic_elements_reproduce_a_linear_field() {
    // C3D10 tetrahedron: corners plus mid-side nodes.
    let tetra_nodes = vec![
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, [0.5, 0.0, 0.0]),
        (6, [0.5, 0.5, 0.0]),
        (7, [0.0, 0.5, 0.0]),
        (8, [0.0, 0.0, 0.5]),
        (9, [0.5, 0.0, 0.5]),
        (10, [0.0, 0.5, 0.5]),
        (101, [0.15, 0.2, 0.3]),
    ];
    let tetra_model = build_model(
        &tetra_nodes,
        ElementType::C3D10,
        &(0..10).collect::<Vec<_>>(),
    );
    let tetra_field = field_from_nodes(&tetra_nodes[..10]);
    let tetra = interpolate_displacements(&tetra_model, &tetra_field, 1e-12).unwrap();
    assert_vec_close(tetra[10], linear_displacement(tetra_nodes[10].1), 1e-11);
}

#[test]
fn models_without_supported_elements_are_reported() {
    let nodes = vec![(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0])];
    let model = build_model(&nodes, ElementType::T3D2, &[0, 1]);
    let field = FrdField {
        step: 1,
        time: 1.0,
        displacements: HashMap::from([(1, [0.0; 3]), (2, [0.0; 3])]),
        temperatures: HashMap::new(),
    };
    assert!(matches!(
        interpolate_displacements(&model, &field, 0.0),
        Err(SubmodelError::NoSupportedElements)
    ));
}

#[test]
fn an_empty_displacement_block_is_reported() {
    let nodes = unit_hex_nodes();
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = FrdField {
        step: 3,
        time: 1.0,
        displacements: HashMap::new(),
        temperatures: HashMap::from([(1, 20.0)]),
    };
    assert!(matches!(
        interpolate_displacements(&model, &field, 0.0),
        Err(SubmodelError::NoDisplacements { step: 3 })
    ));
}

#[test]
fn interpolation_is_deterministic() {
    let mut nodes = unit_hex_nodes();
    nodes.push((101, [0.31, 0.42, 0.53]));
    let model: Model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let field = field_from_nodes(&unit_hex_nodes());
    let first = interpolate_displacements(&model, &field, 1e-9).unwrap();
    let second = interpolate_displacements(&model, &field, 1e-9).unwrap();
    assert_eq!(first, second);
    let boundaries = boundary_from_field(&model, &field, 1e-9).unwrap();
    let again = boundary_from_field(&model, &field, 1e-9).unwrap();
    assert_eq!(boundaries, again);
}

#[test]
fn synthetic_frd_round_trip_through_interpolation() {
    // Read a synthetic FRD file whose node ids match the model and check the
    // values, exercising the reader and the interpolator together.
    let nodes = unit_hex_nodes();
    let model = build_model(&nodes, ElementType::C3D8, &[0, 1, 2, 3, 4, 5, 6, 7]);
    let text = frd_text(
        &nodes,
        &[
            Dataset {
                step: 1,
                name: "DISP",
                time: 1.0,
                records: nodes
                    .iter()
                    .map(|(id, x)| (*id, linear_displacement(*x).to_vec()))
                    .collect(),
            },
            Dataset {
                step: 1,
                name: "NDTEMP",
                time: 1.0,
                records: nodes
                    .iter()
                    .map(|(id, x)| (*id, vec![linear_temperature(*x)]))
                    .collect(),
            },
        ],
    );
    let path = temp_path("round-trip.frd");
    std::fs::write(&path, text).unwrap();
    let read = read_frd_field(&path, 1).unwrap();
    let displacements = interpolate_displacements(&model, &read, 0.0).unwrap();
    let temperatures = interpolate_temperatures(&model, &read, 0.0).unwrap();
    for (index, (_, x)) in nodes.iter().enumerate() {
        assert_vec_close(displacements[index], linear_displacement(*x), 1e-10);
        assert_close(temperatures[index].unwrap(), linear_temperature(*x), 1e-10);
    }
    let _ = std::fs::remove_file(&path);
}

// ---------------------------------------------------------------------------
// Every supported interpolation kind, on an affine (well-shaped) element
// ---------------------------------------------------------------------------

/// Natural coordinates of the nodes, in INP connectivity order.
fn ref_coords(name: &str) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    match name {
        "hex8" => out.extend_from_slice(&[
            [-1.0, -1.0, -1.0],
            [1.0, -1.0, -1.0],
            [1.0, 1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
            [1.0, -1.0, 1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0],
        ]),
        "hex20" => {
            out.extend(ref_coords("hex8"));
            out.extend_from_slice(&[
                [0.0, -1.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [-1.0, 0.0, -1.0],
                [0.0, -1.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [-1.0, 0.0, 1.0],
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ]);
        }
        "tet4" => out.extend_from_slice(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]),
        "tet10" => {
            out.extend(ref_coords("tet4"));
            out.extend_from_slice(&[
                [0.5, 0.0, 0.0],
                [0.5, 0.5, 0.0],
                [0.0, 0.5, 0.0],
                [0.0, 0.0, 0.5],
                [0.5, 0.0, 0.5],
                [0.0, 0.5, 0.5],
            ]);
        }
        "wedge6" => out.extend_from_slice(&[
            [0.0, 0.0, -1.0],
            [1.0, 0.0, -1.0],
            [0.0, 1.0, -1.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ]),
        "wedge15" => {
            out.extend(ref_coords("wedge6"));
            out.extend_from_slice(&[
                [0.5, 0.0, -1.0],
                [0.5, 0.5, -1.0],
                [0.0, 0.5, -1.0],
                [0.5, 0.0, 1.0],
                [0.5, 0.5, 1.0],
                [0.0, 0.5, 1.0],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            ]);
        }
        "tri3" => out.extend_from_slice(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        "tri6" => {
            out.extend(ref_coords("tri3"));
            out.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
        }
        "quad4" => out.extend_from_slice(&[
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ]),
        "quad8" => {
            out.extend(ref_coords("quad4"));
            out.extend_from_slice(&[
                [0.0, -1.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [-1.0, 0.0, 0.0],
            ]);
        }
        other => panic!("unknown reference element {other}"),
    }
    out
}

fn affine_3d(xi: [f64; 3]) -> [f64; 3] {
    [1.0 + 2.0 * xi[0], 2.0 + 3.0 * xi[1], 3.0 + 4.0 * xi[2]]
}

fn affine_2d(xi: [f64; 3]) -> [f64; 3] {
    [1.0 + 2.0 * xi[0], 2.0 + 3.0 * xi[1], 0.0]
}

#[test]
fn every_supported_3d_kind_locates_and_interpolates_a_linear_field() {
    let cases = [
        (ElementType::C3D4, "tet4", [0.15, 0.20, 0.15]),
        (ElementType::C3D10, "tet10", [0.15, 0.20, 0.15]),
        (ElementType::C3D6, "wedge6", [0.2, 0.3, 0.1]),
        (ElementType::C3D15, "wedge15", [0.2, 0.3, 0.1]),
        (ElementType::C3D8, "hex8", [0.2, -0.3, 0.4]),
        (ElementType::C3D8R, "hex8", [0.2, -0.3, 0.4]),
        (ElementType::C3D8I, "hex8", [0.2, -0.3, 0.4]),
        (ElementType::C3D20, "hex20", [0.2, -0.3, 0.4]),
        (ElementType::C3D20R, "hex20", [0.2, -0.3, 0.4]),
    ];
    for (etype, reference, natural) in cases {
        let coordinates: Vec<[f64; 3]> = ref_coords(reference).into_iter().map(affine_3d).collect();
        let mut nodes: Vec<(i32, [f64; 3])> = coordinates
            .iter()
            .enumerate()
            .map(|(i, x)| ((i + 1) as i32, *x))
            .collect();
        let query = affine_3d(natural);
        nodes.push((1000, query));
        let connectivity: Vec<usize> = (0..coordinates.len()).collect();
        let model = build_model(&nodes, etype.clone(), &connectivity);
        let field = field_from_nodes(&nodes[..coordinates.len()]);
        let result = interpolate_displacements(&model, &field, 1e-12)
            .unwrap_or_else(|error| panic!("{etype:?}: {error}"));
        assert_vec_close(result[coordinates.len()], linear_displacement(query), 1e-10);
    }
}

#[test]
fn every_supported_2d_kind_locates_and_interpolates_a_linear_field() {
    let cases = [
        (ElementType::CPS3, "tri3", [0.2, 0.3, 0.0]),
        (ElementType::CPE3, "tri3", [0.2, 0.3, 0.0]),
        (ElementType::CAX3, "tri3", [0.2, 0.3, 0.0]),
        (ElementType::CPS6, "tri6", [0.2, 0.3, 0.0]),
        (ElementType::CPE6, "tri6", [0.2, 0.3, 0.0]),
        (ElementType::CPS4, "quad4", [0.2, -0.3, 0.0]),
        (ElementType::CPS4R, "quad4", [0.2, -0.3, 0.0]),
        (ElementType::CPE4, "quad4", [0.2, -0.3, 0.0]),
        (ElementType::CAX4, "quad4", [0.2, -0.3, 0.0]),
        (ElementType::CPS8, "quad8", [0.2, -0.3, 0.0]),
        (ElementType::CPS8R, "quad8", [0.2, -0.3, 0.0]),
        (ElementType::CPE8, "quad8", [0.2, -0.3, 0.0]),
        (ElementType::CAX8, "quad8", [0.2, -0.3, 0.0]),
    ];
    for (etype, reference, natural) in cases {
        let coordinates: Vec<[f64; 3]> = ref_coords(reference).into_iter().map(affine_2d).collect();
        let mut nodes: Vec<(i32, [f64; 3])> = coordinates
            .iter()
            .enumerate()
            .map(|(i, x)| ((i + 1) as i32, *x))
            .collect();
        let query = affine_2d(natural);
        nodes.push((1000, query));
        let connectivity: Vec<usize> = (0..coordinates.len()).collect();
        let model = build_model(&nodes, etype.clone(), &connectivity);
        let field = field_from_nodes(&nodes[..coordinates.len()]);
        let result = interpolate_displacements(&model, &field, 1e-12)
            .unwrap_or_else(|error| panic!("{etype:?}: {error}"));
        assert_vec_close(result[coordinates.len()], linear_displacement(query), 1e-10);
        let temperature = interpolate_temperatures(&model, &field, 1e-12)
            .unwrap_or_else(|error| panic!("{etype:?}: {error}"));
        assert_close(
            temperature[coordinates.len()].unwrap(),
            linear_temperature(query),
            1e-10,
        );
    }
}
