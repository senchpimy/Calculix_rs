//! Extrapolation of integration-point stresses to nodes.
//!
//! The reference scheme is `src/extrapolate.f`; these tests check the
//! properties that follow from it: linear fields are recovered exactly, the
//! matrices interpolate constants, nodal averaging is an arithmetic mean and
//! the material interface is averaged blindly (CalculiX has no jump
//! tolerance).

use ccx_fem::{quadrature, shape};
use ccx_io::{Extrapolation, IoError, nodal_field, nodal_stress};
use ccx_model::{
    ElementResult, ElementType, IntegrationPointResult, Material, Model, NodalResults, Section,
    StepResult,
};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn build(nodes: &[[f64; 3]], elements: &[(ElementType, Vec<usize>)]) -> Model {
    let mut model = Model::new();
    for (index, x) in nodes.iter().enumerate() {
        model.add_node(index as i32 + 1, *x).unwrap();
    }
    for (index, (etype, conn)) in elements.iter().enumerate() {
        model
            .add_element(index as i32 + 1, etype.clone(), conn.clone())
            .unwrap();
    }
    model
}

fn steel() -> Material {
    Material {
        name: "STEEL".into(),
        ..Material::default()
    }
}

fn linear(p: [f64; 3]) -> [f64; 6] {
    let [x, y, z] = p;
    [
        1.0 + 2.0 * x - 3.0 * y + 0.5 * z,
        -4.0 + 0.25 * x + 5.0 * y - 2.0 * z,
        2.5 + 1.5 * x - 0.75 * y + 3.0 * z,
        0.5 - 2.0 * x + 1.25 * y + 0.25 * z,
        -1.0 + 0.5 * x - 1.5 * y + 2.0 * z,
        3.0 - 0.25 * x + 0.75 * y - 1.25 * z,
    ]
}

fn point(model: &Model, element: usize, q: [f64; 3], kind: shape::ShapeKind) -> [f64; 3] {
    let sv = shape::evaluate(kind, q[0], q[1], q[2]);
    let mut p = [0.0; 3];
    for (a, &node) in model.elements[element].nodes.iter().enumerate() {
        for c in 0..3 {
            p[c] += sv.n[a] * model.nodes[node].x[c];
        }
    }
    p
}

fn result(elements: Vec<ElementResult>) -> StepResult {
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: NodalResults::default(),
        elements,
        total_force: [0.0; 3],
    }
}

fn ip(point: [f64; 3], stress: [f64; 6]) -> IntegrationPointResult {
    IntegrationPointResult {
        point,
        strain: [0.0; 6],
        stress,
        energy: 0.0,
    }
}

/// Unit cube nodes in CalculiX `C3D8` order.
fn hex8_nodes() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn hex20_nodes() -> Vec<[f64; 3]> {
    let mut nodes = hex8_nodes();
    for (a, b) in [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ] {
        nodes.push([
            0.5 * (nodes[a][0] + nodes[b][0]),
            0.5 * (nodes[a][1] + nodes[b][1]),
            0.5 * (nodes[a][2] + nodes[b][2]),
        ]);
    }
    nodes
}

fn tet4_nodes() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
}

fn tet10_nodes() -> Vec<[f64; 3]> {
    let mut nodes = tet4_nodes();
    for (a, b) in [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)] {
        nodes.push([
            0.5 * (nodes[a][0] + nodes[b][0]),
            0.5 * (nodes[a][1] + nodes[b][1]),
            0.5 * (nodes[a][2] + nodes[b][2]),
        ]);
    }
    nodes
}

fn wedge6_nodes() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn wedge15_nodes() -> Vec<[f64; 3]> {
    let mut nodes = wedge6_nodes();
    for (a, b) in [
        (0, 1),
        (1, 2),
        (2, 0),
        (3, 4),
        (4, 5),
        (5, 3),
        (0, 3),
        (1, 4),
        (2, 5),
    ] {
        nodes.push([
            0.5 * (nodes[a][0] + nodes[b][0]),
            0.5 * (nodes[a][1] + nodes[b][1]),
            0.5 * (nodes[a][2] + nodes[b][2]),
        ]);
    }
    nodes
}

/// Build a one-element solid model with stresses sampled from a linear field.
fn linear_solid(
    nodes: Vec<[f64; 3]>,
    etype: ElementType,
    kind: shape::ShapeKind,
    points: Vec<[f64; 3]>,
) -> (Model, StepResult) {
    let conn: Vec<usize> = (0..nodes.len()).collect();
    let model = build(&nodes, &[(etype, conn)]);
    let ips = points
        .into_iter()
        .map(|q| {
            let p = point(&model, 0, q, kind);
            ip(p, linear(p))
        })
        .collect();
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: ips,
    }]);
    (model, result)
}

fn assert_nodes_match(model: &Model, values: &[[f64; 6]], tolerance: f64) {
    for (node, value) in values.iter().enumerate() {
        let want = linear(model.nodes[node].x);
        for c in 0..6 {
            assert!(
                (value[c] - want[c]).abs() <= tolerance,
                "node {} component {c}: got {} expected {}",
                node + 1,
                value[c],
                want[c]
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Exact recovery of linear / bilinear fields
// ---------------------------------------------------------------------------

#[test]
fn hex8_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::hex(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex8_nodes(),
        ElementType::C3D8,
        shape::ShapeKind::Hex8,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(values.len(), 8);
    assert_nodes_match(&model, &values, 1e-3);
}

#[test]
fn hex8i_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::hex(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex8_nodes(),
        ElementType::C3D8I,
        shape::ShapeKind::Hex8,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_nodes_match(&model, &values, 1e-3);
}

#[test]
fn hex20r_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::hex(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex20_nodes(),
        ElementType::C3D20R,
        shape::ShapeKind::Hex20,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(values.len(), 20);
    assert_nodes_match(&model, &values, 1e-3);
}

#[test]
fn hex20_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::hex(3).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex20_nodes(),
        ElementType::C3D20,
        shape::ShapeKind::Hex20,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(values.len(), 20);
    assert_nodes_match(&model, &values, 1e-3);
}

#[test]
fn tet4_constant_field_is_constant() {
    let nodes = tet4_nodes();
    let model = build(&nodes, &[(ElementType::C3D4, (0..4).collect())]);
    let stress = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: vec![ip([0.25; 3], stress)],
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for value in &values {
        assert_eq!(*value, stress);
    }
}

#[test]
fn tet10_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::tet(4).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        tet10_nodes(),
        ElementType::C3D10,
        shape::ShapeKind::Tet10,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(values.len(), 10);
    assert_nodes_match(&model, &values, 1e-3);
}

#[test]
fn wedge15_linear_field_extrapolates_exactly() {
    let points: Vec<[f64; 3]> = quadrature::wedge(3, 3)
        .into_iter()
        .map(|q| q.point)
        .collect();
    let (model, result) = linear_solid(
        wedge15_nodes(),
        ElementType::C3D15,
        shape::ShapeKind::Wedge15,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(values.len(), 15);
    assert_nodes_match(&model, &values, 1e-3);
}

/// The original `a2` matrix for the two-point wedge is *not* the exact
/// linear extrapolation (its coefficients are `1.1455/-0.1455` instead of
/// `1.366/-0.366`). The port reproduces the original constants; only the
/// constant field is exact.
#[test]
fn wedge6_constant_field_is_constant() {
    let points: Vec<[f64; 3]> = quadrature::wedge(1, 2)
        .into_iter()
        .map(|q| q.point)
        .collect();
    let model = build(&wedge6_nodes(), &[(ElementType::C3D6, (0..6).collect())]);
    let stress = [3.0, -2.0, 1.5, 0.5, -0.25, 2.0];
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: points.into_iter().map(|p| ip(p, stress)).collect(),
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for value in &values {
        for c in 0..6 {
            assert!((value[c] - stress[c]).abs() < 1e-12);
        }
    }
}

#[test]
fn quad4_linear_field_extrapolates_exactly() {
    let nodes = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let points: Vec<[f64; 3]> = quadrature::quad(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(nodes, ElementType::CPS4, shape::ShapeKind::Quad4, points);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_nodes_match(&model, &values, 1e-12);
}

#[test]
fn quad8_biquadratic_field_extrapolates_exactly() {
    // Serendipity eight-node square: the natural coordinates are the global
    // ones, so a biquadratic polynomial is recovered exactly from the 3x3
    // Gauss rule by the port's recovery matrix.
    let nodes = vec![
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ];
    let model = build(&nodes, &[(ElementType::CPS8, (0..8).collect())]);
    let field = |p: [f64; 3]| {
        let (x, y) = (p[0], p[1]);
        [
            1.0 + 2.0 * x + 3.0 * y + 4.0 * x * y,
            -1.0 + x - y + 0.5 * x * x,
            2.0 - 1.5 * y + 0.25 * y * y,
            0.5 + x * y,
            -0.25 + 0.75 * x - 0.5 * y + x * y,
            1.25 - x + 0.5 * y + 0.5 * x * y,
        ]
    };
    let ips: Vec<IntegrationPointResult> = quadrature::quad(3)
        .into_iter()
        .map(|q| {
            let p = point(&model, 0, q.point, shape::ShapeKind::Quad8);
            ip(p, field(p))
        })
        .collect();
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: ips,
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for (node, value) in values.iter().enumerate() {
        let want = field(model.nodes[node].x);
        for c in 0..6 {
            assert!(
                (value[c] - want[c]).abs() < 1e-9,
                "node {} comp {c}",
                node + 1
            );
        }
    }
}

#[test]
fn tri6_quadratic_field_extrapolates_exactly() {
    let nodes = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
    ];
    let model = build(&nodes, &[(ElementType::CPS6, (0..6).collect())]);
    let field = |p: [f64; 3]| {
        let (x, y) = (p[0], p[1]);
        [
            1.0 + x + y + x * x,
            2.0 - x + 2.0 * y * y,
            -1.0 + 0.5 * x + y + x * y,
            0.25 + x * x - y,
            -2.0 + 1.5 * x * x + 0.5 * y * y,
            0.75 - 0.5 * x + 1.25 * y + 0.5 * x * y,
        ]
    };
    let ips: Vec<IntegrationPointResult> = quadrature::tri(7)
        .into_iter()
        .map(|q| {
            let p = point(&model, 0, q.point, shape::ShapeKind::Tri6);
            ip(p, field(p))
        })
        .collect();
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: ips,
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for (node, value) in values.iter().enumerate() {
        let want = field(model.nodes[node].x);
        for c in 0..6 {
            assert!(
                (value[c] - want[c]).abs() < 1e-9,
                "node {} comp {c}",
                node + 1
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Nodal averaging
// ---------------------------------------------------------------------------

/// Two unit bricks sharing the face at `z = 1`, each with a constant stress.
fn stacked_bricks(first: [f64; 6], second: [f64; 6]) -> (Model, StepResult, Vec<usize>) {
    let mut nodes = Vec::new();
    // Bottom brick: 8 nodes, top face duplicated for the upper brick.
    for z in [0.0, 1.0] {
        nodes.push([0.0, 0.0, z]);
        nodes.push([1.0, 0.0, z]);
        nodes.push([1.0, 1.0, z]);
        nodes.push([0.0, 1.0, z]);
    }
    // The upper brick reuses the top face (indices 4..8) and adds z = 2.
    let z = 2.0;
    nodes.push([0.0, 0.0, z]);
    nodes.push([1.0, 0.0, z]);
    nodes.push([1.0, 1.0, z]);
    nodes.push([0.0, 1.0, z]);
    let mut model = Model::new();
    for (index, x) in nodes.iter().enumerate() {
        model.add_node(index as i32 + 1, *x).unwrap();
    }
    model.materials.push(steel());
    model.materials.push(steel());
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model.sections.push(Section::Solid {
        elements: vec![1],
        material: 1,
        orientation: None,
        thickness: None,
    });
    model
        .add_element(1, ElementType::C3D8R, vec![0, 1, 2, 3, 4, 5, 6, 7])
        .unwrap();
    model
        .add_element(2, ElementType::C3D8R, vec![4, 5, 6, 7, 8, 9, 10, 11])
        .unwrap();
    let result = result(vec![
        ElementResult {
            element: 0,
            integration_points: vec![ip([0.5, 0.5, 0.5], first)],
        },
        ElementResult {
            element: 1,
            integration_points: vec![ip([0.5, 0.5, 1.5], second)],
        },
    ]);
    let shared = vec![4, 5, 6, 7];
    (model, result, shared)
}

#[test]
fn nodal_average_at_shared_face_is_arithmetic_mean() {
    let first = [10.0, 20.0, 30.0, 1.0, 2.0, 3.0];
    let second = [100.0, 200.0, 300.0, 11.0, 12.0, 13.0];
    let (model, result, shared) = stacked_bricks(first, second);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for (node, value) in values.iter().enumerate() {
        let want = if shared.contains(&node) {
            std::array::from_fn(|c| 0.5 * (first[c] + second[c]))
        } else if node < 4 {
            first
        } else {
            second
        };
        for c in 0..6 {
            assert!(
                (value[c] - want[c]).abs() < 1e-12,
                "node {} comp {c}",
                node + 1
            );
        }
    }
}

/// CalculiX averages blindly across material interfaces (there is no
/// material-jump tolerance in `extrapolate.f`), so a node shared by two
/// different materials receives the mean of both sides.
#[test]
fn material_interface_averages_blindly() {
    let first = [100.0; 6];
    let second = [200.0; 6];
    let (model, result, shared) = stacked_bricks(first, second);
    assert_eq!(model.material_of(0), Some(0));
    assert_eq!(model.material_of(1), Some(1));
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for &node in &shared {
        for value in &values[node] {
            assert!((value - 150.0).abs() < 1e-12);
        }
    }
    // Nodes away from the interface are untouched.
    assert_eq!(values[0], first);
    assert_eq!(values[11], second);
}

// ---------------------------------------------------------------------------
// 2-D versus 3-D components
// ---------------------------------------------------------------------------

#[test]
fn plane_stress_keeps_six_components_with_zero_szz() {
    let nodes = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let model = build(&nodes, &[(ElementType::CPS4, (0..4).collect())]);
    let stress = [1.0, 2.0, 0.0, 4.0, 0.0, 0.0];
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: vec![
            ip([0.2, 0.2, 0.0], stress),
            ip([0.8, 0.2, 0.0], stress),
            ip([0.8, 0.8, 0.0], stress),
            ip([0.2, 0.8, 0.0], stress),
        ],
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for value in &values {
        assert_eq!(value.len(), 6);
        assert_eq!(value[2], 0.0, "plane stress must keep szz = 0");
        assert!((value[0] - 1.0).abs() < 1e-12);
        assert!((value[3] - 4.0).abs() < 1e-12);
    }
}

#[test]
fn plane_strain_szz_is_extrapolated() {
    let nodes = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let model = build(&nodes, &[(ElementType::CPE3, (0..3).collect())]);
    let stress = [10.0, 20.0, 30.0, 40.0, 0.0, 0.0];
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: vec![ip([1.0 / 3.0; 3], stress)],
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    for value in &values {
        assert_eq!(*value, stress);
    }
}

#[test]
fn nodal_field_concatenates_requested_keys() {
    let nodes = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let model = build(&nodes, &[(ElementType::CPE3, (0..3).collect())]);
    let mut result = result(vec![ElementResult {
        element: 0,
        integration_points: vec![ip([0.0; 3], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])],
    }]);
    result.nodal.displacements = vec![[1.0, 2.0, 0.0], [3.0, 4.0, 0.0], [5.0, 6.0, 0.0]];
    result.nodal.reactions = vec![[7.0, 8.0, 0.0], [9.0, 10.0, 0.0], [11.0, 12.0, 0.0]];
    result.nodal.temperatures = vec![100.0, 200.0, 300.0];

    let values = nodal_field(&model, &result, &["U", "RF", "T", "S"]).unwrap();
    assert_eq!(values.len(), 3);
    assert_eq!(values[0].len(), 3 + 3 + 1 + 6);
    assert_eq!(&values[0][..3], &[1.0, 2.0, 0.0]);
    assert_eq!(&values[0][3..6], &[7.0, 8.0, 0.0]);
    assert_eq!(values[0][6], 100.0);
    // `nodal_field` returns the model component order [xx, yy, zz, xy, xz, yz]
    // (the FRD writer reorders to SXX SYY SZZ SXY SYZ SZX).
    assert_eq!(&values[0][7..], &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
}

// ---------------------------------------------------------------------------
// Alternative methods and determinism
// ---------------------------------------------------------------------------

#[test]
fn integration_points_method_uses_nearest_point() {
    let nodes = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let model = build(&nodes, &[(ElementType::CPS4, (0..4).collect())]);
    let result = result(vec![ElementResult {
        element: 0,
        integration_points: vec![
            ip([0.0, 0.0, 0.0], [1.0; 6]),
            ip([1.0, 0.0, 0.0], [2.0; 6]),
            ip([1.0, 1.0, 0.0], [3.0; 6]),
            ip([0.0, 1.0, 0.0], [4.0; 6]),
        ],
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::IntegrationPoints).unwrap();
    assert_eq!(values[0], [1.0; 6]);
    assert_eq!(values[1], [2.0; 6]);
    assert_eq!(values[2], [3.0; 6]);
    assert_eq!(values[3], [4.0; 6]);
}

#[test]
fn nodal_patch_recovers_linear_field() {
    let points: Vec<[f64; 3]> = quadrature::hex(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex8_nodes(),
        ElementType::C3D8,
        shape::ShapeKind::Hex8,
        points,
    );
    let values = nodal_stress(&model, &result, Extrapolation::NodalPatch).unwrap();
    assert_nodes_match(&model, &values, 1e-9);
}

#[test]
fn extrapolation_is_deterministic() {
    let points: Vec<[f64; 3]> = quadrature::hex(2).into_iter().map(|q| q.point).collect();
    let (model, result) = linear_solid(
        hex8_nodes(),
        ElementType::C3D8,
        shape::ShapeKind::Hex8,
        points,
    );
    let first = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    let second = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();
    assert_eq!(first, second);
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn empty_model_is_rejected() {
    let model = Model::new();
    assert!(matches!(
        nodal_stress(&model, &result(Vec::new()), Extrapolation::NodalAverage),
        Err(IoError::EmptyModel)
    ));
    assert!(matches!(
        nodal_field(&model, &result(Vec::new()), &["U"]),
        Err(IoError::EmptyModel)
    ));
}

#[test]
fn unknown_element_is_rejected() {
    let model = build(&hex8_nodes(), &[(ElementType::C3D8, (0..8).collect())]);
    let bad = result(vec![ElementResult {
        element: 7,
        integration_points: vec![ip([0.5; 3], [0.0; 6])],
    }]);
    assert!(matches!(
        nodal_stress(&model, &bad, Extrapolation::NodalAverage),
        Err(IoError::UnknownElement { element: 7, .. })
    ));
}

#[test]
fn wrong_result_length_is_rejected() {
    let model = build(&hex8_nodes(), &[(ElementType::C3D8, (0..8).collect())]);
    let mut result = result(Vec::new());
    result.nodal.displacements = vec![[0.0; 3]; 3];
    assert!(matches!(
        nodal_field(&model, &result, &["U"]),
        Err(IoError::ResultLength {
            expected: 8,
            got: 3
        })
    ));
}

#[test]
fn wrong_integration_point_count_is_rejected() {
    let model = build(&hex8_nodes(), &[(ElementType::C3D8, (0..8).collect())]);
    let bad = result(vec![ElementResult {
        element: 0,
        integration_points: vec![ip([0.5; 3], [0.0; 6]); 3],
    }]);
    assert!(matches!(
        nodal_stress(&model, &bad, Extrapolation::NodalAverage),
        Err(IoError::IntegrationPointCount {
            expected: 8,
            got: 3,
            ..
        })
    ));
}

#[test]
fn unknown_field_is_rejected() {
    let model = build(&hex8_nodes(), &[(ElementType::C3D8, (0..8).collect())]);
    let outcome = nodal_field(&model, &result(Vec::new()), &["Q"]);
    assert!(matches!(outcome, Err(IoError::UnknownField(_))));
}

/// Reference check against `test/planestrain.dat.ref` and
/// `test/planestrain.frd.ref`: the eight integration-point stresses of the
/// expanded `C3D8` element are extrapolated with `a8` and must reproduce the
/// nodal values written by CalculiX.
///
/// Only the normal components are compared: in the reference the shear
/// stresses are pure round-off (`~1e-11`) and the `.dat`/`.frd` pair does not
/// agree on them digit for digit, so they cannot be used as a golden value.
#[test]
fn nodal_stress_matches_reference_dat_and_frd() {
    let dat = std::fs::read_to_string("../../../test/planestrain.dat.ref").unwrap();
    let frd = std::fs::read_to_string("../../../test/planestrain.frd.ref").unwrap();

    // Integration-point stresses of element 1, in `.dat` order
    // [elem, ip, sxx, syy, szz, sxy, sxz, syz].
    let mut ips: Vec<[f64; 6]> = Vec::new();
    let mut in_stresses = false;
    for line in dat.lines() {
        if line.trim_start().starts_with("stresses") {
            in_stresses = true;
            continue;
        }
        if in_stresses {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() < 8 || parts[0] != "1" {
                if !ips.is_empty() {
                    break;
                }
                continue;
            }
            let mut stress = [0.0; 6];
            for (c, value) in stress.iter_mut().enumerate() {
                *value = parts[2 + c].parse().unwrap();
            }
            ips.push(stress);
        }
    }
    assert_eq!(ips.len(), 8);

    // Node coordinates and connectivity of the expanded element from the
    // `.frd` file (the element record lists 5 14 11 8 7 16 13 10).
    let start = frd.find("    2C").unwrap();
    let end = frd[start..].find("    3C").unwrap() + start;
    let mut coordinates = std::collections::HashMap::new();
    for line in frd[start..end].lines() {
        if line.starts_with(" -1") {
            let id: i32 = line[3..13].trim().parse().unwrap();
            coordinates.insert(
                id,
                [
                    line[13..25].trim().parse().unwrap(),
                    line[25..37].trim().parse().unwrap(),
                    line[37..49].trim().parse().unwrap(),
                ],
            );
        }
    }
    let connectivity = [5, 14, 11, 8, 7, 16, 13, 10];

    let mut model = Model::new();
    for (index, id) in connectivity.iter().enumerate() {
        let x = coordinates[id];
        model.add_node(index as i32 + 1, x).unwrap();
    }
    model
        .add_element(1, ElementType::C3D8, (0..8).collect())
        .unwrap();
    let result = result(vec![ElementResult {
        element: 0,
        // `NodalAverage` uses only the stress values; the `point` field is
        // irrelevant for this scheme.
        integration_points: ips.into_iter().map(|stress| ip([0.0; 3], stress)).collect(),
    }]);
    let values = nodal_stress(&model, &result, Extrapolation::NodalAverage).unwrap();

    // Nodal values from the `.frd` reference, in the same connectivity order.
    let frd_stress = frd.find(" -4  STRESS").unwrap();
    let mut reference: std::collections::HashMap<i32, [f64; 6]> = std::collections::HashMap::new();
    let mut count = 0;
    for line in frd[frd_stress..].lines() {
        if count < 7 {
            count += 1;
            continue;
        }
        if line.trim_start() == "-3" || line.starts_with(" -4") {
            break;
        }
        if line.starts_with(" -1") {
            let id: i32 = line[3..13].trim().parse().unwrap();
            let mut values = [0.0; 6];
            for (c, value) in values.iter_mut().enumerate() {
                let s = 13 + 12 * c;
                *value = line[s..s + 12].trim().parse().unwrap();
            }
            reference.insert(id, values);
        }
    }

    for (local, id) in connectivity.iter().enumerate() {
        let want = reference[id];
        // Model order is [xx, yy, zz, xy, xz, yz]; FRD order is
        // [xx, yy, zz, xy, yz, xz].
        for (local_component, frd_component) in [(0, 0), (1, 1), (2, 2)] {
            assert!(
                (values[local][local_component] - want[frd_component]).abs() < 1e-3,
                "node {id} component {local_component}: {} vs {}",
                values[local][local_component],
                want[frd_component]
            );
        }
    }
}

#[test]
fn unsupported_element_is_rejected() {
    let model = build(
        &hex8_nodes(),
        &[(ElementType::Unsupported("C3D8T".into()), (0..8).collect())],
    );
    let bad = result(vec![ElementResult {
        element: 0,
        integration_points: vec![ip([0.5; 3], [0.0; 6])],
    }]);
    assert!(matches!(
        nodal_stress(&model, &bad, Extrapolation::NodalAverage),
        Err(IoError::UnsupportedElement { .. })
    ));
}
