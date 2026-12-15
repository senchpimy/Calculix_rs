//! Element-family integration tests: dof maps, beam/shell/axisym/spring
//! assembly, rotational dofs and the new load paths.
//!
//! Models are built programmatically so these tests exercise only the crates
//! of the solver stack, never the input parser.

use ccx_model::{
    Boundary, Cload, Dload, Elastic, ElasticType, Element, ElementType, FaceLabel, Material,
    Procedure, Section, Step,
};
use ccx_solver::{
    SolveError, assemble_external_loads, assemble_stiffness, dofs_per_node, element_pressure,
    element_stiffness, solve,
};

const E: f64 = 210_000.0;
const NU: f64 = 0.3;
const RHO: f64 = 7.8e-9;

fn material(rho: Option<f64>) -> Material {
    Material {
        name: "MAT".to_string(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: E,
            poisson: NU,
            table: Vec::new(),
        }),
        density: rho,
        ..Material::default()
    }
}

fn prescribe(node: usize, dof: usize, value: f64) -> Boundary {
    Boundary {
        node,
        first_dof: dof,
        last_dof: dof,
        value,
        explicit_value: true,
    }
}

fn cload(node: usize, dof: usize, value: f64) -> Cload {
    Cload { node, dof, value }
}

fn static_step(boundary: Vec<Boundary>, cload: Vec<Cload>) -> Step {
    Step {
        procedure: Procedure::Static,
        increments: 1,
        time_increment: Some(1.0),
        boundary,
        cload,
        ..Step::default()
    }
}

/// One straight B31 element along z, cantilevered at node 0.
///
/// Section `0.25 × 0.25`, length 1, so that the Euler-Bernoulli tip
/// deflection under a unit transverse load is `F L³/(3 E I) = 1.024e-2`
/// and the shear correction adds the Timoshenko term.
fn cantilever_beam(etype: ElementType) -> ccx_model::Model {
    let mut model = ccx_model::Model::new();
    if matches!(
        etype,
        ElementType::B32 | ElementType::B32R | ElementType::B22
    ) {
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 0.0, 0.5]).unwrap();
        model.add_node(3, [0.0, 0.0, 1.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype,
            nodes: vec![0, 1, 2],
            elset: None,
        });
        model.element_map.insert(1, 0);
    } else {
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 0.0, 1.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype,
            nodes: vec![0, 1],
            elset: None,
        });
        model.element_map.insert(1, 0);
    }
    model.materials.push(material(Some(RHO)));
    model.sections.push(Section::Beam {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: [0.25, 0.25],
        shape: Some(ccx_model::BeamShape::Rectangular {
            width: 0.25,
            height: 0.25,
        }),
        normal: Some([1.0, 0.0, 0.0]),
        offset: [0.0, 0.0],
        nodal_thickness: false,
        general_props: None,
    });
    model
}

/// Flat S4 shell strip `1 × 1` in the x-y plane, clamped along x = 0.
fn shell_strip(etype: ElementType) -> ccx_model::Model {
    let mut model = ccx_model::Model::new();
    for (i, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node((i + 1) as i32, *x).unwrap();
    }
    model.elements.push(Element {
        id: 1,
        etype,
        nodes: vec![0, 1, 2, 3],
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.materials.push(material(Some(RHO)));
    model.sections.push(Section::Shell {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: 0.01,
        offset: 0.0,
        nodal_thickness: false,
        layers: Vec::new(),
    });
    model
}

#[test]
fn dof_map_gives_six_dofs_to_beam_and_shell_nodes() {
    use ccx_solver::DofMap;
    let beam = cantilever_beam(ElementType::B31);
    let map = DofMap::build(&beam);
    assert_eq!(map.node_dofs, vec![6, 6]);
    assert_eq!(map.ndof, 12);
    assert!(map.dof(0, 3).is_some());
    assert!(map.dof(1, 5).is_some());

    let shell = shell_strip(ElementType::S4);
    let map = DofMap::build(&shell);
    assert_eq!(map.node_dofs, vec![6; 4]);
    assert_eq!(map.ndof, 24);

    // Mixed mesh: the maximum over incident elements wins, and a truss node
    // shared with a beam gets six dofs.
    let mut mixed = cantilever_beam(ElementType::B31);
    mixed.elements.push(Element {
        id: 2,
        etype: ElementType::T3D2,
        nodes: vec![0, 1],
        elset: None,
    });
    let map = DofMap::build(&mixed);
    assert_eq!(map.node_dofs, vec![6, 6]);
    assert_eq!(dofs_per_node(&ElementType::B31), 6);
}

#[test]
fn beam_cantilever_matches_timoshenko_deflection() {
    let model = cantilever_beam(ElementType::B31);
    let mut model = model;
    model.steps.push(static_step(
        (0..6).map(|dof| prescribe(0, dof, 0.0)).collect(),
        vec![cload(1, 0, 1.0)],
    ));
    let results = solve(&model).unwrap();
    let u = results[0].nodal.displacements[1][0];
    // Timoshenko cantilever: F L³/(3EI) + F L/(k G A).
    let inertia = 0.25_f64.powi(4) / 12.0;
    let shear = 5.0 / 6.0 * E / (2.0 * (1.0 + NU)) * 0.25 * 0.25;
    let expected = 1.0 / (3.0 * E * inertia) + 1.0 / shear;
    let error = (u - expected).abs() / expected;
    assert!(error < 1e-3, "tip deflection {u:e}, expected {expected:e}");
}

#[test]
fn beam_rotational_boundary_conditions_are_respected() {
    let model = cantilever_beam(ElementType::B31);
    let system = assemble_stiffness(&model).unwrap();
    let dofmap = &system.dofmap;
    // Prescribe a unit twist about the beam axis (`y`, global dof 4) at the
    // free node and check the torsional moment `G J / L` it produces.
    let mut u = vec![0.0; dofmap.ndof];
    // The beam axis is global z, so torsion is global dof 5.
    let tip = dofmap.dof(1, 5).unwrap();
    u[tip] = 1.0;
    let forces = system.internal_force(&u);
    let j = 0.140_577_f64 * 0.25_f64.powi(4);
    let g = E / (2.0 * (1.0 + NU));
    let expected = g * j;
    let root = dofmap.dof(0, 5).unwrap();
    let error = (forces[root].abs() - expected).abs() / expected;
    assert!(
        error < 2e-3,
        "moment {:e}, expected {expected:e}",
        forces[root]
    );

    // Prescribing rotational dofs 4..6 must be accepted by the static
    // driver (a full clamp).
    let mut model = model;
    model.steps.push(static_step(
        (0..6).map(|dof| prescribe(0, dof, 0.0)).collect(),
        vec![cload(1, 5, 1.0)],
    ));
    // A pure torque produces torsional rotation only; the translational
    // solution must stay at zero and the solve must not be singular.
    let results = solve(&model).unwrap();
    for value in results[0].nodal.displacements[1] {
        assert!(value.abs() < 1e-12);
    }
}

#[test]
fn shell_pressure_and_rotational_clamp() {
    let mut model = shell_strip(ElementType::S4);
    model.steps.push(static_step(
        vec![
            prescribe(0, 0, 0.0),
            prescribe(0, 1, 0.0),
            prescribe(0, 2, 0.0),
            prescribe(0, 3, 0.0),
            prescribe(0, 4, 0.0),
            prescribe(0, 5, 0.0),
            prescribe(3, 0, 0.0),
            prescribe(3, 1, 0.0),
            prescribe(3, 2, 0.0),
            prescribe(3, 3, 0.0),
            prescribe(3, 4, 0.0),
            prescribe(3, 5, 0.0),
        ],
        vec![],
    ));
    model.steps[0].dload.push(Dload::Pressure {
        faces: vec![(0, FaceLabel::ShellFace(1))],
        magnitude: -1.0,
    });
    let results = solve(&model).unwrap();
    // CalculiX's bare `P` acts along the shell normal: a negative pressure
    // pushes towards `-e3` (down here).
    assert!(results[0].nodal.displacements[1][2] < 0.0);
    assert!(results[0].nodal.displacements[2][2] < 0.0);

    let system = assemble_stiffness(&model).unwrap();
    let pressure = element_pressure(&model, 0, FaceLabel::ShellFace(1), -1.0).unwrap();
    // A negative `P` pushes along `-e3`; the resultant is `p · A`.
    let total: f64 = pressure.chunks(6).map(|node| node[2]).sum();
    assert!((total + 1.0).abs() < 1e-12, "resultant {total}");
    assert_eq!(system.stiffness.n(), 24);
}

#[test]
fn axisymmetric_ring_expands_under_centrifugal_load() {
    // One CAX4 element between r = 1 and r = 2, z = 0..1, rotating about z.
    let mut model = ccx_model::Model::new();
    for (i, x) in [
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        model.add_node((i + 1) as i32, *x).unwrap();
    }
    model.elements.push(Element {
        id: 1,
        etype: ElementType::CAX4,
        nodes: vec![0, 1, 2, 3],
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.materials.push(material(Some(RHO)));
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    let mut step = static_step(vec![prescribe(0, 1, 0.0), prescribe(1, 1, 0.0)], vec![]);
    step.dload.push(Dload::Centrifugal {
        elements: vec![0],
        omega2: 1.0,
        point: [0.0, 0.0, 0.0],
        axis: [0.0, 1.0, 0.0],
    });
    model.steps.push(step);
    let results = solve(&model).unwrap();
    // The ring expands outward; the centrifugal load of rho = 7.8e-9 with
    // omega^2 = 1 is tiny compared with E, hence the ~1e-13 values.
    let u1 = results[0].nodal.displacements[1][0];
    let u2 = results[0].nodal.displacements[2][0];
    assert!(u1 > 0.0 && u2 > 0.0);
    // Consistency: the total centrifugal force equals
    // rho omega^2 2 pi (r2^3 - r1^3)/3 (z: 0..1).
    let external = assemble_external_loads(
        &model,
        &model.steps[0],
        &assemble_stiffness(&model).unwrap().dofmap,
    )
    .unwrap();
    let total: f64 = external.iter().sum();
    let expected = RHO * std::f64::consts::TAU * (8.0 - 1.0) / 3.0;
    assert!(
        (total - expected).abs() / expected < 1e-12,
        "total {total:e}, expected {expected:e}"
    );
}

#[test]
fn spring_and_mass_elements_assemble() {
    use ccx_model::{DiscreteKind, ElementType};
    let mut model = ccx_model::Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.elements.push(Element {
        id: 1,
        etype: ElementType::SPRINGA,
        nodes: vec![0, 1],
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.sections.push(Section::Discrete {
        elements: vec![0],
        material: 0,
        kind: DiscreteKind::Spring,
        value: 10.0,
        dof: None,
        dof2: None,
    });
    model.steps.push(static_step(
        vec![
            prescribe(0, 0, 0.0),
            prescribe(0, 1, 0.0),
            prescribe(0, 2, 0.0),
            prescribe(1, 1, 0.0),
            prescribe(1, 2, 0.0),
        ],
        vec![cload(1, 0, 1.0)],
    ));
    let results = solve(&model).unwrap();
    assert!((results[0].nodal.displacements[1][0] - 0.1).abs() < 1e-12);

    let k = element_stiffness(&model, 0).unwrap();
    assert_eq!(k.len(), 36);
    assert!((k[0] - 10.0).abs() < 1e-12);

    // A SPRING1 element acts on a single node/dof.
    let mut one = ccx_model::Model::new();
    one.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    one.elements.push(Element {
        id: 1,
        etype: ElementType::SPRING1,
        nodes: vec![0],
        elset: None,
    });
    one.element_map.insert(1, 0);
    one.sections.push(Section::Discrete {
        elements: vec![0],
        material: 0,
        kind: DiscreteKind::Spring,
        value: 5.0,
        dof: Some(1),
        dof2: None,
    });
    let k = element_stiffness(&one, 0).unwrap();
    assert_eq!(k.len(), 9);
    assert!((k[4] - 5.0).abs() < 1e-12);
    assert_eq!(k[0], 0.0);
}

#[test]
fn unsupported_user_element_reports_a_clear_error() {
    let mut model = ccx_model::Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.elements.push(Element {
        id: 1,
        etype: ElementType::Unsupported("U2".to_string()),
        nodes: vec![0, 1],
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.sections.push(Section::User {
        elements: vec![0],
        material: 0,
        constants: vec![1.0],
    });
    model.materials.push(material(None));
    assert!(matches!(
        element_stiffness(&model, 0),
        Err(SolveError::UnsupportedElement { .. })
    ));
    // The embedded `US3`/`U1` user elements are handled by `ccx-fem` and
    // expose six dofs per node; other user kinds need `*USER ELEMENT`.
    assert_eq!(
        dofs_per_node(&ElementType::Unsupported("US3".to_string())),
        6
    );
    assert_eq!(
        dofs_per_node(&ElementType::Unsupported("U1".to_string())),
        6
    );
    assert_eq!(
        dofs_per_node(&ElementType::Unsupported("U2".to_string())),
        0
    );
}

#[test]
fn beam_and_shell_body_and_pressure_loads() {
    use ccx_solver::{consistent_body_force, element_mass, element_pressure};

    let beam = cantilever_beam(ElementType::B31);
    // Gravity: the consistent vector must carry rho A L g in the load
    // direction (rotational entries stay zero).
    let g = 9.81;
    let body = [0.0, 0.0, -RHO * g];
    let force = consistent_body_force(&beam, 0, body).unwrap();
    let total: f64 = force.iter().skip(2).step_by(6).sum();
    let mass = RHO * 0.25 * 0.25 * 1.0;
    assert!(
        (total + mass * g).abs() / (mass * g) < 1e-12,
        "total {total:e}"
    );
    for node in 0..2 {
        for rotation in 0..3 {
            assert_eq!(force[node * 6 + 3 + rotation], 0.0);
        }
    }
    let mass_matrix = element_mass(&beam, 0).unwrap();
    assert_eq!(mass_matrix.len(), 144);

    // Transverse pressure P2 (local 2 = global y): resultant p·t2·L.
    let pressure = element_pressure(&beam, 0, FaceLabel::P(2), 3.0).unwrap();
    let resultant: f64 = pressure.iter().skip(1).step_by(6).sum();
    assert!(
        (resultant - 3.0 * 0.25).abs() < 1e-12,
        "resultant {resultant}"
    );

    let shell = shell_strip(ElementType::S4);
    let force = consistent_body_force(&shell, 0, body).unwrap();
    let total: f64 = force.iter().skip(2).step_by(6).sum();
    let mass = RHO * 0.01 * 1.0;
    assert!(
        (total + mass * g).abs() / (mass * g) < 1e-12,
        "total {total:e}"
    );

    // Edge pressure on a shell: resultant p·t·L in the in-plane normal.
    let pressure = element_pressure(&shell, 0, FaceLabel::P(1), 3.0).unwrap();
    let magnitude: f64 = pressure
        .chunks(6)
        .map(|node| (node[0] * node[0] + node[1] * node[1]).sqrt())
        .sum();
    assert!(
        (magnitude - 3.0 * 0.01 * 1.0).abs() < 1e-12,
        "resultant {magnitude}"
    );
}

#[test]
fn user_element_matrix_is_assembled() {
    use ccx_model::UserElementDef;

    let mut model = ccx_model::Model::new();
    model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.elements.push(Element {
        id: 1,
        etype: ElementType::Unsupported("UMATRX".to_string()),
        nodes: vec![0, 1],
        elset: None,
    });
    model.element_map.insert(1, 0);
    model.user_elements.push(UserElementDef {
        kind: "UMATRX".to_string(),
        nodes: 2,
        integration_points: 1,
        max_dof: 3,
    });
    // 6x6 symmetric matrix with +1 diagonal and -1 axial coupling, given as
    // the upper triangle (the `*MATRIX ASSEMBLE` order).
    let mut matrix = [[0.0f64; 6]; 6];
    for (i, row) in matrix.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for i in 0..3 {
        matrix[i][3 + i] = -1.0;
        matrix[3 + i][i] = -1.0;
    }
    let mut constants = Vec::new();
    for (row, values) in matrix.iter().enumerate() {
        for &value in &values[row..] {
            constants.push(value);
        }
    }
    model.sections.push(Section::User {
        elements: vec![0],
        material: 0,
        constants,
    });
    model.steps.push(static_step(
        vec![
            prescribe(0, 0, 0.0),
            prescribe(0, 1, 0.0),
            prescribe(0, 2, 0.0),
            prescribe(1, 1, 0.0),
            prescribe(1, 2, 0.0),
        ],
        vec![cload(1, 0, 1.0)],
    ));
    let results = solve(&model).unwrap();
    assert!((results[0].nodal.displacements[1][0] - 1.0).abs() < 1e-12);
    assert_eq!(
        ccx_solver::element_dofs_per_node(&model, &model.elements[0]),
        3
    );
}

#[test]
fn axisymmetric_and_membrane_edge_pressures() {
    use ccx_solver::element_pressure;

    let mut axisym = ccx_model::Model::new();
    for (i, x) in [
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        axisym.add_node((i + 1) as i32, *x).unwrap();
    }
    axisym.elements.push(Element {
        id: 1,
        etype: ElementType::CAX4,
        nodes: vec![0, 1, 2, 3],
        elset: None,
    });
    axisym.element_map.insert(1, 0);
    axisym.materials.push(material(None));
    axisym.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    // Edge 1 is the radial segment at z = 0; the inward normal is axial.
    let load = element_pressure(&axisym, 0, FaceLabel::P(1), 2.0).unwrap();
    let axial: f64 = load.iter().skip(1).step_by(2).sum();
    let expected = 2.0 * std::f64::consts::TAU * 1.5 * 1.0;
    assert!(
        (axial - expected).abs() / expected < 1e-12,
        "axial {axial:e}"
    );

    let mut membrane = ccx_model::Model::new();
    for (i, x) in [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
    .iter()
    .enumerate()
    {
        membrane.add_node((i + 1) as i32, *x).unwrap();
    }
    membrane.elements.push(Element {
        id: 1,
        etype: ElementType::M3D4,
        nodes: vec![0, 1, 2, 3],
        elset: None,
    });
    membrane.element_map.insert(1, 0);
    membrane.materials.push(material(None));
    membrane.sections.push(Section::Membrane {
        elements: vec![0],
        material: 0,
        thickness: 0.01,
        orientation: None,
        offset: 0.0,
        nodal_thickness: false,
        layers: Vec::new(),
    });
    let load = element_pressure(&membrane, 0, FaceLabel::P(1), 2.0).unwrap();
    let magnitude: f64 = load
        .chunks(3)
        .map(|node| (node[0] * node[0] + node[1] * node[1]).sqrt())
        .sum();
    let expected = 2.0 * 0.01 * 1.0;
    assert!(
        (magnitude - expected).abs() / expected < 1e-12,
        "magnitude {magnitude:e}"
    );
}
