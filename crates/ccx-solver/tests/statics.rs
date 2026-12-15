//! End-to-end tests of the linear static solver with small hand-built models.
//!
//! The models are constructed directly (no parser) so the tests only exercise
//! `ccx-solver` and the `ccx-fem` element routines.

use ccx_model::{
    Boundary, Cload, Dload, Elastic, ElasticType, ElementType, Equation, FaceLabel, Material,
    MpcTerm, Procedure, Section, Step,
};
use ccx_solver::{SolveError, SolveOptions, solve, solve_with_options};

const E: f64 = 210_000.0;
const NU: f64 = 0.3;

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

fn add_element(model: &mut ccx_model::Model, id: i32, etype: ElementType, nodes: Vec<usize>) {
    // Push directly instead of `Model::add_element`: the shared model's
    // `ElementType::nodes()` currently reports a wrong count for C3D8, and
    // this crate must not edit `ccx-model`.
    let index = model.elements.len();
    model.elements.push(ccx_model::Element {
        id,
        etype,
        nodes,
        elset: None,
    });
    model.element_map.insert(id, index);
}

fn model_with(
    etype: ElementType,
    coords: &[[f64; 3]],
    connectivity: &[usize],
    rho: Option<f64>,
) -> ccx_model::Model {
    let mut model = ccx_model::Model::new();
    for (i, x) in coords.iter().enumerate() {
        model.add_node((i + 1) as i32, *x).unwrap();
    }
    add_element(&mut model, 1, etype, connectivity.to_vec());
    model.materials.push(material(rho));
    model.sections.push(Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: None,
    });
    model
}

fn fade(node: usize, dof: usize, value: f64) -> Boundary {
    Boundary {
        node,
        first_dof: dof,
        last_dof: dof,
        value,
        explicit_value: true,
    }
}

fn fix(node: usize, dof: usize) -> Boundary {
    Boundary {
        node,
        first_dof: dof,
        last_dof: dof,
        value: 0.0,
        explicit_value: false,
    }
}

fn cload(node: usize, dof: usize, value: f64) -> Cload {
    Cload { node, dof, value }
}

fn static_step(
    boundary: Vec<Boundary>,
    cload: Vec<Cload>,
    dload: Vec<Dload>,
    equations: Vec<Equation>,
) -> Step {
    Step {
        procedure: Procedure::Static,
        increments: 1,
        time_increment: Some(1.0),
        boundary,
        cload,
        dload,
        equations,
        ..Step::default()
    }
}

fn approx(actual: f64, expected: f64, tol: f64) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tol * scale,
        "expected {expected:e}, got {actual:e} (tolerance {tol:e})"
    );
}

fn sum_reactions(result: &ccx_model::StepResult, nodes: &[usize], component: usize) -> f64 {
    nodes
        .iter()
        .map(|&node| result.nodal.reactions[node][component])
        .sum()
}

fn max_abs_stress(result: &ccx_model::StepResult, component: usize) -> f64 {
    result
        .elements
        .iter()
        .flat_map(|e| &e.integration_points)
        .map(|ip| ip.stress[component].abs())
        .fold(0.0_f64, f64::max)
}

fn cube8() -> (Vec<[f64; 3]>, Vec<usize>) {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    (coords, vec![0, 1, 2, 3, 4, 5, 6, 7])
}

/// Fix the three coordinate planes: `u_x = 0` at `x = 0`, `u_y = 0` at
/// `y = 0`, `u_z = 0` at `z = 0`.  These constraints are consistent with a
/// uniform uniaxial stress state, so they do not perturb the solution; they
/// only remove the six rigid-body modes.
fn cube_lateral_constraints(coords: &[[f64; 3]]) -> Vec<Boundary> {
    let mut b = Vec::new();
    for (node, x) in coords.iter().enumerate() {
        if x[0] == 0.0 {
            b.push(fix(node, 0));
        }
        if x[1] == 0.0 {
            b.push(fix(node, 1));
        }
        if x[2] == 0.0 {
            b.push(fix(node, 2));
        }
    }
    b
}

/// Uniaxial tension of a cube: total force `f` on the `x = 1` face, `A = 1`,
/// `L = 1`, hence `u = F L / (E A)` and `sigma = F / A`.
#[test]
fn cube_c3d8_uniaxial_tension() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let f = 1000.0;
    let mut loads = Vec::new();
    for node in [1, 2, 5, 6] {
        loads.push(cload(node, 0, f / 4.0));
    }
    let boundary = cube_lateral_constraints(&coords);
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), Vec::new()));

    let results = solve(&model).unwrap();
    assert_eq!(results.len(), 1);
    let r = &results[0];
    let u = f / (E * 1.0);
    for node in [1, 2, 5, 6] {
        approx(r.nodal.displacements[node][0], u, 1e-9);
    }
    approx(r.nodal.displacements[0][0], 0.0, 1e-12);
    approx(max_abs_stress(r, 0), f, 1e-7);
    approx(max_abs_stress(r, 1), 0.0, 1e-7);
    approx(max_abs_stress(r, 2), 0.0, 1e-7);
    approx(sum_reactions(r, &[0, 3, 4, 7], 0), -f, 1e-8);
    approx(r.total_force[0], f, 1e-12);
    approx(r.total_force[1], 0.0, 1e-12);
    approx(r.total_force[2], 0.0, 1e-12);
}

/// Uniaxial tension of a single tetrahedron.
///
/// A tetrahedron under a uniform uniaxial stress state transmits the axial
/// force through an effective area `A = V / L = 1/6` (only the corner with
/// `x = 1` carries the axial nodal force).  The exact solution is
/// `u_x = sigma x / E`, hence `u = F L / (E A)` and `sigma = F / A`.
#[test]
fn single_c3d4_uniaxial_tension() {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let mut model = model_with(ElementType::C3D4, &coords, &[0, 1, 2, 3], None);
    let f = 100.0;
    let boundary = cube_lateral_constraints(&coords);
    let loads = vec![cload(1, 0, f)];
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), Vec::new()));

    let r = &solve(&model).unwrap()[0];
    let area = 1.0 / 6.0;
    let length = 1.0;
    let u = f * length / (E * area);
    approx(r.nodal.displacements[1][0], u, 1e-9);
    let sigma = f / area;
    for element in &r.elements {
        for ip in &element.integration_points {
            approx(ip.stress[0], sigma, 1e-7);
            approx(ip.stress[1], 0.0, 1e-7);
            approx(ip.stress[2], 0.0, 1e-7);
        }
    }
    approx(sum_reactions(r, &[0], 0), -f, 1e-8);
}

fn cube20() -> (Vec<[f64; 3]>, Vec<usize>) {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 0.5, 1.0],
        [0.5, 1.0, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [1.0, 1.0, 0.5],
        [0.0, 1.0, 0.5],
    ];
    (coords, (0..20).collect())
}

#[test]
fn cube_c3d20_uniaxial_tension() {
    let (coords, conn) = cube20();
    let mut model = model_with(ElementType::C3D20, &coords, &conn, None);
    let f = 1000.0;
    // Consistent nodal loads for a uniform traction on the quadratic face
    // x = 1: corners -1/12, midside nodes 1/3 of the total force.
    let mut loads = Vec::new();
    for node in [1, 2, 5, 6] {
        loads.push(cload(node, 0, -f / 12.0));
    }
    for node in [9, 13, 17, 18] {
        loads.push(cload(node, 0, f / 3.0));
    }
    let boundary = cube_lateral_constraints(&coords);
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), Vec::new()));

    let r = &solve(&model).unwrap()[0];
    let u = f / E;
    for node in [1, 2, 5, 6, 9, 13, 17, 18] {
        approx(r.nodal.displacements[node][0], u, 1e-8);
    }
    approx(max_abs_stress(r, 0), f, 1e-6);
    approx(max_abs_stress(r, 1), 0.0, 1e-6);
    let left: Vec<usize> = coords
        .iter()
        .enumerate()
        .filter(|(_, x)| x[0] == 0.0)
        .map(|(i, _)| i)
        .collect();
    approx(sum_reactions(r, &left, 0), -f, 1e-7);
}

fn square() -> (Vec<[f64; 3]>, Vec<usize>) {
    (
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        vec![0, 1, 2, 3],
    )
}

fn plane_tension(etype: ElementType, expected_modulus: f64) {
    let (coords, conn) = square();
    let mut model = model_with(etype, &coords, &conn, None);
    let f = 500.0;
    let mut boundary = vec![fix(0, 0), fix(3, 0)];
    boundary.push(fix(0, 1));
    boundary.push(fix(1, 1));
    let loads = vec![cload(1, 0, f / 2.0), cload(2, 0, f / 2.0)];
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), Vec::new()));

    let r = &solve(&model).unwrap()[0];
    let u = f / (expected_modulus * 1.0);
    approx(r.nodal.displacements[1][0], u, 1e-9);
    approx(r.nodal.displacements[2][0], u, 1e-9);
    approx(max_abs_stress(r, 0), f, 1e-7);
    approx(max_abs_stress(r, 1), 0.0, 1e-7);
    approx(sum_reactions(r, &[0, 3], 0), -f, 1e-8);
}

#[test]
fn plane_stress_cps4_uniaxial_tension() {
    plane_tension(ElementType::CPS4, E);
}

#[test]
fn plane_strain_cpe4_uniaxial_tension() {
    plane_tension(ElementType::CPE4, E / (1.0 - NU * NU));
}

#[test]
fn single_t3d2_truss() {
    let length = 2.0;
    let coords = vec![[0.0, 0.0, 0.0], [length, 0.0, 0.0]];
    let mut model = model_with(ElementType::T3D2, &coords, &[0, 1], None);
    let f = 100.0;
    let mut boundary = vec![fix(0, 0), fix(0, 1), fix(0, 2)];
    boundary.push(fix(1, 1));
    boundary.push(fix(1, 2));
    model.steps.push(static_step(
        boundary,
        vec![cload(1, 0, f)],
        Vec::new(),
        Vec::new(),
    ));
    let r = &solve(&model).unwrap()[0];
    // Truss area comes from the element context (default thickness 1.0).
    approx(r.nodal.displacements[1][0], f * length / E, 1e-9);
    approx(r.nodal.reactions[0][0], -f, 1e-9);
}

/// The `*SOLID SECTION` data line carries the truss cross-sectional area
/// (CalculiX `solidsections.f`), so `u = F L / (E A)` with the *deck* area.
#[test]
fn truss_area_from_solid_section() {
    let length = 2.0;
    let area = 0.0625;
    let coords = vec![[0.0, 0.0, 0.0], [length, 0.0, 0.0]];
    let mut model = model_with(ElementType::T3D2, &coords, &[0, 1], None);
    // Replace the helper's solid section (thickness None = area 1) with the
    // area from the deck.
    model.sections[0] = Section::Solid {
        elements: vec![0],
        material: 0,
        orientation: None,
        thickness: Some(area),
    };
    let f = 100.0;
    let mut boundary = vec![fix(0, 0), fix(0, 1), fix(0, 2)];
    boundary.push(fix(1, 1));
    boundary.push(fix(1, 2));
    model.steps.push(static_step(
        boundary,
        vec![cload(1, 0, f)],
        Vec::new(),
        Vec::new(),
    ));
    let r = &solve(&model).unwrap()[0];
    approx(r.nodal.displacements[1][0], f * length / (E * area), 1e-9);
    approx(r.nodal.reactions[0][0], -f, 1e-9);
    // Axial stress `F/A` is reported as the 3D tensor `sigma n n^T`.
    for element in &r.elements {
        assert_eq!(element.integration_points.len(), 8);
        for ip in &element.integration_points {
            approx(ip.stress[0], f / area, 1e-9);
        }
    }
}

/// Prescribed non-zero boundary displacement: exact elongation and a reaction
/// equal to `E A delta / L`.
#[test]
fn prescribed_displacement_reaction() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let delta = 0.01;
    let mut boundary = cube_lateral_constraints(&coords);
    for node in [1, 2, 5, 6] {
        boundary.push(fade(node, 0, delta));
    }
    model
        .steps
        .push(static_step(boundary, Vec::new(), Vec::new(), Vec::new()));

    let r = &solve(&model).unwrap()[0];
    for node in [1, 2, 5, 6] {
        approx(r.nodal.displacements[node][0], delta, 1e-12);
    }
    let reaction = E * 1.0 * delta / 1.0;
    approx(sum_reactions(r, &[1, 2, 5, 6], 0), reaction, 1e-7);
    approx(max_abs_stress(r, 0), reaction, 1e-7);
    approx(r.total_force[0], 0.0, 1e-12);
}

/// MPC `u(a,x) = u(b,x)` between two coincident nodes, one truss each.
#[test]
fn mpc_two_coincident_nodes() {
    let length = 2.0;
    let coords = [
        [0.0, 0.0, 0.0],
        [length, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [length, 0.0, 0.0],
    ];
    let mut model = ccx_model::Model::new();
    for (i, x) in coords.iter().enumerate() {
        model.add_node((i + 1) as i32, *x).unwrap();
    }
    add_element(&mut model, 1, ElementType::T3D2, vec![0, 1]);
    add_element(&mut model, 2, ElementType::T3D2, vec![2, 3]);
    model.materials.push(material(None));
    model.sections.push(Section::Solid {
        elements: vec![0, 1],
        material: 0,
        orientation: None,
        thickness: None,
    });

    let mut boundary = Vec::new();
    for node in [1, 3] {
        for dof in 0..3 {
            boundary.push(fix(node, dof));
        }
    }
    for node in [0, 2] {
        boundary.push(fix(node, 1));
        boundary.push(fix(node, 2));
    }
    let f = 60.0;
    let equation = Equation {
        terms: vec![
            MpcTerm {
                node: 0,
                dof: 0,
                coef: 1.0,
            },
            MpcTerm {
                node: 2,
                dof: 0,
                coef: -1.0,
            },
        ],
    };
    model.steps.push(static_step(
        boundary,
        vec![cload(0, 0, f)],
        Vec::new(),
        vec![equation],
    ));

    let r = &solve(&model).unwrap()[0];
    let u = f * length / (2.0 * E);
    approx(r.nodal.displacements[0][0], u, 1e-9);
    approx(r.nodal.displacements[2][0], u, 1e-9);
    approx(r.nodal.reactions[1][0], -f / 2.0, 1e-8);
    approx(r.nodal.reactions[3][0], -f / 2.0, 1e-8);
    approx(sum_reactions(r, &[1, 3], 0), -f, 1e-8);
    // `RF` is the internal nodal force vector `K u` (`resultsforc.c`), so
    // the slave dof carries the elastic force of its bar and the MPC force
    // is *not* added to it; the whole vector sums to zero.
    approx(r.nodal.reactions[0][0], f / 2.0, 1e-8);
    approx(sum_reactions(r, &[0, 1, 2, 3], 0), 0.0, 1e-8);
}

/// Gravity load: total external force equals `rho * g * V`.
#[test]
fn gravity_total_force() {
    let (coords, conn) = cube8();
    let rho = 2.5;
    let g = 9.81;
    let mut model = model_with(ElementType::C3D8, &coords, &conn, Some(rho));
    // Statically determinate set of six constraints (all rigid-body modes).
    let mut boundary = vec![fix(0, 0), fix(0, 1), fix(0, 2)];
    boundary.push(fix(1, 1));
    boundary.push(fix(1, 2));
    boundary.push(fix(2, 2));
    model.steps.push(static_step(
        boundary,
        Vec::new(),
        vec![Dload::Gravity {
            elements: vec![0],
            magnitude: g,
            direction: [0.0, 0.0, -1.0],
        }],
        Vec::new(),
    ));

    let r = &solve(&model).unwrap()[0];
    let weight = rho * g * 1.0;
    approx(r.total_force[2], -weight, 1e-10);
    approx(r.total_force[0], 0.0, 1e-12);
    approx(r.total_force[1], 0.0, 1e-12);
    // `RF` is the internal force vector `K u`. At a free dof it equals the
    // applied gravity load; at a constrained dof it is the applied share
    // *plus* the support reaction, so the whole vector still sums to zero.
    approx(r.nodal.reactions[7][2], -weight / 8.0, 1e-8);
    let free_nodes = [3, 4, 5, 6, 7];
    let free_sum: f64 = free_nodes.iter().map(|&n| r.nodal.reactions[n][2]).sum();
    approx(free_sum, -5.0 * weight / 8.0, 1e-8);
    let supports: f64 = [0, 1, 2].iter().map(|&n| r.nodal.reactions[n][2]).sum();
    approx(supports, 5.0 * weight / 8.0, 1e-8);
    let all: f64 = (0..8).map(|n| r.nodal.reactions[n][2]).sum();
    approx(all, 0.0, 1e-8);
}

/// Pressure on the top face of a cube: total force `p * A`, acting inward.
#[test]
fn pressure_on_cube_face() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let pressure = 250.0;
    // Statically determinate supports, so the cube is free to deform:
    // fixing every dof would give u = 0 and hence RF = K u = 0 everywhere.
    let mut boundary = vec![fix(0, 0), fix(0, 1), fix(0, 2)];
    boundary.push(fix(1, 1));
    boundary.push(fix(1, 2));
    boundary.push(fix(2, 2));
    model.steps.push(static_step(
        boundary,
        Vec::new(),
        vec![Dload::Pressure {
            faces: vec![(0, FaceLabel::S(2))],
            magnitude: pressure,
        }],
        Vec::new(),
    ));

    let r = &solve(&model).unwrap()[0];
    approx(r.total_force[2], -pressure, 1e-10);
    approx(r.total_force[0], 0.0, 1e-12);
    approx(r.total_force[1], 0.0, 1e-12);
    // `RF` = `K u`: at each of the four top nodes it reproduces the applied
    // pressure load (p/4 each, inward per node), at the supports it is the
    // reaction, and the internal vector sums to zero.
    for node in [4, 5, 6, 7] {
        approx(r.nodal.reactions[node][2], -pressure / 4.0, 1e-8);
    }
    let supports: f64 = [0, 1, 2].iter().map(|&n| r.nodal.reactions[n][2]).sum();
    approx(supports, pressure, 1e-8);
    let all: f64 = (0..8).map(|n| r.nodal.reactions[n][2]).sum();
    approx(all, 0.0, 1e-8);
}

/// A free-floating model (no boundary conditions) is reported as singular.
#[test]
fn free_floating_model_is_singular() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    model.steps.push(static_step(
        Vec::new(),
        vec![cload(7, 0, 1.0)],
        Vec::new(),
        Vec::new(),
    ));
    match solve(&model) {
        Err(SolveError::Singular { .. }) => {}
        other => panic!("expected Singular, got {other:?}"),
    }
}

/// Only static steps are solved.
#[test]
fn unsupported_procedure_is_reported() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let boundary = cube_lateral_constraints(&coords);
    let mut step = static_step(boundary, Vec::new(), Vec::new(), Vec::new());
    step.procedure = Procedure::Frequency;
    model.steps.push(step);
    assert!(matches!(
        solve(&model),
        Err(SolveError::UnsupportedProcedure(Procedure::Frequency))
    ));
}

/// The iterative path must produce the same result as the dense path.
#[test]
fn cg_option_matches_dense() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let mut loads = Vec::new();
    for node in [1, 2, 5, 6] {
        loads.push(cload(node, 0, 250.0));
    }
    let boundary = cube_lateral_constraints(&coords);
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), Vec::new()));
    let dense = solve(&model).unwrap();
    let cg = solve_with_options(
        &model,
        &SolveOptions {
            max_dense_dofs: 0,
            max_direct_dofs: 0,
            tolerance: 1e-13,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    for node in [1, 2, 5, 6] {
        approx(
            cg[0].nodal.displacements[node][0],
            dense[0].nodal.displacements[node][0],
            1e-9,
        );
    }
}

/// A weighted MPC with two masters is condensed consistently, and the dense
/// and iterative paths agree.
#[test]
fn weighted_mpc_dense_matches_cg() {
    let (coords, conn) = cube8();
    let mut model = model_with(ElementType::C3D8, &coords, &conn, None);
    let mut loads = Vec::new();
    for node in [1, 2, 5, 6] {
        loads.push(cload(node, 0, 300.0));
    }
    // u(node6,x) = 0.5 u(node5,x) + 0.5 u(node2,x)
    let equation = Equation {
        terms: vec![
            MpcTerm {
                node: 6,
                dof: 0,
                coef: 1.0,
            },
            MpcTerm {
                node: 5,
                dof: 0,
                coef: -0.5,
            },
            MpcTerm {
                node: 2,
                dof: 0,
                coef: -0.5,
            },
        ],
    };
    let boundary = cube_lateral_constraints(&coords);
    model
        .steps
        .push(static_step(boundary, loads, Vec::new(), vec![equation]));
    let dense = solve(&model).unwrap();
    let cg = solve_with_options(
        &model,
        &SolveOptions {
            max_dense_dofs: 0,
            max_direct_dofs: 0,
            tolerance: 1e-13,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    let u2 = dense[0].nodal.displacements[2][0];
    let u5 = dense[0].nodal.displacements[5][0];
    let u6 = dense[0].nodal.displacements[6][0];
    approx(u6, 0.5 * (u5 + u2), 1e-10);
    for node in 0..8 {
        for component in 0..3 {
            approx(
                cg[0].nodal.displacements[node][component],
                dense[0].nodal.displacements[node][component],
                1e-9,
            );
        }
    }
}
