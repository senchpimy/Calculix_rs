//! Integration tests for the wave-3 solver APIs: sparse direct factorisation,
//! reusable assembly, frequency analysis and increments.
//!
//! All models are generated programmatically (no parser) so the tests exercise
//! `ccx-solver`, `ccx-fem` and `ccx-dynamics` only.

use ccx_model::{
    Boundary, Cload, Elastic, ElasticType, ElementType, Material, Procedure, Section, Step,
};
use ccx_solver::{
    SolveError, SolveOptions, assemble_external_loads, assemble_internal_force, assemble_mass,
    assemble_stiffness, solve, solve_frequency, solve_with_options,
};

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

fn fix(node: usize, dof: usize) -> Boundary {
    Boundary {
        node,
        first_dof: dof,
        last_dof: dof,
        value: 0.0,
        explicit_value: false,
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

/// Structured `nx x ny x nz` C3D8 mesh over the unit cube.
struct Grid {
    coords: Vec<[f64; 3]>,
    connectivity: Vec<Vec<usize>>,
    nodes: [usize; 3],
    element_size: [f64; 3],
}

impl Grid {
    fn new(nodes: [usize; 3], length: [f64; 3]) -> Self {
        let element_size = [
            length[0] / nodes[0] as f64,
            length[1] / nodes[1] as f64,
            length[2] / nodes[2] as f64,
        ];
        let count = (nodes[0] + 1) * (nodes[1] + 1) * (nodes[2] + 1);
        let index = |i: usize, j: usize, k: usize| (k * (nodes[1] + 1) + j) * (nodes[0] + 1) + i;
        let mut coords = vec![[0.0; 3]; count];
        for k in 0..=nodes[2] {
            for j in 0..=nodes[1] {
                for i in 0..=nodes[0] {
                    coords[index(i, j, k)] = [
                        i as f64 * element_size[0],
                        j as f64 * element_size[1],
                        k as f64 * element_size[2],
                    ];
                }
            }
        }
        let mut connectivity = Vec::with_capacity(nodes[0] * nodes[1] * nodes[2]);
        for k in 0..nodes[2] {
            for j in 0..nodes[1] {
                for i in 0..nodes[0] {
                    connectivity.push(vec![
                        index(i, j, k),
                        index(i + 1, j, k),
                        index(i + 1, j + 1, k),
                        index(i, j + 1, k),
                        index(i, j, k + 1),
                        index(i + 1, j, k + 1),
                        index(i + 1, j + 1, k + 1),
                        index(i, j + 1, k + 1),
                    ]);
                }
            }
        }
        Self {
            coords,
            connectivity,
            nodes,
            element_size,
        }
    }

    fn model(&self, rho: Option<f64>) -> ccx_model::Model {
        let mut model = ccx_model::Model::new();
        for (index, coords) in self.coords.iter().enumerate() {
            model.add_node((index + 1) as i32, *coords).unwrap();
        }
        for (index, nodes) in self.connectivity.iter().enumerate() {
            model.elements.push(ccx_model::Element {
                id: (index + 1) as i32,
                etype: ElementType::C3D8,
                nodes: nodes.clone(),
                elset: None,
            });
            model.element_map.insert((index + 1) as i32, index);
        }
        model.materials.push(material(rho));
        model.sections.push(Section::Solid {
            elements: (0..self.connectivity.len()).collect(),
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
    }

    /// Node indices of the face with `x` at its maximum.
    fn right_face(&self) -> Vec<usize> {
        let ny = self.nodes[1];
        let nz = self.nodes[2];
        let mut nodes = Vec::new();
        for k in 0..=nz {
            for j in 0..=ny {
                nodes.push((k * (ny + 1) + j) * (self.nodes[0] + 1) + self.nodes[0]);
            }
        }
        nodes
    }

    fn volume(&self) -> f64 {
        self.nodes[0] as f64
            * self.element_size[0]
            * self.nodes[1] as f64
            * self.element_size[1]
            * self.nodes[2] as f64
            * self.element_size[2]
    }

    /// Fix `u_x` on the left face, `u_y` on the bottom face and `u_z` on the
    /// front face: the six rigid-body modes are removed without perturbing a
    /// uniaxial stress state.
    fn lateral_constraints(&self) -> Vec<Boundary> {
        let (nx, ny, nz) = (self.nodes[0], self.nodes[1], self.nodes[2]);
        let mut boundary = Vec::new();
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    let node = (k * (ny + 1) + j) * (nx + 1) + i;
                    if i == 0 {
                        boundary.push(fix(node, 0));
                    }
                    if j == 0 {
                        boundary.push(fix(node, 1));
                    }
                    if k == 0 {
                        boundary.push(fix(node, 2));
                    }
                }
            }
        }
        boundary
    }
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
fn approx(actual: f64, expected: f64, tolerance: f64) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "expected {expected:e}, got {actual:e} (tolerance {tolerance:e})"
    );
}

fn max_difference(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0_f64, f64::max)
}

fn uniaxial_model(grid: &Grid, total_force: f64) -> ccx_model::Model {
    let mut model = grid.model(None);
    let loads = grid
        .right_face()
        .iter()
        .map(|&node| cload(node, 0, total_force / grid.right_face().len() as f64))
        .collect();
    model
        .steps
        .push(static_step(grid.lateral_constraints(), loads));
    model
}

// ---------------------------------------------------------------------------
// Sparse direct solver
// ---------------------------------------------------------------------------

/// Dense Cholesky and sparse `L D Lᵀ` must agree to 1e-10 on structured
/// meshes.  A 20³ *element* mesh has 27783 dofs, whose dense factor would need
/// ~6 GB, so the direct comparison uses the largest mesh that dense Cholesky
/// can handle here (6³ elements, 1029 dofs); the sparse solver is additionally
/// validated on the large mesh by its residual and the analytic solution.
#[test]
fn sparse_direct_matches_dense() {
    for side in [3usize, 4, 6] {
        let grid = Grid::new([side, side, side], [1.0, 1.0, 1.0]);
        let model = uniaxial_model(&grid, 1000.0);
        let dense = solve_with_options(
            &model,
            &SolveOptions {
                max_dense_dofs: usize::MAX,
                ..SolveOptions::default()
            },
        )
        .unwrap();
        let sparse = solve_with_options(
            &model,
            &SolveOptions {
                max_dense_dofs: 0,
                max_direct_dofs: usize::MAX,
                ..SolveOptions::default()
            },
        )
        .unwrap();
        assert_eq!(dense.len(), 1);
        assert_eq!(sparse.len(), 1);
        for node in 0..grid.coords.len() {
            assert!(
                max_difference(
                    &dense[0].nodal.displacements[node],
                    &sparse[0].nodal.displacements[node]
                ) < 1e-10,
                "side {side}: node {node} differs between dense and sparse"
            );
        }
    }
}

/// 12 x 12 x 12 element cube: 6591 dofs, above the dense threshold, so this
/// exercises the default sparse direct path.  (A 20³ element mesh has 27783
/// dofs; it factorises with the same code but the debug-build factorisation
/// takes minutes, and its dense counterpart would need ~6 GB, so it is not
/// part of the automated suite.)  The result must reproduce the uniaxial
/// analytic solution and satisfy `K u = f` to round-off.
#[test]
fn sparse_direct_solves_large_cube() {
    let side = 12;
    let grid = Grid::new([side, side, side], [1.0, 1.0, 1.0]);
    let total_force = 1000.0;
    let mut model = grid.model(None);
    // Uniform traction on the x = 1 face: `*DLOAD` pressure is positive
    // inwards, so a negative magnitude pulls the face outwards.
    let mut faces = Vec::new();
    for k in 0..side {
        for j in 0..side {
            let element = (k * side + j) * side + (side - 1);
            faces.push((element, ccx_model::FaceLabel::S(4)));
        }
    }
    model.steps.push(Step {
        procedure: Procedure::Static,
        increments: 1,
        time_increment: Some(1.0),
        boundary: grid.lateral_constraints(),
        dload: vec![ccx_model::Dload::Pressure {
            faces,
            magnitude: -total_force,
        }],
        ..Step::default()
    });
    let options = SolveOptions {
        max_dense_dofs: 0,
        max_direct_dofs: usize::MAX,
        ..SolveOptions::default()
    };
    let results = solve_with_options(&model, &options).unwrap();
    let result = &results[0];

    // Axial displacement of the loaded face, u = F L / (E A).
    let expected = total_force / E;
    for &node in &grid.right_face() {
        approx(result.nodal.displacements[node][0], expected, 1e-8);
    }
    // Residual of the assembled system: at the free loaded dofs the internal
    // force must equal the external load.
    let system = assemble_stiffness(&model).unwrap();
    let mut u = vec![0.0; system.dofmap.ndof];
    for (node, values) in result.nodal.displacements.iter().enumerate() {
        for (component, &value) in values.iter().enumerate() {
            if let Some(dof) = system.dofmap.dof(node, component) {
                u[dof] = value;
            }
        }
    }
    let internal = system.internal_force(&u);
    let external = assemble_external_loads(&model, &model.steps[0], &system.dofmap).unwrap();
    let mut max_residual = 0.0_f64;
    for &node in &grid.right_face() {
        let dof = system.dofmap.dof(node, 0).unwrap();
        max_residual = max_residual.max((internal[dof] - external[dof]).abs());
    }
    assert!(max_residual < 1e-5, "residual {max_residual:e}");
}

/// A free-floating model has six zero-energy modes; the sparse direct solver
/// must detect the resulting non-positive pivot instead of returning a
/// solution.
#[test]
fn sparse_direct_detects_singular_system() {
    let grid = Grid::new([2, 2, 2], [1.0, 1.0, 1.0]);
    let mut model = grid.model(None);
    model
        .steps
        .push(static_step(Vec::new(), vec![cload(7, 0, 1.0)]));
    let options = SolveOptions {
        max_dense_dofs: 0,
        max_direct_dofs: usize::MAX,
        ..SolveOptions::default()
    };
    assert!(matches!(
        solve_with_options(&model, &options),
        Err(SolveError::Singular { .. })
    ));
}

/// A model with a weighted MPC is reduced sparsely by the direct path and
/// must agree with the dense reduction.
#[test]
fn sparse_direct_handles_mpcs() {
    let grid = Grid::new([1, 1, 1], [1.0, 1.0, 1.0]);
    let mut model = grid.model(None);
    let loads = grid
        .right_face()
        .iter()
        .map(|&node| cload(node, 0, 300.0))
        .collect();
    // u(node 7,x) = 0.5 u(node 5,x) + 0.5 u(node 3,x) on the x = 1 face
    // (the equivalents of nodes 6, 5 and 2 of the cube8 numbering).
    let equation = ccx_model::Equation {
        terms: vec![
            ccx_model::MpcTerm {
                node: 7,
                dof: 0,
                coef: 1.0,
            },
            ccx_model::MpcTerm {
                node: 5,
                dof: 0,
                coef: -0.5,
            },
            ccx_model::MpcTerm {
                node: 3,
                dof: 0,
                coef: -0.5,
            },
        ],
    };
    let mut step = static_step(grid.lateral_constraints(), loads);
    step.equations.push(equation);
    model.steps.push(step);
    let dense = solve_with_options(
        &model,
        &SolveOptions {
            max_dense_dofs: usize::MAX,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    let sparse = solve_with_options(
        &model,
        &SolveOptions {
            max_dense_dofs: 0,
            max_direct_dofs: usize::MAX,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    for node in 0..grid.coords.len() {
        assert!(
            max_difference(
                &dense[0].nodal.displacements[node],
                &sparse[0].nodal.displacements[node]
            ) < 1e-10
        );
    }
    // The constraint is satisfied by both.
    approx(
        sparse[0].nodal.displacements[7][0],
        0.5 * (sparse[0].nodal.displacements[5][0] + sparse[0].nodal.displacements[3][0]),
        1e-10,
    );
}

// ---------------------------------------------------------------------------
// Assembly API
// ---------------------------------------------------------------------------

/// Total mass `1ᵀ M 1` must equal `rho * V` for a consistent mass matrix.
#[test]
fn consistent_mass_total_equals_density_times_volume() {
    let grid = Grid::new([3, 2, 4], [1.5, 1.0, 2.0]);
    let rho = 2.5;
    let model = grid.model(Some(rho));
    let mass = assemble_mass(&model).unwrap();
    let dofmap = assemble_stiffness(&model).unwrap().dofmap;
    let mut ones = vec![0.0; dofmap.ndof];
    for node in 0..grid.coords.len() {
        if let Some(dof) = dofmap.dof(node, 0) {
            ones[dof] = 1.0;
        }
    }
    // `1ᵀ M 1` restricted to one displacement component is the total mass.
    let total: f64 = mass.mul(&ones).iter().sum();
    let expected = rho * grid.volume();
    approx(total, expected, 1e-12);
    assert!(mass.is_symmetric(1e-8));

    // Without density the matrix is zero (documented policy), not an error.
    let massless = assemble_mass(&grid.model(None)).unwrap();
    let total: f64 = massless.mul(&ones).iter().sum();
    approx(total, 0.0, 1e-15);
}

/// `assemble_internal_force` is exactly `K u` and vanishes for a rigid-body
/// translation.
#[test]
fn internal_force_equals_stiffness_times_displacement() {
    let grid = Grid::new([2, 2, 3], [1.0, 1.0, 1.0]);
    let model = grid.model(None);
    let system = assemble_stiffness(&model).unwrap();
    let ndof = system.dofmap.ndof;
    let u: Vec<f64> = (0..ndof)
        .map(|dof| 0.001 * (dof as f64 + 1.0) * if dof % 2 == 0 { 1.0 } else { -0.5 })
        .collect();
    let expected = system.stiffness.mul(&u);
    let internal = assemble_internal_force(&model, &u).unwrap();
    approx(max_difference(&internal, &expected), 0.0, 1e-14);

    let mut translation = vec![0.0; ndof];
    for node in 0..grid.coords.len() {
        for component in 0..3 {
            if let Some(dof) = system.dofmap.dof(node, component) {
                translation[dof] = [0.3, -0.2, 0.1][component];
            }
        }
    }
    let force = assemble_internal_force(&model, &translation).unwrap();
    let max_force = force
        .iter()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    assert!(max_force < 1e-9, "rigid translation force {max_force:e}");
}

/// The public external load assembly is the step load vector.
#[test]
fn external_loads_match_the_step() {
    let grid = Grid::new([2, 2, 2], [1.0, 1.0, 1.0]);
    let model = grid.model(None);
    let step = static_step(Vec::new(), vec![cload(3, 0, 12.0), cload(4, 2, -3.0)]);
    let system = assemble_stiffness(&model).unwrap();
    let loads = assemble_external_loads(&model, &step, &system.dofmap).unwrap();
    let sum: f64 = loads.iter().sum();
    approx(sum, 9.0, 1e-15);
}

// ---------------------------------------------------------------------------
// Increments
// ---------------------------------------------------------------------------

/// Four increments of a uniaxial *STATIC step: the load factor, time and
/// displacement grow monotonically and the last increment reproduces the
/// single-increment solution exactly.
#[test]
fn increments_ramp_the_load() {
    let grid = Grid::new([2, 2, 2], [1.0, 1.0, 1.0]);
    let model = uniaxial_model(&grid, 400.0);
    let single = solve(&model).unwrap();
    let incremented = solve_with_options(
        &model,
        &SolveOptions {
            increments: 4,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    assert_eq!(incremented.len(), 4);
    let reference = single[0].nodal.displacements[grid.right_face()[0]][0];
    for (index, result) in incremented.iter().enumerate() {
        let step = index + 1;
        assert_eq!(result.step, 0);
        assert_eq!(result.increment, step);
        approx(result.load_factor, step as f64 / 4.0, 1e-15);
        approx(result.time, step as f64 / 4.0, 1e-15);
        let u = result.nodal.displacements[grid.right_face()[0]][0];
        approx(u, reference * step as f64 / 4.0, 1e-9);
        if index > 0 {
            assert!(u > incremented[index - 1].nodal.displacements[grid.right_face()[0]][0]);
        }
    }
    let last = &incremented[3];
    for node in 0..grid.coords.len() {
        assert!(
            max_difference(
                &last.nodal.displacements[node],
                &single[0].nodal.displacements[node]
            ) < 1e-12
        );
    }
    approx(last.total_force[0], single[0].total_force[0], 1e-15);
}

/// `*STEP, INC=N` is an upper bound, not a number of increments: a linear
/// static step without a `*STATIC` data line runs in one increment (this is
/// the `test/c3d6.inp` case, `INC=100` and a bare `*STATIC`).
#[test]
fn step_inc_is_an_upper_bound_without_a_static_data_line() {
    let grid = Grid::new([1, 1, 1], [1.0, 1.0, 1.0]);
    let mut model = uniaxial_model(&grid, 400.0);
    model.steps[0].increments = 100;
    model.steps[0].time_increment = None;

    let results = solve(&model).unwrap();
    assert_eq!(results.len(), 1);
    assert_eq!(results[0].increment, 1);
    approx(results[0].load_factor, 1.0, 1e-15);
    approx(results[0].time, 1.0, 1e-15);
}

/// A `*STATIC` data line makes the step's `*STEP, INC=` value effective
/// (the parser stores the data-line period in `Step::time_increment`).
#[test]
fn explicit_static_data_uses_the_step_increment_limit() {
    let grid = Grid::new([1, 1, 1], [1.0, 1.0, 1.0]);
    let mut model = uniaxial_model(&grid, 400.0);
    model.steps[0].increments = 4;
    model.steps[0].time_increment = Some(1.0);

    let results = solve(&model).unwrap();
    assert_eq!(results.len(), 4);
    for (index, result) in results.iter().enumerate() {
        assert_eq!(result.increment, index + 1);
        approx(result.load_factor, (index + 1) as f64 / 4.0, 1e-15);
        // The `*STATIC` data-line period is 1.0, spread over four increments.
        approx(result.time, (index + 1) as f64 / 4.0, 1e-15);
    }
}

/// Prescribed displacements are ramped by the same load factor.
#[test]
fn increments_scale_prescribed_displacements() {
    let grid = Grid::new([1, 1, 1], [1.0, 1.0, 1.0]);
    let mut model = grid.model(None);
    let mut boundary = grid.lateral_constraints();
    for &node in &grid.right_face() {
        boundary.push(prescribe(node, 0, 0.01));
    }
    model.steps.push(static_step(boundary, Vec::new()));
    let results = solve_with_options(
        &model,
        &SolveOptions {
            increments: 5,
            ..SolveOptions::default()
        },
    )
    .unwrap();
    for (index, result) in results.iter().enumerate() {
        let expected = 0.01 * (index + 1) as f64 / 5.0;
        for &node in &grid.right_face() {
            approx(result.nodal.displacements[node][0], expected, 1e-12);
        }
    }
}

// ---------------------------------------------------------------------------
// Frequency analysis
// ---------------------------------------------------------------------------

/// First bending frequency of a fixed-fixed (bi-encastrada) beam.
///
/// A single solid element cannot represent the bending curvature (and a single
/// element clamped at both end faces has no free dof at all), so the beam is
/// meshed with ten quadratic CPS8 plane-stress elements along its length and
/// one through the (slender) height.  The analytic result is
/// `f1 = β²/(2π L²) sqrt(E I / (ρ A))` with `β L = 4.73004074` for a doubly
/// clamped Euler–Bernoulli beam; the shear deformation of the 3D solid makes
/// the result slightly lower for a thick beam, hence `L/h = 20`.
#[test]
fn fixed_fixed_beam_first_frequency() {
    let length = 1.0;
    let height = 0.05;
    let thickness = 1.0;
    let rho = 7850.0;
    let along = 10;
    let through = 1;
    // Quadratic element lattice: two nodes per element per direction.
    let nx = 2 * along + 1;
    let ny = 2 * through + 1;
    let index = |i: usize, j: usize| j * nx + i;
    let mut model = ccx_model::Model::new();
    for j in 0..ny {
        for i in 0..nx {
            model
                .add_node(
                    (index(i, j) + 1) as i32,
                    [
                        i as f64 * length / (nx - 1) as f64,
                        j as f64 * height / (ny - 1) as f64,
                        0.0,
                    ],
                )
                .unwrap();
        }
    }
    for j in 0..through {
        for i in 0..along {
            let (i0, j0) = (2 * i, 2 * j);
            let nodes = vec![
                index(i0, j0),
                index(i0 + 2, j0),
                index(i0 + 2, j0 + 2),
                index(i0, j0 + 2),
                index(i0 + 1, j0),
                index(i0 + 2, j0 + 1),
                index(i0 + 1, j0 + 2),
                index(i0, j0 + 1),
            ];
            let id = model.elements.len() as i32 + 1;
            model.elements.push(ccx_model::Element {
                id,
                etype: ElementType::CPS8,
                nodes,
                elset: None,
            });
            model.element_map.insert(id, id as usize - 1);
        }
    }
    model.materials.push(material(Some(rho)));
    model.sections.push(Section::Solid {
        elements: (0..model.elements.len()).collect(),
        material: 0,
        orientation: None,
        thickness: Some(thickness),
    });
    let mut boundary = Vec::new();
    for j in 0..ny {
        for i in [0, nx - 1] {
            let node = index(i, j);
            boundary.push(fix(node, 0));
            boundary.push(fix(node, 1));
        }
    }
    model.steps.push(Step {
        procedure: Procedure::Frequency,
        boundary,
        ..Step::default()
    });

    let options = SolveOptions {
        eigen_modes: 3,
        ..SolveOptions::default()
    };
    let sets = solve_frequency(&model, &options).unwrap();
    assert_eq!(sets.len(), 1);
    assert_eq!(sets[0].step, 0);
    assert_eq!(sets[0].modes.len(), 3);
    let analytic = {
        let area: f64 = thickness * height;
        let inertia: f64 = thickness * height.powi(3) / 12.0;
        let beta: f64 = 4.730_040_74;
        beta.powi(2) / (2.0 * std::f64::consts::PI * length.powi(2))
            * (E * inertia / (rho * area)).sqrt()
    };
    approx(sets[0].modes[0].frequency_hz, analytic, 0.02);
    // Modes are sorted and output in global dof numbering (2 dofs per node).
    for pair in sets[0].modes.windows(2) {
        assert!(pair[0].eigenvalue <= pair[1].eigenvalue);
    }
    // The vector is in global dof numbering of the model (2 dofs per node;
    // the unused interior lattice nodes carry no dofs).
    assert_eq!(
        sets[0].modes[0].vector.len(),
        ccx_solver::DofMap::build(&model).ndof
    );
    // Mass normalisation: φᵀ M φ = 1.
    let mass = assemble_mass(&model).unwrap();
    let phi = &sets[0].modes[0].vector;
    let generalised_mass: f64 = phi.iter().zip(mass.mul(phi)).map(|(a, b)| a * b).sum();
    approx(generalised_mass, 1.0, 1e-9);

    // `solve()` still rejects frequency steps: the driver dispatches to
    // `solve_frequency`.
    assert!(matches!(
        solve(&model),
        Err(SolveError::UnsupportedProcedure(Procedure::Frequency))
    ));
}

/// A model without density has a zero mass matrix; the eigen solver reports
/// it instead of returning bogus modes.
#[test]
fn frequency_without_density_fails() {
    let grid = Grid::new([1, 1, 1], [1.0, 1.0, 1.0]);
    let mut model = grid.model(None);
    // No boundary: all dofs are free, but the mass matrix is zero.
    model.steps.push(Step {
        procedure: Procedure::Frequency,
        ..Step::default()
    });
    assert!(matches!(
        solve_frequency(&model, &SolveOptions::default()),
        Err(SolveError::Eigen(_))
    ));
}
