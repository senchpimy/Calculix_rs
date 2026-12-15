//! Deterministic synthetic meshes used by every benchmark group.
//!
//! Two families are generated:
//!
//! * **structured grids** ([`structured_hex`], [`structured_quad`]) with a
//!   fixed node numbering and unit-sized domain, used for assembly and solver
//!   scaling;
//! * **single distorted elements** ([`single_element`]) for every supported
//!   element family, used for the per-element throughput tables.
//!
//! The single-element coordinates are generated from the natural coordinates
//! documented in `ccx-fem::shape` and then perturbed smoothly, so every family
//! sees a non-degenerate but genuinely distorted Jacobian.  Nothing here
//! depends on a random number generator: two runs produce byte-identical
//! meshes.

use ccx_model::{BeamShape, Boundary, Cload, ElementType, Material, Model, Section, Step};

use crate::BenchError;

/// Isotropic steel used by all synthetic models (`E = 210 GPa`, `nu = 0.3`,
/// `rho = 7.8e-9 t/mm^3`).
pub fn steel() -> Material {
    Material {
        name: "STEEL".to_string(),
        elastic: Some(ccx_model::Elastic {
            kind: ccx_model::ElasticType::Isotropic,
            young: 210_000.0,
            poisson: 0.3,
            table: Vec::new(),
        }),
        density: Some(7.8e-9),
        ..Material::default()
    }
}

/// Uniform `C3D8` cube mesh of `nx x ny x nz` elements on the unit cube.
///
/// The nodes are numbered lexicographically (`i` fastest, then `j`, then `k`)
/// and every element uses the standard CalculiX `C3D8` ordering.
pub fn structured_hex(nx: usize, ny: usize, nz: usize) -> Model {
    assert!(
        nx > 0 && ny > 0 && nz > 0,
        "mesh dimensions must be positive"
    );
    let mut model = Model::new();
    let stride_i = 1;
    let stride_j = nx + 1;
    let stride_k = (nx + 1) * (ny + 1);
    let node = |i: usize, j: usize, k: usize| k * stride_k + j * stride_j + i * stride_i;
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                let x = [
                    i as f64 / nx as f64,
                    j as f64 / ny as f64,
                    k as f64 / nz as f64,
                ];
                model
                    .add_node((node(i, j, k) + 1) as i32, x)
                    .expect("fresh node ids are unique");
            }
        }
    }
    let mut element_index = 0usize;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let nodes = vec![
                    node(i, j, k),
                    node(i + 1, j, k),
                    node(i + 1, j + 1, k),
                    node(i, j + 1, k),
                    node(i, j, k + 1),
                    node(i + 1, j, k + 1),
                    node(i + 1, j + 1, k + 1),
                    node(i, j + 1, k + 1),
                ];
                model
                    .add_element((element_index + 1) as i32, ElementType::C3D8, nodes)
                    .expect("fresh element ids are unique");
                element_index += 1;
            }
        }
    }
    model.materials.push(steel());
    model.sections.push(Section::Solid {
        elements: (0..element_index).collect(),
        material: 0,
        orientation: None,
        thickness: None,
    });
    model.steps.push(Step::default());
    model
}

/// Uniform `CPS4` plate mesh of `nx x ny` elements on the unit square.
pub fn structured_quad(nx: usize, ny: usize) -> Model {
    assert!(nx > 0 && ny > 0, "mesh dimensions must be positive");
    let mut model = Model::new();
    let stride = nx + 1;
    let node = |i: usize, j: usize| j * stride + i;
    for j in 0..=ny {
        for i in 0..=nx {
            let x = [i as f64 / nx as f64, j as f64 / ny as f64, 0.0];
            model
                .add_node((node(i, j) + 1) as i32, x)
                .expect("fresh node ids are unique");
        }
    }
    let mut element_index = 0usize;
    for j in 0..ny {
        for i in 0..nx {
            let nodes = vec![
                node(i, j),
                node(i + 1, j),
                node(i + 1, j + 1),
                node(i, j + 1),
            ];
            model
                .add_element((element_index + 1) as i32, ElementType::CPS4, nodes)
                .expect("fresh element ids are unique");
            element_index += 1;
        }
    }
    model.materials.push(steel());
    model.sections.push(Section::Solid {
        elements: (0..element_index).collect(),
        material: 0,
        orientation: None,
        thickness: Some(1.0),
    });
    model.steps.push(Step::default());
    model
}

/// Clamp the `x = min` face of a structured mesh and load the `x = max` face
/// with a total force of 1.0 in `load_dof`.
///
/// The number of clamped dofs per node comes from the solver dispatch
/// (`dofs_per_node`), so the same helper works for `C3D8` (3 dofs) and `CPS4`
/// (2 dofs).  Returns the number of loaded nodes.
pub fn clamp_left_and_load(model: &mut Model, load_dof: usize) -> usize {
    let ndofs = ccx_solver::dofs_per_node(&model.elements[0].etype);
    let xmin = model
        .nodes
        .iter()
        .map(|n| n.x[0])
        .fold(f64::INFINITY, f64::min);
    let xmax = model
        .nodes
        .iter()
        .map(|n| n.x[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let scale = model
        .nodes
        .iter()
        .map(|n| n.x[0].abs())
        .fold(1.0_f64, f64::max);
    let tol = 1.0e-9 * scale;

    model.initial_boundary.clear();
    model.steps[0].boundary.clear();
    model.steps[0].cload.clear();
    for (index, node) in model.nodes.iter().enumerate() {
        if (node.x[0] - xmin).abs() <= tol {
            for dof in 0..ndofs {
                model.initial_boundary.push(Boundary {
                    node: index,
                    first_dof: dof,
                    last_dof: dof,
                    value: 0.0,
                    explicit_value: true,
                });
            }
        }
    }
    let loaded: Vec<usize> = model
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| (node.x[0] - xmax).abs() <= tol)
        .map(|(index, _)| index)
        .collect();
    let share = if loaded.is_empty() {
        0.0
    } else {
        1.0 / loaded.len() as f64
    };
    for &node in &loaded {
        model.steps[0].cload.push(Cload {
            node,
            dof: load_dof,
            value: share,
        });
    }
    loaded.len()
}

// ---------------------------------------------------------------------------
// Single distorted elements
// ---------------------------------------------------------------------------

fn midpoint(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        0.5 * (a[0] + b[0]),
        0.5 * (a[1] + b[1]),
        0.5 * (a[2] + b[2]),
    ]
}

fn with_midsides(corners: &[[f64; 3]], edges: &[(usize, usize)]) -> Vec<[f64; 3]> {
    let mut nodes = corners.to_vec();
    for &(a, b) in edges {
        nodes.push(midpoint(corners[a], corners[b]));
    }
    nodes
}

/// Natural coordinates of the nodes of each supported shape family.
fn natural_nodes(etype: &ElementType) -> Option<Vec<[f64; 3]>> {
    use ElementType::*;
    let hex8 = vec![
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];
    let hex_edges = [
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
    ];
    let tet = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let tet_edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
    let wedge = vec![
        [0.0, 0.0, -1.0],
        [1.0, 0.0, -1.0],
        [0.0, 1.0, -1.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let wedge_edges = [
        (0, 1),
        (1, 2),
        (2, 0),
        (3, 4),
        (4, 5),
        (5, 3),
        (0, 3),
        (1, 4),
        (2, 5),
    ];
    let quad = vec![
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
    ];
    let quad_edges = [(0, 1), (1, 2), (2, 3), (3, 0)];
    Some(match etype {
        C3D4 => tet,
        C3D10 => with_midsides(&tet, &tet_edges),
        C3D6 => wedge,
        C3D15 => with_midsides(&wedge, &wedge_edges),
        C3D8 | C3D8R | C3D8I => hex8,
        C3D20 | C3D20R => with_midsides(&hex8, &hex_edges),
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | M3D4 | M3D4R | S4 | S4R => quad,
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | M3D8 | M3D8R | S8 | S8R => {
            with_midsides(&quad, &quad_edges)
        }
        T3D2 | B31 | B31R => vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        B32 | B32R => vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
        _ => return None,
    })
}

/// Smooth, deterministic distortion of a natural coordinate.
fn distort(p: [f64; 3]) -> [f64; 3] {
    let s = (1.7 * p[0] + 2.3 * p[1] + 0.9 * p[2] + 0.4).sin();
    let t = (2.1 * p[1] - 1.3 * p[2] + 0.2).cos();
    [0.035 * s, 0.03 * t, 0.025 * (s + t)]
}

/// Map a natural coordinate to the physical element used by the benchmark.
fn physical(etype: &ElementType, p: [f64; 3]) -> [f64; 3] {
    use ElementType::*;
    let d = distort(p);
    match etype {
        C3D8 | C3D8R | C3D8I | C3D20 | C3D20R => [
            0.12 + 0.5 * (p[0] + 1.0) + d[0],
            0.1 + 0.5 * (p[1] + 1.0) + d[1],
            0.08 + 0.5 * (p[2] + 1.0) + d[2],
        ],
        C3D4 | C3D10 => [0.1 + p[0] + d[0], 0.12 + p[1] + d[1], 0.08 + p[2] + d[2]],
        C3D6 | C3D15 => [
            0.1 + p[0] + d[0],
            0.12 + p[1] + d[1],
            0.1 + 0.5 * (p[2] + 1.0) + d[2],
        ],
        CPS4 | CPS4R | CPE4 | CPE4R | S4 | S4R => [
            0.5 * (p[0] + 1.0) + d[0] * 0.2,
            0.5 * (p[1] + 1.0) + d[1] * 0.2,
            0.01 * (std::f64::consts::PI * 0.5 * (p[0] + 1.0)).sin(),
        ],
        CPS8 | CPS8R | CPE8 | CPE8R | S8 | S8R => [
            0.5 * (p[0] + 1.0) + d[0] * 0.2,
            0.5 * (p[1] + 1.0) + d[1] * 0.2,
            0.01 * (std::f64::consts::PI * 0.5 * (p[0] + 1.0)).sin(),
        ],
        CAX4 | CAX4R | CAX8 | CAX8R => [
            1.0 + 0.5 * p[0] + 0.2 * d[0],
            0.5 * (p[1] + 1.0) + 0.2 * d[1],
            0.0,
        ],
        M3D4 | M3D4R | M3D8 | M3D8R => [
            0.5 * (p[0] + 1.0) + d[0] * 0.2,
            0.5 * (p[1] + 1.0) + d[1] * 0.2,
            0.02 * (std::f64::consts::PI * 0.5 * (p[0] + 1.0)).sin(),
        ],
        T3D2 | B31 | B31R => [p[0], 0.06 * p[0], 0.03 * p[0] * p[0]],
        B32 | B32R => [
            p[0],
            0.08 * p[0] * (1.0 - p[0]),
            0.05 * (std::f64::consts::PI * p[0]).sin(),
        ],
        _ => p,
    }
}

fn section_for(etype: &ElementType) -> Section {
    use ElementType::*;
    let elements = vec![0usize];
    match etype {
        M3D4 | M3D4R | M3D8 | M3D8R => Section::Membrane {
            elements,
            material: 0,
            thickness: 0.05,
            orientation: None,
            offset: 0.0,
            nodal_thickness: false,
            layers: Vec::new(),
        },
        B31 | B32 | B31R | B32R => Section::Beam {
            elements,
            material: 0,
            orientation: None,
            thickness: [0.1, 0.2],
            shape: Some(BeamShape::Rectangular {
                width: 0.1,
                height: 0.2,
            }),
            normal: None,
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: None,
        },
        S4 | S8 | S4R | S8R => Section::Shell {
            elements,
            material: 0,
            orientation: None,
            thickness: 0.01,
            offset: 0.0,
            nodal_thickness: false,
            layers: Vec::new(),
        },
        _ => {
            let thickness = match etype {
                T3D2 => Some(0.01),
                CPS4 | CPS4R | CPE4 | CPE4R | CPS8 | CPS8R | CPE8 | CPE8R => Some(1.0),
                _ => None,
            };
            Section::Solid {
                elements,
                material: 0,
                orientation: None,
                thickness,
            }
        }
    }
}

/// Build a one-element model of `etype` with a distorted geometry.
///
/// The element is the only element of the model and its index is `0`.  The
/// section and material are set up exactly as `ccx-solver`'s dispatch expects
/// (solid section with thickness/area for plane and truss elements, membrane,
/// beam and shell sections for the corresponding families).
pub fn single_element(etype: ElementType) -> Result<Model, BenchError> {
    let natural =
        natural_nodes(&etype).ok_or_else(|| BenchError::Unsupported(format!("{etype:?}")))?;
    let mut model = Model::new();
    for (index, p) in natural.iter().enumerate() {
        let x = physical(&etype, *p);
        model.add_node((index + 1) as i32, x)?;
    }
    let connectivity: Vec<usize> = (0..natural.len()).collect();
    model.add_element(1, etype, connectivity)?;
    model.materials.push(steel());
    model.sections.push(section_for(&model.elements[0].etype));
    Ok(model)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn structured_hex_counts_and_numbering() {
        let model = structured_hex(2, 3, 4);
        assert_eq!(model.nodes.len(), 3 * 4 * 5);
        assert_eq!(model.elements.len(), 2 * 3 * 4);
        assert_eq!(model.sections.len(), 1);
        assert_eq!(model.sections[0].elements().len(), 24);
        // Lexicographic numbering: node 1 -> (0,0,0); node 2 -> (1,0,0).
        assert_eq!(model.nodes[0].x, [0.0, 0.0, 0.0]);
        assert_eq!(model.nodes[1].x, [0.5, 0.0, 0.0]);
        // Every element must have 8 distinct, in-range nodes.
        for element in &model.elements {
            let unique: BTreeSet<usize> = element.nodes.iter().copied().collect();
            assert_eq!(unique.len(), 8);
            assert!(element.nodes.iter().all(|&n| n < model.nodes.len()));
        }
        assert_eq!(model.steps.len(), 1);
    }

    #[test]
    fn structured_quad_counts_and_connectivity() {
        let model = structured_quad(3, 2);
        assert_eq!(model.nodes.len(), 4 * 3);
        assert_eq!(model.elements.len(), 6);
        assert_eq!(model.sections[0].elements().len(), 6);
        assert!(model.nodes.iter().all(|n| n.x[0] >= 0.0 && n.x[0] <= 1.0));
        assert!(model.nodes.iter().all(|n| n.x[1] >= 0.0 && n.x[1] <= 1.0));
        // First cell is (0,0),(1,0),(1,1),(0,1).
        assert_eq!(model.elements[0].nodes, vec![0, 1, 5, 4]);
    }

    #[test]
    fn clamp_and_load_hits_the_two_faces() {
        let mut model = structured_hex(4, 3, 2);
        let loaded = clamp_left_and_load(&mut model, 2);
        assert_eq!(loaded, 4 * 3);
        assert_eq!(model.initial_boundary.len(), 4 * 3 * 3);
        assert_eq!(model.steps[0].cload.len(), 4 * 3);
        let total: f64 = model.steps[0].cload.iter().map(|c| c.value).sum();
        assert!((total - 1.0).abs() < 1e-14);
        for boundary in &model.initial_boundary {
            assert_eq!(model.nodes[boundary.node].x[0], 0.0);
        }
    }

    #[test]
    fn clamp_and_load_works_for_plane_meshes() {
        let mut model = structured_quad(5, 4);
        let loaded = clamp_left_and_load(&mut model, 1);
        assert_eq!(loaded, 5);
        assert_eq!(model.initial_boundary.len(), 5 * 2);
        assert_eq!(model.steps[0].cload.len(), 5);
    }

    #[test]
    fn single_element_covers_every_benchmarked_family() {
        let types = [
            ElementType::C3D8,
            ElementType::C3D8I,
            ElementType::C3D20,
            ElementType::C3D20R,
            ElementType::C3D4,
            ElementType::C3D6,
            ElementType::C3D10,
            ElementType::C3D15,
            ElementType::CPS4,
            ElementType::CPE4,
            ElementType::CPS8,
            ElementType::CPE8,
            ElementType::CAX4,
            ElementType::CAX8,
            ElementType::M3D4,
            ElementType::B31,
            ElementType::B32,
            ElementType::S4,
            ElementType::S8,
            ElementType::T3D2,
        ];
        for etype in types {
            let model = single_element(etype.clone()).unwrap();
            assert_eq!(model.nodes.len(), etype.nodes(), "{etype:?}");
            assert_eq!(model.elements.len(), 1);
            let stiffness = ccx_solver::element_stiffness(&model, 0)
                .unwrap_or_else(|e| panic!("{etype:?} stiffness failed: {e}"));
            let ndofs = ccx_solver::element_dofs_per_node(&model, &model.elements[0]);
            assert_eq!(
                stiffness.len(),
                model.nodes.len() * ndofs * model.nodes.len() * ndofs,
                "{etype:?} stiffness size"
            );
            let u: Vec<f64> = (0..model.nodes.len() * ndofs)
                .map(|i| 1.0e-4 * (i as f64 + 1.0).sin())
                .collect();
            let results = ccx_solver::element_results(&model, 0, &u)
                .unwrap_or_else(|e| panic!("{etype:?} results failed: {e}"));
            assert!(
                !results.is_empty(),
                "{etype:?} produced no integration points"
            );
        }
    }

    #[test]
    fn unsupported_element_is_a_clear_error() {
        let error = single_element(ElementType::SPRINGA).unwrap_err();
        assert!(matches!(error, BenchError::Unsupported(_)));
    }
}
