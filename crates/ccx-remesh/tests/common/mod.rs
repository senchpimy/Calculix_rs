//! Shared helpers for the `ccx-remesh` integration tests.
#![allow(dead_code)]

use ccx_model::{
    ElasticType, ElementType, IntegrationPointResult, Material, Model, Section, StepResult,
};

pub const YOUNG: f64 = 210_000.0;
pub const POISSON: f64 = 0.3;

/// Small material helper.
pub fn steel(name: &str) -> Material {
    Material {
        name: name.to_string(),
        elastic: Some(ccx_model::Elastic {
            kind: ElasticType::Isotropic,
            young: YOUNG,
            poisson: POISSON,
            table: Vec::new(),
        }),
        ..Default::default()
    }
}

/// Build a single-material model from corner coordinates and connectivity.
///
/// Nodes get ids `1..=n`, elements `1..=m`; the element set `ALL` covers every
/// element and each element records `elset = "ALL"`.
pub fn model_from_cells(etype: ElementType, coords: &[[f64; 3]], cells: &[Vec<usize>]) -> Model {
    let mut model = Model::new();
    for (i, x) in coords.iter().enumerate() {
        model.add_node(i as i32 + 1, *x).unwrap();
    }
    for (i, cell) in cells.iter().enumerate() {
        let index = model
            .add_element(i as i32 + 1, etype.clone(), cell.clone())
            .unwrap();
        model.elements[index].elset = Some("ALL".to_string());
    }
    model.materials.push(steel("STEEL"));
    model.sections.push(Section::Solid {
        elements: (0..cells.len()).collect(),
        material: 0,
        orientation: None,
        thickness: Some(1.0),
    });
    model
        .element_sets
        .insert("ALL".to_string(), (0..cells.len()).collect());
    model
}

/// Model of the unit cube meshed with `n^3` C3D8 elements of edge `1/n`.
pub fn hex_grid(n: usize) -> Model {
    let mut coords = Vec::with_capacity((n + 1).pow(3));
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                coords.push([
                    i as f64 / n as f64,
                    j as f64 / n as f64,
                    k as f64 / n as f64,
                ]);
            }
        }
    }
    let index = |i: usize, j: usize, k: usize| i + (n + 1) * (j + (n + 1) * k);
    let mut cells = Vec::with_capacity(n * n * n);
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                cells.push(vec![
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
    model_from_cells(ElementType::C3D8, &coords, &cells)
}

/// Unit cube as one C3D8 element.
pub fn unit_hex() -> Model {
    hex_grid(1)
}

/// Reference tetrahedron with corners at the origin and the unit axes.
pub fn unit_tet() -> Model {
    model_from_cells(
        ElementType::C3D4,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[vec![0, 1, 2, 3]],
    )
}

/// Centroid of the corner nodes of an element.
pub fn element_centroid(model: &Model, element: usize) -> [f64; 3] {
    use ccx_model::ElementFamily;
    let e = &model.elements[element];
    let nodes = e.etype.nodes();
    let corners = match e.etype.family() {
        ElementFamily::Solid3D => match nodes {
            4 | 10 => 4,
            6 | 15 => 6,
            _ => 8,
        },
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain | ElementFamily::Axisymmetric => {
            match nodes {
                3 | 6 => 3,
                _ => 4,
            }
        }
        _ => nodes,
    }
    .min(e.nodes.len());
    let mut c = [0.0; 3];
    for &n in &e.nodes[..corners] {
        for (k, ck) in c.iter_mut().enumerate() {
            *ck += model.nodes[n].x[k];
        }
    }
    let inv = 1.0 / corners as f64;
    c.map(|v| v * inv)
}

/// Build a [`StepResult`] from one integration point per element.
pub fn result_one_ip(model: &Model, stresses: &[[f64; 6]], points: &[[f64; 3]]) -> StepResult {
    assert_eq!(model.elements.len(), stresses.len());
    assert_eq!(model.elements.len(), points.len());
    let ips: Vec<Vec<([f64; 3], [f64; 6])>> = points
        .iter()
        .zip(stresses)
        .map(|(p, s)| vec![(*p, *s)])
        .collect();
    result_from_ips(model, &ips)
}

/// Build a [`StepResult`] whose element integration points are given explicitly.
pub fn result_from_ips(model: &Model, ips: &[Vec<([f64; 3], [f64; 6])>]) -> StepResult {
    assert_eq!(model.elements.len(), ips.len());
    StepResult {
        step: 0,
        increment: 1,
        time: 1.0,
        load_factor: 1.0,
        nodal: Default::default(),
        elements: ips
            .iter()
            .enumerate()
            .map(|(element, points)| ccx_model::ElementResult {
                element,
                integration_points: points
                    .iter()
                    .map(|(point, stress)| IntegrationPointResult {
                        point: *point,
                        strain: [0.0; 6],
                        stress: *stress,
                        energy: 0.0,
                    })
                    .collect(),
            })
            .collect(),
        total_force: [0.0; 3],
    }
}

/// All element centroids of a model.
pub fn centroids(model: &Model) -> Vec<[f64; 3]> {
    (0..model.elements.len())
        .map(|e| element_centroid(model, e))
        .collect()
}

/// Volume of an element computed independently from the crate (corner nodes,
/// six-tet split for hexes).
pub fn test_volume(model: &Model, element: usize) -> f64 {
    let e = &model.elements[element];
    let p = |i: usize| model.nodes[e.nodes[i]].x;
    let tet = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
        (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))
            / 6.0
    };
    match e.nodes.len() {
        4 => tet(p(0), p(1), p(2), p(3)),
        8 => {
            const SPLIT: [[usize; 4]; 6] = [
                [0, 1, 2, 6],
                [0, 2, 3, 6],
                [0, 3, 7, 6],
                [0, 7, 4, 6],
                [0, 4, 5, 6],
                [0, 6, 5, 1],
            ];
            SPLIT
                .iter()
                .map(|t| tet(p(t[0]), p(t[1]), p(t[2]), p(t[3])))
                .sum()
        }
        _ => panic!("unsupported element in test_volume"),
    }
}
