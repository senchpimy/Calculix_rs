//! Convergence of the ZZ estimator on a singular problem.
//!
//! The domain is an L-shaped, degenerate polygon: the unit square with a slit
//! from `(0, 0.5)` to `(0.5, 0.5)` (a re-entrant angle of `2 pi`).  The exact
//! solution is the mode-I crack field, for which the displacement behaves like
//! `r^(1/2)` at the tip; the energy norm of the linear finite element error
//! therefore converges as `O(h^(1/2))`.
//!
//! The test solves the plane-stress problem with a self-contained P1 (CST)
//! solver (no other ccx crate is used) under the tractions of the exact field on
//! the outer boundary.  This avoids a spurious Dirichlet discontinuity at the
//! crack mouth.  Three degrees of freedom are pinned to remove the rigid-body
//! modes; a rigid-body motion does not change the stresses.  The element
//! stresses are passed to [`zienkiewicz_zhu`] and the slope of `log ||e||`
//! against `log h` is fitted.

mod common;

use ccx_model::{ElementType, Model};
use ccx_remesh::{ErrorNorm, element_volume, zienkiewicz_zhu};
use common::model_from_cells;
use std::collections::BTreeSet;

const YOUNG: f64 = 1.0;
const POISSON: f64 = 0.3;
const K_I: f64 = 1.0;

fn exact_stress(x: f64, y: f64) -> [f64; 6] {
    let dx = x - 0.5;
    let dy = y - 0.5;
    let r = (dx * dx + dy * dy).sqrt().max(1e-300);
    let theta = dy.atan2(dx);
    let factor = K_I / (2.0 * std::f64::consts::PI * r).sqrt();
    let c = (theta / 2.0).cos();
    let s = (theta / 2.0).sin();
    let c3 = (3.0 * theta / 2.0).cos();
    let s3 = (3.0 * theta / 2.0).sin();
    [
        factor * c * (1.0 - s * s3),
        factor * c * (1.0 + s * s3),
        0.0,
        factor * s * c * c3,
        0.0,
        0.0,
    ]
}

/// `s^T D^-1 s` for plane stress with `zz = 0`.
fn energy_density(s: &[f64; 6]) -> f64 {
    let strain = [
        (s[0] - POISSON * (s[1] + s[2])) / YOUNG,
        (s[1] - POISSON * (s[0] + s[2])) / YOUNG,
        (s[2] - POISSON * (s[0] + s[1])) / YOUNG,
        2.0 * (1.0 + POISSON) * s[3] / YOUNG,
        2.0 * (1.0 + POISSON) * s[4] / YOUNG,
        2.0 * (1.0 + POISSON) * s[5] / YOUNG,
    ];
    s.iter().zip(strain.iter()).map(|(a, b)| a * b).sum()
}

fn on_outer_boundary(p: [f64; 3]) -> bool {
    p[0] <= 1e-12 || p[0] >= 1.0 - 1e-12 || p[1] <= 1e-12 || p[1] >= 1.0 - 1e-12
}

/// Slit-square mesh with `n` intervals along each direction (`n` even).
fn slit_mesh(n: usize) -> Model {
    assert!(n.is_multiple_of(2));
    let half = n / 2;
    let mut coords: Vec<[f64; 3]> = Vec::new();
    let push = |i: usize, iy: usize, coords: &mut Vec<[f64; 3]>| {
        let index = coords.len();
        coords.push([i as f64 / n as f64, iy as f64 / n as f64, 0.0]);
        index
    };

    let mut lower = vec![vec![0usize; n + 1]; half + 1];
    for (j, row) in lower.iter_mut().enumerate() {
        for (i, slot) in row.iter_mut().enumerate() {
            *slot = push(i, j, &mut coords);
        }
    }

    // Interface row: shared on the ligament (x >= 0.5), duplicated lips on the
    // crack (x < 0.5).
    let mut upper = vec![vec![0usize; n + 1]; half + 1];
    for i in 0..=n {
        upper[0][i] = if i >= half {
            lower[half][i]
        } else {
            push(i, half, &mut coords)
        };
    }
    for (j, row) in upper.iter_mut().enumerate().skip(1) {
        for (i, slot) in row.iter_mut().enumerate() {
            *slot = push(i, half + j, &mut coords);
        }
    }

    let mut cells: Vec<Vec<usize>> = Vec::new();
    for j in 0..half {
        for i in 0..n {
            let a = lower[j][i];
            let b = lower[j][i + 1];
            let c = lower[j + 1][i + 1];
            let d = lower[j + 1][i];
            cells.push(vec![a, b, c]);
            cells.push(vec![a, c, d]);
            let a = upper[j][i];
            let b = upper[j][i + 1];
            let c = upper[j + 1][i + 1];
            let d = upper[j + 1][i];
            cells.push(vec![a, b, c]);
            cells.push(vec![a, c, d]);
        }
    }

    let mut model = model_from_cells(ElementType::CPS3, &coords, &cells);
    model.materials[0].elastic.as_mut().unwrap().young = YOUNG;
    model.materials[0].elastic.as_mut().unwrap().poisson = POISSON;
    model
}

fn plane_stress_matrix() -> [[f64; 3]; 3] {
    let c = YOUNG / (1.0 - POISSON * POISSON);
    [
        [c, c * POISSON, 0.0],
        [c * POISSON, c, 0.0],
        [0.0, 0.0, c * (1.0 - POISSON) / 2.0],
    ]
}

/// CST strain-displacement matrix (3 x 6).
fn b_matrix(p: &[[f64; 3]]) -> ([[f64; 6]; 3], f64) {
    let area = 0.5
        * ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]));
    assert!(area > 0.0, "negative element area");
    let inv = 0.5 / area;
    (
        [
            [
                inv * (p[1][1] - p[2][1]),
                0.0,
                inv * (p[2][1] - p[0][1]),
                0.0,
                inv * (p[0][1] - p[1][1]),
                0.0,
            ],
            [
                0.0,
                inv * (p[2][0] - p[1][0]),
                0.0,
                inv * (p[0][0] - p[2][0]),
                0.0,
                inv * (p[1][0] - p[0][0]),
            ],
            [
                inv * (p[2][0] - p[1][0]),
                inv * (p[1][1] - p[2][1]),
                inv * (p[0][0] - p[2][0]),
                inv * (p[2][1] - p[0][1]),
                inv * (p[1][0] - p[0][0]),
                inv * (p[0][1] - p[1][1]),
            ],
        ],
        area,
    )
}

fn assemble(model: &Model) -> Vec<Vec<(usize, f64)>> {
    let ndof = 2 * model.nodes.len();
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ndof];
    let d = plane_stress_matrix();
    for element in &model.elements {
        let ids = &element.nodes;
        let p: Vec<[f64; 3]> = ids.iter().map(|&n| model.nodes[n].x).collect();
        let (b, area) = b_matrix(&p);
        let mut ke = [[0.0; 6]; 6];
        for a in 0..6 {
            for c in 0..6 {
                let mut sum = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        sum += b[i][a] * d[i][j] * b[j][c];
                    }
                }
                ke[a][c] = sum * area;
            }
        }
        let dofs = [
            2 * ids[0],
            2 * ids[0] + 1,
            2 * ids[1],
            2 * ids[1] + 1,
            2 * ids[2],
            2 * ids[2] + 1,
        ];
        for (a, &da) in dofs.iter().enumerate() {
            for (c, &dc) in dofs.iter().enumerate() {
                rows[da].push((dc, ke[a][c]));
            }
        }
    }
    rows
}

/// Consistent nodal loads from the exact tractions on the outer boundary.
fn boundary_loads(model: &Model) -> Vec<f64> {
    let ndof = 2 * model.nodes.len();
    let mut loads = vec![0.0; ndof];
    let mut edges: BTreeSet<(usize, usize)> = BTreeSet::new();
    for element in &model.elements {
        let nodes = &element.nodes;
        for (a, b) in [
            (nodes[0], nodes[1]),
            (nodes[1], nodes[2]),
            (nodes[2], nodes[0]),
        ] {
            edges.insert(if a < b { (a, b) } else { (b, a) });
        }
    }
    // Two-point Gauss rule along each boundary edge.
    let gauss = [0.5 - 0.5 / 3.0_f64.sqrt(), 0.5 + 0.5 / 3.0_f64.sqrt()];
    for (a, b) in edges {
        let (pa, pb) = (model.nodes[a].x, model.nodes[b].x);
        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
        // Only edges whose midpoint lies on the boundary are boundary edges;
        // checking the endpoints alone would also catch the corner diagonals.
        if !on_outer_boundary([mid[0], mid[1], 0.0]) {
            continue;
        }
        let length = ((pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2)).sqrt();
        let normal = if mid[0] <= 1e-12 {
            [-1.0, 0.0]
        } else if mid[0] >= 1.0 - 1e-12 {
            [1.0, 0.0]
        } else if mid[1] <= 1e-12 {
            [0.0, -1.0]
        } else {
            [0.0, 1.0]
        };
        for xi in gauss {
            let x = pa[0] + xi * (pb[0] - pa[0]);
            let y = pa[1] + xi * (pb[1] - pa[1]);
            let s = exact_stress(x, y);
            let tx = s[0] * normal[0] + s[3] * normal[1];
            let ty = s[3] * normal[0] + s[1] * normal[1];
            // Gauss weight 1 each, Jacobian L/2, linear edge shape functions.
            let weight = 0.5 * length;
            loads[2 * a] += weight * (1.0 - xi) * tx;
            loads[2 * a + 1] += weight * (1.0 - xi) * ty;
            loads[2 * b] += weight * xi * tx;
            loads[2 * b + 1] += weight * xi * ty;
        }
    }
    // classify again cheaply for diagnostics
    for (a, b) in BTreeSet::<usize>::new()
        .iter()
        .copied()
        .map(|_| (0usize, 0usize))
    {
        let _ = (a, b);
    }
    loads
}

fn matvec(rows: &[Vec<(usize, f64)>], x: &[f64]) -> Vec<f64> {
    rows.iter()
        .map(|row| row.iter().map(|&(c, v)| v * x[c]).sum())
        .collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn solve(model: &Model) -> Vec<[f64; 2]> {
    let rows = assemble(model);
    let ndof = rows.len();
    let load = boundary_loads(model);

    // Pin three degrees of freedom to remove the rigid-body modes.
    let mut fixed = vec![false; ndof];
    let boundary: Vec<usize> = (0..model.nodes.len())
        .filter(|&i| on_outer_boundary(model.nodes[i].x))
        .collect();
    assert!(boundary.len() >= 2);
    fixed[2 * boundary[0]] = true;
    fixed[2 * boundary[0] + 1] = true;
    fixed[2 * boundary[1] + 1] = true;

    let free: Vec<usize> = (0..ndof).filter(|&d| !fixed[d]).collect();
    assert!(!free.is_empty());
    let rhs: Vec<f64> = free.iter().map(|&d| load[d]).collect();
    let rhs_norm = dot(&rhs, &rhs).sqrt();

    let diag: Vec<f64> = free
        .iter()
        .map(|&d| {
            rows[d]
                .iter()
                .filter(|(c, _)| *c == d)
                .map(|(_, v)| v)
                .sum::<f64>()
        })
        .collect();
    assert!(diag.iter().all(|v| *v > 0.0));

    let apply = |x: &[f64]| -> Vec<f64> {
        let mut full = vec![0.0; ndof];
        for (i, &d) in free.iter().enumerate() {
            full[d] = x[i];
        }
        let y = matvec(&rows, &full);
        free.iter().map(|&d| y[d]).collect()
    };

    let mut x = vec![0.0; free.len()];
    let mut r = rhs.clone();
    let mut z: Vec<f64> = r.iter().zip(&diag).map(|(a, b)| a / b).collect();
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let tolerance = 1e-12 * rhs_norm.max(1e-300);
    for _ in 0..20_000 {
        if dot(&r, &r).sqrt() <= tolerance {
            break;
        }
        let ap = apply(&p);
        let p_ap = dot(&p, &ap);
        if p_ap <= 0.0 {
            // Round-off at (numerical) convergence.
            break;
        }
        let alpha = rz / p_ap;
        for i in 0..x.len() {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        z = r.iter().zip(&diag).map(|(a, b)| a / b).collect();
        let rz_new = dot(&r, &z);
        let beta = rz_new / rz;
        for i in 0..p.len() {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    let residual = dot(&r, &r).sqrt();
    assert!(
        residual <= 1e-6 * rhs_norm.max(1e-300),
        "CG did not converge: {residual}"
    );

    let mut u = vec![0.0; ndof];
    for (i, &d) in free.iter().enumerate() {
        u[d] = x[i];
    }
    u.as_chunks::<2>().0.iter().map(|c| [c[0], c[1]]).collect()
}

fn stresses(model: &Model, u: &[[f64; 2]]) -> Vec<[f64; 6]> {
    let d = plane_stress_matrix();
    model
        .elements
        .iter()
        .map(|element| {
            let ids = &element.nodes;
            let p: Vec<[f64; 3]> = ids.iter().map(|&n| model.nodes[n].x).collect();
            let (b, _) = b_matrix(&p);
            let local = [
                u[ids[0]][0],
                u[ids[0]][1],
                u[ids[1]][0],
                u[ids[1]][1],
                u[ids[2]][0],
                u[ids[2]][1],
            ];
            let mut strain = [0.0; 3];
            for (i, si) in strain.iter_mut().enumerate() {
                *si = (0..6).map(|j| b[i][j] * local[j]).sum();
            }
            let mut stress = [0.0; 3];
            for (i, si) in stress.iter_mut().enumerate() {
                *si = (0..3).map(|j| d[i][j] * strain[j]).sum();
            }
            [stress[0], stress[1], 0.0, stress[2], 0.0, 0.0]
        })
        .collect()
}

fn true_error_squared(model: &Model, sigma_h: &[[f64; 6]]) -> f64 {
    let mut total = 0.0;
    for (ei, element) in model.elements.iter().enumerate() {
        let p: Vec<[f64; 3]> = element.nodes.iter().map(|&n| model.nodes[n].x).collect();
        let area = element_volume(model, ei).unwrap();
        let mids = [
            [0.5 * (p[0][0] + p[1][0]), 0.5 * (p[0][1] + p[1][1])],
            [0.5 * (p[1][0] + p[2][0]), 0.5 * (p[1][1] + p[2][1])],
            [0.5 * (p[2][0] + p[0][0]), 0.5 * (p[2][1] + p[0][1])],
        ];
        let mut sum = 0.0;
        for [x, y] in mids {
            let exact = exact_stress(x, y);
            let difference: [f64; 6] = std::array::from_fn(|i| sigma_h[ei][i] - exact[i]);
            sum += energy_density(&difference);
        }
        total += area * sum / 3.0;
    }
    total
}

fn slope(points: &[(f64, f64)]) -> f64 {
    // Least-squares slope of ln(error) against ln(h).
    let n = points.len() as f64;
    let sum_x: f64 = points.iter().map(|(x, _)| x.ln()).sum();
    let sum_y: f64 = points.iter().map(|(_, y)| y.ln()).sum();
    let sum_xx: f64 = points.iter().map(|(x, _)| x.ln().powi(2)).sum();
    let sum_xy: f64 = points.iter().map(|(x, y)| x.ln() * y.ln()).sum();
    (n * sum_xy - sum_x * sum_y) / (n * sum_xx - sum_x * sum_x)
}

#[test]
fn zz_error_converges_at_the_singularity_rate() {
    let sizes = [16usize, 32, 64];
    let mut estimated = Vec::with_capacity(sizes.len());
    let mut true_values = Vec::with_capacity(sizes.len());
    for &n in &sizes {
        let model = slit_mesh(n);
        let u = solve(&model);
        let sigma = stresses(&model, &u);
        let points = common::centroids(&model);
        let result = common::result_one_ip(&model, &sigma, &points);
        let estimate = zienkiewicz_zhu(&model, &[result], ErrorNorm::Energy).unwrap();
        let truth = true_error_squared(&model, &sigma).sqrt();
        eprintln!(
            "n={n:3} elements={:5} zz={:.6e} true={:.6e} effectivity={:.3}",
            model.elements.len(),
            estimate.global,
            truth,
            estimate.global / truth
        );
        assert!(estimate.global > 0.0);
        assert!(truth > 0.0);
        let effectivity = estimate.global / truth;
        assert!(
            (0.5..1.5).contains(&effectivity),
            "effectivity {effectivity} out of range"
        );
        estimated.push((1.0 / n as f64, estimate.global));
        true_values.push((1.0 / n as f64, truth));
    }

    let p_est = slope(&estimated);
    let p_true = slope(&true_values);
    eprintln!("observed rates: zz p={p_est:.3}, true p={p_true:.3}");
    assert!(
        (0.35..0.65).contains(&p_est),
        "ZZ convergence order {p_est} is not approximately 0.5"
    );
    assert!(
        (0.35..0.65).contains(&p_true),
        "true convergence order {p_true} is not approximately 0.5"
    );
}
