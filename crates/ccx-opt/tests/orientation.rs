//! Reference and integration tests for `TYPE=ORIENTATION` sensitivities.
//!
//! `test/sens_disp_orien.inp` is a two-element C3D8 model: element 1 carries
//! `*ORIENTATION, NAME=OR1` (identity local axes) and is loaded by four unit
//! x-forces of `1e6`, element 2 has no orientation.  Its `.frd.ref` contains
//! the displacement sensitivities `DOR1 Rx/Ry/Rz` for the three rotation
//! vector design variables of OR1.  The test assembles the two C3D8 elements
//! with the same `B^T D B` integral, solves the linear static system, and
//! compares `du/dRx`, `du/dRy`, `du/dRz` obtained with the analytic
//! orientation derivative of `ccx-opt` with the reference values.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use ccx_opt::{DenseLinearSolver, GreenSolver, elastic_tensor_orientation_gradient};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn read(name: &str) -> String {
    std::fs::read_to_string(test_dir().join(name))
        .unwrap_or_else(|error| panic!("cannot read test/{name}: {error}"))
}

/// Parses the three-component `DOR1` blocks (`Rx`, `Ry`, `Rz`).
fn parse_dor1(frd: &str) -> HashMap<String, HashMap<usize, [f64; 3]>> {
    let lines: Vec<&str> = frd.lines().collect();
    let mut blocks = HashMap::new();
    let mut index = 0;
    while index < lines.len() {
        let line = lines[index].trim_start();
        if line.starts_with("-4  DOR1") {
            let label = line.split_whitespace().nth(2).unwrap_or("").to_string();
            index += 1;
            let mut values = HashMap::new();
            while index < lines.len() && !lines[index].trim_start().starts_with("-3") {
                let row = lines[index];
                if row.starts_with(" -1") {
                    let node = row[3..13].trim().parse::<usize>().expect("node");
                    let components: [f64; 3] = std::array::from_fn(|component| {
                        row[13 + 12 * component..25 + 12 * component]
                            .trim()
                            .parse::<f64>()
                            .expect("displacement sensitivity")
                    });
                    values.insert(node, components);
                }
                index += 1;
            }
            blocks.insert(label, values);
        }
        index += 1;
    }
    blocks
}

fn determinant3(matrix: &[[f64; 3]; 3]) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

fn inverse3(matrix: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let det = determinant3(matrix);
    let mut out = [[0.0; 3]; 3];
    out[0][0] = (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) / det;
    out[0][1] = -(matrix[0][1] * matrix[2][2] - matrix[0][2] * matrix[2][1]) / det;
    out[0][2] = (matrix[0][1] * matrix[1][2] - matrix[0][2] * matrix[1][1]) / det;
    out[1][0] = -(matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0]) / det;
    out[1][1] = (matrix[0][0] * matrix[2][2] - matrix[0][2] * matrix[2][0]) / det;
    out[1][2] = -(matrix[0][0] * matrix[1][2] - matrix[0][2] * matrix[1][0]) / det;
    out[2][0] = (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]) / det;
    out[2][1] = -(matrix[0][0] * matrix[2][1] - matrix[0][1] * matrix[2][0]) / det;
    out[2][2] = (matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) / det;
    out
}

/// Element stiffness and `dK/dtheta_axis` of a C3D8 element with a rotated
/// orthotropic tensor.  `local_d` is in the `ccx-opt` order
/// `[xx, yy, zz, xy, yz, zx]`.
fn c3d8_matrices(
    coordinates: &[[f64; 3]; 8],
    local_d: &[[f64; 6]; 6],
    orientation: &[[f64; 3]; 3],
    derivative_tensors: Option<&[[[f64; 6]; 6]; 3]>,
) -> (Vec<Vec<f64>>, [Vec<Vec<f64>>; 3]) {
    let d = ccx_opt::elastic_tensor(local_d, orientation);
    let zeros = [[[0.0; 6]; 6]; 3];
    let derivative_tensors = derivative_tensors.unwrap_or(&zeros);
    let mut stiffness = vec![vec![0.0; 24]; 24];
    let mut derivatives = std::array::from_fn(|_| vec![vec![0.0; 24]; 24]);
    let gauss = 0.577_350_269_189_625_7;
    let signs = [-gauss, gauss];
    for &xi in &signs {
        for &eta in &signs {
            for &zeta in &signs {
                let nodes = [
                    [-1.0, -1.0, -1.0],
                    [1.0, -1.0, -1.0],
                    [1.0, 1.0, -1.0],
                    [-1.0, 1.0, -1.0],
                    [-1.0, -1.0, 1.0],
                    [1.0, -1.0, 1.0],
                    [1.0, 1.0, 1.0],
                    [-1.0, 1.0, 1.0],
                ];
                let mut d_natural = [[0.0; 3]; 8];
                for (node, natural) in nodes.iter().enumerate() {
                    let (nx, ny, nz) = (natural[0], natural[1], natural[2]);
                    d_natural[node] = [
                        nx * (1.0 + ny * eta) * (1.0 + nz * zeta) / 8.0,
                        ny * (1.0 + nx * xi) * (1.0 + nz * zeta) / 8.0,
                        nz * (1.0 + nx * xi) * (1.0 + ny * eta) / 8.0,
                    ];
                }
                let mut jacobian = [[0.0; 3]; 3];
                for (node, derivatives) in d_natural.iter().enumerate() {
                    for a in 0..3 {
                        for b in 0..3 {
                            jacobian[a][b] += derivatives[a] * coordinates[node][b];
                        }
                    }
                }
                let det = determinant3(&jacobian).abs();
                let inverse_transpose = {
                    let inverse = inverse3(&jacobian);
                    let mut transposed = [[0.0; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            transposed[i][j] = inverse[j][i];
                        }
                    }
                    transposed
                };
                let mut b = vec![[0.0; 24]; 6];
                for (node, d_nat) in d_natural.iter().enumerate() {
                    let mut d_global = [0.0; 3];
                    for b_axis in 0..3 {
                        for a in 0..3 {
                            d_global[b_axis] += d_nat[a] * inverse_transpose[a][b_axis];
                        }
                    }
                    let base = 3 * node;
                    b[0][base] = d_global[0];
                    b[1][base + 1] = d_global[1];
                    b[2][base + 2] = d_global[2];
                    b[3][base] = d_global[1];
                    b[3][base + 1] = d_global[0];
                    b[4][base + 1] = d_global[2];
                    b[4][base + 2] = d_global[1];
                    b[5][base + 2] = d_global[0];
                    b[5][base] = d_global[2];
                }
                let add = |matrix: &mut Vec<Vec<f64>>, tensor: &[[f64; 6]; 6]| {
                    for i in 0..24 {
                        for j in 0..24 {
                            let mut value = 0.0;
                            for r in 0..6 {
                                for c in 0..6 {
                                    value += b[r][i] * tensor[r][c] * b[c][j] * det;
                                }
                            }
                            matrix[i][j] += value;
                        }
                    }
                };
                add(&mut stiffness, &d);
                for axis in 0..3 {
                    add(&mut derivatives[axis], &derivative_tensors[axis]);
                }
            }
        }
    }
    (stiffness, derivatives)
}

fn solve(matrix: &[Vec<f64>], rhs: &[f64]) -> Vec<f64> {
    let mut solver = DenseLinearSolver::new(matrix.to_vec()).unwrap();
    solver.solve(rhs).unwrap()
}

#[test]
fn sens_disp_orien_matches_reference_displacement_sensitivities() {
    let frd = read("sens_disp_orien.frd.ref");
    let reference = parse_dor1(&frd);
    assert!(reference.contains_key("Rx"));
    assert!(reference.contains_key("Ry"));
    assert!(reference.contains_key("Rz"));

    let coordinates: [[f64; 3]; 12] = [
        [100.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 100.0, 0.0],
        [100.0, 100.0, 0.0],
        [200.0, 100.0, 0.0],
        [200.0, 0.0, 0.0],
        [100.0, 0.0, -100.0],
        [100.0, 100.0, -100.0],
        [0.0, 100.0, -100.0],
        [0.0, 0.0, -100.0],
        [200.0, 0.0, -100.0],
        [200.0, 100.0, -100.0],
    ];
    let elements: [[usize; 8]; 2] = [[5, 0, 3, 4, 10, 6, 7, 11], [0, 1, 2, 3, 6, 9, 8, 7]];
    let local_d: [[f64; 6]; 6] = [
        [500_000.0, 157_200.0, 157_200.0, 0.0, 0.0, 0.0],
        [157_200.0, 400_000.0, 157_200.0, 0.0, 0.0, 0.0],
        [157_200.0, 157_200.0, 300_000.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 126_200.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 126_200.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 126_200.0],
    ];
    let orientation = ccx_opt::orientation_matrix([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]).unwrap();
    let derivative_tensors = elastic_tensor_orientation_gradient(&local_d, &orientation).unwrap();

    // Full 36x36 assembly (12 nodes, 3 dofs).
    let mut stiffness = vec![vec![0.0; 36]; 36];
    let mut derivatives: [Vec<Vec<f64>>; 3] = std::array::from_fn(|_| vec![vec![0.0; 36]; 36]);
    for (element, nodes) in elements.iter().enumerate() {
        let mut element_coordinates = [[0.0; 3]; 8];
        for (local, &node) in nodes.iter().enumerate() {
            element_coordinates[local] = coordinates[node];
        }
        let (k_e, dk_e) = if element == 0 {
            c3d8_matrices(
                &element_coordinates,
                &local_d,
                &orientation,
                Some(&derivative_tensors),
            )
        } else {
            let (k_e, _) = c3d8_matrices(&element_coordinates, &local_d, &orientation, None);
            (
                k_e,
                std::array::from_fn::<_, 3, _>(|_| vec![vec![0.0; 24]; 24]),
            )
        };
        for (local_i, &node_i) in nodes.iter().enumerate() {
            for (local_j, &node_j) in nodes.iter().enumerate() {
                for a in 0..3 {
                    for b in 0..3 {
                        let row = 3 * node_i + a;
                        let column = 3 * node_j + b;
                        stiffness[row][column] += k_e[3 * local_i + a][3 * local_j + b];
                        for axis in 0..3 {
                            derivatives[axis][row][column] +=
                                dk_e[axis][3 * local_i + a][3 * local_j + b];
                        }
                    }
                }
            }
        }
    }

    // Fixed nodes 2, 3, 9, 10 (1-based) in all dofs.
    let fixed_nodes = [1usize, 2, 8, 9];
    let fixed_dofs: Vec<usize> = fixed_nodes
        .iter()
        .flat_map(|&node| [3 * node, 3 * node + 1, 3 * node + 2])
        .collect();
    let active_dofs: Vec<usize> = (0..36).filter(|dof| !fixed_dofs.contains(dof)).collect();
    let reduce = |matrix: &[Vec<f64>]| -> Vec<Vec<f64>> {
        active_dofs
            .iter()
            .map(|&row| {
                active_dofs
                    .iter()
                    .map(|&column| matrix[row][column])
                    .collect()
            })
            .collect()
    };
    let k_reduced = reduce(&stiffness);
    let mut load = vec![0.0; 24];
    // Loads 1e6 in x on nodes 5, 6, 11, 12 (1-based).
    for node in [4usize, 5, 10, 11] {
        let position = active_dofs
            .iter()
            .position(|&dof| dof == 3 * node)
            .expect("loaded dof is active");
        load[position] = 1.0e6;
    }
    let u_active = solve(&k_reduced, &load);
    let mut u_full = vec![0.0; 36];
    for (position, &dof) in active_dofs.iter().enumerate() {
        u_full[dof] = u_active[position];
    }

    for (axis, label) in ["Rx", "Ry", "Rz"].iter().enumerate() {
        let mut rhs = vec![0.0; 24];
        for (row, &dof) in active_dofs.iter().enumerate() {
            let product: f64 = (0..36).map(|j| derivatives[axis][dof][j] * u_full[j]).sum();
            rhs[row] = -product;
        }
        let du_active = solve(&k_reduced, &rhs);
        let mut du_full = vec![0.0; 36];
        for (position, &dof) in active_dofs.iter().enumerate() {
            du_full[dof] = du_active[position];
        }
        let block = &reference[*label];
        let mut max_reference = 0.0_f64;
        let mut max_error = 0.0_f64;
        for node in 0..12usize {
            let expected = block.get(&(node + 1)).copied().unwrap_or([0.0; 3]);
            for component in 0..3 {
                let computed = du_full[3 * node + component];
                max_reference = max_reference.max(expected[component].abs());
                max_error = max_error.max((computed - expected[component]).abs());
            }
        }
        assert!(
            max_error <= 2.5e-3 * max_reference,
            "{label}: max error {max_error} vs reference scale {max_reference}"
        );
    }
}
