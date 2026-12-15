//! Coupling equations `u_right = R u_left`.

use ccx_model::{Equation, MpcTerm};

use crate::types::{CyclicError, CyclicMap};

/// Build the multi-point constraints of the cyclic symmetry coupling.
///
/// # Equations
///
/// For every node pair `(left, right)` and every translational component
/// `i = 0,1,2` (0-based x/y/z) the constraint is
///
/// ```text
/// u[right,i] - sum_j R[i][j] * u[left,j] = 0        <=>   u_right = R u_left
/// ```
///
/// with `R = ` [`CyclicMap::rotation`] the sector rotation about the cyclic
/// axis. In the [`ccx_model::Equation`] convention the first term is the
/// dependent (slave) dof, so the *right* node carries the `+1` coefficient and
/// the *left* node the `-R[i][j]` coefficients.
///
/// `R` is orthonormal, so exactly one coefficient of each row is `1` (for
/// 0°/180° sectors) or all three are non-zero (`|cos|,|sin| <= 1`); computed
/// entries whose magnitude is `<= tolerance` are omitted, mirroring the
/// `if(dabs(al(number,ndir)).lt.1.d-5) cycle` test in
/// `src/generatecycmpcs.f:271,284`. If the tolerance would drop every term of
/// a row the largest one is kept so the constraint never degenerates into
/// `u[right,i] = 0`.
///
/// # Relation to the Fortran
///
/// `src/generatecycmpcs.f:224-312` generates, for `ndir = 1..3` (1-based) and
/// with the two nodal cylindrical transformation matrices `al` (dependent
/// node) and `ar` (independent node) from `transformatrix.f`,
///
/// ```text
/// sum_n al(n,ndir) u_dep,n  -  sum_n ar(n,ndir) u_ind,n = 0
/// ```
///
/// i.e. the *local* cylindrical components of both nodes are equal. Since
/// `al = R ar` for two nodes of one sector, this is `u_ind = R u_dep`, exactly
/// the equation above (rotation from the dependent/left towards the
/// independent/right side, `doc/CalculiX.tex:12671,21624`). CalculiX makes the
/// *left/dependent* dof the eliminated one (`al` appears on the first, slave
/// term), the port emits the algebraically identical relation with the
/// *right* node as slave, which is the form named in the wave 5 contract.
///
/// # Rotational and scalar dofs
///
/// * `dofs_per_node >= 6`: dofs 3,4,5 are rotations. A rotation is an axial
///   vector and, for a proper rotation (`det R = +1`), transforms with the
///   same matrix as a translation, hence `theta_right = R theta_left`
///   (same coefficients as above). The Fortran never generates these rows
///   (`ndir` only runs over 1..3); the wave 5 contract asks for them, so this
///   is a documented extension.
/// * `3 < dofs_per_node < 6`: dofs 3.. are scalars (temperature, pressure,
///   turbulence variables). CalculiX couples those with a plain
///   `c_right - c_left = 0` (`src/generatecycmpcs.f:314-383`, temperature;
///   lines 385-467, pressure/turbulence), which is reproduced here.
/// * `dofs_per_node < 3` cannot represent the rotation and is rejected.
///
/// Pairs with `left == right` (a full `sectors = 1` model whose two sides are
/// the same node set) are trivially satisfied and generate no equation.
///
/// # Errors
///
/// [`CyclicError::UnmatchedNodes`] when [`CyclicMap`] still reports unpaired
/// nodes, [`CyclicError::UnsupportedDofs`] for `dofs_per_node < 3` and
/// [`CyclicError::InvalidTolerance`] for a negative or non-finite tolerance.
pub fn cyclic_equations(
    map: &CyclicMap,
    dofs_per_node: usize,
    tolerance: f64,
) -> Result<Vec<Equation>, CyclicError> {
    cyclic_equations_with_diameter(map, dofs_per_node, tolerance, 1)
}

/// Cyclic coupling for a selected nodal diameter.
///
/// `diameter = k` uses the sector rotation raised to the `k`-th power, i.e.
/// `u_right = R^k u_left` (`*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX`).
pub fn cyclic_equations_with_diameter(
    map: &CyclicMap,
    dofs_per_node: usize,
    tolerance: f64,
    diameter: usize,
) -> Result<Vec<Equation>, CyclicError> {
    if dofs_per_node < 3 {
        return Err(CyclicError::UnsupportedDofs { dofs_per_node });
    }
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(CyclicError::InvalidTolerance { tolerance });
    }
    if !map.is_complete() {
        return Err(CyclicError::UnmatchedNodes {
            left: map.unmatched_left.len(),
            right: map.unmatched_right.len(),
            first_left: map.unmatched_left.first().copied(),
            first_right: map.unmatched_right.first().copied(),
        });
    }

    let rotation = matrix_power(map.rotation, diameter);
    let mut equations = Vec::with_capacity(map.pairs.len() * dofs_per_node);
    for &(left, right) in &map.pairs {
        if left == right {
            // Identity pairing (single sector): u = R u with R = I.
            continue;
        }
        for (i, row) in rotation.iter().enumerate() {
            equations.push(coupling(right, i, left, *row, 0, tolerance));
        }
        if dofs_per_node >= 6 {
            for (i, row) in rotation.iter().enumerate() {
                equations.push(coupling(right, 3 + i, left, *row, 3, tolerance));
            }
        } else {
            for dof in 3..dofs_per_node {
                equations.push(Equation {
                    terms: vec![
                        MpcTerm {
                            node: right,
                            dof,
                            coef: 1.0,
                        },
                        MpcTerm {
                            node: left,
                            dof,
                            coef: -1.0,
                        },
                    ],
                });
            }
        }
    }
    Ok(equations)
}

/// `rotation^k` (row-major 3x3); `k = 0` is the identity.
fn matrix_power(rotation: [[f64; 3]; 3], mut exponent: usize) -> [[f64; 3]; 3] {
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut result = identity;
    let mut power = rotation;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = multiply(result, power);
        }
        power = multiply(power, power);
        exponent >>= 1;
    }
    result
}

fn multiply(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    out
}

/// One row of the coupling with `right` as the dependent (first) dof.
///
/// `left_base` is 0 for translations and 3 for rotations.
fn coupling(
    right: usize,
    right_dof: usize,
    left: usize,
    row: [f64; 3],
    left_base: usize,
    tolerance: f64,
) -> Equation {
    let mut terms = Vec::with_capacity(4);
    terms.push(MpcTerm {
        node: right,
        dof: right_dof,
        coef: 1.0,
    });
    let mut kept = 0usize;
    for (j, &coef) in row.iter().enumerate() {
        if coef.abs() > tolerance {
            terms.push(MpcTerm {
                node: left,
                dof: left_base + j,
                coef: -coef,
            });
            kept += 1;
        }
    }
    if kept == 0 {
        // Keep the dominant coefficient so the row cannot become u_right = 0.
        let mut jmax = 0usize;
        let mut cmax = row[0].abs();
        for (j, &coef) in row.iter().enumerate() {
            if coef.abs() > cmax {
                cmax = coef.abs();
                jmax = j;
            }
        }
        terms.push(MpcTerm {
            node: left,
            dof: left_base + jmax,
            coef: -row[jmax],
        });
    }
    Equation { terms }
}
