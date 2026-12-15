//! Small Newton driver for contact verification.
//!
//! The driver solves the constant-stiffness system
//!
//! ```text
//! K u = f_ext + F_contact(u)
//! ```
//!
//! where `K` is a given constant (small, dense) stiffness matrix,
//! `f_ext` the external load and `F_contact` the sum of the
//! [`crate::ContactBlock::residual`] vectors. Newton's method uses
//!
//! ```text
//! (K - dF_contact/du) du = f_ext + F_contact(u) - K u
//! ```
//!
//! with the consistent tangent of [`crate::evaluate`]. The master nodes of
//! every contact pair must be fixed: [`crate::ContactBlock`] exposes the
//! slave residual row only (the master rows follow from action/reaction,
//! see the crate docs), and this small driver is meant for contact against
//! a rigid master.
//!
//! The routine is deliberately dense and unoptimised; it is a test and
//! verification helper, not the production nonlinear solver.

use crate::{ContactError, ContactOptions, ContactPairDefinition, ContactState, evaluate};

/// Iteration control of [`newton_solve_contact`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonContactOptions {
    /// Convergence tolerance on the maximum absolute free-dof residual
    /// (force units).
    pub tolerance: f64,
    /// Maximum number of Newton iterations.
    pub max_iterations: usize,
}

impl Default for NewtonContactOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-10,
            max_iterations: 50,
        }
    }
}

/// Solve `K u = f_ext + F_contact(u)` for a small constant `K`.
///
/// * `stiffness` — `ndof x ndof`, row-major, `ndof = 3 * coords.len()`;
/// * `force` — external load, `ndof` entries;
/// * `fixed` — prescribed dof mask, `ndof` entries;
/// * `coords`, `pairs`, `options` — as in [`crate::evaluate`].
///
/// Returns the displacement vector `u` (`ndof` entries). The initial guess
/// is `u = 0`.
pub fn newton_solve_contact(
    stiffness: &[f64],
    force: &[f64],
    fixed: &[bool],
    coords: &[[f64; 3]],
    pairs: &[ContactPairDefinition],
    options: &ContactOptions,
    newton: &NewtonContactOptions,
) -> Result<Vec<f64>, ContactError> {
    let ndof = 3 * coords.len();
    if stiffness.len() != ndof * ndof {
        return Err(ContactError::InvalidSystem(
            "stiffness must be ndof x ndof (ndof = 3 * coords.len())",
        ));
    }
    if force.len() != ndof {
        return Err(ContactError::InvalidSystem(
            "force must have one entry per dof",
        ));
    }
    if fixed.len() != ndof {
        return Err(ContactError::InvalidSystem(
            "fixed must have one entry per dof",
        ));
    }
    if !(newton.tolerance.is_finite() && newton.tolerance > 0.0) {
        return Err(ContactError::InvalidSystem(
            "tolerance must be finite and > 0",
        ));
    }
    if newton.max_iterations == 0 {
        return Err(ContactError::InvalidSystem(
            "max_iterations must be at least 1",
        ));
    }
    for (pi, pair) in pairs.iter().enumerate() {
        for (fi, (nodes, _)) in pair.master.faces.iter().enumerate() {
            for &node in nodes {
                if node >= coords.len() {
                    return Err(ContactError::NodeOutOfRange {
                        pair: pi,
                        face: fi,
                        node,
                        n_nodes: coords.len(),
                    });
                }
                if !fixed[3 * node..3 * node + 3].iter().all(|f| *f) {
                    return Err(ContactError::Unsupported(
                        "free master nodes in newton_solve_contact (only the slave residual row is exposed)",
                    ));
                }
            }
        }
    }

    let free: Vec<usize> = (0..ndof).filter(|&i| !fixed[i]).collect();
    let mut u = vec![0.0; ndof];
    let mut state = ContactState::new(pairs);
    let mut residual_norm = f64::INFINITY;
    for iteration in 0..newton.max_iterations {
        let mut disp = Vec::with_capacity(coords.len());
        for c in u.chunks(3) {
            disp.push([c[0], c[1], c[2]]);
        }
        let blocks = evaluate(pairs, coords, &disp, &mut state, options)?;

        let mut r = force.to_vec();
        for (i, ri) in r.iter_mut().enumerate() {
            let row = &stiffness[i * ndof..(i + 1) * ndof];
            let mut ku = 0.0;
            for (j, &uj) in u.iter().enumerate() {
                ku += row[j] * uj;
            }
            *ri -= ku;
        }
        let mut tangent = stiffness.to_vec();
        for block in &blocks {
            for (node, blk) in &block.tangent {
                let row0 = 3 * block.slave;
                let col0 = 3 * node;
                for i in 0..3 {
                    for c in 0..3 {
                        tangent[(row0 + i) * ndof + col0 + c] -= blk[i][c];
                    }
                }
            }
            for i in 0..3 {
                r[3 * block.slave + i] += block.residual[i];
            }
        }

        residual_norm = free.iter().fold(0.0_f64, |m, &i| m.max(r[i].abs()));
        if !residual_norm.is_finite() {
            return Err(ContactError::InvalidSystem("non-finite residual"));
        }
        if residual_norm <= newton.tolerance {
            return Ok(u);
        }
        let n = free.len();
        let mut a = vec![0.0; n * n];
        for (ii, &i) in free.iter().enumerate() {
            for (jj, &j) in free.iter().enumerate() {
                a[ii * n + jj] = tangent[i * ndof + j];
            }
        }
        let b: Vec<f64> = free.iter().map(|&i| r[i]).collect();
        let du = solve_dense(&a, &b, n).ok_or(ContactError::SingularSystem { iteration })?;
        for (idx, &dof) in free.iter().enumerate() {
            u[dof] += du[idx];
        }
    }
    Err(ContactError::NotConverged {
        iterations: newton.max_iterations,
        residual: residual_norm,
    })
}

/// Dense Gauss-Jordan solve with partial pivoting (test helper).
fn solve_dense(a: &[f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut m = vec![0.0; n * (n + 1)];
    let mut scale = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let v = a[i * n + j];
            m[i * (n + 1) + j] = v;
            scale = scale.max(v.abs());
        }
        m[i * (n + 1) + n] = b[i];
    }
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let tol = 1e-14 * scale;
    for col in 0..n {
        let mut piv = col;
        for row in (col + 1)..n {
            if m[row * (n + 1) + col].abs() > m[piv * (n + 1) + col].abs() {
                piv = row;
            }
        }
        if m[piv * (n + 1) + col].abs() <= tol {
            return None;
        }
        if piv != col {
            for j in col..=n {
                m.swap(col * (n + 1) + j, piv * (n + 1) + j);
            }
        }
        let p = m[col * (n + 1) + col];
        for j in col..=n {
            m[col * (n + 1) + j] /= p;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = m[row * (n + 1) + col];
            if f != 0.0 {
                for j in col..=n {
                    m[row * (n + 1) + j] -= f * m[col * (n + 1) + j];
                }
            }
        }
    }
    Some((0..n).map(|i| m[i * (n + 1) + n]).collect())
}
