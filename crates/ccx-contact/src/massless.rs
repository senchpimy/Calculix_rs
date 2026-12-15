//! Massless / proximal-point contact (`../src/massless.c`, `inclusion.f`,
//! `detectactivecont.f`; `../doc/CalculiX.tex` lines 10054-10554).
//!
//! CalculiX's massless explicit-dynamics method declares the contact
//! boundary nodes massless. With the boundary dofs `b` and the internal dofs
//! `i` the equations of motion are
//!
//! ```text
//! K_bb U_b + K_bi U_i = F_b(t) + W_b lambda
//! M_ii V_i' + D_ii V_i + K_ii U_i + K_ib U_b = F_i(t)
//! ```
//!
//! (`CalculiX.tex` eqs. `bequation`/`iequation`). One multiplier vector
//! `lambda` (normal and two tangential components per slave node) is solved
//! from the inclusion problem
//!
//! ```text
//! -gamma in N_C(lambda),      gamma = G lambda + c
//! lambda_{n+1} = prox_C(lambda_n - r (G lambda_n + c))
//! G = W_b^T K_bb^{-1} W_b / dt
//! c = W_b^T ( K_bb^{-1}(F_b - K_bi U_i) - U_b^{k-1} ) / dt + g0dot
//! ```
//!
//! (`massless.c` lines 190-410, `inclusion.f`, `doc/CalculiX.tex` eqs.
//! `eqg1`-`eqg3`). `C = R+ x S_p` is the normal cone (non-negative normal
//! force) and the Coulomb disk `|t| <= mu lambda_n`.
//!
//! This module exposes that algorithm as a solver-independent API:
//!
//! * [`MasslessPartition`] — the boundary (`b`) and internal (`i`) global
//!   dofs supplied by the solver;
//! * [`massless_operator`] — builds `W_b` from the
//!   [`ContactBlock`](crate::ContactBlock)s (normal/tangent frame and the
//!   scalar `node_weights` of every contact point), restricted to the
//!   boundary dofs;
//! * [`massless_matrix_g`] — `G` by solving `K_bb x = W_b` with a caller
//!   supplied [`BoundarySolve`] (a dense implementation is included);
//! * [`massless_multipliers`] — the proximal-point iteration of
//!   `inclusion.f` with the relaxation of `relaxval_alfull.f`;
//! * [`evaluate_massless_proximal`] — the complete step: extracts
//!   `K_bb/K_bi` from a dense global stiffness, builds `G`/`c`, solves the
//!   multipliers, and updates `U_b = K_bb^{-1}(F_b - K_bi U_i + W_b lambda)`.
//!
//! The `mass` matrix is accepted by [`evaluate_massless_proximal`] for the
//! driver's internal velocity update (`eqg6`); the multiplier solve itself
//! depends only on `K_bb` and `W_b`, exactly as in `massless.c`. The dense
//! extraction is intended for small models and tests; large models should
//! drive [`massless_matrix_g`]/[`massless_multipliers`] with their own
//! boundary solver callback.
//!
//! Sign conventions are those of [`ContactBlock`]: `gap > 0` is penetration,
//! the master normal points out of the master body, and the contact force on
//! the slave is `p n - t`. `lambda` is stored in the **local** frame
//! `(n, t1, t2)` of the slave node (`slavnor`/`slavtan` of `nortanslav.f`);
//! only the normal component is projected to `R+`, the tangential pair to
//! the Coulomb disk.

use crate::{ContactBlock, dot};

/// Error of the massless/proximal routines.
#[derive(Debug, thiserror::Error)]
pub enum MasslessError {
    #[error("massless: invalid option: {0}")]
    InvalidOption(&'static str),
    #[error("massless: dimension mismatch: {0}")]
    Dimension(&'static str),
    #[error("massless: the contact blocks contain no slave node (empty W_b)")]
    EmptyOperator,
    #[error("massless: contact block {block} has a non-finite normal")]
    NonFiniteNormal { block: usize },
    #[error("massless: the stiffness matrix is not finite")]
    NonFiniteStiffness,
    #[error("massless: K_bb is singular (boundary dof {0} has no stiffness)")]
    SingularBoundary(usize),
    #[error(
        "massless: the proximal iteration did not converge in {iterations} iterations (residual {residual:e})"
    )]
    NotConverged { iterations: usize, residual: f64 },
    #[error("massless: a non-finite value appeared at index {index}")]
    NonFinite { index: usize },
}

/// Options of the massless/proximal iteration (`massless.c`/`inclusion.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct MasslessOptions {
    /// Time increment `dt` (`dtime` of `massless.c`); `G` is divided by it.
    pub dtime: f64,
    /// Relaxation factor `omega` (`omega` of `inclusion.f`); `0 < omega <= 2`.
    /// The default `1` is the CalculiX value.
    pub omega: f64,
    /// Absolute tolerance `atol` of the iteration (`inclusion.f` default
    /// `1e-8`).
    pub atol: f64,
    /// Relative tolerance `rtol` (`inclusion.f` default `1e-6`).
    pub rtol: f64,
    /// Maximum number of proximal iterations (`kitermax`, default `5000`).
    pub max_iter: usize,
    /// Activation allowance: a slave node is active when its gap
    /// `>= -activation` (the `springarea(2)` initial-clearance term of
    /// `detectactivecont.f`; `0` means "penetration or exact contact").
    pub activation: f64,
    /// Initial/last multiplier `lambda` in the local frame, `3` per slave
    /// node in [`MasslessOperator::slave_nodes`] order. Empty means zero
    /// (the first increment) or is filled by the previous call.
    pub initial_lambda: Vec<f64>,
    /// Optional relaxation factors `r` per **active local dof**
    /// (`relaxval_alfull.f` computes them from `G` when empty).
    pub relaxation: Vec<f64>,
}

impl Default for MasslessOptions {
    fn default() -> Self {
        Self {
            dtime: 1.0,
            omega: 1.0,
            atol: 1.0e-8,
            rtol: 1.0e-6,
            max_iter: 5000,
            activation: 0.0,
            initial_lambda: Vec::new(),
            relaxation: Vec::new(),
        }
    }
}

impl MasslessOptions {
    fn validate(&self) -> Result<(), MasslessError> {
        if !(self.dtime.is_finite() && self.dtime > 0.0) {
            return Err(MasslessError::InvalidOption("dtime must be > 0"));
        }
        if !(self.omega.is_finite() && self.omega > 0.0) {
            return Err(MasslessError::InvalidOption("omega must be > 0"));
        }
        if !(self.atol.is_finite() && self.atol >= 0.0) {
            return Err(MasslessError::InvalidOption("atol must be >= 0"));
        }
        if !(self.rtol.is_finite() && self.rtol >= 0.0) {
            return Err(MasslessError::InvalidOption("rtol must be >= 0"));
        }
        if self.max_iter == 0 {
            return Err(MasslessError::InvalidOption("max_iter must be > 0"));
        }
        if !self.activation.is_finite() {
            return Err(MasslessError::InvalidOption("activation must be finite"));
        }
        if !self.initial_lambda.len().is_multiple_of(3) {
            return Err(MasslessError::InvalidOption(
                "initial_lambda must have 3 entries per slave node",
            ));
        }
        Ok(())
    }
}

/// Partition of the global dofs into contact boundary (`b`) and internal
/// (`i`) dofs (`ktot`/`extract_matrices` of `massless.c`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MasslessPartition {
    /// Global dof indices of the boundary partition, in `K_bb` order.
    pub boundary: Vec<usize>,
    /// Global dof indices of the internal partition, in `K_ii` order.
    pub internal: Vec<usize>,
}

impl MasslessPartition {
    /// Build a partition from the boundary dofs; `internal` is the
    /// complement of `1..n_dofs`.
    pub fn from_boundary(n_dofs: usize, boundary: &[usize]) -> Self {
        let mut mask = vec![false; n_dofs];
        for &dof in boundary {
            if dof < n_dofs {
                mask[dof] = true;
            }
        }
        let internal = (0..n_dofs).filter(|&dof| !mask[dof]).collect();
        Self {
            boundary: boundary.to_vec(),
            internal,
        }
    }

    /// Build the partition from the contact blocks: every slave **and**
    /// master node carrying a `ContactBlock::node_weights` entry is a
    /// boundary dof (`massless.c` `expand_auw.f` includes the reactions on
    /// both surfaces in `W_b`/`K_bb`). The internal partition is the
    /// complement in `0..n_dofs`.
    ///
    /// Using only the slave nodes would drop the master rows of `W_b` and
    /// the master inertia from `K_bb`, losing the reaction force on the
    /// master surface (the growing error in the explicit contact decks).
    pub fn from_blocks(blocks: &[ContactBlock], node_dofs: &[[usize; 3]], n_dofs: usize) -> Self {
        let mut boundary = Vec::new();
        for block in blocks {
            for (node, _) in &block.node_weights {
                if let Some(dofs) = node_dofs.get(*node) {
                    for &dof in dofs {
                        if dof != usize::MAX && dof < n_dofs && !boundary.contains(&dof) {
                            boundary.push(dof);
                        }
                    }
                }
            }
        }
        boundary.sort_unstable();
        Self::from_boundary(n_dofs, &boundary)
    }

    /// Position of a global dof in `boundary`.
    pub fn boundary_position(&self, dof: usize) -> Option<usize> {
        self.boundary.iter().position(|&d| d == dof)
    }

    fn validate(&self, n_dofs: usize) -> Result<(), MasslessError> {
        let mut seen = vec![false; n_dofs];
        for &dof in self.boundary.iter().chain(&self.internal) {
            if dof >= n_dofs {
                return Err(MasslessError::Dimension(
                    "partition contains a dof beyond the stiffness size",
                ));
            }
            if seen[dof] {
                return Err(MasslessError::Dimension(
                    "partition lists a dof twice (b/i overlap)",
                ));
            }
            seen[dof] = true;
        }
        if self.boundary.len() + self.internal.len() != n_dofs {
            return Err(MasslessError::Dimension(
                "partition does not cover every dof",
            ));
        }
        Ok(())
    }
}

/// The `W_b` operator of the massless method.
///
/// One block of three local columns (normal, `t1`, `t2`) per slave node;
/// every column is a sparse vector over the **boundary** positions
/// (`MasslessPartition::boundary`). The rows for the slave and master nodes
/// use the scalar [`ContactBlock::node_weights`], multiplied by the local
/// frame components.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MasslessOperator {
    /// Global slave nodes, in multiplier order.
    pub slave_nodes: Vec<usize>,
    /// `columns[3*s + d]`: `(boundary position, weight)` of local component
    /// `d` of slave node `s`.
    pub columns: Vec<Vec<(usize, f64)>>,
    /// Outward master unit normal of each slave node (local component 0).
    pub normals: Vec<[f64; 3]>,
    /// First and second tangent of each slave node (local components 1, 2).
    pub tangents: Vec<([f64; 3], [f64; 3])>,
    /// Coulomb coefficient per slave node.
    pub friction: Vec<f64>,
    /// Minimum gap of the slave node's blocks (positive = penetration).
    pub gaps: Vec<f64>,
    /// Active set from `gap + activation >= 0`
    /// (`detectactivecont.f`).
    pub active: Vec<bool>,
}

/// Orthonormal tangent basis `(t1, t2)` of a normal, exactly as
/// `printoutcontact.f`/`springforc_f2f.f`.
pub fn tangent_basis(normal: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut xn = normal;
    let norm = dot(xn, xn).sqrt();
    if norm > 0.0 {
        for value in &mut xn {
            *value /= norm;
        }
    }
    let mut t1 = if 1.0 - xn[0].abs() < 1.5231e-6 {
        [-xn[2] * xn[0], -xn[2] * xn[1], 1.0 - xn[2] * xn[2]]
    } else {
        [1.0 - xn[0] * xn[0], -xn[0] * xn[1], -xn[0] * xn[2]]
    };
    let d = dot(t1, t1).sqrt();
    if d > 0.0 {
        for value in &mut t1 {
            *value /= d;
        }
    }
    let t2 = [
        xn[1] * t1[2] - xn[2] * t1[1],
        xn[2] * t1[0] - xn[0] * t1[2],
        xn[0] * t1[1] - xn[1] * t1[0],
    ];
    (t1, t2)
}

fn push_weight(column: &mut Vec<(usize, f64)>, position: usize, value: f64) {
    if value == 0.0 {
        return;
    }
    if let Some(entry) = column.iter_mut().find(|(p, _)| *p == position) {
        entry.1 += value;
    } else {
        column.push((position, value));
    }
}

/// Build the `W_b` operator from contact blocks.
///
/// `node_dofs[node][component]` is the global dof of a node component
/// (`usize::MAX` when absent); `partition` must contain every dof touched by
/// the contact point. Blocks with empty [`ContactBlock::node_weights`]
/// (mortar) are skipped: the massless method is a node-to-face formulation.
/// `friction[node]` is the Coulomb coefficient of the global slave node
/// (missing entries are zero). `activation` is the gap allowance of
/// [`MasslessOptions::activation`].
pub fn massless_operator(
    blocks: &[ContactBlock],
    partition: &MasslessPartition,
    node_dofs: &[[usize; 3]],
    friction: &[f64],
    activation: f64,
) -> Result<MasslessOperator, MasslessError> {
    let mut slave_nodes = Vec::new();
    for block in blocks {
        if block.node_weights.is_empty() {
            continue;
        }
        let node = block.slave;
        if !slave_nodes.contains(&node) {
            slave_nodes.push(node);
        }
    }
    if slave_nodes.is_empty() {
        return Err(MasslessError::EmptyOperator);
    }
    let mut operator = MasslessOperator {
        slave_nodes: slave_nodes.clone(),
        columns: vec![Vec::new(); 3 * slave_nodes.len()],
        normals: vec![[0.0; 3]; slave_nodes.len()],
        tangents: vec![([0.0; 3], [0.0; 3]); slave_nodes.len()],
        friction: vec![0.0; slave_nodes.len()],
        gaps: vec![f64::INFINITY; slave_nodes.len()],
        active: vec![false; slave_nodes.len()],
    };
    for (s, &node) in slave_nodes.iter().enumerate() {
        operator.friction[s] = friction.get(node).copied().unwrap_or(0.0);
    }
    for (bi, block) in blocks.iter().enumerate() {
        if block.node_weights.is_empty() {
            continue;
        }
        let si = slave_nodes
            .iter()
            .position(|&node| node == block.slave)
            .ok_or(MasslessError::EmptyOperator)?;
        let n = block.normal;
        if !(n[0].is_finite() && n[1].is_finite() && n[2].is_finite()) {
            return Err(MasslessError::NonFiniteNormal { block: bi });
        }
        let (t1, t2) = tangent_basis(n);
        let frame = [n, t1, t2];
        operator.normals[si] = n;
        operator.tangents[si] = (t1, t2);
        operator.gaps[si] = operator.gaps[si].min(block.gap);
        for (node, weight) in &block.node_weights {
            if *node >= node_dofs.len() {
                return Err(MasslessError::Dimension(
                    "contact block references a node beyond node_dofs",
                ));
            }
            for c in 0..3 {
                let dof = node_dofs[*node][c];
                if dof == usize::MAX {
                    continue;
                }
                let Some(position) = partition.boundary_position(dof) else {
                    // The massless partition must contain all contact
                    // boundary dofs; an internal contact dof has no W_b row.
                    continue;
                };
                for (d, direction) in frame.iter().enumerate() {
                    push_weight(
                        &mut operator.columns[3 * si + d],
                        position,
                        weight * direction[c],
                    );
                }
            }
        }
    }
    for (s, gap) in operator.gaps.iter_mut().enumerate() {
        if !gap.is_finite() {
            *gap = 0.0;
        }
        operator.active[s] = *gap >= -activation;
    }
    Ok(operator)
}

/// Solver for `K_bb x = b` supplied by the caller.
///
/// `rhs` has one entry per boundary dof (`MasslessPartition::boundary`).
/// The dense implementation [`DenseBoundarySolve`] is provided for small
/// models and tests.
pub trait BoundarySolve {
    fn solve(&mut self, rhs: &mut [f64]) -> Result<(), MasslessError>;
}

/// Dense symmetric `K_bb` factorisation (Cholesky).
#[derive(Debug, Clone)]
pub struct DenseBoundarySolve {
    n: usize,
    lower: Vec<f64>,
}

impl DenseBoundarySolve {
    /// Factorise a symmetric positive definite `K_bb` (row-major `n x n`).
    pub fn new(k_bb: &[f64], n: usize) -> Result<Self, MasslessError> {
        if k_bb.len() != n * n {
            return Err(MasslessError::Dimension("K_bb is not n x n"));
        }
        if n == 0 {
            return Err(MasslessError::Dimension("K_bb is empty"));
        }
        if k_bb.iter().any(|v| !v.is_finite()) {
            return Err(MasslessError::NonFiniteStiffness);
        }
        let mut lower = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let mut sum = k_bb[i * n + j];
                for k in 0..j {
                    sum -= lower[i * n + k] * lower[j * n + k];
                }
                if i == j {
                    if !(sum.is_finite() && sum > 0.0) {
                        return Err(MasslessError::SingularBoundary(i));
                    }
                    lower[i * n + i] = sum.sqrt();
                } else {
                    lower[i * n + j] = sum / lower[j * n + j];
                }
            }
        }
        Ok(Self { n, lower })
    }
}

impl BoundarySolve for DenseBoundarySolve {
    fn solve(&mut self, rhs: &mut [f64]) -> Result<(), MasslessError> {
        let n = self.n;
        if rhs.len() != n {
            return Err(MasslessError::Dimension("K_bb rhs length"));
        }
        let l = &self.lower;
        let mut y = vec![0.0; n];
        for i in 0..n {
            let mut sum = rhs[i];
            for k in 0..i {
                sum -= l[i * n + k] * y[k];
            }
            y[i] = sum / l[i * n + i];
        }
        for i in (0..n).rev() {
            let mut sum = y[i];
            for k in (i + 1)..n {
                sum -= l[k * n + i] * rhs[k];
            }
            rhs[i] = sum / l[i * n + i];
        }
        Ok(())
    }
}

/// Which local dofs are active, in the order of the reduced `G`/`c`.
fn active_local_dofs(operator: &MasslessOperator) -> Vec<usize> {
    let mut active = Vec::new();
    for (s, &is_active) in operator.active.iter().enumerate() {
        if is_active {
            active.extend([3 * s, 3 * s + 1, 3 * s + 2]);
        }
    }
    active
}

/// `G = W_b^T K_bb^{-1} W_b / dt` for the active local dofs.
///
/// Returns `(g, active)` with `g` row-major `nact x nact`; `active` maps the
/// reduced index to the local dof (`3*slave + component`). The caller can
/// reuse `solver` and the operator between increments; `solver` must
/// correspond to the same `K_bb`.
pub fn massless_matrix_g<S: BoundarySolve + ?Sized>(
    operator: &MasslessOperator,
    solver: &mut S,
    n_boundary: usize,
    dtime: f64,
) -> Result<(Vec<f64>, Vec<usize>), MasslessError> {
    if !(dtime.is_finite() && dtime > 0.0) {
        return Err(MasslessError::InvalidOption("dtime must be > 0"));
    }
    let active = active_local_dofs(operator);
    let nact = active.len();
    let nb = n_boundary;
    let mut g = vec![0.0; nact * nact];
    // Solve K_bb x = W_i (one column at a time) and premultiply by W_j.
    let mut solutions = Vec::with_capacity(nact);
    for &local in &active {
        let mut rhs = vec![0.0; nb];
        for &(position, value) in &operator.columns[local] {
            if position >= nb {
                return Err(MasslessError::Dimension("W_b column position"));
            }
            rhs[position] += value;
        }
        solver.solve(&mut rhs)?;
        solutions.push(rhs);
    }
    for i in 0..nact {
        for j in 0..nact {
            let mut sum = 0.0;
            for &(position, value) in &operator.columns[active[j]] {
                sum += value * solutions[i][position];
            }
            g[i * nact + j] = sum / dtime;
        }
    }
    Ok((g, active))
}

/// Result of [`massless_multipliers`].
#[derive(Debug, Clone, PartialEq)]
pub struct MasslessMultiplierResult {
    /// Multipliers in the local frame, `3` per slave node (full operator
    /// order; inactive nodes keep their input value).
    pub lambda: Vec<f64>,
    /// Number of proximal iterations.
    pub iterations: usize,
    /// Final `||delta lambda||`.
    pub residual: f64,
    /// `true` when `residual <= ||lambda|| rtol + atol`.
    pub converged: bool,
    /// Relaxation factors used per active local dof.
    pub relaxation: Vec<f64>,
}

/// Proximal-point iteration of `inclusion.f` for the active dofs.
///
/// `g`/`c` are the reduced active matrices from [`massless_matrix_g`] and the
/// `c` vector; `lambda` is the full local multiplier vector (`3` per slave
/// node). The normal component is projected to `R+`, the tangential pair to
/// the Coulomb disk `|t| <= mu lambda_n`.
pub fn massless_multipliers(
    operator: &MasslessOperator,
    g: &[f64],
    c: &[f64],
    lambda: &mut [f64],
    opts: &MasslessOptions,
) -> Result<MasslessMultiplierResult, MasslessError> {
    opts.validate()?;
    let active = active_local_dofs(operator);
    let nact = active.len();
    if g.len() != nact * nact || c.len() != nact {
        return Err(MasslessError::Dimension("active G/c size"));
    }
    if lambda.len() != 3 * operator.slave_nodes.len() {
        return Err(MasslessError::Dimension("lambda size"));
    }
    if nact == 0 {
        return Ok(MasslessMultiplierResult {
            lambda: lambda.to_vec(),
            iterations: 0,
            residual: 0.0,
            converged: true,
            relaxation: Vec::new(),
        });
    }
    // `relaxval_alfull.f`: diagonal dominance on G, otherwise the column
    // absolute sum; the same r for the three components of a slave node.
    let mut relaxation = if opts.relaxation.len() == nact {
        opts.relaxation.clone()
    } else {
        let mut diagonal = true;
        for i in 0..nact {
            let sum: f64 = (0..nact).map(|j| g[i * nact + j].abs()).sum();
            if 2.0 * g[i * nact + i].abs() < sum {
                diagonal = false;
                break;
            }
        }
        let mut r = vec![0.0; nact];
        for (s, &is_active) in operator.active.iter().enumerate() {
            if !is_active {
                continue;
            }
            let mut max_value: f64 = 0.0;
            for d in 0..3 {
                let index = active.iter().position(|&l| l == 3 * s + d);
                let Some(index) = index else { continue };
                let value = if diagonal {
                    g[index * nact + index].abs()
                } else {
                    (0..nact).map(|j| g[j * nact + index].abs()).sum()
                };
                max_value = max_value.max(value);
            }
            let value = if max_value > 0.0 {
                1.0 / max_value
            } else {
                0.0
            };
            for d in 0..3 {
                if let Some(index) = active.iter().position(|&l| l == 3 * s + d) {
                    r[index] = value;
                }
            }
        }
        r
    };
    for value in &mut relaxation {
        *value *= opts.omega;
    }
    let mut current = vec![0.0; nact];
    for (k, &local) in active.iter().enumerate() {
        current[k] = lambda[local];
    }
    let mut next = vec![0.0; nact];
    let mut iterations = 0;
    let mut residual = f64::INFINITY;
    let mut converged = false;
    while iterations <= opts.max_iter && !converged {
        // G lambda
        for i in 0..nact {
            let mut sum = 0.0;
            for j in 0..nact {
                sum += g[i * nact + j] * current[j];
            }
            next[i] = current[i] - relaxation[i] * (sum + c[i]);
        }
        // Projection on R+ (normal) and the Coulomb disk (tangential).
        for (s, &is_active) in operator.active.iter().enumerate() {
            if !is_active {
                continue;
            }
            let (Some(inorm), Some(it1), Some(it2)) = (
                active.iter().position(|&l| l == 3 * s),
                active.iter().position(|&l| l == 3 * s + 1),
                active.iter().position(|&l| l == 3 * s + 2),
            ) else {
                continue;
            };
            next[inorm] = next[inorm].max(0.0);
            let altan = (next[it1] * next[it1] + next[it2] * next[it2]).sqrt();
            let altanmax = operator.friction[s] * next[inorm];
            if altan > altanmax && altan > 0.0 {
                let ratio = altanmax / altan;
                next[it1] *= ratio;
                next[it2] *= ratio;
            }
        }
        let mut err = 0.0;
        let mut size = 0.0;
        for i in 0..nact {
            let delta = next[i] - current[i];
            err += delta * delta;
            size += current[i] * current[i];
        }
        residual = err.sqrt();
        let scale = size.sqrt();
        current.copy_from_slice(&next);
        converged = residual <= scale * opts.rtol + opts.atol;
        iterations += 1;
    }
    for (k, &local) in active.iter().enumerate() {
        lambda[local] = current[k];
    }
    Ok(MasslessMultiplierResult {
        lambda: lambda.to_vec(),
        iterations,
        residual,
        converged,
        relaxation,
    })
}

/// Complete massless step on a dense global system.
///
/// * `blocks` — contact points from [`evaluate_face_to_face_deformed`]
///   (their [`ContactBlock::node_weights`] define `W_b`);
/// * `stiffness`/`mass` — row-major `n x n` global matrices;
/// * `partition` — boundary/internal dof split;
/// * `node_dofs[node][component]` — global dof of every node component;
/// * `external` — `F` (global), `displacement` — `U` (global);
/// * `previous` — `U^{k-1}` (global, used by the `c` vector);
/// * `gap_rate0` — `g0dot` in the local frame (`3` per slave node; empty
///   means zero);
/// * `friction[node]` — Coulomb coefficient per global node.
///
/// Returns the multipliers, the updated boundary displacement
/// `U_b = K_bb^{-1}(F_b - K_bi U_i + W_b lambda)` and `W_b lambda`.
/// `mass` is validated and reserved for the caller's internal velocity
/// update; it does not enter `G`/`c` (`massless.c`).
#[allow(clippy::too_many_arguments)]
pub fn evaluate_massless_proximal(
    blocks: &[ContactBlock],
    stiffness: &[f64],
    mass: &[f64],
    partition: &MasslessPartition,
    node_dofs: &[[usize; 3]],
    external: &[f64],
    displacement: &[f64],
    previous: &[f64],
    gap_rate0: &[f64],
    friction: &[f64],
    opts: &MasslessOptions,
) -> Result<MasslessResult, MasslessError> {
    opts.validate()?;
    let n = (stiffness.len() as f64).sqrt() as usize;
    if n * n != stiffness.len() {
        return Err(MasslessError::Dimension("stiffness is not square"));
    }
    if mass.len() != stiffness.len() {
        return Err(MasslessError::Dimension("mass is not n x n"));
    }
    if external.len() != n || displacement.len() != n || previous.len() != n {
        return Err(MasslessError::Dimension("global vector length"));
    }
    if stiffness.iter().chain(mass).any(|v| !v.is_finite()) {
        return Err(MasslessError::NonFiniteStiffness);
    }
    partition.validate(n)?;
    let operator = massless_operator(blocks, partition, node_dofs, friction, opts.activation)?;
    let nb = partition.boundary.len();
    let ni = partition.internal.len();
    let mut kbb = vec![0.0; nb * nb];
    let mut kbi = vec![0.0; nb * ni];
    for (i, &bi) in partition.boundary.iter().enumerate() {
        for (j, &bj) in partition.boundary.iter().enumerate() {
            kbb[i * nb + j] = stiffness[bi * n + bj];
        }
        for (j, &ij) in partition.internal.iter().enumerate() {
            kbi[i * ni + j] = stiffness[bi * n + ij];
        }
    }
    let mut solver = DenseBoundarySolve::new(&kbb, nb)?;
    // rhs0 = F_b - K_bi U_i
    let mut rhs0 = vec![0.0; nb];
    for (i, &bi) in partition.boundary.iter().enumerate() {
        let mut value = external[bi];
        for (j, &ij) in partition.internal.iter().enumerate() {
            value -= kbi[i * ni + j] * displacement[ij];
        }
        rhs0[i] = value;
    }
    let mut y0 = rhs0.clone();
    solver.solve(&mut y0)?;
    // c = W^T (y0 - U_b^{k-1})/dt + g0dot
    let (g, active) = massless_matrix_g(&operator, &mut solver, nb, opts.dtime)?;
    let nact = active.len();
    let mut c = vec![0.0; nact];
    for (k, &local) in active.iter().enumerate() {
        let mut sum = 0.0;
        for &(position, value) in &operator.columns[local] {
            let dof = partition.boundary[position];
            sum += value * (y0[position] - previous[dof]);
        }
        c[k] = sum / opts.dtime;
        if let Some(rate) = gap_rate0.get(local) {
            c[k] += *rate;
        }
    }
    let mut lambda = if opts.initial_lambda.len() == 3 * operator.slave_nodes.len() {
        opts.initial_lambda.clone()
    } else {
        vec![0.0; 3 * operator.slave_nodes.len()]
    };
    let multipliers = massless_multipliers(&operator, &g, &c, &mut lambda, opts)?;
    // alglob = W lambda (boundary)
    let mut boundary_force = vec![0.0; nb];
    for &local in &active {
        for &(position, value) in &operator.columns[local] {
            boundary_force[position] += value * multipliers.lambda[local];
        }
    }
    let mut boundary_displacement = rhs0.clone();
    for i in 0..nb {
        boundary_displacement[i] += boundary_force[i];
    }
    solver.solve(&mut boundary_displacement)?;
    Ok(MasslessResult {
        lambda: multipliers.lambda,
        active: operator.active,
        boundary_displacement,
        boundary_force,
        iterations: multipliers.iterations,
        residual: multipliers.residual,
        converged: multipliers.converged,
        relaxation: multipliers.relaxation,
    })
}

/// Result of [`evaluate_massless_proximal`].
#[derive(Debug, Clone, PartialEq)]
pub struct MasslessResult {
    /// Multipliers in the local frame, `3` per slave node.
    pub lambda: Vec<f64>,
    /// Active set per slave node.
    pub active: Vec<bool>,
    /// Updated boundary displacement `U_b`.
    pub boundary_displacement: Vec<f64>,
    /// `W_b lambda` on the boundary dofs.
    pub boundary_force: Vec<f64>,
    /// Proximal iterations.
    pub iterations: usize,
    /// Final `||delta lambda||`.
    pub residual: f64,
    /// Whether the tolerance was reached.
    pub converged: bool,
    /// Relaxation factors per active local dof.
    pub relaxation: Vec<f64>,
}
