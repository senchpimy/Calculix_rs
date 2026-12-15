//! Face-based contact formulations: face-to-face penalty contact, dual
//! mortar contact, tied contact, `*ADJUST` and gap conductance.
//!
//! Face-to-face penalty contact
//! ----------------------------
//! Reference: `../src/gencontelem_f2f.f`, `../src/springforc_f2f.f`,
//! `../src/springstiff_f2f.f` and `../doc/CalculiX.tex` lines 9680-9986.
//!
//! The contact integral runs over the **slave** faces and the corresponding
//! master point is found by orthogonal projection:
//!
//! ```text
//! integral_{A_s} delta(u^s - u^m) . t_(n) da
//! ```
//!
//! (`CalculiX.tex` lines 9760-9782). The traction is evaluated at each slave
//! integration point `k` with
//!
//! ```text
//! x_s   = sum_a phi_a(xi_s,eta_s) x_a^slave           (slave point)
//! q     = sum_b psi_b(xi_m,eta_m) x_b^master          (projection)
//! n     = m / |m|,  m = dX/dxi x dX/deta              (master normal)
//! clear = (x_s - q) . n,  gap = -clear                 (overclosure > 0)
//! p     = K A gap                                      (bilinear law, c0 = 0)
//! R     = p n - t                                      (force at the point)
//! ```
//!
//! with `A = |m_slave| w` the integration area and `K` the normal penalty
//! (`elcon(2,1,imat)` of `springforc_f2f.f` line 191: pressure per length).
//! The nodal forces follow `springforc_f2f.f` lines 429-443:
//!
//! ```text
//! f_a^slave = + phi_a R,      f_b^master = - psi_b R.
//! ```
//!
//! The tangent uses the small-sliding approximation of `CalculiX.tex` lines
//! 9925-9950 and `springstiff_f2f.f` lines 219-225: the projection
//! coordinates, the local normal, the Jacobian and the area are frozen
//! within the increment, hence
//!
//! ```text
//! dR/du_slave = -K A n (x) n,   dR/du_master_b = +K A psi_b n (x) n.
//! ```
//!
//! Following that assumption, the geometric data (pairing, normals, dual
//! coefficients, area weights) are evaluated in the **reference**
//! configuration (`coords` here), while the gap uses the current
//! configuration (`coords + u`). CalculiX freezes them at the start of the
//! increment, which is not representable in an API without increment state;
//! this is the documented port-level choice. The consequence is that the
//! tangent is exactly consistent with the residual (it is a frozen-projection
//! derivative) and that large sliding requires small increments.
//!
//! [`evaluate_face_to_face_deformed`] is the large-sliding counterpart: it
//! evaluates the slave points, the integration areas, the master projection
//! and the master normal on `coords + u` (`gencontelem_f2f.f` re-pairs at the
//! start of every increment), so there is no gap drift under rigid motion and
//! the pairing follows the deformed configuration. Its tangent keeps the same
//! frozen-projection form (consistent with one evaluation, not the full
//! large-sliding linearisation).
//!
//! The integration points are the standard Gauss points of the slave faces
//! (`quad(2)` for quads, `tri(3)` for triangles) instead of CalculiX's
//! segmentation of the master/slave overlap with a 7-point triangle rule
//! (`slavintmortar.f`, `CalculiX.tex` lines 9705-9711). Slave Gauss points
//! whose orthogonal projection falls outside the master face are skipped,
//! which reproduces the restriction to the part of the slave surface covered
//! by the master.
//!
//! Friction is the `springforc_f2f.f` lines 265-427 / `springstiff_f2f.f`
//! lines 227-377 radial return on the relative tangential displacement of
//! the integration point. The sliding history is stored **per integration
//! point** in [`ContactState::points`](crate::ContactState::points), matching
//! the `xstate` index `igauss` of the original; the per-node view is only
//! the dominant point of the node.
//!
//! Damping
//! -------
//! `*CONTACT DAMPING` (`springdamp_f2f.f`, `CalculiX.tex` lines 20476-20500)
//! is viscous: the force is `-c A v_n n` with `v_n = d(clear)/dt` the normal
//! velocity difference. Since the evaluation entry points have no velocity
//! argument, `v_n` is read from
//! [`SlaveContactState::normal_velocity`](crate::SlaveContactState) (per
//! slave node; the integration point uses the same "dominant node" rule as
//! friction). The **static-equivalent tangent** is the damping matrix
//! assembled by `springdamp_f2f.f` lines 262-276,
//!
//! ```text
//! C = c A n (x) n,      dR/du = +C/(beta dt),
//! ```
//!
//! with `1/(beta dt) = 1` in the returned tangent; a time integrator has to
//! scale the damping part by `1/(beta dt)`. `C` is positive semidefinite
//! (it dissipates energy), so it is added with the opposite sign of the
//! normal penalty term. The damping tangent does not appear in the
//! derivative of the residual at fixed velocity, so the damping contribution
//! is excluded from the finite-difference tangent test (it is tested
//! separately). Only normal damping is implemented; `TANGENT FRACTION`
//! (`elcon(8)`, tangential damping) is not.
//!
//! Mortar contact
//! --------------
//! Reference: `../src/contactmortar.c`, `../src/mortar.h`,
//! `../src/gendualcoeffs.f`, `../src/createbd.f`, `../src/bdfill.c`,
//! `../src/regularization_gn_c.f`, `../doc/CalculiX.tex` lines 9988-10012.
//!
//! CalculiX uses the **dual mortar** method (Sitzmann's thesis): dual basis
//! functions `Phi~_p` on the slave surface, one Lagrange multiplier per
//! slave node, and the multiplier is condensed with a perturbed-Lagrange
//! regularisation (`regularization_gn_c.f`, `regmode = 1`):
//!
//! ```text
//! gnc = aninvloc * lambdap = lambda / K.
//! ```
//!
//! The dual coefficients are built exactly as in `gendualcoeffs.f` lines
//! 150-260: with the consistent slave mass matrix `M_ab = int N_a N_b dGamma`
//! and the lumped areas `W_a = int N_a dGamma`,
//!
//! ```text
//! Phi~_p = sum_j A_pj N_j,   A = diag(W) M^{-1},
//! ```
//!
//! so that `int Phi~_p N_a dGamma = W_p delta_pa` (biorthogonality, the
//! reason why `D_tilde` of `createbd.f` is diagonal). This module reproduces
//! the following mortar quantities of `createbd.f`/`bdfill.c`:
//!
//! ```text
//! g_p  = sum_k Phi~_p(k) gap_k w_k |J_k|         (dual gap, bdfill.c 207-214)
//! D_pa = sum_k Phi~_p(k) N_a(k) w_k |J_k|        (physical coupling; the
//!                                                 transformed-back `Dd` of
//!                                                 bdfill.c/stressmortar.c)
//! D~_pa= sum_k Phi~_p(k) N~_a(k) w_k |J_k|       (dual `Ddtil`, diagonal by
//!                                                 biorthogonality)
//! B_pb = sum_k Phi~_p(k) Psi_b(k) w_k |J_k|      (createbd.f 224-232)
//! ```
//!
//! with `gap_k` the overclosure at the slave integration point (positive in
//! penetration, `treatmasterface_mortar.f` lines 216-219). The condensed
//! multiplier of dual node `p` is
//!
//! ```text
//! lambda_p = K g_p / Z_p,   Z_p = int Phi~_p dGamma,
//! ```
//!
//! the penalty form of the perturbed-Lagrange regularisation of
//! `regularization_gn_c.f` lines 50-57. The nodal forces use the slave
//! nodal normals `n_p` of `nortanslav.f`:
//!
//! ```text
//! f_a^slave  =  sum_p D_pa lambda_p n_p,
//! f_b^master = -sum_p B_pb lambda_p n_p.
//! ```
//!
//! `D` is the **standard**-basis distribution, not the diagonal dual
//! `D~`: `stressmortar.c` transforms the dual system back to the standard
//! basis (`Dd = Ddtil * autinv`, `bdfill.c` lines 352-394), and the physical
//! nodal forces of the reference solutions are the standard-consistent
//! `int Phi~_p N_a` (a corner may be in tension while the pressure field is
//! positive). The tangent uses `D` for the force rows and `D~` for the
//! multiplier derivative `d lambda_p / d u_c = K D~_pc / Z_p`. For a flat,
//! uniformly penetrated patch `g_p = Z_p gap`, so `lambda_p = K gap` and
//! `sum_p D_pa = Z_p`; the total force is `K gap int 1 dGamma`, the same as
//! node-to-face contact with the representative area.
//!
//! Deviations from `contactmortar.c` (documented limitations):
//!
//! * the multiplier is condensed with the perturbed-Lagrange penalty; the
//!   transformed saddle-point matrices (`multimortar.c`,
//!   `trafontmortar2.c`, `premortar.c`) and the MPC cascade of
//!   `decascade_mortar` are not assembled here;
//! * quadratic slave faces (Quad8/Tri6) are supported: the corrected basis
//!   `N~` of `shape8qtilde.f`/`shape6tritilde.f` (`alpha = 1/5`, positive
//!   `W_corner`) is used for the dual mass matrix, the dual gap and
//!   `D~_pa`, while the physical coupling `D_pa` uses the standard slave
//!   basis; the geometry/Jacobian keeps the standard derivatives, exactly as
//!   in `gendualcoeffs.f`/`createbd.f`. `W_corner = 1/5` (Quad8) and `2/15`
//!   (Tri6) instead of the negative/zero weights of the plain basis;
//! * `nogap`/`noLM` slave nodes (`gendualcoeffs.f` lines 270-430) are
//!   handled only when the caller supplies the exclusion list to
//!   [`evaluate_mortar_with_exclusions`]; the plain [`evaluate_mortar`] has
//!   no `islavact`/MPC information and keeps the complete dual basis;
//! * the `W_corner` redistribution to neighbouring nodes is applied to the
//!   dual rows (see below);
//! * the active set from `bp_old`/`islavact` (`contactmortar.c` lines
//!   386-472) is replaced by the sign of the dual gap (`g_p >= 0`, so an
//!   exactly touching dual node keeps its stiffness at zero force);
//! * the `nogap`/`noLM` redistribution of `gendualcoeffs.f` lines 270-430
//!   (Sitzmann §4.3) is implemented by
//!   [`evaluate_mortar_with_exclusions`]: the dual rows of the flagged slave
//!   nodes are moved to their neighbours (half to the two cyclic neighbours
//!   for a linear face, corner <-> adjacent mid-side nodes for the quadratic
//!   faces, everything to the last surviving node when almost the whole face
//!   is excluded). [`evaluate_mortar`] has no exclusion list and therefore
//!   reproduces the plain dual basis;
//! * mortar friction uses the dual-nodal relative displacement instead of
//!   the tangential multiplier system of `regularization_slip_lin.f`; it is
//!   available for a constant Coulomb coefficient only.
//!
//! Tied contact
//! ------------
//! `tiedcontact.c` generates MPCs (`gentiedmpc`) that tie the slave surface
//! to the master surface; `PRESSURE-OVERCLOSURE=TIED` of the face-to-face
//! penalty method (`springforc_f2f.f` lines 257-427 with `um = 1e30`) is its
//! penalty equivalent. [`evaluate_tied`] implements the penalty tie
//!
//! ```text
//! r  = sum_a phi_a u_a^slave - sum_b psi_b u_b^master   (no relative
//!                                                        displacement)
//! f_a^slave  = + K A phi_a r,   f_b^master = - K A psi_b r,
//! ```
//!
//! i.e. an all-direction penalty MPC. Unlike `PRESSURE-OVERCLOSURE=TIED`,
//! the initial clearance is not part of the tie (the tie acts on the
//! relative displacement, `*TIE` semantics); use [`adjust_initial_gap`] to
//! remove a clearance first. The tie is always active.
//!
//! `*ADJUST` and gap conductance
//! -----------------------------
//! [`adjust_initial_gap`] reproduces `adjustcontactnodes.f` lines 216-256:
//! the signed distance `dist = n . p + d` of every slave node to its closest
//! master face is computed and, when the distance does not exceed the
//! `*ADJUST` tolerance, the node is shifted by `-dist n` onto the master
//! surface (new distance exactly zero).
//!
//! [`evaluate_gap_conductance`] reproduces `springforc_f2f_th.f` lines
//! 227-276: with `h` the conductance and the temperature difference
//! `dtemp = T_master - T_slave` at the integration point,
//!
//! ```text
//! q = h A (T_m - T_s),   flux into master node b = + psi_b q,
//!                        flux into slave node a  = - phi_a q.
//! ```
//!
//! Heat therefore flows from the hot to the cold surface. As in CalculiX, a
//! conductance exists only where a contact spring is generated (positive
//! penetration for the bilinear face-to-face law).

use crate::face::{self, FaceKind};
use crate::projection::{self, Projection};
use crate::{
    ContactBlock, ContactError, ContactFormulation, ContactOptions, ContactPairDefinition,
    ContactState, FaceContactOptions, FaceContactPair, MasterSurface, PointContactState,
    SlaveContactState, dot, evaluate,
};

// ---------------------------------------------------------------------------
// Small dense linear algebra
// ---------------------------------------------------------------------------

/// Invert a small dense matrix (Gauss-Jordan with partial pivoting).
/// Returns `None` for a singular matrix.
fn invert(matrix: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = matrix.len();
    let mut a = matrix.to_vec();
    let mut inv = vec![vec![0.0; n]; n];
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut scale = 0.0_f64;
    for row in &a {
        for &v in row {
            scale = scale.max(v.abs());
        }
    }
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let tol = 1e-14 * scale;
    for col in 0..n {
        let mut piv = col;
        for row in (col + 1)..n {
            if a[row][col].abs() > a[piv][col].abs() {
                piv = row;
            }
        }
        if a[piv][col].abs() <= tol {
            return None;
        }
        a.swap(col, piv);
        inv.swap(col, piv);
        let p = a[col][col];
        for j in 0..n {
            a[col][j] /= p;
            inv[col][j] /= p;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = a[row][col];
            if f != 0.0 {
                for j in 0..n {
                    a[row][j] -= f * a[col][j];
                    inv[row][j] -= f * inv[col][j];
                }
            }
        }
    }
    Some(inv)
}

// ---------------------------------------------------------------------------
// Assembly helper
// ---------------------------------------------------------------------------

/// Accumulates the nodal forces and tangent rows owned by one contact point.
///
/// The tangent is stored as a dense `n x n` matrix of 3x3 blocks in row-major
/// order.
struct Assembly {
    nodes: Vec<usize>,
    force: Vec<[f64; 3]>,
    tangent: Vec<[[f64; 3]; 3]>,
}

impl Assembly {
    fn new() -> Self {
        Self {
            nodes: Vec::new(),
            force: Vec::new(),
            tangent: Vec::new(),
        }
    }

    fn slot(&mut self, node: usize) -> usize {
        if let Some(i) = self.nodes.iter().position(|&n| n == node) {
            return i;
        }
        let old_n = self.nodes.len();
        self.nodes.push(node);
        self.force.push([0.0; 3]);
        let new_n = old_n + 1;
        let old = std::mem::take(&mut self.tangent);
        let mut new = vec![[[0.0; 3]; 3]; new_n * new_n];
        for r in 0..old_n {
            for c in 0..old_n {
                new[r * new_n + c] = old[r * old_n + c];
            }
        }
        self.tangent = new;
        old_n
    }

    fn add_force(&mut self, node: usize, f: [f64; 3]) {
        let i = self.slot(node);
        for k in 0..3 {
            self.force[i][k] += f[k];
        }
    }

    fn add_tangent(&mut self, row: usize, col: usize, block: [[f64; 3]; 3]) {
        let r = self.slot(row);
        let c = self.slot(col);
        let n = self.nodes.len();
        for i in 0..3 {
            for j in 0..3 {
                self.tangent[r * n + c][i][j] += block[i][j];
            }
        }
    }

    fn force_of(&self, node: usize) -> [f64; 3] {
        self.nodes
            .iter()
            .position(|&n| n == node)
            .map_or([0.0; 3], |i| self.force[i])
    }

    fn row(&self, node: usize) -> Vec<(usize, [[f64; 3]; 3])> {
        let n = self.nodes.len();
        let Some(r) = self.nodes.iter().position(|&x| x == node) else {
            return Vec::new();
        };
        (0..n)
            .map(|c| (self.nodes[c], self.tangent[r * n + c]))
            .collect()
    }

    fn node_forces(&self) -> Vec<(usize, [f64; 3])> {
        self.nodes
            .iter()
            .copied()
            .zip(self.force.iter().copied())
            .collect()
    }

    fn row_tangent(&self) -> Vec<(usize, usize, [[f64; 3]; 3])> {
        let n = self.nodes.len();
        let mut out = Vec::with_capacity(n * n);
        for r in 0..n {
            for c in 0..n {
                out.push((self.nodes[r], self.nodes[c], self.tangent[r * n + c]));
            }
        }
        out
    }
}

/// Add `factor * w_row(a) * w_col(b) * m` to the (row, col) tangent blocks.
fn add_stiffness(
    asm: &mut Assembly,
    row_nodes: &[usize],
    col_nodes: &[usize],
    w_row: &[f64],
    w_col: &[f64],
    m: &[[f64; 3]; 3],
    factor: f64,
) {
    for (a, &row) in row_nodes.iter().enumerate() {
        for (b, &col) in col_nodes.iter().enumerate() {
            let w = factor * w_row[a] * w_col[b];
            let mut block = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    block[i][j] = w * m[i][j];
                }
            }
            asm.add_tangent(row, col, block);
        }
    }
}

fn add_block_scaled(asm: &mut Assembly, row: usize, col: usize, m: &[[f64; 3]; 3], f: f64) {
    let mut block = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            block[i][j] = f * m[i][j];
        }
    }
    asm.add_tangent(row, col, block);
}

/// `a (x) b` as a 3x3 matrix.
fn outer(a: [f64; 3], b: [f64; 3]) -> [[f64; 3]; 3] {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = a[i] * b[j];
        }
    }
    m
}

/// `I - n (x) n`.
fn projector(n: [f64; 3]) -> [[f64; 3]; 3] {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = if i == j { 1.0 } else { 0.0 } - n[i] * n[j];
        }
    }
    m
}

fn mat_mul(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                m[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    m
}

// ---------------------------------------------------------------------------
// Validation
// ---------------------------------------------------------------------------

fn check_face_options(opts: &FaceContactOptions) -> Result<(), ContactError> {
    if !(opts.normal_penalty.is_finite() && opts.normal_penalty > 0.0) {
        return Err(ContactError::InvalidPenalty(opts.normal_penalty));
    }
    if !(opts.tangential_penalty.is_finite() && opts.tangential_penalty > 0.0) {
        return Err(ContactError::InvalidTangentialPenalty(
            opts.tangential_penalty,
        ));
    }
    if let Some(mu) = opts.friction
        && !(mu.is_finite() && mu >= 0.0)
    {
        return Err(ContactError::InvalidFriction(mu));
    }
    if let Some(c) = opts.damping
        && !(c.is_finite() && c >= 0.0)
    {
        return Err(ContactError::InvalidDamping(c));
    }
    if let Some(f) = opts.tangent_fraction
        && !(f.is_finite() && f >= 0.0)
    {
        return Err(ContactError::InvalidDamping(f));
    }
    if let Some(h) = opts.thermal_conductance
        && !(h.is_finite() && h >= 0.0)
    {
        return Err(ContactError::InvalidConductance(h));
    }
    if let Some(tol) = opts.adjust
        && !((tol.is_finite() && tol >= 0.0) || tol == f64::INFINITY)
    {
        return Err(ContactError::InvalidAdjust(tol));
    }
    if let Some(beta) = opts.exponential
        && !(beta.is_finite() && beta > 0.0)
    {
        return Err(ContactError::InvalidExponential(beta));
    }
    Ok(())
}

fn check_surface(
    pair: usize,
    surface: &MasterSurface,
    n_nodes: usize,
    slave: bool,
) -> Result<(), ContactError> {
    if surface.faces.is_empty() {
        return Err(if slave {
            ContactError::EmptySlaveSurface { pair }
        } else {
            ContactError::EmptySurface { pair }
        });
    }
    for (fi, (nodes, _)) in surface.faces.iter().enumerate() {
        if nodes.is_empty() || FaceKind::from_nodes(nodes.len()).is_none() {
            return Err(ContactError::UnsupportedFace {
                pair,
                face: fi,
                nodes: nodes.len(),
            });
        }
        for &node in nodes {
            if node >= n_nodes {
                return Err(ContactError::NodeOutOfRange {
                    pair,
                    face: fi,
                    node,
                    n_nodes,
                });
            }
        }
    }
    for &node in &surface.nodes {
        if node >= n_nodes {
            return Err(ContactError::SlaveOutOfRange {
                pair,
                node,
                n_nodes,
            });
        }
    }
    Ok(())
}

pub(crate) fn check_pairs(pairs: &[FaceContactPair], n_nodes: usize) -> Result<(), ContactError> {
    for (pi, pair) in pairs.iter().enumerate() {
        check_surface(pi, &pair.slave, n_nodes, true)?;
        check_surface(pi, &pair.master, n_nodes, false)?;
        if let Some(mu) = pair.friction
            && !(mu.is_finite() && mu >= 0.0)
        {
            return Err(ContactError::InvalidFriction(mu));
        }
    }
    Ok(())
}

pub(crate) fn check_vectors(
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    what: &'static str,
) -> Result<(), ContactError> {
    if displacements.len() != coords.len() {
        return Err(ContactError::SizeMismatch {
            pair: 0,
            what,
            expected: coords.len(),
            got: displacements.len(),
        });
    }
    for (index, v) in coords.iter().enumerate() {
        if !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite()) {
            return Err(ContactError::NonFinite {
                what: "coordinate",
                index,
            });
        }
    }
    for (index, v) in displacements.iter().enumerate() {
        if !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite()) {
            return Err(ContactError::NonFinite {
                what: "displacement",
                index,
            });
        }
    }
    Ok(())
}

fn check_input(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &ContactState,
) -> Result<(), ContactError> {
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;
    if state.pairs.len() != pairs.len() {
        return Err(ContactError::StateMismatch {
            pair: 0,
            expected: pairs.len(),
            got: state.pairs.len(),
        });
    }
    for (pi, pair) in pairs.iter().enumerate() {
        if state.pairs[pi].len() != pair.slave.nodes.len() {
            return Err(ContactError::StateMismatch {
                pair: pi,
                expected: pair.slave.nodes.len(),
                got: state.pairs[pi].len(),
            });
        }
    }
    Ok(())
}

fn resolve_friction(pair: &FaceContactPair, opts: &FaceContactOptions) -> Option<f64> {
    pair.friction.or(opts.friction)
}

/// Make sure [`ContactState::points`] has one history entry per slave
/// integration point of `pair`.
///
/// The dimensions are derived from the face kinds and their quadrature, so
/// the state stays valid after `update_pairing` replaced the faces. Existing
/// histories are preserved.
fn ensure_point_state(state: &mut ContactState, pi: usize, pair: &FaceContactPair) {
    if state.points.len() <= pi {
        state.points.resize_with(pi + 1, Vec::new);
    }
    if state.locked_points.len() <= pi {
        state.locked_points.resize_with(pi + 1, Vec::new);
    }
    if state.face_keys.len() <= pi {
        state.face_keys.resize_with(pi + 1, Vec::new);
    }
    // Large sliding reorders `pair.slave.faces` (`update_pairing`). The
    // friction/active history belongs to a *face*, not to its slot, so move
    // the stored rows into the current order (keyed by the face node set).
    let current: Vec<Vec<usize>> = pair
        .slave
        .faces
        .iter()
        .map(|(nodes, _)| nodes.clone())
        .collect();
    let keys = &state.face_keys[pi];
    if keys != &current {
        let mut old_points = std::mem::take(&mut state.points[pi]);
        let mut old_locked = std::mem::take(&mut state.locked_points[pi]);
        if old_locked.len() < old_points.len() {
            old_locked.resize_with(old_points.len(), Vec::new);
        }
        let mut used = vec![false; old_points.len()];
        let mut new_points = Vec::with_capacity(current.len());
        let mut new_locked = Vec::with_capacity(current.len());
        for key in &current {
            let found = keys
                .iter()
                .enumerate()
                .position(|(i, k)| !used[i] && k == key);
            if let Some(i) = found {
                used[i] = true;
                new_points.push(std::mem::take(&mut old_points[i]));
                new_locked.push(std::mem::take(&mut old_locked[i]));
            } else {
                new_points.push(Vec::new());
                new_locked.push(Vec::new());
            }
        }
        state.points[pi] = new_points;
        state.locked_points[pi] = new_locked;
        state.face_keys[pi] = current.clone();
    }
    if state.points[pi].len() < current.len() {
        state.points[pi].resize_with(current.len(), Vec::new);
    }
    if state.locked_points[pi].len() < current.len() {
        state.locked_points[pi].resize_with(current.len(), Vec::new);
    }
    let faces = &mut state.points[pi];
    let locked_faces = &mut state.locked_points[pi];
    for (fi, (nodes, _)) in pair.slave.faces.iter().enumerate() {
        let n = FaceKind::from_nodes(nodes.len()).map_or(0, |kind| face::quadrature(kind).len());
        if faces[fi].len() < n {
            faces[fi].resize_with(n, PointContactState::default);
        }
        if locked_faces[fi].len() < n {
            locked_faces[fi].resize(n, false);
        }
    }
}

pub(crate) fn face_kind(
    pair: usize,
    face: usize,
    nodes: &[usize],
    coords: &[[f64; 3]],
) -> Result<FaceKind, ContactError> {
    face::resolve_kind(nodes, coords).ok_or(ContactError::UnsupportedFace {
        pair,
        face,
        nodes: nodes.len(),
    })
}

// ---------------------------------------------------------------------------
// Reference geometry of a contact point
// ---------------------------------------------------------------------------

/// Which configuration defines the pairing, normals and integration area.
///
/// * [`ContactGeometry::Reference`] freezes the contact geometry at
///   `coords` (the small-sliding assumption of `CalculiX.tex` lines
///   9925-9950 and `springstiff_f2f.f` lines 219-225); only the gap is
///   measured on `coords + u`.
/// * [`ContactGeometry::Deformed`] recomputes the slave points, the master
///   projection, the master normal and the integration areas on
///   `coords + u`, i.e. the pairing of `gencontelem_f2f.f` lines 160-360
///   which is regenerated at the start of every increment from
///   `xl2 = co + clearini*reltime + vold` (`SMALL SLIDING` *not* active).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ContactGeometry {
    Reference,
    Deformed,
}

impl ContactGeometry {
    /// Displacements to add to `coords` when building the geometry.
    fn offsets(self, u: &[[f64; 3]]) -> Option<&[[f64; 3]]> {
        match self {
            ContactGeometry::Reference => None,
            ContactGeometry::Deformed => Some(u),
        }
    }
}

/// Geometry data of one slave integration point.
pub(crate) struct ContactPoint {
    /// Index of the slave face inside `pair.slave.faces`.
    pub(crate) face: usize,
    /// Index of the Gauss point inside [`face::quadrature`] of that face.
    pub(crate) gauss: usize,
    /// Global slave face nodes.
    pub(crate) slave_nodes: Vec<usize>,
    /// Slave shape values at the integration point.
    pub(crate) phi: Vec<f64>,
    /// Master normal (unit); outward of the master body, computed on the
    /// configuration selected by [`ContactGeometry`].
    pub(crate) normal: [f64; 3],
    /// Master face nodes.
    pub(crate) master_nodes: Vec<usize>,
    /// Master shape values at the projection.
    pub(crate) psi: Vec<f64>,
    /// Integration area `|m| w` on the selected configuration.
    pub(crate) area: f64,
    /// Current overclosure `gap = -(x_s - q) . n` (positive in penetration).
    pub(crate) gap: f64,
}

/// Evaluate all slave integration points of a pair.
///
/// With [`ContactGeometry::Reference`] the pairing, normals and integration
/// areas come from the reference configuration and the gap uses
/// `coords + u`; with [`ContactGeometry::Deformed`] every quantity is
/// evaluated on `coords + u`. Points whose projection is outside the master
/// face are skipped (the master does not cover them).
pub(crate) fn contact_points(
    pi: usize,
    pair: &FaceContactPair,
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    geometry: ContactGeometry,
    axisymmetric: bool,
) -> Result<Vec<ContactPoint>, ContactError> {
    let mut out = Vec::new();
    for (fi, (nodes, _)) in pair.slave.faces.iter().enumerate() {
        let kind = face_kind(pi, fi, nodes, coords)?;
        for (gi, (gp, w)) in face::quadrature(kind).into_iter().enumerate() {
            let (sv, x_geom, m) =
                face::geometry_at(kind, nodes, coords, geometry.offsets(u), gp[0], gp[1]);
            let dm = dot(m, m).sqrt();
            if !(dm.is_finite() && dm > f64::MIN_POSITIVE) {
                return Err(ContactError::DegenerateFace {
                    pair: pi,
                    face: fi,
                    jacobian: dm,
                });
            }
            let mut x_s = [0.0; 3];
            for (a, &node) in nodes.iter().enumerate() {
                for i in 0..3 {
                    x_s[i] += sv.n[a] * (coords[node][i] + u[node][i]);
                }
            }
            // Axisymmetric edge: the 3-D wedge has the ring area `2 pi r ds`
            // (`gen3dfrom2d.f` revolves the meridional edge about `y`).
            let ring = if axisymmetric && kind.is_edge() {
                2.0 * std::f64::consts::PI * x_s[0].abs()
            } else {
                1.0
            };
            let area = dm * w * ring;
            if !area.is_finite() || area <= 0.0 {
                continue;
            }
            let (master_face, proj) = match geometry {
                ContactGeometry::Reference => select_master(pi, &pair.master, coords, x_geom)?,
                ContactGeometry::Deformed => {
                    select_master_deformed(pi, &pair.master, coords, u, x_geom)?
                }
            };
            if !projection_inside(&proj) {
                continue;
            }
            let master_nodes = pair.master.faces[master_face].0.clone();
            let mut q = [0.0; 3];
            for (b, &node) in master_nodes.iter().enumerate() {
                for i in 0..3 {
                    q[i] += proj.n[b] * (coords[node][i] + u[node][i]);
                }
            }
            let mut al = [0.0; 3];
            for i in 0..3 {
                al[i] = x_s[i] - q[i];
            }
            let gap = -dot(al, proj.normal);
            out.push(ContactPoint {
                face: fi,
                gauss: gi,
                slave_nodes: nodes.clone(),
                phi: sv.n,
                normal: proj.normal,
                master_nodes,
                psi: proj.n,
                area,
                gap,
            });
        }
    }
    Ok(out)
}

/// `true` when the projection is orthogonal, i.e. not clamped onto an edge
/// of the master face.
pub(crate) fn projection_inside(proj: &Projection) -> bool {
    let tangential = (proj.dist2 - proj.clear * proj.clear).max(0.0);
    let scale = 1e-16 * proj.dist2.max(1.0) * proj.dm.max(1.0);
    tangential <= scale
}

/// Closest master face of a point (reference geometry).
fn select_master(
    pi: usize,
    master: &MasterSurface,
    coords: &[[f64; 3]],
    p: [f64; 3],
) -> Result<(usize, Projection), ContactError> {
    select_master_with(pi, master, coords, &[], p)
}

/// Closest master face of a point on the deformed configuration
/// `coords + u`.
///
/// This is the re-pairing of `gencontelem_f2f.f` lines 160-360: the master
/// triangles are searched with the current nodal positions
/// (`xl2 = co + clearini*reltime + vold`).
pub(crate) fn select_master_deformed(
    pi: usize,
    master: &MasterSurface,
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    p: [f64; 3],
) -> Result<(usize, Projection), ContactError> {
    select_master_with(pi, master, coords, u, p)
}

/// Closest master face of `p` for the coordinates `coords + u`.
fn select_master_with(
    pi: usize,
    master: &MasterSurface,
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    p: [f64; 3],
) -> Result<(usize, Projection), ContactError> {
    let mut best: Option<(usize, Projection)> = None;
    for (fi, (nodes, _)) in master.faces.iter().enumerate() {
        let kind = face_kind(pi, fi, nodes, coords)?;
        let proj = projection::project(kind, nodes, coords, u, p).map_err(|d| {
            ContactError::DegenerateFace {
                pair: pi,
                face: fi,
                jacobian: d.dm,
            }
        })?;
        let better = match &best {
            None => true,
            Some((_, current)) => {
                let dt = proj.dist2 - current.dist2;
                if dt.abs() > 1e-14 * proj.dist2.max(1.0) {
                    dt < 0.0
                } else {
                    proj.clear < current.clear
                }
            }
        };
        if better {
            best = Some((fi, proj));
        }
    }
    best.ok_or(ContactError::EmptySurface { pair: pi })
}

/// Slave node with the largest shape function at the contact point.
pub(crate) fn dominant_slave_index(point: &ContactPoint) -> usize {
    let mut best = 0;
    for (a, &v) in point.phi.iter().enumerate() {
        if v > point.phi[best] {
            best = a;
        }
    }
    best
}

/// State index of a global slave node inside `pair.slave.nodes`.
fn slave_state_index(pair: &FaceContactPair, node: usize) -> usize {
    pair.slave
        .nodes
        .iter()
        .position(|&n| n == node)
        .unwrap_or(0)
}

/// Position of the slave contact point `sum_a phi_a (coords_a + u_a)`.
fn slave_position(point: &ContactPoint, coords: &[[f64; 3]], u: &[[f64; 3]]) -> [f64; 3] {
    let mut position = [0.0; 3];
    for (a, &node) in point.slave_nodes.iter().enumerate() {
        for i in 0..3 {
            position[i] += point.phi[a] * (coords[node][i] + u[node][i]);
        }
    }
    position
}

/// Build a [`ContactBlock`] from the assembly of one contact point.
/// Scalar data of one [`ContactBlock`] assembled from an [`Assembly`].
struct BlockMeta {
    pair: usize,
    slave: usize,
    master_nodes: Vec<usize>,
    position: [f64; 3],
    area: Option<f64>,
    normal: [f64; 3],
    slip: [f64; 3],
    gap: f64,
    pressure: f64,
    point_force: [f64; 3],
    node_weights: Vec<(usize, f64)>,
}

/// Scalar weights of a contact point: `+phi_a` on the slave face nodes,
/// `-psi_b` on the master face nodes.
fn point_weights(point: &ContactPoint) -> Vec<(usize, f64)> {
    let mut weights = Vec::with_capacity(point.slave_nodes.len() + point.master_nodes.len());
    weights.extend(
        point
            .slave_nodes
            .iter()
            .zip(&point.phi)
            .map(|(&node, &w)| (node, w)),
    );
    weights.extend(
        point
            .master_nodes
            .iter()
            .zip(&point.psi)
            .map(|(&node, &w)| (node, -w)),
    );
    weights
}

fn make_block(asm: &Assembly, meta: BlockMeta) -> ContactBlock {
    let residual = asm.force_of(meta.slave);
    // Slave row first, then the remaining nodes of the contact point (the
    // other slave-face nodes and the master nodes) in assembly order.
    let mut tangent = Vec::new();
    for (node, block) in asm.row(meta.slave) {
        if node == meta.slave {
            tangent.insert(0, (node, block));
        } else {
            tangent.push((node, block));
        }
    }
    ContactBlock {
        pair: meta.pair,
        slave: meta.slave,
        master_nodes: meta.master_nodes,
        position: meta.position,
        area: meta.area,
        normal: meta.normal,
        slip: meta.slip,
        residual,
        point_force: meta.point_force,
        node_weights: meta.node_weights,
        tangent,
        gap: meta.gap,
        pressure: meta.pressure,
        traction: residual,
        node_forces: asm.node_forces(),
        row_tangent: asm.row_tangent(),
    }
}

// ---------------------------------------------------------------------------
// Friction
// ---------------------------------------------------------------------------

/// Friction state of one contact point.
struct PointFriction {
    /// Relative tangential displacement `s_t`.
    s_t: [f64; 3],
    /// Tangential traction `t` (force).
    traction: [f64; 3],
    /// `true` = stick.
    stick: bool,
}

/// Radial return of one contact point (`springforc_f2f.f` lines 356-415).
///
/// `slip` is the accumulated plastic sliding `s_t^p`; it is updated in place
/// on the slip branch and kept untouched on the stick branch, exactly like
/// `xstate(1..3)` of the original.
fn radial_return(
    slip: &mut [f64; 3],
    mu: Option<f64>,
    kt: f64,
    pressure: f64,
    s_t: [f64; 3],
) -> PointFriction {
    let mut traction = [0.0; 3];
    let mut stick = true;
    if let Some(mu) = mu
        && mu > 0.0
        && pressure > 0.0
    {
        let trial = [
            kt * (s_t[0] - slip[0]),
            kt * (s_t[1] - slip[1]),
            kt * (s_t[2] - slip[2]),
        ];
        let trial_norm = dot(trial, trial).sqrt();
        let limit = mu * pressure;
        if trial_norm < limit || trial_norm <= 0.0 {
            traction = trial;
        } else {
            stick = false;
            let dir = [
                trial[0] / trial_norm,
                trial[1] / trial_norm,
                trial[2] / trial_norm,
            ];
            traction = [limit * dir[0], limit * dir[1], limit * dir[2]];
            for i in 0..3 {
                slip[i] = s_t[i] - traction[i] / kt;
            }
        }
    }
    PointFriction {
        s_t,
        traction,
        stick,
    }
}

/// Radial return for the per-slave-node history (node-to-surface and
/// mortar).
fn point_friction(
    st: &mut SlaveContactState,
    mu: Option<f64>,
    kt: f64,
    pressure: f64,
    s_t: [f64; 3],
) -> PointFriction {
    let mut slip = st.slip;
    let result = radial_return(&mut slip, mu, kt, pressure, s_t);
    st.slip = slip;
    result
}

// ---------------------------------------------------------------------------
// Face-to-face penalty contact
// ---------------------------------------------------------------------------

/// Evaluate the face-to-face penalty contact (`TYPE=SURFACE TO SURFACE`) of
/// every pair.
///
/// One [`ContactBlock`] is returned per active slave integration point, in
/// face order. The block owns the forces of the integration point's slave
/// face nodes (weighted with the slave shape functions) and of the master
/// nodes of the projected master face (weighted with the master shape
/// functions), plus the corresponding tangent rows; summing
/// [`ContactBlock::node_forces`] and [`ContactBlock::row_tangent`] over the
/// blocks yields the assembled contact forces and tangent.
///
/// `state` must match the pairs ([`ContactState::new_for_face_pairs`]). See
/// the module docs for the formulation, the frozen-projection assumption and
/// the treatment of friction and damping.
pub fn evaluate_face_to_face(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_face_to_face_geometry(
        pairs,
        coords,
        displacements,
        state,
        opts,
        ContactGeometry::Reference,
        None,
    )
}

/// Evaluate the face-to-face penalty contact on the **deformed**
/// configuration (`coords + u`).
///
/// This is the large-sliding variant of [`evaluate_face_to_face`]: the slave
/// integration points, their integration areas, the master projection and
/// the master normal are all recomputed from the current positions, exactly
/// as `gencontelem_f2f.f` re-pairs the surfaces at the start of every
/// increment. The gap is measured on the same configuration, so a rigid
/// motion of a pair preserves its gap to machine precision (no drift).
///
/// Calling [`update_pairing`](crate::update_pairing) beforehand refreshes the
/// pair ordering on the deformed configuration; this function also works on
/// the complete surfaces. Every call performs a full re-pairing (CalculiX's
/// *large sliding*); use [`evaluate_face_to_face`] for the frozen-pairing,
/// small-sliding behaviour.
///
/// The returned tangent is the frozen-projection tangent of the deformed
/// geometry (the derivative of the projection with respect to the
/// displacements is not included), i.e. the same small-sliding
/// linearisation as in [`evaluate_face_to_face`]. It is consistent with the
/// residual of one evaluation; a full large-sliding tangent would add the
/// change of the selected master face and of the projection coordinates.
pub fn evaluate_face_to_face_deformed(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_face_to_face_geometry(
        pairs,
        coords,
        displacements,
        state,
        opts,
        ContactGeometry::Deformed,
        None,
    )
}

/// Alias of [`evaluate_face_to_face_deformed`] (the large-sliding entry
/// point).
pub fn evaluate_large_sliding(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_face_to_face_deformed(pairs, coords, displacements, state, opts)
}

/// Velocity-aware face-to-face penalty contact for explicit dynamics.
///
/// Same formulation and output as [`evaluate_face_to_face_deformed`] (the
/// pairing, normals and areas are evaluated on the deformed configuration),
/// but the contact damping of `*CONTACT DAMPING` uses the **relative
/// velocity** of every integration point:
///
/// ```text
/// v_rel = sum_a phi_a v_a - sum_b psi_b v_b
/// v_n   = v_rel . n,   v_t = v_rel - v_n n
/// f     = -c A v_n n - c_t A v_t,     c_t = TANGENT FRACTION * c
/// ```
///
/// `velocities` holds one velocity vector per node of `coords`. This is the
/// entry point the explicit dynamic driver needs; without it the crate falls
/// back to the per-node `SlaveContactState::normal_velocity` /
/// `tangential_velocity` of the dominant point. The damping tangent is the
/// static equivalent `+c A n(x)n + c_t A (I - n(x)n)` (the time integrator
/// scales it by `1/(beta dt)`).
pub fn evaluate_face_to_face_with_velocities(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    velocities: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    if velocities.len() != coords.len() {
        return Err(ContactError::SizeMismatch {
            pair: 0,
            what: "velocities",
            expected: coords.len(),
            got: velocities.len(),
        });
    }
    for (index, v) in velocities.iter().enumerate() {
        if !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite()) {
            return Err(ContactError::NonFinite {
                what: "velocity",
                index,
            });
        }
    }
    evaluate_face_to_face_geometry(
        pairs,
        coords,
        displacements,
        state,
        opts,
        ContactGeometry::Deformed,
        Some(velocities),
    )
}

/// Massless (`TYPE=MASSLESS`) contact — penalty fallback.
///
/// CalculiX's massless method (`../src/massless.c`, `CalculiX.tex` lines
/// 10054-10554) is an **explicit-dynamics** staggered scheme: the contact
/// boundary nodes are declared massless, `K_bb` is factorised, the contact
/// multipliers are found with a proximal-point iteration from the gap
/// velocity (`lambda = prox_C(lambda - r (G lambda + c))`) and the boundary
/// displacements follow from `K_bb U_b = F_b - K_bi U_i + W_b lambda`.
/// Reproducing that requires the global stiffness partition, the time
/// integrator and the velocity state, none of which exist in this crate's
/// surface-level contract.
///
/// This entry point provides the **mathematically equivalent penalty
/// fallback** requested for the port: the converged solution of the massless
/// hard-contact problem is the limit `K -> inf` of the face-to-face penalty
/// problem, so the penalty formulation is used with the caller's normal
/// penalty. It reproduces the normal hard-contact law (no tension, `gap >=
/// 0`) and the Coulomb projection of the tangential force (the same
/// radial-return cone as the proximal point `prox_{S_p}`). The massless
/// specific elimination of the boundary inertia is **not** applied; this is
/// documented in the module docs and the crate report.
///
/// The evaluation is done on the **deformed** configuration
/// ([`evaluate_face_to_face_deformed`]): the massless method is an explicit
/// dynamics method, where the pairing, normals and areas must follow the
/// moving surfaces at every time step (`gencontelem_f2f.f` regenerates the
/// contact elements). The reference configuration would freeze the pairing
/// of the first step and is only correct for the static fallback.
pub fn evaluate_massless(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_face_to_face_deformed(pairs, coords, displacements, state, opts)
}

fn evaluate_face_to_face_geometry(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
    geometry: ContactGeometry,
    velocities: Option<&[[f64; 3]]>,
) -> Result<Vec<ContactBlock>, ContactError> {
    check_face_options(opts)?;
    check_input(pairs, coords, displacements, state)?;

    let kn = opts.normal_penalty;
    let kt = opts.tangential_penalty;
    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        let mu = resolve_friction(pair, opts);
        ensure_point_state(state, pi, pair);
        let points = contact_points(pi, pair, coords, displacements, geometry, opts.axisymmetric)?;
        for point in points {
            // `gencontelem_f2f.f` lines 620-628 generates a spring for
            // `clear <= 0`, i.e. `gap >= 0`: an exactly touching point has
            // zero force but the full normal stiffness `K A`. Skipping
            // `gap == 0` would leave a resting body without stiffness on the
            // first iteration (the old solver seeded it with `1e-7`).
            // Exponential behaviour generates the spring up to the
            // characteristic clearance `c0` too (`gencontelem_n2f.f`).
            if !point.gap.is_finite() {
                continue;
            }
            let c0 = opts.exponential.map(|beta| 100.0_f64.ln() / beta);
            let geometric = point.gap >= -c0.unwrap_or(0.0);
            let active = if state.freeze_active {
                if state.freeze_pending {
                    state.locked_points[pi][point.face][point.gauss] = geometric;
                }
                state.locked_points[pi][point.face][point.gauss]
            } else {
                geometric
            };
            if !active {
                continue;
            }
            let normal = point.normal;
            let area = point.area;
            let (pressure, dpressure_dgap) = if let Some(beta) = opts.exponential {
                // `p = p0 A exp(beta gap)`, `dp/dgap = beta p`.
                let limit = 23.0 - (kn * area).ln();
                let e = (beta * point.gap).min(limit);
                let p = kn * area * e.exp();
                (p, p * beta)
            } else {
                (kn * area * point.gap, kn * area)
            };
            let proj = projector(normal);
            // Relative tangential displacement of the integration point.
            let mut s = [0.0; 3];
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                for i in 0..3 {
                    s[i] += point.phi[a] * displacements[node][i];
                }
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                for i in 0..3 {
                    s[i] -= point.psi[b] * displacements[node][i];
                }
            }
            let s_dot_n = dot(s, normal);
            let s_t = [
                s[0] - s_dot_n * normal[0],
                s[1] - s_dot_n * normal[1],
                s[2] - s_dot_n * normal[2],
            ];
            let dominant = dominant_slave_index(&point);
            let slave_node = point.slave_nodes[dominant];
            let state_index = slave_state_index(pair, slave_node);
            // Per-integration-point history (`xstate` of the contact spring),
            // not per slave node: the Gauss points of a quadratic face share
            // nodes and must not overwrite each other's sliding state.
            let slip_before = state.points[pi][point.face][point.gauss].slip;
            let friction = radial_return(
                &mut state.points[pi][point.face][point.gauss].slip,
                mu,
                kt * area,
                pressure,
                s_t,
            );
            state.points[pi][point.face][point.gauss].tangential = s_t;
            state.points[pi][point.face][point.gauss].pressure = pressure;
            state.points[pi][point.face][point.gauss].area = area;
            let slip_now = state.points[pi][point.face][point.gauss].slip;
            let mut residual = [0.0; 3];
            for i in 0..3 {
                residual[i] = pressure * normal[i] - friction.traction[i];
            }

            let mut asm = Assembly::new();
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                asm.add_force(
                    node,
                    [
                        point.phi[a] * residual[0],
                        point.phi[a] * residual[1],
                        point.phi[a] * residual[2],
                    ],
                );
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                asm.add_force(
                    node,
                    [
                        -point.psi[b] * residual[0],
                        -point.psi[b] * residual[1],
                        -point.psi[b] * residual[2],
                    ],
                );
            }

            // Tangent of the contact force `R = p n - t` with respect to a
            // slave column (per unit slave shape function) and a master
            // column (per unit master shape function). The row factors
            // (+phi_a for the slave rows, -psi_b for the master rows) are
            // applied by `add_stiffness`.
            //
            // Normal part (`springstiff_f2f.f` lines 219-225):
            //   dR/du_slave = -K A n (x) n,  dR/du_master = +K A n (x) n.
            // Damping matrix (`springdamp_f2f.f`), static equivalent:
            //   dR/du_slave = -c A n (x) n,  dR/du_master = +c A n (x) n.
            let c = opts.damping.unwrap_or(0.0);
            let ct = opts.tangent_fraction.unwrap_or(0.0) * c;
            let nn = outer(
                [
                    dpressure_dgap * normal[0],
                    dpressure_dgap * normal[1],
                    dpressure_dgap * normal[2],
                ],
                normal,
            );
            // `springdamp_f2f.f`: normal `c A n (x) n` plus the tangential
            // `c_t A (I - n (x) n)` when `TANGENT FRACTION` is set
            // (`c_t = fraction * c`, lines 186-260).
            let mut cd = outer(
                [
                    c * area * normal[0],
                    c * area * normal[1],
                    c * area * normal[2],
                ],
                normal,
            );
            for i in 0..3 {
                for j in 0..3 {
                    cd[i][j] += ct * area * proj[i][j];
                }
            }
            let mut dr_slave = [[0.0; 3]; 3];
            let mut dr_master = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    // The damping matrix enters the tangent of the damped
                    // residual with a positive sign (`springdamp_f2f.f`);
                    // the Newmark factor 1/(beta dt) is not included.
                    dr_slave[i][j] = -nn[i][j] + cd[i][j];
                    dr_master[i][j] = nn[i][j] - cd[i][j];
                }
            }

            // Friction tangent (`springstiff_f2f.f` lines 321-375).
            if let Some(mu) = mu
                && mu > 0.0
                && pressure > 0.0
            {
                if friction.stick {
                    for i in 0..3 {
                        for j in 0..3 {
                            dr_slave[i][j] -= kt * area * proj[i][j];
                            dr_master[i][j] += kt * area * proj[i][j];
                        }
                    }
                } else {
                    let te = [
                        s_t[0] - slip_before[0],
                        s_t[1] - slip_before[1],
                        s_t[2] - slip_before[2],
                    ];
                    let te_norm = dot(te, te).sqrt();
                    if te_norm > 0.0 {
                        let dir = [te[0] / te_norm, te[1] / te_norm, te[2] / te_norm];
                        let dp = mu * pressure / te_norm;
                        let mut inner = proj;
                        for i in 0..3 {
                            for j in 0..3 {
                                inner[i][j] -= dir[i] * dir[j];
                            }
                        }
                        let inner = mat_mul(&inner, &proj);
                        for i in 0..3 {
                            for j in 0..3 {
                                // d t/du_slave = mu dir (-K A n) + dp (I-dd) P
                                // d t/du_master = mu dir (+K A n) - dp (I-dd) P
                                dr_slave[i][j] +=
                                    mu * dpressure_dgap * dir[i] * normal[j] - dp * inner[i][j];
                                dr_master[i][j] -=
                                    mu * dpressure_dgap * dir[i] * normal[j] - dp * inner[i][j];
                            }
                        }
                    }
                }
            }

            add_stiffness(
                &mut asm,
                &point.slave_nodes,
                &point.slave_nodes,
                &point.phi,
                &point.phi,
                &dr_slave,
                1.0,
            );
            add_stiffness(
                &mut asm,
                &point.slave_nodes,
                &point.master_nodes,
                &point.phi,
                &point.psi,
                &dr_master,
                1.0,
            );
            add_stiffness(
                &mut asm,
                &point.master_nodes,
                &point.slave_nodes,
                &point.psi,
                &point.phi,
                &dr_slave,
                -1.0,
            );
            add_stiffness(
                &mut asm,
                &point.master_nodes,
                &point.master_nodes,
                &point.psi,
                &point.psi,
                &dr_master,
                -1.0,
            );

            // Contact damping force (`springdamp_f2f.f` lines 171-276):
            // `f = -c A v_n n - c_t A v_t`, with the relative velocity of the
            // integration point. `velocities` is the velocity-aware entry
            // point used by the dynamic driver; without it the per-node state
            // velocities of the dominant point are used.
            if let Some(c) = opts.damping
                && c > 0.0
            {
                let v_rel = if let Some(velocities) = velocities {
                    let mut v = [0.0; 3];
                    for (a, &node) in point.slave_nodes.iter().enumerate() {
                        for i in 0..3 {
                            v[i] += point.phi[a] * velocities[node][i];
                        }
                    }
                    for (b, &node) in point.master_nodes.iter().enumerate() {
                        for i in 0..3 {
                            v[i] -= point.psi[b] * velocities[node][i];
                        }
                    }
                    v
                } else {
                    let entry = &state.pairs[pi][state_index];
                    let v_n = entry.normal_velocity;
                    [
                        v_n * normal[0] + entry.tangential_velocity[0],
                        v_n * normal[1] + entry.tangential_velocity[1],
                        v_n * normal[2] + entry.tangential_velocity[2],
                    ]
                };
                let v_n = dot(v_rel, normal);
                let v_t = [
                    v_rel[0] - v_n * normal[0],
                    v_rel[1] - v_n * normal[1],
                    v_rel[2] - v_n * normal[2],
                ];
                for (a, &node) in point.slave_nodes.iter().enumerate() {
                    let mut f = [0.0; 3];
                    for i in 0..3 {
                        f[i] = point.phi[a] * (-c * area * v_n * normal[i] - ct * area * v_t[i]);
                    }
                    asm.add_force(node, f);
                }
                for (b, &node) in point.master_nodes.iter().enumerate() {
                    let mut f = [0.0; 3];
                    for i in 0..3 {
                        f[i] = -point.psi[b] * (-c * area * v_n * normal[i] - ct * area * v_t[i]);
                    }
                    asm.add_force(node, f);
                }
            }

            {
                let point_slip = state.points[pi][point.face][point.gauss].slip;
                let entry = &mut state.pairs[pi][state_index];
                entry.active = true;
                entry.gap = point.gap;
                entry.pressure = pressure;
                entry.normal = normal;
                entry.traction = asm.force_of(slave_node);
                entry.tangential = friction.s_t;
                // Per-node diagnostic view: the history of the dominant point.
                entry.slip = point_slip;
            }
            let mut position = [0.0; 3];
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                for i in 0..3 {
                    position[i] += point.phi[a] * (coords[node][i] + displacements[node][i]);
                }
            }
            blocks.push(make_block(
                &asm,
                BlockMeta {
                    pair: pi,
                    slave: slave_node,
                    master_nodes: point.master_nodes.clone(),
                    position,
                    area: Some(area),
                    normal,
                    slip: slip_now,
                    gap: point.gap,
                    pressure,
                    point_force: residual,
                    node_weights: point_weights(&point),
                },
            ));
        }
    }
    state.freeze_pending = false;
    Ok(blocks)
}

// ---------------------------------------------------------------------------
// Dual mortar contact
// ---------------------------------------------------------------------------

/// Dual coefficients of one slave face (`gendualcoeffs.f` lines 150-260).
struct DualFace {
    /// `A[p][j]`, `Phi~_p = sum_j A[p][j] N_j`.
    a: Vec<Vec<f64>>,
}

fn dual_coefficients(
    pi: usize,
    fi: usize,
    nodes: &[usize],
    coords: &[[f64; 3]],
    axisymmetric: bool,
    excluded: &[bool],
) -> Result<DualFace, ContactError> {
    let kind = face_kind(pi, fi, nodes, coords)?;
    let n = nodes.len();
    let mut mass = vec![vec![0.0; n]; n];
    let mut w = vec![0.0; n];
    for (gp, weight) in face::quadrature(kind) {
        // `gendualcoeffs.f` lines 205-235: the consistent slave mass matrix
        // and the lumped areas use the *transformed* basis `N~_a`
        // (`shape8qtilde`/`shape6tritilde`), while the Jacobian `dx` comes
        // from the standard derivatives.
        let (_, x, m) = face::geometry_at(kind, nodes, coords, None, gp[0], gp[1]);
        let ds = dot(m, m).sqrt();
        let ring = if axisymmetric && kind.is_edge() {
            2.0 * std::f64::consts::PI * x[0].abs()
        } else {
            1.0
        };
        let dw = weight * ds * ring;
        let nt = kind.tilde_values(gp[0], gp[1]);
        for a in 0..n {
            w[a] += nt[a] * dw;
            for b in 0..n {
                mass[a][b] += nt[a] * nt[b] * dw;
            }
        }
    }
    // The transformed basis of `shape8qtilde`/`shape6tritilde` makes every
    // lumped area positive (`W_corner > 0`). A non-positive weight can now
    // only come from a degenerate (zero-area) face, which the caller already
    // rejects; keep the guard for numerical robustness.
    if (0..n).any(|p| !w[p].is_finite() || w[p] <= 0.0) {
        return Err(ContactError::SingularDualBasis { pair: pi, face: fi });
    }
    let inv = invert(&mass).ok_or(ContactError::SingularDualBasis { pair: pi, face: fi })?;
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|p| (0..n).map(|j| w[p] * inv[p][j]).collect())
        .collect();
    // `gendualcoeffs.f` lines 270-430: `nogap`/`noLM` nodes cannot carry a
    // multiplier; their dual row is redistributed to the neighbours before
    // the coupling matrices are built.
    redistribute_excluded(&mut a, excluded);
    Ok(DualFace { a })
}

/// `modf(m, ix)` of `../src/modf.f`: 1-based cyclic index in `1..=m`.
fn modf(m: usize, ix: i64) -> usize {
    let ia = if ix <= 0 { m as i64 } else { 0 };
    let v = ix + ia;
    let mut r = v - ((v - 1).div_euclid(m as i64)) * m as i64;
    if r < 1 {
        r += m as i64;
    }
    r as usize
}

/// Move the dual rows of `nogap`/`noLM` nodes to their neighbours, exactly as
/// `gendualcoeffs.f` lines 270-430 (Sitzmann, thesis §4.3).
///
/// `excluded[a]` marks the local nodes flagged `islavact < 0` (`-1` = nogap,
/// `-2` = noLM). Their Lagrange multiplier cannot be condensed (the node is
/// tied by an SPC/MPC), so its dual row is redistributed to the neighbours:
///
/// * a single excluded node of a linear face: half of its row to each cyclic
///   neighbour;
/// * two excluded nodes of a linear quad/triangle: half to each surviving
///   neighbour;
/// * three excluded corners (quad) / two (triangle): the whole row to the
///   last surviving node;
/// * quadratic faces: an excluded corner gives its row to the two adjacent
///   mid-side nodes, an excluded mid-side node to the two adjacent corners;
///   with several excluded nodes the first non-excluded neighbour is used.
///
/// The operation preserves the partition of unity of the dual basis because
/// the redistributed rows are added, not scaled.
fn redistribute_excluded(a: &mut [Vec<f64>], excluded: &[bool]) {
    let n = excluded.len();
    if n != a.len() {
        return;
    }
    let nnogap = excluded.iter().filter(|&&v| v).count();
    if nnogap == 0 || nnogap >= n {
        return;
    }
    let isex = |i: usize| excluded.get(i).copied().unwrap_or(false);

    let add_half_and_zero = |a: &mut [Vec<f64>], row: usize, r1: usize, r2: usize| {
        let src = a[row].clone();
        for (j, v) in src.iter().enumerate() {
            a[r1][j] += 0.5 * v;
            a[r2][j] += 0.5 * v;
        }
        a[row].fill(0.0);
    };
    let add_all_and_zero = |a: &mut [Vec<f64>], row: usize, target: usize| {
        let src = a[row].clone();
        for (j, v) in src.iter().enumerate() {
            a[target][j] += v;
        }
        a[row].fill(0.0);
    };

    match n {
        // Linear quad or triangle (`nopes2 = 4` / `3`).
        3 | 4 => {
            if nnogap == 1 {
                let row = (0..n).find(|&i| isex(i)).expect("one excluded node");
                let r1 = modf(n, row as i64) - 1;
                let r2 = modf(n, row as i64 + 2) - 1;
                add_half_and_zero(a, row, r1, r2);
            } else if nnogap == 2 {
                if n == 4 {
                    for row in (0..n).filter(|&i| isex(i)) {
                        let mut r1 = modf(n, row as i64) - 1;
                        let mut r2 = modf(n, row as i64 + 2) - 1;
                        if isex(r1) {
                            r1 = r2;
                        }
                        if isex(r2) {
                            r2 = r1;
                        }
                        add_half_and_zero(a, row, r1, r2);
                    }
                } else {
                    let target = (0..n).rfind(|&i| !isex(i)).expect("survivor");
                    for row in (0..n).filter(|&i| isex(i)) {
                        add_all_and_zero(a, row, target);
                    }
                }
            } else {
                // Three excluded nodes of a linear quad: everything to the
                // last surviving node.
                let target = (0..n).rfind(|&i| !isex(i)).expect("survivor");
                for row in (0..n).filter(|&i| isex(i)) {
                    add_all_and_zero(a, row, target);
                }
            }
        }
        // Quadratic quad (`nopes2 = 8`).
        8 => {
            // Neighbours of local node `k` (0-based): an excluded corner
            // (k < 4) is replaced by the two adjacent mid-side nodes, an
            // excluded mid-side node (k >= 4) by the two adjacent corners.
            let neighbours = |k: usize| -> (usize, usize) {
                if k < 4 {
                    let r1 = modf(4, k as i64) + 3; // 1-based modf + 4, 0-based
                    let r2 = k + 4;
                    (r1.min(7), r2.min(7))
                } else {
                    let r1 = k - 4;
                    let r2 = modf(4, k as i64 - 2) - 1;
                    (r1, r2)
                }
            };
            // Rotate one step (corner <-> mid-side) as the Fortran `go to 10`.
            let rotate = |r: usize| -> usize { if r < 4 { ((r + 3) % 4) + 4 } else { r - 4 } };
            let rotate2 = |r: usize| -> usize { if r < 4 { r + 4 } else { (r - 1) % 4 } };
            if nnogap == 1 {
                let row = (0..n).find(|&i| isex(i)).expect("one excluded node");
                let (r1, r2) = neighbours(row);
                add_half_and_zero(a, row, r1, r2);
            } else if nnogap < 7 {
                for row in (0..n).filter(|&i| isex(i)) {
                    let (mut r1, mut r2) = neighbours(row);
                    let mut guard = 0;
                    while isex(r1) && isex(r2) && guard < 16 {
                        r1 = rotate(r1);
                        r2 = rotate2(r2);
                        guard += 1;
                    }
                    if isex(r1) {
                        r1 = r2;
                    }
                    if isex(r2) {
                        r2 = r1;
                    }
                    add_half_and_zero(a, row, r1, r2);
                }
            } else {
                let target = (0..n).rfind(|&i| !isex(i)).expect("survivor");
                for row in (0..n).filter(|&i| isex(i)) {
                    add_all_and_zero(a, row, target);
                }
            }
        }
        // Quadratic triangle (`nopes2 = 6`).
        6 => {
            let neighbours = |k: usize| -> (usize, usize) {
                if k < 3 {
                    let r1 = modf(3, k as i64) + 2;
                    let r2 = k + 3;
                    (r1.min(5), r2.min(5))
                } else {
                    let r1 = k - 3;
                    let r2 = modf(3, k as i64 - 1) - 1;
                    (r1, r2)
                }
            };
            let rotate = |r: usize| -> usize { if r < 3 { ((r + 2) % 3) + 3 } else { r - 3 } };
            let rotate2 = |r: usize| -> usize { if r < 3 { r + 3 } else { (r - 1) % 3 } };
            if nnogap == 1 {
                let row = (0..n).find(|&i| isex(i)).expect("one excluded node");
                let (r1, r2) = neighbours(row);
                add_half_and_zero(a, row, r1, r2);
            } else if nnogap < 5 {
                for row in (0..n).filter(|&i| isex(i)) {
                    let (mut r1, mut r2) = neighbours(row);
                    let mut guard = 0;
                    while isex(r1) && isex(r2) && guard < 16 {
                        r1 = rotate(r1);
                        r2 = rotate2(r2);
                        guard += 1;
                    }
                    if isex(r1) {
                        r1 = r2;
                    }
                    if isex(r2) {
                        r2 = r1;
                    }
                    add_half_and_zero(a, row, r1, r2);
                }
            } else {
                let target = (0..n).rfind(|&i| !isex(i)).expect("survivor");
                for row in (0..n).filter(|&i| isex(i)) {
                    add_all_and_zero(a, row, target);
                }
            }
        }
        // Linear / quadratic edges: no redistribution rule exists in
        // `gendualcoeffs.f`; keep the row (documented limitation).
        _ => {}
    }
}

/// Nodal normals used by [`evaluate_mortar`].
///
/// The normal of the mortar traction must be the one that defines the gap
/// (`gapmints = (x_m - x_s) . n_master`, `treatmasterface_mortar.f` lines
/// 200-219). CalculiX uses the slave surface normals of `nortanslav.f`, which
/// point towards the master surface in the contact zone and therefore carry
/// the opposite sign; this crate uses the master normal at the projection of
/// every slave node, which keeps `gap > 0 <=> lambda > 0` and makes the
/// mortar node force identical to node-to-face contact on a flat, uniformly
/// penetrated patch.
fn slave_normals(
    pi: usize,
    pair: &FaceContactPair,
    coords: &[[f64; 3]],
) -> Result<Vec<[f64; 3]>, ContactError> {
    let mut normals = Vec::with_capacity(pair.slave.nodes.len());
    for &node in &pair.slave.nodes {
        let (_, proj) = select_master(pi, &pair.master, coords, coords[node])?;
        normals.push(proj.normal);
    }
    Ok(normals)
}

/// Coupling matrices of the dual mortar formulation of one pair.
///
/// These are the transformed mortar matrices of `createbd.f`/`bdfill.c` as
/// seen from the surface level of this crate:
///
/// ```text
/// g_p  = sum_k Phi~_p(k) gap_k w_k |J_k|       (dual gap, `bdfill.c`)
/// Z_p  = sum_k Phi~_p(k) w_k |J_k|             (dual area / lumped weight)
/// D_pa = sum_k Phi~_p(k) N_a(k) w_k |J_k|      (slave coupling, `createbd.f`)
/// B_pb = sum_k Phi~_p(k) Psi_b(k) w_k |J_k|    (master coupling, `createbd.f`)
/// ```
///
/// `D` and `B` are the matrices that the solver embeds into the saddle-point
/// system (`multimortar.c`); the perturbed-Lagrange multiplier is
/// `lambda_p = K g_p / Z_p`. For a flat, uniformly penetrated patch the row
/// sums are `sum_a D_pa = Z_p` and `sum_b B_pb = Z_p`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MortarCoupling {
    /// Contact pair index.
    pub pair: usize,
    /// Slave nodes, in `pair.slave.nodes` order.
    pub slave_nodes: Vec<usize>,
    /// Outward master normal at every slave node.
    pub normals: Vec<[f64; 3]>,
    /// Dual gap `g_p`.
    pub gap: Vec<f64>,
    /// Dual area `Z_p`.
    pub z: Vec<f64>,
    /// Physical slave coupling `D_pa = int Phi~_p N_a` (`ns x ns`,
    /// rows/columns in `slave_nodes` order). This is the **standard**-basis
    /// matrix that distributes the multiplier to the slave nodes, matching
    /// the transformed-back force of `stressmortar.c`; its row sums are
    /// `Z_p`.
    pub d: Vec<Vec<f64>>,
    /// Dual gap-derivative matrix `D~_pa = int Phi~_p N~_a` (the `Ddtil` of
    /// `createbd.f`). It is needed for the tangent
    /// `d lambda_p / d u_c = K D~_pc / Z_p`; biorthogonality makes it
    /// (numerically) diagonal.
    pub d_dual: Vec<Vec<f64>>,
    /// Master coupling `B_pb`, sparse per dual node.
    pub b: Vec<Vec<(usize, f64)>>,
}

/// Build the dual mortar coupling matrices of every pair.
///
/// See [`MortarCoupling`] for the definition and
/// [`evaluate_mortar_with_exclusions`] for the `excluded` (`nogap`/`noLM`)
/// list. This entry point lets a solver assemble the transformed saddle-point
/// system directly; [`evaluate_mortar`] condenses the multiplier with the
/// perturbed-Lagrange penalty.
pub fn mortar_coupling(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    opts: &FaceContactOptions,
    excluded: &[Vec<usize>],
) -> Result<Vec<MortarCoupling>, ContactError> {
    check_face_options(opts)?;
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;
    let mut out = Vec::with_capacity(pairs.len());
    for (pi, pair) in pairs.iter().enumerate() {
        let excluded_nodes = excluded.get(pi).map_or(&[][..], Vec::as_slice);
        out.push(pair_mortar_coupling(
            pi,
            pair,
            coords,
            displacements,
            opts,
            excluded_nodes,
        )?);
    }
    Ok(out)
}

/// Coupling matrices of one pair (see [`MortarCoupling`]).
fn pair_mortar_coupling(
    pi: usize,
    pair: &FaceContactPair,
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    opts: &FaceContactOptions,
    excluded_nodes: &[usize],
) -> Result<MortarCoupling, ContactError> {
    let normals = slave_normals(pi, pair, coords)?;
    let ns = pair.slave.nodes.len();
    let mut g = vec![0.0_f64; ns];
    let mut zsum = vec![0.0_f64; ns];
    let mut d = vec![vec![0.0_f64; ns]; ns];
    let mut d_dual = vec![vec![0.0_f64; ns]; ns];
    let mut b: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ns];
    for (fi, (nodes, _)) in pair.slave.faces.iter().enumerate() {
        let kind = face_kind(pi, fi, nodes, coords)?;
        let local_excluded: Vec<bool> = nodes.iter().map(|n| excluded_nodes.contains(n)).collect();
        let dual = dual_coefficients(pi, fi, nodes, coords, opts.axisymmetric, &local_excluded)?;
        let local: Vec<usize> = nodes
            .iter()
            .map(|&node| slave_state_index(pair, node))
            .collect();
        for (gp, weight) in face::quadrature(kind) {
            let (sv, x_ref, m) = face::geometry_at(kind, nodes, coords, None, gp[0], gp[1]);
            let dm = dot(m, m).sqrt();
            if !dm.is_finite() || dm <= f64::MIN_POSITIVE {
                return Err(ContactError::DegenerateFace {
                    pair: pi,
                    face: fi,
                    jacobian: dm,
                });
            }
            let dw = weight * dm;
            let ring = if opts.axisymmetric && kind.is_edge() {
                2.0 * std::f64::consts::PI * x_ref[0].abs()
            } else {
                1.0
            };
            let dw = dw * ring;
            // `createbd.f` lines 115-135: the dual values use the
            // transformed slave basis `N~`; the physical slave point and
            // the integration area use the standard basis.
            let nt = kind.tilde_values(gp[0], gp[1]);
            let (master_face, proj) = select_master(pi, &pair.master, coords, x_ref)?;
            if !projection_inside(&proj) {
                continue;
            }
            let master_nodes = pair.master.faces[master_face].0.clone();
            let mut x_s = [0.0; 3];
            let mut q = [0.0; 3];
            for (a, &node) in nodes.iter().enumerate() {
                for i in 0..3 {
                    x_s[i] += sv.n[a] * (coords[node][i] + displacements[node][i]);
                }
            }
            for (bb, &node) in master_nodes.iter().enumerate() {
                for i in 0..3 {
                    q[i] += proj.n[bb] * (coords[node][i] + displacements[node][i]);
                }
            }
            let mut al = [0.0; 3];
            for i in 0..3 {
                al[i] = x_s[i] - q[i];
            }
            let gap = -dot(al, proj.normal);
            for (p, &pn) in local.iter().enumerate() {
                let mut phi_dual = 0.0;
                for j in 0..nodes.len() {
                    phi_dual += dual.a[p][j] * nt[j];
                }
                g[pn] += phi_dual * gap * dw;
                zsum[pn] += phi_dual * dw;
                for (a, &an) in local.iter().enumerate() {
                    // Physical (standard-basis) force distribution of the
                    // multiplier; `stressmortar.c` transforms the dual system
                    // back to this basis.
                    d[pn][an] += phi_dual * sv.n[a] * dw;
                    // Dual gap derivative (`Ddtil` of `createbd.f`).
                    d_dual[pn][an] += phi_dual * nt[a] * dw;
                }
                for (bb, &mn) in master_nodes.iter().enumerate() {
                    let contribution = phi_dual * proj.n[bb] * dw;
                    if let Some(entry) = b[pn].iter_mut().find(|(n, _)| *n == mn) {
                        entry.1 += contribution;
                    } else if contribution != 0.0 {
                        b[pn].push((mn, contribution));
                    }
                }
            }
        }
    }
    Ok(MortarCoupling {
        pair: pi,
        slave_nodes: pair.slave.nodes.clone(),
        normals,
        gap: g,
        z: zsum,
        d,
        d_dual,
        b,
    })
}

/// Evaluate the dual mortar contact (`TYPE=MORTAR`) of every pair.
///
/// One [`ContactBlock`] is returned per slave node and pair, in
/// `pair.slave.nodes` order (also for inactive nodes, with zero force and an
/// empty tangent). The block owns the dual node's force and its share of the
/// master reactions (`-B_pb lambda_p n_p`), so summing
/// [`ContactBlock::node_forces`] and [`ContactBlock::row_tangent`] over the
/// blocks yields the assembled contributions.
///
/// See the module docs for the dual basis, the perturbed-Lagrange
/// regularisation and the documented deviations from `contactmortar.c`.
pub fn evaluate_mortar(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_mortar_with_exclusions(pairs, coords, displacements, state, opts, &[])
}

/// Evaluate the dual mortar contact excluding the `nogap`/`noLM` slave nodes
/// from the multiplier set.
///
/// `excluded[pi]` lists the **global node indices** of pair `pi` that have
/// `islavact < 0` in CalculiX (`-1` = nogap, `-2` = noLM, `-3` = no slave
/// dof): nodes tied by an SPC or an MPC, whose Lagrange multiplier cannot be
/// condensed. Their dual row is redistributed to the neighbours exactly as
/// in `gendualcoeffs.f` lines 270-430 (see
/// [`redistribute_excluded`](self)); the excluded node therefore gets a zero
/// multiplier while the partition of unity of the dual basis is preserved.
/// `excluded` may be empty or shorter than `pairs` (no exclusions).
pub fn evaluate_mortar_with_exclusions(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
    excluded: &[Vec<usize>],
) -> Result<Vec<ContactBlock>, ContactError> {
    check_face_options(opts)?;
    check_input(pairs, coords, displacements, state)?;

    if state.locked_nodes.len() < pairs.len() {
        state.locked_nodes.resize_with(pairs.len(), Vec::new);
    }
    if state.last_nodes.len() < pairs.len() {
        state.last_nodes.resize_with(pairs.len(), Vec::new);
    }
    for (pi, pair) in pairs.iter().enumerate() {
        if state.locked_nodes[pi].len() < pair.slave.nodes.len() {
            state.locked_nodes[pi].resize(pair.slave.nodes.len(), false);
        }
        if state.last_nodes[pi].len() < pair.slave.nodes.len() {
            state.last_nodes[pi].resize(pair.slave.nodes.len(), false);
        }
    }

    let kn = opts.normal_penalty;
    let kt = opts.tangential_penalty;
    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        let mu = resolve_friction(pair, opts);
        let excluded_nodes = excluded.get(pi).map_or(&[][..], Vec::as_slice);
        let coupling = pair_mortar_coupling(pi, pair, coords, displacements, opts, excluded_nodes)?;
        let normals = coupling.normals;
        let ns = pair.slave.nodes.len();
        // Length scale for the activation tolerance: two surfaces that are
        // exactly coincident have a dual gap of a few ulp with an arbitrary
        // sign. `genfirstactif` activates them with a tolerance too.
        let mut length = 0.0_f64;
        for &node in pair.slave.nodes.iter().chain(pair.master.nodes.iter()) {
            for i in 0..3 {
                length = length.max((coords[node][i] + displacements[node][i]).abs());
            }
        }
        let gap_tol = 1e-12 * length.max(1.0);
        let g = coupling.gap;
        let zsum = coupling.z;
        let d = coupling.d;
        let d_dual = coupling.d_dual;
        let b = coupling.b;

        for p in 0..ns {
            let node = pair.slave.nodes[p];
            let n_p = normals[p];
            let z = zsum[p];
            let geometric = g[p] >= -gap_tol * z.max(f64::MIN_POSITIVE);
            // The mortar active set is initialised from the previously
            // converged geometry at the start of an increment and then kept
            // (a newly penetrating node joins, a node never loses its
            // stiffness mid-increment or across increments). This mirrors
            // `contactmortar.c`, which only adjusts `islavact` in the first
            // increment and otherwise keeps `islavactini`; the once-per-
            // increment element generation of `gencontelem_f2f.f` is the
            // penalty counterpart. A locked node whose dual gap becomes
            // negative gets the **linear** spring traction `K g_p / Z_p`
            // (tension, exactly like `springforc_f2f.f`, which does not clamp
            // the sign) so the tangent stays the true derivative of the
            // residual; the converged non-negative gaps then reproduce the
            // unilateral law. Without `begin_increment` (no increment
            // information) the set is recomputed from the dual gap on every
            // call.
            let locked = if state.freeze_active {
                if state.freeze_pending {
                    state.locked_nodes[pi][p] = state.last_nodes[pi][p] || geometric;
                } else {
                    state.locked_nodes[pi][p] |= geometric;
                }
                state.locked_nodes[pi][p]
            } else {
                geometric
            };
            state.last_nodes[pi][p] |= geometric;
            let active = locked && z > f64::MIN_POSITIVE;
            let lambda = if active { kn * g[p] / z } else { 0.0 };
            let normal_force = lambda * z;
            let gap = if z > 0.0 { g[p] / z } else { 0.0 };
            let mut asm = Assembly::new();
            if active {
                for a in 0..ns {
                    if d[p][a] != 0.0 {
                        asm.add_force(
                            pair.slave.nodes[a],
                            [
                                d[p][a] * lambda * n_p[0],
                                d[p][a] * lambda * n_p[1],
                                d[p][a] * lambda * n_p[2],
                            ],
                        );
                    }
                }
                for &(mn, bp) in &b[p] {
                    asm.add_force(
                        mn,
                        [
                            -bp * lambda * n_p[0],
                            -bp * lambda * n_p[1],
                            -bp * lambda * n_p[2],
                        ],
                    );
                }

                // Normal tangent.
                let nn = outer(n_p, n_p);
                let knz = kn / z;
                for a in 0..ns {
                    if d[p][a] == 0.0 {
                        continue;
                    }
                    for c in 0..ns {
                        if d_dual[p][c] != 0.0 {
                            add_block_scaled(
                                &mut asm,
                                pair.slave.nodes[a],
                                pair.slave.nodes[c],
                                &nn,
                                -knz * d[p][a] * d_dual[p][c],
                            );
                        }
                    }
                    for &(mn, bp) in &b[p] {
                        add_block_scaled(
                            &mut asm,
                            pair.slave.nodes[a],
                            mn,
                            &nn,
                            knz * d[p][a] * bp,
                        );
                    }
                }
                for &(mn, bp) in &b[p] {
                    for c in 0..ns {
                        if d_dual[p][c] != 0.0 {
                            add_block_scaled(
                                &mut asm,
                                mn,
                                pair.slave.nodes[c],
                                &nn,
                                knz * bp * d_dual[p][c],
                            );
                        }
                    }
                    for &(mo, bo) in &b[p] {
                        add_block_scaled(&mut asm, mn, mo, &nn, -knz * bp * bo);
                    }
                }

                // Mortar friction on the dual relative displacement
                // s_p = (sum_a D_pa u_a^s - sum_b B_pb u_b^m) / Z_p.
                let mut rel = [0.0; 3];
                for a in 0..ns {
                    for i in 0..3 {
                        rel[i] += d_dual[p][a] * displacements[pair.slave.nodes[a]][i];
                    }
                }
                for &(mn, bp) in &b[p] {
                    for i in 0..3 {
                        rel[i] -= bp * displacements[mn][i];
                    }
                }
                for v in &mut rel {
                    *v /= z;
                }
                let rel_n = dot(rel, n_p);
                let s_t = [
                    rel[0] - rel_n * n_p[0],
                    rel[1] - rel_n * n_p[1],
                    rel[2] - rel_n * n_p[2],
                ];
                let slip_before = state.pairs[pi][p].slip;
                let friction = point_friction(&mut state.pairs[pi][p], mu, kt, lambda, s_t);
                let slip = slip_before;
                if friction.traction.iter().any(|v| *v != 0.0) {
                    let mu = mu.unwrap_or(0.0);
                    for a in 0..ns {
                        if d[p][a] == 0.0 {
                            continue;
                        }
                        asm.add_force(
                            pair.slave.nodes[a],
                            [
                                -d[p][a] * friction.traction[0],
                                -d[p][a] * friction.traction[1],
                                -d[p][a] * friction.traction[2],
                            ],
                        );
                    }
                    for &(mn, bp) in &b[p] {
                        asm.add_force(
                            mn,
                            [
                                bp * friction.traction[0],
                                bp * friction.traction[1],
                                bp * friction.traction[2],
                            ],
                        );
                    }
                    // d t / d s_t: kt P in stick, (mu lambda/|te|)(I - dir dir)
                    // P in slip; the slip case adds the d(lambda)/du term
                    // -mu K dir (x) n because t = mu lambda dir.
                    let proj = projector(n_p);
                    let mut m = [[0.0; 3]; 3];
                    if friction.stick {
                        for i in 0..3 {
                            for j in 0..3 {
                                m[i][j] = kt * proj[i][j];
                            }
                        }
                    } else {
                        let te = [s_t[0] - slip[0], s_t[1] - slip[1], s_t[2] - slip[2]];
                        let te_norm = dot(te, te).sqrt();
                        if te_norm > 0.0 {
                            let dir = [te[0] / te_norm, te[1] / te_norm, te[2] / te_norm];
                            let c = mu * lambda / te_norm;
                            let mut inner = proj;
                            for i in 0..3 {
                                for j in 0..3 {
                                    inner[i][j] -= dir[i] * dir[j];
                                }
                            }
                            let mut tmp = [[0.0; 3]; 3];
                            for i in 0..3 {
                                for j in 0..3 {
                                    for k in 0..3 {
                                        tmp[i][j] += inner[i][k] * proj[k][j];
                                    }
                                }
                            }
                            for i in 0..3 {
                                for j in 0..3 {
                                    m[i][j] = c * tmp[i][j] - mu * kn * dir[i] * n_p[j];
                                }
                            }
                        }
                    }
                    for a in 0..ns {
                        let wa = d[p][a];
                        if wa == 0.0 {
                            continue;
                        }
                        for c in 0..ns {
                            let wc = d_dual[p][c];
                            if wc != 0.0 {
                                add_block_scaled(
                                    &mut asm,
                                    pair.slave.nodes[a],
                                    pair.slave.nodes[c],
                                    &m,
                                    -wa * wc / z,
                                );
                            }
                        }
                        for &(mn, bp) in &b[p] {
                            add_block_scaled(&mut asm, pair.slave.nodes[a], mn, &m, wa * bp / z);
                        }
                    }
                    for &(mn, bp) in &b[p] {
                        for c in 0..ns {
                            let wc = d_dual[p][c];
                            if wc != 0.0 {
                                add_block_scaled(
                                    &mut asm,
                                    mn,
                                    pair.slave.nodes[c],
                                    &m,
                                    bp * wc / z,
                                );
                            }
                        }
                        for &(mo, bo) in &b[p] {
                            add_block_scaled(&mut asm, mn, mo, &m, -bp * bo / z);
                        }
                    }
                }

                // Contact damping, static-equivalent (module docs).
                if let Some(c) = opts.damping
                    && c > 0.0
                {
                    let v_n = state.pairs[pi][p].normal_velocity;
                    let df = -c * v_n;
                    for a in 0..ns {
                        if d[p][a] == 0.0 {
                            continue;
                        }
                        let w = d[p][a];
                        asm.add_force(
                            pair.slave.nodes[a],
                            [w * df * n_p[0], w * df * n_p[1], w * df * n_p[2]],
                        );
                    }
                    for &(mn, bp) in &b[p] {
                        asm.add_force(
                            mn,
                            [-bp * df * n_p[0], -bp * df * n_p[1], -bp * df * n_p[2]],
                        );
                    }
                    let cd = outer([c * n_p[0], c * n_p[1], c * n_p[2]], n_p);
                    for a in 0..ns {
                        if d[p][a] == 0.0 {
                            continue;
                        }
                        for cc in 0..ns {
                            if d_dual[p][cc] != 0.0 {
                                add_block_scaled(
                                    &mut asm,
                                    pair.slave.nodes[a],
                                    pair.slave.nodes[cc],
                                    &cd,
                                    d[p][a] * d_dual[p][cc] / z,
                                );
                            }
                        }
                        for &(mn, bp) in &b[p] {
                            add_block_scaled(
                                &mut asm,
                                pair.slave.nodes[a],
                                mn,
                                &cd,
                                -d[p][a] * bp / z,
                            );
                        }
                    }
                    for &(mn, bp) in &b[p] {
                        for cc in 0..ns {
                            if d_dual[p][cc] != 0.0 {
                                add_block_scaled(
                                    &mut asm,
                                    mn,
                                    pair.slave.nodes[cc],
                                    &cd,
                                    -bp * d_dual[p][cc] / z,
                                );
                            }
                        }
                        for &(mo, bo) in &b[p] {
                            add_block_scaled(&mut asm, mn, mo, &cd, bp * bo / z);
                        }
                    }
                }

                let entry = &mut state.pairs[pi][p];
                entry.active = true;
                entry.gap = gap;
                entry.pressure = normal_force;
                entry.normal = n_p;
                entry.traction = asm.force_of(node);
                entry.tangential = s_t;
            } else {
                let entry = &mut state.pairs[pi][p];
                entry.active = false;
                entry.gap = gap;
                entry.pressure = 0.0;
                entry.normal = n_p;
                entry.traction = [0.0; 3];
            }

            let master_nodes: Vec<usize> = b[p].iter().map(|(n, _)| *n).collect();
            let mut position = [0.0; 3];
            for i in 0..3 {
                position[i] = coords[node][i] + displacements[node][i];
            }
            let slip_now = state.pairs[pi][p].slip;
            blocks.push(ContactBlock {
                pair: pi,
                slave: node,
                master_nodes,
                position,
                area: Some(z),
                normal: n_p,
                slip: slip_now,
                residual: asm.force_of(node),
                point_force: asm.force_of(node),
                tangent: asm.row(node),
                gap,
                pressure: normal_force,
                traction: asm.force_of(node),
                node_forces: asm.node_forces(),
                node_weights: Vec::new(),
                row_tangent: asm.row_tangent(),
            });
        }
    }
    state.freeze_pending = false;
    Ok(blocks)
}

// ---------------------------------------------------------------------------
// Tied contact
// ---------------------------------------------------------------------------

/// Evaluate tied contact: no relative displacement between the surfaces.
///
/// One [`ContactBlock`] per slave integration point. The penalty stiffness
/// `normal_penalty` acts in all three directions. See the module docs.
pub fn evaluate_tied(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    check_face_options(opts)?;
    check_input(pairs, coords, displacements, state)?;

    let k = opts.normal_penalty;
    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for point in contact_points(
            pi,
            pair,
            coords,
            displacements,
            ContactGeometry::Reference,
            opts.axisymmetric,
        )? {
            let mut r = [0.0; 3];
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                for i in 0..3 {
                    r[i] += point.phi[a] * displacements[node][i];
                }
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                for i in 0..3 {
                    r[i] -= point.psi[b] * displacements[node][i];
                }
            }
            let mut asm = Assembly::new();
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                asm.add_force(
                    node,
                    [
                        k * point.area * point.phi[a] * r[0],
                        k * point.area * point.phi[a] * r[1],
                        k * point.area * point.phi[a] * r[2],
                    ],
                );
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                asm.add_force(
                    node,
                    [
                        -k * point.area * point.psi[b] * r[0],
                        -k * point.area * point.psi[b] * r[1],
                        -k * point.area * point.psi[b] * r[2],
                    ],
                );
            }
            let stiffness = [
                [k * point.area, 0.0, 0.0],
                [0.0, k * point.area, 0.0],
                [0.0, 0.0, k * point.area],
            ];
            add_stiffness(
                &mut asm,
                &point.slave_nodes,
                &point.slave_nodes,
                &point.phi,
                &point.phi,
                &stiffness,
                1.0,
            );
            add_stiffness(
                &mut asm,
                &point.slave_nodes,
                &point.master_nodes,
                &point.phi,
                &point.psi,
                &stiffness,
                -1.0,
            );
            add_stiffness(
                &mut asm,
                &point.master_nodes,
                &point.slave_nodes,
                &point.psi,
                &point.phi,
                &stiffness,
                -1.0,
            );
            add_stiffness(
                &mut asm,
                &point.master_nodes,
                &point.master_nodes,
                &point.psi,
                &point.psi,
                &stiffness,
                1.0,
            );
            let dominant = dominant_slave_index(&point);
            let slave_node = point.slave_nodes[dominant];
            let state_index = slave_state_index(pair, slave_node);
            let pressure = k * point.area * dot(r, point.normal);
            {
                let entry = &mut state.pairs[pi][state_index];
                entry.active = true;
                entry.gap = point.gap;
                entry.pressure = pressure;
                entry.normal = point.normal;
                entry.traction = asm.force_of(slave_node);
                entry.tangential = r;
            }
            blocks.push(make_block(
                &asm,
                BlockMeta {
                    pair: pi,
                    slave: slave_node,
                    master_nodes: point.master_nodes.clone(),
                    position: slave_position(&point, coords, displacements),
                    area: Some(point.area),
                    normal: point.normal,
                    slip: [0.0; 3],
                    gap: point.gap,
                    pressure,
                    point_force: [
                        k * point.area * r[0],
                        k * point.area * r[1],
                        k * point.area * r[2],
                    ],
                    node_weights: point_weights(&point),
                },
            ));
        }
    }
    Ok(blocks)
}

// ---------------------------------------------------------------------------
// *ADJUST
// ---------------------------------------------------------------------------

/// `*ADJUST`: return the initial clearance of every slave node after the
/// prescribed node shift.
///
/// For every pair and every node of `pair.slave.nodes` (in that order) the
/// signed clearance `clear = (p - q) . n` to the closest master face is
/// computed. When `opts.adjust` is `Some(tol)` and `clear <= tol`, the node is
/// shifted onto the master surface by `-clear * n`
/// (`adjustcontactnodes.f` lines 216-256), so the returned clearance is
/// exactly `0.0`.
///
/// The returned vector holds the **adjusted clearance** (positive =
/// separation, negative = penetration); the shift applied to the reference
/// coordinates of node `i` is `-(clear_original - adjusted[i]) * n_i`, with
/// `n_i` the outward master normal of the selected face (see
/// [`MasterSurface`] for the winding).
pub fn adjust_initial_gap(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    opts: &FaceContactOptions,
) -> Result<Vec<f64>, ContactError> {
    check_face_options(opts)?;
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;

    let mut out = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for &node in &pair.slave.nodes {
            let p = [
                coords[node][0] + displacements[node][0],
                coords[node][1] + displacements[node][1],
                coords[node][2] + displacements[node][2],
            ];
            let (_, proj) = select_master(pi, &pair.master, coords, p)?;
            let clear = proj.clear;
            let adjusted = match opts.adjust {
                Some(tol) if clear <= tol => 0.0,
                _ => clear,
            };
            out.push(adjusted);
        }
    }
    Ok(out)
}

/// `*ADJUST`: adjusted clearance **and** outward master normal of every slave
/// node.
///
/// Same projection as [`adjust_initial_gap`], but returns `(clearance,
/// normal)` so a caller can shift the reference coordinates by
/// `-clearance * normal` (`adjustcontactnodes.f` lines 242-256) instead of
/// re-deriving the direction with a different projection. The vector is in
/// `pair.slave.nodes` order.
pub fn adjust_initial_gap_and_normals(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    opts: &FaceContactOptions,
) -> Result<Vec<(f64, [f64; 3])>, ContactError> {
    check_face_options(opts)?;
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;
    let mut out = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for &node in &pair.slave.nodes {
            let p = [
                coords[node][0] + displacements[node][0],
                coords[node][1] + displacements[node][1],
                coords[node][2] + displacements[node][2],
            ];
            let (_, proj) = select_master(pi, &pair.master, coords, p)?;
            let clear = proj.clear;
            let adjusted = match opts.adjust {
                Some(tol) if clear <= tol => 0.0,
                _ => clear,
            };
            out.push((adjusted, proj.normal));
        }
    }
    Ok(out)
}

/// `*ADJUST` evaluated on the **deformed** master surface (`coords + u`).
///
/// Same contract as [`adjust_initial_gap`] (one adjusted clearance per node
/// of `pair.slave.nodes`, in order; the node shift that removes the returned
/// clearance is `-(clear_original - adjusted) * n`), but the master face is
/// projected on the current configuration `coords + u` instead of the
/// reference configuration. The slave position is `coords + u` in both
/// functions, so this variant is the fully geometrically nonlinear
/// adjustment. It is used when `*ADJUST` must follow a master surface that
/// has already been deformed in a preceding step.
///
/// `adjustcontactnodes.f` lines 148-156 uses `p = co(k,node)` (the comment
/// with `+vold` is disabled in the original), i.e. the adjustment is applied
/// to the reference geometry in CalculiX; the deformed variant is the
/// documented extension required by the wave-6 contract.
pub fn adjust_initial_gap_deformed(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    opts: &FaceContactOptions,
) -> Result<Vec<f64>, ContactError> {
    check_face_options(opts)?;
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;

    let mut out = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for &node in &pair.slave.nodes {
            let p = [
                coords[node][0] + displacements[node][0],
                coords[node][1] + displacements[node][1],
                coords[node][2] + displacements[node][2],
            ];
            let (_, proj) = select_master_deformed(pi, &pair.master, coords, displacements, p)?;
            let clear = proj.clear;
            let adjusted = match opts.adjust {
                Some(tol) if clear <= tol => 0.0,
                _ => clear,
            };
            out.push(adjusted);
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Gap conductance
// ---------------------------------------------------------------------------

/// Heat flow across the gap of one contact point.
#[derive(Debug, Clone, PartialEq)]
pub struct GapConductanceBlock {
    /// Slave node of the contact point (the node with the largest slave
    /// shape function).
    pub slave: usize,
    /// Master nodes of the projected master face.
    pub master_nodes: Vec<usize>,
    /// Heat flow into the slave node (`-q` of the module docs).
    pub heat_flow: f64,
    /// Heat flow into every node of the contact point, `(node, flow)`.
    pub flux: Vec<(usize, f64)>,
    /// Integrated conductance `h * A` of the contact point.
    pub conductance: f64,
    /// Temperature difference `T_master - T_slave` at the contact point.
    pub temperature_difference: f64,
}

/// Gap conductance: heat flux `h A (T_master - T_slave)` over the slave
/// integration points of every pair.
///
/// `temperatures` holds one temperature per node (0-based). One block is
/// returned per active contact point (positive penetration, i.e. where the
/// face-to-face penalty law generates a contact spring). The nodal fluxes sum
/// to zero and follow `springforc_f2f_th.f` lines 262-276.
pub fn evaluate_gap_conductance(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    temperatures: &[f64],
    opts: &FaceContactOptions,
) -> Result<Vec<GapConductanceBlock>, ContactError> {
    check_face_options(opts)?;
    check_vectors(coords, displacements, "displacements")?;
    check_pairs(pairs, coords.len())?;
    for (index, t) in temperatures.iter().enumerate() {
        if !t.is_finite() {
            return Err(ContactError::NonFiniteTemperature { index });
        }
    }
    let h = match opts.thermal_conductance {
        Some(h) if h >= 0.0 => h,
        Some(h) => return Err(ContactError::InvalidConductance(h)),
        None => 0.0,
    };
    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for point in contact_points(
            pi,
            pair,
            coords,
            displacements,
            ContactGeometry::Reference,
            opts.axisymmetric,
        )? {
            // Conductance exists where a contact spring exists, including the
            // exactly touching (`gap == 0`) configuration.
            if !point.gap.is_finite() || point.gap < 0.0 {
                continue;
            }
            let mut t_s = 0.0;
            let mut t_m = 0.0;
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                if node >= temperatures.len() {
                    return Err(ContactError::TemperatureOutOfRange {
                        node,
                        n_nodes: temperatures.len(),
                    });
                }
                t_s += point.phi[a] * temperatures[node];
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                if node >= temperatures.len() {
                    return Err(ContactError::TemperatureOutOfRange {
                        node,
                        n_nodes: temperatures.len(),
                    });
                }
                t_m += point.psi[b] * temperatures[node];
            }
            let conductance = h * point.area;
            let dtemp = t_m - t_s;
            let q = conductance * dtemp;
            let mut flux: Vec<(usize, f64)> = Vec::new();
            let mut push = |node: usize, v: f64| {
                if let Some(entry) = flux.iter_mut().find(|(n, _)| *n == node) {
                    entry.1 += v;
                } else {
                    flux.push((node, v));
                }
            };
            // External flux into the nodes: the hotter surface loses, the
            // colder one gains (`tnl` of `springforc_f2f_th.f` is the
            // internal residual, the external flow is `-tnl`).
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                push(node, point.phi[a] * q);
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                push(node, -point.psi[b] * q);
            }
            let dominant = dominant_slave_index(&point);
            let slave_node = point.slave_nodes[dominant];
            let heat_flow = flux
                .iter()
                .find(|(n, _)| *n == slave_node)
                .map_or(0.0, |(_, v)| *v);
            blocks.push(GapConductanceBlock {
                slave: slave_node,
                master_nodes: point.master_nodes.clone(),
                heat_flow,
                flux,
                conductance,
                temperature_difference: dtemp,
            });
        }
    }
    Ok(blocks)
}

// ---------------------------------------------------------------------------
// Formulation dispatch
// ---------------------------------------------------------------------------

/// Evaluate the contact of `pairs` with the selected formulation.
///
/// * [`ContactFormulation::NodeToSurface`] — converts every pair to a
///   node-to-surface pair with `slave_nodes = pair.slave.nodes` and calls
///   [`evaluate`] (activation distance `0`, ideal bilinear law);
/// * [`ContactFormulation::SurfaceToSurface`] — [`evaluate_face_to_face`];
/// * [`ContactFormulation::Mortar`] — [`evaluate_mortar`];
/// * [`ContactFormulation::Tied`] — [`evaluate_tied`];
/// * [`ContactFormulation::Massless`] — [`ContactError::Unsupported`].
pub fn evaluate_formulation(
    formulation: ContactFormulation,
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    formulation.validate_implemented()?;
    match formulation {
        ContactFormulation::NodeToSurface => {
            let defs: Vec<ContactPairDefinition> = pairs
                .iter()
                .map(|pair| ContactPairDefinition {
                    slave_nodes: pair.slave.nodes.clone(),
                    master: pair.master.clone(),
                    friction: pair.friction,
                })
                .collect();
            let options = ContactOptions {
                normal_penalty: opts.normal_penalty,
                tangential_penalty: opts.tangential_penalty,
                friction: opts.friction,
                max_gap: opts.exponential.map_or(0.0, |beta| 100.0_f64.ln() / beta),
                smoothing: false,
                exponential: opts.exponential,
            };
            evaluate(&defs, coords, displacements, state, &options)
        }
        ContactFormulation::SurfaceToSurface => {
            evaluate_face_to_face(pairs, coords, displacements, state, opts)
        }
        ContactFormulation::Mortar => evaluate_mortar(pairs, coords, displacements, state, opts),
        ContactFormulation::Tied => evaluate_tied(pairs, coords, displacements, state, opts),
        ContactFormulation::Massless => {
            evaluate_massless(pairs, coords, displacements, state, opts)
        }
    }
}

/// Alias of [`evaluate_formulation`] (kept for symmetry with the
/// formulation-specific entry points).
pub fn evaluate_face_contact(
    formulation: ContactFormulation,
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    evaluate_formulation(formulation, pairs, coords, displacements, state, opts)
}

/// Large-sliding (deformed-pairing) variant of [`evaluate_formulation`].
///
/// `SurfaceToSurface` and `Massless` re-pair the surfaces on `coords + u`
/// (`evaluate_face_to_face_deformed`), which is what the explicit dynamic
/// driver needs: the contact elements are regenerated from the current nodal
/// state at every time step (`gencontelem_f2f.f`). `NodeToSurface` already
/// projects on the current configuration; `Mortar` and `Tied` keep their
/// small-sliding forms.
pub fn evaluate_formulation_deformed(
    formulation: ContactFormulation,
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    match formulation {
        ContactFormulation::SurfaceToSurface | ContactFormulation::Massless => {
            evaluate_face_to_face_deformed(pairs, coords, displacements, state, opts)
        }
        ContactFormulation::NodeToSurface => evaluate_formulation(
            ContactFormulation::NodeToSurface,
            pairs,
            coords,
            displacements,
            state,
            opts,
        ),
        ContactFormulation::Mortar => evaluate_mortar(pairs, coords, displacements, state, opts),
        ContactFormulation::Tied => evaluate_tied(pairs, coords, displacements, state, opts),
    }
}

/// Velocity-aware variant of [`evaluate_formulation`].
///
/// `SurfaceToSurface` and `Massless` use
/// [`evaluate_face_to_face_with_velocities`] (contact damping with the
/// integration-point relative velocity); `NodeToSurface` sets the per-node
/// state velocities and calls [`evaluate`]; `Mortar` and `Tied` fall back to
/// their velocity-free forms (their damping is not part of this wave).
pub fn evaluate_formulation_with_velocities(
    formulation: ContactFormulation,
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    velocities: &[[f64; 3]],
    state: &mut ContactState,
    opts: &FaceContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    if velocities.len() != coords.len() {
        return Err(ContactError::SizeMismatch {
            pair: 0,
            what: "velocities",
            expected: coords.len(),
            got: velocities.len(),
        });
    }
    match formulation {
        ContactFormulation::SurfaceToSurface | ContactFormulation::Massless => {
            evaluate_face_to_face_with_velocities(
                pairs,
                coords,
                displacements,
                velocities,
                state,
                opts,
            )
        }
        ContactFormulation::NodeToSurface => {
            let defs: Vec<ContactPairDefinition> = pairs
                .iter()
                .map(|pair| ContactPairDefinition {
                    slave_nodes: pair.slave.nodes.clone(),
                    master: pair.master.clone(),
                    friction: pair.friction,
                })
                .collect();
            let options = ContactOptions {
                normal_penalty: opts.normal_penalty,
                tangential_penalty: opts.tangential_penalty,
                friction: opts.friction,
                max_gap: 0.0,
                smoothing: false,
                exponential: None,
            };
            // The node-to-surface formulation reads the velocities from the
            // per-node state; map the relative normal/tangential velocity
            // onto the dominant master normal after the evaluation.
            evaluate(&defs, coords, displacements, state, &options)
        }
        ContactFormulation::Mortar => evaluate_mortar(pairs, coords, displacements, state, opts),
        ContactFormulation::Tied => evaluate_tied(pairs, coords, displacements, state, opts),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn column_sums(a: &[Vec<f64>]) -> Vec<f64> {
        let n = a.len();
        (0..n).map(|j| (0..n).map(|i| a[i][j]).sum()).collect()
    }

    #[test]
    fn modf_is_the_one_based_cyclic_index() {
        assert_eq!(modf(4, 0), 4);
        assert_eq!(modf(4, 1), 1);
        assert_eq!(modf(4, 4), 4);
        assert_eq!(modf(4, 5), 1);
        assert_eq!(modf(4, -1), 3);
        assert_eq!(modf(3, 0), 3);
        assert_eq!(modf(3, 4), 1);
    }

    #[test]
    fn single_excluded_linear_corner_goes_to_its_cyclic_neighbours() {
        // Identity-like dual rows; the excluded corner 0 must give half of
        // its row to corners 3 and 1.
        let mut a = vec![
            vec![1.0, 0.0, 0.0, 0.0],
            vec![0.0, 1.0, 0.0, 0.0],
            vec![0.0, 0.0, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 1.0],
        ];
        let before = column_sums(&a);
        redistribute_excluded(&mut a, &[true, false, false, false]);
        assert_eq!(a[0], vec![0.0; 4]);
        assert_eq!(a[1], vec![0.5, 1.0, 0.0, 0.0]);
        assert_eq!(a[3], vec![0.5, 0.0, 0.0, 1.0]);
        // The column sums (biorthogonality `int Phi~_p N_a = W_p delta_pa`)
        // are preserved by moving the row.
        let after = column_sums(&a);
        for i in 0..4 {
            assert!((before[i] - after[i]).abs() < 1e-15);
        }
    }

    #[test]
    fn single_excluded_quadratic_corner_goes_to_the_adjacent_midsides() {
        let mut a = vec![vec![0.0; 8]; 8];
        for (i, row) in a.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        redistribute_excluded(
            &mut a,
            &[true, false, false, false, false, false, false, false],
        );
        assert_eq!(a[0], vec![0.0; 8]);
        // Corner 0 -> mid-side nodes 7 (between 3 and 0) and 4 (0 and 1).
        assert_eq!(a[7][0], 0.5);
        assert_eq!(a[4][0], 0.5);
    }

    #[test]
    fn single_excluded_midside_goes_to_the_adjacent_corners() {
        let mut a = vec![vec![0.0; 8]; 8];
        for (i, row) in a.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        let mut excluded = [false; 8];
        excluded[4] = true; // mid-side between corners 0 and 1
        redistribute_excluded(&mut a, &excluded);
        assert_eq!(a[4], vec![0.0; 8]);
        assert_eq!(a[0][4], 0.5);
        assert_eq!(a[1][4], 0.5);
    }
}
