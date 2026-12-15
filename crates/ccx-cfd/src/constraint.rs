//! Linear multi-point constraint elimination.
//!
//! CalculiX stores MPCs as `dependent = -sum(c_k * master_k) / c_dep`
//! (`src/equations.f`, `src/applybounfem.f`).  For the pressure it condenses
//! the matrix and the right-hand side with the transformation matrix `T`
//! (`src/mastructffem.c`, `src/mafillplhs.f`, `src/mafillprhs.f`):
//!
//! ```text
//!   x = T x_free + g,      B = T^T A T,      b = T^T (f - A g)
//! ```
//!
//! where `g` holds the value of a dependent dof when all of its masters are
//! known (Dirichlet dofs and constraints referenced by fixed dofs).  For the
//! velocity the original enforces the MPCs on the physical variables after
//! each correction (`src/applybounfem.f`); solving the lumped mass system in
//! the reduced space and expanding the result is the variational equivalent
//! of that projection and keeps the mass matrix consistent.

use crate::error::CfdError;
use crate::linalg::Csr;

/// A raw constraint expressed with flattened dof indices.
#[derive(Debug, Clone)]
pub(crate) struct RawConstraint {
    pub(crate) dependent: usize,
    pub(crate) masters: Vec<(usize, f64)>,
    pub(crate) offset: f64,
}

impl RawConstraint {
    pub(crate) fn new(dependent: usize, masters: Vec<(usize, f64)>, offset: f64) -> Self {
        Self {
            dependent,
            masters,
            offset,
        }
    }
}

/// A resolved constraint elimination for one field.
#[derive(Debug, Clone)]
pub(crate) struct Elimination {
    n: usize,
    dependent: Vec<bool>,
    /// Resolved terms of every dependent dof (free masters only).
    terms: Vec<Vec<(usize, f64)>>,
    /// Constant part of every dependent dof.
    offset: Vec<f64>,
    fixed: Vec<Option<f64>>,
    free: Vec<usize>,
    free_pos: Vec<usize>,
    /// For every free dof: the full dofs whose value it contributes to.
    support: Vec<Vec<(usize, f64)>>,
    /// For every full dof: `(free position, coefficient)`.
    reverse: Vec<Vec<(usize, f64)>>,
    kind: &'static str,
}
impl Elimination {
    /// Build the elimination.  `fixed[dof] = Some(value)` marks a Dirichlet
    /// dof.  A constraint whose dependent dof is itself Dirichlet is reduced
    /// to an equivalent relation on one free master (honouring both the
    /// boundary value and the linear relation); if all its masters are fixed
    /// the redundant constraint is dropped.
    pub(crate) fn new(
        n: usize,
        constraints: &[RawConstraint],
        fixed: Vec<Option<f64>>,
        kind: &'static str,
    ) -> Result<Self, CfdError> {
        let mut raw: Vec<Option<RawConstraint>> = vec![None; n];
        for c in constraints {
            if c.dependent >= n {
                return Err(CfdError::ConstraintDofOutOfRange {
                    kind,
                    dof: c.dependent,
                    dofs: n,
                });
            }
            for &(m, _) in &c.masters {
                if m >= n {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind,
                        dof: m,
                        dofs: n,
                    });
                }
            }
            if raw[c.dependent].is_some() {
                return Err(CfdError::DuplicateConstraint {
                    kind,
                    dof: c.dependent,
                });
            }
            raw[c.dependent] = Some(c.clone());
        }

        // If a constraint's dependent dof is also Dirichlet-fixed, the
        // relation `x_d = offset + sum c_j x_j` with `x_d = value` is
        // equivalent to a constraint on one free master:
        // `x_m = (value - offset)/c_m - sum_{j != m} c_j/c_m x_j`.
        // Reducing it instead of dropping it keeps both the Dirichlet value
        // and the linear relation, which matters when a caller's MPC
        // reduction happened to land on a fixed wall/back-layer dof.
        for d in 0..n {
            if raw[d].is_none() || fixed[d].is_none() {
                continue;
            }
            let c = raw[d].take().unwrap();
            let value = fixed[d].unwrap();
            let mut chosen: Option<(usize, f64)> = None;
            for &(m, coef) in &c.masters {
                if coef != 0.0 && fixed[m].is_none() && raw[m].is_none() {
                    chosen = Some((m, coef));
                    break;
                }
            }
            if let Some((m, cm)) = chosen {
                let mut masters: Vec<(usize, f64)> = Vec::new();
                for &(j, coef) in &c.masters {
                    if j != m {
                        masters.push((j, -coef / cm));
                    }
                }
                raw[m] = Some(RawConstraint::new(m, masters, (value - c.offset) / cm));
            }
        }

        let mut this = Self {
            n,
            dependent: vec![false; n],
            terms: vec![Vec::new(); n],
            offset: vec![0.0; n],
            fixed,
            free: Vec::new(),
            free_pos: vec![usize::MAX; n],
            support: Vec::new(),
            reverse: vec![Vec::new(); n],
            kind,
        };

        // Resolve every dependent dof to free masters, substituting nested
        // constraints and fixed values (which become part of the offset).
        let mut state = vec![0_u8; n]; // 0 = unvisited, 1 = visiting, 2 = done
        for d in 0..n {
            if raw[d].is_some() && this.fixed[d].is_none() {
                this.dependent[d] = true;
                this.resolve(d, &raw, &mut state)?;
            }
        }

        for (i, flag) in this.dependent.iter().enumerate() {
            if !*flag && this.fixed[i].is_none() {
                this.free.push(i);
            }
        }
        for (p, &f) in this.free.iter().enumerate() {
            this.free_pos[f] = p;
        }
        this.support = vec![Vec::new(); this.free.len()];
        for (p, &f) in this.free.iter().enumerate() {
            this.support[p].push((f, 1.0));
        }
        for d in 0..n {
            if !this.dependent[d] {
                continue;
            }
            let terms = this.terms[d].clone();
            for (m, c) in terms {
                let p = this.free_pos[m];
                this.support[p].push((d, c));
            }
        }
        for (p, entries) in this.support.iter().enumerate() {
            for &(a, t) in entries {
                this.reverse[a].push((p, t));
            }
        }
        Ok(this)
    }

    fn resolve(
        &mut self,
        d: usize,
        raw: &[Option<RawConstraint>],
        state: &mut [u8],
    ) -> Result<(), CfdError> {
        match state[d] {
            2 => return Ok(()),
            1 => {
                return Err(CfdError::CyclicConstraint {
                    kind: self.kind,
                    dof: d,
                });
            }
            _ => {}
        }
        state[d] = 1;
        let Some(c) = raw[d].as_ref() else {
            state[d] = 2;
            return Ok(());
        };
        let mut terms: Vec<(usize, f64)> = Vec::new();
        let mut offset = c.offset;
        for &(m, coef) in &c.masters {
            if let Some(value) = self.fixed[m] {
                offset += coef * value;
            } else if raw[m].is_some() {
                self.resolve(m, raw, state)?;
                for &(x, cx) in &self.terms[m] {
                    terms.push((x, coef * cx));
                }
                offset += coef * self.offset[m];
            } else {
                terms.push((m, coef));
            }
        }
        // Merge duplicate masters.
        terms.sort_by_key(|&(m, _)| m);
        let mut merged: Vec<(usize, f64)> = Vec::with_capacity(terms.len());
        for (m, v) in terms {
            match merged.last_mut() {
                Some((lm, lv)) if *lm == m => *lv += v,
                _ => merged.push((m, v)),
            }
        }
        merged.retain(|&(_, v)| v != 0.0);
        self.terms[d] = merged;
        self.offset[d] = offset;
        state[d] = 2;
        Ok(())
    }

    /// Free full dof indices.
    pub(crate) fn free(&self) -> &[usize] {
        &self.free
    }

    /// `true` when `dof` is fixed by a Dirichlet value or by a constraint
    /// whose masters are all Dirichlet (so its value does not depend on any
    /// free unknown).  Used to distinguish physical Dirichlet walls from
    /// periodic cut faces for the boundary traction integral.
    pub(crate) fn is_effectively_fixed(&self, dof: usize) -> bool {
        self.fixed[dof].is_some() || (self.dependent[dof] && self.terms[dof].is_empty())
    }

    /// Value of every full dof that is known (`g`).
    fn known_values(&self) -> Vec<f64> {
        let mut g = vec![0.0; self.n];
        for (i, v) in self.fixed.iter().enumerate() {
            if let Some(v) = v {
                g[i] = *v;
            }
        }
        for d in 0..self.n {
            if self.dependent[d] {
                g[d] = self.offset[d];
            }
        }
        g
    }

    /// Project the dependent dofs from the free ones and restore the
    /// Dirichlet values.
    pub(crate) fn project(&self, x: &mut [f64]) {
        for (i, v) in self.fixed.iter().enumerate() {
            if let Some(v) = v {
                x[i] = *v;
            }
        }
        for d in 0..self.n {
            if !self.dependent[d] {
                continue;
            }
            let mut value = self.offset[d];
            for &(m, c) in &self.terms[d] {
                value += c * x[m];
            }
            x[d] = value;
        }
    }

    /// Expand a free solution to all dofs.
    pub(crate) fn expand(&self, x_free: &[f64]) -> Vec<f64> {
        let mut x = self.known_values();
        for (p, &f) in self.free.iter().enumerate() {
            x[f] = x_free[p];
        }
        for d in 0..self.n {
            if !self.dependent[d] {
                continue;
            }
            let mut value = self.offset[d];
            for &(m, c) in &self.terms[d] {
                value += c * x[m];
            }
            x[d] = value;
        }
        x
    }

    /// `T^T x`.
    pub(crate) fn reduce_rhs(&self, x: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.free.len()];
        for (p, entries) in self.support.iter().enumerate() {
            let mut sum = 0.0;
            for &(a, t) in entries {
                sum += t * x[a];
            }
            out[p] = sum;
        }
        out
    }

    /// `B = T^T A T` and `-T^T A g`.
    pub(crate) fn reduce_matrix(&self, a: &Csr) -> (Csr, Vec<f64>) {
        let g = self.known_values();
        let mut ag = vec![0.0; self.n];
        a.mul(&g, &mut ag);
        let rhs = self.reduce_rhs(&ag);
        let rhs = rhs.into_iter().map(|v| -v).collect();

        let mut rows = vec![Vec::<(usize, f64)>::new(); self.free.len()];
        for ra in 0..self.n {
            let sa = &self.reverse[ra];
            if sa.is_empty() {
                continue;
            }
            for (b, v) in a.row(ra) {
                let sb = &self.reverse[b];
                if sb.is_empty() {
                    continue;
                }
                for &(fi, tai) in sa {
                    for &(fj, tbj) in sb {
                        rows[fi].push((fj, v * tai * tbj));
                    }
                }
            }
        }
        (Csr::from_rows(rows), rhs)
    }

    /// Solve the lumped (diagonal) system `M x = f` with the constraints.
    ///
    /// The dependent rows are replaced by their constraints and their inertia
    /// is transferred to the masters, i.e. `T^T M T x_free = T^T (f - M g)`.
    /// Only the small clusters of masters that share a multi-master
    /// constraint are solved as dense systems; everything else stays
    /// diagonal.
    pub(crate) fn solve_diagonal(&self, mass: &[f64], rhs: &[f64]) -> Result<Vec<f64>, CfdError> {
        let g = self.known_values();
        let mut rhs_eff = vec![0.0; self.n];
        for i in 0..self.n {
            rhs_eff[i] = rhs[i] - mass[i] * g[i];
        }
        let rhs_free = self.reduce_rhs(&rhs_eff);

        // Union-find over free positions for every multi-master constraint.
        let nf = self.free.len();
        let mut parent: Vec<usize> = (0..nf).collect();
        fn find(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }
        let mut contributions: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
        for d in 0..self.n {
            if !self.dependent[d] || self.terms[d].is_empty() {
                continue;
            }
            let cluster: Vec<(usize, f64)> = self.terms[d]
                .iter()
                .map(|&(m, c)| (self.free_pos[m], c))
                .collect();
            if cluster.len() >= 2 {
                let first = cluster[0].0;
                for &(p, _) in &cluster[1..] {
                    let a = find(&mut parent, first);
                    let b = find(&mut parent, p);
                    if a != b {
                        parent[b] = a;
                    }
                }
            }
            contributions.push((d, cluster));
        }
        let mut roots = vec![usize::MAX; nf];
        let mut clusters: Vec<Vec<usize>> = Vec::new();
        for p in 0..nf {
            let r = find(&mut parent, p);
            if roots[r] == usize::MAX {
                roots[r] = clusters.len();
                clusters.push(Vec::new());
            }
            let ci = roots[r];
            clusters[ci].push(p);
        }

        let mut x_free = vec![0.0; nf];
        for cluster in &clusters {
            let k = cluster.len();
            let mut b = vec![0.0; k * k];
            let mut f = vec![0.0; k];
            for (r, &p) in cluster.iter().enumerate() {
                b[r * k + r] = mass[self.free[p]];
                f[r] = rhs_free[p];
            }
            for (dep, terms) in &contributions {
                if !cluster.contains(&terms[0].0) {
                    continue;
                }
                let md = mass[*dep];
                for &(pr, cr) in terms {
                    for &(ps, cs) in terms {
                        let rr = cluster.iter().position(|&x| x == pr).unwrap();
                        let cc = cluster.iter().position(|&x| x == ps).unwrap();
                        b[rr * k + cc] += md * cr * cs;
                    }
                }
            }
            let solved = solve_dense_symmetric(&mut b, &mut f, k).ok_or(
                CfdError::SingularConstraintSystem {
                    kind: self.kind,
                    dof: self.free[cluster[0]],
                },
            )?;
            for (r, &p) in cluster.iter().enumerate() {
                x_free[p] = solved[r];
            }
        }
        Ok(self.expand(&x_free))
    }
}

/// Gaussian elimination with partial pivoting for a small dense system.
fn solve_dense_symmetric(a: &mut [f64], b: &mut [f64], n: usize) -> Option<Vec<f64>> {
    for col in 0..n {
        let mut pivot = col;
        let mut best = a[col * n + col].abs();
        for row in col + 1..n {
            let v = a[row * n + col].abs();
            if v > best {
                best = v;
                pivot = row;
            }
        }
        if best <= 1e-300 || !best.is_finite() {
            return None;
        }
        if pivot != col {
            for k in 0..n {
                a.swap(col * n + k, pivot * n + k);
            }
            b.swap(col, pivot);
        }
        let d = a[col * n + col];
        for row in col + 1..n {
            let factor = a[row * n + col] / d;
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                a[row * n + k] -= factor * a[col * n + k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for k in row + 1..n {
            sum -= a[row * n + k] * x[k];
        }
        x[row] = sum / a[row * n + row];
    }
    Some(x)
}
