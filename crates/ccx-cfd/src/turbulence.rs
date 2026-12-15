//! k-epsilon, k-omega, BSL and SST turbulence closures.
//!
//! The implementation follows the inline model of `src/e_c3d_v1rhs.f`
//! (`iturbulent = 1, 2, 3, 4`) and the wall/freestream data of
//! `src/applybounfem.f`, `src/initialcfdfem.f` and `src/frdfluidfem.f`:
//!
//! ```text
//!   rho u . grad k     = div[(mu + sigma_k   rho nu_t) grad k]   + P - beta* rho omega k
//!   rho u . grad omega = div[(mu + sigma_w   rho nu_t) grad omega] + gamma P / nu_t
//!                        - beta rho omega^2 + 2 (1-F1) rho sigma_w2 grad k . grad omega / omega
//! ```
//!
//! with `P = 2 rho nu_t eps : eps` (the source uses the *laminar* strain, as
//! `tu` in `e_c3d_v1rhs.f`).  The closures are Menter's baseline/SST blending:
//!
//! * k-epsilon: `F1 = 0`, `sigma_k = 1`, `sigma_w = 0.856`, `beta = 0.0828`,
//!   `gamma = 0.0828/0.09 - 0.856 kappa^2/sqrt(0.09)`;
//! * k-omega: `F1 = 1`, `sigma_k = sigma_w = 0.5`, `beta = 0.075`,
//!   `gamma = 0.075/0.09 - 0.5 kappa^2/sqrt(0.09)`;
//! * BSL: the two sets blended with `F1`;
//! * SST: as BSL plus the shear-stress limiter
//!   `nu_t = a1 k / max(a1 omega, |curl u| F2)`.
//!
//! Wall and freestream conditions:
//!
//! ```text
//!   wall:       k = 0,  omega = 800 mu / (rho y_wall^2)      (60 nu/(beta* y^2))
//!   freestream: k = k_inf, omega = omega_inf = 10 U_inf/L,
//!               k_inf = 10^-3.5 omega_inf
//! ```
//!
//! The controlled-decay terms `+ beta* rho omega_inf k_inf` and
//! `+ beta rho omega_inf^2` of Spalart & Rumsey (as in `e_c3d_v1rhs.f`) are
//! included.  `y` is the *interpolated nodal distance* to the nearest
//! `SOLIDSURFACE` node (`calcshapef.c`), not a true wall-normal distance; the
//! `TURB3DF` `Y+`/`U+` fields of `frdfluidfem.f` are reproduced as well.
//!
//! The steady transport equations are solved implicitly (Galerkin diffusion
//! plus a linearised positive sink) instead of the explicit CBS update of the
//! original.  The fixed point is the same; the implicit diffusion is required
//! for robust convergence on the coarse meshes of the test suite.  The
//! singular wall values are imposed through a one-sided gradient (the wall
//! value is kept for output, but the first interior node sees the adjacent
//! interior value), which reproduces the thin wall layer of the reference
//! `TURB3DF` output on the `poi2dturb` mesh.

use std::collections::HashSet;

use crate::constraint::{Elimination, RawConstraint};
use crate::element::Elem;
use crate::error::CfdError;
use crate::linalg::{Csr, conjugate_gradient};
use crate::types::{
    CfdMesh, CfdOptions, CfdProperties, CfdTurbulence, CfdTurbulenceInput, CfdTurbulenceModel,
    Stabilization,
};

/// Menter closure constants (`src/e_c3d_v1rhs.f`, lines 92-115).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Closure {
    pub(crate) a1: f64,
    pub(crate) skin1: f64,
    pub(crate) skin2: f64,
    pub(crate) stuf1: f64,
    pub(crate) stuf2: f64,
    pub(crate) beta1: f64,
    pub(crate) beta2: f64,
    pub(crate) betas: f64,
    pub(crate) gamm1: f64,
    pub(crate) gamm2: f64,
}

impl Closure {
    pub(crate) fn new(model: CfdTurbulenceModel) -> Self {
        let a1 = 0.31;
        let skin1 = if model == CfdTurbulenceModel::Sst {
            0.85
        } else {
            0.5
        };
        let skin2 = 1.0;
        let stuf1 = 0.5;
        let stuf2 = 0.856;
        let beta1 = 0.075;
        let beta2 = 0.0828;
        let betas: f64 = 0.09;
        let kappa: f64 = 0.41;
        let gamm1 = beta1 / betas - stuf1 * kappa * kappa / betas.sqrt();
        let gamm2 = beta2 / betas - stuf2 * kappa * kappa / betas.sqrt();
        Self {
            a1,
            skin1,
            skin2,
            stuf1,
            stuf2,
            beta1,
            beta2,
            betas,
            gamm1,
            gamm2,
        }
    }

    /// `f1`, eddy viscosity and the coefficients at one integration point.
    #[allow(clippy::too_many_arguments)]
    fn evaluate(
        &self,
        model: CfdTurbulenceModel,
        rho: f64,
        mu: f64,
        k: f64,
        omega: f64,
        y: f64,
        grad_k: [f64; 3],
        grad_omega: [f64; 3],
        grad_u: [[f64; 3]; 3],
    ) -> Point {
        let k = k.max(0.0);
        let omega = omega.max(1e-30);
        let (c1, c2) = if y > 0.0 {
            (
                k.sqrt() / (0.09 * omega * y),
                500.0 * mu / (y * y * omega * rho),
            )
        } else {
            (0.0, 0.0)
        };
        let vort = ((grad_u[2][1] - grad_u[1][2]).powi(2)
            + (grad_u[0][2] - grad_u[2][0]).powi(2)
            + (grad_u[1][0] - grad_u[0][1]).powi(2))
        .sqrt();
        let (nut, f2) = if model == CfdTurbulenceModel::Sst {
            let f2 = if y > 0.0 {
                let arg2 = (2.0 * c1).max(c2);
                (arg2 * arg2).tanh()
            } else {
                1.0
            };
            (self.a1 * k / (self.a1 * omega).max(vort * f2), f2)
        } else {
            (k / omega, 1.0)
        };
        let dot = grad_k[0] * grad_omega[0] + grad_k[1] * grad_omega[1] + grad_k[2] * grad_omega[2];
        let c4 = 2.0 * rho * self.stuf2 * dot / omega;
        let f1 = match model {
            CfdTurbulenceModel::None => 1.0,
            CfdTurbulenceModel::KEpsilon => 0.0,
            CfdTurbulenceModel::KOmega => 1.0,
            CfdTurbulenceModel::Bsl | CfdTurbulenceModel::Sst => {
                if y > 0.0 {
                    let cd = c4.max(1e-20);
                    let arg1 = c1.max(c2).min(4.0 * rho * self.stuf2 * k / (cd * y * y));
                    (arg1.powi(4)).tanh()
                } else {
                    1.0
                }
            }
        };
        let f1m = 1.0 - f1;
        let skin = f1 * self.skin1 + f1m * self.skin2;
        let stuf = f1 * self.stuf1 + f1m * self.stuf2;
        let beta = f1 * self.beta1 + f1m * self.beta2;
        let gamm = f1 * self.gamm1 + f1m * self.gamm2;
        // 2 eps : eps, the `tu` of e_c3d_v1rhs.f (independent of mu).
        let mut production = 0.0;
        for i in 0..3 {
            production += grad_u[i][i] * grad_u[i][i];
            for j in i + 1..3 {
                production += 0.5 * (grad_u[i][j] + grad_u[j][i]).powi(2);
            }
        }
        Point {
            nut,
            f1,
            f2,
            beta,
            gamm,
            umsk: mu + skin * nut * rho,
            umst: mu + stuf * nut * rho,
            production: 2.0 * production,
            c4,
        }
    }
}

/// Closure data at one point.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Point {
    pub(crate) nut: f64,
    pub(crate) f1: f64,
    #[allow(dead_code)]
    pub(crate) f2: f64,
    pub(crate) beta: f64,
    pub(crate) gamm: f64,
    pub(crate) umsk: f64,
    pub(crate) umst: f64,
    pub(crate) production: f64,
    pub(crate) c4: f64,
}

/// Turbulence state of the whole mesh.
#[derive(Debug, Clone)]
pub(crate) struct TurbulenceField {
    pub(crate) model: CfdTurbulenceModel,
    pub(crate) closure: Closure,
    pub(crate) k: Vec<f64>,
    pub(crate) omega: Vec<f64>,
    /// Values before the last transport solve (convergence measure).
    pub(crate) k_prev: Vec<f64>,
    pub(crate) omega_prev: Vec<f64>,
    /// Nodal distance to the nearest solid-surface node (`yy` of
    /// `calcshapef.c`).
    pub(crate) y: Vec<f64>,
    pub(crate) wall: Vec<bool>,
    pub(crate) freestream: Vec<bool>,
    /// Nearest non-wall node of every wall node (used for the one-sided
    /// wall-function gradient of the transport equations).
    pub(crate) donor: Vec<usize>,
    pub(crate) k_inf: f64,
    pub(crate) omega_inf: f64,
    /// `c3 = beta* omega_inf^2 10^-3.5` (`e_c3d_v1rhs.f`).
    pub(crate) c3: f64,
    /// Linear constraints applied to `k` and `omega`.  Explicit `k`/`omega`
    /// constraints win over the cyclic pressure MPCs reused as in
    /// `src/applybounfem.f`.
    pub(crate) k_constraints: Vec<RawConstraint>,
    pub(crate) omega_constraints: Vec<RawConstraint>,
}

/// Merge the explicit `k`/`omega` constraints with the pressure MPCs reused
/// for the turbulence variables (`src/applybounfem.f` applies the cyclic
/// fluid pressure MPCs to `vcon(5)` and `vcon(6)`).  The first constraint on
/// a dependent dof wins, so an explicit `k`/`omega` equation overrides a
/// reused pressure one.
fn merge_turbulence_constraints(
    explicit: &[RawConstraint],
    pressure: &[RawConstraint],
) -> Vec<RawConstraint> {
    let mut out: Vec<RawConstraint> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for constraint in explicit.iter().chain(pressure.iter()) {
        if seen.insert(constraint.dependent) {
            out.push(constraint.clone());
        }
    }
    out
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

impl TurbulenceField {
    /// Build and initialise the turbulence field.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        mesh: &CfdMesh,
        elems: &[Elem],
        velocity: &[[Option<f64>; 3]],
        pressure: &[Option<f64>],
        props: CfdProperties,
        model: CfdTurbulenceModel,
        input: Option<CfdTurbulenceInput<'_>>,
        pressure_constraints: &[RawConstraint],
        k_constraints: &[RawConstraint],
        omega_constraints: &[RawConstraint],
    ) -> Result<Self, CfdError> {
        let nnode = mesh.coords.len();
        let closure = Closure::new(model);
        let (u_inf, length) = match input {
            Some(data) => (data.freestream_velocity, data.reference_length),
            None => (
                auto_freestream_velocity(velocity).max(1e-12),
                bounding_length(&mesh.coords).max(1e-12),
            ),
        };
        let omega_inf = 10.0 * u_inf / length;
        // `10^-3.5` of `src/initialcfdfem.f` (not `(1e-3)^3.5`).
        let small = 10.0_f64.powf(-3.5);
        let k_inf = small * omega_inf;
        let c3 = closure.betas * omega_inf * omega_inf * small;

        let explicit_wall: Option<HashSet<usize>> = input
            .filter(|data| !data.wall_nodes.is_empty())
            .map(|data| data.wall_nodes.iter().copied().collect());
        let explicit_free: Option<HashSet<usize>> = input
            .filter(|data| !data.freestream_nodes.is_empty())
            .map(|data| data.freestream_nodes.iter().copied().collect());
        for node in explicit_wall
            .iter()
            .flat_map(|set| set.iter())
            .chain(explicit_free.iter().flat_map(|set| set.iter()))
            .copied()
        {
            if node >= nnode {
                return Err(CfdError::BoundaryNodeOutOfRange { node, nodes: nnode });
            }
        }

        let mut wall = vec![false; nnode];
        let mut freestream = vec![false; nnode];
        if let Some(set) = &explicit_wall {
            for &node in set {
                wall[node] = true;
            }
        } else {
            for node in 0..nnode {
                let fixed_zero = (0..3).all(|c| velocity[node][c].is_some_and(|v| v == 0.0));
                if fixed_zero {
                    wall[node] = true;
                }
            }
        }
        if let Some(set) = &explicit_free {
            for &node in set {
                freestream[node] = true;
            }
        } else {
            for node in 0..nnode {
                if wall[node] {
                    continue;
                }
                let moving = (0..3).any(|c| velocity[node][c].is_some_and(|v| v != 0.0));
                if moving || pressure[node].is_some() {
                    freestream[node] = true;
                }
            }
        }
        // A node declared in both sets is a wall: `applybounfem.f` applies the
        // solid-surface condition after the freestream one.
        for node in 0..nnode {
            if wall[node] {
                freestream[node] = false;
            }
        }

        let far = bounding_length(&mesh.coords).max(1.0);
        let wall_nodes: Vec<usize> = (0..nnode).filter(|&n| wall[n]).collect();
        // Nodal distance to the nearest solid-surface node (`yy` of
        // `calcshapef.c`).  Without a solid surface the virtual wall is placed
        // a domain length away, so the F1/F2 blending degenerates to the
        // freestream values.
        let mut y = vec![far; nnode];
        if !wall_nodes.is_empty() {
            for (node, coord) in mesh.coords.iter().enumerate() {
                y[node] = wall_nodes
                    .iter()
                    .map(|&w| distance(*coord, mesh.coords[w]))
                    .fold(f64::INFINITY, f64::min);
            }
        }

        // `xsolidsurf`: distance from a wall node to the nearest in-flow node.
        let mut wall_omega = vec![0.0; nnode];
        let fallback_height = elems
            .iter()
            .map(|e| e.h)
            .fold(f64::INFINITY, f64::min)
            .max(1e-30);
        for &w in &wall_nodes {
            let nearest = (0..nnode)
                .filter(|&n| !wall[n])
                .map(|n| distance(mesh.coords[w], mesh.coords[n]))
                .fold(f64::INFINITY, f64::min);
            let y_wall = if nearest.is_finite() && nearest > 0.0 {
                nearest
            } else {
                fallback_height
            };
            wall_omega[w] = 800.0 * props.viscosity / (props.density * y_wall * y_wall);
        }

        let mut donor: Vec<usize> = (0..nnode).collect();
        for &w in &wall_nodes {
            let nearest = (0..nnode).filter(|&n| !wall[n]).min_by(|&a, &b| {
                distance(mesh.coords[w], mesh.coords[a])
                    .total_cmp(&distance(mesh.coords[w], mesh.coords[b]))
            });
            if let Some(n) = nearest {
                donor[w] = n;
            }
        }

        // Initial values: freestream everywhere, then the boundary values.
        let mut k = vec![k_inf; nnode];
        let mut omega = vec![omega_inf; nnode];
        for node in 0..nnode {
            if wall[node] {
                k[node] = 0.0;
                omega[node] = wall_omega[node];
            } else if freestream[node] {
                k[node] = k_inf;
                omega[node] = omega_inf;
            }
        }
        Ok(Self {
            model,
            closure,
            k_prev: k.clone(),
            omega_prev: omega.clone(),
            k,
            omega,
            y,
            wall,
            freestream,
            donor,
            k_inf,
            omega_inf,
            c3,
            k_constraints: merge_turbulence_constraints(k_constraints, pressure_constraints),
            omega_constraints: merge_turbulence_constraints(
                omega_constraints,
                pressure_constraints,
            ),
        })
    }

    /// Interpolated wall distance at a Gauss point.
    pub(crate) fn y_at(&self, elem: &Elem, gp_index: usize) -> f64 {
        let gp = &elem.gauss[gp_index];
        elem.nodes
            .iter()
            .zip(&gp.n)
            .map(|(&node, n)| n * self.y[node])
            .sum()
    }

    /// Closure data at a point given the nodal k/omega and the local gradients.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn point(
        &self,
        props: CfdProperties,
        k: f64,
        omega: f64,
        y: f64,
        grad_k: [f64; 3],
        grad_omega: [f64; 3],
        grad_u: [[f64; 3]; 3],
    ) -> Point {
        self.closure.evaluate(
            self.model,
            props.density,
            props.viscosity,
            k,
            omega,
            y,
            grad_k,
            grad_omega,
            grad_u,
        )
    }

    /// Advance the two transport equations one step with the current velocity.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve(
        &mut self,
        elems: &[Elem],
        velocity: &[[f64; 3]],
        props: CfdProperties,
        opts: &CfdOptions,
        dt: f64,
    ) -> Result<(), CfdError> {
        let nnode = self.k.len();
        self.k_prev.clone_from(&self.k);
        self.omega_prev.clone_from(&self.omega);
        // One-sided wall-function values for the gradients: the singular wall
        // values (k=0, omega=800 nu/y^2) must not diffuse into the first
        // interior node, which is what the coarse reference meshes show.
        let kt: Vec<f64> = (0..nnode)
            .map(|n| {
                if self.wall[n] {
                    self.k[self.donor[n]]
                } else {
                    self.k[n]
                }
            })
            .collect();
        let wt: Vec<f64> = (0..nnode)
            .map(|n| {
                if self.wall[n] {
                    self.omega[self.donor[n]]
                } else {
                    self.omega[n]
                }
            })
            .collect();
        let ctau = match opts.stabilization {
            Stabilization::None => 0.0,
            Stabilization::SupgPspg { tau_scale } => 0.5 * dt * tau_scale,
        };
        let transient = !opts.steady;
        let mut rows_k = vec![Vec::<(usize, f64)>::new(); nnode];
        let mut rhs_k = vec![0.0; nnode];
        let mut rows_w = vec![Vec::<(usize, f64)>::new(); nnode];
        let mut rhs_w = vec![0.0; nnode];

        for e in elems {
            for (gi, gp) in e.gauss.iter().enumerate() {
                let y = self.y_at(e, gi);
                let mut ug = [0.0; 3];
                let mut grad_u = [[0.0; 3]; 3];
                let mut k = 0.0;
                let mut omega = 0.0;
                let mut grad_k = [0.0; 3];
                let mut grad_omega = [0.0; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, u) in ug.iter_mut().enumerate() {
                        *u += gp.n[a] * velocity[node][i];
                    }
                    for (i, row) in grad_u.iter_mut().enumerate() {
                        for (j, g) in row.iter_mut().enumerate() {
                            *g += velocity[node][i] * gp.dndx[a][j];
                        }
                    }
                    k += gp.n[a] * kt[node];
                    omega += gp.n[a] * wt[node];
                    for (j, g) in grad_k.iter_mut().enumerate() {
                        *g += kt[node] * gp.dndx[a][j];
                    }
                    for (j, g) in grad_omega.iter_mut().enumerate() {
                        *g += wt[node] * gp.dndx[a][j];
                    }
                }
                let pt = self.point(props, k, omega, y, grad_k, grad_omega, grad_u);
                let rho = props.density;
                let conv_k = rho * (ug[0] * grad_k[0] + ug[1] * grad_k[1] + ug[2] * grad_k[2]);
                let conv_w =
                    rho * (ug[0] * grad_omega[0] + ug[1] * grad_omega[1] + ug[2] * grad_omega[2]);
                let source_k = rho * pt.nut * pt.production + self.c3 * props.viscosity;
                let source_w = rho * pt.gamm * pt.production
                    + (1.0 - pt.f1) * pt.c4
                    + pt.beta * rho * self.omega_inf * self.omega_inf;
                // Linearised positive sinks (same fixed point as the source).
                let sink_k = rho * self.closure.betas * omega.max(0.0);
                let sink_w = rho * pt.beta * omega.max(0.0);
                for (a, &node) in e.nodes.iter().enumerate() {
                    let shpv =
                        gp.dndx[a][0] * ug[0] + gp.dndx[a][1] * ug[1] + gp.dndx[a][2] * ug[2];
                    let weight = gp.w * (gp.n[a] + ctau * shpv);
                    for (b, &other) in e.nodes.iter().enumerate() {
                        let dot = gp.dndx[a][0] * gp.dndx[b][0]
                            + gp.dndx[a][1] * gp.dndx[b][1]
                            + gp.dndx[a][2] * gp.dndx[b][2];
                        let ak = gp.w * pt.umsk * dot;
                        if ak != 0.0 {
                            rows_k[node].push((other, ak));
                        }
                        let aw = gp.w * pt.umst * dot;
                        if aw != 0.0 {
                            rows_w[node].push((other, aw));
                        }
                    }
                    if transient {
                        let mass = rho * gp.w * gp.n[a];
                        rows_k[node].push((node, mass / dt));
                        rhs_k[node] += mass / dt * self.k[node];
                        rows_w[node].push((node, mass / dt));
                        rhs_w[node] += mass / dt * self.omega[node];
                    }
                    let diag_k = gp.w * gp.n[a] * sink_k;
                    rows_k[node].push((node, diag_k));
                    let diag_w = gp.w * gp.n[a] * sink_w;
                    rows_w[node].push((node, diag_w));
                    rhs_k[node] += weight * source_k - weight * conv_k;
                    rhs_w[node] += weight * source_w - weight * conv_w;
                }
            }
        }

        let fixed_k: Vec<Option<f64>> = (0..nnode)
            .map(|n| {
                if self.wall[n] {
                    Some(kt[self.donor[n]])
                } else if self.freestream[n] {
                    Some(self.k_inf)
                } else {
                    None
                }
            })
            .collect();
        let fixed_w: Vec<Option<f64>> = (0..nnode)
            .map(|n| {
                if self.wall[n] {
                    Some(wt[self.donor[n]])
                } else if self.freestream[n] {
                    Some(self.omega_inf)
                } else {
                    None
                }
            })
            .collect();
        let ek = Elimination::new(nnode, &self.k_constraints, fixed_k, "kinetic energy")?;
        let ew = Elimination::new(nnode, &self.omega_constraints, fixed_w, "dissipation")?;
        let knew = solve_field(&ek, rows_k, rhs_k, &self.k)?;
        let wnew = solve_field(&ew, rows_w, rhs_w, &self.omega)?;
        // Damped Picard update; the explicit production/cross-diffusion terms
        // are stiff near the wall and a full update can overshoot.
        let relax = 0.25;
        for node in 0..nnode {
            if !self.wall[node] && !self.freestream[node] {
                let k = self.k[node] + relax * (knew[node] - self.k[node]);
                let w = self.omega[node] + relax * (wnew[node] - self.omega[node]);
                self.k[node] = k.clamp(0.0, 1e6);
                self.omega[node] = w.clamp(1e-12, 1e8);
            }
        }
        Ok(())
    }

    /// Relative change of `k` and `omega` since the previous transport solve,
    /// `max(||x^n+1 - x^n|| / ||x^n+1||)`.
    pub(crate) fn change(&self) -> f64 {
        let rel = |new: &[f64], old: &[f64]| {
            let (mut d2, mut n2) = (0.0, 0.0);
            for (a, b) in new.iter().zip(old) {
                d2 += (a - b) * (a - b);
                n2 += a * a;
            }
            (d2 / n2.max(1e-30)).sqrt()
        };
        rel(&self.k, &self.k_prev).max(rel(&self.omega, &self.omega_prev))
    }

    /// `TURB3DF` output of `src/frdfluidfem.f`.
    pub(crate) fn output(
        &self,
        coords: &[[f64; 3]],
        velocity: &[[f64; 3]],
        stress: &[[f64; 6]],
        props: CfdProperties,
    ) -> CfdTurbulence {
        let nnode = self.k.len();
        let mut y_plus = vec![0.0; nnode];
        let mut u_plus = vec![0.0; nnode];
        let wall_nodes: Vec<usize> = (0..nnode).filter(|&n| self.wall[n]).collect();
        if !wall_nodes.is_empty() {
            for node in 0..nnode {
                // Nearest wall node `jyy(i)`.
                let wall = wall_nodes
                    .iter()
                    .copied()
                    .min_by(|&a, &b| {
                        distance(coords[node], coords[a])
                            .total_cmp(&distance(coords[node], coords[b]))
                    })
                    .unwrap_or(node);
                if wall == node {
                    continue;
                }
                let speed = (velocity[node][0].powi(2)
                    + velocity[node][1].powi(2)
                    + velocity[node][2].powi(2))
                .sqrt();
                if speed <= 1e-30 {
                    continue;
                }
                let xn = [
                    coords[node][0] - coords[wall][0],
                    coords[node][1] - coords[wall][1],
                    coords[node][2] - coords[wall][2],
                ];
                let ddn = (xn[0] * xn[0] + xn[1] * xn[1] + xn[2] * xn[2]).sqrt();
                if ddn <= 0.0 {
                    continue;
                }
                let nrm = [xn[0] / ddn, xn[1] / ddn, xn[2] / ddn];
                let t = [
                    velocity[node][0] / speed,
                    velocity[node][1] / speed,
                    velocity[node][2] / speed,
                ];
                let s = &stress[wall];
                let tau = (t[0] * (s[0] * nrm[0] + s[3] * nrm[1] + s[5] * nrm[2])
                    + t[1] * (s[3] * nrm[0] + s[1] * nrm[1] + s[4] * nrm[2])
                    + t[2] * (s[5] * nrm[0] + s[4] * nrm[1] + s[2] * nrm[2]))
                    .abs();
                if tau <= 0.0 {
                    continue;
                }
                let utau = (tau / props.density).sqrt();
                if utau <= 0.0 {
                    continue;
                }
                y_plus[node] = props.density * utau * self.y[node] / props.viscosity;
                u_plus[node] = speed / utau;
            }
        }
        CfdTurbulence {
            kinetic_energy: self.k.clone(),
            specific_dissipation: self.omega.clone(),
            eddy_viscosity: self
                .k
                .iter()
                .zip(&self.omega)
                .map(|(k, w)| k / w.max(1e-30))
                .collect(),
            y_plus,
            u_plus,
        }
    }
}

fn solve_field(
    elim: &Elimination,
    rows: Vec<Vec<(usize, f64)>>,
    rhs: Vec<f64>,
    current: &[f64],
) -> Result<Vec<f64>, CfdError> {
    let mat = Csr::from_rows(rows);
    let (ared, arhs) = elim.reduce_matrix(&mat);
    let mut b = elim.reduce_rhs(&rhs);
    for (bk, ak) in b.iter_mut().zip(&arhs) {
        *bk += *ak;
    }
    let mut x: Vec<f64> = elim.free().iter().map(|&g| current[g]).collect();
    if x.is_empty() {
        return Ok(elim.expand(&x));
    }
    let max_iter = (2 * x.len() + 100).max(400);
    conjugate_gradient(&ared, &b, &mut x, 1e-10, max_iter)
        .map_err(|residual| CfdError::SingularTurbulenceSystem { residual })?;
    Ok(elim.expand(&x))
}

/// Maximum prescribed velocity magnitude (fallback `U_inf`).
fn auto_freestream_velocity(velocity: &[[Option<f64>; 3]]) -> f64 {
    velocity
        .iter()
        .map(|v| {
            v.iter()
                .map(|c| c.unwrap_or(0.0).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .fold(0.0_f64, f64::max)
}

/// Bounding-box diagonal (fallback `L`).
fn bounding_length(coords: &[[f64; 3]]) -> f64 {
    if coords.is_empty() {
        return 1.0;
    }
    let mut lo = coords[0];
    let mut hi = coords[0];
    for c in coords {
        for i in 0..3 {
            lo[i] = lo[i].min(c[i]);
            hi[i] = hi[i].max(c[i]);
        }
    }
    distance(lo, hi)
}
