//! Assembly of the electromagnetic element and global matrices.
//!
//! # Weak form
//!
//! Everything here reproduces `../src/e_c3d_em.f` and Section
//! "Electromagnetism" of `../doc/CalculiX.tex`. With the magnetic vector
//! potential `A` (`B = curl A`), the electric scalar potential `v`
//! (`V = dv/dt`, `E = -dA/dt - d(grad v)/dt`) and the Coulomb gauge
//! `div A = 0` enforced through the regularisation
//! `-grad(1/mu div A)`, the equations of the conducting domain (CalculiX
//! "domain 2") read
//!
//! ```text
//! curl(1/mu curl A) - grad(1/mu div A) + sigma dA/dt + sigma grad V = 0
//! div[ sigma (dA/dt + grad V) ] = 0
//! ```
//!
//! (Eqs. `meq4`, `meq6` of `doc/CalculiX.tex`). The element matrices are
//! (`phi_i` = shape function of local node `i`, `K, M` in `{1,2,3}`):
//!
//! ```text
//! K_AA(iK,jM) = int 1/mu [ phi_i,L phi_j,L delta_KM
//!                          - phi_i,M phi_j,K + phi_i,K phi_j,M ] dV
//! M_AA(iK,jM) = int sigma phi_i phi_j delta_KM dV
//! M_Av(iK,j)  = int sigma phi_i phi_j,K dV
//! M_vA(i,jK)  = int sigma phi_i,K phi_j dV
//! M_vv(i,j)   = int sigma phi_i,K phi_j,K dV
//! f_A(iK)     = int phi_i J_K dV            (impressed current density)
//! ```
//!
//! Note the `+phi_i,K phi_j,M` term: it is the regularisation
//! `+grad(div A)` of `meq4`, i.e. `K_AA` is the weak form of the *vector
//! Laplacian* `-1/mu laplace(A)` rather than of the bare curl-curl operator.
//! That is exactly what `e_c3d_em.f` assembles (`diag*d(k,m) -
//! shp(m,ii)*shp(k,jj) + shp(k,ii)*shp(m,jj)`) and it makes the system
//! positive definite (up to the constant-`A` null mode, removed by the
//! boundary conditions), which the Coulomb gauge alone would not.
//!
//! The right-hand side `f_A` is the volume current source. CalculiX never
//! assembles a volume current for the field problem: the coil current is
//! applied either through the magnetic scalar potential of the air domain
//! (`Biot-Savart`, `../src/biosav.c`) or, for the A domain, through the
//! surface term `F_A` of `e_c3d_em.f`. Since this crate has no phi domain and
//! no shell coils, the same driving term is supplied directly as an impressed
//! current density, which is the volume counterpart of those two terms.

use crate::EmProperties;
use crate::complex::Complex;
use crate::error::EmError;
use crate::linalg::{Skyline, rcm};
use crate::mesh::{EmMesh, rule, solid_shape};

/// An impressed (source) current density in one element.
///
/// The density is constant over the element, like a `*DLOAD` body load. It is
/// added to the right-hand side as `f_A(iK) = int phi_i J_K dV`, i.e. it is
/// the `J` of `curl(1/mu curl A) + sigma dA/dt = J`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EmCurrentSource {
    /// Zero-based element index.
    pub element: usize,
    /// Current density `[J_x, J_y, J_z]` in A/m^2.
    pub density: [f64; 3],
}

/// Index layout of the assembled system.
#[derive(Debug, Clone)]
pub(crate) struct DofLayout {
    /// Number of dofs per node (3 or 4).
    pub(crate) per_node: usize,
    /// `perm[new] = old` global dof (natural ordering).
    pub(crate) perm: Vec<usize>,
    /// `rank[old] = new`.
    pub(crate) rank: Vec<usize>,
    /// Lower skyline profile in the permuted numbering.
    pub(crate) lo: Vec<usize>,
}

impl DofLayout {
    /// Builds the reordered dof layout of a (validated) mesh.
    pub(crate) fn new(mesh: &EmMesh, per_node: usize) -> Self {
        let nn = mesh.n_nodes();
        let mut adj: Vec<Vec<usize>> = (0..nn).map(|i| vec![i]).collect();
        for conn in &mesh.connectivity {
            for &a in conn {
                for &b in conn {
                    adj[a].push(b);
                }
            }
        }
        for list in adj.iter_mut() {
            list.sort_unstable();
            list.dedup();
        }
        let node_order = rcm(nn, &adj);
        let mut perm = Vec::with_capacity(nn * per_node);
        let mut rank = vec![0usize; nn * per_node];
        for &old_node in node_order.iter() {
            for c in 0..per_node {
                let old = old_node * per_node + c;
                rank[old] = perm.len();
                perm.push(old);
            }
        }
        // Skyline profile: for every element all dofs are coupled, so each
        // row must reach down to the smallest dof index of any element it
        // belongs to.
        let mut lo: Vec<usize> = (0..perm.len()).collect();
        for conn in &mesh.connectivity {
            let mut dofs: Vec<usize> = Vec::with_capacity(conn.len() * per_node);
            for &n in conn {
                for c in 0..per_node {
                    dofs.push(rank[n * per_node + c]);
                }
            }
            let min = *dofs.iter().min().expect("non-empty element");
            for &d in &dofs {
                if min < lo[d] {
                    lo[d] = min;
                }
            }
        }
        Self {
            per_node,
            perm,
            rank,
            lo,
        }
    }

    /// Number of equations.
    pub(crate) fn n(&self) -> usize {
        self.perm.len()
    }
}

/// The assembled (unconstrained) electromagnetic system.
///
/// `K + i omega M` for the harmonic case, `K + M/dt` for a transient step and
/// `K` for magnetostatics; see [`crate::assemble_system`]. The matrix is
/// complex symmetric and stored as a skyline.
#[derive(Debug, Clone)]
pub struct EmSystem {
    pub(crate) layout: DofLayout,
    pub(crate) matrix: Skyline,
    pub(crate) rhs: Vec<Complex>,
}

impl EmSystem {
    /// Number of equations (unknowns) of the system.
    pub fn n_dofs(&self) -> usize {
        self.matrix.n()
    }

    /// Number of dofs per node of the discretisation (3 or 4).
    pub fn dofs_per_node(&self) -> usize {
        self.layout.per_node
    }

    /// Number of stored (nonzero) entries of the skyline matrix.
    pub fn nnz(&self) -> usize {
        self.matrix.nnz()
    }

    /// Entry `(i, j)` of the system matrix, in equation numbering.
    pub fn get(&self, i: usize, j: usize) -> Complex {
        self.matrix.get(i, j)
    }

    /// Right-hand side in equation numbering.
    pub fn rhs(&self) -> &[Complex] {
        &self.rhs
    }

    /// Permutation between equation numbering and the natural dof numbering:
    /// `permutation()[equation] = node * dofs_per_node + component`.
    pub fn permutation(&self) -> &[usize] {
        &self.layout.perm
    }
}

/// Element contribution: `(K, M, f)` in local node-major / dof-minor order.
pub(crate) type ElementMatrices = (Vec<Complex>, Vec<Complex>, Vec<Complex>);

/// Builds the local `K`, `M` and `f` of one element.
///
/// `local` ordering is `index = node * per_node + component`, components
/// `0..3` = `A`, component 3 = `v` (only when `per_node == 4`).
pub(crate) fn element_matrices(
    element: usize,
    etype: &ccx_model::ElementType,
    coords: &[[f64; 3]],
    properties: &EmProperties,
    source: Option<[f64; 3]>,
    per_node: usize,
) -> Result<ElementMatrices, EmError> {
    let Some(kind) = solid_shape(etype) else {
        return Err(EmError::UnsupportedElement {
            element,
            etype: etype.clone(),
        });
    };
    let nd = coords.len() * per_node;
    let mut k_loc = vec![Complex::ZERO; nd * nd];
    let mut m_loc = vec![Complex::ZERO; nd * nd];
    let mut f_loc = vec![Complex::ZERO; nd];
    let sigma = if per_node == 4 {
        properties.conductivity
    } else {
        0.0
    };
    let inv_mu = 1.0 / properties.permeability;
    for q in rule(etype) {
        let (sv, dndx, det) = crate::mesh::shape_at(element, kind, coords, q.point)?;
        let w = det * q.weight;
        let n = sv.n.len();
        for i in 0..n {
            for j in 0..n {
                let dot =
                    dndx[i][0] * dndx[j][0] + dndx[i][1] * dndx[j][1] + dndx[i][2] * dndx[j][2];
                let k_aa = w * inv_mu;
                for a in 0..3 {
                    for b in 0..3 {
                        let delta = if a == b { 1.0 } else { 0.0 };
                        let value = delta * dot - dndx[i][b] * dndx[j][a] + dndx[i][a] * dndx[j][b];
                        k_loc[(i * per_node + a) * nd + (j * per_node + b)] +=
                            Complex::from_real(k_aa * value);
                    }
                }
                if sigma != 0.0 {
                    let w_sigma = w * sigma;
                    let nn = w_sigma * sv.n[i] * sv.n[j];
                    for a in 0..3 {
                        let idx = (i * per_node + a) * nd + (j * per_node + a);
                        m_loc[idx] += Complex::from_real(nn);
                    }
                    if per_node == 4 {
                        for a in 0..3 {
                            let av = (i * per_node + a) * nd + (j * per_node + 3);
                            m_loc[av] += Complex::from_real(w_sigma * sv.n[i] * dndx[j][a]);
                            let va = (i * per_node + 3) * nd + (j * per_node + a);
                            m_loc[va] += Complex::from_real(w_sigma * dndx[i][a] * sv.n[j]);
                        }
                        let vv = (i * per_node + 3) * nd + (j * per_node + 3);
                        m_loc[vv] += Complex::from_real(w_sigma * dot);
                    }
                }
            }
            if let Some(j) = source {
                for a in 0..3 {
                    f_loc[i * per_node + a] += Complex::from_real(w * sv.n[i] * j[a]);
                }
            }
        }
    }
    Ok((k_loc, m_loc, f_loc))
}

/// Assembles `K`, `M` and the source vector of the whole mesh.
pub(crate) fn assemble_raw(
    mesh: &EmMesh,
    properties: &EmProperties,
    sources: &[EmCurrentSource],
    layout: &DofLayout,
) -> Result<(Skyline, Skyline, Vec<Complex>), EmError> {
    let per_node = layout.per_node;
    let n = layout.n();
    let mut k = Skyline::with_profile(layout.lo.clone());
    let mut m = Skyline::with_profile(layout.lo.clone());
    let mut f = vec![Complex::ZERO; n];
    let mut per_element_source: Vec<Option<[f64; 3]>> = vec![None; mesh.n_elements()];
    for src in sources {
        if src.element >= mesh.n_elements() || !src.density.iter().all(|v| v.is_finite()) {
            return Err(EmError::BadSource {
                element: src.element,
            });
        }
        per_element_source[src.element] = Some(src.density);
    }
    for (e, etype) in mesh.etypes.iter().enumerate() {
        let conn = &mesh.connectivity[e];
        if conn.len() != solid_shape(etype).map_or(0, |s| s.nnode()) {
            return Err(EmError::NodeCount {
                element: e,
                etype: etype.clone(),
                expected: solid_shape(etype).map_or(0, |s| s.nnode()),
                got: conn.len(),
            });
        }
        let coords: Vec<[f64; 3]> = conn.iter().map(|&ni| mesh.coords[ni]).collect();
        let (k_loc, m_loc, f_loc) = element_matrices(
            e,
            etype,
            &coords,
            properties,
            per_element_source[e],
            per_node,
        )?;
        let nd = conn.len() * per_node;
        let map: Vec<usize> = conn
            .iter()
            .flat_map(|&ni| (0..per_node).map(move |c| layout.rank[ni * per_node + c]))
            .collect();
        for i in 0..nd {
            for j in 0..=i {
                let ki = k_loc[i * nd + j];
                if ki != Complex::ZERO {
                    k.add(map[i], map[j], ki);
                }
                let mi = m_loc[i * nd + j];
                if mi != Complex::ZERO {
                    m.add(map[i], map[j], mi);
                }
            }
            let fi = f_loc[i];
            if fi != Complex::ZERO {
                f[map[i]] += fi;
            }
        }
    }
    Ok((k, m, f))
}
