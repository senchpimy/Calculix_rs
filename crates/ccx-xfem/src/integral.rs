//! J-integral and interaction integral on an annular domain.
//!
//! # Formulation
//!
//! For a straight crack along the local `x1` axis the J-integral can be
//! written as the equivalent domain integral (EDI)
//!
//! ```text
//! J = integral_A [ sigma_ij du_j/dx1 - W delta_1i ] dq/dx_i dA
//! ```
//!
//! with the smooth weight `q(r)` equal to one on the inner boundary of the
//! annulus and zero on the outer boundary, and `W = 1/2 sigma_ij eps_ij`.
//! Writing `s = (r - r_in)/(r_out - r_in)`, the implementation uses the
//! `C^1` smoothstep `q = 1 - 3 s^2 + 2 s^3` (`q' = 6 s (s - 1)/(r_out - r_in)`).
//! For the interaction integral of the actual field `(sigma, eps, u)` with an
//! auxiliary near-tip field `(sigma^aux, eps^aux, u^aux)`:
//!
//! ```text
//! I = integral_A [ sigma_ij du^aux_j/dx1 + sigma^aux_ij du_j/dx1
//!                  - W^(1,2) delta_1i ] dq/dx_i dA,
//! W^(1,2) = sigma^aux_ij eps_ij
//! ```
//!
//! and, for plane stress / plane strain,
//!
//! ```text
//! K_I  = E' I^(mode I) / 2,   K_II = E' I^(mode II) / 2,
//! E'   = E (plane stress),    E' = E/(1-nu^2) (plane strain).
//! ```
//!
//! These are the standard domain-integral formulas of Rice (1968) and
//! Shih & Asaro (1988); the near-tip auxiliary field is the Williams
//! expansion used by the XFEM tip enrichment.  CalculiX itself evaluates
//! `K_I = F_I sigma_yy sqrt(pi a)` from shape factors
//! (`src/stressintensity.f`, `doc/CalculiX.tex` eq. for `K_I`); both routes
//! are documented in the crate report.  The interaction integral is used here
//! because the contract requires `K_I`/`K_II` from `J`.
//!
//! # Rotation term
//!
//! The displacement gradient is `du_j/dx1 = eps_j1 + omega_j1`.  The contract
//! supplies stress and strain only, so the rotation `omega_21 = (du_2/dx1 -
//! du_1/dx2)/2` is reconstructed from the compatibility relation
//!
//! ```text
//! domega/dx1 = deps_12/dx1 - deps_11/dx2,
//! domega/dx2 = deps_22/dx1 - deps_12/dx2,
//! ```
//!
//! by integrating along the polar bins from the outer boundary of the nodal
//! cloud inwards.  This reproduces the full `sigma_ij du_j/dx1` term (using
//! only `eps_j1` changes the mode-I J by a factor of four, so the rotation
//! term is essential).  The integration constant of `omega` drops out because
//! the annulus is closed by traction-free crack faces and `q = 0` on the outer
//! boundary.
//!
//! # Simplifications
//!
//! * The domain integral is two-dimensional.  Out-of-plane stress/strain
//!   components are ignored; plane stress and plane strain are selected by
//!   [`PlaneKind`].
//! * The annular domain and its cell grid are built from the nodal cloud.  The
//!   cloud must cover the annulus (at least one node per cell); this is the
//!   documented alternative to element connectivity, which the contract does
//!   not provide.
//! * Only one crack front (the end of the last segment) is treated.

use ccx_fem::quadrature::line as gauss_line;

use crate::error::XfemError;
use crate::geometry::{Crack, dot, sub, tip_frame};

/// Plane stress or plane strain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlaneKind {
    /// Plane stress (`sigma_zz = 0`, `E' = E`).
    Stress,
    /// Plane strain (`eps_zz = 0`, `E' = E/(1 - nu^2)`).
    Strain,
}

/// Options for the annular domain integral.
///
/// All fields are optional.  When they are `None` the routine uses
/// `outer = 0.5 min(crack length, maximum nodal radius)`,
/// `inner = outer / 4`, and a cell grid adapted to the number of nodes.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DomainOptions {
    /// Inner radius of the annulus (default: `outer / 4`).
    pub inner_radius: Option<f64>,
    /// Outer radius of the annulus (default: see above).
    pub outer_radius: Option<f64>,
    /// Number of radial cells (default: adapted).
    pub radial_bins: Option<usize>,
    /// Number of angular cells (default: adapted, forced even).
    pub angular_bins: Option<usize>,
}

struct ResolvedDomain {
    inner: f64,
    outer: f64,
    nr: usize,
    nt: usize,
    dr: f64,
}

/// Local 2-D field in the crack-front frame.
struct LocalField {
    x1: Vec<f64>,
    x2: Vec<f64>,
    s11: Vec<f64>,
    s22: Vec<f64>,
    s12: Vec<f64>,
    e11: Vec<f64>,
    e22: Vec<f64>,
    e12: Vec<f64>,
    w: Vec<f64>,
}

fn tensor_from_stress(s: &[f64; 6]) -> [[f64; 3]; 3] {
    [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]]
}

fn tensor_from_strain(e: &[f64; 6]) -> [[f64; 3]; 3] {
    [
        [e[0], 0.5 * e[3], 0.5 * e[4]],
        [0.5 * e[3], e[1], 0.5 * e[5]],
        [0.5 * e[4], 0.5 * e[5], e[2]],
    ]
}

fn quadratic(t: [f64; 3], m: &[[f64; 3]; 3], n: [f64; 3]) -> f64 {
    let mut out = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            out += t[i] * m[i][j] * n[j];
        }
    }
    out
}

fn finite6(s: &[f64; 6]) -> bool {
    s.iter().all(|v| v.is_finite())
}

fn build_local_field(
    coords: &[[f64; 3]],
    stress: &[[f64; 6]],
    strain: &[[f64; 6]],
    crack: &Crack,
) -> Result<(LocalField, crate::geometry::TipFrame), XfemError> {
    if coords.is_empty() {
        return Err(XfemError::NotEnoughNodes { needed: 12, got: 0 });
    }
    if stress.len() != coords.len() {
        return Err(XfemError::LengthMismatch {
            first: "stress",
            first_len: stress.len(),
            second: "coords",
            second_len: coords.len(),
        });
    }
    if strain.len() != coords.len() {
        return Err(XfemError::LengthMismatch {
            first: "strain",
            first_len: strain.len(),
            second: "coords",
            second_len: coords.len(),
        });
    }
    let frame = tip_frame(crack)?;
    let n = coords.len();
    let mut field = LocalField {
        x1: Vec::with_capacity(n),
        x2: Vec::with_capacity(n),
        s11: Vec::with_capacity(n),
        s22: Vec::with_capacity(n),
        s12: Vec::with_capacity(n),
        e11: Vec::with_capacity(n),
        e22: Vec::with_capacity(n),
        e12: Vec::with_capacity(n),
        w: Vec::with_capacity(n),
    };
    for index in 0..n {
        let p = coords[index];
        if !p.iter().all(|v| v.is_finite()) {
            return Err(XfemError::NonFinite {
                context: "coordinates",
            });
        }
        if !finite6(&stress[index]) {
            return Err(XfemError::NonFinite { context: "stress" });
        }
        if !finite6(&strain[index]) {
            return Err(XfemError::NonFinite { context: "strain" });
        }
        let delta = sub(p, frame.tip);
        let x1 = dot(delta, frame.tangent);
        let x2 = dot(delta, frame.normal);
        let st = tensor_from_stress(&stress[index]);
        let et = tensor_from_strain(&strain[index]);
        let s11 = quadratic(frame.tangent, &st, frame.tangent);
        let s22 = quadratic(frame.normal, &st, frame.normal);
        let s12 = quadratic(frame.tangent, &st, frame.normal);
        let e11 = quadratic(frame.tangent, &et, frame.tangent);
        let e22 = quadratic(frame.normal, &et, frame.normal);
        let e12 = quadratic(frame.tangent, &et, frame.normal);
        let w = 0.5 * (s11 * e11 + s22 * e22 + 2.0 * s12 * e12);
        field.x1.push(x1);
        field.x2.push(x2);
        field.s11.push(s11);
        field.s22.push(s22);
        field.s12.push(s12);
        field.e11.push(e11);
        field.e22.push(e22);
        field.e12.push(e12);
        field.w.push(w);
    }
    Ok((field, frame))
}

/// Nodal field in the crack-front frame derived from a stress field.
fn build_local_field_from_stress(
    coords: &[[f64; 3]],
    stress: &[[f64; 6]],
    crack: &Crack,
    young: f64,
    poisson: f64,
    plane: PlaneKind,
) -> Result<LocalField, XfemError> {
    if coords.is_empty() {
        return Err(XfemError::NotEnoughNodes { needed: 12, got: 0 });
    }
    if stress.len() != coords.len() {
        return Err(XfemError::LengthMismatch {
            first: "stress",
            first_len: stress.len(),
            second: "coords",
            second_len: coords.len(),
        });
    }
    if !young.is_finite()
        || young <= 0.0
        || !poisson.is_finite()
        || poisson <= -1.0
        || poisson >= 0.5
    {
        return Err(XfemError::InvalidElastic { young, poisson });
    }
    let frame = tip_frame(crack)?;
    // The tensor shear compliance is (1 + nu)/E for both plane stress and
    // plane strain.
    let shear = (1.0 + poisson) / young;
    let n = coords.len();
    let mut field = LocalField {
        x1: Vec::with_capacity(n),
        x2: Vec::with_capacity(n),
        s11: Vec::with_capacity(n),
        s22: Vec::with_capacity(n),
        s12: Vec::with_capacity(n),
        e11: Vec::with_capacity(n),
        e22: Vec::with_capacity(n),
        e12: Vec::with_capacity(n),
        w: Vec::with_capacity(n),
    };
    for index in 0..n {
        let p = coords[index];
        if !p.iter().all(|v| v.is_finite()) {
            return Err(XfemError::NonFinite {
                context: "coordinates",
            });
        }
        if !finite6(&stress[index]) {
            return Err(XfemError::NonFinite { context: "stress" });
        }
        let delta = sub(p, frame.tip);
        let x1 = dot(delta, frame.tangent);
        let x2 = dot(delta, frame.normal);
        let st = tensor_from_stress(&stress[index]);
        let s11 = quadratic(frame.tangent, &st, frame.tangent);
        let s22 = quadratic(frame.normal, &st, frame.normal);
        let s12 = quadratic(frame.tangent, &st, frame.normal);
        let (e11, e22, e12) = match plane {
            PlaneKind::Stress => (
                (s11 - poisson * s22) / young,
                (s22 - poisson * s11) / young,
                shear * s12,
            ),
            PlaneKind::Strain => (
                shear * ((1.0 - poisson) * s11 - poisson * s22),
                shear * ((1.0 - poisson) * s22 - poisson * s11),
                shear * s12,
            ),
        };
        let w = 0.5 * (s11 * e11 + s22 * e22 + 2.0 * s12 * e12);
        field.x1.push(x1);
        field.x2.push(x2);
        field.s11.push(s11);
        field.s22.push(s22);
        field.s12.push(s12);
        field.e11.push(e11);
        field.e22.push(e22);
        field.e12.push(e12);
        field.w.push(w);
    }
    Ok(field)
}

/// Binned polar representation of the nodal field.
struct Bins {
    nr: usize,
    nt: usize,
    dr: f64,
    dtheta: f64,
    r: Vec<f64>,
    theta: Vec<f64>,
    s11: Vec<f64>,
    s22: Vec<f64>,
    s12: Vec<f64>,
    e11: Vec<f64>,
    e22: Vec<f64>,
    e12: Vec<f64>,
    w: Vec<f64>,
    count: Vec<usize>,
}

fn fill_empty(bins: &mut Bins) -> Result<(), XfemError> {
    let nr = bins.nr;
    let nt = bins.nt;
    let mut row_has = vec![false; nr];
    for i in 0..nr {
        row_has[i] = (0..nt).any(|j| bins.count[i * nt + j] > 0);
    }
    if !row_has.iter().any(|&v| v) {
        return Err(XfemError::NotEnoughNodes { needed: nt, got: 0 });
    }
    // Fill angular gaps inside non-empty rows.
    for i in 0..nr {
        if !row_has[i] {
            continue;
        }
        let filled: Vec<usize> = (0..nt).filter(|&j| bins.count[i * nt + j] > 0).collect();
        for j in 0..nt {
            if bins.count[i * nt + j] > 0 {
                continue;
            }
            let nearest = filled
                .iter()
                .copied()
                .min_by_key(|&k| k.abs_diff(j))
                .unwrap_or(0);
            let src = i * nt + nearest;
            let dst = i * nt + j;
            bins.s11[dst] = bins.s11[src];
            bins.s22[dst] = bins.s22[src];
            bins.s12[dst] = bins.s12[src];
            bins.e11[dst] = bins.e11[src];
            bins.e22[dst] = bins.e22[src];
            bins.e12[dst] = bins.e12[src];
            bins.w[dst] = bins.w[src];
        }
    }
    // Copy the nearest non-empty row into empty rows.
    for i in 0..nr {
        if row_has[i] {
            continue;
        }
        let src_row = (0..nr)
            .filter(|&k| row_has[k])
            .min_by_key(|&k| k.abs_diff(i))
            .unwrap_or(0);
        for j in 0..nt {
            let src = src_row * nt + j;
            let dst = i * nt + j;
            bins.s11[dst] = bins.s11[src];
            bins.s22[dst] = bins.s22[src];
            bins.s12[dst] = bins.s12[src];
            bins.e11[dst] = bins.e11[src];
            bins.e22[dst] = bins.e22[src];
            bins.e12[dst] = bins.e12[src];
            bins.w[dst] = bins.w[src];
        }
    }
    Ok(())
}

fn bin_field(field: &LocalField, dom: &ResolvedDomain) -> Result<Bins, XfemError> {
    let nr = dom.nr;
    let nt = dom.nt;
    let dtheta = std::f64::consts::TAU / nt as f64;
    let cells = nr * nt;
    let mut bins = Bins {
        nr,
        nt,
        dr: dom.dr,
        dtheta,
        r: (0..nr).map(|i| (i as f64 + 0.5) * dom.dr).collect(),
        theta: (0..nt)
            .map(|j| -std::f64::consts::PI + (j as f64 + 0.5) * dtheta)
            .collect(),
        s11: vec![0.0; cells],
        s22: vec![0.0; cells],
        s12: vec![0.0; cells],
        e11: vec![0.0; cells],
        e22: vec![0.0; cells],
        e12: vec![0.0; cells],
        w: vec![0.0; cells],
        count: vec![0; cells],
    };
    for idx in 0..field.x1.len() {
        let r = field.x1[idx].hypot(field.x2[idx]);
        let theta = field.x2[idx].atan2(field.x1[idx]);
        let i = ((r / dom.dr).floor() as usize).min(nr - 1);
        let raw = ((theta + std::f64::consts::PI) / dtheta).floor();
        let j = if raw < 0.0 {
            0
        } else {
            (raw as usize).min(nt - 1)
        };
        let k = i * nt + j;
        bins.s11[k] += field.s11[idx];
        bins.s22[k] += field.s22[idx];
        bins.s12[k] += field.s12[idx];
        bins.e11[k] += field.e11[idx];
        bins.e22[k] += field.e22[idx];
        bins.e12[k] += field.e12[idx];
        bins.w[k] += field.w[idx];
        bins.count[k] += 1;
    }
    for k in 0..cells {
        let c = bins.count[k];
        if c > 0 {
            let inv = 1.0 / c as f64;
            bins.s11[k] *= inv;
            bins.s22[k] *= inv;
            bins.s12[k] *= inv;
            bins.e11[k] *= inv;
            bins.e22[k] *= inv;
            bins.e12[k] *= inv;
            bins.w[k] *= inv;
        }
    }
    fill_empty(&mut bins)?;
    Ok(bins)
}

fn radial_derivative(v: &[f64], bins: &Bins) -> Vec<f64> {
    let nr = bins.nr;
    let nt = bins.nt;
    let dr = bins.dr;
    let mut out = vec![0.0; nr * nt];
    if nr < 2 {
        return out;
    }
    for i in 0..nr {
        for j in 0..nt {
            let k = i * nt + j;
            out[k] = if i == 0 {
                (v[(i + 1) * nt + j] - v[k]) / dr
            } else if i == nr - 1 {
                (v[k] - v[(i - 1) * nt + j]) / dr
            } else {
                (v[(i + 1) * nt + j] - v[(i - 1) * nt + j]) / (2.0 * dr)
            };
        }
    }
    out
}

fn angular_derivative(v: &[f64], bins: &Bins) -> Vec<f64> {
    let nr = bins.nr;
    let nt = bins.nt;
    let dtheta = bins.dtheta;
    let h = nt / 2;
    let mut out = vec![0.0; nr * nt];
    for i in 0..nr {
        for j in 0..nt {
            let k = i * nt + j;
            out[k] = if j > h && j + 1 < nt {
                (v[k + 1] - v[k - 1]) / (2.0 * dtheta)
            } else if j == h {
                (v[k + 1] - v[k]) / dtheta
            } else if j + 1 == nt {
                (v[k] - v[k - 1]) / dtheta
            } else if j == 0 {
                (v[k + 1] - v[k]) / dtheta
            } else if j + 1 == h {
                (v[k] - v[k - 1]) / dtheta
            } else {
                (v[k + 1] - v[k - 1]) / (2.0 * dtheta)
            };
        }
    }
    out
}

/// Reconstruct the rotation field on the polar cell grid.
fn reconstruct_omega(bins: &Bins) -> Vec<f64> {
    let nr = bins.nr;
    let nt = bins.nt;
    let h = nt / 2;
    let e11r = radial_derivative(&bins.e11, bins);
    let e22r = radial_derivative(&bins.e22, bins);
    let e12r = radial_derivative(&bins.e12, bins);
    let e11t = angular_derivative(&bins.e11, bins);
    let e22t = angular_derivative(&bins.e22, bins);
    let e12t = angular_derivative(&bins.e12, bins);
    let mut wr = vec![0.0; nr * nt];
    let mut wt = vec![0.0; nr * nt];
    for i in 0..nr {
        let inv_r = 1.0 / bins.r[i].max(1.0e-30);
        for (j, &theta) in bins.theta.iter().enumerate() {
            let k = i * nt + j;
            let c = theta.cos();
            let s = theta.sin();
            // d/dx1 = c d/dr - s/r d/dtheta ; d/dx2 = s d/dr + c/r d/dtheta
            let e11_x2 = s * e11r[k] + c * inv_r * e11t[k];
            let e22_x1 = c * e22r[k] - s * inv_r * e22t[k];
            let e12_x1 = c * e12r[k] - s * inv_r * e12t[k];
            let e12_x2 = s * e12r[k] + c * inv_r * e12t[k];
            let w1 = e12_x1 - e11_x2;
            let w2 = e22_x1 - e12_x2;
            wr[k] = w1 * c + w2 * s;
            wt[k] = -w1 * s + w2 * c;
        }
    }

    let mut omega = vec![0.0; nr * nt];
    let i0 = nr - 1;
    let r0 = bins.r[i0];
    omega[i0 * nt + h] = 0.0;
    for j in h + 1..nt {
        let a = i0 * nt + j;
        omega[a] = omega[a - 1] + 0.5 * (wt[a] + wt[a - 1]) * r0 * bins.dtheta;
    }
    if h > 0 {
        omega[i0 * nt + h - 1] = 0.0;
        for j in (1..h).rev() {
            let a = i0 * nt + j;
            omega[a - 1] = omega[a] - 0.5 * (wt[a] + wt[a - 1]) * r0 * bins.dtheta;
        }
    }
    for j in 0..nt {
        for i in (0..i0).rev() {
            let a = i * nt + j;
            omega[a] = omega[a + nt] - 0.5 * (wr[a] + wr[a + nt]) * bins.dr;
        }
    }
    omega
}

fn resolve_domain(
    field: &LocalField,
    frame: &crate::geometry::TipFrame,
    opts: &DomainOptions,
) -> Result<ResolvedDomain, XfemError> {
    if field.x1.len() < 12 {
        return Err(XfemError::NotEnoughNodes {
            needed: 12,
            got: field.x1.len(),
        });
    }
    let max_r = field
        .x1
        .iter()
        .zip(&field.x2)
        .map(|(a, b)| a.hypot(*b))
        .fold(0.0_f64, f64::max);
    if !max_r.is_finite() || max_r <= 0.0 {
        return Err(XfemError::InvalidDomain {
            inner: 0.0,
            outer: 0.0,
            available: max_r,
        });
    }
    let outer = opts.outer_radius.unwrap_or(0.5 * frame.length.min(max_r));
    let inner = opts.inner_radius.unwrap_or(0.25 * outer);
    if !inner.is_finite()
        || !outer.is_finite()
        || inner < 0.0
        || outer <= inner
        || outer > max_r * (1.0 + 1.0e-9)
    {
        return Err(XfemError::InvalidDomain {
            inner,
            outer,
            available: max_r,
        });
    }
    let n = field.x1.len();
    let mut nr = opts
        .radial_bins
        .unwrap_or_else(|| (((n as f64).sqrt() / 2.0).round() as usize).clamp(8, 48));
    nr = nr.max(4);
    let mut nt = opts
        .angular_bins
        .unwrap_or_else(|| (n / (nr * 4)).clamp(16, 144));
    nt = nt.max(8);
    if nt % 2 == 1 {
        nt += 1;
    }
    Ok(ResolvedDomain {
        inner,
        outer,
        nr,
        nt,
        dr: max_r / nr as f64,
    })
}

fn interp(v: &[f64], bins: &Bins, r: f64, j: usize) -> f64 {
    let nr = bins.nr;
    if nr < 2 {
        return v[j];
    }
    let t = r / bins.dr - 0.5;
    let i0 = t.floor();
    let i0 = if i0 < 0.0 {
        0
    } else if i0 > (nr - 2) as f64 {
        nr - 2
    } else {
        i0 as usize
    };
    let f = (t - i0 as f64).clamp(0.0, 1.0);
    let a = v[i0 * bins.nt + j];
    let b = v[(i0 + 1) * bins.nt + j];
    a + f * (b - a)
}

fn q_slope(r: f64, dom: &ResolvedDomain) -> f64 {
    let s = (r - dom.inner) / (dom.outer - dom.inner);
    if s <= 0.0 || s >= 1.0 {
        0.0
    } else {
        6.0 * s * (s - 1.0) / (dom.outer - dom.inner)
    }
}

/// Auxiliary near-tip field (`K = 1`) in the local crack frame.
struct AuxField {
    u_grad: [[f64; 2]; 2],
    sigma: [[f64; 2]; 2],
}

struct AuxMaterial {
    mu: f64,
    kappa: f64,
    young: f64,
    poisson: f64,
    plane: PlaneKind,
}

fn aux_field(mode_ii: bool, x1: f64, x2: f64, material: &AuxMaterial) -> Option<AuxField> {
    let AuxMaterial {
        mu,
        kappa,
        young,
        poisson,
        plane,
    } = *material;
    let r = x1.hypot(x2);
    if r <= 1.0e-14 || !r.is_finite() {
        return None;
    }
    let inv_r = 1.0 / r;
    let theta = x2.atan2(x1);
    let ct = theta.cos();
    let st = theta.sin();
    let (s, c) = (0.5 * theta).sin_cos();
    let rr = (r / std::f64::consts::TAU).sqrt();
    let a = 0.5 / mu;
    let drdx = rr * 0.5 * ct * inv_r;
    let drdy = rr * 0.5 * st * inv_r;
    let dcdx = 0.5 * s * st * inv_r;
    let dcdy = -0.5 * s * ct * inv_r;
    let dsdx = -0.5 * c * st * inv_r;
    let dsdy = 0.5 * c * ct * inv_r;
    let dctdx = st * st * inv_r;
    let dctdy = -st * ct * inv_r;

    let (u1, u2, u1x, u1y, u2x, u2y);
    if mode_ii {
        let p = kappa + 2.0 + ct;
        let q = kappa - 2.0 + ct;
        u1 = a * rr * s * p;
        u2 = -a * rr * c * q;
        u1x = a * (drdx * s * p + rr * dsdx * p + rr * s * dctdx);
        u1y = a * (drdy * s * p + rr * dsdy * p + rr * s * dctdy);
        u2x = -a * (drdx * c * q + rr * dcdx * q + rr * c * dctdx);
        u2y = -a * (drdy * c * q + rr * dcdy * q + rr * c * dctdy);
    } else {
        let q = kappa - ct;
        u1 = a * rr * c * q;
        u2 = a * rr * s * q;
        u1x = a * (drdx * c * q + rr * dcdx * q - rr * c * dctdx);
        u1y = a * (drdy * c * q + rr * dcdy * q - rr * c * dctdy);
        u2x = a * (drdx * s * q + rr * dsdx * q - rr * s * dctdx);
        u2y = a * (drdy * s * q + rr * dsdy * q - rr * s * dctdy);
    }
    let _ = (u1, u2);
    let e11 = u1x;
    let e22 = u2y;
    let e12 = 0.5 * (u1y + u2x);
    let (s11, s22, s12) = match plane {
        PlaneKind::Stress => {
            let fac = young / (1.0 - poisson * poisson);
            (
                fac * (e11 + poisson * e22),
                fac * (e22 + poisson * e11),
                2.0 * mu * e12,
            )
        }
        PlaneKind::Strain => {
            let lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
            let tr = e11 + e22;
            (
                lambda * tr + 2.0 * mu * e11,
                lambda * tr + 2.0 * mu * e22,
                2.0 * mu * e12,
            )
        }
    };
    Some(AuxField {
        u_grad: [[u1x, u1y], [u2x, u2y]],
        sigma: [[s11, s12], [s12, s22]],
    })
}

/// Cells of the annulus, checking that the nodal cloud covers them.
fn annulus_cells(bins: &Bins, dom: &ResolvedDomain) -> Result<Vec<(usize, usize)>, XfemError> {
    let mut cells = Vec::new();
    for i in 0..bins.nr {
        let r = bins.r[i];
        if r < dom.inner || r > dom.outer {
            continue;
        }
        for j in 0..bins.nt {
            if bins.count[i * bins.nt + j] == 0 {
                return Err(XfemError::EmptyCell {
                    radial: i,
                    angular: j,
                });
            }
            cells.push((i, j));
        }
    }
    if cells.is_empty() {
        return Err(XfemError::InvalidDomain {
            inner: dom.inner,
            outer: dom.outer,
            available: bins.r[bins.nr - 1],
        });
    }
    Ok(cells)
}

fn interpolate_all(bins: &Bins, r: f64, j: usize, omega: &[f64]) -> [f64; 8] {
    [
        interp(&bins.s11, bins, r, j),
        interp(&bins.s22, bins, r, j),
        interp(&bins.s12, bins, r, j),
        interp(&bins.e11, bins, r, j),
        interp(&bins.e22, bins, r, j),
        interp(&bins.e12, bins, r, j),
        interp(&bins.w, bins, r, j),
        interp(omega, bins, r, j),
    ]
}

fn domain_j(
    field: &LocalField,
    frame: &crate::geometry::TipFrame,
    opts: &DomainOptions,
) -> Result<f64, XfemError> {
    let dom = resolve_domain(field, frame, opts)?;
    let bins = bin_field(field, &dom)?;
    let omega = reconstruct_omega(&bins);
    let gauss = gauss_line(2);
    let cells = annulus_cells(&bins, &dom)?;
    let mut total = 0.0;
    for &(i, j) in &cells {
        let r_mid = bins.r[i];
        let theta = bins.theta[j];
        let (st, ct) = theta.sin_cos();
        for gp in &gauss {
            let r = r_mid + 0.5 * bins.dr * gp.point[0];
            let weight = 0.5 * bins.dr * gp.weight;
            let dq = q_slope(r, &dom);
            let v = interpolate_all(&bins, r, j, &omega);
            let (s11, s22, s12) = (v[0], v[1], v[2]);
            let (e11, e12) = (v[3], v[5]);
            let w = v[6];
            let om = v[7];
            let f1 = s11 * e11 + s12 * e12 - w + s12 * om;
            let f2 = s12 * e11 + s22 * e12 + s22 * om;
            total += (f1 * dq * ct + f2 * dq * st) * r * weight * bins.dtheta;
        }
    }
    Ok(total)
}

fn domain_interaction(
    field: &LocalField,
    frame: &crate::geometry::TipFrame,
    opts: &DomainOptions,
    mode_ii: bool,
    young: f64,
    poisson: f64,
    plane: PlaneKind,
) -> Result<f64, XfemError> {
    let dom = resolve_domain(field, frame, opts)?;
    let bins = bin_field(field, &dom)?;
    let omega = reconstruct_omega(&bins);
    let material = AuxMaterial {
        mu: young / (2.0 * (1.0 + poisson)),
        kappa: match plane {
            PlaneKind::Stress => (3.0 - poisson) / (1.0 + poisson),
            PlaneKind::Strain => 3.0 - 4.0 * poisson,
        },
        young,
        poisson,
        plane,
    };
    let gauss = gauss_line(2);
    let cells = annulus_cells(&bins, &dom)?;
    let mut total = 0.0;
    for &(i, j) in &cells {
        let r_mid = bins.r[i];
        let theta = bins.theta[j];
        let (st, ct) = theta.sin_cos();
        for gp in &gauss {
            let r = r_mid + 0.5 * bins.dr * gp.point[0];
            let weight = 0.5 * bins.dr * gp.weight;
            let dq = q_slope(r, &dom);
            let x1 = r * ct;
            let x2 = r * st;
            let Some(aux) = aux_field(mode_ii, x1, x2, &material) else {
                continue;
            };
            let v = interpolate_all(&bins, r, j, &omega);
            let (s11, s22, s12) = (v[0], v[1], v[2]);
            let (e11, e22, e12) = (v[3], v[4], v[5]);
            let om = v[7];
            let ug = [[e11, 0.0], [e12 + om, 0.0]];
            let ag = aux.u_grad;
            let sa = aux.sigma;
            // F_i uses the *first* stress index fixed to i; only the
            // second index is contracted with the displacement gradient.
            let term1 = s11 * ag[0][0] + s12 * ag[1][0];
            let term2 = sa[0][0] * ug[0][0] + sa[0][1] * ug[1][0];
            let work = sa[0][0] * e11 + 2.0 * sa[0][1] * e12 + sa[1][1] * e22;
            let f1 = term1 + term2 - work;
            let f2 = s12 * ag[0][0] + s22 * ag[1][0] + sa[1][0] * e11 + sa[1][1] * (e12 + om);
            total += (f1 * dq * ct + f2 * dq * st) * r * weight * bins.dtheta;
        }
    }
    Ok(total)
}

/// J-integral from a stress and a strain field on an annular domain.
///
/// `stress` and `strain` are nodal values in the CalculiX order
/// `[xx, yy, zz, xy, xz, yz]` (engineering shear strains), `coords` are the
/// nodal coordinates and `crack` defines the crack front.  The default
/// annulus is described in [`DomainOptions`].
///
/// # Errors
///
/// Returns an error for inconsistent slice lengths, non-finite data, an empty
/// or degenerate crack, and a nodal cloud that does not cover the annulus.
///
/// `young` and `poisson` are accepted for symmetry with
/// [`stress_intensity`]; since both the stress and the strain are supplied,
/// the J value does not depend on them.
pub fn j_integral(
    stress: &[[f64; 6]],
    strain: &[[f64; 6]],
    coords: &[[f64; 3]],
    crack: &Crack,
    young: f64,
    poisson: f64,
) -> Result<f64, XfemError> {
    let _ = (young, poisson);
    let (field, frame) = build_local_field(coords, stress, strain, crack)?;
    domain_j(&field, &frame, &DomainOptions::default())
}

/// J-integral with an explicit [`DomainOptions`].
pub fn domain_j_integral(
    stress: &[[f64; 6]],
    strain: &[[f64; 6]],
    coords: &[[f64; 3]],
    crack: &Crack,
    opts: &DomainOptions,
) -> Result<f64, XfemError> {
    let (field, frame) = build_local_field(coords, stress, strain, crack)?;
    domain_j(&field, &frame, opts)
}

/// Mode I and mode II stress intensity factors from the interaction integral.
///
/// The strain field is reconstructed from `stress` with the isotropic
/// constitutive law selected by `plane`.  The default annulus is described in
/// [`DomainOptions`].
///
/// # Errors
///
/// Returns an error for inconsistent slice lengths, non-finite data, invalid
/// elastic constants, an empty or degenerate crack, and a nodal cloud that
/// does not cover the annulus.
pub fn stress_intensity(
    stress: &[[f64; 6]],
    coords: &[[f64; 3]],
    crack: &Crack,
    young: f64,
    poisson: f64,
    plane: PlaneKind,
) -> Result<[f64; 2], XfemError> {
    domain_stress_intensity(
        stress,
        coords,
        crack,
        young,
        poisson,
        plane,
        &DomainOptions::default(),
    )
}

/// Mode I and mode II stress intensity factors with an explicit
/// [`DomainOptions`].
pub fn domain_stress_intensity(
    stress: &[[f64; 6]],
    coords: &[[f64; 3]],
    crack: &Crack,
    young: f64,
    poisson: f64,
    plane: PlaneKind,
    opts: &DomainOptions,
) -> Result<[f64; 2], XfemError> {
    let field = build_local_field_from_stress(coords, stress, crack, young, poisson, plane)?;
    let frame = tip_frame(crack)?;
    let i1 = domain_interaction(&field, &frame, opts, false, young, poisson, plane)?;
    let i2 = domain_interaction(&field, &frame, opts, true, young, poisson, plane)?;
    let e_prime = match plane {
        PlaneKind::Stress => young,
        PlaneKind::Strain => young / (1.0 - poisson * poisson),
    };
    Ok([0.5 * e_prime * i1, 0.5 * e_prime * i2])
}
