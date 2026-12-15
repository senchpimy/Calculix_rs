//! Reduced-integration hourglass control (Flanagan–Belytschko).
//!
//! CalculiX stabilises the one-point brick `C3D8R` with the orthogonal
//! hourglass control of Flanagan & Belytschko (1981), implemented in
//! `../src/shape8hr.f`, `../src/hgstiffness.f` and `../src/hgforce.f`.
//! `e_c3d.f` calls `shape8hr`/`hgstiffness` only for `C3D8R`; every other
//! reduced family is left unstabilised.  The same construction is used here
//! for the other one-point family assembled by [`crate`]:
//!
//! * `C3D8R` — the four `gs` mode vectors of `shape8hr.f` and
//!   `a = 0.005 * sum(B_avg^2) * V`;
//! * `CPS4R`/`CPE4R` — the two-dimensional restriction of the same `gs`
//!   construction (one hourglass shape per displacement component).  These
//!   expand to `C3D8R` in CalculiX (`gen3dfrom2d.f`), so they inherit its
//!   hourglass control.
//!
//! `CPS8R`/`CPE8R` expand to `C3D20R` and are intentionally **not**
//! stabilised: CalculiX never calls `hgstiffness` for that family.  `C3D20R`
//! and `CAX8R` are likewise left unstabilised.  The axisymmetric `CAX4R`
//! needs a stabilisation hook in `ccx-elements2`, see the crate report.
//!
//! # Notation
//!
//! `B_avg` is the volume (or area) averaged strain-displacement operator,
//! `B_avg = (1/V) * integral(B dV)`.  It is the operator returned by
//! `shape8hr.f` (eq. 16 of the reference) and makes the reduced stiffness
//! exactly reproduce constant-strain states even for distorted elements.
//!
//! The stabilisation added to the element stiffness is
//!
//! ```text
//! K += E * a * sum_m (g_m g_m^T) (tensor identity over displacement dofs)
//! a  = 0.005 * sum_i sum_j B_avg(i,j)^2 * V
//! ```
//!
//! exactly as `hgstiffness.f` (`ahr = elas(1)*a`, `hgls = sum_m gs(j,m)
//! gs(i,m) * ahr`).  `elas(1)` is the isotropic Young's modulus in
//! CalculiX; [`crate`] uses the same value for isotropic materials.

use crate::FemError;

/// Dimensionless hourglass mode vectors of one reduced element.
///
/// Each mode is stored contiguously (`modes.len() == nmodes * ndof`).  For
/// `C3D8R` the vectors are the raw `gs` columns of `shape8hr.f` (not
/// normalised); for the generic null-space construction they are scaled to
/// unit RMS nodal value (`|g| = sqrt(nnode)`) so that the stiffness scale is
/// comparable across families.
#[derive(Debug, Clone, PartialEq)]
pub struct HourglassControl {
    /// Number of degrees of freedom of the element.
    pub ndof: usize,
    /// Number of hourglass modes.
    pub nmodes: usize,
    /// `nmodes * ndof` mode coefficients, mode-major.
    pub modes: Vec<f64>,
}

impl HourglassControl {
    /// The mode `m` as a slice of length [`HourglassControl::ndof`].
    #[must_use]
    pub fn mode(&self, m: usize) -> &[f64] {
        &self.modes[m * self.ndof..(m + 1) * self.ndof]
    }

    /// `true` when the element has no spurious zero-energy mode.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.nmodes == 0
    }
}

/// Orthogonal hourglass modes of a reduced element.
///
/// `reduced_b` is the reduced strain-displacement matrix (`nrows x ndof`,
/// row-major) at the reduced quadrature points.  `rigid_modes` are the
/// element rigid-body displacement vectors (orthonormalised internally).
/// The returned modes span the null space of `reduced_b` after removing the
/// rigid-body subspace.  Each mode is normalised and then multiplied by
/// `rms_scale` (pass `sqrt(nnode)` for the conventional FB scaling).
///
/// This is the generic construction used for the quadratic quadrilateral
/// families; the 8-node brick uses the exact `shape8hr.f` vectors instead.
///
/// # Errors
/// Returns [`FemError::Degenerate`] if `reduced_b` or a rigid mode contains
/// non-finite data.
pub fn orthogonal_hourglass_modes(
    reduced_b: &[f64],
    nrows: usize,
    ndof: usize,
    rigid_modes: &[&[f64]],
    rms_scale: f64,
) -> Result<HourglassControl, FemError> {
    if reduced_b.len() != nrows * ndof {
        return Err(FemError::Degenerate(format!(
            "reduced B has {} entries, expected {}",
            reduced_b.len(),
            nrows * ndof
        )));
    }
    if !reduced_b.iter().all(|v| v.is_finite()) {
        return Err(FemError::Degenerate(
            "reduced B contains non-finite values".into(),
        ));
    }
    if !rms_scale.is_finite() || rms_scale <= 0.0 {
        return Err(FemError::Degenerate(format!(
            "invalid hourglass scale {rms_scale}"
        )));
    }

    // Orthonormal rigid-body basis.
    let mut rigid: Vec<Vec<f64>> = Vec::with_capacity(rigid_modes.len());
    for mode in rigid_modes {
        if mode.len() != ndof {
            return Err(FemError::Degenerate(format!(
                "rigid mode has {} entries, expected {ndof}",
                mode.len()
            )));
        }
        let mut v = mode.to_vec();
        for u in &rigid {
            subtract_projection(&mut v, u);
        }
        let n = norm(&v);
        if n > 1e-14 {
            for x in &mut v {
                *x /= n;
            }
            rigid.push(v);
        }
    }

    // Row-reduce B and build a basis of its null space.
    let mut m = reduced_b.to_vec();
    let scale = m.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    let tol = 1e-11 * scale.max(1.0);
    let mut pivots = Vec::new();
    let mut row = 0usize;
    for col in 0..ndof {
        let mut piv = row;
        let mut best = 0.0_f64;
        for r in row..nrows {
            let v = m[r * ndof + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best <= tol {
            continue;
        }
        if piv != row {
            for j in 0..ndof {
                m.swap(row * ndof + j, piv * ndof + j);
            }
        }
        let pivot = m[row * ndof + col];
        for j in col..ndof {
            m[row * ndof + j] /= pivot;
        }
        for r in 0..nrows {
            if r == row {
                continue;
            }
            let factor = m[r * ndof + col];
            if factor != 0.0 {
                for j in col..ndof {
                    m[r * ndof + j] -= factor * m[row * ndof + j];
                }
            }
        }
        pivots.push(col);
        row += 1;
        if row == nrows {
            break;
        }
    }

    let is_pivot = |c: usize| pivots.contains(&c);
    let mut out: Vec<Vec<f64>> = Vec::new();
    for free in (0..ndof).filter(|&c| !is_pivot(c)) {
        let mut v = vec![0.0; ndof];
        v[free] = 1.0;
        for (r, &pc) in pivots.iter().enumerate() {
            v[pc] = -m[r * ndof + free];
        }
        // Remove rigid-body components and previously found modes.
        for u in &rigid {
            subtract_projection(&mut v, u);
        }
        for h in &out {
            subtract_projection(&mut v, h);
        }
        let n = norm(&v);
        if n > 1e-10 {
            for x in &mut v {
                *x = *x / n * rms_scale;
            }
            // Re-orthogonalise against already accepted (scaled) modes.
            for h in &out {
                subtract_projection(&mut v, h);
            }
            let n = norm(&v);
            if n > 1e-10 {
                for x in &mut v {
                    *x *= rms_scale / n;
                }
                out.push(v);
            }
        }
    }

    Ok(HourglassControl {
        ndof,
        nmodes: out.len(),
        modes: out.concat(),
    })
}

/// Remove the hourglass components from a nodal displacement vector.
///
/// The vectors of [`HourglassControl`] are orthogonal to the rigid-body and
/// constant-strain fields by construction.  A valid physical solution has no
/// component along them; a reduced-integration solve can still contain a
/// small numerical component.  This projection keeps recovery on the
/// physical strain field and prevents an hourglass mode from polluting the
/// reported layer stresses.
pub fn project_out_hourglass(u: &mut [f64], control: &HourglassControl) {
    for m in 0..control.nmodes {
        let g = control.mode(m);
        let gg: f64 = g.iter().map(|v| v * v).sum();
        if gg == 0.0 {
            continue;
        }
        let dot: f64 = u.iter().zip(g).map(|(a, b)| a * b).sum::<f64>() / gg;
        for (a, b) in u.iter_mut().zip(g) {
            *a -= dot * b;
        }
    }
}

/// Flanagan–Belytschko stiffness parameter `a = 0.005 * sum(B_avg^2) * V`.
///
/// `b_avg` is indexed `[node][component]`; components beyond the element
/// dimension are ignored.  The factor `0.005` is the ABAQUS default quoted
/// in `shape8hr.f`.
#[must_use]
pub fn stiffness_parameter(b_avg: &[[f64; 3]], volume: f64) -> f64 {
    let flat: Vec<f64> = b_avg.iter().flat_map(|d| d.iter().copied()).collect();
    stiffness_parameter_flat(&flat, volume)
}

/// [`stiffness_parameter`] for an arbitrary number of strain rows.
///
/// This is the entry point for families whose `B_avg` is not three-valued
/// per node, notably the axisymmetric `CAX4R` (rows `rr, zz, tt, rz`).
#[must_use]
pub fn stiffness_parameter_flat(b_avg: &[f64], volume: f64) -> f64 {
    0.005 * b_avg.iter().map(|v| v * v).sum::<f64>() * volume
}

/// Add `coefficient * sum_m g_m g_m^T` to a symmetric element matrix.
///
/// `coefficient` is `E * a` (see [`stiffness_parameter`]).  The upper
/// triangle is computed once and mirrored, so the result stays exactly
/// symmetric.
pub fn add_hourglass_stiffness(
    k: &mut [f64],
    ndof: usize,
    control: &HourglassControl,
    coefficient: f64,
) {
    for m in 0..control.nmodes {
        let g = control.mode(m);
        for i in 0..ndof {
            if g[i] == 0.0 {
                continue;
            }
            for j in i..ndof {
                let value = coefficient * g[i] * g[j];
                k[i * ndof + j] += value;
                if j != i {
                    k[j * ndof + i] += value;
                }
            }
        }
    }
}

/// Add `coefficient * sum_m g_m g_m^T` for every displacement component.
///
/// `scalar_modes` holds `nmodes` vectors of `nnode` nodal values (mode-major).
/// This is exactly `hgstiffness.f`, which adds the same scalar `hgls` to the
/// `xx`, `yy` and `zz` diagonal blocks and nothing to the coupling blocks.
pub fn add_hourglass_stiffness_components(
    k: &mut [f64],
    nnode: usize,
    dofs: usize,
    scalar_modes: &[f64],
    coefficient: f64,
) {
    let ndof = nnode * dofs;
    let nmodes = scalar_modes.len() / nnode;
    for c in 0..dofs {
        for m in 0..nmodes {
            let g = &scalar_modes[m * nnode..(m + 1) * nnode];
            for i in 0..nnode {
                if g[i] == 0.0 {
                    continue;
                }
                for j in i..nnode {
                    let value = coefficient * g[i] * g[j];
                    k[(i * dofs + c) * ndof + (j * dofs + c)] += value;
                    if j != i {
                        k[(j * dofs + c) * ndof + (i * dofs + c)] += value;
                    }
                }
            }
        }
    }
}

/// Complete reduced-element stabilisation from generic element data.
///
/// Builds the orthogonal hourglass modes from the reduced `B` matrix,
/// evaluates the FB parameter from the mean-strain operator and adds
/// `E * a * sum_m g_m g_m^T` to `k`.
///
/// This is the hook for element families implemented outside this crate.
/// In particular `ccx-elements2::axisym_stiffness` can use it for `CAX4R`
/// after building its one-point `B` (`4 x 8`, rows `rr, zz, tt, rz`) and its
/// mean-strain operator:
///
/// ```text
/// rigid_modes = [ axial translation: u_z = 1 for every node ]
/// rms_scale   = sqrt(nnode)
/// volume      = 2*pi * integral(r dA)      // full revolution
/// ```
///
/// `CAX8R` needs no call: its 2x2 `B` has rank `ndof - 1` and the only null
/// vector is the axial rigid translation.
///
/// # Errors
/// Propagates [`orthogonal_hourglass_modes`] errors.
#[expect(
    clippy::too_many_arguments,
    reason = "generic stabilisation hook: matrix, geometry and material data are explicit for other crates"
)]
pub fn stabilize_reduced(
    k: &mut [f64],
    ndof: usize,
    reduced_b: &[f64],
    nrows: usize,
    b_avg: &[f64],
    volume: f64,
    rigid_modes: &[&[f64]],
    rms_scale: f64,
    modulus: f64,
) -> Result<HourglassControl, FemError> {
    let control = orthogonal_hourglass_modes(reduced_b, nrows, ndof, rigid_modes, rms_scale)?;
    let coefficient = modulus * stiffness_parameter_flat(b_avg, volume);
    add_hourglass_stiffness(k, ndof, &control, coefficient);
    Ok(control)
}

fn subtract_projection(v: &mut [f64], u: &[f64]) {
    let uu: f64 = u.iter().map(|x| x * x).sum();
    if uu == 0.0 {
        return;
    }
    let s: f64 = v.iter().zip(u).map(|(a, b)| a * b).sum::<f64>() / uu;
    for (a, b) in v.iter_mut().zip(u) {
        *a -= s * b;
    }
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn null_space_of_projector() {
        // B = [1 0 0; 0 1 0] on R^3: null space is e3.
        let b = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let rigid: [&[f64]; 0] = [];
        let c = orthogonal_hourglass_modes(&b, 2, 3, &rigid, 1.0).unwrap();
        assert_eq!(c.nmodes, 1);
        assert!((c.mode(0)[2].abs() - 1.0).abs() < 1e-14);
        assert!(c.mode(0)[0].abs() < 1e-14);
        assert!(c.mode(0)[1].abs() < 1e-14);
    }

    #[test]
    fn projections_remove_rigid_modes() {
        // B = 0 on R^2, one rigid translation along x.
        let b = [0.0; 4];
        let rigid = [[1.0, 0.0]];
        let c = orthogonal_hourglass_modes(&b, 2, 2, &[&rigid[0]], 1.0).unwrap();
        assert_eq!(c.nmodes, 1);
        assert!(c.mode(0)[0].abs() < 1e-14);
        assert!((c.mode(0)[1].abs() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn parameter_matches_shape8hr() {
        // Unit cube centre derivatives: +/-1/4 for every component; 8 nodes.
        let b = [[-0.25, -0.25, -0.25]; 8];
        let a = stiffness_parameter(&b, 1.0);
        assert!((a - 0.0075).abs() < 1e-15);
    }
}
