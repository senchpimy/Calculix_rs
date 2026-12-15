//! `GAPUNI` — two-node unidirectional gap element.
//!
//! CalculiX maps `GAPUNI` onto its internal `ESPGAPA1` element
//! (`src/elements.f`) and evaluates it in `src/springstiff_n2f.f` /
//! `src/springforc_n2f.f`. The `*GAP` data line is
//! (`src/gaps.f`)
//!
//! ```text
//! clearance, n_x, n_y, n_z, [stiffness], [force at infinite clearance]
//! ```
//!
//! with defaults `stiffness = 1e12` and `force at infinite clearance =
//! 1e-3`, and `n` a unit vector along which the gap acts. With the relative
//! displacement `du = u2 - u1` the *overclosure* is
//!
//! ```text
//! oc = -clearance - n . du
//! ```
//!
//! (positive when the two nodes approach each other). The regularised
//! normal force and tangent stiffness are, exactly as in the Fortran,
//!
//! ```text
//! eps = pi * f_inf / k
//! f   = -k * oc * (1/2 + atan(oc/eps)/pi)
//! c   =  k * ((1/2 + atan(oc/eps)/pi) + oc/(pi*eps*(1 + (oc/eps)^2)))
//! ```
//!
//! The internal nodal forces are `[-f*n, +f*n]` and the tangent matrix is
//! `c * [[n n^T, -n n^T], [-n n^T, n n^T]]`. In the limit `oc >= 0` and
//! `eps -> 0` the tangent tends to the closed-gap stiffness
//! `k * [[n n^T, -n n^T], [-n n^T, n n^T]]`, which is what
//! [`gap_stiffness`] returns.

use ccx_model::ElementType;

use crate::{ElemError, check_finite3};

/// Parameters of a `GAPUNI` element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GapUniContext<'a> {
    /// Node coordinates `[node1, node2]` (used for validation and to keep
    /// the same context shape as the other elements; the CalculiX `GAPUNI`
    /// law depends only on the direction vector).
    pub coords: &'a [[f64; 3]],
    /// Initial clearance `dd` (first entry of the `*GAP` data line).
    pub clearance: f64,
    /// Unit vector along which the gap acts (entries 2..4).
    pub direction: [f64; 3],
    /// Spring constant `k` (entry 5, CalculiX default `1e12`).
    pub stiffness: f64,
    /// Force at infinite clearance (entry 6, CalculiX default `1e-3`); it
    /// regularises the `atan` transition.
    pub force_at_infinity: f64,
}

/// Force and tangent stiffness of a `GAPUNI` state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GapUniResponse {
    /// Overclosure: positive when the surfaces penetrate.
    pub overclosure: f64,
    /// Normal force transmitted across the gap (positive in compression).
    pub force: f64,
    /// Consistent tangent stiffness `c = df/d(overclosure)`.
    pub tangent: f64,
}

impl<'a> GapUniContext<'a> {
    /// Build a context with CalculiX's default `k = 1e12` and
    /// `f_inf = 1e-3`.
    pub fn new(coords: &'a [[f64; 3]], clearance: f64, direction: [f64; 3]) -> Self {
        GapUniContext {
            coords,
            clearance,
            direction,
            stiffness: 1e12,
            force_at_infinity: 1e-3,
        }
    }

    fn unit_direction(&self) -> Result<[f64; 3], ElemError> {
        gap_direction(self.direction)
    }

    fn validate(&self) -> Result<([f64; 3], f64), ElemError> {
        if self.coords.len() != 2 {
            return Err(ElemError::NodeCount {
                etype: "GAPUNI".to_string(),
                expected: 2,
                got: self.coords.len(),
            });
        }
        check_finite3(self.coords)?;
        if !self.clearance.is_finite() {
            return Err(ElemError::Degenerate(format!(
                "GAPUNI clearance is not finite ({})",
                self.clearance
            )));
        }
        if !self.stiffness.is_finite() || self.stiffness <= 0.0 {
            return Err(ElemError::InvalidStiffness {
                stiffness: self.stiffness,
            });
        }
        if !self.force_at_infinity.is_finite() || self.force_at_infinity <= 0.0 {
            return Err(ElemError::InvalidGapSmoothing {
                value: self.force_at_infinity,
            });
        }
        let n = self.unit_direction()?;
        let eps = std::f64::consts::PI * self.force_at_infinity / self.stiffness;
        Ok((n, eps))
    }
}

/// Direction of a `GAPUNI` element, normalised.
pub fn gap_direction(direction: [f64; 3]) -> Result<[f64; 3], ElemError> {
    let d = direction;
    if !d.iter().all(|v| v.is_finite()) {
        return Err(ElemError::InvalidDirection);
    }
    let norm = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if !norm.is_finite() || norm <= 0.0 {
        return Err(ElemError::InvalidDirection);
    }
    Ok([d[0] / norm, d[1] / norm, d[2] / norm])
}

/// Tangent stiffness matrix (`6 x 6`, row-major) of a **closed** `GAPUNI`
/// element.
///
/// This is the contract entry point: `k = stiffness * [[n n^T, -n n^T],
/// [-n n^T, n n^T]]` with `n` the normalised gap direction. It corresponds
/// to a fully closed gap (the limit of [`gap_tangent`] for large positive
/// overclosure). `coords2` is validated but, exactly as in CalculiX, does
/// not otherwise enter the gap law.
pub fn gap_stiffness(
    coords2: &[[f64; 3]],
    stiffness: f64,
    direction: [f64; 3],
) -> Result<Vec<f64>, ElemError> {
    if coords2.len() != 2 {
        return Err(ElemError::NodeCount {
            etype: "GAPUNI".to_string(),
            expected: 2,
            got: coords2.len(),
        });
    }
    check_finite3(coords2)?;
    if !stiffness.is_finite() || stiffness <= 0.0 {
        return Err(ElemError::InvalidStiffness { stiffness });
    }
    let n = gap_direction(direction)?;
    let mut k = vec![0.0; 36];
    for a in 0..2 {
        for b in 0..2 {
            let sign = if a == b { 1.0 } else { -1.0 };
            for i in 0..3 {
                for j in 0..3 {
                    k[(3 * a + i) * 6 + (3 * b + j)] += sign * stiffness * n[i] * n[j];
                }
            }
        }
    }
    Ok(k)
}

/// Gap opening for the local displacement vector `u = [u1, u2]`.
///
/// Positive means the surfaces are separated: `opening = clearance + n.du`.
pub fn gap_opening(ctx: &GapUniContext<'_>, u: &[f64]) -> Result<f64, ElemError> {
    let (n, _) = ctx.validate()?;
    if u.len() != 6 {
        return Err(ElemError::DisplacementLength {
            expected: 6,
            got: u.len(),
        });
    }
    let mut du = [0.0; 3];
    for i in 0..3 {
        du[i] = u[3 + i] - u[i];
    }
    Ok(ctx.clearance + n[0] * du[0] + n[1] * du[1] + n[2] * du[2])
}

/// Evaluates the smooth `GAPUNI` law for a given overclosure.
///
/// This is a direct transcription of `src/springstiff_n2f.f` /
/// `src/springforc_n2f.f`.
pub fn gap_response(
    overclosure: f64,
    stiffness: f64,
    force_at_infinity: f64,
) -> Result<GapUniResponse, ElemError> {
    if !stiffness.is_finite() || stiffness <= 0.0 {
        return Err(ElemError::InvalidStiffness { stiffness });
    }
    if !force_at_infinity.is_finite() || force_at_infinity <= 0.0 {
        return Err(ElemError::InvalidGapSmoothing {
            value: force_at_infinity,
        });
    }
    if !overclosure.is_finite() {
        return Err(ElemError::Degenerate(format!(
            "GAPUNI overclosure is not finite ({overclosure})"
        )));
    }
    let eps = std::f64::consts::PI * force_at_infinity / stiffness;
    let a = (overclosure / eps).atan() / std::f64::consts::PI;
    let force = -stiffness * overclosure * (0.5 + a);
    let tangent = stiffness
        * ((0.5 + a)
            + overclosure / (std::f64::consts::PI * eps * (1.0 + (overclosure / eps).powi(2))));
    Ok(GapUniResponse {
        overclosure,
        force,
        tangent,
    })
}

/// Internal force vector and tangent stiffness at the state `u`.
///
/// Returns `(force, tangent)`: `force` has 6 entries in node-major /
/// dof-minor order and `tangent` is `6 x 6` row-major. The sign convention
/// is the one of `src/springforc_n2f.f` /
/// `src/springstiff_n2f.f`: `force = [-f*n, +f*n]`.
pub fn gap_tangent(ctx: &GapUniContext<'_>, u: &[f64]) -> Result<([f64; 6], Vec<f64>), ElemError> {
    let (n, _) = ctx.validate()?;
    if u.len() != 6 {
        return Err(ElemError::DisplacementLength {
            expected: 6,
            got: u.len(),
        });
    }
    let opening = gap_opening(ctx, u)?;
    let overclosure = -opening;
    let r = gap_response(overclosure, ctx.stiffness, ctx.force_at_infinity)?;
    let fk = r.force;
    let mut force = [0.0; 6];
    for i in 0..3 {
        force[i] = -fk * n[i];
        force[3 + i] = fk * n[i];
    }
    let mut tangent = vec![0.0; 36];
    for a in 0..2 {
        for b in 0..2 {
            let sign = if a == b { 1.0 } else { -1.0 };
            for i in 0..3 {
                for j in 0..3 {
                    tangent[(3 * a + i) * 6 + (3 * b + j)] += sign * r.tangent * n[i] * n[j];
                }
            }
        }
    }
    Ok((force, tangent))
}

/// `true` when `etype` is a `GAPUNI` element.
pub fn is_gap_element(etype: &ElementType) -> bool {
    etype.name().trim().eq_ignore_ascii_case("GAPUNI")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_gap_stiffness_blocks() {
        let coords = [[0.0; 3], [0.0, 1.0, 0.0]];
        let k = gap_stiffness(&coords, 1.0e6, [0.0, 2.0, 0.0]).unwrap();
        // n = +y.
        assert!((k[7] - 1.0e6).abs() < 1e-9);
        assert!((k[10] + 1.0e6).abs() < 1e-9);
        assert!((k[25] + 1.0e6).abs() < 1e-9);
        assert!((k[28] - 1.0e6).abs() < 1e-9);
        // Only the n n^T direction is stiff.
        for c in [0usize, 2, 3, 5] {
            for d in 0..6 {
                assert_eq!(k[c * 6 + d], 0.0);
            }
        }
    }

    #[test]
    fn response_limits() {
        let r = gap_response(0.0, 1.0e6, 1.0e-3).unwrap();
        assert_eq!(r.force, 0.0);
        assert!((r.tangent - 0.5e6).abs() < 1e-3);
        let compressed = gap_response(1.0, 1.0e6, 1.0e-3).unwrap();
        assert!(compressed.force < -0.9e6);
        assert!(compressed.tangent > 0.9e6);
        let open = gap_response(-1.0, 1.0e6, 1.0e-3).unwrap();
        assert!(open.force > 0.0 && open.force < 1.1e-3);
        assert!(open.tangent < 1.0);
    }
}
