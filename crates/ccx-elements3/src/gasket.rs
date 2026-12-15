//! Bilinear gasket element.
//!
//! **CalculiX has no gasket element.** `grep -ri gasket src doc` returns
//! nothing: the keyword is absent from both the sources and the manual.
//! This module is therefore a *documented extension* requested by the wave-4
//! contract, NOT a port. The equations below are the complete definition;
//! they are the standard bilinear gasket model (linear loading curve,
//! stiffer unloading/reloading curve, no tensile strength).
//!
//! Model
//! -----
//!
//! Two nodes with three translational dofs each, like a `SPRINGA` element.
//! Let
//!
//! ```text
//! L0 = |x2 - x1|                 initial element length
//! n  = (x2 - x1) / L0            unit vector from node 1 to node 2
//! du = u2 - u1                   relative displacement
//! dd = du . n                    relative axial displacement (extension > 0)
//! ```
//!
//! * initial closure `d0 = thickness - L0` (positive if the nodes are closer
//!   than the free gasket thickness);
//! * current closure `d = d0 - dd` (positive in compression);
//! * current gap opening `g = L0 + dd - closed_gap`; the gasket is **closed**
//!   (`sealed`) when `g <= 0`, i.e. when the remaining opening is at most
//!   `closed_gap`.
//!
//! Force (compression positive) for the maximum closure `d_max` reached so
//! far:
//!
//! ```text
//! d <= 0                  : P = 0,                 dP/dd = 0   (open)
//! d >= d_max              : P = k_load d,          dP/dd = k_load
//! 0 < d < d_max           : P = k_load d_max + k_unload (d - d_max)
//!                           if P <= 0 -> open
//! ```
//!
//! The nodal internal force vector is `K u` with the same
//! `[[n n^T, -n n^T], [-n n^T, n n^T]]` pattern as `SPRINGA`, scaled by the
//! active tangent: it pushes the two nodes apart under compression.
//!
//! [`gasket_stiffness`] has no displacement/state argument (contract), so it
//! returns the **loading** tangent `k_load` for the axial direction. The
//! branch-dependent tangent and the sealing state come from
//! [`gasket_response`].

use crate::{Elem3Error, add_axis_blocks6, axis, check_finite, positive};

/// Mechanical properties of a gasket element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasketProperties {
    /// Loading stiffness (force per unit closure, `P = k_load * d`).
    pub loading_stiffness: f64,
    /// Unloading/reloading stiffness, used while `d < d_max`.
    pub unloading_stiffness: f64,
    /// Gap opening at which the gasket is considered closed/sealed.
    pub closed_gap: f64,
    /// Free (unstressed) gasket thickness.
    pub thickness: f64,
}

/// State of a gasket element for a given displacement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasketResponse {
    /// Current closure `d = thickness - L0 - (u2-u1).n`.
    pub closure: f64,
    /// Current gap opening `L0 + (u2-u1).n - closed_gap`.
    pub gap: f64,
    /// Compressive force transmitted by the gasket (`>= 0`).
    pub force: f64,
    /// Active tangent stiffness `dP/dd` (`>= 0`).
    pub tangent: f64,
    /// `true` when the gap opening is `<= 0`.
    pub closed: bool,
}

/// Number of dofs per node of a gasket element (three translations).
pub fn gasket_dofs_per_node() -> usize {
    3
}

fn validate(props: &GasketProperties) -> Result<(), Elem3Error> {
    positive(props.loading_stiffness, |value| Elem3Error::InvalidGasket {
        field: "loading_stiffness",
        value,
    })?;
    positive(props.unloading_stiffness, |value| {
        Elem3Error::InvalidGasket {
            field: "unloading_stiffness",
            value,
        }
    })?;
    if !props.thickness.is_finite() || props.thickness <= 0.0 {
        return Err(Elem3Error::InvalidGasket {
            field: "thickness",
            value: props.thickness,
        });
    }
    if !props.closed_gap.is_finite() || props.closed_gap < 0.0 || props.closed_gap > props.thickness
    {
        return Err(Elem3Error::InvalidGasket {
            field: "closed_gap",
            value: props.closed_gap,
        });
    }
    Ok(())
}

fn validate_element(
    props: &GasketProperties,
    coords: &[[f64; 3]],
) -> Result<([f64; 3], f64), Elem3Error> {
    validate(props)?;
    if coords.len() != 2 {
        return Err(Elem3Error::NodeCount {
            kind: "GASKET",
            expected: 2,
            got: coords.len(),
        });
    }
    check_finite(coords)?;
    axis(coords)
}

/// Loading-branch stiffness matrix of a gasket element, 6×6 row-major.
///
/// This is the tangent `k_load * [[n n^T, -n n^T], [-n n^T, n n^T]]` for the
/// initial geometry. It is the matrix an implicit solver uses when the
/// gasket is on the loading branch; use [`gasket_response`] for the
/// unloading/reloading branch and for the open state.
pub fn gasket_stiffness(
    props: &GasketProperties,
    coords: &[[f64; 3]],
) -> Result<Vec<f64>, Elem3Error> {
    let (n, _) = validate_element(props, coords)?;
    let mut s = vec![0.0; 36];
    add_axis_blocks6(&mut s, props.loading_stiffness, n);
    Ok(s)
}

/// Current closure `d = thickness - L0 - (u2-u1).n`.
///
/// `u` is the local displacement vector (6 entries, node-major /
/// dof-minor).
pub fn gasket_closure(
    props: &GasketProperties,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<f64, Elem3Error> {
    let (n, l0) = validate_element(props, coords)?;
    if u.len() != 6 {
        return Err(Elem3Error::VectorLength {
            expected: 6,
            got: u.len(),
        });
    }
    let du = [u[3] - u[0], u[4] - u[1], u[5] - u[2]];
    let axial = du[0] * n[0] + du[1] * n[1] + du[2] * n[2];
    Ok((props.thickness - l0) - axial)
}

/// Evaluate the bilinear gasket law.
///
/// `max_closure` is the largest closure reached in the previous increments
/// (`0` for a virgin gasket). It selects between the loading branch
/// (`d >= max_closure`) and the unloading/reloading branch
/// (`d < max_closure`). The returned [`GasketResponse`] also contains the
/// gap opening and the sealing flag.
pub fn gasket_response(
    props: &GasketProperties,
    coords: &[[f64; 3]],
    u: &[f64],
    max_closure: f64,
) -> Result<GasketResponse, Elem3Error> {
    let (n, l0) = validate_element(props, coords)?;
    if !max_closure.is_finite() || max_closure < 0.0 {
        return Err(Elem3Error::InvalidGasket {
            field: "max_closure",
            value: max_closure,
        });
    }
    if u.len() != 6 {
        return Err(Elem3Error::VectorLength {
            expected: 6,
            got: u.len(),
        });
    }
    let du = [u[3] - u[0], u[4] - u[1], u[5] - u[2]];
    let axial = du[0] * n[0] + du[1] * n[1] + du[2] * n[2];
    let closure = (props.thickness - l0) - axial;
    let gap = l0 + axial - props.closed_gap;
    let closed = gap <= 0.0;

    let (force, tangent) = if closure <= 0.0 {
        (0.0, 0.0)
    } else if closure >= max_closure {
        (props.loading_stiffness * closure, props.loading_stiffness)
    } else {
        let f = props.loading_stiffness * max_closure
            + props.unloading_stiffness * (closure - max_closure);
        if f <= 0.0 {
            (0.0, 0.0)
        } else {
            (f, props.unloading_stiffness)
        }
    };
    Ok(GasketResponse {
        closure,
        gap,
        force,
        tangent,
        closed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn props() -> GasketProperties {
        GasketProperties {
            loading_stiffness: 1000.0,
            unloading_stiffness: 1200.0,
            closed_gap: 0.2,
            thickness: 1.0,
        }
    }

    fn coords() -> [[f64; 3]; 2] {
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
    }

    #[test]
    fn loading_matrix() {
        let s = gasket_stiffness(&props(), &coords()).unwrap();
        assert_eq!(s[0], 1000.0);
        assert_eq!(s[3], -1000.0);
        assert_eq!(s[21], 1000.0);
        assert_eq!(s[18], -1000.0);
    }

    #[test]
    fn loading_and_unloading() {
        // Compress by 0.2: closure 0.2, new maximum.
        let r =
            gasket_response(&props(), &coords(), &[0.0, 0.0, 0.0, -0.2, 0.0, 0.0], 0.0).unwrap();
        assert!((r.closure - 0.2).abs() < 1e-12);
        assert!((r.force - 200.0).abs() < 1e-9);
        assert_eq!(r.tangent, 1000.0);
        // Unload to closure 0.1 from max 0.2: P = 200 + 1200*(0.1-0.2) = 80.
        let r =
            gasket_response(&props(), &coords(), &[0.0, 0.0, 0.0, -0.1, 0.0, 0.0], 0.2).unwrap();
        assert!((r.force - 80.0).abs() < 1e-9);
        assert_eq!(r.tangent, 1200.0);
        // Further unloading past zero force opens the gap.
        let r =
            gasket_response(&props(), &coords(), &[0.0, 0.0, 0.0, 0.05, 0.0, 0.0], 0.2).unwrap();
        assert!(r.closure < 0.0);
        assert_eq!(r.force, 0.0);
        assert_eq!(r.tangent, 0.0);
    }

    #[test]
    fn sealing_flag() {
        // Initial length 1.0 > closed_gap 0.2 -> open.
        let r = gasket_response(&props(), &coords(), &[0.0; 6], 0.0).unwrap();
        assert!(!r.closed);
        // Close the gap to 0.1 by compressing 0.9.
        let r =
            gasket_response(&props(), &coords(), &[0.0, 0.0, 0.0, -0.9, 0.0, 0.0], 0.0).unwrap();
        assert!(r.closed);
        assert!((r.gap + 0.1).abs() < 1e-12);
    }

    #[test]
    fn initial_closure_from_thickness() {
        // Nodes 0.9 apart with thickness 1: initial closure 0.1.
        let c = [[0.0, 0.0, 0.0], [0.9, 0.0, 0.0]];
        let d = gasket_closure(&props(), &c, &[0.0; 6]).unwrap();
        assert!((d - 0.1).abs() < 1e-12);
    }

    #[test]
    fn rejects_bad_properties() {
        let mut p = props();
        p.loading_stiffness = 0.0;
        assert!(matches!(
            gasket_stiffness(&p, &coords()),
            Err(Elem3Error::InvalidGasket { .. })
        ));
        let mut p = props();
        p.thickness = -1.0;
        assert!(matches!(
            gasket_stiffness(&p, &coords()),
            Err(Elem3Error::InvalidGasket { .. })
        ));
        let mut p = props();
        p.closed_gap = 2.0;
        assert!(matches!(
            gasket_stiffness(&p, &coords()),
            Err(Elem3Error::InvalidGasket { .. })
        ));
        assert!(matches!(
            gasket_response(&props(), &coords(), &[0.0; 6], -1.0),
            Err(Elem3Error::InvalidGasket { .. })
        ));
    }
}
