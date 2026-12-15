//! `T3D3` — three-node quadratic truss.
//!
//! CalculiX expands `T3D3` into a 20-node brick (`src/elements.f`,
//! `src/gen3delem.f`) and inserts hinges in the end nodes, which makes it a
//! pure axial bar with a quadratic displacement interpolation. This module
//! implements the equivalent 1-D isoparametric bar.
//!
//! # Node numbering
//!
//! CalculiX writes the connectivity as `[end1, midside, end2]`
//! (`test/truss2.inp`: element `1, 1, 2, 3` spans nodes at `x = 0, 1, 2`,
//! so node 2 is the midside node and nodes 1 and 3 the ends). The same order
//! is used here: `coords3[0] = end1`, `coords3[1] = midside`,
//! `coords3[2] = end2`.
//!
//! # Stiffness
//!
//! With `xi in [-1, 1]`, `N_1 = xi(xi-1)/2`, `N_2 = 1-xi^2`,
//! `N_3 = xi(xi+1)/2` (in the order end1, end2, midside used by
//! [`ccx_fem::shape::line_shape`]),
//!
//! ```text
//! K = integral E A (dN/ds)^T (dN/ds) ds
//! ```
//!
//! where `s` is the arc length of the isoparametric axis
//! `x(xi)`; the local tangent `dx/ds` is used, so a curved bar (midside
//! node off the chord) is integrated along its own axis. The integral uses
//! a 3-point Gauss rule. For a straight bar with the midside node at
//! mid-length this is exactly
//!
//! ```text
//! K = E A / (3 L) * [[ 7, -8,  1],
//!                    [-8, 16, -8],
//!                    [ 1, -8,  7]]     (end1, midside, end2).
//! ```

use ccx_fem::quadrature;
use ccx_fem::shape::line_shape;

use crate::{ElemError, check_finite3};

/// Stiffness matrix (`9 x 9`, row-major) of a three-node quadratic bar.
///
/// `coords3` are the node coordinates in CalculiX order
/// `[end1, midside, end2]`; `area` is the cross-sectional area and `e`
/// Young's modulus. The local dof order is `u1x, u1y, u1z, u2x, ...`.
pub fn truss3_stiffness(coords3: &[[f64; 3]], area: f64, e: f64) -> Result<Vec<f64>, ElemError> {
    if coords3.len() != 3 {
        return Err(ElemError::NodeCount {
            etype: "T3D3".to_string(),
            expected: 3,
            got: coords3.len(),
        });
    }
    if !area.is_finite() || area <= 0.0 {
        return Err(ElemError::InvalidArea { area });
    }
    if !e.is_finite() || e <= 0.0 {
        return Err(ElemError::InvalidYoung { young: e });
    }
    check_finite3(coords3)?;

    // Chord direction from end1 to end2, used to detect an inverted or
    // non-monotonic mapping.
    let mut chord = [0.0; 3];
    for i in 0..3 {
        chord[i] = coords3[2][i] - coords3[0][i];
    }
    let chord_len = (chord[0] * chord[0] + chord[1] * chord[1] + chord[2] * chord[2]).sqrt();
    if !chord_len.is_finite() || chord_len <= 0.0 {
        return Err(ElemError::Degenerate(format!(
            "T3D3 end nodes coincide (length {chord_len})"
        )));
    }
    let chord = [
        chord[0] / chord_len,
        chord[1] / chord_len,
        chord[2] / chord_len,
    ];

    // Connectivity is [end1, midside, end2], shape functions are
    // [end1, end2, midside].
    let order = [0usize, 2, 1];
    let ndof = 9;
    let mut k = vec![0.0; ndof * ndof];
    let mut b = vec![0.0; ndof];
    for q in quadrature::line(3) {
        let u = q.point[0];
        let (_, d_ref) = line_shape(3, u);
        let mut dn = [0.0; 3];
        for (a, &src) in order.iter().enumerate() {
            dn[a] = d_ref[src];
        }
        // Tangent of the isoparametric axis at this Gauss point.
        let mut dx = [0.0; 3];
        for a in 0..3 {
            for i in 0..3 {
                dx[i] += dn[a] * coords3[a][i];
            }
        }
        let ds = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
        if !ds.is_finite() || ds <= 0.0 {
            return Err(ElemError::Degenerate(format!(
                "T3D3 has a zero axial Jacobian {ds}"
            )));
        }
        let tangent = [dx[0] / ds, dx[1] / ds, dx[2] / ds];
        let along = tangent[0] * chord[0] + tangent[1] * chord[1] + tangent[2] * chord[2];
        if along <= 0.0 {
            return Err(ElemError::Degenerate(format!(
                "T3D3 midside node reverses the axis (tangent.chord = {along})"
            )));
        }
        let scale = e * area * q.weight * ds;
        for a in 0..3 {
            for i in 0..3 {
                b[3 * a + i] = dn[a] * tangent[i] / ds;
            }
        }
        for i in 0..ndof {
            for j in 0..ndof {
                k[i * ndof + j] += scale * b[i] * b[j];
            }
        }
    }
    Ok(k)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(area: f64, e: f64, len: f64) -> Vec<f64> {
        let coords = [[0.0, 0.0, 0.0], [len / 2.0, 0.0, 0.0], [len, 0.0, 0.0]];
        truss3_stiffness(&coords, area, e).unwrap()
    }

    #[test]
    fn straight_bar_matches_closed_form() {
        let (ea, len) = (210_000.0 * 2.0, 3.0);
        let k = matrix(2.0, 210_000.0, len);
        // Exact quadratic bar in [end1, midside, end2] order.
        let expected = [[7.0, -8.0, 1.0], [-8.0, 16.0, -8.0], [1.0, -8.0, 7.0]];
        for a in 0..3 {
            for b in 0..3 {
                for i in 0..3 {
                    let want = if i == 0 {
                        expected[a][b] * ea / (3.0 * len)
                    } else {
                        0.0
                    };
                    let got = k[(3 * a + i) * 9 + (3 * b + i)];
                    assert!(
                        (got - want).abs() <= 1e-12 * want.abs().max(1.0),
                        "K[{a},{i};{b},{i}] = {got}, want {want}"
                    );
                }
            }
        }
    }

    #[test]
    fn rigid_translation_is_free() {
        let k = matrix(1.0, 1000.0, 2.0);
        for comp in 0..3 {
            let mut u = [0.0; 9];
            for a in 0..3 {
                u[3 * a + comp] = 1.0;
            }
            for i in 0..9 {
                let s: f64 = (0..9).map(|j| k[i * 9 + j] * u[j]).sum();
                assert!(s.abs() < 1e-9, "row {i} of K*u = {s}");
            }
        }
    }

    #[test]
    fn invalid_inputs() {
        assert!(matches!(
            truss3_stiffness(&[[0.0; 3]; 2], 1.0, 1.0),
            Err(ElemError::NodeCount { .. })
        ));
        let c = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert!(matches!(
            truss3_stiffness(&c, 0.0, 1.0),
            Err(ElemError::InvalidArea { .. })
        ));
        assert!(matches!(
            truss3_stiffness(&c, 1.0, -1.0),
            Err(ElemError::InvalidYoung { .. })
        ));
    }
}
