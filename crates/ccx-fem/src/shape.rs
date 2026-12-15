//! Isoparametric shape functions and their local (natural-coordinate)
//! derivatives for the element families supported by [`crate`].
//!
//! Node orderings follow CalculiX (`src/shape*.f`):
//!
//! * [`ShapeKind::Hex8`] / [`ShapeKind::Hex20`]: corners 1..8
//!   `(-1,-1,-1), (1,-1,-1), (1,1,-1), (-1,1,-1), (-1,-1,1), ...`;
//!   midside nodes 9:1-2, 10:2-3, 11:3-4, 12:4-1, 13:5-6, 14:6-7,
//!   15:7-8, 16:8-5, 17:1-5, 18:2-6, 19:3-7, 20:4-8.
//! * [`ShapeKind::Tet4`] / [`ShapeKind::Tet10`]: node 1 at the origin,
//!   nodes 2, 3, 4 at unit distance along xi, eta, zeta; midside nodes
//!   5:1-2, 6:2-3, 7:3-1, 8:1-4, 9:2-4, 10:3-4.
//! * [`ShapeKind::Wedge6`] / [`ShapeKind::Wedge15`]: triangular face
//!   `0 <= xi, eta`, `xi + eta <= 1` at `zeta = -1` and its translate at
//!   `zeta = +1`; midside nodes 7:1-2, 8:2-3, 9:3-1, 10:4-5, 11:5-6,
//!   12:6-4, 13:1-4, 14:2-5, 15:3-6.
//! * [`ShapeKind::Quad4`] / [`ShapeKind::Quad8`] / [`ShapeKind::Tri3`] /
//!   [`ShapeKind::Tri6`]: standard CCX 2D ordering (quad corners
//!   `(-1,-1), (1,-1), (1,1), (-1,1)`, midside 5:1-2 .. 8:4-1; triangle
//!   `0 <= xi, eta`, `xi + eta <= 1`).
//!
//! For 2D families the third natural coordinate `zeta` is ignored and the
//! third derivative is zero.

/// Supported shape-function families.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShapeKind {
    Hex8,
    Hex20,
    Tet4,
    Tet10,
    Wedge6,
    Wedge15,
    Quad4,
    Quad8,
    Tri3,
    Tri6,
}

impl ShapeKind {
    /// Number of nodes of the family.
    pub fn nnode(self) -> usize {
        match self {
            ShapeKind::Hex8 => 8,
            ShapeKind::Hex20 => 20,
            ShapeKind::Tet4 => 4,
            ShapeKind::Tet10 => 10,
            ShapeKind::Wedge6 => 6,
            ShapeKind::Wedge15 => 15,
            ShapeKind::Quad4 => 4,
            ShapeKind::Quad8 => 8,
            ShapeKind::Tri3 => 3,
            ShapeKind::Tri6 => 6,
        }
    }

    /// `true` for three-dimensional (solid) families.
    pub fn is_solid(self) -> bool {
        matches!(
            self,
            ShapeKind::Hex8
                | ShapeKind::Hex20
                | ShapeKind::Tet4
                | ShapeKind::Tet10
                | ShapeKind::Wedge6
                | ShapeKind::Wedge15
        )
    }
}

impl std::fmt::Display for ShapeKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = match self {
            ShapeKind::Hex8 => "Hex8",
            ShapeKind::Hex20 => "Hex20",
            ShapeKind::Tet4 => "Tet4",
            ShapeKind::Tet10 => "Tet10",
            ShapeKind::Wedge6 => "Wedge6",
            ShapeKind::Wedge15 => "Wedge15",
            ShapeKind::Quad4 => "Quad4",
            ShapeKind::Quad8 => "Quad8",
            ShapeKind::Tri3 => "Tri3",
            ShapeKind::Tri6 => "Tri6",
        };
        f.write_str(name)
    }
}

/// Values of the shape functions and their derivatives at one local point.
#[derive(Debug, Clone, PartialEq)]
pub struct ShapeValues {
    /// `n[a]` is the value of the shape function of local node `a`.
    pub n: Vec<f64>,
    /// `d[a] = [dN_a/dxi, dN_a/deta, dN_a/dzeta]`.
    pub d: Vec<[f64; 3]>,
}

impl ShapeValues {
    /// Number of nodes.
    pub fn len(&self) -> usize {
        self.n.len()
    }

    /// `true` when the family has no nodes (never happens in practice).
    pub fn is_empty(&self) -> bool {
        self.n.is_empty()
    }
}

/// Evaluate the shape functions of `kind` at `(xi, eta, zeta)`.
///
/// The returned derivatives are with respect to the natural coordinates
/// (for 2D families the third component is always zero).
pub fn evaluate(kind: ShapeKind, xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    match kind {
        ShapeKind::Hex8 => hex8(xi, eta, zeta),
        ShapeKind::Hex20 => hex20(xi, eta, zeta),
        ShapeKind::Tet4 => tet4(xi, eta, zeta),
        ShapeKind::Tet10 => tet10(xi, eta, zeta),
        ShapeKind::Wedge6 => wedge6(xi, eta, zeta),
        ShapeKind::Wedge15 => wedge15(xi, eta, zeta),
        ShapeKind::Quad4 => quad4(xi, eta),
        ShapeKind::Quad8 => quad8(xi, eta),
        ShapeKind::Tri3 => tri3(xi, eta),
        ShapeKind::Tri6 => tri6(xi, eta),
    }
}

/// Evaluate the shape functions into caller-owned scratch slices.
///
/// `n` and `d` must hold at least `kind.nnode()` entries.  This is the
/// allocation-free path used by the hot element routines; the hot families
/// are evaluated directly into the slices and the remaining families fall
/// back to [`evaluate`] plus a copy.
pub(crate) fn evaluate_into(
    kind: ShapeKind,
    xi: f64,
    eta: f64,
    zeta: f64,
    n: &mut [f64],
    d: &mut [[f64; 3]],
) {
    match kind {
        ShapeKind::Hex8 => hex8_into(xi, eta, zeta, n, d),
        ShapeKind::Hex20 => hex20_into(xi, eta, zeta, n, d),
        ShapeKind::Quad4 => quad4_into(xi, eta, n, d),
        ShapeKind::Quad8 => quad8_into(xi, eta, n, d),
        _ => {
            let sv = evaluate(kind, xi, eta, zeta);
            n[..sv.n.len()].copy_from_slice(&sv.n);
            d[..sv.d.len()].copy_from_slice(&sv.d);
        }
    }
}

/// Shape functions and local derivatives for the 8-node hexahedron.
pub fn hex8(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let mut n = vec![0.0; 8];
    let mut d = vec![[0.0; 3]; 8];
    hex8_into(xi, eta, zeta, &mut n, &mut d);
    ShapeValues { n, d }
}

fn hex8_into(xi: f64, eta: f64, zeta: f64, n: &mut [f64], d: &mut [[f64; 3]]) {
    let (omg, opg) = (1.0 - xi, 1.0 + xi);
    let (omh, oph) = (1.0 - eta, 1.0 + eta);
    let (omr, opr) = (1.0 - zeta, 1.0 + zeta);

    n[0] = omg * omh * omr / 8.0;
    n[1] = opg * omh * omr / 8.0;
    n[2] = opg * oph * omr / 8.0;
    n[3] = omg * oph * omr / 8.0;
    n[4] = omg * omh * opr / 8.0;
    n[5] = opg * omh * opr / 8.0;
    n[6] = opg * oph * opr / 8.0;
    n[7] = omg * oph * opr / 8.0;

    let dxi = [
        -omh * omr,
        omh * omr,
        oph * omr,
        -oph * omr,
        -omh * opr,
        omh * opr,
        oph * opr,
        -oph * opr,
    ];
    let deta = [
        -omg * omr,
        -opg * omr,
        opg * omr,
        omg * omr,
        -omg * opr,
        -opg * opr,
        opg * opr,
        omg * opr,
    ];
    let dzeta = [
        -omg * omh,
        -opg * omh,
        -opg * oph,
        -omg * oph,
        omg * omh,
        opg * omh,
        opg * oph,
        omg * oph,
    ];

    for a in 0..8 {
        d[a] = [dxi[a] / 8.0, deta[a] / 8.0, dzeta[a] / 8.0];
    }
}

/// Shape functions and local derivatives for the 20-node hexahedron
/// (transcribed from CalculiX `shape20h.f`).
pub fn hex20(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let mut n = vec![0.0; 20];
    let mut d = vec![[0.0; 3]; 20];
    hex20_into(xi, eta, zeta, &mut n, &mut d);
    ShapeValues { n, d }
}

fn hex20_into(xi: f64, eta: f64, zeta: f64, n: &mut [f64], d: &mut [[f64; 3]]) {
    let (omg, opg) = (1.0 - xi, 1.0 + xi);
    let (omh, oph) = (1.0 - eta, 1.0 + eta);
    let (omr, opr) = (1.0 - zeta, 1.0 + zeta);

    let tpgphpr = opg + oph + zeta;
    let tmgphpr = omg + oph + zeta;
    let tmgmhpr = omg + omh + zeta;
    let tpgmhpr = opg + omh + zeta;
    let tpgphmr = opg + oph - zeta;
    let tmgphmr = omg + oph - zeta;
    let tmgmhmr = omg + omh - zeta;
    let tpgmhmr = opg + omh - zeta;

    let omgopg = omg * opg / 4.0;
    let omhoph = omh * oph / 4.0;
    let omropr = omr * opr / 4.0;
    let omgmopg = (omg - opg) / 4.0;
    let omhmoph = (omh - oph) / 4.0;
    let omrmopr = (omr - opr) / 4.0;

    n[0] = -omg * omh * omr * tpgphpr / 8.0;
    n[1] = -opg * omh * omr * tmgphpr / 8.0;
    n[2] = -opg * oph * omr * tmgmhpr / 8.0;
    n[3] = -omg * oph * omr * tpgmhpr / 8.0;
    n[4] = -omg * omh * opr * tpgphmr / 8.0;
    n[5] = -opg * omh * opr * tmgphmr / 8.0;
    n[6] = -opg * oph * opr * tmgmhmr / 8.0;
    n[7] = -omg * oph * opr * tpgmhmr / 8.0;
    n[8] = omgopg * omh * omr;
    n[9] = omhoph * opg * omr;
    n[10] = omgopg * oph * omr;
    n[11] = omhoph * omg * omr;
    n[12] = omgopg * omh * opr;
    n[13] = omhoph * opg * opr;
    n[14] = omgopg * oph * opr;
    n[15] = omhoph * omg * opr;
    n[16] = omropr * omg * omh;
    n[17] = omropr * opg * omh;
    n[18] = omropr * opg * oph;
    n[19] = omropr * omg * oph;

    let dxi = [
        omh * omr * (tpgphpr - omg) / 8.0,
        (opg - tmgphpr) * omh * omr / 8.0,
        (opg - tmgmhpr) * oph * omr / 8.0,
        oph * omr * (tpgmhpr - omg) / 8.0,
        omh * opr * (tpgphmr - omg) / 8.0,
        (opg - tmgphmr) * omh * opr / 8.0,
        (opg - tmgmhmr) * oph * opr / 8.0,
        oph * opr * (tpgmhmr - omg) / 8.0,
        omgmopg * omh * omr,
        omhoph * omr,
        omgmopg * oph * omr,
        -omhoph * omr,
        omgmopg * omh * opr,
        omhoph * opr,
        omgmopg * oph * opr,
        -omhoph * opr,
        -omropr * omh,
        omropr * omh,
        omropr * oph,
        -omropr * oph,
    ];
    let deta = [
        omg * omr * (tpgphpr - omh) / 8.0,
        opg * omr * (tmgphpr - omh) / 8.0,
        opg * (oph - tmgmhpr) * omr / 8.0,
        omg * (oph - tpgmhpr) * omr / 8.0,
        omg * opr * (tpgphmr - omh) / 8.0,
        opg * opr * (tmgphmr - omh) / 8.0,
        opg * (oph - tmgmhmr) * opr / 8.0,
        omg * (oph - tpgmhmr) * opr / 8.0,
        -omgopg * omr,
        omhmoph * opg * omr,
        omgopg * omr,
        omhmoph * omg * omr,
        -omgopg * opr,
        omhmoph * opg * opr,
        omgopg * opr,
        omhmoph * omg * opr,
        -omropr * omg,
        -omropr * opg,
        omropr * opg,
        omropr * omg,
    ];
    let dzeta = [
        omg * omh * (tpgphpr - omr) / 8.0,
        opg * omh * (tmgphpr - omr) / 8.0,
        opg * oph * (tmgmhpr - omr) / 8.0,
        omg * oph * (tpgmhpr - omr) / 8.0,
        omg * omh * (opr - tpgphmr) / 8.0,
        opg * omh * (opr - tmgphmr) / 8.0,
        opg * oph * (opr - tmgmhmr) / 8.0,
        omg * oph * (opr - tpgmhmr) / 8.0,
        -omgopg * omh,
        -omhoph * opg,
        -omgopg * oph,
        -omhoph * omg,
        omgopg * omh,
        omhoph * opg,
        omgopg * oph,
        omhoph * omg,
        omrmopr * omg * omh,
        omrmopr * opg * omh,
        omrmopr * opg * oph,
        omrmopr * omg * oph,
    ];

    for a in 0..20 {
        d[a] = [dxi[a], deta[a], dzeta[a]];
    }
}

/// Shape functions and local derivatives for the 4-node tetrahedron.
pub fn tet4(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let n = vec![1.0 - xi - eta - zeta, xi, eta, zeta];
    let d = vec![
        [-1.0, -1.0, -1.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    ShapeValues { n, d }
}

/// Shape functions and local derivatives for the 10-node tetrahedron
/// (transcribed from CalculiX `shape10tet.f`).
pub fn tet10(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let a = 1.0 - xi - eta - zeta;
    let n = vec![
        (2.0 * a - 1.0) * a,
        xi * (2.0 * xi - 1.0),
        eta * (2.0 * eta - 1.0),
        zeta * (2.0 * zeta - 1.0),
        4.0 * xi * a,
        4.0 * xi * eta,
        4.0 * eta * a,
        4.0 * zeta * a,
        4.0 * xi * zeta,
        4.0 * eta * zeta,
    ];
    let dxi = vec![
        1.0 - 4.0 * a,
        4.0 * xi - 1.0,
        0.0,
        0.0,
        4.0 * (a - xi),
        4.0 * eta,
        -4.0 * eta,
        -4.0 * zeta,
        4.0 * zeta,
        0.0,
    ];
    let deta = vec![
        1.0 - 4.0 * a,
        0.0,
        4.0 * eta - 1.0,
        0.0,
        -4.0 * xi,
        4.0 * xi,
        4.0 * (a - eta),
        -4.0 * zeta,
        0.0,
        4.0 * zeta,
    ];
    let dzeta = vec![
        1.0 - 4.0 * a,
        0.0,
        0.0,
        4.0 * zeta - 1.0,
        -4.0 * xi,
        0.0,
        -4.0 * eta,
        4.0 * (a - zeta),
        4.0 * xi,
        4.0 * eta,
    ];
    let d = (0..10).map(|a| [dxi[a], deta[a], dzeta[a]]).collect();
    ShapeValues { n, d }
}

/// Shape functions and local derivatives for the 6-node wedge
/// (transcribed from CalculiX `shape6w.f`).
pub fn wedge6(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let a = 1.0 - xi - eta;
    let (omr, opr) = (1.0 - zeta, 1.0 + zeta);
    let n = vec![
        0.5 * a * omr,
        0.5 * xi * omr,
        0.5 * eta * omr,
        0.5 * a * opr,
        0.5 * xi * opr,
        0.5 * eta * opr,
    ];
    let dxi = [-0.5 * omr, 0.5 * omr, 0.0, -0.5 * opr, 0.5 * opr, 0.0];
    let deta = [-0.5 * omr, 0.0, 0.5 * omr, -0.5 * opr, 0.0, 0.5 * opr];
    let dzeta = [
        -0.5 * a,
        -0.5 * xi,
        -0.5 * eta,
        0.5 * a,
        0.5 * xi,
        0.5 * eta,
    ];
    let d = (0..6).map(|a| [dxi[a], deta[a], dzeta[a]]).collect();
    ShapeValues { n, d }
}

/// Shape functions and local derivatives for the 15-node wedge
/// (transcribed from CalculiX `shape15w.f`).
pub fn wedge15(xi: f64, eta: f64, zeta: f64) -> ShapeValues {
    let a = 1.0 - xi - eta;
    let (omr, opr) = (1.0 - zeta, 1.0 + zeta);
    let n = vec![
        -0.5 * a * omr * (2.0 * xi + 2.0 * eta + zeta),
        0.5 * xi * omr * (2.0 * xi - 2.0 - zeta),
        0.5 * eta * omr * (2.0 * eta - 2.0 - zeta),
        -0.5 * a * opr * (2.0 * xi + 2.0 * eta - zeta),
        0.5 * xi * opr * (2.0 * xi - 2.0 + zeta),
        0.5 * eta * opr * (2.0 * eta - 2.0 + zeta),
        2.0 * xi * a * omr,
        2.0 * xi * eta * omr,
        2.0 * eta * a * omr,
        2.0 * xi * a * opr,
        2.0 * xi * eta * opr,
        2.0 * eta * a * opr,
        a * (1.0 - zeta * zeta),
        xi * (1.0 - zeta * zeta),
        eta * (1.0 - zeta * zeta),
    ];

    let dxi = vec![
        0.5 * omr * (4.0 * xi + 4.0 * eta + zeta - 2.0),
        0.5 * omr * (4.0 * xi - zeta - 2.0),
        0.0,
        0.5 * opr * (4.0 * xi + 4.0 * eta - zeta - 2.0),
        0.5 * opr * (4.0 * xi + zeta - 2.0),
        0.0,
        2.0 * omr * (1.0 - 2.0 * xi - eta),
        2.0 * eta * omr,
        -2.0 * eta * omr,
        2.0 * opr * (1.0 - 2.0 * xi - eta),
        2.0 * eta * opr,
        -2.0 * eta * opr,
        -(1.0 - zeta * zeta),
        1.0 - zeta * zeta,
        0.0,
    ];
    let deta = vec![
        0.5 * omr * (4.0 * xi + 4.0 * eta + zeta - 2.0),
        0.0,
        0.5 * omr * (4.0 * eta - zeta - 2.0),
        0.5 * opr * (4.0 * xi + 4.0 * eta - zeta - 2.0),
        0.0,
        0.5 * opr * (4.0 * eta + zeta - 2.0),
        -2.0 * xi * omr,
        2.0 * xi * omr,
        2.0 * omr * (1.0 - xi - 2.0 * eta),
        -2.0 * xi * opr,
        2.0 * xi * opr,
        2.0 * opr * (1.0 - xi - 2.0 * eta),
        -(1.0 - zeta * zeta),
        0.0,
        1.0 - zeta * zeta,
    ];
    let dzeta = vec![
        a * (xi + eta + zeta - 0.5),
        xi * (-xi + zeta + 0.5),
        eta * (-eta + zeta + 0.5),
        a * (-xi - eta + zeta + 0.5),
        xi * (xi + zeta - 0.5),
        eta * (eta + zeta - 0.5),
        -2.0 * xi * a,
        -2.0 * xi * eta,
        -2.0 * eta * a,
        2.0 * xi * a,
        2.0 * xi * eta,
        2.0 * eta * a,
        -2.0 * a * zeta,
        -2.0 * xi * zeta,
        -2.0 * eta * zeta,
    ];
    let d = (0..15).map(|a| [dxi[a], deta[a], dzeta[a]]).collect();
    ShapeValues { n, d }
}

/// Shape functions and local derivatives for the 4-node quadrilateral.
pub fn quad4(xi: f64, eta: f64) -> ShapeValues {
    let mut n = vec![0.0; 4];
    let mut d = vec![[0.0; 3]; 4];
    quad4_into(xi, eta, &mut n, &mut d);
    ShapeValues { n, d }
}

fn quad4_into(xi: f64, eta: f64, n: &mut [f64], d: &mut [[f64; 3]]) {
    let (xip, xim) = (1.0 + xi, 1.0 - xi);
    let (etp, etm) = (1.0 + eta, 1.0 - eta);
    n[0] = xim * etm / 4.0;
    n[1] = xip * etm / 4.0;
    n[2] = xip * etp / 4.0;
    n[3] = xim * etp / 4.0;
    let dxi = [-etm / 4.0, etm / 4.0, etp / 4.0, -etp / 4.0];
    let deta = [-xim / 4.0, -xip / 4.0, xip / 4.0, xim / 4.0];
    for a in 0..4 {
        d[a] = [dxi[a], deta[a], 0.0];
    }
}

/// Shape functions and local derivatives for the 8-node quadrilateral
/// (transcribed from CalculiX `shape8q.f`).
pub fn quad8(xi: f64, eta: f64) -> ShapeValues {
    let mut n = vec![0.0; 8];
    let mut d = vec![[0.0; 3]; 8];
    quad8_into(xi, eta, &mut n, &mut d);
    ShapeValues { n, d }
}

fn quad8_into(xi: f64, eta: f64, n: &mut [f64], d: &mut [[f64; 3]]) {
    let (xip, xim) = (1.0 + xi, 1.0 - xi);
    let (etp, etm) = (1.0 + eta, 1.0 - eta);
    let xim2 = xip * xim;
    let etm2 = etp * etm;
    let xipet = xi + eta;
    let ximet = xi - eta;

    n[0] = xim * etm * (-xipet - 1.0) / 4.0;
    n[1] = xip * etm * (ximet - 1.0) / 4.0;
    n[2] = xip * etp * (xipet - 1.0) / 4.0;
    n[3] = xim * etp * (-ximet - 1.0) / 4.0;
    n[4] = xim2 * etm / 2.0;
    n[5] = xip * etm2 / 2.0;
    n[6] = xim2 * etp / 2.0;
    n[7] = xim * etm2 / 2.0;
    let dxi = [
        etm * (xi + xipet) / 4.0,
        etm * (xi + ximet) / 4.0,
        etp * (xi + xipet) / 4.0,
        etp * (xi + ximet) / 4.0,
        -xi * etm,
        etm2 / 2.0,
        -xi * etp,
        -etm2 / 2.0,
    ];
    let deta = [
        xim * (eta + xipet) / 4.0,
        xip * (eta - ximet) / 4.0,
        xip * (eta + xipet) / 4.0,
        xim * (eta - ximet) / 4.0,
        -xim2 / 2.0,
        -eta * xip,
        xim2 / 2.0,
        -eta * xim,
    ];
    for a in 0..8 {
        d[a] = [dxi[a], deta[a], 0.0];
    }
}

/// Shape functions and local derivatives for the 3-node triangle.
pub fn tri3(xi: f64, eta: f64) -> ShapeValues {
    let n = vec![1.0 - xi - eta, xi, eta];
    let d = vec![[-1.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    ShapeValues { n, d }
}

/// Shape functions and local derivatives for the 6-node triangle
/// (transcribed from CalculiX `shape6tri.f`).
pub fn tri6(xi: f64, eta: f64) -> ShapeValues {
    let c1 = 1.0 - xi - eta;
    let n = vec![
        2.0 * (0.5 - xi - eta) * c1,
        xi * (2.0 * xi - 1.0),
        eta * (2.0 * eta - 1.0),
        4.0 * xi * c1,
        4.0 * xi * eta,
        4.0 * eta * c1,
    ];
    let dxi = [
        4.0 * (xi + eta) - 3.0,
        4.0 * xi - 1.0,
        0.0,
        4.0 * (c1 - xi),
        4.0 * eta,
        -4.0 * eta,
    ];
    let deta = [
        4.0 * (xi + eta) - 3.0,
        0.0,
        4.0 * eta - 1.0,
        -4.0 * xi,
        4.0 * xi,
        4.0 * (c1 - eta),
    ];
    let d = (0..6).map(|a| [dxi[a], deta[a], 0.0]).collect();
    ShapeValues { n, d }
}

/// Shape functions of a 2- or 3-node line element used for edge loads.
///
/// The node order is `[end1, end2]` or `[end1, end2, mid]`, corresponding to
/// natural coordinates `u = -1, +1, 0` (CalculiX order).
pub fn line_shape(nnode: usize, u: f64) -> (Vec<f64>, Vec<f64>) {
    if nnode == 2 {
        (vec![(1.0 - u) / 2.0, (1.0 + u) / 2.0], vec![-0.5, 0.5])
    } else {
        (
            vec![u * (u - 1.0) / 2.0, u * (u + 1.0) / 2.0, 1.0 - u * u],
            vec![u - 0.5, u + 0.5, -2.0 * u],
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_partition_of_unity(kind: ShapeKind, pts: &[[f64; 3]]) {
        let n = kind.nnode();
        for p in pts {
            let sv = evaluate(kind, p[0], p[1], p[2]);
            assert_eq!(sv.n.len(), n);
            assert_eq!(sv.d.len(), n);
            let sum: f64 = sv.n.iter().sum();
            assert!((sum - 1.0).abs() < 1e-12, "{kind}: sum N = {sum}");
            for c in 0..3 {
                let dsum: f64 = sv.d.iter().map(|d| d[c]).sum();
                assert!(dsum.abs() < 1e-12, "{kind}: sum dN/dx{c} = {dsum}");
            }
        }
    }

    #[test]
    fn partition_of_unity() {
        let pts3 = [[0.0, 0.0, 0.0], [0.3, -0.2, 0.4], [-0.7, 0.65, -0.1]];
        for kind in [
            ShapeKind::Hex8,
            ShapeKind::Hex20,
            ShapeKind::Tet4,
            ShapeKind::Tet10,
            ShapeKind::Wedge6,
            ShapeKind::Wedge15,
        ] {
            assert_partition_of_unity(kind, &pts3);
        }
        let pts2 = [[0.0, 0.0, 0.0], [0.25, -0.4, 0.0], [0.3, 0.2, 0.0]];
        for kind in [
            ShapeKind::Quad4,
            ShapeKind::Quad8,
            ShapeKind::Tri3,
            ShapeKind::Tri6,
        ] {
            assert_partition_of_unity(kind, &pts2);
        }
    }

    #[test]
    fn nodal_delta_property() {
        // Local coordinates of the nodes of each family.
        let hex_nodes = [
            [-1.0, -1.0, -1.0],
            [1.0, -1.0, -1.0],
            [1.0, 1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
            [1.0, -1.0, 1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0],
        ];
        for (a, p) in hex_nodes.iter().enumerate() {
            let sv = evaluate(ShapeKind::Hex8, p[0], p[1], p[2]);
            for (b, &value) in sv.n.iter().enumerate() {
                let want = if a == b { 1.0 } else { 0.0 };
                assert!((value - want).abs() < 1e-14);
            }
        }
        let tet_nodes = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        for (a, p) in tet_nodes.iter().enumerate() {
            let sv = evaluate(ShapeKind::Tet4, p[0], p[1], p[2]);
            for (b, &value) in sv.n.iter().enumerate() {
                let want = if a == b { 1.0 } else { 0.0 };
                assert!((value - want).abs() < 1e-14);
            }
        }
        let quad_nodes = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        for (a, p) in quad_nodes.iter().enumerate() {
            let sv = evaluate(ShapeKind::Quad4, p[0], p[1], 0.0);
            for (b, &value) in sv.n.iter().enumerate() {
                let want = if a == b { 1.0 } else { 0.0 };
                assert!((value - want).abs() < 1e-14);
            }
        }
        let tri_nodes = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        for (a, p) in tri_nodes.iter().enumerate() {
            let sv = evaluate(ShapeKind::Tri3, p[0], p[1], 0.0);
            for (b, &value) in sv.n.iter().enumerate() {
                let want = if a == b { 1.0 } else { 0.0 };
                assert!((value - want).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn quadratic_mid_nodes() {
        // Midside nodes of the 20-node brick.
        let mids = [
            [0.0, -1.0, -1.0],
            [1.0, 0.0, -1.0],
            [0.0, 1.0, -1.0],
            [-1.0, 0.0, -1.0],
            [0.0, -1.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [-1.0, 0.0, 1.0],
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ];
        for (i, p) in mids.iter().enumerate() {
            let sv = evaluate(ShapeKind::Hex20, p[0], p[1], p[2]);
            let a = i + 8;
            assert!((sv.n[a] - 1.0).abs() < 1e-13, "mid node {}", a + 1);
        }
        // Midside nodes of the 15-node wedge.
        let wmids = [
            [0.5, 0.0, -1.0],
            [0.5, 0.5, -1.0],
            [0.0, 0.5, -1.0],
            [0.5, 0.0, 1.0],
            [0.5, 0.5, 1.0],
            [0.0, 0.5, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        for (i, p) in wmids.iter().enumerate() {
            let sv = evaluate(ShapeKind::Wedge15, p[0], p[1], p[2]);
            let a = i + 6;
            assert!((sv.n[a] - 1.0).abs() < 1e-13, "wedge mid node {}", a + 1);
        }
    }

    #[test]
    fn line_partition() {
        for u in [-1.0, -0.3, 0.0, 0.6, 1.0] {
            let (n2, _) = line_shape(2, u);
            assert!((n2.iter().sum::<f64>() - 1.0).abs() < 1e-14);
            let (n3, _) = line_shape(3, u);
            assert!((n3.iter().sum::<f64>() - 1.0).abs() < 1e-14);
        }
    }
}
