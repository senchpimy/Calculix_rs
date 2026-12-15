//! Isoparametric shape functions and natural-coordinate domains.
//!
//! The node ordering is the one used by the INP decks (Abaqus/CalculiX
//! convention, the same as `../src/elements.f` reads into `kon`): corners
//! first, then the mid-side nodes in the order of the element edges.  The
//! shape functions are the standard isoparametric ones; the reference
//! coordinates are listed in [`reference_coords`] and are used by the unit
//! tests to check the Kronecker-delta property.
//!
//! `2D` elements are interpolated in their `(x, y)` plane; the `z` coordinate
//! of the query point is ignored (the INP convention for CPS/CPE/CAX
//! elements is `z = 0`).  `C3D8R`, `C3D20R`, `CPS4R`, ... use exactly the same
//! interpolation as their full-integration counterparts.

use ccx_model::ElementType;

/// The interpolation family of an element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ShapeKind {
    Tet4,
    Tet10,
    Wedge6,
    Wedge15,
    Hex8,
    Hex20,
    Tri3,
    Tri6,
    Quad4,
    Quad8,
}

/// Dimension in which the element is interpolated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Space {
    ThreeD,
    TwoD,
}

impl ShapeKind {
    /// Number of nodes of the interpolation.
    pub(crate) fn node_count(self) -> usize {
        use ShapeKind::*;
        match self {
            Tet4 => 4,
            Tet10 => 10,
            Wedge6 => 6,
            Wedge15 => 15,
            Hex8 => 8,
            Hex20 => 20,
            Tri3 => 3,
            Tri6 => 6,
            Quad4 => 4,
            Quad8 => 8,
        }
    }
}

/// Interpolation kind and space of a CalculiX element type.
///
/// Element types that are not continua (beams, shells, trusses, point
/// elements, membranes with arbitrary orientation) return `None`; the caller
/// reports a node outside the mesh when only such elements cover it.
pub(crate) fn shape_for(etype: &ElementType) -> Option<(ShapeKind, Space)> {
    use ElementType::*;
    use ShapeKind::*;
    let pair = match etype {
        C3D4 => (Tet4, Space::ThreeD),
        C3D10 => (Tet10, Space::ThreeD),
        C3D6 => (Wedge6, Space::ThreeD),
        C3D15 => (Wedge15, Space::ThreeD),
        C3D8 | C3D8R | C3D8I => (Hex8, Space::ThreeD),
        C3D20 | C3D20R => (Hex20, Space::ThreeD),
        CPS3 | CPE3 | CAX3 => (Tri3, Space::TwoD),
        CPS6 | CPE6 | CAX6 => (Tri6, Space::TwoD),
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R => (Quad4, Space::TwoD),
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R => (Quad8, Space::TwoD),
        _ => return None,
    };
    Some(pair)
}

/// Shape functions `N` and their derivatives `dN/dxi_j` at natural
/// coordinates `xi = (r, s, t)`.
///
/// The returned vectors are ordered like the element connectivity.
pub(crate) fn evaluate(kind: ShapeKind, xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    use ShapeKind::*;
    match kind {
        Tet4 => tet4(xi),
        Tet10 => tet10(xi),
        Wedge6 => wedge6(xi),
        Wedge15 => wedge15(xi),
        Hex8 => hex8(xi),
        Hex20 => hex20(xi),
        Tri3 => tri3(xi),
        Tri6 => tri6(xi),
        Quad4 => quad4(xi),
        Quad8 => quad8(xi),
    }
}

/// Reference (natural) coordinates of every node of an element, in the node
/// order of the connectivity.
#[cfg(test)]
pub(crate) fn reference_coords(kind: ShapeKind) -> Vec<[f64; 3]> {
    use ShapeKind::*;
    let mut out = Vec::new();
    match kind {
        Tet4 | Tet10 => {
            out.extend_from_slice(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]);
            if kind == Tet10 {
                out.extend_from_slice(&[
                    [0.5, 0.0, 0.0],
                    [0.5, 0.5, 0.0],
                    [0.0, 0.5, 0.0],
                    [0.0, 0.0, 0.5],
                    [0.5, 0.0, 0.5],
                    [0.0, 0.5, 0.5],
                ]);
            }
        }
        Wedge6 | Wedge15 => {
            out.extend_from_slice(&[
                [0.0, 0.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
            ]);
            if kind == Wedge15 {
                out.extend_from_slice(&[
                    [0.5, 0.0, -1.0],
                    [0.5, 0.5, -1.0],
                    [0.0, 0.5, -1.0],
                    [0.5, 0.0, 1.0],
                    [0.5, 0.5, 1.0],
                    [0.0, 0.5, 1.0],
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ]);
            }
        }
        Hex8 | Hex20 => {
            out.extend_from_slice(&[
                [-1.0, -1.0, -1.0],
                [1.0, -1.0, -1.0],
                [1.0, 1.0, -1.0],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0],
                [1.0, -1.0, 1.0],
                [1.0, 1.0, 1.0],
                [-1.0, 1.0, 1.0],
            ]);
            if kind == Hex20 {
                out.extend_from_slice(&[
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
                ]);
            }
        }
        Tri3 | Tri6 => {
            out.extend_from_slice(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
            if kind == Tri6 {
                out.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
            }
        }
        Quad4 | Quad8 => {
            out.extend_from_slice(&[
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ]);
            if kind == Quad8 {
                out.extend_from_slice(&[
                    [0.0, -1.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [-1.0, 0.0, 0.0],
                ]);
            }
        }
    }
    out
}

/// Starting points for the Newton iteration, tried in order.
pub(crate) fn seeds(kind: ShapeKind) -> &'static [[f64; 3]] {
    use ShapeKind::*;
    const WEDGE: [[f64; 3]; 3] = [
        [1.0 / 3.0, 1.0 / 3.0, 0.0],
        [1.0 / 3.0, 1.0 / 3.0, -0.5],
        [1.0 / 3.0, 1.0 / 3.0, 0.5],
    ];
    const TRI: [[f64; 3]; 2] = [[1.0 / 3.0, 1.0 / 3.0, 0.0], [0.25, 0.25, 0.0]];
    const TET: [[f64; 3]; 2] = [[0.25, 0.25, 0.25], [0.1, 0.1, 0.1]];
    const HEX: [[f64; 3]; 5] = [
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.5],
        [-0.5, -0.5, -0.5],
        [0.5, -0.5, 0.5],
        [-0.5, 0.5, -0.5],
    ];
    const QUAD: [[f64; 3]; 2] = [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0]];
    match kind {
        Tet4 => &TET[..],
        Tet10 => &TET[..],
        Wedge6 | Wedge15 => &WEDGE[..],
        Hex8 | Hex20 => &HEX[..],
        Tri3 | Tri6 => &TRI[..],
        Quad4 | Quad8 => &QUAD[..],
    }
}

/// How far (in natural coordinates) `xi` lies outside the element domain.
pub(crate) fn violation(kind: ShapeKind, xi: [f64; 3]) -> f64 {
    use ShapeKind::*;
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let v = match kind {
        Tet4 | Tet10 => (-r).max(-s).max(-t).max(r + s + t - 1.0),
        Wedge6 | Wedge15 => (-r).max(-s).max(r + s - 1.0).max(t.abs() - 1.0),
        Hex8 | Hex20 => r.abs().max(s.abs()).max(t.abs()) - 1.0,
        Tri3 | Tri6 => (-r).max(-s).max(r + s - 1.0),
        Quad4 | Quad8 => r.abs().max(s.abs()) - 1.0,
    };
    v.max(0.0)
}

// ---------------------------------------------------------------------------
// 3D shape functions
// ---------------------------------------------------------------------------

fn tet4(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let n = vec![1.0 - r - s - t, r, s, t];
    let dn = vec![
        [-1.0, -1.0, -1.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    (n, dn)
}

fn tet10(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let l = [1.0 - r - s - t, r, s, t];
    let dl = [
        [-1.0, -1.0, -1.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let mut n = Vec::with_capacity(10);
    let mut dn = Vec::with_capacity(10);
    for i in 0..4 {
        n.push(l[i] * (2.0 * l[i] - 1.0));
        dn.push(dl[i].map(|d| (4.0 * l[i] - 1.0) * d));
    }
    for (a, b) in [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)] {
        n.push(4.0 * l[a] * l[b]);
        dn.push(std::array::from_fn(|k| {
            4.0 * (l[a] * dl[b][k] + l[b] * dl[a][k])
        }));
    }
    (n, dn)
}

fn wedge6(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let om = 1.0 - t;
    let op = 1.0 + t;
    let l = 1.0 - r - s;
    let n = vec![
        l * om / 2.0,
        r * om / 2.0,
        s * om / 2.0,
        l * op / 2.0,
        r * op / 2.0,
        s * op / 2.0,
    ];
    let dn = vec![
        [-om / 2.0, -om / 2.0, -l / 2.0],
        [om / 2.0, 0.0, -r / 2.0],
        [0.0, om / 2.0, -s / 2.0],
        [-op / 2.0, -op / 2.0, l / 2.0],
        [op / 2.0, 0.0, r / 2.0],
        [0.0, op / 2.0, s / 2.0],
    ];
    (n, dn)
}

/// Convert partial derivatives with respect to `L1, L2, L3` (with
/// `L1 = 1 - r - s`, `L2 = r`, `L3 = s`) into derivatives with respect to
/// `(r, s)`, keeping the derivative with respect to `t`.
fn wedge15_derived(f: [f64; 3], dndt: f64) -> [f64; 3] {
    [-f[0] + f[1], -f[0] + f[2], dndt]
}

fn wedge15(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let l = [1.0 - r - s, r, s];
    let om = 1.0 - t;
    let op = 1.0 + t;
    let t2 = 1.0 - t * t;
    let mut n = Vec::with_capacity(15);
    let mut dn = Vec::with_capacity(15);

    // Bottom corners 1-3 and top corners 4-6.
    for (i, &li) in l.iter().enumerate() {
        let a = 2.0 * li * li - li;
        let da = 4.0 * li - 1.0;
        n.push(0.5 * a * om - 0.5 * li * t2);
        let mut f = [0.0; 3];
        f[i] = 0.5 * da * om - 0.5 * t2;
        dn.push(wedge15_derived(f, -0.5 * a + li * t));
    }
    for (i, &li) in l.iter().enumerate() {
        let a = 2.0 * li * li - li;
        let da = 4.0 * li - 1.0;
        n.push(0.5 * a * op - 0.5 * li * t2);
        let mut f = [0.0; 3];
        f[i] = 0.5 * da * op - 0.5 * t2;
        dn.push(wedge15_derived(f, 0.5 * a + li * t));
    }

    // Bottom mid-side nodes 7-9: 2 L_i L_j (1 - t).
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        n.push(2.0 * l[a] * l[b] * om);
        let mut f = [0.0; 3];
        f[a] = 2.0 * l[b] * om;
        f[b] = 2.0 * l[a] * om;
        dn.push(wedge15_derived(f, -2.0 * l[a] * l[b]));
    }
    // Top mid-side nodes 10-12: 2 L_i L_j (1 + t).
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        n.push(2.0 * l[a] * l[b] * op);
        let mut f = [0.0; 3];
        f[a] = 2.0 * l[b] * op;
        f[b] = 2.0 * l[a] * op;
        dn.push(wedge15_derived(f, 2.0 * l[a] * l[b]));
    }
    // Vertical mid-side nodes 13-15: L_i (1 - t^2).
    for (i, &li) in l.iter().enumerate() {
        n.push(li * t2);
        let mut f = [0.0; 3];
        f[i] = t2;
        dn.push(wedge15_derived(f, -2.0 * li * t));
    }
    (n, dn)
}

const HEX_SIGNS: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

fn hex8(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let mut n = Vec::with_capacity(8);
    let mut dn = Vec::with_capacity(8);
    for sg in HEX_SIGNS {
        let p = [
            1.0 + sg[0] * xi[0],
            1.0 + sg[1] * xi[1],
            1.0 + sg[2] * xi[2],
        ];
        n.push(p[0] * p[1] * p[2] / 8.0);
        dn.push([
            sg[0] * p[1] * p[2] / 8.0,
            p[0] * sg[1] * p[2] / 8.0,
            p[0] * p[1] * sg[2] / 8.0,
        ]);
    }
    (n, dn)
}

fn hex20(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s, t) = (xi[0], xi[1], xi[2]);
    let mut n = Vec::with_capacity(20);
    let mut dn = Vec::with_capacity(20);

    for sg in HEX_SIGNS {
        let p = [1.0 + sg[0] * r, 1.0 + sg[1] * s, 1.0 + sg[2] * t];
        let extra = sg[0] * r + sg[1] * s + sg[2] * t - 2.0;
        n.push(p[0] * p[1] * p[2] * extra / 8.0);
        dn.push([
            (sg[0] * p[1] * p[2] * extra + p[0] * p[1] * p[2] * sg[0]) / 8.0,
            (p[0] * sg[1] * p[2] * extra + p[0] * p[1] * p[2] * sg[1]) / 8.0,
            (p[0] * p[1] * sg[2] * extra + p[0] * p[1] * p[2] * sg[2]) / 8.0,
        ]);
    }

    // Nodes 9-16: horizontal mid-side nodes.  Exactly one of the two
    // transverse coordinates is quadratic, the other one and t are linear.
    let horiz = [
        (0.0, -1.0, -1.0),
        (1.0, 0.0, -1.0),
        (0.0, 1.0, -1.0),
        (-1.0, 0.0, -1.0),
        (0.0, -1.0, 1.0),
        (1.0, 0.0, 1.0),
        (0.0, 1.0, 1.0),
        (-1.0, 0.0, 1.0),
    ];
    for (rx, sy, tz) in horiz {
        let lt = 1.0 + tz * t;
        if rx == 0.0 {
            let ls = 1.0 + sy * s;
            n.push(0.25 * (1.0 - r * r) * ls * lt);
            dn.push([
                -0.5 * r * ls * lt,
                0.25 * (1.0 - r * r) * sy * lt,
                0.25 * (1.0 - r * r) * ls * tz,
            ]);
        } else {
            let lr = 1.0 + rx * r;
            n.push(0.25 * (1.0 - s * s) * lr * lt);
            dn.push([
                0.25 * (1.0 - s * s) * rx * lt,
                -0.5 * s * lr * lt,
                0.25 * (1.0 - s * s) * lr * tz,
            ]);
        }
    }

    // Nodes 17-20: vertical mid-side nodes, quadratic in t.
    let vert = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    for (rx, sy) in vert {
        let a = 1.0 + rx * r;
        let b = 1.0 + sy * s;
        let q = 1.0 - t * t;
        n.push(0.25 * q * a * b);
        dn.push([0.25 * q * rx * b, 0.25 * q * a * sy, -0.5 * t * a * b]);
    }

    (n, dn)
}

// ---------------------------------------------------------------------------
// 2D shape functions
// ---------------------------------------------------------------------------

fn tri3(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s) = (xi[0], xi[1]);
    let n = vec![1.0 - r - s, r, s];
    let dn = vec![[-1.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    (n, dn)
}

fn tri6(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s) = (xi[0], xi[1]);
    let l = [1.0 - r - s, r, s];
    let dl = [[-1.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let mut n = Vec::with_capacity(6);
    let mut dn = Vec::with_capacity(6);
    for i in 0..3 {
        n.push(l[i] * (2.0 * l[i] - 1.0));
        dn.push(dl[i].map(|d| (4.0 * l[i] - 1.0) * d));
    }
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        n.push(4.0 * l[a] * l[b]);
        dn.push(std::array::from_fn(|k| {
            4.0 * (l[a] * dl[b][k] + l[b] * dl[a][k])
        }));
    }
    (n, dn)
}

const QUAD_SIGNS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];

fn quad4(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s) = (xi[0], xi[1]);
    let mut n = Vec::with_capacity(4);
    let mut dn = Vec::with_capacity(4);
    for sg in QUAD_SIGNS {
        let a = 1.0 + sg[0] * r;
        let b = 1.0 + sg[1] * s;
        n.push(a * b / 4.0);
        dn.push([sg[0] * b / 4.0, a * sg[1] / 4.0, 0.0]);
    }
    (n, dn)
}

fn quad8(xi: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let (r, s) = (xi[0], xi[1]);
    let mut n = Vec::with_capacity(8);
    let mut dn = Vec::with_capacity(8);

    for sg in QUAD_SIGNS {
        let a = 1.0 + sg[0] * r;
        let b = 1.0 + sg[1] * s;
        let extra = sg[0] * r + sg[1] * s - 1.0;
        n.push(a * b * extra / 4.0);
        dn.push([
            (sg[0] * b * extra + a * b * sg[0]) / 4.0,
            (a * sg[1] * extra + a * b * sg[1]) / 4.0,
            0.0,
        ]);
    }

    // Mid-side nodes 5-8.
    let qr = 1.0 - r * r;
    let qs = 1.0 - s * s;
    n.push(0.5 * qr * (1.0 - s));
    dn.push([-r * (1.0 - s), -0.5 * qr, 0.0]);
    n.push(0.5 * qs * (1.0 + r));
    dn.push([0.5 * qs, -s * (1.0 + r), 0.0]);
    n.push(0.5 * qr * (1.0 + s));
    dn.push([-r * (1.0 + s), 0.5 * qr, 0.0]);
    n.push(0.5 * qs * (1.0 - r));
    dn.push([-0.5 * qs, -s * (1.0 - r), 0.0]);

    (n, dn)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shape_functions_are_a_partition_of_unity_and_are_kronecker_delta() {
        use ShapeKind::*;
        for kind in [
            Tet4, Tet10, Wedge6, Wedge15, Hex8, Hex20, Tri3, Tri6, Quad4, Quad8,
        ] {
            let refs = reference_coords(kind);
            assert_eq!(refs.len(), kind.node_count());
            for (node, &xi) in refs.iter().enumerate() {
                let (n, dn) = evaluate(kind, xi);
                assert_eq!(n.len(), kind.node_count());
                assert_eq!(dn.len(), kind.node_count());
                for (a, &na) in n.iter().enumerate() {
                    let expected = if a == node { 1.0 } else { 0.0 };
                    assert!(
                        (na - expected).abs() < 1e-12,
                        "{kind:?} node {node} shape {a} = {na} (expected {expected})"
                    );
                }
                for k in 0..3 {
                    let sum: f64 = dn.iter().map(|d| d[k]).sum();
                    assert!(
                        sum.abs() < 1e-12,
                        "{kind:?}: sum of derivatives in direction {k} = {sum}"
                    );
                }
            }
        }
    }

    #[test]
    fn reference_points_are_inside_their_domains() {
        for kind in [
            ShapeKind::Tet4,
            ShapeKind::Tet10,
            ShapeKind::Wedge6,
            ShapeKind::Wedge15,
            ShapeKind::Hex8,
            ShapeKind::Hex20,
        ] {
            for xi in reference_coords(kind) {
                assert_eq!(violation(kind, xi), 0.0, "{kind:?} at {xi:?}");
            }
        }
    }

    #[test]
    fn element_type_mapping_covers_the_contract() {
        use ccx_model::ElementType;
        for name in [
            "C3D4", "C3D6", "C3D8", "C3D10", "C3D15", "C3D20", "CPS3", "CPS4", "CPS6", "CPS8",
            "CPE3", "CPE4", "CPE6", "CPE8",
        ] {
            let etype = ElementType::parse(name);
            assert!(shape_for(&etype).is_some(), "{name} should be supported");
        }
        assert!(shape_for(&ElementType::parse("S4")).is_none());
        assert!(shape_for(&ElementType::parse("T3D2")).is_none());
    }
}
