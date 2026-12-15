//! Branch joint/split loss coefficients of `src/zeta_calc.f`.
//!
//! The three branch families (Genium, Idel'chik 1 and Idel'chik 2) take the
//! *volumetric* flows of the main pipe and of both legs and return the loss
//! coefficient of one leg.  The caller evaluates the densities and the leg
//! flow equations.

use crate::network_laws::{ident, interpolate};

/// Branch family and orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchKind {
    /// `REBRJG`: Genium joint.
    JointGe,
    /// `REBRJI1`: Idel'chik 1 joint.
    JointIdelchik1,
    /// `REBRJI2`: Idel'chik 2 joint.
    JointIdelchik2,
    /// `REBRSG`: Genium split.
    SplitGe,
    /// `REBRSI1`: Idel'chik 1 split.
    SplitIdelchik1,
    /// `REBRSI2`: Idel'chik 2 split.
    SplitIdelchik2,
}

/// Areas and angles of one branch element (`prop(index+4..8)`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BranchGeometry {
    /// Main-pipe area `A0`.
    pub area0: f64,
    /// Leg 1 area `A1`.
    pub area1: f64,
    /// Leg 2 area `A2`.
    pub area2: f64,
    /// Leg 1 angle (degrees).
    pub alpha1: f64,
    /// Leg 2 angle (degrees).
    pub alpha2: f64,
}

const XANG: [f64; 11] = [
    0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0,
];
const YANG: [f64; 11] = [
    62.0, 62.0, 61.0, 61.0, 58.0, 52.0, 40.0, 36.0, 34.0, 33.0, 32.5,
];

const TA2A0: [f64; 12] = [
    0.0, 0.16, 0.20, 0.25, 0.29, 0.31, 0.33, 0.35, 0.4, 0.6, 0.8, 1.0,
];
const TAFAKT: [f64; 12] = [
    1.0, 1.0, 0.99, 0.95, 0.90, 0.85, 0.80, 0.78, 0.75, 0.70, 0.65, 0.60,
];

// KBTAB(6,7): x = a2/a0 in {0, 0.1, 0.2, 0.33, 0.5}, y = alpha2 in
// {0, 15, 30, 45, 60, 90}.
const KB_X: [f64; 5] = [0.0, 0.1, 0.2, 0.33, 0.5];
const KB_Y: [f64; 6] = [0.0, 15.0, 30.0, 45.0, 60.0, 90.0];
const KBTAB: [[f64; 5]; 6] = [
    [0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.1],
    [0.0, 0.0, 0.1, 0.2, 0.25],
];

// KSTAB(6,6): x = a2/a0 in {0, 0.1, 0.2, 0.33, 0.5}, y = alpha2 in
// {0, 15, 30, 45, 60}.
const KS_X: [f64; 5] = [0.0, 0.1, 0.2, 0.33, 0.5];
const KS_Y: [f64; 5] = [0.0, 15.0, 30.0, 45.0, 60.0];
const KSTAB: [[f64; 5]; 5] = [
    [0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.14, 0.40],
    [0.0, 0.0, 0.0, 0.17, 0.40],
    [0.0, 0.05, 0.14, 0.14, 0.30],
    [0.0, 0.0, 0.0, 0.10, 0.25],
];

// Z90TAB(6,13): x = a2/a0 in {0, .03, .05, .1, .2, .3, .4, .5, .6, .7,
// .8, 1}, y = V2/V0 in {.06, .10, .20, .33, .50}.
const Z90_X: [f64; 12] = [0.0, 0.03, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0];
const Z90_Y: [f64; 5] = [0.06, 0.10, 0.20, 0.33, 0.50];
const Z90TAB: [[f64; 12]; 5] = [
    [
        0.02, 0.05, 0.08, 0.08, 0.07, 0.01, -0.15, 1.0e9, 1.0e9, 1.0e9, 1.0e9, 1.0e9,
    ],
    [
        0.04, 0.08, 0.10, 0.20, 0.26, 0.20, 0.05, -0.13, 1.0e9, 1.0e9, 1.0e9, 1.0e9,
    ],
    [
        0.08, 0.12, 0.18, 0.25, 0.34, 0.32, 0.26, 0.16, 0.02, -0.14, 1.0e9, 1.0e9,
    ],
    [
        0.45, 0.50, 0.52, 0.59, 0.66, 0.64, 0.62, 0.58, 0.44, 0.27, 0.08, -0.34,
    ],
    [
        1.00, 1.04, 1.06, 1.16, 1.25, 1.25, 1.22, 1.10, 0.88, 0.70, 0.45, 0.0,
    ],
];

/// Linear interpolation with the end clamping of `onedint`.
fn linear(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    interpolate(xs, ys, x)
}

/// Bilinear interpolation of a row-major `[y][x]` table.
fn interp2<const W: usize>(xs: &[f64], ys: &[f64], z: &[[f64; W]], px: f64, py: f64) -> f64 {
    let x = ident(xs, px);
    let y = ident(ys, py);
    let (x0, x1, tx) = if x == 0 {
        (0, 0, 0.0)
    } else if x >= xs.len() {
        (xs.len() - 1, xs.len() - 1, 0.0)
    } else {
        (x - 1, x, (px - xs[x - 1]) / (xs[x] - xs[x - 1]))
    };
    let (y0, y1, ty) = if y == 0 {
        (0, 0, 0.0)
    } else if y >= ys.len() {
        (ys.len() - 1, ys.len() - 1, 0.0)
    } else {
        (y - 1, y, (py - ys[y - 1]) / (ys[y] - ys[y - 1]))
    };
    (1.0 - tx) * (1.0 - ty) * z[y0][x0]
        + tx * (1.0 - ty) * z[y0][x1]
        + (1.0 - tx) * ty * z[y1][x0]
        + tx * ty * z[y1][x1]
}

/// Double-quadratic interpolation of `onedint` (`IART = 2`), used for the
/// Genium angle table.
fn quadratic(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let ne = xs.len();
    if ne < 3 {
        return linear(xs, ys, x);
    }
    let mut l = ne;
    for (i, &xi) in xs.iter().enumerate() {
        if x < xi {
            l = i + 1;
            break;
        }
    }
    if l == ne {
        // Linear extrapolation beyond the last point.
        let i = ne - 1;
        let slope = (ys[i] - ys[i - 1]) / (xs[i] - xs[i - 1]);
        return ys[i] + slope * (x - xs[i]);
    }
    if l == 1 {
        let slope = (ys[1] - ys[0]) / (xs[1] - xs[0]);
        return ys[0] + slope * (x - xs[0]);
    }
    let eq = |xx: f64, xu: f64, xz: f64, yu: f64, yz: f64| {
        yu + yu * (xx - xu) / xu + ((yz - yu) / (xz - xu) - yu / xu) * (xx - xu) * xx / xz
    };
    if l == 2 {
        let xo = xs[1];
        return ys[1] + eq(x - xo, xs[0] - xo, xs[2] - xo, ys[0] - ys[1], ys[2] - ys[1]);
    }
    let xo = xs[l - 2];
    let xu = xs[l - 3] - xo;
    let xz = xs[l - 1] - xo;
    let xd = xs[l] - xo;
    let yo = ys[l - 2];
    let yu = ys[l - 3] - yo;
    let yz = ys[l - 1] - yo;
    let yd = ys[l] - yo;
    let zw1 = eq(x - xo, xu, xz, yu, yz);
    let eqd = |xx: f64| yz * xx / xz + (yd / xd - yz / xz) * xx * (xx - xz) / (xd - xz);
    zw1 + (eqd(x - xo) - zw1) * (x - xo) / xz + yo
}

/// Loss coefficient of one branch leg (`src/zeta_calc.f`, `REBR*`).
///
/// `v0`, `v1` and `v2` are the absolute volumetric flows of the main pipe and
/// of the two legs.  `leg` is `1` or `2`.
pub fn branch_zeta(
    kind: BranchKind,
    geometry: &BranchGeometry,
    leg: usize,
    v0: f64,
    v1: f64,
    v2: f64,
) -> f64 {
    let a0 = geometry.area0;
    let a1 = geometry.area1;
    let a2 = geometry.area2;
    let alpha1 = geometry.alpha1;
    let alpha2 = geometry.alpha2;
    let a0a1 = a0 / a1;
    let a0a2 = a0 / a2;
    let a2a0 = 1.0 / a0a2;
    let v1v0 = if v0 > 0.0 { v1 / v0 } else { 0.0 };
    let v2v0 = if v0 > 0.0 { v2 / v0 } else { 0.0 };
    let w0w1 = if v1v0 > 0.0 && a0a1 > 0.0 {
        1.0 / (v1v0 * a0a1)
    } else {
        0.0
    };
    let w0w2 = if v2v0 > 0.0 && a0a2 > 0.0 {
        1.0 / (v2v0 * a0a2)
    } else {
        0.0
    };
    let pi = std::f64::consts::PI;
    let leg1 = leg == 1;
    let zeta = match kind {
        BranchKind::JointGe => {
            let ang1s = (1.41 - 0.00594 * alpha1) * alpha1 * pi / 180.0;
            let ang2s = (1.41 - 0.00594 * alpha2) * alpha2 * pi / 180.0;
            let zetlin =
                2.0 * (v1v0 * v1v0 * a0a1 * ang1s.cos() + v2v0 * v2v0 * a0a2 * ang2s.cos());
            if leg1 {
                let lam10 = quadratic(&XANG, &YANG, alpha1);
                (lam10 / 64.0 * (v1v0 * a0a1).powi(2) - zetlin + 1.0) * w0w1 * w0w1
            } else {
                let lam20 = quadratic(&XANG, &YANG, alpha2);
                (lam20 / 64.0 * (v2v0 * a0a2).powi(2) - zetlin + 1.0) * w0w2 * w0w2
            }
        }
        BranchKind::SplitGe => {
            if leg1 {
                let ang1s = (1.41 - 0.00594 * alpha1) * alpha1 * pi / 180.0;
                let (lam11, lam12) = if alpha1 <= 22.5 {
                    (
                        0.0712 * alpha1.powf(0.7041) + 0.37,
                        0.0592 * alpha1.powf(0.7029) + 0.37,
                    )
                } else {
                    (1.0, 0.9)
                };
                let value = lam11 + (2.0 * lam12 - lam11) * (v1v0 * a0a1).powi(2)
                    - 2.0 * lam12 * v1v0 * a0a1 * ang1s.cos();
                value * w0w1 * w0w1
            } else {
                let ang2s = (1.41 - 0.00594 * alpha2) * alpha2 * pi / 180.0;
                let (lam21, lam22) = if alpha2 <= 22.5 {
                    (
                        0.0712 * alpha2.powf(0.7041) + 0.37,
                        0.0592 * alpha2.powf(0.7029) + 0.37,
                    )
                } else {
                    (1.0, 0.9)
                };
                let value = lam21 + (2.0 * lam22 - lam21) * (v2v0 * a0a2).powi(2)
                    - 2.0 * lam22 * v2v0 * a0a2 * ang2s.cos();
                value * w0w2 * w0w2
            }
        }
        BranchKind::JointIdelchik1 => {
            let c = (alpha2 * pi / 180.0).cos();
            let z1_60 = 1.0 - v1v0 * v1v0 - a0a2 * v2v0 * v2v0;
            if alpha2 < 60.0 {
                if leg1 {
                    (1.0 - v1v0 * v1v0 - 2.0 * a0a2 * v2v0 * v2v0 * c) * w0w1 * w0w1
                } else {
                    (1.0 - v1v0 * v1v0 - 2.0 * a0a2 * v2v0 * v2v0 * c + (a0a2 * v2v0).powi(2)
                        - v1v0 * v1v0)
                        * w0w2
                        * w0w2
                }
            } else if alpha2 == 60.0 {
                if leg1 {
                    z1_60 * w0w1 * w0w1
                } else {
                    (z1_60 + (a0a2 * v2v0).powi(2) - v1v0 * v1v0) * w0w2 * w0w2
                }
            } else if alpha2 < 90.0 {
                let z1_90 = (1.55 - v2v0) * v2v0;
                if leg1 {
                    (z1_60 + (z1_90 - z1_60) * (alpha2 - 60.0) / 30.0) * w0w1 * w0w1
                } else {
                    let z2_60 = z1_60 + (a0a2 * v2v0).powi(2) - v1v0 * v1v0;
                    let afakt = linear(&TA2A0, &TAFAKT, a2a0);
                    let z2_90 = afakt * (1.0 + (a0a2 * v2v0).powi(2) - 2.0 * v1v0 * v1v0);
                    (z2_60 + (z2_90 - z2_60) * (alpha2 - 60.0) / 30.0) * w0w2 * w0w2
                }
            } else {
                let afakt = linear(&TA2A0, &TAFAKT, a2a0);
                if leg1 {
                    ((1.55 - v2v0) * v2v0) * w0w1 * w0w1
                } else {
                    afakt * (1.0 + (a0a2 * v2v0).powi(2) - 2.0 * v1v0 * v1v0) * w0w2 * w0w2
                }
            }
        }
        BranchKind::JointIdelchik2 => {
            let c = (alpha2 * pi / 180.0).cos();
            let base = 1.0 + a0a1 * v1v0 * v1v0 * (a0a1 - 2.0);
            let ks2 = interp2(&KS_X, &KS_Y, &KSTAB, a2a0, alpha2);
            if alpha2 < 60.0 {
                if leg1 {
                    (base - 2.0 * a0a2 * v2v0 * v2v0 * c + ks2) * w0w1 * w0w1
                } else {
                    let kb = interp2(&KB_X, &KB_Y, &KBTAB, a2a0, alpha2);
                    (base - 2.0 * a0a2 * v2v0 * v2v0 * c - (a0a1 * v1v0).powi(2)
                        + (a0a2 * v2v0).powi(2)
                        + kb)
                        * w0w2
                        * w0w2
                }
            } else if alpha2 == 60.0 {
                if leg1 {
                    (base - a0a2 * v2v0 * v2v0 + ks2) * w0w1 * w0w1
                } else {
                    let kb = interp2(&KB_X, &KB_Y, &KBTAB, a2a0, alpha2);
                    (base - a0a2 * v2v0 * v2v0 - (a0a1 * v1v0).powi(2) + (a0a2 * v2v0).powi(2) + kb)
                        * w0w2
                        * w0w2
                }
            } else if alpha2 < 90.0 {
                if leg1 {
                    let z1_60 = base - a0a2 * v2v0 * v2v0 + ks2;
                    let z1_90 = interp2(&Z90_X, &Z90_Y, &Z90TAB, a2a0, v2v0);
                    (z1_60 + (z1_90 - z1_60) * (alpha2 - 60.0) / 30.0) * w0w1 * w0w1
                } else {
                    let kb = interp2(&KB_X, &KB_Y, &KBTAB, a2a0, alpha2);
                    let z2_60 = base - a0a2 * v2v0 * v2v0 - (a0a1 * v1v0).powi(2)
                        + (a0a2 * v2v0).powi(2)
                        + kb
                        - ks2;
                    let z2_90 = 1.0 + (a0a2 * v2v0).powi(2) - 2.0 * a0a1 * v1v0 * v1v0 + kb;
                    (z2_60 + (z2_90 - z2_60) * (alpha2 - 60.0) / 30.0) * w0w2 * w0w2
                }
            } else {
                let kb = interp2(&KB_X, &KB_Y, &KBTAB, a2a0, alpha2);
                if leg1 {
                    interp2(&Z90_X, &Z90_Y, &Z90TAB, a2a0, v2v0) * w0w1 * w0w1
                } else {
                    (1.0 + (a0a2 * v2v0).powi(2) - 2.0 * a0a1 * v1v0 * v1v0 + kb) * w0w2 * w0w2
                }
            }
        }
        BranchKind::SplitIdelchik1 => {
            if leg1 {
                let w1w0 = v1v0 * a0a1;
                (0.4 * (1.0 - w1w0).powi(2)) * w0w1 * w0w1
            } else {
                let w2w0 = v2v0 * a0a2;
                let dh0 = (4.0 * a0 / pi).sqrt();
                let dh2 = (4.0 * a2 / pi).sqrt();
                let hq = dh2 / dh0;
                if alpha2 <= 60.0 || hq <= 2.0 / 3.0 {
                    (0.95 * ((w2w0 - 2.0 * (alpha2 * pi / 180.0).cos()) * w2w0 + 1.0)) * w0w2 * w0w2
                } else {
                    let z2d390 = 0.95 * ((w2w0 - 2.0 * (90.0_f64 * pi / 180.0).cos()) * w2w0 + 1.0);
                    let z1p090 = 0.95 * (0.34 + w2w0 * w2w0);
                    let z90 = z2d390 + (3.0 * hq - 2.0) * (z1p090 - z2d390);
                    let z60 = 0.95 * ((w2w0 - 2.0 * (60.0_f64 * pi / 180.0).cos()) * w2w0 + 1.0);
                    (z60 + (alpha2 / 30.0 - 2.0) * (z90 - z60)) * w0w2 * w0w2
                }
            }
        }
        BranchKind::SplitIdelchik2 => {
            if leg1 {
                let w1w0 = v1v0 * a0a1;
                (1.0 + 0.3 * w1w0 * w1w0) * w0w1 * w0w1
            } else {
                let w2w0 = v2v0 * a0a2;
                (1.0 + 0.3 * w2w0 * w2w0) * w0w2 * w0w2
            }
        }
    };
    if !zeta.is_finite() {
        return 1.0;
    }
    zeta.clamp(0.01, 1000.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_idelchik2_has_the_minimum_loss() {
        let geometry = BranchGeometry {
            area0: 600.0,
            area1: 706.6,
            area2: 900.0,
            alpha1: 0.0,
            alpha2: 0.0,
        };
        let zeta = branch_zeta(BranchKind::SplitIdelchik2, &geometry, 1, 1.0, 0.5, 0.5);
        assert!(zeta >= 0.01 && zeta.is_finite());
    }
}
