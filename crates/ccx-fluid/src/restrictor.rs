//! Gas restrictor laws of `src/restrictor.f` and `src/zeta_calc.f`.
//!
//! The gas branches of `restrictor.f` (`kflag=2`) compute a partial total-head
//! loss coefficient `zeta` from the Reynolds number and convert it into a
//! mass flow.  The tables below are transcribed from `src/zeta_calc.f`
//! (Idel'chik, Miller and Lichtarowicz).  The two-phase (`OIL=`) corrections
//! are applied by the caller, which also evaluates the temperature-dependent
//! gas properties.

use crate::friction::{FrictionLaw, friction_factor_form};
use crate::network_laws::ident;
use crate::{FluidError, interpolate};

/// Restrictor type (`lakon` in `src/zeta_calc.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RestrictorKind {
    /// `REUS`: user-supplied loss coefficient.
    User,
    /// `REEN`: entrance.
    Entrance,
    /// `REEL`: sudden enlargement.
    Enlargement,
    /// `RECO`: sudden contraction (with or without conical entry).
    Contraction,
    /// `REBEIDC`: circular Idel'chik bend.
    BendIdelCircular,
    /// `REBEIDR`: rectangular Idel'chik bend.
    BendIdelRectangular,
    /// `REBEMI`: Miller (B.H.R.A.) smooth bend.
    BendMiller,
    /// `REBEMA`: bend with the user's own table (`zeta = 1`).
    BendOwn,
    /// `RELOID`: long orifice of Idel'chik.
    LongOrificeIdelchik,
    /// `RELOLI`: Lichtarowicz long orifice.
    LongOrificeLichtarowicz,
    /// `REWAOR`: thick-walled orifice in a large wall.
    WallOrifice,
    /// `REEX`: exit loss for laminar flow.
    Exit,
}

/// Geometry/properties of one restrictor element.
///
/// The field positions follow `prop(index+1..)` of `src/restrictor.f`; the
/// unused entries are ignored by each type.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RestrictorGeometry {
    /// `prop(index+1)`.
    pub area1: f64,
    /// `prop(index+2)`.
    pub area2: f64,
    /// `prop(index+3)`: hydraulic diameter.
    pub diameter: f64,
    /// `prop(index+4)`: length (long orifices) or user zeta (`REUS`).
    pub length: f64,
    /// `prop(index+5)`: angle for contractions or bends.
    pub angle: f64,
    /// `prop(index+6)`: `a0` of a rectangular bend.
    pub a0: f64,
    /// `prop(index+7)`: `b0` of a rectangular bend.
    pub b0: f64,
}

impl RestrictorGeometry {
    /// Default hydraulic diameter of `zeta_calc.f`:
    /// `sqrt(4 A / pi)` of the smaller end when it was not given.
    pub fn hydraulic_diameter(&self) -> f64 {
        if self.diameter != 0.0 {
            return self.diameter;
        }
        let area = if self.area1 <= self.area2 {
            self.area1
        } else {
            self.area2
        };
        (4.0 * area / std::f64::consts::PI).sqrt()
    }

    /// End area used for the static-temperature output of `initialnet.f`.
    pub fn end_area(&self, kind: RestrictorKind, second: bool) -> f64 {
        // `initialnet.f` uses `prop(index+1)` for both ends of bends
        // (`lakon(4:5) == 'BE'`), and the corresponding end area otherwise.
        if matches!(
            kind,
            RestrictorKind::BendIdelCircular
                | RestrictorKind::BendIdelRectangular
                | RestrictorKind::BendMiller
                | RestrictorKind::BendOwn
        ) {
            self.area1
        } else if second {
            self.area2
        } else {
            self.area1
        }
    }
}

// ---------------------------------------------------------------------------
// Tables of `src/zeta_calc.f`
// ---------------------------------------------------------------------------

const ZZETA3_X: [f64; 13] = [
    10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 3000.0, 3500.0,
];
const ZZETA3_Y: [f64; 7] = [0.01, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6];
const ZZETA3: [[f64; 13]; 7] = [
    [
        3.10, 3.20, 3.00, 2.40, 2.15, 1.95, 1.70, 1.65, 1.70, 2.00, 1.60, 1.00, 1.00,
    ],
    [
        3.10, 3.20, 3.00, 2.40, 2.15, 1.95, 1.70, 1.65, 1.70, 2.00, 1.60, 1.00, 0.81,
    ],
    [
        3.10, 3.20, 2.80, 2.20, 1.85, 1.65, 1.40, 1.30, 1.30, 1.60, 1.25, 0.70, 0.64,
    ],
    [
        3.10, 3.10, 2.60, 2.00, 1.60, 1.40, 1.20, 1.10, 1.10, 1.30, 0.95, 0.60, 0.50,
    ],
    [
        3.10, 3.00, 2.40, 1.80, 1.50, 1.30, 1.10, 1.00, 0.85, 1.05, 0.80, 0.40, 0.36,
    ],
    [
        3.10, 2.80, 2.30, 1.65, 1.35, 1.15, 0.90, 0.75, 0.65, 0.90, 0.65, 0.30, 0.25,
    ],
    [
        3.10, 2.70, 2.15, 1.55, 1.25, 1.05, 0.80, 0.60, 0.40, 0.60, 0.50, 0.20, 0.16,
    ],
];

const ZZETA41_X: [f64; 13] = [
    10.0, 20.0, 30.0, 40.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 4000.0, 5000.0, 10000.0,
];
const ZZETA41_Y: [f64; 6] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6];
const ZZETA41: [[f64; 13]; 6] = [
    [
        5.00, 3.20, 2.40, 2.00, 1.80, 1.30, 1.04, 0.82, 0.64, 0.50, 0.80, 0.75, 0.50,
    ],
    [
        5.00, 3.10, 2.30, 1.84, 1.62, 1.20, 0.95, 0.70, 0.50, 0.40, 0.60, 0.60, 0.40,
    ],
    [
        5.00, 2.95, 2.15, 1.70, 1.50, 1.10, 0.85, 0.60, 0.44, 0.30, 0.55, 0.55, 0.35,
    ],
    [
        5.00, 2.80, 2.00, 1.60, 1.40, 1.00, 0.78, 0.50, 0.35, 0.25, 0.45, 0.50, 0.30,
    ],
    [
        5.00, 2.70, 1.80, 1.46, 1.30, 0.90, 0.65, 0.42, 0.30, 0.20, 0.40, 0.42, 0.25,
    ],
    [
        5.00, 2.60, 1.70, 1.35, 1.20, 0.80, 0.56, 0.35, 0.24, 0.15, 0.35, 0.35, 0.20,
    ],
];

const ZZETA42_X: [f64; 9] = [0.0, 10.0, 20.0, 30.0, 40.0, 60.0, 100.0, 140.0, 180.0];
const ZZETA42_Y: [f64; 6] = [0.025, 0.050, 0.075, 0.100, 0.150, 0.600];
const ZZETA42: [[f64; 9]; 6] = [
    [0.50, 0.47, 0.45, 0.43, 0.41, 0.40, 0.42, 0.45, 0.50],
    [0.50, 0.45, 0.41, 0.36, 0.33, 0.30, 0.35, 0.42, 0.50],
    [0.50, 0.42, 0.35, 0.30, 0.26, 0.23, 0.30, 0.40, 0.50],
    [0.50, 0.39, 0.32, 0.25, 0.22, 0.18, 0.27, 0.38, 0.50],
    [0.50, 0.37, 0.27, 0.20, 0.16, 0.15, 0.25, 0.37, 0.50],
    [0.50, 0.27, 0.18, 0.13, 0.11, 0.12, 0.23, 0.36, 0.50],
];

const XAQB: [f64; 12] = [
    0.25, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 4.00, 5.00, 6.00, 7.00, 8.00,
];
const YC: [f64; 12] = [
    1.10, 1.07, 1.04, 1.00, 0.95, 0.90, 0.83, 0.78, 0.75, 0.72, 0.71, 0.70,
];
const YC1: [f64; 12] = [
    1.30, 1.17, 1.09, 1.00, 0.90, 0.85, 0.85, 0.90, 0.95, 0.98, 1.00, 1.00,
];
const YC2: [f64; 12] = [
    1.80, 1.45, 1.20, 1.00, 0.68, 0.45, 0.40, 0.43, 0.48, 0.55, 0.58, 0.60,
];
const XDELTA: [f64; 10] = [
    20.0, 30.0, 45.0, 60.0, 75.0, 90.0, 110.0, 130.0, 150.0, 180.0,
];
const YA: [f64; 10] = [2.50, 2.22, 1.87, 1.50, 1.28, 1.20, 1.20, 1.20, 1.20, 1.20];
const YA1: [f64; 10] = [0.31, 0.45, 0.60, 0.78, 0.90, 1.00, 1.13, 1.20, 1.28, 1.40];
const XRQDH: [f64; 8] = [0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.25, 1.50];
const YB1: [f64; 8] = [1.18, 0.77, 0.51, 0.37, 0.28, 0.21, 0.19, 0.17];
const XRZDH: [f64; 14] = [
    1.00, 2.00, 4.00, 6.00, 8.00, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
];
const YB2: [f64; 14] = [
    0.21, 0.15, 0.11, 0.09, 0.07, 0.07, 0.06, 0.05, 0.05, 0.04, 0.04, 0.03, 0.03, 0.03,
];

const ZZETAO_X: [f64; 13] = [
    0.5, 0.6, 0.8, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0,
];
const ZZETAO_Y: [f64; 14] = [
    10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 120.0, 150.0, 180.0,
];
const ZZETAO: [[f64; 13]; 14] = [
    [
        0.030, 0.025, 0.021, 0.016, 0.022, 0.030, 0.034, 0.036, 0.040, 0.042, 0.043, 0.044, 0.044,
    ],
    [
        0.036, 0.035, 0.025, 0.025, 0.033, 0.042, 0.045, 0.050, 0.055, 0.055, 0.058, 0.060, 0.063,
    ],
    [
        0.056, 0.046, 0.034, 0.034, 0.045, 0.054, 0.056, 0.062, 0.066, 0.067, 0.072, 0.075, 0.080,
    ],
    [
        0.122, 0.094, 0.063, 0.056, 0.063, 0.071, 0.075, 0.082, 0.087, 0.089, 0.097, 0.101, 0.110,
    ],
    [
        0.220, 0.160, 0.100, 0.085, 0.080, 0.086, 0.092, 0.100, 0.106, 0.122, 0.121, 0.126, 0.136,
    ],
    [
        0.340, 0.245, 0.148, 0.117, 0.097, 0.100, 0.108, 0.116, 0.123, 0.133, 0.144, 0.150, 0.159,
    ],
    [
        0.480, 0.350, 0.196, 0.150, 0.115, 0.116, 0.122, 0.131, 0.140, 0.153, 0.164, 0.171, 0.181,
    ],
    [
        0.645, 0.466, 0.243, 0.186, 0.132, 0.130, 0.136, 0.148, 0.160, 0.172, 0.185, 0.191, 0.200,
    ],
    [
        0.827, 0.600, 0.288, 0.220, 0.147, 0.142, 0.150, 0.166, 0.180, 0.191, 0.203, 0.209, 0.218,
    ],
    [
        1.000, 0.755, 0.333, 0.247, 0.159, 0.155, 0.166, 0.185, 0.197, 0.209, 0.220, 0.227, 0.236,
    ],
    [
        1.125, 0.863, 0.375, 0.264, 0.167, 0.166, 0.183, 0.202, 0.214, 0.225, 0.238, 0.245, 0.255,
    ],
    [
        1.260, 0.983, 0.450, 0.281, 0.180, 0.188, 0.215, 0.234, 0.247, 0.260, 0.273, 0.282, 0.291,
    ],
    [
        1.335, 1.060, 0.536, 0.289, 0.189, 0.214, 0.251, 0.272, 0.297, 0.312, 0.325, 0.336, 0.346,
    ],
    [
        1.350, 1.100, 0.600, 0.290, 0.190, 0.225, 0.280, 0.305, 0.347, 0.364, 0.378, 0.390, 0.400,
    ],
];

const KRE_X: [f64; 21] = [
    1.0e3, 2.0e3, 3.0e3, 4.0e3, 5.0e3, 6.0e3, 7.0e3, 8.0e3, 9.0e3, 1.0e4, 2.0e4, 3.0e4, 4.0e4,
    6.0e4, 8.0e4, 1.0e5, 2.0e5, 3.0e5, 5.0e5, 7.0e5, 1.0e6,
];
const KRE_Y: [f64; 3] = [1.0, 1.5, 2.0];
const KRE: [[f64; 21]; 3] = [
    [
        3.88, 3.06, 2.77, 2.60, 2.49, 2.40, 2.33, 2.27, 2.22, 2.18, 1.86, 1.69, 1.57, 1.41, 1.30,
        1.22, 1.00, 1.00, 1.00, 1.00, 1.00,
    ],
    [
        3.88, 3.06, 2.77, 2.60, 2.49, 2.40, 2.33, 2.27, 2.22, 2.18, 1.90, 1.76, 1.67, 1.54, 1.46,
        1.40, 1.22, 1.12, 1.00, 1.00, 1.00,
    ],
    [
        3.88, 3.06, 2.77, 2.60, 2.49, 2.40, 2.33, 2.27, 2.22, 2.18, 1.93, 1.80, 1.71, 1.60, 1.53,
        1.47, 1.32, 1.23, 1.13, 1.06, 1.00,
    ],
];

const XLZD: [f64; 10] = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0, 2.4];
const YTOR: [f64; 10] = [1.35, 1.22, 1.10, 0.84, 0.42, 0.24, 0.16, 0.07, 0.02, 0.0];
const XRE: [f64; 14] = [
    25.0, 40.0, 60.0, 100.0, 200.0, 400.0, 1000.0, 2000.0, 4000.0, 10000.0, 20000.0, 100000.0,
    200000.0, 1000000.0,
];
const YERE: [f64; 14] = [
    0.34, 0.36, 0.37, 0.40, 0.42, 0.46, 0.53, 0.59, 0.64, 0.74, 0.81, 0.94, 0.95, 0.98,
];

const ZZETAP_X: [f64; 14] = [
    25.0, 40.0, 60.0, 100.0, 200.0, 400.0, 1000.0, 2000.0, 4000.0, 10000.0, 20000.0, 100000.0,
    200000.0, 1000000.0,
];
const ZZETAP_Y: [f64; 10] = [0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95];
const ZZETAP: [[f64; 14]; 10] = [
    [
        1.94, 1.38, 1.14, 0.89, 0.69, 0.64, 0.39, 0.30, 0.22, 0.15, 0.11, 0.04, 0.01, 0.00,
    ],
    [
        1.78, 1.36, 1.05, 0.85, 0.67, 0.57, 0.36, 0.26, 0.20, 0.13, 0.09, 0.03, 0.01, 0.00,
    ],
    [
        1.57, 1.16, 0.88, 0.75, 0.57, 0.43, 0.30, 0.22, 0.17, 0.10, 0.07, 0.02, 0.01, 0.00,
    ],
    [
        1.35, 0.99, 0.79, 0.57, 0.40, 0.28, 0.19, 0.14, 0.10, 0.06, 0.04, 0.02, 0.01, 0.00,
    ],
    [
        1.10, 0.75, 0.55, 0.34, 0.19, 0.12, 0.07, 0.05, 0.03, 0.02, 0.01, 0.01, 0.01, 0.00,
    ],
    [
        0.85, 0.56, 0.30, 0.19, 0.10, 0.06, 0.03, 0.02, 0.01, 0.01, 0.00, 0.00, 0.00, 0.00,
    ],
    [
        0.58, 0.37, 0.23, 0.11, 0.06, 0.03, 0.02, 0.01, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
    ],
    [
        0.40, 0.24, 0.13, 0.06, 0.03, 0.02, 0.01, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
    ],
    [
        0.20, 0.13, 0.08, 0.03, 0.01, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
    ],
    [
        0.03, 0.03, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
    ],
];

/// Bilinear interpolation with the clamping of `twodint` for the
/// constant-extrapolation call sites used here.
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

fn lambda(re: f64) -> f64 {
    friction_factor_form(re.max(1.0e-12), 0.0, FrictionLaw::Colebrook, 1.0)
}

/// Loss coefficient `zeta` of `src/zeta_calc.f` for the gas restrictor types.
///
/// `reynolds` is the air Reynolds number of `src/restrictor.f`; for the
/// two-phase long-orifice and Miller branches the caller passes the
/// homogeneous Reynolds number instead.
pub fn restrictor_zeta(
    kind: RestrictorKind,
    geometry: &RestrictorGeometry,
    reynolds: f64,
) -> Result<f64, FluidError> {
    let a1 = geometry.area1;
    let a2 = geometry.area2;
    let re = reynolds.max(1.0e-12);
    match kind {
        RestrictorKind::User | RestrictorKind::Entrance => Ok(geometry.length),
        RestrictorKind::Enlargement => {
            let a2za1 = a1 / a2;
            if re <= 10.0 {
                Ok(26.0 / re)
            } else if re <= 3.5e3 {
                Ok(interp2(&ZZETA3_X, &ZZETA3_Y, &ZZETA3, re, a2za1))
            } else {
                Ok((1.0 - a2za1).powi(2))
            }
        }
        RestrictorKind::Contraction => {
            let dh = geometry.hydraulic_diameter();
            let a2za1 = a2 / a1;
            let dl = geometry.length.abs();
            let lzd = dl / dh;
            if dl == 0.0 {
                if re <= 10.0 {
                    Ok(27.0 / re)
                } else if re <= 1.0e4 {
                    Ok(interp2(&ZZETA41_X, &ZZETA41_Y, &ZZETA41, re, a2za1))
                } else {
                    Ok(0.5 * (1.0 - a2za1))
                }
            } else {
                // `twodint(ZZETA42, ..., IART=0)` is constant in both
                // directions in the original.
                let zeta0 = interp2(&ZZETA42_X, &ZZETA42_Y, &ZZETA42, geometry.angle, lzd);
                Ok(zeta0 * (1.0 - a2za1))
            }
        }
        RestrictorKind::BendIdelCircular | RestrictorKind::BendIdelRectangular => {
            let dh = geometry.hydraulic_diameter();
            let rzdh = geometry.length / dh;
            let azb = if geometry.a0 == 0.0 {
                1.0
            } else {
                geometry.a0 / geometry.b0
            };
            let delta = geometry.angle;
            if rzdh <= 0.5 {
                let c = interpolate(&XAQB, &YC, azb);
                let zeta1 =
                    0.95 * (delta * 0.0087).sin().powi(2) + 2.05 * (delta * 0.0087).sin().powi(4);
                let a = interpolate(&XDELTA, &YA, delta);
                let mut zeta = c * a * zeta1;
                if re < 4.0e4 {
                    zeta *= lambda(re.max(2999.0)) / lambda(4.0e4);
                }
                Ok(zeta)
            } else if rzdh < 1.5 {
                let ai = interpolate(&XDELTA, &YA1, delta);
                let b1 = interpolate(&XRQDH, &YB1, rzdh);
                let c1 = interpolate(&XAQB, &YC1, azb);
                let lam = lambda(re.max(2.0e5));
                let mut zeta = ai * b1 * c1 + 0.0175 * delta * rzdh * lam;
                if re < 2.0e5 {
                    zeta *= lambda(re.max(2999.0)) / lambda(2.0e5);
                }
                Ok(zeta)
            } else if rzdh < 50.0 {
                let ai = interpolate(&XDELTA, &YA1, delta);
                let c2 = interpolate(&XAQB, &YC2, azb);
                let b2 = interpolate(&XRZDH, &YB2, rzdh);
                let lam = lambda(re.max(2.0e5));
                let mut zeta = ai * b2 * c2 + 0.0175 * delta * rzdh * lam;
                if re < 2.0e5 {
                    zeta *= lambda(re.max(2999.0)) / lambda(2.0e5);
                }
                Ok(zeta)
            } else {
                // The source keeps the `lambda` of the previous branch; use
                // the same reference Reynolds number (2e5) here.
                Ok(0.0175 * rzdh * delta * lambda(re.max(2.0e5)))
            }
        }
        RestrictorKind::BendMiller => {
            let rzdh = geometry.length / geometry.diameter;
            let zeta0 = interp2(&ZZETAO_X, &ZZETAO_Y, &ZZETAO, rzdh, geometry.angle);
            let k = interp2(&KRE_X, &KRE_Y, &KRE, re, rzdh);
            Ok(zeta0 * k)
        }
        RestrictorKind::BendOwn => Ok(1.0),
        RestrictorKind::LongOrificeIdelchik => {
            let dh = geometry.hydraulic_diameter();
            let lzd = geometry.length / dh;
            let a2za1 = (a1 / a2).min(1.0);
            let fa2za1 = 1.0 - a2za1;
            let lam = lambda(re);
            let thau = interpolate(&XLZD, &YTOR, lzd);
            let zeta0 = ((0.5 + thau * fa2za1.sqrt()) + fa2za1) * fa2za1;
            if re > 1.0e5 {
                Ok(zeta0 + lam * lzd.abs())
            } else {
                let ereo = interpolate(&XRE, &YERE, re);
                let zetap = interp2(&ZZETAP_X, &ZZETAP_Y, &ZZETAP, re, a2za1);
                Ok(zetap + ereo * zeta0 + lam * lzd.abs())
            }
        }
        RestrictorKind::LongOrificeLichtarowicz => {
            let dh = geometry.hydraulic_diameter();
            let lzd = geometry.length.abs() / dh;
            let cdu = 0.827 - 0.0085 * lzd;
            let km = a1 / a2;
            let cd = crate::friction::lichtarowicz_discharge_coefficient(cdu, re, km, lzd)?;
            Ok(1.0 / (cd * cd))
        }
        RestrictorKind::WallOrifice => {
            let dh = geometry.hydraulic_diameter();
            let lzd = geometry.length / dh;
            let lam = lambda(re);
            let zeta01 = interpolate(&XLQD, &YZETA1, lzd);
            if re <= 1.0e5 {
                let zeta02 = interpolate(&XRE2, &YZETA2, re);
                let ereo = interpolate(&XRE2, &YERE2, re);
                Ok(zeta02 + 0.342 * ereo * zeta01 + lam * lzd)
            } else {
                Ok(zeta01 + lam * lzd)
            }
        }
        RestrictorKind::Exit => {
            let dh = geometry.diameter;
            let dl = geometry.length.abs();
            let (zeta, _) = if re <= 2300.0 {
                let ldre = dl / dh / re;
                (interpolate(&XDRE, &ZETAEX, ldre), 0.0)
            } else if re < 3000.0 {
                let ldre = dl / dh / 2300.0;
                let zetah = interpolate(&XDRE, &ZETAEX, ldre);
                (zetah - (zetah - 1.0) * ((re - 2300.0) / 700.0), 0.0)
            } else {
                (1.0, 0.0)
            };
            Ok(zeta)
        }
    }
}

// Wall-orifice tables of `zeta_calc.f` (kept here to avoid a large match arm
// body).
const XLQD: [f64; 12] = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 10.0];
const YZETA1: [f64; 12] = [
    2.85, 2.72, 2.60, 2.34, 1.95, 1.76, 1.67, 1.62, 1.60, 1.58, 1.55, 1.55,
];
const XRE2: [f64; 14] = [
    25.0, 40.0, 60.0, 100.0, 200.0, 400.0, 1000.0, 2000.0, 4000.0, 10000.0, 20000.0, 50000.0,
    100000.0, 1000000.0,
];
const YZETA2: [f64; 14] = [
    1.94, 1.38, 1.14, 0.89, 0.69, 0.54, 0.39, 0.30, 0.22, 0.15, 0.11, 0.04, 0.01, 0.0,
];
const YERE2: [f64; 14] = [
    1.0, 1.05, 1.09, 1.15, 1.23, 1.37, 1.56, 1.71, 1.88, 2.17, 2.38, 2.56, 2.72, 2.85,
];
const XDRE: [f64; 12] = [
    0.000, 0.001, 0.0035, 0.0065, 0.010, 0.0150, 0.020, 0.025, 0.035, 0.045, 0.056, 0.065,
];
const ZETAEX: [f64; 12] = [
    1.00, 1.20, 1.40, 1.54, 1.63, 1.73, 1.80, 1.85, 1.93, 1.97, 2.00, 2.00,
];

/// Static temperature from the total state and the mass flow
/// (`src/ts_calc.f`, adiabatic `icase = 0`).
///
/// Solves
/// `Qred = C (Tt/Ts)^expon sqrt(Tt/Ts - 1)` with the same Newton/regula-falsi
/// split as the original.
pub fn ts_calc(
    mass_flow: f64,
    total_temperature: f64,
    total_pressure: f64,
    area: f64,
    kappa: f64,
    gas_constant: f64,
) -> Result<f64, FluidError> {
    if total_temperature <= 0.0 || total_pressure <= 0.0 || area <= 0.0 {
        return Ok(total_temperature.max(0.0));
    }
    if mass_flow.abs() <= 1.0e-10 {
        return Ok(total_temperature);
    }
    let km1 = kappa - 1.0;
    let expon = -0.5 * (kappa + 1.0) / km1;
    let c = (2.0 / gas_constant * kappa / km1).sqrt();
    let qred = mass_flow.abs() * total_temperature.sqrt() / (area * total_pressure);
    let ttzts_crit = (kappa + 1.0) / 2.0;
    let qred_crit = c * ttzts_crit.powf(expon) * (ttzts_crit - 1.0).sqrt();
    if qred >= qred_crit {
        return Ok(total_temperature / ttzts_crit);
    }
    let mut ts = total_temperature / (1.0 + qred * qred / (c * c));
    let mut ts_old = total_temperature;
    let mut rf = false;
    for _ in 0..20 {
        if ts >= total_temperature || ts <= total_temperature / ttzts_crit {
            rf = true;
            break;
        }
        let ttzts = total_temperature / ts;
        let h1 = ttzts - 1.0;
        let h2 = h1.sqrt();
        let h3 = ttzts.powf(expon);
        let f = c * h2 * h3;
        let df = f * (expon + 0.5 * ttzts / h1) / ts;
        let delta = -(qred - f) / df;
        ts += delta;
        if (ts - ts_old).abs() / ts_old <= 1.0e-8 || (ts - ts_old).abs() <= 1.0e-10 {
            return Ok(ts);
        }
        ts_old = ts;
    }
    if !rf {
        return Ok(ts);
    }
    let ts_min = total_temperature / ttzts_crit;
    let mut lo = ts_min;
    let mut hi = total_temperature;
    let mut f_min = qred
        - c * (total_temperature / ts_min - 1.0).sqrt() * (total_temperature / ts_min).powf(expon);
    let mut ts_old = total_temperature + 1.0;
    for _ in 0..1_000_000 {
        let mid = 0.5 * (lo + hi);
        let f = qred
            - c * (total_temperature / mid - 1.0).sqrt() * (total_temperature / mid).powf(expon);
        if (mid - ts_old).abs() / ts_old <= 1.0e-8 || (mid - ts_old).abs() <= 1.0e-10 {
            return Ok(mid);
        }
        if f_min * f <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            f_min = f;
        }
        ts_old = mid;
    }
    Err(FluidError::NoConvergence {
        routine: "ts_calc",
        iterations: 1_000_000,
    })
}

/// Pressure at which section 2 is critical (`src/pt2_lim_calc.f`).
pub fn pt2_lim(total_pressure: f64, area2: f64, area1: f64, kappa: f64, zeta: f64) -> f64 {
    if zeta < 0.0 {
        return total_pressure;
    }
    let kp1 = kappa + 1.0;
    let km1 = kappa - 1.0;
    let a2a1 = area2 / area1;
    let expon1 = -0.5 * kp1 / (zeta * kappa);
    let expon2 = -0.5 * kp1 / km1;
    let cte = a2a1 * (0.5 * kp1).powf(expon2);
    let expon3 = -km1 / (zeta * kappa);
    let mut x: f64 = 0.999;
    for _ in 0..26 {
        let term = (2.0 / km1 * (x.powf(expon3) - 1.0)).max(1.0e-300);
        let f = 1.0 / x - cte * x.powf(expon1) * term.powf(-0.5);
        let df = -1.0 / (x * x)
            - cte
                * (x.powf(expon1) * term.powf(-0.5))
                * (expon1 / x - 1.0 / km1 * expon3 * x.powf(expon3 - 1.0) * term.powf(-1.0));
        let delta = -f / df;
        if (delta / x).abs() <= 1.0e-8 || (delta).abs() <= 1.0e-10 {
            return total_pressure * x;
        }
        x += delta;
        if x <= 0.0 || !x.is_finite() {
            break;
        }
    }
    total_pressure / (1.0 + 0.5 * km1).powf(zeta * kappa / km1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn enlargement_and_contraction_high_reynolds() {
        let geometry = RestrictorGeometry {
            area1: 100.0,
            area2: 600.0,
            diameter: 11.28,
            length: 0.0,
            angle: 0.0,
            a0: 0.0,
            b0: 0.0,
        };
        let zeta = restrictor_zeta(RestrictorKind::Enlargement, &geometry, 1.0e6).unwrap();
        assert!((zeta - (1.0_f64 - 100.0 / 600.0).powi(2)).abs() < 1.0e-12);

        let geometry = RestrictorGeometry {
            area1: 600.0,
            area2: 100.0,
            ..geometry
        };
        let zeta = restrictor_zeta(RestrictorKind::Contraction, &geometry, 1.0e6).unwrap();
        assert!((zeta - 0.5 * (1.0 - 100.0 / 600.0)).abs() < 1.0e-12);
    }

    #[test]
    fn ts_calc_recovers_the_total_temperature_for_zero_flow() {
        let result = ts_calc(0.0, 550.0, 0.1, 100.0, 1.4, 287.0e6).unwrap();
        assert_eq!(result, 550.0);
    }

    #[test]
    fn miller_bend_table_interpolates_the_reference_corner() {
        let geometry = RestrictorGeometry {
            area1: 100.0,
            area2: 100.0,
            diameter: 11.28379,
            length: 100.0,
            angle: 25.0,
            a0: 0.0,
            b0: 0.0,
        };
        let zeta = restrictor_zeta(RestrictorKind::BendMiller, &geometry, 1.0e5).unwrap();
        assert!(zeta.is_finite() && zeta > 0.0, "zeta={zeta}");
    }
}
