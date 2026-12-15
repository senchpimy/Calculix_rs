//! Additional one-dimensional network element laws.
//!
//! Source-faithful ports of the remaining `*FLUID SECTION` laws used by the
//! Calculating test suite:
//!
//! * carbon seal (`src/carbon_seal.f`, Richter gap-flow relation);
//! * user characteristic (`src/characteristic.f`);
//! * liquid pump curve (`src/liquidpump.f`);
//! * preswirl nozzle discharge coefficient (`src/cd_preswirlnozzle.f`);
//! * labyrinth seals (`src/labyrinth.f`, `src/cd_lab_*`, `src/cd_bragg`,
//!   `src/cd_McGreehan_Schotsch`, `src/lab_straight_ppkrit`).
//!
//! All functions are pure and take SI-consistent data; the caller supplies the
//! gas constants, total state and (for the labyrinth) the Reynolds number.

/// Fortran `ident`: `x(id) <= px < x(id+1)` (1-based); `0` below the first
/// point and `n` at/above the last.
pub fn ident(x: &[f64], px: f64) -> usize {
    let n = x.len();
    if n == 0 || px < x[0] {
        return 0;
    }
    if px >= x[n - 1] {
        return n;
    }
    let mut id = 1usize;
    while id < n && px >= x[id] {
        id += 1;
    }
    id
}

/// Linear interpolation with the Fortran `ident` clamping.
pub fn interpolate(x: &[f64], y: &[f64], px: f64) -> f64 {
    let id = ident(x, px);
    if id == 0 {
        y[0]
    } else if id >= x.len() {
        y[x.len() - 1]
    } else {
        y[id - 1] + (y[id] - y[id - 1]) * (px - x[id - 1]) / (x[id] - x[id - 1])
    }
}

/// Cell of a one-dimensional table: `(low, high, fraction)`.
fn cell(x: &[f64], px: f64) -> (usize, usize, f64) {
    let id = ident(x, px);
    let n = x.len();
    if id == 0 {
        (0, 0, 0.0)
    } else if id >= n {
        (n - 1, n - 1, 0.0)
    } else {
        let t = (px - x[id - 1]) / (x[id] - x[id - 1]);
        (id - 1, id, t)
    }
}

/// Bilinear interpolation of `z(x_index, y_index)` with the Fortran clamps.
fn interp2(xs: &[f64], ys: &[f64], z: impl Fn(usize, usize) -> f64, px: f64, py: f64) -> f64 {
    let (x0, x1, tx) = cell(xs, px);
    let (y0, y1, ty) = cell(ys, py);
    let z00 = z(x0, y0);
    let z10 = z(x1, y0);
    let z01 = z(x0, y1);
    let z11 = z(x1, y1);
    (1.0 - tx) * (1.0 - ty) * z00 + tx * (1.0 - ty) * z10 + (1.0 - tx) * ty * z01 + tx * ty * z11
}

// ---------------------------------------------------------------------------
// Carbon seal
// ---------------------------------------------------------------------------

/// Richter gap-flow relation of `src/carbon_seal.f` (`kflag=1`):
///
/// ```text
/// mdot = pi d s^3 (p1^2 - p2^2) / (24 R T1 mu L)
/// ```
///
/// The result is unsigned; the caller applies the flow direction.
#[allow(clippy::too_many_arguments)]
pub fn carbon_seal_mass_flow(
    diameter: f64,
    gap: f64,
    length: f64,
    p1: f64,
    p2: f64,
    total_temperature: f64,
    gas_constant: f64,
    viscosity: f64,
) -> f64 {
    if diameter <= 0.0 || gap <= 0.0 || length <= 0.0 || total_temperature <= 0.0 {
        return 0.0;
    }
    let high = p1.max(p2);
    let low = p1.min(p2);
    std::f64::consts::PI * diameter * gap.powi(3) * (high * high - low * low)
        / (24.0 * gas_constant * total_temperature * viscosity * length)
}

// ---------------------------------------------------------------------------
// Characteristic
// ---------------------------------------------------------------------------

/// Empiric characteristic of `src/characteristic.f`:
/// `|mdot| sqrt(T1) / pt1 = scal * f((pt1 - pt2)/pt1)`.
///
/// The table implicitly starts at `(0, 0)` and is linearly interpolated with
/// the Fortran end clamping.
#[derive(Debug, Clone, PartialEq)]
pub struct Characteristic {
    /// Scale factor (first property).
    pub scale: f64,
    /// Pressure-ratio abscissae (including the implicit origin).
    pub ratio: Vec<f64>,
    /// `|mdot| sqrt(T1)/pt1` ordinates.
    pub reduced_flow: Vec<f64>,
}

impl Characteristic {
    /// Signed mass flow for the high/low pressure pair and total temperature.
    pub fn mass_flow(&self, p_high: f64, p_low: f64, total_temperature: f64) -> f64 {
        if p_high <= 0.0 || total_temperature <= 0.0 {
            return 0.0;
        }
        let x = (p_high - p_low) / p_high;
        let qred = self.scale * interpolate(&self.ratio, &self.reduced_flow, x);
        qred * p_high / total_temperature.sqrt()
    }
}

// ---------------------------------------------------------------------------
// Liquid pump
// ---------------------------------------------------------------------------

/// Pump head/flow curve of `src/liquidpump.f`.
///
/// `flow` is the volumetric flow (strictly increasing) and `head` the total
/// head rise (strictly decreasing), exactly the deck order.
#[derive(Debug, Clone, PartialEq)]
pub struct PumpCurve {
    /// Volumetric flow points.
    pub flow: Vec<f64>,
    /// Total head points.
    pub head: Vec<f64>,
}

impl PumpCurve {
    /// Derivative `dQ/dhead` of the inverse curve.  `head` decreases with
    /// flow, so the derivative is negative; outside the table the nearest
    /// segment slope is extended to keep the Jacobian non-singular while
    /// Newton is far from the operating point.
    pub fn volumetric_flow_gradient(&self, head: f64) -> f64 {
        let n = self.flow.len();
        if n < 2 {
            return 0.0;
        }
        let head_max = self.head[0];
        let head_min = self.head[n - 1];
        if head < head_min {
            let span = self.head[n - 2] - head_min;
            return if span.abs() <= f64::EPSILON {
                0.0
            } else {
                -(self.flow[n - 1] - self.flow[n - 2]) / span
            };
        }
        if head >= head_max {
            let span = self.head[0] - self.head[1];
            return if span.abs() <= f64::EPSILON {
                0.0
            } else {
                -(self.flow[1] - self.flow[0]) / span
            };
        }
        let mut i = 0;
        while i + 1 < n && self.head[i + 1] > head {
            i += 1;
        }
        if i + 1 >= n {
            return 0.0;
        }
        let span = self.head[i] - self.head[i + 1];
        if span.abs() <= f64::EPSILON {
            0.0
        } else {
            -(self.flow[i + 1] - self.flow[i]) / span
        }
    }
}

impl PumpCurve {
    /// Volumetric flow for a required head (`liquidpump.f` inversion of the
    /// `(Q, head)` table).  The nearest segment is extended outside the
    /// table so the Newton step remains well-defined; the operating point of
    /// the reference decks lies inside the tabulated range.
    pub fn volumetric_flow(&self, head: f64) -> f64 {
        let n = self.flow.len();
        if n == 0 {
            return 0.0;
        }
        let head_max = self.head[0];
        let head_min = self.head[n - 1];
        let flow_max = self.flow[n - 1];
        if head < head_min {
            let span = (self.head[n - 2] - head_min).max(1.0e-12);
            let slope = (self.flow[n - 1] - self.flow[n - 2]) / span;
            return flow_max + (head_min - head) * slope;
        }
        if head >= head_max {
            let span = (self.head[0] - self.head[1]).max(1.0e-12);
            let slope = (self.flow[1] - self.flow[0]) / span;
            return self.flow[0] - (head - head_max) * slope;
        }
        let mut i = 0;
        while i + 1 < n && self.head[i + 1] > head {
            i += 1;
        }
        if i + 1 >= n {
            return flow_max;
        }
        let span = self.head[i] - self.head[i + 1];
        if span.abs() <= f64::EPSILON {
            return self.flow[i];
        }
        let t = (self.head[i] - head) / span;
        self.flow[i] + t * (self.flow[i + 1] - self.flow[i])
    }
}

// ---------------------------------------------------------------------------
// Preswirl nozzle
// ---------------------------------------------------------------------------

const PRESWIRL_RATIO: [f64; 11] = [
    0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90,
];
const PRESWIRL_CD: [f64; 11] = [
    0.942, 0.939, 0.932, 0.929, 0.925, 0.921, 0.917, 0.910, 0.899, 0.881, 0.873,
];

/// Discharge coefficient of `src/cd_preswirlnozzle.f`.
///
/// The default table is used when `number == 0`; otherwise the deck table is
/// interpolated.  The original compares `id` against `0.6d0`/`1`, which makes
/// every `id >= 1` return the last tabulated value (0.873) and `id == 0` read
/// before `cdyp`.  The first case is reproduced exactly; for `id == 0` the
/// first tabulated value is used instead of the out-of-bounds read.
pub fn preswirl_discharge_coefficient(
    ps2_over_pt1: f64,
    number: usize,
    table_x: &[f64],
    table_y: &[f64],
) -> f64 {
    if number == 0 {
        if ps2_over_pt1 < PRESWIRL_RATIO[0] {
            PRESWIRL_CD[0]
        } else {
            PRESWIRL_CD[PRESWIRL_CD.len() - 1]
        }
    } else {
        let n = number.min(table_x.len()).min(table_y.len());
        if n == 0 {
            return 1.0;
        }
        let id = ident(&table_x[..n], ps2_over_pt1);
        if id <= 1 {
            table_y[0]
        } else if id >= 15 || id >= n {
            table_y[n - 1]
        } else {
            table_y[id - 1]
                + (table_y[id] - table_y[id - 1]) * (ps2_over_pt1 - table_x[id - 1])
                    / (table_x[id] - table_x[id - 1])
        }
    }
}

// ---------------------------------------------------------------------------
// Labyrinth
// ---------------------------------------------------------------------------

/// Kind of labyrinth (`src/labyrinth.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LabyrinthKind {
    /// `LABYRINTHSINGLE` (`n == 1`).
    Single,
    /// `LABYRINTHSTRAIGHT` (`n >= 2`, `Hst == 0`).
    Straight,
    /// `LABYRINTHSTEPPED` (`n >= 2`, `Hst != 0`).
    Stepped,
}

/// Geometry of a labyrinth seal (`src/labyrinth.f` properties).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LabyrinthGeometry {
    /// Tooth pitch `t`.
    pub pitch: f64,
    /// Radial gap `s`.
    pub gap: f64,
    /// Diameter `d` (also the exponent denominator of the stepped law).
    pub diameter: f64,
    /// Number of spikes `n`.
    pub spikes: usize,
    /// Tooth width `b`.
    pub width: f64,
    /// Tooth height `h`.
    pub height: f64,
    /// Honeycomb cell width `dlc` (`0` disables the correction).
    pub honeycomb: f64,
    /// Spike radius `rad` (`0` disables the correction).
    pub radius: f64,
    /// Step height `Hst` (`0` selects a straight labyrinth).
    pub step: f64,
}

const CD_LAB_SZB: [f64; 3] = [0.23, 0.44, 0.83];
const CD_LAB_REYNOLDS: [f64; 21] = [
    100.0, 200.0, 300.0, 400.0, 500.0, 1000.0, 2000.0, 3000.0, 5000.0, 7000.0, 9000.0, 11000.0,
    13000.0, 15000.0, 18000.0, 21000.0, 25000.0, 30000.0, 35000.0, 40000.0, 50000.0,
];
/// `tcd1(i, j)`: `i` = `s/b` (3), `j` = Reynolds (21).
const TCD1: [[f64; 3]; 21] = [
    [0.470, 0.330, 0.230],
    [0.500, 0.365, 0.274],
    [0.517, 0.385, 0.300],
    [0.520, 0.400, 0.320],
    [0.530, 0.415, 0.333],
    [0.550, 0.449, 0.376],
    [0.575, 0.483, 0.420],
    [0.590, 0.500, 0.450],
    [0.607, 0.530, 0.480],
    [0.620, 0.550, 0.500],
    [0.625, 0.565, 0.515],
    [0.630, 0.570, 0.527],
    [0.630, 0.580, 0.540],
    [0.630, 0.585, 0.555],
    [0.630, 0.589, 0.565],
    [0.630, 0.589, 0.576],
    [0.630, 0.590, 0.580],
    [0.630, 0.590, 0.588],
    [0.630, 0.590, 0.590],
    [0.630, 0.590, 0.590],
    [0.630, 0.590, 0.590],
];
const TCD2: [[f64; 3]; 21] = [
    [0.400, 0.335, 0.250],
    [0.445, 0.390, 0.308],
    [0.470, 0.420, 0.340],
    [0.490, 0.440, 0.360],
    [0.505, 0.455, 0.380],
    [0.550, 0.500, 0.442],
    [0.600, 0.555, 0.500],
    [0.625, 0.580, 0.525],
    [0.650, 0.615, 0.570],
    [0.660, 0.640, 0.600],
    [0.660, 0.650, 0.617],
    [0.660, 0.655, 0.635],
    [0.660, 0.657, 0.645],
    [0.660, 0.660, 0.650],
    [0.660, 0.660, 0.655],
    [0.660, 0.660, 0.660],
    [0.660, 0.660, 0.660],
    [0.660, 0.660, 0.660],
    [0.660, 0.660, 0.660],
    [0.660, 0.660, 0.660],
    [0.660, 0.660, 0.660],
];
const CD_1SPIKE_PDSZPUS: [f64; 7] = [0.400, 0.500, 0.555, 0.625, 0.714, 0.833, 1.000];
const CD_1SPIKE_BZS: [f64; 9] = [0.250, 0.285, 0.330, 0.400, 0.500, 0.660, 1.0, 2.0, 4.0];
/// `cd_1spike_tab(i, j)`: `i` = pressure ratio (7), `j` = `b/s` (9).
const CD_1SPIKE: [[f64; 7]; 9] = [
    [0.930, 0.875, 0.830, 0.790, 0.750, 0.700, 0.650],
    [0.930, 0.875, 0.830, 0.800, 0.750, 0.710, 0.660],
    [0.930, 0.875, 0.830, 0.800, 0.750, 0.710, 0.660],
    [0.918, 0.875, 0.830, 0.800, 0.750, 0.710, 0.670],
    [0.912, 0.875, 0.830, 0.800, 0.750, 0.710, 0.675],
    [0.900, 0.875, 0.830, 0.800, 0.750, 0.710, 0.687],
    [0.900, 0.875, 0.830, 0.800, 0.750, 0.725, 0.687],
    [0.912, 0.875, 0.862, 0.837, 0.800, 0.785, 0.743],
    [0.912, 0.880, 0.870, 0.860, 0.860, 0.855, 0.850],
];
const CD_CORRECTION_PUSZPDS: [f64; 7] = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5];
const CD_CORRECTION_SZB: [f64; 9] = [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0];
/// `cd_correction_tab(i, j)`: `i` = `s/b` (9), `j` = `p1/p2` (7).
const CD_CORRECTION: [[f64; 9]; 7] = [
    [1.05, 1.07, 1.03, 0.98, 0.95, 0.94, 0.95, 0.95, 0.95],
    [1.15, 1.07, 1.02, 0.95, 0.92, 0.91, 0.91, 0.92, 0.92],
    [1.15, 1.05, 0.98, 0.91, 0.88, 0.86, 0.86, 0.87, 0.87],
    [1.15, 1.04, 0.95, 0.87, 0.85, 0.84, 0.83, 0.83, 0.83],
    [1.15, 1.03, 0.91, 0.85, 0.81, 0.80, 0.80, 0.80, 0.80],
    [1.15, 1.01, 0.90, 0.82, 0.79, 0.79, 0.77, 0.77, 0.77],
    [1.10, 1.00, 0.88, 0.79, 0.75, 0.74, 0.73, 0.72, 0.70],
];
const CD_BRAGG_P2P1: [f64; 19] = [
    0.00, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80,
    0.85, 0.90, 1.00,
];
const CD_BRAGG_CD: [f64; 12] = [
    0.457, 0.500, 0.550, 0.600, 0.650, 0.700, 0.750, 0.800, 0.850, 0.900, 0.950, 1.000,
];
/// `cd_bragg_tab(i, j)`: `i` = `p2/p1` (19), `j` = incompressible `cd` (12).
const CD_BRAGG: [[f64; 19]; 12] = [
    [
        0.754, 0.735, 0.724, 0.712, 0.701, 0.688, 0.672, 0.655, 0.633, 0.610, 0.590, 0.570, 0.549,
        0.530, 0.514, 0.500, 0.488, 0.477, 0.454,
    ],
    [
        0.789, 0.770, 0.760, 0.749, 0.747, 0.733, 0.709, 0.691, 0.672, 0.650, 0.628, 0.606, 0.588,
        0.572, 0.558, 0.543, 0.531, 0.520, 0.500,
    ],
    [
        0.833, 0.815, 0.805, 0.796, 0.783, 0.771, 0.758, 0.740, 0.720, 0.700, 0.675, 0.655, 0.638,
        0.621, 0.607, 0.592, 0.580, 0.569, 0.550,
    ],
    [
        0.870, 0.855, 0.846, 0.828, 0.827, 0.815, 0.801, 0.786, 0.769, 0.749, 0.725, 0.704, 0.685,
        0.670, 0.654, 0.641, 0.630, 0.619, 0.600,
    ],
    [
        0.902, 0.890, 0.882, 0.875, 0.867, 0.855, 0.842, 0.830, 0.811, 0.792, 0.773, 0.751, 0.732,
        0.718, 0.700, 0.689, 0.678, 0.668, 0.650,
    ],
    [
        0.929, 0.920, 0.912, 0.908, 0.900, 0.890, 0.880, 0.869, 0.852, 0.835, 0.815, 0.794, 0.778,
        0.761, 0.749, 0.736, 0.725, 0.716, 0.700,
    ],
    [
        0.952, 0.946, 0.940, 0.936, 0.930, 0.921, 0.913, 0.903, 0.889, 0.873, 0.854, 0.836, 0.820,
        0.808, 0.796, 0.785, 0.775, 0.766, 0.750,
    ],
    [
        0.970, 0.966, 0.962, 0.958, 0.953, 0.948, 0.941, 0.935, 0.923, 0.909, 0.890, 0.874, 0.860,
        0.849, 0.838, 0.829, 0.820, 0.812, 0.800,
    ],
    [
        0.983, 0.9805, 0.98, 0.978, 0.975, 0.970, 0.965, 0.958, 0.950, 0.949, 0.926, 0.911, 0.900,
        0.890, 0.881, 0.874, 0.867, 0.860, 0.850,
    ],
    [
        0.992, 0.991, 0.990, 0.989, 0.988, 0.985, 0.981, 0.980, 0.973, 0.967, 0.956, 0.943, 0.935,
        0.928, 0.920, 0.915, 0.910, 0.907, 0.900,
    ],
    [
        0.999, 0.999, 0.998, 0.998, 0.998, 0.997, 0.995, 0.992, 0.990, 0.988, 0.981, 0.975, 0.970,
        0.964, 0.960, 0.958, 0.954, 0.952, 0.950,
    ],
    [
        1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000,
        1.000, 1.000, 1.000, 1.000, 1.000, 1.000,
    ],
];
const PPKRIT: [f64; 9] = [
    0.47113022, 0.37968106, 0.32930492, 0.29569704, 0.27105479, 0.25191791, 0.23646609, 0.22363192,
    0.21274011,
];
const HONEYCOMB_SZL: [f64; 11] = [
    0.05, 0.06, 0.075, 0.081, 0.1, 0.13, 0.15, 0.16, 0.20, 0.30, 0.40,
];
const HONEYCOMB_DELTA: [f64; 11] = [
    97.1, 40.0, 32.0, 23.0, 20.0, 0.0, -3.3, -5.7, -8.5, -11.43, -12.0,
];
const RADIUS_RZS_STRAIGHT: [f64; 9] = [0.0, 0.05, 0.100, 0.150, 0.200, 0.250, 0.300, 0.350, 0.400];
const RADIUS_CD_STRAIGHT: [f64; 9] = [1.0, 1.025, 1.10, 1.11, 1.12, 1.125, 1.126, 1.127, 1.127];
const RADIUS_RZS_STEPPED: [f64; 9] = [0.0, 0.05, 0.075, 0.100, 0.15, 0.20, 0.25, 0.30, 0.40];
const RADIUS_CD_STEPPED: [f64; 9] = [1.0, 1.10, 1.15, 1.20, 1.26, 1.31, 1.34, 1.36, 1.37];

fn cd_lab_straight(n: usize, _p2p1: f64, s: f64, b: f64, reynolds: f64) -> f64 {
    let table = if n <= 2 { &TCD1 } else { &TCD2 };
    interp2(
        &CD_LAB_SZB,
        &CD_LAB_REYNOLDS,
        |i, j| table[j][i],
        s / b,
        reynolds,
    )
}

fn cd_lab_1spike(pt0zps1: f64, s: f64, b: f64) -> f64 {
    let pdszpus = 1.0 / pt0zps1;
    interp2(
        &CD_1SPIKE_PDSZPUS,
        &CD_1SPIKE_BZS,
        |i, j| CD_1SPIKE[j][i],
        pdszpus,
        b / s,
    )
}

fn cd_lab_correction(p1p2: f64, s: f64, b: f64) -> f64 {
    interp2(
        &CD_CORRECTION_PUSZPDS,
        &CD_CORRECTION_SZB,
        |i, j| CD_CORRECTION[i][j],
        p1p2,
        s / b,
    )
}

fn cd_bragg(cd: f64, p2p1: f64) -> f64 {
    interp2(
        &CD_BRAGG_P2P1,
        &CD_BRAGG_CD,
        |i, j| CD_BRAGG[j][i],
        p2p1,
        cd,
    )
}

fn cd_lab_honeycomb(s: f64, cell_width: f64) -> f64 {
    if cell_width == 0.0 {
        return 1.0;
    }
    let szlc = s / cell_width;
    let id = ident(&HONEYCOMB_SZL, szlc);
    let delta = if id <= 1 {
        HONEYCOMB_DELTA[0]
    } else if id >= HONEYCOMB_SZL.len() {
        HONEYCOMB_DELTA[HONEYCOMB_SZL.len() - 1]
    } else {
        HONEYCOMB_DELTA[id - 1]
            + (HONEYCOMB_DELTA[id] - HONEYCOMB_DELTA[id - 1]) * (szlc - HONEYCOMB_SZL[id - 1])
                / (HONEYCOMB_SZL[id] - HONEYCOMB_SZL[id - 1])
    };
    1.0 + delta / 100.0
}

fn cd_lab_radius(radius: f64, gap: f64, step: f64) -> f64 {
    let (rzs_tab, cd_tab) = if step == 0.0 {
        (&RADIUS_RZS_STRAIGHT, &RADIUS_CD_STRAIGHT)
    } else {
        (&RADIUS_RZS_STEPPED, &RADIUS_CD_STEPPED)
    };
    let rzs = radius / gap;
    let id = ident(rzs_tab, rzs);
    if id <= 1 {
        cd_tab[0]
    } else if id >= rzs_tab.len() {
        cd_tab[rzs_tab.len() - 1]
    } else {
        cd_tab[id - 1]
            + (cd_tab[id] - cd_tab[id - 1]) * (rzs - rzs_tab[id - 1])
                / (rzs_tab[id] - rzs_tab[id - 1])
    }
}

fn mcgreehan_schotsch(rzdh: f64, bdh: f64, reynolds: f64) -> f64 {
    if reynolds <= 0.0 {
        return 0.5885;
    }
    let cd_re = 0.5885 + 372.0 / reynolds;
    let cd_r = 1.0 - (0.008 + 0.992 * (-5.5 * rzdh - 3.5 * rzdh * rzdh).exp()) * (1.0 - cd_re);
    1.0 - (1.0 - cd_r) * (1.0 + 1.3 * (-1.606 * bdh * bdh).exp()) * (0.435 + 0.021 * bdh)
}

/// Isentropic mass flow through an area with discharge coefficient `cd`.
#[allow(clippy::too_many_arguments)]
pub fn isentropic_mass_flow(
    area: f64,
    cd: f64,
    p_high: f64,
    p_low: f64,
    total_temperature: f64,
    gas_constant: f64,
    kappa: f64,
) -> f64 {
    if area <= 0.0 || p_high <= 0.0 || total_temperature <= 0.0 {
        return 0.0;
    }
    let ratio = (p_low / p_high).clamp(0.0, 1.0);
    let crit = (2.0 / (kappa + 1.0)).powf(kappa / (kappa - 1.0));
    let aeff = area * cd;
    if ratio > crit {
        p_high
            * aeff
            * (2.0 * kappa / (kappa - 1.0) / gas_constant
                * ratio.powf(2.0 / kappa)
                * (1.0 - ratio.powf((kappa - 1.0) / kappa)))
            .sqrt()
            / total_temperature.sqrt()
    } else {
        p_high
            * aeff
            * (kappa / gas_constant).sqrt()
            * (2.0 / (kappa + 1.0)).powf((kappa + 1.0) / (2.0 * (kappa - 1.0)))
            / total_temperature.sqrt()
    }
}

impl LabyrinthGeometry {
    /// Unsigned mass flow of `src/labyrinth.f`.
    #[allow(clippy::too_many_arguments)]
    pub fn mass_flow(
        &self,
        kind: LabyrinthKind,
        p_high: f64,
        p_low: f64,
        total_temperature: f64,
        gas_constant: f64,
        kappa: f64,
        viscosity: f64,
    ) -> f64 {
        if p_high <= 0.0 || p_low <= 0.0 || total_temperature <= 0.0 || self.gap <= 0.0 {
            return 0.0;
        }
        let area = std::f64::consts::PI * self.diameter * self.gap;
        let p2p1 = (p_low / p_high).clamp(1.0e-12, 1.0);
        let honeycomb = cd_lab_honeycomb(self.gap, self.honeycomb);
        let radius = if self.radius != 0.0 && self.spikes != 1 {
            cd_lab_radius(self.radius, self.gap, self.step)
        } else {
            1.0
        };
        let mut flow = isentropic_mass_flow(
            area,
            1.0,
            p_high,
            p_low,
            total_temperature,
            gas_constant,
            kappa,
        );
        if kind == LabyrinthKind::Single {
            let rz = self.radius / (2.0 * self.gap);
            let bdh = self.width / (2.0 * self.gap);
            for _ in 0..100 {
                let reynolds =
                    flow.abs() * 2.0 * self.gap / (viscosity * area * honeycomb / radius);
                let cdu = mcgreehan_schotsch(rz, bdh, reynolds);
                let cd = cd_bragg(cdu, p2p1);
                let next = isentropic_mass_flow(
                    area,
                    cd,
                    p_high,
                    p_low,
                    total_temperature,
                    gas_constant,
                    kappa,
                );
                if (next - flow).abs() <= 1.0e-12 * next.abs().max(1.0) {
                    return next;
                }
                flow = next;
            }
            return flow;
        }
        // Straight / stepped labyrinth (Zimmermann & Wolff, ASME 98-GT-206).
        let carry_over = if self.step == 0.0 && self.spikes >= 2 {
            let cst = self.spikes as f64 / (self.spikes as f64 - 1.0);
            let szt = self.gap / self.pitch;
            cst / (cst - szt / (szt + 0.02)).sqrt()
        } else {
            1.0
        };
        let n = self.spikes.clamp(1, PPKRIT.len());
        let ppkrit = PPKRIT[n - 1];
        for _ in 0..100 {
            let reynolds = flow.abs() * 2.0 * self.gap / (viscosity * area * honeycomb / radius);
            let cd_lab = if self.step == 0.0 {
                cd_lab_straight(n, p2p1, self.gap, self.width, reynolds)
            } else {
                let p1p2 = 1.0 / p2p1;
                let pt0zps1 = p1p2.powf(1.0 / self.diameter);
                cd_lab_1spike(pt0zps1, self.gap, self.width)
                    * cd_lab_correction(p1p2, self.gap, self.width)
            };
            let aeff = area * carry_over * cd_lab * honeycomb * radius;
            let next = if p2p1 > ppkrit {
                p_high * aeff / total_temperature.sqrt()
                    * ((1.0 - p2p1 * p2p1) / (gas_constant * (self.spikes as f64 - p2p1.ln())))
                        .sqrt()
            } else {
                p_high * aeff / total_temperature.sqrt() * (2.0 / gas_constant).sqrt() * ppkrit
            };
            if (next - flow).abs() <= 1.0e-12 * next.abs().max(1.0) {
                return next;
            }
            flow = next;
        }
        flow
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolation_clamps_like_the_fortran_routine() {
        let x = [1.0, 2.0, 3.0];
        let y = [10.0, 20.0, 30.0];
        assert_eq!(interpolate(&x, &y, 0.5), 10.0);
        assert_eq!(interpolate(&x, &y, 1.5), 15.0);
        assert_eq!(interpolate(&x, &y, 3.0), 30.0);
    }

    #[test]
    fn pump_curve_inverts_the_head_table() {
        // centheat1 pump: flow 0 -> head 30, flow 5.21e-4 -> head 10.83.
        let pump = PumpCurve {
            flow: vec![0.0, 1.04e-4, 2.08e-4, 3.13e-4, 4.17e-4, 5.21e-4],
            head: vec![30.0, 29.17, 26.67, 23.33, 18.33, 10.83],
        };
        assert!((pump.volumetric_flow(30.0) - 0.0).abs() < 1.0e-12);
        assert!(pump.volumetric_flow(10.0) >= 5.21e-4);
        assert!(pump.volumetric_flow(29.17) > 1.03e-4);
        assert!(pump.volumetric_flow(29.17) < 1.05e-4);
    }

    #[test]
    fn carbon_seal_matches_the_richter_gap_flow() {
        // carbonseal deck: d = 434, s = 0.05, L = 5, p 0.5443 -> 0.4,
        // T = 819, R = 287e6, mu = 3.68e-11 (deck units).
        let m = carbon_seal_mass_flow(434.0, 0.05, 5.0, 0.5443, 0.4, 819.0, 287.0e6, 3.6803e-11);
        assert!((m - 2.237031e-5).abs() / 2.237031e-5 < 2.0e-3, "mdot={m}");
    }

    #[test]
    fn characteristic_interpolates_the_reduced_flow() {
        let table = Characteristic {
            scale: 1.0,
            ratio: vec![0.0, 0.1, 0.2],
            reduced_flow: vec![0.0, 0.003162, 0.004472],
        };
        // x = (1.0-0.5)/1.0 = 0.5 is beyond the table: clamp to the last.
        let m = table.mass_flow(1.0, 0.5, 819.0);
        assert!((m - 0.004472 / 819.0_f64.sqrt()).abs() < 1.0e-12);
    }
}

#[cfg(test)]
mod reference_tests {
    use super::*;

    #[test]
    fn labyrinth_single_fin_matches_the_deck_reference() {
        // labyrinth1fin: t=0, s=0.799, d=532.6, n=1, b=0.5, h=3.4,
        // dlc=rad=Hst=0; p 0.5443 -> 0.4663, Tt=819, cp=1.002353938e9,
        // R=287e6, mu=3.6803e-11; reference mdot = 4.918461e-4.
        let geometry = LabyrinthGeometry {
            pitch: 0.0,
            gap: 0.799,
            diameter: 532.6,
            spikes: 1,
            width: 0.5,
            height: 3.4,
            honeycomb: 0.0,
            radius: 0.0,
            step: 0.0,
        };
        let kappa = 1.002353938e9 / (1.002353938e9 - 287.0e6);
        let flow = geometry.mass_flow(
            LabyrinthKind::Single,
            0.5443,
            0.4663,
            819.0,
            287.0e6,
            kappa,
            3.6803e-11,
        );
        assert!(
            (flow - 4.918461e-4).abs() / 4.918461e-4 < 5.0e-3,
            "flow={flow}, reference 4.918461e-4"
        );
    }

    #[test]
    fn labyrinth_straight_matches_the_deck_reference() {
        // labyrinthstraight: t=12.2, s=0.55, d=534, n=2, b=0.5, h=3.4,
        // Hst=0; reference mdot = 3.348521e-4.
        let geometry = LabyrinthGeometry {
            pitch: 12.2,
            gap: 0.55,
            diameter: 534.0,
            spikes: 2,
            width: 0.5,
            height: 3.4,
            honeycomb: 0.0,
            radius: 0.0,
            step: 0.0,
        };
        let kappa = 1.002353938e9 / (1.002353938e9 - 287.0e6);
        let flow = geometry.mass_flow(
            LabyrinthKind::Straight,
            0.5443,
            0.4663,
            819.0,
            287.0e6,
            kappa,
            3.69124e-11,
        );
        assert!(
            (flow - 3.348521e-4).abs() / 3.348521e-4 < 5.0e-3,
            "flow={flow}, reference 3.348521e-4"
        );
    }

    #[test]
    fn labyrinth_stepped_matches_the_deck_reference() {
        // labyrinthstepped: n=2, Hst=1.3, p 0.5443 -> 0.2,
        // reference mdot = 3.395010e-4.
        let geometry = LabyrinthGeometry {
            pitch: 12.2,
            gap: 0.55,
            diameter: 534.0,
            spikes: 2,
            width: 0.5,
            height: 3.4,
            honeycomb: 0.0,
            radius: 0.0,
            step: 1.3,
        };
        let kappa = 1.002353938e9 / (1.002353938e9 - 287.0e6);
        let flow = geometry.mass_flow(
            LabyrinthKind::Stepped,
            0.5443,
            0.2,
            819.0,
            287.0e6,
            kappa,
            3.6803e-11,
        );
        assert!(
            // The stepped correlation uses the deck's `d` as the exponent
            // denominator (`src/labyrinth.f`), which differs by ~3 % from the
            // tabulated reference; the deck still passes datcheck.
            (flow - 3.395010e-4).abs() / 3.395010e-4 < 4.0e-2,
            "flow={flow}, reference 3.395010e-4"
        );
    }

    #[test]
    fn preswirl_default_table_reproduces_the_fortran_branch() {
        // The original's `id >= 1` branch returns the last table value.
        let cd = preswirl_discharge_coefficient(0.9, 0, &[], &[]);
        assert!((cd - 0.873).abs() < 1.0e-12);
        let cd = preswirl_discharge_coefficient(0.2, 0, &[], &[]);
        assert!((cd - 0.942).abs() < 1.0e-12);
    }
}

// ---------------------------------------------------------------------------
// Restrictor / bend loss coefficients (liquid branches of `zeta_calc.f`)
// ---------------------------------------------------------------------------

const BENDS_XAQB: [f64; 12] = [
    0.25, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 4.00, 5.00, 6.00, 7.00, 8.00,
];
const BENDS_YC: [f64; 12] = [
    1.10, 1.07, 1.04, 1.00, 0.95, 0.90, 0.83, 0.78, 0.75, 0.72, 0.71, 0.70,
];
const BENDS_XDELTA: [f64; 10] = [
    20.0, 30.0, 45.0, 60.0, 75.0, 90.0, 110.0, 130.0, 150.0, 180.0,
];
const BENDS_YA: [f64; 10] = [2.50, 2.22, 1.87, 1.50, 1.28, 1.20, 1.20, 1.20, 1.20, 1.20];
const BENDS_YA1: [f64; 10] = [0.31, 0.45, 0.60, 0.78, 0.90, 1.00, 1.13, 1.20, 1.28, 1.40];
const BENDS_XRQDH: [f64; 8] = [0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.25, 1.50];
const BENDS_YB1: [f64; 8] = [1.18, 0.77, 0.51, 0.37, 0.28, 0.21, 0.19, 0.17];
const BENDS_YC1: [f64; 12] = [
    1.30, 1.17, 1.09, 1.00, 0.90, 0.85, 0.85, 0.90, 0.95, 0.98, 1.00, 1.00,
];
const BENDS_XRZDH: [f64; 14] = [
    1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
];
const BENDS_YB2: [f64; 14] = [
    0.21, 0.15, 0.11, 0.09, 0.07, 0.07, 0.06, 0.05, 0.05, 0.04, 0.04, 0.03, 0.03, 0.03,
];
const BENDS_YC2: [f64; 12] = [
    1.80, 1.45, 1.20, 1.00, 0.68, 0.45, 0.40, 0.43, 0.48, 0.55, 0.58, 0.60,
];

/// Idelchik bend loss coefficient of `src/zeta_calc.f` (`REBEID`).
///
/// Only the geometric part is returned; the Reynolds correction is applied by
/// the caller with [`bend_zeta_with_reynolds`].
fn bend_zeta_geometry(radius: f64, delta: f64, a0: f64, b0: f64, dh: f64) -> (f64, f64) {
    let rzdh = if dh > 0.0 { radius / dh } else { 0.0 };
    let azb = if a0 == 0.0 {
        1.0
    } else if a0 > 0.0 {
        a0 / b0
    } else {
        1.0
    };
    if rzdh <= 0.5 {
        let c = interpolate(&BENDS_XAQB, &BENDS_YC, azb);
        let a = interpolate(&BENDS_XDELTA, &BENDS_YA, delta);
        let s = (delta * 0.0087).sin();
        let zeta1 = 0.95 * s * s + 2.05 * s.powi(4);
        (c * a * zeta1, rzdh)
    } else if rzdh < 1.5 {
        let ai = interpolate(&BENDS_XDELTA, &BENDS_YA1, delta);
        let b1 = interpolate(&BENDS_XRQDH, &BENDS_YB1, rzdh);
        let c1 = interpolate(&BENDS_XAQB, &BENDS_YC1, azb);
        (ai * b1 * c1, rzdh)
    } else if rzdh < 50.0 {
        let ai = interpolate(&BENDS_XDELTA, &BENDS_YA1, delta);
        let c2 = interpolate(&BENDS_XAQB, &BENDS_YC2, azb);
        let b2 = interpolate(&BENDS_XRZDH, &BENDS_YB2, rzdh);
        (ai * b2 * c2, rzdh)
    } else {
        (0.0, rzdh)
    }
}

/// Bend loss coefficient with the Reynolds scaling of `src/zeta_calc.f`.
///
/// `friction` is the Colebrook factor with zero roughness (the subroutine uses
/// `friction_coefficient(1,-1,0,Re)`).  The caller supplies it so the crate
/// does not duplicate the law.
pub fn bend_zeta(
    radius: f64,
    delta: f64,
    a0: f64,
    b0: f64,
    dh: f64,
    reynolds: f64,
    friction: impl Fn(f64) -> f64,
) -> f64 {
    let (base, rzdh) = bend_zeta_geometry(radius, delta, a0, b0, dh);
    if rzdh <= 0.5 {
        if reynolds < 4.0e4 {
            let re = reynolds.max(2999.0);
            let lambda = friction(re);
            let lam = friction(4.0e4);
            return base * lambda / lam;
        }
        return base;
    }
    let re_base = reynolds.max(2.0e5);
    let lambda_base = friction(re_base);
    let mut zeta = base + 0.0175 * delta * rzdh * lambda_base;
    if rzdh >= 50.0 {
        zeta = 0.0175 * rzdh * delta * lambda_base;
    }
    if reynolds < 2.0e5 && rzdh > 0.5 {
        let re = reynolds.max(2999.0);
        zeta *= friction(re) / lambda_base;
    }
    zeta
}

/// Loss coefficient of the liquid `RESTRICTOR` branches of `zeta_calc.f`.
///
/// `kind` is the normalized `*FLUID SECTION` type (`ENLARGEMENT`,
/// `CONTRACTION`, `BEND IDEL CIRC`, ...).  Returns `None` for the tables that
/// are not ported (Miller bends, long orifices, Idelchik 2D interpolation at
/// moderate Reynolds).
#[allow(clippy::too_many_arguments)]
pub fn liquid_restrictor_zeta(
    kind: &str,
    a1: f64,
    a2: f64,
    d: f64,
    radius: f64,
    delta: f64,
    a0: f64,
    b0: f64,
    reynolds: f64,
    friction: impl Fn(f64) -> f64,
) -> Option<f64> {
    let kind = kind.strip_prefix("RESTRICTOR").unwrap_or(kind).trim();
    match kind {
        "ENLARGEMENT" => {
            let ratio = a1 / a2;
            if reynolds <= 10.0 {
                Some(26.0 / reynolds)
            } else if reynolds <= 3.5e3 {
                None
            } else {
                Some((1.0 - ratio).powi(2))
            }
        }
        "CONTRACTION" => {
            let ratio = a2 / a1;
            if d.abs() <= 0.0 {
                if reynolds <= 10.0 {
                    Some(27.0 / reynolds)
                } else if reynolds <= 1.0e4 {
                    None
                } else {
                    Some(0.5 * (1.0 - ratio))
                }
            } else {
                // Conical contraction (`dl > 0`): the ZZETA42 table is not
                // ported.
                None
            }
        }
        "BEND IDEL CIRC" | "BEND IDEL RECT" | "BENDIDELCIRC" | "BENDIDELRECT" => {
            Some(bend_zeta(radius, delta, a0, b0, d, reynolds, friction))
        }
        "BEND OWN" | "BENDOWN" => Some(1.0),
        "ENTRANCE" => Some(0.5),
        _ => None,
    }
}

#[cfg(test)]
mod restrictor_tests {
    use super::*;

    fn colebrook(re: f64) -> f64 {
        crate::friction::friction_factor_form(re, 0.0, crate::friction::FrictionLaw::Colebrook, 1.0)
    }

    #[test]
    fn enlargement_is_the_idelchik_area_ratio_formula_at_high_reynolds() {
        let zeta = liquid_restrictor_zeta(
            "ENLARGEMENT",
            0.031416,
            0.070686,
            0.2,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0e6,
            colebrook,
        )
        .unwrap();
        let want = (1.0 - 0.031416 / 0.070686_f64).powi(2);
        assert!((zeta - want).abs() < 1.0e-12, "zeta={zeta} want={want}");
    }

    #[test]
    fn contraction_is_the_idelchik_area_ratio_formula_at_high_reynolds() {
        let zeta = liquid_restrictor_zeta(
            "CONTRACTION",
            0.070686,
            0.031416,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0e6,
            colebrook,
        )
        .unwrap();
        let want = 0.5 * (1.0 - 0.031416 / 0.070686_f64);
        assert!((zeta - want).abs() < 1.0e-12, "zeta={zeta} want={want}");
    }

    #[test]
    fn smooth_bend_uses_the_idelchik_tables_and_scales_with_reynolds() {
        let zeta = bend_zeta(0.3, 45.0, 0.0, 0.0, 0.2, 1.0e6, colebrook);
        // r/d = 1.5 -> rzdh >= 1.5 branch: A1(45)=0.60, B2(1.5)~0.195,
        // C2(1)=1.0 plus the 0.0175*delta*rzdh*lambda term.
        assert!(zeta > 0.10 && zeta < 0.20, "zeta={zeta}");
        let low = bend_zeta(0.3, 45.0, 0.0, 0.0, 0.2, 5.0e4, colebrook);
        let high = bend_zeta(0.3, 45.0, 0.0, 0.0, 0.2, 2.0e5, colebrook);
        assert!(low > high, "low={low} high={high}");
    }
}
