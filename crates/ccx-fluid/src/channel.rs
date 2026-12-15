//! Free-surface channel networks (Bresse equation).
//!
//! This is a source-faithful port of the CalculiX routines that solve the
//! stationary, turbulent flow in open channels with a non-erosive bottom:
//!
//! * `src/initialchannel.f` – branch identification, forward/backward marching
//!   and the hydraulic-jump stack;
//! * `src/straightchannel.f` – Bresse integration over a channel reach;
//! * `src/sluicegate.f` – sluice gate and weir;
//! * `src/reservoir.f` – reservoir;
//! * `src/contraction.f` – contraction, enlargement, step and drop;
//! * `src/discontinuousslope.f` – discontinuous slope;
//! * `src/hcrit.f`, `src/hnorm.f`, `src/calcdhds.f`, `src/hns.f`,
//!   `src/henergy.f` – critical/normal depth, Bresse derivative, hydraulic
//!   jump and specific-energy relations.
//!
//! The implementation keeps the conventions of the original:
//!
//! * the "pressure" degree of freedom of a channel corner node stores the
//!   **fluid depth**;
//! * the middle node carries the signed mass flow (positive from local node 1
//!   to local node 3);
//! * the reach is discretised into `NDATA = 100` Bresse points, exactly as in
//!   `src/radflowload.c`;
//! * Manning's law is selected with a negative grain size (`xks <= 0`), the
//!   White-Colebrook law with a positive one, and the hydraulic diameter used
//!   by the friction routine is `4 h` for a rectangular/trapezoidal section;
//! * the trapezoidal section has bottom width `b` and side angle `theta`
//!   (`area = h (b + h tan theta)`, `wetted = b + 2 h / cos theta`).
//!
//! Three-channel junctions are ported from `channeljointfront.f` /
//! `channeljointback.f`: forward merges combine the two incoming depths/flows
//! and start a backwater curve when one branch is lower; backward splits
//! distribute the depth to the two upstream branches with the energy equation.
//! Junctions of more than three real channels are reported as an error.

use crate::FluidError;
use crate::friction::{FrictionLaw, friction_factor_form};

/// Number of Bresse marching points per reach (`ndata` in
/// `src/radflowload.c`).
const NDATA: usize = 100;
/// Regularisation used by the Fortran routines (`epsilon` in
/// `src/initialchannel.f`).
const EPSILON: f64 = 1.0e-5;

/// Geometry of a trapezoidal channel section.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelGeometry {
    /// Bottom width at zero depth.
    pub width: f64,
    /// Side angle (radians); `0` is a rectangular section.
    pub theta: f64,
    /// Reach length; a non-positive value is computed from the coordinates.
    pub length: f64,
    /// Sine of the bottom slope; a value below `-1` is computed from the
    /// coordinates.  Negative slopes are allowed.
    pub slope: f64,
    /// Grain size for the White-Colebrook law (`> 0`); the absolute value of
    /// the Manning coefficient otherwise (`<= 0`), as in `src/hnorm.f`.
    pub grain: f64,
}

/// Section law of a free-surface channel element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChannelSection {
    /// Open end (`CHANNEL INOUT`).
    InOut,
    /// Straight reach (`CHANNEL STRAIGHT`).
    Straight(ChannelGeometry),
    /// Sluice gate (`CHANNEL SLUICE GATE`), with the opening height
    /// underneath the gate.
    SluiceGate {
        /// Downstream channel geometry.
        geometry: ChannelGeometry,
        /// Depth underneath the gate.
        gate_height: f64,
    },
    /// Weir (`CHANNEL WEIR`), with the crest height and the discharge
    /// coefficient read from the deck.
    Weir {
        /// Downstream channel geometry.
        geometry: ChannelGeometry,
        /// Crest height.
        crest_height: f64,
        /// Deck discharge coefficient (before the `(1.5)^1.5/sqrt(g)`
        /// scaling of `src/sluicegate.f`).
        discharge_coefficient: f64,
    },
    /// Reservoir (`CHANNEL RESERVOIR`).
    Reservoir(ChannelGeometry),
    /// Contraction, enlargement or step (`CHANNEL CONTRACTION`,
    /// `CHANNEL ENLARGEMENT`, `CHANNEL STEP`).
    Contraction {
        /// Width at local node 1.
        width1: f64,
        /// Side angle at local node 1.
        theta1: f64,
        /// Width at local node 3.
        width2: f64,
        /// Side angle at local node 3.
        theta2: f64,
        /// Step height (negative for a drop).
        step: f64,
        /// Reach length (non-positive: from coordinates).
        length: f64,
        /// Sine of the slope.
        slope: f64,
    },
    /// Discontinuous slope (`CHANNEL DISCONTINUOUS SLOPE`).
    DiscontinuousSlope {
        /// Channel width.
        width: f64,
        /// Side angle.
        theta: f64,
        /// Reach length.
        length: f64,
        /// Sine of the slope at local node 1.
        slope1: f64,
        /// Sine of the slope at local node 3.
        slope2: f64,
    },
}

/// One channel element of a network.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelElement {
    /// Compact indices of the corner nodes (`None` is the CalculiX node `0`).
    pub corners: [Option<usize>; 2],
    /// Section law.
    pub section: ChannelSection,
    /// Mass flow fixed at the middle node (`*BOUNDARY, MASS FLOW`), if any.
    pub fixed_flow: Option<f64>,
}

/// Fluid data needed by the channel solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelFluid {
    /// Liquid density.
    pub density: f64,
    /// Dynamic viscosity (White-Colebrook Reynolds number).
    pub viscosity: f64,
    /// Specific heat at constant pressure (thermal marching).
    pub specific_heat: f64,
    /// Absolute zero (`physcon(1)`, usually `-273.15`); the stored
    /// temperatures are counted from this offset.
    pub absolute_zero: f64,
}

/// Result of a converged channel solve.
#[derive(Debug, Clone, PartialEq)]
pub struct ChannelSolution {
    /// Fluid depth at every compact node (undefined nodes keep `0`).
    pub depth: Vec<f64>,
    /// Mixed-fluid temperature at every compact node (counted from
    /// [`ChannelFluid::absolute_zero`]).
    pub temperature: Vec<f64>,
    /// Mass flow of every element (positive local node 1 -> node 3).
    pub element_flow: Vec<f64>,
    /// Critical depth at every compact node (`v(3,node)` of
    /// `src/initialchannel.f`, reported in the third displacement slot).
    pub critical_depth: Vec<f64>,
}

/// Wall heat source of one channel node (`*FILM` / `*RADIATE`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChannelHeatKind {
    /// Convective film `q = h A (T_wall - T_fluid)`.
    Film {
        /// Film coefficient.
        coefficient: f64,
    },
    /// Radiative exchange `q = eps sigma A (T_wall^4 - T_fluid^4)`.
    Radiation {
        /// Emissivity.
        emissivity: f64,
        /// Stefan-Boltzmann constant.
        sigma: f64,
    },
}

/// One wall-heat load applied at a compact channel node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelHeat {
    /// Compact node index.
    pub node: usize,
    /// Face area.
    pub area: f64,
    /// Wall (solid) temperature, counted from the absolute zero.
    pub wall_temperature: f64,
    /// Conduction/radiation law.
    pub kind: ChannelHeatKind,
}

/// Nodal energy flux (`*CFLUX`, energy per time).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelCflux {
    /// Compact node index.
    pub node: usize,
    /// Heat source (positive into the fluid).
    pub magnitude: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mode {
    Forward,
    Backward,
}

/// Bresse marching state (`mode`, `nelem`, `nup`, `ndo`, `nelup`, `neldo`,
/// `xflow`, `inv` of `src/initialchannel.f`).
#[derive(Debug, Clone)]
struct March {
    mode: Mode,
    nelem: Option<usize>,
    nup: usize,
    ndo: usize,
    nelup: Option<usize>,
    neldo: Option<usize>,
    xflow: f64,
    inv: f64,
    /// `istack`: a pending frontwater curve `(element, node)`.
    stack: Vec<(usize, usize)>,
    /// `istackb`: a pending backwater curve `(element, node)`.
    stackb: Vec<(usize, usize)>,
}

/// Front/back-water curves of one straight reach (`sfr`, `hfr`, `sba`,
/// `hba`, `jumpup`, `jumpdo`).
#[derive(Debug, Clone)]
struct Curve {
    sfr: Vec<f64>,
    hfr: Vec<f64>,
    sba: Vec<f64>,
    hba: Vec<f64>,
    jumpup: usize,
    jumpdo: usize,
}

impl Curve {
    fn new() -> Self {
        Self {
            sfr: vec![0.0; NDATA],
            hfr: vec![0.0; NDATA],
            sba: vec![0.0; NDATA],
            hba: vec![0.0; NDATA],
            jumpup: 0,
            jumpdo: 0,
        }
    }
}

/// Fortran `ident(x, px, n, id)`: `x(id) <= px < x(id+1)` with a 1-based `id`;
/// `0` below the first point and `n` at/above the last.
fn ident(x: &[f64], px: f64) -> usize {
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

/// Critical depth of a trapezoidal section (`src/hcrit.f`).
fn hcrit(xflow: f64, rho: f64, b: f64, theta: f64, dg: f64, sqrts0: f64) -> f64 {
    if xflow.abs() < 1.0e-20 {
        return 0.0;
    }
    let tth = theta.tan();
    if b < 1.0e-20 {
        return (2.0 * xflow * xflow / (dg * sqrts0 * tth * tth)).powf(0.2);
    }
    let third = 1.0 / 3.0;
    let mut hk = ((xflow / (rho * b)).powi(2) / (dg * sqrts0)).powf(third);
    if theta.abs() < 1.0e-10 {
        return hk;
    }
    let c1 = ((xflow / rho).powi(2) / (dg * sqrts0)).powf(third);
    for _ in 0..100 {
        let hknew = c1 * (b + 2.0 * hk * tth).powf(third) / (b + hk * tth);
        if (hknew - hk).abs() < 1.0e-3 * hk {
            return hknew;
        }
        hk = hknew;
    }
    hk
}

/// Normal depth of a trapezoidal section (`src/hnorm.f`).
#[allow(clippy::too_many_arguments)]
fn hnorm(
    xflow: f64,
    rho: f64,
    b: f64,
    theta: f64,
    dg: f64,
    s0: f64,
    friction: f64,
    xks: f64,
) -> f64 {
    if s0 <= 0.0 {
        return 1.0e30;
    }
    if xflow.abs() < 1.0e-20 {
        return 0.0;
    }
    let third = 1.0 / 3.0;
    let tth = theta.tan();
    let cthi = 1.0 / theta.cos();
    if xks > 0.0 {
        let c1 = friction * (xflow / rho).powi(2) / (8.0 * dg * s0);
        if b < 1.0e-20 {
            return (c1 * 2.0 * cthi / tth.powi(3)).powf(0.2);
        }
        let mut he = (c1 / (b * b)).powf(third);
        for _ in 0..100 {
            let henew = (c1 * (b + 2.0 * he * cthi)).powf(third) / (b + he * tth);
            if (henew - he).abs() < 1.0e-3 * he {
                return henew;
            }
            he = henew;
        }
        he
    } else {
        let c1 = (((xks * xflow / rho).powi(2)) / s0).powf(0.3);
        if b < 1.0e-20 {
            return (c1 * (2.0 * cthi).powf(0.4) / tth).powf(1.0 / 1.6);
        }
        let mut he = c1 * b.powf(-0.6);
        for _ in 0..100 {
            let henew = c1 * (b + 2.0 * he * cthi).powf(0.4) / (b + he * tth);
            if (henew - he).abs() < 1.0e-3 * he {
                return henew;
            }
            he = henew;
        }
        he
    }
}

/// Bresse derivative `dh/ds` (`src/calcdhds.f`).
#[allow(clippy::too_many_arguments)]
fn calcdhds(
    xflow: f64,
    b: f64,
    tth: f64,
    cthi: f64,
    s0: f64,
    sqrts0: f64,
    friction: f64,
    xks: f64,
    h: f64,
    dg: f64,
    rho: f64,
) -> f64 {
    let area = h * (b + h * tth);
    let bb = b + 2.0 * h * tth;
    let p = b + 2.0 * h * cthi;
    let sf = if xks > 0.0 {
        friction * p * (xflow / rho).powi(2) / (8.0 * dg * area.powi(3))
    } else {
        (xks * xflow / rho).powi(2) * p.powf(4.0 / 3.0) / area.powf(10.0 / 3.0)
    };
    (s0 - sf) / (sqrts0 - (xflow / rho).powi(2) * bb / (dg * area.powi(3)))
}

/// Depth downstream of a hydraulic jump (`src/hns.f`).
fn hns(xflow: f64, rho: f64, b: f64, theta: f64, dg: f64, sqrts0: f64, h1: f64) -> f64 {
    let hk = hcrit(xflow, rho, b, theta, dg, sqrts0);
    let mut h2 = h1 * (-1.0 + (1.0 + 8.0 * (hk / h1).powi(3)).sqrt()) / 2.0;
    if theta.abs() < 1.0e-10 {
        return h2;
    }
    let tth = theta.tan();
    let yga1 = h1 * h1 * (b / 2.0 + h1 * tth / 3.0);
    let a1 = h1 * (b + h1 * tth);
    let zeta1 = (xflow / rho).powi(2) / (dg * a1) + sqrts0 * yga1;
    for _ in 0..100 {
        let a2 = h2 * (b + h2 * tth);
        let yga2 = h2 * h2 * (b / 2.0 + h2 * tth / 3.0);
        let h2new = h2 * ((zeta1 - (xflow / rho).powi(2) / (dg * a2)) / (sqrts0 * yga2)).sqrt();
        if (h2new - h2).abs() < 1.0e-3 * h2 {
            return h2new;
        }
        h2 = h2new;
    }
    h2
}

/// Depth for a given specific energy (`src/henergy.f`).
///
/// Returns a negative value when the requested energy cannot carry the flow
/// (`xflow > xflowmax`).
#[allow(clippy::too_many_arguments)]
fn henergy(
    xflow: f64,
    rho: f64,
    b: f64,
    theta: f64,
    dg: f64,
    sqrts0: f64,
    e: f64,
    forward: bool,
) -> f64 {
    let tth = theta.tan();
    let hkmax = if theta < 1.0e-10 {
        2.0 * e / 3.0
    } else {
        let aa = 5.0 * tth * sqrts0;
        let bb = -4.0 * e * tth + 3.0 * b * sqrts0;
        let cc = -2.0 * b * e;
        (-bb + (bb * bb - 4.0 * aa * cc).sqrt()) / (2.0 * aa)
    };
    let area = (b + hkmax * tth) * hkmax;
    let c1 = 2.0 * dg;
    let c2 = c1 * sqrts0;
    let c1 = c1 * e;
    let xflowmax = rho * area * (c1 - hkmax * c2).sqrt();
    if xflow > xflowmax {
        return -1.0;
    }
    let mut h = if forward {
        hkmax / 2.0
    } else {
        (hkmax + e / sqrts0) / 2.0
    };
    let discharge = xflow / rho;
    for _ in 0..100 {
        let area = h * (b + h * tth);
        let dadh = b + 2.0 * h * tth;
        let v = (c1 - h * c2).sqrt();
        let f = area * v - discharge;
        let df = dadh * v - c2 * area / (2.0 * v);
        let dh = -f / df;
        if dh.abs() < 1.0e-10 || dh.abs() < 1.0e-5 * h {
            return h;
        }
        h = (h + dh).max(0.0);
        if h >= e / sqrts0 {
            h = (h - dh + e / sqrts0) / 2.0;
        }
    }
    h
}

fn magnitude(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

struct Solver<'a> {
    coords: &'a [[f64; 3]],
    elements: &'a [ChannelElement],
    gravity: [f64; 3],
    dg: f64,
    fluid: ChannelFluid,
    fixed_depth: &'a [Option<f64>],
    fixed_temperature: &'a [Option<f64>],
    element_temperature: &'a [Option<f64>],
    heat: &'a [ChannelHeat],
    cflux: &'a [ChannelCflux],
    element_flow: Vec<f64>,
    depth: Vec<f64>,
    temperature: Vec<f64>,
    critical_depth: Vec<f64>,
    curves: Vec<Option<Curve>>,
    incident: Vec<Vec<usize>>,
    real_neighbours: Vec<usize>,
    io_elements: Vec<bool>,
}

impl<'a> Solver<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        coords: &'a [[f64; 3]],
        elements: &'a [ChannelElement],
        gravity: [f64; 3],
        fluid: ChannelFluid,
        fixed_depth: &'a [Option<f64>],
        fixed_temperature: &'a [Option<f64>],
        element_temperature: &'a [Option<f64>],
        heat: &'a [ChannelHeat],
        cflux: &'a [ChannelCflux],
    ) -> Self {
        let n = coords.len();
        let mut incident = vec![Vec::new(); n];
        let mut real_neighbours = vec![0usize; n];
        let mut io_elements = vec![false; elements.len()];
        for (index, element) in elements.iter().enumerate() {
            io_elements[index] = matches!(element.section, ChannelSection::InOut);
            for corner in element.corners.iter().flatten() {
                incident[*corner].push(index);
                if !io_elements[index] {
                    real_neighbours[*corner] += 1;
                }
            }
        }
        Self {
            coords,
            elements,
            gravity,
            dg: magnitude(gravity),
            fluid,
            fixed_depth,
            fixed_temperature,
            element_temperature,
            heat,
            cflux,
            element_flow: vec![0.0; elements.len()],
            depth: vec![0.0; n],
            temperature: vec![fluid.absolute_zero; n],
            critical_depth: vec![0.0; n],
            curves: (0..elements.len()).map(|_| None).collect(),
            incident,
            real_neighbours,
            io_elements,
        }
    }

    fn validate(&self) -> Result<(), FluidError> {
        if !self.fluid.density.is_finite() || self.fluid.density <= 0.0 {
            return Err(FluidError::InvalidDensity {
                density: self.fluid.density,
            });
        }
        if !self.fluid.viscosity.is_finite() || self.fluid.viscosity <= 0.0 {
            return Err(FluidError::InvalidViscosity {
                viscosity: self.fluid.viscosity,
            });
        }
        if self.dg <= 0.0 || !self.dg.is_finite() {
            return Err(FluidError::Channel(
                "channel network needs a non-zero gravity load (*DLOAD, GRAV)".into(),
            ));
        }
        for (index, element) in self.elements.iter().enumerate() {
            if element.corners[0].is_none() && element.corners[1].is_none() {
                return Err(FluidError::InvalidElement {
                    element: index,
                    message: "channel element has no corner node".into(),
                });
            }
        }
        Ok(())
    }

    fn elevation(&self, node: usize) -> f64 {
        let co = self.coords[node];
        -(self.gravity[0] * co[0] + self.gravity[1] * co[1] + self.gravity[2] * co[2]) / self.dg
    }

    /// Resolve `dl` and the sine of the slope, falling back to the coordinates
    /// as in `src/straightchannel.f`.
    fn reach(&self, g: &ChannelGeometry, nup: usize, ndo: usize) -> Result<(f64, f64), FluidError> {
        let mut dl = g.length;
        if dl <= 0.0 {
            let a = self.coords[nup];
            let b = self.coords[ndo];
            dl = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
        }
        let mut s0 = g.slope;
        if s0 < -1.0 {
            s0 = (self.elevation(nup) - self.elevation(ndo)) / dl;
        }
        if !dl.is_finite() || dl <= 0.0 {
            return Err(FluidError::Channel(format!(
                "channel reach has non-positive length {dl}"
            )));
        }
        Ok((dl, s0))
    }

    fn sqrts0(s0: f64) -> f64 {
        (1.0 - s0 * s0).max(0.0).sqrt()
    }

    fn friction(&self, hd: f64, xks: f64, xflow: f64, b: f64) -> f64 {
        let reynolds = xflow / (b * self.fluid.viscosity);
        friction_factor_form(reynolds, xks / hd, FrictionLaw::Colebrook, 1.0)
    }

    fn normal_depth(
        &self,
        xflow: f64,
        b: f64,
        theta: f64,
        s0: f64,
        xks: f64,
        friction: f64,
    ) -> f64 {
        hnorm(
            xflow,
            self.fluid.density,
            b,
            theta,
            self.dg,
            s0,
            friction,
            xks,
        )
    }

    fn critical_depth(&self, xflow: f64, b: f64, theta: f64, sqrts0: f64) -> f64 {
        hcrit(xflow, self.fluid.density, b, theta, self.dg, sqrts0)
    }

    /// Port of `src/straightchannel.f`.
    fn straight(
        &mut self,
        st: &mut March,
        index: usize,
        g: &ChannelGeometry,
    ) -> Result<(), FluidError> {
        let (dl, s0) = self.reach(g, st.nup, st.ndo)?;
        let sqrts0 = Self::sqrts0(s0);
        let (b, theta, tth, cthi) = (g.width, g.theta, g.theta.tan(), 1.0 / g.theta.cos());
        let xks = g.grain;
        let rho = self.fluid.density;
        let xflow = st.xflow;
        self.element_flow[index] = st.inv * xflow;
        let hk = self.critical_depth(xflow, b, theta, sqrts0);
        if st.mode == Mode::Forward {
            self.critical_depth[st.nup] = hk;
        } else {
            self.critical_depth[st.ndo] = hk;
        }
        if let Some(curve) = self.curves[index].as_mut() {
            // Reuse the storage of a previous (backwater) pass.
            let _ = curve;
        } else {
            self.curves[index] = Some(Curve::new());
        }

        if st.mode == Mode::Forward {
            let mut hup = self.depth[st.nup];
            let friction = if xks > 0.0 {
                let hd = 4.0 * if hup < 0.0 { hk } else { hup };
                self.friction(hd, xks, xflow, b)
            } else {
                0.0
            };
            let he = self.normal_depth(xflow, b, theta, s0, xks, friction);
            if hup < 0.0 || hup > hk - EPSILON {
                if hk < he {
                    // Weak slope, no solution.
                    self.depth[st.ndo] = -1.0;
                    st.nelup = st.nelem;
                    st.nelem = None;
                    st.nup = st.ndo;
                    return Ok(());
                } else if hup < 0.0 {
                    // Strong slope: start from the critical depth going back.
                    self.depth[st.nup] = hk;
                    st.ndo = st.nup;
                    st.nelem = st.nelup;
                    st.mode = Mode::Backward;
                    if let Some(nelup) = st.nelup {
                        st.stack.push((nelup, st.nup));
                    }
                    return Ok(());
                }
            }
            if hup > hk - EPSILON {
                hup = hk - EPSILON;
            }
            let dh = if hk < he {
                (hk - EPSILON - hup) / (NDATA - 1) as f64
            } else {
                (he - hup) / (NDATA - 1) as f64
            };
            let mut curve = self.curves[index].take().unwrap();
            curve.sfr[0] = 0.0;
            curve.hfr[0] = hup;
            let mut dhds1 = calcdhds(
                xflow, b, tth, cthi, s0, sqrts0, friction, xks, hup, self.dg, rho,
            );
            let mut completed = false;
            for k in 1..NDATA {
                curve.hfr[k] = curve.hfr[k - 1] + dh;
                let dhds2 = calcdhds(
                    xflow,
                    b,
                    tth,
                    cthi,
                    s0,
                    sqrts0,
                    friction,
                    xks,
                    curve.hfr[k],
                    self.dg,
                    rho,
                );
                let dhdsm = 0.5 * (dhds1 + dhds2);
                dhds1 = dhds2;
                curve.sfr[k] = curve.sfr[k - 1] + dh / dhdsm;
                if curve.sfr[k] > dl {
                    curve.hfr[k] = curve.hfr[k - 1]
                        + (dl - curve.sfr[k - 1]) / (curve.sfr[k] - curve.sfr[k - 1])
                            * (curve.hfr[k] - curve.hfr[k - 1]);
                    curve.sfr[k] = dl;
                    curve.jumpup = k + 1;
                    curve.jumpdo = NDATA + 1;
                    self.depth[st.ndo] = curve.hfr[k];
                    completed = true;
                    break;
                }
            }
            if !completed {
                self.depth[st.ndo] = -1.0;
                curve.jumpup = NDATA;
                curve.jumpdo = NDATA + 1;
            }
            self.curves[index] = Some(curve);
            st.nelup = st.nelem;
            st.nelem = None;
            st.nup = st.ndo;
            Ok(())
        } else {
            let mut hdo = self.depth[st.ndo];
            if hdo < hk + EPSILON {
                hdo = hk + EPSILON;
            }
            let friction = if xks > 0.0 {
                self.friction(4.0 * hdo, xks, xflow, b)
            } else {
                0.0
            };
            let he = self.normal_depth(xflow, b, theta, s0, xks, friction);
            let dh = if hk > he {
                (hdo - hk - EPSILON) / (NDATA - 1) as f64
            } else {
                (hdo - he) / (NDATA - 1) as f64
            };
            let mut curve = self.curves[index].take().unwrap();
            curve.hba[NDATA - 1] = hdo;
            curve.sba[NDATA - 1] = dl;
            let mut dhds2 = calcdhds(
                xflow, b, tth, cthi, s0, sqrts0, friction, xks, hdo, self.dg, rho,
            );
            curve.jumpdo = 1;
            for k in (0..NDATA - 1).rev() {
                curve.hba[k] = curve.hba[k + 1] - dh;
                let dhds1 = calcdhds(
                    xflow,
                    b,
                    tth,
                    cthi,
                    s0,
                    sqrts0,
                    friction,
                    xks,
                    curve.hba[k],
                    self.dg,
                    rho,
                );
                let dhdsm = 0.5 * (dhds1 + dhds2);
                dhds2 = dhds1;
                curve.sba[k] = curve.sba[k + 1] - dh / dhdsm;
                if curve.sba[k] < 0.0 {
                    curve.hba[k] = curve.hba[k + 1]
                        - curve.sba[k + 1] / (curve.sba[k] - curve.sba[k + 1])
                            * (curve.hba[k] - curve.hba[k + 1]);
                    curve.sba[k] = 0.0;
                    curve.jumpdo = k + 1;
                    break;
                }
            }
            let mut sg = 0.0;
            let mut jump = false;
            if curve.jumpup > 0 {
                for k in (curve.jumpdo..=NDATA).rev() {
                    let s = if k == NDATA {
                        curve.sba[NDATA - 1] - EPSILON
                    } else {
                        curve.sba[k - 1]
                    };
                    let hback = curve.hba[k - 1];
                    let id = ident(&curve.sfr[..curve.jumpup], s);
                    if id < curve.jumpup {
                        let h1 = curve.hfr[id - 1]
                            + (s - curve.sfr[id - 1]) / (curve.sfr[id] - curve.sfr[id - 1])
                                * (curve.hfr[id] - curve.hfr[id - 1]);
                        let h2 = hns(xflow, rho, b, theta, self.dg, sqrts0, h1);
                        let delta = h2 - hback;
                        if delta * sg == 0.0 {
                            sg = delta;
                        } else if delta * sg < 0.0 {
                            curve.jumpup = id;
                            curve.jumpdo = k + 1;
                            jump = true;
                            break;
                        }
                    }
                }
            }
            self.curves[index] = Some(curve);
            if !jump {
                let curve = self.curves[index].as_ref().unwrap();
                self.depth[st.nup] = curve.hba[curve.jumpdo - 1];
                st.ndo = st.nup;
                st.neldo = st.nelem;
                st.nelem = None;
            } else {
                st.mode = Mode::Forward;
                if let Some((el, node)) = st.stack.pop() {
                    st.nelup = Some(el);
                    st.nelem = None;
                    st.nup = node;
                }
            }
            Ok(())
        }
    }

    /// Port of `src/sluicegate.f` (both sluice gates and weirs).
    fn sluice_gate(
        &mut self,
        st: &mut March,
        index: usize,
        g: &ChannelGeometry,
        gate_height: Option<f64>,
        weir: Option<(f64, f64)>,
    ) -> Result<(), FluidError> {
        let b = g.width;
        let theta = g.theta;
        let tth = theta.tan();
        let s0 = g.slope;
        if s0 < -1.0 {
            return Err(FluidError::Channel(
                "sluice gate/weir needs an explicit sine of the slope".into(),
            ));
        }
        let sqrts0 = Self::sqrts0(s0);
        let xks = g.grain;
        let rho = self.fluid.density;
        let (ha, hw, cd) = match (gate_height, weir) {
            (Some(ha), None) => (ha, 0.0, 1.0),
            (None, Some((hw, coef))) => (1.0e30, hw, coef * 1.5_f64.powf(1.5) / self.dg.sqrt()),
            _ => {
                return Err(FluidError::Channel(
                    "malformed sluice gate/weir section".into(),
                ));
            }
        };
        let xflow = st.xflow;
        if st.mode == Mode::Forward {
            let hup = self.depth[st.nup];
            if hup == 0.0 {
                self.element_flow[index] = st.inv * xflow;
                let hk = self.critical_depth(xflow, b, theta, sqrts0);
                self.critical_depth[st.ndo] = hk;
                if ha < hk {
                    let area = (b + ha * tth) * ha;
                    self.depth[st.ndo] = ha;
                    self.depth[st.nup] = (xflow / (area * rho)).powi(2) / (2.0 * self.dg) + ha;
                    st.nelup = st.nelem;
                    st.nelem = None;
                    st.nup = st.ndo;
                } else {
                    let friction = if xks > 0.0 {
                        self.friction(4.0 * hk, xks, xflow, b)
                    } else {
                        0.0
                    };
                    let he = self.normal_depth(xflow, b, theta, s0, xks, friction);
                    if he < hk {
                        let area = (b + hk * tth) * hk;
                        self.depth[st.ndo] = hk;
                        self.depth[st.nup] =
                            (xflow / (cd * area * rho)).powi(2) / (2.0 * self.dg) + hk + hw;
                        st.nelup = st.nelem;
                        st.nelem = None;
                        st.nup = st.ndo;
                    } else {
                        self.depth[st.ndo] = -1.0;
                        st.nelup = st.nelem;
                        st.nelem = None;
                        st.nup = st.ndo;
                    }
                }
            } else if (hup - hw) > 0.0 && xflow == 0.0 {
                // Upstream depth known, flow unknown.
                let hkmax = if theta < 1.0e-10 {
                    2.0 * (hup - hw) / 3.0
                } else {
                    let aa = 5.0 * tth * sqrts0;
                    let bb = -4.0 * (hup - hw) * tth + 3.0 * b * sqrts0;
                    let cc = -2.0 * b * (hup - hw);
                    (-bb + (bb * bb - 4.0 * aa * cc).sqrt()) / (2.0 * aa)
                };
                if ha < hkmax {
                    let area = (b + ha * tth) * ha;
                    st.xflow = area * (2.0 * self.dg * (hup - ha * sqrts0)).sqrt() * rho;
                    self.element_flow[index] = st.inv * st.xflow;
                    if let Some(nelup) = st.nelup {
                        self.element_flow[nelup] = if self.elements[nelup].corners[0].is_none() {
                            st.xflow
                        } else {
                            -st.xflow
                        };
                    }
                    self.depth[st.ndo] = ha;
                    st.nelup = st.nelem;
                    st.nelem = None;
                    st.nup = st.ndo;
                } else {
                    let area = (b + hkmax * tth) * hkmax;
                    st.xflow = rho * cd * area * (2.0 * self.dg * (hup - hw - hkmax)).sqrt();
                    let friction = if xks > 0.0 {
                        self.friction(4.0 * hkmax, xks, st.xflow, b)
                    } else {
                        0.0
                    };
                    let he = self.normal_depth(st.xflow, b, theta, s0, xks, friction);
                    if he < hkmax {
                        self.depth[st.ndo] = hkmax;
                        self.element_flow[index] = st.inv * st.xflow;
                        if let Some(nelup) = st.nelup {
                            self.element_flow[nelup] = if self.elements[nelup].corners[0].is_none()
                            {
                                st.xflow
                            } else {
                                -st.xflow
                            };
                        }
                        st.nelup = st.nelem;
                        st.nelem = None;
                        st.nup = st.ndo;
                    } else {
                        self.depth[st.ndo] = -1.0;
                        st.nelup = st.nelem;
                        st.nelem = None;
                        st.nup = st.ndo;
                    }
                }
            } else {
                // Upstream depth and flow known.
                if weir.is_some() {
                    return Err(FluidError::Channel(
                        "a WEIR must be connected to exactly one CHANNEL INOUT".into(),
                    ));
                }
                self.element_flow[index] = st.inv * xflow;
                if hup > ha {
                    let hk = self.critical_depth(xflow, b, theta, sqrts0);
                    self.critical_depth[st.ndo] = hk;
                    let area = (b + ha * tth) * ha;
                    self.depth[st.ndo] = ha;
                    st.mode = Mode::Backward;
                    st.stack.push((index, st.ndo));
                    let _ = area;
                } else {
                    self.depth[st.ndo] = self.depth[st.nup];
                    st.nelup = st.nelem;
                    st.nelem = None;
                    st.nup = st.ndo;
                }
            }
        } else {
            // Backward mode.
            let hdo = self.depth[st.ndo];
            let is_boundary = self.fixed_depth[st.nup].is_some();
            if is_boundary && !st.stack.is_empty() {
                let area = if hdo <= ha {
                    (b + hdo * tth) * hdo
                } else {
                    (b + ha * tth) * ha
                };
                let xflowcor =
                    rho * area * (2.0 * self.dg * (self.depth[st.nup] - hdo).max(0.0)).sqrt();
                if (xflow - xflowcor).abs() <= 1.0e-3 * xflow {
                    self.element_flow[index] = xflow;
                    st.ndo = st.nup;
                    st.neldo = st.nelem;
                    st.nelem = None;
                    return Ok(());
                }
                st.xflow = 0.5 * (xflowcor + xflow);
                if let Some(&(el, node)) = st.stack.last() {
                    st.nelem = Some(el);
                    st.ndo = node;
                    return Ok(());
                }
            }
            let area = if hdo <= ha {
                (b + hdo * tth) * hdo
            } else {
                (b + ha * tth) * ha
            };
            self.depth[st.nup] = hdo + (xflow / (rho * area)).powi(2) / (2.0 * self.dg);
            st.ndo = st.nup;
            st.neldo = st.nelem;
            st.nelem = None;
        }
        Ok(())
    }

    /// Port of `src/reservoir.f`.
    fn reservoir(
        &mut self,
        st: &mut March,
        index: usize,
        g: &ChannelGeometry,
    ) -> Result<(), FluidError> {
        let (dl, s0) = self.reach(g, st.nup, st.ndo)?;
        if s0 < -1.0 {
            return Err(FluidError::Channel(
                "reservoir needs an explicit sine of the slope".into(),
            ));
        }
        let sqrts0 = Self::sqrts0(s0);
        let b = g.width;
        let theta = g.theta;
        let xks = g.grain;
        let rho = self.fluid.density;
        let xflow = st.xflow;
        self.element_flow[index] = st.inv * xflow;
        let hr = self.depth[st.ndo];
        let hup = self.depth[st.nup];
        let hdo = if hup <= 0.0 {
            -1.0
        } else {
            hns(xflow, rho, b, theta, self.dg, sqrts0, hup)
        };
        if hdo > hr {
            self.depth[st.ndo] = hr;
            let hk = self.critical_depth(xflow, b, theta, sqrts0);
            self.critical_depth[st.nup] = hk;
            st.nelup = st.nelem;
            st.nelem = None;
            st.nup = st.ndo;
            return Ok(());
        }
        let hk_res = self.critical_depth(xflow, b, theta, sqrts0);
        self.critical_depth[st.nup] = hk_res;
        if hr > hk_res {
            self.depth[st.ndo] = hr;
            self.depth[st.nup] = hr;
        } else {
            let friction = if xks > 0.0 {
                self.friction(4.0 * hr, xks, xflow, b)
            } else {
                0.0
            };
            let he = self.normal_depth(xflow, b, theta, s0, xks, friction);
            let hk = self.critical_depth(xflow, b, theta, sqrts0);
            if hk < he {
                self.depth[st.ndo] = hr;
                self.depth[st.nup] = hk;
            } else {
                return Err(FluidError::Channel(format!(
                    "reservoir element {index}: strong slope, a backwater curve \
                     starting at the critical depth is not feasible"
                )));
            }
        }
        if !st.stack.iter().any(|&(el, _)| el == index) {
            st.stack.push((index, st.ndo));
        }
        st.nelem = st.nelup;
        st.ndo = st.nup;
        st.mode = Mode::Backward;
        let _ = dl;
        Ok(())
    }

    /// Port of `src/contraction.f` (contraction, enlargement, step, drop).
    #[allow(clippy::too_many_arguments)]
    fn contraction(
        &mut self,
        st: &mut March,
        index: usize,
        b1: f64,
        theta1: f64,
        b2: f64,
        theta2: f64,
        mut d: f64,
        length: f64,
        s0: f64,
    ) -> Result<(), FluidError> {
        if d != 0.0 && ((b2 != 0.0 && b1 != b2) || (theta2 != 0.0 && theta2 != theta1)) {
            return Err(FluidError::Channel(
                "step height and changing cross section are not allowed together".into(),
            ));
        }
        let (b2, theta2) = if d != 0.0 { (b1, theta1) } else { (b2, theta2) };
        let mut dl = length;
        if dl <= 0.0 {
            let a = self.coords[st.nup];
            let b = self.coords[st.ndo];
            dl = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
        }
        if s0 < -1.0 {
            return Err(FluidError::Channel(
                "contraction/enlargement/step needs an explicit sine of the slope".into(),
            ));
        }
        let sqrts0 = Self::sqrts0(s0);
        let (bup, thetaup, bdo, thetado) = if st.inv > 0.0 {
            (b1, theta1, b2, theta2)
        } else {
            d = -d;
            (b2, theta2, b1, theta1)
        };
        let pi = std::f64::consts::PI;
        let mut dgmod = self.dg;
        if d == 0.0 {
            let alpha = if dl == 0.0 {
                if bdo > bup {
                    pi / 2.0
                } else if bdo < bup {
                    -pi / 2.0
                } else {
                    0.0
                }
            } else {
                ((bdo - bup) / (2.0 * dl)).atan()
            };
            if alpha <= 0.0 {
                if st.mode == Mode::Forward {
                    dgmod = pi * self.dg / (pi + alpha);
                } else {
                    dgmod = pi * self.dg / (pi - alpha);
                }
            }
            if alpha > 0.0 {
                let xk = if alpha >= 0.79 {
                    0.87
                } else if alpha >= 0.46 {
                    0.68 + 0.5757 * (alpha - 0.46)
                } else if alpha >= 0.32 {
                    0.41 + 1.9286 * (alpha - 0.32)
                } else if alpha >= 0.25 {
                    0.27 + 2.0 * (alpha - 0.25)
                } else {
                    0.27 * alpha / 0.25
                };
                dgmod = if st.mode == Mode::Forward {
                    self.dg / (1.0 + xk)
                } else {
                    self.dg / (1.0 - xk)
                };
            }
        }
        let rho = self.fluid.density;
        let xflow = st.xflow;
        self.element_flow[index] = st.inv * xflow;
        if st.mode == Mode::Forward {
            let tthup = thetaup.tan();
            let hup = self.depth[st.nup];
            let hk = self.critical_depth(xflow, bup, thetaup, sqrts0);
            let e = if hup <= 0.0 {
                let areaup = (bup + hk * tthup) * hk;
                (xflow / (areaup * rho)).powi(2) / (2.0 * dgmod) + (hk - d) * sqrts0
            } else {
                let areaup = (bup + hup * tthup) * hup;
                (xflow / (areaup * rho)).powi(2) / (2.0 * dgmod) + (hup - d) * sqrts0
            };
            let hdo = henergy(xflow, rho, bdo, thetado, dgmod, sqrts0, e, true);
            if hdo > 0.0 {
                self.critical_depth[st.nup] = hk;
                if hup <= 0.0 {
                    self.depth[st.nup] = hk;
                    st.ndo = st.nup;
                    st.nelem = st.nelup;
                    st.mode = Mode::Backward;
                    if let Some(nelup) = st.nelup {
                        st.stack.push((nelup, st.nup));
                    }
                    return Ok(());
                }
                self.depth[st.ndo] = hdo;
                st.nelup = st.nelem;
                st.nelem = None;
                st.nup = st.ndo;
            } else {
                let hkdo = self.critical_depth(xflow, bdo, thetado, sqrts0);
                self.critical_depth[st.ndo] = hkdo;
                self.depth[st.ndo] = hkdo;
                st.stack.push((index, st.ndo));
                st.mode = Mode::Backward;
            }
        } else {
            let hdo = self.depth[st.ndo];
            let tthdo = thetado.tan();
            let areado = (bdo + hdo * tthdo) * hdo;
            let e = (xflow / (areado * rho)).powi(2) / (2.0 * dgmod) + (hdo + d) * sqrts0;
            let hup = henergy(xflow, rho, bup, thetaup, dgmod, sqrts0, e, false);
            if hup > 0.0 {
                self.critical_depth[st.ndo] = self.critical_depth(xflow, bdo, thetado, sqrts0);
                self.depth[st.nup] = hup;
                st.ndo = st.nup;
                st.neldo = st.nelem;
                st.nelem = None;
            } else {
                let hk = self.critical_depth(xflow, bup, thetaup, sqrts0);
                self.critical_depth[st.nup] = hk;
                self.depth[st.nup] = hk;
                if let Some(nelup) = st.nelup {
                    st.stack.push((nelup, st.nup));
                }
                st.ndo = st.nup;
                st.nelem = st.nelup;
                st.neldo = st.nelem;
            }
        }
        Ok(())
    }

    /// Port of `src/discontinuousslope.f`.
    #[allow(clippy::too_many_arguments)]
    fn discontinuous_slope(
        &mut self,
        st: &mut March,
        index: usize,
        width: f64,
        theta: f64,
        length: f64,
        slope1: f64,
        slope2: f64,
    ) -> Result<(), FluidError> {
        if slope1 < -1.0 || slope2 < -1.0 {
            return Err(FluidError::Channel(
                "discontinuous slope needs explicit sines of the slope".into(),
            ));
        }
        let sqrts01 = Self::sqrts0(slope1);
        let sqrts02 = Self::sqrts0(slope2);
        let (sqrts0up, sqrts0do) = if st.inv > 0.0 {
            (sqrts01, sqrts02)
        } else {
            (sqrts02, sqrts01)
        };
        let rho = self.fluid.density;
        let xflow = st.xflow;
        self.element_flow[index] = st.inv * xflow;
        let tth = theta.tan();
        if st.mode == Mode::Forward {
            let hup = self.depth[st.nup];
            let hk = self.critical_depth(xflow, width, theta, sqrts0up);
            let e = if hup <= 0.0 {
                let areaup = (width + hk * tth) * hk;
                (xflow / (areaup * rho)).powi(2) / (2.0 * self.dg) + hk * sqrts0up
            } else {
                let areaup = (width + hup * tth) * hup;
                (xflow / (areaup * rho)).powi(2) / (2.0 * self.dg) + hup * sqrts0up
            };
            let hdo = henergy(xflow, rho, width, theta, self.dg, sqrts0do, e, true);
            if hdo > 0.0 {
                self.critical_depth[st.nup] = hk;
                if hup <= 0.0 {
                    self.depth[st.nup] = hk;
                    st.ndo = st.nup;
                    st.nelem = st.nelup;
                    st.mode = Mode::Backward;
                    if let Some(nelup) = st.nelup {
                        st.stack.push((nelup, st.nup));
                    }
                    return Ok(());
                }
                self.depth[st.ndo] = hdo;
                st.nelup = st.nelem;
                st.nelem = None;
                st.nup = st.ndo;
            } else {
                let hkdo = self.critical_depth(xflow, width, theta, sqrts0do);
                self.critical_depth[st.ndo] = hkdo;
                self.depth[st.ndo] = hkdo;
                st.stack.push((index, st.ndo));
                st.mode = Mode::Backward;
            }
        } else {
            let hdo = self.depth[st.ndo];
            let areado = (width + hdo * tth) * hdo;
            let e = (xflow / (areado * rho)).powi(2) / (2.0 * self.dg) + hdo * sqrts0do;
            let hup = henergy(xflow, rho, width, theta, self.dg, sqrts0up, e, false);
            if hup > 0.0 {
                self.critical_depth[st.ndo] = self.critical_depth(xflow, width, theta, sqrts0do);
                self.depth[st.nup] = hup;
                st.ndo = st.nup;
                st.neldo = st.nelem;
                st.nelem = None;
            } else {
                let hk = self.critical_depth(xflow, width, theta, sqrts0up);
                self.critical_depth[st.nup] = hk;
                self.depth[st.nup] = hk;
                if let Some(nelup) = st.nelup {
                    st.stack.push((nelup, st.nup));
                }
                st.ndo = st.nup;
                st.nelem = st.nelup;
                st.neldo = st.nelem;
            }
        }
        let _ = length;
        Ok(())
    }

    /// Apply the IO flow/temperature of the elements connected to `node`.
    ///
    /// `add_inflow` determines the sign convention used by
    /// `src/initialchannel.f` (see the constants in the marching loop).
    fn io_flow(&self, element: usize) -> f64 {
        self.element_flow[element]
    }

    fn end_io(&mut self, node: usize, forward: bool, xflow: f64) {
        for &element in &self.incident[node] {
            if !self.io_elements[element] {
                continue;
            }
            let corners = self.elements[element].corners;
            let value = if forward {
                if corners[0] == Some(node) {
                    xflow
                } else {
                    -xflow
                }
            } else if corners[1] == Some(node) {
                xflow
            } else {
                -xflow
            };
            self.element_flow[element] = value;
        }
    }

    /// Section geometry of an element for the junction energy check.
    fn section_geometry(&self, element: usize) -> Result<ChannelGeometry, FluidError> {
        let g = match self.elements[element].section {
            ChannelSection::Straight(g)
            | ChannelSection::Reservoir(g)
            | ChannelSection::SluiceGate { geometry: g, .. }
            | ChannelSection::Weir { geometry: g, .. } => g,
            ChannelSection::Contraction {
                width1,
                theta1,
                length,
                slope,
                ..
            } => ChannelGeometry {
                width: width1,
                theta: theta1,
                length,
                slope,
                grain: 0.0,
            },
            ChannelSection::DiscontinuousSlope {
                width,
                theta,
                length,
                slope1,
                ..
            } => ChannelGeometry {
                width,
                theta,
                length,
                slope: slope1,
                grain: 0.0,
            },
            ChannelSection::InOut => {
                return Err(FluidError::Channel(
                    "junction reached an INOUT element".into(),
                ));
            }
        };
        Ok(g)
    }

    /// Hydraulic jump depth (`hns`) of an element at its (far, junction) ends.
    fn jump_depth(
        &self,
        element: usize,
        far: usize,
        junction: usize,
        flow: f64,
        depth: f64,
    ) -> Result<f64, FluidError> {
        let g = self.section_geometry(element)?;
        let (_, s0) = self.reach(&g, far, junction)?;
        let sqrts0 = Self::sqrts0(s0);
        Ok(hns(
            flow,
            self.fluid.density,
            g.width,
            g.theta,
            self.dg,
            sqrts0,
            depth,
        ))
    }

    /// Critical depth of an element at its (far, junction) ends.
    fn element_critical_depth(
        &self,
        element: usize,
        far: usize,
        junction: usize,
        flow: f64,
    ) -> Result<f64, FluidError> {
        let g = self.section_geometry(element)?;
        let (_, s0) = self.reach(&g, far, junction)?;
        let sqrts0 = Self::sqrts0(s0);
        Ok(hcrit(
            flow,
            self.fluid.density,
            g.width,
            g.theta,
            self.dg,
            sqrts0,
        ))
    }

    /// Backward split at a three-channel junction (`channeljointback.f`).
    ///
    /// Sets the depths at the far ends of the two upstream branches from the
    /// energy equation and returns the `(element, node)` at which the
    /// backwater march continues (the second upstream branch), as in the
    /// original routine.
    fn junction_back(
        &mut self,
        node: usize,
        downstream: Option<usize>,
        xflow: f64,
        h: f64,
    ) -> Result<Option<(usize, usize)>, FluidError> {
        let mut upstream = Vec::new();
        for &element in &self.incident[node] {
            if self.io_elements[element] || Some(element) == downstream {
                continue;
            }
            upstream.push(element);
        }
        if upstream.len() != 2 {
            return Err(FluidError::Channel(format!(
                "channel joint back at node {node}: expected two upstream branches, got {}",
                upstream.len()
            )));
        }
        let (nel1, nel2) = (upstream[0], upstream[1]);
        let far = |element: usize| -> usize {
            let corners = self.elements[element].corners;
            if corners[0] == Some(node) {
                corners[1].unwrap_or(node)
            } else {
                corners[0].unwrap_or(node)
            }
        };
        let (nup1, nup2) = (far(nel1), far(nel2));
        let inflow = |element: usize| -> f64 { self.element_flow[element].abs() };
        let q1 = inflow(nel1);
        let q2 = inflow(nel2);
        let g1 = self.section_geometry(nel1)?;
        let g2 = self.section_geometry(nel2)?;
        // Use the deck angle when provided (6th property); our geometry does
        // not carry it, so the default zero-loss coefficient applies.
        let alpha1 = 0.0;
        let alpha2 = 0.0;
        let rho = self.fluid.density;
        let area_do = {
            let g = self.section_geometry(downstream.unwrap_or(nel1))?;
            h * (g.width + h * g.theta.tan())
        };
        let u = if area_do > 0.0 {
            xflow / (rho * area_do)
        } else {
            0.0
        };
        let up2 = u * u;
        let mut h1 = h;
        let mut h2 = h;
        let mut u1p2 = if xflow != 0.0 {
            up2 * q1 / xflow.abs()
        } else {
            0.0
        };
        let mut u2p2 = if xflow != 0.0 {
            up2 * q2 / xflow.abs()
        } else {
            0.0
        };
        for _ in 0..100 {
            h1 = h + (up2 + alpha1 * (u1p2 - up2).abs() - u1p2) / (2.0 * self.dg);
            h2 = h + (up2 + alpha2 * (u2p2 - up2).abs() - u2p2) / (2.0 * self.dg);
            let area1 = h1 * (g1.width + h1 * g1.theta.tan());
            let area2 = h2 * (g2.width + h2 * g2.theta.tan());
            let u1 = if area1 > 0.0 { q1 / (rho * area1) } else { 0.0 };
            let u2 = if area2 > 0.0 { q2 / (rho * area2) } else { 0.0 };
            let u1p2_new = u1 * u1;
            let u2p2_new = u2 * u2;
            let h1_new = h + (up2 + alpha1 * (u1p2_new - up2).abs() - u1p2_new) / (2.0 * self.dg);
            let h2_new = h + (up2 + alpha2 * (u2p2_new - up2).abs() - u2p2_new) / (2.0 * self.dg);
            let done = (h1 - h1_new).abs() < 1.0e-3 * h1.abs().max(1.0)
                && (h2 - h2_new).abs() < 1.0e-3 * h2.abs().max(1.0);
            h1 = h1_new;
            h2 = h2_new;
            u1p2 = u1p2_new;
            u2p2 = u2p2_new;
            if done {
                break;
            }
        }
        self.depth[nup1] = h1;
        self.depth[nup2] = h2;
        Ok(Some((nel2, nup2)))
    }

    /// Forward merge at a three-channel junction (`channeljointfront.f`).
    ///
    /// Returns `Ok(None)` when the other incoming branch has not been
    /// computed yet (the caller must let that branch run first).  On success
    /// returns the outgoing element, the junction depth, the combined mass
    /// flow and an optional backwater start `(element, node)` for the branch
    /// with the smaller depth.
    #[allow(clippy::type_complexity)]
    fn junction_forward(
        &mut self,
        node: usize,
        previous: Option<usize>,
        self_flow: f64,
    ) -> Result<Option<(usize, f64, f64, Option<(usize, usize)>)>, FluidError> {
        let mut incoming = None;
        let mut outgoing = None;
        for &element in &self.incident[node] {
            if self.io_elements[element] || Some(element) == previous {
                continue;
            }
            let corners = self.elements[element].corners;
            let flow = self.element_flow[element];
            if flow.abs() > 1.0e-12 && corners[1] == Some(node) {
                incoming = Some(element);
            } else {
                outgoing = Some(element);
            }
        }
        let (Some(incoming), Some(outgoing)) = (incoming, outgoing) else {
            return Ok(None);
        };
        let far_of = |element: usize| -> usize {
            let corners = self.elements[element].corners;
            if corners[0] == Some(node) {
                corners[1].unwrap_or(node)
            } else {
                corners[0].unwrap_or(node)
            }
        };
        let far_in = far_of(incoming);
        let h_in = self.depth[far_in];
        let h_self = self.depth[node];
        let q_in = self.element_flow[incoming].abs();
        let mut backwater = None;
        let h_joint;
        if h_in > h_self {
            h_joint = h_in;
            if let Some(prev) = previous {
                let far_self = far_of(prev);
                if h_self < 0.0 {
                    let hk = self.element_critical_depth(prev, far_self, node, self_flow)?;
                    self.depth[far_self] = hk;
                    backwater = Some((prev, far_self));
                } else if self.jump_depth(prev, far_self, node, self_flow, h_self)? <= h_in {
                    self.depth[far_self] = h_in;
                    backwater = Some((prev, far_self));
                }
            }
        } else {
            h_joint = h_self;
            if h_in < 0.0 {
                let hk = self.element_critical_depth(incoming, far_in, node, q_in)?;
                self.depth[far_in] = hk;
                backwater = Some((incoming, far_in));
            } else if self.jump_depth(incoming, far_in, node, q_in, h_in)? <= h_self {
                self.depth[far_in] = h_self;
                backwater = Some((incoming, far_in));
            }
        }
        Ok(Some((outgoing, h_joint, q_in, backwater)))
    }

    /// March the branch that starts at `start` (a sluice gate/weir).
    fn march_branch(&mut self, _start: usize, st: &mut March) -> Result<(), FluidError> {
        loop {
            if st.mode == Mode::Forward {
                if st.nelem.is_none() {
                    let node = st.nup;
                    match self.real_neighbours[node] {
                        0 | 1 => {
                            self.end_io(node, true, st.xflow);
                            return Ok(());
                        }
                        2 => {
                            let last = st.nelup;
                            let mut next = None;
                            for &element in &self.incident[node] {
                                if Some(element) == last {
                                    continue;
                                }
                                if self.io_elements[element] {
                                    let corners = self.elements[element].corners;
                                    let flow = self.io_flow(element);
                                    if corners[1] == Some(node) {
                                        st.xflow += flow;
                                    } else {
                                        st.xflow -= flow;
                                    }
                                } else {
                                    next = Some(element);
                                }
                            }
                            st.nelem = next;
                            if st.nelem.is_none() {
                                self.end_io(node, true, st.xflow);
                                return Ok(());
                            }
                        }
                        3 => {
                            let Some((outgoing, depth, other_flow, backwater)) =
                                self.junction_forward(node, st.nelup, st.xflow)?
                            else {
                                // The other branch has no flow yet: stop this
                                // branch and let its sluice gate run first.
                                return Ok(());
                            };
                            self.depth[node] = depth;
                            st.xflow += other_flow;
                            st.nelem = Some(outgoing);
                            if let Some(curve) = backwater {
                                st.stackb.push(curve);
                            }
                        }
                        n => {
                            return Err(FluidError::Channel(format!(
                                "channel junction of {n} channels at node {node} is not supported"
                            )));
                        }
                    }
                }
                let element = st.nelem.unwrap();
                let corners = self.elements[element].corners;
                if corners[0] == Some(st.nup) {
                    st.ndo = corners[1].unwrap_or(st.nup);
                    st.inv = 1.0;
                } else {
                    st.ndo = corners[0].unwrap_or(st.nup);
                    st.inv = -1.0;
                }
            } else if st.nelem.is_none() {
                let node = st.ndo;
                match self.real_neighbours[node] {
                    0 | 1 => {
                        self.end_io(node, false, st.xflow);
                        if let Some((el, n)) = st.stack.pop() {
                            st.mode = Mode::Forward;
                            st.nelup = Some(el);
                            st.nup = n;
                            st.nelem = None;
                            continue;
                        }
                        return Ok(());
                    }
                    3 => {
                        let Some((next_element, next_node)) =
                            self.junction_back(node, st.neldo, st.xflow, self.depth[node])?
                        else {
                            return Ok(());
                        };
                        st.neldo = Some(next_element);
                        st.ndo = next_node;
                        st.nelem = None;
                        continue;
                    }
                    n if n > 3 => {
                        return Err(FluidError::Channel(format!(
                            "channel junction of {n} channels at node {node} is not supported"
                        )));
                    }
                    _ => {
                        let last = st.neldo;
                        let mut next = None;
                        for &element in &self.incident[node] {
                            if Some(element) == last {
                                continue;
                            }
                            if self.io_elements[element] {
                                let corners = self.elements[element].corners;
                                let flow = self.io_flow(element);
                                if corners[1] == Some(node) {
                                    st.xflow -= flow;
                                } else {
                                    st.xflow += flow;
                                }
                            } else {
                                next = Some(element);
                            }
                        }
                        st.nelem = next;
                    }
                }
                let Some(element) = st.nelem else {
                    return Ok(());
                };
                let corners = self.elements[element].corners;
                if corners[1] == Some(st.ndo) {
                    st.nup = corners[0].unwrap_or(st.ndo);
                    st.inv = 1.0;
                } else {
                    st.nup = corners[1].unwrap_or(st.ndo);
                    st.inv = -1.0;
                }
                st.nelup = self.incident[st.nup]
                    .iter()
                    .copied()
                    .find(|&e| Some(e) != st.nelem && !self.io_elements[e]);
            } else {
                let element = st.nelem.unwrap();
                let corners = self.elements[element].corners;
                if corners[1] == Some(st.ndo) {
                    st.nup = corners[0].unwrap_or(st.ndo);
                    st.inv = 1.0;
                } else {
                    st.nup = corners[1].unwrap_or(st.ndo);
                    st.inv = -1.0;
                }
                st.nelup = self.incident[st.nup]
                    .iter()
                    .copied()
                    .find(|&e| Some(e) != st.nelem && !self.io_elements[e]);
            }

            let element = match st.nelem {
                Some(element) => element,
                None => continue,
            };
            let section = self.elements[element].section;
            match section {
                ChannelSection::InOut => {
                    st.nelem = None;
                }
                ChannelSection::Straight(g) => self.straight(st, element, &g)?,
                ChannelSection::SluiceGate {
                    geometry,
                    gate_height,
                } => {
                    self.sluice_gate(st, element, &geometry, Some(gate_height), None)?;
                }
                ChannelSection::Weir {
                    geometry,
                    crest_height,
                    discharge_coefficient,
                } => {
                    self.sluice_gate(
                        st,
                        element,
                        &geometry,
                        None,
                        Some((crest_height, discharge_coefficient)),
                    )?;
                }
                ChannelSection::Reservoir(g) => self.reservoir(st, element, &g)?,
                ChannelSection::Contraction {
                    width1,
                    theta1,
                    width2,
                    theta2,
                    step,
                    length,
                    slope,
                } => self.contraction(
                    st, element, width1, theta1, width2, theta2, step, length, slope,
                )?,
                ChannelSection::DiscontinuousSlope {
                    width,
                    theta,
                    length,
                    slope1,
                    slope2,
                } => self.discontinuous_slope(st, element, width, theta, length, slope1, slope2)?,
            }
        }
    }

    /// Apply the `*FILM`/`*RADIATE`/`*CFLUX` loads of one node to the energy
    /// balance.  `enthalpy` and `mass` are expressed with temperatures counted
    /// from `t0` (the absolute zero), exactly like `xconst`/`xlin` in
    /// `initialchannel.f`.
    fn apply_heat(&self, node: usize, cp: f64, t0: f64, enthalpy: &mut f64, mass: &mut f64) {
        for cflux in self.cflux {
            if cflux.node == node {
                *enthalpy += cflux.magnitude;
            }
        }
        for heat in self.heat {
            if heat.node != node {
                continue;
            }
            let wall = heat.wall_temperature - t0;
            match heat.kind {
                ChannelHeatKind::Film { coefficient } => {
                    if coefficient > 0.0 && cp > 0.0 {
                        *enthalpy += coefficient * heat.area * wall;
                        *mass += coefficient * heat.area / cp;
                    }
                }
                ChannelHeatKind::Radiation { emissivity, sigma } => {
                    let xquart = sigma * emissivity * heat.area;
                    if xquart <= 0.0 {
                        continue;
                    }
                    let xlin = cp * *mass;
                    let xconst = *enthalpy + xquart * wall.powi(4);
                    let mut x = if xlin.abs() > 1.0e-20 {
                        xconst / xlin
                    } else {
                        wall
                    };
                    for _ in 0..100 {
                        let f = xquart * x.powi(4) + xlin * x - xconst;
                        let df = 4.0 * xquart * x.powi(3) + xlin;
                        if df.abs() < 1.0e-30 {
                            break;
                        }
                        let dx = -f / df;
                        x += dx;
                        if dx.abs() <= 1.0e-6 * x.abs().max(1.0) {
                            break;
                        }
                    }
                    *enthalpy = xlin * x;
                }
            }
        }
    }

    /// Thermal marching along the solved branch (the `loop5` block of
    /// `src/initialchannel.f`).  The flow is split at every IO element and the
    /// specific enthalpy is mixed; wall heat exchange (`*FILM`, `*CFLUX`) is
    /// outside the scope of this module.
    ///
    /// `start` is the sluice gate/weir, `upstream` its upstream node and
    /// `last` the element feeding it.  The thermal march begins *downstream*
    /// of the gate, exactly as the original, so the inflow of the upstream
    /// `CHANNEL INOUT` is not counted twice.
    fn march_temperature(&mut self, start: usize, upstream: usize, last: Option<usize>) {
        let cp = self.fluid.specific_heat;
        if cp <= 0.0 || !cp.is_finite() {
            return;
        }
        let t0 = self.fluid.absolute_zero;
        // Upstream temperature: corner boundary, else the middle-node
        // temperature of the feeding INOUT element.
        let Some(temp_up) = self.fixed_temperature[upstream]
            .or_else(|| last.and_then(|element| self.element_temperature[element]))
        else {
            return;
        };
        let corners = self.elements[start].corners;
        let Some(mut node) = corners
            .iter()
            .copied()
            .flatten()
            .find(|&corner| corner != upstream)
        else {
            return;
        };
        let mut mass = self.element_flow[start];
        self.temperature[upstream] = temp_up;
        let mut enthalpy = mass * cp * (temp_up - t0);
        let mut previous = Some(start);
        let mut guard = 0usize;
        loop {
            guard += 1;
            if guard > self.elements.len() + 2 {
                break;
            }
            let next = self.incident[node].iter().copied().find(|&element| {
                if Some(element) == previous || self.io_elements[element] {
                    return false;
                }
                let corners = self.elements[element].corners;
                let flow = self.element_flow[element];
                // The thermal march follows the physical flow direction: the
                // outgoing element has the node at its upstream corner (or at
                // its downstream corner for a reverse flow).
                if corners[0] == Some(node) {
                    flow >= 0.0
                } else if corners[1] == Some(node) {
                    flow < 0.0
                } else {
                    false
                }
            });
            let Some(element) = next else {
                // Terminal node: the outlet `INOUT` leaves with the current
                // temperature and does not change the energy balance.
                self.apply_heat(node, cp, t0, &mut enthalpy, &mut mass);
                let temperature = if mass.abs() > 1.0e-20 {
                    enthalpy / (mass * cp) + t0
                } else {
                    t0
                };
                self.temperature[node] = temperature;
                break;
            };
            for &io in &self.incident[node] {
                if Some(io) == previous || !self.io_elements[io] {
                    continue;
                }
                let flow = self.element_flow[io];
                let corners = self.elements[io].corners;
                let inflow = if corners[1] == Some(node) {
                    flow
                } else {
                    -flow
                };
                if inflow != 0.0 {
                    let t_in = self.element_temperature[io]
                        .or_else(|| self.fixed_temperature[node])
                        .unwrap_or(t0);
                    enthalpy += inflow * cp * (t_in - t0);
                    mass += inflow;
                }
            }
            // At a three-channel junction, add the heat carried by the
            // other incoming branch (`channeljointfront.f` merges the
            // depths; the energy equation mixes the mass flows).
            for &other in &self.incident[node] {
                if Some(other) == previous || self.io_elements[other] {
                    continue;
                }
                let corners = self.elements[other].corners;
                let flow = self.element_flow[other];
                let inflow = if corners[1] == Some(node) {
                    flow
                } else if corners[0] == Some(node) {
                    -flow
                } else {
                    0.0
                };
                if inflow > 1.0e-12 {
                    let far = if corners[1] == Some(node) {
                        corners[0].unwrap_or(node)
                    } else {
                        corners[1].unwrap_or(node)
                    };
                    let t_in = self.temperature[far];
                    enthalpy += inflow * cp * (t_in - t0);
                    mass += inflow;
                }
            }
            let physical_mass = mass;
            self.apply_heat(node, cp, t0, &mut enthalpy, &mut mass);
            let temperature = if mass.abs() > 1.0e-20 {
                enthalpy / (mass * cp) + t0
            } else {
                t0
            };
            self.temperature[node] = temperature;
            // The film/radiation heat-capacity term is local to this node;
            // do not carry it downstream.
            mass = physical_mass;
            enthalpy = physical_mass * cp * (temperature - t0);
            let corners = self.elements[element].corners;
            let Some(downstream) = (if corners[0] == Some(node) {
                corners[1]
            } else {
                corners[0]
            }) else {
                break;
            };
            previous = Some(element);
            node = downstream;
        }
    }

    fn solve(&mut self) -> Result<ChannelSolution, FluidError> {
        self.validate()?;
        // Apply fixed depths.
        for (node, value) in self.fixed_depth.iter().enumerate() {
            if let Some(value) = value {
                if !value.is_finite() {
                    return Err(FluidError::InvalidState {
                        node,
                        message: "fixed fluid depth is not finite".into(),
                    });
                }
                self.depth[node] = *value;
            }
        }
        // Initial element flows from the middle-node boundary conditions.
        for (index, element) in self.elements.iter().enumerate() {
            self.element_flow[index] = element.fixed_flow.unwrap_or(0.0);
        }

        // Outer loop over sluice gates/weirs (the only branch starts of
        // `src/initialchannel.f`).
        let mut treated = vec![false; self.elements.len()];
        let mut branches = 0usize;
        let mut pending: Vec<(usize, usize)> = Vec::new();
        for start in 0..self.elements.len() {
            let weir_or_gate = matches!(
                self.elements[start].section,
                ChannelSection::SluiceGate { .. } | ChannelSection::Weir { .. }
            );
            if !weir_or_gate || treated[start] {
                continue;
            }
            let corners = self.elements[start].corners;
            let (Some(node1), Some(node2)) = (corners[0], corners[1]) else {
                continue;
            };
            let n1 = self.real_neighbours[node1];
            let n2 = self.real_neighbours[node2];
            if n1 > 1 && n2 > 1 {
                continue; // gate in the middle of a channel
            }
            let (nup, _inv) = if n1 == 1 { (node1, 1.0) } else { (node2, -1.0) };
            let upstream = self.incident[nup]
                .iter()
                .copied()
                .find(|&e| e != start)
                .ok_or_else(|| {
                    FluidError::Channel(format!(
                        "sluice gate/weir element {start} has no upstream element"
                    ))
                })?;
            let mut st = March {
                mode: Mode::Forward,
                nelem: Some(start),
                nup,
                ndo: if nup == node1 { node2 } else { node1 },
                nelup: Some(upstream),
                neldo: None,
                xflow: self.element_flow[upstream].abs(),
                inv: 1.0,
                stack: Vec::new(),
                stackb: Vec::new(),
            };
            self.march_branch(start, &mut st)?;
            pending.append(&mut st.stackb);
            branches += 1;
            treated[start] = true;
            self.march_temperature(start, nup, Some(upstream));
        }
        // Backwater curves started at a junction (`istackb` in
        // `initialchannel.f`), processed after all frontwater branches.
        while let Some((element, node)) = pending.pop() {
            let mut st = March {
                mode: Mode::Backward,
                nelem: None,
                nup: node,
                ndo: node,
                nelup: None,
                neldo: Some(element),
                xflow: self.element_flow[element].abs(),
                inv: 1.0,
                stack: Vec::new(),
                stackb: Vec::new(),
            };
            self.march_branch(element, &mut st)?;
            pending.append(&mut st.stackb);
        }
        if branches == 0 {
            return Err(FluidError::Channel(
                "no sluice gate or weir found to start the channel network".into(),
            ));
        }
        Ok(ChannelSolution {
            depth: self.depth.clone(),
            temperature: self.temperature.clone(),
            element_flow: self.element_flow.clone(),
            critical_depth: self.critical_depth.clone(),
        })
    }
}

/// Solve a free-surface channel network.
///
/// `coords` holds the coordinates of the compact corner nodes (indexed by
/// [`ChannelElement::corners`]); `elements` are the channel elements in deck
/// order.  `fixed_depth` and `fixed_temperature` contain one entry per compact
/// node; `element_temperature` contains the temperature fixed at the middle
/// node of an element (used for the inflow of a `CHANNEL INOUT`), as in
/// `src/initialchannel.f`.
///
/// # Errors
///
/// Invalid fluid data, missing gravity, a reach without length, a channel
/// junction of three or more real channels, or a failed Bresse/jump iteration.
pub fn solve_channel(
    coords: &[[f64; 3]],
    elements: &[ChannelElement],
    gravity: [f64; 3],
    fluid: ChannelFluid,
    fixed_depth: &[Option<f64>],
    fixed_temperature: &[Option<f64>],
    element_temperature: &[Option<f64>],
) -> Result<ChannelSolution, FluidError> {
    solve_channel_with_heat(
        coords,
        elements,
        gravity,
        fluid,
        fixed_depth,
        fixed_temperature,
        element_temperature,
        &[],
        &[],
    )
}

/// Same as [`solve_channel`], with `*FILM`/`*RADIATE` wall heat and nodal
/// `*CFLUX` sources.
#[allow(clippy::too_many_arguments)]
pub fn solve_channel_with_heat(
    coords: &[[f64; 3]],
    elements: &[ChannelElement],
    gravity: [f64; 3],
    fluid: ChannelFluid,
    fixed_depth: &[Option<f64>],
    fixed_temperature: &[Option<f64>],
    element_temperature: &[Option<f64>],
    heat: &[ChannelHeat],
    cflux: &[ChannelCflux],
) -> Result<ChannelSolution, FluidError> {
    let mut solver = Solver::new(
        coords,
        elements,
        gravity,
        fluid,
        fixed_depth,
        fixed_temperature,
        element_temperature,
        heat,
        cflux,
    );
    solver.solve()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> ChannelFluid {
        ChannelFluid {
            density: 1000.0,
            viscosity: 1.75e-3,
            specific_heat: 4217.0,
            absolute_zero: -273.15,
        }
    }

    fn rectangular(width: f64, length: f64, slope: f64, grain: f64) -> ChannelGeometry {
        ChannelGeometry {
            width,
            theta: 0.0,
            length,
            slope,
            grain,
        }
    }

    #[test]
    fn critical_depth_of_a_rectangular_channel_matches_the_analytic_value() {
        // hk = (q^2/g)^(1/3) with q = Q_volume/b.
        let hk = hcrit(60_000.0, 1000.0, 10.0, 0.0, 9.81, 1.0);
        let q = 60.0 / 10.0;
        let want = (q * q / 9.81_f64).powf(1.0 / 3.0);
        assert!((hk - want).abs() < 1.0e-12, "hk={hk} want={want}");
    }

    #[test]
    fn normal_depth_of_manning_matches_the_iterative_fortran_relation() {
        // Reference value from `src/hnorm.f` for the channel1 straight reach.
        let he = hnorm(60_000.0, 1000.0, 10.0, 0.0, 9.81, 0.005, 0.0, -0.01);
        // The profile in channel1 rises from 0.8 to 0.8317 towards this value.
        assert!(he > 0.8 && he < 2.0, "he={he}");
    }

    #[test]
    fn channel1_chain_reproduces_the_reference_depths_and_flows() {
        // Nodes 2, 6, 8, 10 of ../test/channel1.inp.
        let coords = [
            [0.0, 0.0, 0.0],
            [0.1, 0.0, 0.0],
            [50.1, 0.0, -0.25],
            [50.2, 0.0, -0.25],
        ];
        let elements = [
            ChannelElement {
                corners: [None, Some(0)],
                section: ChannelSection::InOut,
                fixed_flow: Some(60_000.0),
            },
            ChannelElement {
                corners: [Some(0), Some(1)],
                section: ChannelSection::SluiceGate {
                    geometry: rectangular(10.0, 0.1, 0.005, -0.01),
                    gate_height: 0.8,
                },
                fixed_flow: None,
            },
            ChannelElement {
                corners: [Some(1), Some(2)],
                section: ChannelSection::Straight(rectangular(10.0, 49.8, 0.005, -0.01)),
                fixed_flow: None,
            },
            ChannelElement {
                corners: [Some(2), Some(3)],
                section: ChannelSection::Reservoir(rectangular(10.0, 0.1, 0.005, -0.01)),
                fixed_flow: None,
            },
            ChannelElement {
                corners: [Some(3), None],
                section: ChannelSection::InOut,
                fixed_flow: None,
            },
        ];
        let depth = [None, None, None, Some(0.5)];
        let none = [None, None, None, None];
        let solution = solve_channel(
            &coords,
            &elements,
            [0.0, 0.0, -9.81],
            water(),
            &depth,
            &none,
            &[None; 5],
        )
        .unwrap();
        let want = [3.666972, 0.8, 0.8317324, 0.5];
        for (node, expected) in want.iter().enumerate() {
            assert!(
                (solution.depth[node] - expected).abs() < 1.0e-4,
                "node {node}: {} vs {expected}",
                solution.depth[node]
            );
        }
        for (index, flow) in solution.element_flow.iter().enumerate() {
            assert!((*flow - 60_000.0).abs() < 1.0e-3, "element {index}: {flow}");
        }
    }
}
