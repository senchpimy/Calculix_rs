//! Adiabatic and isothermal Fanno gas pipe.
//!
//! The equations are those of `src/gaspipe_fanno.f` and
//! `doc/CalculiX.tex` (section "Gas Pipe (Fanno)"):
//!
//! ```text
//!   (1/M1^2 - 1/M2^2)/kappa
//!     + (kappa+1)/(2 kappa) ln( ((1+beta M2^2) M1^2)
//!                               / ((1+beta M1^2) M2^2) ) = f L/D
//! ```
//!
//! with `beta = (kappa-1)/2` for the adiabatic case and
//!
//! ```text
//!   (1/M1^2 - 1/M2^2)/kappa + ln(M1^2/M2^2) = f L/D,
//!   M2_crit = 1/sqrt(kappa)
//! ```
//!
//! for the isothermal case.  The critical (choked) mass flow is
//! `Qred1_crit * A * pt1 / sqrt(Tt1)` with the `Qred` definition used in
//! `gaspipe_fanno.f` and `pt2zpt1_crit.f`.  Pressure is the *total*
//! pressure for the adiabatic pipe, as in the CalculiX network element.
//! The nodal temperature is the **total** temperature for both modes; for
//! the isothermal pipe [`FannoSolution`] returns the constant static
//! temperature and the downstream total temperature
//! `Ts (1+beta M2^2)`, exactly as `gaspipe_fanno.f` stores it in
//! `v(0,node2)`.  The caller must evaluate `cp`, `mu` and `kappa` at the
//! mean static temperature (`src/mafillnet.f`), see
//! [`FannoSolution`].

use crate::{FluidError, FrictionLaw, friction_factor_form};

/// Nodal state of a network element.
///
/// For gases `pressure` is the total pressure and `temperature` the total
/// temperature (both modes; see [`FannoSolution`] for the isothermal static
/// temperature). `mass_flow` is the signed mass flow from local node 1 to
/// local node 3; in [`crate::solve_network`] the returned nodal `mass_flow`
/// is the net outflow of the node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasState {
    /// Network pressure.
    pub pressure: f64,
    /// Network temperature.
    pub temperature: f64,
    /// Signed mass flow.
    pub mass_flow: f64,
}

/// Fanno pipe mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FannoMode {
    /// Adiabatic pipe (`GAPFA` in CalculiX).
    Adiabatic,
    /// Isothermal pipe (`GAPFI` in CalculiX).
    Isothermal,
}

/// Geometry and fluid data of a constant-area Fanno pipe.
///
/// The fields correspond to the `*FLUID SECTION, TYPE=GAS PIPE FANNO ...`
/// data of `src/fluidsections.f`: `A, D, L, ks, form_factor` plus the gas
/// data needed independently of the input deck.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FannoPipe {
    /// Cross-sectional area.
    pub area: f64,
    /// Hydraulic diameter.
    pub diameter: f64,
    /// Length.
    pub length: f64,
    /// Grain size at the wall (`ks`).
    pub roughness: f64,
    /// Form factor for non-circular sections (laminar branch only).
    pub form_factor: f64,
    /// Specific gas constant.
    pub gas_constant: f64,
    /// Specific heat at constant pressure.
    pub specific_heat: f64,
    /// Dynamic viscosity.
    pub viscosity: f64,
    /// Friction law.
    pub friction_law: FrictionLaw,
    /// Multiplier applied to the friction factor.  Used by the Lockhart-
    /// Martinelli two-phase correction of `src/two_phase_flow.f`
    /// (`lambda = lambda_air * phi`); `1.0` for a pure gas.
    pub friction_multiplier: f64,
}

impl FannoPipe {
    /// Validate the geometry and the gas data.
    fn validate(&self) -> Result<(), FluidError> {
        for (what, value) in [
            ("Fanno pipe area", self.area),
            ("Fanno pipe diameter", self.diameter),
            ("Fanno pipe length", self.length),
            ("Fanno pipe gas constant", self.gas_constant),
            ("Fanno pipe specific heat", self.specific_heat),
            ("Fanno pipe viscosity", self.viscosity),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(FluidError::InvalidProperty { what, value });
            }
        }
        if !self.roughness.is_finite() || self.roughness < 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "Fanno pipe roughness",
                value: self.roughness,
            });
        }
        if !self.form_factor.is_finite() || self.form_factor <= 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "Fanno pipe form factor",
                value: self.form_factor,
            });
        }
        if !self.friction_multiplier.is_finite() || self.friction_multiplier <= 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "Fanno friction multiplier",
                value: self.friction_multiplier,
            });
        }
        if self.specific_heat <= self.gas_constant {
            return Err(FluidError::InvalidProperty {
                what: "Fanno specific heat (must exceed the gas constant)",
                value: self.specific_heat,
            });
        }
        if let FrictionLaw::Constant(c) = self.friction_law
            && (!c.is_finite() || c <= 0.0)
        {
            return Err(FluidError::InvalidProperty {
                what: "constant friction factor",
                value: c,
            });
        }
        Ok(())
    }

    /// Ratio of specific heats, `kappa = cp/(cp-r)` as in
    /// `src/gaspipe_fanno.f`.
    fn kappa(&self) -> f64 {
        self.specific_heat / (self.specific_heat - self.gas_constant)
    }
}

/// Total-pressure ratio `pt2/pt1` of an adiabatic Fanno flow between Mach
/// numbers `m1` and `m2` (total temperature constant).
fn adiabatic_pressure_ratio(kappa: f64, m1: f64, m2: f64) -> f64 {
    let beta = 0.5 * (kappa - 1.0);
    (m1 / m2)
        * ((1.0 + beta * m1 * m1) / (1.0 + beta * m2 * m2))
            .powf(-(kappa + 1.0) / (2.0 * (kappa - 1.0)))
}

/// Total-pressure ratio of an isothermal Fanno flow.  The static
/// temperature is constant, so `p2/p1 = M1/M2` and
///
/// ```text
/// pt2/pt1 = (M1/M2) ((1+beta M1^2)/(1+beta M2^2))^(-kappa/(kappa-1))
/// ```
///
/// The negative exponent follows from `Tt = Ts (1+beta M^2)` and
/// `Qred(M1)/Qred(M2) = (pt2/pt1) sqrt(Tt1/Tt2)`; the earlier positive
/// exponent was wrong by `(1+beta M^2)^(2 kappa/(kappa-1))` and made the
/// isothermal pipe flows about 17 % too small (`gaspipe1`).
fn isothermal_pressure_ratio(kappa: f64, m1: f64, m2: f64) -> f64 {
    let beta = 0.5 * (kappa - 1.0);
    (m1 / m2) * ((1.0 + beta * m1 * m1) / (1.0 + beta * m2 * m2)).powf(-kappa / (kappa - 1.0))
}

/// Fanno length function (left-hand side minus `f L/D`) for the adiabatic
/// pipe.
fn adiabatic_fanno(kappa: f64, m1: f64, m2: f64, lld: f64) -> f64 {
    let beta = 0.5 * (kappa - 1.0);
    let z1 = m1 * m1;
    let z2 = m2 * m2;
    (1.0 / z1 - 1.0 / z2) / kappa
        + (kappa + 1.0) / (2.0 * kappa) * (((1.0 + beta * z2) * z1) / ((1.0 + beta * z1) * z2)).ln()
        - lld
}

/// Isothermal Fanno length function.
fn isothermal_fanno(kappa: f64, m1: f64, m2: f64, lld: f64) -> f64 {
    (1.0 / (m1 * m1) - 1.0 / (m2 * m2)) / kappa + ((m1 * m1) / (m2 * m2)).ln() - lld
}

/// Bisection on a bracket `[a, b]` where the function changes sign.
fn bisect<F: Fn(f64) -> f64>(f: F, mut a: f64, mut b: f64) -> f64 {
    let fa = f(a);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        if (fa < 0.0) == (fm < 0.0) {
            a = m;
        } else {
            b = m;
        }
        if (b - a) <= 1e-14 * (1.0 + a.abs()) {
            break;
        }
    }
    0.5 * (a + b)
}

/// Critical inlet Mach number of the adiabatic pipe for a given
/// `f L/D`.
fn adiabatic_critical_mach(kappa: f64, lld: f64) -> f64 {
    bisect(|m| adiabatic_fanno(kappa, m, 1.0, lld), 1.0e-10, 1.0)
}

/// Critical inlet Mach number of the isothermal pipe.
fn isothermal_critical_mach(kappa: f64, lld: f64) -> f64 {
    let m2 = 1.0 / kappa.sqrt();
    bisect(|m| isothermal_fanno(kappa, m, m2, lld), 1.0e-10, m2)
}

/// `Qred = M sqrt(kappa/r) (1+beta M^2)^(-(kappa+1)/(2(kappa-1)))`,
/// the dimensionless mass flow of `src/gaspipe_fanno.f`.
fn reduced_flow(kappa: f64, r: f64, m: f64) -> f64 {
    let beta = 0.5 * (kappa - 1.0);
    m * (kappa / r).sqrt() * (1.0 + beta * m * m).powf(-(kappa + 1.0) / (2.0 * (kappa - 1.0)))
}

/// One evaluation of the Fanno mass flow for a fixed friction factor.
///
/// Returns `(mass flow, high-side Mach, low-side Mach, choked)`.
fn fanno_flow_fixed_lambda(
    pipe: &FannoPipe,
    pressure: f64,
    temperature: f64,
    ratio: f64,
    lambda: f64,
    mode: FannoMode,
) -> (f64, f64, f64, bool) {
    let kappa = pipe.kappa();
    let lld = lambda * pipe.length / pipe.diameter;
    match mode {
        FannoMode::Adiabatic => {
            let m1c = adiabatic_critical_mach(kappa, lld);
            let critical_ratio = adiabatic_pressure_ratio(kappa, m1c, 1.0);
            let mdot = |m1: f64| {
                reduced_flow(kappa, pipe.gas_constant, m1) * pipe.area * pressure
                    / temperature.sqrt()
            };
            if ratio <= critical_ratio {
                return (mdot(m1c), m1c, 1.0, true);
            }
            // For fixed M1, solve the total-pressure ratio for M2.
            let m2_of = |m1: f64| {
                bisect(
                    |m2| adiabatic_pressure_ratio(kappa, m1, m2) - ratio,
                    m1,
                    1.0,
                )
            };
            let m1 = bisect(|m| adiabatic_fanno(kappa, m, m2_of(m), lld), 1.0e-10, m1c);
            let m2 = m2_of(m1);
            (mdot(m1), m1, m2, false)
        }
        FannoMode::Isothermal => {
            let m1c = isothermal_critical_mach(kappa, lld);
            let m2c = 1.0 / kappa.sqrt();
            let critical_ratio = isothermal_pressure_ratio(kappa, m1c, m2c);
            let mdot = |m1: f64| {
                reduced_flow(kappa, pipe.gas_constant, m1) * pipe.area * pressure
                    / temperature.sqrt()
            };
            if ratio <= critical_ratio {
                return (mdot(m1c), m1c, m2c, true);
            }
            let m2_of = |m1: f64| {
                bisect(
                    |m2| isothermal_pressure_ratio(kappa, m1, m2) - ratio,
                    m1,
                    m2c,
                )
            };
            let m1 = bisect(|m| isothermal_fanno(kappa, m, m2_of(m), lld), 1.0e-10, m1c);
            let m2 = m2_of(m1);
            (mdot(m1), m1, m2, false)
        }
    }
}

/// Static temperature from the total state (`src/ts_calc.f`).
///
/// Solves
/// `Qred = C (Tt/Ts)^expon (Tt/Ts - 1)^(1/2)` with
/// `Qred = |mdot| sqrt(Tt)/(A pt)`, `expon = -(kappa+1)/(2(kappa-1))`,
/// `C = sqrt(2 kappa/(r (kappa-1)))`, using the same Newton iteration and
/// bisection fallback as the Fortran routine.  `isothermal` selects the
/// isothermal critical ratio (`icase = 1`).
pub fn static_temperature(
    mass_flow: f64,
    total_temperature: f64,
    total_pressure: f64,
    kappa: f64,
    gas_constant: f64,
    area: f64,
    isothermal: bool,
) -> f64 {
    let tt = total_temperature;
    if mass_flow.abs() <= 1.0e-10 || tt <= 0.0 || total_pressure <= 0.0 || area <= 0.0 {
        return tt;
    }
    let expon = -0.5 * (kappa + 1.0) / (kappa - 1.0);
    let c = (2.0 / gas_constant * kappa / (kappa - 1.0)).sqrt();
    let qred = mass_flow.abs() * tt.sqrt() / (area * total_pressure);
    let ratio_crit = if isothermal {
        1.0 + (kappa - 1.0) / (2.0 * kappa)
    } else {
        (kappa + 1.0) / 2.0
    };
    let qred_crit = c * ratio_crit.powf(expon) * (ratio_crit - 1.0).sqrt();
    if qred >= qred_crit {
        return tt / ratio_crit;
    }
    // Newton iteration.
    let mut ts = tt / (1.0 + (qred * qred) / (c * c));
    let mut ts_old = tt;
    let mut converged = false;
    for _ in 0..20 {
        if ts >= tt || ts <= tt / ratio_crit {
            break;
        }
        let ttzts = tt / ts;
        let h1 = ttzts - 1.0;
        if h1 <= 0.0 {
            break;
        }
        let f = qred - c * h1.sqrt() * ttzts.powf(expon);
        let df = (c * h1.sqrt() * ttzts.powf(expon)) * (expon + 0.5 * ttzts / h1) / ts;
        if df == 0.0 || !df.is_finite() {
            break;
        }
        ts -= f / df;
        if (ts - ts_old).abs() / ts_old <= 1.0e-8 || (ts - ts_old).abs() <= 1.0e-10 {
            converged = true;
            break;
        }
        ts_old = ts;
    }
    if converged {
        return ts;
    }
    // Bisection fallback (`regula falsi` in the Fortran routine).
    let mut ts_min = tt / ratio_crit;
    let mut ts_max = tt;
    let f_min = qred - c * (tt / ts_min - 1.0).sqrt() * (tt / ts_min).powf(expon);
    let mut ts_old = tt + 1.0;
    for _ in 0..10_000_000 {
        ts = 0.5 * (ts_min + ts_max);
        let f = qred - c * (tt / ts - 1.0).sqrt() * (tt / ts).powf(expon);
        if (ts - ts_old).abs() / ts_old <= 1.0e-8 || (ts - ts_old).abs() <= 1.0e-10 {
            return ts;
        }
        if f_min * f <= 0.0 {
            ts_max = ts;
        } else {
            ts_min = ts;
        }
        ts_old = ts;
    }
    ts
}

/// Nodal state of a solved Fanno pipe.
///
/// All temperatures are in the units of the deck.  `static_temperature_inlet`
/// is the static temperature on the **high-pressure** side and
/// `static_temperature_outlet` on the low-pressure side.  For the isothermal
/// mode `total_temperature_outlet` is `Ts (1+beta M2^2)`, i.e. the total
/// temperature that `src/gaspipe_fanno.f` stores in `v(0,node2)`; for the
/// adiabatic mode it equals the inlet total temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FannoSolution {
    /// Mass flow from the high-pressure to the low-pressure side.
    pub mass_flow: f64,
    /// Mach number on the high-pressure side.
    pub mach_inlet: f64,
    /// Mach number on the low-pressure side.
    pub mach_outlet: f64,
    /// Static temperature on the high-pressure side.
    pub static_temperature_inlet: f64,
    /// Static temperature on the low-pressure side.
    pub static_temperature_outlet: f64,
    /// Total temperature on the low-pressure side.
    pub total_temperature_outlet: f64,
    /// `true` when the flow is choked.
    pub choked: bool,
}

/// Solve a constant-area Fanno pipe from a high-pressure inlet state.
///
/// `inlet` must be the high-pressure side; the returned flow is positive.
/// The friction factor is iterated together with the Reynolds number, exactly
/// like `friction_coefficient` in `src/gaspipe_fanno.f`.  The caller is
/// responsible for evaluating `pipe.specific_heat`, `pipe.viscosity` and
/// `pipe.gas_constant` at the mean static temperature (the original
/// `mafillnet.f` does this at `(Ts1+Ts2)/2`).
///
/// # Errors
///
/// Invalid geometry/fluid data or a failed friction iteration.
pub fn fanno_solution(
    pipe: &FannoPipe,
    inlet: &GasState,
    outlet_pressure: f64,
    mode: FannoMode,
) -> Result<FannoSolution, FluidError> {
    pipe.validate()?;
    if !inlet.pressure.is_finite() || inlet.pressure <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "Fanno inlet pressure",
            value: inlet.pressure,
        });
    }
    if !outlet_pressure.is_finite() || outlet_pressure <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "Fanno outlet pressure",
            value: outlet_pressure,
        });
    }
    if !inlet.temperature.is_finite() || inlet.temperature <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "Fanno temperature",
            value: inlet.temperature,
        });
    }
    if outlet_pressure > inlet.pressure * (1.0 + 1.0e-14) {
        return Err(FluidError::InvalidProperty {
            what: "Fanno outlet pressure (must not exceed the inlet pressure)",
            value: outlet_pressure,
        });
    }
    let kappa = pipe.kappa();
    let beta = 0.5 * (kappa - 1.0);
    let static_from_mach = |total: f64, mach: f64| total / (1.0 + beta * mach * mach);
    if (inlet.pressure - outlet_pressure).abs() <= f64::EPSILON * inlet.pressure {
        let ts = inlet.temperature;
        return Ok(FannoSolution {
            mass_flow: 0.0,
            mach_inlet: 0.0,
            mach_outlet: 0.0,
            static_temperature_inlet: ts,
            static_temperature_outlet: ts,
            total_temperature_outlet: inlet.temperature,
            choked: false,
        });
    }
    let ratio = outlet_pressure / inlet.pressure;
    let roughness_rel = pipe.roughness / pipe.diameter;
    let mut lambda = 0.02;
    let mut mdot = 0.0;
    for iteration in 0..200 {
        let (m, m1, m2, choked) =
            fanno_flow_fixed_lambda(pipe, inlet.pressure, inlet.temperature, ratio, lambda, mode);
        let re = m * pipe.diameter / (pipe.viscosity * pipe.area);
        let lambda_new =
            friction_factor_form(re, roughness_rel, pipe.friction_law, pipe.form_factor)
                * pipe.friction_multiplier;
        let change = (m - mdot).abs();
        mdot = m;
        if (lambda_new - lambda).abs() <= 1.0e-8 * lambda.abs().max(1.0)
            && change <= 1.0e-9 * m.abs().max(1.0)
        {
            let ts1 = static_from_mach(inlet.temperature, m1);
            let ts2 = match mode {
                FannoMode::Adiabatic => static_from_mach(inlet.temperature, m2),
                FannoMode::Isothermal => ts1,
            };
            let tt2 = match mode {
                FannoMode::Adiabatic => inlet.temperature,
                FannoMode::Isothermal => ts1 * (1.0 + beta * m2 * m2),
            };
            return Ok(FannoSolution {
                mass_flow: m,
                mach_inlet: m1,
                mach_outlet: m2,
                static_temperature_inlet: ts1,
                static_temperature_outlet: ts2,
                total_temperature_outlet: tt2,
                choked,
            });
        }
        if iteration == 199 {
            break;
        }
        lambda = 0.5 * (lambda + lambda_new);
    }
    Err(FluidError::NoConvergence {
        routine: "fanno_solution",
        iterations: 200,
    })
}

/// Mass flow through a constant-area Fanno pipe.
///
/// `inlet` supplies the upstream pressure and temperature; the downstream
/// pressure is `outlet_pressure`.  The result is signed: positive when the
/// flow goes from the inlet to the outlet.  For the adiabatic mode the
/// temperatures are total temperatures; for the isothermal mode the inlet
/// temperature is the upstream total temperature, while the constant static
/// temperature and the downstream total temperature are returned by
/// [`fanno_solution`].
///
/// The friction factor is iterated together with the Reynolds number, so
/// the result is self-consistent for [`FrictionLaw::Laminar`],
/// [`FrictionLaw::Colebrook`], [`FrictionLaw::Moody`] and
/// [`FrictionLaw::Constant`].  If the pressure ratio is below the critical
/// ratio the flow is choked and the critical mass flow is returned, as in
/// `src/gaspipe_fanno.f` (`Qred1_crit`).
///
/// # Errors
///
/// Invalid geometry/fluid data or a failed friction iteration.
pub fn fanno_mass_flow(
    pipe: &FannoPipe,
    inlet: &GasState,
    outlet_pressure: f64,
    mode: FannoMode,
) -> Result<f64, FluidError> {
    if inlet.pressure >= outlet_pressure {
        Ok(fanno_solution(pipe, inlet, outlet_pressure, mode)?.mass_flow)
    } else {
        let high = GasState {
            pressure: outlet_pressure,
            temperature: inlet.temperature,
            mass_flow: 0.0,
        };
        Ok(-fanno_solution(pipe, &high, inlet.pressure, mode)?.mass_flow)
    }
}
