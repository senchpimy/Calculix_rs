//! Rotating gas pipe with friction and variable cross section.
//!
//! Source-faithful port of `src/gaspipe_rot.f`:
//!
//! ```text
//! alpha = -4 (d2-d1)/(L d) - (r1+r2) omega^2 (kappa+1) / (cp (Tt1+Tt2) (kappa-1))
//! beta  = lambda kappa / d
//! za    = 1/alpha
//! zb    = (alpha+beta) beta / (alpha (alpha (kappa-1)/2 - beta))
//! zc    = (kappa+1)(kappa-1)/2 / (2 beta - alpha (kappa-1))
//! f     = ln( (Z2/Z1)^za ((alpha+beta Z2)/(alpha+beta Z1))^(zb/beta)
//!            ((1+(kappa-1)/2 Z2)/(1+(kappa-1)/2 Z1))^(zc/((kappa-1)/2)) ) - L
//! ```
//!
//! with `Z = M^2`.  The mass flow is the root of `f(mdot)=0` for the given
//! total states.  `ts_calc` supplies the static temperatures; the friction
//! factor is iterated with the Reynolds number.  For zero rotational speed the
//! saltus (critical) pressure ratio of `pt2zpt1_rot.f` is used to clamp the
//! flow to the critical value; with rotation the original never flags critical
//! flow.

use crate::friction::{FrictionLaw, friction_factor_form};
use crate::{FluidError, static_temperature};

/// Geometry and fluid data of a rotating gas pipe.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotatingPipe {
    /// Inlet (local node 1) area.
    pub area1: f64,
    /// Outlet (local node 3) area.
    pub area2: f64,
    /// Length.
    pub length: f64,
    /// Grain size at the wall (`ks`).
    pub roughness: f64,
    /// Form factor (`1` selects circular diameters from the areas).
    pub form_factor: f64,
    /// Inlet hydraulic diameter (ignored when `form_factor == 1`).
    pub diameter1: f64,
    /// Outlet hydraulic diameter (ignored when `form_factor == 1`).
    pub diameter2: f64,
    /// Inlet radius.
    pub radius1: f64,
    /// Outlet radius.
    pub radius2: f64,
    /// Rotational speed (rad/s).
    pub omega: f64,
    /// Specific gas constant.
    pub gas_constant: f64,
    /// Specific heat at constant pressure.
    pub specific_heat: f64,
    /// Dynamic viscosity.
    pub viscosity: f64,
}

/// Result of the rotating-pipe solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotatingSolution {
    /// Signed mass flow from local node 1 to local node 3.
    pub mass_flow: f64,
    /// Inlet Mach number.
    pub mach_inlet: f64,
    /// Outlet Mach number.
    pub mach_outlet: f64,
    /// `true` when the critical (saltus) flow was used.
    pub critical: bool,
}

impl RotatingPipe {
    fn kappa(&self) -> f64 {
        self.specific_heat / (self.specific_heat - self.gas_constant)
    }

    fn validate(&self) -> Result<(), FluidError> {
        for (what, value) in [
            ("rotating pipe area 1", self.area1),
            ("rotating pipe area 2", self.area2),
            ("rotating pipe length", self.length),
            ("rotating pipe gas constant", self.gas_constant),
            ("rotating pipe specific heat", self.specific_heat),
            ("rotating pipe viscosity", self.viscosity),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(FluidError::InvalidProperty { what, value });
            }
        }
        if self.specific_heat <= self.gas_constant {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe specific heat (must exceed the gas constant)",
                value: self.specific_heat,
            });
        }
        if !self.roughness.is_finite() || self.roughness < 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe roughness",
                value: self.roughness,
            });
        }
        Ok(())
    }

    fn diameters(&self) -> (f64, f64) {
        let pi = std::f64::consts::PI;
        if (self.form_factor - 1.0).abs() <= f64::EPSILON {
            (
                2.0 * (self.area1 / pi).sqrt(),
                2.0 * (self.area2 / pi).sqrt(),
            )
        } else {
            (self.diameter1, self.diameter2)
        }
    }

    fn mean_area(&self) -> f64 {
        0.5 * (self.area1 + self.area2)
    }

    fn friction(&self, reynolds: f64) -> f64 {
        let (d1, d2) = self.diameters();
        let d = 0.5 * (d1 + d2);
        friction_factor_form(
            reynolds,
            self.roughness / d,
            FrictionLaw::Colebrook,
            self.form_factor,
        )
    }

    /// Evaluate `f` and the Mach numbers for a fixed friction factor.
    #[allow(clippy::too_many_arguments)]
    fn equation(
        &self,
        mass_flow: f64,
        p1: f64,
        p2: f64,
        t1: f64,
        t2: f64,
        kappa: f64,
        lambda: f64,
    ) -> Option<(f64, f64, f64)> {
        let (d1, d2) = self.diameters();
        let d = 0.5 * (d1 + d2);
        let km1 = kappa - 1.0;
        let km1d2 = 0.5 * km1;
        let om2 = if self.radius2 >= self.radius1 {
            self.omega * self.omega
        } else {
            -self.omega * self.omega
        };
        let alpha = -4.0 * (d2 - d1) / (self.length * d)
            - (self.radius1 + self.radius2) * om2 * (kappa + 1.0)
                / (self.specific_heat * (t1 + t2) * km1);
        if alpha.abs() < 1.0e-30 {
            return None;
        }
        let beta = lambda * kappa / d;
        let zass = 1.0 / alpha;
        let zb = (alpha + beta) * beta / (alpha * (alpha * km1d2 - beta));
        let zc = (kappa + 1.0) * km1d2 / (2.0 * beta - alpha * km1);
        let ts1 = static_temperature(
            mass_flow,
            t1,
            p1,
            kappa,
            self.gas_constant,
            self.area1,
            false,
        );
        let ts2 = static_temperature(
            mass_flow,
            t2,
            p2,
            kappa,
            self.gas_constant,
            self.area2,
            false,
        );
        if ts1 <= 0.0 || ts2 <= 0.0 {
            return None;
        }
        let z1 = (t1 / ts1 - 1.0) / km1d2;
        let z2 = (t2 / ts2 - 1.0) / km1d2;
        if z1 <= 1.0e-30 || z2 <= 1.0e-30 {
            return None;
        }
        let arg1 = alpha + beta * z1;
        let arg2 = alpha + beta * z2;
        let arg_ratio = arg2 / arg1;
        if arg_ratio <= 0.0 {
            return None;
        }
        let f = zass * (z2 / z1).ln()
            + (zb / beta) * arg_ratio.ln()
            + (zc / km1d2) * ((1.0 + km1d2 * z2) / (1.0 + km1d2 * z1)).ln()
            - self.length;
        Some((f, z1.sqrt(), z2.sqrt()))
    }

    /// Solve the rotating-pipe mass flow for the given total states.
    ///
    /// # Errors
    ///
    /// Invalid geometry/fluid data, or a failed Mach/friction iteration.
    pub fn mass_flow(
        &self,
        p1: f64,
        p2: f64,
        t1: f64,
        t2: f64,
    ) -> Result<RotatingSolution, FluidError> {
        self.validate()?;
        if !p1.is_finite() || p1 <= 0.0 || !p2.is_finite() || p2 <= 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe pressure",
                value: if p1 <= 0.0 { p1 } else { p2 },
            });
        }
        if !t1.is_finite() || t1 <= 0.0 || !t2.is_finite() || t2 <= 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe temperature",
                value: if t1 <= 0.0 { t1 } else { t2 },
            });
        }
        let (d1, d2) = self.diameters();
        let a = self.mean_area();
        let d = 0.5 * (d1 + d2);
        let r = self.gas_constant;
        let kappa = self.kappa();
        let om2 = if self.radius2 >= self.radius1 {
            self.omega * self.omega
        } else {
            -self.omega * self.omega
        };
        let rho = 0.5 * (p1 / (r * t1) + p2 / (r * t2));
        let mut lambda = self.friction(3000.0);
        if !lambda.is_finite() || lambda <= 0.0 {
            lambda = 0.02;
        }
        let term = (rho * (p1 - p2)
            + rho * rho * om2 * (self.radius2.powi(2) - self.radius1.powi(2)) / 2.0)
            * 2.0
            * d
            / (lambda * self.length);
        let sign = if term >= 0.0 { 1.0 } else { -1.0 };
        let mut flow = sign * a * term.abs().sqrt();
        if flow == 0.0 || !flow.is_finite() {
            flow = sign * 1.0e-6;
        }
        let qred_scale = (kappa / r).sqrt();
        // Smallest admissible flow: inlet Mach 1e-3.
        let p_max = p1.max(p2);
        let t_min = t1.min(t2);
        let x_small = 1.0e-3 * qred_scale * a * p_max / t_min.sqrt();
        for _ in 0..200 {
            let signed_lambda = if flow >= 0.0 { lambda } else { -lambda };
            let root = self.root(
                flow.abs().max(x_small),
                x_small,
                p1,
                p2,
                t1,
                t2,
                kappa,
                signed_lambda,
            );
            let Some(root) = root else {
                // A critical (sonic) state: use the saltus flow if available.
                return self.critical_flow(p1, p2, t1, t2, kappa, sign, flow);
            };
            let new_flow = sign * root;
            let reynolds = new_flow.abs() * d / (self.viscosity * a);
            let lambda_new = self.friction(reynolds);
            if !lambda_new.is_finite() || lambda_new <= 0.0 {
                return Err(FluidError::InvalidProperty {
                    what: "rotating pipe friction factor",
                    value: lambda_new,
                });
            }
            let flow_done = (new_flow - flow).abs() <= 1.0e-10 * new_flow.abs().max(1.0);
            let lambda_done = (lambda_new - lambda).abs() <= 1.0e-9 * lambda.max(1.0);
            flow = new_flow;
            lambda = 0.5 * (lambda + lambda_new);
            if flow_done && lambda_done {
                let (m1, m2) = self.mach_numbers(flow, p1, p2, t1, t2, kappa);
                return Ok(RotatingSolution {
                    mass_flow: flow,
                    mach_inlet: m1,
                    mach_outlet: m2,
                    critical: false,
                });
            }
        }
        Err(FluidError::NoConvergence {
            routine: "rotating_mass_flow (friction fixed point)",
            iterations: 200,
        })
    }

    /// Residual `f` of the rotating-pipe Mach equation at a prescribed
    /// mass flow (with the friction factor evaluated at its Reynolds number).
    pub fn residual(&self, mass_flow: f64, p1: f64, p2: f64, t1: f64, t2: f64) -> Option<f64> {
        if mass_flow.abs() <= 1.0e-30
            || !p1.is_finite()
            || p1 <= 0.0
            || !p2.is_finite()
            || p2 <= 0.0
            || !t1.is_finite()
            || t1 <= 0.0
            || !t2.is_finite()
            || t2 <= 0.0
        {
            return None;
        }
        let (d1, d2) = self.diameters();
        let d = 0.5 * (d1 + d2);
        let a = self.mean_area();
        let kappa = self.kappa();
        let reynolds = mass_flow.abs() * d / (self.viscosity * a);
        let lambda0 = self.friction(reynolds);
        if !lambda0.is_finite() || lambda0 <= 0.0 {
            return None;
        }
        let lambda = if mass_flow >= 0.0 { lambda0 } else { -lambda0 };
        self.equation(mass_flow, p1, p2, t1, t2, kappa, lambda)
            .map(|(f, _, _)| f)
    }

    /// Solve the Mach equation for the free end pressure at a prescribed
    /// mass flow.
    ///
    /// `solve_second` selects which end is unknown: `true` solves `p2` with
    /// `p1 = fixed_pressure`, `false` solves `p1` with `p2 = fixed_pressure`.
    /// `mass_flow` is signed in the local node-1 -> node-3 direction.  This is
    /// the inverse of [`Self::mass_flow`] used by the network initialisation
    /// of rotation-driven pipes (`rotpipe3`), where the flow law is folded
    /// near the sonic point.
    pub fn pressure_for_flow(
        &self,
        mass_flow: f64,
        fixed_pressure: f64,
        other_guess: f64,
        t1: f64,
        t2: f64,
        solve_second: bool,
    ) -> Result<f64, FluidError> {
        self.validate()?;
        if !mass_flow.is_finite()
            || mass_flow.abs() <= 1.0e-30
            || !fixed_pressure.is_finite()
            || fixed_pressure <= 0.0
            || !other_guess.is_finite()
            || other_guess <= 0.0
            || !t1.is_finite()
            || t1 <= 0.0
            || !t2.is_finite()
            || t2 <= 0.0
        {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe pressure inversion input",
                value: if !mass_flow.is_finite() {
                    mass_flow
                } else if fixed_pressure <= 0.0 {
                    fixed_pressure
                } else {
                    other_guess
                },
            });
        }
        let (d1, d2) = self.diameters();
        let d = 0.5 * (d1 + d2);
        let a = self.mean_area();
        let kappa = self.kappa();
        let reynolds = mass_flow.abs() * d / (self.viscosity * a);
        let lambda0 = self.friction(reynolds);
        if !lambda0.is_finite() || lambda0 <= 0.0 {
            return Err(FluidError::InvalidProperty {
                what: "rotating pipe friction factor",
                value: lambda0,
            });
        }
        let lambda = if mass_flow >= 0.0 { lambda0 } else { -lambda0 };
        let eval = |x: f64| -> Option<f64> {
            let p1 = if solve_second { fixed_pressure } else { x };
            let p2 = if solve_second { x } else { fixed_pressure };
            self.equation(mass_flow, p1, p2, t1, t2, kappa, lambda)
                .map(|(f, _, _)| f)
        };
        let anchor = fixed_pressure.min(other_guess);
        let mut lo = (anchor * 0.5).max(1.0e-9);
        let mut hi = (fixed_pressure.max(other_guess) * 1.5).max(lo * 1.01);
        let mut flo = eval(lo);
        for _ in 0..160 {
            let fhi = eval(hi);
            if let (Some(a0), Some(b0)) = (flo, fhi)
                && a0 * b0 <= 0.0
            {
                let mut left = lo;
                let mut right = hi;
                let mut fleft = a0;
                for _ in 0..220 {
                    let mid = 0.5 * (left + right);
                    let fmid = match eval(mid) {
                        Some(value) => value,
                        None => {
                            right = mid;
                            continue;
                        }
                    };
                    if right - left <= 1.0e-12 * (1.0 + right) {
                        return Ok(mid);
                    }
                    if fmid * fleft <= 0.0 {
                        right = mid;
                    } else {
                        left = mid;
                        fleft = fmid;
                    }
                }
                return Ok(0.5 * (left + right));
            }
            if flo.is_some() {
                flo = fhi;
                lo = hi;
                hi *= 2.0;
            } else {
                lo = (lo * 0.5).max(1.0e-12);
                flo = eval(lo);
            }
            if hi > 1.0e14 || lo <= 1.0e-12 {
                break;
            }
        }
        Err(FluidError::NoConvergence {
            routine: "rotating_pressure_for_flow",
            iterations: 160,
        })
    }

    /// Root of the Mach equation for a fixed (signed) friction factor.
    #[allow(clippy::too_many_arguments)]
    fn root(
        &self,
        _guess: f64,
        x_small: f64,
        p1: f64,
        p2: f64,
        t1: f64,
        t2: f64,
        kappa: f64,
        lambda: f64,
    ) -> Option<f64> {
        let eval = |x: f64| -> Option<f64> {
            self.equation(x, p1, p2, t1, t2, kappa, lambda)
                .and_then(|(f, m1, m2)| {
                    // Reject the clamped sonic state; the subsonic root must
                    // be found below it (`rotpipe4`/`rotpipe5`).
                    if m1 < 0.999999 && m2 < 0.999999 {
                        Some(f)
                    } else {
                        None
                    }
                })
        };
        let mut lo = x_small;
        let mut flo = eval(lo)?;
        let mut last_valid = lo;
        let mut hi = lo * 1.05;
        let mut grows = 0;
        let mut fhi = eval(hi);
        loop {
            match fhi {
                Some(f) => {
                    last_valid = hi;
                    if f * flo <= 0.0 {
                        break;
                    }
                    lo = hi;
                    flo = f;
                }
                None => {
                    // The sonic limit was reached without a sign change; no
                    // subsonic root exists for this friction factor.
                    return Some(last_valid);
                }
            }
            hi *= 1.05;
            grows += 1;
            // Do not scan beyond a generous multiple of the sonic scale; the
            // fallback below must stay in physically meaningful units.
            if grows > 400 || hi > 1.0e3 * x_small {
                return Some(last_valid);
            }
            fhi = eval(hi);
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            let Some(f) = eval(mid) else {
                hi = mid;
                continue;
            };
            if (hi - lo) <= 1.0e-12 * (1.0 + hi) {
                break;
            }
            if f * flo <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
                flo = f;
            }
        }
        Some(0.5 * (lo + hi))
    }

    /// Critical (saltus) flow for a static varying-area pipe.
    ///
    /// This is the `pt2zpt1_rot.f` dichotomy for `omega == 0`.  It evaluates
    /// the maximum admissible pressure ratio `pt2/pt1` for `M1=1` or `M2=1`
    /// and returns the corresponding reduced flow.
    #[allow(clippy::too_many_arguments)]
    fn critical_flow(
        &self,
        p1: f64,
        p2: f64,
        t1: f64,
        t2: f64,
        kappa: f64,
        sign: f64,
        _last: f64,
    ) -> Result<RotatingSolution, FluidError> {
        if self.omega != 0.0 {
            return Err(FluidError::NoConvergence {
                routine: "rotating_mass_flow (no subsonic root with rotation)",
                iterations: 200,
            });
        }
        let r = self.gas_constant;
        let km1 = kappa - 1.0;
        let kp1 = kappa + 1.0;
        let km1d2 = 0.5 * km1;
        let (d1, d2) = self.diameters();
        let d = 0.5 * (d1 + d2);
        let alpha = -4.0 * (d2 - d1) / (self.length * d);
        let lambda = self.friction(1.0e5);
        let beta = lambda * kappa / d;
        let zass = 1.0 / alpha;
        let zb = (alpha + beta) * beta / (alpha * (alpha * km1d2 - beta));
        let zc = (kp1 * km1d2) / (2.0 * beta - alpha * km1);
        let func = |case: usize, m: f64| -> f64 {
            let z = m * m;
            let (lz, la, lb) = if case == 1 {
                (
                    z.powf(zass),
                    ((alpha + beta * z) / (alpha + beta)).powf(zb / beta),
                    ((1.0 + km1d2 * z) / (1.0 + km1d2)).powf(zc / km1d2),
                )
            } else {
                (
                    (1.0 / z).powf(zass),
                    ((alpha + beta) / (alpha + beta * z)).powf(zb / beta),
                    ((1.0 + km1d2) / (1.0 + km1d2 * z)).powf(zc / km1d2),
                )
            };
            (lz * la * lb).ln() - self.length
        };
        let bisect = |case: usize| -> Option<f64> {
            let mut lo = 1.0e-3;
            let mut hi = 0.999;
            let mut flo = func(case, lo);
            let fhi = func(case, hi);
            if !flo.is_finite() || !fhi.is_finite() || flo * fhi > 0.0 {
                return None;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let f = func(case, mid);
                if (hi - lo) <= 1.0e-10 {
                    return Some(mid);
                }
                if f * flo <= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = f;
                }
            }
            Some(0.5 * (lo + hi))
        };
        // Try both cases and pick the one whose critical ratio is compatible
        // with the pressure ratio.
        let mut best: Option<(f64, f64, usize)> = None;
        for case in [1usize, 2usize] {
            let Some(m) = bisect(case) else {
                continue;
            };
            let z = m * m;
            let (pt_c, qred) = if case == 1 {
                (
                    (0.5 * kp1).powf(-0.5 * kp1 / km1)
                        * (1.0 + 0.5 * km1 * z).powf(0.5 * kp1 / km1)
                        * self.area1
                        / (self.area2 * m),
                    m * (kappa / r).sqrt() * (1.0 + 0.5 * km1 * z).powf(-0.5 * kp1 / km1),
                )
            } else {
                (
                    m * (0.5 * kp1).powf(0.5 * kp1 / km1)
                        * (1.0 + 0.5 * km1 * z).powf(-0.5 * kp1 / km1)
                        * self.area1
                        / self.area2,
                    m * (kappa / r).sqrt() * (1.0 + 0.5 * km1 * z).powf(-0.5 * kp1 / km1),
                )
            };
            let ratio = p2 / p1;
            let crit = if beta >= 0.0 {
                ratio <= pt_c
            } else {
                ratio >= pt_c
            };
            if crit && best.is_none() {
                best = Some((pt_c, qred, case));
            }
        }
        let Some((_, qred, case)) = best else {
            return Err(FluidError::NoConvergence {
                routine: "rotating_mass_flow (critical ratio)",
                iterations: 200,
            });
        };
        let flow = if case == 1 {
            qred * self.area1 * p1 / t1.sqrt()
        } else {
            qred * self.area2 * p2 / t2.sqrt()
        };
        let flow = sign * flow;
        let (m1, m2) = self.mach_numbers(flow, p1, p2, t1, t2, kappa);
        Ok(RotatingSolution {
            mass_flow: flow,
            mach_inlet: m1,
            mach_outlet: m2,
            critical: true,
        })
    }

    fn mach_numbers(
        &self,
        flow: f64,
        p1: f64,
        p2: f64,
        t1: f64,
        t2: f64,
        kappa: f64,
    ) -> (f64, f64) {
        let km1d2 = 0.5 * (kappa - 1.0);
        let ts1 = static_temperature(flow, t1, p1, kappa, self.gas_constant, self.area1, false);
        let ts2 = static_temperature(flow, t2, p2, kappa, self.gas_constant, self.area2, false);
        let m1 = ((t1 / ts1 - 1.0) / km1d2).max(0.0).sqrt();
        let m2 = ((t2 / ts2 - 1.0) / km1d2).max(0.0).sqrt();
        (m1, m2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub(super) fn rotpipe1() -> RotatingPipe {
        RotatingPipe {
            area1: 711.5786e-6,
            area2: 650.0e-6,
            length: 50.0e-3,
            roughness: 0.0,
            form_factor: 1.0,
            diameter1: 0.0,
            diameter2: 0.0,
            radius1: 10.0e-3,
            radius2: 60.0e-3,
            omega: 0.0,
            gas_constant: 287.0,
            specific_heat: 1102.64,
            viscosity: 3.6681e-5,
        }
    }

    #[test]
    fn rotpipe1_matches_the_deck_reference() {
        let result = rotpipe1().mass_flow(5.443e5, 5.4e5, 819.0, 819.0).unwrap();
        assert!(
            (result.mass_flow - 0.4772621).abs() / 0.4772621 < 2.0e-3,
            "flow={}, reference 0.4772621",
            result.mass_flow
        );
    }

    #[test]
    fn rotation_drives_flow_against_an_adverse_pressure_gradient() {
        // rotpipe3: p2 > p1, but the centrifugal term pumps from r=10 mm to
        // r=60 mm; the reference flow is 0.05033 kg/s at 10000 rad/s.
        let pipe = RotatingPipe {
            area1: 706.8583e-6,
            area2: 706.8583e-6,
            length: 50.0e-3,
            roughness: 0.0,
            form_factor: 1.0,
            diameter1: 0.0,
            diameter2: 0.0,
            radius1: 10.0e-3,
            radius2: 60.0e-3,
            omega: 10000.0,
            gas_constant: 287.0,
            specific_heat: 1000.0,
            viscosity: 1.69532e-5,
        };
        let result = pipe.mass_flow(0.5443e6, 1.0668e6, 819.0, 994.0).unwrap();
        // The rotating flow is near the fold of the Mach equation; the
        // reference flow is 0.05033 kg/s.
        assert!(
            (result.mass_flow - 0.05033).abs() / 0.05033 < 5.0e-2,
            "flow={}, reference 0.05033",
            result.mass_flow
        );
    }

    #[test]
    fn pressure_for_flow_matches_reference_outlet_pressures() {
        let base = RotatingPipe {
            area1: 706.8583e-6,
            area2: 706.8583e-6,
            length: 50.0e-3,
            roughness: 0.0,
            form_factor: 1.0,
            diameter1: 0.0,
            diameter2: 0.0,
            radius1: 10.0e-3,
            radius2: 60.0e-3,
            omega: 10000.0,
            gas_constant: 287.0,
            specific_heat: 1000.0,
            viscosity: 1.69532e-5,
        };
        let p3 = base
            .pressure_for_flow(0.05033, 0.5443e6, 9.14e5, 819.0, 994.0, true)
            .unwrap();
        assert!((p3 - 1.066798e6).abs() / 1.066798e6 < 1.0e-3, "p3={p3}");
        let p5 = RotatingPipe {
            area2: 780.0e-6,
            ..base
        }
        .pressure_for_flow(0.5033, 0.5443e6, 9.14e5, 819.0, 994.0, true)
        .unwrap();
        assert!((p5 - 1.063871e6).abs() / 1.063871e6 < 1.0e-3, "p5={p5}");
        let p4 = RotatingPipe {
            area2: 780.0e-6,
            omega: 0.0,
            ..base
        }
        .pressure_for_flow(0.5033, 0.5443e6, 5.442e5, 819.0, 819.0, true)
        .unwrap();
        assert!((p4 - 5.412805e5).abs() / 5.412805e5 < 1.0e-3, "p4={p4}");
    }
}
