//! Friction-factor and discharge-coefficient correlations.
//!
//! The implementation follows the CalculiX sources literally:
//!
//! * `src/friction_coefficient.f`: laminar `64/Re`, logarithmic interpolation
//!   between `Re=2000` and `Re=4000`, and the implicit White-Colebrook
//!   equation solved by the same Newton iteration as the Fortran routine.
//! * `src/cd_lab_radius.f`: the two nine-point radius/gap tables for straight
//!   and stepped labyrinth seals.
//! * `src/cd_lichtarowicz.f`: the Reynolds-number correction of the discharge
//!   coefficient.

use crate::FluidError;

/// Reynolds number at the upper end of the laminar branch
/// (`rey_lam_max` in `src/friction_coefficient.f`).
const RE_LAM_MAX: f64 = 2000.0;
/// Reynolds number at the lower end of the fully turbulent branch
/// (`rey_turb_min` in `src/friction_coefficient.f`).
const RE_TURB_MIN: f64 = 4000.0;

/// Friction law used by a one-dimensional network element.
///
/// CalculiX itself only distinguishes laminar, transitional and turbulent
/// White-Colebrook flow (`src/friction_coefficient.f`).  The extra
/// [`FrictionLaw::Moody`] variant is the explicit Haaland approximation
/// which the Fortran routine uses as the initial value of the Colebrook
/// iteration; it is not a separate law in the original source.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FrictionLaw {
    /// Laminar Hagen-Poiseuille law, `f = 64/Re`.
    Laminar,
    /// Implicit White-Colebrook law
    /// `1/sqrt(f) = -2 log10(ks/(3.7 D) + 2.51/(Re sqrt(f)))`.
    Colebrook,
    /// Explicit Haaland approximation used as Colebrook's starting value.
    Moody,
    /// User-specified constant friction factor.
    Constant(f64),
}

/// Colebrook turbulent friction factor for a Reynolds number that is
/// already in the turbulent branch (`Re >= 4000`).
fn colebrook(re: f64, relative_roughness: f64) -> f64 {
    // Haaland initial value, exactly as in src/friction_coefficient.f.
    let mut friction =
        (-1.8 * (6.9 / re + (relative_roughness.abs() / 3.7).powf(1.11)).log10()).powi(-2);
    for _ in 0..200 {
        let ds = friction.sqrt();
        let dd = 2.51 / (re * ds) + 0.27 * relative_roughness;
        let dfriction =
            (1.0 / ds + 2.0 * dd.log10()) * 2.0 * friction * ds / (1.0 + 2.51 / (re * dd));
        friction += dfriction;
        if dfriction <= friction * 1.0e-3 {
            break;
        }
    }
    friction
}

/// Haaland explicit friction factor (`Moody` variant).
fn haaland(re: f64, relative_roughness: f64) -> f64 {
    (-1.8 * (6.9 / re + (relative_roughness.abs() / 3.7).powf(1.11)).log10()).powi(-2)
}

/// Friction factor with an explicit form factor.
///
/// The form factor multiplies only the laminar law, as in
/// `src/friction_coefficient.f`:
///
/// ```text
/// lambda = form_fact * 64/Re        (Re < 2000)
/// ```
///
/// For `2000 < Re < 4000` the original interpolates logarithmically between
/// `64/2000` and the turbulent value at `Re = 4000`.  The form factor is
/// applied to the laminar end point, exactly as in the Fortran routine.
///
/// A non-positive Reynolds number returns [`f64::INFINITY`] (the laminar
/// limit); a constant law ignores the Reynolds number.
pub fn friction_factor_form(
    re: f64,
    roughness_rel: f64,
    law: FrictionLaw,
    form_factor: f64,
) -> f64 {
    if let FrictionLaw::Constant(c) = law {
        return c;
    }
    if !re.is_finite() || re <= 0.0 {
        return f64::INFINITY;
    }
    let turb = |r: f64| match law {
        FrictionLaw::Moody => haaland(r, roughness_rel),
        _ => colebrook(r, roughness_rel),
    };
    if re > RE_LAM_MAX && re < RE_TURB_MIN {
        let lambda_kr = form_factor * 64.0 / RE_LAM_MAX;
        let lambda_turb = turb(RE_TURB_MIN);
        lambda_kr
            * (lambda_turb / lambda_kr)
                .powf((re / RE_LAM_MAX).ln() / (RE_TURB_MIN / RE_LAM_MAX).ln())
    } else if re < RE_LAM_MAX {
        form_factor * 64.0 / re
    } else {
        turb(re)
    }
}

/// Friction factor `f` for a circular pipe (`form_factor = 1`).
///
/// See [`friction_factor_form`] for the exact branch structure and for the
/// meaning of [`FrictionLaw::Moody`].
pub fn friction_factor(re: f64, roughness_rel: f64, law: FrictionLaw) -> f64 {
    friction_factor_form(re, roughness_rel, law, 1.0)
}

/// Labyrinth-seal radius correction `cd_radius` from `src/cd_lab_radius.f`.
///
/// `radius` is the spike radius, `gap` the clearance; `stepped == false`
/// selects the straight-labyrinth table, `stepped == true` the stepped one.
/// The Fortran routine uses `ident` and therefore returns the first table
/// value for `r/s < 0.05` and the last value for `r/s >= 0.40`; only the
/// interior points are linearly interpolated.  That (slightly unusual)
/// behaviour is reproduced here.
pub fn labyrinth_radius_correction(
    radius: f64,
    gap: f64,
    stepped: bool,
) -> Result<f64, FluidError> {
    if !gap.is_finite() || gap <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "labyrinth gap",
            value: gap,
        });
    }
    if !radius.is_finite() || radius < 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "labyrinth radius",
            value: radius,
        });
    }
    const STRAIGHT_X: [f64; 9] = [0.0, 0.05, 0.100, 0.150, 0.200, 0.250, 0.300, 0.350, 0.400];
    const STRAIGHT_CD: [f64; 9] = [1.0, 1.025, 1.10, 1.11, 1.12, 1.125, 1.126, 1.127, 1.127];
    const STEPPED_X: [f64; 9] = [0.0, 0.05, 0.075, 0.100, 0.15, 0.20, 0.25, 0.30, 0.40];
    const STEPPED_CD: [f64; 9] = [1.0, 1.10, 1.15, 1.20, 1.26, 1.31, 1.34, 1.36, 1.37];
    let (x, cd) = if stepped {
        (&STEPPED_X, &STEPPED_CD)
    } else {
        (&STRAIGHT_X, &STRAIGHT_CD)
    };
    let rzs = radius / gap;
    // `ident` returns id with x(id) <= rzs < x(id+1), 1-based.
    if rzs < x[1] {
        return Ok(cd[0]);
    }
    if rzs >= x[8] {
        return Ok(cd[8]);
    }
    let mut id = 1;
    while id + 1 < x.len() && rzs >= x[id + 1] {
        id += 1;
    }
    if id == x.len() - 1 {
        Ok(cd[id])
    } else {
        Ok(cd[id] + (cd[id + 1] - cd[id]) * (rzs - x[id]) / (x[id + 1] - x[id]))
    }
}

/// Reynolds-number correction of the discharge coefficient from
/// `src/cd_lichtarowicz.f`.
///
/// * `cd_unity` is the high-Reynolds discharge coefficient (`cdu`),
/// * `re` the Reynolds number,
/// * `area_ratio` the area ratio `Amod`,
/// * `beta_dh` the dimensionless `bdh` parameter.
///
/// The original fixed-point iteration is reproduced:
///
/// ```text
/// A1 = 20/(Re sqrt(1-Amod^2)) (1 + 2.25 bdh)
/// eps = 0.005 bdh / (1 + 7.5 (log10(0.00015 Re sqrt(1-Amod^2)/cd))^2)
/// cd = 2 / (1/cdu - eps + sqrt((1/cdu - eps)^2 + 4 A1))
/// ```
pub fn lichtarowicz_discharge_coefficient(
    cd_unity: f64,
    re: f64,
    area_ratio: f64,
    beta_dh: f64,
) -> Result<f64, FluidError> {
    if !cd_unity.is_finite() || cd_unity <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "discharge coefficient cdu",
            value: cd_unity,
        });
    }
    if !re.is_finite() || re <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "Reynolds number",
            value: re,
        });
    }
    if !area_ratio.is_finite() || area_ratio.abs() >= 1.0 {
        return Err(FluidError::InvalidProperty {
            what: "area ratio Amod",
            value: area_ratio,
        });
    }
    if !beta_dh.is_finite() {
        return Err(FluidError::InvalidProperty {
            what: "bdh",
            value: beta_dh,
        });
    }
    let root = (1.0 - area_ratio * area_ratio).sqrt();
    let a1 = 20.0 / (re * root) * (1.0 + 2.25 * beta_dh);
    let mut cd0 = cd_unity;
    let mut cd_diff = 1.0;
    let mut cd = cd_unity;
    for _ in 0..500 {
        if cd_diff < 1.0e-3 {
            return Ok(cd);
        }
        cd = cd0;
        let log_arg = 0.00015 * re * root / cd;
        let eps = 0.005 * beta_dh / (1.0 + 7.5 * log_arg.log10().powi(2));
        let base = 1.0 / cd_unity - eps;
        // `src/cd_lichtarowicz.f` uses the root closer to `cdu`
        // (`-base + sqrt(...)`); the rationalised form avoids cancellation.
        cd = 2.0 / (base + (base * base + 4.0 * a1).sqrt());
        cd_diff = (cd - cd0).abs();
        cd0 = cd;
    }
    if cd_diff < 1.0e-3 {
        Ok(cd)
    } else {
        Err(FluidError::NoConvergence {
            routine: "cd_lichtarowicz",
            iterations: 500,
        })
    }
}
