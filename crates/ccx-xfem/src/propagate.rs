//! Crack propagation angle and crack update.
//!
//! # Criteria
//!
//! The mode-I and mode-II stress intensity factors of a crack kinked by an
//! angle `theta` are (Erdogan & Sih 1963; Nuismer 1975)
//!
//! ```text
//! K_I(theta)  = 1/2 cos(theta/2) [ K_I (1 + cos theta) - 3 K_II sin theta ]
//! K_II(theta) = 1/2 cos(theta/2) [ K_I sin theta + K_II (3 cos theta - 1) ]
//! ```
//!
//! * [`CrackAngle::MaximumHoop`] chooses the angle that maximises
//!   `K_I(theta)`, which is proportional to the hoop stress
//!   `sigma_theta_theta` on the crack-tip circle.
//! * [`CrackAngle::MaximumEnergyRelease`] chooses the angle that maximises
//!   `K_I(theta)^2 + K_II(theta)^2` (the energy release rate for an
//!   isotropic material).
//!
//! CalculiX uses the Richard approximation for the crack deflection angle
//! (`src/stressintensity.f`, `doc/CalculiX.tex`, section "Crack propagation")
//!
//! ```text
//! phi = -(70 pi/180) (|K_II|/(K_I+|K_II|+|K_III|))
//!       (2 - |K_II|/(K_I+|K_II|+|K_III|)) K_II/|K_II|
//! ```
//!
//! for `K_I >= 0` and `phi = 0` otherwise.  It is documented here for
//! completeness; the contract asks for the maximum-hoop-stress criterion,
//! which is the classical (and more accurate) alternative and coincides with
//! Richard's formula only for small `K_II/K_I`.
//!
//! # Crack update
//!
//! The new segment starts at the old front and has length `increment`; its
//! direction is the old tangent rotated by `theta` towards the old normal.
//! This mirrors `src/crackprop.f`, where the propagated node is placed at
//! `co + (xa cos(phi) + xn sin(phi)) da` with `xa` the tangent and `xn` the
//! normal.

use crate::error::XfemError;
use crate::geometry::{Crack, CrackSegment, add, normalize, scale, tip_frame};

/// Crack propagation angle criterion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CrackAngle {
    /// Maximum circumferential (hoop) stress.
    MaximumHoop,
    /// Maximum energy release rate.
    MaximumEnergyRelease,
}

fn kinked(ki: f64, kii: f64, theta: f64) -> (f64, f64) {
    let (_, c) = (0.5 * theta).sin_cos();
    let st = theta.sin();
    let ct = theta.cos();
    let ki_t = 0.5 * c * (ki * (1.0 + ct) - 3.0 * kii * st);
    let kii_t = 0.5 * c * (ki * st + kii * (3.0 * ct - 1.0));
    (ki_t, kii_t)
}

fn objective(ki: f64, kii: f64, theta: f64, rule: CrackAngle) -> f64 {
    let (a, b) = kinked(ki, kii, theta);
    match rule {
        CrackAngle::MaximumHoop => a,
        CrackAngle::MaximumEnergyRelease => a * a + b * b,
    }
}

/// Golden-section search for the maximum on `[a, b]`.
fn golden_max<F: Fn(f64) -> f64>(f: F, mut a: f64, mut b: f64) -> f64 {
    const R: f64 = 0.618_033_988_749_894_9;
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..90 {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - R * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + R * (b - a);
            fd = f(d);
        }
    }
    0.5 * (a + b)
}

/// Propagation angle in radians for the given `(K_I, K_II)`.
fn propagation_angle(ki: f64, kii: f64, rule: CrackAngle) -> f64 {
    if ki == 0.0 && kii == 0.0 {
        return 0.0;
    }
    let n = 1441;
    let lo = -std::f64::consts::PI;
    let hi = std::f64::consts::PI;
    let step = (hi - lo) / (n - 1) as f64;
    let mut best_theta = 0.0;
    let mut best = f64::NEG_INFINITY;
    for k in 0..n {
        let theta = lo + k as f64 * step;
        let value = objective(ki, kii, theta, rule);
        if value > best {
            best = value;
            best_theta = theta;
        }
    }
    let a = (best_theta - step).max(lo);
    let b = (best_theta + step).min(hi);
    golden_max(|theta| objective(ki, kii, theta, rule), a, b)
}

/// Propagate the crack by `increment` using the given angle criterion.
///
/// The last segment is extended with a new straight segment.  A positive
/// angle rotates the propagation direction towards the crack normal (the
/// positive `phi` side, `doc/CalculiX.tex`).
///
/// # Errors
///
/// Returns an error for an empty or degenerate crack and for a non-finite or
/// non-positive increment.
pub fn propagate(
    crack: &Crack,
    k: [f64; 2],
    angle_rule: CrackAngle,
    increment: f64,
) -> Result<Crack, XfemError> {
    if !increment.is_finite() || increment <= 0.0 {
        return Err(XfemError::InvalidIncrement { increment });
    }
    if !k.iter().all(|v| v.is_finite()) {
        return Err(XfemError::NonFinite {
            context: "stress intensity factors",
        });
    }
    let frame = tip_frame(crack)?;
    let theta = propagation_angle(k[0], k[1], angle_rule);
    let (s, c) = theta.sin_cos();
    let direction = normalize(
        add(scale(frame.tangent, c), scale(frame.normal, s)),
        "propagation direction",
    )?;
    let new_normal = normalize(
        add(scale(frame.normal, c), scale(frame.tangent, -s)),
        "propagated normal",
    )?;
    let new_end = add(frame.tip, scale(direction, increment));
    if !new_end.iter().all(|v| v.is_finite()) {
        return Err(XfemError::NonFinite {
            context: "propagated crack front",
        });
    }
    let mut segments = crack.segments.clone();
    segments.push(CrackSegment {
        start: frame.tip,
        end: new_end,
        normal: new_normal,
    });
    Ok(Crack { segments })
}
