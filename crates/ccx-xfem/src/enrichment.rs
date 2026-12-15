//! Near-tip enrichment functions.

/// Heaviside enrichment function.
///
/// `H(d) = 1` for `d > 0` and `H(d) = 0` for `d <= 0`, as requested by the
/// crate contract.  The value at `d = 0` selects the lower branch, which is
/// the convention used when a node lies exactly on the crack surface.
#[must_use]
pub fn heaviside(d: f64) -> f64 {
    if d > 0.0 { 1.0 } else { 0.0 }
}

/// Four near-tip enrichment functions for a point `(x, y)` measured from the
/// crack front in the local crack frame.
///
/// With `r = hypot(x, y)` and `theta = atan2(y, x)`:
///
/// ```text
/// F1 = sqrt(r) sin(theta/2)
/// F2 = sqrt(r) cos(theta/2)
/// F3 = sqrt(r) sin(theta/2) sin(theta)
/// F4 = sqrt(r) cos(theta/2) sin(theta)
/// ```
///
/// These are the standard 2-D XFEM tip functions (the first two are the
/// `sqrt(r)` terms singled out in the contract; the last two are the
/// `sqrt(r) sin(theta/2) sin(theta)` / `sqrt(r) cos(theta/2) sin(theta)`
/// functions needed to span the near-tip asymptotic displacement field).
/// At `r = 0` all four functions are set to zero.
#[must_use]
pub fn tip_functions(d: &[f64; 2]) -> [f64; 4] {
    let r = d[0].hypot(d[1]);
    if r <= f64::EPSILON || !r.is_finite() {
        return [0.0; 4];
    }
    let theta = d[1].atan2(d[0]);
    let half = 0.5 * theta;
    let sr = r.sqrt();
    let (s, c) = half.sin_cos();
    let st = theta.sin();
    [sr * s, sr * c, sr * s * st, sr * c * st]
}
