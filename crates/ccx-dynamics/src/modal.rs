//! Modal superposition for `*MODAL DYNAMIC`.
//!
//! The implementation follows `src/dyna.c` and the theory section "Modal
//! dynamic analysis" of `doc/CalculiX.tex`:
//!
//! * the eigenvectors of a preceding `*FREQUENCY` step are mass-normalised,
//!   `φᵀ M φ = 1`, exactly as written by [`crate::generalized_eigen`] and
//!   `src/arpack.c`;
//! * the modal damping ratio of mode `j` follows `src/dyna.c`
//!   (`zeta[i]=(alpham+betam*d[i]*d[i])/(2.*d[i])`) or, with
//!   [`ModalOptions::damping_ratio`], is taken directly from the
//!   `*MODAL DAMPING,DIRECT` values;
//! * the response is expanded as `u(t) = Σ_j φ_j q_j(t)`, where each modal
//!   coordinate satisfies the decoupled equation
//!
//!   ```text
//!   q̈_j + 2 ζ_j ω_j q̇_j + ω_j² q_j = φ_jᵀ f(t)
//!   ```
//!
//! * the modal load `φ_jᵀ f` is interpolated linearly between consecutive
//!   increments (`aa`/`bb` in `src/dyna.c`), and the modal equation is
//!   integrated **exactly** for that piecewise-linear load using the
//!   particular solutions `fsub`/`fcrit`/`fsuper` of `src/fsub.f`,
//!   `src/fcrit.f` and `src/fsuper.f`.  This is why CalculiX states that the
//!   results are "exact for piecewise linear loading" (`doc/CalculiX.tex`,
//!   "Modal dynamic analysis").
//!
//! The initial modal displacement and velocity are zero: the wave-4 contract
//! does not expose initial conditions (the solver feeds them through the
//! eigenmode projection in `src/dyna.c`).  Use [`crate::newmark`] when
//! non-zero initial conditions are required.

use crate::DynError;
use crate::dense::{dot, validate_square};
use crate::eigen::Mode;

/// Tuning knobs for [`modal_superposition`].
#[derive(Debug, Clone, PartialEq)]
pub struct ModalOptions {
    /// Number of time increments.
    pub steps: usize,
    /// Time increment `Δt` (finite and positive).
    pub dt: f64,
    /// Modal damping ratios `ζ_j`, one per mode (optional).
    ///
    /// `*MODAL DAMPING,DIRECT` in CalculiX.  Fewer ratios than modes is an
    /// error; extra entries are ignored, exactly like the `imax=nev` clamp
    /// in `src/dyna.c`.
    pub damping_ratio: Option<Vec<f64>>,
}

impl Default for ModalOptions {
    fn default() -> Self {
        Self {
            steps: 0,
            dt: 1.0,
            damping_ratio: None,
        }
    }
}

/// Integrate `M ü + C u̇ + K u = f` by superposition of the supplied modes.
///
/// `k` and `m` are the `n x n` row-major stiffness and mass matrices (they are
/// validated but the modal equations only need the eigenvectors and the
/// damping ratios).  `modes` must be mass-normalised eigenvectors of
/// `K φ = ω² M φ`, e.g. the [`Mode`] values returned by
/// [`crate::generalized_eigen`].  `f` is `n x steps` row-major with the same
/// convention as [`crate::newmark`]: column `s` is the load acting at
/// `t = (s+1) Δt`.
///
/// Returns `steps` displacement vectors, `result[s]` at `t = (s+1) Δt`.
///
/// # Errors
///
/// * non-positive/non-finite `Δt` ([`DynError::InvalidTimeStep`]);
/// * mismatched matrix, vector, mode or damping-ratio lengths
///   ([`DynError::Dimension`], [`DynError::Length`]);
/// * non-finite matrices, vectors or modes
///   ([`DynError::NonFinite`], [`DynError::NonFiniteVector`]);
/// * a negative/non-finite damping ratio
///   ([`DynError::InvalidDampingRatio`]);
/// * no modes at all ([`DynError::NoModes`]).
pub fn modal_superposition(
    k: &[f64],
    m: &[f64],
    f: &[f64],
    n: usize,
    modes: &[Mode],
    opts: &ModalOptions,
) -> Result<Vec<Vec<f64>>, DynError> {
    if !opts.dt.is_finite() || opts.dt <= 0.0 {
        return Err(DynError::InvalidTimeStep { dt: opts.dt });
    }
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;
    let steps = opts.steps;
    let load_len = n.saturating_mul(steps);
    if f.len() != load_len {
        return Err(DynError::Length {
            name: "f",
            expected: load_len,
            got: f.len(),
        });
    }
    if let Some(index) = f.iter().position(|value| !value.is_finite()) {
        return Err(DynError::NonFiniteVector { name: "f", index });
    }
    if modes.is_empty() {
        return Err(DynError::NoModes);
    }

    let count = modes.len();
    let mut zeta = vec![0.0; count];
    if let Some(ratios) = &opts.damping_ratio {
        if ratios.len() < count {
            return Err(DynError::Length {
                name: "damping_ratio",
                expected: count,
                got: ratios.len(),
            });
        }
        for (index, &value) in ratios.iter().take(count).enumerate() {
            if !value.is_finite() || value < 0.0 {
                return Err(DynError::InvalidDampingRatio { index, value });
            }
            zeta[index] = value;
        }
    }

    // Validate every mode and cache ω, φ.
    let mut omega = Vec::with_capacity(count);
    for mode in modes {
        if !mode.eigenvalue.is_finite() || mode.eigenvalue < 0.0 {
            return Err(DynError::IndefiniteStiffness {
                eigenvalue: mode.eigenvalue,
            });
        }
        if mode.vector.len() != n {
            return Err(DynError::Length {
                name: "mode vector",
                expected: n,
                got: mode.vector.len(),
            });
        }
        if let Some(j) = mode.vector.iter().position(|value| !value.is_finite()) {
            return Err(DynError::NonFiniteVector {
                name: "mode vector",
                index: j,
            });
        }
        let w = mode.eigenvalue.sqrt();
        if !w.is_finite() {
            return Err(DynError::IndefiniteStiffness {
                eigenvalue: mode.eigenvalue,
            });
        }
        omega.push(w);
    }

    if steps == 0 {
        return Ok(Vec::new());
    }

    let dt = opts.dt;
    let mut q = vec![0.0; count];
    let mut v = vec![0.0; count];
    let mut p_prev = vec![0.0; count];
    let mut result = Vec::with_capacity(steps);

    for step in 0..steps {
        let load = &f[step * n..(step + 1) * n];
        let time = (step + 1) as f64 * dt;

        for j in 0..count {
            let p_end = dot(&modes[j].vector, load);
            let b = (p_end - p_prev[j]) / dt;
            let a = p_end - b * time; // load = a + b*t in absolute time
            let (q_new, v_new) = modal_step(omega[j], zeta[j], q[j], v[j], a, b, time, dt);
            q[j] = q_new;
            v[j] = v_new;
            p_prev[j] = p_end;
        }

        let mut u = vec![0.0; n];
        for (j, mode) in modes.iter().enumerate() {
            for (ui, &phi) in u.iter_mut().zip(&mode.vector) {
                *ui += phi * q[j];
            }
        }
        result.push(u);
    }
    Ok(result)
}

/// One exact modal time step for `q̈ + 2ζω q̇ + ω² q = a + b t`.
///
/// Mirrors the branch structure and formulas of `src/dyna.c` and the
/// particular solutions of `src/fsub.f`, `src/fcrit.f`, `src/fsuper.f`.
/// `time` is the absolute time at the end of the step.
#[allow(clippy::too_many_arguments)]
fn modal_step(
    omega: f64,
    zeta: f64,
    q: f64,
    v: f64,
    a: f64,
    b: f64,
    time: f64,
    dt: f64,
) -> (f64, f64) {
    // Zero eigenfrequency: rigid-body mode, integrated directly.
    if omega <= 1e-10 {
        let p0 = a + b * (time - dt);
        let q_new = q + dt * v + 0.5 * p0 * dt * dt + b * dt * dt * dt / 6.0;
        let v_new = v + p0 * dt + 0.5 * b * dt * dt;
        return (q_new, v_new);
    }

    let dj = omega;
    if zeta < 1.0 - 1e-6 {
        // Subcritical damping: src/dyna.c + src/fsub.f.
        let dd = dj * (1.0 - zeta * zeta).sqrt();
        let h1 = zeta * dj;
        let h2 = h1 * h1 + dd * dd;
        let (f_end, fp_end) = fsub(time, dt, a, b, dd, h1, h2);
        let (f_start, fp_start) = fsub(time, 0.0, a, b, dd, h1, h2);
        let sum = f_end - f_start;
        let sump = fp_end - fp_start;

        let fexp = (-h1 * dt).exp();
        let fsin = (dd * dt).sin();
        let fcos = (dd * dt).cos();
        let h14 = h1 / dd;
        let q_new = sum / dd
            + fexp * (fcos + zeta / (1.0 - zeta * zeta).sqrt() * fsin) * q
            + fexp * fsin * v / dd;
        let v_new = sump / dd
            + fexp * ((-h1 + dd * h14) * fcos + (-dd - h1 * h14) * fsin) * q
            + fexp * (-h1 * fsin + dd * fcos) * v / dd;
        (q_new, v_new)
    } else if zeta > 1.0 + 1e-6 {
        // Supercritical damping: src/dyna.c + src/fsuper.f.
        let dd = dj * (zeta * zeta - 1.0).sqrt();
        let h1 = dd - zeta * dj;
        let h2 = dd + zeta * dj;
        let h3 = 1.0 / h1;
        let h4 = 1.0 / h2;
        let h5 = h3 * h3;
        let h6 = h4 * h4;
        let (f_end, fp_end) = fsuper(time, dt, a, b, h1, h2, h3, h4, h5, h6);
        let (f_start, fp_start) = fsuper(time, 0.0, a, b, h1, h2, h3, h4, h5, h6);
        let sum = f_end - f_start;
        let sump = fp_end - fp_start;

        let fexm = (h1 * dt).exp();
        let fexp = (-h2 * dt).exp();
        let h14 = zeta * dj / dd;
        let q_new = sum / (2.0 * dd)
            + (fexm + fexp) * q / 2.0
            + zeta * (fexm - fexp) / (2.0 * (zeta * zeta - 1.0).sqrt()) * q
            + (fexm - fexp) * v / (2.0 * dd);
        let v_new = sump / (2.0 * dd)
            + (h1 * fexm - h2 * fexp) * q / 2.0
            + (h14 * q + v / dd) * (h1 * fexm + h2 * fexp) / 2.0;
        (q_new, v_new)
    } else {
        // Critically damped: src/dyna.c + src/fcrit.f.
        let h1 = zeta * dj;
        let h2 = 1.0 / h1;
        let h3 = h2 * h2;
        let h4 = h2 * h3;
        let (f_end, fp_end) = fcrit(time, dt, a, b, h1, h2, h3, h4);
        let (f_start, fp_start) = fcrit(time, 0.0, a, b, h1, h2, h3, h4);
        let sum = f_end - f_start;
        let sump = fp_end - fp_start;

        let fexp = (-h1 * dt).exp();
        let q_new = sum + fexp * ((1.0 + h1 * dt) * q + dt * v);
        let v_new = sump + fexp * (-h1 * h1 * dt * q + (1.0 - h1 * dt) * v);
        (q_new, v_new)
    }
}

/// Particular solution of the subcritical modal equation, `src/fsub.f`.
#[allow(clippy::too_many_arguments)]
fn fsub(time: f64, t: f64, a: f64, b: f64, dd: f64, h1: f64, h2: f64) -> (f64, f64) {
    let h3 = h1 * h1 - dd * dd;
    let h4 = 2.0 * h1 * dd / h2;
    let fexp = (-h1 * t).exp();
    let fsin = (dd * t).sin();
    let fcos = (dd * t).cos();
    let h8 = (a + b * time) * fexp / h2;
    let h9 = -b * fexp / h2;
    let h10 = -h8 * h1;
    let h11 = h8 * dd;
    let h12 = h9 * (-h1 * t - h3 / h2);
    let h13 = h9 * (dd * t + h4);
    let func = h10 * fsin - h11 * fcos + h12 * fsin - h13 * fcos;
    let funcp = -h1 * func + dd * (h10 * fcos + h11 * fsin + h12 * fcos + h13 * fsin);
    (func, funcp)
}

/// Particular solution of the critically damped modal equation, `src/fcrit.f`.
#[allow(clippy::too_many_arguments)]
fn fcrit(time: f64, t: f64, a: f64, b: f64, h1: f64, h2: f64, h3: f64, h4: f64) -> (f64, f64) {
    let fexp = (-h1 * t).exp();
    let func =
        ((a + b * time) * (-t * h2 - h3) - b * (-t * t * h2 - 2.0 * t * h3 - 2.0 * h4)) * fexp;
    let funcp = ((a + b * time) * t - b * (h3 + t * h2 + t * t)) * fexp;
    (func, funcp)
}

/// Particular solution of the supercritically damped modal equation,
/// `src/fsuper.f`.
#[allow(clippy::too_many_arguments)]
fn fsuper(
    time: f64,
    t: f64,
    a: f64,
    b: f64,
    h1: f64,
    h2: f64,
    h3: f64,
    h4: f64,
    h5: f64,
    h6: f64,
) -> (f64, f64) {
    let fexm = (h1 * t).exp();
    let fexp = (-h2 * t).exp();
    let func = (a + b * time) * (fexm * h3 + fexp * h4)
        - b * (fexm * (t * h3 - h5) + fexp * (t * h4 + h6));
    let funcp = (a + b * time) * (fexm - fexp) - b * (fexm * (t - h3) - fexp * (t + h4));
    (func, funcp)
}
