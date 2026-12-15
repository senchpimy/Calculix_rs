//! Steady-state harmonic response for `*STEADY STATE DYNAMICS`.
//!
//! CalculiX solves the harmonic problem in the frequency domain
//! (`src/steadystate.c`).  For a harmonic excitation `f(t) = f̂ e^{iωt}` the
//! steady-state displacement is `u(t) = û e^{iωt}` with
//!
//! ```text
//! (−ω² M + i ω C + K) û = f̂
//! ```
//!
//! which is exactly the 2×2 block (real) system solved here for each
//! frequency.  `src/steadystate.c` obtains the same result by projecting onto
//! the mass-normalised modes and evaluating
//!
//! ```text
//! b_j = (a_j (ω_j²−ω²) + b_j 2ζ_jω_jω)
//!       / ((ω_j²−ω²)² + (2ζ_jω_jω)²)
//! ```
//!
//! (lines 1742–1747).  The direct complex solve used here is the dense
//! equivalent; it agrees with the modal sum for proportional damping and also
//! handles non-proportional `C`.  The real/imaginary output convention is the
//! one documented for `*STEADY STATE DYNAMICS` in `doc/CalculiX.tex` (first
//! the real part, then the imaginary part).

use crate::DynError;
use crate::dense::{lu_factor, lu_solve, validate_square, validate_square_any, validate_vector};

/// Steady-state response at one angular frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct HarmonicResponse {
    /// Angular frequency `ω` (radians per unit time).
    pub omega: f64,
    /// Complex displacement `[re, im]` per degree of freedom.
    pub displacement: Vec<[f64; 2]>,
}

/// Solve `(−ω² M + i ω C + K) û = f̂` for every frequency in `omegas`.
///
/// `k`, `m` and `c` are `n x n` row-major matrices; `k` and `m` must be
/// symmetric, `c` may be non-symmetric.  `f_amp` is the real load-amplitude
/// vector (length `n`).  The returned displacements are complex amplitudes in
/// the `e^{iωt}` convention: the physical response is
/// `Re{û e^{iωt}} = Re(û) cos(ωt) − Im(û) sin(ωt)`.
///
/// # Errors
///
/// * `n == 0` ([`DynError::EmptySystem`]);
/// * negative or non-finite frequencies ([`DynError::InvalidFrequency`]);
/// * mismatched/non-finite matrices or load vectors
///   ([`DynError::Dimension`], [`DynError::Length`], [`DynError::NonFinite`],
///   [`DynError::NonFiniteVector`]);
/// * genuinely asymmetric `K`/`M` ([`DynError::NotSymmetric`]);
/// * a singular dynamic-stiffness matrix ([`DynError::SingularMatrix`]).
pub fn steady_state(
    k: &[f64],
    m: &[f64],
    c: &[f64],
    f_amp: &[f64],
    omegas: &[f64],
    n: usize,
) -> Result<Vec<HarmonicResponse>, DynError> {
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;
    validate_square_any("C", c, n)?;
    validate_vector("f_amp", f_amp, n)?;
    if let Some(index) = omegas.iter().position(|w| !w.is_finite() || *w < 0.0) {
        return Err(DynError::InvalidFrequency {
            omega: omegas[index],
        });
    }

    let size = 2 * n;
    let mut responses = Vec::with_capacity(omegas.len());
    for &omega in omegas {
        // A = K − ω² M, B = ω C.
        let mut a = k.to_vec();
        let w2 = omega * omega;
        for i in 0..n * n {
            a[i] -= w2 * m[i];
        }
        let b: Vec<f64> = c.iter().map(|value| omega * value).collect();

        // Real block system [A, −B; B, A] [ur; ui] = [f; 0].
        let mut system = vec![0.0; size * size];
        for i in 0..n {
            for j in 0..n {
                system[i * size + j] = a[i * n + j];
                system[i * size + n + j] = -b[i * n + j];
                system[(n + i) * size + j] = b[i * n + j];
                system[(n + i) * size + n + j] = a[i * n + j];
            }
        }
        let mut rhs = vec![0.0; size];
        rhs[..n].copy_from_slice(f_amp);
        let (lu, piv) = lu_factor(&system, size).map_err(|dof| DynError::SingularMatrix {
            matrix: "K−ω²M+iωC",
            dof,
        })?;
        lu_solve(&lu, &piv, size, &mut rhs);
        if let Some(index) = rhs.iter().position(|value| !value.is_finite()) {
            return Err(DynError::NonFiniteVector {
                name: "displacement",
                index,
            });
        }
        let displacement = (0..n).map(|i| [rhs[i], rhs[n + i]]).collect();
        responses.push(HarmonicResponse {
            omega,
            displacement,
        });
    }
    Ok(responses)
}
