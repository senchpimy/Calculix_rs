//! Grey-diffuse enclosure radiosity: the linear system
//! `(I - (1 - eps) F) J = eps sigma T^4`.
//!
//! # Source
//!
//! The assembly reproduces `../src/radmatrix.f`:
//!
//! ```text
//! adrad(i)      = 1 - (1 - eps_i) * F_ii          ! `adrad(i)=1-erad(i)*adview(i)`
//! aurad(i,j)    =     -(1 - eps_i) * F_ij          ! `aurad(...)=-erad(irowrad)*auview(...)`
//! bcr(i)        = sigma * (eps_i * T_i^4 + (1 - eps_i) * fenv_i * T_env^4)
//! ```
//!
//! where, in CalculiX, `fenv(i) = 1 - sum_j F_ij` is the fraction of the
//! hemisphere that sees the environment (`postview.f`) and `T_env` is the
//! sink temperature of the `*RADIATE` card.  For a closed cavity `fenv = 0`
//! and the system reduces to the one of the contract:
//!
//! ```text
//! (I - (1 - eps) F) J = eps sigma T^4 .
//! ```
//!
//! This crate has no `*RADIATE` sink-temperature argument, so the environment
//! of an open geometry is a black body at `0 K`.  This matches the limiting
//! case `fenv * sigma * T_env^4 = 0` of `radmatrix.f`; use the closed-cavity
//! path for the usual engineering case.
//!
//! `radresult.f` obtains the net flux as `q = bcr - (1 - eps) F bcr - fenv *
//! sigma * T_env^4`, which is the radiosity minus the irradiation.  Here
//! `Q_i = A_i (J_i - sum_j F_ij J_j)` is returned (W per patch, positive when
//! the patch loses heat).  For a closed enclosure this is exactly
//! `Q_i = sum_j A_i F_ij (J_i - J_j)`.

use crate::error::RadiationError;
use crate::{SurfacePatch, ViewFactorOptions};

/// Solves the grey-diffuse radiosity system and returns `(J, Q)`.
///
/// * `emissivity[i]` in `(0, 1]` (`eps = 1` is a black body);
/// * `temperatures[i]` absolute temperature in kelvin;
/// * `f[i][j]` view factors (rows should sum to one for a closed cavity);
/// * `areas[i]` surface areas, used for the net heat rate `Q_i`;
/// * `sigma` the Stefan-Boltzmann constant.
///
/// The returned `J_i` is the radiosity (W/m²) and `Q_i = A_i (J_i -
/// sum_j F_ij J_j)` the net heat rate leaving patch `i` (W).
pub fn radiosity(
    emissivity: &[f64],
    temperatures: &[f64],
    f: &[Vec<f64>],
    areas: &[f64],
    sigma: f64,
) -> Result<(Vec<f64>, Vec<f64>), RadiationError> {
    let n = emissivity.len();
    if temperatures.len() != n {
        return Err(RadiationError::DimensionMismatch {
            what: "temperatures",
            expected: n,
            got: temperatures.len(),
        });
    }
    if areas.len() != n {
        return Err(RadiationError::DimensionMismatch {
            what: "areas",
            expected: n,
            got: areas.len(),
        });
    }
    if f.len() != n || f.iter().any(|row| row.len() != n) {
        return Err(RadiationError::NonSquareMatrix {
            rows: f.len(),
            cols: f.first().map_or(0, Vec::len),
        });
    }
    if !sigma.is_finite() || sigma <= 0.0 {
        return Err(RadiationError::InvalidSigma(sigma));
    }
    for (i, &eps) in emissivity.iter().enumerate() {
        if !eps.is_finite() || eps <= 0.0 || eps > 1.0 {
            return Err(RadiationError::InvalidEmissivity {
                patch: i,
                value: eps,
            });
        }
        if !temperatures[i].is_finite() || temperatures[i] < 0.0 {
            return Err(RadiationError::InvalidTemperature {
                patch: i,
                value: temperatures[i],
            });
        }
        if !areas[i].is_finite() || areas[i] <= 0.0 {
            return Err(RadiationError::InvalidArea {
                patch: i,
                value: areas[i],
            });
        }
    }

    // (I - (1 - eps) F) J = eps sigma T^4
    let mut matrix = vec![vec![0.0; n]; n];
    let mut rhs = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            let identity = if i == j { 1.0 } else { 0.0 };
            matrix[i][j] = identity - (1.0 - emissivity[i]) * f[i][j];
        }
        let t4 = temperatures[i].powi(4);
        rhs[i] = emissivity[i] * sigma * t4;
        if !t4.is_finite() || !rhs[i].is_finite() {
            return Err(RadiationError::NonFinite("temperature to the fourth power"));
        }
    }

    let radiosity = solve_dense(matrix, rhs)?;

    // q = J - F J (radiosity minus irradiation), Q = A q.
    let mut net = vec![0.0; n];
    for i in 0..n {
        let irradiation: f64 = (0..n).map(|j| f[i][j] * radiosity[j]).sum();
        net[i] = areas[i] * (radiosity[i] - irradiation);
        if !net[i].is_finite() {
            return Err(RadiationError::NonFinite("net radiative heat rate"));
        }
    }
    Ok((radiosity, net))
}

/// Solves a closed enclosure: view factors plus radiosity.
///
/// The emissivities and absolute temperatures come from the patches; the
/// areas are computed from the geometry.  Returns `(J, Q)` exactly as
/// [`radiosity`].
pub fn solve_enclosure(
    patches: &[SurfacePatch],
    sigma: f64,
    opts: &ViewFactorOptions,
) -> Result<(Vec<f64>, Vec<f64>), RadiationError> {
    let f = crate::view_factors(patches, opts)?;
    let emissivity: Vec<f64> = patches.iter().map(|p| p.emissivity).collect();
    let temperatures: Vec<f64> = patches.iter().map(|p| p.temperature).collect();
    let mut areas = Vec::with_capacity(patches.len());
    for (index, patch) in patches.iter().enumerate() {
        crate::validate_surface_patch(patch, index)?;
        let geometry = crate::geometry::PatchGeometry::new(index, &patch.coords)?;
        areas.push(geometry.area);
    }
    radiosity(&emissivity, &temperatures, &f, &areas, sigma)
}

/// Dense LU factorisation with partial pivoting and back substitution.
fn solve_dense(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Result<Vec<f64>, RadiationError> {
    let n = rhs.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let matrix_scale = matrix
        .iter()
        .flatten()
        .fold(0.0f64, |acc, v| acc.max(v.abs()));
    let pivot_tolerance = f64::EPSILON * 64.0 * matrix_scale.max(1.0);

    for k in 0..n {
        let mut pivot = k;
        let mut pivot_value = matrix[k][k].abs();
        for (i, row) in matrix.iter().enumerate().skip(k + 1) {
            if row[k].abs() > pivot_value {
                pivot_value = row[k].abs();
                pivot = i;
            }
        }
        if !pivot_value.is_finite() || pivot_value <= pivot_tolerance {
            return Err(RadiationError::SingularSystem { patch: k });
        }
        if pivot != k {
            matrix.swap(k, pivot);
            rhs.swap(k, pivot);
        }
        let pivot_row = matrix[k].clone();
        for i in k + 1..n {
            let factor = matrix[i][k] / pivot_row[k];
            if factor == 0.0 {
                continue;
            }
            for j in k..n {
                matrix[i][j] -= factor * pivot_row[j];
            }
            rhs[i] -= factor * rhs[k];
        }
    }

    let mut solution = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = rhs[i];
        for j in i + 1..n {
            sum -= matrix[i][j] * solution[j];
        }
        solution[i] = sum / matrix[i][i];
    }
    if solution.iter().any(|v| !v.is_finite()) {
        return Err(RadiationError::NonFinite("radiosity solution"));
    }
    Ok(solution)
}
