//! Compressible neo-Hookean hyperelasticity.
//!
//! Reproduces the `*HYPERELASTIC, NEOHOOKE` model of CalculiX.  In
//! `src/hyperelastics.f` the neo-Hookean law is reclassified as a first order
//! polynomial (`kode = -7`) with constants `C10` and `D1`, see
//! `src/rubber.f`:
//!
//! ```text
//! W = C10 (J^(-2/3) I1 - 3) + (1/D1) (J - 1)^2
//! ```
//!
//! with `I1 = tr(C)`, `C = F^T F`, `J = sqrt(det C)`.  Its small-strain limit
//! is isotropic linear elasticity with
//!
//! ```text
//! mu    = 2 C10
//! kappa = 2 / D1
//! lambda = kappa - 2 mu / 3.
//! ```
//!
//! ## Strain input convention
//!
//! The crate-wide six-component convention is used: `[E11, E22, E33, gamma12,
//! gamma13, gamma23]` with engineering shear `gamma = 2 E`.  Here the components
//! are the **Green-Lagrange strain** `E = (C - I)/2`, so
//! `C11 = 1 + 2 E11` and `C12 = gamma12`.  This is the strain measure used by
//! CalculiX for `*HYPERELASTIC` (`emec` in `rubber.f`).
//!
//! Only `C` is available from a six-component strain, therefore the Cauchy
//! stress is evaluated for the symmetric stretch `F = sqrt(C)` (`b = C`).  This
//! is exact for a pure stretch and is the standard reduction of an isotropic
//! hyperelastic law to six components; a rigid rotation would rotate the
//! stress but cannot be represented by `E` alone.  The tangent returned is
//! `d sigma / d E` in the same engineering Voigt convention.  It is the exact
//! derivative of the implemented stress (verified by central differences) and
//! reduces to the linear elastic matrix for small strains.

use crate::error::MaterialError;
use crate::{Constitutive, State, Strain6, Stress6};

/// Compressible neo-Hookean material with `C10` and `D1` from `*HYPERELASTIC`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NeoHookean {
    /// Neo-Hookean coefficient `C10 = mu / 2`, strictly positive.
    pub c10: f64,
    /// Compressibility coefficient `D1 = 2 / kappa`, strictly positive.
    pub d1: f64,
}

impl NeoHookean {
    /// Validate and create a neo-Hookean material in `(C10, D1)` form.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidParameter`] when either value is not
    /// finite or not strictly positive.
    pub fn new(c10: f64, d1: f64) -> Result<Self, MaterialError> {
        if !c10.is_finite() || c10 <= 0.0 {
            return Err(MaterialError::invalid(
                "c10",
                c10,
                "must be finite and strictly positive",
            ));
        }
        if !d1.is_finite() || d1 <= 0.0 {
            return Err(MaterialError::invalid(
                "d1",
                d1,
                "must be finite and strictly positive",
            ));
        }
        Ok(Self { c10, d1 })
    }

    /// Create from the shear modulus `mu` and bulk modulus `kappa`.
    ///
    /// Uses `C10 = mu / 2` and `D1 = 2 / kappa`.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidParameter`] when the moduli are not
    /// finite and strictly positive.
    pub fn from_mu_kappa(mu: f64, kappa: f64) -> Result<Self, MaterialError> {
        if !mu.is_finite() || mu <= 0.0 {
            return Err(MaterialError::invalid(
                "mu",
                mu,
                "must be finite and strictly positive",
            ));
        }
        if !kappa.is_finite() || kappa <= 0.0 {
            return Err(MaterialError::invalid(
                "kappa",
                kappa,
                "must be finite and strictly positive",
            ));
        }
        Self::new(0.5 * mu, 2.0 / kappa)
    }

    /// Initial shear modulus `mu = 2 C10`.
    #[must_use]
    pub fn mu(&self) -> f64 {
        2.0 * self.c10
    }

    /// Initial bulk modulus `kappa = 2 / D1`.
    #[must_use]
    pub fn kappa(&self) -> f64 {
        2.0 / self.d1
    }

    /// Equivalent Young's modulus of the small-strain limit.
    #[must_use]
    pub fn young(&self) -> f64 {
        let mu = self.mu();
        let kappa = self.kappa();
        9.0 * kappa * mu / (3.0 * kappa + mu)
    }

    /// Equivalent Poisson's ratio of the small-strain limit.
    #[must_use]
    pub fn poisson(&self) -> f64 {
        let mu = self.mu();
        let kappa = self.kappa();
        (3.0 * kappa - 2.0 * mu) / (2.0 * (3.0 * kappa + mu))
    }
}

/// Determinant of a 3x3 matrix.
#[inline]
fn det3(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Inverse of a 3x3 matrix; `None` if singular.  The matrix is symmetric in
/// this module, but the general formula is used.
#[inline]
fn inv3(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let d = det3(m);
    if !d.is_finite() || d.abs() <= f64::MIN_POSITIVE {
        return None;
    }
    let id = 1.0 / d;
    Some([
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * id,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * id,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * id,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * id,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * id,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * id,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * id,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * id,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * id,
        ],
    ])
}

impl Constitutive for NeoHookean {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State) {
        // Right Cauchy-Green tensor C = I + 2E.  Engineering shear means
        // C12 = 2 E12 = gamma12.
        let c = [
            [1.0 + 2.0 * strain[0], strain[3], strain[4]],
            [strain[3], 1.0 + 2.0 * strain[1], strain[5]],
            [strain[4], strain[5], 1.0 + 2.0 * strain[2]],
        ];
        let det = det3(&c);
        if det <= 0.0 || !det.is_finite() {
            // The stress is not defined for an inside-out deformation.  The
            // constitutive trait is infallible, so return a NaN stress and a
            // zero tangent rather than panicking; callers can detect it.
            return ([f64::NAN; 6], [[0.0; 6]; 6], state.clone());
        }
        let inv = match inv3(&c) {
            Some(inv) => inv,
            None => return ([f64::NAN; 6], [[0.0; 6]; 6], state.clone()),
        };

        let i1 = c[0][0] + c[1][1] + c[2][2];
        let j = det.sqrt();
        let a = 2.0 * self.c10 * j.powf(-5.0 / 3.0);
        let v = (2.0 / self.d1) * (j - 1.0);

        // Cauchy stress for b = C.
        let mut sigma_t = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                let dev = c[i][k] - if i == k { i1 / 3.0 } else { 0.0 };
                sigma_t[i][k] = a * dev + if i == k { v } else { 0.0 };
            }
        }
        let sigma = [
            sigma_t[0][0],
            sigma_t[1][1],
            sigma_t[2][2],
            sigma_t[0][1],
            sigma_t[0][2],
            sigma_t[1][2],
        ];

        // Formal partials d sigma_ij / d C_ab.
        let da_scale = -(5.0 / 6.0) * a;
        let dv_scale = j / self.d1;
        let mut partial = [[[0.0; 3]; 3]; 6]; // [row Voigt][a][b]
        for (row, p) in partial.iter_mut().enumerate() {
            let (i, k) = crate::voigt::TENSOR_PAIR[row];
            for a_idx in 0..3 {
                for b_idx in 0..3 {
                    let delta_ik = if i == a_idx && k == b_idx { 1.0 } else { 0.0 };
                    let delta_ij = if i == k { 1.0 } else { 0.0 };
                    let delta_ab = if a_idx == b_idx { 1.0 } else { 0.0 };
                    let dev = c[i][k] - if i == k { i1 / 3.0 } else { 0.0 };
                    let da = da_scale * inv[a_idx][b_idx];
                    let dv = dv_scale * inv[a_idx][b_idx];
                    p[a_idx][b_idx] = a * (delta_ik - delta_ij * delta_ab / 3.0)
                        + da * dev
                        + if i == k { dv } else { 0.0 };
                }
            }
        }

        // Chain rule C(E): C_aa changes by 2 dE_aa, while the two symmetric
        // shear entries C_ab and C_ba both change by dgamma_ab.
        let mut d = [[0.0; 6]; 6];
        for (row, drow) in d.iter_mut().enumerate() {
            for (col, value) in drow.iter_mut().enumerate() {
                let (m, n) = crate::voigt::TENSOR_PAIR[col];
                *value = if m == n {
                    2.0 * partial[row][m][n]
                } else {
                    partial[row][m][n] + partial[row][n][m]
                };
            }
        }

        (sigma, d, state.clone())
    }

    fn is_finite_strain(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::voigt::isotropic_d6;

    #[test]
    fn small_strain_limit_is_linear_elastic() {
        let nh = NeoHookean::from_mu_kappa(80_000.0, 200_000.0).unwrap();
        let lambda = nh.kappa() - 2.0 * nh.mu() / 3.0;
        let linear = isotropic_d6(lambda, nh.mu());
        let strain = [1e-7, -3e-8, 2e-8, 1e-7, -2e-8, 3e-8];
        let (sigma, tangent, _) = nh.stress(&strain, &State::default());
        let scale = linear
            .iter()
            .flatten()
            .fold(0.0_f64, |acc, v| acc.max(v.abs()));
        for i in 0..6 {
            let expected: f64 = (0..6).map(|j| linear[i][j] * strain[j]).sum();
            assert!((sigma[i] - expected).abs() < 1e-8 * expected.abs().max(1.0));
            for j in 0..6 {
                assert!(
                    (tangent[i][j] - linear[i][j]).abs() < 1e-6 * scale,
                    "D[{i}][{j}]: {} vs {}",
                    tangent[i][j],
                    linear[i][j]
                );
            }
        }
    }
}
