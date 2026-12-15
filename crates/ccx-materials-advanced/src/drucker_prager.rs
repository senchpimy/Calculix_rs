//! Drucker-Prager perfect plasticity with a non-associated flow rule.
//!
//! # Model
//!
//! With tension positive, `p = tr(sigma)/3` and `q` the von Mises stress:
//!
//! ```text
//! f = q + 3 alpha p - k ,        g = q + 3 alpha_psi p
//! ```
//!
//! The parameters are matched to the Mohr-Coulomb cone at **triaxial
//! compression** (`doc/CalculiX.tex` §"Mohr-Coulomb plasticity"):
//!
//! ```text
//! alpha = 2 sin(phi) / (3 + sin(phi))
//! k     = 6 c cos(phi) / (3 + sin(phi))
//! ```
//!
//! This reproduces `k_MC sigma_1 - sigma_3 - 2 c sqrt(k_MC) = 0` on the
//! triaxial-compression meridian (`src/mohrcoulomb.f`, `src/mohrcoulombs.f`).
//! `alpha_psi` uses the same expression with the dilation angle `psi`, so
//! `psi > 0` produces plastic volume increase (dilation) and `psi < 0`
//! compaction.
//!
//! Plasticity is **perfectly plastic**: the API of this wave has no hardening
//! table, so `c` (and therefore `k`) is constant.  This is a documented
//! simplification with respect to the `*MOHR COULOMB HARDENING` curve of
//! CalculiX; the yield and flow surfaces themselves are unchanged.
//!
//! # Integration
//!
//! The exact implicit return to the cone is used (see [`crate::cone`]) with an
//! analytic consistent tangent.  The apex is handled by a volumetric
//! projection (the flow direction is not unique there).
//!
//! # State
//!
//! `plastic_strain`, `eq_plastic`; `creep_strain`, `damage` and `internal`
//! are untouched.

use crate::cone::{ConeParams, cone_return, trial_elastic_strain};
use crate::voigt::{d6_iso, mat_vec, von_mises};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, numerical_tangent,
    validate_angle, validate_isotropic,
};

/// Drucker-Prager perfectly plastic material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DruckerPrager {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
    /// Cohesion `c >= 0`.
    pub cohesion: f64,
    /// Friction angle `phi` in degrees, `0 <= phi < 90`.
    pub friction_angle: f64,
    /// Dilation angle `psi` in degrees, `-90 < psi < 90`.
    pub dilation_angle: f64,
}

impl DruckerPrager {
    /// Validate and create a Drucker-Prager material.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for `E`, `nu`, `c`, `phi` or `psi`
    /// outside their admissible ranges.
    pub fn new(
        young: f64,
        poisson: f64,
        cohesion: f64,
        friction_angle: f64,
        dilation_angle: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !cohesion.is_finite() || cohesion < 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "cohesion",
                value: cohesion,
                reason: "must be finite and non-negative",
            });
        }
        validate_angle("friction_angle", friction_angle, 0.0, 90.0)?;
        validate_angle("dilation_angle", dilation_angle, -90.0, 90.0)?;
        Ok(Self {
            young,
            poisson,
            cohesion,
            friction_angle,
            dilation_angle,
        })
    }

    /// Create a material directly from the cone invariants
    /// `f = q + 3 alpha p - k` and the dilation coefficient.
    ///
    /// # Errors
    /// Same checks as [`DruckerPrager::new`], with `k >= 0`.
    pub fn from_invariants(
        young: f64,
        poisson: f64,
        alpha: f64,
        alpha_psi: f64,
        k: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !k.is_finite() || k < 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "k",
                value: k,
                reason: "must be finite and non-negative",
            });
        }
        if !alpha.is_finite() || alpha < 0.0 || alpha >= 2.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "alpha",
                value: alpha,
                reason: "must be finite and satisfy 0 <= alpha < 2",
            });
        }
        if !alpha_psi.is_finite() || alpha_psi.abs() >= 2.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "alpha_psi",
                value: alpha_psi,
                reason: "must be finite and satisfy |alpha_psi| < 2",
            });
        }
        // Recover equivalent angles so that the public fields stay meaningful.
        let friction_angle = (3.0 * alpha / (2.0 - alpha)).asin().to_degrees();
        let dilation_angle = (3.0 * alpha_psi / (2.0 - alpha_psi)).asin().to_degrees();
        let phi = friction_angle.to_radians();
        let cohesion = if phi.cos().abs() > 1.0e-12 {
            k * (3.0 + phi.sin()) / (6.0 * phi.cos())
        } else {
            0.0
        };
        Ok(Self {
            young,
            poisson,
            cohesion,
            friction_angle,
            dilation_angle,
        })
    }

    /// Cone parameters actually used by the return mapping.
    #[must_use]
    pub fn params(&self) -> (f64, f64, f64) {
        let phi = self.friction_angle.to_radians();
        let psi = self.dilation_angle.to_radians();
        let alpha = 2.0 * phi.sin() / (3.0 + phi.sin());
        let k = 6.0 * self.cohesion * phi.cos() / (3.0 + phi.sin());
        let alpha_psi = 2.0 * psi.sin() / (3.0 + psi.sin());
        (alpha, alpha_psi, k)
    }

    /// Mohr-Coulomb friction coefficient `k_MC = (1+sin phi)/(1-sin phi)`.
    #[must_use]
    pub fn mohr_coulomb_k(&self) -> f64 {
        let phi = self.friction_angle.to_radians();
        (1.0 + phi.sin()) / (1.0 - phi.sin())
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Yield function `f = q + 3 alpha p - k` (positive outside).
    #[must_use]
    pub fn yield_function(&self, stress: &Stress6) -> f64 {
        let (alpha, _, k) = self.params();
        let p = (stress[0] + stress[1] + stress[2]) / 3.0;
        von_mises(stress) + 3.0 * alpha * p - k
    }

    fn params_struct(&self) -> ConeParams {
        let (alpha, alpha_psi, k) = self.params();
        ConeParams {
            alpha,
            alpha_psi,
            k,
        }
    }

    fn stress_only(&self, strain: &Strain6, state: &MaterialState) -> Stress6 {
        let d = self.d_matrix();
        let elastic = trial_elastic_strain(strain, &state.plastic_strain);
        match cone_return(self.young, self.poisson, &elastic, &self.params_struct()) {
            Ok(Some(step)) => step.stress,
            Ok(None) => mat_vec(&d, &elastic),
            Err(()) => mat_vec(&d, &elastic),
        }
    }
}

impl AdvancedMaterial for DruckerPrager {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let d = self.d_matrix();
        if strain.iter().any(|v| !v.is_finite())
            || state.plastic_strain.iter().any(|v| !v.is_finite())
        {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let elastic = trial_elastic_strain(strain, &state.plastic_strain);
        let sigma_elastic = mat_vec(&d, &elastic);
        let params = self.params_struct();
        match cone_return(self.young, self.poisson, &elastic, &params) {
            Ok(Some(step)) => {
                let tangent = match step.tangent {
                    Some(tangent) => tangent,
                    None => {
                        // Apex: the flow direction is not unique, fall back to
                        // the central-difference algorithmic tangent.
                        numerical_tangent(|s, st| self.stress_only(s, st), strain, state)
                    }
                };
                for (target, increment) in state
                    .plastic_strain
                    .iter_mut()
                    .zip(step.plastic_increment.iter())
                {
                    *target += increment;
                }
                state.eq_plastic += step.eq_increment;
                (step.stress, tangent, true)
            }
            Ok(None) => (sigma_elastic, d, true),
            Err(()) => (sigma_elastic, d, false),
        }
    }

    fn name(&self) -> &'static str {
        "DruckerPrager"
    }
}
