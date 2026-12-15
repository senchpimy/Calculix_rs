//! Simplified concrete damaged plasticity.
//!
//! # Why a simplification is needed
//!
//! CalculiX has **no** `concrete*.f` material routine.  The concrete examples
//! of the distribution (`concretebeam.inp`) use the "compression only"
//! smooth tension cutoff of `src/umat_compression_only.f`, and there is no
//! `*CONCRETE` keyword in `doc/CalculiX.tex`.  The present struct therefore
//! implements a documented, standard simplification of a concrete damaged
//! plasticity model; the tension/compression asymmetry constants are matched
//! to the two uniaxial strengths of the material.
//!
//! # Model
//!
//! 1. **Effective stress** `sigma~ = C : (epsilon - epsilon_p)`.
//! 2. **Yield surface** (Drucker-Prager cone with two strength parameters):
//!
//! ```text
//! f = q~ + 3 alpha p~ - k ,
//! alpha = (f_c - f_t) / (f_c + f_t) ,
//! k     = 2 f_c f_t / (f_c + f_t) .
//! ```
//!
//!    These two relations make the uniaxial **tensile** strength exactly
//!    `f_t` (`p~ = f_t/3`, `q~ = f_t`) and the uniaxial **compressive**
//!    strength exactly `f_c` (`p~ = -f_c/3`, `q~ = f_c`).  The plastic
//!    potential uses the dilation angle `psi` with
//!    `alpha_psi = 2 sin(psi)/(3+sin(psi))`.
//! 3. **Damage**: two scalar variables driven by the equivalent plastic
//!    strain split by the sign of `p~`:
//!
//! ```text
//! kappa_t += Delta eps_peq   if p~ > 0      (tension)
//! kappa_c += Delta eps_peq   if p~ <= 0     (compression)
//! d_t = 1 - exp(-kappa_t / kappa_t0) ,
//! d_c = 1 - exp(-kappa_c / kappa_c0) ,
//! D = 1 - (1 - d_t)(1 - d_c) ,
//! sigma = (1 - D) sigma~ .
//! ```
//!
//! # Simplifications with respect to a full Lee-Fenves model
//!
//! * One Drucker-Prager surface instead of separate Lubliner yield,
//!   tension/compression hardening laws and a compression cap.
//! * No stiffness-recovery factor: damage is a single scalar `D`.
//! * Damage is driven by the equivalent plastic strain (not by separate
//!   tensile/compressive plastic strains); the split uses the sign of the mean
//!   effective stress.
//! * Perfectly plastic effective stress; softening comes exclusively from
//!   `D`.  The softening strains `kappa_t0`, `kappa_c0` replace fracture-energy
//!   regularisation, which would need an element length.
//!
//! The algorithmic tangent is obtained by central differences of the complete
//! update (damage included), so it is the exact tangent of the implemented
//! algorithm.
//!
//! # State
//!
//! `plastic_strain`, `eq_plastic`, `damage`, and
//! `internal = [kappa_t, kappa_c, d_t, d_c]`.
//!
//! # Failure
//!
//! [`AdvancedMaterial::is_failed`] becomes true when `D >= 0.99`.

use crate::cone::{ConeParams, cone_return, trial_elastic_strain};
use crate::voigt::{d6_iso, mat_vec, von_mises};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, internal_get, internal_set,
    numerical_tangent, validate_angle, validate_isotropic,
};

/// Damage at which the material point is reported as failed.
pub const CONCRETE_FAILURE_DAMAGE: f64 = 0.99;

/// Smallest admissible `1 - D` during integration.
const MIN_STIFFNESS: f64 = 1.0e-9;

/// Result of one concrete increment.
struct ConcreteStep {
    stress: Stress6,
    plastic_increment: Strain6,
    eq_increment: f64,
    damage: f64,
    kappa_t: f64,
    kappa_c: f64,
    d_t: f64,
    d_c: f64,
    plastic: bool,
}

/// Simplified concrete damaged plasticity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConcreteDamagedPlasticity {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
    /// Uniaxial compressive strength `f_c > 0`.
    pub compressive_strength: f64,
    /// Uniaxial tensile strength `f_t > 0`.
    pub tensile_strength: f64,
    /// Dilation angle `psi` in degrees, `0 <= psi < 90`.
    pub dilation_angle: f64,
    /// Equivalent plastic strain at which tensile damage is `1 - 1/e`.
    pub tensile_damage_strain: f64,
    /// Equivalent plastic strain at which compressive damage is `1 - 1/e`.
    pub compressive_damage_strain: f64,
}

impl ConcreteDamagedPlasticity {
    /// Validate and create a concrete damaged plasticity material.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] when `E`, `nu`, the strengths, the
    /// dilation angle or the softening strains are out of range, or when
    /// `f_t >= f_c`.
    pub fn new(
        young: f64,
        poisson: f64,
        compressive_strength: f64,
        tensile_strength: f64,
        dilation_angle: f64,
        tensile_damage_strain: f64,
        compressive_damage_strain: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !compressive_strength.is_finite() || compressive_strength <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "compressive_strength",
                value: compressive_strength,
                reason: "must be finite and strictly positive",
            });
        }
        if !tensile_strength.is_finite() || tensile_strength <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "tensile_strength",
                value: tensile_strength,
                reason: "must be finite and strictly positive",
            });
        }
        if tensile_strength >= compressive_strength {
            return Err(AdvancedError::InvalidParameter {
                name: "tensile_strength",
                value: tensile_strength,
                reason: "must be smaller than the compressive strength",
            });
        }
        validate_angle("dilation_angle", dilation_angle, 0.0, 90.0)?;
        if !tensile_damage_strain.is_finite() || tensile_damage_strain <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "tensile_damage_strain",
                value: tensile_damage_strain,
                reason: "must be finite and strictly positive",
            });
        }
        if !compressive_damage_strain.is_finite() || compressive_damage_strain <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "compressive_damage_strain",
                value: compressive_damage_strain,
                reason: "must be finite and strictly positive",
            });
        }
        Ok(Self {
            young,
            poisson,
            compressive_strength,
            tensile_strength,
            dilation_angle,
            tensile_damage_strain,
            compressive_damage_strain,
        })
    }

    /// Cone parameters `(alpha, alpha_psi, k)`.
    #[must_use]
    pub fn params(&self) -> (f64, f64, f64) {
        let fc = self.compressive_strength;
        let ft = self.tensile_strength;
        let alpha = (fc - ft) / (fc + ft);
        let k = 2.0 * fc * ft / (fc + ft);
        let psi = self.dilation_angle.to_radians();
        let alpha_psi = 2.0 * psi.sin() / (3.0 + psi.sin());
        (alpha, alpha_psi, k)
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Yield function `q + 3 alpha p - k` (positive outside).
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

    fn integrate(&self, strain: &Strain6, state: &MaterialState) -> Option<ConcreteStep> {
        let d = self.d_matrix();
        let damage_old = state.damage.clamp(0.0, 1.0);
        let kappa_t = internal_get(state, 0).max(0.0);
        let kappa_c = internal_get(state, 1).max(0.0);
        let mut d_t = internal_get(state, 2).clamp(0.0, 1.0);
        let mut d_c = internal_get(state, 3).clamp(0.0, 1.0);

        let elastic = trial_elastic_strain(strain, &state.plastic_strain);
        match cone_return(self.young, self.poisson, &elastic, &self.params_struct()) {
            Ok(Some(step)) => {
                if !step.eq_increment.is_finite() {
                    return None;
                }
                let kappa_t_new = if step.p > 0.0 {
                    kappa_t + step.eq_increment
                } else {
                    kappa_t
                };
                let kappa_c_new = if step.p > 0.0 {
                    kappa_c
                } else {
                    kappa_c + step.eq_increment
                };
                // Exponential softening, recomputed from the accumulated
                // equivalent plastic strains (the model definition).
                d_t = 1.0 - (-kappa_t_new / self.tensile_damage_strain).exp();
                d_c = 1.0 - (-kappa_c_new / self.compressive_damage_strain).exp();
                d_t = d_t.clamp(0.0, 1.0 - MIN_STIFFNESS);
                d_c = d_c.clamp(0.0, 1.0 - MIN_STIFFNESS);
                let damage = (1.0 - (1.0 - d_t) * (1.0 - d_c)).clamp(0.0, 1.0 - MIN_STIFFNESS);
                let mut stress = [0.0; 6];
                for (value, effective) in stress.iter_mut().zip(step.stress.iter()) {
                    *value = (1.0 - damage) * effective;
                }
                Some(ConcreteStep {
                    stress,
                    plastic_increment: step.plastic_increment,
                    eq_increment: step.eq_increment,
                    damage,
                    kappa_t: kappa_t_new,
                    kappa_c: kappa_c_new,
                    d_t,
                    d_c,
                    plastic: true,
                })
            }
            Ok(None) => {
                let effective = mat_vec(&d, &elastic);
                let mut stress = [0.0; 6];
                for (value, e) in stress.iter_mut().zip(effective.iter()) {
                    *value = (1.0 - damage_old) * e;
                }
                Some(ConcreteStep {
                    stress,
                    plastic_increment: [0.0; 6],
                    eq_increment: 0.0,
                    damage: damage_old,
                    kappa_t,
                    kappa_c,
                    d_t,
                    d_c,
                    plastic: false,
                })
            }
            Err(()) => None,
        }
    }

    fn stress_only(&self, strain: &Strain6, state: &MaterialState) -> Stress6 {
        match self.integrate(strain, state) {
            Some(step) => step.stress,
            None => {
                let elastic = trial_elastic_strain(strain, &state.plastic_strain);
                let effective = mat_vec(&self.d_matrix(), &elastic);
                let mut stress = [0.0; 6];
                for (value, e) in stress.iter_mut().zip(effective.iter()) {
                    *value = (1.0 - state.damage.clamp(0.0, 1.0)) * e;
                }
                stress
            }
        }
    }
}

impl AdvancedMaterial for ConcreteDamagedPlasticity {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let d = self.d_matrix();
        if strain.iter().any(|v| !v.is_finite())
            || state.plastic_strain.iter().any(|v| !v.is_finite())
            || !state.damage.is_finite()
        {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let Some(step) = self.integrate(strain, state) else {
            let elastic = trial_elastic_strain(strain, &state.plastic_strain);
            let effective = mat_vec(&d, &elastic);
            let mut stress = [0.0; 6];
            for (value, e) in stress.iter_mut().zip(effective.iter()) {
                *value = (1.0 - state.damage.clamp(0.0, 1.0)) * e;
            }
            return (stress, d, false);
        };

        let tangent = if step.plastic {
            numerical_tangent(|s, st| self.stress_only(s, st), strain, state)
        } else {
            let mut tangent = d;
            let scale = 1.0 - state.damage.clamp(0.0, 1.0);
            for row in &mut tangent {
                for value in row.iter_mut() {
                    *value *= scale;
                }
            }
            tangent
        };

        for (target, increment) in state
            .plastic_strain
            .iter_mut()
            .zip(step.plastic_increment.iter())
        {
            *target += increment;
        }
        state.eq_plastic += step.eq_increment;
        state.damage = step.damage;
        internal_set(state, 0, step.kappa_t);
        internal_set(state, 1, step.kappa_c);
        internal_set(state, 2, step.d_t);
        internal_set(state, 3, step.d_c);
        (step.stress, tangent, true)
    }

    fn is_failed(&self, state: &MaterialState) -> bool {
        state.damage >= CONCRETE_FAILURE_DAMAGE
    }

    fn name(&self) -> &'static str {
        "ConcreteDamagedPlasticity"
    }
}
