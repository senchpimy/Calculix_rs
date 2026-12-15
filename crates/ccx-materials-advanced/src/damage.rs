//! Lemaitre isotropic ductile damage coupled to J2 plasticity.
//!
//! # Model
//!
//! The model uses the strain-equivalence hypothesis of Lemaitre: the
//! *effective* stress `sigma~ = sigma/(1-D)` is the stress that drives
//! plasticity, while the nominal stress transmitted by the damaged material is
//!
//! ```text
//! sigma = (1 - D) C : epsilon_e .
//! ```
//!
//! * Yield (perfectly plastic, no hardening parameter is part of this wave's
//!   API): `f = q~ - sigma_y`, with `q~` the von Mises stress of `sigma~`.
//! * Associative J2 flow rule, `Delta epsilon_p = Delta lambda (3/2) s~/q~`.
//! * Damage driving force
//!
//! ```text
//! Y = (q~^2 / (2 E)) R_v ,
//! R_v = (2/3)(1 + nu) + 3(1 - 2 nu) (p~ / q~)^2 ,
//! ```
//!
//!   where `p~ = tr(sigma~)/3` (`R_v` is the standard triaxiality function;
//!   for `nu = 0.3` and zero triaxiality it is `0.8667`).
//! * Damage evolution
//!
//! ```text
//! dot(D) = (Y / S) dot(epsilon_peq)   for  epsilon_peq > epsilon_D ,
//! ```
//!
//!   with `S` the damage strength (`s` in the struct) and `epsilon_D` the
//!   damage threshold (`damage_threshold`).  Damage is capped at
//!   `critical_damage`.
//!
//! # Simplifications
//!
//! * No isotropic hardening: `sigma_y` is constant (the wave's API has no
//!   hardening table).
//! * The Lemaitre exponent is fixed to one: with a single parameter `s` the
//!   evolution is `(Y/S)`, not `(Y/S)^s`.  `s` is the denominator `S`
//!   (a stress-like damage strength), which is how the parameter is normally
//!   calibrated for metals.
//! * Damage is integrated with the converged plastic increment of the
//!   increment (backward-Euler in `epsilon_peq`, explicit in `Y` at the new
//!   effective stress).  The resulting algorithmic tangent is obtained by
//!   central differences, so it is consistent with the implemented algorithm,
//!   including the damage coupling.
//!
//! # Failure
//!
//! When `D` reaches `critical_damage` the stress is still `(1-D_c) sigma~`
//! (the law does not delete the material point).  A driver should stop or
//! remove the point when [`AdvancedMaterial::is_failed`] becomes true.
//!
//! # State
//!
//! `plastic_strain`, `eq_plastic`, `damage`.

use crate::voigt::{d6_iso, deviatoric, lame, mat_vec, tensor_norm};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, numerical_tangent,
    validate_isotropic,
};

/// Result of one Lemaitre increment.
struct LemaitreStep {
    stress: Stress6,
    plastic_increment: Strain6,
    eq_increment: f64,
    damage: f64,
    plastic: bool,
}

/// Lemaitre isotropic damage with J2 plasticity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LemaitreDamage {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
    /// Initial yield stress `sigma_y > 0`.
    pub yield_stress: f64,
    /// Damage strength `S > 0` (denominator of `dot(D) = Y/S dot(eps_p)`).
    pub s: f64,
    /// Equivalent plastic strain `epsilon_D >= 0` at damage initiation.
    pub damage_threshold: f64,
    /// Damage at failure, `0 < critical_damage <= 1`.
    pub critical_damage: f64,
}

impl LemaitreDamage {
    /// Validate and create a Lemaitre damage material.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] when `E`, `nu`, `sigma_y`, `S`,
    /// the threshold or the critical damage are outside their ranges.
    pub fn new(
        young: f64,
        poisson: f64,
        yield_stress: f64,
        s: f64,
        damage_threshold: f64,
        critical_damage: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !yield_stress.is_finite() || yield_stress <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "yield_stress",
                value: yield_stress,
                reason: "must be finite and strictly positive",
            });
        }
        if !s.is_finite() || s <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "s",
                value: s,
                reason: "the damage strength S must be finite and positive",
            });
        }
        if !damage_threshold.is_finite() || damage_threshold < 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "damage_threshold",
                value: damage_threshold,
                reason: "must be finite and non-negative",
            });
        }
        if !critical_damage.is_finite() || critical_damage <= 0.0 || critical_damage > 1.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "critical_damage",
                value: critical_damage,
                reason: "must lie in (0, 1]",
            });
        }
        Ok(Self {
            young,
            poisson,
            yield_stress,
            s,
            damage_threshold,
            critical_damage,
        })
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Damage driving force `Y` for an effective stress tensor.
    #[must_use]
    pub fn damage_force(&self, effective_stress: &Stress6) -> f64 {
        let q = crate::voigt::von_mises(effective_stress);
        if q <= 0.0 {
            return 0.0;
        }
        let p = (effective_stress[0] + effective_stress[1] + effective_stress[2]) / 3.0;
        let ratio = p / q;
        let r_v =
            (2.0 / 3.0) * (1.0 + self.poisson) + 3.0 * (1.0 - 2.0 * self.poisson) * ratio * ratio;
        q * q / (2.0 * self.young) * r_v
    }

    /// Integrate the increment without touching `state`.
    fn integrate(&self, strain: &Strain6, state: &MaterialState) -> Option<LemaitreStep> {
        let d = self.d_matrix();
        let damage = state.damage.clamp(0.0, 1.0);
        let mut elastic = [0.0; 6];
        for (value, (total, plastic)) in elastic
            .iter_mut()
            .zip(strain.iter().zip(state.plastic_strain.iter()))
        {
            *value = total - plastic;
        }
        let effective_trial = mat_vec(&d, &elastic);
        let s_trial = deviatoric(&effective_trial);
        let q_trial = 1.5f64.sqrt() * tensor_norm(&s_trial);
        if !q_trial.is_finite() {
            return None;
        }
        let tolerance = 1.0e-10 * (1.0 + self.yield_stress);
        if q_trial - self.yield_stress <= tolerance {
            let mut stress = [0.0; 6];
            for (value, effective) in stress.iter_mut().zip(effective_trial.iter()) {
                *value = (1.0 - damage) * effective;
            }
            return Some(LemaitreStep {
                stress,
                plastic_increment: [0.0; 6],
                eq_increment: 0.0,
                damage,
                plastic: false,
            });
        }

        let (_, mu) = lame(self.young, self.poisson);
        if !mu.is_finite() || mu <= 0.0 {
            return None;
        }
        let delta_lambda = (q_trial - self.yield_stress) / (3.0 * mu);
        if !delta_lambda.is_finite() || delta_lambda <= 0.0 {
            return None;
        }
        let mut n = [0.0; 6];
        for (ni, si) in n.iter_mut().zip(s_trial.iter()) {
            *ni = si / q_trial;
        }
        // Effective stress after the radial return: q~ = sigma_y.
        let mut effective = [0.0; 6];
        for (value, (trial, ni)) in effective
            .iter_mut()
            .zip(effective_trial.iter().zip(n.iter()))
        {
            *value = trial - 3.0 * mu * delta_lambda * ni;
        }

        // Damage increment beyond the threshold.
        let eq_old = state.eq_plastic.max(0.0);
        let eq_new = eq_old + delta_lambda;
        let start = self.damage_threshold.max(eq_old);
        let fraction = if eq_new > start {
            (eq_new - start) / delta_lambda
        } else {
            0.0
        }
        .clamp(0.0, 1.0);
        let y = self.damage_force(&effective);
        let mut damage_new = damage + (y / self.s) * delta_lambda * fraction;
        if !damage_new.is_finite() {
            return None;
        }
        damage_new = damage_new.clamp(0.0, self.critical_damage);

        let mut stress = [0.0; 6];
        for (value, effective) in stress.iter_mut().zip(effective.iter()) {
            *value = (1.0 - damage_new) * effective;
        }
        let mut plastic_increment = [0.0; 6];
        for (i, value) in plastic_increment.iter_mut().enumerate() {
            *value = if i < 3 {
                1.5 * delta_lambda * n[i]
            } else {
                3.0 * delta_lambda * n[i]
            };
        }
        Some(LemaitreStep {
            stress,
            plastic_increment,
            eq_increment: delta_lambda,
            damage: damage_new,
            plastic: true,
        })
    }

    fn stress_only(&self, strain: &Strain6, state: &MaterialState) -> Stress6 {
        match self.integrate(strain, state) {
            Some(step) => step.stress,
            None => {
                let d = self.d_matrix();
                let mut elastic = [0.0; 6];
                for (value, (total, plastic)) in elastic
                    .iter_mut()
                    .zip(strain.iter().zip(state.plastic_strain.iter()))
                {
                    *value = total - plastic;
                }
                let effective = mat_vec(&d, &elastic);
                let mut stress = [0.0; 6];
                for (value, e) in stress.iter_mut().zip(effective.iter()) {
                    *value = (1.0 - state.damage.clamp(0.0, 1.0)) * e;
                }
                stress
            }
        }
    }
}

impl AdvancedMaterial for LemaitreDamage {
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
            let mut elastic = [0.0; 6];
            for (value, (total, plastic)) in elastic
                .iter_mut()
                .zip(strain.iter().zip(state.plastic_strain.iter()))
            {
                *value = total - plastic;
            }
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
        (step.stress, tangent, true)
    }

    fn is_failed(&self, state: &MaterialState) -> bool {
        state.damage >= self.critical_damage * (1.0 - 1.0e-12)
    }

    fn name(&self) -> &'static str {
        "LemaitreDamage"
    }
}
