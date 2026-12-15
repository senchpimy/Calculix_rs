//! Damage-initiation criteria and element-failure state of
//! `../src/calcdamage.f`.
//!
//! CalculiX stores `*DAMAGE INITIATION` as a "mechanical user material"
//! (`../src/damageinitiations.f`) and accumulates damage from the equivalent
//! plastic strain increment `d epsilon_peq`:
//!
//! ```text
//! dam += d epsilon_peq / epsilon_f ,
//! ```
//!
//! with the failure strain `epsilon_f` of the selected criterion.
//!
//! * **Rice-Tracey** (`CRITERION=RICE TRACEY`, constants `eps0`, `limit`):
//!
//!   ```text
//!   epsilon_f = 1.65 eps0 exp(-3 eta / 2) ,   eta = p / q .
//!   ```
//!
//! * **Johnson-Cook** (`CRITERION=JOHNSON COOK`, constants
//!   `d1..d5, T_melt, T_transition, epsdot_0, limit`):
//!
//!   ```text
//!   epsilon_f = (d1 + d2 exp(-d3 eta))
//!               (1 + d4 ln(epsdot_peq/epsdot_0))
//!               (1 + d5 That)
//!   ```
//!
//!   with the logarithmic branch for `epsdot_peq > epsdot_0` and the linear
//!   continuation `1 + d4 (epsdot/epsdot_0 - 1)` otherwise, exactly as
//!   `calcdamage.f` lines 516-533.  `That = 0` below `T_transition`, `1` above
//!   `T_melt`, and the normalized temperature in between.
//!
//! # Failure / evolution
//!
//! This CalculiX tree has **no** `*DAMAGE EVOLUTION` reader
//! (`grep -rn 'DAMAGE EVOLUTION' ../src` is empty).  The only "evolution" in
//! `calcdamage.f` is abrupt element removal: when `dam > xlimit` the element is
//! deactivated (`ipkon = -ipkon - 2`).  [`DamageState`] carries that flag and
//! [`DamageInitiation::stiffness_scale`] returns the element scale a driver
//! must apply (`1` alive, `0` removed); no stress-softening law is invented
//! here because the original has none.

use crate::voigt::von_mises;
use crate::{AdvancedError, Stress6};

/// Damage-initiation criterion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DamageInitiation {
    /// Rice-Tracey (`calcdamage.f` lines 86-91, 508).
    RiceTracey {
        /// Reference plastic strain `eps0`.
        eps0: f64,
        /// Damage limit `xlimit`.
        limit: f64,
    },
    /// Johnson-Cook (`calcdamage.f` lines 92-104, 524-533).
    JohnsonCook {
        /// Constants `d1..d5`.
        d: [f64; 5],
        /// Melt temperature.
        t_melt: f64,
        /// Transition temperature.
        t_transition: f64,
        /// Reference plastic strain rate.
        epsdot0: f64,
        /// Damage limit.
        limit: f64,
    },
}

/// Accumulated damage at one material point (`calcdamage.f`'s `dam(jj,i)`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DamageState {
    /// Accumulated damage `omega_D` (`dam` in the Fortran).
    pub damage: f64,
    /// `true` once `damage > limit`; the Fortran removes the element
    /// (`ipkon = -ipkon - 2`).
    pub failed: bool,
}

impl DamageState {
    /// Virgin state (`damage = 0`, not failed).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// `true` when the accumulated damage exceeded the criterion limit.
    #[must_use]
    pub fn is_failed(&self) -> bool {
        self.failed
    }

    /// Reset to the virgin state.
    pub fn reset(&mut self) {
        *self = Self::default();
    }
}

impl DamageInitiation {
    /// Build from the parsed `*DAMAGE INITIATION` block.
    ///
    /// # Errors
    /// [`AdvancedError::MissingData`] for missing constants;
    /// [`AdvancedError::InvalidParameter`] for a non-positive Johnson-Cook
    /// reference strain rate or `T_melt <= T_transition`
    /// (`../src/damageinitiations.f` lines 127-137).
    pub fn from_model(model: &ccx_model::DamageInitiation) -> Result<Self, AdvancedError> {
        use ccx_model::DamageCriterion;
        match model.criterion {
            DamageCriterion::RiceTracey => {
                let eps0 = *model.constants.first().ok_or(AdvancedError::MissingData {
                    what: "*DAMAGE INITIATION,CRITERION=RICE TRACEY eps0",
                })?;
                if !eps0.is_finite() || eps0 <= 0.0 {
                    return Err(AdvancedError::InvalidParameter {
                        name: "eps0",
                        value: eps0,
                        reason: "the Rice-Tracey reference strain must be positive",
                    });
                }
                Ok(Self::RiceTracey {
                    eps0,
                    limit: model.limit,
                })
            }
            DamageCriterion::JohnsonCook => {
                if model.constants.len() < 8 {
                    return Err(AdvancedError::MissingData {
                        what: "*DAMAGE INITIATION,CRITERION=JOHNSON COOK d1..d5, T_melt, \
                              T_transition, epsdot_0",
                    });
                }
                let d = [
                    model.constants[0],
                    model.constants[1],
                    model.constants[2],
                    model.constants[3],
                    model.constants[4],
                ];
                let t_melt = model.constants[5];
                let t_transition = model.constants[6];
                let epsdot0 = model.constants[7];
                if !epsdot0.is_finite() || epsdot0 <= 0.0 {
                    return Err(AdvancedError::InvalidParameter {
                        name: "epsdot0",
                        value: epsdot0,
                        reason: "the Johnson-Cook damage reference rate must be positive",
                    });
                }
                if !t_melt.is_finite() || !t_transition.is_finite() || t_melt <= t_transition {
                    return Err(AdvancedError::InvalidParameter {
                        name: "t_melt",
                        value: t_melt,
                        reason: "the melt temperature must exceed the transition temperature",
                    });
                }
                Ok(Self::JohnsonCook {
                    d,
                    t_melt,
                    t_transition,
                    epsdot0,
                    limit: model.limit,
                })
            }
        }
    }

    /// Build from a parsed material, or `None` when the card is absent.
    ///
    /// A material without `*DAMAGE INITIATION` is valid (no damage model), so
    /// this returns `Ok(None)` rather than an error.
    ///
    /// # Errors
    /// Propagates [`DamageInitiation::from_model`].
    pub fn from_material(material: &ccx_model::Material) -> Result<Option<Self>, AdvancedError> {
        material
            .damage_initiation
            .as_ref()
            .map(Self::from_model)
            .transpose()
    }

    /// Failure strain for a given triaxiality `eta = p/q`, equivalent plastic
    /// strain rate and temperature.
    #[must_use]
    pub fn failure_strain(&self, triaxiality: f64, plastic_rate: f64, temperature: f64) -> f64 {
        match *self {
            Self::RiceTracey { eps0, .. } => 1.65 * eps0 * (-1.5 * triaxiality).exp(),
            Self::JohnsonCook {
                d,
                t_melt,
                t_transition,
                epsdot0,
                ..
            } => {
                let theta = if temperature < t_transition {
                    0.0
                } else if temperature > t_melt {
                    1.0
                } else {
                    (temperature - t_transition) / (t_melt - t_transition)
                };
                let rate = if plastic_rate > epsdot0 {
                    let ratio = plastic_rate / epsdot0;
                    1.0 + d[3] * ratio.ln()
                } else {
                    1.0 + d[3] * (plastic_rate / epsdot0 - 1.0)
                };
                (d[0] + d[1] * (-d[2] * triaxiality).exp()) * rate * (1.0 + d[4] * theta)
            }
        }
    }

    /// Damage limit.
    #[must_use]
    pub fn limit(&self) -> f64 {
        match *self {
            Self::RiceTracey { limit, .. } | Self::JohnsonCook { limit, .. } => limit,
        }
    }

    /// Triaxiality `eta = p/q` of a stress state (`calcdamage.f` lines
    /// 394-413).
    ///
    /// The deviatoric stress and `q` use the same `sqrt(3/2 s:s)` von Mises
    /// convention as [`crate::voigt::von_mises`].  A vanishing `q` returns
    /// `0` instead of the Fortran's division by zero.
    #[must_use]
    pub fn triaxiality(stress: &Stress6) -> f64 {
        let q = von_mises(stress);
        if q <= f64::MIN_POSITIVE {
            return 0.0;
        }
        let p = (stress[0] + stress[1] + stress[2]) / 3.0;
        p / q
    }

    /// Accumulate `d epsilon_peq` into `damage`.
    ///
    /// Returns `true` when the damage exceeds the limit.  A non-positive
    /// failure strain is treated as immediate failure for a positive plastic
    /// increment (the Fortran would divide by zero/negative).
    pub fn accumulate(
        &self,
        damage: &mut f64,
        d_eq_plastic: f64,
        triaxiality: f64,
        plastic_rate: f64,
        temperature: f64,
    ) -> bool {
        if !d_eq_plastic.is_finite() || d_eq_plastic <= 0.0 {
            return *damage > self.limit();
        }
        let failure = self.failure_strain(triaxiality, plastic_rate, temperature);
        if !failure.is_finite() || failure <= 0.0 {
            *damage = f64::INFINITY;
        } else {
            *damage += d_eq_plastic / failure;
        }
        *damage > self.limit()
    }

    /// Accumulate one increment from a stress state and the equivalent plastic
    /// strain increment (`calcdamage.f` lines 498-544).
    ///
    /// The plastic strain rate is `d_eq_plastic / dt` (zero when `dt <= 0`,
    /// matching the Fortran's use of the increment time).  The returned value
    /// is also stored in [`DamageState::failed`].
    pub fn update(
        &self,
        state: &mut DamageState,
        stress: &Stress6,
        d_eq_plastic: f64,
        dt: f64,
        temperature: f64,
    ) -> bool {
        let rate = if dt > 0.0 { d_eq_plastic / dt } else { 0.0 };
        let triaxiality = Self::triaxiality(stress);
        let failed = self.accumulate(
            &mut state.damage,
            d_eq_plastic,
            triaxiality,
            rate,
            temperature,
        );
        state.failed = failed;
        failed
    }

    /// Element scale a driver must apply after damage (`calcdamage.f` element
    /// removal).
    ///
    /// `1.0` while the point is alive and `0.0` once it failed; this is the
    /// abrupt `ipkon = -ipkon - 2` deactivation, not a stress-softening law.
    #[must_use]
    pub fn stiffness_scale(&self, state: &DamageState) -> f64 {
        if state.failed || state.damage > self.limit() {
            0.0
        } else {
            1.0
        }
    }
}

/// Material-side damage model: initiation criterion plus the element-deletion
/// state.
///
/// `../src/calcdamage.f` has no stress-softening law: `*DAMAGE EVOLUTION` is
/// not read by this CalculiX tree (`grep -rn 'DAMAGE EVOLUTION' ../src` is
/// empty).  This wrapper therefore rejects a parsed `*DAMAGE EVOLUTION` with a
/// precise error instead of silently ignoring it, and exposes the only
/// evolution the source implements (the abrupt removal reproduced by
/// [`DamageInitiation::stiffness_scale`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DamageModel {
    /// Initiation criterion.
    pub initiation: DamageInitiation,
}

impl DamageModel {
    /// Build from a parsed material.
    ///
    /// Returns `Ok(None)` when the material has no `*DAMAGE INITIATION`.
    ///
    /// # Errors
    /// [`AdvancedError::UnsupportedModel`] when `*DAMAGE EVOLUTION` is present
    /// (it has no reader in the original tree), and the
    /// [`DamageInitiation::from_material`] errors.
    pub fn from_material(material: &ccx_model::Material) -> Result<Option<Self>, AdvancedError> {
        if let Some(evolution) = &material.damage_evolution {
            return Err(AdvancedError::UnsupportedModel {
                name: format!(
                    "material '{}' uses *DAMAGE EVOLUTION (TYPE={:?}); this CalculiX tree has no reader \
                     for it and calcdamage.f only removes the element, so its softening law is not defined",
                    material.name, evolution.kind
                ),
            });
        }
        Ok(DamageInitiation::from_material(material)?.map(|initiation| Self { initiation }))
    }

    /// Accumulate one increment (see [`DamageInitiation::update`]).
    pub fn update(
        &self,
        state: &mut DamageState,
        stress: &Stress6,
        d_eq_plastic: f64,
        dt: f64,
        temperature: f64,
    ) -> bool {
        self.initiation
            .update(state, stress, d_eq_plastic, dt, temperature)
    }

    /// Damage limit of the criterion.
    #[must_use]
    pub fn limit(&self) -> f64 {
        self.initiation.limit()
    }

    /// `true` once the point has failed.
    #[must_use]
    pub fn is_failed(&self, state: &DamageState) -> bool {
        state.is_failed()
    }

    /// Element scale (`1` alive, `0` removed) of [`DamageInitiation`].
    #[must_use]
    pub fn stiffness_scale(&self, state: &DamageState) -> f64 {
        self.initiation.stiffness_scale(state)
    }
}
