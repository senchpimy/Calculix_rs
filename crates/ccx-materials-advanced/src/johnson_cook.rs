//! Johnson-Cook viscoplastic flow stress with thermal softening.
//!
//! Source: `../src/umat_johnson_cook.f` (called from
//! `../src/umat_abaqusnl_total.f` when the material name starts with
//! `JOHNSONCOOK`).  The flow stress is
//!
//! ```text
//! sigma_y = (A + B epsilon_p^n) (1 + C ln(epsdot_p/epsdot_0)) Theta(T)
//! ```
//!
//! with the thermal factor of the Fortran:
//!
//! ```text
//! Theta = 1                                  for T <= T_transition
//! Theta = 1 - ((T-T_transition)/(T_melt-T_transition))^m   for T < T_melt
//! Theta = 0                                  for T >= T_melt
//! ```
//!
//! The small-strain radial return and the consistent tangent reproduce
//! `umat_johnson_cook.f` lines 76-246:
//!
//! * the plastic multiplier solves `q_trial - 3 mu dep - sigma_y(ep+dep) = 0`
//!   with a safeguarded Newton iteration (the Fortran uses a fixed 40-step
//!   Newton loop);
//! * the stress is `p 1 + (q_trial - 3 mu dep) s_trial/q_trial`;
//! * the tangent is the Fortran `ddsdde` with
//!   `eff_um = mu sigma_y/q_trial`, `eff_hard = 3 mu H/(3 mu + H)`.
//!
//! The Fortran's `xrate` uses a logarithmic rate dependence for
//! `epsdot_p >= epsdot_0` and its linear continuation below `epsdot_0`; both
//! branches and the `delta = 1e-4` regularization of `B epsilon_p^(n-1)` are
//! reproduced here.
//!
//! # State
//!
//! * `plastic_strain` — engineering plastic strain,
//! * `eq_plastic` — equivalent plastic strain,
//! * `internal[0]` — equivalent plastic strain rate of the last increment.
//!
//! # `*RATE DEPENDENT`
//!
//! `../src/ratedependents.f` stores `C` and the reference strain rate in
//! `elcon(7)`/`elcon(8)` and forces a single temperature (`ntmat = 1`).  The
//! parser keeps the whole data table, so [`JohnsonCook::from_material`]
//! interpolates `C` and `epsdot_0` linearly in temperature between the rows of
//! `*RATE DEPENDENT`; a single row is used for every temperature, which is the
//! original `ntmat = 1` behaviour.
//!
//! # Deviations
//!
//! The Fortran evaluates the flow stress at the point temperature passed to
//! `umat_johnson_cook`; this library keeps it in [`JohnsonCook::temperature`]
//! (set with [`JohnsonCook::at_temperature`]).  The rate table is an additive
//! extension over the original single-row reader; when it is empty the
//! constants `C`/`epsdot_0` of [`JohnsonCook::new`] are used.

use crate::voigt::{d6_iso, deviatoric, lame, mat_vec, von_mises};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, internal_get, internal_set,
    validate_isotropic,
};

/// One temperature row of `*RATE DEPENDENT,TYPE=JOHNSON COOK`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RateDependence {
    /// Temperature of the row.
    pub temperature: f64,
    /// Johnson-Cook rate coefficient `C` at this temperature.
    pub c: f64,
    /// Reference plastic strain rate `epsdot_0` at this temperature.
    pub reference_strain_rate: f64,
}

/// Johnson-Cook flow-stress model.
#[derive(Debug, Clone, PartialEq)]
pub struct JohnsonCook {
    /// Young's modulus.
    pub young: f64,
    /// Poisson's ratio.
    pub poisson: f64,
    /// Initial yield stress `A`.
    pub a: f64,
    /// Hardening coefficient `B`.
    pub b: f64,
    /// Hardening exponent `n`.
    pub n: f64,
    /// Strain-rate coefficient `C`.
    pub c: f64,
    /// Reference plastic strain rate `epsdot_0`.
    pub epsdot0: f64,
    /// Melt temperature.
    pub t_melt: f64,
    /// Transition temperature.
    pub t_transition: f64,
    /// Thermal-softening exponent `m`.
    pub m: f64,
    /// Temperature at which the flow stress is evaluated (isothermal point).
    pub temperature: f64,
    /// Temperature table of `*RATE DEPENDENT` (`C`, `epsdot_0`).
    ///
    /// Empty means that [`JohnsonCook::c`] and [`JohnsonCook::epsdot0`] are
    /// used at every temperature.
    rate_table: Vec<RateDependence>,
}

impl JohnsonCook {
    /// Create a Johnson-Cook model.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for non-positive `E`, `A`, `n`,
    /// `epsdot0`, non-finite `B,C`, or `T_melt <= T_transition` when thermal
    /// softening is active.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        young: f64,
        poisson: f64,
        a: f64,
        b: f64,
        n: f64,
        c: f64,
        epsdot0: f64,
        t_melt: f64,
        t_transition: f64,
        m: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !a.is_finite() || a <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "a",
                value: a,
                reason: "the Johnson-Cook initial yield stress must be positive",
            });
        }
        if !b.is_finite() || b < 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "b",
                value: b,
                reason: "the Johnson-Cook hardening coefficient must be non-negative",
            });
        }
        if !n.is_finite() || n <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "n",
                value: n,
                reason: "the Johnson-Cook hardening exponent must be positive",
            });
        }
        if !c.is_finite() {
            return Err(AdvancedError::InvalidParameter {
                name: "c",
                value: c,
                reason: "the Johnson-Cook rate coefficient must be finite",
            });
        }
        if !epsdot0.is_finite() || epsdot0 <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "epsdot0",
                value: epsdot0,
                reason: "the reference plastic strain rate must be positive",
            });
        }
        if !t_melt.is_finite() || !t_transition.is_finite() || !m.is_finite() {
            return Err(AdvancedError::InvalidParameter {
                name: "thermal",
                value: t_melt,
                reason: "the thermal constants must be finite",
            });
        }
        // `umat_johnson_cook.f` line 106: `t_melt <= t_transition` disables
        // thermal softening (`constant = 1`); it is not an error.
        Ok(Self {
            young,
            poisson,
            a,
            b,
            n,
            c,
            epsdot0,
            t_melt,
            t_transition,
            m,
            temperature: t_transition,
            rate_table: Vec::new(),
        })
    }

    /// Set the temperature used for thermal softening.
    #[must_use]
    pub fn at_temperature(mut self, temperature: f64) -> Self {
        self.temperature = temperature;
        self
    }

    /// Set the strain-rate constants of `*RATE DEPENDENT` (`C, epsdot_0`).
    ///
    /// Clears any temperature table installed by
    /// [`JohnsonCook::with_rate_table`] or [`JohnsonCook::from_material`].
    #[must_use]
    pub fn with_rate(mut self, c: f64, epsdot0: f64) -> Self {
        self.c = c;
        self.epsdot0 = epsdot0;
        self.rate_table.clear();
        self
    }

    /// Install the temperature-dependent `*RATE DEPENDENT` table.
    ///
    /// Rows are sorted by temperature; duplicates keep the first row of each
    /// temperature.  An empty table restores the constant `C`/`epsdot_0`.
    #[must_use]
    pub fn with_rate_table(mut self, mut table: Vec<RateDependence>) -> Self {
        table.retain(|row| row.temperature.is_finite());
        table.sort_by(|a, b| {
            a.temperature
                .partial_cmp(&b.temperature)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        table.dedup_by(|a, b| a.temperature == b.temperature);
        self.rate_table = table;
        self
    }

    /// Rate constants `(C, epsdot_0)` at `temperature`.
    ///
    /// Linear interpolation between the rows of the `*RATE DEPENDENT` table,
    /// constant extrapolation outside it.  With no table the constants of
    /// [`JohnsonCook::new`] are returned.
    #[must_use]
    pub fn rate_at(&self, temperature: f64) -> (f64, f64) {
        let table = &self.rate_table;
        if table.is_empty() {
            return (self.c, self.epsdot0);
        }
        let t = if temperature.is_finite() {
            temperature
        } else {
            table[0].temperature
        };
        if t <= table[0].temperature {
            return (table[0].c, table[0].reference_strain_rate);
        }
        let last = table[table.len() - 1];
        if t >= last.temperature {
            return (last.c, last.reference_strain_rate);
        }
        for pair in table.windows(2) {
            let (lo, hi) = (pair[0], pair[1]);
            if t <= hi.temperature {
                let span = hi.temperature - lo.temperature;
                if span <= 0.0 {
                    return (hi.c, hi.reference_strain_rate);
                }
                let weight = (t - lo.temperature) / span;
                return (
                    lo.c + weight * (hi.c - lo.c),
                    lo.reference_strain_rate
                        + weight * (hi.reference_strain_rate - lo.reference_strain_rate),
                );
            }
        }
        (last.c, last.reference_strain_rate)
    }

    /// The installed `*RATE DEPENDENT` temperature table.
    #[must_use]
    pub fn rate_table(&self) -> &[RateDependence] {
        &self.rate_table
    }

    /// Build from a parsed `ccx_model::Material`.
    ///
    /// Reads `*ELASTIC` (isotropic), the `*PLASTIC,HARDENING=JOHNSON COOK`
    /// constants `A, B, n, m[, T_melt, T_transition]` (`../src/plastics.f`) and
    /// the `*RATE DEPENDENT,TYPE=JOHNSON COOK` table `C, epsdot_0[, T]`
    /// (`../src/ratedependents.f`).
    ///
    /// # Errors
    /// [`AdvancedError::MissingData`] when `*ELASTIC` or the
    /// `*PLASTIC,HARDENING=JOHNSON COOK` constants are missing;
    /// [`AdvancedError::UnsupportedModel`] for non-isotropic elasticity or a
    /// `*USER MATERIAL`; [`AdvancedError::InvalidParameter`] for a non-positive
    /// reference strain rate in the rate table.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        use ccx_model::ElasticType;
        if material.user_material.is_some() {
            return Err(AdvancedError::UnsupportedModel {
                name: format!(
                    "material '{}' uses *USER MATERIAL (external user subroutine)",
                    material.name
                ),
            });
        }
        let elastic = material
            .elastic
            .as_ref()
            .ok_or(AdvancedError::MissingData { what: "*ELASTIC" })?;
        if elastic.kind != ElasticType::Isotropic {
            return Err(AdvancedError::UnsupportedModel {
                name: format!("Johnson-Cook with *ELASTIC type {:?}", elastic.kind),
            });
        }
        let constants = material
            .johnson_cook
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*PLASTIC,HARDENING=JOHNSON COOK",
            })?;
        if constants.len() < 4 {
            return Err(AdvancedError::MissingData {
                what: "*PLASTIC,HARDENING=JOHNSON COOK A, B, n, m",
            });
        }

        // `ratedependents.f`: first data row sets `elcon(7)`/`elcon(8)`.
        let (c, epsdot0) = material
            .rate_dependent
            .as_ref()
            .map_or((0.0, 1.0), |rate| (rate.c, rate.reference_strain_rate));
        let mut model = Self::new(
            elastic.young,
            elastic.poisson,
            constants[0],
            constants[1],
            constants[2],
            c,
            epsdot0,
            constants.get(4).copied().unwrap_or(0.0),
            constants.get(5).copied().unwrap_or(0.0),
            constants[3],
        )?;
        model.temperature = constants.get(5).copied().unwrap_or(0.0);

        if let Some(rate) = &material.rate_dependent {
            let mut table = Vec::with_capacity(rate.table.len());
            for (index, row) in rate.table.iter().enumerate() {
                if row.len() < 2 {
                    continue;
                }
                let reference = row[1];
                if !reference.is_finite() || reference <= 0.0 {
                    return Err(AdvancedError::InvalidParameter {
                        name: "reference_strain_rate",
                        value: reference,
                        reason: "the *RATE DEPENDENT reference strain rate must be positive",
                    });
                }
                let temperature = rate
                    .temperatures
                    .get(index)
                    .copied()
                    .or_else(|| row.get(2).copied())
                    .unwrap_or(0.0);
                table.push(RateDependence {
                    temperature,
                    c: row[0],
                    reference_strain_rate: reference,
                });
            }
            model = model.with_rate_table(table);
        }
        Ok(model)
    }

    /// Thermal softening factor `Theta(T)` (`umat_johnson_cook.f` lines
    /// 106-112).
    #[must_use]
    pub fn thermal_factor(&self) -> f64 {
        let t = self.temperature;
        if self.m == 0.0 || self.t_melt <= self.t_transition || t <= self.t_transition {
            1.0
        } else if t < self.t_melt {
            1.0 - ((t - self.t_transition) / (self.t_melt - self.t_transition)).powf(self.m)
        } else {
            0.0
        }
    }

    /// Flow stress and hardening slope for `(epsilon_p, dep, dtime)`.
    ///
    /// Reproduces `userhard` in `../src/umat_johnson_cook.f`, including the
    /// `delta = 1e-4` regularisation and the two rate branches.
    #[must_use]
    pub fn flow_stress(&self, ep: f64, dep: f64, dtime: f64) -> (f64, f64) {
        let (c, epsdot0) = self.rate_at(self.temperature);
        let epsdot0 = if epsdot0 > 0.0 { epsdot0 } else { 1.0 };
        let epsdot = if dtime > 0.0 {
            dep / (dtime * epsdot0)
        } else {
            0.0
        };
        let delta = 1.0e-4;
        let log_branch = epsdot >= 1.0;
        let xrate = if log_branch {
            1.0 + c * epsdot.max(f64::MIN_POSITIVE).ln()
        } else {
            1.0 + c * (epsdot - 1.0)
        };
        let (xstrain, dxstrain) = if ep > delta {
            let dx = self.b * ep.powf(self.n - 1.0);
            (self.a + dx * ep, dx)
        } else {
            let dx = self.b * delta.powf(self.n - 1.0);
            (self.a + ep * dx, dx)
        };
        let mut hard = if log_branch {
            if dtime > 0.0 {
                xstrain * c / (epsdot * dtime * epsdot0)
            } else {
                0.0
            }
        } else if dtime > 0.0 {
            xstrain * c / (epsdot0 * dtime)
        } else {
            0.0
        };
        let hardening_term = if ep > delta {
            self.n * dxstrain
        } else {
            dxstrain
        };
        hard += xrate * hardening_term;
        let constant = self.thermal_factor();
        (xstrain * xrate * constant, hard * constant)
    }

    #[allow(clippy::needless_range_loop)]
    fn integrate(&self, strain: &Strain6, state: &MaterialState, dt: f64) -> Option<Step> {
        let d = d6_iso(self.young, self.poisson);
        let (_, mu) = lame(self.young, self.poisson);
        let mut el = [0.0; 6];
        for i in 0..6 {
            el[i] = strain[i] - state.plastic_strain[i];
        }
        let trial = mat_vec(&d, &el);
        let q = von_mises(&trial);
        if !q.is_finite() {
            return None;
        }
        let ep0 = state.eq_plastic.max(0.0);
        let dep_guess = if dt > 0.0 {
            internal_get(state, 0) * dt
        } else {
            0.0
        };
        let (syield0, _) = self.flow_stress(ep0, dep_guess, dt);
        if q <= syield0 + 1.0e-12 * (1.0 + syield0) {
            return Some(Step {
                stress: trial,
                plastic_increment: [0.0; 6],
                eq_increment: 0.0,
                eq_rate: 0.0,
                tangent: d,
                plastic: false,
            });
        }

        let mut dep = (q - syield0) / (3.0 * mu);
        let mut syield = syield0;
        let mut hard = 0.0;
        let tolerance = 1.0e-6 * syield0.abs() + 1.0e-6;
        for _ in 0..40 {
            let (sy, h) = self.flow_stress(ep0 + dep, dep, dt);
            let rhs = q - 3.0 * mu * dep - sy;
            dep += rhs / (3.0 * mu + h);
            syield = sy;
            hard = h;
            if rhs.abs() <= tolerance {
                break;
            }
        }
        if !dep.is_finite() || dep < 0.0 {
            return None;
        }

        let p = (trial[0] + trial[1] + trial[2]) / 3.0;
        let mut flow = [0.0; 6];
        let dev = deviatoric(&trial);
        for i in 0..3 {
            flow[i] = dev[i] / q;
        }
        for i in 3..6 {
            flow[i] = trial[i] / q;
        }
        let mut stress = [0.0; 6];
        for i in 0..3 {
            stress[i] = flow[i] * syield + p;
        }
        for i in 3..6 {
            stress[i] = flow[i] * syield;
        }
        let mut plastic_increment = [0.0; 6];
        for i in 0..3 {
            plastic_increment[i] = 1.5 * flow[i] * dep;
        }
        for i in 3..6 {
            plastic_increment[i] = 3.0 * flow[i] * dep;
        }

        // Fortran `ddsdde` (lines 192-217).
        let mut tangent = d;
        let eff_um = mu * syield / q;
        let eff_um2 = 2.0 * eff_um;
        let ebulk3 = self.young / (1.0 - 2.0 * self.poisson);
        let eff_al = (ebulk3 - eff_um2) / 3.0;
        let eff_hard = 3.0 * mu * hard / (3.0 * mu + hard);
        for i in 0..3 {
            for j in 0..3 {
                tangent[i][j] = if i == j { eff_um2 + eff_al } else { eff_al };
            }
        }
        for i in 3..6 {
            tangent[i][i] = eff_um;
        }
        for i in 0..6 {
            for j in 0..6 {
                tangent[i][j] += flow[i] * flow[j] * (eff_hard - 3.0 * eff_um);
            }
        }

        Some(Step {
            stress,
            plastic_increment,
            eq_increment: dep,
            eq_rate: if dt > 0.0 { dep / dt } else { 0.0 },
            tangent,
            plastic: true,
        })
    }
}

struct Step {
    stress: Stress6,
    plastic_increment: Strain6,
    eq_increment: f64,
    eq_rate: f64,
    tangent: [[f64; 6]; 6],
    plastic: bool,
}

impl AdvancedMaterial for JohnsonCook {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) || !dt.is_finite() {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let Some(step) = self.integrate(strain, state, dt) else {
            let d = d6_iso(self.young, self.poisson);
            let mut el = [0.0; 6];
            for i in 0..6 {
                el[i] = strain[i] - state.plastic_strain[i];
            }
            return (mat_vec(&d, &el), d, false);
        };
        if step.plastic {
            for (target, increment) in state
                .plastic_strain
                .iter_mut()
                .zip(step.plastic_increment.iter())
            {
                *target += increment;
            }
            state.eq_plastic += step.eq_increment;
            internal_set(state, 0, step.eq_rate);
        }
        (step.stress, step.tangent, true)
    }

    fn name(&self) -> &'static str {
        "JohnsonCook"
    }
}
