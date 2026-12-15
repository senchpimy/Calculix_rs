//! Explicit-dynamics contact helpers (`calcstabletimeinccont.f`,
//! `springforc_f2f.f`, `springforc_n2f.f`, `nonlingeo.c`).
//!
//! Selective contact-spring scaling
//! --------------------------------
//! For penalty contact under `*DYNAMIC, EXPLICIT` CalculiX computes the
//! contact-limited stable increment per contact spring
//! (`calcstabletimeinccont.f` lines 68–196):
//!
//! ```text
//! xk       = K * A                       (elcon(2) times springarea(1))
//! springmm = mean master nodal mass      (N2F: sum(Konl)/n_master)
//! springms = slave nodal mass            (N2F: one slave node;
//!                                         F2F: mean slave nodal mass)
//! if springmm <= 0 { springmm = springms } else if springms <= 0 { springms = springmm }
//! springmm /= 2; springms /= 2
//! dt_e = springfac * critom * sqrt(springmm*springms / ((springmm+springms)*xk))
//! ```
//!
//! with `springfac = 1` for node-to-face (`mortar == 0`) and `0.1` for
//! face-to-face (`mortar == 1`), and the critical frequency
//! (`calcstabletimeinccont.f` lines 54–64, `damping = 0`):
//!
//! ```text
//! bet   = (1-alpha)^2 / 4
//! gam   = 1/2 - alpha
//! denom = gam + 2*alpha*(gam - bet)
//! critom = 0.98 * sqrt(2*denom) / denom
//! ```
//!
//! `dtcont = min(dt_e)` over all contact springs. The scaling rule of
//! `calcstabletimeinccont.f` lines 186–230 is implemented by
//! [`scale_contact_springs`]:
//!
//! ```text
//! if dtcont < dtset / 0.8:
//!     dtset_target = dtset / 0.8
//!     mscalmethod = 2 (or 3 if it was 1: volumetric + contact scaling)
//!     for each spring:
//!         smscale = 1                         if dt_e >= dtset_target
//!         smscale = (dt_e / dtset_target)^2   otherwise
//!     abort if dtset_target / dtcont > 1e10
//!     dtset = dtset_target * 0.8             (the original dtset)
//! else:
//!     mscalmethod = 0 (or 1 if it was 2/3: contact scaling off)
//!     all springs keep scale 1
//! dtcont_returned = dtcont * 0.8
//! ```
//!
//! `springforc_f2f.f` lines 191–196 and 274–279 and `springforc_n2f.f` lines
//! 304–306 and 421–424 multiply both the **normal contact stiffness** and the
//! **friction stick slope** by `smscale(nelem)` when
//! `mscalmethod == 2 || mscalmethod == 3`. The returned
//! [`ContactSpringScalingResult::smscale`] is the effective multiplier
//! (`1.0` when scaling is inactive or a spring is not reduced) so the driver
//! can directly multiply both penalties; the same multiplier preserves the
//! friction cone (`mu * p` scales with `p` because the stick slope scales).
//!
//! Automatic explicit increment and the preserved final increment
//! ---------------------------------------------------------------
//! [`select_explicit_increment`] reproduces the `nonlingeo.c` lines
//! 2019–2031 selection `dt = min(dtvol, dtcont)` clamped by the user
//! minimum `dtset` and maximum `tmax*tper`. [`explicit_increment_times`]
//! builds a uniform explicit schedule ending at the step period; the
//! `append_zero_size_increment` flag reproduces the final **zero-size**
//! increment that `nonlingeo.c` lines 3748–3766 appends for face-to-face
//! penalty contact when the printed pressure ratio is below `-0.05`
//! (`contact12` has increments 100 and 101 both at the end time `t = 1e-6`). The pressure
//! ratio itself remains a solver/output quantity; the flag is the hook.

/// Source safety factor of `calcstabletimeinccont.f`/`calcstabletimeincvol.f`.
pub const CONTACT_SAFETY_FACTOR: f64 = 0.8;
/// `springfac` for node-to-face penalty contact (`mortar == 0`).
pub const NODE_TO_FACE_SPRING_FACTOR: f64 = 1.0;
/// `springfac` for face-to-face penalty contact (`mortar == 1`).
pub const FACE_TO_FACE_SPRING_FACTOR: f64 = 0.1;

/// Penalty contact spring topology (`mortar` value of CalculiX).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactSpringKind {
    /// Node-to-face penalty contact (`mortar == 0`, `springfac = 1`).
    NodeToFace,
    /// Face-to-face penalty contact (`mortar == 1`, `springfac = 0.1`).
    FaceToFace,
}

impl ContactSpringKind {
    /// `springfac` of `calcstabletimeinccont.f`.
    pub fn spring_factor(self) -> f64 {
        match self {
            ContactSpringKind::NodeToFace => NODE_TO_FACE_SPRING_FACTOR,
            ContactSpringKind::FaceToFace => FACE_TO_FACE_SPRING_FACTOR,
        }
    }
}

/// Error of the explicit contact helpers.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ExplicitContactError {
    #[error("explicit contact: invalid option: {0}")]
    InvalidOption(&'static str),
    #[error("explicit contact: non-finite value: {0}")]
    NonFinite(&'static str),
    #[error("explicit contact: value must be positive: {0}")]
    NonPositive(&'static str),
    #[error("explicit contact: time increment is too small (dtset/dtcont = {ratio:e}, limit 1e10)")]
    Divergence { ratio: f64 },
    #[error(
        "explicit contact: contact block node {node} is out of range (only {len} nodal masses)"
    )]
    NodeOutOfRange { node: usize, len: usize },
}

fn positive(name: &'static str, value: f64) -> Result<f64, ExplicitContactError> {
    if !value.is_finite() {
        return Err(ExplicitContactError::NonFinite(name));
    }
    if value <= 0.0 {
        return Err(ExplicitContactError::NonPositive(name));
    }
    Ok(value)
}

/// Critical dimensionless frequency factor `critom` of
/// `calcstabletimeinccont.f` lines 54–64 with `damping = 0`.
///
/// `alpha` is the HHT parameter (`*DYNAMIC, ALPHA=`); the explicit central
/// difference uses `alpha = 0`, giving `critom = 1.96`.
pub fn explicit_critom(alpha: f64) -> Result<f64, ExplicitContactError> {
    if !alpha.is_finite() {
        return Err(ExplicitContactError::NonFinite("alpha"));
    }
    let bet = (1.0 - alpha) * (1.0 - alpha) / 4.0;
    let gam = 0.5 - alpha;
    let denom = gam + 2.0 * alpha * (gam - bet);
    if !(denom.is_finite() && denom > 0.0) {
        return Err(ExplicitContactError::InvalidOption(
            "alpha makes the critical frequency denominator non-positive",
        ));
    }
    Ok(0.98 * (2.0 * denom).sqrt() / denom)
}

/// Per-spring stable increment `smscale(nelem)` of
/// `calcstabletimeinccont.f` lines 68–184 (before the `dtcont`/`dtset` rule).
///
/// * `kind` — node-to-face (`springfac = 1`) or face-to-face (`0.1`);
/// * `stiffness` — pressure-overclosure stiffness `K = elcon(2)`;
/// * `area` — representative spring area `A = springarea(1)`;
/// * `master_masses` — nodal masses of the master nodes of the spring
///   element, each `max_j adb(nactdof(j, node))` over active translational
///   dofs (the source loops `do j=1,3` and takes the maximum);
/// * `slave_masses` — nodal masses of the slave nodes in the same form
///   (node-to-face has one slave node, face-to-face has all slave-face
///   nodes);
/// * `alpha` — HHT parameter passed to [`explicit_critom`].
///
/// The source averages the master nodal masses (`springmm / (nope-1)` for
/// N2F, `/ nopem` for F2F), sums the slave side for N2F and averages it for
/// F2F, replaces a zero side by the other one, halves both masses and then
/// returns
///
/// ```text
/// springfac * critom * sqrt((m_m/2)*(m_s/2) / ((m_m/2 + m_s/2)*K*A))
/// ```
///
/// `Ok(None)` corresponds to the source `cycle` when both sides have zero
/// mass (no inertia, the spring cannot limit the step). Invalid
/// non-positive `K`/`A`, empty node lists or negative/non-finite masses are
/// reported as [`ExplicitContactError`].
pub fn contact_spring_stable_increment(
    kind: ContactSpringKind,
    stiffness: f64,
    area: f64,
    master_masses: &[f64],
    slave_masses: &[f64],
    alpha: f64,
) -> Result<Option<f64>, ExplicitContactError> {
    let stiffness = positive("stiffness", stiffness)?;
    let area = positive("area", area)?;
    if master_masses.is_empty() || slave_masses.is_empty() {
        return Err(ExplicitContactError::InvalidOption(
            "the spring element needs at least one master and one slave node",
        ));
    }
    let mut sum_master = 0.0;
    for &mass in master_masses {
        if !mass.is_finite() {
            return Err(ExplicitContactError::NonFinite("master mass"));
        }
        if mass < 0.0 {
            return Err(ExplicitContactError::NonPositive("master mass"));
        }
        sum_master += mass;
    }
    let mut sum_slave = 0.0;
    for &mass in slave_masses {
        if !mass.is_finite() {
            return Err(ExplicitContactError::NonFinite("slave mass"));
        }
        if mass < 0.0 {
            return Err(ExplicitContactError::NonPositive("slave mass"));
        }
        sum_slave += mass;
    }
    // Source averages the master side in both formulations and averages the
    // slave side only for face-to-face (N2F has a single slave node).
    let mut master = sum_master / master_masses.len() as f64;
    let mut slave = match kind {
        ContactSpringKind::NodeToFace => sum_slave,
        ContactSpringKind::FaceToFace => sum_slave / slave_masses.len() as f64,
    };
    if master <= 0.0 && slave <= 0.0 {
        return Ok(None);
    }
    if master <= 0.0 {
        master = slave;
    } else if slave <= 0.0 {
        slave = master;
    }
    // `calcstabletimeinccont.f`: springmm=springmm/2; springms=springms/2.
    let mm = master / 2.0;
    let ms = slave / 2.0;
    let critom = explicit_critom(alpha)?;
    let xk = stiffness * area;
    let dt = kind.spring_factor() * critom * (mm * ms / ((mm + ms) * xk)).sqrt();
    if !dt.is_finite() {
        return Err(ExplicitContactError::NonFinite("spring stable increment"));
    }
    Ok(Some(dt))
}

/// Stable increment of one evaluated contact block
/// ([`crate::ContactBlock`]) following `calcstabletimeinccont.f`.
///
/// The master nodes are the block weight entries with a negative scalar
/// weight (`-psi_b`), the slave nodes those with a positive weight (`+phi_a`
/// for face-to-face, `+1` for node-to-face); `node_masses[node]` is the
/// explicit lumped nodal mass `max_j adb(nactdof(j, node))`. Face-to-face
/// blocks carry their Gauss-point area in `ContactBlock::area`; node-to-face
/// blocks have `area == None` because that contract embeds the area in
/// `normal_penalty`, so the caller supplies the nodal tributary area in
/// `area`. Blocks without scalar weights (mortar/tied) return
/// [`ExplicitContactError::InvalidOption`].
pub fn contact_block_spring_stable_increment(
    block: &crate::ContactBlock,
    node_masses: &[f64],
    stiffness: f64,
    area: f64,
    kind: ContactSpringKind,
    alpha: f64,
) -> Result<Option<f64>, ExplicitContactError> {
    if block.node_weights.is_empty() {
        return Err(ExplicitContactError::InvalidOption(
            "contact block has no scalar node weights (mortar/tied)",
        ));
    }
    let mut master = Vec::new();
    let mut slave = Vec::new();
    for &(node, weight) in &block.node_weights {
        if node >= node_masses.len() {
            return Err(ExplicitContactError::NodeOutOfRange {
                node,
                len: node_masses.len(),
            });
        }
        if weight > 0.0 {
            slave.push(node_masses[node]);
        } else if weight < 0.0 {
            master.push(node_masses[node]);
        }
    }
    let area = block.area.unwrap_or(area);
    contact_spring_stable_increment(kind, stiffness, area, &master, &slave, alpha)
}

/// Options of the contact-spring scaling rule (`calcstabletimeinccont.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactScalingOptions {
    /// User minimum increment (`dtset = tmin*tper` in `nonlingeo.c` line
    /// 1040), in the same time units as the step period.
    pub dtset: f64,
    /// Existing `mscalmethod` (`0`: none, `1`: volumetric, `2`: contact,
    /// `3`: volumetric + contact).
    pub mscalmethod: i32,
    /// Safety factor of `calcstabletimeinccont.f` (`0.8`).
    pub safety_factor: f64,
}

impl Default for ContactScalingOptions {
    fn default() -> Self {
        Self {
            dtset: 1.0,
            mscalmethod: 0,
            safety_factor: CONTACT_SAFETY_FACTOR,
        }
    }
}

impl ContactScalingOptions {
    /// Options for a user minimum increment `dtset` and the current
    /// `mscalmethod`, with the source safety factor `0.8`.
    pub fn new(dtset: f64, mscalmethod: i32) -> Self {
        Self {
            dtset,
            mscalmethod,
            safety_factor: CONTACT_SAFETY_FACTOR,
        }
    }
}

/// Result of the selective contact-spring scaling rule
/// (`calcstabletimeinccont.f` lines 186–230).
#[derive(Debug, Clone, PartialEq)]
pub struct ContactSpringScalingResult {
    /// Effective stiffness/stick-slope multiplier per input spring. Always
    /// `1.0` for an unscaled/no-inertia spring and for all springs when
    /// `contact_scaling_active` is false.
    pub smscale: Vec<f64>,
    /// `true` for a spring whose `smscale` was reduced (`< 1`) by the rule.
    pub scaled: Vec<bool>,
    /// Number of reduced springs (`icount` of the source).
    pub scaled_count: usize,
    /// Raw per-spring stable increments (`None` for zero-mass input).
    pub raw_stable: Vec<Option<f64>>,
    /// Smallest raw spring stable increment (`dtcont` before the final
    /// `* safety_factor`); `None` when no spring has inertia.
    pub dtcont_raw: Option<f64>,
    /// Returned source `dtcont = dtcont_raw * safety_factor` (`INFINITY`
    /// when no spring has inertia).
    pub dtcont: f64,
    /// Final `dtset` after the source function (equal to the input `dtset`:
    /// the internal `/safety_factor` and final `*safety_factor` cancel).
    pub dtset: f64,
    /// Internal target increment used to reduce springs:
    /// `dtset/safety_factor` when scaling is active, otherwise `dtset`.
    pub scaling_target: f64,
    /// `true` when `dtcont < dtset / safety_factor` (`mscalmethod` contains
    /// the contact-scaling bit 2).
    pub contact_scaling_active: bool,
    /// Updated `mscalmethod` (`0..=3`).
    pub mscalmethod: i32,
}

impl ContactSpringScalingResult {
    /// Effective normal stiffness (or stick slope) of spring `index`:
    /// `stiffness * smscale[index]`. Returns `stiffness` unchanged when
    /// `index` is out of range.
    pub fn scaled_penalty(&self, index: usize, stiffness: f64) -> f64 {
        stiffness * self.smscale.get(index).copied().unwrap_or(1.0)
    }

    /// Effective normal contact stiffness of spring `index`, including the
    /// selective contact scaling factor (`springforc_f2f.f` line 196 /
    /// `springforc_n2f.f` line 305).
    pub fn effective_normal_stiffness(&self, index: usize, stiffness: f64) -> f64 {
        self.scaled_penalty(index, stiffness)
    }

    /// Effective friction stick slope of spring `index`, including the same
    /// selective contact scaling factor (`springforc_f2f.f` line 279 /
    /// `springforc_n2f.f` line 423).
    pub fn effective_stick_slope(&self, index: usize, stick_slope: f64) -> f64 {
        self.scaled_penalty(index, stick_slope)
    }
}

/// Apply the selective contact-spring scaling rule of
/// `calcstabletimeinccont.f` lines 186–230 to the raw per-spring stable
/// increments from [`contact_spring_stable_increment`].
///
/// The returned [`ContactSpringScalingResult::smscale`] multiplies both the
/// normal contact stiffness and the friction stick slope of the spring
/// (`springforc_f2f.f` lines 191–196, 274–279; `springforc_n2f.f` lines
/// 304–306, 421–424). An `Err(Divergence)` is returned when the source
/// `dtset/dtcont > 1e10` guard would abort.
pub fn scale_contact_springs(
    stable_times: &[Option<f64>],
    options: &ContactScalingOptions,
) -> Result<ContactSpringScalingResult, ExplicitContactError> {
    let dtset = positive("dtset", options.dtset)?;
    let safety = positive("safety_factor", options.safety_factor)?;
    if options.mscalmethod < 0 || options.mscalmethod > 3 {
        return Err(ExplicitContactError::InvalidOption(
            "mscalmethod must be 0, 1, 2 or 3",
        ));
    }
    for stable in stable_times.iter().flatten() {
        if !stable.is_finite() {
            return Err(ExplicitContactError::NonFinite("spring stable increment"));
        }
        if *stable <= 0.0 {
            return Err(ExplicitContactError::NonPositive("spring stable increment"));
        }
    }
    let dtcont_raw = stable_times
        .iter()
        .filter_map(|value| *value)
        .fold(None::<f64>, |current, value| {
            Some(current.map_or(value, |old| old.min(value)))
        });
    let threshold = dtset / safety;
    let contact_scaling_active = dtcont_raw.is_some_and(|value| value < threshold);
    let (smscale, scaled, scaled_count, dtset_final, scaling_target, mscalmethod) =
        if contact_scaling_active {
            let target = threshold;
            let raw = dtcont_raw.ok_or(ExplicitContactError::InvalidOption(
                "no contact spring stable increment",
            ))?;
            let ratio = target / raw;
            // `calcstabletimeinccont.f` line 222: if(dtset/dtcont.gt.1.d10).
            if ratio > 1.0e10 {
                return Err(ExplicitContactError::Divergence { ratio });
            }
            let mut smscale = vec![1.0; stable_times.len()];
            let mut scaled = vec![false; stable_times.len()];
            let mut scaled_count = 0usize;
            for (index, stable) in stable_times.iter().enumerate() {
                if let Some(value) = stable
                    && *value < target
                {
                    smscale[index] = (value / target) * (value / target);
                    scaled[index] = true;
                    scaled_count += 1;
                }
            }
            let method = if options.mscalmethod == 1 { 3 } else { 2 };
            (
                smscale,
                scaled,
                scaled_count,
                target * safety,
                target,
                method,
            )
        } else {
            let method = match options.mscalmethod {
                3 => 1,
                2 => 0,
                other => other,
            };
            (
                vec![1.0; stable_times.len()],
                vec![false; stable_times.len()],
                0usize,
                dtset,
                dtset,
                method,
            )
        };
    let dtcont = dtcont_raw.map_or(f64::INFINITY, |value| value * safety);
    Ok(ContactSpringScalingResult {
        smscale,
        scaled,
        scaled_count,
        raw_stable: stable_times.to_vec(),
        dtcont_raw,
        dtcont,
        dtset: dtset_final,
        scaling_target,
        contact_scaling_active,
        mscalmethod,
    })
}

/// Automatic explicit increment selection of `nonlingeo.c` lines 2019–2031
/// (contact-limited and volumetric Courant increments):
///
/// ```text
/// dtmin = min(dtvol, dtcont)
/// if dtmin > tmax*tper { dtmin = tmax*tper }
/// else if dtmin < dtset { dtmin = dtset }
/// ```
///
/// `max_increment` is the absolute upper bound `tmax*tper` (`None` means no
/// upper clamp); `dt_contact` is the `dtcont` returned by
/// [`scale_contact_springs`] (use `f64::INFINITY` when there is no contact).
/// The returned value is `dtime` of the explicit step.
pub fn select_explicit_increment(
    dt_volume: f64,
    dt_contact: f64,
    dtset: f64,
    max_increment: Option<f64>,
) -> Result<f64, ExplicitContactError> {
    positive("dt_volume", dt_volume)?;
    if dt_contact.is_nan() {
        return Err(ExplicitContactError::NonFinite("dt_contact"));
    }
    if dt_contact <= 0.0 {
        return Err(ExplicitContactError::NonPositive("dt_contact"));
    }
    let dtset = positive("dtset", dtset)?;
    let mut dtmin = dt_volume.min(dt_contact);
    if let Some(maximum) = max_increment {
        let maximum = positive("max_increment", maximum)?;
        if dtmin > maximum {
            dtmin = maximum;
        }
    }
    if dtmin < dtset { Ok(dtset) } else { Ok(dtmin) }
}

/// Uniform explicit time schedule `dt, 2dt, ..., period` with the final
/// increment clamped to the step period.
///
/// A ratio `period/dt` within `1e-9` of an integer is treated as exact, so
/// `contact12` (`dt=1e-8`, `period=1e-6`) produces 100 increments rather
/// than a spurious rounding increment. When
/// `append_zero_size_increment` is true the step period is appended once
/// more: this reproduces the "zero-size increment is appended" behaviour of
/// `nonlingeo.c` lines 3748–3766 for face-to-face penalty contact when the
/// last increment printing criterion `1 - theta - dtheta <= 1e-6` holds and
/// the pressure ratio is below `-0.05` (`contact12`: increments 100 and 101
/// both at the end time `t = 1e-6`). Detecting that pressure ratio remains a solver hook.
pub fn explicit_increment_times(
    dt: f64,
    period: f64,
    append_zero_size_increment: bool,
) -> Result<Vec<f64>, ExplicitContactError> {
    let dt = positive("dt", dt)?;
    let period = positive("period", period)?;
    let ratio = period / dt;
    if !ratio.is_finite() {
        return Err(ExplicitContactError::NonFinite("period/dt"));
    }
    let rounded = ratio.round();
    let count = if (ratio - rounded).abs() <= 1.0e-9 * ratio.abs().max(1.0) {
        rounded
    } else {
        ratio.ceil()
    };
    if !(count.is_finite() && count >= 1.0) {
        return Err(ExplicitContactError::InvalidOption(
            "invalid number of explicit increments",
        ));
    }
    let count = count as usize;
    if count > 2_000_000 {
        return Err(ExplicitContactError::InvalidOption(
            "too many explicit increments (limit 2000000)",
        ));
    }
    let mut times: Vec<f64> = (1..=count)
        .map(|index| (index as f64 * dt).min(period))
        .collect();
    if append_zero_size_increment {
        times.push(period);
    }
    Ok(times)
}
