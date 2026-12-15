//! Thermal contact: gap conductance and frictional heating.
//!
//! Gap conductance
//! ---------------
//! Reference: `../src/springforc_f2f_th.f` lines 209-272 and
//! `../doc/CalculiX.tex` (*GAP CONDUCTANCE*, section `gapconductance`).
//!
//! CalculiX evaluates the conductance at every face-to-face contact
//! integration point: the temperatures of the slave point `T_s` and of its
//! master projection `T_m` are interpolated with the slave and master shape
//! functions, the conductance coefficient `h` is read from the `*GAP
//! CONDUCTANCE` table (constant, or a function of contact pressure and mean
//! temperature) and the heat flow is
//!
//! ```text
//! constant = springarea(1) * h * (T_m - T_s)
//! tnl_master_b = + psi_b constant      (springforc_f2f_th.f lines 264-266)
//! tnl_slave_a  = - phi_a  constant     (springforc_f2f_th.f lines 270-272)
//! ```
//!
//! `tnl` is the internal heat-flux residual, so the external nodal flow is
//! `-tnl`: the master node gains `-psi_b constant` and the slave loses
//! `+phi_a constant` (with `constant > 0` when the master is hotter).
//!
//! i.e. heat flows from the hot to the cold surface and the nodal flows sum
//! to zero (energy conservation). `springarea(1)` is the integration area of
//! the contact point, `A = |m_slave| w`. A contact spring (and therefore a
//! conductance) exists only where the surfaces are in contact (clearance
//! non-positive, `gap >= 0`); the table dependence on pressure and mean
//! temperature is reduced to the single constant `ThermalContactOptions::
//! conductance`, the documented port-level simplification.
//!
//! `ThermalContactOptions::gap_conductance` is an **extension** (CalculiX has
//! no conduction across an open gap): when it is `Some(h_gap)`, separated
//! integration points (`gap < 0`) conduct with `h_gap` as well. This makes the
//! effective coefficient a step function of the gap,
//!
//! ```text
//! h(A, gap) = A * { conductance     if gap >= 0
//!                 { gap_conductance if gap < 0 (only if Some)
//! ```
//!
//! and reproduces `h = 0` for separated surfaces when it is `None`.
//!
//! Frictional heating
//! ------------------
//! Reference: `../src/frictionheating.f` lines 55-349, `../src/fricheat.f`,
//! `../doc/CalculiX.tex` section `gapheatgeneration`:
//!
//! ```text
//! W_slave  =  f     eta F . v
//! W_master = (1-f)  eta F . v
//! ```
//!
//! with `F` the tangential (friction) force, `v` the differential tangential
//! velocity, `eta` the heat conversion factor and `f` the surface weighting
//! factor. `frictionheating.f` uses `mu * pressure * vnorm` in the presence
//! of slip (`shear >= mu*pressure*0.95`, lines 77-84) and distributes the
//! power as a surface flux over the slave and master face areas (lines
//! 219-226 and 339-348). This module reproduces the Coulomb branch of that
//! formula: with the normal force `p` of the contact point and the pair's
//! Coulomb coefficient `mu`,
//!
//! ```text
//! q_point = eta mu p v        (slip),
//! ```
//!
//! where the slip branch is the one of the radial return (a nonzero
//! [`SlaveContactState::slip`]). The power is distributed with the shape
//! functions:
//!
//! ```text
//! slave node a :  phi_a f     q_point
//! master node b:  psi_b (1-f) q_point
//! ```
//!
//! The nodal powers of one contact point sum to `q_point` (both surfaces are
//! heated; the `phi_a` are positive partition-of-unity weights, so the sign
//! of the slave terms is positive here, unlike the heat *flow* of the
//! conductance which leaves the hotter surface). The total returned over all
//! nodes equals `eta mu p v`, split `f` to the slave and `1-f` to the master
//! surface.
//!
//! Because `ThermalContactOptions` (the wave-6 contract) carries only the
//! on/off switch, [`friction_heating_flux`] uses `eta = 1` and `f = 0.5`;
//! [`friction_heating_flux_with`] exposes the full *GAP HEAT GENERATION*
//! parameters in [`FrictionHeatingOptions`].
//!
//! The velocity is the relative tangential velocity of the contact point. It
//! is read from [`SlaveContactState::tangential_velocity`], the counterpart
//! of the existing `normal_velocity` used by contact damping; a nonzero
//! `FrictionHeatingOptions::relative_velocity` overrides it (the user-defined
//! differential velocity of `*GAP HEAT GENERATION`). The normal force
//! `p` and the slip history must come from a preceding
//! [`evaluate_face_to_face_deformed`](crate::evaluate_face_to_face_deformed)
//! or [`evaluate_face_to_face`](crate::evaluate_face_to_face) call.

use std::collections::BTreeMap;

use crate::facecontact::{
    ContactGeometry, check_pairs, check_vectors, contact_points, dominant_slave_index,
};
use crate::{ContactError, ContactState, FaceContactPair, GapConductanceBlock, dot};

/// Options of the thermal contact evaluation.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermalContactOptions {
    /// Conductance coefficient `h` (energy / (time * area * temperature)) of
    /// the `*GAP CONDUCTANCE` table, used where the surfaces are in contact
    /// (`gap >= 0`).
    pub conductance: f64,
    /// Optional conductance coefficient across an open gap (`gap < 0`).
    /// Extension with respect to CalculiX, see the module docs; `None`
    /// disables conduction when the surfaces are separated.
    pub gap_conductance: Option<f64>,
    /// Activate the frictional heating of `*GAP HEAT GENERATION` in
    /// [`friction_heating_flux`].
    pub friction_heating: bool,
    /// Optional `*GAP CONDUCTANCE` table, one row per data line:
    /// `(conductance, pressure, temperature)` (`gapconductances.f`). When
    /// non-empty it replaces [`Self::conductance`] for the contacting points
    /// and is evaluated by the exact `materialdata_sp` + `plmix` + `ident2`
    /// algorithm (`gap_temperature_sets`, [`merge_gap_curves`]): pressure
    /// curves are piecewise linear and clamped, and between two temperature
    /// sets the pressure abscissae are merged on the intersection of their
    /// domains (`plmix.f`), exactly like `ccx_thermal::GapConductanceTable`.
    pub table: Vec<(f64, f64, f64)>,
}

impl Default for ThermalContactOptions {
    /// Zero conductance, no open-gap conductance, friction heating off.
    fn default() -> Self {
        Self {
            conductance: 0.0,
            gap_conductance: None,
            friction_heating: false,
            table: Vec::new(),
        }
    }
}

/// Parameters of `*GAP HEAT GENERATION` (`../doc/CalculiX.tex` section
/// `gapheatgeneration`).
#[derive(Debug, Clone, PartialEq)]
pub struct FrictionHeatingOptions {
    /// Heat conversion factor `eta` (`0 < eta <= 1`).
    pub heat_conversion: f64,
    /// Surface weighting factor `f` (`0 <= f <= 1`): fraction of the power
    /// entering the slave surface; `1-f` enters the master surface.
    pub slave_fraction: f64,
    /// User-prescribed differential tangential velocity. `None` uses the
    /// relative tangential velocity of the contact state.
    pub relative_velocity: Option<[f64; 3]>,
    /// Coulomb coefficient override. `None` uses
    /// [`FaceContactPair::friction`]; a pair without a coefficient produces
    /// no frictional heating.
    pub friction: Option<f64>,
}

impl Default for FrictionHeatingOptions {
    fn default() -> Self {
        Self {
            heat_conversion: 1.0,
            slave_fraction: 0.5,
            relative_velocity: None,
            friction: None,
        }
    }
}

/// Piecewise-linear interpolation of one pressure curve (`ident` + linear
/// interpolation of `springforc_f2f_th.f` lines 244-252), clamped outside
/// the tabulated pressure range. An empty curve yields `0`.
fn curve_at_pressure(curve: &[(f64, f64)], pressure: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if pressure <= curve[0].0 {
        return curve[0].1;
    }
    let last = curve[curve.len() - 1];
    if pressure >= last.0 {
        return last.1;
    }
    for pair in curve.windows(2) {
        let (p0, h0) = pair[0];
        let (p1, h1) = pair[1];
        if pressure <= p1 && p1 > p0 {
            return h0 + (h1 - h0) * (pressure - p0) / (p1 - p0);
        }
    }
    last.1
}

/// Linear interpolation inside the pressure domain of a curve without
/// clamping (used by the `plmix`-equivalent merge).
fn interpolate_curve(curve: &[(f64, f64)], pressure: f64) -> f64 {
    if curve.len() == 1 {
        return curve[0].1;
    }
    for pair in curve.windows(2) {
        let (p0, h0) = pair[0];
        let (p1, h1) = pair[1];
        if pressure <= p1 && p1 > p0 {
            return h0 + (h1 - h0) * (pressure.max(p0) - p0) / (p1 - p0);
        }
    }
    curve[curve.len() - 1].1
}

/// Merge two pressure curves at a temperature ratio, following `plmix.f`:
/// the merged curve lives on the intersection of the two pressure domains
/// and blends the interpolated conductances with `ratio`
/// (`value_low + ratio * (value_high - value_low)`). Returns `None` when the
/// pressure domains do not overlap (`plmix.f` aborts in that case).
fn merge_gap_curves(
    low: &[(f64, f64)],
    high: &[(f64, f64)],
    ratio: f64,
) -> Option<Vec<(f64, f64)>> {
    if low.is_empty() || high.is_empty() {
        return None;
    }
    let start = low[0].0.max(high[0].0);
    let end = low[low.len() - 1].0.min(high[high.len() - 1].0);
    if start > end {
        return None;
    }
    let mut nodes: Vec<f64> = vec![start, end];
    for &(p, _) in low.iter().chain(high.iter()) {
        if p > start && p < end {
            nodes.push(p);
        }
    }
    nodes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    nodes.dedup();
    Some(
        nodes
            .into_iter()
            .map(|p| {
                let v0 = interpolate_curve(low, p);
                let v1 = interpolate_curve(high, p);
                (p, v0 + ratio * (v1 - v0))
            })
            .collect(),
    )
}

/// `*GAP CONDUCTANCE` temperature sets `(temperature, [(pressure,
/// conductance)...])`: grouped by **consecutive** equal temperature exactly
/// like `gapconductances.f` (a temperature change starts a new set), then
/// sorted by temperature so that the `ident2` search applies and each curve
/// sorted by pressure (`ident`).
fn gap_temperature_sets(table: &[(f64, f64, f64)]) -> Vec<(f64, Vec<(f64, f64)>)> {
    let mut sets: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
    for &(conductance, pressure, temperature) in table {
        match sets.last_mut() {
            Some((last_temperature, curve)) if *last_temperature == temperature => {
                curve.push((pressure, conductance));
            }
            _ => sets.push((temperature, vec![(pressure, conductance)])),
        }
    }
    sets.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    for (_, curve) in &mut sets {
        curve.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    }
    sets
}

/// Interpolate the `*GAP CONDUCTANCE` table `(conductance, pressure,
/// temperature)` at the mean temperature and contact pressure.
///
/// Reproduces the exact `gapconductances.f` + `materialdata_sp.f` +
/// `plcopy.f`/`plmix.f` + `ident`/`ident2` algorithm (the same one used by
/// `ccx_thermal::GapConductanceTable`):
///
/// * rows are split into consecutive equal-temperature sets and sorted by
///   temperature; each pressure curve is piecewise linear and clamped outside
///   its pressure range;
/// * below the first / above the last temperature set the extreme curve is
///   used (`ident2`);
/// * between two temperatures `T0 < T < T1` the two pressure curves are
///   blended with `ratio = (T - T0)/(T1 - T0)` on the **intersection of their
///   pressure domains** (`plmix`), using the union of both pressure
///   abscissae in that intersection, then evaluated at `pressure` with
///   clamping (`ident`).
///
/// An empty table returns `None`; a non-finite or negative result is also
/// reported as `None`. When the two bracketing pressure domains are disjoint
/// `plmix.f` aborts; the fallible [`try_interpolate_gap_conductance`] exposes
/// that condition explicitly.
pub fn interpolate_gap_conductance(
    table: &[(f64, f64, f64)],
    pressure: f64,
    temperature: f64,
) -> Option<f64> {
    try_interpolate_gap_conductance(table, pressure, temperature)
        .ok()
        .flatten()
}

/// Fallible form of [`interpolate_gap_conductance`]: `Ok(None)` for an empty
/// table, `Ok(Some(h))` for a valid interpolation, and `Err` for a
/// non-finite input/result or disjoint pressure domains between the two
/// blended temperature sets (`plmix.f` abort).
pub fn try_interpolate_gap_conductance(
    table: &[(f64, f64, f64)],
    pressure: f64,
    temperature: f64,
) -> Result<Option<f64>, &'static str> {
    if table.is_empty() {
        return Ok(None);
    }
    if !(pressure.is_finite() && temperature.is_finite()) {
        return Err("non-finite pressure or temperature");
    }
    if table
        .iter()
        .any(|&(h, p, t)| !(h.is_finite() && p.is_finite() && t.is_finite()))
    {
        return Err("non-finite *GAP CONDUCTANCE table entry");
    }
    let sets = gap_temperature_sets(table);
    let value = if sets.len() == 1 || temperature <= sets[0].0 {
        curve_at_pressure(&sets[0].1, pressure)
    } else if temperature >= sets[sets.len() - 1].0 {
        curve_at_pressure(&sets[sets.len() - 1].1, pressure)
    } else {
        let mut interval = 0usize;
        for index in 0..sets.len() - 1 {
            if temperature >= sets[index].0 && temperature < sets[index + 1].0 {
                interval = index;
                break;
            }
        }
        let (t0, c0) = &sets[interval];
        let (t1, c1) = &sets[interval + 1];
        let ratio = (temperature - t0) / (t1 - t0);
        if ratio <= 0.0 {
            curve_at_pressure(c0, pressure)
        } else {
            let Some(merged) = merge_gap_curves(c0, c1, ratio) else {
                return Err("disjoint *GAP CONDUCTANCE pressure domains");
            };
            curve_at_pressure(&merged, pressure)
        }
    };
    if !value.is_finite() || value < 0.0 {
        return Err("invalid *GAP CONDUCTANCE value");
    }
    Ok(Some(value))
}

fn check_thermal_options(opts: &ThermalContactOptions) -> Result<(), ContactError> {
    if !(opts.conductance.is_finite() && opts.conductance >= 0.0) {
        return Err(ContactError::InvalidConductance(opts.conductance));
    }
    if let Some(h) = opts.gap_conductance
        && !(h.is_finite() && h >= 0.0)
    {
        return Err(ContactError::InvalidConductance(h));
    }
    Ok(())
}

fn check_heating_options(opts: &FrictionHeatingOptions) -> Result<(), ContactError> {
    if !(opts.heat_conversion.is_finite()
        && opts.heat_conversion >= 0.0
        && opts.heat_conversion <= 1.0)
    {
        return Err(ContactError::InvalidHeatConversion(opts.heat_conversion));
    }
    if !(opts.slave_fraction.is_finite()
        && opts.slave_fraction >= 0.0
        && opts.slave_fraction <= 1.0)
    {
        return Err(ContactError::InvalidSurfaceFraction(opts.slave_fraction));
    }
    if let Some(v) = opts.relative_velocity
        && !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite())
    {
        return Err(ContactError::NonFinite {
            what: "relative velocity",
            index: 0,
        });
    }
    if let Some(mu) = opts.friction
        && !(mu.is_finite() && mu >= 0.0)
    {
        return Err(ContactError::InvalidFriction(mu));
    }
    Ok(())
}

fn check_state(pairs: &[FaceContactPair], state: &ContactState) -> Result<(), ContactError> {
    if state.pairs.len() != pairs.len() {
        return Err(ContactError::StateMismatch {
            pair: 0,
            expected: pairs.len(),
            got: state.pairs.len(),
        });
    }
    for (pi, pair) in pairs.iter().enumerate() {
        if state.pairs[pi].len() != pair.slave.nodes.len() {
            return Err(ContactError::StateMismatch {
                pair: pi,
                expected: pair.slave.nodes.len(),
                got: state.pairs[pi].len(),
            });
        }
    }
    Ok(())
}

fn check_temperatures(temperatures: &[f64]) -> Result<(), ContactError> {
    for (index, t) in temperatures.iter().enumerate() {
        if !t.is_finite() {
            return Err(ContactError::NonFiniteTemperature { index });
        }
    }
    Ok(())
}

fn node_temperature(node: usize, temperatures: &[f64]) -> Result<f64, ContactError> {
    temperatures
        .get(node)
        .copied()
        .ok_or(ContactError::TemperatureOutOfRange {
            node,
            n_nodes: temperatures.len(),
        })
}

fn state_index(pair: &FaceContactPair, node: usize) -> usize {
    pair.slave
        .nodes
        .iter()
        .position(|&n| n == node)
        .unwrap_or(0)
}

/// Thermal contact of every face pair: gap conductance on the deformed
/// configuration (`coords + u`).
///
/// One [`GapConductanceBlock`] is returned per conducting integration point,
/// in pair/face order. The effective coefficient is
/// `h(A, gap)` of the module docs and the nodal flows follow
/// `springforc_f2f_th.f` lines 264-272; they sum to zero for every block.
/// The contact state of the dominant slave node is refreshed (`active`,
/// `gap`, `normal`); its mechanical fields (`pressure`, `traction`, `slip`,
/// velocities) are left untouched so a preceding mechanical evaluation is not
/// destroyed.
pub fn evaluate_thermal(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    temperatures: &[f64],
    state: &mut ContactState,
    opts: &ThermalContactOptions,
) -> Result<Vec<GapConductanceBlock>, ContactError> {
    check_thermal_options(opts)?;
    check_vectors(coords, u, "displacements")?;
    check_pairs(pairs, coords.len())?;
    check_temperatures(temperatures)?;
    check_state(pairs, state)?;

    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for point in contact_points(pi, pair, coords, u, ContactGeometry::Deformed, false)? {
            let mut t_s = 0.0;
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                t_s += point.phi[a] * node_temperature(node, temperatures)?;
            }
            let mut t_m = 0.0;
            for (b, &node) in point.master_nodes.iter().enumerate() {
                t_m += point.psi[b] * node_temperature(node, temperatures)?;
            }
            let mean_temperature = 0.5 * (t_s + t_m);
            let dominant = dominant_slave_index(&point);
            let slave_node = point.slave_nodes[dominant];
            let state_index = state_index(pair, slave_node);
            let point_state = state
                .points
                .get(pi)
                .and_then(|faces| faces.get(point.face))
                .and_then(|points| points.get(point.gauss));
            let pressure = match point_state {
                Some(state) if state.area > 0.0 => state.pressure / point.area,
                _ => {
                    let p = state.pairs[pi][state_index].pressure;
                    if p.is_finite() && p > 0.0 {
                        p / point.area
                    } else {
                        0.0
                    }
                }
            };
            let h = if point.gap >= 0.0 {
                match interpolate_gap_conductance(&opts.table, pressure, mean_temperature) {
                    Some(value) => value,
                    None => opts.conductance,
                }
            } else {
                opts.gap_conductance.unwrap_or(0.0)
            };
            let conductance = h * point.area;
            if conductance <= 0.0 {
                continue;
            }
            let dtemp = t_m - t_s;
            let q = conductance * dtemp;
            let mut flux: Vec<(usize, f64)> = Vec::new();
            let mut push = |node: usize, v: f64| {
                if let Some(entry) = flux.iter_mut().find(|(n, _)| *n == node) {
                    entry.1 += v;
                } else {
                    flux.push((node, v));
                }
            };
            // Heat into the nodes: the hotter surface loses, the colder one
            // gains. `q = h A (T_master - T_slave)` is the flow from the
            // slave to the master with the sign convention of
            // `springforc_f2f_th.f` (`tnl` is the internal residual, so the
            // external nodal flux is `-tnl`).
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                push(node, point.phi[a] * q);
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                push(node, -point.psi[b] * q);
            }
            let heat_flow = flux
                .iter()
                .find(|(n, _)| *n == slave_node)
                .map_or(0.0, |(_, v)| *v);

            let entry = &mut state.pairs[pi][state_index];
            entry.active = point.gap >= 0.0;
            entry.gap = point.gap;
            entry.normal = point.normal;

            blocks.push(GapConductanceBlock {
                slave: slave_node,
                master_nodes: point.master_nodes,
                heat_flow,
                flux,
                conductance,
                temperature_difference: dtemp,
            });
        }
    }
    Ok(blocks)
}

/// Frictional heating with the default *GAP HEAT GENERATION* parameters
/// (`eta = 1`, `f = 0.5`) and the relative velocity of the contact state.
///
/// Returns `(node, power)` for every node receiving frictional heat, sorted
/// by node index. The total power is `eta mu p v` and the split is `f` to
/// the slave and `1-f` to the master surface. See
/// [`friction_heating_flux_with`].
pub fn friction_heating_flux(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    state: &ContactState,
    opts: &ThermalContactOptions,
) -> Result<Vec<(usize, f64)>, ContactError> {
    friction_heating_flux_with(
        pairs,
        coords,
        u,
        state,
        opts,
        &FrictionHeatingOptions::default(),
    )
}

/// Frictional heating of `*GAP HEAT GENERATION` with explicit parameters.
///
/// Only contact points with `gap > 0` and a normal force in the state
/// contribute. The tangential force is the Coulomb value `mu p` (the slip
/// branch of the radial return; `springforc_f2f.f` lines 356-415), with `p`
/// the contact-point pressure of the state and `mu` from
/// `heating.friction` or [`FaceContactPair::friction`]. A point that has
/// never entered the slip branch (`slip == 0`) produces no heat
/// (`frictionheating.f` lines 77-84). The velocity is `v_t = v - (v.n) n`,
/// where `v` is `heating.relative_velocity` or
/// [`SlaveContactState::tangential_velocity`](crate::SlaveContactState).
///
/// The power `eta mu p v` is distributed with the shape functions:
/// `phi_a f q` to the slave nodes and `psi_b (1-f) q` to the master nodes,
/// so the slave surface receives `f q` and the master surface `(1-f) q`.
/// The returned values are powers (energy/time) added to each node.
pub fn friction_heating_flux_with(
    pairs: &[FaceContactPair],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    state: &ContactState,
    opts: &ThermalContactOptions,
    heating: &FrictionHeatingOptions,
) -> Result<Vec<(usize, f64)>, ContactError> {
    check_thermal_options(opts)?;
    check_heating_options(heating)?;
    check_vectors(coords, u, "displacements")?;
    check_pairs(pairs, coords.len())?;
    check_state(pairs, state)?;
    if !opts.friction_heating {
        return Ok(Vec::new());
    }

    let mut power: BTreeMap<usize, f64> = BTreeMap::new();
    for (pi, pair) in pairs.iter().enumerate() {
        for point in contact_points(pi, pair, coords, u, ContactGeometry::Deformed, false)? {
            if point.gap <= 0.0 {
                continue;
            }
            let dominant = dominant_slave_index(&point);
            let slave_node = point.slave_nodes[dominant];
            let entry = &state.pairs[pi][state_index(pair, slave_node)];
            // Prefer the per-integration-point mechanical state
            // (`xstate(:,1,ne0+igauss)` of `springforc_f2f.f`); the per-node
            // entry is only the dominant point's diagnostic view.
            let point_state = state
                .points
                .get(pi)
                .and_then(|faces| faces.get(point.face))
                .and_then(|points| points.get(point.gauss));
            let p = match point_state {
                Some(state) if state.area > 0.0 => state.pressure,
                _ => entry.pressure,
            };
            let slip = point_state.map(|s| s.slip).unwrap_or(entry.slip);
            if !(p.is_finite() && p > 0.0) {
                continue;
            }
            let Some(mu) = heating.friction.or(pair.friction) else {
                // Without a Coulomb coefficient the friction force of the
                // point cannot be reconstructed from the mechanical state.
                continue;
            };
            // `frictionheating.f` lines 77-84: no heat without slip. The
            // radial return stores a nonzero `slip` exactly when the point
            // has entered the slip branch (`springforc_f2f.f` lines 356-415).
            if dot(slip, slip).sqrt() <= 0.0 {
                continue;
            }
            let t_norm = mu * p;
            let normal = point.normal;
            let v = match heating.relative_velocity {
                Some(v) => v,
                None => entry.tangential_velocity,
            };
            let v_n = dot(v, normal);
            let v_t = [
                v[0] - v_n * normal[0],
                v[1] - v_n * normal[1],
                v[2] - v_n * normal[2],
            ];
            let v_norm = dot(v_t, v_t).sqrt();
            if !(v_norm.is_finite() && v_norm > 0.0) {
                continue;
            }
            let q = heating.heat_conversion * t_norm * v_norm;
            if !(q.is_finite() && q > 0.0) {
                continue;
            }
            let f = heating.slave_fraction;
            for (a, &node) in point.slave_nodes.iter().enumerate() {
                *power.entry(node).or_insert(0.0) += point.phi[a] * f * q;
            }
            for (b, &node) in point.master_nodes.iter().enumerate() {
                *power.entry(node).or_insert(0.0) += point.psi[b] * (1.0 - f) * q;
            }
        }
    }
    Ok(power.into_iter().collect())
}
