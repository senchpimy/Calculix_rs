//! `*GAP CONDUCTANCE` thermal contact element routines.
//!
//! References: `../src/gapconductances.f` (reading the table),
//! `../src/materialdata_sp.f` (temperature interpolation of the table),
//! `../src/springforc_f2f_th.f` / `../src/springstiff_f2f_th.f`
//! (face-to-face contact point) and `../src/springforc_n2f_th.f` /
//! `../src/springstiff_n2f_th.f` (node-to-face contact point).
//!
//! Table
//! -----
//! The `*GAP CONDUCTANCE` data lines are `conductance, pressure,
//! temperature`. Lines with the same temperature form one temperature set;
//! within a set the conductance is a piecewise-linear function of the
//! contact pressure, clamped outside the tabulated pressure range
//! (`ident` + linear interpolation in `springforc_f2f_th.f` lines 244-252).
//! Between two temperature sets the curve is interpolated linearly in the
//! mean temperature ([`GapConductanceTable::evaluate`]):
//!
//! * `materialdata_sp.f` selects the set at the mean temperature
//!   `tmean = (T_slave + T_master)/2` (`ident2`: below the first table
//!   temperature the first set is used, at/above the last one the last set);
//! * between two temperatures `plmix.f` merges the pressure abscissae of the
//!   two curves on the intersection of their pressure domains and blends the
//!   conductances with `ratio = (tmean - T_low) / (T_high - T_low)`. The
//!   merged curve is clamped outside that intersection, exactly like
//!   `ident`. `plmix.f` aborts when the pressure domains of the two
//!   temperatures do not overlap; [`ThermalError::GapConductanceDisjoint`]
//!   reports that case.
//!
//! Interface element
//! -----------------
//! At every contact integration point with area `A` (`springarea(1)`),
//! pressure `p`, interpolated slave temperature `T_s = sum phi_a T_slave,a`
//! and master temperature `T_m = sum psi_b T_master,b`, the conductance is
//! `h = table.evaluate(p, (T_m + T_s)/2)` and the symmetric element matrix
//! is (`springstiff_f2f_th.f` lines 251-269, node order
//! `[master..., slave...]`)
//!
//! ```text
//! K = h A [ psi psi^T   -psi phi^T ]
//!         [-phi psi^T    phi phi^T ]
//! ```
//!
//! with the internal nodal heat flow (`tnl` of `springforc_f2f_th.f` lines
//! 256-275)
//!
//! ```text
//! tnl_master = + psi h A (T_m - T_s)
//! tnl_slave  = - phi h A (T_m - T_s)
//! ```
//!
//! which is `K T` for the nodal temperature vector (partition of unity of the
//! shape functions). `tnl` is the internal residual: the **external** nodal
//! heat flow into the body is `-tnl`, so the hotter surface loses heat and
//! the colder one gains it. Node-to-face contact is the special case
//! `phi = [1]` (one slave node) with the master face shape functions `psi`
//! (`springforc_n2f_th.f` lines 184-189).
//!
//! The pressure is computed by the caller from the pressure-overclosure law
//! of `*SURFACE BEHAVIOR` (contact geometry, `ccx-contact`); a conductance
//! exists only at integration points where a contact spring was generated
//! (`../doc/CalculiX.tex` lines 25058-25075).
//!
//! Hook for the solver (`ccx-solver`)
//! ----------------------------------
//! For every active contact integration point of a pair whose
//! `*SURFACE INTERACTION` carries `*GAP CONDUCTANCE`
//! (`ccx_model::SurfaceInteraction::gap_conductance`), the thermal solver
//! adds `gap_conductance_interface` over the integration points of the contact
//! element: the `matrix` goes into the left-hand side `K_cond` and
//! `internal_flux` into the residual (`external = f - K_gap T`). The
//! pressure and the interpolated master/slave temperatures come from the
//! current contact state (`ccx-contact` already evaluates the table and the
//! gap flow in `ccx_contact::evaluate_thermal`; `ccx-thermal` provides the
//! element matrix and can be fed with the same `GapConductanceTable`,
//! `master_shape`, `slave_shape`, `area`, `pressure` and temperatures). The
//! regression classifier currently blocks heat steps with `*GAP CONDUCTANCE`
//! (`ccx-regression/src/suite.rs`) and the heat driver has no contact
//! assembly yet; wiring this interface matrix into `ccx-heat`/`ccx-solver` is
//! the remaining solver-side work.
//!
//! Example (`contact7.inp`/`contact8.inp`/`contact9.inp` use
//! `*GAP CONDUCTANCE` with the single data line `1.`):
//!
//! ```
//! use ccx_thermal::{GapConductanceTable, GapPoint, gap_conductance_point};
//!
//! let table = GapConductanceTable::new(vec![(1.0, 0.0, 0.0)]);
//! assert_eq!(table.evaluate(0.0, 0.0).unwrap(), 1.0);
//! // Node-to-face point: 4-node master face, slave node, area 0.25.
//! let psi = [0.25, 0.25, 0.25, 0.25];
//! let phi = [1.0];
//! let point = GapPoint {
//!     master_shape: &psi,
//!     slave_shape: &phi,
//!     area: 0.25,
//!     pressure: 10.0,
//!     slave_temperature: 0.0,
//!     master_temperature: 100.0,
//! };
//! let result = gap_conductance_point(&table, &point).unwrap();
//! // K T = internal flux; total flow is zero, master nodes lose heat.
//! let total: f64 = result.internal_flux.iter().sum();
//! assert!(total.abs() < 1e-12);
//! assert!(result.internal_flux[0] > 0.0);
//! assert!(result.internal_flux[4] < 0.0);
//! ```

use ccx_model::GapConductance;

use crate::ThermalError;

/// `*GAP CONDUCTANCE` table: conductance versus contact pressure and mean
/// temperature (`../src/gapconductances.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GapConductanceTable {
    /// Data rows `(conductance, pressure, temperature)` in deck order.
    pub rows: Vec<(f64, f64, f64)>,
    /// `*GAP CONDUCTANCE, USER` (`gapcon.f` user subroutine).
    pub user: bool,
}

impl GapConductanceTable {
    /// Build a table from `(conductance, pressure, temperature)` rows.
    pub fn new(rows: Vec<(f64, f64, f64)>) -> Self {
        Self { rows, user: false }
    }

    /// A table with one pressure/temperature-independent conductance.
    pub fn constant(conductance: f64) -> Self {
        Self::new(vec![(conductance, 0.0, 0.0)])
    }

    /// Take the table of a parsed `*SURFACE INTERACTION` sub-card.
    pub fn from_model(data: &GapConductance) -> Self {
        Self {
            rows: data.table.clone(),
            user: data.user,
        }
    }

    /// Effective conductance at `pressure` and `mean_temperature`.
    ///
    /// Reproduces `materialdata_sp.f` + `plcopy.f` / `plmix.f` + `ident`:
    /// piecewise-linear in pressure (clamped at the ends of the pressure
    /// range) and piecewise-linear in temperature between the temperature
    /// sets (clamped at the ends of the temperature range). Returns
    /// [`ThermalError::GapConductanceUser`] for a `USER` table,
    /// [`ThermalError::EmptyGapConductance`] for a table without data and
    /// [`ThermalError::GapConductanceDisjoint`] when the two curves blended
    /// at the mean temperature have no common pressure range.
    pub fn evaluate(&self, pressure: f64, mean_temperature: f64) -> Result<f64, ThermalError> {
        if self.user {
            return Err(ThermalError::GapConductanceUser);
        }
        if self.rows.is_empty() {
            return Err(ThermalError::EmptyGapConductance);
        }
        let p = crate::check_finite("contact pressure", pressure)?;
        let t = crate::check_finite("mean temperature", mean_temperature)?;
        let sets = self.temperature_sets();
        let value = if sets.len() == 1 || t <= sets[0].0 {
            curve_at_pressure(&sets[0].1, p)
        } else if t >= sets[sets.len() - 1].0 {
            curve_at_pressure(&sets[sets.len() - 1].1, p)
        } else {
            let mut interval = 0usize;
            for index in 0..sets.len() - 1 {
                if t >= sets[index].0 && t < sets[index + 1].0 {
                    interval = index;
                    break;
                }
            }
            let (t0, c0) = &sets[interval];
            let (t1, c1) = &sets[interval + 1];
            let ratio = (t - t0) / (t1 - t0);
            if ratio <= 0.0 {
                curve_at_pressure(c0, p)
            } else {
                let merged = merge_curves(c0, c1, ratio)?;
                curve_at_pressure(&merged, p)
            }
        };
        if !value.is_finite() {
            return Err(ThermalError::Degenerate(format!(
                "*GAP CONDUCTANCE evaluates to a non-finite value {value}"
            )));
        }
        if value < 0.0 {
            return Err(ThermalError::InvalidParameter {
                name: "gap conductance",
                value,
            });
        }
        Ok(value)
    }

    /// Temperature sets `(temperature, [(pressure, conductance)...])`,
    /// grouped by consecutive equal temperature (as in `gapconductances.f`)
    /// and sorted by temperature so that the `ident2` search applies.
    fn temperature_sets(&self) -> Vec<(f64, Vec<(f64, f64)>)> {
        let mut sets: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for &(conductance, pressure, temperature) in &self.rows {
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
}

/// Piecewise-linear interpolation of a pressure curve (`ident` + linear
/// interpolation of `springforc_f2f_th.f` lines 244-252), clamped outside
/// the tabulated range. An empty curve yields `0`.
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

/// Linear interpolation inside the domain of a curve (no clamping needed:
/// the caller guarantees `p` lies in the domain).
fn interpolate_curve(curve: &[(f64, f64)], p: f64) -> f64 {
    if curve.len() == 1 {
        return curve[0].1;
    }
    for pair in curve.windows(2) {
        let (p0, h0) = pair[0];
        let (p1, h1) = pair[1];
        if p <= p1 && p1 > p0 {
            return h0 + (h1 - h0) * (p.max(p0) - p0) / (p1 - p0);
        }
    }
    curve[curve.len() - 1].1
}

/// Merge two pressure curves at a temperature ratio, following `plmix.f`:
/// the merged curve lives on the intersection of the two pressure domains
/// and blends the interpolated conductances with `ratio`
/// (`value_low + ratio * (value_high - value_low)`).
fn merge_curves(
    low: &[(f64, f64)],
    high: &[(f64, f64)],
    ratio: f64,
) -> Result<Vec<(f64, f64)>, ThermalError> {
    if low.is_empty() || high.is_empty() {
        return Err(ThermalError::EmptyGapConductance);
    }
    let start = low[0].0.max(high[0].0);
    let end = low[low.len() - 1].0.min(high[high.len() - 1].0);
    if start > end {
        return Err(ThermalError::GapConductanceDisjoint);
    }
    let mut nodes: Vec<f64> = vec![start, end];
    for &(p, _) in low.iter().chain(high.iter()) {
        if p > start && p < end {
            nodes.push(p);
        }
    }
    nodes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    nodes.dedup();
    let merged = nodes
        .into_iter()
        .map(|p| {
            let v0 = interpolate_curve(low, p);
            let v1 = interpolate_curve(high, p);
            let value = v0 + ratio * (v1 - v0);
            (p, value)
        })
        .collect();
    Ok(merged)
}

/// One thermal contact integration point
/// (`springstiff_*_th.f`, `springforc_*_th.f`).
pub struct GapPoint<'a> {
    /// Shape functions of the master face at the point (`psi_b`, `shp2m(4,b)`).
    pub master_shape: &'a [f64],
    /// Shape functions of the slave face at the point (`phi_a`, `shp2s(4,a)`);
    /// `&[1.0]` for node-to-face contact (one slave node).
    pub slave_shape: &'a [f64],
    /// Integration area of the point (`springarea(1)`).
    pub area: f64,
    /// Contact pressure at the point.
    pub pressure: f64,
    /// Slave temperature `T_s = sum phi_a T_slave,a` (`t1ls`).
    pub slave_temperature: f64,
    /// Master temperature `T_m = sum psi_b T_master,b` (`t1lm`).
    pub master_temperature: f64,
}

/// Contribution of a thermal contact interface element.
#[derive(Debug, Clone, PartialEq)]
pub struct GapInterfaceResult {
    /// Symmetric conductance matrix `n x n`, node order `[master..., slave...]`.
    pub matrix: Vec<f64>,
    /// Internal nodal heat flow `K_gap T` (`tnl` of `springforc_*_th.f`) in
    /// the same node order; the external heat flow into the nodes is
    /// `-internal_flux`.
    pub internal_flux: Vec<f64>,
}

/// Thermal contact contribution of one integration point.
///
/// Sums `gap_conductance_interface` over the single point; `master_shape`
/// and `slave_shape` lengths define the node counts.
pub fn gap_conductance_point(
    table: &GapConductanceTable,
    point: &GapPoint<'_>,
) -> Result<GapInterfaceResult, ThermalError> {
    gap_conductance_interface(
        point.master_shape.len(),
        point.slave_shape.len(),
        table,
        std::slice::from_ref(point),
    )
}

/// Assemble the conductance matrix and internal nodal heat flow of a
/// thermal contact element over `points`.
///
/// The node order is `[master nodes (n_master), slave nodes (n_slave)]`,
/// the layout of `springstiff_f2f_th.f` (`nopem` master nodes followed by
/// `nopes` slave nodes). Node-to-face contact has `n_slave = 1`,
/// `slave_shape = [1.0]` and the master face shape functions in
/// `master_shape`. All integration points must have
/// `master_shape.len() == n_master` and `slave_shape.len() == n_slave`.
pub fn gap_conductance_interface(
    n_master: usize,
    n_slave: usize,
    table: &GapConductanceTable,
    points: &[GapPoint<'_>],
) -> Result<GapInterfaceResult, ThermalError> {
    let n = n_master + n_slave;
    if n == 0 {
        return Err(ThermalError::Degenerate(
            "thermal contact element without nodes".to_string(),
        ));
    }
    let mut matrix = vec![0.0; n * n];
    let mut internal_flux = vec![0.0; n];
    for point in points {
        if point.master_shape.len() != n_master || point.slave_shape.len() != n_slave {
            return Err(ThermalError::GapShapeLength {
                expected_master: n_master,
                expected_slave: n_slave,
                got_master: point.master_shape.len(),
                got_slave: point.slave_shape.len(),
            });
        }
        if !point.area.is_finite() || point.area < 0.0 {
            return Err(ThermalError::InvalidParameter {
                name: "gap integration area",
                value: point.area,
            });
        }
        let t_master = crate::check_finite("master temperature", point.master_temperature)?;
        let t_slave = crate::check_finite("slave temperature", point.slave_temperature)?;
        let pressure = crate::check_finite("contact pressure", point.pressure)?;
        let mean_temperature = 0.5 * (t_master + t_slave);
        let conductance = table.evaluate(pressure, mean_temperature)?;
        let constant = conductance * point.area;
        let dtemp = t_master - t_slave;
        for (i, &psi) in point.master_shape.iter().enumerate() {
            internal_flux[i] += psi * constant * dtemp;
            for (j, &psi_j) in point.master_shape.iter().enumerate() {
                matrix[i * n + j] += psi * psi_j * constant;
            }
            for (j, &phi_j) in point.slave_shape.iter().enumerate() {
                matrix[i * n + n_master + j] -= psi * phi_j * constant;
            }
        }
        for (i, &phi) in point.slave_shape.iter().enumerate() {
            let row = n_master + i;
            internal_flux[row] -= phi * constant * dtemp;
            for (j, &psi_j) in point.master_shape.iter().enumerate() {
                matrix[row * n + j] -= phi * psi_j * constant;
            }
            for (j, &phi_j) in point.slave_shape.iter().enumerate() {
                matrix[row * n + n_master + j] += phi * phi_j * constant;
            }
        }
    }
    Ok(GapInterfaceResult {
        matrix,
        internal_flux,
    })
}
