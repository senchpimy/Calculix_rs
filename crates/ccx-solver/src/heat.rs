//! `*HEAT TRANSFER` driver: `ccx_model::Model` → [`ccx_heat::HeatModel`].
//!
//! Mapping decisions (all taken from the original sources and the reference
//! decks, never guessed):
//!
//! * **Temperature dof.** `ccx-input` normalises both CalculiX spellings
//!   (`0` and `11`) to the 0-based index `10` ([`TEMPERATURE_DOF`]), so a
//!   `*BOUNDARY` entry is a temperature condition when
//!   `first_dof <= 10 <= last_dof`.
//! * **Element faces.** `*DFLUX`/`*FILM`/`*RADIATE` labels are
//!   [`HeatLabel`]s.  A label `S1`/`F1` becomes [`FaceLabel::S`] on a solid
//!   and [`FaceLabel::P`] on a plane element, exactly the labelling used by
//!   `ccx-thermal` (`faces.rs` mirrors `../src/faceinfo.f`).  `S`/`F`
//!   (`HeatLabel::All`) expands to every face; `BF` (body flux) is reported
//!   as unsupported because it has no equivalent in the element routines.
//! * **Material data.** `*CONDUCTIVITY`, `*DENSITY` and `*SPECIFIC HEAT`
//!   are evaluated at the element's initial temperature with the linear
//!   interpolation / clamping rule of `../src/materialdata_th.f`
//!   (`ident2`: below the table the first value, above it the last one).
//! * **Thickness.** The `*SOLID SECTION` thickness (default 1.0) is handed
//!   to `ccx-thermal` for plane elements and ignored for solids, which is
//!   what `e_c3d_th.f` does.
//! * **Radiation constants** come from `ccx-heat` (`physcon(1)`/`physcon(2)`)
//!   because the element routines of `ccx-thermal` take them as arguments and
//!   `ccx-heat` already reproduces the deck values.
//! * **`RFL` (internal nodal heat flux).** CalculiX prints `fn(0,node)`,
//!   which `../src/resultstherm.f` accumulates as
//!   `-∑ q·grad(N_a)` over the elements.  That is the conduction residual
//!   `K_cond T`; it equals the applied flux at free loaded nodes and the
//!   reaction at prescribed nodes.  It is stored in
//!   [`ccx_model::NodalResults::reactions`] component 0 (the scalar heat
//!   generation has no 3-vector meaning) and documented in the `.dat`
//!   writer.
//! * **`HFL` (heat flux at the integration points).** `q = -k grad(T)`
//!   (`calcstressheatfluxfem.f`) is stored in
//!   [`ccx_model::IntegrationPointResult::stress`]`[0..3]`; components
//!   `3..6`, the strain and the energy stay zero.  The integration points
//!   are the stiffness rule of the element (`hex(2)` for `C3D8`/`C3D20R`,
//!   `hex(3)` for `C3D20`, ...), which is what `mint3d` selects in
//!   `../src/resultstherm.f` and therefore what the reference `.dat` files
//!   print.  `ccx-thermal::results` uses the full rule, so the points are
//!   recomputed here from the public `ccx-fem` shape/quadrature API.
//! * **Time.** A steady state result is written at the end of the step
//!   (`time = step start + period`), matching the `time 0.1000000E+01`
//!   header of `oneel20*.dat.ref`.  A transient step writes one result per
//!   increment.

use ccx_heat::{HeatLoads, HeatModel, HeatOptions, solve_steady, solve_transient};
use ccx_model::{
    ElementResult, ElementType, FaceLabel, HeatLabel, IntegrationPointResult, Model, NodalResults,
    StepResult,
};
use ccx_thermal::ThermalContext;

use crate::SolveError;

/// 0-based index of the temperature degree of freedom in `ccx-model`.
pub const TEMPERATURE_DOF: usize = 10;

/// Extra per-step controls that are present in the raw deck but not in
/// [`ccx_model::HeatTransferOptions`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct HeatStepOptions {
    /// `*HEAT TRANSFER, TIME RESET`: the step start time is shifted back by
    /// the period (`../src/heattransfers.f:195,332`: `ttime=ttime-tper`), so a
    /// steady-state result is written at `start - period + dt`
    /// (`oneel20rs.dat.ref`: `time -0.5` for `dt=0.5`, `period=1`).
    pub time_reset: bool,
    /// `*HEAT TRANSFER, DELTMX=`: maximum temperature change allowed in one
    /// increment.  `../src/checkconvergence.c:673` rejects an increment whose
    /// maximum nodal change exceeds it and retries with
    /// `dtheta *= deltmx/cam[2] * 0.85` (`da = ctrl[13]`).  `None` is the
    /// CalculiX default `1e30` (no adaptive reduction).
    pub max_temperature_change: Option<f64>,
}

/// Solve one `*HEAT TRANSFER` step.
///
/// `start_time` is the total time at the beginning of the step.  The returned
/// results carry cumulative times and one entry per solved increment.
pub fn solve_heat_step(
    model: &Model,
    step_index: usize,
    start_time: f64,
) -> Result<Vec<StepResult>, SolveError> {
    solve_heat_step_with(model, step_index, start_time, HeatStepOptions::default())
}

/// [`solve_heat_step`] with the raw-deck controls of [`HeatStepOptions`].
pub fn solve_heat_step_with(
    model: &Model,
    step_index: usize,
    start_time: f64,
    controls: HeatStepOptions,
) -> Result<Vec<StepResult>, SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let (module, film_sinks, radiation_sinks) = build_heat_model_with_sinks(model, step_index)?;
    let options = step.heat_transfer.unwrap_or_default();
    let period = if options.period > 0.0 {
        options.period
    } else {
        options.dt.unwrap_or(1.0)
    };
    let initial_dt = options.dt.unwrap_or(period).max(f64::MIN_POSITIVE);
    let max_increments = step.increments.max(1);
    let mut heat_options = HeatOptions {
        steady: options.steady,
        dt: initial_dt,
        steps: 1,
        ..HeatOptions::default()
    };
    let schedule = if options.steady {
        Vec::new()
    } else {
        transient_schedule(initial_dt, period, max_increments)
    };
    heat_options.steps = schedule.len().max(1);
    heat_options.dt = schedule
        .first()
        .copied()
        .unwrap_or(initial_dt)
        .max(f64::MIN_POSITIVE);

    if options.steady {
        let state = solve_steady(&module, &heat_options)?;
        let time = if controls.time_reset {
            start_time - period + initial_dt
        } else {
            start_time + period
        };
        return Ok(vec![heat_step_result(
            model,
            &module,
            &state.temperatures,
            step_index,
            1,
            time,
            1.0,
        )?]);
    }

    // Transient: integrate one interval at a time so the growth schedule of
    // `checkinclength.c` is honoured (the `ccx-heat` driver itself uses a
    // constant increment).
    let mut temperatures = module.initial_temperature.clone();
    let mut results = Vec::with_capacity(schedule.len());
    let deltmx = controls
        .max_temperature_change
        .filter(|value| value.is_finite() && *value > 0.0 && *value < 1.0e30);
    if let Some(deltmx) = deltmx {
        // `checkconvergence.c`: reject an increment whose maximum nodal
        // temperature change exceeds DELTMX and retry with
        // `dtheta *= deltmx/change * 0.85` (da = ctrl[13]).
        let tolerance = period * 1.0e-12;
        let mut time = 0.0;
        let mut dt = initial_dt.min(period);
        let mut reference = dt;
        let mut stabilised = false;
        let mut accepted = 0usize;
        let mut attempts = 0usize;
        while time < period - tolerance && accepted < max_increments && attempts < 2_000_000 {
            attempts += 1;
            let trial = dt.min(period - time).max(f64::MIN_POSITIVE);
            let (next_temperatures, step_module) = transient_interval(
                &module,
                &temperatures,
                trial,
                time + trial,
                period,
                step,
                &film_sinks,
                &radiation_sinks,
                heat_options,
            )?;
            let change = next_temperatures
                .iter()
                .zip(&temperatures)
                .map(|(new, old)| (new - old).abs())
                .fold(0.0f64, f64::max);
            if change > deltmx {
                let reduced = (trial * deltmx / change * 0.85).max(period * 1.0e-14);
                if reduced >= trial * (1.0 - 1.0e-12) {
                    return Err(SolveError::InvalidOption {
                        name: "*HEAT TRANSFER, DELTMX",
                        detail: "the adaptive increment cannot be reduced any further".to_string(),
                    });
                }
                dt = reduced;
                reference = reduced;
                stabilised = false;
                continue;
            }
            temperatures = next_temperatures;
            time += trial;
            accepted += 1;
            results.push(heat_step_result(
                model,
                &step_module,
                &temperatures,
                step_index,
                accepted,
                start_time + time,
                time / period.max(f64::MIN_POSITIVE),
            )?);
            if time >= period - tolerance {
                break;
            }
            if !stabilised {
                stabilised = true;
                dt = reference;
            } else {
                reference *= 1.5;
                dt = reference;
            }
        }
        return Ok(results);
    }
    for (index, &time) in schedule.iter().enumerate() {
        let previous = if index == 0 { 0.0 } else { schedule[index - 1] };
        let dt = (time - previous).max(f64::MIN_POSITIVE);
        let (next_temperatures, step_module) = transient_interval(
            &module,
            &temperatures,
            dt,
            time,
            period,
            step,
            &film_sinks,
            &radiation_sinks,
            heat_options,
        )?;
        temperatures = next_temperatures;
        results.push(heat_step_result(
            model,
            &step_module,
            &temperatures,
            step_index,
            index + 1,
            start_time + time,
            time / period.max(f64::MIN_POSITIVE),
        )?);
    }
    Ok(results)
}

/// Solve one transient interval, including the `tempload.f` ramping of the
/// loads/boundaries and the node-based film/radiation sinks.
#[allow(clippy::too_many_arguments)]
fn transient_interval(
    module: &HeatModel,
    temperatures: &[f64],
    dt: f64,
    time: f64,
    period: f64,
    step: &ccx_model::Step,
    film_sinks: &[Option<usize>],
    radiation_sinks: &[Option<usize>],
    heat_options: HeatOptions,
) -> Result<(Vec<f64>, HeatModel), SolveError> {
    let mut step_module = module.clone();
    step_module.initial_temperature = temperatures.to_vec();
    let ramp = if step.amplitude_step {
        1.0
    } else {
        (time / period.max(f64::MIN_POSITIVE)).clamp(0.0, 1.0)
    };
    if !step.amplitude_step {
        // `tempload.f` ramps the external heat loads with `reltime`
        // unless `*STEP, AMPLITUDE=STEP`.  The first increment therefore
        // sees `Δt/period` of the target; the reference `oneel20fi2`
        // surface temperature at `t=0.01` is exactly `-12*0.01/1000`.
        scale_heat_loads(&mut step_module, ramp);
        // Prescribed temperatures are ramped from the previous value too
        // (`xbounact = xbounold + (xboun-xbounold)*reltime`): the sink
        // node of `oneel20fi3` moves from 5 to -12 over the step.
        for (node, value) in &mut step_module.bcs {
            let previous = step_module
                .initial_temperature
                .get(*node)
                .copied()
                .unwrap_or(0.0);
            *value = previous + (*value - previous) * ramp;
        }
    }
    // Node-based film/radiation sinks follow the current nodal
    // temperature (which is the ramped prescribed value for a fixed sink).
    for (index, node) in film_sinks.iter().enumerate() {
        let Some(node) = *node else { continue };
        let sink = step_module
            .bcs
            .iter()
            .rev()
            .find(|(other, _)| *other == node)
            .map(|(_, value)| *value)
            .unwrap_or_else(|| {
                step_module
                    .initial_temperature
                    .get(node)
                    .copied()
                    .unwrap_or(0.0)
            });
        if let Some(entry) = step_module.loads.film.get_mut(index) {
            entry.3 = sink;
        }
    }
    for (index, node) in radiation_sinks.iter().enumerate() {
        let Some(node) = *node else { continue };
        let sink = step_module
            .bcs
            .iter()
            .rev()
            .find(|(other, _)| *other == node)
            .map(|(_, value)| *value)
            .unwrap_or_else(|| {
                step_module
                    .initial_temperature
                    .get(node)
                    .copied()
                    .unwrap_or(0.0)
            });
        if let Some(entry) = step_module.loads.radiation.get_mut(index) {
            entry.3 = sink;
        }
    }
    let mut step_options = heat_options;
    step_options.steps = 1;
    step_options.dt = dt;
    let state = solve_transient(&step_module, &step_options)?
        .pop()
        .ok_or(SolveError::Heat(ccx_heat::HeatError::EmptyModel))?;
    Ok((state.temperatures, step_module))
}

/// Scale the external heat loads by `factor` (step-amplitude ramp).
///
/// `*FILM`/`*RADIATE` hold a sink temperature and a coefficient; CalculiX
/// ramps the *temperature* value (`xloadact(1)`), not the coefficient, which
/// the `oneel20fi2` reference confirms.
fn scale_heat_loads(module: &mut HeatModel, factor: f64) {
    for (_, value) in &mut module.loads.nodal_flux {
        *value *= factor;
    }
    for (_, _, value) in &mut module.loads.face_flux {
        *value *= factor;
    }
    for (_, _, _, sink) in &mut module.loads.film {
        *sink *= factor;
    }
    for (_, _, _, sink) in &mut module.loads.radiation {
        *sink *= factor;
    }
}

fn heat_step_result(
    model: &Model,
    module: &HeatModel,
    temperatures_in: &[f64],
    step_index: usize,
    increment: usize,
    time: f64,
    load_factor: f64,
) -> Result<StepResult, SolveError> {
    let results_ip = heat_element_results(model, module, temperatures_in)?;
    let internal = internal_nodal_flux(model, module, temperatures_in)?;
    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    for (node, value) in reactions.iter_mut().enumerate() {
        value[0] = internal.get(node).copied().unwrap_or(0.0);
    }
    let shift = ccx_heat::ABSOLUTE_ZERO
        - model
            .physical_constants
            .absolute_zero
            .unwrap_or(ccx_heat::ABSOLUTE_ZERO);
    let mut temperatures = temperatures_in.to_vec();
    temperatures.resize(model.nodes.len(), 0.0);
    if shift != 0.0 {
        for value in &mut temperatures {
            *value -= shift;
        }
    }
    Ok(StepResult {
        step: step_index,
        increment,
        time,
        load_factor,
        nodal: NodalResults {
            displacements: vec![[0.0; 3]; model.nodes.len()],
            reactions,
            velocities: vec![[0.0; 3]; model.nodes.len()],
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures,
        },
        elements: results_ip,
        total_force: [0.0; 3],
    })
}

/// Increment schedule of a transient `*HEAT TRANSFER` step.
///
/// CalculiX starts with the initial `Δt`, repeats it once, then multiplies it
/// by `1.5` while the step period is not reached, capped by `*STEP, INC=`
/// (`../src/checkinclength.c`, shared with `*DYNAMIC`).  The reference
/// `oneel20fi2.dat.ref` shows exactly the sequence `0.01, 0.02, 0.035, 0.0575,
/// …` for `Δt=0.01`, period `1000`, `INC=100`.  A step whose period is already
/// covered by `INC` increments of `Δt` keeps a constant increment
/// (`beamhtcr2`: `Δt=1e-4`, period `0.01`, `INC=100`).
pub fn transient_schedule(initial_dt: f64, period: f64, max_increments: usize) -> Vec<f64> {
    if !initial_dt.is_finite() || initial_dt <= 0.0 || !period.is_finite() || period <= 0.0 {
        return vec![period.max(f64::MIN_POSITIVE)];
    }
    let max = max_increments.max(1);
    let fixed = (period / initial_dt).round() as usize;
    if fixed <= max && fixed >= 1 {
        let dt = period / fixed as f64;
        return (1..=fixed).map(|i| i as f64 * dt).collect();
    }
    let mut times = Vec::with_capacity(max);
    let mut time = 0.0;
    let mut dt = initial_dt;
    for increment in 1..=max {
        let step = dt.min(period - time);
        time += step;
        times.push(time);
        if time >= period - 1e-12 * period.max(1.0) {
            break;
        }
        // `checkinclength.c`: the first two increments use the initial Δt,
        // afterwards the increment grows by 1.5.
        if increment >= 2 {
            dt *= 1.5;
        }
    }
    times
}

/// Build the [`HeatModel`] of one step.
///
/// This is the public mapping used by the driver and by the tests; it can be
/// called on its own to inspect what the heat crate receives.
pub fn build_heat_model(model: &Model, step_index: usize) -> Result<HeatModel, SolveError> {
    build_heat_model_with_sinks(model, step_index).map(|(model, _, _)| model)
}

/// [`build_heat_model`] plus the sink node of every `*FILM`/`*RADIATE` entry.
///
/// CalculiX takes the sink temperature of a node-based film/radiation from the
/// *current* temperature of that node (`films.f`/`radiates.f`), which changes
/// during a transient step.  The extra vectors let the driver refresh those
/// entries before every increment.
/// `(HeatModel, film sink node per entry, radiation sink node per entry)`.
type HeatBuild = (HeatModel, Vec<Option<usize>>, Vec<Option<usize>>);

fn build_heat_model_with_sinks(model: &Model, step_index: usize) -> Result<HeatBuild, SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    if model.nodes.is_empty() || model.elements.is_empty() {
        return Err(ccx_model::ModelError::Empty.into());
    }
    let n = model.nodes.len();
    let mut initial = vec![0.0; n];
    for &(node, value) in &model.initial_temperature {
        if let Some(slot) = initial.get_mut(node) {
            *slot = value;
        }
    }
    // `ccx-heat` hardcodes `physcon(1)/physcon(2)`; a `*PHYSICAL CONSTANTS`
    // card changes them.  Shifting every temperature by
    // `AZ_heat - AZ_model` makes the crate's `T - AZ_heat` equal the deck's
    // `T - AZ_model`; conduction and film depend only on differences, so the
    // shift is exact.  A different Stefan-Boltzmann constant scales the
    // emissivity of every `*RADIATE` entry.
    let desired_zero = model
        .physical_constants
        .absolute_zero
        .unwrap_or(ccx_heat::ABSOLUTE_ZERO);
    let shift = ccx_heat::ABSOLUTE_ZERO - desired_zero;
    let sigma_ratio = model
        .physical_constants
        .stefan_boltzmann
        .filter(|value| value.is_finite() && *value > 0.0)
        .map(|value| value / ccx_heat::STEFAN_BOLTZMANN)
        .unwrap_or(1.0);
    if shift != 0.0 {
        for value in &mut initial {
            *value += shift;
        }
    }

    let transient = !step.heat_transfer.is_some_and(|options| options.steady);
    let mut etypes = Vec::with_capacity(model.elements.len());
    let mut connectivity = Vec::with_capacity(model.elements.len());
    let mut conductivity = Vec::with_capacity(model.elements.len());
    let mut density = Vec::with_capacity(model.elements.len());
    let mut specific_heat = Vec::with_capacity(model.elements.len());
    let mut thickness = Vec::with_capacity(model.elements.len());
    let mut nodal_flux = Vec::new();
    let mut face_flux = Vec::new();
    let mut film = Vec::new();
    let mut radiation = Vec::new();
    let mut film_sinks: Vec<Option<usize>> = Vec::new();
    let mut radiation_sinks: Vec<Option<usize>> = Vec::new();

    for (index, element) in model.elements.iter().enumerate() {
        let material = model
            .material_of(index)
            .and_then(|m| model.materials.get(m))
            .ok_or(SolveError::MissingSection {
                element: element.id,
            })?;
        // Material tables are indexed by the deck temperature, not by the
        // radiation-shifted value.
        let element_temperature = element_mean_temperature(element, &initial) - shift;
        let k = property_at(
            &material.conductivity_table,
            material.conductivity,
            element_temperature,
            "conductivity",
            element.id,
        )?;
        let (rho, cp) = if transient {
            (
                property_at(
                    &[],
                    material.density,
                    element_temperature,
                    "density",
                    element.id,
                )?,
                property_at(
                    &material.specific_heat_table,
                    material.specific_heat,
                    element_temperature,
                    "specific heat",
                    element.id,
                )?,
            )
        } else {
            // A steady analysis does not form the capacity matrix, so a
            // missing *DENSITY/*SPECIFIC HEAT is not an error (the reference
            // decks `oneel20*`/`oneel8ra` have neither).
            (
                material.density.unwrap_or(0.0),
                material.specific_heat.unwrap_or(0.0),
            )
        };
        let t = section_thickness(model, index, element);
        if !is_thermal_element(&element.etype) {
            return Err(SolveError::UnsupportedHeatElement {
                element: element.id,
                etype: element.etype.name().to_string(),
            });
        }
        etypes.push(element.etype.clone());
        connectivity.push(element.nodes.clone());
        conductivity.push(k);
        density.push(rho);
        specific_heat.push(cp);
        thickness.push(t);
    }

    // Nodal *CFLUX (the parser accepts dof 0 and 11, both stored as 10).
    for flux in &step.cflux {
        if flux.dof == TEMPERATURE_DOF {
            nodal_flux.push((flux.node, flux.magnitude));
        }
    }

    let time = step_end_time(model, step_index);
    for load in &step.dflux {
        let scale = amplitude_value(model, load.amplitude.as_deref(), time);
        // A surface name with the `S` label (`*DFLUX: SUR1, S, q`) means the
        // faces of that surface; `ccx-input` resolves surfaces to their element
        // list and loses the face labels, so recover them here.
        if matches!(load.label, HeatLabel::All)
            && let Some(faces) = surface_faces_for_elements(model, &load.elements)
        {
            for (element, face) in faces {
                face_flux.push((element, face, load.magnitude * scale));
            }
            continue;
        }
        for &element in &load.elements {
            let etype = element_type(model, element)?;
            for face in heat_faces(&etype, &load.label, element)? {
                face_flux.push((element, face, load.magnitude * scale));
            }
        }
    }
    for load in &step.film {
        let scale = amplitude_value(model, load.amplitude.as_deref(), time);
        let sink = match load.sink_node.and_then(|node| initial.get(node).copied()) {
            Some(value) => value,
            None => load.sink_temperature + shift,
        };
        if matches!(load.label, HeatLabel::All)
            && let Some(faces) = surface_faces_for_elements(model, &load.elements)
        {
            for (element, face) in faces {
                film.push((element, face, load.coefficient * scale, sink));
                film_sinks.push(load.sink_node);
            }
            continue;
        }
        for &element in &load.elements {
            let etype = element_type(model, element)?;
            for face in heat_faces(&etype, &load.label, element)? {
                film.push((element, face, load.coefficient * scale, sink));
                film_sinks.push(load.sink_node);
            }
        }
    }
    for load in &step.radiate {
        let scale = amplitude_value(model, load.amplitude.as_deref(), time);
        let sink = match load.sink_node.and_then(|node| initial.get(node).copied()) {
            Some(value) => value,
            None => load.sink_temperature + shift,
        };
        if matches!(load.label, HeatLabel::All)
            && let Some(faces) = surface_faces_for_elements(model, &load.elements)
        {
            for (element, face) in faces {
                radiation.push((element, face, load.emissivity * scale * sigma_ratio, sink));
                radiation_sinks.push(load.sink_node);
            }
            continue;
        }
        for &element in &load.elements {
            let etype = element_type(model, element)?;
            for face in heat_faces(&etype, &load.label, element)? {
                radiation.push((element, face, load.emissivity * scale * sigma_ratio, sink));
                radiation_sinks.push(load.sink_node);
            }
        }
    }

    let mut bcs = temperature_boundaries(model, step_index)?;
    if shift != 0.0 {
        for (_, value) in &mut bcs {
            *value += shift;
        }
    }

    Ok((
        HeatModel {
            etypes,
            connectivity,
            coords: model.nodes.iter().map(|node| node.x).collect(),
            conductivity,
            density,
            specific_heat,
            thickness,
            bcs,
            loads: HeatLoads {
                nodal_flux,
                face_flux,
                film,
                radiation,
            },
            initial_temperature: initial,
        },
        film_sinks,
        radiation_sinks,
    ))
}

/// Prescribed temperatures of a step, in `(node, value)` form.
///
/// `*BOUNDARY` entries covering dof 10 are collected with last-one-wins
/// semantics, plus the values of a `*TEMPERATURE` card (the parser stores it
/// in [`ccx_model::Step::temperature`]).  A `*TEMPERATURE` value is used as a
/// prescribed nodal temperature, which is the meaning it has in a heat
/// transfer step.
pub fn temperature_boundaries(
    model: &Model,
    step_index: usize,
) -> Result<Vec<(usize, f64)>, SolveError> {
    use std::collections::BTreeMap;
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let boundaries = if step.boundary.is_empty() {
        &model.initial_boundary
    } else {
        &step.boundary
    };
    let mut values: BTreeMap<usize, f64> = BTreeMap::new();
    for boundary in boundaries {
        if boundary.first_dof <= TEMPERATURE_DOF && TEMPERATURE_DOF <= boundary.last_dof {
            values.insert(boundary.node, boundary.value);
        }
    }
    for load in &step.temperature {
        for &(node, value) in &load.values {
            values.insert(node, value);
        }
    }
    Ok(values.into_iter().collect())
}

/// Element types accepted by `ccx-thermal`.
fn is_thermal_element(etype: &ElementType) -> bool {
    use ElementType::*;
    matches!(
        etype,
        C3D4 | C3D6
            | C3D8
            | C3D8R
            | C3D8I
            | C3D10
            | C3D15
            | C3D20
            | C3D20R
            | CPS3
            | CPS4
            | CPS4R
            | CPS6
            | CPS8
            | CPS8R
            | CPE3
            | CPE4
            | CPE4R
            | CPE6
            | CPE8
            | CPE8R
            | CAX3
            | CAX4
            | CAX4R
            | CAX6
            | CAX8
            | CAX8R
    )
}

fn element_type(model: &Model, element: usize) -> Result<ElementType, SolveError> {
    model
        .elements
        .get(element)
        .map(|e| e.etype.clone())
        .ok_or(ccx_model::ModelError::Empty)
        .map_err(SolveError::from)
}

/// Convert a `*DFLUX`/`*FILM`/`*RADIATE` label into element faces.
fn heat_faces(
    etype: &ElementType,
    label: &HeatLabel,
    element: usize,
) -> Result<Vec<FaceLabel>, SolveError> {
    // Axisymmetric faces are the in-plane `P1..P4` edges of the expanded
    // wedge (`faceinfo.f`); the volume face labels `S*` are solid-only.
    let solid = matches!(etype.family(), ccx_model::ElementFamily::Solid3D);
    match label {
        HeatLabel::Face { number, .. } => Ok(vec![if solid {
            FaceLabel::S(*number)
        } else {
            FaceLabel::P(*number)
        }]),
        HeatLabel::All => {
            let count = if solid { 6 } else { 4 };
            Ok((1..=count)
                .map(|n| {
                    if solid {
                        FaceLabel::S(n)
                    } else {
                        FaceLabel::P(n)
                    }
                })
                .collect())
        }
        HeatLabel::Body => Err(SolveError::InvalidLoad(format!(
            "element {element}: body heat flux (*DFLUX,BF) is not supported by the heat driver"
        ))),
    }
}

/// Faces of a surface whose element list equals `elements` exactly.
///
/// `ccx-input` resolves a `*DFLUX`/`*FILM`/`*RADIATE` surface reference to its
/// element indices, dropping the face labels.  When the load label is `S`
/// (all faces of the *surface*, not of the elements) this recovers the labels
/// from the matching `*SURFACE` card.  No matching surface means the caller
/// falls back to the element-face interpretation.
fn surface_faces_for_elements(
    model: &Model,
    elements: &[usize],
) -> Option<Vec<(usize, FaceLabel)>> {
    let mut expected: Vec<usize> = elements.to_vec();
    expected.sort_unstable();
    expected.dedup();
    for surface in model.surfaces.values() {
        let mut candidate: Vec<usize> = surface.faces.iter().map(|(element, _)| *element).collect();
        candidate.sort_unstable();
        candidate.dedup();
        if candidate == expected && !surface.faces.is_empty() {
            return Some(surface.faces.clone());
        }
    }
    None
}

fn element_mean_temperature(element: &ccx_model::Element, initial: &[f64]) -> f64 {
    if element.nodes.is_empty() {
        return 0.0;
    }
    let sum: f64 = element
        .nodes
        .iter()
        .map(|&node| initial.get(node).copied().unwrap_or(0.0))
        .sum();
    sum / element.nodes.len() as f64
}

/// Value of a temperature dependent material property at `temperature`.
///
/// The table is `(value, temperature)` as stored by `ccx-input`; below the
/// first temperature the first value is used, above the last one the last
/// value, in between a linear interpolation (`../src/materialdata_th.f`).
fn property_at(
    table: &[(f64, f64)],
    constant: Option<f64>,
    temperature: f64,
    name: &'static str,
    element: i32,
) -> Result<f64, SolveError> {
    if table.is_empty() {
        return constant.ok_or(SolveError::MissingMaterialData { element, name });
    }
    let mut rows: Vec<(f64, f64)> = table.to_vec();
    rows.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
    let value = if temperature <= rows[0].1 {
        rows[0].0
    } else if temperature >= rows[rows.len() - 1].1 {
        rows[rows.len() - 1].0
    } else {
        let mut value = rows[rows.len() - 1].0;
        for pair in rows.windows(2) {
            let (v0, t0) = pair[0];
            let (v1, t1) = pair[1];
            if temperature >= t0 && temperature <= t1 && t1 > t0 {
                value = v0 + (v1 - v0) * (temperature - t0) / (t1 - t0);
                break;
            }
        }
        value
    };
    if !value.is_finite() {
        return Err(SolveError::InvalidMaterialData {
            element,
            name,
            value,
        });
    }
    Ok(value)
}

/// Thickness of a plane element from its section (default 1.0).
fn section_thickness(model: &Model, element: usize, data: &ccx_model::Element) -> f64 {
    match model
        .section_of(element)
        .map(|index| &model.sections[index])
    {
        Some(ccx_model::Section::Solid { thickness, .. }) => thickness.unwrap_or(1.0),
        Some(ccx_model::Section::Membrane { thickness, .. }) => *thickness,
        Some(ccx_model::Section::Shell { thickness, .. }) => *thickness,
        _ => {
            let _ = data;
            1.0
        }
    }
}

/// Value of a `*AMPLITUDE` at `time` (1.0 when no name is given).
fn amplitude_value(model: &Model, name: Option<&str>, time: f64) -> f64 {
    match name.and_then(|name| model.amplitude(name)) {
        Some(amplitude) => amplitude.value(time),
        None => 1.0,
    }
}

/// Total time at the end of a step, used to sample `*AMPLITUDE`s.
fn step_end_time(model: &Model, step_index: usize) -> f64 {
    let mut time = 0.0;
    for (index, step) in model.steps.iter().enumerate() {
        time += step_period(step);
        if index == step_index {
            break;
        }
    }
    time
}

pub(crate) fn step_period(step: &ccx_model::Step) -> f64 {
    if let Some(dynamic) = step.dynamic
        && dynamic.period > 0.0
    {
        return dynamic.period;
    }
    if let Some(heat) = step.heat_transfer
        && heat.period > 0.0
    {
        return heat.period;
    }
    if let Some(coupled) = step.coupled.as_ref()
        && coupled.period > 0.0
    {
        return coupled.period;
    }
    step.time_increment.unwrap_or(1.0)
}

// ---------------------------------------------------------------------------
// Integration point results (HFL) and internal nodal flux (RFL)
// ---------------------------------------------------------------------------

/// Heat flux at the CalculiX stiffness integration points of every element.
fn heat_element_results(
    model: &Model,
    heat: &HeatModel,
    temperatures: &[f64],
) -> Result<Vec<ElementResult>, SolveError> {
    let mut results = Vec::with_capacity(heat.etypes.len());
    for index in 0..heat.etypes.len() {
        let element = &model.elements[index];
        let coords: Vec<[f64; 3]> = element.nodes.iter().map(|&n| model.nodes[n].x).collect();
        let local: Vec<f64> = element.nodes.iter().map(|&n| temperatures[n]).collect();
        let points = integration_point_flux(
            &element.etype,
            &coords,
            heat.conductivity[index],
            heat.thickness[index],
            &local,
        )?;
        results.push(ElementResult {
            element: index,
            integration_points: points,
        });
    }
    Ok(results)
}

/// Internal nodal heat flux `K_cond T` (the `RFL` output of CalculiX).
fn internal_nodal_flux(
    model: &Model,
    heat: &HeatModel,
    temperatures: &[f64],
) -> Result<Vec<f64>, SolveError> {
    let mut flux = vec![0.0; model.nodes.len()];
    for index in 0..heat.etypes.len() {
        let element = &model.elements[index];
        let coords: Vec<[f64; 3]> = element.nodes.iter().map(|&n| model.nodes[n].x).collect();
        let ctx = ThermalContext::new(
            element.etype.clone(),
            &coords,
            heat.conductivity[index],
            heat.thickness[index],
        );
        let k = ccx_thermal::conductivity_matrix(&ctx).map_err(|source| SolveError::Thermal {
            element: element.id,
            source,
        })?;
        let n = element.nodes.len();
        for (a, &node) in element.nodes.iter().enumerate() {
            let mut sum = 0.0;
            for (b, &other) in element.nodes.iter().enumerate() {
                sum += k[a * n + b] * temperatures[other];
            }
            flux[node] += sum;
        }
    }
    Ok(flux)
}

/// Heat flux `q = -k grad(T)` at the stiffness-rule Gauss points.
fn integration_point_flux(
    etype: &ElementType,
    coords: &[[f64; 3]],
    conductivity: f64,
    thickness: f64,
    temperatures: &[f64],
) -> Result<Vec<IntegrationPointResult>, SolveError> {
    use ccx_fem::shape;
    use ccx_model::{det3, inv3};

    let (kind, rule, three_d) = integration_rule(etype);
    let axisymmetric = matches!(
        etype,
        ElementType::CAX3
            | ElementType::CAX4
            | ElementType::CAX4R
            | ElementType::CAX6
            | ElementType::CAX8
            | ElementType::CAX8R
    );
    // `gen3dfrom2d.f` expands an axisymmetric element into a 2-degree wedge.
    // The printed order is layer-major: all in-plane points of the first
    // circumferential Gauss station, then the second and the third.
    let mut layers: [Vec<IntegrationPointResult>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut out = Vec::with_capacity(rule.len());
    for q in &rule {
        let values = shape::evaluate(kind, q.point[0], q.point[1], q.point[2]);
        let mut gradient = [0.0; 3];
        let mut point = [0.0; 3];
        if three_d {
            let mut jacobian = [[0.0; 3]; 3];
            for (a, x) in coords.iter().enumerate() {
                for i in 0..3 {
                    for k in 0..3 {
                        jacobian[i][k] += x[i] * values.d[a][k];
                    }
                }
            }
            let det = det3(jacobian);
            if !det.is_finite() || det <= 0.0 {
                return Err(SolveError::InvalidElementGeometry {
                    etype: etype.name().to_string(),
                    detail: format!("non-positive Jacobian determinant {det}"),
                });
            }
            let Some(inverse) = inv3(jacobian) else {
                return Err(SolveError::InvalidElementGeometry {
                    etype: etype.name().to_string(),
                    detail: "singular Jacobian".to_string(),
                });
            };
            for (a, &temperature) in temperatures.iter().enumerate() {
                for i in 0..3 {
                    // dN/dx_i = sum_k (dN/dxi_k) * (dxi_k/dx_i), i.e. column
                    // `i` of the inverse Jacobian.
                    gradient[i] += temperature
                        * (values.d[a][0] * inverse[0][i]
                            + values.d[a][1] * inverse[1][i]
                            + values.d[a][2] * inverse[2][i]);
                }
            }
            for (a, x) in coords.iter().enumerate() {
                for i in 0..3 {
                    point[i] += values.n[a] * x[i];
                }
            }
        } else {
            let mut jacobian = [[0.0; 2]; 2];
            for (a, x) in coords.iter().enumerate() {
                for i in 0..2 {
                    for k in 0..2 {
                        jacobian[i][k] += x[i] * values.d[a][k];
                    }
                }
            }
            let det = jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0];
            if !det.is_finite() || det <= 0.0 {
                return Err(SolveError::InvalidElementGeometry {
                    etype: etype.name().to_string(),
                    detail: format!("non-positive Jacobian determinant {det}"),
                });
            }
            let inverse = [
                [jacobian[1][1] / det, -jacobian[0][1] / det],
                [-jacobian[1][0] / det, jacobian[0][0] / det],
            ];
            for (a, &temperature) in temperatures.iter().enumerate() {
                gradient[0] +=
                    temperature * (values.d[a][0] * inverse[0][0] + values.d[a][1] * inverse[1][0]);
                gradient[1] +=
                    temperature * (values.d[a][0] * inverse[0][1] + values.d[a][1] * inverse[1][1]);
            }
            let _ = thickness;
            for (a, x) in coords.iter().enumerate() {
                for i in 0..2 {
                    point[i] += values.n[a] * x[i];
                }
            }
        }
        if axisymmetric {
            // The `gauss3d*` rule of the expanded solid has three
            // circumferential Gauss stations at zeta = -0.774596669, 0,
            // +0.774596669 of the +/-1 degree half sector.  The reference
            // `ax6ht.dat.ref` prints them as global (x, y, z) with
            // `qx = q_r cos(theta)`, `qz = q_r sin(theta)`.
            let half = std::f64::consts::PI / 180.0;
            let gauss = 0.774_596_669_241_483;
            let qr = -conductivity * gradient[0];
            let qy = -conductivity * gradient[1];
            for (layer, angle) in [-gauss * half, 0.0, gauss * half].into_iter().enumerate() {
                let (sin, cos) = angle.sin_cos();
                layers[layer].push(IntegrationPointResult {
                    point: [point[0] * cos, point[1], point[0] * sin],
                    strain: [0.0; 6],
                    stress: [qr * cos, qy, qr * sin, 0.0, 0.0, 0.0],
                    energy: 0.0,
                });
            }
            continue;
        }
        out.push(IntegrationPointResult {
            point,
            strain: [0.0; 6],
            stress: [
                -conductivity * gradient[0],
                -conductivity * gradient[1],
                -conductivity * gradient[2],
                0.0,
                0.0,
                0.0,
            ],
            energy: 0.0,
        });
    }
    if axisymmetric {
        for layer in layers {
            out.extend(layer);
        }
    }
    Ok(out)
}

/// Shape kind and integration rule of the CalculiX `mint3d` selection
/// (`../src/resultstherm.f`).
fn integration_rule(
    etype: &ElementType,
) -> (
    ccx_fem::shape::ShapeKind,
    Vec<ccx_fem::quadrature::QuadPoint>,
    bool,
) {
    use ccx_fem::{quadrature, shape::ShapeKind};
    use ccx_model::ElementType::*;
    match etype {
        C3D4 => (ShapeKind::Tet4, quadrature::tet(1), true),
        C3D6 => (ShapeKind::Wedge6, quadrature::wedge(3, 2), true),
        C3D8 | C3D8I => (ShapeKind::Hex8, quadrature::hex(2), true),
        C3D8R => (ShapeKind::Hex8, quadrature::hex(1), true),
        C3D10 => (ShapeKind::Tet10, quadrature::tet(4), true),
        C3D15 => (ShapeKind::Wedge15, quadrature::wedge(3, 3), true),
        C3D20 => (ShapeKind::Hex20, quadrature::hex(3), true),
        C3D20R => (ShapeKind::Hex20, quadrature::hex(2), true),
        CPS3 | CPE3 => (ShapeKind::Tri3, quadrature::tri(1), false),
        CPS6 | CPE6 => (ShapeKind::Tri6, quadrature::tri(3), false),
        CPS4 | CPE4 => (ShapeKind::Quad4, quadrature::quad(2), false),
        CPS4R | CPE4R => (ShapeKind::Quad4, quadrature::quad(1), false),
        CPS8 | CPE8 | CAX8 => (ShapeKind::Quad8, quadrature::quad(3), false),
        CPS8R | CPE8R | CAX8R => (ShapeKind::Quad8, quadrature::quad(2), false),
        CAX3 => (ShapeKind::Tri3, quadrature::tri(1), false),
        CAX6 => (ShapeKind::Tri6, quadrature::tri(3), false),
        CAX4 => (ShapeKind::Quad4, quadrature::quad(2), false),
        CAX4R => (ShapeKind::Quad4, quadrature::quad(1), false),
        _ => (ShapeKind::Hex8, quadrature::hex(1), true),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transient_schedule_reproduces_the_growth_sequence() {
        let times = transient_schedule(0.01, 1000.0, 100);
        assert_eq!(times.len(), 28);
        assert!((times[0] - 0.01).abs() < 1e-12);
        assert!((times[1] - 0.02).abs() < 1e-12);
        assert!((times[2] - 0.035).abs() < 1e-12);
        assert!((times[27] - 1000.0).abs() < 1e-6);
    }

    #[test]
    fn a_constant_increment_is_kept_when_inc_covers_the_period() {
        let times = transient_schedule(1.0e-4, 0.01, 100);
        assert_eq!(times.len(), 100);
        assert!((times[0] - 1.0e-4).abs() < 1e-15);
        assert!((times[99] - 0.01).abs() < 1e-15);
    }
}

#[cfg(test)]
mod cax_tests {
    use super::*;

    #[test]
    fn axisymmetric_elements_are_accepted_by_the_heat_driver() {
        for etype in [
            ElementType::CAX3,
            ElementType::CAX4,
            ElementType::CAX4R,
            ElementType::CAX6,
            ElementType::CAX8,
            ElementType::CAX8R,
        ] {
            assert!(is_thermal_element(&etype), "{etype:?}");
        }
    }

    #[test]
    fn axisymmetric_flux_uses_the_three_circumferential_gauss_stations() {
        // A single CAX4 unit square with a linear radial temperature field.
        let etype = ElementType::CAX4;
        let coords = [
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let temperatures = [1.0, 2.0, 2.0, 1.0];
        let points = integration_point_flux(&etype, &coords, 1.0, 1.0, &temperatures).unwrap();
        assert_eq!(points.len(), 4 * 3);
        for layer in points.chunks(4) {
            let qx = layer[0].stress[0];
            let qz = layer[0].stress[2];
            assert!(qx.abs() > 0.0);
            // Middle layer has no circumferential component; the others are
            // mirrored.
            if qz.abs() < 1e-12 {
                assert!(layer.iter().all(|point| point.stress[2].abs() < 1e-12));
            }
        }
        assert!((points[0].stress[2] + points[8].stress[2]).abs() < 1e-12);
    }
}
