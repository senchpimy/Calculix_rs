//! Restart continuation (`*RESTART, READ`).
//!
//! CalculiX writes the complete model and the state of the last converged
//! increment to `jobname.rout` (`../src/restartwrite.f`) and a later job reads
//! it from `jobname.rin` (`../src/restartread.f`).  The read model replaces
//! the mesh, materials, steps and history of the input deck; the deck then
//! adds the continuation steps.  This module implements the same data flow on
//! top of [`ccx_restart::RestartFile`] (the port's deterministic text
//! replacement for the unformatted Fortran stream):
//!
//! 1. [`read_restart`] loads the stored model and history;
//! 2. [`merge_continuation`] appends the steps (and amplitudes) of the new
//!    deck to the stored model;
//! 3. [`resume_state`] builds the [`ResumeState`] that the procedure driver
//!    uses to start at the stored step/time and to seed the displacement and
//!    temperature fields.
//!
//! # Conventions and limitations
//!
//! * The port's restart file stores the solved [`ccx_model::StepResult`]
//!   history, so the nodal displacement and temperature fields of the last
//!   increment are available.  Internal state variables (plasticity,
//!   contact, damage) are not part of `ccx-model`; they cannot be restored and
//!   the nonlinear driver restarts from the converged displacement field with
//!   a reset material state.  This is documented as the main deviation from
//!   `../src/restartread.f`, which stores `xstate`.
//! * The stored `next_step` is a 0-based index into the **merged** model.  A
//!   continuation deck that repeats already solved steps is not de-duplicated
//!   (CalculiX expects a continuation-only deck).
//! * `*RESTART, READ, STEP=n` selects the n-th stored step (1-based, like
//!   `../src/restarts.f`); `STEP` absent selects the last one.
//! * Frequencies/modal data are not restored.

use std::path::{Path, PathBuf};

use ccx_model::{Model, StepResult};
use ccx_restart::{RestartError, RestartFile};

use crate::DofMap;

/// State handed to the procedure driver when a job resumes.
#[derive(Debug, Clone)]
pub struct ResumeState {
    /// 0-based index of the first step to solve in the merged model.
    pub start_step: usize,
    /// Total time at the end of the stored history.
    pub start_time: f64,
    /// Results of the stored increments (already solved steps).
    pub results: Vec<StepResult>,
}

/// Load a restart file, optionally selecting an earlier stored step.
///
/// `step` uses the 1-based `*RESTART, READ, STEP=` convention.  Selecting a
/// step truncates the result history to that step and rewinds `next_step` and
/// `time` to the end of the selected increment.
pub fn read_restart(path: &Path, step: Option<usize>) -> Result<RestartFile, RestartError> {
    let mut file = ccx_restart::read_restart(path)?;
    if let Some(step) = step
        && step > 0
        && step <= file.model.steps.len()
    {
        file.next_step = step;
        let keep = file
            .results
            .iter()
            .position(|result| result.step >= step)
            .unwrap_or(file.results.len());
        file.results.truncate(keep);
        file.time = file
            .results
            .last()
            .map(|result| result.time)
            .unwrap_or_default();
    }
    Ok(file)
}

/// Merge the continuation deck into the stored model.
///
/// The mesh, materials, sets and already solved steps come from `stored`;
/// every step of `continuation` is appended.  Amplitudes (and initial
/// temperatures) defined by the continuation deck are appended when their
/// name is new, so a step may reference an `*AMPLITUDE` defined only in the
/// read deck (`beamread4`).
pub fn merge_continuation(stored: &Model, continuation: &Model) -> Model {
    let mut merged = stored.clone();
    for amplitude in &continuation.amplitudes {
        if !merged
            .amplitudes
            .iter()
            .any(|existing| existing.name.eq_ignore_ascii_case(&amplitude.name))
        {
            merged.amplitudes.push(amplitude.clone());
        }
    }
    for (node, temperature) in &continuation.initial_temperature {
        if !merged
            .initial_temperature
            .iter()
            .any(|(existing, _)| existing == node)
        {
            merged.initial_temperature.push((*node, *temperature));
        }
    }
    // Global (outside *STEP) boundary conditions of the continuation deck are
    // only meaningful if the stored model has none; append missing dofs.
    for boundary in &continuation.initial_boundary {
        let covered = merged.initial_boundary.iter().any(|existing| {
            existing.node == boundary.node
                && boundary.first_dof >= existing.first_dof
                && boundary.last_dof <= existing.last_dof
        });
        if !covered {
            merged.initial_boundary.push(*boundary);
        }
    }
    // CalculiX keeps the `*NODE PRINT`/`*EL PRINT` lists in the restart file
    // (`prlab`/`prset` of `restartread.f`) and they stay active for the
    // continuation steps that do not redefine them.  This is why the
    // reference `beamread.dat.ref` has displacement/stress tables although
    // its step only carries `*NODE FILE`/`*EL FILE`.
    let inherited = stored.steps.last().map(|step| step.output.clone());
    for step in &continuation.steps {
        let mut step = step.clone();
        if let Some(inherited) = &inherited {
            if step.output.node_print.is_empty() {
                step.output.node_print = inherited.node_print.clone();
            }
            if step.output.el_print.is_empty() {
                step.output.el_print = inherited.el_print.clone();
            }
        }
        merged.steps.push(step);
    }
    merged.restart_read = continuation.restart_read;
    merged
}

/// Build the resume state for the merged model.
///
/// `stored_step` is the stored [`RestartFile::next_step`]; it is clamped to
/// the merged step count.  A stored history longer than `start_step` is
/// truncated so the driver does not solve a step twice.
pub fn resume_state(file: &RestartFile, merged: &Model) -> ResumeState {
    let start_step = file.next_step.min(merged.steps.len());
    let mut results = file.results.clone();
    results.retain(|result| result.step < start_step);
    let start_time = results
        .last()
        .map(|result| result.time)
        .unwrap_or(file.time);
    ResumeState {
        start_step,
        start_time,
        results,
    }
}

/// Seed the global dof displacement vector from the last stored result.
pub fn seed_displacements(model: &Model, results: &[StepResult]) -> Vec<f64> {
    let dofmap = DofMap::build(model);
    let mut displacements = vec![0.0; dofmap.ndof];
    let Some(last) = results.last() else {
        return displacements;
    };
    for (node, values) in last.nodal.displacements.iter().enumerate() {
        for (component, value) in values.iter().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component) {
                displacements[dof] = *value;
            }
        }
    }
    displacements
}

/// Seed the nodal temperature vector from the last stored result.
pub fn seed_temperatures(model: &Model, results: &[StepResult], fallback: &[f64]) -> Vec<f64> {
    let mut temperatures = fallback.to_vec();
    let Some(last) = results.last() else {
        return temperatures;
    };
    if last.nodal.temperatures.len() != model.nodes.len() {
        return temperatures;
    }
    temperatures = last.nodal.temperatures.clone();
    temperatures
}

/// Restart path pair of a job, trying the port's extension first and the
/// CalculiX `.rin` name second.
pub fn read_path(base: &Path) -> PathBuf {
    let (_, read) = ccx_restart::restart_paths(base);
    if read.exists() {
        return read;
    }
    base.with_extension("rin")
}

/// Write path of a job (`.rsta`).
pub fn write_path(base: &Path) -> PathBuf {
    ccx_restart::restart_paths(base).0
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{
        Elastic, ElasticType, Element, ElementType, Material, Procedure, Section, Step,
    };

    fn static_model() -> Model {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
        model.add_node(3, [1.0, 1.0, 0.0]).unwrap();
        model.add_node(4, [0.0, 1.0, 0.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype: ElementType::CPS4,
            nodes: vec![0, 1, 2, 3],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.materials.push(Material {
            name: "M".to_string(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 1000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: Some(1.0),
        });
        model.steps.push(Step {
            procedure: Procedure::Static,
            ..Step::default()
        });
        model
    }

    #[test]
    fn continuation_appends_steps_and_amplitudes() {
        let stored = static_model();
        let mut continuation = static_model();
        continuation.amplitudes.push(ccx_model::Amplitude {
            name: "A2".to_string(),
            points: vec![(0.0, 0.0), (1.0, 0.5)],
            total_time: false,
            user: false,
            shift: [0.0, 0.0],
        });
        let merged = merge_continuation(&stored, &continuation);
        assert_eq!(merged.steps.len(), 2);
        assert_eq!(merged.amplitudes.len(), 1);
    }

    fn loaded_square() -> Model {
        let mut model = static_model();
        model.initial_boundary = vec![
            ccx_model::Boundary {
                node: 0,
                first_dof: 0,
                last_dof: 1,
                value: 0.0,
                explicit_value: true,
            },
            ccx_model::Boundary {
                node: 3,
                first_dof: 0,
                last_dof: 1,
                value: 0.0,
                explicit_value: true,
            },
        ];
        model.steps.clear();
        model
    }

    fn load_step(model: &mut Model, value: f64) {
        let step = model.steps.len();
        let mut step_def = Step {
            procedure: Procedure::Static,
            time_increment: Some(1.0),
            ..Step::default()
        };
        step_def.cload.push(ccx_model::Cload {
            node: 1,
            dof: 1,
            value,
        });
        step_def.cload.push(ccx_model::Cload {
            node: 2,
            dof: 1,
            value,
        });
        model.steps.push(step_def);
        let _ = step;
    }

    #[test]
    fn restart_continuation_matches_a_continuous_run() {
        // Continuous three-step job.
        let mut continuous = loaded_square();
        load_step(&mut continuous, -1.0);
        load_step(&mut continuous, -2.0);
        load_step(&mut continuous, -3.0);
        // Restart continuation stores the source-mesh results; disable the
        // 1-D/2-D expansion so both runs use the same dof numbering.
        let opts = crate::SolveOptions {
            expand_1d2d: false,
            ..crate::SolveOptions::default()
        };
        let full = crate::solve_procedures(&continuous, &opts).expect("continuous");

        // First two steps, stored as a restart file.
        let mut first = loaded_square();
        load_step(&mut first, -1.0);
        load_step(&mut first, -2.0);
        let first_job = crate::solve_procedures(&first, &opts).expect("first");
        assert_eq!(first_job.steps.len(), 2);
        let stored = RestartFile {
            version: ccx_restart::FORMAT_VERSION,
            model: first,
            results: first_job.steps.clone(),
            next_step: 2,
            time: first_job.steps.last().unwrap().time,
        };

        // Continuation deck: only the third step.
        let mut continuation = loaded_square();
        load_step(&mut continuation, -3.0);
        let merged = merge_continuation(&stored.model, &continuation);
        let state = resume_state(&stored, &merged);
        let resumed = crate::solve_procedures_from_restart(
            &merged,
            &opts,
            None,
            &crate::DeckExtras::default(),
            &state,
        )
        .expect("resumed");
        let resumed_last = resumed.steps.last().expect("last");
        let full_last = full.steps.last().expect("full");
        assert_eq!(resumed_last.step, 2);
        assert!((resumed_last.time - full_last.time).abs() < 1e-12);
        for (a, b) in resumed_last
            .nodal
            .displacements
            .iter()
            .zip(&full_last.nodal.displacements)
        {
            for k in 0..3 {
                assert!(
                    (a[k] - b[k]).abs() <= 1e-10 * b[k].abs().max(1.0),
                    "displacement differs: {a:?} vs {b:?}"
                );
            }
        }
    }

    #[test]
    fn resume_state_truncates_history_and_takes_last_time() {
        let model = static_model();
        let mut file = RestartFile {
            version: ccx_restart::FORMAT_VERSION,
            model: model.clone(),
            results: Vec::new(),
            next_step: 0,
            time: 0.0,
        };
        file.results.push(StepResult {
            step: 0,
            increment: 1,
            time: 2.5,
            ..StepResult::default()
        });
        file.next_step = 1;
        file.time = 2.5;
        let state = resume_state(&file, &model);
        assert_eq!(state.start_step, 1);
        assert_eq!(state.start_time, 2.5);
        assert_eq!(state.results.len(), 1);
    }
}
