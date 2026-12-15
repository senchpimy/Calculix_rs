//! Assembly, constraint elimination and linear static solution.
//!
//! This crate turns a [`ccx_model::Model`] into one
//! [`ccx_model::StepResult`] per static increment (one per `*STEP` unless the
//! step is solved in several increments):
//!
//! 1. [`dofmap`] numbers the global unknowns (node-major, dof-minor).
//! 2. [`assembly`] assembles the symmetric global stiffness/mass matrices;
//!    [`elements`] dispatches each element to the crate that implements it
//!    (`ccx-fem`, `ccx-beam`, `ccx-shell`, `ccx-elements2`,
//!    `ccx-elements3`).
//! 3. [`loads`] builds the consistent external load vector (`*CLOAD`,
//!    `*DLOAD`, `*DSLOAD`).
//! 4. [`constraints`] applies boundary conditions and MPCs through the affine
//!    transformation `u = u0 + T q`.
//! 5. [`solve()`] solves the reduced system, with a sparse `L D Lᵀ`
//!    factorisation ([`direct`]) for large systems, a dense Cholesky
//!    factorisation for small ones and Jacobi-preconditioned conjugate
//!    gradients as the memory-saving fallback.
//!
//! [`contact`] maps `*CONTACT PAIR`/`*SURFACE INTERACTION`/`*FRICTION` to
//! `ccx-contact` and is evaluated inside the nonlinear Newton loop with an
//! active set recomputed on every iteration; [`mpc`] generates the
//! `*COUPLING`, `*RIGID BODY` and `*TIE` equations.
//!
//! [`solve()`] keeps its original contract: one [`ccx_model::StepResult`] per
//! **static** step, and [`SolveError::UnsupportedProcedure`] for every other
//! procedure.  The dispatcher used by the CLI is [`solve_procedures`], which
//! handles
//!
//! * `*STATIC` — [`solve_static_step`];
//! * `*HEAT TRANSFER` — [`heat::solve_heat_step`] (mapping to
//!   [`ccx_heat::HeatModel`], `NT`/`RFL`/`HFL` output);
//! * `*FREQUENCY` — [`frequency::solve_frequency`] (eigenvalue table and
//!   participation factors of `writeev.f`/`effectivemodalmass.f`);
//! * `*DYNAMIC` — [`dynamic::solve_dynamic_step`] (Newmark or explicit
//!   central differences);
//! * `*BUCKLE` — [`SolveError::UnsupportedBuckling`], because no geometric
//!   stiffness is assembled in this wave; every other procedure returns
//!   [`SolveError::UnsupportedProcedure`].
//!
//! # 1-D/2-D expansion
//!
//! Static steps of a model containing beams, shells, trusses, plane or
//! membrane elements are expanded with [`ccx_expand`] before dof numbering
//! (`src/gen3delem.f`), solved as volume elements with the generated knot
//! MPCs, and the results are recovered to the source mesh
//! ([`expand_integration`]).  [`SolveOptions::expand_1d2d`] is `true` by
//! default; the CLI exposes it as `--no-expand`.  Models without expandable
//! elements take the identical old path, and unsupported imports (`*TIE`,
//! contact, `*TRANSFORM`, `*MPC`, `*COUPLING`, `*RIGID BODY`, `*EQUATION`,
//! pretension, initial velocities, truss hinges, membrane output, axisymmetric
//! sectors) fall back to the equivalent element formulation with an explicit
//! warning.
//!
//! # Solver selection and thresholds
//!
//! For a reduced system of `n` unknowns:
//!
//! * `n <= SolveOptions::max_dense_dofs` (default 256) — dense Cholesky;
//! * `n <= SolveOptions::max_direct_dofs` (default 250000) — sparse direct
//!   `L D Lᵀ` with nested-dissection ordering ([`direct::solve_ldlt`]);
//! * otherwise — Jacobi-preconditioned conjugate gradients, whose iteration
//!   count is bounded by [`solve::CG_MAX_ITERATIONS`] and reported through
//!   [`solve::solve_cg_with_stats`].
//!
//! The sparse direct solver assumes a symmetric positive definite reduced
//! matrix (all rigid-body modes constrained) and does not pivot; a
//! non-positive pivot is reported as [`SolveError::Singular`].

// The optional CubeCL GPU module must construct raw device buffer arguments;
// that is the only `unsafe` use in the crate and is documented in `gpu.rs`.
// Every other build keeps the absolute `forbid` guarantee.
#![deny(unsafe_code)]

pub mod assembly;
pub mod constraints;
pub mod contact;
pub mod direct;
pub mod dofmap;
pub mod dynamic;
pub mod elements;
pub mod expand_integration;
pub mod fluid;
pub mod frequency;
#[cfg(any(feature = "gpu", feature = "gpu-cpu"))]
pub mod gpu;
pub mod heat;
pub mod loads;
pub mod mpc;
pub mod nonlinear;
pub mod pretension;
pub mod remesh;
pub mod restart;
pub mod sensitivity;
pub mod solve;
mod spooles;
mod source_face;
pub mod sparse;
pub mod submodel;
pub mod substructure;
pub mod transform;

use ccx_model::{Model, NodalResults, Procedure, Step, StepResult};

pub use assembly::{
    AssembledSystem, assemble_external_loads, assemble_internal_force, assemble_mass,
    assemble_stiffness,
};
pub use constraints::{
    Constraints, ReducedSystem, SlaveRelation, build_constraints, build_constraints_with_equations,
};
pub use contact::{ContactRuntime, build_contact};
pub use dofmap::DofMap;
pub use dynamic::solve_dynamic_step;
pub use elements::{
    centrifugal_load, consistent_body_force, dofs_per_node, element_dofs_per_node, element_mass,
    element_pressure, element_pressure_displaced, element_results, element_stiffness,
    element_stiffness_into, is_supported, point_mass,
};
pub use fluid::{
    FluidConstantRow, FluidDeck, FluidKind, FluidMaterial, fluid_kind, solve_fluid_step,
};
pub use frequency::{
    ModeSetResult, SteadyStateFrequency, SteadyStateOptions, SteadyStateResult, solve_frequency,
    solve_steady_state_step, steady_state_frequencies,
};
pub use heat::{
    HeatStepOptions, TEMPERATURE_DOF, build_heat_model, solve_heat_step, solve_heat_step_with,
    temperature_boundaries, transient_schedule,
};
pub use loads::assemble_loads;
pub use mpc::{
    CyclicSymmetryDefinition, MpcEquation, TieDefinition, apply_cyclic_symmetry,
    apply_cyclic_symmetry_with_diameter, expand_cyclic_displacements, generate_tied_mpcs,
};
pub use nonlinear::{
    NonlinearIncrement, NonlinearOptions, NonlinearState, initial_temperatures, requires_nonlinear,
    solve_static_step_nonlinear,
};
pub use sensitivity::{
    DesignResponseRequest, DesignResponseResult, DesignVariables, SensitivityResult,
    solve_sensitivity_step,
};
pub use sparse::SparseMatrix;

/// Errors reported by the solver.
#[derive(Debug, thiserror::Error)]
pub enum SolveError {
    /// The model itself is invalid.
    #[error(transparent)]
    Model(#[from] ccx_model::ModelError),
    /// An element routine failed while assembling a load.
    #[error("element error: {0}")]
    Fem(String),
    /// The step asks for a procedure the linear solver does not implement.
    #[error("unsupported procedure {0:?}: no solver driver for this procedure")]
    UnsupportedProcedure(Procedure),
    /// No element of the model could be assembled (all unsupported/failed).
    #[error("no element of the model could be solved")]
    NoSolvableElements,
    /// An element is missing a section or the section's material.
    #[error("element {element} has no section/material assigned")]
    MissingSection { element: i32 },
    /// An element type cannot be assembled by the linear solver.
    #[error("element {element} of type {etype} is not supported by the linear solver")]
    UnsupportedElement { element: i32, etype: String },
    /// A section does not provide the data the element needs.
    #[error("element {element} has an invalid section: {detail}")]
    InvalidSection { element: i32, detail: String },
    /// A gravity load was requested but the material has no density.
    #[error("element {element} has no density for a gravity/body load")]
    MissingDensity { element: i32 },
    /// The reduced system is singular (non-positive pivot / CG breakdown).
    #[error("singular system: zero or negative pivot at reduced dof {dof}")]
    Singular { dof: usize },
    /// Two equations try to eliminate the same dof in different ways.
    #[error("conflicting multi-point constraints for dof {dof}")]
    ConflictingMpc { dof: usize },
    /// MPCs form a dependency cycle.
    #[error("cyclic multi-point constraints involving dof {dof}")]
    CyclicMpc { dof: usize },
    /// An MPC or load references something invalid.
    #[error("invalid multi-point constraint: {0}")]
    InvalidMpc(String),
    /// A load references an unknown element or has invalid data.
    #[error("invalid load: {0}")]
    InvalidLoad(String),
    /// The iterative solver exhausted its iteration budget.
    #[error(
        "conjugate gradient did not converge in {iterations} iterations (relative residual {residual:e})"
    )]
    NotConverged { iterations: usize, residual: f64 },
    /// The frequency analysis (eigenvalue core in `ccx-dynamics`) failed.
    #[error("eigenvalue analysis failed: {0}")]
    Eigen(#[from] ccx_dynamics::DynError),
    /// The heat-transfer driver failed.
    #[error("heat transfer failed: {0}")]
    Heat(#[from] ccx_heat::HeatError),
    /// The heat-transfer element routines failed.
    #[error("element {element}: {source}")]
    Thermal {
        /// Element id.
        element: i32,
        /// Underlying element error.
        #[source]
        source: ccx_thermal::ThermalError,
    },
    /// A fluid network / CFD step failed.
    #[error("fluid: {0}")]
    Fluid(String),
    /// An element type has no heat-transfer formulation.
    #[error("element {element} of type {etype} is not supported by the heat-transfer driver")]
    UnsupportedHeatElement {
        /// Element id.
        element: i32,
        /// Element type name.
        etype: String,
    },
    /// A material is missing a property the procedure needs.
    #[error("element {element} has no {name}")]
    MissingMaterialData {
        /// Element id.
        element: i32,
        /// Property name.
        name: &'static str,
    },
    /// A material property is not finite.
    #[error("element {element} has an invalid {name}: {value}")]
    InvalidMaterialData {
        /// Element id.
        element: i32,
        /// Property name.
        name: &'static str,
        /// Offending value.
        value: f64,
    },
    /// The geometry of an element is degenerate.
    #[error("element type {etype}: {detail}")]
    InvalidElementGeometry {
        /// Element type name.
        etype: String,
        /// Details.
        detail: String,
    },
    /// An option is missing or invalid.
    #[error("invalid {name}: {detail}")]
    InvalidOption {
        /// Option name.
        name: &'static str,
        /// Details.
        detail: String,
    },
    /// `*BUCKLE` is not implemented (no geometric stiffness assembly yet).
    #[error(
        "unsupported procedure Buckle: the geometric stiffness K_geo is not assembled by \
         the solver, so (K + lambda K_geo) phi = 0 cannot be formed; use *FREQUENCY for \
         a preload-free modal analysis"
    )]
    UnsupportedBuckling,
    /// An element or material has no nonlinear formulation in this wave.
    #[error("unsupported nonlinear model for element {element}: {detail}")]
    UnsupportedNonlinear {
        /// Element id.
        element: i32,
        /// Details of the unsupported feature.
        detail: String,
    },
    /// A nonlinear increment did not converge.
    #[error(
        "nonlinear increment {step}/{increment} did not converge in {iterations} iterations \
         (residual {residual:e})"
    )]
    NonlinearNotConverged {
        /// 1-based step number.
        step: usize,
        /// 1-based increment number.
        increment: usize,
        /// Iterations performed.
        iterations: usize,
        /// Final residual.
        residual: f64,
    },
    /// The dense Newton driver cannot handle the reduced system size.
    #[error(
        "nonlinear solution needs {dofs} reduced dofs; the dense nonlinear driver is limited to \
         {limit} (increase SolveOptions::max_dense_dofs)"
    )]
    NonlinearTooLarge {
        /// Reduced system size.
        dofs: usize,
        /// Configured dense limit.
        limit: usize,
    },
    /// A substructure (`*SUBSTRUCTURE GENERATE` / `*MATRIX ASSEMBLE`) failed.
    #[error("substructure: {0}")]
    Substructure(String),
    /// A submodel boundary interpolation failed.
    #[error("submodel: {0}")]
    Submodel(String),
    /// The adaptive remesh loop failed.
    #[error("remesh: {0}")]
    Remesh(String),
    /// Restart continuation failed.
    #[error("restart: {0}")]
    Restart(String),
}

/// Contact output of one converged increment (`printoutcontact.f` / FRD
/// `CONTACT` block).  The CLI converts the pair statistics into the
/// `ccx-io` writer structures.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactSnapshot {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// One entry per contact pair.
    pub pairs: Vec<ContactPairSnapshot>,
}

/// Integration-point state variables of one converged increment.
///
/// `ccx-io` has no block for `CEEQ`/`DUCT` in this wave, so the solver exposes
/// them to the CLI, which appends the `equivalent plastic strain` and
/// `ductile damage initiation` blocks to the `.dat` file
/// (`../src/printoutelem.f`, `frd.c`).
#[derive(Debug, Clone, PartialEq)]
pub struct StateVariableSnapshot {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// 0-based element index.
    pub element: usize,
    /// 0-based integration point.
    pub integration_point: usize,
    /// Equivalent plastic strain (`CEEQ`/`PE`).
    pub equivalent_plastic_strain: f64,
    /// Accumulated damage `omega_D` (`DUCT`).
    pub damage: f64,
    /// The integration point's element was deactivated by damage
    /// (`ipkon(i) = -ipkon(i) - 2` in `../src/calcdamage.f`).
    pub failed: bool,
}

/// Output of one contact pair.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactPairSnapshot {
    /// `SLAVE=` surface name.
    pub slave: String,
    /// `MASTER=` surface name.
    pub master: String,
    /// Integrated statistics and nodal values.
    pub output: ccx_contact::PairContactOutput,
}

/// CFD output of one solved increment, kept for the `VSTRES`/`TURB3DF` FRD
/// blocks (`ccx_io::FrdExtraResult`).
#[derive(Debug, Clone, PartialEq)]
pub struct CfdSnapshot {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// Nodal viscous stress `[sxx, syy, szz, sxy, syz, szx]`.
    pub stress: Vec<[f64; 6]>,
    /// Integration-point viscous stress (`SVF`, `CfdStressPoint` order).
    pub stress_points: Vec<ccx_cfd::CfdStressPoint>,
    /// Turbulence fields; `None` for a laminar run.
    pub turbulence: Option<ccx_cfd::CfdTurbulence>,
}

/// Element internal (`ELSE`) and kinetic (`ELKE`) energies of one result.
pub fn element_energy_output(model: &Model, result: &StepResult) -> Vec<(usize, f64, f64)> {
    nonlinear::element_energies_from_result(model, result)
}

/// Results of a complete job (all steps of a [`Model`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JobResults {
    /// One entry per solved increment (static, heat, dynamic).
    pub steps: Vec<StepResult>,
    /// One entry per `*FREQUENCY` step.
    pub modes: Vec<ModeSetResult>,
    /// Newton iteration count and residual of every increment (for `.cvg`).
    pub convergence: Vec<IncrementConvergence>,
    /// One entry per `*STEADY STATE DYNAMICS` step.
    pub harmonic: Vec<frequency::SteadyStateResult>,
    /// Contact output of every converged increment with contact.
    pub contact: Vec<ContactSnapshot>,
    /// Integration-point plastic strain and damage of every converged
    /// increment.
    pub state_variables: Vec<StateVariableSnapshot>,
    /// One entry per `*SENSITIVITY` step.
    pub sensitivity: Vec<sensitivity::SensitivityResult>,
    /// CFD stress/turbulence of every solved CFD increment.
    pub cfd: Vec<CfdSnapshot>,
}

/// Convergence record of one increment, used to write `.cvg` and `.sta`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IncrementConvergence {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Newton iterations (1 for a linear solve).
    pub iterations: usize,
    /// Final residual infinity norm.
    pub residual: f64,
    /// Time increment `dt`.
    pub time_increment: f64,
}

/// Solve every step of a model according to its procedure.
///
/// This is the dispatcher used by the CLI: `*STATIC` increments, `*HEAT
/// TRANSFER`, `*FREQUENCY` and `*DYNAMIC` are handled; `*BUCKLE` and every
/// other procedure return [`SolveError::UnsupportedProcedure`] (or the more
/// specific [`SolveError::UnsupportedBuckling`]).  Times accumulate across
/// steps, so `time` is the total time of the analysis.
pub fn solve_procedures(model: &Model, opts: &SolveOptions) -> Result<JobResults, SolveError> {
    solve_procedures_with_fluid(model, opts, None)
}

/// One `*BOUNDARY, FIXED` entry: the dofs are held at the value of the
/// previous step (`bounadd.f`: `val = vold(i,node)` instead of the data-line
/// value).  `first_dof`/`last_dof` are 0-based.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FixedBoundary {
    /// 0-based step index.
    pub step: usize,
    /// Global node index.
    pub node: usize,
    pub first_dof: usize,
    pub last_dof: usize,
}

/// Solve every step, using the fluid deck data and the `*BOUNDARY, FIXED`
/// entries of the raw deck.
pub fn solve_procedures_with_fluid_and_fixed(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    fixed: &[FixedBoundary],
) -> Result<JobResults, SolveError> {
    let extras = DeckExtras {
        fixed: fixed.to_vec(),
        ..DeckExtras::default()
    };
    solve_procedures_with_extras(model, opts, deck, &extras)
}

/// `*STATIC` data line (`../src/statics.f`), recovered from the raw deck.
///
/// `ccx-model` keeps only the step period (`tper`), not the initial increment
/// `tinc` or the `DIRECT` flag.  The nonlinear driver needs them to reproduce
/// the fixed (direct) or automatic increment schedule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StaticSchedule {
    /// Initial increment `tinc`.
    pub initial: f64,
    /// Step period `tper` (0 means the model period).
    pub period: f64,
    pub min_increment: f64,
    pub max_increment: f64,
    pub direct: bool,
}

/// Controls recovered from the raw deck that `ccx-model` does not store.
///
/// `ccx-input` owns the model representation; the CLI recovers these cards
/// from the text (the same pattern as `*BOUNDARY, FIXED`) and passes them to
/// the solver without editing the parser:
///
/// * `*HEAT TRANSFER, TIME RESET` ([`heat::HeatStepOptions`]);
/// * `*CYCLIC SYMMETRY MODEL` ([`mpc::CyclicSymmetryDefinition`]);
/// * `*STEADY STATE DYNAMICS` ([`frequency::SteadyStateOptions`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DeckExtras {
    /// `*BOUNDARY, FIXED` entries (`bounadd.f`).
    pub fixed: Vec<FixedBoundary>,
    /// Per-step `*STATIC` data lines (`tinc, tper, tmin, tmax, DIRECT`).
    pub static_schedule: Vec<Option<StaticSchedule>>,
    /// Per-step `*HEAT TRANSFER` controls.
    pub heat: Vec<heat::HeatStepOptions>,
    /// `*CYCLIC SYMMETRY MODEL` definitions, in deck order.
    pub cyclic: Vec<mpc::CyclicSymmetryDefinition>,
    /// Per-step `*STEADY STATE DYNAMICS` requests.
    pub steady_state: Vec<Option<frequency::SteadyStateOptions>>,
    /// `*DESIGN VARIABLES` (`TYPE=COORDINATE`), recovered from the raw deck.
    pub design_variables: Option<sensitivity::DesignVariables>,
    /// Per-step `*DESIGN RESPONSE` lists of a `*SENSITIVITY` step.
    pub sensitivity: Vec<Option<Vec<sensitivity::DesignResponseRequest>>>,
}

/// Solve every step with the raw-deck controls of [`DeckExtras`].
pub fn solve_procedures_with_extras(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
) -> Result<JobResults, SolveError> {
    solve_procedures_resumed(model, opts, deck, extras, None)
}

/// Continue a job from a stored restart state (`*RESTART, READ`).
///
/// `resume.start_step` steps of `model` are already solved; the returned
/// [`JobResults::steps`] contains those stored results followed by the newly
/// solved increments, so callers can either write the whole history or only
/// the continuation (every result with `step >= resume.start_step`).
pub fn solve_procedures_from_restart(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
    resume: &restart::ResumeState,
) -> Result<JobResults, SolveError> {
    solve_procedures_resumed(model, opts, deck, extras, Some(resume))
}

fn solve_procedures_resumed(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
    resume: Option<&restart::ResumeState>,
) -> Result<JobResults, SolveError> {
    if let Some((expanded, job)) = try_expanded_solution(model, opts, deck, extras, resume) {
        return Ok(expand_integration::recover_job(model, &expanded, &job));
    }
    solve_procedures_direct(model, opts, deck, extras, resume)
}

/// Solve every step and, when the 1-D/2-D expansion was used, also return the
/// expanded model so an output writer can use its node/element numbering and
/// its exact solid integration-point results.
///
/// The [`JobResults`] are indexed by the returned expanded model when it is
/// `Some`; otherwise they are indexed by `model` exactly as before.
pub fn solve_procedures_with_extras_expanded(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
) -> Result<(Option<ccx_expand::ExpandedModel>, JobResults), SolveError> {
    if let Some((expanded, job)) = try_expanded_solution(model, opts, deck, extras, None) {
        return Ok((Some(expanded), job));
    }
    Ok((
        None,
        solve_procedures_direct(model, opts, deck, extras, None)?,
    ))
}

/// Expand and solve the model when the expansion is enabled and safe.
///
/// `None` means "use the equivalent-element path": the model has no 1-D/2-D
/// elements, a step is not static, the model carries an import that
/// `ccx-expand` cannot regenerate, or the expanded solve failed.  Every
/// fallback prints a precise warning.
/// Natural coordinates of a point in a 20-node brick (`shape20h`).
fn hex20_natural_coords(coords: &[[f64; 3]; 20], target: [f64; 3]) -> Option<[f64; 3]> {
    let mut q = [0.0_f64; 3];
    for _ in 0..24 {
        let values = ccx_fem::shape_functions(ccx_fem::ShapeKind::Hex20, q[0], q[1], q[2]);
        if values.n.len() != 20 || values.d.len() != 20 {
            return None;
        }
        let mut pos = [0.0_f64; 3];
        let mut jac = [[0.0_f64; 3]; 3];
        for a in 0..20 {
            for i in 0..3 {
                pos[i] += values.n[a] * coords[a][i];
                for k in 0..3 {
                    jac[i][k] += coords[a][i] * values.d[a][k];
                }
            }
        }
        let residual = [pos[0] - target[0], pos[1] - target[1], pos[2] - target[2]];
        let inverse = ccx_model::inv3(jac)?;
        let delta = [
            inverse[0][0] * residual[0] + inverse[0][1] * residual[1] + inverse[0][2] * residual[2],
            inverse[1][0] * residual[0] + inverse[1][1] * residual[1] + inverse[1][2] * residual[2],
            inverse[2][0] * residual[0] + inverse[2][1] * residual[1] + inverse[2][2] * residual[2],
        ];
        for k in 0..3 {
            q[k] -= delta[k];
        }
        if delta.iter().all(|v| v.abs() < 1.0e-11) {
            return Some(q);
        }
    }
    None
}

/// Complete the rigid through-thickness link of composite-shell layer nodes.
///
/// `ccx-expand` creates one brick per layer with separate node sets and emits
/// the kinematic tie `u_layer = u_ref + omega x r` into `ExpandedModel::mpc`.
/// Its composite group pass only emitted the constraint for nodes that also
/// carry a knot or a boundary condition, leaving the interior layer nodes
/// unconnected (the second layer brick then solves with zero load and zero
/// displacement), and it omitted the cross-section expansion dof of
/// `../src/knotmpc.f` (`idim=1` line knot).  Without that dof the whole
/// thickness is constrained to zero normal strain, which over-stiffens the
/// plate and creates a spurious in-plane `szz = nu*(sxx+syy)`.
///
/// This solver-side completion rebuilds all composite-shell knot equations
/// (reusing the rotational nodes and boundary conditions `ccx-expand`
/// allocated), adding one expansion node per source node with the
/// `src/knotmpc.f` coefficients, and the drilling constraint `n . omega = 0`.
/// The writer/mapping stays untouched.
fn complete_composite_shell_mpcs(original: &Model, expanded: &mut ccx_expand::ExpandedModel) {
    let composite_groups: Vec<usize> = expanded
        .groups
        .iter()
        .enumerate()
        .filter(|(_, group)| group.composite && group.kind == ccx_expand::ExpansionKind::Shell)
        .map(|(index, _)| index)
        .collect();
    if composite_groups.is_empty() {
        return;
    }
    // Groups that `ccx-expand` gave a knot carry a boundary condition or a
    // multi-normal junction.  Their rigid through-thickness link is kept
    // (with the `knotmpc.f` expansion dof).  Interior single-normal groups
    // are left to the synthetic single-brick 3-D unknowns so the brick can
    // warp/contract through the thickness as in `e_c3d.f`.
    let rigid_groups: Vec<usize> = composite_groups
        .iter()
        .copied()
        .filter(|&index| expanded.groups[index].knot.is_some())
        .collect();
    let rigid_sources: std::collections::BTreeSet<usize> = rigid_groups
        .iter()
        .map(|&index| expanded.groups[index].source_node)
        .collect();
    let mut rigid_nodes = Vec::new();

    let mut layer_or_rot = Vec::new();
    let mut composite_scope = Vec::new();
    for &group_index in &composite_groups {
        let group = &expanded.groups[group_index];
        if let Some(&reference) = expanded.model.node_map.get(&group.reference_node) {
            composite_scope.push(reference);
        }
        let layers = group.nodes.len().saturating_sub(3) / 3;
        for layer in 0..layers {
            for k in 0..3 {
                if let Some(&id) = group.nodes.get(3 + 3 * layer + k)
                    && let Some(&node) = expanded.model.node_map.get(&id)
                {
                    layer_or_rot.push(node);
                    composite_scope.push(node);
                    if rigid_sources.contains(&group.source_node) {
                        rigid_nodes.push(node);
                    }
                }
            }
        }
        if let Some(knot) = &group.knot {
            if let Some(&node) = expanded.model.node_map.get(&knot.rotational_node) {
                layer_or_rot.push(node);
                composite_scope.push(node);
            }
            if knot.expansion_node != 0
                && let Some(&node) = expanded.model.node_map.get(&knot.expansion_node)
            {
                composite_scope.push(node);
            }
        }
    }
    layer_or_rot.sort_unstable();
    layer_or_rot.dedup();
    composite_scope.sort_unstable();
    composite_scope.dedup();
    rigid_nodes.sort_unstable();
    rigid_nodes.dedup();
    let is_old_composite_equation = |equation: &ccx_model::Equation| -> bool {
        !equation.terms.is_empty()
            && equation
                .terms
                .iter()
                .all(|term| composite_scope.binary_search(&term.node).is_ok())
            && equation
                .terms
                .iter()
                .any(|term| layer_or_rot.binary_search(&term.node).is_ok())
    };
    expanded
        .mpc
        .retain(|equation| !is_old_composite_equation(equation));
    expanded
        .model
        .initial_equations
        .retain(|equation| !is_old_composite_equation(equation));
    for step in &mut expanded.model.steps {
        step.equations
            .retain(|equation| !is_old_composite_equation(equation));
    }

    let mut by_source: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for &group_index in &rigid_groups {
        by_source
            .entry(expanded.groups[group_index].source_node)
            .or_default()
            .push(group_index);
    }
    let mut next_id = expanded
        .model
        .nodes
        .iter()
        .map(|node| node.id)
        .max()
        .unwrap_or(0)
        + 1;
    let mut generated = Vec::new();
    for (source_node, group_indices) in by_source {
        let reference_id = expanded.groups[group_indices[0]].reference_node;
        let reference = if let Some(&index) = expanded.model.node_map.get(&reference_id) {
            index
        } else {
            let Some(source) = original.nodes.get(source_node) else {
                continue;
            };
            match expanded.model.add_node(source.id, source.x) {
                Ok(index) => index,
                Err(_) => continue,
            }
        };
        let reference_x = expanded.model.nodes[reference].x;
        let existing_rot = group_indices.iter().find_map(|&index| {
            expanded.groups[index]
                .knot
                .as_ref()
                .map(|knot| knot.rotational_node)
        });
        let (rotational_id, rotational) = match existing_rot
            .and_then(|id| expanded.model.node_map.get(&id).copied().map(|i| (id, i)))
        {
            Some(pair) => pair,
            None => {
                let id = next_id;
                next_id += 1;
                match expanded.model.add_node(id, [0.0, 0.0, 0.0]) {
                    Ok(index) => (id, index),
                    Err(_) => continue,
                }
            }
        };
        let expansion_id = match group_indices.iter().find_map(|&index| {
            expanded.groups[index]
                .knot
                .as_ref()
                .map(|knot| knot.expansion_node)
                .filter(|&id| id != 0)
        }) {
            Some(id) => id,
            None => {
                let id = next_id;
                next_id += 1;
                if expanded.model.add_node(id, [0.0, 0.0, 0.0]).is_err() {
                    continue;
                }
                id
            }
        };
        let expansion = match expanded.model.node_map.get(&expansion_id) {
            Some(&index) => index,
            None => continue,
        };
        let mut layer_nodes = Vec::new();
        let mut normal = [0.0_f64; 3];
        let mut have_normal = false;
        for &group_index in &group_indices {
            let group = expanded.groups[group_index].clone();
            if !have_normal {
                normal = group.normal;
                have_normal = true;
            }
            let layers = group.nodes.len().saturating_sub(3) / 3;
            for layer in 0..layers {
                for k in 0..3 {
                    if let Some(&id) = group.nodes.get(3 + 3 * layer + k)
                        && let Some(&node) = expanded.model.node_map.get(&id)
                    {
                        layer_nodes.push(node);
                    }
                }
            }
        }
        layer_nodes.sort_unstable();
        layer_nodes.dedup();
        for &node in &layer_nodes {
            let x = expanded.model.nodes[node].x;
            let r = [
                x[0] - reference_x[0],
                x[1] - reference_x[1],
                x[2] - reference_x[2],
            ];
            for dof in 0..3usize {
                let coeff = match dof {
                    0 => [0.0, r[2], -r[1]],
                    1 => [-r[2], 0.0, r[0]],
                    _ => [r[1], -r[0], 0.0],
                };
                let mut terms = vec![
                    ccx_model::MpcTerm {
                        node,
                        dof,
                        coef: 1.0,
                    },
                    ccx_model::MpcTerm {
                        node: reference,
                        dof,
                        coef: -1.0,
                    },
                ];
                for (m, &value) in coeff.iter().enumerate() {
                    if value != 0.0 {
                        terms.push(ccx_model::MpcTerm {
                            node: rotational,
                            dof: m,
                            coef: -value,
                        });
                    }
                }
                if r[dof] != 0.0 {
                    terms.push(ccx_model::MpcTerm {
                        node: expansion,
                        dof: 0,
                        coef: -r[dof],
                    });
                }
                generated.push(ccx_model::Equation { terms });
            }
        }
        let mut imax = 0usize;
        for component in 1..3 {
            if normal[component].abs() > normal[imax].abs() {
                imax = component;
            }
        }
        if normal[imax].abs() > 1.0e-12 {
            let mut terms = vec![ccx_model::MpcTerm {
                node: rotational,
                dof: imax,
                coef: normal[imax],
            }];
            for (component, &value) in normal.iter().enumerate() {
                if component != imax && value != 0.0 {
                    terms.push(ccx_model::MpcTerm {
                        node: rotational,
                        dof: component,
                        coef: value,
                    });
                }
            }
            generated.push(ccx_model::Equation { terms });
        }
        let knot = ccx_expand::Knot {
            dimension: ccx_expand::KnotDimension::Line,
            rotational_node: rotational_id,
            expansion_node: expansion_id,
            spc_nodes: Vec::new(),
        };
        for &group_index in &group_indices {
            expanded.groups[group_index].knot = Some(knot.clone());
        }
    }

    // Tie every remaining layer node to the synthetic single-brick field via
    // the 20-node shape-function interpolation, so the layer bricks (zero
    // stiffness, kept for `l_results`) follow the 3-D solution without
    // over-constraining the interior.
    let mut synthetic_by_source: std::collections::BTreeMap<usize, usize> =
        std::collections::BTreeMap::new();
    let mut synthetic_nodes = std::collections::BTreeSet::new();
    for (&slot, origin) in &expanded.model.expansion_origins {
        if origin.provenance == ccx_model::ExpansionProvenance::Shell && origin.thickness < 0.0 {
            synthetic_by_source.insert(origin.source_element, slot);
            if let Some(element) = expanded.model.elements.get(slot) {
                for &node in &element.nodes {
                    synthetic_nodes.insert(node);
                }
            }
        }
    }
    let mut processed = std::collections::BTreeSet::new();
    for (&slot, origin) in &expanded.model.expansion_origins {
        if origin.provenance != ccx_model::ExpansionProvenance::Shell || origin.thickness <= 0.0 {
            continue;
        }
        let Some(&synthetic_slot) = synthetic_by_source.get(&origin.source_element) else {
            continue;
        };
        let Some(synthetic_element) = expanded.model.elements.get(synthetic_slot) else {
            continue;
        };
        if synthetic_element.nodes.len() != 20 {
            continue;
        }
        let mut coords = [[0.0_f64; 3]; 20];
        for (index, &node) in synthetic_element.nodes.iter().enumerate() {
            let Some(element_node) = expanded.model.nodes.get(node) else {
                continue;
            };
            coords[index] = element_node.x;
        }
        let synthetic_terms = synthetic_element.nodes.clone();
        let Some(layer_element) = expanded.model.elements.get(slot) else {
            continue;
        };
        for &node in &layer_element.nodes {
            if synthetic_nodes.contains(&node)
                || rigid_nodes.binary_search(&node).is_ok()
                || !processed.insert(node)
            {
                continue;
            }
            let Some(x) = expanded.model.nodes.get(node).map(|n| n.x) else {
                continue;
            };
            let Some(natural) = hex20_natural_coords(&coords, x) else {
                continue;
            };
            let values = ccx_fem::shape_functions(
                ccx_fem::ShapeKind::Hex20,
                natural[0],
                natural[1],
                natural[2],
            );
            if values.n.len() != 20 {
                continue;
            }
            for dof in 0..3usize {
                let mut terms = vec![ccx_model::MpcTerm {
                    node,
                    dof,
                    coef: 1.0,
                }];
                for (a, &master) in synthetic_terms.iter().enumerate() {
                    let n = values.n[a];
                    if n.abs() > 1.0e-14 {
                        terms.push(ccx_model::MpcTerm {
                            node: master,
                            dof,
                            coef: -n,
                        });
                    }
                }
                generated.push(ccx_model::Equation { terms });
            }
        }
    }

    if generated.is_empty() {
        return;
    }
    expanded.mpc.extend(generated.iter().cloned());
    expanded
        .model
        .initial_equations
        .extend(generated.iter().cloned());
    for step in &mut expanded.model.steps {
        step.equations.extend(generated.iter().cloned());
    }
}

/// Bookkeeping needed to remove the solver-only composite bricks after the
/// solve, before the expanded model reaches the writers.
struct CompositeBrickCleanup {
    old_elements: usize,
    old_sections: usize,
    removed_element_ids: Vec<i32>,
}

/// Append one synthetic full-thickness `C3D20R` brick per composite `S8R`
/// source element.
///
/// `ccx-expand` builds one brick per layer; CalculiX expands the same shell
/// into a single `C3D20RLC` brick and integrates `8` points per layer over
/// its thickness (`../src/gen3dfrom2d.f`, `src/e_c3d.f`).  The synthetic
/// brick uses the outer faces of the first/last layer and the mid-thickness
/// corner nodes (which exist as layer-interface nodes), so it has the exact
/// `C3D20RLC` geometry.  The layer bricks are kept for the per-layer `l_results`
/// output but their stiffness becomes zero while the synthetic brick is present.
fn add_composite_shell_bricks(expanded: &mut ccx_expand::ExpandedModel) -> CompositeBrickCleanup {
    let old_elements = expanded.model.elements.len();
    let old_sections = expanded.model.sections.len();
    let mut removed_element_ids = Vec::new();
    let mut next_element_id = expanded
        .model
        .elements
        .iter()
        .map(|element| element.id)
        .max()
        .unwrap_or(0)
        + 1;
    let sources: Vec<Vec<usize>> = expanded
        .mapping
        .element
        .iter()
        .map(|mapping| {
            if mapping.kind == Some(ccx_expand::ExpansionKind::Shell) && mapping.expanded.len() > 1
            {
                mapping.expanded.clone()
            } else {
                Vec::new()
            }
        })
        .collect();
    let mut additions: Vec<(
        i32,
        Vec<usize>,
        ccx_model::Section,
        ccx_model::ExpansionOrigin,
    )> = Vec::new();
    for slots in sources {
        if slots.is_empty() {
            continue;
        }
        if slots.iter().any(|&slot| {
            expanded.model.elements.get(slot).is_none_or(|element| {
                element.etype != ccx_model::ElementType::C3D20R || element.nodes.len() != 20
            })
        }) {
            continue;
        }
        let first = expanded.model.elements[slots[0]].nodes.clone();
        let last = expanded.model.elements[*slots.last().expect("non-empty")]
            .nodes
            .clone();
        let mut nodes20 = Vec::with_capacity(20);
        nodes20.extend_from_slice(&first[0..4]); // bottom corners
        nodes20.extend_from_slice(&last[4..8]); // top corners
        nodes20.extend_from_slice(&first[8..12]); // bottom edge midpoints
        nodes20.extend_from_slice(&last[12..16]); // top edge midpoints
        let mut total = 0.0;
        let mut source_element = 0usize;
        let mut normal = [0.0; 3];
        let mut offset = 0.0;
        let mut have_origin = false;
        for &slot in &slots {
            if let Some(origin) = expanded.model.expansion_origins.get(&slot)
                && origin.provenance == ccx_model::ExpansionProvenance::Shell
                && origin.thickness > 0.0
            {
                total += origin.thickness;
                if !have_origin {
                    source_element = origin.source_element;
                    normal = origin.normal.unwrap_or([0.0, 0.0, 1.0]);
                    offset = origin.offset;
                    have_origin = true;
                }
            }
        }
        if !have_origin || total <= 0.0 {
            continue;
        }
        let tolerance = 1.0e-7 * total.max(1.0);
        let mut valid = true;
        for local in 0..4 {
            let a = expanded.model.nodes[first[local]].x;
            let b = expanded.model.nodes[last[4 + local]].x;
            let midpoint = [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ];
            let mut found = None;
            'search: for &slot in &slots {
                for &node in &expanded.model.elements[slot].nodes {
                    let x = expanded.model.nodes[node].x;
                    let d2 = (x[0] - midpoint[0]).powi(2)
                        + (x[1] - midpoint[1]).powi(2)
                        + (x[2] - midpoint[2]).powi(2);
                    if d2 <= tolerance * tolerance {
                        found = Some(node);
                        break 'search;
                    }
                }
            }
            let Some(node) = found else {
                valid = false;
                break;
            };
            nodes20.push(node);
        }
        if !valid {
            continue;
        }
        let mut unique = nodes20.clone();
        unique.sort_unstable();
        unique.dedup();
        if unique.len() != 20 {
            continue;
        }
        let Some(first_section) = expanded.model.section_of(slots[0]) else {
            continue;
        };
        let mut section = expanded.model.sections[first_section].clone();
        match &mut section {
            ccx_model::Section::Solid { elements, .. } => {
                *elements = vec![old_elements + additions.len()]
            }
            _ => continue,
        }
        let origin = ccx_model::ExpansionOrigin {
            provenance: ccx_model::ExpansionProvenance::Shell,
            source_element,
            thickness: -1.0,
            normal: Some(normal),
            offset,
        };
        additions.push((next_element_id, nodes20, section, origin));
        next_element_id += 1;
    }
    for (offset, (id, nodes, section, origin)) in additions.into_iter().enumerate() {
        let slot = expanded.model.elements.len();
        expanded.model.elements.push(ccx_model::Element {
            id,
            etype: ccx_model::ElementType::C3D20R,
            nodes,
            elset: None,
        });
        expanded.model.element_map.insert(id, slot);
        expanded.model.sections.push(section);
        expanded.model.expansion_origins.insert(slot, origin);
        debug_assert_eq!(slot, old_elements + offset);
        removed_element_ids.push(id);
    }
    CompositeBrickCleanup {
        old_elements,
        old_sections,
        removed_element_ids,
    }
}

fn remove_composite_shell_bricks(
    expanded: &mut ccx_expand::ExpandedModel,
    cleanup: CompositeBrickCleanup,
) {
    for id in cleanup.removed_element_ids {
        expanded.model.element_map.remove(&id);
    }
    expanded.model.elements.truncate(cleanup.old_elements);
    expanded.model.sections.truncate(cleanup.old_sections);
    expanded
        .model
        .expansion_origins
        .retain(|slot, _| *slot < cleanup.old_elements);
}

/// Re-map pressures of per-layer composite-shell expansions to the outer
/// face matching the source shell `P` convention (`P1` -> face 1 of the
/// bottom/first layer).  `ccx-expand` maps the parser's `ShellFace(1)` onto
/// face `S2` of the last layer, flipping the pressure direction; swapping
/// the layer and face restores the reference load vector.
fn normalize_composite_shell_pressures(expanded: &mut ccx_expand::ExpandedModel) {
    for step in &mut expanded.model.steps {
        for dload in &mut step.dload {
            let ccx_model::Dload::Pressure { faces, .. } = dload else {
                continue;
            };
            for (element, face) in faces.iter_mut() {
                let Some(origin) = expanded.model.expansion_origins.get(element).cloned() else {
                    continue;
                };
                if origin.provenance != ccx_model::ExpansionProvenance::Shell {
                    continue;
                }
                let Some(mapping) = expanded.mapping.element.get(origin.source_element) else {
                    continue;
                };
                if mapping.expanded.len() <= 1 {
                    continue;
                }
                let first = mapping.expanded[0];
                let last = *mapping.expanded.last().unwrap_or(&first);
                if *face == ccx_model::FaceLabel::S(2) && *element == last {
                    *element = first;
                    *face = ccx_model::FaceLabel::S(1);
                } else if *face == ccx_model::FaceLabel::S(1) && *element == first {
                    *element = last;
                    *face = ccx_model::FaceLabel::S(2);
                }
            }
        }
    }
}

fn try_expanded_solution(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
    resume: Option<&restart::ResumeState>,
) -> Option<(ccx_expand::ExpandedModel, JobResults)> {
    if !opts.expand_1d2d
        || resume.is_some()
        || !expand_integration::has_expandable_elements(model)
        || !expand_integration::static_only(model)
    {
        return None;
    }
    if let Some(reason) = expand_integration::unsupported_reason(model) {
        eprintln!(
            "ccx-rs: warning: {reason}: using the equivalent-element path instead of \
             the expanded-solid formulation"
        );
        return None;
    }
    let mut expanded = match ccx_expand::expand(model) {
        Ok(expanded) => expanded,
        Err(error) => {
            eprintln!(
                "ccx-rs: warning: 1-D/2-D expansion failed ({error}); using the \
                 equivalent-element path"
            );
            return None;
        }
    };
    for warning in &expanded.warnings {
        eprintln!("ccx-rs: warning: expansion: {warning}");
    }
    expand_integration::prepare_expanded_model(&mut expanded);
    normalize_composite_shell_pressures(&mut expanded);
    let composite_cleanup = add_composite_shell_bricks(&mut expanded);
    complete_composite_shell_mpcs(model, &mut expanded);
    let synthetic_limit = composite_cleanup.old_elements;
    let expanded_opts = *opts;
    let mut expanded_extras = extras.clone();
    expanded_extras.fixed =
        expand_integration::map_fixed_boundaries(model, &expanded, &extras.fixed);
    match solve_procedures_direct(
        &expanded.model,
        &expanded_opts,
        deck,
        &expanded_extras,
        None,
    ) {
        Ok(mut job) => {
            remove_composite_shell_bricks(&mut expanded, composite_cleanup);
            for step in &mut job.steps {
                step.elements
                    .retain(|result| result.element < synthetic_limit);
            }
            Some((expanded, job))
        }
        Err(error) => {
            remove_composite_shell_bricks(&mut expanded, composite_cleanup);
            eprintln!(
                "ccx-rs: warning: expanded-solid solve failed ({error}); \
                 falling back to the equivalent-element path"
            );
            None
        }
    }
}

fn solve_procedures_direct(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
    extras: &DeckExtras,
    resume: Option<&restart::ResumeState>,
) -> Result<JobResults, SolveError> {
    let fixed = &extras.fixed;
    validate_model(model)?;
    // `*PRE-TENSION SECTION` cuts the mesh; the duplicated nodes exist for
    // every step, so the expansion is done once for the whole job.
    let expanded = pretension::expand_model(model)?;
    let base: &Model = expanded.as_ref().map_or(model, |model| model);
    if expanded.is_some() {
        validate_model(base)?;
    }
    // `*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX`: generate the phase-shifted
    // coupling for the selected nodal diameter before the step loop.  The
    // parser now exposes the card; decks without it keep the previous path.
    let cyclic_model = base
        .steps
        .iter()
        .find_map(|step| step.cyclic_mode_selection.map(|selection| selection.nmin))
        .filter(|_| !extras.cyclic.is_empty())
        .map(|diameter| {
            let mut model = base.clone();
            if let Err(error) =
                mpc::apply_cyclic_symmetry_with_diameter(&mut model, &extras.cyclic, diameter)
            {
                eprintln!("ccx-rs: warning: cyclic symmetry: {error}");
            }
            model
        });
    let base: &Model = cyclic_model.as_ref().unwrap_or(base);
    let initial = initial_temperatures(base);
    let dofmap = DofMap::build(base);
    let start_step = resume.map_or(0, |state| state.start_step.min(base.steps.len()));
    let (mut time, mut temperatures, mut displacements) = match resume {
        Some(state) => (
            state.start_time,
            restart::seed_temperatures(base, &state.results, &initial),
            restart::seed_displacements(base, &state.results),
        ),
        None => (0.0, initial.clone(), vec![0.0; dofmap.ndof]),
    };
    let mut job = JobResults::default();
    if let Some(state) = resume {
        job.steps = state.results.clone();
    }
    let mut integration_state = NonlinearState::default();
    let mut dynamic_state: Option<dynamic::DynamicState> = None;
    let empty_deck = FluidDeck::default();
    let deck = deck.unwrap_or(&empty_deck);
    let fluid = fluid::fluid_kind(base);
    for (step_index, step) in base.steps.iter().enumerate() {
        if step_index < start_step {
            continue;
        }

        let step_model_cow = model_for_step(base, step_index);
        let fixed_step = fixed.iter().any(|entry| entry.step == step_index);
        let fixed_model = if fixed_step {
            let mut model = step_model_cow.clone().into_owned();
            apply_fixed_boundaries(&mut model, step_index, fixed, &dofmap, &displacements);
            Some(model)
        } else {
            None
        };
        let step_model: &Model = match &fixed_model {
            Some(model) => model,
            None => step_model_cow.as_ref(),
        };
        if let Some(Some(responses)) = extras.sensitivity.get(step_index) {
            // `*SENSITIVITY` (`../src/sensitivitys.f`): no equation is
            // solved; the response gradients are computed from the previous
            // step's converged solution.
            let design =
                extras
                    .design_variables
                    .as_ref()
                    .ok_or_else(|| SolveError::InvalidOption {
                        name: "*SENSITIVITY",
                        detail: "no *DESIGN VARIABLES definition".to_string(),
                    })?;
            let previous = job
                .steps
                .iter()
                .rev()
                .find(|result| result.step < step_index)
                .ok_or_else(|| SolveError::InvalidOption {
                    name: "*SENSITIVITY",
                    detail: "no previous *STATIC step with results".to_string(),
                })?;
            let result = sensitivity::solve_sensitivity_step(
                base, step_index, design, responses, previous, opts,
            )?;
            job.sensitivity.push(result);
            time += step_period(step);
            continue;
        }
        if step.no_analysis {
            // `*NO ANALYSIS` (`../src/noanalysiss.f`): no equation is solved;
            // the step still advances the time and writes its `S T E P`
            // header in the `.dat` file.
            time += step_period(step);
            continue;
        }
        if let Some(Some(steady)) = extras.steady_state.get(step_index) {
            // `*STEADY STATE DYNAMICS` (`src/steadystate.c`): modal response
            // at the requested excitation frequencies, using the most recent
            // preceding `*FREQUENCY` step.
            let modes = job
                .modes
                .iter()
                .rev()
                .find(|set| set.step < step_index)
                .ok_or_else(|| SolveError::InvalidOption {
                    name: "*STEADY STATE DYNAMICS",
                    detail: "no preceding *FREQUENCY step with stored modes".to_string(),
                })?;
            let result = frequency::solve_steady_state_step(step_model, step_index, steady, modes)?;
            job.harmonic.push(result);
            continue;
        }
        if let Some(kind) = fluid {
            // Network and CFD steps ignore the structural `Procedure`; the
            // deck uses `*HEAT TRANSFER, STEADY STATE` or the unknown `*CFD`
            // keyword for them.
            let (results, cfd) =
                fluid::solve_fluid_step_detailed(step_model, step_index, time, deck)?;
            let cfd_time = time + step_period(step);
            time += step_period(step);
            if let Some(cfd) = cfd {
                job.cfd.push(CfdSnapshot {
                    step: step_index,
                    increment: 1,
                    time: cfd_time,
                    stress: cfd.stress,
                    stress_points: cfd.stress_points,
                    turbulence: cfd.turbulence,
                });
            }
            push_linear_convergence(&mut job.convergence, step_index, &results);
            job.steps.extend(results);
            let _ = kind;
            continue;
        }
        if let Some(complex) = &step.complex_frequency {
            // `*COMPLEX FREQUENCY`: the parser marks the step as `Other`.
            // Run the symmetric modal fallback for now (the gyroscopic
            // quadratic pencil is not yet wired to the output layer).
            let modes = frequency::solve_complex_frequency_fallback(
                step_model,
                step_index,
                complex.nev,
                opts,
            )?;
            job.modes.push(modes);
            time += step_period(step);
            continue;
        }
        match step.procedure {
            Procedure::Static => {
                let results = solve_static_step_with_temperature(
                    step_model,
                    step_index,
                    time,
                    &initial,
                    &mut temperatures,
                    &mut displacements,
                    &mut integration_state,
                    opts,
                    Some(&mut job.convergence),
                    extras.static_schedule.get(step_index).copied().flatten(),
                )?;
                update_displacements(&mut displacements, &dofmap, &results);
                time += step_period(step);
                job.steps.extend(results);
            }
            Procedure::HeatTransfer => {
                let heat_controls = extras.heat.get(step_index).copied().unwrap_or_default();
                let results =
                    heat::solve_heat_step_with(step_model, step_index, time, heat_controls)?;
                time += step_period(step);
                push_linear_convergence(&mut job.convergence, step_index, &results);
                job.steps.extend(results);
            }
            Procedure::Dynamic => {
                // A `*DYNAMIC` step inherits the displacement of the preceding
                // static step (`nonlingeo.c` starts from `vold`); the previous
                // `DynamicState` only exists for an earlier dynamic step.
                let seeded;
                let previous = if let Some(state) = dynamic_state.as_ref() {
                    state
                } else {
                    // The source carries the element internal energy `ener`
                    // across steps (`nonlingeo.c` line 855) while the
                    // increment initial strain/stress start from zero, so the
                    // first dynamic output adds the static-step energy density
                    // to the current explicit energy.
                    let energy_offset = job
                        .steps
                        .iter()
                        .rev()
                        .find(|result| result.step < step_index)
                        .map(|result| {
                            result
                                .elements
                                .iter()
                                .map(|element| {
                                    (
                                        element.element,
                                        element
                                            .integration_points
                                            .iter()
                                            .map(|point| point.energy)
                                            .collect::<Vec<_>>(),
                                    )
                                })
                                .collect::<Vec<_>>()
                        })
                        .unwrap_or_default();
                    seeded = dynamic::DynamicState {
                        displacement: displacements.clone(),
                        velocity: vec![0.0; displacements.len()],
                        contact: Vec::new(),
                        energy_offset,
                    };
                    &seeded
                };
                let (results, state) = dynamic::solve_dynamic_step_with_state(
                    step_model,
                    step_index,
                    time,
                    opts,
                    Some(previous),
                )?;
                job.contact.extend(state.contact.iter().cloned());
                dynamic_state = Some(state);
                update_displacements(&mut displacements, &dofmap, &results);
                time += step_period(step);
                push_linear_convergence(&mut job.convergence, step_index, &results);
                job.steps.extend(results);
            }
            Procedure::Frequency => {
                let mut modes = frequency::solve_frequency(step_model, opts)?;
                if let Some(position) = modes.iter().position(|set| set.step == step_index) {
                    let mut set = modes.remove(position);
                    // `solve_frequency` already reports the step end time; it
                    // follows the same `step_period` accumulation.
                    set.time = time + step_period(step);
                    job.modes.push(set);
                }
                time += step_period(step);
            }
            Procedure::Buckle => return Err(SolveError::UnsupportedBuckling),
            other => return Err(SolveError::UnsupportedProcedure(other)),
        }
    }
    // Keep dynamic snapshots appended during the step loop and add the
    // static/nonlinear ones (previously this assignment discarded the former).
    job.contact
        .extend(std::mem::take(&mut integration_state.contact));
    job.state_variables = integration_state.state_variables;
    Ok(job)
}

/// Replace the data-line value of the `*BOUNDARY, FIXED` dofs with the
/// previous step's displacement (`bounadd.f`, `fixed=true`).
fn apply_fixed_boundaries(
    model: &mut Model,
    step_index: usize,
    fixed: &[FixedBoundary],
    dofmap: &DofMap,
    displacements: &[f64],
) {
    let Some(step) = model.steps.get_mut(step_index) else {
        return;
    };
    for entry in fixed.iter().filter(|entry| entry.step == step_index) {
        // The parser stores one `Boundary` for the whole FIXED data line.
        // Remove it and add one entry per dof, because each dof takes a
        // different previous-step value.
        step.boundary.retain(|boundary| {
            !(boundary.node == entry.node
                && boundary.first_dof == entry.first_dof
                && boundary.last_dof == entry.last_dof)
        });
        let last = entry.last_dof.min(5);
        for dof in entry.first_dof..=last {
            let Some(global) = dofmap.dof(entry.node, dof) else {
                continue;
            };
            let value = displacements.get(global).copied().unwrap_or(0.0);
            step.boundary.push(ccx_model::Boundary {
                node: entry.node,
                first_dof: dof,
                last_dof: dof,
                value,
                explicit_value: true,
            });
        }
    }
}

fn update_displacements(displacements: &mut [f64], dofmap: &DofMap, results: &[StepResult]) {
    let Some(last) = results.last() else {
        return;
    };
    for (node, values) in last.nodal.displacements.iter().enumerate() {
        for (component, value) in values.iter().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component)
                && let Some(slot) = displacements.get_mut(dof)
            {
                *slot = *value;
            }
        }
    }
}

/// Solve every step, using the fluid deck data (`*FLUID CONSTANTS`,
/// `*SPECIFIC GAS CONSTANT`, ...) for network/CFD models.
///
/// `deck` is only needed by fluid decks; pass `None` for a model without
/// fluid elements.  When a fluid deck is passed as `None` the gas/network
/// driver still runs, but fails with a clear error when a material's fluid
/// properties are missing from `ccx-model`.
pub fn solve_procedures_with_fluid(
    model: &Model,
    opts: &SolveOptions,
    deck: Option<&FluidDeck>,
) -> Result<JobResults, SolveError> {
    solve_procedures_with_fluid_and_fixed(model, opts, deck, &[])
}

/* old body removed */

/// Model view of one step with the `*CHANGE MATERIAL` / `*CHANGE SOLID
/// SECTION` cards up to that step applied.
///
/// `../src/changesolidsections.f` changes the material of an element set from
/// the step that carries the card onwards; the stiffness of later steps must
/// therefore be reassembled.  The parser has already applied
/// `*CHANGE MATERIAL` data lines to the stored material (they are read in
/// deck order), so only the section assignment is replayed here.  This is
/// documented as a limitation: the original material values before a
/// `*CHANGE MATERIAL` are not retained by `ccx-model`.
fn model_for_step(model: &Model, step_index: usize) -> std::borrow::Cow<'_, Model> {
    if !model.changes.iter().any(|change| change.step <= step_index) {
        return std::borrow::Cow::Borrowed(model);
    }
    let mut active = model.clone();
    for change in model.changes.iter().filter(|c| c.step <= step_index) {
        apply_change(&mut active, change);
    }
    std::borrow::Cow::Owned(active)
}

fn apply_change(model: &mut Model, change: &ccx_model::ModelChange) {
    use ccx_model::{ModelChangeKind, Section};
    match &change.kind {
        ModelChangeKind::Plastic { material, table } => {
            if let Some(entry) = model
                .materials
                .iter_mut()
                .find(|entry| entry.name.eq_ignore_ascii_case(material))
            {
                entry.plastic = Some(table.clone());
            }
        }
        ModelChangeKind::Friction {
            interaction,
            friction,
        } => {
            if let Some(entry) = model
                .interactions
                .iter_mut()
                .find(|entry| entry.name.eq_ignore_ascii_case(interaction))
            {
                entry.friction = Some(*friction);
            }
        }
        ModelChangeKind::SurfaceBehavior {
            interaction,
            behavior,
        } => {
            if let Some(entry) = model
                .interactions
                .iter_mut()
                .find(|entry| entry.name.eq_ignore_ascii_case(interaction))
            {
                entry.surface_behavior = Some(behavior.clone());
            }
        }
        ModelChangeKind::SolidSection {
            elset,
            material,
            orientation,
            thickness,
        } => {
            let Some(material_index) = model
                .materials
                .iter()
                .position(|m| m.name.eq_ignore_ascii_case(material))
            else {
                return;
            };
            let Some(elements) = model.element_set(elset).cloned() else {
                return;
            };
            let orientation_index = orientation.as_ref().and_then(|name| {
                model
                    .orientations
                    .iter()
                    .position(|o| o.name.eq_ignore_ascii_case(name))
            });
            for section in &mut model.sections {
                let (section_elements, section_material) = match section {
                    Section::Solid {
                        elements, material, ..
                    }
                    | Section::Shell {
                        elements, material, ..
                    }
                    | Section::Membrane {
                        elements, material, ..
                    }
                    | Section::Beam {
                        elements, material, ..
                    }
                    | Section::Fluid {
                        elements, material, ..
                    }
                    | Section::User {
                        elements, material, ..
                    }
                    | Section::Discrete {
                        elements, material, ..
                    } => (elements, material),
                };
                if !section_elements.iter().any(|e| elements.contains(e)) {
                    continue;
                }
                *section_material = material_index;
                match section {
                    Section::Solid {
                        orientation: slot,
                        thickness: value,
                        ..
                    } => {
                        if orientation_index.is_some() {
                            *slot = orientation_index;
                        }
                        if thickness.is_some() {
                            *value = *thickness;
                        }
                    }
                    Section::Shell {
                        orientation: slot, ..
                    }
                    | Section::Membrane {
                        orientation: slot, ..
                    }
                    | Section::Beam {
                        orientation: slot, ..
                    } => {
                        *slot = orientation_index.or(*slot);
                    }
                    _ => {}
                }
            }
        }
        _ => {}
    }
}

/// Solve the increments of one `*STATIC` step beginning at `start_time`.
pub fn solve_static_step(
    model: &Model,
    step_index: usize,
    start_time: f64,
    opts: &SolveOptions,
) -> Result<Vec<StepResult>, SolveError> {
    let expanded = pretension::expand_model(model)?;
    let base: &Model = expanded.as_ref().map_or(model, |model| model);
    let model = base;
    let initial = initial_temperatures(model);
    let mut temperatures = initial.clone();
    let mut displacements = vec![0.0; DofMap::build(model).ndof];
    let mut integration_state = NonlinearState::default();
    solve_static_step_with_temperature(
        model,
        step_index,
        start_time,
        &initial,
        &mut temperatures,
        &mut displacements,
        &mut integration_state,
        opts,
        None,
        None,
    )
}

/// Solve one `*STATIC` step, dispatching between the linear and the nonlinear
/// driver and carrying the nodal temperature between steps.
///
/// The linear driver is unchanged and keeps producing bit-identical results
/// for models without `NLGEOM`, nonlinear materials, thermal expansion or
/// initial stress/strain.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_static_step_with_temperature(
    model: &Model,
    step_index: usize,
    start_time: f64,
    initial: &[f64],
    temperatures: &mut [f64],
    displacements: &mut Vec<f64>,
    integration_state: &mut NonlinearState,
    opts: &SolveOptions,
    mut convergence: Option<&mut Vec<IncrementConvergence>>,
    schedule: Option<StaticSchedule>,
) -> Result<Vec<StepResult>, SolveError> {
    let mut step_model = model_for_step(model, step_index);
    let step = step_model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    if step.procedure != Procedure::Static {
        return Err(SolveError::UnsupportedProcedure(step.procedure));
    }
    // `iperturb(1)`/`iperturb(2)` in `nonlingeo.c` are sticky: once a step
    // selects `NLGEOM`, later steps keep the geometrically nonlinear driver
    // unless they explicitly ask for `NLGEOM=NO`.  `membrane2` relies on this
    // (its second `*STEP` applies the main load after a nonlinear preload).
    let inherited_nlgeom = step_index > 0
        && step.nlgeom != Some(false)
        && step_model.steps[..step_index]
            .iter()
            .any(|previous| previous.nlgeom == Some(true));
    if inherited_nlgeom && step.nlgeom != Some(true) {
        step_model.to_mut().steps[step_index].nlgeom = Some(true);
    }
    let model: &Model = &step_model;
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    if requires_nonlinear(model, step) || inherited_nlgeom {
        let (results, infos) = solve_static_step_nonlinear(
            model,
            step_index,
            start_time,
            initial,
            temperatures,
            displacements,
            integration_state,
            opts,
            &NonlinearOptions {
                static_schedule: schedule,
                ..NonlinearOptions::default()
            },
        )?;
        if let Some(records) = convergence.as_mut() {
            for info in infos {
                records.push(IncrementConvergence {
                    step: step_index,
                    increment: info.increment,
                    iterations: info.iterations,
                    residual: info.residual,
                    time_increment: info.time_increment,
                });
            }
        }
        return Ok(results);
    }
    let mut system = assemble_stiffness(model)?;
    if !model.pretension_sections.is_empty() {
        system.stiffness.regularize_diagonal(1.0e-6);
    } else if opts.regularize_expanded > 0.0 {
        system
            .stiffness
            .regularize_all_diagonal(opts.regularize_expanded);
    }
    if system.solvable_elements.is_empty() {
        return Err(elements::first_element_error(model).unwrap_or(SolveError::NoSolvableElements));
    }
    let period = schedule
        .filter(|schedule| schedule.period > 0.0)
        .map_or(step.time_increment.unwrap_or(1.0), |schedule| {
            schedule.period
        });
    let increments = match schedule {
        Some(schedule) if schedule.direct && schedule.initial > 0.0 => {
            ((period / schedule.initial).ceil() as usize).max(1)
        }
        _ => effective_increments(step, opts),
    };
    let mut results = Vec::with_capacity(increments);
    let mut beam_guess = vec![0.0; system.dofmap.ndof];
    for increment in 1..=increments {
        let load_factor = increment as f64 / increments as f64;
        results.push(solve_step_iterating_beam(
            model,
            &system,
            step,
            step_index,
            increment,
            start_time + load_factor * period,
            load_factor,
            opts,
            &mut beam_guess,
        )?);
    }
    if let Some(records) = convergence.as_mut() {
        for result in &results {
            records.push(IncrementConvergence {
                step: result.step,
                increment: result.increment,
                iterations: 1,
                residual: 0.0,
                time_increment: period / increments as f64,
            });
        }
    }
    Ok(results)
}

/// `true` when the model has a geometric `*MPC, BEAM` constraint.
fn has_beam_mpc(model: &Model) -> bool {
    model
        .mpcs
        .iter()
        .any(|definition| definition.label.eq_ignore_ascii_case("BEAM"))
}

/// Solve one increment of a model with `*MPC, BEAM`.
///
/// The constraint is geometrically nonlinear (`mpcs.f` turns `iperturb(2)`
/// on); the original updates its coefficients from the current `x+u` inside
/// every Newton iteration (`nonlinmpc.f`).  This driver repeats the linear
/// solve with the updated constraint until the displacement is stationary,
/// which is the same fixed point for a linear material.
#[allow(clippy::too_many_arguments)]
fn solve_step_iterating_beam(
    model: &Model,
    system: &AssembledSystem,
    step: &Step,
    step_index: usize,
    increment: usize,
    time: f64,
    load_factor: f64,
    opts: &SolveOptions,
    guess: &mut Vec<f64>,
) -> Result<StepResult, SolveError> {
    if !has_beam_mpc(model) {
        let result = solve_step(
            model,
            system,
            step,
            step_index,
            increment,
            time,
            load_factor,
            opts,
        )?;
        *guess = displacements_to_dofs(&system.dofmap, &result);
        return Ok(result);
    }
    let ndof = system.dofmap.ndof;
    if guess.len() < ndof {
        guess.resize(ndof, 0.0);
    }
    let mut current = guess.clone();
    let mut last = None;
    for _ in 0..30 {
        let result = solve_step_with_beam(
            model,
            system,
            step,
            step_index,
            increment,
            time,
            load_factor,
            opts,
            Some(&current),
        )?;
        let next = displacements_to_dofs(&system.dofmap, &result);
        let change = current
            .iter()
            .zip(&next)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        let scale = next.iter().fold(1.0f64, |acc, value| acc.max(value.abs()));
        current = next;
        last = Some(result);
        if change <= 1.0e-11 * scale {
            break;
        }
    }
    *guess = current;
    last.ok_or(SolveError::NoSolvableElements)
}

/// Global dof displacement vector of a result.
fn displacements_to_dofs(dofmap: &DofMap, result: &StepResult) -> Vec<f64> {
    let mut u = vec![0.0; dofmap.ndof];
    for (node, values) in result.nodal.displacements.iter().enumerate() {
        for (component, value) in values.iter().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component) {
                u[dof] = *value;
            }
        }
    }
    u
}

fn push_linear_convergence(
    records: &mut Vec<IncrementConvergence>,
    step: usize,
    results: &[StepResult],
) {
    let mut previous = results.first().map_or(0.0, |r| r.time);
    for result in results {
        let dt = if result.increment <= 1 {
            result.time
        } else {
            result.time - previous
        };
        previous = result.time;
        records.push(IncrementConvergence {
            step,
            increment: result.increment,
            iterations: 1,
            residual: 0.0,
            time_increment: dt,
        });
    }
}

/// Duration of a step (see [`heat::step_period`]).
pub(crate) fn step_period(step: &Step) -> f64 {
    heat::step_period(step)
}

/// Solver tuning knobs.
/// Reduced-system size from which the linear driver first attempts the
/// iterative solver (falling back to the sparse direct factor on failure).
const CG_AUTO_THRESHOLD: usize = 4096;

/// Above this reduced size the parallel sparse direct factor is preferred
/// over iterative CG (typically large 3-D meshes where the direct factor's
/// supernodal/fill cost is more predictable than thousands of CG steps).
const DIRECT_AUTO_THRESHOLD: usize = 32_768;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolveOptions {
    /// Reduced systems up to this size use a dense Cholesky factorisation.
    ///
    /// Default: 256.  This is the measured benchmark crossover: the dense factor
    /// needs only `8 * n²` bytes (0.5 MB at the threshold) and is faster than
    /// the sparse direct path below ~200 reduced dofs on the structured cube
    /// and plate benchmarks; above it the sparse path wins quickly (5x at 882
    /// dofs, 300x at 3280 dofs).  Tests that specifically exercise the dense path
    /// can raise it (or set it to `usize::MAX`); `0` forces the sparse paths.
    pub max_dense_dofs: usize,
    /// Reduced systems up to this size use the sparse direct `L D Lᵀ`
    /// factorisation.  Larger systems fall back to conjugate gradients.
    ///
    /// Default: 250000 (the sparse direct factor is the method of choice for
    /// the usual solid models; the CG fallback exists for models whose fill
    /// would not fit in memory).
    pub max_direct_dofs: usize,
    /// Relative residual tolerance of the iterative solver.
    pub tolerance: f64,
    /// Number of eigenmodes requested from [`solve_frequency`].
    ///
    /// Default: 10.  Clamped to the number of free dofs.
    pub eigen_modes: usize,
    /// Number of increments of a `*STATIC` step.
    ///
    /// Default: 1.  This is the number of increments of a linear static step
    /// *without* a `*STATIC` data line, regardless of `*STEP, INC=` (in
    /// CalculiX `INC` is only an upper bound, and a linear static step that
    /// requests no incrementation runs in one increment).  An explicit value
    /// greater than 1 overrides the step; otherwise a step that does carry a
    /// `*STATIC` data line uses its own `INC` value (see
    /// [`effective_increments`]).  Increment `i` of `N` uses
    /// `load_factor = i/N` (`src/nonlingeo.c`: `reltime=theta+dtheta`).
    pub increments: usize,
    /// Expand 1-D/2-D elements into volume elements before solving
    /// (`src/gen3delem.f`).  Default `true`; `--no-expand` disables it.
    ///
    /// When the model has no expandable element the flag has no effect and
    /// the solver path is bit-identical to the pre-expansion code.  When the
    /// model uses an import that `ccx-expand` cannot regenerate (`*TIE`,
    /// contact, `*TRANSFORM`, `*MPC`, `*COUPLING`, `*RIGID BODY`,
    /// `*EQUATION`, pretension, initial velocities) or a non-static
    /// procedure, the equivalent-element path is kept with a warning.
    pub expand_1d2d: bool,
    /// Relative diagonal floor for an expanded static solve.  Set internally
    /// when the source model has a layered shell/membrane, whose expanded
    /// interface can carry a zero drilling mode.
    pub regularize_expanded: f64,
    /// `*DYNAMIC,EXPLICIT` maximum time increment (the fourth value of the
    /// data line).  `ccx-input` stores only `initial` and `period`, so the
    /// CLI recovers this cap from the raw deck; the explicit driver then uses
    /// `min(stable, max)` like `calcstabletimeincvol.f`/`dyna.c`.
    pub explicit_max_increment: Option<f64>,
    /// `*DYNAMIC,EXPLICIT` minimum time increment (the third data-line value).
    pub explicit_min_increment: Option<f64>,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            max_dense_dofs: 256,
            max_direct_dofs: 250_000,
            tolerance: 1e-12,
            eigen_modes: 10,
            increments: 1,
            expand_1d2d: true,
            regularize_expanded: 0.0,
            explicit_max_increment: None,
            explicit_min_increment: None,
        }
    }
}

/// Solve a model with the default options.
pub fn solve(model: &Model) -> Result<Vec<StepResult>, SolveError> {
    solve_with_options(model, &SolveOptions::default())
}

/// Solve every step of a model.
///
/// The stiffness matrix is assembled once; each step only rebuilds its load
/// vector and constraints (the parser already resolved `OP=NEW` inheritance
/// into the per-step lists).  A `*STATIC` step with `N` increments produces
/// `N` results with `load_factor = i/N`, cumulative `time` and the scaled
/// loads/boundary values of increment `i`; with `N = 1` the result is exactly
/// the one of the single-increment solver.
pub fn solve_with_options(
    model: &Model,
    opts: &SolveOptions,
) -> Result<Vec<StepResult>, SolveError> {
    // Deliberately not `Model::validate()`: it compares the connectivity length
    // against `ElementType::nodes()`, which currently reports a wrong node
    // count for `C3D8` in `ccx-model`.  Only check what the solver relies on.
    validate_model(model)?;
    let expanded = pretension::expand_model(model)?;
    let base: &Model = expanded.as_ref().map_or(model, |model| model);
    if expanded.is_some() {
        validate_model(base)?;
    }
    // Reject unsupported procedures before doing any expensive assembly.
    // A `*NO ANALYSIS` step carries `Procedure::Other` but is a valid,
    // result-less step; it is skipped in the loop.
    if let Some(step) = base
        .steps
        .iter()
        .find(|step| step.procedure != Procedure::Static && !step.no_analysis)
    {
        return Err(SolveError::UnsupportedProcedure(step.procedure));
    }
    let mut system = assemble_stiffness(base)?;
    if !base.pretension_sections.is_empty() {
        system.stiffness.regularize_diagonal(1.0e-6);
    }
    if system.solvable_elements.is_empty() {
        return Err(elements::first_element_error(base).unwrap_or(SolveError::NoSolvableElements));
    }

    let mut results = Vec::with_capacity(base.steps.len());
    let mut time = 0.0;
    let initial = initial_temperatures(base);
    let mut temperatures = initial.clone();
    let mut displacements = vec![0.0; DofMap::build(base).ndof];
    let mut integration_state = NonlinearState::default();
    for (step_index, step) in base.steps.iter().enumerate() {
        if step.no_analysis {
            time += step.time_increment.unwrap_or(1.0);
            continue;
        }
        let step_model_cow = model_for_step(base, step_index);
        let reassembled;
        let step_system = if matches!(step_model_cow, std::borrow::Cow::Owned(_)) {
            reassembled = assemble_stiffness(&step_model_cow)?;
            &reassembled
        } else {
            &system
        };
        let step_model: &Model = &step_model_cow;
        if requires_nonlinear(step_model, step) {
            let (step_results, _) = solve_static_step_nonlinear(
                step_model,
                step_index,
                time,
                &initial,
                &mut temperatures,
                &mut displacements,
                &mut integration_state,
                opts,
                &NonlinearOptions::default(),
            )?;
            results.extend(step_results);
            time += step.time_increment.unwrap_or(1.0);
            continue;
        }
        let period = step.time_increment.unwrap_or(1.0);
        let increments = effective_increments(step, opts);
        for increment in 1..=increments {
            // `src/nonlingeo.c`: theta accumulates the converged increments
            // and `reltime = theta + dtheta` is the fraction of the step
            // period actually applied, i.e. `i/N` at the end of increment i.
            let load_factor = increment as f64 / increments as f64;
            let result = solve_step(
                step_model,
                step_system,
                step,
                step_index,
                increment,
                time + load_factor * period,
                load_factor,
                opts,
            )?;
            results.push(result);
        }
        time += period;
    }
    Ok(results)
}

/// Check the parts of the model the solver relies on.
pub(crate) fn validate_model(model: &Model) -> Result<(), SolveError> {
    if model.nodes.is_empty() || model.elements.is_empty() {
        return Err(ccx_model::ModelError::Empty.into());
    }
    for element in &model.elements {
        for &node in &element.nodes {
            if node != ccx_model::MISSING_NODE && node >= model.nodes.len() {
                return Err(ccx_model::ModelError::UnknownNode(element.id).into());
            }
        }
    }
    Ok(())
}

/// Number of increments of a static step.
///
/// In CalculiX `*STEP, INC=` is only the *maximum* number of increments
/// (`../src/step.f`); the actual number is controlled by the procedure data
/// line (`../src/statics.f`).  A linear static step without a `*STATIC` data
/// line therefore advances in a single increment (`theta = 1`), even when the
/// deck spells `*STEP, INC=100`.  The parser stores the `*STATIC` period in
/// [`Step::time_increment`], so its presence is the marker for an explicit
/// increment request.
///
/// Precedence:
///
/// 1. an explicit [`SolveOptions::increments`] greater than one (API override;
///    this is how a driver maps a manual increment count);
/// 2. a step with a `*STATIC` data line: the step's own `*STEP, INC=` value;
/// 3. otherwise one increment.
pub(crate) fn effective_increments(step: &Step, opts: &SolveOptions) -> usize {
    if opts.increments > 1 {
        opts.increments
    } else if step.time_increment.is_some() {
        step.increments.max(1)
    } else {
        1
    }
}

/// Fill the prescribed boundary values of nodes that have no dof in the
/// [`DofMap`] (nodes not attached to any element).  CalculiX numbers every
/// node of the mesh, so `*NODE PRINT` shows these values (`beamd2`).
fn fill_prescribed_without_dofs(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    displacements: &mut [[f64; 3]],
) {
    let boundaries: &[ccx_model::Boundary] = if step.boundary.is_empty() {
        &model.initial_boundary
    } else {
        &step.boundary
    };
    for boundary in boundaries {
        if dofmap.node_dof_count(boundary.node) != 0 {
            continue;
        }
        let Some(values) = displacements.get_mut(boundary.node) else {
            continue;
        };
        let last = boundary.last_dof.min(2);
        if let Some(slice) = values.get_mut(boundary.first_dof..=last) {
            for value in slice {
                *value = boundary.value * load_factor;
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_step(
    model: &Model,
    system: &AssembledSystem,
    step: &Step,
    step_index: usize,
    increment: usize,
    time: f64,
    load_factor: f64,
    opts: &SolveOptions,
) -> Result<StepResult, SolveError> {
    solve_step_with_beam(
        model,
        system,
        step,
        step_index,
        increment,
        time,
        load_factor,
        opts,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn solve_step_with_beam(
    model: &Model,
    system: &AssembledSystem,
    step: &Step,
    step_index: usize,
    increment: usize,
    time: f64,
    load_factor: f64,
    opts: &SolveOptions,
    beam_displacements: Option<&[f64]>,
) -> Result<StepResult, SolveError> {
    let dofmap = &system.dofmap;
    let matrix = &system.stiffness;
    let f = loads::assemble_loads_scaled(model, dofmap, step, load_factor)?;
    let constraints = constraints::build_constraints_with_displacements(
        model,
        dofmap,
        step,
        load_factor,
        &[],
        beam_displacements,
    )?;
    let reduced = ReducedSystem::build(dofmap, &constraints);

    let q = if reduced.is_empty() {
        Vec::new()
    } else if reduced.len() <= opts.max_dense_dofs {
        let mut dense = reduced.dense_matrix(matrix);
        let mut rhs = reduced.reduced_rhs(matrix, &f);
        solve::solve_dense(&mut dense, reduced.len(), &mut rhs)?;
        rhs
    } else if reduced.len() <= opts.max_direct_dofs {
        let mut rhs = reduced.reduced_rhs(matrix, &f);
        let mut solved = false;
        // SPOOLES is the default direct solver: it uses supernodal dense
        // fronts and a low-fill graph ordering, substantially faster and more
        // compact than the generic CSC LDL^T for large 3-D systems.
        let spooles_factor = if reduced.slaves.is_empty() {
            spooles::SpoolesFactor::factor_subset(matrix, &reduced.indep).ok()
        } else {
            None
        };
        if let Some(factor) = spooles_factor {
            let original = rhs.clone();
            if factor.solve(&mut rhs).is_ok() && rhs.iter().all(|value| value.is_finite()) {
                // SPOOLES with pivoting can terminate on a singular matrix
                // with a very large spurious solution; verify the residual and
                // fall back to the pure-Rust solver when it is not satisfied.
                let check = reduced.matvec(matrix, &rhs);
                let residual = check
                    .iter()
                    .zip(&original)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0_f64, f64::max);
                let scale = original.iter().fold(1.0_f64, |acc, v| acc.max(v.abs()));
                if residual <= 1.0e-8 * scale {
                    solved = true;
                } else {
                    rhs = original;
                }
            } else {
                rhs = original;
            }
        }
        if !solved {
            let reduced_matrix = reduced.reduced_sparse(matrix);
            // Fall back to the pure-Rust CG/LDL^T paths if SPOOLES cannot
            // factor the reduced system (e.g. an indefinite tangent).
            let mut solved_by_cg = false;
            if reduced.len() >= CG_AUTO_THRESHOLD && reduced.len() < DIRECT_AUTO_THRESHOLD {
                let precond = crate::sparse::IncompleteCholesky::build(&reduced_matrix);
                let lower = crate::sparse::LowerSymmetric::from_matrix(&reduced_matrix);
                let diag = lower.diagonal();
                let budget = reduced.len().clamp(1000, solve::CG_MAX_ITERATIONS);
                let precond_ref: Option<&dyn crate::sparse::Preconditioner> = precond
                    .as_ref()
                    .map(|value| value as &dyn crate::sparse::Preconditioner);
                if let Ok(result) = solve::solve_cg_lower_limit(
                    &lower,
                    precond_ref,
                    &diag,
                    &rhs,
                    opts.tolerance,
                    budget,
                ) {
                    rhs = result.solution;
                    solved_by_cg = true;
                }
            }
            if !solved_by_cg {
                direct::solve_ldlt(&reduced_matrix, &mut rhs)?;
            }
        }
        rhs
    } else {
        let rhs = reduced.reduced_rhs(matrix, &f);
        let diag = reduced.jacobi_diagonal(matrix);
        solve::solve_cg(|v| reduced.matvec(matrix, v), &diag, &rhs, opts.tolerance)?
    };

    let u = reduced.expand(&q);

    // Reactions: CalculiX reports the *internal* nodal force vector `K u` for
    // every dof (`*NODE PRINT, RF`): the applied load at free loaded nodes and
    // the support reaction at prescribed ones. It sums to zero over the model.
    let internal = matrix.mul(&u);
    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    for (node, values) in dofmap.dof_index.iter().enumerate().take(model.nodes.len()) {
        for (component, &dof) in values.iter().enumerate().take(3) {
            if dof == dofmap::NO_DOF {
                continue;
            }
            reactions[node][component] = internal[dof];
        }
    }

    let mut displacements = vec![[0.0; 3]; model.nodes.len()];
    for (node, values) in displacements.iter_mut().enumerate() {
        for (component, value) in values.iter_mut().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component) {
                *value = u.get(dof).copied().unwrap_or(0.0);
            }
        }
    }
    // Nodes that are not attached to any element have no dofs in this
    // solver, but CalculiX still prints their prescribed boundary values
    // (`beamd2` prints the `P2NP` network node).  Fill them for output.
    fill_prescribed_without_dofs(model, dofmap, step, load_factor, &mut displacements);

    let elements = element_results_for(model, dofmap, &u)?;

    let mut total_force = [0.0; 3];
    for (node, &ndofs) in dofmap.node_dofs.iter().enumerate() {
        for (component, total) in total_force.iter_mut().enumerate().take(ndofs.min(3)) {
            if let Some(dof) = dofmap.dof(node, component) {
                *total += f.get(dof).copied().unwrap_or(0.0);
            }
        }
    }

    // The native user elements (`US3`/`U1`) print six dofs per node in the
    // reference DAT (`displacements (v(i),i=1..ndof)`).  `NodalResults` has
    // no rotation field, so the rotations are carried in `velocities` for
    // these linear static models; a static step has no velocity output and
    // the CLI completes the DAT block from this slot.
    let mut velocities = vec![[0.0; 3]; model.nodes.len()];
    if model
        .elements
        .iter()
        .any(|element| ccx_fem::is_us3(&element.etype) || ccx_fem::is_u1(&element.etype))
    {
        for (node, values) in velocities.iter_mut().enumerate() {
            for (component, value) in values.iter_mut().enumerate() {
                if let Some(dof) = dofmap.dof(node, 3 + component) {
                    *value = u.get(dof).copied().unwrap_or(0.0);
                }
            }
        }
    }

    Ok(StepResult {
        step: step_index,
        increment,
        time,
        load_factor,
        nodal: NodalResults {
            displacements,
            reactions,
            velocities,
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures: vec![0.0; model.nodes.len()],
        },
        elements,
        total_force,
    })
}

/// Element results for every solvable element of a model.
///
/// The local dof vector is gathered from the global `u` with the model's
/// [`DofMap`]; an element whose result routine fails is skipped, like the
/// static driver always did.  Used by the static and dynamic drivers.
pub(crate) fn element_results_for(
    model: &Model,
    dofmap: &DofMap,
    u: &[f64],
) -> Result<Vec<ccx_model::ElementResult>, SolveError> {
    let tables = ccx_model::ModelIndex::build(model);
    let mut out = Vec::with_capacity(model.elements.len());
    let mut dofs = Vec::new();
    let mut local: Vec<f64> = Vec::new();
    for (index, elem) in model.elements.iter().enumerate() {
        let n = elements::element_dofs_per_node(model, elem);
        if n == 0 {
            continue;
        }
        if !dofmap.element_dofs_into(&elem.nodes, n, &mut dofs) {
            continue;
        }
        let Some(section_index) = tables.section_of(index) else {
            continue;
        };
        local.clear();
        local.extend(dofs.iter().map(|&d| u.get(d).copied().unwrap_or(0.0)));
        if let Ok(integration_points) =
            elements::element_results_with_section(model, index, section_index, &local)
        {
            out.push(ccx_model::ElementResult {
                element: index,
                integration_points,
            });
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Elastic, ElasticType, Element, ElementType, Material, Section};

    /// A single unit C3D8 element.
    ///
    /// The element is pushed directly because `ccx-model`'s `ElementType::nodes`
    /// currently reports a wrong count for C3D8 and this crate must not edit it.
    fn cube_model() -> Model {
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let mut model = Model::new();
        for (i, x) in coords.iter().enumerate() {
            model.add_node((i + 1) as i32, *x).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: (0..8).collect(),
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.materials.push(Material {
            name: "MAT".to_string(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
    }

    #[test]
    fn stiffness_into_matches_returning_api() {
        let model = cube_model();
        let expected = element_stiffness(&model, 0).unwrap();
        let mut buffer = vec![123.0; 7];
        element_stiffness_into(&model, 0, &mut buffer).unwrap();
        assert_eq!(buffer, expected);
        // Reusing a larger buffer still yields exactly the element size.
        let mut reuse = vec![0.0; expected.len() * 2];
        element_stiffness_into(&model, 0, &mut reuse).unwrap();
        assert_eq!(reuse, expected);
    }

    #[test]
    fn assembled_stiffness_is_symmetric_and_equilibrated() {
        let model = cube_model();
        let system = assembly::assemble_stiffness(&model).unwrap();
        let matrix = &system.stiffness;
        let dofmap = &system.dofmap;
        assert_eq!(system.solvable_elements, vec![0]);
        assert!(matrix.nnz() > 0);
        assert!(matrix.is_symmetric(1e-8));
        // Rigid-body translations must not produce internal forces.
        for component in 0..3 {
            let mut u = vec![0.0; dofmap.ndof];
            for node in 0..8 {
                if let Some(dof) = dofmap.dof(node, component) {
                    u[dof] = 1.0;
                }
            }
            let forces = matrix.mul(&u);
            for (dof, force) in forces.iter().enumerate() {
                assert!(
                    force.abs() < 1e-6,
                    "rigid translation component {component} produced force {force:e} at dof {dof}"
                );
            }
        }
    }
}
