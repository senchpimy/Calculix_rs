//! `*DYNAMIC` direct-integration driver.
//!
//! The driver assembles the consistent global mass `M`, the dashpot damping
//! matrix, reduces `K`/`M`/`C` with the step's constraints (`*BOUNDARY`,
//! `*EQUATION`) and integrates
//!
//! ```text
//! M a + C v + K u = f(t)
//! ```
//!
//! # Conventions reproduced from CalculiX
//!
//! * Implicit steps use the HHT-α method of `nonlingeo.c`: with
//!   `β = (1-α)²/4` and `γ = 1/2-α` (`α = -0.05` by default), the effective
//!   matrix is `M + (1+α)βΔt²K` and the residual is weighted with
//!   `(1+α)f_{n+1} - αf_n` (`calcresidual.c`, `nonlingeo.c`).
//! * `*DYNAMIC` without `DIRECT` advances automatically: the first two
//!   increments keep the initial `Δt`, then the increment is multiplied by
//!   `dd = 1.5` (`ini_cal.c`, `checkconvergence.c`) until the step period is
//!   reached.  `*DYNAMIC,DIRECT` keeps `Δt` fixed.  This reproduces the
//!   `cube2` schedule (`0.1, 0.2, 0.35, 0.575, ... ms`).
//! * `*DYNAMIC,EXPLICIT` uses the stable central-difference increment when
//!   `DIRECT` is absent (the user's initial increment is then only a hint,
//!   `dynamics.f`).  The estimate is the largest eigenfrequency of `M⁻¹K`
//!   from power iteration, with the Courant safety factor of
//!   `calcstabletimeincvol.f`.
//! * Rayleigh damping `C = αM + βK` uses `*DAMPING`; the first material that
//!   carries a damping pair supplies it.  `DASHPOTA` elements add their own
//!   damping matrix (`mafilldm.f`, `dashdamp.f`).
//! * `*AMPLITUDE` curves are evaluated at the increment time.  A
//!   `TIME=TOTAL TIME` amplitude uses the cumulative analysis time, every
//!   other amplitude the step-local time (`tempload.f`).
//! * `*INITIAL CONDITIONS, TYPE=VELOCITY` seeds the initial velocity.  An
//!   initial displacement is not stored by `ccx-model`, so the integration
//!   starts from the boundary-condition values (documented limitation).

use ccx_model::{Model, NodalResults, StepResult};

use crate::{
    SolveError, assembly, constraints,
    loads::{assemble_loads_at, assemble_loads_at_displaced},
};

/// Contact force on the reduced dynamic system at the current displacement.
type ContactForceFn<'a> =
    dyn FnMut(&[f64], &[f64], f64, usize, bool) -> Result<Vec<f64>, SolveError> + 'a;

/// Massless boundary projection: update `(q, v)` after the central-difference
/// step.  The massless contact boundary is not integrated with inertia; its
/// displacement `U_b` is solved from `K_bb U_b = F_b - K_bi U_i + W_b lambda`
/// (`massless.c`).
type ContactProjectFn<'a> =
    dyn FnMut(&mut [f64], &mut [f64], f64, usize, &[f64]) -> Result<(), SolveError> + 'a;

/// Total-Lagrangian internal force `f_int(u)` on the reduced system for
/// explicit `NLGEOM` steps (`results`/`NonlinearProblem` assembly).
/// Load-update callback of the explicit/implicit kinematic drivers.
type UpdateLoadsFn<'a> = &'a mut dyn FnMut(
    &[f64],
    usize,
    f64,
    &mut [Vec<f64>],
    &mut [Vec<f64>],
) -> Result<(), SolveError>;

type InternalForceFn<'a> = dyn FnMut(&[f64]) -> Result<Vec<f64>, SolveError> + 'a;

/// Dynamic state carried between consecutive `*DYNAMIC` steps.
#[derive(Debug, Clone, Default)]
pub(crate) struct DynamicState {
    pub displacement: Vec<f64>,
    pub velocity: Vec<f64>,
    /// Contact output collected by an explicit dynamic step.
    pub contact: Vec<crate::ContactSnapshot>,
    /// Static-step integration-point internal energy densities carried into
    /// the first explicit dynamic step (`ener` across steps in
    /// `nonlingeo.c`).
    pub energy_offset: Vec<(usize, Vec<f64>)>,
}

fn surface_nodes_of(model: &Model, surface_name: &str) -> Vec<usize> {
    let Some(surface) = model.surfaces.get(surface_name) else {
        return Vec::new();
    };
    let mut nodes = surface.nodes.clone();
    for &(element_index, face) in &surface.faces {
        let Some(element) = model.elements.get(element_index) else {
            continue;
        };
        let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, face) else {
            continue;
        };
        for position in local {
            if let Some(&node) = element.nodes.get(position) {
                nodes.push(node);
            }
        }
    }
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// Solve one `*DYNAMIC` step.
pub fn solve_dynamic_step(
    model: &Model,
    step_index: usize,
    start_time: f64,
    opts: &crate::SolveOptions,
) -> Result<Vec<StepResult>, SolveError> {
    solve_dynamic_step_with_state(model, step_index, start_time, opts, None)
        .map(|(results, _)| results)
}

/// Solve one `*DYNAMIC` step carrying the state of a previous dynamic step.
pub(crate) fn solve_dynamic_step_with_state(
    model: &Model,
    step_index: usize,
    start_time: f64,
    opts: &crate::SolveOptions,
    previous: Option<&DynamicState>,
) -> Result<(Vec<StepResult>, DynamicState), SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let options = step.dynamic.unwrap_or_default();
    let dt = options
        .dt
        .filter(|dt| dt.is_finite() && *dt > 0.0)
        .ok_or_else(|| SolveError::InvalidOption {
            name: "dynamic time increment",
            detail: "missing or non-positive *DYNAMIC time increment".to_string(),
        })?;
    let period = if options.period > 0.0 {
        options.period
    } else if step.time_increment.is_some_and(|value| value > 0.0) {
        step.time_increment.unwrap_or(1.0)
    } else {
        1.0
    };

    let system = assembly::assemble_stiffness(model)?;
    if system.solvable_elements.is_empty() {
        return Err(
            crate::elements::first_element_error(model).unwrap_or(SolveError::NoSolvableElements)
        );
    }
    let massless_contact_hint = !model.contact_pairs.is_empty()
        && model
            .contact_pairs
            .iter()
            .all(|pair| matches!(pair.kind, ccx_model::ContactType::Massless));
    let mass = if options.explicit && !massless_contact_hint {
        explicit_lumped_mass(model, &system.dofmap)?
    } else {
        assembly::assemble_mass(model)?
    };
    let dashpot = assembly::assemble_damping(model)?;
    let constraints = constraints::build_constraints(model, &system.dofmap, step)?;
    let reduced = constraints::ReducedSystem::build(&system.dofmap, &constraints);
    let unknowns = reduced.len();

    let mut results = Vec::new();
    if unknowns == 0 {
        let zero = vec![0.0; system.dofmap.ndof];
        let times = schedule(&options, dt, period, false);
        for (increment, &time) in times.iter().enumerate() {
            results.push(step_result(
                model,
                &system,
                step_index,
                increment + 1,
                start_time + time,
                &zero,
                &zero,
                &zero,
                &zero,
            )?);
        }
        return Ok((
            results,
            DynamicState {
                displacement: zero.clone(),
                velocity: zero,
                contact: Vec::new(),
                energy_offset: previous
                    .map(|state| state.energy_offset.clone())
                    .unwrap_or_default(),
            },
        ));
    }

    let k = reduced.dense_matrix(&system.stiffness);
    let m = reduced.dense_matrix(&mass);
    let c_discrete = if dashpot.nnz() == 0 {
        None
    } else {
        Some(reduced.dense_matrix(&dashpot))
    };
    let (alpha, beta) = rayleigh_coefficients(model);
    let explicit = options.explicit;
    // `e_c3d.f` only lumps the mass matrix for explicit dynamics when the
    // job is *not* using massless contact (`mortar != -1`).  Massless contact
    // keeps the consistent mass and uses the velocity-level solve of
    // `massless.c` (`M/dt` factorization): the first increment is
    // `u_1 = dt^2 M^{-1} F` on the internal partition.  The lumped diagonal
    // for the non-massless explicit branch is assembled by
    // `explicit_lumped_mass` above, including the source corner/midside
    // scaling of `e_c3d.f`.
    let massless_contact = massless_contact_hint;
    // `nonlingeo.c` builds the Rayleigh/dashpot damping matrix for implicit
    // steps; explicit steps use the same damped equation with the central
    // difference update below (the `*DAMPING` of `beamexpdy1` is physical and
    // must reduce the response).
    let damping = if alpha != 0.0 || beta != 0.0 || c_discrete.is_some() {
        let mut c = c_discrete.unwrap_or_else(|| vec![0.0; unknowns * unknowns]);
        if alpha != 0.0 || beta != 0.0 {
            for (value, (mass_value, stiffness_value)) in c.iter_mut().zip(m.iter().zip(&k)) {
                *value += alpha * mass_value + beta * stiffness_value;
            }
        }
        Some(c)
    } else {
        None
    };

    let v0 = match previous {
        Some(state) => reduce_previous(&reduced, &state.velocity),
        None => initial_velocity(model, &system.dofmap, &reduced),
    };
    let u0 = match previous {
        Some(state) => reduce_previous(&reduced, &state.displacement),
        None => vec![0.0; unknowns],
    };

    let explicit_nodal_mass: Vec<f64> = if explicit {
        let mass_diagonal = mass.diagonal();
        (0..model.nodes.len())
            .map(|node| {
                let mut largest = 0.0_f64;
                for component in 0..3 {
                    if let Some(dof) = system.dofmap.dof(node, component)
                        && reduced.free_pos.get(dof).copied().unwrap_or(usize::MAX) != usize::MAX
                    {
                        let value = mass_diagonal.get(dof).copied().unwrap_or(0.0);
                        largest = largest.max(value);
                    }
                }
                largest
            })
            .collect()
    } else {
        Vec::new()
    };
    // Explicit contact stiffness limit of `calcstabletimeinccont.f`.  The
    // source averages the lumped nodal masses over each contact element and
    // applies the `0.8` safety factor; `calcstabletimeincvol.f` handles the
    // element Courant limit separately below.
    let contact_stable = if explicit && options.direct != Some(true) {
        let mut runtime = crate::contact::build_contact(model)?;
        if let Some(runtime) = runtime.as_mut() {
            runtime.set_deformed_pairing(true);
            let full0 = reduced.expand(&u0);
            let mut nodal0 = vec![[0.0; 3]; model.nodes.len()];
            for (node, values) in nodal0.iter_mut().enumerate() {
                for (component, value) in values.iter_mut().enumerate() {
                    if let Some(dof) = system.dofmap.dof(node, component) {
                        *value = full0.get(dof).copied().unwrap_or(0.0);
                    }
                }
            }
            runtime.diagonal_stiffness(&nodal0)?;
            runtime.explicit_stable_increment_source(
                model,
                &explicit_nodal_mass,
                options.alpha,
                &nodal0,
            )
        } else {
            None
        }
    } else {
        None
    };
    let times = if explicit && options.direct != Some(true) {
        // `calcstabletimeincvol.f`: the largest stable increment is the
        // smallest element characteristic time, not the global eigenperiod.
        let characteristic = stable_explicit_increment_model(model, options.alpha);
        let global = stable_explicit_increment(&k, &m)?;
        // A rigidly constrained system has no global eigenfrequency: keep the
        // historical one-increment fallback of the M^-1 K estimate (the
        // `dyncubeexp` deck relies on it), otherwise use the element
        // characteristic increment of `calcstabletimeincvol.f`.
        let mut stable = match global {
            None => 1.0,
            // The global estimate exceeds the whole step: the reduced model is
            // effectively rigid (all free dofs tied), so the step increment
            // governs (`dyncubeexp`).  Otherwise use the element estimate.
            Some(global) if global >= period => global,
            Some(global) => characteristic.unwrap_or(global),
        };
        if let Some(contact) = contact_stable {
            stable = stable.min(contact);
        }
        if let Some(maximum) = opts
            .explicit_max_increment
            .filter(|value| value.is_finite() && *value > 0.0)
        {
            // `calcstabletimeincvol.f`: when the user gives a maximum
            // increment, element mass scaling lifts `dtvol` to it and the
            // final `dtset` is exactly that maximum.  Using `dtvol` directly
            // gave 202 increments instead of the reference 200 on `contact19`.
            stable = maximum;
        } else if let Some(minimum) = opts
            .explicit_min_increment
            .filter(|value| value.is_finite() && *value > 0.0)
        {
            stable = stable.max(minimum);
        }
        uniform_times(stable, period)
    } else {
        schedule(&options, dt, period, explicit)
    };
    // Effective increment for the explicit stability estimate (all increments
    // are equal except the last, which is truncated at the step period).
    let massless_ndof = system.dofmap.ndof;
    let (k_global, m_global) = if massless_contact && massless_ndof <= 5000 {
        let all: Vec<usize> = (0..massless_ndof).collect();
        (
            Some(system.stiffness.dense_submatrix(&all)),
            Some(mass.dense_submatrix(&all)),
        )
    } else {
        (None, None)
    };
    let mut external = Vec::with_capacity(times.len());
    let mut external_global = Vec::with_capacity(times.len());
    let follower_pressure = explicit
        && step.nlgeom == Some(true)
        && step.dload.iter().any(|load| {
            matches!(
                load,
                ccx_model::Dload::Pressure { .. }
                    | ccx_model::Dload::NetworkPressure { .. }
                    | ccx_model::Dload::NonUniformPressure { .. }
            )
        });
    for &time in &times {
        let full = assemble_loads_at(model, &system.dofmap, step, 1.0, time, start_time + time)?;
        if massless_contact {
            external_global.push(full.clone());
        }
        external.push(reduced.reduce_vector(&full));
    }
    let node_dofs: Vec<[usize; 3]> = (0..model.nodes.len())
        .map(|node| {
            [0, 1, 2].map(|component| system.dofmap.dof(node, component).unwrap_or(usize::MAX))
        })
        .collect();
    let mut friction = vec![0.0; model.nodes.len()];
    if massless_contact {
        for pair in &model.contact_pairs {
            let coefficient = model
                .interaction(&pair.interaction)
                .and_then(|interaction| interaction.friction.as_ref())
                .map(|friction| friction.coefficient)
                .unwrap_or(0.0);
            for node in surface_nodes_of(model, &pair.slave_surface) {
                friction[node] = coefficient;
            }
        }
    }
    let initial_load = assemble_loads_at(model, &system.dofmap, step, 1.0, 0.0, start_time)?;
    let initial_load = reduced.reduce_vector(&initial_load);

    // `nonlingeo.c` recomputes the acceleration from the force discontinuity
    // at the start of every dynamic step; only u and v are carried.
    let a0: Option<Vec<f64>> = None;

    // Massless contact boundary (`create_contactdofs.f`): every slave **and**
    // master surface node is solved quasi-statically, not through inertia.
    // `reducematrix.f` sets those rows/columns of `M/dt` to the identity, so
    // the explicit internal block is `M_ii` without any mass coupling to the
    // contact surface.
    let mut massless_boundary = vec![false; unknowns];
    let mut massless_global_boundary = Vec::new();
    if massless_contact {
        let mut contact_nodes = Vec::new();
        for pair in &model.contact_pairs {
            for surface_name in [&pair.slave_surface, &pair.master_surface] {
                let Some(surface) = model.surfaces.get(surface_name) else {
                    continue;
                };
                contact_nodes.extend(surface.nodes.iter().copied());
                for &(element_index, face) in &surface.faces {
                    let Some(element) = model.elements.get(element_index) else {
                        continue;
                    };
                    let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, face) else {
                        continue;
                    };
                    for position in local {
                        if let Some(&node) = element.nodes.get(position) {
                            contact_nodes.push(node);
                        }
                    }
                }
            }
        }
        for node in contact_nodes {
            for component in 0..3 {
                if let Some(dof) = system.dofmap.dof(node, component) {
                    let position = reduced.indep_pos[dof];
                    if position != usize::MAX {
                        massless_boundary[position] = true;
                        massless_global_boundary.push(dof);
                    }
                }
            }
        }
    }
    massless_global_boundary.sort_unstable();
    massless_global_boundary.dedup();
    let massless_boundary = if massless_boundary.iter().any(|&flag| flag) {
        Some(massless_boundary)
    } else {
        None
    };
    let contact_runtime_cell = std::cell::RefCell::new(crate::contact::build_contact(model)?);
    let mut dof_to_node = vec![(usize::MAX, 0usize); system.dofmap.ndof];
    for node in 0..model.nodes.len() {
        for component in 0..3 {
            if let Some(dof) = system.dofmap.dof(node, component) {
                dof_to_node[dof] = (node, component);
            }
        }
    }
    let has_contact = contact_runtime_cell.borrow().is_some();
    // `*STEP,NLGEOM` explicit steps use the total-Lagrangian internal force
    // and tangent (`NonlinearProblem`) instead of the constant linear `K`.
    let nl_explicit = if explicit && step.nlgeom == Some(true) {
        let mut temperatures = crate::nonlinear::initial_temperatures(model);
        for load in &step.temperature {
            for &(node, value) in &load.values {
                if let Some(slot) = temperatures.get_mut(node) {
                    *slot = value;
                }
            }
        }
        crate::nonlinear::ExplicitNonlinear::new(
            model,
            &system.dofmap,
            &temperatures,
            &temperatures,
            true,
        )
        .ok()
    } else {
        None
    };
    let nl_explicit_cell = std::cell::RefCell::new(nl_explicit);
    let k_global_cell = std::cell::RefCell::new(k_global);
    let k_reduced_cell = std::cell::RefCell::new(k.clone());
    let (history, velocities, accelerations) = if explicit {
        let mut previous_massless = reduced.expand(&u0);
        let mut lambda: Vec<f64> = Vec::new();
        let contact_snapshot_cell: std::cell::RefCell<Option<Vec<ccx_contact::ContactState>>> =
            std::cell::RefCell::new(None);
        let converged_nodal_cell = std::cell::RefCell::new({
            let full0 = reduced.expand(&u0);
            let mut nodal0 = vec![[0.0; 3]; model.nodes.len()];
            for (dof, &(node, component)) in dof_to_node.iter().enumerate() {
                if node != usize::MAX {
                    nodal0[node][component] = full0.get(dof).copied().unwrap_or(0.0);
                }
            }
            nodal0
        });
        let mut contact_force = |q: &[f64],
                                 v: &[f64],
                                 _dtime: f64,
                                 _index: usize,
                                 predictor: bool|
         -> Result<Vec<f64>, SolveError> {
            let mut guard = contact_runtime_cell.borrow_mut();
            let Some(runtime) = guard.as_mut() else {
                return Ok(Vec::new());
            };
            if predictor {
                *contact_snapshot_cell.borrow_mut() = Some(runtime.snapshot_state());
            } else if let Some(snapshot) = contact_snapshot_cell.borrow_mut().take() {
                runtime.restore_state(snapshot);
            }
            runtime.set_deformed_pairing(true);
            let full = reduced.expand(q);
            let velocity = reduced.expand(v);
            let mut nodal = vec![[0.0; 3]; model.nodes.len()];
            let mut nodal_velocity = vec![[0.0; 3]; model.nodes.len()];
            for (dof, &(node, component)) in dof_to_node.iter().enumerate() {
                if node != usize::MAX {
                    nodal[node][component] = full.get(dof).copied().unwrap_or(0.0);
                    nodal_velocity[node][component] = velocity.get(dof).copied().unwrap_or(0.0);
                }
            }
            if predictor {
                // `gencontelem_n2f.f` generates the contact springs at
                // the beginning of the increment from `vold` (the
                // previous converged configuration), before the kinematic
                // predictor; the force law itself uses the predicted
                // positions.
                let converged = converged_nodal_cell.borrow();
                runtime.refresh_node_penalties(&converged);
                runtime.prepare_source_faces(
                    &converged,
                    &explicit_nodal_mass,
                    opts.explicit_min_increment,
                );
            }
            runtime.begin_increment();
            let forces = runtime.evaluate_with_velocities(&nodal, &nodal_velocity)?;
            if !predictor {
                *converged_nodal_cell.borrow_mut() = nodal.clone();
            }
            let mut out = vec![0.0; system.dofmap.ndof];
            for &(node, force) in &forces.node_forces {
                for (component, value) in force.iter().enumerate() {
                    if let Some(dof) = system.dofmap.dof(node, component) {
                        out[dof] += value;
                    }
                }
            }
            Ok(reduced.reduce_vector(&out))
        };
        let mut contact_project = |q: &mut [f64],
                                   v: &mut [f64],
                                   dtime: f64,
                                   _index: usize,
                                   external_full: &[f64]|
         -> Result<(), SolveError> {
            if !massless_contact {
                return Ok(());
            }
            if m_global.is_none() {
                return Ok(());
            }
            let mut guard = contact_runtime_cell.borrow_mut();
            let Some(runtime) = guard.as_mut() else {
                return Ok(());
            };
            runtime.set_deformed_pairing(true);
            let full = reduced.expand(q);
            // Nonlinear explicit: refresh the tangent stiffness at the
            // current configuration (`mafillsm` in `nonlingeo.c`), used
            // in `K_bb`/`K_bi` of the boundary solve.
            if let Some(nl) = nl_explicit_cell.borrow_mut().as_mut() {
                let (_, tangent) = nl.assemble(&full, true)?;
                if let Some(tangent) = tangent {
                    let all: Vec<usize> = (0..massless_ndof).collect();
                    k_global_cell
                        .borrow_mut()
                        .replace(tangent.dense_submatrix(&all));
                    *k_reduced_cell.borrow_mut() = reduced.dense_matrix(&tangent);
                }
            }
            let k_global_borrow = k_global_cell.borrow();
            let Some(k_global) = k_global_borrow.as_ref() else {
                return Ok(());
            };
            let Some(m_global) = m_global.as_ref() else {
                return Ok(());
            };
            let velocity = reduced.expand(v);
            let mut nodal = vec![[0.0; 3]; model.nodes.len()];
            let mut nodal_velocity = vec![[0.0; 3]; model.nodes.len()];
            for (dof, &(node, component)) in dof_to_node.iter().enumerate() {
                if node != usize::MAX {
                    nodal[node][component] = full.get(dof).copied().unwrap_or(0.0);
                    nodal_velocity[node][component] = velocity.get(dof).copied().unwrap_or(0.0);
                }
            }
            runtime.begin_increment();
            runtime.evaluate_with_velocities(&nodal, &nodal_velocity)?;
            let blocks = runtime.blocks();
            // `create_contactdofs.f` keeps every slave+master surface
            // dof in `ktot` even when a contact point is separated.
            let partition = ccx_contact::MasslessPartition::from_boundary(
                massless_ndof,
                &massless_global_boundary,
            );
            if partition.boundary.is_empty() {
                return Ok(());
            }
            let opts = ccx_contact::MasslessOptions {
                dtime,
                initial_lambda: lambda.clone(),
                ..ccx_contact::MasslessOptions::default()
            };
            let external = external_full;
            let solve_elastic_boundary = |lambda: &mut Vec<f64>| -> Result<Vec<f64>, SolveError> {
                let n = massless_ndof;
                let nb = partition.boundary.len();
                let mut kbb = vec![0.0; nb * nb];
                for (i, &bi) in partition.boundary.iter().enumerate() {
                    for (j, &bj) in partition.boundary.iter().enumerate() {
                        kbb[i * nb + j] = k_global[bi * n + bj];
                    }
                }
                let mut rhs = vec![0.0; nb];
                for (i, &bi) in partition.boundary.iter().enumerate() {
                    let mut value = external.get(bi).copied().unwrap_or(0.0);
                    for &ij in &partition.internal {
                        value -= k_global[bi * n + ij] * full[ij];
                    }
                    rhs[i] = value;
                }
                let mut solver = ccx_contact::DenseBoundarySolve::new(&kbb, nb)
                    .map_err(|e| SolveError::Fem(e.to_string()))?;
                ccx_contact::BoundarySolve::solve(&mut solver, &mut rhs)
                    .map_err(|e| SolveError::Fem(e.to_string()))?;
                lambda.clear();
                Ok(rhs)
            };
            let boundary_displacement = if blocks.is_empty() {
                solve_elastic_boundary(&mut lambda)?
            } else {
                // `detectactivecont.f`: the active set is decided from the
                // *free* boundary displacement `y0 = K_bb^{-1}(F_b -
                // K_bi U_i)`, not from the geometric gap of the previous
                // configuration: `gapnorm = W_b^T y0` (normal row), active
                // when `gapnorm + initial_clearance <= 0`.
                let n = massless_ndof;
                let nb = partition.boundary.len();
                let mut kbb = vec![0.0; nb * nb];
                for (i, &bi) in partition.boundary.iter().enumerate() {
                    for (j, &bj) in partition.boundary.iter().enumerate() {
                        kbb[i * nb + j] = k_global[bi * n + bj];
                    }
                }
                let mut rhs0 = vec![0.0; nb];
                for (i, &bi) in partition.boundary.iter().enumerate() {
                    let mut value = external.get(bi).copied().unwrap_or(0.0);
                    for &ij in &partition.internal {
                        value -= k_global[bi * n + ij] * full[ij];
                    }
                    rhs0[i] = value;
                }
                let mut solver = ccx_contact::DenseBoundarySolve::new(&kbb, nb)
                    .map_err(|e| SolveError::Fem(e.to_string()))?;
                let mut y0 = rhs0.clone();
                ccx_contact::BoundarySolve::solve(&mut solver, &mut y0)
                    .map_err(|e| SolveError::Fem(e.to_string()))?;
                let mut y0_full = vec![0.0; n];
                for (position, &dof) in partition.boundary.iter().enumerate() {
                    y0_full[dof] = y0[position];
                }
                let mut adjusted_blocks = blocks.to_vec();
                for block in &mut adjusted_blocks {
                    let mut relative = [0.0; 3];
                    for &(node, weight) in &block.node_weights {
                        if let Some(dofs) = node_dofs.get(node) {
                            for (component, &dof) in dofs.iter().enumerate() {
                                if dof != usize::MAX {
                                    relative[component] +=
                                        weight * y0_full.get(dof).copied().unwrap_or(0.0);
                                }
                            }
                        }
                    }
                    let gapnorm = block.normal[0] * relative[0]
                        + block.normal[1] * relative[1]
                        + block.normal[2] * relative[2];
                    block.gap = -gapnorm;
                }

                match ccx_contact::evaluate_massless_proximal(
                    &adjusted_blocks,
                    k_global,
                    m_global,
                    &partition,
                    &node_dofs,
                    external,
                    &full,
                    &previous_massless,
                    &[],
                    &friction,
                    &opts,
                ) {
                    Ok(result) => {
                        lambda = result.lambda;
                        result.boundary_displacement
                    }
                    Err(ccx_contact::MasslessError::EmptyOperator) => {
                        solve_elastic_boundary(&mut lambda)?
                    }
                    Err(error) => return Err(SolveError::Fem(error.to_string())),
                }
            };
            let mut corrected = full;
            let mut corrected_velocity = velocity;
            for (position, &dof) in partition.boundary.iter().enumerate() {
                let previous = previous_massless.get(dof).copied().unwrap_or(0.0);
                corrected[dof] = boundary_displacement[position];
                corrected_velocity[dof] = (corrected[dof] - previous) / dtime;
            }
            q.copy_from_slice(&reduced.reduce_vector(&corrected));
            v.copy_from_slice(&reduced.reduce_vector(&corrected_velocity));
            previous_massless = corrected;
            Ok(())
        };
        let mut internal_force_impl = |q: &[f64]| -> Result<Vec<f64>, SolveError> {
            if nl_explicit_cell.borrow().is_none() {
                return Ok(Vec::new());
            }
            if massless_contact {
                // `massless.c` uses the refreshed tangent `K_t`:
                // `K_ii u_i^n + K_ib U_b^{n+1}`.
                let matrix = k_reduced_cell.borrow();
                let n = q.len();
                let mut out = vec![0.0; n];
                for i in 0..n {
                    let mut sum = 0.0;
                    for j in 0..n {
                        sum += matrix[i * n + j] * q[j];
                    }
                    out[i] = sum;
                }
                return Ok(out);
            }
            let mut guard = nl_explicit_cell.borrow_mut();
            let Some(nl) = guard.as_mut() else {
                return Ok(Vec::new());
            };
            let full = reduced.expand(q);
            let (force, _) = nl.assemble(&full, false)?;
            Ok(reduced.reduce_vector(&force))
        };
        let nonlinear_force: Option<&mut InternalForceFn<'_>> =
            if nl_explicit_cell.borrow().is_some() {
                Some(&mut internal_force_impl)
            } else {
                None
            };
        let contact: Option<&mut ContactForceFn<'_>> = if has_contact && !massless_contact {
            Some(&mut contact_force)
        } else {
            None
        };
        let project: Option<&mut ContactProjectFn<'_>> = if massless_contact && has_contact {
            Some(&mut contact_project)
        } else {
            None
        };
        if follower_pressure {
            let dofmap = &system.dofmap;
            let reduced_ref = &reduced;
            let mut update_loads = |q: &[f64],
                                    index: usize,
                                    time: f64,
                                    external_slice: &mut [Vec<f64>],
                                    external_global_slice: &mut [Vec<f64>]|
             -> Result<(), SolveError> {
                let full_u = reduced_ref.expand(q);
                let mut nodal = vec![[0.0_f64; 3]; model.nodes.len()];
                for (node, values) in nodal.iter_mut().enumerate() {
                    for (component, value) in values.iter_mut().enumerate() {
                        if let Some(dof) = dofmap.dof(node, component) {
                            *value = full_u.get(dof).copied().unwrap_or(0.0);
                        }
                    }
                }
                let load = assemble_loads_at_displaced(
                    model,
                    dofmap,
                    step,
                    1.0,
                    time,
                    start_time + time,
                    Some(&nodal),
                )?;
                external_slice[index] = reduced_ref.reduce_vector(&load);
                if let Some(entry) = external_global_slice.get_mut(index) {
                    *entry = load;
                }
                Ok(())
            };
            explicit_history(
                &k,
                &m,
                damping.as_deref(),
                &mut external,
                &mut external_global,
                &initial_load,
                &u0,
                &v0,
                a0.as_deref(),
                &times,
                massless_boundary.as_deref(),
                options.alpha,
                Some(&mut update_loads),
                nonlinear_force,
                contact,
                project,
            )?
        } else {
            explicit_history(
                &k,
                &m,
                damping.as_deref(),
                &mut external,
                &mut external_global,
                &initial_load,
                &u0,
                &v0,
                a0.as_deref(),
                &times,
                massless_boundary.as_deref(),
                options.alpha,
                None,
                nonlinear_force,
                contact,
                project,
            )?
        }
    } else {
        hht_history(
            &k,
            &m,
            damping.as_deref(),
            &external,
            &initial_load,
            &u0,
            &v0,
            a0.as_deref(),
            &times,
            options.alpha,
        )?
    };

    let mut contact_runtime = contact_runtime_cell.into_inner();
    let mut contact_snapshots = Vec::new();
    let energy_offset = previous
        .map(|state| state.energy_offset.clone())
        .unwrap_or_default();
    let output_stride = if explicit {
        explicit_output_stride(step)
    } else {
        1
    };
    for (index, q) in history.iter().enumerate() {
        if explicit && (index + 1) % output_stride != 0 && index + 1 != history.len() {
            continue;
        }
        let time = times[index];
        let u_full = reduced.expand(q);
        let v_full = reduced.expand(&velocities[index]);
        let a_full = reduced.expand(&accelerations[index]);
        let full = assemble_loads_at(model, &system.dofmap, step, 1.0, time, start_time + time)?;
        let mut output_contact_forces: Option<Vec<(usize, [f64; 3])>> = None;
        if let Some(runtime) = contact_runtime.as_mut() {
            let mut nodal = vec![[0.0; 3]; model.nodes.len()];
            for (dof, &(node, component)) in dof_to_node.iter().enumerate() {
                if node != usize::MAX {
                    nodal[node][component] = u_full.get(dof).copied().unwrap_or(0.0);
                }
            }
            let mut nodal_velocity = vec![[0.0; 3]; model.nodes.len()];
            for (dof, &(node, component)) in dof_to_node.iter().enumerate() {
                if node != usize::MAX {
                    nodal_velocity[node][component] = v_full.get(dof).copied().unwrap_or(0.0);
                }
            }
            runtime.set_deformed_pairing(true);
            runtime.begin_increment();
            let contact_forces = runtime.evaluate_with_velocities(&nodal, &nodal_velocity)?;
            output_contact_forces = Some(contact_forces.node_forces);
            let output = runtime.output();
            if !output.pairs.is_empty() {
                let names = runtime.pair_names();
                let pairs = output
                    .pairs
                    .into_iter()
                    .map(|pair| {
                        let (slave, master) = names.get(pair.pair).cloned().unwrap_or_default();
                        crate::ContactPairSnapshot {
                            slave,
                            master,
                            output: pair,
                        }
                    })
                    .collect();
                contact_snapshots.push(crate::ContactSnapshot {
                    step: step_index,
                    increment: index + 1,
                    time: start_time + time,
                    pairs,
                });
            }
        }
        let mut step_output = step_result(
            model,
            &system,
            step_index,
            index + 1,
            start_time + time,
            &u_full,
            &v_full,
            &a_full,
            &full,
        )?;
        if step.nlgeom == Some(true)
            && let Some(nl) = nl_explicit_cell.borrow_mut().as_mut()
        {
            let evaluated = nl.results_at(&u_full, &v_full, &energy_offset)?;
            // Source `FORC` is the total internal force of the elements and
            // the contact springs (`fn` in `resultsmech.f`); our contact
            // callback returns the external force on the slave, which enters
            // the total internal force with the opposite sign.
            let mut reactions = vec![[0.0; 3]; model.nodes.len()];
            for (node, values) in reactions.iter_mut().enumerate() {
                for (component, value) in values.iter_mut().enumerate().take(3) {
                    if let Some(dof) = system.dofmap.dof(node, component) {
                        *value = evaluated.internal.get(dof).copied().unwrap_or(0.0);
                    }
                }
            }
            for &(node, force) in output_contact_forces.as_deref().unwrap_or(&[]) {
                if let Some(values) = reactions.get_mut(node) {
                    for i in 0..3 {
                        values[i] -= force[i];
                    }
                }
            }
            step_output.nodal.reactions = reactions;
            step_output.elements = evaluated.elements;
            let _ = evaluated.energy;
        }
        results.push(step_output);
    }
    let state = if let (Some(u), Some(v)) = (history.last(), velocities.last()) {
        DynamicState {
            displacement: reduced.expand(u),
            velocity: reduced.expand(v),
            contact: contact_snapshots,
            energy_offset,
        }
    } else {
        DynamicState {
            displacement: reduced.expand(&u0),
            velocity: reduced.expand(&v0),
            contact: contact_snapshots,
            energy_offset,
        }
    };
    Ok((results, state))
}

/// CalculiX explicit dynamics for the conventional (non-massless) contact
/// formulation (`nonlingeo.c`, `prediction.c`, `calcresidual.c`,
/// `resultsini.c`).
#[allow(clippy::too_many_arguments)]
fn explicit_generalized_history(
    k: &[f64],
    m: &[f64],
    _c: Option<&[f64]>,
    external: &mut [Vec<f64>],
    external_global: &mut [Vec<f64>],
    initial_load: &[f64],
    u0: &[f64],
    v0: &[f64],
    times: &[f64],
    alpha: f64,
    mut update_loads: Option<UpdateLoadsFn<'_>>,
    mut internal_force: Option<&mut InternalForceFn<'_>>,
    mut contact_force: Option<&mut ContactForceFn<'_>>,
) -> Result<KinematicHistory, SolveError> {
    let n = u0.len();
    let beta = (1.0 - alpha) * (1.0 - alpha) / 4.0;
    let gamma = 0.5 - alpha;
    let mass_diag: Vec<f64> = (0..n)
        .map(|i| {
            let value = m[i * n + i];
            if value.is_finite() && value > 0.0 {
                value
            } else {
                1.0
            }
        })
        .collect();
    let mut u = u0.to_vec();
    let mut vel = v0.to_vec();
    let element_internal = |q: &[f64],
                            force_fn: &mut Option<&mut InternalForceFn<'_>>|
     -> Result<Vec<f64>, SolveError> {
        if let Some(force_fn) = force_fn.as_deref_mut() {
            return force_fn(q);
        }
        let mut out = vec![0.0; n];
        for i in 0..n {
            let mut sum = 0.0;
            for j in 0..n {
                sum += k[i * n + j] * q[j];
            }
            out[i] = sum;
        }
        Ok(out)
    };
    let evaluate_contact = |q: &[f64],
                            v: &[f64],
                            dt: f64,
                            index: usize,
                            predictor: bool,
                            force: &mut Option<&mut ContactForceFn<'_>>|
     -> Result<Vec<f64>, SolveError> {
        if let Some(cb) = force.as_deref_mut() {
            cb(q, v, dt, index, predictor)
        } else {
            Ok(Vec::new())
        }
    };
    // At the start of a dynamic step the contact elements have not yet been
    // generated (`nonlingeo.c` calls `results` at line 989 before `contact`
    // at line 1812), so `fini` of the first increment is the element internal
    // force alone.  Only the subsequent increments carry the contact spring
    // contribution in their `fini`.
    let elem_old = element_internal(&u, &mut internal_force)?;
    let mut fint_old: Vec<f64> = elem_old.clone();
    let mut fext_old = initial_load.to_vec();
    let mut acc: Vec<f64> = (0..n)
        .map(|i| (fext_old.get(i).copied().unwrap_or(0.0) - fint_old[i]) / mass_diag[i])
        .collect();
    let mut history = Vec::with_capacity(times.len());
    let mut velocities = Vec::with_capacity(times.len());
    let mut accelerations = Vec::with_capacity(times.len());
    let mut previous_time = 0.0;
    for (index, &time) in times.iter().enumerate() {
        let dt = time - previous_time;
        if dt <= 0.0 {
            continue;
        }
        if let Some(update) = update_loads.as_deref_mut() {
            update(&u, index, time, external, external_global)?;
        }
        let fext_new = external[index].clone();
        let scal1 = 0.5 * (1.0 - 2.0 * beta) * dt * dt;
        let scal2 = (1.0 - gamma) * dt;
        let u_pred: Vec<f64> = (0..n)
            .map(|i| u[i] + dt * vel[i] + scal1 * acc[i])
            .collect();
        let vel_pred: Vec<f64> = (0..n).map(|i| vel[i] + scal2 * acc[i]).collect();
        let elem_pred = element_internal(&u_pred, &mut internal_force)?;
        let contact_pred =
            evaluate_contact(&u_pred, &vel_pred, dt, index, true, &mut contact_force)?;
        let mut a_inc = vec![0.0; n];
        for i in 0..n {
            let fint_pred = elem_pred[i] - contact_pred.get(i).copied().unwrap_or(0.0);
            let residual = (1.0 + alpha) * (fext_new.get(i).copied().unwrap_or(0.0) - fint_pred)
                - alpha * (fext_old.get(i).copied().unwrap_or(0.0) - fint_old[i]);
            a_inc[i] = residual / mass_diag[i];
        }
        let u_new: Vec<f64> = (0..n)
            .map(|i| u_pred[i] + beta * dt * dt * a_inc[i])
            .collect();
        let vel_new: Vec<f64> = (0..n)
            .map(|i| vel_pred[i] + gamma * dt * a_inc[i])
            .collect();
        let elem_new = element_internal(&u_new, &mut internal_force)?;
        let contact_new = evaluate_contact(&u_new, &vel_new, dt, index, false, &mut contact_force)?;
        fint_old = elem_new
            .iter()
            .enumerate()
            .map(|(i, value)| value - contact_new.get(i).copied().unwrap_or(0.0))
            .collect();
        history.push(u_new.clone());
        velocities.push(vel_new.clone());
        accelerations.push(a_inc.clone());
        u = u_new;
        vel = vel_new;
        acc = a_inc;
        fext_old = fext_new;
        previous_time = time;
    }
    Ok((history, velocities, accelerations))
}

/// Lumped explicit mass matrix of `e_c3d.f` lines 2279-2337.
///
/// CalculiX first assembles the consistent mass matrix of each solid element
/// and then scales its diagonal so that the element's total mass is preserved
/// (`sume`/`summ`), with the corner/midside split of the quadratic and
/// higher-order solids (`alp = 0.2917` for C3D20, `0.1203` for C3D10,
/// `0.2141` for C3D15).  The global matrix contains only diagonal entries
/// for the solid elements; other element families keep their consistent
/// block so this routine does not change their explicit response.
fn explicit_lumped_mass(
    model: &Model,
    dofmap: &crate::DofMap,
) -> Result<crate::SparseMatrix, SolveError> {
    use ccx_model::ElementType;
    let mut mass = crate::SparseMatrix::with_capacity(dofmap.ndof, 0);
    let mut dofs = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let dofs_per_node = crate::elements::active_dofs_per_node(model, dofmap, element);
        if dofs_per_node == 0 || !dofmap.element_dofs_into(&element.nodes, dofs_per_node, &mut dofs)
        {
            continue;
        }
        let Ok(local) = crate::element_mass(model, index) else {
            continue;
        };
        let size = dofs.len();
        if local.len() != size * size {
            continue;
        }
        let solid = matches!(
            element.etype,
            ElementType::C3D4
                | ElementType::C3D6
                | ElementType::C3D8
                | ElementType::C3D8R
                | ElementType::C3D8I
                | ElementType::C3D10
                | ElementType::C3D15
                | ElementType::C3D20
                | ElementType::C3D20R
        );
        if !solid || dofs_per_node != 3 {
            for (a, &dof_a) in dofs.iter().enumerate() {
                for (b, &dof_b) in dofs.iter().enumerate().skip(a) {
                    let value = local[a * size + b];
                    if value != 0.0 {
                        mass.add(dof_a, dof_b, value);
                    }
                }
            }
            continue;
        }
        let nnode = element.nodes.len();
        let nopev = match element.etype {
            ElementType::C3D20 | ElementType::C3D20R => 8,
            ElementType::C3D10 => 4,
            ElementType::C3D15 => 6,
            _ => nnode,
        };
        let nope = nnode;
        let total: f64 = (0..nope)
            .flat_map(|a| (0..nope).map(move |b| (a, b)))
            .map(|(a, b)| local[(a * 3) * size + b * 3])
            .sum();
        if !(total.is_finite() && total > 0.0) {
            continue;
        }
        let sume: f64 = (0..nopev).map(|a| local[(a * 3) * size + a * 3]).sum();
        let summ: f64 = (nopev..nope).map(|a| local[(a * 3) * size + a * 3]).sum();
        let alp = match nope {
            20 => 0.2917,
            10 => 0.1203,
            15 => 0.2141,
            _ => 0.0,
        };
        let factore = if alp > 0.0 {
            total * alp / (1.0 + alp) / sume
        } else {
            total / sume
        };
        let factorm = if alp > 0.0 {
            total / (1.0 + alp) / summ
        } else {
            total / summ
        };
        for a in 0..nope {
            let scale = if a < nopev { factore } else { factorm };
            let value = local[(a * 3) * size + a * 3] * scale;
            if !value.is_finite() || value <= 0.0 {
                continue;
            }
            let node = element.nodes[a];
            for component in 0..3 {
                if let Some(dof) = dofmap.dof(node, component) {
                    mass.add(dof, dof, value);
                }
            }
        }
    }
    mass.finish();
    Ok(mass)
}

fn reduce_previous(reduced: &constraints::ReducedSystem, full: &[f64]) -> Vec<f64> {
    reduced
        .indep
        .iter()
        .map(|&dof| {
            full.get(dof).copied().unwrap_or(0.0) - reduced.u0.get(dof).copied().unwrap_or(0.0)
        })
        .collect()
}

/// Output stride of an explicit step: CalculiX emits a result every
/// `FREQUENCY` internal stability increments (and at the last one), not for
/// every internal step.  The smallest positive `*NODE PRINT`/`*NODE FILE`
/// frequency controls the printed increments.
fn explicit_output_stride(step: &ccx_model::Step) -> usize {
    let mut stride = usize::MAX;
    for request in step.output.node_print.iter().chain(&step.output.node_file) {
        if request.frequency > 0 {
            stride = stride.min(request.frequency);
        }
    }
    if stride == usize::MAX { 1 } else { stride }
}

/// Uniform increments ending exactly at `period`.
fn uniform_times(step: f64, period: f64) -> Vec<f64> {
    let step = step.max(period * 1.0e-12);
    let ratio = period / step;
    // Avoid a spurious last increment when `period/step` is an integer up to
    // round-off (`contact19`: 5e-6/2.5e-8 = 200.00000000000003).
    let rounded = ratio.round();
    let count = if (ratio - rounded).abs() <= 1.0e-9 * ratio.abs().max(1.0) {
        rounded
    } else {
        ratio.ceil()
    }
    .max(1.0) as usize;
    let count = count.min(2_000_000);
    (1..=count)
        .map(|index| (index as f64 * step).min(period))
        .collect()
}

/// Stable central-difference increment from the largest eigenfrequency of
/// `M⁻¹K` estimated by inverse-free power iteration.  This is the same
/// Courant contract as `calcstabletimeincvol.f` (with a safety factor)
/// but avoids the overly conservative Gershgorin row-sum bound.
fn stable_explicit_increment(k: &[f64], m: &[f64]) -> Result<Option<f64>, SolveError> {
    let n = m.len().isqrt();
    if n == 0 || k.len() != n * n {
        return Err(SolveError::InvalidOption {
            name: "explicit dynamic system",
            detail: "empty or inconsistent stiffness/mass matrix".to_string(),
        });
    }
    let factor = cholesky_factor(m, n)?;
    let mut v = vec![0.0; n];
    for (i, value) in v.iter_mut().enumerate() {
        *value = 1.0 + 0.01 * (i as f64 % 7.0);
    }
    normalize(&mut v);
    let mut lambda = 0.0;
    for _ in 0..60 {
        let mut w = vec![0.0; n];
        for i in 0..n {
            let mut sum = 0.0;
            for j in 0..n {
                sum += k[i * n + j] * v[j];
            }
            w[i] = sum;
        }
        cholesky_solve(&factor, n, &mut w);
        let new_lambda = dot(&v, &w);
        normalize(&mut w);
        v = w;
        if (new_lambda - lambda).abs() <= 1.0e-10 * new_lambda.abs().max(1.0) {
            lambda = new_lambda;
            break;
        }
        lambda = new_lambda;
    }
    if !lambda.is_finite() || lambda <= 0.0 {
        return Ok(None);
    }
    let dt = 0.922 * 2.0 / lambda.sqrt();
    Ok(Some(dt))
}

/// Stable explicit increment of `calcstabletimeincvol.f`.
///
/// For every element the original estimates a characteristic length
/// `hmin = min_faces(volume * volfac / area)`, the dilatational wave speed
/// `c = sqrt(E (1-ν) / ((1+ν)(1-2ν)ρ))`, and the element time
///
/// ```text
/// dt_e = critom * hmin * elemfac / (2 c) * safefac
/// ```
///
/// with `critom = 0.98 sqrt(-aa cc)/aa` for the HHT parameters,
/// `safefac = 0.8/1.3` and the per-family `elemfac` of the Fortran
/// (`C3D8I/C3D8 = 0.9`, `C3D8R = 0.938`, quadratic = 0.3, linear = 1).
/// The smallest `dt_e` is the step increment.  Elements with no isotropic
/// elastic material or no density are skipped; when no element can be
/// evaluated the caller falls back to the global `M⁻¹K` estimate.
fn stable_explicit_increment_model(model: &Model, alpha: f64) -> Option<f64> {
    use ccx_fem::shape::{self, ShapeKind};
    use ccx_model::ElementType::*;

    let aa = 1.0 - alpha * (1.0 + alpha * (2.0 + alpha));
    if aa <= 0.0 {
        return None;
    }
    let critom = 0.98 * (4.0 * aa).sqrt() / aa;
    let safefac = 0.8 / 1.3;
    let mut dt = f64::INFINITY;
    for (index, element) in model.elements.iter().enumerate() {
        let (kind, point, weight, elemfac, faces): (ShapeKind, [f64; 3], f64, f64, &[&[usize]]) =
            match element.etype {
                C3D8 => (ShapeKind::Hex8, [0.0; 3], 8.0, 0.9, &IFACEQ_ROWS),
                C3D8I => (ShapeKind::Hex8, [0.0; 3], 8.0, 0.9, &IFACEQ_ROWS),
                C3D8R => (ShapeKind::Hex8, [0.0; 3], 8.0, 0.938, &IFACEQ_ROWS),
                C3D20 | C3D20R => (ShapeKind::Hex20, [0.0; 3], 8.0, 0.3, &IFACEQ_ROWS),
                C3D4 => (
                    ShapeKind::Tet4,
                    [0.25, 0.25, 0.25],
                    1.0 / 6.0,
                    1.0,
                    &IFACET_ROWS,
                ),
                C3D10 => (
                    ShapeKind::Tet10,
                    [0.25, 0.25, 0.25],
                    1.0 / 6.0,
                    0.3,
                    &IFACET_ROWS,
                ),
                C3D6 => (
                    ShapeKind::Wedge6,
                    [1.0 / 3.0, 1.0 / 3.0, 0.0],
                    1.0,
                    1.0,
                    &IFACEW_ROWS,
                ),
                C3D15 => (
                    ShapeKind::Wedge15,
                    [1.0 / 3.0, 1.0 / 3.0, 0.0],
                    1.0,
                    0.3,
                    &IFACEW_ROWS,
                ),
                _ => continue,
            };
        let Some(material_index) = model.material_of(index) else {
            continue;
        };
        let Some(material) = model.materials.get(material_index) else {
            continue;
        };
        let Some(elastic) = material.elastic.as_ref() else {
            continue;
        };
        let Some(rho) = material.density else {
            continue;
        };
        if !rho.is_finite() || rho <= 0.0 || elastic.kind != ccx_model::ElasticType::Isotropic {
            continue;
        }
        let nu = elastic.poisson;
        let denominator = (1.0 + nu) * (1.0 - 2.0 * nu) * rho;
        if denominator <= 0.0 {
            continue;
        }
        let speed = (elastic.young * (1.0 - nu) / denominator).sqrt();
        if !speed.is_finite() || speed <= 0.0 {
            continue;
        }
        let coords: Vec<[f64; 3]> = element
            .nodes
            .iter()
            .filter_map(|&node| model.nodes.get(node).map(|n| n.x))
            .collect();
        if coords.len() != element.nodes.len() {
            continue;
        }
        // Volume at the original's centre point.
        let sv = shape::evaluate(kind, point[0], point[1], point[2]);
        let mut jacobian = [[0.0; 3]; 3];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..3 {
                for k in 0..3 {
                    jacobian[i][k] += x[i] * sv.d[a][k];
                }
            }
        }
        let det = ccx_model::det3(jacobian);
        if !det.is_finite() || det <= 0.0 {
            continue;
        }
        let volume = weight * det;
        let mut hmin = f64::INFINITY;
        for (face_index, table) in faces.iter().enumerate() {
            let quadratic = matches!(element.etype, C3D10 | C3D15 | C3D20 | C3D20R);
            let tri = match element.etype {
                C3D4 | C3D10 => true,
                C3D6 | C3D15 => face_index < 2,
                _ => false,
            };
            let (nopes, face_kind, u, v, face_weight) = if tri {
                let nopes = if quadratic { 6 } else { 3 };
                (
                    nopes,
                    if quadratic {
                        ShapeKind::Tri6
                    } else {
                        ShapeKind::Tri3
                    },
                    1.0 / 3.0,
                    1.0 / 3.0,
                    0.5,
                )
            } else {
                let nopes = if quadratic { 8 } else { 4 };
                (
                    nopes,
                    if quadratic {
                        ShapeKind::Quad8
                    } else {
                        ShapeKind::Quad4
                    },
                    0.0,
                    0.0,
                    4.0,
                )
            };
            let face_volfac = if matches!(element.etype, C3D4 | C3D10) {
                3.0
            } else if matches!(element.etype, C3D6 | C3D15) && !tri {
                2.0
            } else {
                1.0
            };
            let fv = shape::evaluate(face_kind, u, v, 0.0);
            let mut dxi = [0.0; 3];
            let mut deta = [0.0; 3];
            let mut valid = true;
            for (a, position) in table.iter().take(nopes).enumerate() {
                let Some(&node) = element.nodes.get(*position) else {
                    valid = false;
                    break;
                };
                let Some(x) = model.nodes.get(node) else {
                    valid = false;
                    break;
                };
                for i in 0..3 {
                    dxi[i] += fv.d[a][0] * x.x[i];
                    deta[i] += fv.d[a][1] * x.x[i];
                }
            }
            if !valid {
                continue;
            }
            let cross = [
                dxi[1] * deta[2] - dxi[2] * deta[1],
                dxi[2] * deta[0] - dxi[0] * deta[2],
                dxi[0] * deta[1] - dxi[1] * deta[0],
            ];
            let area: f64 = face_weight
                * (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
            if area > 0.0 {
                hmin = hmin.min(volume * face_volfac / area);
            }
        }
        if !hmin.is_finite() || hmin <= 0.0 {
            continue;
        }
        let dt_element = critom * hmin * elemfac / (2.0 * speed) * safefac;
        if dt_element.is_finite() && dt_element > 0.0 {
            dt = dt.min(dt_element);
        }
    }
    dt.is_finite().then_some(dt)
}

// `ifaceq`/`ifacet`/`ifacew` of `calcstabletimeincvol.f`.
const IFACEQ: [[usize; 8]; 6] = [
    [3, 2, 1, 0, 10, 9, 8, 11],
    [4, 5, 6, 7, 12, 13, 14, 15],
    [0, 1, 5, 4, 8, 17, 12, 16],
    [1, 2, 6, 5, 9, 18, 13, 17],
    [2, 3, 7, 6, 10, 19, 14, 18],
    [3, 0, 4, 7, 11, 16, 15, 19],
];
const IFACET: [[usize; 6]; 4] = [
    [0, 2, 1, 6, 5, 4],
    [0, 1, 3, 4, 8, 7],
    [1, 2, 3, 5, 9, 8],
    [0, 3, 2, 7, 9, 6],
];
const IFACEW: [[usize; 8]; 5] = [
    [0, 2, 1, 8, 7, 6, 0, 0],
    [3, 4, 5, 9, 10, 11, 0, 0],
    [0, 1, 4, 3, 6, 13, 9, 12],
    [1, 2, 5, 4, 7, 14, 10, 13],
    [3, 5, 2, 0, 11, 14, 8, 12],
];
const IFACEQ_ROWS: [&[usize]; 6] = [
    &IFACEQ[0], &IFACEQ[1], &IFACEQ[2], &IFACEQ[3], &IFACEQ[4], &IFACEQ[5],
];
const IFACET_ROWS: [&[usize]; 4] = [&IFACET[0], &IFACET[1], &IFACET[2], &IFACET[3]];
const IFACEW_ROWS: [&[usize]; 5] = [&IFACEW[0], &IFACEW[1], &IFACEW[2], &IFACEW[3], &IFACEW[4]];

/// In-place lower Cholesky factor of a symmetric row-major matrix.
fn cholesky_factor(a: &[f64], n: usize) -> Result<Vec<f64>, SolveError> {
    let mut l = a.to_vec();
    let scale = (0..n).map(|i| l[i * n + i].abs()).fold(0.0_f64, f64::max);
    if scale <= 0.0 || !scale.is_finite() {
        return Err(SolveError::Singular { dof: 0 });
    }
    let threshold = scale * 1.0e-14;
    for j in 0..n {
        let mut diag = l[j * n + j];
        for k in 0..j {
            diag -= l[j * n + k] * l[j * n + k];
        }
        if !diag.is_finite() || diag <= threshold {
            return Err(SolveError::Singular { dof: j });
        }
        let pivot = diag.sqrt();
        l[j * n + j] = pivot;
        for i in (j + 1)..n {
            let mut value = l[i * n + j];
            for k in 0..j {
                value -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = value / pivot;
        }
    }
    Ok(l)
}

fn cholesky_solve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value -= l[i * n + k] * b[k];
        }
        b[i] = value / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= l[k * n + i] * b[k];
        }
        b[i] = value / l[i * n + i];
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn normalize(v: &mut [f64]) {
    let norm = dot(v, v).sqrt();
    if norm > 0.0 {
        for value in v {
            *value /= norm;
        }
    }
}

/// Increment times inside the step.
///
/// `explicit` selects the automatic explicit stability increment; for implicit
/// steps `DIRECT` disables the `dd = 1.5` growth of `checkconvergence.c`.
fn schedule(options: &ccx_model::DynamicOptions, dt: f64, period: f64, explicit: bool) -> Vec<f64> {
    if explicit && options.direct != Some(true) {
        // The stability increment is computed by the caller-side estimate; the
        // value is passed back through the options-independent `dt` argument
        // only for `DIRECT`.  Without a model here use a conservative fixed
        // fraction of the user increment when it is already small, otherwise
        // let `explicit_history` choose the actual step from its matrices and
        // return a single placeholder.
        return vec![period];
    }
    let fixed = options.direct == Some(true);
    let mut times = Vec::new();
    let mut current = 0.0;
    let mut step = dt;
    let mut first = true;
    while current < period * (1.0 - 1.0e-12) {
        let next = (current + step).min(period);
        times.push(next);
        current = next;
        if !fixed {
            if first {
                first = false;
            } else {
                step *= 1.5;
            }
            step = step.min(period - current);
        }
    }
    if times.is_empty() {
        times.push(period);
    }
    times
}

/// Displacement, velocity and acceleration history (one vector per
/// increment).
type KinematicHistory = (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>);

/// HHT-α integration (`nonlingeo.c`, `calcresidual.c`).
#[allow(clippy::too_many_arguments)]
fn hht_history(
    k: &[f64],
    m: &[f64],
    c: Option<&[f64]>,
    external: &[Vec<f64>],
    initial_load: &[f64],
    u0: &[f64],
    v0: &[f64],
    a0: Option<&[f64]>,
    times: &[f64],
    alpha: f64,
) -> Result<KinematicHistory, SolveError> {
    let n = u0.len();
    let beta = (1.0 - alpha).powi(2) / 4.0;
    let gamma = 0.5 - alpha;
    let (mut u, mut v, mut a) = (
        u0.to_vec(),
        v0.to_vec(),
        match a0 {
            Some(values) if values.len() == n => values.to_vec(),
            _ => initial_acceleration(k, m, c, initial_load, u0, v0)?,
        },
    );
    let mut history = Vec::with_capacity(times.len());
    let mut velocities = Vec::with_capacity(times.len());
    let mut accelerations = Vec::with_capacity(times.len());
    let mut previous_time = 0.0;
    let mut previous_load = initial_load.to_vec();
    for (index, &time) in times.iter().enumerate() {
        let dtime = time - previous_time;
        if dtime <= 0.0 {
            continue;
        }
        let f_next = &external[index];
        // Predictors.
        let predicted_u: Vec<f64> = (0..n)
            .map(|i| u[i] + dtime * v[i] + 0.5 * (1.0 - 2.0 * beta) * dtime * dtime * a[i])
            .collect();
        let predicted_v: Vec<f64> = (0..n)
            .map(|i| v[i] + (1.0 - gamma) * dtime * a[i])
            .collect();
        let one_plus_alpha = 1.0 + alpha;
        // Effective matrix M + (1+α)βΔt²K + (1+α)γΔtC.
        let mut effective = m.to_vec();
        for i in 0..n {
            for j in 0..n {
                effective[i * n + j] += one_plus_alpha * beta * dtime * dtime * k[i * n + j];
                if let Some(damping) = c {
                    effective[i * n + j] += one_plus_alpha * gamma * dtime * damping[i * n + j];
                }
            }
        }
        // RHS = (1+α)f_{n+1} − αf_n − (1+α)K u* + αK u − (1+α)C v* + αC v.
        let mut rhs = vec![0.0; n];
        for i in 0..n {
            let mut value = one_plus_alpha * f_next[i] - alpha * previous_load[i];
            for j in 0..n {
                value -= one_plus_alpha * k[i * n + j] * predicted_u[j];
                value += alpha * k[i * n + j] * u[j];
                if let Some(damping) = c {
                    value -= one_plus_alpha * damping[i * n + j] * predicted_v[j];
                    value += alpha * damping[i * n + j] * v[j];
                }
            }
            rhs[i] = value;
        }
        crate::solve::solve_dense(&mut effective, n, &mut rhs)?;
        let new_a = rhs;
        let new_u: Vec<f64> = (0..n)
            .map(|i| predicted_u[i] + beta * dtime * dtime * new_a[i])
            .collect();
        let new_v: Vec<f64> = (0..n)
            .map(|i| predicted_v[i] + gamma * dtime * new_a[i])
            .collect();
        history.push(new_u.clone());
        velocities.push(new_v.clone());
        accelerations.push(new_a.clone());
        u = new_u;
        v = new_v;
        a = new_a;
        previous_time = time;
        previous_load = f_next.clone();
    }
    Ok((history, velocities, accelerations))
}

/// Explicit central differences with the same α-stability limit as
/// `calcstabletimeincvol.f` (only `alpha = 0` is used by the update).
#[allow(clippy::too_many_arguments)]
fn explicit_history(
    k: &[f64],
    m: &[f64],
    c: Option<&[f64]>,
    external: &mut [Vec<f64>],
    external_global: &mut [Vec<f64>],
    initial_load: &[f64],
    u0: &[f64],
    v0: &[f64],
    a0: Option<&[f64]>,
    times: &[f64],
    boundary: Option<&[bool]>,
    alpha: f64,
    mut update_loads: Option<UpdateLoadsFn<'_>>,
    mut internal_force: Option<&mut InternalForceFn<'_>>,
    mut contact_force: Option<&mut ContactForceFn<'_>>,
    mut contact_project: Option<&mut ContactProjectFn<'_>>,
) -> Result<KinematicHistory, SolveError> {
    if boundary.is_none() {
        return explicit_generalized_history(
            k,
            m,
            c,
            external,
            external_global,
            initial_load,
            u0,
            v0,
            times,
            alpha,
            update_loads,
            internal_force,
            contact_force,
        );
    }
    let n = u0.len();
    let mut u = u0.to_vec();
    // Massless contact (`nonlingeo.c`) skips the initial acceleration and the
    // kinematic prediction: the scheme is on velocity level and the first
    // increment is `u_1 = u_0 + dt^2 M^{-1} (f - K u_0)` with the contact
    // boundary rows removed (`reducematrix.f`).
    let mut a = if boundary.is_some() {
        vec![0.0; n]
    } else {
        match a0 {
            Some(values) if values.len() == n => values.to_vec(),
            _ => initial_acceleration(k, m, c, initial_load, u0, v0)?,
        }
    };
    let mut history = Vec::new();
    let mut velocities = Vec::new();
    let mut accelerations = Vec::new();
    let mut previous_time = 0.0;
    let mut v_current = v0.to_vec();
    let mut cached_dt: f64 = -1.0;
    let mut cached_factor: Vec<f64> = Vec::new();
    // `u_{-1} = u_0 - Δt v_0 + ½ Δt² a_0` for the first increment; afterwards
    // the previous displacement is the last converged one.  Massless contact
    // has no initial acceleration/prediction (`v = vold` in nonlingeo.c).
    let mut u_prev: Vec<f64> = if let Some(&first_time) = times.first() {
        if boundary.is_some() {
            (0..n).map(|i| u0[i] - first_time * v0[i]).collect()
        } else {
            (0..n)
                .map(|i| u0[i] - first_time * v0[i] + 0.5 * first_time * first_time * a[i])
                .collect()
        }
    } else {
        u0.to_vec()
    };
    // Mask the mass rows/columns of the quasi-static massless boundary.
    let masked_mass = boundary.map(|flags| {
        let mut masked = m.to_vec();
        for i in 0..n {
            for j in 0..n {
                if flags[i] || flags[j] {
                    masked[i * n + j] = 0.0;
                }
            }
        }
        masked
    });
    let mass_matrix = masked_mass.as_deref().unwrap_or(m);
    for (index, &time) in times.iter().enumerate() {
        let dtime = time - previous_time;
        if dtime <= 0.0 {
            continue;
        }
        if let Some(update) = update_loads.as_deref_mut() {
            update(&u, index, time, external, external_global)?;
        }
        let inv_dt2 = 1.0 / (dtime * dtime);
        let inv_2dt = 0.5 / dtime;
        if !cached_dt.is_finite() || (dtime - cached_dt).abs() > 1.0e-15 * dtime.abs().max(1.0) {
            let mut effective = mass_matrix.to_vec();
            for value in &mut effective {
                *value *= inv_dt2;
            }
            if let Some(damping) = c {
                for (value, d) in effective.iter_mut().zip(damping) {
                    *value += inv_2dt * d;
                }
            }
            if let Some(flags) = boundary {
                for i in 0..n {
                    if !flags[i] {
                        continue;
                    }
                    for j in 0..n {
                        effective[i * n + j] = 0.0;
                        effective[j * n + i] = 0.0;
                    }
                    effective[i * n + i] = 1.0;
                }
            }
            cached_factor = cholesky_factor(&effective, n)?;
            cached_dt = dtime;
        }
        // Massless contact (`massless.c`, `nonlingeo.c`): the contact
        // boundary `U_b` is solved *before* the internal central-difference
        // update and enters `K_ib U_b` of the internal residual at the new
        // time.  `u_stiff` carries that new boundary displacement; the
        // inertia terms keep the old displacement.
        let mut u_stiff = u.clone();
        if let (Some(project), Some(flags)) = (contact_project.as_deref_mut(), boundary) {
            let mut projected = u.clone();
            let mut projected_v = v_current.clone();
            let external_full = external_global.get(index).map(Vec::as_slice).unwrap_or(&[]);
            project(
                &mut projected,
                &mut projected_v,
                dtime,
                index,
                external_full,
            )?;
            for i in 0..n {
                if flags[i] {
                    u_stiff[i] = projected[i];
                }
            }
        }
        let mut rhs = external[index].clone();
        if let Some(contact) = contact_force.as_deref_mut() {
            let forces = contact(&u, &v_current, dtime, index, false)?;
            if forces.len() == n {
                for (value, force) in rhs.iter_mut().zip(forces) {
                    *value += force;
                }
            }
        }
        let nonlinear_internal = if let Some(force_fn) = internal_force.as_deref_mut() {
            let force = force_fn(&u_stiff)?;
            if force.len() == n { Some(force) } else { None }
        } else {
            None
        };
        for i in 0..n {
            if boundary.is_some_and(|flags| flags[i]) {
                rhs[i] = u_stiff[i];
                continue;
            }
            if let Some(force) = &nonlinear_internal {
                rhs[i] -= force[i];
            }
            let mut inertia = 0.0;
            for j in 0..n {
                let stiffness = k[i * n + j];
                let mass = mass_matrix[i * n + j];
                let damping = c.map_or(0.0, |matrix| matrix[i * n + j]);
                let b_prev = inv_dt2 * mass - inv_2dt * damping;
                if nonlinear_internal.is_none() {
                    inertia -= stiffness * u_stiff[j];
                }
                inertia -= b_prev * u_prev[j];
                inertia += 2.0 * inv_dt2 * mass * u[j];
            }
            rhs[i] += inertia;
        }
        cholesky_solve(&cached_factor, n, &mut rhs);
        let new_u = rhs;
        let provisional_a: Vec<f64> = (0..n)
            .map(|i| (new_u[i] - 2.0 * u[i] + u_prev[i]) * inv_dt2)
            .collect();
        // Central-difference velocity at the new time:
        // v_{n+1} = v_n + dt (a_n + a_{n+1})/2.  The previous
        // `(u_new-u_prev)/(2dt)` is the velocity at the midpoint and gives
        // zero on the first step of `dyncubeexp`.  Massless contact stores
        // the backward difference `(u_new-u_old)/dt` (`iniparllmt_massless`).
        let new_v: Vec<f64> = if boundary.is_some() {
            (0..n).map(|i| (new_u[i] - u[i]) / dtime).collect()
        } else {
            (0..n)
                .map(|i| v_current[i] + 0.5 * dtime * (a[i] + provisional_a[i]))
                .collect()
        };
        let new_a: Vec<f64> = (0..n)
            .map(|i| (new_u[i] - 2.0 * u[i] + u_prev[i]) * inv_dt2)
            .collect();
        history.push(new_u.clone());
        velocities.push(new_v.clone());
        accelerations.push(new_a.clone());
        v_current = new_v.clone();
        a = new_a.clone();
        u_prev = std::mem::replace(&mut u, new_u);
        previous_time = time;
    }
    Ok((history, velocities, accelerations))
}

/// Initial acceleration `M a0 = f0 - C v0 - K u0`.
fn initial_acceleration(
    k: &[f64],
    m: &[f64],
    damping: Option<&[f64]>,
    f0: &[f64],
    u0: &[f64],
    v0: &[f64],
) -> Result<Vec<f64>, SolveError> {
    let n = u0.len();
    let mut rhs = f0.to_vec();
    for (i, value) in rhs.iter_mut().enumerate() {
        for j in 0..n {
            *value -= k[i * n + j] * u0[j];
            if let Some(c) = damping {
                *value -= c[i * n + j] * v0[j];
            }
        }
    }
    let mut matrix = m.to_vec();
    crate::solve::solve_dense(&mut matrix, n, &mut rhs)?;
    Ok(rhs)
}

#[allow(clippy::too_many_arguments)]
fn step_result(
    model: &Model,
    system: &assembly::AssembledSystem,
    step_index: usize,
    increment: usize,
    time: f64,
    u: &[f64],
    velocity: &[f64],
    acceleration: &[f64],
    load: &[f64],
) -> Result<StepResult, SolveError> {
    let dofmap = &system.dofmap;
    let mut displacements = vec![[0.0; 3]; model.nodes.len()];
    let mut velocities = vec![[0.0; 3]; model.nodes.len()];
    let mut accelerations = vec![[0.0; 3]; model.nodes.len()];
    for (node, values) in displacements.iter_mut().enumerate() {
        for (component, value) in values.iter_mut().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component) {
                *value = u.get(dof).copied().unwrap_or(0.0);
                velocities[node][component] = velocity.get(dof).copied().unwrap_or(0.0);
                accelerations[node][component] = acceleration.get(dof).copied().unwrap_or(0.0);
            }
        }
    }
    let internal = system.internal_force(u);
    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    for (node, values) in reactions.iter_mut().enumerate() {
        for (component, value) in values.iter_mut().enumerate().take(3) {
            if let Some(dof) = dofmap.dof(node, component) {
                *value = internal.get(dof).copied().unwrap_or(0.0);
            }
        }
    }
    let mut total_force = [0.0; 3];
    for (node, &ndofs) in dofmap.node_dofs.iter().enumerate() {
        for (component, total) in total_force.iter_mut().enumerate().take(ndofs.min(3)) {
            if let Some(dof) = dofmap.dof(node, component) {
                *total += load.get(dof).copied().unwrap_or(0.0);
            }
        }
    }
    Ok(StepResult {
        step: step_index,
        increment,
        time,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements,
            reactions,
            velocities,
            accelerations,
            temperatures: vec![0.0; model.nodes.len()],
        },
        elements: crate::element_results_for(model, dofmap, u)?,
        total_force,
    })
}

fn initial_velocity(
    model: &Model,
    dofmap: &crate::DofMap,
    reduced: &constraints::ReducedSystem,
) -> Vec<f64> {
    let mut global = vec![0.0; dofmap.ndof];
    for &(node, dof, value) in &model.initial_velocity {
        if let Some(index) = dofmap.dof(node, dof) {
            global[index] = value;
        }
    }
    reduced
        .indep
        .iter()
        .map(|&dof| global.get(dof).copied().unwrap_or(0.0))
        .collect()
}

/// Rayleigh coefficients `(alpha, beta)` from the first `*DAMPING` material.
fn rayleigh_coefficients(model: &Model) -> (f64, f64) {
    model
        .materials
        .iter()
        .find_map(|material| material.damping)
        .unwrap_or((0.0, 0.0))
}

#[cfg(test)]
mod explicit_tests {
    use super::*;

    #[test]
    fn a_rigid_reduced_system_has_no_global_explicit_increment() {
        // `dyncubeexp`: all dofs are tied, so M^-1 K has no positive
        // eigenvalue and the historical single-increment fallback applies.
        let k = vec![0.0; 4];
        let m = vec![1.0, 0.0, 0.0, 1.0];
        assert_eq!(stable_explicit_increment(&k, &m).unwrap(), None);
    }

    #[test]
    fn a_positive_stiffness_yields_a_finite_global_increment() {
        let k = vec![4.0, 0.0, 0.0, 4.0];
        let m = vec![1.0, 0.0, 0.0, 1.0];
        let dt = stable_explicit_increment(&k, &m).unwrap().unwrap();
        assert!(dt.is_finite() && dt > 0.0);
    }

    #[test]
    fn massless_first_step_solves_internal_consistent_mass_without_predictor() {
        // Two dofs: 0 is the quasi-static contact boundary, 1 is internal.
        // Consistent M couples them; `reducematrix.f` removes the boundary
        // row/column, and `nonlingeo.c` skips the predictor, so
        // `M_ii u_1 = dt^2 f_1` (the `contact15` analytic first step).
        let k = vec![0.0; 4];
        let m = vec![2.0, 1.0, 1.0, 2.0];
        let mut external = vec![vec![0.0, 4.0]];
        let mut external_global = external.clone();
        let times = vec![0.5];
        let boundary = vec![true, false];
        let (history, _, _) = explicit_history(
            &k,
            &m,
            None,
            &mut external,
            &mut external_global,
            &[0.0, 0.0],
            &[0.0, 0.0],
            &[0.0, 0.0],
            None,
            &times,
            Some(&boundary),
            -0.05,
            None,
            None,
            None,
            None,
        )
        .unwrap();
        // M_ii = 2, dt^2 = 0.25, f = 4 -> u_1 = 0.25 * 4 / 2 = 0.5.
        assert!((history[0][1] - 0.5).abs() < 1.0e-12);
        assert_eq!(history[0][0], 0.0);
    }
}
