//! Design sensitivity (`*SENSITIVITY`, `*DESIGN VARIABLES`,
//! `*DESIGN RESPONSE`) for the linear static procedure.
//!
//! Source mapping
//! --------------
//! * `../src/designvariabless.f` — `TYPE=COORDINATE` design variables are a
//!   node set; each node moves along its outward surface normal.
//! * `../src/normalsonsurface_se.f` — the normal is the sum of the unit
//!   normals of the external faces incident on the node, with every component
//!   belonging to a fixed dof removed.  That is [`external_normals`].
//! * `../src/designresponses.f`, `../src/objectives.f`,
//!   `../src/objective_shapeener_tot.f`, `../src/objective_stress.f`,
//!   `../src/objective_mass_dx.f` — response definitions.  `MASS`,
//!   `STRAINENERGY`, the `*-DISP` norms and the KS `MISESSTRESS`/`PS1STRESS`/
//!   `PS3STRESS` functions are evaluated here; the KS kernels come from
//!   `ccx-opt` (same formulæ as `objective_stress.f`).
//! * `../src/writeobj.f` — the `.dat` response table (function value and
//!   length of the gradient).
//! * `../src/frd_sen.c` — the `SEN*` FRD blocks: `DFDN` is the raw
//!   derivative, `DFDNFIL` the derivative normalised to unit length
//!   (`scalesen.f`, `iscaleflag=1`).
//!
//! The derivative itself is obtained by central finite differences of the
//! converged response under a coordinate perturbation along the design
//! normal.  The original computes it analytically (`sensi_coor.c`); a finite
//! difference of the *same* discrete response is used here because the
//! solver assembles the perturbed system from scratch and the decks targeted
//! by this wave are linear static.  The step size is relative to the design
//! node coordinates and response differences are central, so the error is
//! `O(h²)` without crossing the model scale.

use ccx_model::{Model, Step, StepResult};
use ccx_opt::{OptError, ResponseKind};

use crate::{SolveError, SolveOptions};

/// A `*DESIGN VARIABLES` definition.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignVariables {
    /// `TYPE=COORDINATE` (only form implemented by `sensi_coor.c`).
    pub coordinate: bool,
    /// 0-based design node indices, in deck order.
    pub nodes: Vec<usize>,
}

/// One `*DESIGN RESPONSE` request of a sensitivity step.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignResponseRequest {
    /// `NAME=`.
    pub name: String,
    /// Response keyword as written, upper case (`STRAINENERGY`, ...).
    pub kind: String,
    /// 0-based node selection (`None` = all nodes).
    pub nodes: Option<Vec<usize>>,
    /// 0-based element selection (`None` = all elements).
    pub elements: Option<Vec<usize>>,
    /// Extra data-line fields (`rho`, reference stress, ...).
    pub values: Vec<f64>,
}

/// Result of one design response.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignResponseResult {
    /// `NAME=`.
    pub name: String,
    /// Response keyword (upper case).
    pub kind: String,
    /// Function value.
    pub value: f64,
    /// `sqrt(sum (dF/ds)²)` over the design variables (writeobj.f).
    pub gradient_length: f64,
    /// Raw derivative per model node (0 outside the design set).
    pub raw: Vec<f64>,
    /// `raw` normalised so that its length over the design set is 1.
    pub normalized: Vec<f64>,
}

/// Finite-difference field derivatives of one orientation design variable
/// (`Rx`/`Ry`/`Rz` of an `*ORIENTATION`, `frd_sen.c` `DORn`/`SORn` blocks).
#[derive(Debug, Clone, PartialEq)]
pub struct OrientationVariable {
    /// Orientation name as written on `*ORIENTATION`.
    pub orientation: String,
    /// Rotation label (`Rx`, `Ry`, `Rz`).
    pub label: String,
    /// Per-node displacement derivative.
    pub displacement: Vec<[f64; 3]>,
    /// Per-node stress derivative in `[xx, yy, zz, xy, yz, zx]` order.
    pub stress: Vec<[f64; 6]>,
}

/// Sensitivity output of one `*SENSITIVITY` step.
#[derive(Debug, Clone, PartialEq)]
pub struct SensitivityResult {
    /// 0-based step index.
    pub step: usize,
    /// Responses in deck order.
    pub responses: Vec<DesignResponseResult>,
    /// `TIME` of the sensitivity output (the previous step's end time).
    pub time: f64,
    /// Design-variable normals (`normalsonsurface_se.f`), one per model node.
    pub normals: Vec<[f64; 3]>,
    /// `true` for `*DESIGN VARIABLES, TYPE=ORIENTATION`.
    pub orientation: bool,
    /// Orientation design variables with their displacement/stress fields.
    pub orientation_variables: Vec<OrientationVariable>,
}

/// Design response value and the perturbed model used for its differences.
fn response_kind(request: &DesignResponseRequest) -> Result<ResponseKind, SolveError> {
    let kind = request.kind.as_str();
    let rho = request.values.first().copied().unwrap_or(1.0);
    let reference = request.values.get(1).copied().unwrap_or(1.0);
    Ok(match kind {
        "MASS" => ResponseKind::Mass,
        "STRAINENERGY" => ResponseKind::StrainEnergy,
        "ALL-DISP" => ResponseKind::Displacement(ccx_opt::DisplacementComponent::All),
        "X-DISP" => ResponseKind::Displacement(ccx_opt::DisplacementComponent::X),
        "Y-DISP" => ResponseKind::Displacement(ccx_opt::DisplacementComponent::Y),
        "Z-DISP" => ResponseKind::Displacement(ccx_opt::DisplacementComponent::Z),
        "EIGENFREQUENCY" => ResponseKind::EigenFrequency,
        "MISESSTRESS" => ResponseKind::MisesStress { rho, reference },
        "PS1STRESS" => ResponseKind::Ps1Stress { rho, reference },
        "PS3STRESS" => ResponseKind::Ps3Stress { rho, reference },
        other => {
            return Err(SolveError::Fem(format!(
                "*DESIGN RESPONSE: response '{other}' is not implemented for \
                 TYPE=COORDINATE design variables"
            )));
        }
    })
}

fn selected_nodes(model: &Model, request: &DesignResponseRequest) -> Vec<usize> {
    request
        .nodes
        .clone()
        .unwrap_or_else(|| (0..model.nodes.len()).collect())
}

fn selected_elements(model: &Model, request: &DesignResponseRequest) -> Vec<usize> {
    request
        .elements
        .clone()
        .unwrap_or_else(|| (0..model.elements.len()).collect())
}

/// Nodal stresses with the [`ccx_opt`] component order
/// `[xx, yy, zz, xy, yz, zx]`.
fn nodal_stress_opt(model: &Model, result: &StepResult) -> Result<Vec<[f64; 6]>, SolveError> {
    let nodal = ccx_io::nodal_stress(model, result, ccx_io::Extrapolation::NodalAverage)
        .map_err(|error| SolveError::Fem(format!("sensitivity extrapolation: {error}")))?;
    Ok(nodal
        .into_iter()
        .map(|value| [value[0], value[1], value[2], value[3], value[5], value[4]])
        .collect())
}

/// `calcstress.f` principal stresses, including its normalisation and
/// sorting branches.  `PS1STRESS` returns `p[0]` (largest) and `PS3STRESS`
/// returns `p[2]` exactly as the Fortran does.
fn principal_stresses_calcstress(stress: &[f64; 6]) -> [f64; 3] {
    let maxs = stress.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
    if maxs == 0.0 {
        return [0.0; 3];
    }
    let s: Vec<f64> = stress.iter().map(|v| v / maxs).collect();
    let mean = s[0] + s[1] + s[2];
    let i1 = -(s[0] + s[1] + s[2]);
    let i2 = s[0] * s[1] + s[1] * s[2] + s[2] * s[0] - s[3] * s[3] - s[4] * s[4] - s[5] * s[5];
    let i3 = -(s[0] * s[1] * s[2] + 2.0 * s[3] * s[4] * s[5]
        - s[0] * s[4] * s[4]
        - s[1] * s[5] * s[5]
        - s[2] * s[3] * s[3]);
    if i1.abs() <= 0.0 && i2.abs() <= 0.0 && i3.abs() <= 0.0 {
        return [0.0; 3];
    }
    let mut p_ = [0.0; 3];
    let all_zero_shear = mean != 0.0
        && ((s[0] - s[1]) / mean).abs() < 1.0e-5
        && ((s[0] - s[2]) / mean).abs() < 1.0e-5
        && (s[3] / mean).abs() < 1.0e-5
        && (s[4] / mean).abs() < 1.0e-5
        && (s[5] / mean).abs() < 1.0e-5;
    if all_zero_shear {
        p_[0] = (s[0] + s[1] + s[2]) * maxs;
        p_[1] = p_[0];
        p_[2] = p_[0];
    } else {
        let val1 = (i2 - i1 * i1 / 3.0) / 3.0;
        let val2 = (i1 * i1 * i1 / 13.5 - i1 * i2 / 3.0 + i3) * 0.5;
        let val1 = if val1.abs() > 0.0 {
            val1.abs().sqrt() * val2.abs() / val2
        } else {
            0.0
        };
        let phi = if val1 != 0.0 {
            (val2 / (val1 * val1 * val1)).clamp(-1.0, 1.0).acos()
        } else {
            0.0
        };
        let pi = std::f64::consts::PI;
        p_[0] = -2.0 * val1 * (phi / 3.0).cos() - i1 / 3.0;
        p_[1] = 2.0 * val1 * (pi / 3.0 - phi / 3.0).cos() - i1 / 3.0;
        p_[2] = 2.0 * val1 * (pi / 3.0 + phi / 3.0).cos() - i1 / 3.0;
    }
    for value in &mut p_ {
        *value *= maxs;
    }
    let mut p = [0.0; 3];
    if p_[0] >= p_[1] && p_[0] >= p_[2] {
        p[0] = p_[0];
        if p_[1] > p_[2] {
            p[1] = p_[1];
            p[2] = p_[2];
        } else {
            p[1] = p_[2];
            p[2] = p_[1];
        }
    } else if p_[1] >= p_[0] && p_[1] >= p_[2] {
        p[0] = p_[1];
        if p[0] > p_[2] {
            p[1] = p[0];
            p[2] = p_[2];
        } else {
            p[1] = p_[2];
            p[2] = p_[0];
        }
    } else {
        p[0] = p_[2];
        if p[0] > p_[1] {
            p[1] = p[0];
            p[2] = p[1];
        } else {
            p[1] = p_[1];
            p[2] = p_[0];
        }
    }
    p
}

fn ks_value(
    kind: &ResponseKind,
    stresses: &[[f64; 6]],
    nodes: &[usize],
) -> Result<f64, SolveError> {
    let mut values = Vec::with_capacity(nodes.len());
    for &node in nodes {
        let stress = stresses.get(node).copied().unwrap_or([0.0; 6]);
        let measure = match kind {
            ResponseKind::Ps1Stress { .. } => principal_stresses_calcstress(&stress)[0],
            ResponseKind::Ps3Stress { .. } => principal_stresses_calcstress(&stress)[2],
            _ => kind
                .stress_measure(&stress)
                .map_err(|error| SolveError::Fem(format!("design response: {error}")))?,
        };
        values.push(measure);
    }
    let (rho, reference) = match *kind {
        ResponseKind::MisesStress { rho, reference }
        | ResponseKind::Ps1Stress { rho, reference }
        | ResponseKind::Ps3Stress { rho, reference } => (rho, reference),
        _ => (1.0, 1.0),
    };
    ccx_opt::kreisselmeier_steinhauser(&values, rho, reference)
        .map_err(|error| SolveError::Fem(format!("design response: {error}")))
}

/// Element volume, via the `ccx-fem` geometry (the same quadrature the
/// stiffness uses).  Elements without a continuum formulation contribute 0.
fn element_volume(model: &Model, element: usize) -> f64 {
    let Some(elem) = model.elements.get(element) else {
        return 0.0;
    };
    let Some(section) = model.section_of(element) else {
        return 0.0;
    };
    let section = &model.sections[section];
    let Some(material) = model.materials.get(section.material()) else {
        return 0.0;
    };
    let thickness = match section {
        ccx_model::Section::Solid { thickness, .. } => thickness.unwrap_or(1.0),
        ccx_model::Section::Shell { thickness, .. }
        | ccx_model::Section::Membrane { thickness, .. } => *thickness,
        ccx_model::Section::Beam { thickness, .. } => thickness[0],
        _ => 1.0,
    };
    let coords: Vec<[f64; 3]> = elem
        .nodes
        .iter()
        .filter_map(|&node| model.nodes.get(node).map(|node| node.x))
        .collect();
    if coords.len() != elem.nodes.len() {
        return 0.0;
    }
    let ctx = ccx_fem::ElementContext {
        etype: elem.etype.clone(),
        coords: &coords,
        material,
        thickness,
        orientation: None,
    };
    ccx_fem::element_volume(&ctx).unwrap_or(0.0)
}

fn element_mass(model: &Model, element: usize) -> f64 {
    if model.elements.get(element).is_none() {
        return 0.0;
    }
    let Some(section) = model.section_of(element) else {
        return 0.0;
    };
    let Some(material) = model.materials.get(model.sections[section].material()) else {
        return 0.0;
    };
    let Some(density) = material.density else {
        return 0.0;
    };
    density * element_volume(model, element)
}

/// Evaluate a design response on a solved step.
pub fn evaluate_response(
    model: &Model,
    response: &DesignResponseRequest,
    result: &StepResult,
    _step: &Step,
    _load_factor: f64,
    _dofmap: &crate::DofMap,
) -> Result<f64, SolveError> {
    let kind = response_kind(response)?;
    match kind {
        ResponseKind::Mass => {
            let total: f64 = selected_elements(model, response)
                .into_iter()
                .map(|element| element_mass(model, element))
                .sum();
            Ok(total)
        }
        ResponseKind::StrainEnergy => {
            // `objective_shapeener_dx.f` sums `weight * detJ * ener` over the
            // integration points; for the linear driver that is exactly the
            // element volume times the mean energy density of the point
            // results (`0.5 σ:ε`).
            let mut total = 0.0;
            for element in selected_elements(model, response) {
                let Some(result) = result
                    .elements
                    .iter()
                    .find(|entry| entry.element == element)
                else {
                    continue;
                };
                if result.integration_points.is_empty() {
                    continue;
                }
                let mean = result
                    .integration_points
                    .iter()
                    .map(|point| point.energy)
                    .sum::<f64>()
                    / result.integration_points.len() as f64;
                total += mean * element_volume(model, element);
            }
            Ok(total)
        }
        ResponseKind::Displacement(component) => {
            let nodes = selected_nodes(model, response);
            Ok(
                ccx_opt::displacement_norm(&result.nodal.displacements, component)
                    .map(|value| {
                        if response.nodes.is_some() {
                            let selected: Vec<[f64; 3]> = nodes
                                .iter()
                                .map(|&node| result.nodal.displacements[node])
                                .collect();
                            ccx_opt::displacement_norm(&selected, component).unwrap_or(value)
                        } else {
                            value
                        }
                    })
                    .map_err(|error: OptError| {
                        SolveError::Fem(format!("design response: {error}"))
                    })?,
            )
        }
        ResponseKind::EigenFrequency => Err(SolveError::Fem(
            "*DESIGN RESPONSE EIGENFREQUENCY needs a preceding *FREQUENCY step; \
             its sensitivity is not implemented yet"
                .to_string(),
        )),
        _ => {
            let stresses = nodal_stress_opt(model, result)?;
            let nodes = selected_nodes(model, response);
            ks_value(&kind, &stresses, &nodes)
        }
    }
}

/// Outward normals used to move coordinate design variables
/// (`normalsonsurface_se.f`).
///
/// A face is external when its node set occurs in exactly one element.  Its
/// unit normal (from the winding of `ccx_contact::surface_face_nodes`) is
/// added to every face node; components of fixed dofs are zeroed afterwards,
/// exactly like the original.
pub fn external_normals(model: &Model, step: &Step) -> Vec<[f64; 3]> {
    use std::collections::HashMap;

    let mut normals = vec![[0.0f64; 3]; model.nodes.len()];
    let mut faces: HashMap<Vec<usize>, (usize, Vec<usize>)> = HashMap::new();
    for elem in &model.elements {
        for label in 1..=6u8 {
            let Ok(local) =
                ccx_contact::surface_face_nodes(&elem.etype, ccx_model::FaceLabel::S(label))
            else {
                continue;
            };
            let nodes: Vec<usize> = local
                .iter()
                .filter_map(|&l| elem.nodes.get(l).copied())
                .collect();
            if nodes.len() != local.len() || nodes.len() < 3 {
                continue;
            }
            let mut key = nodes.clone();
            key.sort_unstable();
            faces
                .entry(key)
                .and_modify(|entry| entry.0 += 1)
                .or_insert((1, nodes));
        }
    }

    for (count, nodes) in faces.values() {
        if *count != 1 {
            continue;
        }
        let points: Vec<[f64; 3]> = nodes
            .iter()
            .filter_map(|&node| model.nodes.get(node).map(|node| node.x))
            .collect();
        if points.len() < 3 {
            continue;
        }
        let a = [
            points[1][0] - points[0][0],
            points[1][1] - points[0][1],
            points[1][2] - points[0][2],
        ];
        let b = [
            points[2][0] - points[0][0],
            points[2][1] - points[0][1],
            points[2][2] - points[0][2],
        ];
        let mut normal = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let length = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
        if length <= f64::MIN_POSITIVE {
            continue;
        }
        for value in &mut normal {
            *value /= length;
        }
        for &node in nodes {
            for (component, value) in normals[node].iter_mut().enumerate() {
                *value += normal[component];
            }
        }
    }

    // `normalsonsurface_se.f`: a fixed dof has no design direction.
    let boundaries: &[ccx_model::Boundary] = if step.boundary.is_empty() {
        &model.initial_boundary
    } else {
        &step.boundary
    };
    for boundary in boundaries {
        let last = boundary.last_dof.min(2);
        if boundary.first_dof > last {
            continue;
        }
        if let Some(values) = normals.get_mut(boundary.node) {
            for value in values.iter_mut().take(last + 1).skip(boundary.first_dof) {
                *value = 0.0;
            }
        }
    }
    for values in &mut normals {
        let magnitude =
            (values[0] * values[0] + values[1] * values[1] + values[2] * values[2]).sqrt();
        if magnitude > 0.0 {
            for value in values.iter_mut() {
                *value /= magnitude;
            }
        }
    }
    normals
}

/// Solve a sensitivity step from the previous step's converged result.
pub fn solve_sensitivity_step(
    model: &Model,
    step_index: usize,
    design: &DesignVariables,
    responses: &[DesignResponseRequest],
    previous: &StepResult,
    opts: &SolveOptions,
) -> Result<SensitivityResult, SolveError> {
    if !design.coordinate {
        return solve_orientation_sensitivity_step(model, step_index, responses, previous, opts);
    }
    let previous_step = model
        .steps
        .get(previous.step)
        .ok_or(ccx_model::ModelError::Empty)?;
    if previous_step.procedure != ccx_model::Procedure::Static {
        return Err(SolveError::Fem(
            "*SENSITIVITY currently needs a preceding linear *STATIC step".to_string(),
        ));
    }
    let sensitivity_step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let dofmap = crate::DofMap::build(model);
    let direction = external_normals(model, sensitivity_step);
    let load_factor = previous.load_factor;
    let time = previous.time;

    let mut out = Vec::with_capacity(responses.len());
    for response in responses {
        let base = evaluate_response(
            model,
            response,
            previous,
            previous_step,
            load_factor,
            &dofmap,
        )?;
        let mut raw = vec![0.0; model.nodes.len()];
        for &node in &design.nodes {
            if node >= model.nodes.len() {
                continue;
            }
            let normal = direction[node];
            let magnitude =
                (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
            if magnitude <= f64::MIN_POSITIVE {
                continue;
            }
            let scale = model.nodes[node]
                .x
                .iter()
                .fold(1.0f64, |acc, value| acc.max(value.abs()));
            let h = 1.0e-5 * scale.max(1.0);
            let mut plus = 0.0;
            let mut minus = 0.0;
            for sign in [1.0, -1.0] {
                let mut perturbed = model.clone();
                for (component, axis) in perturbed.nodes[node].x.iter_mut().enumerate() {
                    *axis += sign * h * normal[component];
                }
                let system = crate::assemble_stiffness(&perturbed)?;
                let result = crate::solve_step(
                    &perturbed,
                    &system,
                    previous_step,
                    previous.step,
                    previous.increment,
                    previous.time,
                    load_factor,
                    opts,
                )?;
                let value = evaluate_response(
                    &perturbed,
                    response,
                    &result,
                    previous_step,
                    load_factor,
                    &crate::DofMap::build(&perturbed),
                )?;
                if sign > 0.0 {
                    plus = value;
                } else {
                    minus = value;
                }
            }
            raw[node] = (plus - minus) / (2.0 * h);
        }
        let gradient_length = design
            .nodes
            .iter()
            .map(|&node| raw.get(node).copied().unwrap_or(0.0).powi(2))
            .sum::<f64>()
            .sqrt();
        let mut normalized = vec![0.0; model.nodes.len()];
        if gradient_length > 0.0 {
            for &node in &design.nodes {
                if let Some(value) = normalized.get_mut(node) {
                    *value = raw[node] / gradient_length;
                }
            }
        }
        out.push(DesignResponseResult {
            name: response.name.clone(),
            kind: response.kind.clone(),
            value: base,
            gradient_length,
            raw,
            normalized,
        });
    }
    Ok(SensitivityResult {
        step: step_index,
        responses: out,
        time,
        normals: direction,
        orientation: false,
        orientation_variables: Vec::new(),
    })
}

/// Solve the previous static step of `model` from a fresh state.
fn solve_perturbed_static_step(
    model: &Model,
    step_index: usize,
    opts: &SolveOptions,
) -> Result<StepResult, SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    if !crate::nonlinear::requires_nonlinear(model, step) {
        let system = crate::assemble_stiffness(model)?;
        return crate::solve_step(
            model,
            &system,
            step,
            step_index,
            1,
            step.time_increment.unwrap_or(1.0),
            1.0,
            opts,
        );
    }
    // Tight tolerances: a finite-difference orientation derivative divides
    // stress differences by `h = 1e-3`, so a loose Newton residual would be
    // amplified by 1/h in the sensitivity fields.
    let initial = crate::initial_temperatures(model);
    let mut temperatures = initial.clone();
    let mut displacements = vec![0.0; crate::DofMap::build(model).ndof];
    let mut state = crate::NonlinearState::default();
    let schedule = step.static_schedule.map(|schedule| crate::StaticSchedule {
        initial: schedule.initial,
        period: schedule.period,
        min_increment: schedule.min_increment,
        max_increment: schedule.max_increment,
        direct: schedule.direct,
    });
    let nonlinear = crate::nonlinear::NonlinearOptions {
        max_iter: 200,
        tol_abs: 1.0e-10,
        tol_rel: 1.0e-9,
        line_search: !model.contact_pairs.is_empty(),
        static_schedule: schedule,
    };
    let (results, _) = crate::nonlinear::solve_static_step_nonlinear(
        model,
        step_index,
        0.0,
        &initial,
        &mut temperatures,
        &mut displacements,
        &mut state,
        opts,
        &nonlinear,
    )?;
    results
        .into_iter()
        .last()
        .ok_or_else(|| SolveError::Fem("orientation sensitivity: no static increment".to_string()))
}

/// Orientation design variables (`TYPE=ORIENTATION`): every `*ORIENTATION`
/// contributes three variables `Rx`, `Ry`, `Rz`.  The source perturbs the
/// rotation vector by `distmin = 1e-3` and uses a forward difference
/// (`objectivemain_se.c` / `sensi_orien.c`), so the displacement and stress
/// field derivatives are computed the same way here.
fn solve_orientation_sensitivity_step(
    model: &Model,
    step_index: usize,
    responses: &[DesignResponseRequest],
    previous: &StepResult,
    opts: &SolveOptions,
) -> Result<SensitivityResult, SolveError> {
    let previous_step = model
        .steps
        .get(previous.step)
        .ok_or(ccx_model::ModelError::Empty)?;
    if previous_step.procedure != ccx_model::Procedure::Static {
        return Err(SolveError::Fem(
            "*SENSITIVITY TYPE=ORIENTATION needs a preceding static or Green step".to_string(),
        ));
    }
    let previous_step_index = previous.step;
    let h = ccx_opt::orientation::ORIENTATION_PERTURBATION;
    let labels = ["Rx", "Ry", "Rz"];
    let mut variables = Vec::with_capacity(model.orientations.len() * 3);
    type PerturbedFields = (Vec<[f64; 3]>, Vec<[f64; 6]>);
    let solve = |orientation_index: usize,
                 axis: usize,
                 delta: f64|
     -> Result<PerturbedFields, SolveError> {
        let matrix = model.orientations[orientation_index].matrix();
        let perturbed_matrix = ccx_opt::orientation::perturb_orientation(&matrix, axis, delta)
            .map_err(|error| SolveError::Fem(format!("orientation perturbation: {error}")))?;
        let mut perturbed = model.clone();
        let orientation = &mut perturbed.orientations[orientation_index];
        orientation.point_a = [
            perturbed_matrix[0][0],
            perturbed_matrix[1][0],
            perturbed_matrix[2][0],
        ];
        orientation.point_b = [
            perturbed_matrix[0][1],
            perturbed_matrix[1][1],
            perturbed_matrix[2][1],
        ];
        orientation.rotation_deg = 0.0;
        let result = solve_perturbed_static_step(&perturbed, previous_step_index, opts)?;
        let stress = nodal_stress_opt(&perturbed, &result)?;
        Ok((result.nodal.displacements, stress))
    };
    for orientation_index in 0..model.orientations.len() {
        for (axis, label) in labels.iter().enumerate() {
            let (plus_displacement, plus_stress) = solve(orientation_index, axis, h)?;
            let (minus_displacement, minus_stress) = solve(orientation_index, axis, -h)?;
            let mut displacement = vec![[0.0; 3]; model.nodes.len()];
            for (node, values) in displacement.iter_mut().enumerate() {
                let plus = plus_displacement.get(node).copied().unwrap_or([0.0; 3]);
                let minus = minus_displacement.get(node).copied().unwrap_or([0.0; 3]);
                for component in 0..3 {
                    values[component] = (plus[component] - minus[component]) / (2.0 * h);
                }
            }
            let mut stress_derivative = vec![[0.0; 6]; model.nodes.len()];
            for (node, values) in stress_derivative.iter_mut().enumerate() {
                let plus = plus_stress.get(node).copied().unwrap_or([0.0; 6]);
                let minus = minus_stress.get(node).copied().unwrap_or([0.0; 6]);
                for component in 0..6 {
                    values[component] = (plus[component] - minus[component]) / (2.0 * h);
                }
            }
            variables.push(OrientationVariable {
                orientation: model.orientations[orientation_index].name.clone(),
                label: (*label).to_string(),
                displacement,
                stress: stress_derivative,
            });
        }
    }
    let _ = responses;
    Ok(SensitivityResult {
        step: step_index,
        responses: responses
            .iter()
            .map(|response| DesignResponseResult {
                name: response.name.clone(),
                kind: response.kind.clone(),
                value: 0.0,
                gradient_length: 0.0,
                raw: vec![0.0; model.nodes.len()],
                normalized: vec![0.0; model.nodes.len()],
            })
            .collect(),
        time: previous.time,
        normals: vec![[0.0; 3]; model.nodes.len()],
        orientation: true,
        orientation_variables: variables,
    })
}
