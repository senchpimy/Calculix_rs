//! Raw-deck cards that `ccx-input` does not store yet, recovered by the CLI.
//!
//! The parser intentionally owns the INP representation; the backlog cards of
//! this wave (`*SUBMODEL`, `*MATRIX ASSEMBLE`, `*RETAINED NODAL DOFS`,
//! `*SUBSTRUCTURE MATRIX OUTPUT`, `*REFINE MESH`) are scanned from the text
//! here and handed to `ccx-solver` without editing `ccx-input`.
//!
//! The scan follows the same keyword names and 0-based step indexing used by
//! `deck_hints` in `main.rs`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};

use ccx_model::Model;

/// `*MATRIX ASSEMBLE` (`../src/matrixassembles.f`).
#[derive(Debug, Clone, Default)]
pub struct MatrixAssembleCard {
    pub name: String,
    pub stiffness_file: PathBuf,
    pub mass_file: Option<PathBuf>,
}

/// One `*SUBSTRUCTURE GENERATE` step.
#[derive(Debug, Clone, Default)]
pub struct SubstructureCard {
    /// 0-based step index.
    pub step: usize,
    pub retained: Vec<ccx_solver::substructure::RetainedDof>,
    /// `OUTPUT FILE=USER DEFINED` (true) or `OUTPUT FILE=MATRIX` (false).
    pub user_defined: bool,
    pub file_name: Option<String>,
    pub has_output: bool,
}

/// A `*SUBMODEL` global definition.
#[derive(Debug, Clone, Default)]
pub struct SubmodelCard {
    pub input: PathBuf,
    pub global_elset: Option<String>,
    /// Node set named on the data line.
    pub node_set: Option<String>,
}

/// A `*BOUNDARY, SUBMODEL` data line.
#[derive(Debug, Clone)]
pub struct SubmodelBoundaryCard {
    pub step: usize,
    pub node_set: String,
    pub first_dof: usize,
    pub last_dof: usize,
    pub dataset: Option<usize>,
}

/// A `*TEMPERATURE, SUBMODEL` data line.
#[derive(Debug, Clone)]
pub struct SubmodelTemperatureCard {
    pub step: usize,
    pub node_set: String,
    pub dataset: Option<usize>,
}

/// All backlog cards of one deck.
#[derive(Debug, Clone, Default)]
pub struct BacklogHints {
    pub matrix_assemble: Vec<MatrixAssembleCard>,
    pub substructure: Vec<SubstructureCard>,
    pub submodels: Vec<SubmodelCard>,
    pub submodel_boundaries: Vec<SubmodelBoundaryCard>,
    pub submodel_temperatures: Vec<SubmodelTemperatureCard>,
    /// `*REFINE MESH` per step (index = 0-based step in the scanned deck).
    pub refine: Vec<Option<ccx_solver::remesh::RemeshRequest>>,
}

impl BacklogHints {
    /// Offset all step-indexed requests by `offset` stored steps.
    pub fn shift_steps(&mut self, offset: usize) {
        if offset == 0 {
            return;
        }
        for card in &mut self.substructure {
            card.step += offset;
        }
        for card in &mut self.submodel_boundaries {
            card.step += offset;
        }
        for card in &mut self.submodel_temperatures {
            card.step += offset;
        }
        let mut refine = vec![None; offset];
        refine.append(&mut self.refine);
        self.refine = refine;
    }
}

fn params(upper: &str) -> HashMap<String, String> {
    let mut out = HashMap::new();
    for parameter in upper.split(',').skip(1) {
        let parameter = parameter.trim();
        if let Some((key, value)) = parameter.split_once('=') {
            out.insert(compact(key), value.trim().to_string());
        }
    }
    out
}

fn compact(value: &str) -> String {
    value
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect::<String>()
        .to_ascii_uppercase()
}

fn param(params: &HashMap<String, String>, name: &str) -> Option<String> {
    params.get(&compact(name)).cloned()
}

/// Case-preserving value lookup on the original (not upper-cased) line.
fn param_raw(line: &str, name: &str) -> Option<String> {
    for parameter in line.split(',').skip(1) {
        if let Some((key, value)) = parameter.split_once('=')
            && compact(key) == compact(name)
        {
            return Some(value.trim().trim_matches('"').to_string());
        }
    }
    None
}

fn int_param(params: &HashMap<String, String>, name: &str) -> Option<usize> {
    param(params, name).and_then(|value| value.trim().parse::<usize>().ok())
}

fn flag(upper: &str, name: &str) -> bool {
    upper
        .split(',')
        .skip(1)
        .take_while(|parameter| !parameter.contains('='))
        .any(|parameter| compact(parameter) == compact(name))
}

fn resolve(path: &str, deck_dir: &Path) -> PathBuf {
    let candidate = PathBuf::from(path);
    if candidate.is_absolute() || candidate.exists() {
        candidate
    } else {
        deck_dir.join(candidate)
    }
}

/// Scan the deck for the backlog cards.
pub fn scan(path: &Path, model: &Model) -> Result<BacklogHints> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read '{}'", path.display()))?;
    let deck_dir = path.parent().unwrap_or_else(|| Path::new("."));
    let mut hints = BacklogHints::default();
    let mut step: i32 = -1;
    let mut current_substructure: Option<SubstructureCard> = None;
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        let trimmed = line.trim();
        let Some(rest) = trimmed.strip_prefix('*') else {
            continue;
        };
        let upper = rest.to_ascii_uppercase();
        if upper.starts_with("STEP") {
            if let Some(card) = current_substructure.take() {
                hints.substructure.push(card);
            }
            step += 1;
            continue;
        }
        if upper.starts_with("MATRIX ASSEMBLE") || upper.starts_with("MATRIXASSEMBLE") {
            let p = params(&upper);
            let name = param(&p, "NAME").unwrap_or_default();
            let Some(file) = param_raw(trimmed, "STIFFNESSFILE") else {
                bail!("*MATRIX ASSEMBLE requires STIFFNESSFILE=");
            };
            let mass = param_raw(trimmed, "MASSFILE").map(|value| resolve(&value, deck_dir));
            hints.matrix_assemble.push(MatrixAssembleCard {
                name,
                stiffness_file: resolve(&file, deck_dir),
                mass_file: mass,
            });
        } else if upper.starts_with("SUBSTRUCTURE GENERATE")
            || upper.starts_with("SUBSTRUCTUREGENERATE")
        {
            if step < 0 {
                bail!("*SUBSTRUCTURE GENERATE outside *STEP");
            }
            if let Some(card) = current_substructure.take() {
                hints.substructure.push(card);
            }
            current_substructure = Some(SubstructureCard {
                step: step as usize,
                user_defined: true,
                ..SubstructureCard::default()
            });
        } else if upper.starts_with("RETAINED NODAL DOFS") || upper.starts_with("RETAINEDNODALDOFS")
        {
            let Some(card) = current_substructure.as_mut() else {
                bail!("*RETAINED NODAL DOFS outside *SUBSTRUCTURE GENERATE");
            };
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let fields: Vec<&str> = data.split(',').map(str::trim).collect();
                let Some(target) = fields.first().filter(|value| !value.is_empty()) else {
                    continue;
                };
                let first = fields
                    .get(1)
                    .and_then(|value| value.parse::<usize>().ok())
                    .unwrap_or(1)
                    .saturating_sub(1);
                let last = fields
                    .get(2)
                    .filter(|value| !value.is_empty())
                    .and_then(|value| value.parse::<usize>().ok())
                    .map(|value| value.saturating_sub(1))
                    .unwrap_or(first);
                let nodes: Vec<usize> = if let Ok(id) = target.parse::<i32>() {
                    model
                        .nodes
                        .iter()
                        .position(|node| node.id == id)
                        .into_iter()
                        .collect()
                } else {
                    model
                        .node_set(&target.to_ascii_uppercase())
                        .cloned()
                        .unwrap_or_default()
                };
                for node in nodes {
                    for dof in first..=last {
                        card.retained
                            .push(ccx_solver::substructure::RetainedDof { node, dof });
                    }
                }
            }
        } else if upper.starts_with("SUBSTRUCTURE MATRIX OUTPUT")
            || upper.starts_with("SUBSTRUCTUREMATRIXOUTPUT")
        {
            let Some(card) = current_substructure.as_mut() else {
                bail!("*SUBSTRUCTURE MATRIX OUTPUT outside *SUBSTRUCTURE GENERATE");
            };
            let p = params(&upper);
            card.has_output = true;
            let output = param(&p, "OUTPUT FILE")
                .or_else(|| param(&p, "OUTPUTFILE"))
                .unwrap_or_default();
            card.user_defined = !output.eq_ignore_ascii_case("MATRIX");
            card.file_name =
                param_raw(trimmed, "FILE NAME").or_else(|| param_raw(trimmed, "FILENAME"));
        } else if upper.starts_with("SUBMODEL") {
            let p = params(&upper);
            let input = param_raw(trimmed, "INPUT")
                .or_else(|| param_raw(trimmed, "FILE"))
                .unwrap_or_default();
            let mut card = SubmodelCard {
                input: resolve(&input, deck_dir),
                global_elset: param(&p, "GLOBAL ELSET").or_else(|| param(&p, "GLOBALELSET")),
                node_set: None,
            };
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let name = data.split(',').next().unwrap_or("").trim();
                if !name.is_empty() {
                    card.node_set = Some(name.to_ascii_uppercase());
                }
            }
            hints.submodels.push(card);
        } else if upper.starts_with("BOUNDARY") && has_submodel(&upper) {
            if step < 0 {
                continue;
            }
            let dataset = int_param(&params(&upper), "DATASET")
                .or_else(|| int_param(&params(&upper), "DATA SET"))
                .or_else(|| int_param(&params(&upper), "STEP"));
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let fields: Vec<&str> = data.split(',').map(str::trim).collect();
                let Some(target) = fields.first().filter(|value| !value.is_empty()) else {
                    continue;
                };
                let first = fields
                    .get(1)
                    .and_then(|value| value.parse::<usize>().ok())
                    .unwrap_or(1)
                    .saturating_sub(1);
                let last = fields
                    .get(2)
                    .filter(|value| !value.is_empty())
                    .and_then(|value| value.parse::<usize>().ok())
                    .map(|value| value.saturating_sub(1))
                    .unwrap_or(first);
                hints.submodel_boundaries.push(SubmodelBoundaryCard {
                    step: step as usize,
                    node_set: target.to_ascii_uppercase(),
                    first_dof: first,
                    last_dof: last,
                    dataset,
                });
            }
        } else if upper.starts_with("TEMPERATURE") && has_submodel(&upper) {
            if step < 0 {
                continue;
            }
            let params = params(&upper);
            let dataset = int_param(&params, "DATASET")
                .or_else(|| int_param(&params, "DATA SET"))
                .or_else(|| int_param(&params, "STEP"));
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let target = data.split(',').next().unwrap_or("").trim();
                if target.is_empty() {
                    continue;
                }
                hints.submodel_temperatures.push(SubmodelTemperatureCard {
                    step: step as usize,
                    node_set: target.to_ascii_uppercase(),
                    dataset,
                });
            }
        } else if upper.starts_with("REFINE MESH") || upper.starts_with("REFINEMESH") {
            if step < 0 {
                continue;
            }
            let p = params(&upper);
            let limit = param(&p, "LIMIT").and_then(|value| value.parse::<f64>().ok());
            let elset = param(&p, "ELSET");
            let smoothing_only = flag(&upper, "SMOOTHING ONLY") || upper.contains("SMOOTHINGONLY");
            let index = step as usize;
            if hints.refine.len() <= index {
                hints.refine.resize(index + 1, None);
            }
            hints.refine[index] = Some(ccx_solver::remesh::RemeshRequest {
                limit,
                elset,
                smoothing_only,
            });
        }
    }
    if let Some(card) = current_substructure.take() {
        hints.substructure.push(card);
    }
    Ok(hints)
}

fn has_submodel(upper: &str) -> bool {
    upper
        .split(',')
        .skip(1)
        .any(|parameter| compact(parameter) == "SUBMODEL")
}

/// Inject every `*MATRIX ASSEMBLE` superelement.
pub fn apply_matrix_assemble(model: &mut Model, cards: &[MatrixAssembleCard]) -> Result<()> {
    for card in cards {
        ccx_solver::substructure::inject_superelement(
            model,
            &card.name,
            &card.stiffness_file,
            card.mass_file.as_deref(),
        )
        .with_context(|| {
            format!(
                "*MATRIX ASSEMBLE '{}' from '{}'",
                card.name,
                card.stiffness_file.display()
            )
        })?;
    }
    Ok(())
}

/// Generate every substructure and write its `.mtx` file.
///
/// The generation step is marked `*NO ANALYSIS`: it produces no
/// [`ccx_model::StepResult`], exactly like the reference `.dat` files that
/// contain only the matrix.
pub fn generate_substructures(
    model: &mut Model,
    cards: &[SubstructureCard],
    base: &Path,
    opts: &ccx_solver::SolveOptions,
) -> Result<Vec<PathBuf>> {
    let mut written = Vec::new();
    for card in cards {
        let reduced = ccx_solver::substructure::generate(model, card.step, &card.retained, opts)
            .with_context(|| format!("substructure generation of step {}", card.step + 1))?;
        let text = if card.user_defined {
            ccx_solver::substructure::format_user_defined(&reduced, model)
        } else {
            ccx_solver::substructure::format_matrix_assemble(&reduced, model)
        };
        if card.has_output {
            let path = match &card.file_name {
                Some(name) => {
                    let name = name.trim_matches('"');
                    base.with_file_name(name).with_extension("mtx")
                }
                None => base.with_extension("mtx"),
            };
            std::fs::write(&path, text)
                .with_context(|| format!("failed to write '{}'", path.display()))?;
            written.push(path);
        }
        if let Some(step) = model.steps.get_mut(card.step) {
            step.no_analysis = true;
        }
    }
    Ok(written)
}

/// Apply every `*SUBMODEL` boundary/temperature request.
pub fn apply_submodel(model: &mut Model, hints: &BacklogHints) -> Result<()> {
    if hints.submodel_boundaries.is_empty() && hints.submodel_temperatures.is_empty() {
        return Ok(());
    }
    if hints.submodels.is_empty() {
        bail!("*BOUNDARY/SUBMODEL without a *SUBMODEL definition");
    }
    // Read each global mesh and field once.
    let mut meshes: HashMap<PathBuf, ccx_model::Model> = HashMap::new();
    let mut fields: HashMap<(PathBuf, usize), ccx_submodel::FrdField> = HashMap::new();
    let mut tolerance: Option<f64> = None;

    for request in &hints.submodel_boundaries {
        let Some(definition) = definition_for(hints, model, &request.node_set) else {
            bail!(
                "*BOUNDARY, SUBMODEL set '{}' has no matching *SUBMODEL definition",
                request.node_set
            );
        };
        let mesh = global_mesh(&definition.input, &mut meshes)?;
        let step = request.dataset.unwrap_or(1);
        let field = field_for(&definition.input, step, &mut fields)?;
        let nodes = resolve_target_nodes(model, &request.node_set)?;
        let tolerance = *tolerance.get_or_insert_with(|| characteristic_tolerance(mesh));
        let heat_step = model
            .steps
            .get(request.step)
            .is_some_and(|step| step.procedure == ccx_model::Procedure::HeatTransfer);
        if heat_step && request.first_dof == 0 && request.last_dof == 0 {
            // `temploadfem.f`: a submodel boundary with `ndirboun=0` is a
            // temperature condition in a heat-transfer step.
            ccx_solver::submodel::apply_temperature_submodel(
                model,
                request.step,
                &nodes,
                field,
                mesh,
                definition.global_elset.as_deref(),
                tolerance,
            )
            .with_context(|| {
                format!(
                    "submodel temperatures of step {} ({})",
                    request.step + 1,
                    definition.input.display()
                )
            })?;
        } else {
            ccx_solver::submodel::apply_displacement_submodel(
                model,
                request.step,
                &nodes,
                field,
                mesh,
                definition.global_elset.as_deref(),
                request.first_dof,
                request.last_dof,
                tolerance,
            )
            .with_context(|| {
                format!(
                    "submodel displacements of step {} ({})",
                    request.step + 1,
                    definition.input.display()
                )
            })?;
        }
    }

    for request in &hints.submodel_temperatures {
        let Some(definition) = definition_for(hints, model, &request.node_set) else {
            bail!(
                "*TEMPERATURE, SUBMODEL set '{}' has no matching *SUBMODEL definition",
                request.node_set
            );
        };
        let mesh = global_mesh(&definition.input, &mut meshes)?;
        let step = request.dataset.unwrap_or(1);
        let field = field_for(&definition.input, step, &mut fields)?;
        let nodes = resolve_target_nodes(model, &request.node_set)?;
        let tolerance = *tolerance.get_or_insert_with(|| characteristic_tolerance(mesh));
        ccx_solver::submodel::apply_temperature_submodel(
            model,
            request.step,
            &nodes,
            field,
            mesh,
            definition.global_elset.as_deref(),
            tolerance,
        )
        .with_context(|| {
            format!(
                "submodel temperatures of step {} ({})",
                request.step + 1,
                definition.input.display()
            )
        })?;
    }
    Ok(())
}

fn definition_for<'a>(
    hints: &'a BacklogHints,
    model: &Model,
    target: &str,
) -> Option<&'a SubmodelCard> {
    if let Some(card) = hints.submodels.iter().find(|card| {
        card.node_set
            .as_deref()
            .is_some_and(|name| name.eq_ignore_ascii_case(target))
    }) {
        return Some(card);
    }
    // A data line may name a single node instead of a set; pick the
    // *SUBMODEL definition whose boundary set contains it.
    if let Ok(id) = target.parse::<i32>()
        && let Some(index) = model.nodes.iter().position(|node| node.id == id)
    {
        for card in &hints.submodels {
            if let Some(name) = &card.node_set
                && let Some(set) = model.node_set(name)
                && set.contains(&index)
            {
                return Some(card);
            }
        }
    }
    (hints.submodels.len() == 1).then(|| &hints.submodels[0])
}

fn resolve_target_nodes(model: &Model, target: &str) -> Result<Vec<usize>> {
    if let Ok(id) = target.parse::<i32>() {
        if let Some(index) = model.nodes.iter().position(|node| node.id == id) {
            return Ok(vec![index]);
        }
        bail!("submodel target node {id} is not defined in the submodel mesh");
    }
    model
        .node_set(target)
        .cloned()
        .with_context(|| format!("submodel target set '{target}' is not defined"))
}

fn global_mesh<'a>(
    path: &Path,
    cache: &'a mut HashMap<PathBuf, ccx_model::Model>,
) -> Result<&'a ccx_model::Model> {
    if !cache.contains_key(path) {
        let model = ccx_solver::submodel::read_frd_mesh(path)
            .with_context(|| format!("failed to read global mesh '{}'", path.display()))?;
        cache.insert(path.to_path_buf(), model);
    }
    Ok(&cache[path])
}

fn field_for<'a>(
    path: &Path,
    step: usize,
    cache: &'a mut HashMap<(PathBuf, usize), ccx_submodel::FrdField>,
) -> Result<&'a ccx_submodel::FrdField> {
    let key = (path.to_path_buf(), step);
    if !cache.contains_key(&key) {
        let field = ccx_solver::submodel::read_field(path, step)
            .with_context(|| format!("failed to read global results '{}'", path.display()))?;
        cache.insert(key.clone(), field);
    }
    Ok(&cache[&key])
}

fn characteristic_tolerance(mesh: &ccx_model::Model) -> f64 {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for node in &mesh.nodes {
        for k in 0..3 {
            min[k] = min[k].min(node.x[k]);
            max[k] = max[k].max(node.x[k]);
        }
    }
    let size = (0..3)
        .map(|k| (max[k] - min[k]).abs())
        .fold(1.0_f64, f64::max);
    // Surface nodes sit exactly on element boundaries.  The isoparametric
    // inversion of a curved quadratic face can place such a point a few
    // percent of the element size outside the natural domain; a 5 % geometric
    // tolerance accepts that controlled extrapolation (the same semantics as
    // `ccx-submodel`'s tolerance, documented as a deviation from CalculiX's
    // nearest-element projection).
    5.0e-2 * size
}
