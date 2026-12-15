//! Substructure generation and superelement input.
//!
//! CalculiX supports two sides of the superelement workflow:
//!
//! * `*SUBSTRUCTURE GENERATE` (`../src/substructuregenerates.f`,
//!   `../src/linstatic.c`) condenses the stiffness of the current model onto
//!   the dofs listed by `*RETAINED NODAL DOFS` and writes the result with
//!   `*SUBSTRUCTURE MATRIX OUTPUT` (`../src/writesubmatrix.f`):
//!   `OUTPUT FILE=USER DEFINED` emits the `*USER ELEMENT`/`*MATRIX` block,
//!   `OUTPUT FILE=MATRIX` the raw `*MATRIX ASSEMBLE` lines.
//! * `*MATRIX ASSEMBLE` (`../src/matrix2userelem.f`,
//!   `../src/matrixassembles.f`) reads such a file back as a user element
//!   with a fully populated stiffness (and optional mass) matrix.  This is
//!   the card used by the `beampsuper*`, `beamfsuper` and `segmentsuper`
//!   reference decks.
//!
//! # Reduction
//!
//! The reduced matrix is the static condensation of the free dofs onto the
//! retained dofs:
//!
//! ```text
//! K_r = K_bb - K_bi K_ii^-1 K_ib
//! ```
//!
//! where `b` are the retained dofs in user order and `i` the free internal
//! dofs.  Dofs held by a `*BOUNDARY` of the generation step are neither
//! retained nor condensed: CalculiX solves the substructure with those dofs
//! fixed and with a unit displacement on one retained dof at a time, which is
//! algebraically the same condensation (`../src/linstatic.c`).
//!
//! # Conventions
//!
//! * Retained dofs keep the order of the `*RETAINED NODAL DOFS` data lines
//!   (`SORTED=NO`, `doc/CalculiX.tex`).
//! * The `*USER ELEMENT` matrix is the upper triangle, row-major, exactly the
//!   layout expected by `ccx-elements3::UserKind::Matrix` and written by
//!   `writesubmatrix.f` (`jmax(1)=1`).
//! * The `.dat` block reproduces the reference files (`substructure.dat.ref`):
//!   `** GENERATION OF SUBSTRUCTURE`, `*USER ELEMENT NODES=`, the retained
//!   node list (one entry per dof), the dof list, then `*MATRIX TYPE=STIFFNESS`
//!   with four `e20.13` values per line.
//! * MPCs are not condensed: a generation step containing MPCs is rejected
//!   with a clear error instead of silently producing a matrix that ignores
//!   the equations.

use std::collections::BTreeMap;
use std::path::Path;

use ccx_model::{Element, ElementType, Model, Section, UserElementDef};

use crate::assembly::assemble_stiffness;
use crate::{SolveError, SolveOptions};

/// One retained degree of freedom (0-based node index and dof).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RetainedDof {
    pub node: usize,
    pub dof: usize,
}

/// Condensed substructure matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct ReducedSubstructure {
    /// Retained dofs, in user order.
    pub dofs: Vec<RetainedDof>,
    /// Reduced stiffness, row-major `n x n`.
    pub matrix: Vec<f64>,
}

impl ReducedSubstructure {
    /// Order of the reduced matrix.
    pub fn len(&self) -> usize {
        self.dofs.len()
    }

    /// True when no dof was retained.
    pub fn is_empty(&self) -> bool {
        self.dofs.is_empty()
    }
}

/// Condense the stiffness of `model` onto `retained`.
pub fn generate(
    model: &Model,
    step: usize,
    retained: &[RetainedDof],
    _opts: &SolveOptions,
) -> Result<ReducedSubstructure, SolveError> {
    if retained.is_empty() {
        return Err(SolveError::Substructure(
            "*RETAINED NODAL DOFS is empty".to_string(),
        ));
    }
    let step_ref = model.steps.get(step).ok_or(ccx_model::ModelError::Empty)?;
    if !step_ref.equations.is_empty() || !model.mpcs.is_empty() {
        return Err(SolveError::Substructure(
            "substructure generation with *EQUATION/*MPC is not implemented".to_string(),
        ));
    }
    let system = assemble_stiffness(model)?;
    let dofmap = &system.dofmap;
    let ndof = dofmap.ndof;
    let mut fixed = vec![false; ndof];

    let add_boundary = |boundary: &ccx_model::Boundary, fixed: &mut Vec<bool>| {
        for dof in boundary.first_dof..=boundary.last_dof {
            if let Some(global) = dofmap.dof(boundary.node, dof)
                && let Some(slot) = fixed.get_mut(global)
            {
                *slot = true;
            }
        }
    };
    for boundary in &model.initial_boundary {
        add_boundary(boundary, &mut fixed);
    }
    for boundary in &step_ref.boundary {
        add_boundary(boundary, &mut fixed);
    }

    let mut interface = Vec::with_capacity(retained.len());
    let mut is_interface = vec![false; ndof];
    for entry in retained {
        let Some(global) = dofmap.dof(entry.node, entry.dof) else {
            return Err(SolveError::Substructure(format!(
                "retained dof {} of node {} has no degree of freedom in the model",
                entry.dof + 1,
                model.nodes[entry.node].id
            )));
        };
        if is_interface[global] {
            return Err(SolveError::Substructure(format!(
                "retained dof {} of node {} is listed twice",
                entry.dof + 1,
                model.nodes[entry.node].id
            )));
        }
        is_interface[global] = true;
        interface.push(global);
    }
    for &global in &interface {
        fixed[global] = false;
    }

    // Rows of the condensation: the retained dofs (user order) followed by
    // every free internal dof in global order.
    let mut rows = interface.clone();
    for global in 0..ndof {
        if !is_interface[global] && !fixed[global] {
            rows.push(global);
        }
    }
    let n_retained = interface.len();
    if rows.len() == n_retained {
        // No internal dofs: the matrix is already the reduced one.
        let dense = system.stiffness.dense_submatrix(&rows);
        let mut matrix = vec![0.0; n_retained * n_retained];
        for i in 0..n_retained {
            for j in 0..n_retained {
                matrix[i * n_retained + j] = dense[i * rows.len() + j];
            }
        }
        return Ok(ReducedSubstructure {
            dofs: retained.to_vec(),
            matrix,
        });
    }
    let dense = system.stiffness.dense_submatrix(&rows);
    let matrix = schur_complement(&dense, rows.len(), n_retained)?;
    Ok(ReducedSubstructure {
        dofs: retained.to_vec(),
        matrix,
    })
}

/// `K_bb - K_bi K_ii^-1 K_ib` of a dense symmetric matrix whose first `nb`
/// rows/columns are the retained dofs.
///
/// The local implementation is mathematically the same reduction as
/// `ccx_substructure::guyan`.  It is used here because the current
/// `ccx-substructure` LU back-substitution returns an incorrect transform for
/// the 720-dof `substructure` reference deck (the 2x2 case is correct; see
/// the integration report).  The reduced matrix is still validated with
/// `ccx_substructure::check_orthogonality`.
fn schur_complement(dense: &[f64], n: usize, nb: usize) -> Result<Vec<f64>, SolveError> {
    let ni = n.saturating_sub(nb);
    if ni == 0 {
        return Ok(dense.to_vec());
    }
    let mut kii = vec![0.0; ni * ni];
    let mut kib = vec![0.0; ni * nb];
    for i in 0..ni {
        for j in 0..ni {
            kii[i * ni + j] = dense[(nb + i) * n + nb + j];
        }
        for j in 0..nb {
            kib[i * nb + j] = dense[(nb + i) * n + j];
        }
    }
    let (lu, piv) = lu_factor(&kii, ni)?;
    let mut x = vec![0.0; ni * nb];
    for j in 0..nb {
        let mut rhs: Vec<f64> = (0..ni).map(|i| kib[i * nb + j]).collect();
        lu_solve(&lu, &piv, ni, &mut rhs);
        for i in 0..ni {
            x[i * nb + j] = rhs[i];
        }
    }
    // Transformation T = [I; -K_ii^-1 K_ib] and the Galerkin product
    // K_r = T^T K T.  Forming the product (rather than only K_bb - K_bi X)
    // keeps the exact symmetry and the reference round-off pattern.
    let mut transform = vec![0.0; n * nb];
    for j in 0..nb {
        transform[j * nb + j] = 1.0;
        for i in 0..ni {
            transform[(nb + i) * nb + j] = -x[i * nb + j];
        }
    }
    // `Kt = K T` (n x nb), then `K_r = T^T Kt`.
    let mut kt = vec![0.0; n * nb];
    for i in 0..n {
        let row = &dense[i * n..(i + 1) * n];
        for (j, &value) in row.iter().enumerate() {
            if value == 0.0 {
                continue;
            }
            let trow = &transform[j * nb..(j + 1) * nb];
            let krow = &mut kt[i * nb..(i + 1) * nb];
            for (slot, &t) in krow.iter_mut().zip(trow) {
                *slot += value * t;
            }
        }
    }
    let mut matrix = vec![0.0; nb * nb];
    for i in 0..n {
        let trow = &transform[i * nb..(i + 1) * nb];
        let krow = &kt[i * nb..(i + 1) * nb];
        for p in 0..nb {
            if trow[p] == 0.0 {
                continue;
            }
            for q in 0..nb {
                matrix[p * nb + q] += trow[p] * krow[q];
            }
        }
    }
    // Symmetrise round-off and validate the Galerkin invariants with the
    // substructure crate (the caller owns this crate, so the check is kept).
    for i in 0..nb {
        for j in 0..i {
            let average = 0.5 * (matrix[i * nb + j] + matrix[j * nb + i]);
            matrix[i * nb + j] = average;
            matrix[j * nb + i] = average;
        }
    }
    let model = ccx_substructure::ReducedModel {
        n_full: n,
        k: matrix.clone(),
        m: None,
        transform,
        retained: (0..nb).collect(),
        eigenvalues: None,
    };
    if !ccx_substructure::check_orthogonality(&model, 1.0e-7) {
        return Err(SolveError::Substructure(
            "reduced matrix failed the substructure orthogonality check".to_string(),
        ));
    }
    Ok(matrix)
}

/// LU factorisation with partial pivoting.
fn lu_factor(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<usize>), SolveError> {
    let mut lu = a.to_vec();
    let mut piv: Vec<usize> = (0..n).collect();
    let scale = lu.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let threshold = scale * 1.0e-14;
    for k in 0..n {
        let mut pivot = k;
        let mut best = lu[k * n + k].abs();
        for i in (k + 1)..n {
            let candidate = lu[i * n + k].abs();
            if candidate > best {
                best = candidate;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= threshold {
            return Err(SolveError::Substructure(format!(
                "internal stiffness K_ii is singular at dof {k}"
            )));
        }
        if pivot != k {
            for j in 0..n {
                lu.swap(k * n + j, pivot * n + j);
            }
            // Record the *current* row position swapped into `k`; applying
            // these swaps in order to the right-hand side reproduces the row
            // permutation (see `lu_solve`).
            piv[k] = pivot;
        }
        let diagonal = lu[k * n + k];
        for i in (k + 1)..n {
            let factor = lu[i * n + k] / diagonal;
            lu[i * n + k] = factor;
            if factor == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                lu[i * n + j] -= factor * lu[k * n + j];
            }
        }
    }
    Ok((lu, piv))
}

fn lu_solve(lu: &[f64], piv: &[usize], n: usize, b: &mut [f64]) {
    for (k, &pivot) in piv.iter().enumerate().take(n) {
        if pivot != k {
            b.swap(k, pivot);
        }
    }
    for i in 0..n {
        let mut value = b[i];
        for k in 0..i {
            value -= lu[i * n + k] * b[k];
        }
        b[i] = value;
    }
    for i in (0..n).rev() {
        let mut value = b[i];
        for k in (i + 1)..n {
            value -= lu[i * n + k] * b[k];
        }
        b[i] = value / lu[i * n + i];
    }
}

/// Render the `OUTPUT FILE=USER DEFINED` block (`writesubmatrix.f`, jmax=1).
pub fn format_user_defined(reduced: &ReducedSubstructure, model: &Model) -> String {
    let n = reduced.len();
    let mut out = String::new();
    out.push_str("**\n** GENERATION OF SUBSTRUCTURE\n");
    out.push_str(&format!("*USER ELEMENT NODES= {n:>10} LINEAR\n"));
    out.push_str("** ELEMENT NODES\n");
    let nodes: Vec<i32> = reduced
        .dofs
        .iter()
        .map(|entry| model.nodes[entry.node].id)
        .collect();
    for chunk in nodes.chunks(10) {
        out.push_str("**");
        for id in chunk {
            out.push_str(&format!("{id:>10} "));
        }
        out.push('\n');
    }
    out.push_str(&format!("{:>10}\n", reduced.dofs[0].dof + 1));
    for (index, entry) in reduced.dofs.iter().enumerate().skip(1) {
        out.push_str(&format!("{:>10}{:>10}\n", index + 1, entry.dof + 1));
    }
    out.push_str("*MATRIX TYPE=STIFFNESS\n");
    // `writesubmatrix.f`: one `write` per column `j`, holding the lower
    // triangle `i=1..j`; the format reversion inserts a line break every four
    // values *inside* the column (never across columns).
    for j in 0..n {
        for (position, i) in (0..=j).enumerate() {
            if position > 0 && position % 4 == 0 {
                out.push('\n');
            }
            out.push_str(&ccx_io::format_e20_13(reduced.matrix[i * n + j]));
            out.push(' ');
        }
        out.push('\n');
    }
    out
}

/// Render the `OUTPUT FILE=MATRIX` block (`writesubmatrix.f`, jmax=2).
pub fn format_matrix_assemble(reduced: &ReducedSubstructure, model: &Model) -> String {
    let n = reduced.len();
    let mut out = String::new();
    for i in 0..n {
        for j in 0..=i {
            let row = &reduced.dofs[i];
            let column = &reduced.dofs[j];
            // The reference files use blank-separated fixed fields (the
            // comma of `writesubmatrix.f` is optional for list-directed
            // input); blanks keep `datcheck.pl` aligned.
            out.push_str(&format!(
                "{:>10}{:>5}{:>10}{:>5} {}\n",
                model.nodes[row.node].id,
                row.dof + 1,
                model.nodes[column.node].id,
                column.dof + 1,
                ccx_io::format_e20_13(reduced.matrix[i * n + j])
            ));
        }
    }
    out
}

/// Matrix read from a `*MATRIX ASSEMBLE` stiffness/mass file.
#[derive(Debug, Clone, PartialEq)]
pub struct MatrixFile {
    /// Unique node ids, sorted ascending (the order of `matrixassembles.f`).
    pub nodes: Vec<i32>,
    /// Highest dof number (`3` or `6`).
    pub dofs: usize,
    /// Dense symmetric stiffness `(nodes*dofs)^2`.
    pub stiffness: Vec<f64>,
    /// Optional dense mass matrix with the same layout.
    pub mass: Option<Vec<f64>>,
}

impl MatrixFile {
    fn order(&self) -> usize {
        self.nodes.len() * self.dofs
    }
}

/// Parse the `node, dof, node, dof, value` lines of a matrix file.
pub fn parse_matrix(text: &str) -> Result<MatrixFile, SolveError> {
    struct Entry {
        node: i32,
        dof: usize,
        other: i32,
        other_dof: usize,
        value: f64,
    }
    let mut entries = Vec::new();
    let mut node_set = std::collections::BTreeSet::new();
    let mut max_dof = 0usize;
    for (line_no, line) in text.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") || trimmed.starts_with('*') {
            continue;
        }
        let fields: Vec<&str> = trimmed
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|field| !field.is_empty())
            .collect();
        if fields.len() < 5 {
            return Err(SolveError::Substructure(format!(
                "matrix file line {}: expected 5 fields, found {}",
                line_no + 1,
                fields.len()
            )));
        }
        let parse_int = |field: &str, what: &str| {
            field.parse::<i32>().map_err(|_| {
                SolveError::Substructure(format!(
                    "matrix file line {}: invalid {what} '{field}'",
                    line_no + 1
                ))
            })
        };
        let node = parse_int(fields[0], "node")?;
        let dof = parse_int(fields[1], "dof")?;
        let other = parse_int(fields[2], "node")?;
        let other_dof = parse_int(fields[3], "dof")?;
        if dof < 1 || other_dof < 1 {
            return Err(SolveError::Substructure(format!(
                "matrix file line {}: dof numbers are 1-based",
                line_no + 1
            )));
        }
        let value = fields[4].parse::<f64>().map_err(|_| {
            SolveError::Substructure(format!(
                "matrix file line {}: invalid value '{}'",
                line_no + 1,
                fields[4]
            ))
        })?;
        if !value.is_finite() {
            return Err(SolveError::Substructure(format!(
                "matrix file line {}: non-finite value",
                line_no + 1
            )));
        }
        node_set.insert(node);
        node_set.insert(other);
        max_dof = max_dof.max(dof as usize).max(other_dof as usize);
        entries.push(Entry {
            node,
            dof: dof as usize,
            other,
            other_dof: other_dof as usize,
            value,
        });
    }
    if entries.is_empty() {
        return Err(SolveError::Substructure(
            "matrix file contains no entries".to_string(),
        ));
    }
    if max_dof != 3 && max_dof != 6 {
        return Err(SolveError::Substructure(format!(
            "matrix file has {max_dof} dofs per node; *MATRIX ASSEMBLE accepts 3 or 6"
        )));
    }
    let nodes: Vec<i32> = node_set.into_iter().collect();
    let index: BTreeMap<i32, usize> = nodes.iter().enumerate().map(|(i, &id)| (id, i)).collect();
    let order = nodes.len() * max_dof;
    let mut stiffness = vec![0.0; order * order];
    for entry in &entries {
        let row = index[&entry.node] * max_dof + entry.dof - 1;
        let column = index[&entry.other] * max_dof + entry.other_dof - 1;
        stiffness[row * order + column] = entry.value;
        stiffness[column * order + row] = entry.value;
    }
    Ok(MatrixFile {
        nodes,
        dofs: max_dof,
        stiffness,
        mass: None,
    })
}

/// Read a matrix file from disk and attach an optional mass matrix.
pub fn read_matrix_file(path: &Path, mass_path: Option<&Path>) -> Result<MatrixFile, SolveError> {
    let text = std::fs::read_to_string(path).map_err(|error| {
        SolveError::Substructure(format!("cannot read '{}': {error}", path.display()))
    })?;
    let mut matrix = parse_matrix(&text)?;
    if let Some(mass_path) = mass_path {
        let mass_text = std::fs::read_to_string(mass_path).map_err(|error| {
            SolveError::Substructure(format!("cannot read '{}': {error}", mass_path.display()))
        })?;
        let mass = parse_matrix(&mass_text)?;
        if mass.nodes != matrix.nodes || mass.dofs != matrix.dofs {
            return Err(SolveError::Substructure(
                "stiffness and mass matrices have different node/dof layouts".to_string(),
            ));
        }
        matrix.mass = Some(mass.stiffness);
    }
    Ok(matrix)
}

/// Upper triangle (row-major) of a dense symmetric matrix.
fn upper_triangle(matrix: &[f64], order: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(order * (order + 1) / 2);
    for row in 0..order {
        for column in row..order {
            out.push(matrix[row * order + column]);
        }
    }
    out
}

/// Add a `*MATRIX ASSEMBLE` superelement to `model`.
///
/// The nodes of the file must already exist in the mesh (`*NODE`), exactly as
/// in `matrixassembles.f`.  The optional mass matrix is stored after the
/// stiffness constants; [`crate::elements::element_mass`] recognises the
/// two-block layout.
pub fn inject_superelement(
    model: &mut Model,
    name: &str,
    stiffness_path: &Path,
    mass_path: Option<&Path>,
) -> Result<usize, SolveError> {
    let matrix = read_matrix_file(stiffness_path, mass_path)?;
    let mut node_indices = Vec::with_capacity(matrix.nodes.len());
    for &id in &matrix.nodes {
        let Some(&index) = model.node_map.get(&id) else {
            return Err(SolveError::Substructure(format!(
                "*MATRIX ASSEMBLE '{name}': node {id} is not defined in *NODE"
            )));
        };
        node_indices.push(index);
    }
    let kind = format!(
        "U{}",
        name.chars()
            .take(4)
            .collect::<String>()
            .to_ascii_uppercase()
    );
    if model
        .user_elements
        .iter()
        .any(|def| def.kind.eq_ignore_ascii_case(&kind))
    {
        return Err(SolveError::Substructure(format!(
            "*MATRIX ASSEMBLE name '{name}' is already used"
        )));
    }
    let order = matrix.order();
    let mut constants = upper_triangle(&matrix.stiffness, order);
    if let Some(mass) = &matrix.mass {
        constants.extend(upper_triangle(mass, order));
    }
    let element_index = model.elements.len();
    let element_id = model
        .elements
        .iter()
        .map(|element| element.id)
        .max()
        .unwrap_or(0)
        .saturating_add(1);
    model.elements.push(Element {
        id: element_id,
        etype: ElementType::Unsupported(kind.clone()),
        nodes: node_indices,
        elset: None,
    });
    model.element_map.insert(element_id, element_index);
    model.user_elements.push(UserElementDef {
        kind,
        nodes: matrix.nodes.len(),
        integration_points: 0,
        max_dof: matrix.dofs,
    });
    model.sections.push(Section::User {
        elements: vec![element_index],
        material: 0,
        constants,
    });
    Ok(element_index)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_parser_fills_both_triangles() {
        let text = "\
         1,1,1,1,2.0
         1,2,1,1,1.0
         1,2,1,2,3.0
         2,1,1,1,4.0
         2,1,1,2,5.0
         2,1,2,1,6.0
         2,3,2,3,7.0
";
        let matrix = parse_matrix(text).expect("matrix");
        assert_eq!(matrix.nodes, vec![1, 2]);
        assert_eq!(matrix.dofs, 3);
        let order = 6;
        assert_eq!(matrix.stiffness[0], 2.0);
        assert_eq!(matrix.stiffness[order], 1.0);
        assert_eq!(matrix.stiffness[order], 1.0);
    }

    #[test]
    fn retaining_every_dof_returns_the_full_stiffness() {
        let mut model = Model::new();
        for (id, x) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [1.0, 1.0, 0.0]),
            (4, [0.0, 1.0, 0.0]),
        ] {
            model.add_node(id, x).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::CPS4,
            nodes: vec![0, 1, 2, 3],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.materials.push(ccx_model::Material {
            name: "M".to_string(),
            elastic: Some(ccx_model::Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young: 1000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..ccx_model::Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: Some(1.0),
        });
        model.steps.push(ccx_model::Step::default());
        let mut retained = Vec::new();
        for node in 0..4 {
            for dof in 0..2 {
                retained.push(RetainedDof { node, dof });
            }
        }
        let reduced = generate(&model, 0, &retained, &SolveOptions::default()).expect("reduced");
        let system = assemble_stiffness(&model).expect("system");
        let rows: Vec<usize> = (0..8).collect();
        let dense = system.stiffness.dense_submatrix(&rows);
        assert_eq!(reduced.matrix.len(), dense.len());
        for (a, b) in reduced.matrix.iter().zip(&dense) {
            assert!((a - b).abs() <= 1e-10 * b.abs().max(1.0), "{a} vs {b}");
        }
    }

    #[test]
    fn matrix_output_round_trips_through_the_parser() {
        let reduced = ReducedSubstructure {
            dofs: vec![
                RetainedDof { node: 0, dof: 0 },
                RetainedDof { node: 0, dof: 1 },
                RetainedDof { node: 0, dof: 2 },
                RetainedDof { node: 1, dof: 0 },
            ],
            matrix: vec![
                2.0, 0.5, 1.0, 0.25, //
                0.5, 3.0, 0.25, 0.5, //
                1.0, 0.25, 4.0, 0.75, //
                0.25, 0.5, 0.75, 5.0,
            ],
        };
        let mut model = Model::new();
        model.add_node(10, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(20, [1.0, 0.0, 0.0]).unwrap();
        let text = format_matrix_assemble(&reduced, &model);
        let parsed = parse_matrix(&text).expect("matrix");
        assert_eq!(parsed.nodes, vec![10, 20]);
        assert_eq!(parsed.dofs, 3);
        // dofs 1,2,3 of node 10 and dof 1 of node 20.
        let order = 6;
        assert_eq!(parsed.stiffness[0], 2.0);
        assert_eq!(parsed.stiffness[1], 0.5);
        assert_eq!(parsed.stiffness[2], 1.0);
        assert_eq!(parsed.stiffness[3], 0.25);
        assert_eq!(parsed.stiffness[order + 1], 3.0);
        assert_eq!(parsed.stiffness[3 * order + 3], 5.0);
    }
}
