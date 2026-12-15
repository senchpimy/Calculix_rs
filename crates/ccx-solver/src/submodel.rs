//! Submodel boundary interpolation (`*SUBMODEL`, `*BOUNDARY, SUBMODEL`,
//! `*TEMPERATURE, SUBMODEL`).
//!
//! CalculiX reads a global FRD result file, locates every submodel boundary
//! node in the global mesh and prescribes the interpolated displacement
//! (`../src/submodels.f`, `../src/interpolsubmodel.f`, `../src/tempload.f`)
//! or temperature (`../src/temploadfem.f`) component.
//!
//! `ccx-submodel` implements the interpolation on an existing
//! [`ccx_model::Model`]; this module supplies the two pieces the crate cannot
//! know about:
//!
//! 1. the **global mesh**, which is only present in the FRD file of a
//!    submodel deck (the submodel deck itself contains the fine mesh), and
//! 2. the application of the interpolated values to the step boundary and
//!    temperature lists of the submodel.
//!
//! # FRD mesh reader
//!
//! Only the pieces needed for element location are parsed: the `2C` node
//! block and the `3C` element block.  The element type codes are the ones of
//! `../src/frd.c`/`readfrd.c`:
//!
//! | code | element | code | element |
//! |-----:|---------|-----:|---------|
//! | 1 | C3D8 | 6 | C3D10 |
//! | 2 | C3D6 | 7 | CPS3 |
//! | 3 | C3D4 | 8 | CPS4 |
//! | 4 | C3D20 | 9 | CPS6 |
//! | 5 | C3D15 | 10 | CPS8 |
//!
//! Beam, shell and user elements have no continuum interpolation in
//! `ccx-submodel`; they are skipped.  Binary FRD files are rejected by
//! `ccx-submodel`'s field reader and by this reader.
//!
//! # Conventions
//!
//! * The global node ids of the FRD file are matched against
//!   [`ccx_model::Model::nodes`] of the global mesh (as required by
//!   `ccx_submodel::interpolate_*`).
//! * A submodel node outside every global element is reported as `None`; the
//!   caller decides whether that is fatal.  CalculiX projects onto the
//!   nearest parent element (`../src/basis.f`), which this port deliberately
//!   does not reproduce (see `ccx-submodel`).
//! * `GLOBAL ELSET=` restricts the location search to the elements of that
//!   set, exactly like the `GLOBAL ELSET=` parameter of `submodels.f`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use ccx_model::{Element, ElementType, Model, Node};
use ccx_submodel::{FrdField, SubmodelError, interpolate_displacements, interpolate_temperatures};

/// Interpolated fields of every requested submodel point.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SubmodelValues {
    /// Displacement per point; `None` when the point is outside the global
    /// mesh or the step has no `DISP` dataset.
    pub displacements: Vec<Option<[f64; 3]>>,
    /// Temperature per point; `None` when the point is outside the global
    /// mesh or the step has no `NDTEMP` dataset.
    pub temperatures: Vec<Option<f64>>,
}

/// Read the global mesh (nodes and continuum elements) of an ASCII FRD file.
pub fn read_frd_mesh(path: &Path) -> Result<Model, SubmodelError> {
    let text = std::fs::read_to_string(path).map_err(|source| SubmodelError::Io {
        path: PathBuf::from(path),
        source,
    })?;
    frd_mesh_from_text(&text)
}

/// Parse the `2C`/`3C` blocks of an FRD file.
pub fn frd_mesh_from_text(text: &str) -> Result<Model, SubmodelError> {
    let mut model = Model::new();
    let mut block = Block::Idle;
    let mut pending_element: Option<(i32, ElementType, Vec<i32>)> = None;

    for (index, line) in text.lines().enumerate() {
        let line_no = index + 1;
        let trimmed = line.trim_start();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("2C") {
            if trimmed.get(74..76).is_some_and(|flag| flag.trim() != "1") {
                return Err(SubmodelError::FrdFormat {
                    line: line_no,
                    message: "binary FRD mesh is not supported".to_string(),
                });
            }
            block = Block::Nodes;
            continue;
        }
        if trimmed.starts_with("3C") {
            if trimmed.get(74..76).is_some_and(|flag| flag.trim() != "1") {
                return Err(SubmodelError::FrdFormat {
                    line: line_no,
                    message: "binary FRD mesh is not supported".to_string(),
                });
            }
            block = Block::Elements;
            continue;
        }
        if trimmed.starts_with("9999") {
            block = Block::Idle;
            continue;
        }
        if trimmed.starts_with("1P")
            || trimmed.starts_with("100C")
            || trimmed.starts_with("-4")
            || trimmed.starts_with("-5")
            || trimmed.starts_with("-3")
        {
            // A dataset or the end of a dataset: the mesh blocks are finished.
            if trimmed.starts_with("-3") {
                block = Block::Idle;
            }
            continue;
        }
        if !trimmed.starts_with("-1") && !trimmed.starts_with("-2") {
            continue;
        }

        match block {
            Block::Nodes if trimmed.starts_with("-1") => {
                let tokens = numeric_tokens(&trimmed[2..]);
                if tokens.len() < 3 {
                    return Err(SubmodelError::FrdFormat {
                        line: line_no,
                        message: format!(
                            "node record has {} fields, expected at least 3",
                            tokens.len()
                        ),
                    });
                }
                let id = parse_i32(tokens[0], line_no, "node id")?;
                let mut coords = [0.0; 3];
                for (k, slot) in coords.iter_mut().enumerate().take(tokens.len() - 1) {
                    *slot = parse_f64(tokens[k + 1], line_no, "coordinate")?;
                }
                // Later duplicates overwrite, like the FRD readers.
                if let Some(&existing) = model.node_map.get(&id) {
                    model.nodes[existing].x = coords;
                } else {
                    let node_index = model.nodes.len();
                    model.nodes.push(Node::new(id, coords));
                    model.node_map.insert(id, node_index);
                }
            }
            Block::Elements if trimmed.starts_with("-1") => {
                flush_element(&mut model, pending_element.take());
                let tokens = numeric_tokens(&trimmed[2..]);
                if tokens.len() < 3 {
                    return Err(SubmodelError::FrdFormat {
                        line: line_no,
                        message: format!(
                            "element record has {} fields, expected at least 3",
                            tokens.len()
                        ),
                    });
                }
                let element = parse_i32(tokens[0], line_no, "element id")?;
                let code = parse_i32(tokens[1], line_no, "element type")?;
                // 1D/beam/shell/user elements have no continuum interpolation;
                // remember an empty placeholder so their `-2` records are
                // consumed and ignored.
                let etype =
                    frd_element_type(code).unwrap_or(ElementType::Unsupported("FRD".to_string()));
                pending_element = Some((element, etype, Vec::new()));
            }
            Block::Elements if trimmed.starts_with("-2") => {
                if let Some((_, _, nodes)) = pending_element.as_mut() {
                    for token in numeric_tokens(&trimmed[2..]) {
                        nodes.push(parse_i32(token, line_no, "element node")?);
                    }
                }
            }
            _ => {}
        }
    }
    flush_element(&mut model, pending_element.take());

    if model.nodes.is_empty() {
        return Err(SubmodelError::EmptyModel);
    }
    if model.element_map.is_empty() {
        return Err(SubmodelError::NoSupportedElements);
    }
    Ok(model)
}

fn flush_element(model: &mut Model, pending: Option<(i32, ElementType, Vec<i32>)>) {
    let Some((id, etype, nodes)) = pending else {
        return;
    };
    if matches!(etype, ElementType::Unsupported(_)) {
        return;
    }
    if nodes.len() != etype.nodes() {
        return;
    }
    let Some(indices) = nodes
        .iter()
        .map(|&id| model.node_map.get(&id).copied())
        .collect::<Option<Vec<usize>>>()
    else {
        return;
    };
    let index = model.elements.len();
    model.elements.push(Element {
        id,
        etype,
        nodes: indices,
        elset: None,
    });
    model.element_map.insert(id, index);
}

/// Split a fixed-column FRD record into numeric tokens.
///
/// CalculiX writes 12-column fields without a separator, so a negative value
/// or a new value can directly follow the previous one (`...E+01-2.38E+00`).
/// A sign starts a new token after a completed number; signs after `E`/`e`
/// belong to the exponent.  Letters that belong to a label (`0EL`) are
/// absorbed into the preceding token.
fn numeric_tokens(fragment: &str) -> Vec<&str> {
    let bytes = fragment.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let c = bytes[i];
        if c.is_ascii_whitespace() || c == b'(' || c == b')' || c == b',' {
            i += 1;
            continue;
        }
        let start = i;
        if !(c.is_ascii_digit() || c == b'.' || c == b'+' || c == b'-') {
            while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            out.push(&fragment[start..i]);
            continue;
        }
        if c == b'+' || c == b'-' {
            i += 1;
        }
        let mut exponent = false;
        while i < bytes.len() {
            let c = bytes[i];
            if c.is_ascii_digit() || c == b'.' {
                i += 1;
                exponent = false;
            } else if (c == b'E' || c == b'e') && !exponent {
                i += 1;
                exponent = true;
                if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                    i += 1;
                }
            } else {
                break;
            }
        }
        while i < bytes.len() && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
            i += 1;
        }
        if i == start {
            i += 1;
            continue;
        }
        out.push(&fragment[start..i]);
    }
    out
}

fn parse_i32(token: &str, line: usize, what: &str) -> Result<i32, SubmodelError> {
    token.parse::<i32>().map_err(|_| SubmodelError::FrdFormat {
        line,
        message: format!("invalid {what} '{token}'"),
    })
}

fn parse_f64(token: &str, line: usize, what: &str) -> Result<f64, SubmodelError> {
    token.parse::<f64>().map_err(|_| SubmodelError::FrdFormat {
        line,
        message: format!("invalid {what} '{token}'"),
    })
}

fn frd_element_type(code: i32) -> Option<ElementType> {
    Some(match code {
        1 => ElementType::C3D8,
        2 => ElementType::C3D6,
        3 => ElementType::C3D4,
        4 => ElementType::C3D20,
        5 => ElementType::C3D15,
        6 => ElementType::C3D10,
        7 => ElementType::CPS3,
        8 => ElementType::CPS4,
        9 => ElementType::CPS6,
        10 => ElementType::CPS8,
        _ => return None,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Block {
    Idle,
    Nodes,
    Elements,
}

/// Interpolate the FRD field at the given global-coordinate points of the
/// global mesh.
///
/// `global` must be the mesh stored in the FRD file; `elements` optionally
/// restricts the search to an element set (the `GLOBAL ELSET=` parameter).
pub fn interpolate_at_points(
    global: &Model,
    field: &FrdField,
    points: &[[f64; 3]],
    elements: Option<&[usize]>,
    tolerance: f64,
) -> Result<SubmodelValues, SubmodelError> {
    let mut extended = global.clone();
    if let Some(indices) = elements {
        extended.elements = indices
            .iter()
            .filter_map(|&index| global.elements.get(index).cloned())
            .collect();
        extended.element_map = extended
            .elements
            .iter()
            .enumerate()
            .map(|(i, e)| (e.id, i))
            .collect();
    }
    let start = extended.nodes.len();
    let base_id = extended
        .nodes
        .iter()
        .map(|node| node.id)
        .max()
        .unwrap_or(0)
        .saturating_add(1);
    for (index, point) in points.iter().enumerate() {
        let id = base_id.saturating_add(index as i32);
        extended.nodes.push(Node::new(id, *point));
        extended.node_map.insert(id, start + index);
    }

    let mut displacements = if field.has_displacements() {
        let values = interpolate_displacements(&extended, field, tolerance)?;
        values[start..]
            .iter()
            .map(|value| (*value != [-1.0; 3]).then_some(*value))
            .collect()
    } else {
        vec![None; points.len()]
    };
    let mut temperatures = if field.has_temperatures() {
        let values = interpolate_temperatures(&extended, field, tolerance)?;
        values[start..].to_vec()
    } else {
        vec![None; points.len()]
    };

    // Fast path for submodel nodes that coincide with a global node (the
    // usual boundary-node case).  The isoparametric inversion can reject a
    // point that lies exactly on a shared face of a quadratic element; the
    // nodal value at the identical coordinate is exact and avoids that
    // round-off trap.
    let mut by_coordinate: HashMap<(i64, i64, i64), i32> = HashMap::new();
    for node in &global.nodes {
        by_coordinate.insert(coordinate_key(node.x), node.id);
    }
    for (position, point) in points.iter().enumerate() {
        let Some(&id) = by_coordinate.get(&coordinate_key(*point)) else {
            continue;
        };
        if displacements[position].is_none()
            && let Some(value) = field.displacements.get(&id)
        {
            displacements[position] = Some(*value);
        }
        if temperatures[position].is_none()
            && let Some(value) = field.temperatures.get(&id)
        {
            temperatures[position] = Some(*value);
        }
    }
    Ok(SubmodelValues {
        displacements,
        temperatures,
    })
}

/// Quantised coordinate key (1e-9 model units) for coincident-node lookup.
fn coordinate_key(point: [f64; 3]) -> (i64, i64, i64) {
    (
        (point[0] * 1.0e9).round() as i64,
        (point[1] * 1.0e9).round() as i64,
        (point[2] * 1.0e9).round() as i64,
    )
}

/// Element index list of a `GLOBAL ELSET=` name.
pub fn global_elset(global: &Model, name: &str) -> Option<Vec<usize>> {
    global.element_set(name).cloned()
}

/// Replace the value of `dof` of `node` at `step` by `value`.
///
/// Existing entries covering the dof are removed first (the parser stores a
/// submodel `*BOUNDARY` with value 0), so the resulting list has one entry per
/// prescribed dof.  `node` is a 0-based index into [`Model::nodes`], `dof` is
/// 0-based.
pub fn set_boundary(model: &mut Model, step: usize, node: usize, dof: usize, value: f64) {
    let Some(step) = model.steps.get_mut(step) else {
        return;
    };
    while let Some(position) = step
        .boundary
        .iter()
        .position(|b| b.node == node && dof >= b.first_dof && dof <= b.last_dof)
    {
        let boundary = step.boundary.remove(position);
        if boundary.first_dof < dof {
            step.boundary.push(ccx_model::Boundary {
                node,
                first_dof: boundary.first_dof,
                last_dof: dof - 1,
                value: boundary.value,
                explicit_value: boundary.explicit_value,
            });
        }
        if dof < boundary.last_dof {
            step.boundary.push(ccx_model::Boundary {
                node,
                first_dof: dof + 1,
                last_dof: boundary.last_dof,
                value: boundary.value,
                explicit_value: boundary.explicit_value,
            });
        }
    }
    step.boundary.push(ccx_model::Boundary {
        node,
        first_dof: dof,
        last_dof: dof,
        value,
        explicit_value: true,
    });
}

/// Replace the temperature of `node` at `step` by `value`.
pub fn set_temperature(model: &mut Model, step: usize, node: usize, value: f64) {
    let Some(step) = model.steps.get_mut(step) else {
        return;
    };
    let mut found = false;
    for load in &mut step.temperature {
        for entry in &mut load.values {
            if entry.0 == node {
                entry.1 = value;
                found = true;
            }
        }
    }
    if !found {
        step.temperature.push(ccx_model::TemperatureLoad {
            values: vec![(node, value)],
            amplitude: None,
        });
    }
}

/// Build the element-index map used by [`interpolate_at_points`] from a
/// `GLOBAL ELSET=` name.
pub fn elset_indices(global: &Model, name: Option<&str>) -> Option<Vec<usize>> {
    name.and_then(|name| global_elset(global, name))
}

/// Convenience wrapper that reads the mesh and the field, interpolates and
/// applies the displacement components `first_dof..=last_dof` (0-based) of
/// every node in `nodes`.
///
/// Returns the number of prescribed dofs.  Points outside the global mesh are
/// skipped (and counted in the returned second value), matching the
/// documented deviation of `ccx-submodel` rather than silently prescribing a
/// zero displacement.
#[allow(clippy::too_many_arguments)]
pub fn apply_displacement_submodel(
    model: &mut Model,
    step: usize,
    nodes: &[usize],
    field: &FrdField,
    global: &Model,
    elset: Option<&str>,
    first_dof: usize,
    last_dof: usize,
    tolerance: f64,
) -> Result<(usize, usize), SubmodelError> {
    let points: Vec<[f64; 3]> = nodes.iter().map(|&node| model.nodes[node].x).collect();
    let elements = elset_indices(global, elset);
    let values = interpolate_at_points(global, field, &points, elements.as_deref(), tolerance)?;
    let mut prescribed = 0;
    let mut outside = 0;
    for (position, &node) in nodes.iter().enumerate() {
        let Some(displacement) = values.displacements[position] else {
            outside += 1;
            continue;
        };
        for (dof, value) in displacement
            .iter()
            .enumerate()
            .take(last_dof.min(2) + 1)
            .skip(first_dof)
        {
            set_boundary(model, step, node, dof, *value);
            prescribed += 1;
        }
    }
    Ok((prescribed, outside))
}

/// Temperature counterpart of [`apply_displacement_submodel`].
#[allow(clippy::too_many_arguments)]
pub fn apply_temperature_submodel(
    model: &mut Model,
    step: usize,
    nodes: &[usize],
    field: &FrdField,
    global: &Model,
    elset: Option<&str>,
    tolerance: f64,
) -> Result<(usize, usize), SubmodelError> {
    let points: Vec<[f64; 3]> = nodes.iter().map(|&node| model.nodes[node].x).collect();
    let elements = elset_indices(global, elset);
    let values = interpolate_at_points(global, field, &points, elements.as_deref(), tolerance)?;
    let mut prescribed = 0;
    let mut outside = 0;
    for (position, &node) in nodes.iter().enumerate() {
        let Some(temperature) = values.temperatures[position] else {
            outside += 1;
            continue;
        };
        set_temperature(model, step, node, temperature);
        prescribed += 1;
    }
    Ok((prescribed, outside))
}

/// Field of one FRD step.
///
/// `ccx-submodel` expects the global step of the `1PSTEP` directory line in
/// columns 49-60, while the reference FRD files of this tree write it around
/// columns 36-46 followed by `1 1`.  The file is therefore normalised in
/// memory (step right-aligned in columns 49-60) before it is handed to the
/// reader.
pub fn read_field(path: &Path, step: usize) -> Result<FrdField, SubmodelError> {
    let text = std::fs::read_to_string(path).map_err(|source| SubmodelError::Io {
        path: PathBuf::from(path),
        source,
    })?;
    let mut normalised = String::with_capacity(text.len());
    for line in text.lines() {
        if line.trim_start().starts_with("1PSTEP") {
            let step = line
                .trim_start()
                .trim_start_matches("1PSTEP")
                .split_whitespace()
                .next()
                .and_then(|token| token.parse::<usize>().ok())
                .unwrap_or(0);
            let mut rewritten = String::from("    1PSTEP");
            while rewritten.len() < 48 {
                rewritten.push(' ');
            }
            rewritten.push_str(&format!("{step:>12}           1           1          "));
            normalised.push_str(&rewritten);
            normalised.push('\n');
        } else {
            normalised.push_str(line);
            normalised.push('\n');
        }
    }
    let temp = std::env::temp_dir().join(format!("ccx-submodel-{}-{step}.frd", std::process::id()));
    std::fs::write(&temp, normalised).map_err(|source| SubmodelError::Io {
        path: temp.clone(),
        source,
    })?;
    let result = ccx_submodel::read_frd_field(&temp, step);
    let _ = std::fs::remove_file(&temp);
    result
}

/// Map of FRD node id to model node index, used by callers that want to
/// validate the global mesh.
pub fn node_index_map(global: &Model) -> HashMap<i32, usize> {
    global.node_map.clone()
}

/// Element list of the global mesh restricted to an FRD element block; used
/// by tests.
#[doc(hidden)]
pub fn element_type_code(etype: &ElementType) -> Option<i32> {
    Some(match etype {
        ElementType::C3D8 | ElementType::C3D8R | ElementType::C3D8I => 1,
        ElementType::C3D6 => 2,
        ElementType::C3D4 => 3,
        ElementType::C3D20 | ElementType::C3D20R => 4,
        ElementType::C3D15 => 5,
        ElementType::C3D10 => 6,
        ElementType::CPS3 => 7,
        ElementType::CPS4 | ElementType::CPS4R => 8,
        ElementType::CPS6 => 9,
        ElementType::CPS8 | ElementType::CPS8R => 10,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frd_mesh_reads_nodes_and_hexes() {
        let text = "\
    2C                           2                                     1
 -1         1 0.0 0.0 0.0
 -1         2 1.0 0.0 0.0
 -1         3 1.0 1.0 0.0
 -1         4 0.0 1.0 0.0
 -1         5 0.0 0.0 1.0
 -1         6 1.0 0.0 1.0
 -1         7 1.0 1.0 1.0
 -1         8 0.0 1.0 1.0
    3C                           1                                     1
 -1         1    1    0    1
 -2         1         2         3         4         5         6         7         8
 -3
 9999
";
        let model = frd_mesh_from_text(text).expect("mesh");
        assert_eq!(model.nodes.len(), 8);
        assert_eq!(model.elements.len(), 1);
        assert_eq!(model.elements[0].etype, ElementType::C3D8);
    }

    #[test]
    fn point_interpolation_reproduces_a_linear_field() {
        let mut global = Model::new();
        for (id, x) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [2.0, 0.0, 0.0]),
            (3, [2.0, 2.0, 0.0]),
            (4, [0.0, 2.0, 0.0]),
        ] {
            global.add_node(id, x).unwrap();
        }
        global.elements.push(Element {
            id: 1,
            etype: ElementType::CPS4,
            nodes: vec![0, 1, 2, 3],
            elset: None,
        });
        global.element_map.insert(1, 0);
        let mut field = FrdField {
            step: 1,
            time: 1.0,
            ..FrdField::default()
        };
        for (id, x) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [2.0, 0.0, 0.0]),
            (3, [2.0, 2.0, 0.0]),
            (4, [0.0, 2.0, 0.0]),
        ] {
            field
                .displacements
                .insert(id, [x[0] * 0.5, x[1] * 0.25, 0.0]);
            field
                .temperatures
                .insert(id, 100.0 + 10.0 * x[0] + 20.0 * x[1]);
        }
        let points = [[0.5, 0.5, 0.0], [1.5, 1.0, 0.0]];
        let values = interpolate_at_points(&global, &field, &points, None, 1e-9).expect("values");
        assert_eq!(values.displacements[0], Some([0.25, 0.125, 0.0]));
        assert_eq!(values.temperatures[0], Some(115.0));
        assert_eq!(values.displacements[1], Some([0.75, 0.25, 0.0]));
        assert_eq!(values.temperatures[1], Some(135.0));
    }

    #[test]
    fn boundary_replacement_splits_dof_ranges() {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.steps.push(ccx_model::Step::default());
        model.steps[0].boundary.push(ccx_model::Boundary {
            node: 0,
            first_dof: 0,
            last_dof: 2,
            value: 0.0,
            explicit_value: false,
        });
        set_boundary(&mut model, 0, 0, 1, 4.0);
        assert_eq!(model.steps[0].boundary.len(), 3);
        let middle = model.steps[0]
            .boundary
            .iter()
            .find(|boundary| boundary.first_dof == 1)
            .expect("middle");
        assert_eq!(middle.value, 4.0);
    }

    #[test]
    fn flat_frd_mesh_reads_triangles() {
        let text = "\
    2C                           3                                     1
 -1         1 0.0 0.0 0.0
 -1         2 1.0 0.0 0.0
 -1         3 0.0 1.0 0.0
    3C                           1                                     1
 -1         1    7    0    1
 -2         1         2         3
 -3
 9999
";
        let model = frd_mesh_from_text(text).expect("mesh");
        assert_eq!(model.elements[0].etype, ElementType::CPS3);
    }
}
