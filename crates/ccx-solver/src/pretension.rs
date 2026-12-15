//! `*PRE-TENSION SECTION` (`../src/pretensionsections.f`).
//!
//! CalculiX models a pre-tensioned bolt by cutting the surface: every node of
//! the section face is duplicated, the element on one side is reconnected to
//! the duplicate, and multi-point constraints keep the two sides
//!
//! * parallel tangentially (`xt`, `xd` of `pretensionsections.f`),
//! * at a common normal gap (`u_dup·n - u_orig·n`),
//!
//! while the common normal gap is driven by dof 1 of the reference node:
//!
//! ```text
//! -u_dup·n + u_orig·n + u_ref,1 = 0          (first pair)
//! -u_dup·n + u_orig·n + u_dup0·n - u_orig0·n = 0   (all other pairs)
//! ```
//!
//! The reference node then carries the `*CLOAD` that applies the pre-tension
//! force.  This module performs exactly that preprocessing on a copy of the
//! model and appends the generated `*EQUATION`s to every step, because
//! `*PRE-TENSION SECTION` must be defined before the first step.
//!
//! Simplifications (documented):
//!
//! * Only the surface form is implemented.  The beam form (`ELEMENT=`)
//!   removes the beam and builds an axial equation; it returns a clear error
//!   instead of silently leaving the beam in place.
//! * The area weights of `pretensionsections.f` cancel from the normal
//!   equation (they multiply every term including the reference node), so
//!   they are not evaluated.
//! * Thermal pre-tension (the `THERMALPRET` MPC) is not generated; the
//!   duplicate nodes copy the temperature of their originals, which is the
//!   same thermal state.
//! * The generated nodes are appended to the mesh, as in CalculiX
//!   (`nk = nk + 1`), so the `.frd` node count matches the reference.

use std::collections::BTreeMap;

use ccx_model::{Equation, Model, MpcTerm};

use crate::SolveError;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    let norm = dot(v, v).sqrt();
    (norm.is_finite() && norm > f64::MIN_POSITIVE).then(|| [v[0] / norm, v[1] / norm, v[2] / norm])
}

/// Expand a model that carries `*PRE-TENSION SECTION` cards.
///
/// Returns `Ok(None)` when there is nothing to do, otherwise a model with the
/// duplicated nodes, the reconnected elements and the pre-tension equations
/// appended to every step.
pub fn expand_model(model: &Model) -> Result<Option<Model>, SolveError> {
    if model.pretension_sections.is_empty() {
        return Ok(None);
    }
    let mut expanded = model.clone();
    let mut equations = Vec::new();

    for (index, section) in model.pretension_sections.iter().enumerate() {
        if section.element.is_some() && section.surface.is_none() {
            return Err(SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION #{index}: the beam (ELEMENT=) form is not \
                 implemented; only the SURFACE= form is supported"
            )));
        }
        let surface_name = section.surface.as_ref().ok_or_else(|| {
            SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION #{index}: SURFACE= is required"
            ))
        })?;
        let surface = model.surfaces.get(surface_name).ok_or_else(|| {
            SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION: unknown surface '{surface_name}'"
            ))
        })?;
        if surface.faces.is_empty() {
            return Err(SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION: surface '{surface_name}' has no element faces"
            )));
        }
        let reference = section.node.ok_or_else(|| {
            SolveError::InvalidMpc(format!("*PRE-TENSION SECTION #{index}: NODE= is required"))
        })?;
        if reference >= model.nodes.len() {
            return Err(SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION #{index}: reference node does not exist"
            )));
        }

        // Normal from the data line, or the mean normal of the surface
        // (`calcnormal` in `pretensionsections.f`).
        let normal = if dot(section.normal, section.normal) > 1.0e-20 {
            normalize(section.normal).ok_or_else(|| {
                SolveError::InvalidMpc("*PRE-TENSION SECTION: zero normal".to_string())
            })?
        } else {
            let mut sum = [0.0; 3];
            for &(element_index, label) in &surface.faces {
                let Some(element) = model.elements.get(element_index) else {
                    continue;
                };
                let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, label) else {
                    continue;
                };
                if local.len() < 3 {
                    continue;
                }
                let coords: Vec<[f64; 3]> = local
                    .iter()
                    .filter_map(|&position| {
                        element
                            .nodes
                            .get(position)
                            .and_then(|&node| model.nodes.get(node))
                            .map(|n| n.x)
                    })
                    .collect();
                if coords.len() < 3 {
                    continue;
                }
                let a = [
                    coords[1][0] - coords[0][0],
                    coords[1][1] - coords[0][1],
                    coords[1][2] - coords[0][2],
                ];
                let b = [
                    coords[2][0] - coords[0][0],
                    coords[2][1] - coords[0][1],
                    coords[2][2] - coords[0][2],
                ];
                let n = cross(a, b);
                for (slot, value) in sum.iter_mut().zip(n) {
                    *slot += value;
                }
            }
            normalize(sum).ok_or_else(|| {
                SolveError::InvalidMpc(
                    "*PRE-TENSION SECTION: cannot determine the surface normal".to_string(),
                )
            })?
        };

        // Tangential basis of `pretensionsections.f` lines 472-500.
        let mut tangent = if normal[0].abs() < 0.95 {
            [
                1.0 - normal[0] * normal[0],
                -normal[0] * normal[1],
                -normal[0] * normal[2],
            ]
        } else {
            [
                -normal[1] * normal[0],
                1.0 - normal[1] * normal[1],
                -normal[1] * normal[2],
            ]
        };
        tangent = normalize(tangent).ok_or_else(|| {
            SolveError::InvalidMpc("*PRE-TENSION SECTION: cannot build a tangent".to_string())
        })?;
        let second = cross(normal, tangent);

        // Duplicate every node of the surface faces and reconnect the owning
        // element, keeping one duplicate per original node (`ics` of the
        // Fortran routine).
        let mut duplicates: BTreeMap<usize, usize> = BTreeMap::new();
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut next_id = model.nodes.iter().map(|node| node.id).max().unwrap_or(0) + 1;
        for &(element_index, label) in &surface.faces {
            let Some(element) = model.elements.get(element_index) else {
                continue;
            };
            let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, label) else {
                continue;
            };
            for position in local {
                let Some(&original) = element.nodes.get(position) else {
                    continue;
                };
                let duplicate = match duplicates.get(&original) {
                    Some(&duplicate) => duplicate,
                    None => {
                        let new_index = expanded.nodes.len();
                        let x = model.nodes[original].x;
                        expanded.nodes.push(ccx_model::Node::new(next_id, x));
                        expanded.node_map.insert(next_id, new_index);
                        next_id += 1;
                        duplicates.insert(original, new_index);
                        pairs.push((original, new_index));
                        new_index
                    }
                };
                if let Some(target) = expanded
                    .elements
                    .get_mut(element_index)
                    .and_then(|element| element.nodes.get_mut(position))
                {
                    *target = duplicate;
                }
            }
        }
        if pairs.is_empty() {
            return Err(SolveError::InvalidMpc(format!(
                "*PRE-TENSION SECTION: surface '{surface_name}' has no usable faces"
            )));
        }

        let Some(&(first_original, first_duplicate)) = pairs.first() else {
            continue;
        };
        for &(original, duplicate) in &pairs {
            // Tangential equality: u_dup·t - u_orig·t = 0.
            push_equation(
                &mut equations,
                &[(duplicate, tangent), (original, tangent)],
                &[1.0, -1.0],
            );
            push_equation(
                &mut equations,
                &[(duplicate, second), (original, second)],
                &[1.0, -1.0],
            );
            if original == first_original && duplicate == first_duplicate {
                // Governing equation, driven by dof 1 of the reference node.
                let mut terms = Vec::new();
                for (i, &component) in normal.iter().enumerate() {
                    if component.abs() > 1.0e-10 {
                        terms.push(MpcTerm {
                            node: duplicate,
                            dof: i,
                            coef: -component,
                        });
                        terms.push(MpcTerm {
                            node: original,
                            dof: i,
                            coef: component,
                        });
                    }
                }
                terms.push(MpcTerm {
                    node: reference,
                    dof: 0,
                    coef: 1.0,
                });
                equations.push(Equation { terms });
            } else {
                // The other pairs keep the gap of the first pair.
                let mut terms = Vec::new();
                for (i, &component) in normal.iter().enumerate() {
                    if component.abs() <= 1.0e-10 {
                        continue;
                    }
                    terms.push(MpcTerm {
                        node: duplicate,
                        dof: i,
                        coef: -component,
                    });
                    terms.push(MpcTerm {
                        node: original,
                        dof: i,
                        coef: component,
                    });
                    terms.push(MpcTerm {
                        node: first_duplicate,
                        dof: i,
                        coef: component,
                    });
                    terms.push(MpcTerm {
                        node: first_original,
                        dof: i,
                        coef: -component,
                    });
                }
                equations.push(Equation { terms });
            }
        }

        // Copy the temperature of every original node to its duplicate.
        let copies: Vec<(usize, usize)> = pairs.clone();
        for &(original, duplicate) in &copies {
            if let Some(entry) = expanded
                .initial_temperature
                .iter()
                .find(|entry| entry.0 == original)
                .copied()
            {
                expanded.initial_temperature.push((duplicate, entry.1));
            }
            let velocities: Vec<(usize, usize, f64)> = expanded
                .initial_velocity
                .iter()
                .filter(|entry| entry.0 == original)
                .map(|&(_, dof, value)| (duplicate, dof, value))
                .collect();
            expanded.initial_velocity.extend(velocities);
        }
        for step in &mut expanded.steps {
            for &(original, duplicate) in &copies {
                for load in &mut step.temperature {
                    if load.values.iter().any(|&(node, _)| node == original) {
                        let copied: Vec<(usize, f64)> = load
                            .values
                            .iter()
                            .filter(|&&(node, _)| node == original)
                            .map(|&(_, value)| (duplicate, value))
                            .collect();
                        load.values.extend(copied);
                    }
                }
            }
        }
    }

    // Every step carries the complete equation set (parser inheritance);
    // append the generated equations to each so that all steps see them.
    for step in &mut expanded.steps {
        step.equations.extend(equations.clone());
    }
    expanded.initial_equations.extend(equations);
    Ok(Some(expanded))
}

/// Append `sum coef_i * u(node_i, dof_i) = 0` from the three components of a
/// direction vector, keeping the first non-zero term as the dependent one.
fn push_equation(equations: &mut Vec<Equation>, nodes: &[(usize, [f64; 3])], signs: &[f64]) {
    let mut terms = Vec::new();
    for (&(node, direction), &sign) in nodes.iter().zip(signs) {
        for (dof, component) in direction.iter().enumerate() {
            if component.abs() > 1.0e-10 {
                terms.push(MpcTerm {
                    node,
                    dof,
                    coef: sign * component,
                });
            }
        }
    }
    if terms.len() > 1 {
        equations.push(Equation { terms });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{
        Elastic, ElasticType, Element, ElementType, FaceLabel, Material, Section, Surface,
    };

    /// One C3D8 element with the z=0 face declared as pre-tension surface.
    fn cube() -> Model {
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
            thickness: None,
        });
        model.surfaces.insert(
            "S".to_string(),
            Surface {
                name: "S".to_string(),
                faces: vec![(0, FaceLabel::S(1))],
                nodes: Vec::new(),
            },
        );
        model
            .pretension_sections
            .push(ccx_model::PretensionSection {
                surface: Some("S".to_string()),
                element: None,
                node: Some(7),
                normal: [0.0, 0.0, -1.0],
            });
        model
    }

    #[test]
    fn duplicates_the_section_nodes_and_adds_equations() {
        let model = cube();
        let expanded = expand_model(&model).unwrap().expect("expanded");
        assert_eq!(expanded.nodes.len(), model.nodes.len() + 4);
        // The bottom face of element 1 now uses the duplicates.
        assert!(expanded.elements[0].nodes[..4].iter().all(|&n| n >= 8));
        assert!(!expanded.initial_equations.is_empty());
        // 4 nodes x (2 tangential + 1 normal/parallel) equations.
        assert_eq!(expanded.initial_equations.len(), 12);
        // One equation drives the reference node dof 1.
        assert!(expanded.initial_equations.iter().any(|equation| {
            equation
                .terms
                .iter()
                .any(|term| term.node == 7 && term.dof == 0)
        }));
    }

    #[test]
    fn beam_form_is_rejected() {
        let mut model = cube();
        model.pretension_sections[0].surface = None;
        model.pretension_sections[0].element = Some(0);
        assert!(expand_model(&model).is_err());
    }
}
