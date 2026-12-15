//! Deterministic red refinement of tetrahedra and hexahedra.
//!
//! # Scheme
//!
//! * A tetrahedron is split 1 → 8 ("red" refinement): four corner tetrahedra
//!   around the vertices and four inner tetrahedra filling the octahedron
//!   spanned by the six edge midpoints.  The inner octahedron is cut along the
//!   edge-midpoint diagonal `m01-m23`.  Corner-node ordering follows the
//!   CalculiX C3D4 convention; every child is re-oriented so its signed
//!   volume is positive.
//! * A hexahedron is split 1 → 8: one child around each corner, built from the
//!   three edge midpoints, three face centres and the body centre of the
//!   parent.  The child ordering follows the CalculiX C3D8 convention (four
//!   bottom nodes, then the four vertically corresponding top nodes).  Every
//!   child is re-oriented through a signed-volume check.
//!
//! New nodes are shared through global edge/face/body maps, so all refined
//! elements conform with each other.  However, an edge shared with an
//! *unrefined* element receives a midpoint that the unrefined element does not
//! know about: this is a **hanging node**.  No green/transition templates are
//! implemented (documented deviation from `../src/refinemesh.c`, which uses
//! edge bisection plus cavity re-tetrahedralisation).  Use
//! [`refine_uniform`] when a conforming mesh is required.
//!
//! # Identifiers
//!
//! Original nodes keep their ids and indices.  New nodes get consecutive ids
//! starting at `max(node id) + 1` in the order in which the elements are
//! traversed (model order) and, inside an element, in a fixed local order.
//! Children get consecutive ids starting at `max(element id) + 1`, also in
//! model order.  Unrefined elements keep their id.  The whole procedure only
//! uses ordered maps and is therefore deterministic.
//!
//! # Attributes
//!
//! `Element::elset` and the elements of `*ELSET` are inherited by every
//! child; `*SOLID SECTION` element lists are remapped.  Reference surfaces
//! lose the faces of refined elements (the child faces do not coincide with
//! the parent face labels) but keep the rest.  Nodal data (`*NSET`,
//! `*BOUNDARY`, `*CLOAD`, ...) remain valid because node indices are stable.
//! Element-based step data: volumetric loads (`GRAV`, `BX`, ...) are copied to
//! all children, pressure faces and `*INITIAL CONDITIONS, TYPE=STRESS` of
//! refined elements are dropped, and `*EL PRINT/FILE` element sets are
//! remapped to the children.

use std::collections::BTreeMap;

use ccx_model::{Dload, Element, ElementType, InitialTensor, Model, Node, Section};

use crate::RemeshError;
use crate::estimate::hex_volume;

/// Upper bound on the number of uniform refinement levels (8^10 is already
/// ~1.07e9 elements).
const MAX_LEVELS: usize = 10;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Split {
    Tet,
    Hex,
}

fn split_kind(etype: &ElementType) -> Option<Split> {
    match etype {
        ElementType::C3D4 => Some(Split::Tet),
        ElementType::C3D8 | ElementType::C3D8R | ElementType::C3D8I => Some(Split::Hex),
        _ => None,
    }
}

/// Refine the elements whose relative error exceeds `target`.
///
/// `target` is the maximum admissible per-element relative error (in
/// `(0, 1]`, as produced by [`crate::zienkiewicz_zhu`]): every element with
/// `relative > target` that is a tetrahedron or hexahedron is refined.  When
/// no element exceeds the target the model is returned unchanged.  `estimate`
/// must have one entry per model element (the layout produced by
/// [`crate::zienkiewicz_zhu`]).
///
/// Adjacent selected elements share their edge midpoints, so the refined part
/// is conforming; the interface to unrefined elements has hanging nodes (see
/// the module documentation).
pub fn refine(
    model: &Model,
    estimate: &crate::ErrorEstimate,
    target: f64,
) -> Result<Model, RemeshError> {
    Ok(refine_with_parents(model, estimate, target)?.0)
}

/// Refine every element `levels` times, producing a conforming mesh.
///
/// All elements must be C3D4 or C3D8/C3D8R/C3D8I; quadratic and non-solid
/// elements are rejected with [`RemeshError::UnsupportedElement`].  `levels =
/// 0` returns a copy of the model.
pub fn refine_uniform(model: &Model, levels: usize) -> Result<Model, RemeshError> {
    if levels > MAX_LEVELS {
        return Err(RemeshError::TooManyLevels(levels, MAX_LEVELS));
    }
    if levels == 0 {
        return Ok(model.clone());
    }
    if model.elements.is_empty() {
        return Err(RemeshError::EmptyModel);
    }
    let mut current = model.clone();
    for _ in 0..levels {
        for (ei, e) in current.elements.iter().enumerate() {
            if split_kind(&e.etype).is_none() {
                return Err(RemeshError::UnsupportedElement {
                    element: ei,
                    id: e.id,
                    etype: e.etype.name().to_string(),
                });
            }
        }
        let marked = vec![true; current.elements.len()];
        current = refine_marked(&current, &marked)?.0;
    }
    Ok(current)
}

/// Like [`refine`], but also returns the parent element id of every new
/// element (`None` for elements that were kept unchanged).
pub(crate) fn refine_with_parents(
    model: &Model,
    estimate: &crate::ErrorEstimate,
    target: f64,
) -> Result<(Model, Vec<Option<i32>>), RemeshError> {
    if !(target.is_finite() && target > 0.0 && target <= 1.0) {
        return Err(RemeshError::InvalidTarget(target));
    }
    if model.elements.is_empty() {
        return Err(RemeshError::EmptyModel);
    }
    if estimate.elements.len() != model.elements.len() {
        return Err(RemeshError::EstimateSizeMismatch {
            given: estimate.elements.len(),
            expected: model.elements.len(),
        });
    }

    let mut marked = vec![false; model.elements.len()];
    for ee in &estimate.elements {
        let ei = ee.element;
        if ei >= model.elements.len() {
            return Err(RemeshError::EstimateOutOfRange(ei));
        }
        if ee.relative > target && split_kind(&model.elements[ei].etype).is_some() {
            marked[ei] = true;
        }
    }

    if !marked.iter().any(|&m| m) {
        return Ok((model.clone(), vec![None; model.elements.len()]));
    }
    refine_marked(model, &marked)
}

fn refine_marked(model: &Model, marked: &[bool]) -> Result<(Model, Vec<Option<i32>>), RemeshError> {
    if model.nodes.is_empty() {
        return Err(RemeshError::EmptyModel);
    }
    let mut builder = NodeBuilder::new(model)?;
    let mut next_element_id = model
        .elements
        .iter()
        .map(|e| e.id)
        .max()
        .unwrap_or(0)
        .checked_add(1)
        .ok_or(RemeshError::IdOverflow)?;

    let mut new_elements: Vec<Element> = Vec::with_capacity(model.elements.len() * 2);
    let mut old_to_new: Vec<Vec<usize>> = Vec::with_capacity(model.elements.len());
    let mut parents: Vec<Option<i32>> = Vec::new();

    for (ei, element) in model.elements.iter().enumerate() {
        if !marked[ei] {
            let index = new_elements.len();
            new_elements.push(element.clone());
            old_to_new.push(vec![index]);
            parents.push(None);
            continue;
        }

        let kind = split_kind(&element.etype).ok_or(RemeshError::UnsupportedElement {
            element: ei,
            id: element.id,
            etype: element.etype.name().to_string(),
        })?;
        let children: Vec<Vec<usize>> = match kind {
            Split::Tet => builder
                .tet_children(element)?
                .into_iter()
                .map(|child| child.to_vec())
                .collect(),
            Split::Hex => builder
                .hex_children(element)?
                .into_iter()
                .map(|child| child.to_vec())
                .collect(),
        };
        let child_type = match kind {
            Split::Tet => ElementType::C3D4,
            Split::Hex => ElementType::C3D8,
        };
        let mut child_indices = Vec::with_capacity(children.len());
        for nodes in children {
            let index = new_elements.len();
            new_elements.push(Element {
                id: next_element_id,
                etype: child_type.clone(),
                nodes,
                elset: element.elset.clone(),
            });
            next_element_id = next_element_id
                .checked_add(1)
                .ok_or(RemeshError::IdOverflow)?;
            child_indices.push(index);
            parents.push(Some(element.id));
        }
        old_to_new.push(child_indices);
    }

    let mut refined = model.clone();
    refined.nodes = model.nodes.clone();
    refined.nodes.extend(builder.new_nodes);
    refined.node_map = refined
        .nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.id, i))
        .collect();
    refined.element_map = new_elements
        .iter()
        .enumerate()
        .map(|(i, e)| (e.id, i))
        .collect();
    refined.elements = new_elements;

    remap_references(&mut refined, &old_to_new);
    refined.validate()?;
    Ok((refined, parents))
}

/// Fits the element references of a model that was rebuilt element by element.
fn remap_references(model: &mut Model, old_to_new: &[Vec<usize>]) {
    for section in &mut model.sections {
        let elements = section_elements_mut(section);
        let remapped = flatten(old_to_new, elements.iter().copied());
        *elements = remapped;
    }

    for indices in model.element_sets.values_mut() {
        *indices = flatten(old_to_new, indices.iter().copied());
    }

    for surface in model.surfaces.values_mut() {
        surface.faces = surface
            .faces
            .drain(..)
            .filter_map(|(element, label)| match old_to_new.get(element) {
                Some(children) if children.len() == 1 => Some((children[0], label)),
                _ => None,
            })
            .collect();
    }

    for step in &mut model.steps {
        for dload in &mut step.dload {
            remap_dload(dload, old_to_new);
        }
        for request in step
            .output
            .node_print
            .iter_mut()
            .chain(step.output.el_print.iter_mut())
            .chain(step.output.node_file.iter_mut())
            .chain(step.output.el_file.iter_mut())
        {
            if let Some(elements) = &request.element_set {
                request.element_set = Some(flatten(old_to_new, elements.iter().copied()));
            }
        }
    }

    remap_initial_tensors(&mut model.initial_stress, old_to_new);
    remap_initial_tensors(&mut model.initial_plastic_strain, old_to_new);
}

fn remap_initial_tensors(tensors: &mut Vec<InitialTensor>, old_to_new: &[Vec<usize>]) {
    tensors.retain_mut(|tensor| {
        match old_to_new.get(tensor.element) {
            // Initial values are defined per integration point; a refined
            // element does not have the same integration-point layout, so the
            // entry is dropped (documented).
            Some(children) if children.len() == 1 => {
                tensor.element = children[0];
                true
            }
            _ => false,
        }
    });
}

fn remap_dload(dload: &mut Dload, old_to_new: &[Vec<usize>]) {
    match dload {
        Dload::Pressure { faces, .. }
        | Dload::NetworkPressure { faces, .. }
        | Dload::NonUniformPressure { faces, .. } => {
            *faces = faces
                .drain(..)
                .filter_map(|(element, label)| match old_to_new.get(element) {
                    Some(children) if children.len() == 1 => Some((children[0], label)),
                    _ => None,
                })
                .collect();
        }
        Dload::Gravity { elements, .. }
        | Dload::BodyForce { elements, .. }
        | Dload::Centrifugal { elements, .. }
        | Dload::Newton { elements, .. } => {
            *elements = flatten(old_to_new, elements.iter().copied());
        }
    }
}

fn flatten(old_to_new: &[Vec<usize>], indices: impl Iterator<Item = usize>) -> Vec<usize> {
    indices
        .flat_map(|i| old_to_new.get(i).into_iter().flatten().copied())
        .collect()
}

fn section_elements_mut(section: &mut Section) -> &mut Vec<usize> {
    match section {
        Section::Solid { elements, .. }
        | Section::Shell { elements, .. }
        | Section::Membrane { elements, .. }
        | Section::Beam { elements, .. }
        | Section::Fluid { elements, .. }
        | Section::User { elements, .. }
        | Section::Discrete { elements, .. } => elements,
    }
}

/// Generates and caches the new nodes of a refinement pass.
struct NodeBuilder {
    coords: Vec<[f64; 3]>,
    next_id: i32,
    new_nodes: Vec<Node>,
    edges: BTreeMap<(usize, usize), usize>,
    faces: BTreeMap<[usize; 4], usize>,
    bodies: BTreeMap<[usize; 8], usize>,
}

impl NodeBuilder {
    fn new(model: &Model) -> Result<Self, RemeshError> {
        let next_id = model
            .nodes
            .iter()
            .map(|n| n.id)
            .max()
            .unwrap_or(0)
            .checked_add(1)
            .ok_or(RemeshError::IdOverflow)?;
        Ok(Self {
            coords: model.nodes.iter().map(|n| n.x).collect(),
            next_id,
            new_nodes: Vec::new(),
            edges: BTreeMap::new(),
            faces: BTreeMap::new(),
            bodies: BTreeMap::new(),
        })
    }

    fn push(&mut self, coord: [f64; 3]) -> Result<usize, RemeshError> {
        let index = self.coords.len();
        let id = self.next_id;
        self.next_id = self.next_id.checked_add(1).ok_or(RemeshError::IdOverflow)?;
        self.coords.push(coord);
        self.new_nodes.push(Node::new(id, coord));
        Ok(index)
    }

    fn midpoint(&mut self, a: usize, b: usize) -> Result<usize, RemeshError> {
        let key = if a < b { (a, b) } else { (b, a) };
        if let Some(&index) = self.edges.get(&key) {
            return Ok(index);
        }
        let (ca, cb) = (self.coords[a], self.coords[b]);
        let index = self.push([
            0.5 * (ca[0] + cb[0]),
            0.5 * (ca[1] + cb[1]),
            0.5 * (ca[2] + cb[2]),
        ])?;
        self.edges.insert(key, index);
        Ok(index)
    }

    fn centroid(&self, nodes: &[usize]) -> [f64; 3] {
        let mut c = [0.0; 3];
        for &n in nodes {
            for (k, ck) in c.iter_mut().enumerate() {
                *ck += self.coords[n][k];
            }
        }
        let inv = 1.0 / nodes.len() as f64;
        c.map(|v| v * inv)
    }

    fn face_center(&mut self, nodes: [usize; 4]) -> Result<usize, RemeshError> {
        let mut key = nodes;
        key.sort_unstable();
        if let Some(&index) = self.faces.get(&key) {
            return Ok(index);
        }
        let coord = self.centroid(&nodes);
        let index = self.push(coord)?;
        self.faces.insert(key, index);
        Ok(index)
    }

    fn body_center(&mut self, nodes: &[usize; 8]) -> Result<usize, RemeshError> {
        let mut key = *nodes;
        key.sort_unstable();
        if let Some(&index) = self.bodies.get(&key) {
            return Ok(index);
        }
        let coord = self.centroid(nodes);
        let index = self.push(coord)?;
        self.bodies.insert(key, index);
        Ok(index)
    }

    fn order_tet(&self, tet: [usize; 4]) -> [usize; 4] {
        let c = tet.map(|n| self.coords[n]);
        if crate::estimate::tet_volume(c[0], c[1], c[2], c[3]) < 0.0 {
            [tet[0], tet[2], tet[1], tet[3]]
        } else {
            tet
        }
    }

    fn order_hex(&self, hex: [usize; 8]) -> [usize; 8] {
        let coords: Vec<[f64; 3]> = hex.iter().map(|&n| self.coords[n]).collect();
        if hex_volume(&coords) < 0.0 {
            [
                hex[0], hex[3], hex[2], hex[1], hex[4], hex[7], hex[6], hex[5],
            ]
        } else {
            hex
        }
    }

    fn tet_children(&mut self, element: &Element) -> Result<Vec<[usize; 4]>, RemeshError> {
        let [n0, n1, n2, n3] = [
            element.nodes[0],
            element.nodes[1],
            element.nodes[2],
            element.nodes[3],
        ];
        let m01 = self.midpoint(n0, n1)?;
        let m02 = self.midpoint(n0, n2)?;
        let m03 = self.midpoint(n0, n3)?;
        let m12 = self.midpoint(n1, n2)?;
        let m13 = self.midpoint(n1, n3)?;
        let m23 = self.midpoint(n2, n3)?;

        let children = [
            [n0, m01, m02, m03],
            [n1, m01, m12, m13],
            [n2, m02, m12, m23],
            [n3, m03, m13, m23],
            [m01, m02, m03, m23],
            [m01, m02, m12, m23],
            [m01, m12, m13, m23],
            [m01, m03, m13, m23],
        ];
        Ok(children.iter().map(|&t| self.order_tet(t)).collect())
    }

    fn hex_children(&mut self, element: &Element) -> Result<Vec<[usize; 8]>, RemeshError> {
        let n = &element.nodes;
        let (n0, n1, n2, n3) = (n[0], n[1], n[2], n[3]);
        let (n4, n5, n6, n7) = (n[4], n[5], n[6], n[7]);

        // Bottom and top edges.
        let e01 = self.midpoint(n0, n1)?;
        let e12 = self.midpoint(n1, n2)?;
        let e23 = self.midpoint(n2, n3)?;
        let e30 = self.midpoint(n3, n0)?;
        let e45 = self.midpoint(n4, n5)?;
        let e56 = self.midpoint(n5, n6)?;
        let e67 = self.midpoint(n6, n7)?;
        let e74 = self.midpoint(n7, n4)?;
        // Vertical edges.
        let e04 = self.midpoint(n0, n4)?;
        let e15 = self.midpoint(n1, n5)?;
        let e26 = self.midpoint(n2, n6)?;
        let e37 = self.midpoint(n3, n7)?;

        // Face centres: bottom, top and the four sides.
        let bottom = self.face_center([n0, n1, n2, n3])?;
        let top = self.face_center([n4, n5, n6, n7])?;
        let s0 = self.face_center([n0, n1, n5, n4])?;
        let s1 = self.face_center([n1, n2, n6, n5])?;
        let s2 = self.face_center([n2, n3, n7, n6])?;
        let s3 = self.face_center([n3, n0, n4, n7])?;
        let body = self.body_center(&[n0, n1, n2, n3, n4, n5, n6, n7])?;

        let children = [
            [n0, e01, bottom, e30, e04, s0, body, s3],
            [e01, n1, e12, bottom, s0, e15, s1, body],
            [bottom, e12, n2, e23, body, s1, e26, s2],
            [e30, bottom, e23, n3, s3, body, s2, e37],
            [e04, s0, body, s3, n4, e45, top, e74],
            [s0, e15, s1, body, e45, n5, e56, top],
            [body, s1, e26, s2, top, e56, n6, e67],
            [s3, body, s2, e37, e74, top, e67, n7],
        ];
        Ok(children.iter().map(|&h| self.order_hex(h)).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_tetrahedra_and_hexahedra_are_refinable() {
        assert_eq!(split_kind(&ElementType::C3D4), Some(Split::Tet));
        assert_eq!(split_kind(&ElementType::C3D8), Some(Split::Hex));
        assert_eq!(split_kind(&ElementType::C3D8R), Some(Split::Hex));
        assert_eq!(split_kind(&ElementType::C3D8I), Some(Split::Hex));
        assert_eq!(split_kind(&ElementType::C3D10), None);
        assert_eq!(split_kind(&ElementType::C3D20), None);
        assert_eq!(split_kind(&ElementType::CPS3), None);
        assert_eq!(split_kind(&ElementType::T3D2), None);
    }
}
