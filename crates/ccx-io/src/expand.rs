//! Three-dimensional expansion of 1-D and 2-D elements for `.frd` output.
//!
//! CalculiX does not write beam, truss, shell, membrane or plane elements to
//! the `.frd` file in their original form.  Before the first result is
//! written, `src/gen3delem.f` expands every 1-D/2-D element into a volume
//! element (`src/gen3dfrom1d.f`, `src/gen3dfrom2d.f`, `src/gen3dtruss.f`,
//! `src/gen3dmembrane.f`).  The expanded mesh is what `src/frd.c` stores.  The
//! user can switch back to the original mesh with `OUTPUT=2D` on
//! `*NODE FILE`/`*EL FILE` (`src/noelfiles.f`); `src/map3dto1d2d.f` then
//! transfers the results to the original nodes and `src/frd.c` writes the
//! compact 1-D/2-D connectivity.
//!
//! This module reproduces that mesh generation:
//!
//! * **node numbering** follows `src/gen3dnor.f`: for every original node (in
//!   ascending node index) three nodes are generated per normal group of
//!   plane/shell/membrane elements, eight per normal group of beams and
//!   trusses, plus the auxiliary node of the truss hinge (`src/gen3dtruss.f`
//!   calls `src/usermpc.f`, which creates one node per truss group) and the
//!   two nodes of a rigid knot (`src/gen3dnor.f`: nodes with more than one
//!   group and a non-planar normal).  Original nodes that end up in no
//!   expanded element are dropped, exactly like the `inum == 0` nodes of
//!   `src/extrapolate.f`.
//! * **coordinates** follow `src/gen3dfrom1d.f` and `src/gen3dfrom2d.f`,
//!   including the circular-section factor `sc = 0.5/sqrt(2)` and the
//!   axisymmetric rotation by half the sector angle.
//! * **element type codes and connectivity order** follow the `fprintf`
//!   branches of `src/frd.c`, including the CGX reordering of the midside
//!   nodes of the 15/20-node bricks and the swapped second/third node of a
//!   three-node beam.
//!
//! Known limitation (reported): the port's solver only provides
//! integration-point results for the *source* element, not for the expanded
//! volume element.  Expanded nodes therefore take the extrapolated value of
//! the original node they were generated from.  This is exact for constant
//! fields (trusses, axial beams) and for all `OUTPUT=2D` blocks, but it cannot
//! reproduce the through-thickness variation of a genuinely three-dimensional
//! expanded solution.

use std::collections::BTreeSet;

use ccx_model::{BeamShape, ElementFamily, ElementType, Model, ModelIndex, Section};

/// One node of the output mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct OutNode {
    /// Node id written to the `.frd`.
    pub id: i32,
    pub x: [f64; 3],
    /// 0-based index of the model node this node was generated from.
    pub owner: usize,
}

/// One element of the output mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct OutElement {
    pub id: i32,
    /// FRD/CGX element type code.
    pub code: u8,
    /// Connectivity node ids in FRD order.
    pub nodes: Vec<i32>,
    /// 1-based material number written in the fourth field (`0` = none).
    pub material: usize,
    /// 0-based index of the source element in [`Model::elements`].
    pub source: usize,
}

/// Where the value of one source-element node is written: one or more
/// expanded node ids (`count == 1` for solids and `OUTPUT=2D`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GroupRef {
    /// Id of the first generated node.
    pub base: i32,
    /// Number of generated nodes (1, 3 or 8).
    pub count: usize,
}

/// The `.frd` mesh as CalculiX sees it after `gen3delem`.
#[derive(Debug, Clone, Default)]
pub struct OutputMesh {
    /// Active nodes, ascending id.
    pub nodes: Vec<OutNode>,
    /// Output elements, ascending id.
    pub elements: Vec<OutElement>,
    /// Per source element and local node: the expanded nodes that receive
    /// the extrapolated value (`src/extrapolate.f` sums into the expanded
    /// connectivity).
    pub groups: Vec<Vec<GroupRef>>,
    /// Source element index -> slot in [`OutputMesh::elements`].
    pub element_slot: Vec<Option<usize>>,
}

impl OutputMesh {
    /// Slot of a node id in [`OutputMesh::nodes`].
    pub fn slot_of(&self, id: i32) -> Option<usize> {
        self.nodes.binary_search_by_key(&id, |node| node.id).ok()
    }
}

/// True when the output requests ask for the three-dimensional expansion.
///
/// Reproduces `src/noelfiles.f` (`out3d`) together with the default of
/// `src/elements.f` ("default for frd output of beams and shell is the
/// 3d-expansion"):
///
/// * models with beams or shells default to 3-D, models without any 1-D/2-D
///   element always use 3-D;
/// * models with only plane/axisymmetric/truss/membrane elements default to
///   2-D;
/// * an explicit `OUTPUT=2D` / `OUTPUT=3D` on a `*NODE FILE` / `*EL FILE`
///   card of the first step overrides the default (last card wins).
pub fn three_dimensional_output(model: &Model) -> bool {
    let has_beamshell = model.elements.iter().any(|element| {
        matches!(
            element.etype,
            ElementType::S3
                | ElementType::S4
                | ElementType::S4R
                | ElementType::S6
                | ElementType::S8
                | ElementType::S8R
                | ElementType::B21
                | ElementType::B22
                | ElementType::B31
                | ElementType::B32
                | ElementType::B31R
                | ElementType::B32R
        )
    });
    let has_1d2d = model.elements.iter().any(|element| {
        matches!(
            element.etype.family(),
            ElementFamily::PlaneStress
                | ElementFamily::PlaneStrain
                | ElementFamily::Axisymmetric
                | ElementFamily::Membrane
                | ElementFamily::Truss
                | ElementFamily::Beam
                | ElementFamily::Shell
        )
    });

    let mut out3d = !has_1d2d || has_beamshell;
    if let Some(step) = model.steps.first() {
        for request in step
            .output
            .node_file
            .iter()
            .chain(step.output.el_file.iter())
        {
            if let Some(value) = request.output.as_deref() {
                match value.trim().to_ascii_uppercase().as_str() {
                    "2D" => out3d = false,
                    "3D" => out3d = true,
                    _ => {}
                }
            }
        }
    }
    out3d
}

// ---------------------------------------------------------------------------
// Entry point
// ---------------------------------------------------------------------------

/// Build the `.frd` mesh for `model`.
pub fn build_output_mesh(model: &Model, three_d: bool) -> OutputMesh {
    // Nodes pulled into the output mesh only through an `*EQUATION` tied to
    // a network `D` element (`artery3/4` node 14, `artery5` node 12) are
    // network nodes (`inum < 0`) in `src/resultsprint.f` / `src/frd.c`.
    // Structural expansion equations are not included: the expanded mesh
    // already contains the generated nodes.
    let mut network_nodes: BTreeSet<usize> = BTreeSet::new();
    for element in &model.elements {
        if element.etype == ElementType::D {
            network_nodes.extend(
                element
                    .nodes
                    .iter()
                    .copied()
                    .filter(|&node| node != ccx_model::MISSING_NODE && node < model.nodes.len()),
            );
        }
    }
    if !network_nodes.is_empty() {
        loop {
            let mut changed = false;
            for equation in model
                .initial_equations
                .iter()
                .chain(model.steps.iter().flat_map(|step| step.equations.iter()))
            {
                if equation
                    .terms
                    .iter()
                    .any(|term| network_nodes.contains(&term.node))
                {
                    for term in &equation.terms {
                        changed |= network_nodes.insert(term.node);
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    let network_used: Vec<usize> = network_nodes.into_iter().collect();

    // A model without elements has no `inum` information; keep every node so
    // that a mesh-only write still lists the nodes (defensive, not reachable
    // from a valid CalculiX deck).
    if model.elements.is_empty() {
        let nodes = model
            .nodes
            .iter()
            .enumerate()
            .map(|(owner, node)| OutNode {
                id: node.id,
                x: node.x,
                owner,
            })
            .collect();
        return OutputMesh {
            nodes,
            elements: Vec::new(),
            ..OutputMesh::default()
        };
    }

    let tables = ModelIndex::build(model);
    let material_names = output_material_names(model);

    if !three_d {
        let mut element_slot = vec![None; model.elements.len()];
        let mut groups: Vec<Vec<GroupRef>> = Vec::with_capacity(model.elements.len());
        let mut elements = Vec::with_capacity(model.elements.len());
        let mut used = UsedNodes::new(model.nodes.len(), 0);
        for &node in &network_used {
            used.mark_source(node);
        }
        for (index, element) in model.elements.iter().enumerate() {
            let mut group = Vec::new();
            if let Some((code, local)) = point_element(&element.etype) {
                let mut nodes = Vec::with_capacity(local.len());
                for &j in local {
                    if let Some(&n) = element.nodes.get(j)
                        && let Some(node) = model.nodes.get(n)
                    {
                        nodes.push(node.id);
                        used.mark_source(n);
                    }
                }
                for &id in &nodes {
                    group.push(GroupRef {
                        base: id,
                        count: 1,
                    });
                }
                element_slot[index] = Some(elements.len());
                elements.push(OutElement {
                    id: element.id,
                    code,
                    nodes,
                    material: material_number(model, index, &tables, &material_names),
                    source: index,
                });
            } else if is_unstored_point(&element.etype) {
                for &n in &element.nodes {
                    if n < model.nodes.len() {
                        used.mark_source(n);
                    }
                }
            } else if let Some((code, local)) = compact_element(&element.etype, &element.nodes) {
                let mut nodes = Vec::with_capacity(local.len());
                for &j in local {
                    if let Some(&n) = element.nodes.get(j)
                        && let Some(node) = model.nodes.get(n)
                    {
                        nodes.push(node.id);
                        used.mark_source(n);
                    }
                }
                group.reserve(element.nodes.len());
                for &n in &element.nodes {
                    if let Some(node) = model.nodes.get(n) {
                        group.push(GroupRef {
                            base: node.id,
                            count: 1,
                        });
                    }
                }
                element_slot[index] = Some(elements.len());
                elements.push(OutElement {
                    id: element.id,
                    code,
                    nodes,
                    material: material_number(model, index, &tables, &material_names),
                    source: index,
                });
            }
            groups.push(group);
        }
        let mut nodes: Vec<OutNode> = model
            .nodes
            .iter()
            .enumerate()
            .filter(|(owner, _)| used.source[*owner])
            .map(|(owner, node)| OutNode {
                id: node.id,
                x: node.x,
                owner,
            })
            .collect();
        // The FRD node table follows ascending node ids (`artery5` defines
        // nodes 14, 13, 12 out of order) and the element table follows
        // ascending element ids (`artery3` defines elements 1, 3, 2, 4).
        nodes.sort_by_key(|node| node.id);
        elements.sort_by_key(|element| element.id);
        for slot in element_slot.iter_mut().flatten() {
            *slot = 0;
        }
        for (index, element) in elements.iter().enumerate() {
            element_slot[element.source] = Some(index);
        }
        return OutputMesh {
            nodes,
            elements,
            groups,
            element_slot,
        };
    }

    // Pure solid/point models do not need the 1-D/2-D expansion bookkeeping
    // at all: skip `Expansion::build` (which would otherwise allocate groups,
    // per-node sections and incidence lists for every solid element).
    let has_expansion = model
        .elements
        .iter()
        .any(|element| element_kind(&element.etype).is_some());
    let expansion = has_expansion.then(|| Expansion::build(model, &tables));
    let first_generated_id = expansion
        .as_ref()
        .map_or(model.nodes.len() as i32 + 1, |exp| exp.first_generated_id);
    let mut used = UsedNodes::new(
        model.nodes.len(),
        expansion
            .as_ref()
            .map_or(0, |exp| exp.generated.len()),
    );
    for &node in &network_used {
        used.mark_source(node);
    }

    let element_count = model.elements.len();
    let mut elements = Vec::with_capacity(element_count);
    let mut element_slot = vec![None; element_count];
    let mut groups: Vec<Vec<GroupRef>> = Vec::with_capacity(element_count);
    // `src/frd.c`: composite shell layers are appended after the largest
    // element id (`nemax++` for every layer).
    let mut composite_next = model
        .elements
        .iter()
        .map(|element| element.id)
        .max()
        .unwrap_or(0)
        + 1;

    for (index, element) in model.elements.iter().enumerate() {
        let mut group = Vec::new();
        match element_kind(&element.etype) {
            Some(kind) => {
                let expansion = expansion.as_ref().expect("1-D/2-D element has expansion");
                let layers = if kind.is_beam() {
                    0
                } else {
                    composite_shell_layers(&tables, model, index)
                };
                if layers > 1 {
                    element_slot[index] = Some(elements.len());
                    for layer in 0..layers {
                        let nodes = expansion.connectivity_layer(
                            model,
                            index,
                            kind,
                            3 * (layer as i32 + 1),
                        );
                        used.mark_generated_ids(&nodes, first_generated_id);
                        elements.push(OutElement {
                            id: composite_next,
                            code: kind.code(),
                            nodes,
                            material: layer_material_number(
                                model,
                                index,
                                layer,
                                &tables,
                                &material_names,
                            ),
                            source: index,
                        });
                        composite_next += 1;
                    }
                    group.reserve(element.nodes.len());
                    for local in 0..element.nodes.len() {
                        group.push(GroupRef {
                            base: expansion.base_of(index, local) + 3,
                            count: 3 * layers,
                        });
                    }
                } else {
                    let nodes = expansion.connectivity(model, index, kind);
                    used.mark_generated_ids(&nodes, first_generated_id);
                    element_slot[index] = Some(elements.len());
                    group.reserve(element.nodes.len());
                    for local in 0..element.nodes.len() {
                        let base = expansion.base_of(index, local);
                        let reference = if kind.is_beam() {
                            match kind {
                                ExpandedKind::Beam8 { .. } => GroupRef { base, count: 4 },
                                ExpandedKind::Beam20 { .. } if local == 1 => {
                                    GroupRef { base, count: 4 }
                                }
                                ExpandedKind::Beam20 { .. } => GroupRef { base, count: 8 },
                                _ => GroupRef { base, count: 3 },
                            }
                        } else {
                            GroupRef { base, count: 3 }
                        };
                        group.push(reference);
                    }
                    elements.push(OutElement {
                        id: element.id,
                        code: kind.code(),
                        nodes,
                        material: material_number(model, index, &tables, &material_names),
                        source: index,
                    });
                }
            }
            None => {
                // Point elements (`src/frd.c` lines 495-518 and 720-744):
                // a two-node spring/dashpot/gap element is a type 11 record;
                // `SPRING1`, `MASS` and `DCOUP3D` are not stored as
                // elements, but their nodes still belong to the output mesh
                // (`co` is written for every node with `inum != 0`).
                if let Some((code, local)) = point_element(&element.etype) {
                    let mut nodes = Vec::with_capacity(local.len());
                    for &j in local {
                        if let Some(&n) = element.nodes.get(j)
                            && let Some(node) = model.nodes.get(n)
                        {
                            nodes.push(node.id);
                            used.mark_source(n);
                        }
                    }
                    element_slot[index] = Some(elements.len());
                    group.reserve(nodes.len());
                    for &id in &nodes {
                        group.push(GroupRef {
                            base: id,
                            count: 1,
                        });
                    }
                    elements.push(OutElement {
                        id: element.id,
                        code,
                        nodes,
                        material: material_number(model, index, &tables, &material_names),
                        source: index,
                    });
                } else if is_unstored_point(&element.etype) {
                    for &n in &element.nodes {
                        if n < model.nodes.len() {
                            used.mark_source(n);
                        }
                    }
                } else {
                    // Network `D` elements stay one-dimensional even in 3-D
                    // output mode: `src/frd.c` writes them as type 11/12 records
                    // (the three-dimensional channel section goes to the
                    // separate `.net.frd` of `src/frdnet.f`).
                    let network = element.etype == ElementType::D;
                    let (code, nodes) = if network {
                        let Some((code, local)) =
                            compact_element(&element.etype, &element.nodes)
                        else {
                            groups.push(group);
                            continue;
                        };
                        let mut nodes = Vec::with_capacity(local.len());
                        for &j in local {
                            if let Some(&n) = element.nodes.get(j)
                                && let Some(node) = model.nodes.get(n)
                            {
                                nodes.push(node.id);
                                used.mark_source(n);
                            }
                        }
                        (code, nodes)
                    } else {
                        let Some(code) = solid_code(&element.etype) else {
                            groups.push(group);
                            continue;
                        };
                        let mut nodes = Vec::with_capacity(element.nodes.len());
                        for &n in &element.nodes {
                            if let Some(node) = model.nodes.get(n) {
                                nodes.push(node.id);
                                used.mark_source(n);
                            }
                        }
                        (code, reorder_solid(&element.etype, nodes))
                    };
                    element_slot[index] = Some(elements.len());
                    group.reserve(element.nodes.len());
                    for &n in &element.nodes {
                        group.push(match model.nodes.get(n) {
                            Some(node) => GroupRef {
                                base: node.id,
                                count: 1,
                            },
                            None => GroupRef { base: 0, count: 0 },
                        });
                    }
                    elements.push(OutElement {
                        id: element.id,
                        code,
                        nodes,
                        material: material_number(model, index, &tables, &material_names),
                        source: index,
                    });
                }
            }
        }
        groups.push(group);
    }

    let mut nodes: Vec<OutNode> = Vec::with_capacity(
        used.source.iter().filter(|&&flag| flag).count()
            + used.generated.iter().filter(|&&flag| flag).count(),
    );
    if let Some(expansion) = &expansion {
        for (offset, &flag) in used.generated.iter().enumerate() {
            if flag {
                let node = &expansion.generated[offset];
                nodes.push(OutNode {
                    id: expansion.first_generated_id + offset as i32,
                    x: node.x,
                    owner: node.owner,
                });
            }
        }
    }
    for (owner, (node, &flag)) in model.nodes.iter().zip(&used.source).enumerate() {
        if flag {
            nodes.push(OutNode {
                id: node.id,
                x: node.x,
                owner,
            });
        }
    }
    nodes.sort_by_key(|node| node.id);
    // CalculiX stores element `i` at index `i` (`ipkon`), so the `.frd` lists
    // the elements in ascending id order even when the deck defines them out
    // of order (`test/disconnect.inp`).
    elements.sort_by_key(|element| element.id);
    for slot in element_slot.iter_mut().flatten() {
        *slot = 0;
    }
    for (index, element) in elements.iter().enumerate() {
        element_slot[element.source] = Some(index);
    }

    OutputMesh {
        nodes,
        elements,
        groups,
        element_slot,
    }
}

/// Compact id-based "used node" bitset: source nodes are tracked by model
/// index and generated nodes by their offset from `first_generated_id`.
struct UsedNodes {
    source: Vec<bool>,
    generated: Vec<bool>,
}

impl UsedNodes {
    fn new(source_len: usize, generated_len: usize) -> Self {
        Self {
            source: vec![false; source_len],
            generated: vec![false; generated_len],
        }
    }

    fn mark_source(&mut self, node: usize) {
        if let Some(slot) = self.source.get_mut(node) {
            *slot = true;
        }
    }

    fn mark_generated_ids(&mut self, ids: &[i32], first_generated_id: i32) {
        for &id in ids {
            let offset = i64::from(id) - i64::from(first_generated_id);
            if offset >= 0
                && let Some(slot) = self.generated.get_mut(offset as usize)
            {
                *slot = true;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Element classification
// ---------------------------------------------------------------------------

/// Shape of the expanded volume element of a 1-D/2-D source element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExpandedKind {
    /// 6-node wedge (two triangles).
    Wedge6,
    /// 8-node brick (two quads).
    Hex8,
    /// 15-node wedge.
    Wedge15,
    /// 20-node brick.
    Hex20,
    /// Beam/truss with two source nodes (an 8-node brick).
    Beam8 { circular: bool },
    /// Beam/truss with three source nodes (a 20-node brick).
    Beam20 { circular: bool },
}

impl ExpandedKind {
    /// FRD element type code (`src/frd.c`, 3-D branch).
    pub fn code(self) -> u8 {
        match self {
            ExpandedKind::Wedge6 => 2,
            ExpandedKind::Hex8 | ExpandedKind::Beam8 { .. } => 1,
            ExpandedKind::Wedge15 => 5,
            ExpandedKind::Hex20 | ExpandedKind::Beam20 { .. } => 4,
        }
    }

    fn is_beam(self) -> bool {
        matches!(
            self,
            ExpandedKind::Beam8 { .. } | ExpandedKind::Beam20 { .. }
        )
    }

    fn corners(self) -> usize {
        match self {
            ExpandedKind::Wedge6 | ExpandedKind::Wedge15 => 3,
            ExpandedKind::Hex8 | ExpandedKind::Hex20 => 4,
            ExpandedKind::Beam8 { .. } => 2,
            ExpandedKind::Beam20 { .. } => 3,
        }
    }
}

/// Expanded kind of a 1-D/2-D element, `None` for solids and point elements.
pub fn element_kind(etype: &ElementType) -> Option<ExpandedKind> {
    use ElementType::*;
    Some(match *etype {
        CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3 => ExpandedKind::Wedge6,
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | S4 | S4R | M3D4 | M3D4R | M2D4 => {
            ExpandedKind::Hex8
        }
        CPS6 | CPE6 | CAX6 | S6 | M3D6 => ExpandedKind::Wedge15,
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | S8 | S8R | M3D8 | M3D8R => ExpandedKind::Hex20,
        B21 | B31 | B31R | T2D2 | T3D2 => ExpandedKind::Beam8 { circular: false },
        B22 | B32 | B32R | T3D3 => ExpandedKind::Beam20 { circular: false },
        _ => return None,
    })
}

/// CGX midside-node ordering of the 15/20-node bricks (`src/frd.c`),
/// applied in place (no second connectivity allocation).
fn reorder_solid(etype: &ElementType, mut kon: Vec<i32>) -> Vec<i32> {
    match etype {
        ElementType::C3D15 if kon.len() >= 15 => {
            let mut src = [0i32; 15];
            src.copy_from_slice(&kon[..15]);
            kon[..9].copy_from_slice(&src[0..9]);
            kon[9] = src[12];
            kon[10..12].copy_from_slice(&src[13..15]);
            kon[12..15].copy_from_slice(&src[9..12]);
        }
        ElementType::C3D20 | ElementType::C3D20R if kon.len() >= 20 => {
            let mut src = [0i32; 20];
            src.copy_from_slice(&kon[..20]);
            kon[..10].copy_from_slice(&src[0..10]);
            kon[10] = src[10];
            kon[11] = src[11];
            kon[12..15].copy_from_slice(&src[16..19]);
            kon[15] = src[19];
            kon[16..20].copy_from_slice(&src[12..16]);
        }
        _ => {}
    }
    kon
}

/// FRD type code of a solid element (`src/frd.c`, 3-D branch).
fn solid_code(etype: &ElementType) -> Option<u8> {
    use ElementType::*;
    Some(match *etype {
        C3D8 | C3D8R | C3D8I => 1,
        C3D6 => 2,
        C3D4 => 3,
        C3D20 | C3D20R => 4,
        C3D15 => 5,
        C3D10 => 6,
        F3D8 | F3D8R => 1,
        F3D6 => 2,
        F3D4 => 3,
        _ => return None,
    })
}

const IDENTITY_2: [usize; 2] = [0, 1];
const IDENTITY_3: [usize; 3] = [0, 1, 2];
const IDENTITY_4: [usize; 4] = [0, 1, 2, 3];
const IDENTITY_6: [usize; 6] = [0, 1, 2, 3, 4, 5];
const IDENTITY_8: [usize; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
const IDENTITY_10: [usize; 10] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
const IDENTITY_15: [usize; 15] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14];
const IDENTITY_20: [usize; 20] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
];
const REVERSED_3: [usize; 3] = [0, 2, 1];
const NETWORK_TWO_FIRST: [usize; 2] = [1, 2];
const NETWORK_TWO_LAST: [usize; 2] = [0, 1];

/// Compact (`OUTPUT=2D`) type code and local connectivity order.  The order is
/// a static table so the writer does not allocate a temporary `Vec` per
/// element.
fn compact_element(etype: &ElementType, nodes: &[usize]) -> Option<(u8, &'static [usize])> {
    use ElementType::*;
    Some(match *etype {
        C3D8 | C3D8R | C3D8I => (1, &IDENTITY_8),
        C3D6 => (2, &IDENTITY_6),
        C3D4 => (3, &IDENTITY_4),
        C3D20 | C3D20R => (4, &IDENTITY_20),
        C3D15 => (5, &IDENTITY_15),
        C3D10 => (6, &IDENTITY_10),
        // `src/frd.c`: two-node beams keep their order, three-node beams are
        // written as `kon[indexe+20]`, `kon[indexe+22]`, `kon[indexe+21]`.
        T2D2 | T3D2 | B21 | B31 | B31R => (11, &IDENTITY_2),
        B22 | B32 | B32R | T3D3 => (12, &REVERSED_3),
        // `src/frd.c`: a network element with a zero connectivity entry is
        // written as its two real corner nodes; a genuine three-node network
        // element is written as `kon[0], kon[2], kon[1]`.
        D => {
            if nodes.first() == Some(&ccx_model::MISSING_NODE) {
                (11, &NETWORK_TWO_FIRST)
            } else if nodes.get(2) == Some(&ccx_model::MISSING_NODE) {
                (11, &NETWORK_TWO_LAST)
            } else {
                (12, &REVERSED_3)
            }
        }
        CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3 => (7, &IDENTITY_3),
        CPS6 | CPE6 | CAX6 | S6 | M3D6 => (8, &IDENTITY_6),
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | S4 | S4R | M3D4 | M3D4R | M2D4 => {
            (9, &IDENTITY_4)
        }
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | S8 | S8R | M3D8 | M3D8R => {
            (10, &IDENTITY_8)
        }
        // CFD bricks keep their connectivity (no CGX reordering; there are
        // no midside nodes in the `F3D*` family).
        F3D8 | F3D8R => (1, &IDENTITY_8),
        F3D6 => (2, &IDENTITY_6),
        F3D4 => (3, &IDENTITY_4),
        SPRING1 | SPRING2 | SPRINGA | MASS | DASHPOTA | GAPUNI | DCOUP3D | Unsupported(_) => {
            return None;
        }
    })
}

fn material_number(
    model: &Model,
    element: usize,
    index: &ModelIndex,
    names: &[String],
) -> usize {
    if let Some(index) = point_material_index(model, element, names) {
        return index;
    }
    index
        .material_of(element)
        .map(|material| material + 1)
        .unwrap_or(0)
}

/// Number of composite shell layers of an element (`0` when it is not a
/// composite shell).
fn composite_shell_layers(index: &ModelIndex, model: &Model, element: usize) -> usize {
    let Some(section) = index.section(model, element) else {
        return 0;
    };
    match section {
        Section::Shell { layers, .. } if layers.len() > 1 => layers.len(),
        _ => 0,
    }
}

/// 1-based material number of one composite layer (`frd.c` writes
/// `ielmat[i*mi(3)+k]`).
fn layer_material_number(
    model: &Model,
    element: usize,
    layer: usize,
    index: &ModelIndex,
    names: &[String],
) -> usize {
    let Some(section) = index.section(model, element) else {
        return 0;
    };
    match section {
        Section::Shell { layers, .. } => {
            layers.get(layer).map(|data| data.material + 1).unwrap_or(0)
        }
        _ => material_number(model, element, index, names),
    }
}

/// Name CalculiX gives a point element's implicit material (`springs.f`
/// line 66, `dashpots.f` line 63, `masss.f` line 56).
fn point_material_name(etype: &ElementType) -> Option<&'static str> {
    use ElementType::*;
    match etype {
        SPRING1 | SPRING2 | SPRINGA => Some("SPRING"),
        MASS => Some("MASS"),
        DASHPOTA => Some("DASHPOT"),
        GAPUNI => Some("GAP"),
        _ => None,
    }
}

/// Material names written by `frd.c` (`1UMAT` records).
///
/// `*MATERIAL` entries come first (parser order), followed by the implicit
/// `SPRING`/`MASS`/`DASHPOT` materials in element order.  This reproduces
/// `dashpot5.frd.ref` (`EL`, `SPRING`, `DASHPOT`) and `dashpot6.frd.ref`
/// (`EL`, `SPRING`), even though the deck lists `*SPRING` before
/// `*MATERIAL`.
pub(crate) fn output_material_names(model: &Model) -> Vec<String> {
    let mut names: Vec<String> = model
        .materials
        .iter()
        .map(|material| material.name.clone())
        .collect();
    for element in &model.elements {
        let Some(name) = point_material_name(&element.etype) else {
            continue;
        };
        if !names.iter().any(|existing| existing == name) {
            names.push(name.to_string());
        }
    }
    // Contact interactions are stored as additional materials in CalculiX
    // (`matname`); `contact18.frd.ref` has `1UMAT 2SI1` after the solid
    // material.
    for interaction in &model.interactions {
        if !interaction.name.is_empty()
            && !names.iter().any(|existing| existing == &interaction.name)
        {
            names.push(interaction.name.clone());
        }
    }
    names
}

/// 1-based material number of a point element, or `None` for other families.
fn point_material_index(model: &Model, element: usize, names: &[String]) -> Option<usize> {
    let etype = &model.elements.get(element)?.etype;
    let name = point_material_name(etype)?;
    names
        .iter()
        .position(|existing| existing == name)
        .map(|index| index + 1)
}

/// Two-node point element stored by `src/frd.c`: FRD type code and local
/// connectivity.  `SPRING1`, `MASS` and `DCOUP3D` are skipped there.
fn point_element(etype: &ElementType) -> Option<(u8, &'static [usize])> {
    use ElementType::*;
    match etype {
        SPRING2 | SPRINGA | DASHPOTA | GAPUNI => Some((11, &IDENTITY_2)),
        _ => None,
    }
}

/// Point elements that `src/frd.c` does not store, but whose nodes belong to
/// the output mesh.
fn is_unstored_point(etype: &ElementType) -> bool {
    use ElementType::*;
    matches!(etype, SPRING1 | MASS | DCOUP3D)
}

// ---------------------------------------------------------------------------
// Section data
// ---------------------------------------------------------------------------

/// One material layer of a composite shell section.
#[derive(Clone, Debug)]
struct LayerData {
    thickness: f64,
}

/// Per-element, per-local-node section data.
#[derive(Clone, Debug)]
struct NodeSection {
    thickness: [f64; 2],
    offset: [f64; 2],
    /// 8th character of `lakon` (`R`, `C`, `P`, `B`, `G`, `L`, `A`).
    section_char: u8,
    /// Through-thickness total (plane/shell/membrane); equals
    /// `thickness[0]` for beams and trusses and the fixed 2° sector for CAX.
    total: f64,
    /// Composite shell layers (empty for single-layer sections, avoiding one
    /// heap allocation per element node).
    layers: Vec<LayerData>,
}

impl Default for NodeSection {
    fn default() -> Self {
        Self {
            thickness: [1.0, 1.0],
            offset: [0.0, 0.0],
            section_char: b' ',
            total: 1.0,
            layers: Vec::new(),
        }
    }
}

static DEFAULT_NODE_SECTION: NodeSection = NodeSection {
    thickness: [1.0, 1.0],
    offset: [0.0, 0.0],
    section_char: b' ',
    total: 1.0,
    layers: Vec::new(),
};

fn node_section(
    model: &Model,
    index: &ModelIndex,
    element: usize,
    etype: &ElementType,
    node: usize,
    has_cax: bool,
) -> NodeSection {
    let family = etype.family();
    let Some(section) = index.section(model, element) else {
        return NodeSection::default();
    };
    let nodal = index.nodal_thickness_of(node);
    match section {
        Section::Solid { thickness, .. } => {
            if matches!(family, ElementFamily::Axisymmetric) {
                // `../src/solidsections.f` (axial=180) stores 2π/180 rad for
                // every CAX element; the value on the *SOLID SECTION line is
                // ignored (`doc/CalculiX.tex`).
                let angle = std::f64::consts::TAU / 180.0;
                return NodeSection {
                    thickness: [angle, angle],
                    offset: [0.0, 0.0],
                    section_char: b'A',
                    total: angle,
                    layers: Vec::new(),
                };
            }
            if matches!(family, ElementFamily::Truss) {
                let side = match thickness {
                    Some(value) if *value > 0.0 => value.sqrt(),
                    _ => 1.0,
                };
                return NodeSection {
                    thickness: [side, side],
                    offset: [0.0, 0.0],
                    section_char: b'R',
                    total: side,
                    layers: Vec::new(),
                };
            }
            let mut value = match thickness {
                Some(value) if *value > 0.0 => *value,
                _ => nodal.map_or(1.0, |t| t[0]),
            };
            if value <= 0.0 {
                value = 1.0;
            }
            // `../src/solidsections.f`: plane stress/strain thickness is
            // reduced by 180 when any axisymmetric element sets axial=180.
            let nodal_used = !matches!(thickness, Some(value) if *value > 0.0);
            if !nodal_used
                && has_cax
                && matches!(
                    family,
                    ElementFamily::PlaneStress | ElementFamily::PlaneStrain
                )
            {
                value /= 180.0;
            }
            NodeSection {
                thickness: [value, value],
                offset: [0.0, 0.0],
                section_char: b' ',
                total: value,
                layers: Vec::new(),
            }
        }
        Section::Beam {
            thickness,
            shape,
            offset,
            nodal_thickness,
            ..
        } => {
            let mut values = *thickness;
            if (*nodal_thickness || values[0] < 0.0)
                && let Some(nodal) = nodal
            {
                values = nodal;
            }
            NodeSection {
                thickness: values,
                offset: *offset,
                section_char: match shape {
                    Some(BeamShape::Circular { .. }) => b'C',
                    Some(BeamShape::Pipe { .. }) => b'P',
                    Some(BeamShape::Box { .. }) => b'B',
                    Some(BeamShape::General { .. }) => b'G',
                    _ => b'R',
                },
                total: values[0],
                layers: Vec::new(),
            }
        }
        Section::Shell { offset, layers, .. } | Section::Membrane { offset, layers, .. } => {
            if layers.len() > 1 {
                let total: f64 = layers.iter().map(|layer| layer.thickness).sum();
                return NodeSection {
                    thickness: [total, total],
                    offset: [*offset, 0.0],
                    section_char: b'L',
                    total,
                    layers: layers
                        .iter()
                        .map(|layer| LayerData {
                            thickness: layer.thickness,
                        })
                        .collect(),
                };
            }
            let value = shell_thickness(model, index, node, section);
            NodeSection {
                thickness: [value, value],
                offset: [*offset, 0.0],
                section_char: b'L',
                total: value,
                layers: Vec::new(),
            }
        }
        _ => NodeSection::default(),
    }
}

fn shell_thickness(model: &Model, index: &ModelIndex, node: usize, section: &Section) -> f64 {
    let (thickness, nodal_thickness, layers) = match section {
        Section::Shell {
            thickness,
            nodal_thickness,
            layers,
            ..
        }
        | Section::Membrane {
            thickness,
            nodal_thickness,
            layers,
            ..
        } => (*thickness, *nodal_thickness, layers),
        _ => return 1.0,
    };
    let _ = model;
    if (nodal_thickness || thickness < 0.0)
        && let Some(nodal) = index.nodal_thickness_of(node)
        && nodal[0] > 0.0
    {
        return nodal[0];
    }
    if thickness > 0.0 {
        return thickness;
    }
    let sum: f64 = layers.iter().map(|layer| layer.thickness).sum();
    if sum > 0.0 { sum } else { 1.0 }
}

// ---------------------------------------------------------------------------
// Node generation
// ---------------------------------------------------------------------------

struct GeneratedNode {
    x: [f64; 3],
    owner: usize,
}

struct Group {
    /// Id of the first generated node of the group.
    base: i32,
    /// `xnoref` of `src/gen3dnor.f` (beam 2-direction, shell normal).
    normal: [f64; 3],
    /// `xn1` of `src/gen3dnor.f` (beam 1-direction).
    direction1: [f64; 3],
    /// Composite shell group: `3 + 3·mi(3)` generated nodes.
    composite: bool,
}

struct Expansion {
    first_generated_id: i32,
    generated: Vec<GeneratedNode>,
    /// `groups[element][local]` = group index (empty for non-expanded
    /// elements).
    groups: Vec<Vec<Option<usize>>>,
    all_groups: Vec<Group>,
    kinds: Vec<Option<ExpandedKind>>,
    /// Per-element, per-node section data, only for 1-D/2-D elements.
    sections: Vec<Vec<NodeSection>>,
    /// Maximum number of composite shell layers (`mi(3)` of `gen3delem.f`).
    composite_layers: usize,
}

impl Expansion {
    fn build(model: &Model, model_index: &ModelIndex) -> Self {
        let n = model.nodes.len();
        // `elements.f` sets `iaxial=180` as soon as any CAX element appears;
        // `solidsections.f` then divides the plane-stress/strain thickness by
        // the same 180.
        let has_cax = model_index.has_axisymmetric();
        // `mi(3)`: the largest composite shell/membrane layer count.
        let composite_layers = model
            .sections
            .iter()
            .filter_map(|section| match section {
                Section::Shell { layers, .. } | Section::Membrane { layers, .. } => {
                    Some(layers.len().max(1))
                }
                _ => None,
            })
            .max()
            .unwrap_or(1)
            .max(1);
        let kinds: Vec<Option<ExpandedKind>> = model
            .elements
            .iter()
            .map(|e| element_kind(&e.etype))
            .collect();
        let element_count = model.elements.len();
        let mut groups = Vec::with_capacity(element_count);
        let mut sections = Vec::with_capacity(element_count);
        for (index, element) in model.elements.iter().enumerate() {
            if kinds[index].is_some() {
                groups.push(vec![None; element.nodes.len()]);
                let mut node_sections = Vec::with_capacity(element.nodes.len());
                for &node in &element.nodes {
                    node_sections.push(node_section(
                        model,
                        model_index,
                        index,
                        &element.etype,
                        node,
                        has_cax,
                    ));
                }
                sections.push(node_sections);
            } else {
                groups.push(Vec::new());
                sections.push(Vec::new());
            }
        }
        let has_beam = kinds
            .iter()
            .any(|kind| kind.is_some_and(ExpandedKind::is_beam));
        let generated_capacity = n.saturating_mul(if has_beam { 8 } else { 3 });
        let mut expansion = Expansion {
            first_generated_id: n as i32 + 1,
            generated: Vec::with_capacity(generated_capacity),
            groups,
            all_groups: Vec::with_capacity(n),
            kinds,
            sections,
            composite_layers,
        };

        // `iponoel2d`: incident 1-D/2-D elements per node, decreasing element
        // order (the linked list of `src/gen3delem.f` is prepended).  Store
        // the incidence in one CSR-style allocation instead of one `Vec` per
        // node; the entries are filled in increasing element order and read
        // in reverse, which reproduces the prepended list exactly.
        let mut counts = vec![0usize; n];
        for (index, element) in model.elements.iter().enumerate() {
            if expansion.kinds[index].is_none() {
                continue;
            }
            for &node in &element.nodes {
                if let Some(count) = counts.get_mut(node) {
                    *count += 1;
                }
            }
        }
        let mut offsets = Vec::with_capacity(n + 1);
        let mut total = 0usize;
        offsets.push(0);
        for &count in &counts {
            total += count;
            offsets.push(total);
        }
        let mut cursor = offsets[..n].to_vec();
        let mut incident = vec![(0usize, 0usize); total];
        for (index, element) in model.elements.iter().enumerate() {
            if expansion.kinds[index].is_none() {
                continue;
            }
            for (local, &node) in element.nodes.iter().enumerate() {
                if node < n {
                    let slot = cursor[node];
                    incident[slot] = (index, local);
                    cursor[node] = slot + 1;
                }
            }
        }

        let mut next_id = expansion.first_generated_id;
        let mut shells: Vec<(usize, usize)> = Vec::new();
        let mut beams: Vec<(usize, usize)> = Vec::new();
        let mut normals: Vec<[f64; 3]> = Vec::new();
        let mut tangents: Vec<[f64; 3]> = Vec::new();
        let mut user_normal: Vec<bool> = Vec::new();
        let mut pending: Vec<usize> = Vec::new();
        let mut members: Vec<usize> = Vec::new();

        for node in 0..n {
            let start = offsets[node];
            let end = offsets[node + 1];
            if start == end {
                continue;
            }
            shells.clear();
            beams.clear();
            // Reverse iteration yields decreasing element order.
            for &(element, local) in incident[start..end].iter().rev() {
                let kind = expansion.kinds[element].expect("1d/2d element");
                if kind.is_beam() {
                    beams.push((element, local));
                } else {
                    shells.push((element, local));
                }
            }

            let mut nnor = 0u8;
            let mut group_count = 0usize;
            // `ndepnodes` of `src/gen3dnor.f`: nodes tied to the knot MPC.
            let mut dependent_nodes = 0usize;

            // --- plane / shell / membrane normals --------------------------
            if !shells.is_empty() {
                normals.clear();
                normals.reserve(shells.len());
                for &(element, local) in &shells {
                    normals.push(plane_normal(model, element, local));
                    if matches!(
                        model.elements[element].etype.family(),
                        ElementFamily::Shell | ElementFamily::Membrane
                    ) {
                        nnor = nnor.max(1);
                    }
                }
                pending.clear();
                pending.extend(0..shells.len());
                while !pending.is_empty() {
                    let mut jact = pending[0];
                    for &j in &pending[1..] {
                        if model.elements[shells[j].0].id
                            < model.elements[shells[jact].0].id
                        {
                            jact = j;
                        }
                    }
                    let reference = normals[jact];
                    let (section_element, section_local) = shells[jact];
                    let section = expansion.section_ref(section_element, section_local);
                    let section_thickness = section.thickness[0];
                    let section_offset = section.offset[0];
                    members.clear();
                    pending.retain(|&j| {
                        let dot = dot(normals[j], reference);
                        let (other_element, other_local) = shells[j];
                        let other = expansion.section_ref(other_element, other_local);
                        let a = &model.elements[shells[j].0].etype;
                        let b = &model.elements[shells[jact].0].etype;
                        let same_kind = a.name().as_bytes().get(..3)
                            == b.name().as_bytes().get(..3)
                            || (matches!(a.family(), ElementFamily::Shell)
                                && matches!(b.family(), ElementFamily::Shell));
                        // `gen3dnor.f` never merges membrane normals: every
                        // incident M3D* element keeps its own 3-node group.
                        let merge = j == jact
                            || (dot > 0.939_693
                                && (other.thickness[0] - section_thickness).abs() < 1.0e-10
                                && (other.offset[0] - section_offset).abs() < 1.0e-10
                                && !matches!(a.family(), ElementFamily::Membrane)
                                && !matches!(b.family(), ElementFamily::Membrane)
                                && same_kind);
                        let both_shell = matches!(a.family(), ElementFamily::Shell)
                            && matches!(b.family(), ElementFamily::Shell);
                        let coplanar = (0.939_693..0.999_962).contains(&dot)
                            || (dot < 0.939_693 && dot > -0.999_962 && both_shell);
                        if coplanar {
                            nnor = nnor.max(2);
                        }
                        if merge {
                            members.push(j);
                            false
                        } else {
                            true
                        }
                    });
                    let mut mean = [0.0; 3];
                    for &j in &members {
                        for c in 0..3 {
                            mean[c] += normals[j][c];
                        }
                    }
                    let normal = normalize(mean).unwrap_or(reference);
                    let composite = members.iter().any(|&j| {
                        let (element, _) = shells[j];
                        matches!(
                            model.elements[element].etype.family(),
                            ElementFamily::Shell
                        ) && expansion.sections[element]
                            .iter()
                            .any(|section| section.layers.len() > 1)
                    });
                    let node_count = if composite {
                        3 + 3 * expansion.composite_layers
                    } else {
                        3
                    };
                    let index = expansion.push_group(Group {
                        base: next_id,
                        normal,
                        direction1: [0.0; 3],
                        composite,
                    });
                    for &j in &members {
                        let (element, local) = shells[j];
                        expansion.set_group_local(element, local, index);
                    }
                    dependent_nodes += match model.elements[shells[jact].0].etype.family() {
                        ElementFamily::Shell => 3,
                        ElementFamily::Membrane => 0,
                        _ => 1,
                    };
                    for _ in 0..node_count {
                        expansion.generated.push(GeneratedNode {
                            x: [0.0; 3],
                            owner: node,
                        });
                    }
                    next_id += node_count as i32;
                    group_count += 1;
                }
            }

            // --- beam / truss normals -------------------------------------
            if !beams.is_empty() {
                tangents.clear();
                tangents.reserve(beams.len());
                normals.clear();
                normals.reserve(beams.len());
                user_normal.clear();
                user_normal.reserve(beams.len());
                let mut any_beam = false;
                for &(element, local) in &beams {
                    let (tangent, normal, fixed) =
                        beam_normal(model, model_index, element, local);
                    if matches!(model.elements[element].etype.family(), ElementFamily::Beam) {
                        any_beam = true;
                    }
                    tangents.push(tangent);
                    normals.push(normal);
                    user_normal.push(fixed);
                }
                if any_beam {
                    nnor = 2;
                }
                pending.clear();
                pending.extend(0..beams.len());
                while !pending.is_empty() {
                    let jact = pending
                        .iter()
                        .copied()
                        .find(|&j| user_normal[j])
                        .unwrap_or_else(|| {
                            let mut best = pending[0];
                            for &j in &pending[1..] {
                                if model.elements[beams[j].0].id
                                    < model.elements[beams[best].0].id
                                {
                                    best = j;
                                }
                            }
                            best
                        });
                    let reference = normals[jact];
                    let reference_tangent = tangents[jact];
                    let (beam_element, beam_local) = beams[jact];
                    let section = expansion.section_ref(beam_element, beam_local);
                    let section_char = section.section_char;
                    let section_thickness = section.thickness;
                    let section_offset = section.offset;
                    let is_truss = matches!(
                        model.elements[beam_element].etype.family(),
                        ElementFamily::Truss
                    );
                    let user = user_normal[jact];
                    members.clear();
                    pending.retain(|&j| {
                        let dot1 = dot(normals[j], reference);
                        let dot2 = dot(tangents[j], reference_tangent);
                        let (other_element, other_local) = beams[j];
                        let other = expansion.section_ref(other_element, other_local);
                        let a = &model.elements[beams[j].0].etype;
                        let b = &model.elements[beams[jact].0].etype;
                        let both_beam = matches!(a.family(), ElementFamily::Beam)
                            && matches!(b.family(), ElementFamily::Beam);
                        let merge = j == jact
                            || (both_beam
                                && dot1 > 0.939_693
                                && dot2 > 0.939_693
                                && other.section_char == section_char
                                && (other.thickness[0] - section_thickness[0]).abs() < 1.0e-10
                                && (other.thickness[1] - section_thickness[1]).abs() < 1.0e-10
                                && (other.offset[0] - section_offset[0]).abs() < 1.0e-10
                                && (other.offset[1] - section_offset[1]).abs() < 1.0e-10)
                            || (user
                                && user_normal[j]
                                && dot1 > 0.999_962
                                && dot2 > 0.999_962);
                        if merge {
                            members.push(j);
                            false
                        } else {
                            true
                        }
                    });
                    let mut mean_normal = [0.0; 3];
                    let mut mean_tangent = [0.0; 3];
                    for &j in &members {
                        for c in 0..3 {
                            mean_normal[c] += normals[j][c];
                            mean_tangent[c] += tangents[j][c];
                        }
                    }
                    let tangent = if user {
                        reference_tangent
                    } else {
                        normalize(mean_tangent).unwrap_or(reference_tangent)
                    };
                    let mut normal = normalize(mean_normal).unwrap_or(reference);
                    if !user {
                        let d = dot(normal, tangent);
                        for c in 0..3 {
                            normal[c] -= d * tangent[c];
                        }
                        normal = normalize(normal).unwrap_or(reference);
                    }
                    // `xn1 = xnoref x xta` (`src/gen3dnor.f`).
                    let direction1 = normalize(cross(normal, tangent)).unwrap_or([1.0, 0.0, 0.0]);
                    let index = expansion.push_group(Group {
                        base: next_id,
                        normal,
                        direction1,
                        composite: false,
                    });
                    for &j in &members {
                        let (element, local) = beams[j];
                        expansion.set_group_local(element, local, index);
                    }
                    if !is_truss {
                        dependent_nodes += 8;
                    }
                    for _ in 0..8 {
                        expansion.generated.push(GeneratedNode {
                            x: [0.0; 3],
                            owner: node,
                        });
                    }
                    next_id += 8;
                    if is_truss {
                        // `src/gen3dtruss.f` -> `src/usermpc.f`: one extra node
                        // for the mean-rotation MPC.
                        expansion.generated.push(GeneratedNode {
                            x: tangent,
                            owner: node,
                        });
                        next_id += 1;
                    }
                    group_count += 1;
                }
            }

            if group_count > 1 && nnor != 0 {
                // `src/gen3dnor.f`: the rotational node and the expansion
                // node, then one `ispcnode` per dependent node created by
                // `src/knotmpc.f`.
                for _ in 0..(2 + dependent_nodes) {
                    expansion.generated.push(GeneratedNode {
                        x: model.nodes[node].x,
                        owner: node,
                    });
                    next_id += 1;
                }
            }
        }

        expansion.fill_coordinates(model);
        expansion
    }

    fn push_group(&mut self, group: Group) -> usize {
        self.all_groups.push(group);
        self.all_groups.len() - 1
    }

    fn set_group_local(&mut self, element: usize, local: usize, group: usize) {
        if let Some(slot) = self.groups[element].get_mut(local) {
            *slot = Some(group);
        }
    }

    fn section_ref(&self, element: usize, local: usize) -> &NodeSection {
        self.sections
            .get(element)
            .and_then(|list| list.get(local))
            .unwrap_or(&DEFAULT_NODE_SECTION)
    }

    fn fill_coordinates(&mut self, model: &Model) {
        for (index, element) in model.elements.iter().enumerate() {
            let Some(kind) = self.kinds[index] else {
                continue;
            };
            for (local, &node_index) in element.nodes.iter().enumerate() {
                let Some(group_index) = self.groups[index].get(local).copied().flatten() else {
                    continue;
                };
                let section = &self.sections[index][local];
                let base = self.all_groups[group_index].base;
                let Ok(offset) = usize::try_from(base - self.first_generated_id) else {
                    continue;
                };
                let x = model.nodes[node_index].x;
                let normal = self.all_groups[group_index].normal;
                match kind {
                    ExpandedKind::Wedge6
                    | ExpandedKind::Hex8
                    | ExpandedKind::Wedge15
                    | ExpandedKind::Hex20 => {
                        let composite = self.all_groups[group_index].composite
                            && matches!(element.etype.family(), ElementFamily::Shell)
                            && section.layers.len() > 1;
                        if matches!(element.etype.family(), ElementFamily::Axisymmetric) {
                            let angle = section.thickness[0];
                            let dc = (angle / 2.0).cos();
                            let ds = (angle / 2.0).sin();
                            let coordinates = [
                                [x[0] * dc, x[1], -x[0] * ds],
                                [x[0], x[1], 0.0],
                                [x[0] * dc, x[1], x[0] * ds],
                            ];
                            for (k, value) in coordinates.into_iter().enumerate() {
                                if let Some(generated) = self.generated.get_mut(offset + k) {
                                    generated.x = value;
                                }
                            }
                        } else if composite {
                            // `gen3dfrom2d.f`: one `3`-node block per layer,
                            // at `3·(layer+1)` from the group base.  The first
                            // three nodes (`gen3dnor.f`) stay unused.
                            let total = section.total;
                            let layer_offset = section.offset[0];
                            let mut accumulated = 0.0;
                            for (layer, data) in section.layers.iter().enumerate() {
                                let layer_base = offset + 3 * (layer + 1);
                                let face1 = add(
                                    x,
                                    scale(normal, accumulated - total * (0.5 + layer_offset)),
                                );
                                let middle = add(
                                    x,
                                    scale(
                                        normal,
                                        accumulated + data.thickness / 2.0
                                            - total * (0.5 + layer_offset),
                                    ),
                                );
                                let face2 = add(
                                    x,
                                    scale(
                                        normal,
                                        accumulated + data.thickness - total * (0.5 + layer_offset),
                                    ),
                                );
                                for (k, value) in [face1, middle, face2].into_iter().enumerate() {
                                    if let Some(generated) = self.generated.get_mut(layer_base + k)
                                    {
                                        generated.x = value;
                                    }
                                }
                                accumulated += data.thickness;
                            }
                        } else {
                            let thickness = section.thickness[0];
                            let coordinates = [
                                sub(x, scale(normal, thickness * (0.5 + section.offset[0]))),
                                sub(x, scale(normal, thickness * section.offset[0])),
                                add(x, scale(normal, thickness * (0.5 - section.offset[0]))),
                            ];
                            for (k, value) in coordinates.into_iter().enumerate() {
                                if let Some(generated) = self.generated.get_mut(offset + k) {
                                    generated.x = value;
                                }
                            }
                        }
                    }
                    ExpandedKind::Beam8 { circular } | ExpandedKind::Beam20 { circular } => {
                        let group = &self.all_groups[group_index];
                        let n1 = group.direction1;
                        let n2 = group.normal;
                        let sc = 0.5 / 2.0_f64.sqrt();
                        // `src/gen3dfrom1d.f`: the four corners use `sc` for a
                        // circular section, the midside nodes always use `0.5`.
                        let half = if circular { sc } else { 0.5 };
                        let t1 = section.thickness[0];
                        let t2 = section.thickness[1];
                        let o1 = section.offset[0];
                        let o2 = section.offset[1];
                        let values = [
                            add(
                                sub(x, scale(n1, t1 * (half + o1))),
                                scale(n2, t2 * (half - o2)),
                            ),
                            sub(
                                sub(x, scale(n1, t1 * (half + o1))),
                                scale(n2, t2 * (half + o2)),
                            ),
                            sub(
                                add(x, scale(n1, t1 * (half - o1))),
                                scale(n2, t2 * (half + o2)),
                            ),
                            add(
                                add(x, scale(n1, t1 * (half - o1))),
                                scale(n2, t2 * (half - o2)),
                            ),
                            sub(sub(x, scale(n1, t1 * (0.5 + o1))), scale(n2, t2 * o2)),
                            sub(sub(x, scale(n1, t1 * o1)), scale(n2, t2 * (0.5 + o2))),
                            sub(add(x, scale(n1, t1 * (0.5 - o1))), scale(n2, t2 * o2)),
                            add(sub(x, scale(n1, t1 * o1)), scale(n2, t2 * (0.5 - o2))),
                        ];
                        for (k, value) in values.into_iter().enumerate() {
                            if let Some(generated) = self.generated.get_mut(offset + k) {
                                generated.x = value;
                            }
                        }
                    }
                }
            }
        }
    }

    /// Base node id of the group of element `index`, local node `j`.
    fn base_of(&self, index: usize, j: usize) -> i32 {
        self.groups[index][j]
            .map(|group| self.all_groups[group].base)
            .unwrap_or(self.first_generated_id)
    }

    /// FRD connectivity of element `index` (already reordered like
    /// `src/frd.c`).
    fn connectivity(&self, model: &Model, index: usize, kind: ExpandedKind) -> Vec<i32> {
        self.connectivity_layer(model, index, kind, 0)
    }

    /// FRD connectivity of one composite layer (`node_offset` is
    /// `3·(layer+1)`; `gen3dfrom2d.f` reserves three nodes before the first
    /// layer block) or of the single layer of a non-composite element.
    fn connectivity_layer(
        &self,
        _model: &Model,
        index: usize,
        kind: ExpandedKind,
        node_offset: i32,
    ) -> Vec<i32> {
        let base_of = |local: usize| self.base_of(index, local) + node_offset;
        if !kind.is_beam() {
            let nedge = kind.corners();
            let total = match kind {
                ExpandedKind::Wedge6 => 6,
                ExpandedKind::Hex8 => 8,
                ExpandedKind::Wedge15 => 15,
                _ => 20,
            };
            let mut kon = [0i32; 20];
            for k in 0..nedge {
                let base = base_of(k);
                kon[k] = base;
                kon[nedge + k] = base + 2;
            }
            if matches!(kind, ExpandedKind::Wedge15 | ExpandedKind::Hex20) {
                for k in nedge..2 * nedge {
                    let base = base_of(k);
                    kon[nedge + k] = base;
                    kon[2 * nedge + k] = base + 2;
                }
                for k in 0..nedge {
                    kon[4 * nedge + k] = base_of(k) + 1;
                }
            }
            match kind {
                ExpandedKind::Wedge15 => {
                    let mut out = Vec::with_capacity(15);
                    out.extend_from_slice(&kon[0..9]);
                    out.push(kon[12]);
                    out.extend_from_slice(&kon[13..15]);
                    out.extend_from_slice(&kon[9..12]);
                    out
                }
                ExpandedKind::Hex20 => {
                    let mut out = Vec::with_capacity(20);
                    out.extend_from_slice(&kon[0..10]);
                    out.push(kon[10]);
                    out.push(kon[11]);
                    out.extend_from_slice(&kon[16..19]);
                    out.push(kon[19]);
                    out.extend_from_slice(&kon[12..16]);
                    out
                }
                _ => kon[..total].to_vec(),
            }
        } else {
            let n1 = self.base_of(index, 0);
            let n2 = self.base_of(index, 1);
            if !matches!(kind, ExpandedKind::Beam20 { .. }) {
                return vec![n1, n2, n2 + 1, n1 + 1, n1 + 3, n2 + 3, n2 + 2, n1 + 2];
            }
            let n3 = self.base_of(index, 2);
            // `gen3dfrom1d.f` lines 80-122: brick corners 2/3/6/7 use the
            // **third** axial station (`nodeb(*,nope)`), not the middle one.
            let mut kon = [0i32; 20];
            kon[0] = n1;
            kon[1] = n3;
            kon[2] = n3 + 1;
            kon[3] = n1 + 1;
            kon[4] = n1 + 3;
            kon[5] = n3 + 3;
            kon[6] = n3 + 2;
            kon[7] = n1 + 2;
            kon[8..20].copy_from_slice(&[
                n2,
                n3 + 4,
                n2 + 1,
                n1 + 4,
                n2 + 3,
                n3 + 6,
                n2 + 2,
                n1 + 6,
                n1 + 7,
                n3 + 7,
                n3 + 5,
                n1 + 5,
            ]);
            let mut out = Vec::with_capacity(20);
            out.extend_from_slice(&kon[0..10]);
            out.push(kon[10]);
            out.push(kon[11]);
            out.extend_from_slice(&kon[16..19]);
            out.push(kon[19]);
            out.extend_from_slice(&kon[12..16]);
            out
        }
    }
}

// ---------------------------------------------------------------------------
// Normals
// ---------------------------------------------------------------------------

/// Local reference coordinates (`coloc6`/`coloc8` in `src/gen3dnor.f`).
fn local_coordinates(etype: &ElementType, j: usize) -> Option<(f64, f64)> {
    use ElementType::*;
    let tri3 = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)];
    let tri6 = [
        (0.0, 0.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (0.5, 0.0),
        (0.5, 0.5),
        (0.0, 0.5),
    ];
    let quad4 = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let quad8 = [
        (-1.0, -1.0),
        (1.0, -1.0),
        (1.0, 1.0),
        (-1.0, 1.0),
        (0.0, -1.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (-1.0, 0.0),
    ];
    let table: &[(f64, f64)] = match *etype {
        CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3 => &tri3,
        CPS6 | CPE6 | CAX6 | S6 | M3D6 => &tri6,
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | S4 | S4R | M3D4 | M3D4R | M2D4 => &quad4,
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | S8 | S8R | M3D8 | M3D8R => &quad8,
        _ => return None,
    };
    table.get(j).copied()
}

/// Normal of a plane/shell element at a node, as `src/norshell*.f`.
fn plane_normal(model: &Model, element: usize, local: usize) -> [f64; 3] {
    let el = &model.elements[element];
    let Some((xi, et)) = local_coordinates(&el.etype, local) else {
        return [0.0, 0.0, 1.0];
    };
    let corner = match el.etype {
        ElementType::CPS3
        | ElementType::CPE3
        | ElementType::CAX3
        | ElementType::S3
        | ElementType::M3D3
        | ElementType::M2D3 => 3,
        ElementType::CPS6
        | ElementType::CPE6
        | ElementType::CAX6
        | ElementType::S6
        | ElementType::M3D6 => 6,
        ElementType::CPS4
        | ElementType::CPS4R
        | ElementType::CPE4
        | ElementType::CPE4R
        | ElementType::CAX4
        | ElementType::CAX4R
        | ElementType::S4
        | ElementType::S4R
        | ElementType::M3D4
        | ElementType::M3D4R
        | ElementType::M2D4 => 4,
        _ => 8,
    };
    let n = el.nodes.len().min(corner);
    let (dxi, deta) = shell_derivatives(n, xi, et);
    let mut xs = [[0.0; 2]; 3];
    for k in 0..n {
        let x = model.nodes[el.nodes[k]].x;
        let wx = dxi[k];
        let wy = deta[k];
        for (i, row) in xs.iter_mut().enumerate() {
            row[0] += x[i] * wx;
            row[1] += x[i] * wy;
        }
    }
    let normal = [
        xs[1][0] * xs[2][1] - xs[2][0] * xs[1][1],
        xs[0][1] * xs[2][0] - xs[2][1] * xs[0][0],
        xs[0][0] * xs[1][1] - xs[1][0] * xs[0][1],
    ];
    normalize(normal).unwrap_or([0.0, 0.0, 1.0])
}

/// Derivatives of the shape functions at `(xi, et)` (`norshell3/4/6/8.f`).
/// Fixed-size storage avoids two heap allocations per plane/shell node.
fn shell_derivatives(n: usize, xi: f64, et: f64) -> ([f64; 8], [f64; 8]) {
    let mut dxi = [0.0; 8];
    let mut deta = [0.0; 8];
    if n == 3 {
        // `src/norshell3.f`
        dxi[0] = -1.0;
        dxi[1] = 1.0;
        deta[0] = -1.0;
        deta[2] = 1.0;
    } else if n == 6 {
        // `src/norshell6.f`
        dxi[0] = 4.0 * xi + 4.0 * et - 3.0;
        dxi[1] = 4.0 * xi - 1.0;
        dxi[2] = 0.0;
        dxi[3] = -8.0 * xi - 4.0 * et + 4.0;
        dxi[4] = 4.0 * et;
        dxi[5] = -4.0 * et;
        deta[0] = 4.0 * xi + 4.0 * et - 3.0;
        deta[1] = 0.0;
        deta[2] = 4.0 * et - 1.0;
        deta[3] = -4.0 * xi;
        deta[4] = 4.0 * xi;
        deta[5] = -4.0 * xi - 8.0 * et + 4.0;
    } else if n == 4 {
        // `src/norshell4.f`
        dxi[0] = -(1.0 - et) / 4.0;
        dxi[1] = (1.0 - et) / 4.0;
        dxi[2] = (1.0 + et) / 4.0;
        dxi[3] = -(1.0 + et) / 4.0;
        deta[0] = -(1.0 - xi) / 4.0;
        deta[1] = -(1.0 + xi) / 4.0;
        deta[2] = (1.0 + xi) / 4.0;
        deta[3] = (1.0 - xi) / 4.0;
    } else {
        // `src/norshell8.f`
        dxi[0] = (1.0 - et) * (2.0 * xi + et) / 4.0;
        dxi[1] = (1.0 - et) * (2.0 * xi - et) / 4.0;
        dxi[2] = (1.0 + et) * (2.0 * xi + et) / 4.0;
        dxi[3] = (1.0 + et) * (2.0 * xi - et) / 4.0;
        dxi[4] = -xi * (1.0 - et);
        dxi[5] = (1.0 - et * et) / 2.0;
        dxi[6] = -xi * (1.0 + et);
        dxi[7] = -(1.0 - et * et) / 2.0;
        deta[0] = (1.0 - xi) * (2.0 * et + xi) / 4.0;
        deta[1] = (1.0 + xi) * (2.0 * et - xi) / 4.0;
        deta[2] = (1.0 + xi) * (2.0 * et + xi) / 4.0;
        deta[3] = (1.0 - xi) * (2.0 * et - xi) / 4.0;
        deta[4] = -(1.0 - xi * xi) / 2.0;
        deta[5] = -et * (1.0 + xi);
        deta[6] = (1.0 - xi * xi) / 2.0;
        deta[7] = -et * (1.0 - xi);
    }
    (dxi, deta)
}

/// Tangent, normal and "user normal" flag of a beam/truss at a local node
/// (`src/gen3dnor.f`, beam branch, with the truss 1-direction of
/// `src/solidsections.f`).
fn beam_normal(
    model: &Model,
    index: &ModelIndex,
    element: usize,
    local: usize,
) -> ([f64; 3], [f64; 3], bool) {
    let el = &model.elements[element];
    let tangent = if el.nodes.len() >= 3 {
        let xl = [
            model.nodes[el.nodes[0]].x,
            model.nodes[el.nodes[1]].x,
            model.nodes[el.nodes[2]].x,
        ];
        let xi = [-1.0, 0.0, 1.0][local.min(2)];
        let mut t = [0.0; 3];
        for c in 0..3 {
            t[c] = (xi - 0.5) * xl[0][c] - 2.0 * xi * xl[1][c] + (xi + 0.5) * xl[2][c];
        }
        t
    } else {
        let xl = [model.nodes[el.nodes[0]].x, model.nodes[el.nodes[1]].x];
        let mut t = [0.0; 3];
        for c in 0..3 {
            t[c] = (xl[1][c] - xl[0][c]) / 2.0;
        }
        t
    };
    let tangent = normalize(tangent).unwrap_or([0.0, 0.0, 1.0]);
    let user = index.section(model, element).and_then(|section| match section {
        Section::Beam { normal, .. } => *normal,
        _ => None,
    });
    if let Some(p) = user
        && let Some(p) = normalize(p)
    {
        // `src/gen3dnor.f`: the data line is direction 1 (`xn1`); the normal
        // is `xno = xta x xn1`.
        let normal = normalize(cross(tangent, p)).unwrap_or([1.0, 0.0, 0.0]);
        // `src/gen3dnor.f` only sets `ifi=1` when `xnor` holds two
        // directions; `*BEAM SECTION`/`*SOLID SECTION` store direction 1
        // only, so the normal stays "estimated".
        return (tangent, normal, false);
    }
    // For trusses `src/solidsections.f` stores a vector orthogonal to the
    // element chord as "direction 1"; beams without a `*BEAM SECTION` data
    // line use `(0,0,-1)` (`src/gen3dnor.f`).
    let direction1 = if matches!(el.etype.family(), ElementFamily::Truss) {
        let first = model.nodes[el.nodes[0]].x;
        let last = el
            .nodes
            .last()
            .map_or(first, |&node| model.nodes[node].x);
        truss_direction1(last, first)
    } else {
        [0.0, 0.0, -1.0]
    };
    let normal = normalize(cross(tangent, direction1)).unwrap_or([1.0, 0.0, 0.0]);
    (tangent, normal, false)
}

/// The orthogonal vector computed by `src/solidsections.f` for trusses.
fn truss_direction1(node2: [f64; 3], node1: [f64; 3]) -> [f64; 3] {
    let axis = normalize(sub(node2, node1)).unwrap_or([1.0, 0.0, 0.0]);
    let p = if axis[0].abs() > 0.57 {
        [-axis[2], 0.0, axis[0]]
    } else if axis[1].abs() > 0.57 {
        [axis[1], -axis[0], 0.0]
    } else {
        [0.0, axis[2], -axis[1]]
    };
    normalize(p).unwrap_or([0.0, 1.0, 0.0])
}

// ---------------------------------------------------------------------------
// Small vector helpers
// ---------------------------------------------------------------------------

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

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

fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    if n < 1.0e-12 {
        None
    } else {
        Some(scale(a, 1.0 / n))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Material, Section, Step};

    fn plane_model(etype: ElementType, nodes: &[[f64; 3]], thickness: f64) -> Model {
        let mut model = Model::new();
        for (index, x) in nodes.iter().enumerate() {
            model.add_node(index as i32 + 1, *x).unwrap();
        }
        model.materials.push(Material {
            name: "EL".into(),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: Some(thickness),
        });
        model
            .add_element(1, etype, (0..nodes.len()).collect())
            .unwrap();
        model
    }

    #[test]
    fn cpe4_expands_to_one_hex8_with_three_layers() {
        let model = plane_model(
            ElementType::CPE4,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            0.2,
        );
        let mesh = build_output_mesh(&model, true);
        // Three generated nodes per original node, but a linear expansion
        // only uses the bottom and top layer in its connectivity
        // (`src/gen3dfrom2d.f` stores `nodes(2,k)` for the knot geometry
        // only), so the `.frd` mesh has eight active nodes.
        assert_eq!(mesh.nodes.len(), 8);
        assert_eq!(mesh.elements.len(), 1);
        assert_eq!(mesh.elements[0].code, 1);
        assert_eq!(mesh.elements[0].nodes.len(), 8);
        let min = mesh
            .nodes
            .iter()
            .map(|node| node.x[2])
            .fold(f64::INFINITY, f64::min);
        let max = mesh
            .nodes
            .iter()
            .map(|node| node.x[2])
            .fold(f64::NEG_INFINITY, f64::max);
        assert!((min + 0.1).abs() < 1.0e-12);
        assert!((max - 0.1).abs() < 1.0e-12);
    }

    #[test]
    fn two_dimensional_output_keeps_the_original_nodes() {
        let model = plane_model(
            ElementType::CPE4,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            0.2,
        );
        let mesh = build_output_mesh(&model, false);
        assert_eq!(mesh.nodes.len(), 4);
        assert_eq!(mesh.elements[0].code, 9);
        assert_eq!(mesh.elements[0].nodes, vec![1, 2, 3, 4]);
        // One value per source node.
        assert_eq!(mesh.groups[0].len(), 4);
        assert!(mesh.groups[0].iter().all(|group| group.count == 1));
    }

    #[test]
    fn three_dimensional_output_follows_the_calculix_default() {
        // Plain plane element without OUTPUT=3D: compact output.
        let model = plane_model(
            ElementType::CPS4,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            1.0,
        );
        assert!(!three_dimensional_output(&model));

        // An explicit OUTPUT=3D switches it on.
        let mut model = model;
        let mut step = Step::default();
        step.output.node_file.push(OutputRequest3D::request("3D"));
        model.steps.push(step);
        assert!(three_dimensional_output(&model));

        // Beams default to the 3-D expansion (`src/elements.f`).
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 0.0, 1.0]).unwrap();
        model.add_element(1, ElementType::B31, vec![0, 1]).unwrap();
        assert!(three_dimensional_output(&model));
    }

    /// Small helper to build an `*NODE FILE` request without repeating every
    /// field of [`ccx_model::OutputRequest`].
    struct OutputRequest3D;

    impl OutputRequest3D {
        fn request(output: &str) -> ccx_model::OutputRequest {
            ccx_model::OutputRequest {
                keys: vec!["U".into()],
                node_set: None,
                element_set: None,
                node_set_name: None,
                element_set_name: None,
                frequency: 1,
                global: false,
                output: Some(output.into()),
                totals: false,
            }
        }
    }
}
