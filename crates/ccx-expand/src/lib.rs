//! Three-dimensional expansion of 1-D and 2-D elements for the CalculiX
//! Rust port.
//!
//! CalculiX does not assemble beams, trusses, shells, membranes or plane
//! elements directly: `../src/gen3delem.f` expands every 1-D/2-D element into
//! a volume element (C3D6/C3D8/C3D15/C3D20 and the `R`/`I` variants) before
//! the first step, generates the knot (rigid-section) MPCs of
//! `../src/gen3dnor.f`/`../src/knotmpc.f` and the truss hinge/mean-rotation
//! MPCs of `../src/gen3dtruss.f`, and only then assembles the expanded solids.
//! This crate reproduces that model generation so a solver can use the **exact
//! expanded-solid formulation** instead of a separate beam/shell theory.
//!
//! # What is reproduced
//!
//! * Node numbering follows `../src/gen3dnor.f`: three nodes per normal group
//!   of plane/shell/membrane elements, eight per beam/truss group, one
//!   auxiliary node per truss group, and `2 + ndepnodes` nodes per knot
//!   (rotational node, expansion node and the per-dependent-node SPC nodes).
//!   The id layout is the same as `ccx-io`'s `build_output_mesh`; the crate
//!   keeps every id (including the SPC/truss auxiliary ids that are not part
//!   of the final solve) so later ids never depend on whether a node is used.
//! * Group merging uses the same 20°/0.5° angle thresholds, thickness and
//!   offset comparisons and element-family tests as `gen3dnor.f`.
//! * Section geometry: rectangular/circular/pipe/box beams, square/circular
//!   trusses, plane-strain/stress/axisymmetric thickness (the axisymmetric
//!   sector is the fixed 2° of `../doc/CalculiX.tex`), shell offset and nodal
//!   thickness, and composite shell layers (`../src/gen3dfrom2d.f`,
//!   `../src/changekon.f`).  Shell layers receive the local
//!   `<name>_shell_<element>` orientation frames of `gen3dfrom2d.f`.
//! * Knot MPCs are generated exactly as `../src/knotmpc.f` +
//!   `../src/fillknotmpc.f`: the knot dimension comes from the eigenvalues of
//!   the covariance of the dependent nodes, and the equations contain the
//!   translational, expansion and rotational terms. Truss hinge and mean
//!   rotation MPCs follow `../src/gen3dtruss.f`/`../src/usermpc.f`.
//! * Plane/axisymmetric mid-plane constraints (`../src/gen3dfrom2d.f`) are
//!   generated as equations/SPCs so the expanded solid behaves like the
//!   original plane element.
//! * Connections of expanded 1-D/2-D groups to genuine 3-D, spring and mass
//!   nodes (`../src/gen3dconnect.f`).
//! * Materials, section data, boundary conditions, concentrated loads,
//!   distributed body loads and pressure faces are mapped onto the expanded
//!   model. Solids, fluid elements and point elements are passed through.
//!
//! # Solver integration
//!
//! The intended flow in `ccx-solver` is:
//!
//! ```text
//! let expanded = ccx_expand::expand(&model)?;      // before assembly
//! // assemble and solve expanded.model (all elements are solids/pass-through)
//! // then map the expanded nodal solution back to the original mesh:
//! let u_original = ccx_expand::recover_nodal(&model, &expanded, &u_expanded);
//! ```
//!
//! * Call [`expand`] **once** before dof numbering/assembly.  Every expanded
//!   element is a real `C3D*` element; `expanded.model.steps` already carries
//!   the mapped boundary conditions and loads and `expanded.mpc` holds the
//!   knot and plane constraints (first term = dependent dof, as in
//!   [`ccx_model::Equation`]).
//! * `expanded.model.nodes` only contains nodes that are actually used (by an
//!   expanded element, an MPC or a boundary condition), so no inactive
//!   mid-plane/auxiliary node creates a zero row.  `expanded.parent[i]` is the
//!   0-based original node of expanded node `i`.
//! * Use [`ExpansionMap::element`] to replace expanded elements by their
//!   parent for `.dat`/`.frd` output (`kind == None` means pass-through), and
//!   [`recover_nodal`]/[`recover_results`] for nodal results. For a knot the
//!   recovered value is the reference-node (rigid translation) value; for the
//!   other groups it is the through-thickness weighted mean, which is exact
//!   for a rigid or linear field.
//!
//! # Known limitations
//!
//! * Only shell composite sections are expanded into one element per layer
//!   (`changekon.f` allocates the extra topology for `S*` only); composite
//!   membranes are expanded as a single layer.
//! * Pressure loads on shell/plane surfaces are mapped to the corresponding
//!   face of the expanded brick/wedge (P1..P4 → S3..S6, surface → S1/S2).
//!   Axisymmetric pressure scaling and nonlinear pressure loads are not
//!   applied; body loads are exact.
//! * Rotational boundary conditions/loads: a node whose section groups were
//!   merged (a straight beam/shell) normally has no knot.  CalculiX creates a
//!   *mean-rotation MPC* there (`gen3dboun.f`/`gen3dforc.f`); this crate
//!   approximates it with the same rigid knot used for coincident normal
//!   groups, allocated after every section node so the reference element
//!   numbering is unchanged.  This is exact for a rigid section and is
//!   reported as a warning only when no knot can be generated at all.
//!   Boundary conditions and translational loads without a knot are
//!   replicated/distributed onto the expanded nodes with the through-thickness
//!   weights instead of the exact `gen3dboun.f`/`gen3dforc.f` mean-rotation
//!   MPCs, so a mixed 1-D/2-D + solid model may need the caller to refine those
//!   mappings.
//! * `*TIE`, contact, transformations and user MPCs on 1-D/2-D nodes are not
//!   re-generated; decks that use them produce a warning.
//! * Truss hinge/mean-rotation equations are generated, but the port's
//!   constraint reduction currently rejects the cyclic dependent choice of
//!   `gen3dtruss.f`; `ccx-solver` keeps truss decks on the equivalent path.
//! * `SECTION=GENERAL` beams have no parent rectangular section in CalculiX;
//!   the expansion uses the section data available and rejects a zero
//!   thickness.

#![forbid(unsafe_code)]

mod classify;
mod geometry;
mod section;

pub use classify::{ExpansionKind, KnotDimension};

use std::collections::{BTreeMap, BTreeSet};

use ccx_model::{
    Boundary, Cload, Dload, Element, ElementFamily, ElementType, Equation, ExpansionOrigin,
    ExpansionProvenance, FaceLabel, Model, MpcTerm, NodalResults, Node, Orientation, Section,
};

use classify::{ElementClass, classify};
use geometry::{add, cross, dot, normalize, scale, sub, symmetric_eigen};
use section::{NodeSection, node_section};

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Error returned by [`expand`].
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ExpandError {
    #[error("element {element}: {etype} cannot be expanded ({reason})")]
    Unsupported {
        element: i32,
        etype: String,
        reason: String,
    },
    #[error("element {element}: degenerate {what} (size below 1e-10)")]
    Degenerate { element: i32, what: &'static str },
    #[error("node {node}: section thickness is not positive")]
    Thickness { node: i32 },
    #[error("knot in node {node}: eigenvalue/eigenvector failure")]
    KnotEigen { node: i32 },
}

/// A knot (rigid section) generated at an original node.
#[derive(Debug, Clone, PartialEq)]
pub struct Knot {
    pub dimension: KnotDimension,
    /// Rotational node (`irotnode` of `gen3dnor.f`).
    pub rotational_node: i32,
    /// Expansion node (`iexpnode` of `gen3dnor.f`).
    pub expansion_node: i32,
    /// One fixed auxiliary node per dependent node (`ispcnode` of
    /// `knotmpc.f`).  The ids are reserved but the nodes are not part of
    /// [`ExpandedModel::model`] because their only dofs are fixed to zero.
    pub spc_nodes: Vec<i32>,
}

/// One normal group of a 1-D/2-D element at an original node.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpansionGroup {
    pub kind: ExpansionKind,
    /// 0-based original node.
    pub source_node: usize,
    /// Id of the original (reference) node.
    pub reference_node: i32,
    /// All generated node ids allocated to this group, in allocation order.
    ///
    /// For shells/planes the first three are the bottom/middle/top nodes; for
    /// composite shells the layer blocks follow (`3` per layer).  Beams and
    /// trusses have eight nodes (four used by the linear brick, eight by the
    /// quadratic one); a truss group additionally reserves one auxiliary node
    /// at the end (`gen3dtruss.f`).
    pub nodes: Vec<i32>,
    /// Dependent nodes of the knot (`idepnodes` in `gen3dnor.f`).
    pub dependent_nodes: Vec<i32>,
    /// Source element indices merged into this group.
    pub elements: Vec<usize>,
    /// Unit normal (`xnoref` of `gen3dnor.f`).
    pub normal: [f64; 3],
    /// Unit tangent (beams/trusses only; zero otherwise).
    pub tangent: [f64; 3],
    /// `xn1` of `gen3dnor.f` (beam local 1-direction; zero otherwise).
    pub direction1: [f64; 3],
    /// `OFFSET` in the 1-direction (fraction of the thickness).
    pub offset: f64,
    /// Knot generated for this node, shared by all groups of the node.
    pub knot: Option<Knot>,
    /// True when the merged elements contain a composite shell section.
    pub composite: bool,
}

/// One expanded element produced from a source element.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementExpansion {
    /// `None` for a pass-through element (solid, fluid, point element).
    pub kind: Option<ExpansionKind>,
    /// Indices into `ExpandedModel::model.elements`.
    pub expanded: Vec<usize>,
    /// For every original local node, the expanded node **indices** it
    /// generated (empty for pass-through local nodes that are not used).
    pub local_nodes: Vec<Vec<usize>>,
}

/// Mapping between the source model and the expanded model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ExpansionMap {
    /// One entry per source element (indexed like [`Model::elements`]).
    pub element: Vec<ElementExpansion>,
    /// One entry per source node: indices into [`ExpandedModel::groups`].
    pub node_groups: Vec<Vec<usize>>,
    /// Expanded element index -> source element index.
    pub element_parent: Vec<usize>,
}

/// The expanded model and the data needed to map results back.
#[derive(Debug, Clone, Default)]
pub struct ExpandedModel {
    /// Expanded mesh. New node/element ids are the CalculiX ids; element
    /// connectivity is in CalculiX (not `.frd`) node order.
    pub model: Model,
    /// Expanded node index -> 0-based original node index.
    pub parent: Vec<Option<usize>>,
    /// Generated normal groups.
    pub groups: Vec<ExpansionGroup>,
    /// Knot, truss and plane mid-plane constraints. The first term of every
    /// equation is the dependent dof.
    pub mpc: Vec<Equation>,
    /// Mapping of the source mesh.
    pub mapping: ExpansionMap,
    /// One entry per source node: its original node id.
    pub original_ids: Vec<i32>,
    /// Non-fatal issues (unsupported load/BC or constraint kinds).
    pub warnings: Vec<String>,
}

/// Expand every 1-D/2-D element of `model` into 3-D elements.
///
/// Solid, fluid and point elements are passed through unchanged.  The
/// original model is not modified.  Node and element ids follow
/// `../src/gen3delem.f` and therefore the `.frd` mesh of
/// `ccx-io`'s `build_output_mesh`.
pub fn expand(model: &Model) -> Result<ExpandedModel, ExpandError> {
    let builder = Builder::new(model);
    builder.run()
}

/// Recover a nodal vector on the original mesh from an expanded nodal vector.
///
/// `u_expanded[i]` is the value at expanded node index `i` of
/// [`ExpandedModel::model`].  The returned vector is indexed by
/// [`Model::nodes`] and has one value per original node.
///
/// A knot returns the reference-node (rigid translation) value.  A beam group
/// returns the mean of its four corner nodes.  Shell/plane groups return the
/// through-thickness value at the original node, using the offset-corrected
/// outer-face weights (the first layer's bottom face and the last layer's top
/// face for a composite).  The recovery is exact for rigid and linear fields.
pub fn recover_nodal(
    model: &Model,
    expanded: &ExpandedModel,
    u_expanded: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let mut out = vec![[0.0; 3]; model.nodes.len()];
    let index_of = |id: i32| expanded.model.node_map.get(&id).copied();
    for (node, value) in out.iter_mut().enumerate() {
        let groups = &expanded.mapping.node_groups[node];
        if groups.is_empty() {
            if let Some(&position) = expanded.model.node_map.get(&model.nodes[node].id) {
                *value = u_expanded.get(position).copied().unwrap_or([0.0; 3]);
            }
            continue;
        }
        let mut sum = [0.0; 3];
        let mut count = 0.0;
        for &group_index in groups {
            let group = &expanded.groups[group_index];
            if let Some(knot) = &group.knot
                && let Some(position) = index_of(group.reference_node)
            {
                // The reference node carries the rigid translation.
                let _ = knot;
                sum = add(sum, u_expanded.get(position).copied().unwrap_or([0.0; 3]));
                count += 1.0;
                continue;
            }
            let value = recover_group(group, u_expanded, &index_of);
            sum = add(sum, value);
            count += 1.0;
        }
        if count > 0.0 {
            *value = scale(sum, 1.0 / count);
        }
    }
    out
}

fn recover_group(
    group: &ExpansionGroup,
    u_expanded: &[[f64; 3]],
    index_of: &impl Fn(i32) -> Option<usize>,
) -> [f64; 3] {
    let value = |id: i32| {
        index_of(id)
            .and_then(|i| u_expanded.get(i))
            .copied()
            .unwrap_or([0.0; 3])
    };
    match group.kind {
        ExpansionKind::Beam | ExpansionKind::Truss => {
            let mut sum = [0.0; 3];
            let mut count = 0.0;
            for k in 0..4 {
                if let Some(&id) = group.nodes.get(k) {
                    sum = add(sum, value(id));
                    count += 1.0;
                }
            }
            if count > 0.0 {
                scale(sum, 1.0 / count)
            } else {
                [0.0; 3]
            }
        }
        ExpansionKind::Shell | ExpansionKind::Plane | ExpansionKind::Membrane => {
            // Composite shells: use the outer faces of the first and last
            // layer (offset-corrected).  The base nodes are not part of any
            // element and are therefore usually absent.
            let layers = group.nodes.len().saturating_sub(3) / 3;
            if group.composite && layers > 0 {
                let bottom = group.nodes[3];
                let top = group.nodes[3 + 3 * (layers - 1) + 2];
                if index_of(bottom).is_some() && index_of(top).is_some() {
                    add(
                        scale(value(bottom), 0.5 - group.offset),
                        scale(value(top), 0.5 + group.offset),
                    )
                } else {
                    let mut sum = [0.0; 3];
                    let mut count = 0.0;
                    for id in &group.nodes[3..3 + 3 * layers] {
                        if index_of(*id).is_some() {
                            sum = add(sum, value(*id));
                            count += 1.0;
                        }
                    }
                    if count > 0.0 {
                        scale(sum, 1.0 / count)
                    } else {
                        [0.0; 3]
                    }
                }
            } else if let (Some(bottom), Some(top)) = (group.nodes.first(), group.nodes.get(2)) {
                // Offset-corrected through-thickness weights.
                add(
                    scale(value(*bottom), 0.5 - group.offset),
                    scale(value(*top), 0.5 + group.offset),
                )
            } else {
                [0.0; 3]
            }
        }
    }
}

/// Recover a complete nodal result set on the original mesh.
///
/// Displacements/velocities/accelerations use [`recover_nodal`] (mean over the
/// section); reactions use [`recover_reactions`] (sum over the section, so a
/// cantilever root reaction is not divided by the number of section nodes).
pub fn recover_results(
    model: &Model,
    expanded: &ExpandedModel,
    nodal: &NodalResults,
) -> NodalResults {
    let displacements = recover_nodal(model, expanded, &nodal.displacements);
    let reactions = recover_reactions(model, expanded, &nodal.reactions);
    let velocities = recover_nodal(model, expanded, &nodal.velocities);
    let accelerations = recover_nodal(model, expanded, &nodal.accelerations);
    let temperatures = recover_scalar(expanded, &nodal.temperatures, model.nodes.len());
    NodalResults {
        displacements,
        reactions,
        velocities,
        accelerations,
        temperatures,
    }
}

/// Recover nodal reactions by **summing** the expanded section nodes.
///
/// A section force is the resultant of the four/eight expanded nodes that
/// carry the prescribed translation (`gen3dboun.f` distributes the SPC over
/// the section).  Averaging, as for the displacements, would divide the
/// reaction by the number of section nodes (a cantilever root reaction would
/// come out as `F/4` or `F/8`).
pub fn recover_reactions(
    model: &Model,
    expanded: &ExpandedModel,
    r_expanded: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let mut out = vec![[0.0; 3]; model.nodes.len()];
    for (node, value) in out.iter_mut().enumerate() {
        let groups = &expanded.mapping.node_groups[node];
        if groups.is_empty() {
            if let Some(&position) = expanded.model.node_map.get(&expanded.original_ids[node]) {
                *value = r_expanded.get(position).copied().unwrap_or([0.0; 3]);
            }
            continue;
        }
        let mut sum = [0.0; 3];
        for &group_index in groups {
            let group = &expanded.groups[group_index];
            for id in &group.nodes {
                if let Some(&position) = expanded.model.node_map.get(id) {
                    sum = add(sum, r_expanded.get(position).copied().unwrap_or([0.0; 3]));
                }
            }
        }
        *value = sum;
    }
    out
}

fn recover_scalar(expanded: &ExpandedModel, values: &[f64], node_count: usize) -> Vec<f64> {
    let mut out = vec![0.0; node_count];
    for (node, value) in out.iter_mut().enumerate() {
        let groups = &expanded.mapping.node_groups[node];
        if groups.is_empty() {
            if let Some(&position) = expanded.model.node_map.get(&expanded.original_ids[node]) {
                *value = values.get(position).copied().unwrap_or(0.0);
            }
            continue;
        }
        let mut sum = 0.0;
        let mut count = 0.0;
        for &group_index in groups {
            let group = &expanded.groups[group_index];
            for id in &group.nodes {
                if let Some(&position) = expanded.model.node_map.get(id) {
                    sum += values.get(position).copied().unwrap_or(0.0);
                    count += 1.0;
                }
            }
        }
        if count > 0.0 {
            *value = sum / count;
        }
    }
    out
}

impl ExpandedModel {
    /// Original node id of an original node index.
    pub fn original_id(&self, node: usize) -> Option<i32> {
        self.original_ids.get(node).copied()
    }

    /// Find the expanded node index of an original node index.
    pub fn expanded_node(&self, original: usize) -> Option<usize> {
        let id = self.original_ids.get(original)?;
        self.model.node_map.get(id).copied()
    }
}

// ---------------------------------------------------------------------------
// Builder
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct Generated {
    x: [f64; 3],
    owner: usize,
}

#[derive(Debug, Clone)]
struct Group {
    kind: ExpansionKind,
    source_node: usize,
    base: i32,
    node_count: usize,
    normal: [f64; 3],
    tangent: [f64; 3],
    direction1: [f64; 3],
    members: Vec<usize>,
    dependent: Vec<i32>,
    composite: bool,
    /// Reserved auxiliary truss node (the `usermpc` angle/inhomogeneous node).
    truss_aux: Option<i32>,
    /// Offset in the 1-direction used for the recovery weights.
    offset: f64,
    knot: Option<Knot>,
}

struct Builder<'a> {
    model: &'a Model,
    first_id: i32,
    generated: Vec<Generated>,
    groups: Vec<Group>,
    group_of: Vec<Vec<Option<usize>>>,
    classes: Vec<Option<ElementClass>>,
    sections: Vec<Vec<NodeSection>>,
    mi3: usize,
    iflagpl: bool,
    equations: Vec<Equation>,
    boundaries: Vec<Boundary>,
    /// `(source node, rotation component)` -> angle node used by the
    /// `gen3dforc.f` mean-rotation MPC of a concentrated moment.
    rotation_angles: BTreeMap<(usize, usize), i32>,
    orientations: Vec<Orientation>,
    warnings: Vec<String>,
}

impl<'a> Builder<'a> {
    fn new(model: &'a Model) -> Self {
        let max_id = model.nodes.iter().map(|n| n.id).max().unwrap_or(0);
        let first_id = (model.nodes.len() as i32).max(max_id) + 1;
        let mi3 = model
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
        let iflagpl = model.elements.iter().any(|element| {
            matches!(
                element.etype.family(),
                ElementFamily::PlaneStress
                    | ElementFamily::PlaneStrain
                    | ElementFamily::Axisymmetric
            )
        });
        let has_cax = model
            .elements
            .iter()
            .any(|element| matches!(element.etype.family(), ElementFamily::Axisymmetric));
        let mut classes: Vec<Option<ElementClass>> = model
            .elements
            .iter()
            .map(|element| classify(&element.etype))
            .collect();
        for (index, class) in classes.iter_mut().enumerate() {
            let Some(class) = class else { continue };
            if class.kind != ExpansionKind::Shell {
                continue;
            }
            if let Some(section) = model.section_of(index)
                && let Section::Shell { layers, .. } = &model.sections[section]
                && layers.len() > 1
            {
                class.composite = true;
                class.layers = layers.len();
            }
        }
        let sections = model
            .elements
            .iter()
            .enumerate()
            .map(|(index, element)| {
                element
                    .nodes
                    .iter()
                    .map(|&node| node_section(model, index, node, has_cax))
                    .collect()
            })
            .collect();
        let group_of = model
            .elements
            .iter()
            .map(|element| vec![None; element.nodes.len()])
            .collect();
        Builder {
            model,
            first_id,
            generated: Vec::new(),
            groups: Vec::new(),
            group_of,
            classes,
            sections,
            mi3,
            iflagpl,
            equations: Vec::new(),
            boundaries: Vec::new(),
            rotation_angles: BTreeMap::new(),
            orientations: model.orientations.clone(),
            warnings: Vec::new(),
        }
    }

    fn run(mut self) -> Result<ExpandedModel, ExpandError> {
        self.validate()?;
        self.build_groups()?;
        self.build_connect()?;
        self.fill_coordinates()?;
        self.build_knot_mpcs()?;
        self.build_composite_mpcs()?;
        self.build_plane_mpcs()?;
        self.build_membrane_mpcs()?;
        self.build_truss_mpcs()?;
        self.build_rotation_mpcs()?;
        self.finish()
    }

    // -- node allocation ---------------------------------------------------

    fn alloc(&mut self, owner: usize, count: usize) -> i32 {
        let base = self.first_id + self.generated.len() as i32;
        for _ in 0..count {
            self.generated.push(Generated { x: [0.0; 3], owner });
        }
        base
    }

    fn generated_at(&self, id: i32) -> Option<&Generated> {
        let offset = id - self.first_id;
        if offset < 0 {
            None
        } else {
            self.generated.get(offset as usize)
        }
    }

    fn gen_x(&self, id: i32) -> [f64; 3] {
        self.generated_at(id).map(|g| g.x).unwrap_or([0.0; 3])
    }

    fn section(&self, element: usize, local: usize) -> NodeSection {
        self.sections
            .get(element)
            .and_then(|list| list.get(local))
            .cloned()
            .unwrap_or(NodeSection::default())
    }

    // -- group formation (gen3dnor.f) --------------------------------------

    fn validate(&self) -> Result<(), ExpandError> {
        for (index, element) in self.model.elements.iter().enumerate() {
            for (local, &node) in element.nodes.iter().enumerate() {
                if node != ccx_model::MISSING_NODE && node >= self.model.nodes.len() {
                    return Err(ExpandError::Unsupported {
                        element: element.id,
                        etype: element.etype.name().to_string(),
                        reason: format!("local node {local} references an unknown node"),
                    });
                }
            }
            let Some(class) = &self.classes[index] else {
                continue;
            };
            let expected = if class.kind.is_beam() {
                if class.quadratic { 3 } else { 2 }
            } else if class.quadratic {
                2 * class.nedge
            } else {
                class.nedge
            };
            if element.nodes.len() != expected {
                return Err(ExpandError::Unsupported {
                    element: element.id,
                    etype: element.etype.name().to_string(),
                    reason: format!(
                        "expected {expected} source nodes, connectivity has {}",
                        element.nodes.len()
                    ),
                });
            }
            if class.kind.is_beam() {
                let coords: Vec<[f64; 3]> = element
                    .nodes
                    .iter()
                    .map(|&node| self.model.nodes[node].x)
                    .collect();
                let length = if coords.len() >= 3 {
                    geometry::norm(geometry::sub(coords[2], coords[0]))
                } else {
                    geometry::norm(geometry::sub(coords[1], coords[0]))
                };
                if length < 1.0e-10 || geometry::norm(geometry::sub(coords[1], coords[0])) < 1.0e-10
                {
                    return Err(ExpandError::Degenerate {
                        element: element.id,
                        what: "beam chord",
                    });
                }
                for local in 0..element.nodes.len() {
                    let section = self.section(index, local);
                    if section.thickness[0] <= 0.0 || section.thickness[1] <= 0.0 {
                        return Err(ExpandError::Thickness {
                            node: self.model.nodes[element.nodes[local]].id,
                        });
                    }
                }
            } else {
                let nedge = class.nedge;
                let a = self.model.nodes[element.nodes[0]].x;
                let b = self.model.nodes[element.nodes[1]].x;
                let c = self.model.nodes[element.nodes[2 % nedge]].x;
                if geometry::norm(geometry::cross(geometry::sub(b, a), geometry::sub(c, a)))
                    < 1.0e-10
                {
                    return Err(ExpandError::Degenerate {
                        element: element.id,
                        what: "element area",
                    });
                }
                if !class.composite {
                    for local in 0..element.nodes.len() {
                        let section = self.section(index, local);
                        if section.total <= 0.0 {
                            return Err(ExpandError::Thickness {
                                node: self.model.nodes[element.nodes[local]].id,
                            });
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn build_groups(&mut self) -> Result<(), ExpandError> {
        let n = self.model.nodes.len();
        let mut incident: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (index, element) in self.model.elements.iter().enumerate() {
            if self.classes[index].is_none() {
                continue;
            }
            for &node in &element.nodes {
                if let Some(list) = incident.get_mut(node) {
                    list.push(index);
                }
            }
        }
        for list in &mut incident {
            // `inoel2d` is a prepended linked list: decreasing element index.
            list.reverse();
        }

        for (node, elements) in incident.iter().enumerate() {
            if elements.is_empty() {
                continue;
            }
            let mut shells = Vec::new();
            let mut beams = Vec::new();
            for &element in elements {
                let class = self.classes[element].expect("1d/2d element");
                if class.kind.is_beam() {
                    beams.push(element);
                } else {
                    shells.push(element);
                }
            }

            let mut nnor = 0u8;
            let mut group_count = 0usize;
            let mut dependent_total = 0usize;
            let mut any_beam = false;

            // --- plane / shell / membrane ---------------------------------
            if !shells.is_empty() {
                let mut normals = Vec::with_capacity(shells.len());
                for &element in &shells {
                    let local = local_of(self.model, element, node);
                    normals.push(section::plane_normal(self.model, element, local));
                    let family = self.model.elements[element].etype.family();
                    if matches!(family, ElementFamily::Shell | ElementFamily::Membrane) {
                        nnor = nnor.max(1);
                    }
                }
                let mut pending: Vec<usize> = (0..shells.len()).collect();
                while !pending.is_empty() {
                    let jact = pending
                        .iter()
                        .copied()
                        .min_by_key(|&j| self.model.elements[shells[j]].id)
                        .expect("non-empty");
                    let reference = normals[jact];
                    let section =
                        self.section(shells[jact], local_of(self.model, shells[jact], node));
                    let mut members = Vec::new();
                    pending.retain(|&j| {
                        let other_local = local_of(self.model, shells[j], node);
                        let other = self.section(shells[j], other_local);
                        let a = &self.model.elements[shells[j]].etype;
                        let b = &self.model.elements[shells[jact]].etype;
                        let same_kind = a.name().as_bytes().get(..3)
                            == b.name().as_bytes().get(..3)
                            || (matches!(a.family(), ElementFamily::Shell)
                                && matches!(b.family(), ElementFamily::Shell));
                        // `gen3dnor.f` never merges membrane normals: every
                        // incident M3D* element keeps its own group, tied to
                        // the reference node through `gen3dmembrane` hinges.
                        // Merging them over-constrains the through-thickness
                        // rotation and makes `membrane1` ~3000x too stiff.
                        let merge = j == jact
                            || (dot(normals[j], reference) > 0.939_693
                                && (other.total - section.total).abs() < 1.0e-10
                                && (other.offset[0] - section.offset[0]).abs() < 1.0e-10
                                && !matches!(
                                    self.model.elements[shells[j]].etype.family(),
                                    ElementFamily::Membrane
                                )
                                && !matches!(
                                    self.model.elements[shells[jact]].etype.family(),
                                    ElementFamily::Membrane
                                )
                                && same_kind);
                        let d = dot(normals[j], reference);
                        let both_shell = matches!(a.family(), ElementFamily::Shell)
                            && matches!(b.family(), ElementFamily::Shell);
                        let coplanar = (0.939_693..0.999_962).contains(&d)
                            || (d < 0.939_693 && d > -0.999_962 && both_shell);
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
                        mean = add(mean, normals[j]);
                    }
                    let normal = normalize(mean).unwrap_or(reference);
                    let composite = members.iter().any(|&j| {
                        self.classes[shells[j]]
                            .map(|c| c.composite)
                            .unwrap_or(false)
                    });
                    let layers = if composite { self.mi3 } else { 0 };
                    let node_count = 3 + 3 * layers;
                    let base = self.alloc(node, node_count);
                    let kind = self.classes[shells[jact]].expect("class").kind;
                    let offset = self
                        .section(shells[jact], local_of(self.model, shells[jact], node))
                        .offset[0];
                    let mut dependent = Vec::new();
                    for k in 0..3 {
                        if !matches!(
                            self.model.elements[shells[jact]].etype.family(),
                            ElementFamily::Membrane
                        ) {
                            dependent.push(base + k);
                        }
                    }
                    if matches!(
                        self.model.elements[shells[jact]].etype.family(),
                        ElementFamily::PlaneStress
                            | ElementFamily::PlaneStrain
                            | ElementFamily::Axisymmetric
                    ) {
                        dependent.clear();
                        dependent.push(base + 1);
                    }
                    if matches!(
                        self.model.elements[shells[jact]].etype.family(),
                        ElementFamily::Membrane
                    ) {
                        dependent.clear();
                    }
                    dependent_total += dependent.len();
                    let group_index = self.groups.len();
                    self.groups.push(Group {
                        kind,
                        source_node: node,
                        base,
                        node_count,
                        normal,
                        tangent: [0.0; 3],
                        direction1: [0.0; 3],
                        members: members.iter().map(|&j| shells[j]).collect(),
                        dependent,
                        composite,
                        truss_aux: None,
                        offset,
                        knot: None,
                    });
                    for &j in &members {
                        let element = shells[j];
                        let local = local_of(self.model, element, node);
                        if let Some(slot) = self.group_of[element].get_mut(local) {
                            *slot = Some(group_index);
                        }
                    }
                    group_count += 1;
                }
            }

            // --- beam / truss ---------------------------------------------
            if !beams.is_empty() {
                let mut tangents = Vec::with_capacity(beams.len());
                let mut normals = Vec::with_capacity(beams.len());
                let mut user_normal = Vec::with_capacity(beams.len());
                for &element in &beams {
                    let local = local_of(self.model, element, node);
                    let (tangent, normal, user) = section::beam_normal(self.model, element, local);
                    if matches!(
                        self.model.elements[element].etype.family(),
                        ElementFamily::Beam
                    ) {
                        any_beam = true;
                    }
                    tangents.push(tangent);
                    normals.push(normal);
                    user_normal.push(user);
                }
                if any_beam {
                    nnor = 2;
                }
                let mut pending: Vec<usize> = (0..beams.len()).collect();
                while !pending.is_empty() {
                    let jact = pending
                        .iter()
                        .copied()
                        .find(|&j| user_normal[j])
                        .unwrap_or_else(|| {
                            pending
                                .iter()
                                .copied()
                                .min_by_key(|&j| self.model.elements[beams[j]].id)
                                .expect("non-empty")
                        });
                    let reference = normals[jact];
                    let reference_tangent = tangents[jact];
                    let local_jact = local_of(self.model, beams[jact], node);
                    let section = self.section(beams[jact], local_jact);
                    let is_truss = matches!(
                        self.model.elements[beams[jact]].etype.family(),
                        ElementFamily::Truss
                    );
                    let user = user_normal[jact];
                    let mut members = Vec::new();
                    pending.retain(|&j| {
                        let d1 = dot(normals[j], reference);
                        let d2 = dot(tangents[j], reference_tangent);
                        let a = &self.model.elements[beams[j]].etype;
                        let b = &self.model.elements[beams[jact]].etype;
                        let both_beam = matches!(a.family(), ElementFamily::Beam)
                            && matches!(b.family(), ElementFamily::Beam);
                        let other_local = local_of(self.model, beams[j], node);
                        let other = self.section(beams[j], other_local);
                        let merge = j == jact
                            || (both_beam
                                && d1 > 0.939_693
                                && d2 > 0.939_693
                                && other.section_char == section.section_char
                                && (other.thickness[0] - section.thickness[0]).abs() < 1.0e-10
                                && (other.thickness[1] - section.thickness[1]).abs() < 1.0e-10
                                && (other.offset[0] - section.offset[0]).abs() < 1.0e-10
                                && (other.offset[1] - section.offset[1]).abs() < 1.0e-10)
                            || (user && user_normal[j] && d1 > 0.999_962 && d2 > 0.999_962);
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
                        mean_normal = add(mean_normal, normals[j]);
                        mean_tangent = add(mean_tangent, tangents[j]);
                    }
                    let tangent = if user {
                        reference_tangent
                    } else {
                        normalize(mean_tangent).unwrap_or(reference_tangent)
                    };
                    let mut normal = normalize(mean_normal).unwrap_or(reference);
                    if !user {
                        let d = dot(normal, tangent);
                        normal = normalize(sub(normal, scale(tangent, d))).unwrap_or(reference);
                    }
                    let direction1 = normalize(cross(normal, tangent)).unwrap_or([1.0, 0.0, 0.0]);
                    let base = self.alloc(node, 8);
                    let truss_aux = if is_truss {
                        Some(self.alloc(node, 1))
                    } else {
                        None
                    };
                    let kind = if is_truss {
                        ExpansionKind::Truss
                    } else {
                        ExpansionKind::Beam
                    };
                    let mut dependent: Vec<i32> = Vec::new();
                    if !is_truss {
                        for k in 0..8 {
                            dependent.push(base + k);
                        }
                    }
                    dependent_total += dependent.len();
                    let group_index = self.groups.len();
                    self.groups.push(Group {
                        kind,
                        source_node: node,
                        base,
                        node_count: 8,
                        normal,
                        tangent,
                        direction1,
                        members: members.iter().map(|&j| beams[j]).collect(),
                        dependent,
                        composite: false,
                        truss_aux,
                        offset: section.offset[0],
                        knot: None,
                    });
                    for &j in &members {
                        let element = beams[j];
                        let local = local_of(self.model, element, node);
                        if let Some(slot) = self.group_of[element].get_mut(local) {
                            *slot = Some(group_index);
                        }
                    }
                    group_count += 1;
                }
            }

            // --- knot -----------------------------------------------------
            if group_count > 1 && nnor != 0 {
                let rotational = self.alloc(node, 1);
                let expansion = self.alloc(node, 1);
                let mut spc_nodes = Vec::with_capacity(dependent_total);
                for _ in 0..dependent_total {
                    spc_nodes.push(self.alloc(node, 1));
                }
                let knot = Knot {
                    // Refined from the dependent-node covariance in
                    // `build_knot_mpcs`.
                    dimension: KnotDimension::Line,
                    rotational_node: rotational,
                    expansion_node: expansion,
                    spc_nodes,
                };
                for group in self.groups.iter_mut().filter(|g| g.source_node == node) {
                    group.knot = Some(knot.clone());
                }
            } else if group_count > 1 && nnor == 0 {
                // `gen3dnor.f`: a knot without rotational node; it ties dofs
                // 1 and 2 of every dependent node to the reference node.
                for group in self.groups.iter_mut().filter(|g| g.source_node == node) {
                    let reference = self.model.nodes[node].id;
                    for &dependent in &group.dependent {
                        for dof in 0..2 {
                            self.equations.push(Equation {
                                terms: vec![
                                    MpcTerm {
                                        node: dependent as usize,
                                        dof,
                                        coef: 1.0,
                                    },
                                    MpcTerm {
                                        node: reference as usize,
                                        dof,
                                        coef: -1.0,
                                    },
                                ],
                            });
                        }
                    }
                }
            }
            // `gen3dboun.f`/`gen3dforc.f`: a rotational boundary condition or
            // load on a node whose section groups were merged (a straight
            // beam/shell) still needs a rotational dof.  CalculiX creates a
            // mean-rotation MPC there; we approximate it with the rigid knot
            // already used for coincident normal groups.  The nodes are
            // allocated after every section group, like `gen3dboun.f` does
            // after `gen3dnor.f`, so the reference element numbering is
            // unchanged.
        }
        let rotation_nodes: Vec<usize> = (0..self.model.nodes.len())
            .filter(|&node| {
                let groups: Vec<&Group> = self
                    .groups
                    .iter()
                    .filter(|g| g.source_node == node)
                    .collect();
                !groups.is_empty()
                    && groups.iter().all(|g| g.knot.is_none())
                    && self.node_has_rotation(node)
                    // A prescribed rotation needs a rigid knot (the angle
                    // value is a boundary condition); a moment on a single
                    // group uses `gen3dforc.f`'s mean-rotation MPC below.
                    && (self.node_has_rotation_boundary(node)
                        || self.has_nlgeom()
                        || groups.len() != 1
                        || groups[0].kind != ExpansionKind::Beam)
            })
            .collect();
        for node in rotation_nodes {
            let dependent: Vec<i32> = self
                .groups
                .iter()
                .find(|g| g.source_node == node)
                .map(|g| g.dependent.clone())
                .unwrap_or_default();
            if dependent.is_empty() {
                continue;
            }
            let rotational = self.alloc(node, 1);
            let expansion = self.alloc(node, 1);
            let mut spc_nodes = Vec::with_capacity(dependent.len());
            for _ in 0..dependent.len() {
                spc_nodes.push(self.alloc(node, 1));
            }
            let knot = Knot {
                dimension: KnotDimension::Line,
                rotational_node: rotational,
                expansion_node: expansion,
                spc_nodes,
            };
            for group in self.groups.iter_mut().filter(|g| g.source_node == node) {
                group.knot = Some(knot.clone());
            }
        }
        // Composite layers are tied by the explicit 3-D rigid link below, not
        // by the line/plane knot: the base nodes are not part of any brick and
        // an expansion-node component would stay free.
        for group in &mut self.groups {
            if group.composite {
                group.knot = None;
                group.dependent.clear();
            }
        }
        Ok(())
    }

    fn has_nlgeom(&self) -> bool {
        self.model
            .steps
            .iter()
            .any(|step| step.nlgeom == Some(true))
    }

    fn node_has_rotation_boundary(&self, node: usize) -> bool {
        self.model
            .initial_boundary
            .iter()
            .any(|boundary| boundary.node == node && boundary.last_dof >= 3)
            || self.model.steps.iter().any(|step| {
                step.boundary
                    .iter()
                    .any(|boundary| boundary.node == node && boundary.last_dof >= 3)
            })
    }

    fn node_has_rotation_load(&self, node: usize) -> bool {
        self.model.steps.iter().any(|step| {
            step.cload
                .iter()
                .any(|cload| cload.node == node && cload.dof >= 3)
        })
    }

    /// True when a source node carries a rotational boundary condition or
    /// concentrated load in any step (or in the initial conditions).
    fn node_has_rotation(&self, node: usize) -> bool {
        self.model
            .initial_boundary
            .iter()
            .any(|boundary| boundary.node == node && boundary.last_dof >= 3)
            || self.model.steps.iter().any(|step| {
                step.boundary
                    .iter()
                    .any(|boundary| boundary.node == node && boundary.last_dof >= 3)
                    || step
                        .cload
                        .iter()
                        .any(|cload| cload.node == node && cload.dof >= 3)
            })
    }

    /// Connect expanded 1-D/2-D groups to genuine 3-D, spring or mass nodes
    /// (`../src/gen3dconnect.f`).
    ///
    /// Only nodes without a knot are connected; a knot already ties its
    /// expanded nodes to the reference node.  The equations use the three
    /// translational dofs of the structural system (the Fortran loop also
    /// covers the temperature dof, which is inactive in a mechanical step).
    fn build_connect(&mut self) -> Result<(), ExpandError> {
        // A dependent dof may already be constrained by a knot/truss/hinge
        // MPC (`nident(ikmpc,idof)` in `gen3dconnect.f`).
        let mut seen: BTreeSet<(usize, usize)> = self
            .equations
            .iter()
            .filter_map(|equation| equation.terms.first().map(|term| (term.node, term.dof)))
            .collect();
        let mut fixed: BTreeSet<usize> = BTreeSet::new();
        for (index, element) in self.model.elements.iter().enumerate() {
            if self.classes[index].is_some() {
                continue;
            }
            let family = element.etype.family();
            let genuine = matches!(family, ElementFamily::Solid3D)
                || (matches!(family, ElementFamily::Point)
                    && element.etype != ElementType::DCOUP3D);
            if !genuine {
                continue;
            }
            for &node in &element.nodes {
                if node == ccx_model::MISSING_NODE {
                    continue;
                }
                let Some(group) = self
                    .groups
                    .iter()
                    .find(|group| group.source_node == node && group.knot.is_none())
                    .cloned()
                else {
                    continue;
                };
                let reference = self.model.nodes[node].id;
                match group.kind {
                    ExpansionKind::Beam | ExpansionKind::Truss => {
                        for dof in 0..3 {
                            let key = (group.base as usize, dof);
                            if !seen.insert(key) {
                                continue;
                            }
                            let mut terms = vec![MpcTerm {
                                node: group.base as usize,
                                dof,
                                coef: 1.0,
                            }];
                            for k in 1..4 {
                                terms.push(MpcTerm {
                                    node: (group.base + k) as usize,
                                    dof,
                                    coef: 1.0,
                                });
                            }
                            terms.push(MpcTerm {
                                node: reference as usize,
                                dof,
                                coef: -4.0,
                            });
                            self.equations.push(Equation { terms });
                        }
                    }
                    ExpansionKind::Shell => {
                        for dof in 0..3 {
                            let key = (group.base as usize, dof);
                            if !seen.insert(key) {
                                continue;
                            }
                            self.equations.push(Equation {
                                terms: vec![
                                    MpcTerm {
                                        node: group.base as usize,
                                        dof,
                                        coef: 1.0,
                                    },
                                    MpcTerm {
                                        node: (group.base + 2) as usize,
                                        dof,
                                        coef: 1.0,
                                    },
                                    MpcTerm {
                                        node: reference as usize,
                                        dof,
                                        coef: -2.0,
                                    },
                                ],
                            });
                        }
                    }
                    ExpansionKind::Plane | ExpansionKind::Membrane => {
                        let mid = (group.base + 1) as usize;
                        for dof in 0..3 {
                            let key = (mid, dof);
                            if !seen.insert(key) {
                                continue;
                            }
                            self.equations.push(Equation {
                                terms: vec![
                                    MpcTerm {
                                        node: mid,
                                        dof,
                                        coef: 1.0,
                                    },
                                    MpcTerm {
                                        node: reference as usize,
                                        dof,
                                        coef: -1.0,
                                    },
                                ],
                            });
                        }
                        if fixed.insert(node) {
                            self.boundaries.push(Boundary {
                                node: reference as usize,
                                first_dof: 2,
                                last_dof: 2,
                                value: 0.0,
                                explicit_value: true,
                            });
                        }
                    }
                }
            }
        }
        Ok(())
    }

    // -- coordinates (gen3dfrom1d.f / gen3dfrom2d.f) -----------------------

    fn fill_coordinates(&mut self) -> Result<(), ExpandError> {
        for (index, element) in self.model.elements.iter().enumerate() {
            let Some(class) = self.classes[index] else {
                continue;
            };
            for (local, &node) in element.nodes.iter().enumerate() {
                let Some(Some(group_index)) = self.group_of[index].get(local).copied() else {
                    continue;
                };
                let group = self.groups[group_index].clone();
                let section = self.section(index, local);
                let x = self.model.nodes[node].x;
                if class.kind.is_beam() {
                    let sc = 0.5 / 2.0_f64.sqrt();
                    let circular = section.section_char == b'C';
                    let half = if circular { sc } else { 0.5 };
                    let t1 = section.thickness[0];
                    let t2 = section.thickness[1];
                    let o1 = section.offset[0];
                    let o2 = section.offset[1];
                    let n1 = group.direction1;
                    let n2 = group.normal;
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
                        if let Some(generated) = self.gen_mut(group.base + k as i32) {
                            generated.x = value;
                        }
                    }
                    if let Some(aux) = group.truss_aux
                        && let Some(generated) = self.gen_mut(aux)
                    {
                        generated.x = group.tangent;
                    }
                } else if class.composite && class.kind == ExpansionKind::Shell {
                    let total = section.total;
                    let offset = section.offset[0];
                    let mut accumulated = 0.0;
                    for (layer, data) in section.layers.iter().enumerate() {
                        let base = group.base + 3 * (layer as i32 + 1);
                        let face1 =
                            add(x, scale(group.normal, accumulated - total * (0.5 + offset)));
                        let face2 = add(
                            x,
                            scale(
                                group.normal,
                                accumulated + data.thickness - total * (0.5 + offset),
                            ),
                        );
                        let middle = add(
                            x,
                            scale(
                                group.normal,
                                accumulated + data.thickness / 2.0 - total * (0.5 + offset),
                            ),
                        );
                        for (k, value) in [face1, middle, face2].into_iter().enumerate() {
                            if let Some(generated) = self.gen_mut(base + k as i32) {
                                generated.x = value;
                            }
                        }
                        accumulated += data.thickness;
                    }
                } else if matches!(element.etype.family(), ElementFamily::Axisymmetric) {
                    let angle = section.thickness[0];
                    let dc = (angle / 2.0).cos();
                    let ds = (angle / 2.0).sin();
                    let coordinates = [
                        [x[0] * dc, x[1], -x[0] * ds],
                        [x[0], x[1], 0.0],
                        [x[0] * dc, x[1], x[0] * ds],
                    ];
                    for (k, value) in coordinates.into_iter().enumerate() {
                        if let Some(generated) = self.gen_mut(group.base + k as i32) {
                            generated.x = value;
                        }
                    }
                } else {
                    let thickness = section.total;
                    let offset = section.offset[0];
                    let coordinates = [
                        sub(x, scale(group.normal, thickness * (0.5 + offset))),
                        sub(x, scale(group.normal, thickness * offset)),
                        add(x, scale(group.normal, thickness * (0.5 - offset))),
                    ];
                    for (k, value) in coordinates.into_iter().enumerate() {
                        if let Some(generated) = self.gen_mut(group.base + k as i32) {
                            generated.x = value;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn gen_mut(&mut self, id: i32) -> Option<&mut Generated> {
        let offset = id - self.first_id;
        if offset < 0 {
            None
        } else {
            self.generated.get_mut(offset as usize)
        }
    }

    // -- knot MPCs (knotmpc.f + fillknotmpc.f) ----------------------------

    fn build_knot_mpcs(&mut self) -> Result<(), ExpandError> {
        let knots: Vec<(usize, NodeSection, usize)> = Vec::new();
        let _ = knots;
        // Group indices by original node that owns a knot.
        let mut by_node: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (index, group) in self.groups.iter().enumerate() {
            if group.knot.is_some() {
                by_node.entry(group.source_node).or_default().push(index);
            }
        }
        for (node, group_indices) in by_node {
            let knot = self.groups[group_indices[0]].knot.clone().expect("knot");
            let mut dependent: Vec<i32> = Vec::new();
            let mut idim_initial = 1u8;
            for &index in &group_indices {
                dependent.extend(self.groups[index].dependent.iter().copied());
                if self.groups[index].kind == ExpansionKind::Beam {
                    idim_initial = 3;
                }
            }
            if dependent.is_empty() {
                continue;
            }
            let coordinates: Vec<[f64; 3]> = dependent.iter().map(|&id| self.gen_x(id)).collect();
            let (values, vectors) = symmetric_eigen(covariance(&coordinates));
            if !values.iter().all(|v| v.is_finite()) {
                return Err(ExpandError::KnotEigen {
                    node: node as i32 + 1,
                });
            }
            let mut idim = idim_initial;
            if values[0] < 1.0e-10 && values[1] < 1.0e-10 {
                idim = idim.min(1);
            } else if values[0] < 1.0e-10 {
                idim = idim.min(2);
            } else {
                idim = idim.min(1);
            }
            let mut e1 = [0.0; 3];
            let mut e2 = [0.0; 3];
            let mut t1 = [0.0; 3];
            if idim == 2 {
                for i in 0..3 {
                    t1[i] = vectors[i][0];
                    e2[i] = vectors[i][1];
                    e1[i] = vectors[i][2];
                }
                let rhs = dot(t1, cross(e1, e2));
                if rhs < 0.0 {
                    t1 = scale(t1, -1.0);
                }
                if let Some(generated) = self.gen_mut(knot.rotational_node) {
                    generated.x = t1;
                }
                if let Some(generated) = self.gen_mut(knot.expansion_node) {
                    generated.x = e1;
                }
            } else {
                let x = self.model.nodes[node].x;
                if let Some(generated) = self.gen_mut(knot.rotational_node) {
                    generated.x = x;
                }
                if let Some(generated) = self.gen_mut(knot.expansion_node) {
                    generated.x = x;
                }
            }
            // Update the public knot dimension.
            let dimension = match idim {
                1 => KnotDimension::Line,
                2 => KnotDimension::Plane,
                _ => KnotDimension::Line,
            };
            for &index in &group_indices {
                if let Some(entry) = self.groups[index].knot.as_mut() {
                    entry.dimension = dimension;
                }
            }
            let reference = self.model.nodes[node].id;
            let reference_x = self.model.nodes[node].x;
            let u2 = outer2(e1);
            let u3 = outer2(e2);
            for &inode in &dependent {
                let dep_x = self.gen_x(inode);
                let r = sub(reference_x, dep_x);
                for dof in 0..3 {
                    let mut terms = vec![
                        MpcTerm {
                            node: inode as usize,
                            dof,
                            coef: 1.0,
                        },
                        MpcTerm {
                            node: reference as usize,
                            dof,
                            coef: -1.0,
                        },
                    ];
                    if idim == 1 || idim == 3 {
                        terms.push(MpcTerm {
                            node: knot.expansion_node as usize,
                            dof: 0,
                            coef: r[dof],
                        });
                        for m in 0..3 {
                            let mut coef = 0.0;
                            for (k, rk) in r.iter().enumerate() {
                                coef += geometry::dc(dof + 1, k + 1, m + 1) * rk;
                            }
                            terms.push(MpcTerm {
                                node: knot.rotational_node as usize,
                                dof: m,
                                coef,
                            });
                        }
                    } else {
                        // Plane knot: u2/u3 expansion terms (fillknotmpc.f).
                        let mut c2 = 0.0;
                        let mut c3 = 0.0;
                        for k in 0..3 {
                            c2 += u2[dof][k] * r[k];
                            c3 += u3[dof][k] * r[k];
                        }
                        terms.push(MpcTerm {
                            node: knot.expansion_node as usize,
                            dof: 1,
                            coef: c2,
                        });
                        terms.push(MpcTerm {
                            node: knot.expansion_node as usize,
                            dof: 2,
                            coef: c3,
                        });
                        for m in 0..3 {
                            let mut coef = 0.0;
                            for (k, rk) in r.iter().enumerate() {
                                coef += geometry::dc(dof + 1, k + 1, m + 1) * rk;
                            }
                            terms.push(MpcTerm {
                                node: knot.rotational_node as usize,
                                dof: m,
                                coef,
                            });
                        }
                    }
                    self.equations.push(Equation { terms });
                }
            }
            // Remove the unused expansion dofs from the system.  For a plane
            // knot only dof 1 is unused, for a line knot dofs 2 and 3.
            let (first, last) = if idim == 2 { (0, 0) } else { (1, 2) };
            self.boundaries.push(Boundary {
                node: knot.expansion_node as usize,
                first_dof: first,
                last_dof: last,
                value: 0.0,
                explicit_value: true,
            });
        }
        Ok(())
    }

    // -- composite shell rigid layer link (knotmpc.f, 3 rotations) ---------

    /// Tie every layer node of a composite shell group to the reference node
    /// with an explicit 3-D rigid rotation.
    ///
    /// `u_layer = u_ref + ω × r` for each layer node, with a dedicated
    /// rotational node `ω` (three dofs).  This is the composite branch of
    /// `knotmpc.f`: the base nodes are not part of any brick, and
    /// `knotmpc.f`'s line/plane reduction cannot describe the six-node
    /// through-thickness cloud, so the full three-rotation form is used.
    fn build_composite_mpcs(&mut self) -> Result<(), ExpandError> {
        if !self.groups.iter().any(|group| group.composite) {
            return Ok(());
        }
        for node in 0..self.model.nodes.len() {
            let groups: Vec<usize> = (0..self.groups.len())
                .filter(|&index| {
                    self.groups[index].source_node == node && self.groups[index].composite
                })
                .collect();
            if groups.is_empty() {
                continue;
            }
            let all_groups = self
                .groups
                .iter()
                .filter(|group| group.source_node == node)
                .count();
            if all_groups < 2 && !self.node_has_any_boundary(node) {
                continue;
            }
            let rotational = self.alloc(node, 1);
            let reference = self.model.nodes[node].id;
            let reference_x = self.model.nodes[node].x;
            for &group_index in &groups {
                let group = self.groups[group_index].clone();
                let mut layer_nodes = Vec::new();
                let layers = group.node_count.saturating_sub(3) / 3;
                for layer in 0..layers {
                    for k in 0..3 {
                        layer_nodes.push(group.base + 3 + 3 * layer as i32 + k);
                    }
                }
                layer_nodes.sort_unstable();
                layer_nodes.dedup();
                for &id in &layer_nodes {
                    let x = self.node_coord(id as usize);
                    let r = sub(x, reference_x);
                    for dof in 0..3usize {
                        let mut terms = vec![
                            MpcTerm {
                                node: id as usize,
                                dof,
                                coef: 1.0,
                            },
                            MpcTerm {
                                node: reference as usize,
                                dof,
                                coef: -1.0,
                            },
                        ];
                        // `(ω × r)_dof`
                        let cross_dof = match dof {
                            0 => r[1] * 0.0 - r[2] * 0.0,
                            _ => 0.0,
                        };
                        let _ = cross_dof;
                        // ω × r = (ω2 r3 - ω3 r2, ω3 r1 - ω1 r3,
                        //          ω1 r2 - ω2 r1).  u = ω × r, so the
                        // equation is u_layer - u_ref - ω × r = 0.
                        let coeff = match dof {
                            0 => [0.0, r[2], -r[1]],
                            1 => [-r[2], 0.0, r[0]],
                            _ => [r[1], -r[0], 0.0],
                        };
                        for (m, &value) in coeff.iter().enumerate() {
                            if value != 0.0 {
                                terms.push(MpcTerm {
                                    node: rotational as usize,
                                    dof: m,
                                    coef: -value,
                                });
                            }
                        }
                        self.equations.push(Equation { terms });
                    }
                }
                self.groups[group_index].knot = Some(Knot {
                    dimension: KnotDimension::Line,
                    rotational_node: rotational,
                    expansion_node: 0,
                    spc_nodes: Vec::new(),
                });
            }
            // Drilling: a rotation about the shell normal produces no
            // displacement in `u = ω × r`; `gen3dboun.f` removes it with an
            // extra relation.  `n·ω = 0` gives the missing third rotational
            // constraint (otherwise the rotational node has a free dof).
            let normal = self.groups[groups[0]].normal;
            let mut imax = 0usize;
            for component in 1..3 {
                if normal[component].abs() > normal[imax].abs() {
                    imax = component;
                }
            }
            if normal[imax].abs() > 1.0e-12 {
                let mut terms = vec![MpcTerm {
                    node: rotational as usize,
                    dof: imax,
                    coef: normal[imax],
                }];
                for (component, &value) in normal.iter().enumerate() {
                    if component != imax && value != 0.0 {
                        terms.push(MpcTerm {
                            node: rotational as usize,
                            dof: component,
                            coef: value,
                        });
                    }
                }
                self.equations.push(Equation { terms });
            }
        }
        Ok(())
    }

    fn node_has_any_boundary(&self, node: usize) -> bool {
        self.model
            .initial_boundary
            .iter()
            .any(|boundary| boundary.node == node)
            || self
                .model
                .steps
                .iter()
                .any(|step| step.boundary.iter().any(|boundary| boundary.node == node))
    }

    // -- plane/axisymmetric mid-plane constraints (gen3dfrom2d.f) ---------

    fn build_plane_mpcs(&mut self) -> Result<(), ExpandError> {
        let mut seen_mpc: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut seen_spc: BTreeSet<(usize, usize)> = BTreeSet::new();
        for (index, element) in self.model.elements.iter().enumerate() {
            let Some(class) = self.classes[index] else {
                continue;
            };
            if !matches!(
                element.etype.family(),
                ElementFamily::PlaneStress
                    | ElementFamily::PlaneStrain
                    | ElementFamily::Axisymmetric
            ) {
                continue;
            }
            let quadratic = class.quadratic;
            let axial = matches!(element.etype.family(), ElementFamily::Axisymmetric);
            let (dc, ds) = if axial {
                let angle = self
                    .sections
                    .get(index)
                    .and_then(|s| s.first())
                    .map(|s| s.thickness[0])
                    .unwrap_or(std::f64::consts::TAU / 180.0);
                ((angle / 2.0).cos(), (angle / 2.0).sin())
            } else {
                (1.0, 0.0)
            };
            for local in 0..element.nodes.len() {
                let Some(Some(group_index)) = self.group_of[index].get(local).copied() else {
                    continue;
                };
                let group = self.groups[group_index].clone();
                let mid = group.base + 1;
                let idof = (mid as usize, 2);
                if seen_spc.insert(idof) {
                    self.boundaries.push(Boundary {
                        node: mid as usize,
                        first_dof: 2,
                        last_dof: 2,
                        value: 0.0,
                        explicit_value: true,
                    });
                }
                for (li, face) in [(0usize, 0i32), (2usize, 2i32)] {
                    let newnode = group.base + face;
                    for idir in 0..3usize {
                        if idir == 2 && element.etype.name().starts_with("CPS") {
                            if !quadratic && li == 0 {
                                let other = group.base + 2;
                                let key = (newnode as usize, 2);
                                if seen_mpc.insert(key) {
                                    self.equations.push(Equation {
                                        terms: vec![
                                            MpcTerm {
                                                node: newnode as usize,
                                                dof: 2,
                                                coef: 1.0,
                                            },
                                            MpcTerm {
                                                node: other as usize,
                                                dof: 2,
                                                coef: 1.0,
                                            },
                                        ],
                                    });
                                }
                            }
                            continue;
                        }
                        let key = (newnode as usize, idir);
                        if !seen_mpc.insert(key) {
                            continue;
                        }
                        let (master_dof, coef) = if axial {
                            if idir == 0 {
                                (0, -dc)
                            } else if idir == 2 {
                                (0, if li == 0 { ds } else { -ds })
                            } else {
                                (1, -1.0)
                            }
                        } else {
                            (idir, -1.0)
                        };
                        self.equations.push(Equation {
                            terms: vec![
                                MpcTerm {
                                    node: newnode as usize,
                                    dof: idir,
                                    coef: 1.0,
                                },
                                MpcTerm {
                                    node: mid as usize,
                                    dof: master_dof,
                                    coef,
                                },
                            ],
                        });
                    }
                }
            }
        }
        Ok(())
    }

    // -- membrane hinge (gen3dmembrane.f) ---------------------------------

    /// `gen3dmembrane.f`: `u(bottom) + u(top) = 2·u(reference)`.
    ///
    /// Coplanar membranes are separate normal groups in the output mesh, so
    /// this hinge is what ties each triangle/quad's two faces to the shared
    /// source node.  Without it `membrane2` has one free out-of-plane rotation
    /// per triangle (singular).
    fn build_membrane_mpcs(&mut self) -> Result<(), ExpandError> {
        for group_index in 0..self.groups.len() {
            let group = self.groups[group_index].clone();
            if group.kind != ExpansionKind::Membrane {
                continue;
            }
            let reference = self.model.nodes[group.source_node].id;
            let bottom = group.base;
            let top = group.base + 2;
            for dof in 0..3usize {
                self.equations.push(Equation {
                    terms: vec![
                        MpcTerm {
                            node: bottom as usize,
                            dof,
                            coef: 1.0,
                        },
                        MpcTerm {
                            node: top as usize,
                            dof,
                            coef: 1.0,
                        },
                        MpcTerm {
                            node: reference as usize,
                            dof,
                            coef: -2.0,
                        },
                    ],
                });
                // `gen3dboun.f`: u(n_2) = u(n) for the mid-thickness node.
                // It is used by the quadratic M3D6/M3D8 -> C3D15/C3D20
                // expansion, where leaving it free produces the spurious
                // mid-thickness FORC/shear rows of `membrane3`.
                self.equations.push(Equation {
                    terms: vec![
                        MpcTerm {
                            node: (group.base + 1) as usize,
                            dof,
                            coef: 1.0,
                        },
                        MpcTerm {
                            node: reference as usize,
                            dof,
                            coef: -1.0,
                        },
                    ],
                });
            }
        }
        Ok(())
    }

    // -- truss hinge + mean rotation (gen3dtruss.f) -----------------------

    fn build_truss_mpcs(&mut self) -> Result<(), ExpandError> {
        for group_index in 0..self.groups.len() {
            let group = self.groups[group_index].clone();
            if group.kind != ExpansionKind::Truss {
                continue;
            }
            let reference = self.model.nodes[group.source_node].id;
            let corners: Vec<usize> = (0..4).map(|k| (group.base + k) as usize).collect();

            // The constraints of `gen3dtruss.f` are three hinge equations
            // (mean section translation = reference translation) plus one
            // mean-rotation equation (`usermpc.f` `MEANROTBS`).  Writing them
            // directly with a section node as dependent creates a cycle: the
            // hinge dependent dof is a master of the mean-rotation MPC.  Build
            // the 4×4 block over the section/reference dofs and eliminate it
            // jointly, so every dependent dof is absent from every master
            // list (acyclic, identical constraint manifold).
            let mut rows = [[0.0f64; 16]; 4];
            for dof in 0..3usize {
                for n in 0..4 {
                    rows[dof][n * 3 + dof] = 1.0;
                }
                rows[dof][12 + dof] = if dof == 2 && self.iflagpl { 0.0 } else { -4.0 };
            }
            // Mean rotation about the truss axis: `usermpc.f` coefficients.
            let aa = normalize(group.tangent).unwrap_or([0.0, 0.0, 1.0]);
            let coords: Vec<[f64; 3]> = corners.iter().map(|&n| self.node_coord(n)).collect();
            let mut cgx = [0.0; 3];
            for x in &coords {
                cgx = add(cgx, *x);
            }
            cgx = scale(cgx, 0.25);
            let mut stdev = 0.0;
            for x in &coords {
                stdev += dot(sub(*x, cgx), sub(*x, cgx));
            }
            stdev = (stdev / 4.0).sqrt();
            let mut coef = [[0.0f64; 3]; 4];
            for (m, x) in coords.iter().enumerate() {
                let mut pi = sub(*x, cgx);
                let c1 = dot(pi, aa);
                pi = sub(pi, scale(aa, c1));
                let c2 = dot(pi, pi);
                if c2 < stdev * 1.0e-10 {
                    continue;
                }
                for j in 0..3 {
                    let c4 = cross(aa, pi)[j];
                    let c9 = c4 / c2;
                    for (n, row) in coef.iter_mut().enumerate() {
                        row[j] += if n == m {
                            c9 * (1.0 - 1.0 / 4.0)
                        } else {
                            -c9 / 4.0
                        };
                    }
                }
            }
            for n in 0..4 {
                for j in 0..3 {
                    rows[3][n * 3 + j] = coef[n][j];
                }
            }

            // Dependent dofs: the three translations of the first section
            // node (kept out of the rotation master list) and the largest
            // mean-rotation coefficient among the other three nodes.  The
            // 4×4 block is then triangular with unit diagonal and the chosen
            // rotation coefficient on the last diagonal.
            let mut best = (0usize, 0usize, 0.0f64);
            for (n, row) in coef.iter().enumerate().skip(1) {
                for (j, value) in row.iter().enumerate() {
                    if value.abs() > best.2 {
                        best = (n, j, value.abs());
                    }
                }
            }
            if best.2 <= 1.0e-12 {
                continue;
            }
            // The largest mean-rotation coefficient is the natural fourth
            // dependent dof, but for some section orientations the resulting
            // 4×4 block is singular (e.g. `truss` group at node 3).  Try the
            // candidates in descending magnitude and keep the first
            // invertible block; the constraint manifold does not depend on
            // which dof is chosen.
            let mut candidates: Vec<(usize, usize, f64)> = Vec::new();
            for (n, row) in coef.iter().enumerate().skip(1) {
                for (j, value) in row.iter().enumerate() {
                    if value.abs() > 1.0e-12 {
                        candidates.push((n, j, value.abs()));
                    }
                }
            }
            candidates.sort_by(|a, b| b.2.partial_cmp(&a.2).unwrap_or(std::cmp::Ordering::Equal));
            let mut selected = None;
            for (n, j, _) in candidates {
                let dep = [0usize, 1, 2, n * 3 + j];
                let mut block = [[0.0f64; 4]; 4];
                for (r, row) in rows.iter().enumerate() {
                    for (c, &d) in dep.iter().enumerate() {
                        block[r][c] = row[d];
                    }
                }
                if let Some(inverse) = invert4(block) {
                    selected = Some((dep, inverse));
                    break;
                }
            }
            let Some((dep, inverse)) = selected else {
                continue;
            };
            for r in 0..4 {
                let mut terms = vec![MpcTerm {
                    node: corners[dep[r] / 3],
                    dof: dep[r] % 3,
                    coef: 1.0,
                }];
                for v in 0..16 {
                    if dep.contains(&v) {
                        continue;
                    }
                    let mut value = 0.0;
                    for k in 0..4 {
                        value += inverse[r][k] * rows[k][v];
                    }
                    if value.abs() <= 1.0e-14 {
                        continue;
                    }
                    let (node, dof) = if v < 12 {
                        (corners[v / 3], v % 3)
                    } else {
                        (reference as usize, v - 12)
                    };
                    terms.push(MpcTerm {
                        node,
                        dof,
                        coef: value,
                    });
                }
                self.equations.push(Equation { terms });
            }
        }
        Ok(())
    }

    /// Mean-rotation MPC for a concentrated moment (`gen3dforc.f`).
    ///
    /// A moment on a merged beam section without a knot creates an angle node
    /// and the `usermpc.f` relation `sum coef·u - nkn·angle = 0`; the moment is
    /// applied to the angle dof.  This is less constraining than the rigid
    /// knot used for prescribed rotations and reproduces the reference
    /// `rot1`/`rot2`/`rot3` response.
    fn build_rotation_mpcs(&mut self) -> Result<(), ExpandError> {
        // The `usermpc.f` angle dof is linearised; the geometric-nonlinear
        // driver updates it as a translation, so an NLGEOM model keeps the
        // rigid knot (best path, same as the equivalent beam on `rot3`).
        if self.has_nlgeom() {
            return Ok(());
        }
        for node in 0..self.model.nodes.len() {
            if self.node_has_rotation_boundary(node) || !self.node_has_rotation_load(node) {
                continue;
            }
            let groups: Vec<usize> = (0..self.groups.len())
                .filter(|&index| self.groups[index].source_node == node)
                .collect();
            if groups.len() != 1 {
                continue;
            }
            let group = self.groups[groups[0]].clone();
            if group.knot.is_some() || group.kind != ExpansionKind::Beam {
                continue;
            }
            let reference = self.model.nodes[node].id;
            let corners: Vec<usize> = (0..4).map(|k| (group.base + k) as usize).collect();
            // Hinge: mean section translation = reference translation.
            for dof in 0..3usize {
                let mut terms = vec![MpcTerm {
                    node: corners[0],
                    dof,
                    coef: 1.0,
                }];
                for &corner in corners.iter().skip(1) {
                    terms.push(MpcTerm {
                        node: corner,
                        dof,
                        coef: 1.0,
                    });
                }
                terms.push(MpcTerm {
                    node: reference as usize,
                    dof,
                    coef: -4.0,
                });
                self.equations.push(Equation { terms });
            }
            // Loaded rotation components (3,4,5 -> axis 0,1,2).
            let mut components = BTreeSet::new();
            for step in &self.model.steps {
                for cload in &step.cload {
                    if cload.node == node && cload.dof >= 3 {
                        components.insert(cload.dof - 3);
                    }
                }
            }
            let coords: Vec<[f64; 3]> = corners.iter().map(|&n| self.node_coord(n)).collect();
            for component in components {
                if component >= 3 {
                    continue;
                }
                let mut axis = [0.0; 3];
                axis[component] = 1.0;
                let coef = mean_rotation_coefficients(&coords, axis);
                let angle = self.alloc(node, 1);
                self.rotation_angles.insert((node, component), angle);
                let mut terms = vec![MpcTerm {
                    node: angle as usize,
                    dof: 0,
                    coef: -4.0,
                }];
                for (n, &corner) in corners.iter().enumerate() {
                    for (j, &value) in coef[n].iter().enumerate() {
                        if value.abs() > 0.0 {
                            terms.push(MpcTerm {
                                node: corner,
                                dof: j,
                                coef: value,
                            });
                        }
                    }
                }
                self.equations.push(Equation { terms });
            }
        }
        Ok(())
    }

    fn node_coord(&self, node: usize) -> [f64; 3] {
        if node < self.model.nodes.len() {
            let id = self.model.nodes[node].id;
            if let Some(generated) = self.generated_at(id) {
                return generated.x;
            }
            self.model.nodes[node].x
        } else {
            let id = node as i32;
            self.gen_x(id)
        }
    }

    // -- finish: build model, sections, loads, mapping ---------------------

    /// Local orientation of one shell layer (`gen3dfrom2d.f`).
    ///
    /// Returns the index into the expanded `orientations` vector.  For a shell
    /// layer it creates a `<old>_shell_<element>` frame whose local x-axis is
    /// the projection of the section 1-direction on the element plane and
    /// whose z-axis is the element normal.
    fn shell_orientation(
        &mut self,
        element: usize,
        old: Option<usize>,
        normal: [f64; 3],
    ) -> Option<usize> {
        let matrix = match old {
            Some(index) => self
                .orientations
                .get(index)
                .map(Orientation::matrix)
                .unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
            None => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let axis = |column: usize| [matrix[0][column], matrix[1][column], matrix[2][column]];
        let a1 = axis(0);
        let a3 = axis(2);
        let dd = dot(a1, normal);
        let mut e1 = if dd.abs() > 0.999_999_999_536 {
            let dz = dot(a3, normal);
            sub(a3, scale(normal, dz))
        } else {
            sub(a1, scale(normal, dd))
        };
        e1 = normalize(e1).unwrap_or([1.0, 0.0, 0.0]);
        let e2 = normalize(cross(normal, e1)).unwrap_or([0.0, 1.0, 0.0]);
        let prefix = old
            .and_then(|index| self.orientations.get(index))
            .map(|orientation| orientation.name.as_str())
            .unwrap_or("");
        let name = format!("{}_shell_{:010}", prefix, self.model.elements[element].id);
        let index = self.orientations.len();
        self.orientations.push(Orientation {
            name,
            point_a: e1,
            point_b: e2,
            rotation_deg: 0.0,
            distribution: None,
        });
        Some(index)
    }

    fn finish(mut self) -> Result<ExpandedModel, ExpandError> {
        let mut warnings = std::mem::take(&mut self.warnings);

        // --- expanded elements (connectivity still as node ids) ----------
        let mut elements: Vec<Element> = Vec::new();
        let mut connectivity_ids: Vec<Vec<i32>> = Vec::new();
        let mut map_element: Vec<ElementExpansion> = Vec::new();
        let mut expanded_for_source: Vec<Vec<usize>> = vec![Vec::new(); self.model.elements.len()];
        let mut section_meta: Vec<Option<(usize, Option<usize>)>> = Vec::new();
        let mut pass_section: Vec<Option<usize>> = Vec::new();
        let mut origins: Vec<Option<ExpansionOrigin>> = Vec::new();
        // Expanded `B32R` bricks keep the source `*BEAM SECTION` as a marker:
        // the solver integrates them with `gauss3d13`/`beamintscheme.f`
        // instead of the generic `C3D20R` 2×2×2 rule (see `e_c3d.f`).
        let mut beam_section: Vec<Option<usize>> = Vec::new();
        let mut composite_next = (self.model.elements.len() as i32)
            .max(self.model.elements.iter().map(|e| e.id).max().unwrap_or(0))
            + 1;

        for (index, element) in self.model.elements.iter().enumerate() {
            let Some(class) = self.classes[index] else {
                // Pass-through element: keep id, type and connectivity.
                let slot = elements.len();
                let ids: Vec<i32> = element
                    .nodes
                    .iter()
                    .map(|&n| {
                        if n == ccx_model::MISSING_NODE {
                            ccx_model::MISSING_NODE as i32
                        } else {
                            self.model.nodes[n].id
                        }
                    })
                    .collect();
                let local_nodes = ids.iter().map(|&id| vec![id as usize]).collect();
                elements.push(element.clone());
                connectivity_ids.push(ids);
                section_meta.push(None);
                pass_section.push(self.model.section_of(index));
                beam_section.push(None);
                origins.push(None);
                expanded_for_source[index].push(slot);
                map_element.push(ElementExpansion {
                    kind: None,
                    expanded: vec![slot],
                    local_nodes,
                });
                continue;
            };

            let local_ids: Vec<Vec<usize>> = (0..element.nodes.len())
                .map(|local| {
                    self.group_of[index][local]
                        .map(|group| {
                            let group = &self.groups[group];
                            let count = if class.composite && class.kind == ExpansionKind::Shell {
                                group.node_count
                            } else if class.kind.is_beam() {
                                8
                            } else {
                                3
                            };
                            (0..count)
                                .map(|k| (group.base + k as i32) as usize)
                                .collect()
                        })
                        .unwrap_or_default()
                })
                .collect();

            let mut slots = Vec::new();
            if class.composite && class.kind == ExpansionKind::Shell {
                let mut orientation_cache: BTreeMap<Option<usize>, usize> = BTreeMap::new();
                for layer in 0..class.layers {
                    let ids =
                        composite_connectivity(index, &self.group_of, &self.groups, layer, class);
                    let id = composite_next;
                    composite_next += 1;
                    let slot = elements.len();
                    elements.push(Element {
                        id,
                        etype: ElementType::parse(class.expanded_type),
                        nodes: Vec::new(),
                        elset: element.elset.clone(),
                    });
                    connectivity_ids.push(ids);
                    let mut meta = self
                        .section(index, 0)
                        .layers
                        .get(layer)
                        .map(|l| (l.material, l.orientation))
                        .or_else(|| {
                            self.model
                                .section_of(index)
                                .map(|s| (self.model.sections[s].material(), None))
                        })
                        .unwrap_or((0, None));
                    if class.kind == ExpansionKind::Shell {
                        let normal = section::center_normal(self.model, index);
                        let old = meta.1;
                        let new = *orientation_cache.entry(old).or_insert_with(|| {
                            self.shell_orientation(index, old, normal)
                                .expect("shell orientation")
                        });
                        meta.1 = Some(new);
                    }
                    let layer_thickness = self
                        .section(index, 0)
                        .layers
                        .get(layer)
                        .map(|layer| layer.thickness)
                        .unwrap_or_else(|| self.section(index, 0).total);
                    let node_section = self.section(index, 0);
                    origins.push(Some(ExpansionOrigin {
                        provenance: ExpansionProvenance::Shell,
                        source_element: index,
                        thickness: layer_thickness,
                        normal: Some(section::center_normal(self.model, index)),
                        offset: node_section.offset[0],
                    }));
                    section_meta.push(Some(meta));
                    pass_section.push(None);
                    beam_section.push(None);
                    slots.push(slot);
                    expanded_for_source[index].push(slot);
                }
            } else {
                let ids = connectivity(index, &self.group_of, &self.groups, class);
                let slot = elements.len();
                elements.push(Element {
                    id: element.id,
                    etype: ElementType::parse(class.expanded_type),
                    nodes: Vec::new(),
                    elset: element.elset.clone(),
                });
                connectivity_ids.push(ids);
                let mut meta = self
                    .model
                    .section_of(index)
                    .map(|s| {
                        let orientation = match &self.model.sections[s] {
                            Section::Solid { orientation, .. }
                            | Section::Shell { orientation, .. }
                            | Section::Membrane { orientation, .. }
                            | Section::Beam { orientation, .. } => *orientation,
                            _ => None,
                        };
                        (self.model.sections[s].material(), orientation)
                    })
                    .unwrap_or((0, None));
                if class.kind == ExpansionKind::Shell {
                    let normal = section::center_normal(self.model, index);
                    meta.1 = self.shell_orientation(index, meta.1, normal);
                }
                let node_section = self.section(index, 0);
                let provenance = match class.kind {
                    ExpansionKind::Beam => ExpansionProvenance::Beam,
                    ExpansionKind::Shell => ExpansionProvenance::Shell,
                    ExpansionKind::Truss => ExpansionProvenance::Truss,
                    ExpansionKind::Plane => ExpansionProvenance::Plane,
                    ExpansionKind::Membrane => ExpansionProvenance::Membrane,
                };
                let normal = match class.kind {
                    ExpansionKind::Shell | ExpansionKind::Membrane | ExpansionKind::Plane => {
                        Some(section::center_normal(self.model, index))
                    }
                    _ => None,
                };
                origins.push(Some(ExpansionOrigin {
                    provenance,
                    source_element: index,
                    thickness: node_section.total,
                    normal,
                    offset: node_section.offset[0],
                }));
                section_meta.push(Some(meta));
                pass_section.push(None);
                beam_section.push(
                    (class.kind == ExpansionKind::Beam
                        && matches!(class.expanded_type, "C3D20" | "C3D20R"))
                    .then(|| self.model.section_of(index))
                    .flatten(),
                );
                slots.push(slot);
                expanded_for_source[index].push(slot);
            }
            map_element.push(ElementExpansion {
                kind: Some(class.kind),
                expanded: slots,
                local_nodes: local_ids,
            });
        }

        // --- which generated nodes are actually used --------------------
        let mut used: BTreeSet<i32> = BTreeSet::new();
        for ids in &connectivity_ids {
            for &id in ids {
                if id != ccx_model::MISSING_NODE as i32 {
                    used.insert(id);
                }
            }
        }
        for equation in &self.equations {
            for term in &equation.terms {
                used.insert(term.node as i32);
            }
        }
        for boundary in &self.boundaries {
            used.insert(boundary.node as i32);
        }

        // --- node table (ascending id) ---------------------------------
        let mut ids: Vec<i32> = used.into_iter().collect();
        ids.sort_unstable();
        let mut nodes = Vec::with_capacity(ids.len());
        let mut parent = Vec::with_capacity(ids.len());
        let mut original_ids = Vec::with_capacity(ids.len());
        let mut node_map = std::collections::HashMap::with_capacity(ids.len());
        for id in &ids {
            let (x, owner) = self.node_origin(*id);
            node_map.insert(*id, nodes.len());
            nodes.push(Node::new(*id, x));
            parent.push(Some(owner));
            original_ids.push(self.model.nodes.get(owner).map(|n| n.id).unwrap_or(*id));
        }

        let mut element_map = std::collections::HashMap::with_capacity(elements.len());
        for (slot, element) in elements.iter_mut().enumerate() {
            element.nodes = connectivity_ids[slot]
                .iter()
                .map(|&id| {
                    if id == ccx_model::MISSING_NODE as i32 {
                        ccx_model::MISSING_NODE
                    } else {
                        node_map.get(&id).copied().unwrap_or(0)
                    }
                })
                .collect();
            element_map.insert(element.id, slot);
        }
        for entry in &mut map_element {
            entry.local_nodes = entry
                .local_nodes
                .iter()
                .map(|ids| {
                    ids.iter()
                        .filter_map(|&id| node_map.get(&(id as i32)).copied())
                        .collect()
                })
                .collect();
        }

        // --- sections ---------------------------------------------------
        let mut sections = Vec::new();
        for slot in 0..elements.len() {
            if let Some(source) = beam_section[slot] {
                // Expanded `B32R`: keep the beam section so `ccx-solver` can
                // select the `C3D20RB` integration/print rule.
                let mut copy = self.model.sections[source].clone();
                set_section_elements(&mut copy, vec![slot]);
                sections.push(copy);
            } else if let Some((material, orientation)) = section_meta[slot] {
                sections.push(Section::Solid {
                    elements: vec![slot],
                    material,
                    orientation,
                    thickness: None,
                });
            } else if let Some(source) = pass_section[slot] {
                let mut copy = self.model.sections[source].clone();
                set_section_elements(&mut copy, vec![slot]);
                sections.push(copy);
            }
        }

        // --- sets -------------------------------------------------------
        let mut node_sets = BTreeMap::new();
        for (name, members) in &self.model.node_sets {
            let mapped: Vec<usize> = members
                .iter()
                .filter_map(|&node| {
                    let id = self.model.nodes.get(node)?.id;
                    node_map.get(&id).copied()
                })
                .collect();
            if !mapped.is_empty() {
                node_sets.insert(name.clone(), mapped);
            }
        }
        let mut element_sets = BTreeMap::new();
        for (name, members) in &self.model.element_sets {
            let mut mapped = Vec::new();
            for &source in members {
                if let Some(slots) = expanded_for_source.get(source) {
                    mapped.extend(slots.iter().copied());
                }
            }
            if !mapped.is_empty() {
                element_sets.insert(name.clone(), mapped);
            }
        }

        // --- steps with mapped BCs/loads -------------------------------
        let mut steps = Vec::with_capacity(self.model.steps.len());
        for step in &self.model.steps {
            let mut copy = step.clone();
            copy.boundary = self.remap_boundaries(&step.boundary, &node_map, &mut warnings);
            copy.cload = self.remap_cloads(&step.cload, &node_map, &mut warnings);
            copy.dload = self.remap_dloads(&step.dload, &expanded_for_source, &mut warnings);
            copy.equations = self.remap_equations(&step.equations, &node_map, &mut warnings);
            copy.boundary_amplitude =
                remap_boundary_amplitude(&step.boundary_amplitude, self.model, &node_map);
            copy.cload_amplitude =
                remap_cload_amplitude(&step.cload_amplitude, self.model, &node_map);
            steps.push(copy);
        }

        let mut element_parent = vec![0usize; elements.len()];
        for (source, slots) in expanded_for_source.iter().enumerate() {
            for &slot in slots {
                if let Some(entry) = element_parent.get_mut(slot) {
                    *entry = source;
                }
            }
        }
        let mut expanded = Model {
            heading: self.model.heading.clone(),
            nodes,
            node_map: node_map.clone(),
            elements,
            element_map,
            node_sets,
            element_sets,
            materials: self.model.materials.clone(),
            sections,
            orientations: self.orientations.clone(),
            distributions: self.model.distributions.clone(),
            initial_boundary: self.remap_boundaries(
                &self.model.initial_boundary,
                &node_map,
                &mut warnings,
            ),
            initial_boundary_amplitude: remap_boundary_amplitude(
                &self.model.initial_boundary_amplitude,
                self.model,
                &node_map,
            ),
            steps,
            physical_constants: self.model.physical_constants.clone(),
            initial_temperature: self
                .model
                .initial_temperature
                .iter()
                .filter_map(|(n, t)| {
                    let id = self.model.nodes.get(*n)?.id;
                    Some((node_map.get(&id).copied()?, *t))
                })
                .collect(),
            initial_temperature_gradient: self
                .model
                .initial_temperature_gradient
                .iter()
                .filter_map(|(n, g)| {
                    let id = self.model.nodes.get(*n)?.id;
                    Some((node_map.get(&id).copied()?, *g))
                })
                .collect(),
            initial_velocity: self
                .model
                .initial_velocity
                .iter()
                .filter_map(|(n, d, v)| {
                    let id = self.model.nodes.get(*n)?.id;
                    Some((node_map.get(&id).copied()?, *d, *v))
                })
                .collect(),
            initial_stress: self.model.initial_stress.clone(),
            initial_plastic_strain: self.model.initial_plastic_strain.clone(),
            amplitudes: self.model.amplitudes.clone(),
            nodal_thickness: self
                .model
                .nodal_thickness
                .iter()
                .filter_map(|(n, t)| {
                    let id = self.model.nodes.get(*n)?.id;
                    Some((node_map.get(&id).copied()?, *t))
                })
                .collect(),
            fields: self.model.fields.clone(),
            section_controls: self.model.section_controls.clone(),
            expansion_origins: origins
                .iter()
                .enumerate()
                .filter_map(|(slot, origin)| origin.map(|origin| (slot, origin)))
                .collect(),
            restart: self.model.restart,
            restart_read: self.model.restart_read,
            ..Model::default()
        };

        // Generated knot/plane boundary conditions.
        for boundary in &self.boundaries {
            let Some(&node) = expanded.node_map.get(&(boundary.node as i32)) else {
                continue;
            };
            if !expanded.initial_boundary.iter().any(|b| {
                b.node == node
                    && b.first_dof == boundary.first_dof
                    && b.last_dof == boundary.last_dof
            }) {
                expanded
                    .initial_boundary
                    .push(Boundary { node, ..*boundary });
            }
        }

        // Constraint equations with expanded node indices.
        let mut mpc = Vec::with_capacity(self.equations.len());
        for equation in &self.equations {
            let terms: Vec<MpcTerm> = equation
                .terms
                .iter()
                .filter_map(|term| {
                    expanded
                        .node_map
                        .get(&(term.node as i32))
                        .map(|&node| MpcTerm {
                            node,
                            dof: term.dof,
                            coef: term.coef,
                        })
                })
                .collect();
            if !terms.is_empty() {
                mpc.push(Equation { terms });
            }
        }

        warn_unsupported(self.model, &mut warnings);

        let groups: Vec<ExpansionGroup> = self
            .groups
            .iter()
            .map(|group| ExpansionGroup {
                kind: group.kind,
                source_node: group.source_node,
                reference_node: self.model.nodes[group.source_node].id,
                nodes: (0..group.node_count as i32)
                    .map(|k| group.base + k)
                    .collect(),
                dependent_nodes: group.dependent.clone(),
                elements: group.members.clone(),
                normal: group.normal,
                tangent: group.tangent,
                direction1: group.direction1,
                offset: group.offset,
                knot: group.knot.clone(),
                composite: group.composite,
            })
            .collect();
        let mut node_groups: Vec<Vec<usize>> = vec![Vec::new(); self.model.nodes.len()];
        for (index, group) in groups.iter().enumerate() {
            node_groups[group.source_node].push(index);
        }
        let mapping = ExpansionMap {
            element: map_element,
            node_groups,
            element_parent,
        };

        Ok(ExpandedModel {
            model: expanded,
            parent,
            groups,
            mpc,
            mapping,
            original_ids,
            warnings,
        })
    }

    fn node_origin(&self, id: i32) -> ([f64; 3], usize) {
        if let Some(generated) = self.generated_at(id) {
            return (generated.x, generated.owner);
        }
        if let Some(index) = self.model.nodes.iter().position(|n| n.id == id) {
            return (self.model.nodes[index].x, index);
        }
        ([0.0; 3], 0)
    }

    fn remap_boundaries(
        &self,
        boundaries: &[Boundary],
        node_map: &std::collections::HashMap<i32, usize>,
        warnings: &mut Vec<String>,
    ) -> Vec<Boundary> {
        // Rotational boundaries on a shell are drilling-projected before they
        // reach the expanded knot (`gen3dboun.f`: `r' = r - (r·n)n`, with the
        // source nodal normal `n`).  Collect the prescribed rotation vector of
        // every source node first; components not named on the card are zero.
        let mut shell_rotation: Vec<[Option<f64>; 3]> = vec![[None; 3]; self.model.nodes.len()];
        for boundary in boundaries {
            if boundary.last_dof < 3 {
                continue;
            }
            let Some(slot) = shell_rotation.get_mut(boundary.node) else {
                continue;
            };
            for dof in boundary.first_dof.max(3)..=boundary.last_dof.min(5) {
                slot[dof - 3] = Some(boundary.value);
            }
        }
        let mut out = Vec::new();
        for boundary in boundaries {
            let original = &self.model.nodes[boundary.node];
            let groups: Vec<&Group> = self
                .groups
                .iter()
                .filter(|g| g.source_node == boundary.node)
                .collect();
            if groups.is_empty() {
                if let Some(&node) = node_map.get(&original.id) {
                    out.push(Boundary { node, ..*boundary });
                }
                continue;
            }
            if let Some(knot) = &groups[0].knot {
                // Translations stay on the reference node, rotations move to
                // the rotational node (`gen3dboun.f`).
                if boundary.first_dof <= 2
                    && let Some(&node) = node_map.get(&original.id)
                {
                    out.push(Boundary {
                        node,
                        first_dof: boundary.first_dof,
                        last_dof: boundary.last_dof.min(2),
                        value: boundary.value,
                        explicit_value: boundary.explicit_value,
                    });
                }
                if boundary.last_dof >= 3
                    && groups
                        .iter()
                        .any(|group| group.kind == ExpansionKind::Shell)
                {
                    // Added below as one projected vector.
                    continue;
                }
                if boundary.last_dof >= 3
                    && let Some(&node) = node_map.get(&knot.rotational_node)
                {
                    out.push(Boundary {
                        node,
                        first_dof: boundary.first_dof.max(3) - 3,
                        last_dof: boundary.last_dof - 3,
                        value: boundary.value,
                        explicit_value: boundary.explicit_value,
                    });
                }
                continue;
            }
            if groups
                .iter()
                .any(|group| group.kind == ExpansionKind::Membrane)
            {
                // `gen3dboun.f` applies an SPC on a membrane node to the
                // source (reference) node only; the `gen3dmembrane.f` hinge
                // `u(bottom)+u(top)=2u(reference)` moves the two layers.
                // Copying the SPC to every layer node fixes the bending
                // rotation and makes the expanded membrane orders of
                // magnitude too stiff.
                if boundary.first_dof <= 2
                    && let Some(&node) = node_map.get(&original.id)
                {
                    out.push(Boundary {
                        node,
                        first_dof: boundary.first_dof,
                        last_dof: boundary.last_dof.min(2),
                        value: boundary.value,
                        explicit_value: boundary.explicit_value,
                    });
                }
            } else if groups
                .iter()
                .any(|group| group.kind == ExpansionKind::Truss)
            {
                // A truss is pin-connected: `gen3dtruss.f` ties the four
                // section nodes to the reference node by a hinge MPC.  The
                // boundary condition acts on that reference node only; copying
                // it to every section node (as `gen3dboun.f` does for a
                // merged beam/shell) would suppress the lateral Poisson
                // contraction and bend the bar.
                if boundary.first_dof <= 2
                    && let Some(&node) = node_map.get(&original.id)
                {
                    out.push(Boundary {
                        node,
                        first_dof: boundary.first_dof,
                        last_dof: boundary.last_dof.min(2),
                        value: boundary.value,
                        explicit_value: boundary.explicit_value,
                    });
                }
            } else if boundary.first_dof <= 2 {
                for &group in &groups {
                    for id in (0..group.node_count as i32).map(|k| group.base + k) {
                        if let Some(&node) = node_map.get(&id) {
                            out.push(Boundary {
                                node,
                                first_dof: boundary.first_dof,
                                last_dof: boundary.last_dof.min(2),
                                value: boundary.value,
                                explicit_value: boundary.explicit_value,
                            });
                        }
                    }
                }
            }
            if boundary.last_dof >= 3 {
                warnings.push(format!(
                    "rotational boundary condition on node {} cannot be represented by the expanded solids",
                    original.id
                ));
            }
        }

        // Apply the shell drilling projection once per node and write the
        // three projected components on the knot rotation node.
        for (node, rotation) in shell_rotation.iter().enumerate() {
            if rotation.iter().all(Option::is_none) {
                continue;
            }
            let groups: Vec<&Group> = self
                .groups
                .iter()
                .filter(|group| group.source_node == node)
                .collect();
            let Some(shell) = groups
                .iter()
                .find(|group| group.kind == ExpansionKind::Shell)
            else {
                continue;
            };
            let Some(knot) = &shell.knot else {
                continue;
            };
            let Some(&target) = node_map.get(&knot.rotational_node) else {
                continue;
            };
            let normal = shell.normal;
            let r = [
                rotation[0].unwrap_or(0.0),
                rotation[1].unwrap_or(0.0),
                rotation[2].unwrap_or(0.0),
            ];
            let projected = sub(r, scale(normal, dot(r, normal)));
            for (component, &value) in projected.iter().enumerate() {
                out.push(Boundary {
                    node: target,
                    first_dof: component,
                    last_dof: component,
                    value,
                    explicit_value: true,
                });
            }
        }
        out
    }

    fn remap_cloads(
        &self,
        cloads: &[Cload],
        node_map: &std::collections::HashMap<i32, usize>,
        warnings: &mut Vec<String>,
    ) -> Vec<Cload> {
        let mut out = Vec::new();
        for cload in cloads {
            let groups: Vec<&Group> = self
                .groups
                .iter()
                .filter(|g| g.source_node == cload.node)
                .collect();
            if groups.is_empty() {
                if let Some(&node) = node_map.get(&self.model.nodes[cload.node].id) {
                    out.push(Cload { node, ..*cload });
                }
                continue;
            }
            if cload.dof >= 3 {
                if let Some(knot) = &groups[0].knot {
                    if let Some(&node) = node_map.get(&knot.rotational_node) {
                        out.push(Cload {
                            node,
                            dof: cload.dof - 3,
                            value: cload.value,
                        });
                    }
                } else if let Some(angle) = self
                    .rotation_angles
                    .get(&(cload.node, cload.dof - 3))
                    .and_then(|angle| node_map.get(angle))
                {
                    out.push(Cload {
                        node: *angle,
                        dof: 0,
                        value: cload.value,
                    });
                } else {
                    warnings.push(format!(
                        "rotational load on node {} cannot be represented by the expanded solids",
                        self.model.nodes[cload.node].id
                    ));
                }
                continue;
            }
            if groups[0].knot.is_some() {
                if let Some(&node) = node_map.get(&self.model.nodes[cload.node].id) {
                    out.push(Cload { node, ..*cload });
                }
                continue;
            }
            if groups
                .iter()
                .any(|group| group.kind == ExpansionKind::Truss)
            {
                // `gen3dtruss.f` ties the section to the original node with a
                // hinge; the load stays on that reference node and the hinge
                // distributes it, exactly like `gen3dforc.f`.
                if let Some(&node) = node_map.get(&self.model.nodes[cload.node].id) {
                    out.push(Cload { node, ..*cload });
                }
                continue;
            }
            // A source node can carry several section groups (two truss bars
            // meeting at a node, a shell/beam junction).  The total source
            // load is split once over all of them; applying the full load to
            // every group would double it.
            let group_count = groups.len().max(1) as f64;
            for &group in &groups {
                let count = if group.kind.is_beam() { 4 } else { 3 };
                let targets: Vec<i32> = (0..count).map(|k| group.base + k).collect();
                let present: Vec<i32> = targets
                    .into_iter()
                    .filter(|id| node_map.contains_key(id))
                    .collect();
                if present.is_empty() {
                    continue;
                }
                let weight = 1.0 / (present.len() as f64 * group_count);
                for id in present {
                    if let Some(&node) = node_map.get(&id) {
                        out.push(Cload {
                            node,
                            dof: cload.dof,
                            value: cload.value * weight,
                        });
                    }
                }
            }
        }
        out
    }

    fn remap_dloads(
        &self,
        dloads: &[Dload],
        expanded_for_source: &[Vec<usize>],
        warnings: &mut Vec<String>,
    ) -> Vec<Dload> {
        let mut out = Vec::new();
        for dload in dloads {
            match dload {
                Dload::Pressure { faces, magnitude } => {
                    let mut mapped = Vec::new();
                    for &(element, face_label) in faces {
                        let class = self.classes.get(element).copied().flatten();
                        let face = match class.and_then(|class| pressure_face(class, face_label)) {
                            Some(face) => face,
                            None => {
                                warnings.push(format!(
                                    "pressure face {face_label} of element {} cannot be mapped to the expanded solid",
                                    self.model.elements[element].id
                                ));
                                continue;
                            }
                        };
                        let slots: Vec<usize> = expanded_for_source
                            .get(element)
                            .into_iter()
                            .flatten()
                            .copied()
                            .collect();
                        let target = match (class.map(|class| class.composite), face_label) {
                            // A composite pressure acts on the outer surface of
                            // the stack, not on every layer interface.
                            (Some(true), FaceLabel::ShellFace(sign)) if slots.len() > 1 => {
                                if sign < 0 {
                                    slots.first().copied().into_iter().collect()
                                } else {
                                    slots.last().copied().into_iter().collect()
                                }
                            }
                            _ => slots,
                        };
                        for slot in target {
                            mapped.push((slot, face));
                        }
                    }
                    if !mapped.is_empty() {
                        out.push(Dload::Pressure {
                            faces: mapped,
                            magnitude: *magnitude,
                        });
                    }
                }
                Dload::Gravity { elements, .. }
                | Dload::Newton { elements, .. }
                | Dload::BodyForce { elements, .. }
                | Dload::Centrifugal { elements, .. } => {
                    let mut mapped = Vec::new();
                    for &element in elements {
                        if let Some(slots) = expanded_for_source.get(element) {
                            mapped.extend(slots.iter().copied());
                        }
                    }
                    let mut copy = dload.clone();
                    set_dload_elements(&mut copy, mapped);
                    out.push(copy);
                }
                Dload::NetworkPressure { faces, node } => {
                    let mut mapped = Vec::new();
                    for &(element, face) in faces {
                        let new_face = match self.classes.get(element).copied().flatten() {
                            Some(class) => pressure_face(class, face),
                            None => Some(face),
                        };
                        if let Some(new_face) = new_face {
                            for &slot in expanded_for_source.get(element).into_iter().flatten() {
                                mapped.push((slot, new_face));
                            }
                        }
                    }
                    out.push(Dload::NetworkPressure {
                        faces: mapped,
                        node: *node,
                    });
                }
                Dload::NonUniformPressure {
                    faces,
                    label,
                    values,
                } => {
                    let mut mapped = Vec::new();
                    for &(element, face) in faces {
                        let new_face = match self.classes.get(element).copied().flatten() {
                            Some(class) => pressure_face(class, face),
                            None => Some(face),
                        };
                        if let Some(new_face) = new_face {
                            for &slot in expanded_for_source.get(element).into_iter().flatten() {
                                mapped.push((slot, new_face));
                            }
                        }
                    }
                    out.push(Dload::NonUniformPressure {
                        faces: mapped,
                        label: label.clone(),
                        values: values.clone(),
                    });
                }
            }
        }
        out
    }

    fn remap_equations(
        &self,
        equations: &[Equation],
        node_map: &std::collections::HashMap<i32, usize>,
        warnings: &mut Vec<String>,
    ) -> Vec<Equation> {
        let mut out = Vec::new();
        for equation in equations {
            let mut terms = Vec::new();
            let mut ok = true;
            for term in &equation.terms {
                let id = self.model.nodes[term.node].id;
                match node_map.get(&id) {
                    Some(&node) => terms.push(MpcTerm {
                        node,
                        dof: term.dof,
                        coef: term.coef,
                    }),
                    None => {
                        warnings.push(format!(
                            "equation references node {} of a 1-D/2-D mesh; it cannot be mapped",
                            id
                        ));
                        ok = false;
                        break;
                    }
                }
            }
            if ok && !terms.is_empty() {
                out.push(Equation { terms });
            }
        }
        out
    }
}
// ---------------------------------------------------------------------------
// Helpers used by the builder
// ---------------------------------------------------------------------------

fn covariance(points: &[[f64; 3]]) -> [[f64; 3]; 3] {
    if points.is_empty() {
        return [[0.0; 3]; 3];
    }
    let mut mean = [0.0; 3];
    for x in points {
        mean = add(mean, *x);
    }
    mean = scale(mean, 1.0 / points.len() as f64);
    let mut s = [[0.0; 3]; 3];
    for x in points {
        let r = sub(*x, mean);
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += r[i] * r[j];
            }
        }
    }
    let n = points.len() as f64;
    for row in &mut s {
        for value in row {
            *value /= n;
        }
    }
    s
}

fn outer2(e: [f64; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = 2.0 * e[i] * e[j];
        }
    }
    out
}

fn local_of(model: &Model, element: usize, node: usize) -> usize {
    model.elements[element]
        .nodes
        .iter()
        .position(|&n| n == node)
        .unwrap_or(0)
}

fn connectivity(
    index: usize,
    group_of: &[Vec<Option<usize>>],
    groups: &[Group],
    class: ElementClass,
) -> Vec<i32> {
    if class.kind.is_beam() {
        let n1 = groups[group_of[index][0].expect("group")].base;
        let n2 = groups[group_of[index][1].expect("group")].base;
        // `gen3dfrom1d.f` lines 80–122: connection points 2/3/6/7 are taken
        // from the **third** axial station (`nodeb(*,nope)`), not the middle
        // one.  Using `n2` here put two of the eight brick corners at the
        // mid-span station (z=5 for an L=10 B32R) and inflated the volume by
        // 16.7 %.
        let mut kon = vec![n1, n2, n2 + 1, n1 + 1, n1 + 3, n2 + 3, n2 + 2, n1 + 2];
        if class.quadratic {
            let n3 = groups[group_of[index][2].expect("group")].base;
            kon[1] = n3;
            kon[2] = n3 + 1;
            kon[5] = n3 + 3;
            kon[6] = n3 + 2;
            // Midside nodes stay on the middle station except the four
            // thickness-edge nodes (10, 12, 14, 16) which use the third
            // station in `gen3dfrom1d.f`.
            kon.extend_from_slice(&[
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
        }
        kon
    } else {
        let nedge = class.nedge;
        let total = class.nodes;
        let mut kon = vec![0i32; total];
        for k in 0..nedge {
            let base = groups[group_of[index][k].expect("group")].base;
            kon[k] = base;
            kon[nedge + k] = base + 2;
        }
        if class.quadratic {
            for k in nedge..2 * nedge {
                let base = groups[group_of[index][k].expect("group")].base;
                kon[nedge + k] = base;
                kon[2 * nedge + k] = base + 2;
            }
            for k in 0..nedge {
                let base = groups[group_of[index][k].expect("group")].base;
                kon[4 * nedge + k] = base + 1;
            }
        }
        kon
    }
}

fn composite_connectivity(
    index: usize,
    group_of: &[Vec<Option<usize>>],
    groups: &[Group],
    layer: usize,
    class: ElementClass,
) -> Vec<i32> {
    let nedge = class.nedge;
    let mut kon = vec![0i32; class.nodes];
    let block =
        |local: usize| groups[group_of[index][local].expect("group")].base + 3 * (layer as i32 + 1);
    for k in 0..nedge {
        let base = block(k);
        kon[k] = base;
        kon[nedge + k] = base + 2;
    }
    if class.quadratic {
        for k in nedge..2 * nedge {
            let base = block(k);
            kon[nedge + k] = base;
            kon[2 * nedge + k] = base + 2;
        }
        for k in 0..nedge {
            let base = block(k);
            kon[4 * nedge + k] = base + 1;
        }
    }
    kon
}

fn pressure_face(_class: ElementClass, face: FaceLabel) -> Option<FaceLabel> {
    match face {
        FaceLabel::ShellFace(sign) => Some(FaceLabel::S(if sign < 0 { 1 } else { 2 })),
        FaceLabel::P(n) => {
            if (1..=4).contains(&n) {
                Some(FaceLabel::S(n + 2))
            } else {
                None
            }
        }
        FaceLabel::S(n) => Some(FaceLabel::S(n)),
    }
}

fn set_section_elements(section: &mut Section, elements: Vec<usize>) {
    match section {
        Section::Solid { elements: e, .. }
        | Section::Shell { elements: e, .. }
        | Section::Membrane { elements: e, .. }
        | Section::Beam { elements: e, .. }
        | Section::Fluid { elements: e, .. }
        | Section::User { elements: e, .. }
        | Section::Discrete { elements: e, .. } => *e = elements,
    }
}

fn set_dload_elements(dload: &mut Dload, elements: Vec<usize>) {
    match dload {
        Dload::Gravity { elements: e, .. }
        | Dload::BodyForce { elements: e, .. }
        | Dload::Centrifugal { elements: e, .. }
        | Dload::Newton { elements: e, .. } => *e = elements,
        _ => {}
    }
}

fn remap_boundary_amplitude(
    map: &BTreeMap<(usize, usize), String>,
    model: &Model,
    node_map: &std::collections::HashMap<i32, usize>,
) -> BTreeMap<(usize, usize), String> {
    map.iter()
        .filter_map(|((node, dof), name)| {
            let id = model.nodes.get(*node)?.id;
            Some(((node_map.get(&id).copied()?, *dof), name.clone()))
        })
        .collect()
}

fn remap_cload_amplitude(
    map: &BTreeMap<(usize, usize), String>,
    model: &Model,
    node_map: &std::collections::HashMap<i32, usize>,
) -> BTreeMap<(usize, usize), String> {
    map.iter()
        .filter_map(|((node, dof), name)| {
            let id = model.nodes.get(*node)?.id;
            Some(((node_map.get(&id).copied()?, *dof), name.clone()))
        })
        .collect()
}

/// `usermpc.f` mean-rotation coefficients over four section nodes.
fn mean_rotation_coefficients(coords: &[[f64; 3]], axis: [f64; 3]) -> [[f64; 3]; 4] {
    let aa = normalize(axis).unwrap_or([0.0, 0.0, 1.0]);
    let mut cgx = [0.0; 3];
    for x in coords {
        cgx = add(cgx, *x);
    }
    cgx = scale(cgx, 0.25);
    let mut stdev = 0.0;
    for x in coords {
        stdev += dot(sub(*x, cgx), sub(*x, cgx));
    }
    stdev = (stdev / 4.0).sqrt();
    let mut coef = [[0.0f64; 3]; 4];
    for (m, x) in coords.iter().enumerate() {
        let mut pi = sub(*x, cgx);
        let c1 = dot(pi, aa);
        pi = sub(pi, scale(aa, c1));
        let c2 = dot(pi, pi);
        if c2 < stdev * 1.0e-10 {
            continue;
        }
        for j in 0..3 {
            let c9 = cross(aa, pi)[j] / c2;
            for (n, row) in coef.iter_mut().enumerate() {
                row[j] += if n == m {
                    c9 * (1.0 - 1.0 / 4.0)
                } else {
                    -c9 / 4.0
                };
            }
        }
    }
    coef
}

/// Inverse of a 4×4 matrix by Gauss–Jordan with partial pivoting.
///
/// Used to eliminate the truss hinge + mean-rotation block jointly so the
/// generated MPCs are acyclic (`gen3dtruss.f`/`usermpc.f`).
fn invert4(mut a: [[f64; 4]; 4]) -> Option<[[f64; 4]; 4]> {
    let mut inverse = [[0.0f64; 4]; 4];
    for (i, row) in inverse.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for column in 0..4 {
        let pivot = (column..4).max_by(|&i, &j| {
            a[i][column]
                .abs()
                .partial_cmp(&a[j][column].abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        })?;
        if a[pivot][column].abs() <= 1.0e-14 {
            return None;
        }
        a.swap(column, pivot);
        inverse.swap(column, pivot);
        let scale = 1.0 / a[column][column];
        for value in &mut a[column] {
            *value *= scale;
        }
        for value in &mut inverse[column] {
            *value *= scale;
        }
        for row in 0..4 {
            if row == column {
                continue;
            }
            let factor = a[row][column];
            if factor == 0.0 {
                continue;
            }
            for k in 0..4 {
                a[row][k] -= factor * a[column][k];
                inverse[row][k] -= factor * inverse[column][k];
            }
        }
    }
    Some(inverse)
}

fn warn_unsupported(model: &Model, warnings: &mut Vec<String>) {
    let has_1d2d = model.elements.iter().any(|e| {
        matches!(
            e.etype.family(),
            ElementFamily::PlaneStress
                | ElementFamily::PlaneStrain
                | ElementFamily::Axisymmetric
                | ElementFamily::Membrane
                | ElementFamily::Truss
                | ElementFamily::Beam
                | ElementFamily::Shell
        )
    });
    if !has_1d2d {
        return;
    }
    if !model.ties.is_empty() {
        warnings.push("*TIE on a 1-D/2-D model is not re-generated by ccx-expand".into());
    }
    if !model.contact_pairs.is_empty() {
        warnings.push("*CONTACT PAIR on a 1-D/2-D model is not re-generated by ccx-expand".into());
    }
    if !model.transforms.is_empty() {
        warnings.push("*TRANSFORM is not mapped by ccx-expand".into());
    }
    if !model.mpcs.is_empty() {
        warnings.push("*MPC on a 1-D/2-D model is not re-generated by ccx-expand".into());
    }
    if !model.initial_equations.is_empty() {
        warnings.push("*EQUATION on a 1-D/2-D model is only mapped when its nodes survive".into());
    }
    if !model.couplings.is_empty() {
        warnings.push("*COUPLING is not mapped by ccx-expand".into());
    }
    if !model.rigid_bodies.is_empty() {
        warnings.push("*RIGID BODY is not mapped by ccx-expand".into());
    }
}
