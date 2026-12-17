//! Block-oriented parser turning the expanded line stream into a [`Model`].

use ccx_model::{
    Adjust, Amplitude, BeamShape, Boundary, BucklingOptions, Cflux, Cload, ComplexFrequencyKind,
    ComplexFrequencyOptions, ContactDamping, ContactPair, ContactPrintRequest, ContactTotals,
    ContactType, Controls, CoupledOptions, Coupling, CouplingKind, CreepKind, CreepLaw,
    CyclicModeSelection, DamageCriterion, DamageEvolution, DamageInitiation, DataTableKind, Dflux,
    DiscreteKind, DistributingCoupling, Distribution, DistributionRow, Dload, DynamicOptions,
    Elastic, ElasticType, Element, ElementFamily, ElementType, Equation, FaceLabel, Field, Film,
    FrequencyOptions, Friction, GapConductance, GapDefinition, GapEntry, GapHeatGeneration,
    HardeningKind, HeatLabel, HeatTransferOptions, Hyperelastic, HyperelasticBase,
    HyperelasticKind, InitialSolution, InitialTensor, MISSING_NODE, ModalDamping, ModeDamping,
    ModelChange, ModelChangeKind, MohrCoulomb, MohrCoulombHardening, MohrCoulombHardeningRow,
    MohrCoulombRow, MpcDefinition, MpcTerm, NetworkMpc, Orientation, OutputOptions, OutputRequest,
    PlasticTable, PressureOverclosure, PretensionSection, Procedure, Radiate, RateDependent,
    RestartOptions, RigidBody, Section, SectionControls, SectionPrintRequest, ShellLayer,
    StaticSchedule, Step, SubstructureOptions, Surface, SurfaceBehavior, SurfaceInteraction,
    TemperatureLoad, Tie, TimeIncrementationControls, Transform, TransformF, TransformKind,
    UserElementDef, UserMaterial, UserMaterialKind, ViscoOptions,
};

use crate::error::ParseError;
use crate::keywords::{Keyword, Params};
use crate::lexer::{
    Loc, SourceLine, fields, fields_keep_empty, fields_ref_into, normalize_name, parse_f64,
};

/// One keyword together with the data lines that follow it.
struct Block {
    keyword: String,
    params: Params,
    loc: Loc,
    data: Vec<SourceLine>,
}

/// State of the step currently being read.
struct StepState {
    step: Step,
    loc: Loc,
    boundary_cleared: bool,
    cload_cleared: bool,
    dload_cleared: bool,
    temperature_cleared: bool,
    dflux_cleared: bool,
    cflux_cleared: bool,
    film_cleared: bool,
    radiate_cleared: bool,
}

/// Parse a pre-expanded line stream.
pub fn parse(lines: Vec<SourceLine>) -> Result<(ccx_model::Model, Vec<String>), ParseError> {
    let blocks = build_blocks(lines);
    let three_dimensional = prescan_three_dimensional(&blocks);
    let mut parser = Parser {
        // CalculiX sizes its node array from the whole deck before reading it,
        // so an `*ELEMENT` may reference a node whose `*NODE` line comes
        // later (`beammrlin_diff`: `*ELEMENT, TYPE=DCOUP3D` with node 268
        // above the `*NODE` card that defines it).  Pre-create every node in
        // deck order; `nodes()` then fills in the coordinates.
        model: prescan_nodes(&blocks)?,
        warnings: Vec::new(),
        three_dimensional,
        current_material: None,
        current_interaction: None,
        step: None,
        pending_sections: Vec::new(),
        pending_refs: Vec::new(),
        pending_coupling: None,
        pending_change: None,
    };
    let element_count: usize = blocks
        .iter()
        .filter(|block| Keyword::parse(&block.keyword) == Keyword::Element)
        .map(|block| block.data.len())
        .sum();
    parser.model.elements.reserve(element_count);
    parser.model.element_map.reserve(element_count);
    for block in &blocks {
        parser.handle(block)?;
    }
    parser.finish();
    Ok((parser.model, parser.warnings))
}

fn build_blocks(lines: Vec<SourceLine>) -> Vec<Block> {
    let mut blocks = Vec::new();
    let mut current: Option<Block> = None;
    for line in lines {
        let trimmed = line.text.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('*') {
            if let Some(block) = current.take() {
                blocks.push(block);
            }
            let (name, params) = match rest.split_once(',') {
                Some((name, params)) => (name, Some(params)),
                None => (rest, None),
            };
            current = Some(Block {
                keyword: normalize_name(name),
                params: Params::parse(params),
                loc: line.loc(),
                data: Vec::new(),
            });
        } else if let Some(block) = current.as_mut() {
            block.data.push(line);
        }
        // Lines before the first keyword are silently ignored.
    }
    if let Some(block) = current.take() {
        blocks.push(block);
    }
    blocks
}

/// Detect whether the deck contains three-dimensional, membrane, beam or
/// shell elements. Used for the `*BOUNDARY` default dof range (1-3 vs 1-2).
fn prescan_three_dimensional(blocks: &[Block]) -> bool {
    blocks.iter().any(|block| {
        if Keyword::parse(&block.keyword) != Keyword::Element {
            return false;
        }
        block.params.get("TYPE").is_some_and(|name| {
            let etype = ElementType::parse(name);
            matches!(
                etype.family(),
                ElementFamily::Solid3D
                    | ElementFamily::Shell
                    | ElementFamily::Beam
                    | ElementFamily::Membrane
                    | ElementFamily::Fluid
            )
        })
    })
}

/// Create every node of the deck (in `*NODE` order) with zero coordinates.
///
/// The coordinates are filled in by [`Parser::nodes`] when the block is
/// reached.  This mirrors the pre-sizing of `nk`/`co` in `../src/readinput.c`
/// and lets an `*ELEMENT` reference a node defined further down the deck.
fn prescan_nodes(blocks: &[Block]) -> Result<ccx_model::Model, ParseError> {
    let mut model = ccx_model::Model::new();
    let node_count: usize = blocks
        .iter()
        .filter(|block| Keyword::parse(&block.keyword) == Keyword::Node)
        .map(|block| block.data.len())
        .sum();
    model.nodes.reserve(node_count);
    model.node_map.reserve(node_count);
    let mut fields_buf: Vec<&str> = Vec::new();
    for block in blocks {
        if Keyword::parse(&block.keyword) != Keyword::Node {
            continue;
        }
        for line in &block.data {
            fields_ref_into(&line.text, &mut fields_buf);
            if fields_buf.is_empty() {
                continue;
            }
            let loc = line.loc();
            let id = parse_i32(fields_buf[0], &loc, "node id")?;
            model
                .add_node(id, [0.0; 3])
                .map_err(|e| loc.error(e.to_string()))?;
        }
    }
    Ok(model)
}

/// A section definition whose set/material references are resolved once the
/// whole deck has been read. CalculiX decks occasionally place a material (or
/// the set a section applies to) after the section itself.
enum PendingSection {
    Solid {
        elset: String,
        material: Option<String>,
        orientation: Option<String>,
        thickness: Option<f64>,
    },
    Shell {
        elset: String,
        material: Option<String>,
        orientation: Option<String>,
        thickness: f64,
        offset: f64,
        nodal_thickness: bool,
        composite: bool,
        layers: Vec<(f64, String, Option<String>)>,
    },
    Membrane {
        elset: String,
        material: Option<String>,
        orientation: Option<String>,
        thickness: f64,
        offset: f64,
        nodal_thickness: bool,
        composite: bool,
        layers: Vec<(f64, String, Option<String>)>,
    },
    Beam {
        elset: String,
        material: Option<String>,
        orientation: Option<String>,
        thickness: [f64; 2],
        shape: Option<BeamShape>,
        normal: Option<[f64; 3]>,
        offset: [f64; 2],
        nodal_thickness: bool,
        general_props: Option<Vec<f64>>,
    },
    Fluid {
        elset: String,
        material: Option<String>,
        kind: Option<String>,
        constants: Vec<f64>,
        liquid: bool,
        manning: bool,
    },
    User {
        elset: String,
        material: Option<String>,
        constants: Vec<f64>,
    },
    Discrete {
        elset: String,
        kind: DiscreteKind,
        value: f64,
        dof: Option<usize>,
        dof2: Option<usize>,
    },
}

/// A model-definition card that references node/element sets which may only
/// be defined later in the deck.
enum PendingRef {
    Transform {
        nset: String,
        kind: TransformKind,
        params: [f64; 6],
    },
    Coupling {
        name: String,
        kind: CouplingKind,
        surface_name: Option<String>,
        nodes_name: Option<String>,
        ref_node: Option<i32>,
        ref_set: Option<String>,
        dofs: Vec<usize>,
        orientation: Option<String>,
        cyclic_symmetry: bool,
    },
    RigidBody {
        nset: Option<String>,
        elset: Option<String>,
        ref_node: Option<i32>,
        rot_node: Option<i32>,
    },
    NodalThickness {
        nset: String,
        thickness: [f64; 2],
    },
    /// A `*COUPLING` waiting for its `*KINEMATIC`/`*DISTRIBUTING` card.
    CouplingKind {
        name: String,
        surface: Option<String>,
        ref_node: Option<i32>,
        ref_set: Option<String>,
        orientation: Option<String>,
    },
    /// `*DISTRIBUTING COUPLING` waiting for its element set and node sets.
    DistributingCoupling {
        elset: String,
        rows: Vec<(String, f64)>,
    },
    /// `*PRE-TENSION SECTION` waiting for its surface/node/element names.
    PretensionSection {
        surface: Option<String>,
        element: Option<String>,
        node: Option<String>,
        normal: [f64; 3],
    },
    /// `*ADJUST` waiting for its node set/surface.
    Adjust {
        nset: Option<String>,
        surface: Option<String>,
        value: Option<f64>,
        /// Explicit node ids from the data lines.
        nodes: Vec<i32>,
    },
    /// `*GAP` waiting for its element set.
    Gap {
        elset: String,
        entries: Vec<GapEntry>,
    },
}

struct Parser {
    model: ccx_model::Model,
    warnings: Vec<String>,
    three_dimensional: bool,
    current_material: Option<usize>,
    /// Index into [`ccx_model::Model::interactions`] of the interaction the
    /// next `*FRICTION`/`*GAP CONDUCTANCE` card belongs to.
    current_interaction: Option<usize>,
    step: Option<StepState>,
    pending_sections: Vec<(PendingSection, Loc)>,
    pending_refs: Vec<(PendingRef, Loc)>,
    pending_coupling: Option<(PendingRef, Loc)>,
    /// Index into `Model::changes` of a `*CHANGE FRICTION` /
    /// `*CHANGE SURFACE BEHAVIOR` record whose following sub-card has not
    /// been read yet.
    pending_change: Option<usize>,
}

impl Parser {
    fn handle(&mut self, block: &Block) -> Result<(), ParseError> {
        match Keyword::parse(&block.keyword) {
            Keyword::Heading => self.heading(block),
            Keyword::Node => self.nodes(block),
            Keyword::Nset => self.nset(block),
            Keyword::Element => self.elements(block),
            Keyword::Elset => self.elset(block),
            Keyword::Material => self.material(block),
            Keyword::Elastic => self.elastic(block),
            Keyword::Density => self.scalar_property(block, ScalarProperty::Density),
            Keyword::Expansion => self.expansion(block),
            Keyword::Conductivity => self.conductivity(block),
            Keyword::SpecificHeat => self.specific_heat(block),
            Keyword::Plastic => self.plastic(block),
            Keyword::MohrCoulomb => self.mohr_coulomb(block),
            Keyword::MohrCoulombHardening => self.mohr_coulomb_hardening(block),
            Keyword::Hyperelastic => self.hyperelastic(block),
            Keyword::Creep => self.creep(block),
            Keyword::RateDependent => self.rate_dependent(block),
            Keyword::DamageInitiation => self.damage_initiation(block),
            Keyword::DamageEvolution => self.damage_evolution(block),
            Keyword::Damping => self.damping(block),
            Keyword::CyclicHardening => self.cyclic_hardening(block),
            Keyword::UserMaterial => self.user_material(block),
            Keyword::SolidSection => self.solid_section(block),
            Keyword::ShellSection => self.shell_section(block),
            Keyword::Membrane => self.membrane_section(block),
            Keyword::BeamSection => self.beam_section(block),
            Keyword::FluidSection => self.fluid_section(block),
            Keyword::UserSection => self.user_section(block),
            Keyword::Spring => self.discrete_section(block, DiscreteKind::Spring),
            Keyword::Mass => self.discrete_section(block, DiscreteKind::Mass),
            Keyword::Orientation => self.orientation(block),
            Keyword::Distribution => self.distribution(block),
            Keyword::Amplitude => self.amplitude(block),
            Keyword::Transform => self.transform(block),
            Keyword::TransformF => self.transform_f(block),
            Keyword::Coupling => self.coupling(block),
            Keyword::Kinematic => self.coupling_kind(block, CouplingKind::Kinematic),
            Keyword::Distributing => self.coupling_kind(block, CouplingKind::Distributing),
            Keyword::RigidBody => self.rigid_body(block),
            Keyword::ContactPair => self.contact_pair(block),
            Keyword::Tie => self.tie(block),
            Keyword::Adjust => self.adjust(block),
            Keyword::SurfaceInteraction => self.surface_interaction(block),
            Keyword::SurfaceBehavior => self.surface_behavior(block),
            Keyword::Friction => self.friction(block),
            Keyword::ContactDamping => self.contact_damping(block),
            Keyword::GapConductance => self.gap_conductance(block),
            Keyword::GapHeatGeneration => self.gap_heat_generation(block),
            Keyword::Gap => self.gap(block),
            Keyword::DistributingCoupling => self.distributing_coupling(block),
            Keyword::PretensionSection => self.pretension_section(block),
            Keyword::ChangeMaterial => self.change_material(block),
            Keyword::ChangeSolidSection => self.change_solid_section(block),
            Keyword::ChangePlastic => self.change_plastic(block),
            Keyword::ChangeFriction => self.change_friction(block),
            Keyword::ChangeSurfaceBehavior => self.change_surface_behavior(block),
            Keyword::ChangeContactType => self.change_contact_type(block),
            Keyword::ModelChange => self.model_change(block),
            Keyword::Mpc => self.mpc(block),
            Keyword::NetworkMpc => self.network_mpc(block),
            Keyword::UserElement => self.user_element(block),
            Keyword::NodalThickness => self.nodal_thickness(block),
            Keyword::Normal => self.normal(block),
            Keyword::Field => self.field(block),
            Keyword::SectionControls => self.section_controls(block),
            Keyword::Controls => self.controls(block),
            Keyword::Surface => self.surface(block),
            Keyword::Boundary => self.boundary(block),
            Keyword::Cload => self.cload(block),
            Keyword::Dload => self.dload(block),
            Keyword::Dsload => self.dsload(block),
            Keyword::Equation => self.equation(block),
            Keyword::InitialConditions => self.initial_conditions(block),
            Keyword::PhysicalConstants => self.physical_constants(block),
            Keyword::Temperature => self.temperature(block),
            Keyword::Dflux => self.dflux(block),
            Keyword::Cflux => self.cflux(block),
            Keyword::Film => self.film(block),
            Keyword::Radiate => self.radiate(block),
            Keyword::Step => self.start_step(block),
            Keyword::Static => self.procedure(block, Procedure::Static),
            Keyword::Dynamic => self.procedure(block, Procedure::Dynamic),
            Keyword::Frequency => self.procedure(block, Procedure::Frequency),
            Keyword::ComplexFrequency => self.complex_frequency(block),
            Keyword::SelectCyclicSymmetryModes => self.select_cyclic_modes(block),
            Keyword::Buckle => self.procedure(block, Procedure::Buckle),
            Keyword::HeatTransfer => self.procedure(block, Procedure::HeatTransfer),
            Keyword::CoupledTemperatureDisplacement => {
                self.procedure(block, Procedure::CoupledTemperatureDisplacement)
            }
            Keyword::Visco => self.visco(block),
            Keyword::ModalDamping => self.modal_damping(block),
            Keyword::NoAnalysis => self.no_analysis(block),
            Keyword::SectionPrint => self.section_print(block),
            Keyword::Output => self.step_output_options(block),
            Keyword::Restart => self.restart(block),
            Keyword::Substructure => self.substructure(block),
            Keyword::NodePrint => self.output(block, OutputKind::NodePrint),
            Keyword::ElPrint => self.output(block, OutputKind::ElPrint),
            Keyword::NodeFile => self.output(block, OutputKind::NodeFile),
            Keyword::ElFile => self.output(block, OutputKind::ElFile),
            Keyword::ContactFile => self.output(block, OutputKind::ContactFile),
            Keyword::ContactPrint => self.contact_print(block),
            Keyword::EndStep => self.end_step(block),
            Keyword::Unknown => {
                self.warn(
                    &block.loc,
                    format!("unsupported keyword *{} ignored", block.keyword),
                );
                Ok(())
            }
        }
    }

    fn finish(&mut self) {
        self.resolve_sections();
        self.resolve_refs();
        if let Some(state) = self.step.take() {
            self.warn(&state.loc, "*STEP without *END STEP (step kept)");
            self.model.steps.push(state.step);
        }
    }

    /// Resolve the set-dependent model cards collected in [`PendingRef`].
    fn resolve_refs(&mut self) {
        let pending = std::mem::take(&mut self.pending_refs);
        for (reference, loc) in pending {
            match reference {
                PendingRef::Transform { nset, kind, params } => {
                    let Some(nodes) = self.model.node_set(&nset).cloned() else {
                        self.warn(
                            &loc,
                            format!("*TRANSFORM references unknown node set '{nset}', ignored"),
                        );
                        continue;
                    };
                    self.model.transforms.push(Transform {
                        name: nset.to_ascii_uppercase(),
                        kind,
                        params,
                        nodes,
                    });
                }
                PendingRef::NodalThickness { nset, thickness } => {
                    let Some(nodes) = self.model.node_set(&nset).cloned() else {
                        self.warn(
                            &loc,
                            format!(
                                "*NODAL THICKNESS references unknown node set '{nset}', ignored"
                            ),
                        );
                        continue;
                    };
                    for node in nodes {
                        if let Some(entry) = self
                            .model
                            .nodal_thickness
                            .iter_mut()
                            .find(|(n, _)| *n == node)
                        {
                            entry.1 = thickness;
                        } else {
                            self.model.nodal_thickness.push((node, thickness));
                        }
                    }
                }
                PendingRef::RigidBody {
                    nset,
                    elset,
                    ref_node,
                    rot_node,
                } => {
                    let ref_node = self.resolve_node_id(ref_node);
                    let rot_node = self.resolve_node_id(rot_node);
                    self.model.rigid_bodies.push(RigidBody {
                        nset,
                        elset,
                        ref_node,
                        rot_node,
                    });
                }
                PendingRef::CouplingKind { .. } => {
                    // A *KINEMATIC/*DISTRIBUTING without a preceding
                    // *COUPLING.  CalculiX silently ignores it (the card is
                    // only a dependent card of *COUPLING).
                }
                PendingRef::DistributingCoupling { elset, rows } => {
                    let element = self
                        .model
                        .element_set(&elset)
                        .and_then(|set| set.first().copied());
                    if element.is_none() {
                        self.warn(
                            &loc,
                            format!(
                                "*DISTRIBUTING COUPLING references unknown element set \
                                 '{elset}', ignored"
                            ),
                        );
                        continue;
                    }
                    let element = element.expect("checked above");
                    let ref_node = self.model.elements[element].nodes.first().copied();
                    let mut weights = Vec::new();
                    for (token, weight) in rows {
                        match parse_i32_opt(&token) {
                            Some(id) => match self.model.node_index(id) {
                                Ok(index) => weights.push((index, weight)),
                                Err(_) => self.warn(
                                    &loc,
                                    format!(
                                        "*DISTRIBUTING COUPLING references unknown node {id}, \
                                         weight ignored"
                                    ),
                                ),
                            },
                            None => match self.model.node_set(&token) {
                                Some(nodes) => {
                                    for &node in nodes {
                                        weights.push((node, weight));
                                    }
                                }
                                None => self.warn(
                                    &loc,
                                    format!(
                                        "*DISTRIBUTING COUPLING references unknown node set \
                                         '{token}', weight ignored"
                                    ),
                                ),
                            },
                        }
                    }
                    self.model
                        .distributing_couplings
                        .push(DistributingCoupling {
                            elset,
                            element: Some(element),
                            ref_node,
                            weights,
                        });
                }
                PendingRef::PretensionSection {
                    surface,
                    element,
                    node,
                    normal,
                } => {
                    let element = element.and_then(|token| match parse_i32_opt(&token) {
                        Some(id) => self.model.element_index(id).ok(),
                        None => self
                            .model
                            .element_set(&token)
                            .and_then(|set| set.first().copied()),
                    });
                    let node = node.and_then(|token| match parse_i32_opt(&token) {
                        Some(id) => self.model.node_index(id).ok(),
                        None => self
                            .model
                            .node_set(&token)
                            .and_then(|set| set.first().copied()),
                    });
                    if surface.is_none() && element.is_none() {
                        self.warn(
                            &loc,
                            "*PRE-TENSION SECTION needs SURFACE= or ELEMENT=, ignored",
                        );
                        continue;
                    }
                    self.model.pretension_sections.push(PretensionSection {
                        surface,
                        element,
                        node,
                        normal,
                    });
                }
                PendingRef::Adjust {
                    nset,
                    surface,
                    value,
                    nodes,
                } => {
                    let mut resolved = Vec::new();
                    for id in nodes {
                        if let Ok(index) = self.model.node_index(id) {
                            resolved.push(index);
                        }
                    }
                    if let Some(nset) = &nset
                        && let Some(set) = self.model.node_set(nset)
                    {
                        add_indices(&mut resolved, set.iter().copied());
                    }
                    if let Some(surface) = &surface
                        && let Some(set) = self.surface_nodes(surface)
                    {
                        add_indices(&mut resolved, set);
                    }
                    self.model.adjust.push(Adjust {
                        nset,
                        surface,
                        value,
                        nodes: resolved,
                    });
                }
                PendingRef::Gap { elset, entries } => {
                    let Some(elements) = self.model.element_set(&elset).cloned() else {
                        self.warn(
                            &loc,
                            format!("*GAP references unknown element set '{elset}', ignored"),
                        );
                        continue;
                    };
                    self.model.gaps.push(GapDefinition {
                        elset,
                        elements,
                        entries,
                    });
                }
                PendingRef::Coupling {
                    name,
                    kind,
                    surface_name,
                    nodes_name,
                    ref_node,
                    ref_set,
                    dofs,
                    orientation,
                    cyclic_symmetry,
                } => {
                    let mut nodes = Vec::new();
                    if let Some(nodes_name) = &nodes_name
                        && let Some(set) = self.model.node_set(nodes_name)
                    {
                        nodes = set.clone();
                    } else if let Some(surface_name) = &surface_name {
                        match self.surface_nodes(surface_name) {
                            Some(surface_nodes) => nodes = surface_nodes,
                            None => {
                                self.warn(
                                    &loc,
                                    format!(
                                        "*COUPLING references unknown surface '{surface_name}', \
                                         coupling '{name}' kept without nodes"
                                    ),
                                );
                            }
                        }
                    }
                    let Some(ref_node) = self.resolve_node_id(ref_node).or_else(|| {
                        ref_set
                            .as_deref()
                            .and_then(|set| self.model.node_set(set))
                            .and_then(|list| list.first().copied())
                    }) else {
                        self.warn(
                            &loc,
                            format!("*COUPLING '{name}' has no reference node, ignored"),
                        );
                        continue;
                    };
                    let orientation = orientation.as_deref().and_then(|name| {
                        self.model
                            .orientations
                            .iter()
                            .position(|o| o.name.eq_ignore_ascii_case(name))
                    });
                    self.model.couplings.push(Coupling {
                        name,
                        kind,
                        nodes,
                        ref_node,
                        dofs,
                        surface: surface_name,
                        orientation,
                        cyclic_symmetry,
                    });
                }
            }
        }
    }

    /// Node indices of an element or nodal surface.
    ///
    /// Facial surfaces are expanded through the element connectivity of the
    /// face label; nodal surfaces (`*SURFACE, TYPE=NODE`) are stored as
    /// elements in this crate, so a surface whose "elements" are nodes is
    /// detected by checking whether the face label is missing.
    fn surface_nodes(&self, name: &str) -> Option<Vec<usize>> {
        let surface = self.model.surfaces.get(&name.to_ascii_uppercase())?;
        if !surface.nodes.is_empty() {
            let mut nodes = surface.nodes.clone();
            nodes.sort_unstable();
            nodes.dedup();
            return Some(nodes);
        }
        let mut nodes = Vec::new();
        for &(element, face) in &surface.faces {
            let Some(elem) = self.model.elements.get(element) else {
                continue;
            };
            let face_nodes = face_connectivity(&elem.etype, face, &elem.nodes);
            nodes.extend(face_nodes);
        }
        nodes.sort_unstable();
        nodes.dedup();
        Some(nodes)
    }

    fn resolve_node_id(&self, id: Option<i32>) -> Option<usize> {
        let id = id?;
        self.model.node_index(id).ok()
    }

    /// Resolve element set, material and orientation names of all sections.
    ///
    /// Sections whose element set does not exist are skipped with a warning
    /// (some reference decks contain such stale cards, e.g. `test/c3d6.inp`).
    fn resolve_sections(&mut self) {
        let pending = std::mem::take(&mut self.pending_sections);
        for (section, loc) in pending {
            let elset = match &section {
                PendingSection::Solid { elset, .. }
                | PendingSection::Shell { elset, .. }
                | PendingSection::Membrane { elset, .. }
                | PendingSection::Beam { elset, .. }
                | PendingSection::Fluid { elset, .. }
                | PendingSection::User { elset, .. }
                | PendingSection::Discrete { elset, .. } => elset.clone(),
            };
            let Some(elements) = self.model.element_set(&elset).cloned() else {
                self.warn(
                    &loc,
                    format!("section references unknown element set '{elset}', ignored"),
                );
                continue;
            };
            match section {
                PendingSection::Solid {
                    material,
                    orientation,
                    thickness,
                    ..
                } => {
                    let Some(material) = self.resolve_material(material.as_deref(), &loc) else {
                        continue;
                    };
                    let orientation = self.resolve_orientation(orientation.as_deref(), &loc);
                    self.model.sections.push(Section::Solid {
                        elements,
                        material,
                        orientation,
                        thickness,
                    });
                }
                PendingSection::Shell {
                    material,
                    orientation,
                    thickness,
                    offset,
                    nodal_thickness,
                    composite,
                    layers,
                    ..
                } => {
                    let material = if composite {
                        0
                    } else {
                        let Some(material) = self.resolve_material(material.as_deref(), &loc)
                        else {
                            continue;
                        };
                        material
                    };
                    let orientation = self.resolve_orientation(orientation.as_deref(), &loc);
                    let layers = self.resolve_layers(layers, &loc);
                    self.model.sections.push(Section::Shell {
                        elements,
                        material,
                        orientation,
                        thickness,
                        offset,
                        nodal_thickness,
                        layers,
                    });
                }
                PendingSection::Membrane {
                    material,
                    orientation,
                    thickness,
                    offset,
                    nodal_thickness,
                    composite,
                    layers,
                    ..
                } => {
                    let material = if composite {
                        0
                    } else {
                        let Some(material) = self.resolve_material(material.as_deref(), &loc)
                        else {
                            continue;
                        };
                        material
                    };
                    let orientation = self.resolve_orientation(orientation.as_deref(), &loc);
                    let layers = self.resolve_layers(layers, &loc);
                    self.model.sections.push(Section::Membrane {
                        elements,
                        material,
                        thickness,
                        orientation,
                        offset,
                        nodal_thickness,
                        layers,
                    });
                }
                PendingSection::Beam {
                    material,
                    orientation,
                    thickness,
                    shape,
                    normal,
                    offset,
                    nodal_thickness,
                    general_props,
                    ..
                } => {
                    let Some(material) = self.resolve_material(material.as_deref(), &loc) else {
                        continue;
                    };
                    let orientation = self.resolve_orientation(orientation.as_deref(), &loc);
                    self.model.sections.push(Section::Beam {
                        elements,
                        material,
                        orientation,
                        thickness,
                        shape,
                        normal,
                        offset,
                        nodal_thickness,
                        general_props,
                    });
                }
                PendingSection::Fluid {
                    material,
                    kind,
                    constants,
                    liquid,
                    manning,
                    ..
                } => {
                    let Some(material) = self.resolve_material(material.as_deref(), &loc) else {
                        continue;
                    };
                    self.model.sections.push(Section::Fluid {
                        elements,
                        material,
                        kind,
                        constants,
                        liquid,
                        manning,
                    });
                }
                PendingSection::User {
                    material,
                    constants,
                    ..
                } => {
                    let Some(material) = self.resolve_material(material.as_deref(), &loc) else {
                        continue;
                    };
                    self.model.sections.push(Section::User {
                        elements,
                        material,
                        constants,
                    });
                }
                PendingSection::Discrete {
                    kind,
                    value,
                    dof,
                    dof2,
                    ..
                } => {
                    self.model.sections.push(Section::Discrete {
                        elements,
                        material: 0,
                        kind,
                        value,
                        dof,
                        dof2,
                    });
                }
            }
        }
    }

    /// Resolve the layer material/orientation names of a composite section.
    fn resolve_layers(
        &mut self,
        layers: Vec<(f64, String, Option<String>)>,
        loc: &Loc,
    ) -> Vec<ShellLayer> {
        let mut resolved = Vec::with_capacity(layers.len());
        for (thickness, material, orientation) in layers {
            let Some(material) = self.resolve_material(Some(&material), loc) else {
                continue;
            };
            let orientation = self.resolve_orientation(orientation.as_deref(), loc);
            resolved.push(ShellLayer {
                thickness,
                material,
                orientation,
            });
        }
        resolved
    }

    fn resolve_material(&mut self, name: Option<&str>, loc: &Loc) -> Option<usize> {
        match name {
            Some(name) => {
                match self
                    .model
                    .materials
                    .iter()
                    .position(|m| m.name.eq_ignore_ascii_case(name.trim()))
                {
                    Some(index) => Some(index),
                    None => {
                        self.warn(loc, format!("unknown material '{name}', section ignored"));
                        None
                    }
                }
            }
            None => Some(0),
        }
    }

    fn resolve_orientation(&mut self, name: Option<&str>, loc: &Loc) -> Option<usize> {
        let name = name?;
        match self
            .model
            .orientations
            .iter()
            .position(|o| o.name.eq_ignore_ascii_case(name.trim()))
        {
            Some(index) => Some(index),
            None => {
                self.warn(loc, format!("unknown orientation '{name}', ignored"));
                None
            }
        }
    }

    fn warn(&mut self, loc: &Loc, message: impl Into<String>) {
        let file = loc.file.as_deref().unwrap_or("<input>");
        self.warnings
            .push(format!("{file}:{}: {}", loc.line, message.into()));
    }

    // ------------------------------------------------------------------
    // Model geometry
    // ------------------------------------------------------------------

    fn heading(&mut self, block: &Block) -> Result<(), ParseError> {
        let text = block
            .data
            .iter()
            .map(|line| line.text.trim())
            .filter(|line| !line.is_empty())
            .collect::<Vec<_>>()
            .join("\n");
        if !text.is_empty() {
            self.model.heading = Some(text.trim().to_string());
        }
        Ok(())
    }

    fn nodes(&mut self, block: &Block) -> Result<(), ParseError> {
        let mut indices = Vec::with_capacity(block.data.len());
        let mut fields_buf: Vec<&str> = Vec::new();
        for line in &block.data {
            fields_ref_into(&line.text, &mut fields_buf);
            let f = &fields_buf;
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            // `../src/nodes.f`: a missing coordinate is zero (`planestress3`
            // has a bare `1` line for the node at the origin).
            let id = parse_i32(f[0], &loc, "node id")?;
            let x = match f.get(1) {
                Some(value) => parse_coord(value, &loc)?,
                None => 0.0,
            };
            let y = match f.get(2) {
                Some(value) => parse_coord(value, &loc)?,
                None => 0.0,
            };
            let z = match f.get(3) {
                Some(value) => parse_coord(value, &loc)?,
                None => 0.0,
            };
            // The node was pre-created by `prescan_nodes`.
            let idx = match self.model.node_map.get(&id) {
                Some(&idx) => {
                    self.model.nodes[idx].x = [x, y, z];
                    idx
                }
                None => self
                    .model
                    .add_node(id, [x, y, z])
                    .map_err(|e| loc.error(e.to_string()))?,
            };
            indices.push(idx);
        }
        if let Some(name) = block.params.get("NSET") {
            let entry = self
                .model
                .node_sets
                .entry(name.trim().to_ascii_uppercase())
                .or_default();
            add_indices(entry, indices);
        }
        Ok(())
    }

    fn nset(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NSET")
            .ok_or_else(|| block.loc.error("*NSET requires NSET=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let generate = block.params.has("GENERATE");
        let mut indices = Vec::new();
        let mut missing = 0usize;
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if generate {
                // `../src/noelsets.f` warns and clamps/ignores ids beyond the
                // largest node id; ids that do not exist in `*NODE` are not
                // an error (`achtel2`: `*NSET, GENERATE` over 1..180 while
                // only 99 nodes are defined).
                for id in expand_generate(&f, &loc)? {
                    match self.model.node_index(id) {
                        Ok(index) => indices.push(index),
                        Err(_) => missing += 1,
                    }
                }
            } else {
                for token in &f {
                    if let Some(id) = parse_i32_opt(token) {
                        match self.model.node_index(id) {
                            Ok(index) => indices.push(index),
                            // Only ids up to `nk` are accepted by
                            // `../src/noelsets.f`; larger ones are warned
                            // about and not added (`scheibe`: node 29).
                            Err(_) => missing += 1,
                        }
                    } else {
                        let set = self
                            .model
                            .node_set(token)
                            .ok_or_else(|| loc.error(format!("unknown node set '{token}'")))?;
                        indices.extend_from_slice(set);
                    }
                }
            }
        }
        if missing > 0 {
            self.warn(
                &block.loc,
                format!(
                    "*NSET '{name}': {missing} node id(s) not defined in *NODE, skipped \
                     (CalculiX warns as well)"
                ),
            );
        }
        let entry = self.model.node_sets.entry(name).or_default();
        add_indices(entry, indices);
        Ok(())
    }

    fn elements(&mut self, block: &Block) -> Result<(), ParseError> {
        let type_name = block
            .params
            .get("TYPE")
            .ok_or_else(|| block.loc.error("*ELEMENT requires TYPE=<element type>"))?;
        let etype = ElementType::parse(type_name);
        let expected = expected_nodes(&etype);
        // `../src/elements.f` calls a label starting with `D` (but not
        // `DCOUP3D`, `DASHPOTA` or the `DC*`/`DS*` heat-transfer aliases) a
        // network element with `nope=3`; its entry/exit corner may be node 0.
        let network = expected == 3 && is_network_label(etype.name());

        // `../src/elements.f` reads one data line at a time:
        //
        //     do j=2,min(n,nope+1)
        //
        // so a line with more values than `nope+1` silently ignores the
        // surplus (`dloadlinI`, `dloadlinIf`, `beam_sens_*`), and only when a
        // line has fewer than `nope` nodes is the connectivity continued on
        // the next line.
        let mut indices = Vec::new();
        let mut lines = block.data.iter();
        let mut fields_buf: Vec<&str> = Vec::new();
        let mut next_fields_buf: Vec<&str> = Vec::new();
        while let Some(line) = lines.next() {
            fields_ref_into(&line.text, &mut fields_buf);
            let f = &fields_buf;
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let id = parse_i32(f[0], &loc, "element id")?;

            let mut nodes = Vec::with_capacity(expected.max(4));
            let mut failed = None;
            if expected == 0 {
                // Unknown element type: the node count is unknown (`US3`,
                // `U1`, ...), so all remaining values of the line are kept.
                for token in &f[1..] {
                    match self.element_node_index(token, &loc, network, nodes.len()) {
                        Ok(index) => nodes.push(index),
                        Err(error) => failed = Some(error),
                    }
                }
            } else {
                for token in &f[1..] {
                    if nodes.len() == expected {
                        break;
                    }
                    nodes.push(self.element_node_index(token, &loc, network, nodes.len())?);
                }
                // Connectivity wrapped over several lines.
                while nodes.len() < expected {
                    let Some(next) = lines.next() else {
                        return Err(loc.error(format!(
                            "element {id} needs {expected} nodes but the data ended early"
                        )));
                    };
                    fields_ref_into(&next.text, &mut next_fields_buf);
                    if next_fields_buf.is_empty() {
                        continue;
                    }
                    let next_loc = next.loc();
                    for token in &next_fields_buf {
                        if nodes.len() == expected {
                            break;
                        }
                        nodes.push(self.element_node_index(
                            token,
                            &next_loc,
                            network,
                            nodes.len(),
                        )?);
                    }
                }
            }
            if let Some(error) = failed {
                self.warn(
                    &loc,
                    format!(
                        "element {id} of unsupported type {} skipped: {error}",
                        etype.name()
                    ),
                );
                continue;
            }

            let idx = self.add_element(id, etype.clone(), nodes, &loc)?;
            indices.push(idx);
        }

        if let Some(name) = block.params.get("ELSET") {
            let name = name.trim().to_ascii_uppercase();
            for &idx in &indices {
                if self.model.elements[idx].elset.is_none() {
                    self.model.elements[idx].elset = Some(name.clone());
                }
            }
            let entry = self.model.element_sets.entry(name).or_default();
            add_indices(entry, indices);
        }
        Ok(())
    }

    fn elset(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("ELSET")
            .ok_or_else(|| block.loc.error("*ELSET requires ELSET=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let generate = block.params.has("GENERATE");
        let mut indices = Vec::new();
        let mut missing = 0usize;
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if generate {
                // As for `*NSET`: `../src/noelsets.f` warns about ids beyond
                // the last element and still keeps the rest of the range.
                for id in expand_generate(&f, &loc)? {
                    match self.model.element_index(id) {
                        Ok(index) => indices.push(index),
                        Err(_) => missing += 1,
                    }
                }
            } else {
                for token in &f {
                    if let Some(id) = parse_i32_opt(token) {
                        match self.model.element_index(id) {
                            Ok(index) => indices.push(index),
                            Err(_) => missing += 1,
                        }
                    } else {
                        let set = self
                            .model
                            .element_set(token)
                            .ok_or_else(|| loc.error(format!("unknown element set '{token}'")))?;
                        indices.extend_from_slice(set);
                    }
                }
            }
        }
        if missing > 0 {
            self.warn(
                &block.loc,
                format!(
                    "*ELSET '{name}': {missing} element id(s) not defined in *ELEMENT, \
                     skipped (CalculiX warns as well)"
                ),
            );
        }
        let entry = self.model.element_sets.entry(name).or_default();
        add_indices(entry, indices);
        Ok(())
    }

    /// Insert an element after validating its id and connectivity.
    ///
    /// `Model::add_element` is not used because `ElementType::nodes()` in the
    /// shared model reports 3/4/2 nodes for `C3D4`/`C3D8*`/`T2D2`; the parser
    /// must validate against the real CalculiX connectivity sizes.
    fn add_element(
        &mut self,
        id: i32,
        etype: ElementType,
        nodes: Vec<usize>,
        loc: &Loc,
    ) -> Result<usize, ParseError> {
        if self.model.element_map.contains_key(&id) {
            return Err(loc.error(format!("duplicate element id {id}")));
        }
        let expected = expected_nodes(&etype);
        if expected != 0 && expected != nodes.len() {
            return Err(loc.error(format!(
                "element {id} of type {} expects {expected} nodes but {} were given",
                etype.name(),
                nodes.len()
            )));
        }
        let index = self.model.elements.len();
        self.model.elements.push(Element {
            id,
            etype,
            nodes,
            elset: None,
        });
        self.model.element_map.insert(id, index);
        Ok(index)
    }

    fn node_index(&self, token: &str, loc: &Loc) -> Result<usize, ParseError> {
        let id = parse_i32(token, loc, "node id")?;
        self.model
            .node_index(id)
            .map_err(|e| loc.error(e.to_string()))
    }

    /// Node index of one element connectivity entry.
    ///
    /// `../src/elements.f` accepts node id `0` for a network element at the
    /// first and third entry (`j=2` and `j=4`), the entry/exit corner of the
    /// `D` element; such an entry is stored as [`MISSING_NODE`].
    fn element_node_index(
        &self,
        token: &str,
        loc: &Loc,
        network: bool,
        position: usize,
    ) -> Result<usize, ParseError> {
        let id = parse_i32(token, loc, "node id")?;
        if id == 0 && network && (position == 0 || position == 2) {
            return Ok(MISSING_NODE);
        }
        self.model
            .node_index(id)
            .map_err(|e| loc.error(e.to_string()))
    }

    /// Resolve a node id or node-set name to a list of node indices.
    fn node_ref(&self, token: &str, loc: &Loc) -> Result<Vec<usize>, ParseError> {
        if let Some(id) = parse_i32_opt(token) {
            return Ok(vec![
                self.model
                    .node_index(id)
                    .map_err(|e| loc.error(e.to_string()))?,
            ]);
        }
        self.model
            .node_set(token)
            .cloned()
            .ok_or_else(|| loc.error(format!("unknown node set '{token}'")))
    }

    /// Like [`Parser::node_ref`], but an id that no `*NODE` line defines
    /// yields `None` (with a warning) instead of an error.  Unknown set names
    /// are still errors.
    fn node_ref_lenient(
        &mut self,
        token: &str,
        loc: &Loc,
    ) -> Result<Option<Vec<usize>>, ParseError> {
        if let Some(id) = parse_i32_opt(token) {
            return match self.model.node_index(id) {
                Ok(index) => Ok(Some(vec![index])),
                Err(_) => {
                    self.warn(
                        loc,
                        format!("node {id} is not defined in *NODE, entry skipped"),
                    );
                    Ok(None)
                }
            };
        }
        self.model
            .node_set(token)
            .cloned()
            .map(Some)
            .ok_or_else(|| loc.error(format!("unknown node set '{token}'")))
    }

    /// Resolve an element id or element-set name to a list of element indices.
    ///
    /// A `*RESTART, READ` deck is only the continuation of a job: its mesh
    /// lives in the companion restart file, so references to elements that
    /// are not in this partial deck (`beamread*` load elements 29–32) are
    /// tolerated with a warning instead of aborting the parse.  Without
    /// `*RESTART, READ` an unknown id remains an error.
    fn element_ref(&mut self, token: &str, loc: &Loc) -> Result<Vec<usize>, ParseError> {
        if let Some(id) = parse_i32_opt(token) {
            match self.model.element_index(id) {
                Ok(index) => return Ok(vec![index]),
                Err(_) => {
                    if self.model.restart_read.is_some() {
                        self.warn(
                            loc,
                            format!(
                                "element {id} is not in the *RESTART, READ deck; the mesh is \
                                 expected from the restart file"
                            ),
                        );
                        return Ok(Vec::new());
                    }
                    return Err(loc.error(format!("unknown element id {id}")));
                }
            }
        }
        self.model
            .element_set(token)
            .cloned()
            .ok_or_else(|| loc.error(format!("unknown element set '{token}'")))
    }

    // ------------------------------------------------------------------
    // Materials
    // ------------------------------------------------------------------

    fn material(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*MATERIAL requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        self.model.materials.push(ccx_model::Material {
            name,
            ..Default::default()
        });
        self.current_material = Some(self.model.materials.len() - 1);
        Ok(())
    }

    fn material_index(&self, block: &Block) -> Result<usize, ParseError> {
        self.current_material.ok_or_else(|| {
            block
                .loc
                .error(format!("*{} appears before *MATERIAL", block.keyword))
        })
    }

    fn elastic(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        // `../src/elastics.f` compares prefixes (`ISO`, `ORTHO`, `ANISO`,
        // `ENGINEERINGCONSTANTS`), so `TYPE=ORTHO`/`ANISOTROPIC` must not fall
        // back to isotropic.
        let kind = block
            .params
            .get("TYPE")
            .map(ElasticType::parse)
            .unwrap_or(ElasticType::Isotropic);
        let mut table = Vec::new();
        for line in &block.data {
            let row = numeric_row(line, &block.keyword)?;
            if row.is_empty() {
                continue;
            }
            table.push(row);
        }
        let Some(first) = table.first() else {
            return Err(block.loc.error("*ELASTIC requires at least one data line"));
        };
        let young = *first.first().ok_or_else(|| {
            block
                .loc
                .error("*ELASTIC requires the Young's modulus on the data line")
        })?;
        let poisson = first.get(1).copied().unwrap_or(0.0);
        self.model.materials[mi].elastic = Some(Elastic {
            kind,
            young,
            poisson,
            table,
        });
        Ok(())
    }

    fn scalar_property(
        &mut self,
        block: &Block,
        property: ScalarProperty,
    ) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let value = first_number(block).ok_or_else(|| {
            block
                .loc
                .error(format!("*{} requires a numeric data line", block.keyword))
        })?;
        let material = &mut self.model.materials[mi];
        match property {
            ScalarProperty::Density => material.density = Some(value),
        }
        Ok(())
    }

    /// Read every data line of a material table as numbers.
    ///
    /// Blank numeric fields are kept at their Fortran position and read as
    /// `0.0` (a blank `f20.0` field), see [`numeric_row`].
    fn data_rows(block: &Block) -> Result<Vec<(Vec<f64>, Loc)>, ParseError> {
        let mut rows = Vec::new();
        for line in &block.data {
            let loc = line.loc();
            let row = numeric_row(line, &block.keyword)?;
            if row.is_empty() {
                continue;
            }
            rows.push((row, loc));
        }
        Ok(rows)
    }

    /// `*EXPANSION` (`../src/expansions.f`): value(s) followed by the
    /// temperature.  `TYPE=ISO` has one coefficient, `ORTHO` three and
    /// `ANISO` six.
    fn expansion(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let kind = match block.params.get("TYPE").map(normalize_name).as_deref() {
            Some("ORTHO") => DataTableKind::Orthotropic,
            Some("ANISO") => DataTableKind::Anisotropic,
            _ => DataTableKind::Isotropic,
        };
        let zero = parse_param_f64(block, "ZERO")?;
        let components = match kind {
            DataTableKind::Isotropic => 1,
            DataTableKind::Orthotropic => 3,
            DataTableKind::Anisotropic => 6,
        };
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*EXPANSION requires at least one data line"));
        }
        let material = &mut self.model.materials[mi];
        material.expansion_kind = Some(kind);
        material.expansion_zero = zero;
        material.expansion_table.clear();
        material.expansion_table_rows.clear();
        for (row, loc) in rows {
            if row.len() < components {
                return Err(loc.error(format!(
                    "*EXPANSION needs {components} coefficient(s) (the temperature is optional)"
                )));
            }
            let temperature = row.get(components).copied().unwrap_or(0.0);
            material.expansion_table.push((row[0], temperature));
            material.expansion_table_rows.push(row);
        }
        material.expansion = Some(material.expansion_table[0].0);
        Ok(())
    }

    /// `*CONDUCTIVITY` (`../src/conductivitys.f`): value(s) followed by the
    /// temperature.
    fn conductivity(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let kind = match block.params.get("TYPE").map(normalize_name).as_deref() {
            Some("ORTHO") => DataTableKind::Orthotropic,
            Some("ANISO") => DataTableKind::Anisotropic,
            _ => DataTableKind::Isotropic,
        };
        let components = match kind {
            DataTableKind::Isotropic => 1,
            DataTableKind::Orthotropic => 3,
            DataTableKind::Anisotropic => 6,
        };
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*CONDUCTIVITY requires at least one data line"));
        }
        let material = &mut self.model.materials[mi];
        material.conductivity_table.clear();
        material.conductivity_table_rows.clear();
        for (row, loc) in rows {
            if row.len() < components {
                return Err(loc.error(format!(
                    "*CONDUCTIVITY needs {components} coefficient(s) (the temperature is optional)"
                )));
            }
            let temperature = row.get(components).copied().unwrap_or(0.0);
            material.conductivity_table.push((row[0], temperature));
            material.conductivity_table_rows.push(row);
        }
        material.conductivity = Some(material.conductivity_table[0].0);
        Ok(())
    }

    /// `*SPECIFIC HEAT` (`../src/specificheats.f`): value, temperature.
    fn specific_heat(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*SPECIFIC HEAT requires at least one data line"));
        }
        let material = &mut self.model.materials[mi];
        material.specific_heat_table.clear();
        for (row, loc) in rows {
            if row.is_empty() {
                return Err(loc.error("*SPECIFIC HEAT needs a value"));
            }
            let temperature = row.get(1).copied().unwrap_or(0.0);
            material.specific_heat_table.push((row[0], temperature));
        }
        material.specific_heat = Some(material.specific_heat_table[0].0);
        Ok(())
    }

    /// `*PLASTIC` (`../src/plastics.f`): `yield stress, plastic strain,
    /// temperature`, with the temperature column separating the curves.
    fn plastic(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let hardening = match block.params.get("HARDENING").map(normalize_name).as_deref() {
            Some("KINEMATIC") => HardeningKind::Kinematic,
            Some("COMBINED") => HardeningKind::Combined,
            Some("USER") => HardeningKind::User,
            Some("JOHNSONCOOK") => HardeningKind::JohnsonCook,
            _ => HardeningKind::Isotropic,
        };
        if hardening == HardeningKind::JohnsonCook {
            // `../src/plastics.f` stores A, B, n, m (and optionally Tmelt and
            // Ttransition) directly in the elastic constants and uses a
            // dedicated user material; there is no yield-stress table.
            let rows = Self::data_rows(block)?;
            let Some((row, loc)) = rows.into_iter().next() else {
                return Err(block
                    .loc
                    .error("*PLASTIC,HARDENING=JOHNSON COOK requires a data line"));
            };
            if row.len() < 4 {
                return Err(loc.error("*PLASTIC,HARDENING=JOHNSON COOK needs A, B, n and m"));
            }
            self.model.materials[mi].johnson_cook = Some(row);
            return Ok(());
        }
        if hardening == HardeningKind::User {
            // `../src/plastics.f` reads one line and returns: the hardening
            // law is coded in the user routine and there is no table.
            return Ok(());
        }
        let table = self.plastic_table(block, hardening)?;
        self.model.materials[mi].plastic = Some(table);
        Ok(())
    }

    fn plastic_table(
        &self,
        block: &Block,
        hardening: HardeningKind,
    ) -> Result<PlasticTable, ParseError> {
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block.loc.error(format!(
                "*{} requires at least one data line",
                block.keyword
            )));
        }
        let mut table = PlasticTable {
            hardening,
            ..Default::default()
        };
        let mut current_temperature: Option<f64> = None;
        for (row, loc) in rows {
            if row.len() < 2 {
                return Err(loc.error(format!(
                    "*{} needs a yield stress and a plastic strain",
                    block.keyword
                )));
            }
            let temperature = row.get(2).copied().unwrap_or(0.0);
            if current_temperature != Some(temperature) {
                table.temperatures.push(temperature);
                table.curves.push(Vec::new());
                current_temperature = Some(temperature);
            }
            if let Some(curve) = table.curves.last_mut() {
                curve.push((row[1], row[0]));
            }
        }
        table.yield_stress = table.curves.first().cloned().unwrap_or_default();
        Ok(table)
    }

    /// `*MOHR COULOMB` (`../src/mohrcoulombs.f`): data lines
    /// `friction angle [deg], dilation angle [deg][, temperature]`; the
    /// hardening card supplies the cohesion.
    fn mohr_coulomb(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let mut rows = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let friction_angle = numeric_field(&f[0]).ok_or_else(|| {
                loc.error(format!("invalid *MOHR COULOMB friction angle '{}'", f[0]))
            })?;
            let dilation_angle = f
                .get(1)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            let temperature = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            rows.push(MohrCoulombRow {
                friction_angle,
                dilation_angle,
                temperature,
            });
        }
        if rows.is_empty() {
            return Err(block.loc.error("*MOHR COULOMB requires a data line"));
        }
        let material = &mut self.model.materials[mi];
        let mohr = material
            .mohr_coulomb
            .get_or_insert_with(MohrCoulomb::default);
        mohr.friction_angle = rows[0].friction_angle;
        mohr.dilation_angle = rows[0].dilation_angle;
        mohr.table = rows;
        if let Some(hardening) = &mohr.hardening
            && let Some(cohesion) = hardening.initial_cohesion()
        {
            mohr.cohesion = cohesion;
        }
        Ok(())
    }

    /// `*MOHR COULOMB HARDENING` (`../src/mohrcoulombhardenings.f`): data
    /// lines `cohesion, equivalent plastic strain[, temperature]`.
    fn mohr_coulomb_hardening(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let mut rows = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error(
                    "*MOHR COULOMB HARDENING needs cohesion and equivalent plastic strain",
                ));
            }
            let cohesion = numeric_field(&f[0])
                .ok_or_else(|| loc.error(format!("invalid cohesion '{}'", f[0])))?;
            let plastic_strain = numeric_field(&f[1])
                .ok_or_else(|| loc.error(format!("invalid plastic strain '{}'", f[1])))?;
            let temperature = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            rows.push(MohrCoulombHardeningRow {
                cohesion,
                plastic_strain,
                temperature,
            });
        }
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*MOHR COULOMB HARDENING requires at least one data line"));
        }
        let hardening = MohrCoulombHardening { rows };
        let cohesion = hardening.initial_cohesion().unwrap_or(0.0);
        let material = &mut self.model.materials[mi];
        let mohr = material
            .mohr_coulomb
            .get_or_insert_with(MohrCoulomb::default);
        mohr.cohesion = cohesion;
        mohr.hardening = Some(hardening);
        Ok(())
    }

    /// `*CYCLIC HARDENING` (`../src/cyclichardenings.f`).
    fn cyclic_hardening(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let table = self.plastic_table(block, HardeningKind::Combined)?;
        self.model.materials[mi].cyclic_hardening = Some(table);
        Ok(())
    }

    /// `*HYPERELASTIC` (`../src/hyperelastics.f`): model name as parameter,
    /// constants followed by the temperature.
    fn hyperelastic(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let mut model = HyperelasticKind::Polynomial;
        let mut base: Option<HyperelasticBase> = None;
        for key in block.params.keys() {
            match key {
                "ARRUDA-BOYCE" => model = HyperelasticKind::ArrudaBoyce,
                "MOONEY-RIVLIN" => model = HyperelasticKind::MooneyRivlin,
                "NEOHOOKE" => model = HyperelasticKind::NeoHooke,
                "OGDEN" => {
                    model = HyperelasticKind::Ogden;
                    base = Some(HyperelasticBase::Ogden);
                }
                "POLYNOMIAL" => {
                    model = HyperelasticKind::Polynomial;
                    base = Some(HyperelasticBase::Polynomial);
                }
                "REDUCEDPOLYNOMIAL" => {
                    model = HyperelasticKind::ReducedPolynomial;
                    base = Some(HyperelasticBase::ReducedPolynomial);
                }
                "VANDERWAALS" => model = HyperelasticKind::VanDerWaals,
                "YEOH" => model = HyperelasticKind::Yeoh,
                "N" => {
                    let order = block
                        .params
                        .get("N")
                        .and_then(|value| value.trim().parse::<u32>().ok());
                    let base = base.unwrap_or(HyperelasticBase::Polynomial);
                    model = match order {
                        Some(2) => HyperelasticKind::Option2(base),
                        Some(3) => HyperelasticKind::Option3(base),
                        _ => model,
                    };
                }
                other => model = HyperelasticKind::Unknown(other.to_string()),
            }
        }
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*HYPERELASTIC requires at least one data line"));
        }
        let mut hyperelastic = Hyperelastic {
            model: model.clone(),
            constants: Vec::new(),
            table: Vec::new(),
            temperatures: Vec::new(),
        };
        let expected = hyperelastic_constants(&model);
        for (row, loc) in rows {
            if let Some(expected) = expected {
                if row.len() < expected {
                    return Err(loc.error(format!(
                        "*HYPERELASTIC {:?} needs {expected} constant(s) and an optional temperature",
                        model
                    )));
                }
                let temperature = row.get(expected).copied().unwrap_or(0.0);
                let constants = &row[..expected];
                for value in constants {
                    hyperelastic.constants.push((*value, temperature));
                }
                hyperelastic.temperatures.push(temperature);
                hyperelastic.table.push(constants.to_vec());
            } else {
                let Some((&temperature, constants)) = row.split_last() else {
                    continue;
                };
                if constants.is_empty() {
                    return Err(loc.error("*HYPERELASTIC needs constants"));
                }
                for value in constants {
                    hyperelastic.constants.push((*value, temperature));
                }
                hyperelastic.temperatures.push(temperature);
                hyperelastic.table.push(constants.to_vec());
            }
        }
        self.model.materials[mi].hyperelastic = Some(hyperelastic);
        Ok(())
    }

    /// `*CREEP` (`../src/creeps.f`): `LAW=NORTON|USER`, data `A, n, m[,
    /// temperature]`.
    fn creep(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let law = match block.params.get("LAW").map(normalize_name).as_deref() {
            Some("USER") => CreepKind::User,
            Some("NORTON") | None => CreepKind::Norton,
            Some(other) => CreepKind::Unknown(other.to_string()),
        };
        let rows = Self::data_rows(block)?;
        if rows.is_empty() && law != CreepKind::User {
            return Err(block.loc.error("*CREEP requires at least one data line"));
        }
        let mut creep = CreepLaw {
            law,
            ..Default::default()
        };
        for (mut row, loc) in rows {
            if row.len() < 2 {
                return Err(loc.error("*CREEP needs the Norton constants A and n"));
            }
            if row.len() < 3 {
                row.push(0.0);
            }
            if row.len() < 4 {
                row.push(0.0);
            }
            if creep.constants.is_empty() {
                creep.constants = row[..3].to_vec();
            }
            creep.table.push(row);
        }
        self.model.materials[mi].creep = Some(creep);
        Ok(())
    }

    /// `*RATE DEPENDENT,TYPE=JOHNSON COOK` (`../src/ratedependents.f`):
    /// `C, epsdot_0[, temperature]` (`elcon(7)`, `elcon(8)`).
    fn rate_dependent(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let johnson_cook = block.params.is("TYPE", "JOHNSON COOK");
        if !johnson_cook {
            // `ratedependents.f` errors when `TYPE=JOHNSON COOK` is lacking;
            // no other rate law exists in this tree.
            return Err(block.loc.error(
                "*RATE DEPENDENT requires TYPE=JOHNSON COOK \
                 (../src/ratedependents.f)",
            ));
        }
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*RATE DEPENDENT requires C and the reference strain rate"));
        }
        let mut rate = RateDependent {
            johnson_cook,
            ..Default::default()
        };
        for (row, loc) in rows {
            if row.len() < 2 {
                return Err(loc.error("*RATE DEPENDENT needs C and the reference strain rate"));
            }
            let reference = row[1];
            if reference <= 0.0 {
                return Err(
                    loc.error("*RATE DEPENDENT reference strain rate must be strictly positive")
                );
            }
            if rate.table.is_empty() {
                rate.c = row[0];
                rate.reference_strain_rate = reference;
            }
            rate.temperatures.push(row.get(2).copied().unwrap_or(0.0));
            rate.table.push(row);
        }
        self.model.materials[mi].rate_dependent = Some(rate);
        Ok(())
    }

    /// `*DAMAGE INITIATION` (`../src/damageinitiations.f`).
    ///
    /// The Fortran packs `nconstants - 1` values plus the temperature into
    /// the row; a row spans `(nconstants-1)/8+1` data lines.  The criterion
    /// limit is the last one of those values (`dmcon(nconstants)`).
    fn damage_initiation(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let criterion = match block.params.get("CRITERION").map(normalize_name).as_deref() {
            Some("RICETRACEY") => DamageCriterion::RiceTracey,
            Some("JOHNSONCOOK") => DamageCriterion::JohnsonCook,
            Some(other) => {
                return Err(block
                    .loc
                    .error(format!("unknown *DAMAGE INITIATION criterion '{other}'")));
            }
            None => {
                return Err(block.loc.error("*DAMAGE INITIATION requires CRITERION="));
            }
        };
        let nconstants = match criterion {
            DamageCriterion::RiceTracey => 3,
            DamageCriterion::JohnsonCook => 10,
        };
        let rows = Self::data_rows(block)?;
        if rows.is_empty() {
            return Err(block
                .loc
                .error("*DAMAGE INITIATION requires at least one data line"));
        }
        let mut initiation = DamageInitiation {
            criterion,
            ..Default::default()
        };
        let mut index = 0;
        while index < rows.len() {
            let mut values = Vec::new();
            let mut temperature = 0.0;
            let mut isum = 1usize; // `dmcon(1)` is the criterion code
            while isum < nconstants {
                let Some((row, loc)) = rows.get(index) else {
                    return Err(block
                        .loc
                        .error("*DAMAGE INITIATION definition is not complete"));
                };
                index += 1;
                let imax = 8.min(nconstants - isum + 1);
                if row.len() < imax {
                    return Err(loc.error(format!(
                        "*DAMAGE INITIATION data line needs {imax} value(s)"
                    )));
                }
                for (offset, value) in row.iter().take(imax).enumerate() {
                    if isum + offset < nconstants {
                        values.push(*value);
                    } else {
                        temperature = *value;
                    }
                }
                isum += imax;
            }
            // Last packed value is the criterion limit (`dmcon(nconstants)`).
            let limit = values.pop().unwrap_or(0.0);
            if initiation.table.is_empty() {
                initiation.limit = limit;
                initiation.constants = values.clone();
            }
            initiation.temperatures.push(temperature);
            initiation.table.push(values);
        }
        self.model.materials[mi].damage_initiation = Some(initiation);
        Ok(())
    }

    /// `*DAMAGE EVOLUTION`: this CalculiX tree has no reader for the card
    /// (`grep -rn 'DAMAGE EVOLUTION' ../src` is empty).  Parameters and data
    /// rows are stored verbatim for deck compatibility.
    fn damage_evolution(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let parameters = block
            .params
            .entries()
            .map(|(key, value)| (key.to_string(), value.to_string()))
            .collect();
        let table = Self::data_rows(block)?
            .into_iter()
            .map(|(row, _)| row)
            .collect();
        self.model.materials[mi].damage_evolution = Some(DamageEvolution {
            kind: block.params.get("TYPE").map(normalize_name),
            parameters,
            table,
        });
        Ok(())
    }

    /// `*DAMPING` (`../src/dampings.f`): parameters only.
    fn damping(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let alpha = parse_param_f64(block, "ALPHA")?;
        let beta = parse_param_f64(block, "BETA")?;
        let structural = parse_param_f64(block, "STRUCTURAL")?;
        let material = &mut self.model.materials[mi];
        if alpha.is_some() || beta.is_some() {
            material.damping = Some((alpha.unwrap_or(0.0), beta.unwrap_or(0.0)));
        }
        if structural.is_some() {
            material.damping_structural = structural;
        }
        Ok(())
    }

    /// `*USER MATERIAL` (`../src/usermaterials.f`) with `CONSTANTS=` and
    /// `TYPE=MECHANICAL|THERMAL`.
    fn user_material(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let constants = match block.params.get("CONSTANTS") {
            Some(text) => text.trim().parse::<usize>().map_err(|_| {
                block
                    .loc
                    .error(format!("invalid CONSTANTS='{text}' on *USER MATERIAL"))
            })?,
            None => {
                return Err(block
                    .loc
                    .error("*USER MATERIAL requires CONSTANTS=<number>"));
            }
        };
        let kind = if block.params.is("TYPE", "THERMAL") {
            UserMaterialKind::Thermal
        } else {
            UserMaterialKind::Mechanical
        };
        let mut table = Vec::new();
        for (row, _loc) in Self::data_rows(block)? {
            table.push(row);
        }
        self.model.materials[mi].user_material = Some(UserMaterial {
            kind,
            constants,
            table,
        });
        Ok(())
    }

    // ------------------------------------------------------------------
    // Sections and orientations
    // ------------------------------------------------------------------

    fn solid_section(&mut self, block: &Block) -> Result<(), ParseError> {
        // The data line of `*SOLID SECTION` is the thickness (plane
        // elements) or cross-sectional area (trusses). CalculiX requires it
        // for trusses (`solidsections.f`) but defaults to 1.0 otherwise.
        let section = PendingSection::Solid {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            orientation: optional_name(block, "ORIENTATION"),
            thickness: first_number(block),
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    fn shell_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let nodal_thickness = block.params.has("NODALTHICKNESS");
        let composite = block.params.has("COMPOSITE");
        let thickness = if composite {
            // The layer thicknesses are stored in `layers`; CalculiX sums
            // them internally (`../src/shellsections.f`).
            0.0
        } else if nodal_thickness {
            -1.0
        } else {
            first_number(block).unwrap_or(1.0)
        };
        let layers = if composite {
            composite_layers(block)?
        } else {
            Vec::new()
        };
        let section = PendingSection::Shell {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            orientation: optional_name(block, "ORIENTATION"),
            thickness,
            offset: parse_param_f64(block, "OFFSET")?.unwrap_or(0.0),
            nodal_thickness,
            composite,
            layers,
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    fn membrane_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let nodal_thickness = block.params.has("NODALTHICKNESS");
        let composite = block.params.has("COMPOSITE");
        let thickness = if composite {
            0.0
        } else if nodal_thickness {
            -1.0
        } else {
            first_number(block).unwrap_or(1.0)
        };
        let layers = if composite {
            composite_layers(block)?
        } else {
            Vec::new()
        };
        let section = PendingSection::Membrane {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            orientation: optional_name(block, "ORIENTATION"),
            thickness,
            offset: parse_param_f64(block, "OFFSET")?.unwrap_or(0.0),
            nodal_thickness,
            composite,
            layers,
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    /// `*BEAM SECTION` (`../src/beamsections.f` for `RECT`/`CIRC`,
    /// `../src/beamgeneralsections.f` for `PIPE`/`BOX`/`GENERAL`).
    ///
    /// Data line 1 holds the two thicknesses (`RECT`/`CIRC`) or the section
    /// parameters (`PIPE`: outer radius, wall thickness; `BOX`: a, b, t1..t4;
    /// `GENERAL`: A, I11, I12, I22, k).  Data line 2 is the global unit
    /// vector of the local 1-direction; its default is `(0,0,-1)`.
    fn beam_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = block
            .params
            .get("SECTION")
            .map(normalize_name)
            .unwrap_or_default();
        let nodal_thickness = block.params.has("NODALTHICKNESS");
        let numbers = all_numbers_keep_empty(block)?;
        let normal_line = block.data.get(1).map(|line| fields_keep_empty(&line.text));
        let (thickness, shape, general_props) = match kind.as_str() {
            "CIRC" => {
                let d1 = numbers.first().copied().unwrap_or(1.0);
                let d2 = numbers.get(1).copied().unwrap_or(d1);
                (
                    [d1, d2],
                    Some(BeamShape::Circular { radius: d1 / 2.0 }),
                    None,
                )
            }
            "PIPE" => {
                // Outer radius and wall thickness; the inner radius is
                // `R - t` (doc §"Pipe").
                let outer = numbers.first().copied().unwrap_or(0.0);
                let wall = numbers.get(1).copied().unwrap_or(0.0);
                (
                    [2.0 * outer, 2.0 * outer],
                    Some(BeamShape::Pipe {
                        outer,
                        inner: outer - wall,
                    }),
                    None,
                )
            }
            "BOX" => {
                let take = |index: usize| numbers.get(index).copied().unwrap_or(0.0);
                let width = take(0);
                let height = take(1);
                let t = [take(2), take(3), take(4), take(5)];
                (
                    [width, height],
                    Some(BeamShape::Box { width, height, t }),
                    None,
                )
            }
            "GENERAL" | "GENE" => {
                let take = |index: usize| numbers.get(index).copied().unwrap_or(0.0);
                let props = vec![take(0), take(1), take(2), take(3), take(4)];
                (
                    [1.0, 1.0],
                    Some(BeamShape::General {
                        area: take(0),
                        i11: take(1),
                        i12: take(2),
                        i22: take(3),
                        j: take(4),
                    }),
                    Some(props),
                )
            }
            _ => {
                // `RECT` (and sections without a SECTION parameter, which
                // CalculiX rejects; the first two values are kept anyway).
                let width = numbers.first().copied().unwrap_or(1.0);
                let height = numbers.get(1).copied().unwrap_or(width);
                let shape = if kind == "RECT" || kind.is_empty() {
                    Some(BeamShape::Rectangular { width, height })
                } else {
                    None
                };
                ([width, height], shape, None)
            }
        };
        let normal = match normal_line {
            Some(line) if line.len() >= 3 => {
                let parse = |index: usize| {
                    line.get(index)
                        .and_then(|token| parse_f64(token))
                        .unwrap_or(0.0)
                };
                Some([parse(0), parse(1), parse(2)])
            }
            _ => None,
        };
        let section = PendingSection::Beam {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            orientation: optional_name(block, "ORIENTATION"),
            thickness: if nodal_thickness {
                [-1.0, -1.0]
            } else {
                thickness
            },
            shape,
            normal,
            offset: [
                parse_param_f64(block, "OFFSET1")?.unwrap_or(0.0),
                parse_param_f64(block, "OFFSET2")?.unwrap_or(0.0),
            ],
            nodal_thickness,
            general_props,
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    /// `*FLUID SECTION` / `*FLUID SECTIONS` (`../src/fluidsections.f`).
    ///
    /// The number of element properties depends on `TYPE=`; all numeric data
    /// are stored in deck order, eight values per line.  `fluidsections.f`
    /// also accepts `OIL=` and `CONSTANTS=`; they are accepted here but not
    /// consumed (there is no `Section::Fluid` slot for the second material),
    /// while `LIQUID`, `MANNING`, `TYPE`, `MATERIAL` and `ELSET` are stored.
    fn fluid_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = block
            .params
            .get("TYPE")
            .map(|value| value.trim().to_ascii_uppercase())
            .filter(|value| !value.is_empty());
        // `fluidsections.f` reads `prop` positionally, so an empty field is a
        // zero constant, not a missing one (`chanson1`: `3.5,0.,,0.02443`).
        let mut constants = Vec::new();
        for line in &block.data {
            constants.extend(numeric_row(line, &block.keyword)?);
        }
        let section = PendingSection::Fluid {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            kind,
            constants,
            liquid: block.params.has("LIQUID"),
            manning: block.params.has("MANNING"),
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    /// `*USER SECTION` (`../src/usersections.f`): `CONSTANTS=` values.
    fn user_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let mut constants = Vec::new();
        for line in &block.data {
            constants.extend(numeric_row(line, &block.keyword)?);
        }
        let section = PendingSection::User {
            elset: section_elset(block)?,
            material: optional_name(block, "MATERIAL"),
            constants,
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    /// `*SPRING` (`../src/springs.f`) and `*MASS`.
    ///
    /// For a linear `*SPRING` the first data line is either the stiffness
    /// (when its first field contains a decimal point, e.g. `10.`) or the
    /// spring degrees of freedom (`1,1` for `SPRING2`, `1` for `SPRING1`),
    /// in which case the stiffness follows on the next line.  `spring7.inp`
    /// therefore yields stiffness `10` with dofs `(1,1)`, not stiffness `1`.
    fn discrete_section(&mut self, block: &Block, kind: DiscreteKind) -> Result<(), ParseError> {
        let param_dof = match block.params.get("DOF") {
            Some(text) => Some(parse_dof(text, &block.loc)?),
            None => None,
        };
        let mut dof = param_dof;
        let mut dof2 = None;
        let mut value = None;
        if kind == DiscreteKind::Spring {
            let mut lines = block
                .data
                .iter()
                .filter(|line| !fields(&line.text).is_empty());
            if let Some(first) = lines.next() {
                let f = fields_keep_empty(&first.text);
                let first_is_dof_line = f
                    .first()
                    .is_some_and(|token| !token.contains('.') && parse_f64(token).is_some());
                if first_is_dof_line {
                    let loc = first.loc();
                    dof = Some(parse_dof(&f[0], &loc)?);
                    if let Some(second) = f.get(1).filter(|field| !field.is_empty()) {
                        dof2 = Some(parse_dof(second, &loc)?);
                    }
                    if let Some(stiffness) = lines.next() {
                        let stiffness_fields = fields(&stiffness.text);
                        value = stiffness_fields.first().and_then(|token| parse_f64(token));
                    }
                } else {
                    value = f.first().and_then(|token| parse_f64(token));
                }
            }
            if block.params.has("NONLINEAR") {
                self.warn(
                    &block.loc,
                    "*SPRING, NONLINEAR force/displacement table is not represented; \
                     the first value is used as a linear stiffness",
                );
            }
        } else {
            value = first_number(block);
        }
        let section = PendingSection::Discrete {
            elset: section_elset(block)?,
            kind,
            value: value.unwrap_or(0.0),
            dof,
            dof2,
        };
        self.pending_sections.push((section, block.loc.clone()));
        Ok(())
    }

    /// `*ORIENTATION` (`../src/orientations.f`).
    ///
    /// The first data line holds the six components of the two local axes.
    /// When its first field is not numeric it is the name of a
    /// `*DISTRIBUTION` (`beampo4/5`), which defines per-element axes.  An
    /// optional second data line is `axis, angle` and rotates the local
    /// frame; the rotation is applied here exactly as
    /// `../src/orientations.f` does, so [`Orientation::point_a`] and
    /// [`Orientation::point_b`] hold the final local axes.
    fn orientation(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*ORIENTATION requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let mut lines = block
            .data
            .iter()
            .filter(|line| !fields(&line.text).is_empty());
        let Some(first) = lines.next() else {
            return Err(block.loc.error("*ORIENTATION definition is not complete"));
        };
        let first_fields = fields(&first.text);
        let first_loc = first.loc();
        if parse_f64(&first_fields[0]).is_none() {
            // Distribution-based orientation: the data line is a name.
            let distribution = Some(first_fields[0].trim().to_ascii_uppercase());
            self.warn(
                &first_loc,
                format!(
                    "*ORIENTATION '{name}' uses per-element *DISTRIBUTION '{}'; only global \
                     axes are stored",
                    first_fields[0].trim()
                ),
            );
            if lines.next().is_some() {
                self.warn(
                    &first_loc,
                    format!(
                        "*ORIENTATION '{name}': the additional rotation of a distributed \
                         orientation is not applied"
                    ),
                );
            }
            self.model.orientations.push(Orientation {
                name,
                point_a: [1.0, 0.0, 0.0],
                point_b: [0.0, 1.0, 0.0],
                rotation_deg: 0.0,
                distribution,
            });
            return Ok(());
        }
        let numbers: Vec<f64> = first_fields
            .iter()
            .map(|token| {
                parse_f64(token)
                    .ok_or_else(|| first_loc.error(format!("invalid orientation value '{token}'")))
            })
            .collect::<Result<_, _>>()?;
        if numbers.len() < 6 {
            return Err(block
                .loc
                .error("*ORIENTATION needs at least six numbers (two points)"));
        }
        let mut point_a = [numbers[0], numbers[1], numbers[2]];
        let mut point_b = [numbers[3], numbers[4], numbers[5]];
        let mut rotation_deg = 0.0;
        if let Some(second) = lines.next() {
            let f = fields(&second.text);
            let loc = second.loc();
            if f.len() < 2 {
                return Err(loc.error("*ORIENTATION rotation line needs axis and angle"));
            }
            let axis = parse_i32(&f[0], &loc, "orientation rotation axis")?;
            if !(1..=3).contains(&axis) {
                return Err(loc.error(format!(
                    "*ORIENTATION rotation axis {axis} is not 1, 2 or 3"
                )));
            }
            let angle = parse_f64(&f[1])
                .ok_or_else(|| loc.error(format!("invalid orientation angle '{}'", f[1])))?;
            let (a, b) = rotate_axes(point_a, point_b, axis as usize, angle);
            point_a = a;
            point_b = b;
            rotation_deg = angle;
        }
        self.model.orientations.push(Orientation {
            name,
            point_a,
            point_b,
            rotation_deg,
            distribution: None,
        });
        Ok(())
    }

    /// `*DISTRIBUTION` (`../src/distributions.f`): `NAME=`, then one data
    /// line per element or element set holding the six local axis
    /// components.  The element field is blank on the default (first) line.
    fn distribution(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*DISTRIBUTION requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let mut rows = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let (elset, start) = if f[0].is_empty() {
                (None, 1)
            } else {
                (Some(f[0].trim().to_ascii_uppercase()), 1)
            };
            let mut values = [0.0; 6];
            for (slot, token) in values.iter_mut().zip(f.iter().skip(start)) {
                *slot = parse_f64(token)
                    .ok_or_else(|| loc.error(format!("invalid distribution value '{token}'")))?;
            }
            if f.len() < start + 6 {
                return Err(loc.error("*DISTRIBUTION needs six axis components per line"));
            }
            rows.push(DistributionRow { elset, values });
        }
        self.model.distributions.push(Distribution { name, rows });
        Ok(())
    }

    // ------------------------------------------------------------------
    // Surfaces
    // ------------------------------------------------------------------

    fn surface(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*SURFACE requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        if block.params.is("TYPE", "NODE") {
            // Nodal surface: every data line holds node ids/set names.
            let mut nodes = Vec::new();
            for line in &block.data {
                let f = fields(&line.text);
                if f.is_empty() {
                    continue;
                }
                let loc = line.loc();
                for token in &f {
                    let set = self.node_ref(token, &loc)?;
                    for node in set {
                        if !nodes.contains(&node) {
                            nodes.push(node);
                        }
                    }
                }
            }
            let surface = self
                .model
                .surfaces
                .entry(name.clone())
                .or_insert_with(|| Surface {
                    name,
                    faces: Vec::new(),
                    nodes: Vec::new(),
                });
            add_indices(&mut surface.nodes, nodes);
            return Ok(());
        }
        let mut faces = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *SURFACE line: expected set/element, face"));
            }
            let elements = self.element_ref(&f[0], &loc)?;
            let face = FaceLabel::parse(&f[1])
                .ok_or_else(|| loc.error(format!("unknown face label '{}'", f[1])))?;
            for element in elements {
                faces.push((element, face));
            }
        }
        let surface = self
            .model
            .surfaces
            .entry(name.clone())
            .or_insert_with(|| Surface {
                name,
                faces: Vec::new(),
                nodes: Vec::new(),
            });
        surface.faces.extend(faces);
        Ok(())
    }

    // ------------------------------------------------------------------
    // Model definition cards added in wave 4
    // ------------------------------------------------------------------

    /// `*AMPLITUDE` (`../src/amplitudes.f`): up to four `(time, value)`
    /// pairs per data line.
    fn amplitude(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*AMPLITUDE requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let shift = [
            parse_param_f64(block, "SHIFTX")?.unwrap_or(0.0),
            parse_param_f64(block, "SHIFTY")?.unwrap_or(0.0),
        ];
        let user = block.params.has("USER");
        let mut points = Vec::new();
        if !user {
            for line in &block.data {
                let f = fields(&line.text);
                if f.is_empty() {
                    continue;
                }
                let loc = line.loc();
                if !f.len().is_multiple_of(2) {
                    return Err(loc.error("*AMPLITUDE data line must contain time/value pairs"));
                }
                for pair in f.chunks(2) {
                    let time = parse_f64(&pair[0]).ok_or_else(|| {
                        loc.error(format!("invalid amplitude time '{}'", pair[0]))
                    })?;
                    let value = parse_f64(&pair[1]).ok_or_else(|| {
                        loc.error(format!("invalid amplitude value '{}'", pair[1]))
                    })?;
                    points.push((time + shift[0], value + shift[1]));
                }
            }
        }
        self.model.amplitudes.push(Amplitude {
            name,
            points,
            total_time: block.params.is("TIME", "TOTAL TIME"),
            user,
            shift,
        });
        Ok(())
    }

    /// `*TRANSFORM` (`../src/transforms.f`): `NSET=`, `TYPE=RECTANGULAR|
    /// CYLINDRICAL`, six coordinates (two points).
    fn transform(&mut self, block: &Block) -> Result<(), ParseError> {
        let nset = block
            .params
            .get("NSET")
            .ok_or_else(|| block.loc.error("*TRANSFORM requires NSET=<name>"))?
            .trim()
            .to_string();
        // `../src/transforms.f` only looks at the first letter: `TYPE=C`
        // selects the cylindrical system.
        let kind = if block
            .params
            .get("TYPE")
            .is_some_and(|value| value.trim().to_ascii_uppercase().starts_with('C'))
        {
            TransformKind::Cylindrical
        } else {
            TransformKind::Rectangular
        };
        let numbers = first_numeric_row(block, &block.keyword)?;
        if numbers.len() < 6 {
            return Err(block
                .loc
                .error("*TRANSFORM needs six coordinates (two points)"));
        }
        self.pending_refs.push((
            PendingRef::Transform {
                nset,
                kind,
                params: [
                    numbers[0], numbers[1], numbers[2], numbers[3], numbers[4], numbers[5],
                ],
            },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*TRANSFORMF` (`../src/transformfs.f`): `SURFACE=`,
    /// `TYPE=RECTANGULAR|CYLINDRICAL`, then the six coordinates of the local
    /// system in the first data line.
    fn transform_f(&mut self, block: &Block) -> Result<(), ParseError> {
        let surface = optional_name(block, "SURFACE").map(|name| name.to_ascii_uppercase());
        let kind = if block
            .params
            .get("TYPE")
            .is_some_and(|value| value.trim().to_ascii_uppercase().starts_with('C'))
        {
            TransformKind::Cylindrical
        } else {
            TransformKind::Rectangular
        };
        let numbers = first_numeric_row(block, &block.keyword)?;
        if numbers.len() < 6 {
            return Err(block
                .loc
                .error("*TRANSFORMF needs six coordinates (two points)"));
        }
        self.model.transform_f.push(TransformF {
            surface,
            kind,
            params: [
                numbers[0], numbers[1], numbers[2], numbers[3], numbers[4], numbers[5],
            ],
        });
        Ok(())
    }

    /// `*COUPLING` (`../src/couplings.f`).  The dependent `*KINEMATIC` or
    /// `*DISTRIBUTING` card follows and is handled by
    /// [`Parser::coupling_kind`].
    fn coupling(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("CONSTRAINTNAME")
            .ok_or_else(|| block.loc.error("*COUPLING requires CONSTRAINT NAME=<name>"))?
            .trim()
            .to_string();
        let surface = block.params.get("SURFACE").map(|s| s.trim().to_string());
        let (ref_node, ref_set) = match block.params.get("REFNODE") {
            Some(text) => match parse_i32_opt(text) {
                Some(id) => (Some(id), None),
                None => (None, Some(text.trim().to_string())),
            },
            None => (None, None),
        };
        let orientation = block
            .params
            .get("ORIENTATION")
            .map(|s| s.trim().to_string());
        self.pending_coupling = Some((
            PendingRef::CouplingKind {
                name,
                surface,
                ref_node,
                ref_set,
                orientation,
            },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*KINEMATIC` / `*DISTRIBUTING` data: dof ranges (`first, last`).
    fn coupling_kind(&mut self, block: &Block, kind: CouplingKind) -> Result<(), ParseError> {
        let Some((pending, loc)) = self.pending_coupling.take() else {
            // Standalone dependent card: CalculiX only reads it as part of
            // *COUPLING, so it is ignored.
            return Ok(());
        };
        let PendingRef::CouplingKind {
            name,
            surface,
            ref_node,
            ref_set,
            orientation,
        } = pending
        else {
            return Ok(());
        };
        let mut dofs = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let line_loc = line.loc();
            let first = parse_dof(&f[0], &line_loc)?;
            let last = match f.get(1) {
                Some(token) => parse_dof(token, &line_loc)?,
                None => first,
            };
            if last < first {
                return Err(line_loc.error(format!(
                    "*{} dof range has last ({}) below first ({})",
                    block.keyword,
                    last + 1,
                    first + 1
                )));
            }
            for dof in first..=last {
                if !dofs.contains(&dof) {
                    dofs.push(dof);
                }
            }
        }
        let cyclic_symmetry = block.params.has("CYCLICSYMMETRY");
        self.pending_refs.push((
            PendingRef::Coupling {
                name,
                kind,
                surface_name: surface,
                nodes_name: None,
                ref_node,
                ref_set,
                dofs,
                orientation,
                cyclic_symmetry,
            },
            loc,
        ));
        Ok(())
    }

    /// `*RIGID BODY` (`../src/rigidbodys.f`): `NSET=`/`ELSET=`/`REFNODE=`/
    /// `ROTNODE=`, no data lines.
    fn rigid_body(&mut self, block: &Block) -> Result<(), ParseError> {
        self.pending_refs.push((
            PendingRef::RigidBody {
                nset: optional_name(block, "NSET").or_else(|| optional_name(block, "PINNSET")),
                elset: optional_name(block, "ELSET"),
                ref_node: parse_param_i32(block, "REFNODE")?,
                rot_node: parse_param_i32(block, "ROTNODE")?,
            },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*CONTACT PAIR` (`../src/contactpairs.f`): `slave, master` on each
    /// data line.
    fn contact_pair(&mut self, block: &Block) -> Result<(), ParseError> {
        let interaction = optional_name(block, "INTERACTION").unwrap_or_default();
        let kind = match block.params.get("TYPE").map(normalize_name).as_deref() {
            Some("SURFACETOSURFACE") => ContactType::SurfaceToSurface,
            Some("MORTAR") => ContactType::Mortar,
            Some("MASSLESS") => ContactType::Massless,
            _ => ContactType::NodeToSurface,
        };
        let small_sliding = block.params.has("SMALLSLIDING");
        let linear = block.params.has("LINEAR");
        // `ADJUST=` is either a numeric adjustment or a node set name
        // (`../src/contactpairs.f`).
        let (adjust, adjust_set) = match block.params.get("ADJUST") {
            Some(text) => match parse_f64(text) {
                Some(value) => (Some(value), None),
                None => (None, Some(text.trim().to_ascii_uppercase())),
            },
            None => (None, None),
        };
        let mut pairs = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(
                    loc.error("malformed *CONTACT PAIR line: expected slave and master surface")
                );
            }
            pairs.push(ContactPair {
                slave_surface: f[0].trim().to_ascii_uppercase(),
                master_surface: f[1].trim().to_ascii_uppercase(),
                interaction: interaction.clone(),
                kind,
                small_sliding,
                adjust,
                adjust_set: adjust_set.clone(),
                linear,
            });
        }
        for pair in &pairs {
            // Record the pair adjustment in the unified [`Adjust`] list in its
            // canonical form.  The two `ADJUST=` branches of
            // `../src/contactpairs.f` are exclusive:
            // * numeric `ADJUST=n`: distance limit, applied to the slave
            //   surface (`surface = slave`, `value = n`);
            // * `ADJUST=<set>`: only the set nodes, with **no** distance
            //   limit (`nset = set`, `surface = None`, `value = None`).
            // Keeping the slave surface on the set form would adjust every
            // slave node (`punch2` uses the ordinary node set `CONTACT`).
            let (nset, surface, value) = if let Some(set) = &pair.adjust_set {
                (Some(set.clone()), None, None)
            } else {
                (None, Some(pair.slave_surface.clone()), pair.adjust)
            };
            if nset.is_some() || surface.is_some() {
                self.pending_refs.push((
                    PendingRef::Adjust {
                        nset,
                        surface,
                        value,
                        nodes: Vec::new(),
                    },
                    block.loc.clone(),
                ));
            }
        }
        self.model.contact_pairs.extend(pairs);
        Ok(())
    }

    /// `*TIE` (`../src/ties.f`): `NAME=`, `POSITION TOLERANCE=`, `ADJUST=NO`,
    /// `CYCLIC SYMMETRY`, `MULTISTAGE`; data line `slave, master`.
    fn tie(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*TIE requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let position_tolerance = parse_param_f64(block, "POSITIONTOLERANCE")?;
        // `ties.f`: ADJUST=NO sets tietol(2) = -1; any other value (or the
        // parameter being absent) means "adjust".
        let adjust = !block.params.is("ADJUST", "NO");
        let cyclic_symmetry = block.params.has("CYCLICSYMMETRY");
        let multistage = block.params.has("MULTISTAGE");
        let mut pairs = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *TIE line: expected slave and master surface"));
            }
            pairs.push((
                f[0].trim().to_ascii_uppercase(),
                f[1].trim().to_ascii_uppercase(),
            ));
        }
        if pairs.is_empty() {
            return Err(block
                .loc
                .error("*TIE requires a slave and a master surface"));
        }
        for (slave_surface, master_surface) in pairs {
            self.model.ties.push(Tie {
                name: name.clone(),
                position_tolerance,
                adjust,
                cyclic_symmetry,
                multistage,
                slave_surface,
                master_surface,
            });
        }
        Ok(())
    }

    /// `*ADJUST` (not present in this CalculiX tree; see
    /// [`ccx_model::Adjust`]): `NSET=`, `SURFACE=`, `VALUE=`/`ADJUST=`, and
    /// optional `node/set[, value]` data lines.
    fn adjust(&mut self, block: &Block) -> Result<(), ParseError> {
        let mut value = parse_param_f64(block, "VALUE")?;
        let mut nset = optional_name(block, "NSET").map(|s| s.to_ascii_uppercase());
        if value.is_none()
            && let Some(text) = block.params.get("ADJUST")
        {
            // `ADJUST=CONTACT` is a node set, `ADJUST=0.1` a distance limit.
            match parse_f64(text) {
                Some(number) => value = Some(number),
                None => nset = Some(text.trim().to_ascii_uppercase()),
            }
        }
        let mut nodes = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            match parse_i32_opt(&f[0]) {
                Some(id) => nodes.push(id),
                None => {
                    // A node-set name on a data line is folded into NSET.
                    let set = self
                        .model
                        .node_set(&f[0])
                        .ok_or_else(|| loc.error(format!("unknown node set '{}'", f[0])))?;
                    nodes.extend(set.iter().map(|&index| self.model.nodes[index].id));
                }
            }
            if f.len() > 1 {
                value = Some(
                    parse_f64(&f[1])
                        .ok_or_else(|| loc.error(format!("invalid adjustment '{}'", f[1])))?,
                );
            }
        }
        self.pending_refs.push((
            PendingRef::Adjust {
                nset,
                surface: optional_name(block, "SURFACE").map(|s| s.to_ascii_uppercase()),
                value,
                nodes,
            },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*SURFACE INTERACTION` (`../src/surfaceinteractions.f`).
    fn surface_interaction(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*SURFACE INTERACTION requires NAME=<name>"))?
            .trim()
            .to_ascii_uppercase();
        self.model.interactions.push(SurfaceInteraction {
            name,
            friction: None,
            gap_conductance: None,
            surface_behavior: None,
            contact_damping: None,
        });
        self.current_interaction = Some(self.model.interactions.len() - 1);
        Ok(())
    }

    /// `*SURFACE BEHAVIOR` (`../src/surfacebehaviors.f`): attached to the
    /// most recently defined `*SURFACE INTERACTION`.
    fn surface_behavior(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(index) = self.current_interaction else {
            self.warn(
                &block.loc,
                "*SURFACE BEHAVIOR without a preceding *SURFACE INTERACTION ignored",
            );
            return Ok(());
        };
        let kind = block
            .params
            .get("PRESSURE-OVERCLOSURE")
            .and_then(PressureOverclosure::parse);
        let Some(kind) = kind else {
            self.warn(
                &block.loc,
                "*SURFACE BEHAVIOR without a valid PRESSURE-OVERCLOSURE ignored",
            );
            return Ok(());
        };
        let numbers = first_numeric_row(block, &block.keyword)?;
        let mut behavior = SurfaceBehavior {
            pressure_overclosure: kind,
            ..Default::default()
        };
        match kind {
            PressureOverclosure::Exponential => {
                behavior.c0 = numbers.first().copied();
                behavior.p0 = numbers.get(1).copied();
            }
            PressureOverclosure::Linear | PressureOverclosure::Tied | PressureOverclosure::Hard => {
                behavior.k = numbers.first().copied();
                behavior.tension = numbers.get(1).copied();
                behavior.c0coef = numbers.get(2).copied();
            }
            PressureOverclosure::Tabular => {
                for (row, _) in Self::data_rows(block)? {
                    behavior.table.push(row);
                }
            }
        }
        self.model.interactions[index].surface_behavior = Some(behavior.clone());
        if let Some(change_index) = self.pending_change.take()
            && let Some(ModelChange {
                kind: ModelChangeKind::SurfaceBehavior { behavior: slot, .. },
                ..
            }) = self.model.changes.get_mut(change_index)
        {
            *slot = behavior;
        }
        Ok(())
    }

    /// `*FRICTION` (`../src/frictions.f`): `coefficient, stick slope`.  Only
    /// the last data line is decisive.
    fn friction(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(index) = self.current_interaction else {
            self.warn(
                &block.loc,
                "*FRICTION without a preceding *SURFACE INTERACTION ignored",
            );
            return Ok(());
        };
        let mut friction = Friction::default();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let coefficient = parse_f64(&f[0])
                .ok_or_else(|| loc.error(format!("invalid friction coefficient '{}'", f[0])))?;
            let stick_slope =
                match f.get(1) {
                    Some(token) => Some(parse_f64(token).ok_or_else(|| {
                        loc.error(format!("invalid friction stick slope '{token}'"))
                    })?),
                    None => None,
                };
            friction = Friction {
                coefficient,
                stick_slope,
            };
        }
        self.model.interactions[index].friction = Some(friction);
        if let Some(change_index) = self.pending_change.take()
            && let Some(ModelChange {
                kind: ModelChangeKind::Friction { friction: slot, .. },
                ..
            }) = self.model.changes.get_mut(change_index)
        {
            *slot = friction;
        }
        Ok(())
    }

    /// `*CONTACT DAMPING` (`../src/contactdampings.f`).
    ///
    /// `TANGENTFRACTION=` is `elcon(8)` (default `0`) and the first data field
    /// of each line is the normal damping coefficient `elcon(5)`; the last
    /// line is decisive.  The card attaches to the current
    /// `*SURFACE INTERACTION`.
    fn contact_damping(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(index) = self.current_interaction else {
            self.warn(
                &block.loc,
                "*CONTACT DAMPING without a preceding *SURFACE INTERACTION ignored",
            );
            return Ok(());
        };
        let tangent_fraction = parse_param_f64(block, "TANGENTFRACTION")?.unwrap_or(0.0);
        let mut normal = 0.0;
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            normal = numeric_field(&f[0])
                .ok_or_else(|| loc.error(format!("invalid contact damping '{}'", f[0])))?;
        }
        self.model.interactions[index].contact_damping = Some(ContactDamping {
            normal,
            tangent_fraction,
        });
        Ok(())
    }

    /// `*GAP CONDUCTANCE` (`../src/gapconductances.f`): `conductance[,
    /// pressure[, temperature]]`.
    fn gap_conductance(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(index) = self.current_interaction else {
            self.warn(
                &block.loc,
                "*GAP CONDUCTANCE without a preceding *SURFACE INTERACTION ignored",
            );
            return Ok(());
        };
        let mut gap = GapConductance {
            user: block.params.has("USER"),
            ..Default::default()
        };
        if !gap.user {
            for line in &block.data {
                let f = fields_keep_empty(&line.text);
                if f.is_empty() {
                    continue;
                }
                let loc = line.loc();
                let conductance = numeric_field(&f[0])
                    .ok_or_else(|| loc.error(format!("invalid gap conductance '{}'", f[0])))?;
                let pressure = f
                    .get(1)
                    .and_then(|token| numeric_field(token))
                    .unwrap_or(0.0);
                let temperature = f
                    .get(2)
                    .and_then(|token| numeric_field(token))
                    .unwrap_or(0.0);
                gap.table.push((conductance, pressure, temperature));
            }
        }
        self.model.interactions[index].gap_conductance = Some(gap);
        Ok(())
    }

    /// `*GAP,ELSET=` (`../src/gaps.f`): initial clearance, normal direction
    /// and (data fields 6/7) spring constant and force at infinite clearance.
    fn gap(&mut self, block: &Block) -> Result<(), ParseError> {
        let elset = block
            .params
            .get("ELSET")
            .ok_or_else(|| block.loc.error("*GAP requires ELSET=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let mut entries = Vec::new();
        for (row, loc) in Self::data_rows(block)? {
            if row.len() < 4 {
                return Err(loc.error("*GAP needs the initial clearance and the normal direction"));
            }
            // Fields 6 and 7 are the spring constant and the force at
            // infinite clearance; the Fortran defaults are 1e12 and 1e-3 and
            // field 5 is not read.
            entries.push(GapEntry {
                clearance: row[0],
                normal: [row[1], row[2], row[3]],
                spring_constant: row.get(5).copied().unwrap_or(1.0e12),
                infinite_clearance_force: row.get(6).copied().unwrap_or(1.0e-3),
                raw: row,
            });
        }
        if entries.is_empty() {
            return Err(block.loc.error("*GAP card without data"));
        }
        self.pending_refs
            .push((PendingRef::Gap { elset, entries }, block.loc.clone()));
        Ok(())
    }

    /// `*GAP HEAT GENERATION` (`../src/gapheatgenerations.f`): frictional heat
    /// data below `*SURFACE INTERACTION`.
    fn gap_heat_generation(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(index) = self.current_interaction else {
            self.warn(
                &block.loc,
                "*GAP HEAT GENERATION without a preceding *SURFACE INTERACTION ignored",
            );
            return Ok(());
        };
        let interaction = self.model.interactions[index].name.clone();
        let user = block.params.has("USER");
        let mut values = Vec::new();
        for (row, loc) in Self::data_rows(block)? {
            if row.len() < 3 {
                return Err(loc.error(
                    "*GAP HEAT GENERATION needs the heat conversion factor, \
                     the weighting factor and the differential velocity",
                ));
            }
            values = vec![row[0], row[1], row[2]];
            if values[0] <= 0.0 {
                return Err(
                    loc.error("*GAP HEAT GENERATION conversion factor must be strictly positive")
                );
            }
            if !(0.0..=1.0).contains(&values[1]) {
                return Err(loc.error("*GAP HEAT GENERATION weighting factor must be in [0, 1]"));
            }
        }
        if !user && values.is_empty() {
            return Err(block.loc.error("*GAP HEAT GENERATION card without data"));
        }
        let differential_velocity = if user {
            -0.01
        } else if values[2] < 0.0 {
            -1.0
        } else {
            values[2]
        };
        self.model.gap_heat_generation.push(GapHeatGeneration {
            interaction,
            user,
            conversion_factor: values.first().copied().unwrap_or(0.0),
            weighting_factor: values.get(1).copied().unwrap_or(0.0),
            differential_velocity,
        });
        Ok(())
    }

    /// `*DISTRIBUTING COUPLING` (`../src/distributingcouplings.f`):
    /// `ELSET=` naming one `DCOUP3D` element, then `node/set, weight` rows.
    fn distributing_coupling(&mut self, block: &Block) -> Result<(), ParseError> {
        let elset = block
            .params
            .get("ELSET")
            .ok_or_else(|| {
                block
                    .loc
                    .error("*DISTRIBUTING COUPLING requires ELSET=<name>")
            })?
            .trim()
            .to_ascii_uppercase();
        let mut rows = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("*DISTRIBUTING COUPLING data line needs node/set and weight"));
            }
            let weight = parse_f64(&f[1])
                .ok_or_else(|| loc.error(format!("invalid coupling weight '{}'", f[1])))?;
            rows.push((f[0].trim().to_string(), weight));
        }
        self.pending_refs.push((
            PendingRef::DistributingCoupling { elset, rows },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*PRE-TENSION SECTION` (`../src/pretensionsections.f`): `SURFACE=` or
    /// `ELEMENT=`, `NODE=`, followed by the section normal.
    fn pretension_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let surface = optional_name(block, "SURFACE").map(|s| s.to_ascii_uppercase());
        let element = optional_name(block, "ELEMENT");
        let node = optional_name(block, "NODE");
        let mut normal = [0.0; 3];
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let values = vec3(&f, 0, [0.0; 3], &loc)?;
            let length =
                (values[0] * values[0] + values[1] * values[1] + values[2] * values[2]).sqrt();
            normal = if length > 0.0 {
                [values[0] / length, values[1] / length, values[2] / length]
            } else {
                [0.0; 3]
            };
            break;
        }
        self.pending_refs.push((
            PendingRef::PretensionSection {
                surface,
                element,
                node,
                normal,
            },
            block.loc.clone(),
        ));
        Ok(())
    }

    /// `*CHANGE MATERIAL, NAME=` (`../src/changematerials.f`): subsequent
    /// material cards modify the named material.  Recorded in
    /// [`ccx_model::Model::changes`] with the step index.
    fn change_material(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*CHANGE MATERIAL requires NAME=<material>"))?
            .trim()
            .to_ascii_uppercase();
        match self
            .model
            .materials
            .iter()
            .position(|m| m.name.eq_ignore_ascii_case(&name))
        {
            Some(index) => self.current_material = Some(index),
            None => self.warn(
                &block.loc,
                format!("*CHANGE MATERIAL references unknown material '{name}'"),
            ),
        }
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::Material { name },
        });
        Ok(())
    }

    /// `*CHANGE SOLID SECTION` (`../src/changesolidsections.f`): `ELSET=`,
    /// `MATERIAL=`, optional `ORIENTATION=` and a thickness data line.
    fn change_solid_section(&mut self, block: &Block) -> Result<(), ParseError> {
        let elset = block
            .params
            .get("ELSET")
            .ok_or_else(|| {
                block
                    .loc
                    .error("*CHANGE SOLID SECTION requires ELSET=<name>")
            })?
            .trim()
            .to_ascii_uppercase();
        let material = block
            .params
            .get("MATERIAL")
            .ok_or_else(|| {
                block
                    .loc
                    .error("*CHANGE SOLID SECTION requires MATERIAL=<name>")
            })?
            .trim()
            .to_ascii_uppercase();
        let orientation = optional_name(block, "ORIENTATION").map(|s| s.to_ascii_uppercase());
        let thickness = first_number(block);
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::SolidSection {
                elset,
                material,
                orientation,
                thickness,
            },
        });
        Ok(())
    }

    /// `*CHANGE PLASTIC` (`../src/changeplastics.f`): replaces the plastic
    /// table of the current material.  `HARDENING=KINEMATIC` is accepted;
    /// `COMBINED` and `USER` are rejected by the original.
    fn change_plastic(&mut self, block: &Block) -> Result<(), ParseError> {
        let mi = self.material_index(block)?;
        let material = self.model.materials[mi].name.clone();
        let hardening = match block.params.get("HARDENING").map(normalize_name).as_deref() {
            Some("KINEMATIC") => HardeningKind::Kinematic,
            Some("COMBINED") => {
                return Err(block
                    .loc
                    .error("*CHANGE PLASTIC does not allow HARDENING=COMBINED"));
            }
            Some("USER") => {
                return Err(block
                    .loc
                    .error("*CHANGE PLASTIC does not allow HARDENING=USER"));
            }
            _ => HardeningKind::Isotropic,
        };
        let table = self.plastic_table(block, hardening)?;
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::Plastic { material, table },
        });
        Ok(())
    }

    /// `*CHANGE FRICTION, INTERACTION=` (`../src/changefrictions.f`).
    fn change_friction(&mut self, block: &Block) -> Result<(), ParseError> {
        let interaction = self.change_interaction(block, "*CHANGE FRICTION");
        let index = self.model.changes.len();
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::Friction {
                interaction,
                friction: Friction::default(),
            },
        });
        self.pending_change = Some(index);
        Ok(())
    }

    /// `*CHANGE SURFACE BEHAVIOR, INTERACTION=`
    /// (`../src/changesurfacebehaviors.f`).
    fn change_surface_behavior(&mut self, block: &Block) -> Result<(), ParseError> {
        let interaction = self.change_interaction(block, "*CHANGE SURFACE BEHAVIOR");
        let index = self.model.changes.len();
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::SurfaceBehavior {
                interaction,
                behavior: SurfaceBehavior::default(),
            },
        });
        self.pending_change = Some(index);
        Ok(())
    }

    /// Shared reader of the `INTERACTION=` parameter of the `*CHANGE ...`
    /// cards.  The following `*FRICTION`/`*SURFACE BEHAVIOR` card then edits
    /// that interaction, exactly like `ichangefriction`/`imat` in
    /// `../src/calinput.f`.
    fn change_interaction(&mut self, block: &Block, keyword: &str) -> String {
        let interaction = block
            .params
            .get("INTERACTION")
            .map(|name| name.trim().to_ascii_uppercase())
            .unwrap_or_default();
        match self
            .model
            .interactions
            .iter()
            .position(|i| i.name.eq_ignore_ascii_case(&interaction))
        {
            Some(index) => self.current_interaction = Some(index),
            None => self.warn(
                &block.loc,
                format!("{keyword} references unknown interaction '{interaction}'"),
            ),
        }
        interaction
    }

    /// `*CHANGE CONTACT TYPE` (`../src/changecontacttypes.f`): `TO NODE TO
    /// SURFACE` or `TO MASSLESS`.
    fn change_contact_type(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = if block.params.has("TOMASSLESS")
            || block
                .params
                .get("TO")
                .is_some_and(|value| normalize_name(value) == "MASSLESS")
        {
            ContactType::Massless
        } else {
            ContactType::NodeToSurface
        };
        self.model.changes.push(ModelChange {
            step: self.model.steps.len(),
            kind: ModelChangeKind::ContactType { kind },
        });
        Ok(())
    }

    /// `*MODEL CHANGE` (`../src/modelchanges.f`): element birth/death
    /// (`TYPE=ELEMENT, ADD|REMOVE`) or contact-pair activation
    /// (`TYPE=CONTACT PAIR, ADD|REMOVE`).
    fn model_change(&mut self, block: &Block) -> Result<(), ParseError> {
        let contact_pair =
            block.params.is("TYPE", "CONTACT PAIR") || block.params.has("TYPECONTACTPAIR");
        // `modelchanges.f`: a bare `ADD` also means strain-free
        // (`ADD=STRAINFREE`); `ADD=WITH STRAIN` keeps the strain, and
        // `MECHSTRAINTORESIDUAL` alone is the stress-removal form.
        let mut add = false;
        let mut remove = false;
        let mut strain_free = false;
        for (key, value) in block.params.entries() {
            match key {
                "ADD" => {
                    add = true;
                    let value = normalize_name(value);
                    if value.is_empty() || value == "STRAINFREE" {
                        strain_free = true;
                    }
                }
                "ADDSTRAINFREE" | "MECHSTRAINTORESIDUAL" => strain_free = true,
                "REMOVE" => remove = true,
                _ => {}
            }
        }
        if add && remove {
            return Err(block
                .loc
                .error("*MODEL CHANGE cannot combine ADD and REMOVE"));
        }
        let step = self.model.steps.len();
        if contact_pair {
            let mut pair = None;
            for line in &block.data {
                let f = fields(&line.text);
                if f.len() < 2 {
                    continue;
                }
                pair = Some((
                    f[0].trim().to_ascii_uppercase(),
                    f[1].trim().to_ascii_uppercase(),
                ));
                break;
            }
            let Some((slave_surface, master_surface)) = pair else {
                self.warn(
                    &block.loc,
                    "*MODEL CHANGE, TYPE=CONTACT PAIR needs slave, master",
                );
                return Ok(());
            };
            self.model.changes.push(ModelChange {
                step,
                kind: ModelChangeKind::ContactPair {
                    slave_surface,
                    master_surface,
                    add,
                },
            });
            return Ok(());
        }
        let mut references = Vec::new();
        let mut elements = Vec::new();
        for line in &block.data {
            let loc = line.loc();
            for token in fields(&line.text) {
                let token = token.trim().to_string();
                if token.is_empty() {
                    continue;
                }
                match parse_i32_opt(&token) {
                    Some(id) => match self.model.element_index(id) {
                        Ok(index) => add_indices(&mut elements, [index]),
                        Err(_) => self.warn(
                            &loc,
                            format!("*MODEL CHANGE references unknown element {id}, ignored"),
                        ),
                    },
                    None => match self.model.element_set(&token) {
                        Some(set) => add_indices(&mut elements, set.iter().copied()),
                        None => self.warn(
                            &loc,
                            format!(
                                "*MODEL CHANGE references unknown element set '{token}', ignored"
                            ),
                        ),
                    },
                }
                references.push(token);
            }
        }
        self.model.changes.push(ModelChange {
            step,
            kind: ModelChangeKind::Element {
                references,
                elements,
                add,
                strain_free,
            },
        });
        Ok(())
    }

    /// `*MPC` (`../src/mpcs.f`): the first field is the label, then node ids
    /// or node-set names.  The definition is stored verbatim (resolved) so
    /// the solver can generate the equations; see [`MpcDefinition`].
    fn mpc(&mut self, block: &Block) -> Result<(), ParseError> {
        // `*MPC, BEAM` is accepted as an alternative to the first data field
        // (CalculiX itself only documents the data-label form).
        let label_parameter = block.params.keys().next().map(str::to_string);
        let mut label = label_parameter.clone().unwrap_or_default();
        let mut references = Vec::new();
        let mut first = true;
        for line in &block.data {
            for token in fields_keep_empty(&line.text) {
                if token.is_empty() {
                    continue;
                }
                if first && label_parameter.is_none() {
                    label = token.trim().to_ascii_uppercase();
                    first = false;
                    continue;
                }
                first = false;
                references.push(token.trim().to_string());
            }
        }
        if label.is_empty() {
            self.warn(&block.loc, "*MPC without a label ignored");
            return Ok(());
        }
        let mut nodes = Vec::new();
        for reference in &references {
            match parse_i32_opt(reference) {
                Some(id) => match self.model.node_index(id) {
                    Ok(index) => nodes.push(index),
                    Err(_) => self.warn(
                        &block.loc,
                        format!("*MPC references unknown node {id}, ignored"),
                    ),
                },
                None => match self.model.node_set(reference) {
                    Some(set) => nodes.extend(set.iter().copied()),
                    None => self.warn(
                        &block.loc,
                        format!("*MPC references unknown node set '{reference}', ignored"),
                    ),
                },
            }
        }
        self.model.mpcs.push(MpcDefinition {
            nonlinear: !label.eq_ignore_ascii_case("MEANROT"),
            label,
            nodes,
            references,
        });
        Ok(())
    }

    /// `*NETWORK MPC` (`../src/networkmpcs.f`): `TYPE=`, then a term count
    /// followed by `node, dof, coefficient` lines.
    fn network_mpc(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = block
            .params
            .get("TYPE")
            .map(|value| value.trim().to_ascii_uppercase())
            .unwrap_or_default();
        let mut tokens: Vec<(String, Loc)> = Vec::new();
        for line in &block.data {
            let loc = line.loc();
            for f in fields(&line.text) {
                tokens.push((f, loc.clone()));
            }
        }
        let mut pos = 0;
        while pos < tokens.len() {
            let (count_token, count_loc) = &tokens[pos];
            let count = count_token.parse::<usize>().map_err(|_| {
                count_loc.error(format!(
                    "*NETWORK MPC expects a term count, got '{count_token}'"
                ))
            })?;
            pos += 1;
            if tokens.len() - pos < count * 3 {
                return Err(count_loc.error(format!(
                    "*NETWORK MPC declares {count} terms but the data ended early"
                )));
            }
            let mut terms = Vec::with_capacity(count);
            for _ in 0..count {
                let (node_token, loc) = &tokens[pos];
                let node = self.node_index(node_token, loc)?;
                let dof = parse_dof(&tokens[pos + 1].0, loc)?;
                let coef = parse_f64(&tokens[pos + 2].0).ok_or_else(|| {
                    loc.error(format!(
                        "invalid network MPC coefficient '{}'",
                        tokens[pos + 2].0
                    ))
                })?;
                terms.push(MpcTerm { node, dof, coef });
                pos += 3;
            }
            self.model.network_mpcs.push(NetworkMpc {
                kind: kind.clone(),
                terms,
            });
        }
        Ok(())
    }

    /// `*USER ELEMENT` (`../src/userelements.f`).
    fn user_element(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = block
            .params
            .get("TYPE")
            .map(|value| value.trim().to_ascii_uppercase())
            .unwrap_or_default();
        let parse_count = |key: &str| -> Result<usize, ParseError> {
            match block.params.get(key) {
                Some(text) => text.trim().parse::<usize>().map_err(|_| {
                    block
                        .loc
                        .error(format!("invalid {key}='{text}' on *USER ELEMENT"))
                }),
                None => Ok(0),
            }
        };
        self.model.user_elements.push(UserElementDef {
            kind,
            nodes: parse_count("NODES")?,
            integration_points: parse_count("INTEGRATIONPOINTS")?,
            max_dof: parse_count("MAXDOF")?,
        });
        Ok(())
    }

    /// `*NODAL THICKNESS` (`../src/nodalthicknesss.f`): `node/set,
    /// thickness1[, thickness2]`.
    fn nodal_thickness(&mut self, block: &Block) -> Result<(), ParseError> {
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *NODAL THICKNESS line"));
            }
            let thickness1 = parse_f64(&f[1])
                .ok_or_else(|| loc.error(format!("invalid nodal thickness '{}'", f[1])))?;
            let thickness2 = match f.get(2) {
                Some(token) => parse_f64(token)
                    .ok_or_else(|| loc.error(format!("invalid nodal thickness '{token}'")))?,
                None => 0.0,
            };
            let thickness = [thickness1, thickness2];
            if let Some(_id) = parse_i32_opt(&f[0]) {
                let nodes = self.node_ref(&f[0], &loc)?;
                for node in nodes {
                    if let Some(entry) = self
                        .model
                        .nodal_thickness
                        .iter_mut()
                        .find(|(n, _)| *n == node)
                    {
                        entry.1 = thickness;
                    } else {
                        self.model.nodal_thickness.push((node, thickness));
                    }
                }
            } else {
                self.pending_refs.push((
                    PendingRef::NodalThickness {
                        nset: f[0].trim().to_string(),
                        thickness,
                    },
                    loc,
                ));
            }
        }
        Ok(())
    }

    /// `*NORMAL` (`../src/normals.f`): `element, node, x[, y[, z]]`, the
    /// normal being normalised here exactly like the Fortran.
    ///
    /// The node must occur in the first eight connectivity entries of the
    /// element, and a 3-D continuum element (`C3D*`) is rejected with the
    /// original warning ("specifying a normal on a 3-D element does not make
    /// sense").  The result is stored in [`Model::shell_normals`] keyed by
    /// `(element index, node index)`.
    fn normal(&mut self, block: &Block) -> Result<(), ParseError> {
        if self.step.is_some() {
            self.warn(
                &block.loc,
                "*NORMAL should be placed before all step definitions; kept",
            );
        }
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 3 {
                return Err(loc.error("*NORMAL needs element, node and x"));
            }
            let element_id = parse_i32(&f[0], &loc, "*NORMAL element")?;
            let node_id = parse_i32(&f[1], &loc, "*NORMAL node")?;
            let x = numeric_field(&f[2])
                .ok_or_else(|| loc.error(format!("invalid *NORMAL x '{}'", f[2])))?;
            let y = f
                .get(3)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            let z = f
                .get(4)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            let dd = (x * x + y * y + z * z).sqrt();
            if !dd.is_finite() || dd == 0.0 {
                self.warn(
                    &loc,
                    format!(
                        "*NORMAL for element {element_id}, node {node_id} has zero length; \
                         discarded"
                    ),
                );
                continue;
            }
            let element = match self.model.element_index(element_id) {
                Ok(index) => index,
                Err(_) => {
                    self.warn(
                        &loc,
                        format!("*NORMAL references unknown element {element_id}; discarded"),
                    );
                    continue;
                }
            };
            let node = match self.model.node_index(node_id) {
                Ok(index) => index,
                Err(_) => {
                    self.warn(
                        &loc,
                        format!("*NORMAL references unknown node {node_id}; discarded"),
                    );
                    continue;
                }
            };
            let connectivity = &self.model.elements[element].nodes;
            if !connectivity.iter().take(8).any(|&n| n == node) {
                self.warn(
                    &loc,
                    format!(
                        "*NORMAL: node {node_id} does not belong to element {element_id}; \
                         discarded"
                    ),
                );
                continue;
            }
            if self.model.elements[element].etype.name().starts_with("C3D") {
                self.warn(
                    &loc,
                    format!(
                        "*NORMAL: specifying a normal on 3-D element {element_id} does not \
                         make sense; discarded"
                    ),
                );
                continue;
            }
            self.model
                .shell_normals
                .insert((element, node), [x / dd, y / dd, z / dd]);
        }
        Ok(())
    }

    /// `*FIELD` (not implemented by this CalculiX tree): `VARIABLE=<n>`,
    /// data `node/set, value`.
    fn field(&mut self, block: &Block) -> Result<(), ParseError> {
        let variable = match block.params.get("VARIABLE") {
            Some(text) => text.trim().parse::<usize>().map_err(|_| {
                block
                    .loc
                    .error(format!("invalid VARIABLE='{text}' on *FIELD"))
            })?,
            None => 1,
        };
        let mut values = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *FIELD line: expected node/set, value"));
            }
            let value = parse_f64(&f[1])
                .ok_or_else(|| loc.error(format!("invalid field value '{}'", f[1])))?;
            let nodes = self.node_ref(&f[0], &loc)?;
            values.extend(nodes.into_iter().map(|node| (node, value)));
        }
        self.model.fields.push(Field { variable, values });
        Ok(())
    }

    /// `*SECTION CONTROLS` (not in this CalculiX tree): parameters kept
    /// verbatim, no data lines.
    fn section_controls(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = optional_name(block, "NAME");
        let parameters = block
            .params
            .entries()
            .filter(|(key, _)| *key != "NAME")
            .map(|(key, value)| (key.to_string(), value.to_string()))
            .collect();
        self.model
            .section_controls
            .push(SectionControls { name, parameters });
        Ok(())
    }

    /// `*CONTROLS` (`../src/controlss.f`), stored on the current step.
    ///
    /// `PARAMETERS=TIME INCREMENTATION` has two fixed data lines: the
    /// iteration limits `i0, ir, ip, ic, il, ig, is, ia` and the convergence
    /// factors `df, dc, db, da, ds, dh, dd, wg`.  Blank fields stay `None`
    /// (the Fortran skips them).  Every row is also kept verbatim in
    /// [`Controls::rows`].
    ///
    /// This is **not** the static increment schedule:
    /// [`Step::static_schedule`] comes from `*STATIC` (`statics.f`).
    fn controls(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(
                &block.loc,
                "*CONTROLS outside *STEP ignored (no global control record in the model)",
            );
            return Ok(());
        };
        let parameters: Vec<String> = block
            .params
            .entries()
            .filter(|(key, _)| *key == "PARAMETERS")
            .map(|(_, value)| normalize_name(value))
            .collect();
        let reset = block.params.has("RESET");
        let mut rows = Vec::new();
        let mut optional_rows = Vec::new();
        for line in &block.data {
            let raw = fields_keep_empty(&line.text);
            if raw.is_empty() {
                continue;
            }
            let loc = line.loc();
            let mut optional = Vec::with_capacity(raw.len());
            for token in raw {
                optional.push(if token.is_empty() {
                    None
                } else {
                    Some(parse_f64(&token).ok_or_else(|| {
                        loc.error(format!("expected a number in *CONTROLS, got '{token}'"))
                    })?)
                });
            }
            rows.push(optional.iter().map(|value| value.unwrap_or(0.0)).collect());
            optional_rows.push(optional);
        }
        let time_incrementation = if parameters.iter().any(|name| name == "TIMEINCREMENTATION") {
            let mut decoded = TimeIncrementationControls::default();
            if let Some(row) = optional_rows.first() {
                for (slot, value) in decoded.iteration_limits.iter_mut().zip(row.iter()) {
                    if let Some(value) = value
                        && *value >= 0.0
                        && value.is_finite()
                    {
                        *slot = Some(*value as usize);
                    }
                }
            }
            if let Some(row) = optional_rows.get(1) {
                for (slot, value) in decoded.convergence_factors.iter_mut().zip(row.iter()) {
                    *slot = *value;
                }
            }
            Some(decoded)
        } else {
            None
        };
        let controls = state.step.controls.get_or_insert_with(Controls::default);
        controls.reset |= reset;
        controls.parameters.extend(parameters);
        controls.rows.extend(rows);
        if let Some(decoded) = time_incrementation {
            controls.time_incrementation = Some(decoded);
        }
        Ok(())
    }

    // ------------------------------------------------------------------
    // Loads and boundary conditions
    // ------------------------------------------------------------------

    fn boundary(&mut self, block: &Block) -> Result<(), ParseError> {
        if block.params.is("OP", "NEW")
            && let Some(state) = self.step.as_mut()
            && !state.boundary_cleared
        {
            state.step.boundary.clear();
            state.step.boundary_amplitude.clear();
            state.boundary_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let default_last = if self.three_dimensional { 2 } else { 1 };
        let mut entries = Vec::new();
        let mut amplitudes = Vec::new();
        for line in &block.data {
            // Blank fields matter: `../src/boundarys.f` reads
            // `textpart(2)` = first dof, `textpart(3)` = last dof (blank
            // means "same as first") and `textpart(4)` = value (blank means
            // zero).  `hueeber1` uses `7443, 2, , -5e-07` and
            // `patch_c3d8i` uses `9, 1, , 0`.
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            // `../src/boundarys.f` only checks `1 <= node <= nk`, where `nk`
            // is the largest node id of the deck, so a boundary on an id that
            // has no `*NODE` line (e.g. `planestress3dsens`: node 4) is
            // accepted.  Keep the model index-based and skip such an entry
            // with a warning instead of failing the deck.
            let Some(nodes) = self.node_ref_lenient(&f[0], &loc)? else {
                continue;
            };
            let dof_field = f.get(1).filter(|field| !field.is_empty());
            let end_field = f.get(2).filter(|field| !field.is_empty());
            let value_field = f.get(3).filter(|field| !field.is_empty());
            let (first, last, value, explicit_value) = match dof_field {
                // Node/set only: the pre-existing port convention keeps the
                // "all translational dofs" default for such lines.
                None => (0, default_last, 0.0, false),
                Some(first) => {
                    let first = parse_dof(first, &loc)?;
                    let last = match end_field {
                        Some(last) => parse_dof(last, &loc)?,
                        None => first,
                    };
                    let value = match value_field {
                        Some(value) => parse_f64(value).ok_or_else(|| {
                            loc.error(format!("invalid boundary value '{value}'"))
                        })?,
                        None => 0.0,
                    };
                    (first, last, value, value_field.is_some())
                }
            };
            if last < first {
                return Err(loc.error(format!(
                    "*BOUNDARY dof range has last ({}) below first ({}), using the deck's 1-based dof numbers",
                    last + 1,
                    first + 1
                )));
            }
            for node in nodes {
                entries.push(Boundary {
                    node,
                    first_dof: first,
                    last_dof: last,
                    value,
                    explicit_value,
                });
                if let Some(amplitude) = &amplitude {
                    amplitudes.push(((node, first), amplitude.clone()));
                }
            }
        }
        if let Some(state) = self.step.as_mut() {
            state.step.boundary.extend(entries);
            state.step.boundary_amplitude.extend(amplitudes);
        } else {
            self.model.initial_boundary.extend(entries);
            self.model.initial_boundary_amplitude.extend(amplitudes);
        }
        Ok(())
    }

    fn cload(&mut self, block: &Block) -> Result<(), ParseError> {
        if block.params.is("OP", "NEW")
            && let Some(state) = self.step.as_mut()
            && !state.cload_cleared
        {
            state.step.cload.clear();
            state.step.cload_amplitude.clear();
            state.cload_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut entries = Vec::new();
        let mut amplitudes = Vec::new();
        for line in &block.data {
            // `cloads.f` reads three fixed fields; a blank value is zero.
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *CLOAD line: expected node/set, dof, value"));
            }
            let nodes = self.node_ref(&f[0], &loc)?;
            let dof = parse_dof(&f[1], &loc)?;
            let value = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            for node in nodes {
                entries.push(Cload { node, dof, value });
                if let Some(amplitude) = &amplitude {
                    amplitudes.push(((node, dof), amplitude.clone()));
                }
            }
        }
        if let Some(state) = self.step.as_mut() {
            state.step.cload.extend(entries);
            state.step.cload_amplitude.extend(amplitudes);
        } else {
            self.warn(&block.loc, "*CLOAD outside *STEP ignored");
        }
        Ok(())
    }

    fn dload(&mut self, block: &Block) -> Result<(), ParseError> {
        if block.params.is("OP", "NEW")
            && let Some(state) = self.step.as_mut()
            && !state.dload_cleared
        {
            state.step.dload.clear();
            state.step.dload_amplitude.clear();
            state.dload_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut loads: Vec<(Dload, Option<String>)> = Vec::new();
        for line in &block.data {
            // `../src/dloads.f` always reads field 3 into `xmagnitude`; a
            // blank Fortran numeric field reads as `0`, which is how
            // `Eall,NEWTON` (cubenewt) is meant to be read.
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(
                    loc.error("malformed *DLOAD line: expected element/set, load type, value")
                );
            }
            let elements = self.element_ref(&f[0], &loc)?;
            let label = f[1].trim().to_ascii_uppercase();
            let magnitude = match f.get(2).filter(|value| !value.is_empty()) {
                Some(value) => parse_f64(value)
                    .ok_or_else(|| loc.error(format!("invalid dload magnitude '{value}'")))?,
                None => 0.0,
            };
            let load = if label == "GRAV" {
                let direction = vec3(&f, 3, [0.0, 0.0, -1.0], &loc)?;
                Dload::Gravity {
                    elements,
                    magnitude,
                    direction,
                }
            } else if label == "CENTRIF" {
                let point = vec3(&f, 3, [0.0; 3], &loc)?;
                let axis = vec3(&f, 6, [0.0, 0.0, 1.0], &loc)?;
                Dload::Centrifugal {
                    elements,
                    omega2: magnitude,
                    point,
                    axis,
                }
            } else if label == "NEWTON" {
                Dload::Newton {
                    elements,
                    magnitude,
                }
            } else if label == "BX" || label == "BY" || label == "BZ" {
                let direction = match label.as_str() {
                    "BX" => [1.0, 0.0, 0.0],
                    "BY" => [0.0, 1.0, 0.0],
                    _ => [0.0, 0.0, 1.0],
                };
                Dload::BodyForce {
                    elements,
                    direction,
                    magnitude,
                }
            } else if let Some(face) = network_pressure_label(&label) {
                let node_token = f
                    .get(2)
                    .filter(|value| !value.is_empty())
                    .ok_or_else(|| loc.error("PxNP needs the network node number"))?;
                let id = parse_i32(node_token, &loc, "network pressure node")?;
                let node = self
                    .model
                    .node_index(id)
                    .map_err(|e| loc.error(e.to_string()))?;
                let faces = elements.into_iter().map(|e| (e, face)).collect();
                Dload::NetworkPressure { faces, node }
            } else if let Some(face) = nonuniform_pressure_label(&label) {
                let mut values = Vec::new();
                for token in f.iter().skip(2).filter(|value| !value.is_empty()) {
                    if let Some(value) = parse_f64(token) {
                        values.push(value);
                    }
                }
                let faces = elements.into_iter().map(|e| (e, face)).collect();
                Dload::NonUniformPressure {
                    faces,
                    label: label.clone(),
                    values,
                }
            } else if let Some(face) = pressure_label(&label) {
                let faces = elements.into_iter().map(|e| (e, face)).collect();
                Dload::Pressure { faces, magnitude }
            } else {
                self.warn(&loc, format!("unsupported *DLOAD label '{label}' ignored"));
                continue;
            };
            loads.push((load, amplitude.clone()));
        }
        if let Some(state) = self.step.as_mut() {
            for (load, amplitude) in loads {
                state.step.dload.push(load);
                state.step.dload_amplitude.push(amplitude);
            }
        } else {
            self.warn(&block.loc, "*DLOAD outside *STEP ignored");
        }
        Ok(())
    }

    fn dsload(&mut self, block: &Block) -> Result<(), ParseError> {
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut loads: Vec<(Dload, Option<String>)> = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 3 {
                return Err(loc.error("malformed *DSLOAD line: expected surface, load type, value"));
            }
            let name = f[0].trim().to_ascii_uppercase();
            let surface = self
                .model
                .surfaces
                .get(&name)
                .ok_or_else(|| loc.error(format!("unknown surface '{name}'")))?;
            let faces = surface.faces.clone();
            let magnitude = numeric_field(&f[2])
                .ok_or_else(|| loc.error(format!("invalid dsload magnitude '{}'", f[2])))?;
            loads.push((Dload::Pressure { faces, magnitude }, amplitude.clone()));
        }
        if let Some(state) = self.step.as_mut() {
            for (load, amplitude) in loads {
                state.step.dload.push(load);
                state.step.dload_amplitude.push(amplitude);
            }
        } else {
            self.warn(&block.loc, "*DSLOAD outside *STEP ignored");
        }
        Ok(())
    }

    /// `*EQUATION` (`../src/equations.f`).
    ///
    /// Supported forms:
    /// * `nterm` followed by `node, dof, coefficient` triples; the first
    ///   term's node may be a node set, in which case one equation per node
    ///   of the set is generated (all other terms are copied);
    /// * `*EQUATION, REMOVE` with `node/set, first dof[, last dof]` data: the
    ///   equations whose dependent term matches are removed from this step
    ///   (`equrem2/3/4`);
    /// * `*EQUATION, REMOVEALL`: all equations of this step are dropped.
    fn equation(&mut self, block: &Block) -> Result<(), ParseError> {
        if block.params.has("REMOVEALL") {
            if let Some(state) = self.step.as_mut() {
                state.step.equations.clear();
            } else {
                self.model.initial_equations.clear();
            }
            return Ok(());
        }
        if block.params.has("REMOVE") {
            return self.equation_remove(block);
        }
        let mut tokens: Vec<(String, Loc)> = Vec::new();
        for line in &block.data {
            let loc = line.loc();
            for f in fields(&line.text) {
                tokens.push((f, loc.clone()));
            }
        }
        let mut equations = Vec::new();
        let mut pos = 0;
        while pos < tokens.len() {
            let (count_token, count_loc) = &tokens[pos];
            let count = count_token.parse::<usize>().map_err(|_| {
                count_loc.error(format!(
                    "*EQUATION expects a term count, got '{count_token}'"
                ))
            })?;
            pos += 1;
            if count == 0 {
                continue;
            }
            let needed = count * 3;
            if tokens.len() - pos < needed {
                return Err(count_loc.error(format!(
                    "*EQUATION declares {count} terms but only {} values follow",
                    tokens.len() - pos
                )));
            }
            let mut terms = Vec::with_capacity(count);
            let mut first_set: Option<Vec<usize>> = None;
            for term in 0..count {
                let (node_token, loc) = &tokens[pos];
                let node = if term == 0 {
                    match parse_i32_opt(node_token) {
                        Some(id) => self
                            .model
                            .node_index(id)
                            .map_err(|e| loc.error(e.to_string()))?,
                        None => {
                            // A node set is only allowed for the first term
                            // (`../src/equations.f`).
                            let set = self
                                .model
                                .node_set(node_token)
                                .ok_or_else(|| {
                                    loc.error(format!("unknown node set '{node_token}'"))
                                })?
                                .clone();
                            first_set = Some(set.clone());
                            set.first().copied().unwrap_or(0)
                        }
                    }
                } else {
                    self.node_index(node_token, loc)?
                };
                let dof = parse_dof(&tokens[pos + 1].0, loc)?;
                let coef = parse_f64(&tokens[pos + 2].0).ok_or_else(|| {
                    loc.error(format!(
                        "invalid equation coefficient '{}'",
                        tokens[pos + 2].0
                    ))
                })?;
                terms.push(MpcTerm { node, dof, coef });
                pos += 3;
            }
            match first_set {
                Some(nodes) => {
                    for node in nodes {
                        let mut copy = terms.clone();
                        if let Some(first) = copy.first_mut() {
                            first.node = node;
                        }
                        equations.push(Equation { terms: copy });
                    }
                }
                None => equations.push(Equation { terms }),
            }
        }
        if let Some(state) = self.step.as_mut() {
            state.step.equations.extend(equations);
        } else {
            self.model.initial_equations.extend(equations);
        }
        Ok(())
    }

    /// `*EQUATION, REMOVE` data: `node/set, dof start[, dof end]`.
    fn equation_remove(&mut self, block: &Block) -> Result<(), ParseError> {
        let mut removals: Vec<(usize, usize, usize)> = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let nodes = self.node_ref(&f[0], &loc)?;
            let first = parse_dof(&f[1], &loc)?;
            let last = match f.get(2).filter(|field| !field.is_empty()) {
                Some(last) => parse_dof(last, &loc)?,
                None => first,
            };
            for node in nodes {
                removals.push((node, first, last));
            }
        }
        // `../src/equations.f` removes the MPC whose *dependent* term has the
        // given node/dof (the first term of an equation).
        let equations: &mut Vec<Equation> = match self.step.as_mut() {
            Some(state) => &mut state.step.equations,
            None => &mut self.model.initial_equations,
        };
        let before = equations.len();
        equations.retain(|equation| {
            let Some(dependent) = equation.terms.first() else {
                return true;
            };
            !removals.iter().any(|&(node, first, last)| {
                dependent.node == node && dependent.dof >= first && dependent.dof <= last
            })
        });
        let removed = before - equations.len();
        if removed == 0 && !removals.is_empty() {
            self.warn(
                &block.loc,
                "*EQUATION, REMOVE did not match any dependent term \
                 (CalculiX warns as well)",
            );
        }
        Ok(())
    }

    // ------------------------------------------------------------------
    // Initial conditions / physical constants
    // ------------------------------------------------------------------

    fn initial_conditions(&mut self, block: &Block) -> Result<(), ParseError> {
        let kind = block
            .params
            .get("TYPE")
            .map(normalize_name)
            .unwrap_or_default();
        match kind.as_str() {
            "TEMPERATURE" => self.initial_temperature(block),
            "VELOCITY" => self.initial_velocity(block),
            "FLUIDVELOCITY" => {
                // `initialconditionss.f` stores fluid velocities in `vold`,
                // but the model has historically exposed them through
                // `initial_velocity`; keep both views.
                self.initial_velocity(block)?;
                self.initial_displacement(block)
            }
            "DISPLACEMENT" => self.initial_displacement(block),
            "PRESSURE" => self.initial_pressure(block),
            "TOTALPRESSURE" => self.initial_total_pressure(block),
            "MASSFLOW" => self.initial_mass_flow(block),
            "TURBULENCE" => self.initial_turbulence(block),
            "SOLUTION" => {
                self.model.initial_solution = Some(InitialSolution {
                    user: block.params.has("USER"),
                });
                Ok(())
            }
            "STRESS" => {
                if block.params.has("USER") {
                    // `sigini.f` supplies the values; there are no data lines.
                    self.model.initial_stress_user = true;
                    Ok(())
                } else {
                    self.initial_tensor(block, true)
                }
            }
            "PLASTICSTRAIN" => self.initial_tensor(block, false),
            _ => {
                self.warn(
                    &block.loc,
                    format!(
                        "*INITIAL CONDITIONS type '{}' ignored",
                        block.params.get("TYPE").unwrap_or("")
                    ),
                );
                Ok(())
            }
        }
    }

    fn initial_temperature(&mut self, block: &Block) -> Result<(), ParseError> {
        for line in &block.data {
            // Blank numeric fields are zero and must keep their position:
            // fields 3 and 4 are the two temperature gradients.
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let nodes = self.node_ref(&f[0], &loc)?;
            // `../src/initialconditionss.f` reads `textpart(2)` with
            // `(f20.0)`; a blank field reads as zero, so a line that names
            // only a node or node set is legal (`test/segmentnum.inp` uses
            // `Nall` with no value).
            let temperature = match f.get(1) {
                Some(token) => numeric_field(token)
                    .ok_or_else(|| loc.error(format!("invalid initial temperature '{token}'")))?,
                None => 0.0,
            };
            // Optional gradients (`textpart(3)`/`textpart(4)`), stored per
            // node when present.  `initialconditionss.f` only keeps them for
            // free/user elements, which is a solver decision.
            let gradient = if f.len() > 2 {
                let g1 = f
                    .get(2)
                    .and_then(|token| numeric_field(token))
                    .ok_or_else(|| {
                        loc.error(format!(
                            "invalid initial temperature gradient '{}'",
                            f.get(2).map(String::as_str).unwrap_or("")
                        ))
                    })?;
                let g2 = f
                    .get(3)
                    .and_then(|token| numeric_field(token))
                    .unwrap_or(0.0);
                Some([g1, g2])
            } else {
                None
            };
            self.model
                .initial_temperature
                .extend(nodes.iter().map(|&node| (node, temperature)));
            if let Some(gradient) = gradient {
                self.model
                    .initial_temperature_gradient
                    .extend(nodes.into_iter().map(|node| (node, gradient)));
            }
        }
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=VELOCITY`: `node/set, dof, value`.
    fn initial_velocity(&mut self, block: &Block) -> Result<(), ParseError> {
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error(
                    "malformed *INITIAL CONDITIONS, TYPE=VELOCITY: expected node/set, dof, value",
                ));
            }
            let nodes = self.node_ref(&f[0], &loc)?;
            let dof = parse_dof(&f[1], &loc)?;
            let value = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            self.model
                .initial_velocity
                .extend(nodes.into_iter().map(|node| (node, dof, value)));
        }
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=DISPLACEMENT` / `TYPE=FLUIDVELOCITY`:
    /// `node/set, dof, value`.
    fn initial_displacement(&mut self, block: &Block) -> Result<(), ParseError> {
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error(
                    "malformed *INITIAL CONDITIONS, TYPE=DISPLACEMENT: \
                     expected node/set, dof, value",
                ));
            }
            let nodes = self.node_ref(&f[0], &loc)?;
            let dof = parse_dof(&f[1], &loc)?;
            let value = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            self.model
                .initial_displacement
                .extend(nodes.into_iter().map(|node| (node, dof, value)));
        }
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=PRESSURE`: `node/set, pressure`.
    fn initial_pressure(&mut self, block: &Block) -> Result<(), ParseError> {
        let values = self.initial_nodal_scalar(block, "PRESSURE")?;
        self.model.initial_pressure.extend(values);
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=TOTAL PRESSURE`: `node/set, pressure`.
    fn initial_total_pressure(&mut self, block: &Block) -> Result<(), ParseError> {
        let values = self.initial_nodal_scalar(block, "TOTAL PRESSURE")?;
        self.model.initial_total_pressure.extend(values);
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=MASSFLOW`: `node/set, mass flow`.
    fn initial_mass_flow(&mut self, block: &Block) -> Result<(), ParseError> {
        let values = self.initial_nodal_scalar(block, "MASSFLOW")?;
        self.model.initial_mass_flow.extend(values);
        Ok(())
    }

    /// Shared reader of the `node/set, value` initial conditions.
    fn initial_nodal_scalar(
        &mut self,
        block: &Block,
        kind: &str,
    ) -> Result<Vec<(usize, f64)>, ParseError> {
        let mut result = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error(format!(
                    "malformed *INITIAL CONDITIONS, TYPE={kind}: expected node/set, value"
                )));
            }
            let value = numeric_field(&f[1])
                .ok_or_else(|| loc.error(format!("invalid initial value '{}'", f[1])))?;
            let nodes = self.node_ref(&f[0], &loc)?;
            result.extend(nodes.into_iter().map(|node| (node, value)));
        }
        Ok(result)
    }

    /// `*INITIAL CONDITIONS, TYPE=TURBULENCE`: `node/set` followed by the
    /// turbulence degrees of freedom starting at `m = 5`
    /// (`../src/initialconditionss.f`).
    fn initial_turbulence(&mut self, block: &Block) -> Result<(), ParseError> {
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let mut values = Vec::new();
            for token in f.iter().skip(1) {
                values.push(
                    numeric_field(token)
                        .ok_or_else(|| loc.error(format!("invalid turbulence value '{token}'")))?,
                );
            }
            let nodes = self.node_ref(&f[0], &loc)?;
            self.model
                .initial_turbulence
                .extend(nodes.into_iter().map(|node| (node, values.clone())));
        }
        Ok(())
    }

    /// `*INITIAL CONDITIONS, TYPE=STRESS` / `TYPE=PLASTIC STRAIN`:
    /// `element, integration point, six components`.
    fn initial_tensor(&mut self, block: &Block, stress: bool) -> Result<(), ParseError> {
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 8 {
                return Err(loc.error(
                    "malformed *INITIAL CONDITIONS tensor: expected element, \
                     integration point and six components",
                ));
            }
            let element = self
                .model
                .element_index(parse_i32(&f[0], &loc, "element id")?)
                .map_err(|e| loc.error(e.to_string()))?;
            let integration_point = f[1]
                .trim()
                .parse::<usize>()
                .map_err(|_| loc.error(format!("invalid integration point '{}'", f[1])))?;
            let mut values = [0.0; 6];
            for (slot, token) in values.iter_mut().zip(&f[2..8]) {
                *slot = numeric_field(token)
                    .ok_or_else(|| loc.error(format!("invalid tensor component '{token}'")))?;
            }
            let entry = InitialTensor {
                element,
                integration_point,
                values,
            };
            if stress {
                self.model.initial_stress.push(entry);
            } else {
                self.model.initial_plastic_strain.push(entry);
            }
        }
        Ok(())
    }

    fn physical_constants(&mut self, block: &Block) -> Result<(), ParseError> {
        for (key, slot) in [
            ("ABSOLUTE ZERO", 0usize),
            ("STEFAN BOLTZMANN", 1),
            ("NEWTON GRAVITY", 2),
        ] {
            if let Some(text) = block.params.get(key) {
                let value = parse_f64(text).ok_or_else(|| {
                    block
                        .loc
                        .error(format!("invalid physical constant {key}='{text}'"))
                })?;
                match slot {
                    0 => self.model.physical_constants.absolute_zero = Some(value),
                    1 => self.model.physical_constants.stefan_boltzmann = Some(value),
                    _ => self.model.physical_constants.newton_gravity = Some(value),
                }
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------------
    // Steps and procedures
    // ------------------------------------------------------------------

    fn start_step(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(previous) = self.step.take() {
            self.warn(&previous.loc, "*STEP without *END STEP (step kept)");
            self.model.steps.push(previous.step);
        }
        let mut step = Step::default();
        if let Some(name) = block.params.get("NAME") {
            let name = name.trim();
            if !name.is_empty() {
                step.name = Some(name.to_string());
            }
        }
        if let Some(inc) = block.params.get("INC") {
            step.increments = inc
                .trim()
                .parse::<usize>()
                .map_err(|_| block.loc.error(format!("invalid INC='{inc}'")))?;
            if step.increments == 0 {
                step.increments = 1;
            }
        }
        if let Some(incf) = block.params.get("INCF") {
            step.max_increment = Some(
                incf.trim()
                    .parse::<usize>()
                    .map_err(|_| block.loc.error(format!("invalid INCF='{incf}'")))?,
            );
        }
        // `NLGEOM` without a value means YES (`../src/steps.f`); `NLGEOM=NO`
        // disables it.  `PERTURBATION` is a flag.
        if let Some(value) = block.params.get("NLGEOM") {
            step.nlgeom = Some(!value.eq_ignore_ascii_case("NO"));
        }
        step.perturbation = block.params.has("PERTURBATION");
        step.amplitude_step = block.params.is("AMPLITUDE", "STEP");
        match self.model.steps.last() {
            Some(previous) => {
                step.boundary = previous.boundary.clone();
                step.cload = previous.cload.clone();
                step.dload = previous.dload.clone();
                step.equations = previous.equations.clone();
                step.boundary_amplitude = previous.boundary_amplitude.clone();
                step.cload_amplitude = previous.cload_amplitude.clone();
                step.dload_amplitude = previous.dload_amplitude.clone();
                step.temperature = previous.temperature.clone();
                step.dflux = previous.dflux.clone();
                step.cflux = previous.cflux.clone();
                step.film = previous.film.clone();
                step.radiate = previous.radiate.clone();
            }
            None => {
                step.boundary = self.model.initial_boundary.clone();
                step.boundary_amplitude = self.model.initial_boundary_amplitude.clone();
                step.equations = self.model.initial_equations.clone();
            }
        }
        self.step = Some(StepState {
            step,
            loc: block.loc.clone(),
            boundary_cleared: false,
            cload_cleared: false,
            dload_cleared: false,
            temperature_cleared: false,
            dflux_cleared: false,
            cflux_cleared: false,
            film_cleared: false,
            radiate_cleared: false,
        });
        Ok(())
    }

    fn end_step(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(state) = self.step.take() {
            self.model.steps.push(state.step);
        } else {
            self.warn(&block.loc, "*END STEP without an open *STEP");
        }
        Ok(())
    }

    /// Procedure keywords.  The data-line layout of every procedure is taken
    /// from the corresponding `../src/*s.f` routine.
    fn procedure(&mut self, block: &Block, procedure: Procedure) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(
                &block.loc,
                format!("*{} outside *STEP ignored", block.keyword),
            );
            return Ok(());
        };
        state.step.procedure = procedure;
        let numbers = all_numbers_keep_empty(block)?;
        match procedure {
            Procedure::Static => {
                // `../src/statics.f`: initial increment, period, minimum,
                // maximum.  A missing data line uses the nonlinear defaults
                // `tinc=1, tper=1, tmin=1e-6, tmax=1e30`; `DIRECT` comes from
                // the parameter.
                let direct = block.params.has("DIRECT") && !block.params.is("DIRECT", "NO");
                let has_data = !numbers.is_empty();
                let mut period = numbers.get(1).copied().unwrap_or(0.0);
                if period <= 0.0 {
                    period = 1.0;
                }
                let mut initial = numbers.first().copied().unwrap_or(0.0);
                if initial <= 0.0 {
                    initial = period;
                }
                if initial > period {
                    initial = period;
                }
                let mut min_increment = numbers.get(2).copied().unwrap_or(0.0);
                let mut max_increment = numbers.get(3).copied().unwrap_or(0.0);
                if !direct {
                    if min_increment.abs() < 1.0e-6 * period {
                        min_increment = initial.min(1.0e-6 * period);
                    }
                    if max_increment.abs() < 1.0e-10 {
                        max_increment = 1.0e30;
                    }
                    if initial > max_increment.abs() {
                        initial = max_increment.abs();
                    }
                }
                state.step.static_schedule = Some(StaticSchedule {
                    initial,
                    period,
                    min_increment,
                    max_increment,
                    direct,
                });
                // `time_increment` is the solver's marker for an explicit
                // `*STATIC` data line; a data-less card must keep it `None`
                // after the nonlinear defaults were stored in the schedule.
                if has_data {
                    state.step.time_increment = Some(period);
                }
            }
            Procedure::Dynamic => {
                let mut options = DynamicOptions {
                    explicit: block.params.has("EXPLICIT"),
                    direct: if block.params.is("DIRECT", "NO") {
                        Some(false)
                    } else if block.params.has("DIRECT") {
                        Some(true)
                    } else {
                        None
                    },
                    ..Default::default()
                };
                if let Some(alpha) = parse_param_f64(block, "ALPHA")? {
                    options.alpha = alpha;
                }
                options.dt = numbers.first().copied();
                options.period = numbers.get(1).copied().unwrap_or(0.0);
                if let Some(period) = numbers.get(1).or_else(|| numbers.first()) {
                    state.step.time_increment = Some(*period);
                }
                state.step.dynamic = Some(options);
            }
            Procedure::Frequency => {
                let mut options = FrequencyOptions::default();
                if let Some(nev) = numbers.first().copied() {
                    options.nev = Some(nev.max(0.0) as usize);
                }
                if let Some(lower) = numbers.get(1) {
                    options.lower = *lower;
                }
                if let Some(upper) = numbers.get(2) {
                    options.upper = *upper;
                }
                state.step.frequency = Some(options);
            }
            Procedure::Buckle => {
                let nev = numbers.first().copied().unwrap_or(1.0).max(1.0) as usize;
                let tol = numbers
                    .get(1)
                    .copied()
                    .filter(|value| *value > 0.0)
                    .unwrap_or(1.0e-2);
                let ncv = numbers
                    .get(2)
                    .copied()
                    .filter(|value| *value > 0.0)
                    .map(|value| value as usize)
                    .unwrap_or(4 * nev)
                    + nev;
                let mxiter = numbers
                    .get(3)
                    .copied()
                    .filter(|value| *value > 0.0)
                    .map(|value| value as usize)
                    .unwrap_or(1000);
                state.step.buckling = Some(BucklingOptions {
                    nev,
                    tol,
                    ncv,
                    mxiter,
                });
                state.step.buckle = state.step.buckling;
            }
            Procedure::HeatTransfer => {
                let frequency = block.params.has("FREQUENCY");
                let modal_dynamic = block.params.has("MODALDYNAMIC");
                let mut options = HeatTransferOptions {
                    steady: block.params.has("STEADYSTATE"),
                    frequency,
                    modal_dynamic,
                    storage: block.params.is("STORAGE", "YES"),
                    ..Default::default()
                };
                if frequency {
                    // `heattransfers.f`: the first data field is the number
                    // of thermal eigenmodes, not a time increment.
                    options.nev = numbers
                        .first()
                        .copied()
                        .and_then(|value| (value >= 1.0).then_some(value as usize));
                } else {
                    options.dt = numbers.first().copied();
                    options.period = numbers.get(1).copied().unwrap_or(0.0);
                    if let Some(period) = numbers.get(1).or_else(|| numbers.first()) {
                        state.step.time_increment = Some(*period);
                    }
                }
                state.step.heat_transfer = Some(options);
            }
            Procedure::CoupledTemperatureDisplacement => {
                let mut options = CoupledOptions {
                    steady: block.params.has("STEADYSTATE"),
                    compressible: block.params.has("COMPRESSIBLE"),
                    direct: if block.params.is("DIRECT", "NO") {
                        Some(false)
                    } else if block.params.has("DIRECT") {
                        Some(true)
                    } else {
                        None
                    },
                    time_reset: block.params.has("TIMERESET"),
                    solver: block
                        .params
                        .get("SOLVER")
                        .map(|value| value.trim().to_ascii_uppercase()),
                    ..Default::default()
                };
                if let Some(alpha) = parse_param_f64(block, "ALPHA")? {
                    // `couptempdisps.f` clamps alpha to [-1/3, 0].
                    options.alpha = alpha.clamp(-1.0 / 3.0, 0.0);
                }
                options.max_temperature_change = parse_param_f64(block, "DELTMX")?;
                options.total_time_at_start = parse_param_f64(block, "TOTALTIMEATSTART")?;
                options.dt = numbers.first().copied();
                options.period = numbers.get(1).copied().unwrap_or(0.0);
                options.min_increment = numbers.get(2).copied().unwrap_or(0.0);
                options.max_increment = numbers.get(3).copied().unwrap_or(0.0);
                options.thermal_dt = numbers.get(4).copied();
                if let Some(period) = numbers.get(1).or_else(|| numbers.first()) {
                    state.step.time_increment = Some(*period);
                }
                state.step.coupled = Some(options);
            }
            Procedure::Other => {}
        }
        Ok(())
    }

    /// `*COMPLEX FREQUENCY` (`../src/complexfrequencys.f`).
    ///
    /// Only the complex eigenproblems `CORIOLIS` (`nmethod=6`) and `FLUTTER`
    /// (`nmethod=7`) are valid.  The first data field is `nev`.  The step is
    /// stored as a procedure record, not as a static step:
    /// `Step::procedure = Procedure::Other` plus
    /// `Step::complex_frequency`; a solver must dispatch on the latter.
    fn complex_frequency(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(
                &block.loc,
                "*COMPLEX FREQUENCY outside *STEP ignored (the card is only valid in a step)",
            );
            return Ok(());
        };
        let kind = if block.params.has("CORIOLIS") {
            ComplexFrequencyKind::Coriolis
        } else if block.params.has("FLUTTER") {
            ComplexFrequencyKind::Flutter
        } else {
            return Err(block
                .loc
                .error("*COMPLEX FREQUENCY requires CORIOLIS or FLUTTER (complexfrequencys.f)"));
        };
        let nev = first_numeric_row(block, &block.keyword)?
            .first()
            .copied()
            .unwrap_or(0.0);
        if !nev.is_finite() || nev < 1.0 {
            return Err(block
                .loc
                .error("*COMPLEX FREQUENCY needs at least one eigenvalue on its data line"));
        }
        let parameters = block
            .params
            .entries()
            .map(|(key, value)| (key.to_string(), value.to_string()))
            .collect();
        state.step.procedure = Procedure::Other;
        state.step.complex_frequency = Some(ComplexFrequencyOptions {
            kind,
            nev: nev as usize,
            parameters,
        });
        Ok(())
    }

    /// `*SELECT CYCLIC SYMMETRY MODES, NMIN=, NMAX=`
    /// (`../src/selectcyclicsymmetrymodess.f`): nodal-diameter range of the
    /// current frequency/green step.  The original starts at `0, 0`, clamps a
    /// negative `NMIN` to zero and rejects `NMAX < NMIN`.
    fn select_cyclic_modes(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(
                &block.loc,
                "*SELECT CYCLIC SYMMETRY MODES outside *STEP ignored (the card is only valid \
                 in a step)",
            );
            return Ok(());
        };
        let mut nmin = parse_param_i32(block, "NMIN")?.unwrap_or(0);
        let nmax = parse_param_i32(block, "NMAX")?.unwrap_or(0);
        if nmin < 0 {
            nmin = 0;
        }
        if nmax < nmin {
            return Err(block.loc.error(format!(
                "*SELECT CYCLIC SYMMETRY MODES: NMAX={nmax} is below NMIN={nmin}"
            )));
        }
        state.step.cyclic_mode_selection = Some(CyclicModeSelection {
            nmin: nmin as usize,
            nmax: nmax as usize,
        });
        Ok(())
    }

    /// `*VISCO` (`../src/viscos.f`): ABAQUS-compatibility viscous procedure.
    ///
    /// The data line is `tinc, tper[, tmin, tmax]`.  `nmethod` becomes `-1` in
    /// the original; the step stays a static-like procedure and the parsed
    /// schedule is exposed through [`Step::visco`] and
    /// [`Step::time_increment`] (the period, like `*STATIC`).
    fn visco(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*VISCO outside *STEP ignored");
            return Ok(());
        };
        let numbers = all_numbers_keep_empty(block)?;
        let direct = block.params.has("DIRECT") && !block.params.is("DIRECT", "NO");
        let solver = block
            .params
            .get("SOLVER")
            .map(|value| value.trim().to_ascii_uppercase());
        let cetol = parse_param_f64(block, "CETOL")?;
        let mut options = ViscoOptions {
            direct,
            solver,
            cetol,
            ..Default::default()
        };
        if let (Some(dt), Some(period)) = (numbers.first().copied(), numbers.get(1).copied()) {
            let mut min_increment = numbers.get(2).copied().unwrap_or(0.0);
            let mut max_increment = numbers.get(3).copied().unwrap_or(0.0);
            if !direct {
                // `viscos.f` defaults of the automatic increment schedule.
                if min_increment.abs() < 1.0e-6 * period {
                    min_increment = dt.min(1.0e-6 * period);
                }
                if max_increment.abs() < 1.0e-10 {
                    max_increment = 1.0e30;
                }
                if dt > max_increment {
                    options.dt = Some(max_increment);
                } else {
                    options.dt = Some(dt);
                }
            } else {
                options.dt = Some(dt);
            }
            options.period = period;
            options.min_increment = min_increment;
            options.max_increment = max_increment;
            state.step.time_increment = Some(period);
        }
        state.step.visco = Some(options);
        Ok(())
    }

    /// `*MODAL DAMPING` (`../src/modaldampings.f`).
    fn modal_damping(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*MODAL DAMPING outside *STEP ignored");
            return Ok(());
        };
        let rayleigh = block.params.has("RAYLEIGH");
        let mut damping = ModalDamping {
            rayleigh,
            ..Default::default()
        };
        let mut rows: Vec<Vec<String>> = Vec::new();
        for line in &block.data {
            rows.push(fields_keep_empty(&line.text));
        }
        if rayleigh {
            // `modaldampings.f` reads xmodal(1), xmodal(2) from fields 3 and
            // 4; a line such as `,,0.1,0.2` leaves the first two fields empty.
            let row = rows.first().cloned().unwrap_or_default();
            if let Some(value) = row.get(2).filter(|value| !value.is_empty()) {
                damping.alpha = parse_f64(value);
            }
            if let Some(value) = row.get(3).filter(|value| !value.is_empty()) {
                damping.beta = parse_f64(value);
            }
        } else {
            for row in rows {
                if row.is_empty() {
                    continue;
                }
                let loc = block.loc.clone();
                let lowest = row
                    .first()
                    .and_then(|value| value.trim().parse::<usize>().ok())
                    .ok_or_else(|| loc.error("invalid lower mode on *MODAL DAMPING"))?;
                let mut highest = row
                    .get(1)
                    .and_then(|value| value.trim().parse::<usize>().ok())
                    .unwrap_or(lowest);
                if highest < lowest {
                    highest = lowest;
                }
                let ratio = row
                    .get(2)
                    .and_then(|value| parse_f64(value))
                    .ok_or_else(|| loc.error("invalid damping ratio on *MODAL DAMPING"))?;
                damping.modes.push(ModeDamping {
                    lowest,
                    highest,
                    ratio,
                });
            }
        }
        state.step.modal_damping = Some(damping);
        Ok(())
    }

    /// `*NO ANALYSIS` (`../src/noanalysiss.f`): no equation solving; output
    /// only.  `nmethod=0`, `tper=1`.
    fn no_analysis(&mut self, block: &Block) -> Result<(), ParseError> {
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*NO ANALYSIS outside *STEP ignored");
            return Ok(());
        };
        state.step.no_analysis = true;
        state.step.procedure = Procedure::Other;
        state.step.time_increment = Some(1.0);
        Ok(())
    }

    /// `*SECTION PRINT` (`../src/sectionprints.f`): `SURFACE=`, `NAME=`,
    /// `FREQUENCY=`/`FREQUENCYF=` and a data line with the labels.
    fn section_print(&mut self, block: &Block) -> Result<(), ParseError> {
        let name = block
            .params
            .get("NAME")
            .ok_or_else(|| block.loc.error("*SECTION PRINT requires NAME=<name>"))?
            .trim()
            .to_string();
        let surface = block
            .params
            .get("SURFACE")
            .ok_or_else(|| block.loc.error("*SECTION PRINT requires SURFACE=<name>"))?
            .trim()
            .to_ascii_uppercase();
        let frequency = match block
            .params
            .get("FREQUENCY")
            .or(block.params.get("FREQUENCYF"))
        {
            Some(text) => Some(text.trim().parse::<usize>().map_err(|_| {
                block
                    .loc
                    .error(format!("invalid FREQUENCY='{text}' on *SECTION PRINT"))
            })?),
            None => None,
        };
        let mut labels = Vec::new();
        for line in &block.data {
            for token in fields(&line.text) {
                let label = token.to_ascii_uppercase();
                if !matches!(label.as_str(), "SOF" | "SOM" | "SOAREA" | "FLUX" | "DRAG") {
                    self.warn(
                        &line.loc(),
                        format!("unknown *SECTION PRINT label '{label}' ignored"),
                    );
                    continue;
                }
                if !labels.contains(&label) {
                    labels.push(label);
                }
            }
        }
        let request = SectionPrintRequest {
            name,
            surface,
            labels,
            frequency,
        };
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*SECTION PRINT outside *STEP ignored");
            return Ok(());
        };
        state.step.section_print.push(request);
        Ok(())
    }

    /// `*OUTPUT` (`../src/outputs.f`): `FREQUENCY=`/`FREQ=`, `FREQUENCYF=`.
    fn step_output_options(&mut self, block: &Block) -> Result<(), ParseError> {
        let parse = |key: &str| -> Result<Option<usize>, ParseError> {
            match block.params.get(key) {
                Some(text) => text.trim().parse::<usize>().map(Some).map_err(|_| {
                    block
                        .loc
                        .error(format!("invalid {key}='{text}' on *OUTPUT"))
                }),
                None => Ok(None),
            }
        };
        let frequency = parse("FREQUENCY")?.or(parse("FREQ")?);
        let frequency_f = parse("FREQUENCYF")?;
        let options = OutputOptions {
            frequency,
            frequency_f,
        };
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*OUTPUT outside *STEP ignored");
            return Ok(());
        };
        state.step.output_options = Some(options);
        Ok(())
    }

    /// `*RESTART` (`../src/restarts.f`): `READ`/`WRITE`, `STEP=`,
    /// `FREQUENCY=`, `OVERLAY`.
    fn restart(&mut self, block: &Block) -> Result<(), ParseError> {
        let options = RestartOptions {
            read: block.params.has("READ"),
            write: block.params.has("WRITE"),
            step: match block.params.get("STEP") {
                Some(text) => Some(text.trim().parse::<usize>().map_err(|_| {
                    block
                        .loc
                        .error(format!("invalid STEP='{text}' on *RESTART"))
                })?),
                None => None,
            },
            frequency: match block.params.get("FREQUENCY") {
                Some(text) => Some(text.trim().parse::<usize>().map_err(|_| {
                    block
                        .loc
                        .error(format!("invalid FREQUENCY='{text}' on *RESTART"))
                })?),
                None => None,
            },
            overlay: block.params.has("OVERLAY"),
        };
        if let Some(state) = self.step.as_mut() {
            state.step.restart = Some(options);
        } else {
            self.model.restart = Some(options);
            if options.read {
                self.model.restart_read = Some(options);
            }
        }
        Ok(())
    }

    /// `*SUBSTRUCTURE GENERATE` (`../src/substructuregenerates.f`).
    fn substructure(&mut self, block: &Block) -> Result<(), ParseError> {
        let options = SubstructureOptions {
            solver: optional_name(block, "SOLVER"),
        };
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*SUBSTRUCTURE outside *STEP ignored");
            return Ok(());
        };
        state.step.procedure = Procedure::Other;
        state.step.substructure = Some(options);
        Ok(())
    }

    /// `*TEMPERATURE` (`../src/temperatures.f`): `node/set, temperature`.
    fn temperature(&mut self, block: &Block) -> Result<(), ParseError> {
        if block.params.has("LINTEMP") {
            // `LINTEMP` defines a linearly varying temperature from the data
            // line (interpreted in `../src/temperatures.f`); the values are
            // not node/value pairs, so the card is kept as a marker only.
            self.warn(
                &block.loc,
                "*TEMPERATURE, LINTEMP data ignored (no node values)",
            );
            return Ok(());
        }
        if let Some(state) = self.step.as_mut()
            && block.params.is("OP", "NEW")
            && !state.temperature_cleared
        {
            state.step.temperature.clear();
            state.temperature_cleared = true;
        }
        let mut values = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            let nodes = self.node_ref(&f[0], &loc)?;
            // A missing value is a submodel reference (the value is read from
            // the global model); a blank Fortran field reads as zero.
            let value = match f.get(1) {
                Some(token) => numeric_field(token)
                    .ok_or_else(|| loc.error(format!("invalid temperature '{token}'")))?,
                None => 0.0,
            };
            values.extend(nodes.into_iter().map(|node| (node, value)));
        }
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*TEMPERATURE outside *STEP ignored");
            return Ok(());
        };
        state.step.temperature.push(TemperatureLoad {
            values,
            amplitude: optional_name(block, "AMPLITUDE"),
        });
        Ok(())
    }

    /// Face/surface reference of `*DFLUX`/`*FILM`/`*RADIATE`.
    ///
    /// The first field may be an element id, an element set or a facial
    /// surface.  Returns the element indices and the heat label.
    fn heat_target(
        &self,
        token: &str,
        label: &str,
        loc: &Loc,
    ) -> Result<(Vec<usize>, HeatLabel), ParseError> {
        let heat_label = HeatLabel::parse(label)
            .ok_or_else(|| loc.error(format!("unknown heat load label '{label}'")))?;
        if let Some(id) = parse_i32_opt(token)
            && let Ok(index) = self.model.element_index(id)
        {
            return Ok((vec![index], heat_label));
        }
        if let Some(elements) = self.model.element_set(token) {
            return Ok((elements.clone(), heat_label));
        }
        if let Some(surface) = self.model.surfaces.get(&token.to_ascii_uppercase()) {
            let elements = surface.faces.iter().map(|(element, _)| *element).collect();
            return Ok((elements, heat_label));
        }
        Err(loc.error(format!("unknown element set or surface '{token}'")))
    }

    /// `*DFLUX` (`../src/dfluxs.f`): `element/set/surface, label, magnitude`.
    fn dflux(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(state) = self.step.as_mut()
            && block.params.is("OP", "NEW")
            && !state.dflux_cleared
        {
            state.step.dflux.clear();
            state.dflux_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut loads = Vec::new();
        for line in &block.data {
            let f = fields(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *DFLUX line: expected element/set and label"));
            }
            // The face label may carry a `NU` (non-uniform) suffix
            // (`BFNU`); only the first two characters select the face.
            let face = &f[1].trim()[..2.min(f[1].trim().len())];
            let (elements, label) = self.heat_target(&f[0], face, &loc)?;
            let magnitude = match f.get(2) {
                Some(token) => numeric_field(token)
                    .ok_or_else(|| loc.error(format!("invalid *DFLUX magnitude '{token}'")))?,
                None => 0.0,
            };
            loads.push(Dflux {
                elements,
                label,
                magnitude,
                amplitude: amplitude.clone(),
            });
        }
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*DFLUX outside *STEP ignored");
            return Ok(());
        };
        state.step.dflux.extend(loads);
        Ok(())
    }

    /// `*CFLUX` (`../src/cfluxs.f`): `node/set, dof, magnitude`.
    fn cflux(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(state) = self.step.as_mut()
            && block.params.is("OP", "NEW")
            && !state.cflux_cleared
        {
            state.step.cflux.clear();
            state.cflux_cleared = true;
        }
        let mut fluxes = Vec::new();
        for line in &block.data {
            // `cfluxs.f`: `node/set, dof, magnitude`, blank magnitude = 0.
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 2 {
                return Err(loc.error("malformed *CFLUX line: expected node/set, dof, magnitude"));
            }
            let nodes = self.node_ref(&f[0], &loc)?;
            let dof = parse_dof(&f[1], &loc)?;
            let magnitude = f
                .get(2)
                .and_then(|token| numeric_field(token))
                .unwrap_or(0.0);
            fluxes.extend(nodes.into_iter().map(|node| Cflux {
                node,
                dof,
                magnitude,
            }));
        }
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*CFLUX outside *STEP ignored");
            return Ok(());
        };
        state.step.cflux.extend(fluxes);
        Ok(())
    }

    /// `*FILM` (`../src/films.f`): `element/set, label, sink temperature,
    /// film coefficient`.  With a `FC` label the third field is a node and
    /// the coefficient is optional.
    fn film(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(state) = self.step.as_mut()
            && block.params.is("OP", "NEW")
            && !state.film_cleared
        {
            state.step.film.clear();
            state.film_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut films = Vec::new();
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 3 {
                return Err(loc.error("malformed *FILM line: expected element/set, label, data"));
            }
            let raw_label = f[1].trim().to_ascii_uppercase();
            let (elements, label) =
                self.heat_target(&f[0], &raw_label[..2.min(raw_label.len())], &loc)?;
            let forced = raw_label.contains("FC");
            let (sink_temperature, coefficient, sink_node) = if forced {
                let node = self.node_index(&f[2], &loc)?;
                let coefficient = match f.get(3) {
                    Some(token) => numeric_field(token)
                        .ok_or_else(|| loc.error(format!("invalid film coefficient '{token}'")))?,
                    None => -1.0,
                };
                (0.0, coefficient, Some(node))
            } else {
                let sink = numeric_field(&f[2]).ok_or_else(|| {
                    loc.error(format!("invalid film sink temperature '{}'", f[2]))
                })?;
                let coefficient = match f.get(3) {
                    Some(token) => numeric_field(token)
                        .ok_or_else(|| loc.error(format!("invalid film coefficient '{token}'")))?,
                    None => {
                        return Err(loc.error("malformed *FILM line: missing film coefficient"));
                    }
                };
                (sink, coefficient, None)
            };
            films.push(Film {
                elements,
                label,
                sink_temperature,
                coefficient,
                sink_node,
                amplitude: amplitude.clone(),
            });
        }
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*FILM outside *STEP ignored");
            return Ok(());
        };
        state.step.film.extend(films);
        Ok(())
    }

    /// `*RADIATE` (`../src/radiates.f`): `element/set, label, sink
    /// temperature, emissivity`.
    fn radiate(&mut self, block: &Block) -> Result<(), ParseError> {
        if let Some(state) = self.step.as_mut()
            && block.params.is("OP", "NEW")
            && !state.radiate_cleared
        {
            state.step.radiate.clear();
            state.radiate_cleared = true;
        }
        let amplitude = optional_name(block, "AMPLITUDE");
        let mut loads = Vec::new();
        let cavity = match block.params.get("CAVITY") {
            Some(text) => Some(text.trim().parse::<usize>().map_err(|_| {
                block
                    .loc
                    .error(format!("invalid CAVITY='{text}' on *RADIATE"))
            })?),
            None => None,
        };
        // `radiates.f`: with `ENVNODE` the third data field is a *node id*
        // whose temperature is the environment/sink temperature, not the
        // sink temperature itself.
        let environment_node = block.params.has("ENVNODE");
        for line in &block.data {
            let f = fields_keep_empty(&line.text);
            if f.is_empty() {
                continue;
            }
            let loc = line.loc();
            if f.len() < 3 {
                return Err(loc.error(
                    "malformed *RADIATE line: expected element/set, label, sink temperature or \
                     environment node",
                ));
            }
            let raw_label = f[1].trim().to_ascii_uppercase();
            let (elements, label) =
                self.heat_target(&f[0], &raw_label[..2.min(raw_label.len())], &loc)?;
            let (sink_temperature, emissivity, sink_node) = if environment_node {
                let id = parse_i32(&f[2], &loc, "*RADIATE environment node")?;
                let node = match self.model.node_index(id) {
                    Ok(node) => node,
                    Err(_) => {
                        self.warn(
                            &loc,
                            format!("*RADIATE, ENVNODE references unknown node {id}; load ignored"),
                        );
                        continue;
                    }
                };
                let emissivity = f
                    .get(3)
                    .and_then(|token| numeric_field(token))
                    .unwrap_or(1.0);
                (0.0, emissivity, Some(node))
            } else {
                match f.get(3) {
                    Some(token) => {
                        let sink = numeric_field(&f[2]).ok_or_else(|| {
                            loc.error(format!("invalid radiation sink temperature '{}'", f[2]))
                        })?;
                        let emissivity = numeric_field(token)
                            .ok_or_else(|| loc.error(format!("invalid emissivity '{token}'")))?;
                        (sink, emissivity, None)
                    }
                    None => {
                        let sink = numeric_field(&f[2]).ok_or_else(|| {
                            loc.error(format!("invalid radiation sink temperature '{}'", f[2]))
                        })?;
                        (sink, 1.0, None)
                    }
                }
            };
            loads.push(Radiate {
                elements,
                label,
                sink_temperature,
                emissivity,
                sink_node,
                cavity,
                amplitude: amplitude.clone(),
            });
        }
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*RADIATE outside *STEP ignored");
            return Ok(());
        };
        state.step.radiate.extend(loads);
        Ok(())
    }

    // ------------------------------------------------------------------
    // Output requests
    // ------------------------------------------------------------------

    fn output(&mut self, block: &Block, kind: OutputKind) -> Result<(), ParseError> {
        let node_set_name = block
            .params
            .get("NSET")
            .map(|name| name.trim().to_string())
            .filter(|name| !name.is_empty());
        let element_set_name = block
            .params
            .get("ELSET")
            .map(|name| name.trim().to_string())
            .filter(|name| !name.is_empty());
        let node_set = match block.params.get("NSET") {
            Some(name) => Some(
                self.model
                    .node_set(name)
                    .cloned()
                    .ok_or_else(|| block.loc.error(format!("unknown node set '{name}'")))?,
            ),
            None => None,
        };
        let element_set = match block.params.get("ELSET") {
            Some(name) => Some(
                self.model
                    .element_set(name)
                    .cloned()
                    .ok_or_else(|| block.loc.error(format!("unknown element set '{name}'")))?,
            ),
            None => None,
        };
        let frequency = match block.params.get("FREQUENCY") {
            Some(text) => text
                .trim()
                .parse::<usize>()
                .map_err(|_| block.loc.error(format!("invalid FREQUENCY='{text}'")))?,
            None => 1,
        };
        let global = block.params.flag("GLOBAL");
        let totals = block.params.flag("TOTALS");
        let output = block
            .params
            .get("OUTPUT")
            .map(|text| text.trim().to_ascii_uppercase());

        let mut requests = Vec::new();
        for line in &block.data {
            let keys = fields(&line.text)
                .into_iter()
                .map(|key| key.to_ascii_uppercase())
                .collect::<Vec<_>>();
            if keys.is_empty() {
                continue;
            }
            requests.push(OutputRequest {
                keys,
                node_set: node_set.clone(),
                element_set: element_set.clone(),
                node_set_name: node_set_name.clone(),
                element_set_name: element_set_name.clone(),
                frequency,
                global,
                output: output.clone(),
                totals,
            });
        }
        if requests.is_empty() {
            requests.push(OutputRequest {
                keys: Vec::new(),
                node_set,
                element_set,
                node_set_name,
                element_set_name,
                frequency,
                global,
                output,
                totals,
            });
        }

        let Some(state) = self.step.as_mut() else {
            self.warn(
                &block.loc,
                format!("*{} outside *STEP ignored", block.keyword),
            );
            return Ok(());
        };
        match kind {
            OutputKind::ContactFile => state.step.contact_file.extend(requests),
            OutputKind::NodePrint => state.step.output.node_print.extend(requests),
            OutputKind::ElPrint => state.step.output.el_print.extend(requests),
            OutputKind::NodeFile => state.step.output.node_file.extend(requests),
            OutputKind::ElFile => state.step.output.el_file.extend(requests),
        }
        Ok(())
    }

    /// `*CONTACT PRINT` (`../src/contactprints.f`): `SLAVE=`, `MASTER=`,
    /// `NSET=`, `FREQUENCY=`, `FREQUENCYF=`, `TOTALS=YES|ONLY`,
    /// `TIMEPOINTS=`, then the contact labels (`CDIS`, `CSTRESS`, `CNUM`,
    /// `CELS`, `CF`, `CFN`, `CFS`).
    fn contact_print(&mut self, block: &Block) -> Result<(), ParseError> {
        let upper = |key: &str| {
            block
                .params
                .get(key)
                .map(|value| value.trim().to_ascii_uppercase())
                .filter(|value| !value.is_empty())
        };
        let node_set_name = block
            .params
            .get("NSET")
            .map(|name| name.trim().to_string())
            .filter(|name| !name.is_empty());
        let node_set = match node_set_name.as_deref() {
            Some(name) => Some(
                self.model
                    .node_set(name)
                    .cloned()
                    .ok_or_else(|| block.loc.error(format!("unknown node set '{name}'")))?,
            ),
            None => None,
        };
        let frequency = match block.params.get("FREQUENCY") {
            Some(text) => text
                .trim()
                .parse::<usize>()
                .map_err(|_| block.loc.error(format!("invalid FREQUENCY='{text}'")))?,
            None => 1,
        };
        let frequency_f = match block.params.get("FREQUENCYF") {
            Some(text) => Some(
                text.trim()
                    .parse::<usize>()
                    .map_err(|_| block.loc.error(format!("invalid FREQUENCYF='{text}'")))?,
            ),
            None => None,
        };
        let totals = match block.params.get("TOTALS").map(normalize_name).as_deref() {
            Some("YES") => ContactTotals::Yes,
            Some("ONLY") => ContactTotals::Only,
            _ => ContactTotals::None,
        };
        let mut keys: Vec<String> = Vec::new();
        for line in &block.data {
            keys.extend(
                fields(&line.text)
                    .into_iter()
                    .map(|key| key.to_ascii_uppercase()),
            );
        }
        let request = ContactPrintRequest {
            keys,
            slave_surface: upper("SLAVE"),
            master_surface: upper("MASTER"),
            node_set_name,
            node_set,
            frequency,
            frequency_f,
            totals,
            time_points: upper("TIMEPOINTS"),
        };
        let Some(state) = self.step.as_mut() else {
            self.warn(&block.loc, "*CONTACT PRINT outside *STEP ignored");
            return Ok(());
        };
        state.step.contact_print.push(request);
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum OutputKind {
    NodePrint,
    ElPrint,
    NodeFile,
    ElFile,
    ContactFile,
}

#[derive(Clone, Copy)]
enum ScalarProperty {
    Density,
}

/// Add indices to a set, preserving order and skipping duplicates.
fn add_indices(set: &mut Vec<usize>, indices: impl IntoIterator<Item = usize>) {
    // Deduplicate in linear time with a hash set: the old `Vec::contains`
    // loop was O(n²) for large `NSET`/`ELSET` blocks (e.g. `EALL` with 100k
    // elements), dominating deck parsing time.
    let mut seen: std::collections::HashSet<usize> = set.iter().copied().collect();
    for index in indices {
        if seen.insert(index) {
            set.push(index);
        }
    }
}

/// Rotate the local axes `a`/`b` about the local `axis` (1-based) by
/// `angle` degrees, reproducing the Rodrigues construction of
/// `../src/orientations.f` (`transformatrix` + `c(i,j)`).
fn rotate_axes(a: [f64; 3], b: [f64; 3], axis: usize, angle: f64) -> ([f64; 3], [f64; 3]) {
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let n = norm(a);
    if n == 0.0 {
        return (a, b);
    }
    let e1 = [a[0] / n, a[1] / n, a[2] / n];
    let dot = e1[0] * b[0] + e1[1] * b[1] + e1[2] * b[2];
    let e2 = [b[0] - dot * e1[0], b[1] - dot * e1[1], b[2] - dot * e1[2]];
    let n2 = norm(e2);
    if n2 == 0.0 {
        return (a, b);
    }
    let e2 = [e2[0] / n2, e2[1] / n2, e2[2] / n2];
    let e3 = [
        e1[1] * e2[2] - e2[1] * e1[2],
        e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e2[0] * e1[1],
    ];
    let frame = [
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ];
    let p = [frame[0][axis - 1], frame[1][axis - 1], frame[2][axis - 1]];
    let angle = angle.to_radians();
    let (dc, ds) = (angle.cos(), angle.sin());
    let c = [
        [
            dc + (1.0 - dc) * p[0] * p[0],
            -ds * p[2] + (1.0 - dc) * p[0] * p[1],
            ds * p[1] + (1.0 - dc) * p[0] * p[2],
        ],
        [
            ds * p[2] + (1.0 - dc) * p[1] * p[0],
            dc + (1.0 - dc) * p[1] * p[1],
            -ds * p[0] + (1.0 - dc) * p[1] * p[2],
        ],
        [
            -ds * p[1] + (1.0 - dc) * p[2] * p[0],
            ds * p[0] + (1.0 - dc) * p[2] * p[1],
            dc + (1.0 - dc) * p[2] * p[2],
        ],
    ];
    let mul = |v: [f64; 3]| {
        [
            c[0][0] * v[0] + c[0][1] * v[1] + c[0][2] * v[2],
            c[1][0] * v[0] + c[1][1] * v[1] + c[1][2] * v[2],
            c[2][0] * v[0] + c[2][1] * v[1] + c[2][2] * v[2],
        ]
    };
    (mul(e1), mul(e2))
}

/// Expand `start, end[, increment]` (inclusive) into ids.
fn expand_generate(fields: &[String], loc: &Loc) -> Result<Vec<i32>, ParseError> {
    if fields.len() < 2 {
        return Err(loc.error("*GENERATE needs start and end values"));
    }
    let start = parse_i32(&fields[0], loc, "GENERATE start")?;
    let end = parse_i32(&fields[1], loc, "GENERATE end")?;
    let increment = match fields.get(2) {
        Some(text) => parse_i32(text, loc, "GENERATE increment")?,
        None => 1,
    };
    if increment <= 0 {
        return Err(loc.error("*GENERATE increment must be positive"));
    }
    let mut ids = Vec::new();
    if start == end {
        ids.push(start);
    } else if start < end {
        let mut id = start;
        while id <= end {
            ids.push(id);
            id = id.saturating_add(increment);
        }
    }
    Ok(ids)
}

fn parse_i32_opt(token: &str) -> Option<i32> {
    token.trim().parse::<i32>().ok()
}

fn parse_i32(token: &str, loc: &Loc, what: &str) -> Result<i32, ParseError> {
    token
        .trim()
        .parse::<i32>()
        .map_err(|_| loc.error(format!("invalid {what} '{token}'")))
}

fn parse_coord(token: &str, loc: &Loc) -> Result<f64, ParseError> {
    parse_f64(token).ok_or_else(|| loc.error(format!("invalid coordinate '{token}'")))
}

/// Parse a deck dof (1-based, x=1) into a 0-based dof index.
///
/// CalculiX uses dof numbers above 6 as well: `../src/boundarys.f` and
/// `../src/equations.f` map `8` (the Abaqus "rotation" number) to `4`, and
/// `11` to `0` (the internal temperature dof).  This port stores the
/// temperature at index 10 (see `../src/cfluxs.f`), so both `0` and `11` map
/// to `10` and `8` maps to `3` (rotation about the local x axis).
fn parse_dof(token: &str, loc: &Loc) -> Result<usize, ParseError> {
    let dof = token
        .trim()
        .parse::<usize>()
        .map_err(|_| loc.error(format!("invalid degree of freedom '{token}'")))?;
    Ok(match dof {
        0 | 11 => 10,
        8 => 3,
        _ => dof - 1,
    })
}

fn vec3(
    fields: &[String],
    start: usize,
    default: [f64; 3],
    loc: &Loc,
) -> Result<[f64; 3], ParseError> {
    let mut out = default;
    for (axis, slot) in out.iter_mut().enumerate() {
        if let Some(token) = fields.get(start + axis) {
            *slot = parse_f64(token)
                .ok_or_else(|| loc.error(format!("invalid vector component '{token}'")))?;
        }
    }
    Ok(out)
}

/// Parse a `*DLOAD` pressure label. `P` alone means shell pressure; numbered
/// labels (`P1`..`P6`, `S1`..`S6`, `SPOS`, `SNEG`) are passed through.
fn pressure_label(label: &str) -> Option<FaceLabel> {
    if label == "P" {
        return Some(FaceLabel::ShellFace(1));
    }
    FaceLabel::parse(label)
}

/// `PxNP`: pressure taken from a fluid-network node (`../doc/CalculiX.tex`
/// §"Distributed loads").
fn network_pressure_label(label: &str) -> Option<FaceLabel> {
    let base = label.strip_suffix("NP")?;
    pressure_label(base)
}

/// `PxNUy`: non-uniform pressure supplied by user subroutine `dload.f`.
fn nonuniform_pressure_label(label: &str) -> Option<FaceLabel> {
    let rest = label.strip_prefix('P')?;
    let digits = rest.chars().take_while(char::is_ascii_digit).count();
    if digits == 0 {
        return None;
    }
    let (face, suffix) = rest.split_at(digits);
    if !suffix.starts_with("NU") {
        return None;
    }
    pressure_label(&format!("P{face}"))
}

/// Number of nodes in the connectivity of a CalculiX element.
///
/// This cannot use [`ElementType::nodes`] from `ccx-model` because that table
/// reports `C3D4` as 3-noded, `C3D8*` as 4-noded and `T2D2` as 3-noded.
fn expected_nodes(etype: &ElementType) -> usize {
    use ElementType::*;
    match etype {
        C3D4 => 4,
        C3D6 => 6,
        C3D8 | C3D8R | C3D8I => 8,
        C3D10 => 10,
        C3D15 => 15,
        C3D20 | C3D20R => 20,
        CPS3 | CPE3 | CAX3 | M3D3 | M2D3 | S3 => 3,
        CPS4 | CPS4R | CPE4 | CPE4R | CAX4 | CAX4R | M3D4 | M3D4R | M2D4 | S4 | S4R => 4,
        CPS6 | CPE6 | CAX6 | M3D6 | S6 => 6,
        CPS8 | CPS8R | CPE8 | CPE8R | CAX8 | CAX8R | M3D8 | M3D8R | S8 | S8R => 8,
        T2D2 | T3D2 | B21 | B31 | B31R | SPRING2 | SPRINGA | DASHPOTA | GAPUNI => 2,
        B22 | B32 | B32R | T3D3 | D => 3,
        F3D4 => 4,
        F3D6 => 6,
        F3D8 | F3D8R => 8,
        SPRING1 | MASS | DCOUP3D => 1,
        Unsupported(name) => {
            let name = name.trim().to_ascii_uppercase();
            if name == "DCOUP3D" {
                1
            } else if name == "F3D8" || name == "F3D8R" {
                8
            } else if name == "F3D4" {
                4
            } else if name == "F3D6" {
                6
            } else if name == "DASHPOTA" {
                2
            } else if (name.starts_with("DC") || name.starts_with("DS")) && name != "DCOUP3D" {
                // `../src/elements.f` strips the leading `D` of the Abaqus
                // heat-transfer labels (`DC3D8` -> `C3D8`, `DS4` -> `S4`).
                expected_nodes(&ElementType::parse(&name[1..]))
            } else if name.starts_with('D') {
                // Fluid network element (`D`).
                3
            } else {
                0
            }
        }
    }
}

/// True for a CalculiX network element label: `label(1:1)=='D'` except
/// `DCOUP3D`, `DASHPOTA` and the `DC*`/`DS*` heat-transfer aliases
/// (`../src/elements.f`).
fn is_network_label(name: &str) -> bool {
    let name = name.trim().to_ascii_uppercase();
    name.starts_with('D')
        && name != "DCOUP3D"
        && name != "DASHPOTA"
        && !name.starts_with("DC")
        && !name.starts_with("DS")
}

/// Element set name of a section keyword (required).
fn section_elset(block: &Block) -> Result<String, ParseError> {
    block
        .params
        .get("ELSET")
        .map(|name| name.trim().to_ascii_uppercase())
        .ok_or_else(|| {
            block
                .loc
                .error(format!("*{} requires ELSET=<name>", block.keyword))
        })
}

/// Optional upper-case-stable name parameter (`MATERIAL`, `ORIENTATION`, ...).
fn optional_name(block: &Block, key: &str) -> Option<String> {
    block
        .params
        .get(key)
        .map(|name| name.trim().to_string())
        .filter(|name| !name.is_empty())
}

fn first_number(block: &Block) -> Option<f64> {
    block
        .data
        .iter()
        .find_map(|line| fields(&line.text).iter().find_map(|token| parse_f64(token)))
}

/// Every data line of a fixed-field card, blank fields read as `0.0`.
fn all_numbers_keep_empty(block: &Block) -> Result<Vec<f64>, ParseError> {
    let mut numbers = Vec::new();
    for line in &block.data {
        numbers.extend(numeric_row(line, &block.keyword)?);
    }
    Ok(numbers)
}

/// Read one numeric field; a blank field is Fortran `0.0`.
fn numeric_field(token: &str) -> Option<f64> {
    if token.trim().is_empty() {
        Some(0.0)
    } else {
        parse_f64(token)
    }
}

/// Read a data line as fixed fields, preserving blank positions.
///
/// CalculiX reads data lines positionally with `(f20.0)`/`(i10)` formats
/// (`../src/splitline.f` keeps a blank field in the middle of a line), and a
/// blank numeric field reads as `0.0`.  Dropping blanks would shift every
/// following value: `chanson1` has `3.5,0.,,0.02443,2.e-3,10.`, whose third
/// constant is zero.  This helper is the field-preserving numeric reader for
/// cards whose data are fixed columns.
fn numeric_row(line: &SourceLine, keyword: &str) -> Result<Vec<f64>, ParseError> {
    let loc = line.loc();
    let raw = fields_keep_empty(&line.text);
    let mut row = Vec::with_capacity(raw.len());
    for token in raw {
        let value = numeric_field(&token)
            .ok_or_else(|| loc.error(format!("expected a number in *{keyword}, got '{token}'")))?;
        row.push(value);
    }
    Ok(row)
}

/// First data line of a fixed-field card, read with blanks preserved.
fn first_numeric_row(block: &Block, keyword: &str) -> Result<Vec<f64>, ParseError> {
    for line in &block.data {
        let row = numeric_row(line, keyword)?;
        if !row.is_empty() {
            return Ok(row);
        }
    }
    Ok(Vec::new())
}

/// Numeric keyword parameter (`ALPHA=`, `OFFSET=`, ...).
fn parse_param_f64(block: &Block, key: &str) -> Result<Option<f64>, ParseError> {
    match block.params.get(key) {
        Some(text) => match parse_f64(text) {
            Some(value) => Ok(Some(value)),
            None => Err(block
                .loc
                .error(format!("invalid {key}='{text}' on *{}", block.keyword))),
        },
        None => Ok(None),
    }
}

/// Integer keyword parameter (`REFNODE=`, `ROTNODE=`, ...).
fn parse_param_i32(block: &Block, key: &str) -> Result<Option<i32>, ParseError> {
    match block.params.get(key) {
        Some(text) => match parse_i32_opt(text) {
            Some(value) => Ok(Some(value)),
            None => Err(block
                .loc
                .error(format!("invalid {key}='{text}' on *{}", block.keyword))),
        },
        None => Ok(None),
    }
}

/// Layers of a `COMPOSITE` `*SHELL SECTION` / `*MEMBRANE SECTION`
/// (`../src/shellsections.f`): `thickness, (unused), material[, orientation]`
/// per data line.
fn composite_layers(block: &Block) -> Result<Vec<(f64, String, Option<String>)>, ParseError> {
    let mut layers = Vec::new();
    for line in &block.data {
        let f = fields(&line.text);
        if f.is_empty() {
            continue;
        }
        let loc = line.loc();
        let thickness = parse_f64(&f[0])
            .ok_or_else(|| loc.error(format!("invalid composite layer thickness '{}'", f[0])))?;
        let material = match f.get(2) {
            Some(name) => name.trim().to_string(),
            None => match f.get(1) {
                // The lexer drops empty fields, so `thickness,,material`
                // arrives as two fields; the material is then the second.
                Some(name) => name.trim().to_string(),
                None => {
                    return Err(loc.error("composite *SHELL SECTION line needs a material"));
                }
            },
        };
        let orientation = if f.len() >= 3 { f.get(3) } else { None }
            .map(|name| name.trim().to_string())
            .filter(|name| !name.is_empty());
        layers.push((thickness, material, orientation));
    }
    Ok(layers)
}

/// Node indices of a face of an element, in CalculiX node order
/// (`ifaceq`/`ifacet`/`ifacew*` in `../src/couplings.f`).
///
/// Only the node lists are needed here (to expand a facial `*SURFACE` into
/// its nodes for `*COUPLING`); the numbering itself is the one used by the
/// element routines.
fn face_connectivity(etype: &ElementType, face: FaceLabel, nodes: &[usize]) -> Vec<usize> {
    use ElementType::*;
    let face_number = match face {
        FaceLabel::S(n) => n as usize,
        FaceLabel::P(n) => n as usize,
        FaceLabel::ShellFace(_) => 0,
    };
    // Hexahedral / wedge / tetrahedral faces (1-based node positions inside
    // the connectivity).
    let hex: [[usize; 8]; 6] = [
        [1, 2, 3, 4, 9, 10, 11, 12],
        [5, 6, 7, 8, 13, 14, 15, 16],
        [1, 2, 6, 5, 9, 18, 13, 17],
        [2, 3, 7, 6, 10, 19, 14, 18],
        [3, 4, 8, 7, 11, 20, 15, 19],
        [4, 1, 5, 8, 12, 17, 16, 20],
    ];
    let hex_linear: [[usize; 4]; 6] = [
        [1, 2, 3, 4],
        [5, 6, 7, 8],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 4, 8, 7],
        [4, 1, 5, 8],
    ];
    let tet: [[usize; 6]; 4] = [
        [1, 3, 2, 7, 6, 5],
        [1, 2, 4, 5, 9, 8],
        [2, 3, 4, 6, 10, 9],
        [1, 4, 3, 8, 10, 7],
    ];
    let tet_linear: [[usize; 3]; 4] = [[1, 3, 2], [1, 2, 4], [2, 3, 4], [1, 4, 3]];
    let wedge1: [[usize; 4]; 5] = [
        [1, 3, 2, 0],
        [4, 5, 6, 0],
        [1, 2, 5, 4],
        [2, 3, 6, 5],
        [3, 1, 4, 6],
    ];
    let wedge2: [[usize; 8]; 5] = [
        [1, 3, 2, 9, 8, 7, 0, 0],
        [4, 5, 6, 10, 11, 12, 0, 0],
        [1, 2, 5, 4, 7, 14, 10, 13],
        [2, 3, 6, 5, 8, 15, 11, 14],
        [3, 1, 4, 6, 9, 13, 12, 15],
    ];
    let pick = |table: &[usize], count: usize| -> Vec<usize> {
        table
            .iter()
            .take(count)
            .filter(|position| **position > 0)
            .filter_map(|position| nodes.get(position - 1).copied())
            .collect()
    };
    match etype {
        C3D8 | C3D8R | C3D8I => {
            if !(1..=6).contains(&face_number) {
                return Vec::new();
            }
            pick(&hex_linear[face_number - 1], 4)
        }
        C3D20 | C3D20R => {
            if !(1..=6).contains(&face_number) {
                return Vec::new();
            }
            pick(&hex[face_number - 1], if nodes.len() >= 20 { 8 } else { 4 })
        }
        C3D4 => {
            if !(1..=4).contains(&face_number) {
                return Vec::new();
            }
            pick(&tet_linear[face_number - 1], 3)
        }
        C3D10 => {
            if !(1..=4).contains(&face_number) {
                return Vec::new();
            }
            pick(&tet[face_number - 1], 6)
        }
        C3D6 => {
            if !(1..=5).contains(&face_number) {
                return Vec::new();
            }
            let count = if face_number <= 2 { 3 } else { 4 };
            pick(&wedge1[face_number - 1], count)
        }
        C3D15 => {
            if !(1..=5).contains(&face_number) {
                return Vec::new();
            }
            let count = if face_number <= 2 { 6 } else { 8 };
            pick(&wedge2[face_number - 1], count)
        }
        _ => Vec::new(),
    }
}

/// Number of constants of a `*HYPERELASTIC` data line
/// (`iend` in `../src/hyperelastics.f`); `None` when the row layout depends
/// on `N=` in a way not modelled here.
fn hyperelastic_constants(model: &HyperelasticKind) -> Option<usize> {
    match model {
        HyperelasticKind::NeoHooke | HyperelasticKind::ReducedPolynomial => Some(2),
        HyperelasticKind::ArrudaBoyce
        | HyperelasticKind::MooneyRivlin
        | HyperelasticKind::Ogden
        | HyperelasticKind::Polynomial => Some(3),
        HyperelasticKind::VanDerWaals => Some(5),
        HyperelasticKind::Yeoh => Some(6),
        HyperelasticKind::Option2(HyperelasticBase::ReducedPolynomial) => Some(4),
        HyperelasticKind::Option2(HyperelasticBase::Ogden) => Some(6),
        HyperelasticKind::Option2(HyperelasticBase::Polynomial) => Some(7),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn loc() -> Loc {
        Loc::new(None, 1)
    }

    #[test]
    fn generate_is_inclusive_and_stepped() {
        let f = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(
            expand_generate(&f(&["1", "5", "2"]), &loc()).unwrap(),
            [1, 3, 5]
        );
        assert_eq!(expand_generate(&f(&["3", "4"]), &loc()).unwrap(), [3, 4]);
        assert_eq!(
            expand_generate(&f(&["5", "1"]), &loc()).unwrap(),
            Vec::<i32>::new()
        );
        assert!(expand_generate(&f(&["1", "5", "0"]), &loc()).is_err());
    }

    #[test]
    fn dofs_are_converted_to_zero_based() {
        assert_eq!(parse_dof("1", &loc()).unwrap(), 0);
        assert_eq!(parse_dof("6", &loc()).unwrap(), 5);
        // `8` is the Abaqus rotation number and means dof 4 (0-based 3).
        assert_eq!(parse_dof("8", &loc()).unwrap(), 3);
        assert_eq!(parse_dof("11", &loc()).unwrap(), 10);
        // dof 0 is the CalculiX alias for the temperature dof 11.
        assert_eq!(parse_dof("0", &loc()).unwrap(), 10);
        assert!(parse_dof("x", &loc()).is_err());
    }

    #[test]
    fn pressure_labels() {
        assert_eq!(pressure_label("P"), Some(FaceLabel::ShellFace(1)));
        assert_eq!(pressure_label("P3"), Some(FaceLabel::P(3)));
        assert_eq!(pressure_label("S3"), Some(FaceLabel::S(3)));
        assert_eq!(pressure_label("FOO"), None);
    }
}
