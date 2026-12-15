//! Serialisation of the [`ccx_model::Model`] into restart sections.
//!
//! Every section payload is a sequence of TAB separated records (see
//! `codec` module).  The section framing (length + CRC-32) lives in
//! [`crate::read_restart`].  The layout mirrors the fields of `ccx-model`;
//! each `encode_*` function is immediately followed by its `decode_*`
//! counterpart so the two can be compared side by side.
//!
//! Fields **not** stored, and why:
//!
//! * [`Model::node_map`] / [`Model::element_map`] — pure indices derived from
//!   [`Model::nodes`] / [`Model::elements`]; rebuilt on read.
//! * Nothing else: every other `Model` field has an explicit record below
//!   (including `*SECTION CONTROLS`, `*FIELD` and `*USER ELEMENT`, which this
//!   CalculiX tree parses but does not solve).
//!
//! Reference for the set of quantities CalculiX itself rounds through a
//! restart file: `src/restartwrite.f` / `src/restartread.f` (mesh, sets,
//! materials, sections/properties, orientations, transformations, amplitudes,
//! temperatures, loads, MPCs, ties, cyclic data), extended with the extra
//! keywords `ccx-model` keeps (contact interactions, couplings, fields, ...).

use std::collections::BTreeMap;
use std::path::Path;

use ccx_model::{
    Adjust, Amplitude, BeamShape, Boundary, BucklingOptions, Cflux, Cload, ComplexFrequencyKind,
    ComplexFrequencyOptions, ContactPair, ContactPrintRequest, ContactTotals, ContactType,
    Controls, CoupledOptions, Coupling, CouplingKind, CreepKind, CreepLaw, CyclicModeSelection,
    DamageCriterion, DamageEvolution, DamageInitiation, DataTableKind, Dflux, DiscreteKind,
    Distribution, DistributionRow, Dload, DynamicOptions, Elastic, ElasticType, Element,
    ElementType, Equation, ExpansionOrigin, ExpansionProvenance, FaceLabel, Field, Film,
    FrequencyOptions, Friction, GapConductance, GapDefinition, GapEntry, GapHeatGeneration,
    HardeningKind, HeatLabel, HeatTransferOptions, Hyperelastic, HyperelasticBase,
    HyperelasticKind, InitialSolution, InitialTensor, IntegrationPointResult, Material,
    ModalDamping, ModeDamping, Model, ModelChange, ModelChangeKind, MohrCoulomb,
    MohrCoulombHardening, MohrCoulombHardeningRow, MohrCoulombRow, MpcDefinition, MpcTerm,
    NetworkMpc, NodalResults, Orientation, OutputOptions, OutputRequest, PhysicalConstants,
    PlasticTable, PressureOverclosure, PretensionSection, Procedure, Radiate, RateDependent,
    RestartOptions, RigidBody, Section, SectionControls, SectionPrintRequest, ShellLayer,
    StaticSchedule, Step, StepResult, SubstructureOptions, Surface, SurfaceBehavior,
    SurfaceInteraction, TemperatureLoad, Tie, TimeIncrementationControls, Transform, TransformF,
    TransformKind, UserElementDef, UserMaterial, UserMaterialKind, ViscoOptions,
};

use crate::RestartError;
use crate::codec::{DecodeError, Fields, Out, Reader};

// ---------------------------------------------------------------------------
// Public entry points (crate internal)
// ---------------------------------------------------------------------------

/// Encode every model section, in a fixed (deterministic) order.
pub(crate) fn encode_model(model: &Model) -> Vec<(&'static str, String)> {
    vec![
        ("heading", encode_heading(model)),
        ("nodes", encode_nodes(model)),
        ("elements", encode_elements(model)),
        ("node_sets", encode_sets(&model.node_sets)),
        ("element_sets", encode_sets(&model.element_sets)),
        ("materials", encode_materials(&model.materials)),
        ("sections", encode_sections(&model.sections)),
        ("orientations", encode_orientations(&model.orientations)),
        ("distributions", encode_distributions(&model.distributions)),
        ("surfaces", encode_surfaces(&model.surfaces)),
        ("initial", encode_initial(model)),
        ("initial_gradient", encode_initial_gradient(model)),
        ("initial_extra", encode_initial_extra(model)),
        ("gaps", encode_gaps(&model.gaps)),
        (
            "gap_heat_generation",
            encode_gap_heat_generation(&model.gap_heat_generation),
        ),
        ("steps", encode_steps(&model.steps)),
        ("amplitudes", encode_amplitudes(&model.amplitudes)),
        ("contact", encode_contact(model)),
        ("surface_behavior", encode_surface_behavior(model)),
        ("ties", encode_ties(&model.ties)),
        ("adjust", encode_adjust(&model.adjust)),
        (
            "distributing_couplings",
            encode_distributing_couplings(&model.distributing_couplings),
        ),
        ("pretension", encode_pretension(&model.pretension_sections)),
        ("changes", encode_changes(&model.changes)),
        ("mpcs", encode_mpcs(&model.mpcs)),
        ("transform_f", encode_transform_f(&model.transform_f)),
        ("misc", encode_misc(model)),
        ("restart_read", encode_restart_read(model)),
    ]
}

/// Decode every model section.  `take` removes and returns a section payload.
///
/// `version` is the format version read from the file: v1 files do not carry
/// the wave-5 sections, which therefore stay at their `Default` value.
pub(crate) fn decode_model(
    path: &Path,
    version: u32,
    take: &mut dyn FnMut(&str) -> Result<String, RestartError>,
) -> Result<Model, RestartError> {
    let mut model = Model {
        heading: decode_heading(path, &take("heading")?)?,
        nodes: decode_nodes(path, &take("nodes")?)?,
        elements: decode_elements(path, &take("elements")?)?,
        node_sets: decode_sets(path, "node_sets", &take("node_sets")?)?,
        element_sets: decode_sets(path, "element_sets", &take("element_sets")?)?,
        materials: decode_materials(path, &take("materials")?)?,
        sections: decode_sections(path, &take("sections")?)?,
        orientations: decode_orientations(path, &take("orientations")?)?,
        surfaces: decode_surfaces(path, &take("surfaces")?)?,
        ..Model::default()
    };
    decode_initial(path, &take("initial")?, &mut model)?;
    model.steps = decode_steps(path, version, &take("steps")?)?;
    model.amplitudes = decode_amplitudes(path, &take("amplitudes")?)?;
    decode_contact(path, &take("contact")?, &mut model)?;
    decode_misc(path, &take("misc")?, &mut model)?;

    if version >= 2 {
        model.distributions = decode_distributions(path, &take("distributions")?)?;
        model.initial_temperature_gradient =
            decode_initial_gradient(path, &take("initial_gradient")?)?;
        decode_surface_behavior(path, &take("surface_behavior")?, &mut model)?;
        model.ties = decode_ties(path, &take("ties")?)?;
        model.adjust = decode_adjust(path, &take("adjust")?)?;
        model.distributing_couplings =
            decode_distributing_couplings(path, &take("distributing_couplings")?)?;
        model.pretension_sections = decode_pretension(path, &take("pretension")?)?;
        model.changes = decode_changes(path, &take("changes")?)?;
        model.mpcs = decode_mpcs(path, &take("mpcs")?)?;
        model.transform_f = decode_transform_f(path, &take("transform_f")?)?;
        model.restart_read = decode_restart_read(path, &take("restart_read")?)?;
    } else {
        // v1 had no separate `buckle` record; the parser always sets it to
        // the same value as `buckling`.
        for step in &mut model.steps {
            if step.buckle.is_none() {
                step.buckle = step.buckling;
            }
        }
    }

    if version >= 3 {
        decode_initial_extra(path, &take("initial_extra")?, &mut model)?;
        model.gaps = decode_gaps(path, &take("gaps")?)?;
        model.gap_heat_generation =
            decode_gap_heat_generation(path, &take("gap_heat_generation")?)?;
    }

    // Derived maps: `${id -> 0-based index}`.  Rebuilt here so that callers get
    // a model indistinguishable from a parsed one.
    for (index, node) in model.nodes.iter().enumerate() {
        model.node_map.insert(node.id, index);
    }
    for (index, element) in model.elements.iter().enumerate() {
        model.element_map.insert(element.id, index);
    }
    Ok(model)
}

// ---------------------------------------------------------------------------
// Section framing helper
// ---------------------------------------------------------------------------

fn parse_section<T>(
    path: &Path,
    name: &str,
    payload: &str,
    f: impl FnOnce(&mut Reader<'_>) -> Result<T, DecodeError>,
) -> Result<T, RestartError> {
    let mut reader = Reader::new(payload);
    let value = f(&mut reader).map_err(|e| e.into_restart(path, name))?;
    reader.finish().map_err(|e| e.into_restart(path, name))?;
    Ok(value)
}

// ---------------------------------------------------------------------------
// Generic table helpers
// ---------------------------------------------------------------------------

fn put_f64_list(out: &mut Out, values: &[f64]) {
    out.usize(values.len());
    for &v in values {
        out.f64(v);
    }
}

fn get_f64_list(f: &mut Fields<'_>) -> Result<Vec<f64>, DecodeError> {
    let count = f.usize()?;
    let mut values = Vec::with_capacity(count.min(4096));
    for _ in 0..count {
        values.push(f.f64()?);
    }
    Ok(values)
}

fn put_opt_f64_list(out: &mut Out, values: Option<&[f64]>) {
    match values {
        Some(values) => {
            out.bool(true);
            put_f64_list(out, values);
        }
        None => out.bool(false),
    }
}

fn get_opt_f64_list(f: &mut Fields<'_>) -> Result<Option<Vec<f64>>, DecodeError> {
    if f.bool()? {
        Ok(Some(get_f64_list(f)?))
    } else {
        Ok(None)
    }
}

fn put_pairs(out: &mut Out, pairs: &[(f64, f64)]) {
    out.usize(pairs.len());
    for &(a, b) in pairs {
        out.f64(a);
        out.f64(b);
    }
}

fn get_pairs(f: &mut Fields<'_>) -> Result<Vec<(f64, f64)>, DecodeError> {
    let count = f.usize()?;
    let mut pairs = Vec::with_capacity(count.min(4096));
    for _ in 0..count {
        pairs.push((f.f64()?, f.f64()?));
    }
    Ok(pairs)
}

fn put_rows(out: &mut Out, rows: &[Vec<f64>]) {
    out.usize(rows.len());
    for row in rows {
        put_f64_list(out, row);
    }
}

fn get_rows(f: &mut Fields<'_>) -> Result<Vec<Vec<f64>>, DecodeError> {
    let count = f.usize()?;
    let mut rows = Vec::with_capacity(count.min(4096));
    for _ in 0..count {
        rows.push(get_f64_list(f)?);
    }
    Ok(rows)
}

fn put_usizes_opt(out: &mut Out, values: Option<&[usize]>) {
    match values {
        Some(values) => {
            out.bool(true);
            out.usizes(values);
        }
        None => out.bool(false),
    }
}

fn get_usizes_opt(f: &mut Fields<'_>) -> Result<Option<Vec<usize>>, DecodeError> {
    if f.bool()? {
        Ok(Some(f.usizes()?))
    } else {
        Ok(None)
    }
}

fn put_strings(out: &mut Out, values: &[String]) {
    out.usize(values.len());
    for value in values {
        out.string(value);
    }
}

fn get_strings(f: &mut Fields<'_>) -> Result<Vec<String>, DecodeError> {
    let count = f.usize()?;
    let mut values = Vec::with_capacity(count.min(4096));
    for _ in 0..count {
        values.push(f.string()?);
    }
    Ok(values)
}

fn capped(count: usize) -> usize {
    count.min(4096)
}

// ---------------------------------------------------------------------------
// Heading / mesh
// ---------------------------------------------------------------------------

fn encode_heading(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("heading");
    out.opt_string(model.heading.as_deref());
    out.end();
    out.text
}

fn decode_heading(path: &Path, payload: &str) -> Result<Option<String>, RestartError> {
    parse_section(path, "heading", payload, |r| {
        let mut f = r.next()?;
        f.expect_tag("heading")?;
        f.opt_string()
    })
}

fn encode_nodes(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(model.nodes.len());
    out.end();
    for node in &model.nodes {
        out.tag("node");
        out.i32(node.id);
        out.f64s(&node.x);
        out.end();
    }
    out.text
}

fn decode_nodes(path: &Path, payload: &str) -> Result<Vec<ccx_model::Node>, RestartError> {
    parse_section(path, "nodes", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut nodes = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("node")?;
            nodes.push(ccx_model::Node {
                id: f.i32()?,
                x: f.f64s3()?,
            });
        }
        Ok(nodes)
    })
}

fn encode_element_type(out: &mut Out, etype: &ElementType) {
    match etype {
        ElementType::Unsupported(name) => {
            out.tag("?");
            out.string(name);
        }
        known => {
            out.tag("K");
            out.tag(known.name());
        }
    }
}

fn decode_element_type(f: &mut Fields<'_>) -> Result<ElementType, DecodeError> {
    match f.tag()? {
        "K" => {
            let name = f.tag()?;
            let etype = ElementType::parse(name);
            if let ElementType::Unsupported(_) = etype {
                return Err(DecodeError::Unsupported(format!(
                    "known element type flag for unknown type '{name}'"
                )));
            }
            Ok(etype)
        }
        "?" => Ok(ElementType::Unsupported(f.string()?)),
        other => Err(DecodeError::Unsupported(format!(
            "unknown element type tag '{other}'"
        ))),
    }
}

fn encode_elements(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(model.elements.len());
    out.end();
    for element in &model.elements {
        out.tag("element");
        out.i32(element.id);
        encode_element_type(&mut out, &element.etype);
        out.usizes(&element.nodes);
        out.opt_string(element.elset.as_deref());
        out.end();
    }
    out.text
}

fn decode_elements(path: &Path, payload: &str) -> Result<Vec<Element>, RestartError> {
    parse_section(path, "elements", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut elements = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("element")?;
            elements.push(Element {
                id: f.i32()?,
                etype: decode_element_type(&mut f)?,
                nodes: f.usizes()?,
                elset: f.opt_string()?,
            });
        }
        Ok(elements)
    })
}

fn encode_sets(sets: &BTreeMap<String, Vec<usize>>) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(sets.len());
    out.end();
    for (name, members) in sets {
        out.tag("set");
        out.string(name);
        out.usizes(members);
        out.end();
    }
    out.text
}

fn decode_sets(
    path: &Path,
    section: &str,
    payload: &str,
) -> Result<BTreeMap<String, Vec<usize>>, RestartError> {
    parse_section(path, section, payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut sets = BTreeMap::new();
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("set")?;
            let name = f.string()?;
            let members = f.usizes()?;
            sets.insert(name, members);
        }
        Ok(sets)
    })
}

// ---------------------------------------------------------------------------
// Materials
// ---------------------------------------------------------------------------

fn put_elastic_kind(out: &mut Out, kind: ElasticType) {
    out.tag(match kind {
        ElasticType::Isotropic => "isotropic",
        ElasticType::Orthotropic => "orthotropic",
        ElasticType::Anisotropic => "anisotropic",
        ElasticType::EngineeringConstants => "engineering",
    });
}

fn get_elastic_kind(f: &mut Fields<'_>) -> Result<ElasticType, DecodeError> {
    match f.tag()? {
        "isotropic" => Ok(ElasticType::Isotropic),
        "orthotropic" => Ok(ElasticType::Orthotropic),
        "anisotropic" => Ok(ElasticType::Anisotropic),
        "engineering" => Ok(ElasticType::EngineeringConstants),
        other => Err(DecodeError::Unsupported(format!(
            "unknown elastic type '{other}'"
        ))),
    }
}

fn put_table_kind(out: &mut Out, kind: DataTableKind) {
    out.tag(match kind {
        DataTableKind::Isotropic => "iso",
        DataTableKind::Orthotropic => "ortho",
        DataTableKind::Anisotropic => "aniso",
    });
}

fn get_table_kind(f: &mut Fields<'_>) -> Result<DataTableKind, DecodeError> {
    match f.tag()? {
        "iso" => Ok(DataTableKind::Isotropic),
        "ortho" => Ok(DataTableKind::Orthotropic),
        "aniso" => Ok(DataTableKind::Anisotropic),
        other => Err(DecodeError::Unsupported(format!(
            "unknown data table kind '{other}'"
        ))),
    }
}

fn put_hardening(out: &mut Out, kind: HardeningKind) {
    out.tag(match kind {
        HardeningKind::Isotropic => "isotropic",
        HardeningKind::Kinematic => "kinematic",
        HardeningKind::Combined => "combined",
        HardeningKind::User => "user",
        HardeningKind::JohnsonCook => "johnson-cook",
    });
}

fn get_hardening(f: &mut Fields<'_>) -> Result<HardeningKind, DecodeError> {
    match f.tag()? {
        "isotropic" => Ok(HardeningKind::Isotropic),
        "kinematic" => Ok(HardeningKind::Kinematic),
        "combined" => Ok(HardeningKind::Combined),
        "user" => Ok(HardeningKind::User),
        "johnson-cook" => Ok(HardeningKind::JohnsonCook),
        other => Err(DecodeError::Unsupported(format!(
            "unknown hardening kind '{other}'"
        ))),
    }
}

fn put_plastic_fields(out: &mut Out, table: &PlasticTable) {
    put_hardening(out, table.hardening);
    put_pairs(out, &table.yield_stress);
    out.usize(table.temperatures.len());
    for &t in &table.temperatures {
        out.f64(t);
    }
    out.usize(table.curves.len());
    for curve in &table.curves {
        put_pairs(out, curve);
    }
}

fn put_plastic(out: &mut Out, tag: &str, table: &PlasticTable) {
    out.tag(tag);
    put_plastic_fields(out, table);
    out.end();
}

fn get_plastic_fields(f: &mut Fields<'_>) -> Result<PlasticTable, DecodeError> {
    let hardening = get_hardening(f)?;
    let yield_stress = get_pairs(f)?;
    let temperatures = get_f64_list(f)?;
    let curve_count = f.usize()?;
    let mut curves = Vec::with_capacity(capped(curve_count));
    for _ in 0..curve_count {
        curves.push(get_pairs(f)?);
    }
    Ok(PlasticTable {
        yield_stress,
        hardening,
        temperatures,
        curves,
    })
}

fn get_plastic(f: &mut Fields<'_>) -> Result<PlasticTable, DecodeError> {
    get_plastic_fields(f)
}

fn put_hyperelastic_base(out: &mut Out, base: HyperelasticBase) {
    out.tag(match base {
        HyperelasticBase::Ogden => "ogden",
        HyperelasticBase::Polynomial => "polynomial",
        HyperelasticBase::ReducedPolynomial => "reduced-polynomial",
    });
}

fn get_hyperelastic_base(f: &mut Fields<'_>) -> Result<HyperelasticBase, DecodeError> {
    match f.tag()? {
        "ogden" => Ok(HyperelasticBase::Ogden),
        "polynomial" => Ok(HyperelasticBase::Polynomial),
        "reduced-polynomial" => Ok(HyperelasticBase::ReducedPolynomial),
        other => Err(DecodeError::Unsupported(format!(
            "unknown hyperelastic base model '{other}'"
        ))),
    }
}

fn put_hyperelastic_kind(out: &mut Out, kind: &HyperelasticKind) {
    match kind {
        HyperelasticKind::ArrudaBoyce => out.tag("arruda-boyce"),
        HyperelasticKind::MooneyRivlin => out.tag("mooney-rivlin"),
        HyperelasticKind::NeoHooke => out.tag("neo-hooke"),
        HyperelasticKind::Ogden => out.tag("ogden"),
        HyperelasticKind::Polynomial => out.tag("polynomial"),
        HyperelasticKind::ReducedPolynomial => out.tag("reduced-polynomial"),
        HyperelasticKind::VanDerWaals => out.tag("van-der-waals"),
        HyperelasticKind::Yeoh => out.tag("yeoh"),
        HyperelasticKind::Option2(base) => {
            out.tag("option2");
            put_hyperelastic_base(out, *base);
        }
        HyperelasticKind::Option3(base) => {
            out.tag("option3");
            put_hyperelastic_base(out, *base);
        }
        HyperelasticKind::Unknown(name) => {
            out.tag("unknown");
            out.string(name);
        }
    }
}

fn get_hyperelastic_kind(f: &mut Fields<'_>) -> Result<HyperelasticKind, DecodeError> {
    match f.tag()? {
        "arruda-boyce" => Ok(HyperelasticKind::ArrudaBoyce),
        "mooney-rivlin" => Ok(HyperelasticKind::MooneyRivlin),
        "neo-hooke" => Ok(HyperelasticKind::NeoHooke),
        "ogden" => Ok(HyperelasticKind::Ogden),
        "polynomial" => Ok(HyperelasticKind::Polynomial),
        "reduced-polynomial" => Ok(HyperelasticKind::ReducedPolynomial),
        "van-der-waals" => Ok(HyperelasticKind::VanDerWaals),
        "yeoh" => Ok(HyperelasticKind::Yeoh),
        "option2" => Ok(HyperelasticKind::Option2(get_hyperelastic_base(f)?)),
        "option3" => Ok(HyperelasticKind::Option3(get_hyperelastic_base(f)?)),
        "unknown" => Ok(HyperelasticKind::Unknown(f.string()?)),
        other => Err(DecodeError::Unsupported(format!(
            "unknown hyperelastic model '{other}'"
        ))),
    }
}

fn put_creep_kind(out: &mut Out, kind: &CreepKind) {
    match kind {
        CreepKind::Norton => out.tag("norton"),
        CreepKind::User => out.tag("user"),
        CreepKind::Unknown(name) => {
            out.tag("unknown");
            out.string(name);
        }
    }
}

fn get_creep_kind(f: &mut Fields<'_>) -> Result<CreepKind, DecodeError> {
    match f.tag()? {
        "norton" => Ok(CreepKind::Norton),
        "user" => Ok(CreepKind::User),
        "unknown" => Ok(CreepKind::Unknown(f.string()?)),
        other => Err(DecodeError::Unsupported(format!(
            "unknown creep law '{other}'"
        ))),
    }
}

fn put_damage_criterion(out: &mut Out, criterion: DamageCriterion) {
    out.tag(match criterion {
        DamageCriterion::RiceTracey => "rice-tracey",
        DamageCriterion::JohnsonCook => "johnson-cook",
    });
}

fn get_damage_criterion(f: &mut Fields<'_>) -> Result<DamageCriterion, DecodeError> {
    match f.tag()? {
        "rice-tracey" => Ok(DamageCriterion::RiceTracey),
        "johnson-cook" => Ok(DamageCriterion::JohnsonCook),
        other => Err(DecodeError::Unsupported(format!(
            "unknown damage criterion '{other}'"
        ))),
    }
}

fn put_user_material_kind(out: &mut Out, kind: UserMaterialKind) {
    out.tag(match kind {
        UserMaterialKind::Mechanical => "mechanical",
        UserMaterialKind::Thermal => "thermal",
    });
}

fn get_user_material_kind(f: &mut Fields<'_>) -> Result<UserMaterialKind, DecodeError> {
    match f.tag()? {
        "mechanical" => Ok(UserMaterialKind::Mechanical),
        "thermal" => Ok(UserMaterialKind::Thermal),
        other => Err(DecodeError::Unsupported(format!(
            "unknown user material kind '{other}'"
        ))),
    }
}

fn encode_material(out: &mut Out, material: &Material) {
    out.tag("material");
    out.string(&material.name);
    out.end();

    if let Some(elastic) = &material.elastic {
        out.tag("elastic");
        put_elastic_kind(out, elastic.kind);
        out.f64(elastic.young);
        out.f64(elastic.poisson);
        put_rows(out, &elastic.table);
        out.end();
    }
    if let Some(value) = material.density {
        out.tag("density");
        out.f64(value);
        out.end();
    }
    if let Some(value) = material.expansion {
        out.tag("expansion");
        out.f64(value);
        out.end();
    }
    if let Some(value) = material.expansion_zero {
        out.tag("expansion_zero");
        out.f64(value);
        out.end();
    }
    if let Some(value) = material.conductivity {
        out.tag("conductivity");
        out.f64(value);
        out.end();
    }
    if let Some(value) = material.specific_heat {
        out.tag("specific_heat");
        out.f64(value);
        out.end();
    }
    if let Some((alpha, beta)) = material.damping {
        out.tag("damping");
        out.f64(alpha);
        out.f64(beta);
        out.end();
    }
    if let Some(value) = material.damping_structural {
        out.tag("damping_structural");
        out.f64(value);
        out.end();
    }
    if let Some(kind) = material.expansion_kind {
        out.tag("expansion_kind");
        put_table_kind(out, kind);
        out.end();
    }
    if !material.expansion_table.is_empty() {
        out.tag("expansion_table");
        put_pairs(out, &material.expansion_table);
        out.end();
    }
    if !material.expansion_table_rows.is_empty() {
        out.tag("expansion_rows");
        put_rows(out, &material.expansion_table_rows);
        out.end();
    }
    if !material.conductivity_table.is_empty() {
        out.tag("conductivity_table");
        put_pairs(out, &material.conductivity_table);
        out.end();
    }
    if !material.conductivity_table_rows.is_empty() {
        out.tag("conductivity_rows");
        put_rows(out, &material.conductivity_table_rows);
        out.end();
    }
    if !material.specific_heat_table.is_empty() {
        out.tag("specific_heat_table");
        put_pairs(out, &material.specific_heat_table);
        out.end();
    }
    if let Some(table) = &material.plastic {
        put_plastic(out, "plastic", table);
    }
    if let Some(mohr) = &material.mohr_coulomb {
        out.tag("mohr_coulomb");
        out.f64(mohr.friction_angle);
        out.f64(mohr.dilation_angle);
        out.f64(mohr.cohesion);
        out.usize(mohr.table.len());
        for row in &mohr.table {
            out.f64(row.friction_angle);
            out.f64(row.dilation_angle);
            out.f64(row.temperature);
        }
        match &mohr.hardening {
            Some(hardening) => {
                out.bool(true);
                out.usize(hardening.rows.len());
                for row in &hardening.rows {
                    out.f64(row.cohesion);
                    out.f64(row.plastic_strain);
                    out.f64(row.temperature);
                }
            }
            None => out.bool(false),
        }
        out.end();
    }
    if let Some(hyper) = &material.hyperelastic {
        out.tag("hyperelastic");
        put_hyperelastic_kind(out, &hyper.model);
        put_pairs(out, &hyper.constants);
        put_rows(out, &hyper.table);
        out.usize(hyper.temperatures.len());
        for &t in &hyper.temperatures {
            out.f64(t);
        }
        out.end();
    }
    if let Some(creep) = &material.creep {
        out.tag("creep");
        put_creep_kind(out, &creep.law);
        put_f64_list(out, &creep.constants);
        put_rows(out, &creep.table);
        out.end();
    }
    if let Some(table) = &material.cyclic_hardening {
        put_plastic(out, "cyclic_hardening", table);
    }
    if let Some(user) = &material.user_material {
        out.tag("user_material");
        put_user_material_kind(out, user.kind);
        out.usize(user.constants);
        put_rows(out, &user.table);
        out.end();
    }
    if let Some(constants) = &material.johnson_cook {
        out.tag("johnson_cook");
        put_f64_list(out, constants);
        out.end();
    }
    if let Some(rate) = &material.rate_dependent {
        out.tag("rate_dependent");
        out.bool(rate.johnson_cook);
        out.f64(rate.c);
        out.f64(rate.reference_strain_rate);
        put_f64_list(out, &rate.temperatures);
        put_rows(out, &rate.table);
        out.end();
    }
    if let Some(damage) = &material.damage_initiation {
        out.tag("damage_initiation");
        put_damage_criterion(out, damage.criterion);
        out.f64(damage.limit);
        put_f64_list(out, &damage.constants);
        put_f64_list(out, &damage.temperatures);
        put_rows(out, &damage.table);
        out.end();
    }
    if let Some(evolution) = &material.damage_evolution {
        out.tag("damage_evolution");
        out.opt_string(evolution.kind.as_deref());
        out.usize(evolution.parameters.len());
        for (key, value) in &evolution.parameters {
            out.string(key);
            out.string(value);
        }
        put_rows(out, &evolution.table);
        out.end();
    }
    out.tag("endmaterial");
    out.end();
}

fn decode_material(r: &mut Reader<'_>, header: &mut Fields<'_>) -> Result<Material, DecodeError> {
    let mut material = Material {
        name: header.string()?,
        ..Default::default()
    };
    loop {
        let mut record = r.next()?;
        match record.tag()? {
            "elastic" => {
                material.elastic = Some(Elastic {
                    kind: get_elastic_kind(&mut record)?,
                    young: record.f64()?,
                    poisson: record.f64()?,
                    table: get_rows(&mut record)?,
                });
            }
            "density" => material.density = Some(record.f64()?),
            "expansion" => material.expansion = Some(record.f64()?),
            "expansion_zero" => material.expansion_zero = Some(record.f64()?),
            "mohr_coulomb" => {
                let friction_angle = record.f64()?;
                let dilation_angle = record.f64()?;
                let cohesion = record.f64()?;
                let count = record.usize()?;
                let mut table = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    table.push(MohrCoulombRow {
                        friction_angle: record.f64()?,
                        dilation_angle: record.f64()?,
                        temperature: record.f64()?,
                    });
                }
                let hardening = if record.bool()? {
                    let count = record.usize()?;
                    let mut rows = Vec::with_capacity(capped(count));
                    for _ in 0..count {
                        rows.push(MohrCoulombHardeningRow {
                            cohesion: record.f64()?,
                            plastic_strain: record.f64()?,
                            temperature: record.f64()?,
                        });
                    }
                    Some(MohrCoulombHardening { rows })
                } else {
                    None
                };
                material.mohr_coulomb = Some(MohrCoulomb {
                    friction_angle,
                    dilation_angle,
                    cohesion,
                    table,
                    hardening,
                });
            }
            "conductivity" => material.conductivity = Some(record.f64()?),
            "specific_heat" => material.specific_heat = Some(record.f64()?),
            "damping" => material.damping = Some((record.f64()?, record.f64()?)),
            "damping_structural" => material.damping_structural = Some(record.f64()?),
            "expansion_kind" => material.expansion_kind = Some(get_table_kind(&mut record)?),
            "expansion_table" => material.expansion_table = get_pairs(&mut record)?,
            "expansion_rows" => material.expansion_table_rows = get_rows(&mut record)?,
            "conductivity_table" => material.conductivity_table = get_pairs(&mut record)?,
            "conductivity_rows" => material.conductivity_table_rows = get_rows(&mut record)?,
            "specific_heat_table" => material.specific_heat_table = get_pairs(&mut record)?,
            "plastic" => {
                material.plastic = Some(get_plastic(&mut record)?);
            }
            "cyclic_hardening" => {
                material.cyclic_hardening = Some(get_plastic(&mut record)?);
            }
            "hyperelastic" => {
                material.hyperelastic = Some(Hyperelastic {
                    model: get_hyperelastic_kind(&mut record)?,
                    constants: get_pairs(&mut record)?,
                    table: get_rows(&mut record)?,
                    temperatures: get_f64_list(&mut record)?,
                });
            }
            "creep" => {
                material.creep = Some(CreepLaw {
                    law: get_creep_kind(&mut record)?,
                    constants: get_f64_list(&mut record)?,
                    table: get_rows(&mut record)?,
                });
            }
            "user_material" => {
                material.user_material = Some(UserMaterial {
                    kind: get_user_material_kind(&mut record)?,
                    constants: record.usize()?,
                    table: get_rows(&mut record)?,
                });
            }
            "johnson_cook" => material.johnson_cook = Some(get_f64_list(&mut record)?),
            "rate_dependent" => {
                material.rate_dependent = Some(RateDependent {
                    johnson_cook: record.bool()?,
                    c: record.f64()?,
                    reference_strain_rate: record.f64()?,
                    temperatures: get_f64_list(&mut record)?,
                    table: get_rows(&mut record)?,
                });
            }
            "damage_initiation" => {
                material.damage_initiation = Some(DamageInitiation {
                    criterion: get_damage_criterion(&mut record)?,
                    limit: record.f64()?,
                    constants: get_f64_list(&mut record)?,
                    temperatures: get_f64_list(&mut record)?,
                    table: get_rows(&mut record)?,
                });
            }
            "damage_evolution" => {
                let kind = record.opt_string()?;
                let count = record.usize()?;
                let mut parameters = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    parameters.push((record.string()?, record.string()?));
                }
                material.damage_evolution = Some(DamageEvolution {
                    kind,
                    parameters,
                    table: get_rows(&mut record)?,
                });
            }
            "endmaterial" => return Ok(material),
            other => {
                return Err(DecodeError::Unsupported(format!(
                    "unknown material record '{other}'"
                )));
            }
        }
    }
}

/// The material decoder is record oriented: `header` is the `material` record
/// and the remaining records are pulled from the section reader `r`.
fn encode_materials(materials: &[Material]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(materials.len());
    out.end();
    for material in materials {
        encode_material(&mut out, material);
    }
    out.text
}

fn decode_materials(path: &Path, payload: &str) -> Result<Vec<Material>, RestartError> {
    parse_section(path, "materials", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut materials = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("material")?;
            materials.push(decode_material(r, &mut f)?);
        }
        Ok(materials)
    })
}

// ---------------------------------------------------------------------------
// Sections
// ---------------------------------------------------------------------------

fn put_layers(out: &mut Out, layers: &[ShellLayer]) {
    out.usize(layers.len());
    for layer in layers {
        out.f64(layer.thickness);
        out.usize(layer.material);
        out.opt_usize(layer.orientation);
    }
}

fn get_layers(f: &mut Fields<'_>) -> Result<Vec<ShellLayer>, DecodeError> {
    let count = f.usize()?;
    let mut layers = Vec::with_capacity(capped(count));
    for _ in 0..count {
        layers.push(ShellLayer {
            thickness: f.f64()?,
            material: f.usize()?,
            orientation: f.opt_usize()?,
        });
    }
    Ok(layers)
}

fn put_beam_shape(out: &mut Out, shape: &BeamShape) {
    out.tag(shape.name());
    match shape {
        BeamShape::Rectangular { width, height } => {
            out.f64(*width);
            out.f64(*height);
        }
        BeamShape::Circular { radius } => out.f64(*radius),
        BeamShape::Pipe { outer, inner } => {
            out.f64(*outer);
            out.f64(*inner);
        }
        BeamShape::Box { width, height, t } => {
            out.f64(*width);
            out.f64(*height);
            out.f64s(t);
        }
        BeamShape::General {
            area,
            i11,
            i12,
            i22,
            j,
        } => {
            out.f64(*area);
            out.f64(*i11);
            out.f64(*i12);
            out.f64(*i22);
            out.f64(*j);
        }
    }
}

fn get_beam_shape(f: &mut Fields<'_>) -> Result<BeamShape, DecodeError> {
    match f.tag()? {
        "RECT" => Ok(BeamShape::Rectangular {
            width: f.f64()?,
            height: f.f64()?,
        }),
        "CIRC" => Ok(BeamShape::Circular { radius: f.f64()? }),
        "PIPE" => Ok(BeamShape::Pipe {
            outer: f.f64()?,
            inner: f.f64()?,
        }),
        "BOX" => Ok(BeamShape::Box {
            width: f.f64()?,
            height: f.f64()?,
            t: [f.f64()?, f.f64()?, f.f64()?, f.f64()?],
        }),
        "GENERAL" => Ok(BeamShape::General {
            area: f.f64()?,
            i11: f.f64()?,
            i12: f.f64()?,
            i22: f.f64()?,
            j: f.f64()?,
        }),
        other => Err(DecodeError::Unsupported(format!(
            "unknown beam shape '{other}'"
        ))),
    }
}

fn encode_sections(sections: &[Section]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(sections.len());
    out.end();
    for section in sections {
        match section {
            Section::Solid {
                elements,
                material,
                orientation,
                thickness,
            } => {
                out.tag("solid");
                out.usizes(elements);
                out.usize(*material);
                out.opt_usize(*orientation);
                out.opt_f64(*thickness);
            }
            Section::Shell {
                elements,
                material,
                orientation,
                thickness,
                offset,
                nodal_thickness,
                layers,
            } => {
                out.tag("shell");
                out.usizes(elements);
                out.usize(*material);
                out.opt_usize(*orientation);
                out.f64(*thickness);
                out.f64(*offset);
                out.bool(*nodal_thickness);
                put_layers(&mut out, layers);
            }
            Section::Membrane {
                elements,
                material,
                thickness,
                orientation,
                offset,
                nodal_thickness,
                layers,
            } => {
                out.tag("membrane");
                out.usizes(elements);
                out.usize(*material);
                out.f64(*thickness);
                out.opt_usize(*orientation);
                out.f64(*offset);
                out.bool(*nodal_thickness);
                put_layers(&mut out, layers);
            }
            Section::Beam {
                elements,
                material,
                orientation,
                thickness,
                shape,
                normal,
                offset,
                nodal_thickness,
                general_props,
            } => {
                out.tag("beam");
                out.usizes(elements);
                out.usize(*material);
                out.opt_usize(*orientation);
                out.f64s(thickness);
                match shape {
                    Some(shape) => {
                        out.bool(true);
                        put_beam_shape(&mut out, shape);
                    }
                    None => out.bool(false),
                }
                match normal {
                    Some(normal) => {
                        out.bool(true);
                        out.f64s(normal);
                    }
                    None => out.bool(false),
                }
                out.f64s(offset);
                out.bool(*nodal_thickness);
                put_opt_f64_list(&mut out, general_props.as_deref());
            }
            Section::Fluid {
                elements,
                material,
                kind,
                constants,
                liquid,
                manning,
            } => {
                out.tag("fluid");
                out.usizes(elements);
                out.usize(*material);
                out.opt_string(kind.as_deref());
                put_f64_list(&mut out, constants);
                out.bool(*liquid);
                out.bool(*manning);
            }
            Section::User {
                elements,
                material,
                constants,
            } => {
                out.tag("user");
                out.usizes(elements);
                out.usize(*material);
                put_f64_list(&mut out, constants);
            }
            Section::Discrete {
                elements,
                material,
                kind,
                value,
                dof,
                dof2,
            } => {
                out.tag("discrete");
                out.usizes(elements);
                out.usize(*material);
                out.tag(match kind {
                    DiscreteKind::Spring => "spring",
                    DiscreteKind::Mass => "mass",
                });
                out.f64(*value);
                out.opt_usize(*dof);
                out.opt_usize(*dof2);
            }
        }
        out.end();
    }
    out.text
}

fn decode_sections(path: &Path, payload: &str) -> Result<Vec<Section>, RestartError> {
    parse_section(path, "sections", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut sections = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            let section = match f.tag()? {
                "solid" => Section::Solid {
                    elements: f.usizes()?,
                    material: f.usize()?,
                    orientation: f.opt_usize()?,
                    thickness: f.opt_f64()?,
                },
                "shell" => Section::Shell {
                    elements: f.usizes()?,
                    material: f.usize()?,
                    orientation: f.opt_usize()?,
                    thickness: f.f64()?,
                    offset: f.f64()?,
                    nodal_thickness: f.bool()?,
                    layers: get_layers(&mut f)?,
                },
                "membrane" => Section::Membrane {
                    elements: f.usizes()?,
                    material: f.usize()?,
                    thickness: f.f64()?,
                    orientation: f.opt_usize()?,
                    offset: f.f64()?,
                    nodal_thickness: f.bool()?,
                    layers: get_layers(&mut f)?,
                },
                "beam" => {
                    let elements = f.usizes()?;
                    let material = f.usize()?;
                    let orientation = f.opt_usize()?;
                    let thickness = [f.f64()?, f.f64()?];
                    let shape = if f.bool()? {
                        Some(get_beam_shape(&mut f)?)
                    } else {
                        None
                    };
                    let normal = if f.bool()? { Some(f.f64s3()?) } else { None };
                    let offset = [f.f64()?, f.f64()?];
                    let nodal_thickness = f.bool()?;
                    let general_props = get_opt_f64_list(&mut f)?;
                    Section::Beam {
                        elements,
                        material,
                        orientation,
                        thickness,
                        shape,
                        normal,
                        offset,
                        nodal_thickness,
                        general_props,
                    }
                }
                "fluid" => Section::Fluid {
                    elements: f.usizes()?,
                    material: f.usize()?,
                    kind: f.opt_string()?,
                    constants: get_f64_list(&mut f)?,
                    liquid: f.bool()?,
                    manning: f.bool()?,
                },
                "user" => Section::User {
                    elements: f.usizes()?,
                    material: f.usize()?,
                    constants: get_f64_list(&mut f)?,
                },
                "discrete" => {
                    let elements = f.usizes()?;
                    let material = f.usize()?;
                    let kind = match f.tag()? {
                        "spring" => DiscreteKind::Spring,
                        "mass" => DiscreteKind::Mass,
                        other => {
                            return Err(DecodeError::Unsupported(format!(
                                "unknown discrete section kind '{other}'"
                            )));
                        }
                    };
                    Section::Discrete {
                        elements,
                        material,
                        kind,
                        value: f.f64()?,
                        dof: f.opt_usize()?,
                        dof2: f.opt_usize()?,
                    }
                }
                other => {
                    return Err(DecodeError::Unsupported(format!(
                        "unknown section variant '{other}'"
                    )));
                }
            };
            sections.push(section);
        }
        Ok(sections)
    })
}

// ---------------------------------------------------------------------------
// Orientations / surfaces
// ---------------------------------------------------------------------------

fn encode_orientations(orientations: &[Orientation]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(orientations.len());
    out.end();
    for orientation in orientations {
        out.tag("orientation");
        out.string(&orientation.name);
        out.f64s(&orientation.point_a);
        out.f64s(&orientation.point_b);
        out.f64(orientation.rotation_deg);
        out.opt_string(orientation.distribution.as_deref());
        out.end();
    }
    out.text
}

fn decode_orientations(path: &Path, payload: &str) -> Result<Vec<Orientation>, RestartError> {
    parse_section(path, "orientations", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut orientations = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("orientation")?;
            orientations.push(Orientation {
                name: f.string()?,
                point_a: f.f64s3()?,
                point_b: f.f64s3()?,
                rotation_deg: f.f64()?,
                distribution: f.opt_string()?,
            });
        }
        Ok(orientations)
    })
}

fn put_face_label(out: &mut Out, label: FaceLabel) {
    match label {
        FaceLabel::S(number) => {
            out.tag("S");
            out.usize(usize::from(number));
        }
        FaceLabel::P(number) => {
            out.tag("P");
            out.usize(usize::from(number));
        }
        FaceLabel::ShellFace(sign) => {
            out.tag("F");
            out.i32(i32::from(sign));
        }
    }
}

fn get_face_label(f: &mut Fields<'_>) -> Result<FaceLabel, DecodeError> {
    match f.tag()? {
        "S" => {
            let n = f.usize()?;
            u8::try_from(n)
                .map(FaceLabel::S)
                .map_err(|_| DecodeError::Format(format!("face label S{n} out of range")))
        }
        "P" => {
            let n = f.usize()?;
            u8::try_from(n)
                .map(FaceLabel::P)
                .map_err(|_| DecodeError::Format(format!("face label P{n} out of range")))
        }
        "F" => {
            let n = f.i32()?;
            i8::try_from(n)
                .map(FaceLabel::ShellFace)
                .map_err(|_| DecodeError::Format(format!("shell face sign {n} out of range")))
        }
        other => Err(DecodeError::Unsupported(format!(
            "unknown face label '{other}'"
        ))),
    }
}

fn encode_surfaces(surfaces: &BTreeMap<String, Surface>) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(surfaces.len());
    out.end();
    for (name, surface) in surfaces {
        out.tag("surface");
        out.string(name);
        out.usize(surface.faces.len());
        for (element, label) in &surface.faces {
            out.usize(*element);
            put_face_label(&mut out, *label);
        }
        out.usizes(&surface.nodes);
        out.end();
    }
    out.text
}

fn decode_surfaces(path: &Path, payload: &str) -> Result<BTreeMap<String, Surface>, RestartError> {
    parse_section(path, "surfaces", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut surfaces = BTreeMap::new();
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("surface")?;
            let name = f.string()?;
            let face_count = f.usize()?;
            let mut faces = Vec::with_capacity(capped(face_count));
            for _ in 0..face_count {
                faces.push((f.usize()?, get_face_label(&mut f)?));
            }
            let nodes = f.usizes()?;
            surfaces.insert(name.clone(), Surface { name, faces, nodes });
        }
        Ok(surfaces)
    })
}

// ---------------------------------------------------------------------------
// Distributions
// ---------------------------------------------------------------------------

fn encode_distributions(distributions: &[Distribution]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(distributions.len());
    out.end();
    for distribution in distributions {
        out.tag("distribution");
        out.string(&distribution.name);
        out.usize(distribution.rows.len());
        out.end();
        for row in &distribution.rows {
            out.tag("row");
            out.opt_string(row.elset.as_deref());
            out.f64s(&row.values);
            out.end();
        }
    }
    out.text
}

fn decode_distributions(path: &Path, payload: &str) -> Result<Vec<Distribution>, RestartError> {
    parse_section(path, "distributions", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut distributions = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("distribution")?;
            let name = f.string()?;
            let row_count = f.usize()?;
            let mut rows = Vec::with_capacity(capped(row_count));
            for _ in 0..row_count {
                let mut row = r.next()?;
                row.expect_tag("row")?;
                rows.push(DistributionRow {
                    elset: row.opt_string()?,
                    values: row.f64s6()?,
                });
            }
            distributions.push(Distribution { name, rows });
        }
        Ok(distributions)
    })
}

// ---------------------------------------------------------------------------
// Boundary / load / MPC primitives
// ---------------------------------------------------------------------------

fn put_boundary(out: &mut Out, tag: &str, boundary: &Boundary) {
    out.tag(tag);
    out.usize(boundary.node);
    out.usize(boundary.first_dof);
    out.usize(boundary.last_dof);
    out.f64(boundary.value);
    out.bool(boundary.explicit_value);
    out.end();
}

fn get_boundary(f: &mut Fields<'_>) -> Result<Boundary, DecodeError> {
    Ok(Boundary {
        node: f.usize()?,
        first_dof: f.usize()?,
        last_dof: f.usize()?,
        value: f.f64()?,
        explicit_value: f.bool()?,
    })
}

fn put_cload(out: &mut Out, tag: &str, cload: &Cload) {
    out.tag(tag);
    out.usize(cload.node);
    out.usize(cload.dof);
    out.f64(cload.value);
    out.end();
}

fn get_cload(f: &mut Fields<'_>) -> Result<Cload, DecodeError> {
    Ok(Cload {
        node: f.usize()?,
        dof: f.usize()?,
        value: f.f64()?,
    })
}

fn put_mpc_term(out: &mut Out, term: &MpcTerm) {
    out.usize(term.node);
    out.usize(term.dof);
    out.f64(term.coef);
}

fn get_mpc_term(f: &mut Fields<'_>) -> Result<MpcTerm, DecodeError> {
    Ok(MpcTerm {
        node: f.usize()?,
        dof: f.usize()?,
        coef: f.f64()?,
    })
}

fn put_equation(out: &mut Out, tag: &str, equation: &Equation) {
    out.tag(tag);
    out.usize(equation.terms.len());
    for term in &equation.terms {
        put_mpc_term(out, term);
    }
    out.end();
}

fn get_equation(f: &mut Fields<'_>) -> Result<Equation, DecodeError> {
    let count = f.usize()?;
    let mut terms = Vec::with_capacity(capped(count));
    for _ in 0..count {
        terms.push(get_mpc_term(f)?);
    }
    Ok(Equation { terms })
}

fn put_heat_label(out: &mut Out, label: &HeatLabel) {
    match label {
        HeatLabel::Face { letter, number } => {
            out.tag("face");
            out.string(&letter.to_string());
            out.usize(usize::from(*number));
        }
        HeatLabel::Body => out.tag("body"),
        HeatLabel::All => out.tag("all"),
    }
}

fn get_heat_label(f: &mut Fields<'_>) -> Result<HeatLabel, DecodeError> {
    match f.tag()? {
        "face" => {
            let letter = f.string()?;
            let mut chars = letter.chars();
            let letter = chars
                .next()
                .ok_or_else(|| DecodeError::Format("empty heat label letter".to_string()))?;
            if chars.next().is_some() {
                return Err(DecodeError::Format(format!(
                    "heat label letter '{letter}' is not a single character"
                )));
            }
            Ok(HeatLabel::Face {
                letter,
                number: u8::try_from(f.usize()?).map_err(|_| {
                    DecodeError::Format("heat label number out of range".to_string())
                })?,
            })
        }
        "body" => Ok(HeatLabel::Body),
        "all" => Ok(HeatLabel::All),
        other => Err(DecodeError::Unsupported(format!(
            "unknown heat label '{other}'"
        ))),
    }
}

fn put_dload(out: &mut Out, dload: &Dload) {
    match dload {
        Dload::Pressure { faces, magnitude } => {
            out.tag("pressure");
            out.usize(faces.len());
            for (element, label) in faces {
                out.usize(*element);
                put_face_label(out, *label);
            }
            out.f64(*magnitude);
        }
        Dload::NetworkPressure { faces, node } => {
            out.tag("network_pressure");
            out.usize(faces.len());
            for (element, label) in faces {
                out.usize(*element);
                put_face_label(out, *label);
            }
            out.usize(*node);
        }
        Dload::NonUniformPressure {
            faces,
            label,
            values,
        } => {
            out.tag("nonuniform_pressure");
            out.usize(faces.len());
            for (element, face) in faces {
                out.usize(*element);
                put_face_label(out, *face);
            }
            out.string(label);
            out.usize(values.len());
            for &value in values {
                out.f64(value);
            }
        }
        Dload::Gravity {
            elements,
            magnitude,
            direction,
        } => {
            out.tag("gravity");
            out.usizes(elements);
            out.f64(*magnitude);
            out.f64s(direction);
        }
        Dload::BodyForce {
            elements,
            direction,
            magnitude,
        } => {
            out.tag("body_force");
            out.usizes(elements);
            out.f64s(direction);
            out.f64(*magnitude);
        }
        Dload::Centrifugal {
            elements,
            omega2,
            point,
            axis,
        } => {
            out.tag("centrifugal");
            out.usizes(elements);
            out.f64(*omega2);
            out.f64s(point);
            out.f64s(axis);
        }
        Dload::Newton {
            elements,
            magnitude,
        } => {
            out.tag("newton");
            out.usizes(elements);
            out.f64(*magnitude);
        }
    }
}

fn get_dload(f: &mut Fields<'_>) -> Result<Dload, DecodeError> {
    match f.tag()? {
        "pressure" => {
            let count = f.usize()?;
            let mut faces = Vec::with_capacity(capped(count));
            for _ in 0..count {
                faces.push((f.usize()?, get_face_label(f)?));
            }
            Ok(Dload::Pressure {
                faces,
                magnitude: f.f64()?,
            })
        }
        "network_pressure" => {
            let count = f.usize()?;
            let mut faces = Vec::with_capacity(capped(count));
            for _ in 0..count {
                faces.push((f.usize()?, get_face_label(f)?));
            }
            Ok(Dload::NetworkPressure {
                faces,
                node: f.usize()?,
            })
        }
        "nonuniform_pressure" => {
            let count = f.usize()?;
            let mut faces = Vec::with_capacity(capped(count));
            for _ in 0..count {
                faces.push((f.usize()?, get_face_label(f)?));
            }
            Ok(Dload::NonUniformPressure {
                faces,
                label: f.string()?,
                values: {
                    let count = f.usize()?;
                    let mut values = Vec::with_capacity(capped(count));
                    for _ in 0..count {
                        values.push(f.f64()?);
                    }
                    values
                },
            })
        }
        "gravity" => Ok(Dload::Gravity {
            elements: f.usizes()?,
            magnitude: f.f64()?,
            direction: f.f64s3()?,
        }),
        "body_force" => Ok(Dload::BodyForce {
            elements: f.usizes()?,
            direction: f.f64s3()?,
            magnitude: f.f64()?,
        }),
        "centrifugal" => Ok(Dload::Centrifugal {
            elements: f.usizes()?,
            omega2: f.f64()?,
            point: f.f64s3()?,
            axis: f.f64s3()?,
        }),
        "newton" => Ok(Dload::Newton {
            elements: f.usizes()?,
            magnitude: f.f64()?,
        }),
        other => Err(DecodeError::Unsupported(format!(
            "unknown distributed load '{other}'"
        ))),
    }
}

// ---------------------------------------------------------------------------
// Output requests
// ---------------------------------------------------------------------------

fn put_output_request(out: &mut Out, tag: &str, request: &OutputRequest) {
    out.tag(tag);
    put_strings(out, &request.keys);
    put_usizes_opt(out, request.node_set.as_deref());
    put_usizes_opt(out, request.element_set.as_deref());
    out.opt_string(request.node_set_name.as_deref());
    out.opt_string(request.element_set_name.as_deref());
    out.usize(request.frequency);
    out.bool(request.global);
    out.opt_string(request.output.as_deref());
    out.bool(request.totals);
    out.end();
}

fn get_output_request(f: &mut Fields<'_>) -> Result<OutputRequest, DecodeError> {
    Ok(OutputRequest {
        keys: get_strings(f)?,
        node_set: get_usizes_opt(f)?,
        element_set: get_usizes_opt(f)?,
        node_set_name: f.opt_string()?,
        element_set_name: f.opt_string()?,
        frequency: f.usize()?,
        global: f.bool()?,
        output: f.opt_string()?,
        totals: f.bool()?,
    })
}

// ---------------------------------------------------------------------------
// Steps
// ---------------------------------------------------------------------------

fn put_procedure(out: &mut Out, procedure: Procedure) {
    out.tag(match procedure {
        Procedure::Static => "static",
        Procedure::Frequency => "frequency",
        Procedure::Dynamic => "dynamic",
        Procedure::Buckle => "buckle",
        Procedure::HeatTransfer => "heat",
        Procedure::CoupledTemperatureDisplacement => "coupled",
        Procedure::Other => "other",
    });
}

fn get_procedure(f: &mut Fields<'_>) -> Result<Procedure, DecodeError> {
    match f.tag()? {
        "static" => Ok(Procedure::Static),
        "frequency" => Ok(Procedure::Frequency),
        "dynamic" => Ok(Procedure::Dynamic),
        "buckle" => Ok(Procedure::Buckle),
        "heat" => Ok(Procedure::HeatTransfer),
        "coupled" => Ok(Procedure::CoupledTemperatureDisplacement),
        "other" => Ok(Procedure::Other),
        other => Err(DecodeError::Unsupported(format!(
            "unknown procedure '{other}'"
        ))),
    }
}

fn put_restart_options(out: &mut Out, tag: &str, options: &RestartOptions) {
    out.tag(tag);
    out.bool(options.read);
    out.bool(options.write);
    out.opt_usize(options.step);
    out.opt_usize(options.frequency);
    out.bool(options.overlay);
    out.end();
}

fn get_restart_options(f: &mut Fields<'_>) -> Result<RestartOptions, DecodeError> {
    Ok(RestartOptions {
        read: f.bool()?,
        write: f.bool()?,
        step: f.opt_usize()?,
        frequency: f.opt_usize()?,
        overlay: f.bool()?,
    })
}

fn put_buckling_options(out: &mut Out, tag: &str, options: &BucklingOptions) {
    out.tag(tag);
    out.usize(options.nev);
    out.f64(options.tol);
    out.usize(options.ncv);
    out.usize(options.mxiter);
    out.end();
}

fn get_buckling_options(f: &mut Fields<'_>) -> Result<BucklingOptions, DecodeError> {
    Ok(BucklingOptions {
        nev: f.usize()?,
        tol: f.f64()?,
        ncv: f.usize()?,
        mxiter: f.usize()?,
    })
}

fn put_section_print(out: &mut Out, request: &SectionPrintRequest) {
    out.tag("section_print");
    out.string(&request.name);
    out.string(&request.surface);
    put_strings(out, &request.labels);
    out.opt_usize(request.frequency);
    out.end();
}

fn get_section_print(f: &mut Fields<'_>) -> Result<SectionPrintRequest, DecodeError> {
    Ok(SectionPrintRequest {
        name: f.string()?,
        surface: f.string()?,
        labels: get_strings(f)?,
        frequency: f.opt_usize()?,
    })
}

fn put_modal_damping(out: &mut Out, damping: &ModalDamping) {
    out.tag("modal_damping");
    out.bool(damping.rayleigh);
    out.opt_f64(damping.alpha);
    out.opt_f64(damping.beta);
    out.usize(damping.modes.len());
    for mode in &damping.modes {
        out.usize(mode.lowest);
        out.usize(mode.highest);
        out.f64(mode.ratio);
    }
    out.end();
}

fn get_modal_damping(f: &mut Fields<'_>) -> Result<ModalDamping, DecodeError> {
    let rayleigh = f.bool()?;
    let alpha = f.opt_f64()?;
    let beta = f.opt_f64()?;
    let count = f.usize()?;
    let mut modes = Vec::with_capacity(capped(count));
    for _ in 0..count {
        modes.push(ModeDamping {
            lowest: f.usize()?,
            highest: f.usize()?,
            ratio: f.f64()?,
        });
    }
    Ok(ModalDamping {
        rayleigh,
        alpha,
        beta,
        modes,
    })
}

fn put_contact_totals(out: &mut Out, totals: ContactTotals) {
    out.tag(match totals {
        ContactTotals::None => "none",
        ContactTotals::Yes => "yes",
        ContactTotals::Only => "only",
    });
}

fn get_contact_totals(f: &mut Fields<'_>) -> Result<ContactTotals, DecodeError> {
    match f.tag()? {
        "none" => Ok(ContactTotals::None),
        "yes" => Ok(ContactTotals::Yes),
        "only" => Ok(ContactTotals::Only),
        other => Err(DecodeError::Unsupported(format!(
            "unknown contact totals mode '{other}'"
        ))),
    }
}

fn put_contact_print(out: &mut Out, request: &ContactPrintRequest) {
    out.tag("contact_print");
    put_strings(out, &request.keys);
    out.opt_string(request.slave_surface.as_deref());
    out.opt_string(request.master_surface.as_deref());
    out.opt_string(request.node_set_name.as_deref());
    put_usizes_opt(out, request.node_set.as_deref());
    out.usize(request.frequency);
    out.opt_usize(request.frequency_f);
    put_contact_totals(out, request.totals);
    out.opt_string(request.time_points.as_deref());
    out.end();
}

fn get_contact_print(f: &mut Fields<'_>) -> Result<ContactPrintRequest, DecodeError> {
    Ok(ContactPrintRequest {
        keys: get_strings(f)?,
        slave_surface: f.opt_string()?,
        master_surface: f.opt_string()?,
        node_set_name: f.opt_string()?,
        node_set: get_usizes_opt(f)?,
        frequency: f.usize()?,
        frequency_f: f.opt_usize()?,
        totals: get_contact_totals(f)?,
        time_points: f.opt_string()?,
    })
}

fn encode_step(out: &mut Out, step: &Step) {
    out.tag("step");
    out.opt_string(step.name.as_deref());
    put_procedure(out, step.procedure);
    out.usize(step.increments);
    out.opt_f64(step.time_increment);
    out.end();

    if let Some(schedule) = step.static_schedule {
        out.tag("static_schedule");
        out.f64(schedule.initial);
        out.f64(schedule.period);
        out.f64(schedule.min_increment);
        out.f64(schedule.max_increment);
        out.bool(schedule.direct);
        out.end();
    }
    if let Some(controls) = &step.controls {
        out.tag("controls");
        out.bool(controls.reset);
        put_strings(out, &controls.parameters);
        out.bool(controls.time_incrementation.is_some());
        if let Some(time) = &controls.time_incrementation {
            for value in time.iteration_limits {
                out.opt_usize(value);
            }
            for value in time.convergence_factors {
                out.opt_f64(value);
            }
        }
        out.usize(controls.rows.len());
        for row in &controls.rows {
            out.usize(row.len());
            for value in row {
                out.f64(*value);
            }
        }
        out.end();
    }
    if let Some(complex) = &step.complex_frequency {
        out.tag("complex_frequency");
        out.tag(match complex.kind {
            ComplexFrequencyKind::Coriolis => "coriolis",
            ComplexFrequencyKind::Flutter => "flutter",
        });
        out.usize(complex.nev);
        out.usize(complex.parameters.len());
        for (key, value) in &complex.parameters {
            out.string(key);
            out.string(value);
        }
        out.end();
    }
    if let Some(selection) = step.cyclic_mode_selection {
        out.tag("cyclic_mode_selection");
        out.usize(selection.nmin);
        out.usize(selection.nmax);
        out.end();
    }

    out.tag("flags");
    out.opt_bool(step.nlgeom);
    out.bool(step.perturbation);
    out.opt_usize(step.max_increment);
    out.bool(step.amplitude_step);
    out.end();

    if let Some(options) = step.frequency {
        out.tag("frequency");
        out.opt_usize(options.nev);
        out.f64(options.lower);
        out.f64(options.upper);
        out.end();
    }
    if let Some(options) = step.dynamic {
        out.tag("dynamic");
        out.f64(options.alpha);
        out.opt_f64(options.dt);
        out.f64(options.period);
        out.bool(options.explicit);
        out.opt_bool(options.direct);
        out.end();
    }
    if let Some(options) = step.heat_transfer {
        out.tag("heat_transfer");
        out.bool(options.steady);
        out.opt_f64(options.dt);
        out.f64(options.period);
        out.bool(options.frequency);
        out.bool(options.modal_dynamic);
        out.bool(options.storage);
        out.opt_usize(options.nev);
        out.end();
    }
    if let Some(options) = step.coupled.as_ref() {
        out.tag("coupled_options");
        out.f64(options.alpha);
        out.opt_f64(options.dt);
        out.f64(options.period);
        out.bool(options.steady);
        out.bool(options.compressible);
        out.opt_bool(options.direct);
        out.opt_f64(options.thermal_dt);
        out.f64(options.min_increment);
        out.f64(options.max_increment);
        out.opt_f64(options.max_temperature_change);
        out.bool(options.time_reset);
        out.opt_f64(options.total_time_at_start);
        out.opt_string(options.solver.as_deref());
        out.end();
    }
    if let Some(options) = step.visco.as_ref() {
        out.tag("visco");
        out.opt_f64(options.dt);
        out.f64(options.period);
        out.f64(options.min_increment);
        out.f64(options.max_increment);
        out.bool(options.direct);
        out.opt_string(options.solver.as_deref());
        out.opt_f64(options.cetol);
        out.end();
    }
    if let Some(options) = step.buckling {
        put_buckling_options(out, "buckling", &options);
    }
    if let Some(options) = step.buckle {
        put_buckling_options(out, "buckle", &options);
    }
    if step.no_analysis {
        out.tag("no_analysis");
        out.end();
    }
    for request in &step.section_print {
        put_section_print(out, request);
    }
    if let Some(damping) = &step.modal_damping {
        put_modal_damping(out, damping);
    }
    for request in &step.contact_file {
        put_output_request(out, "contact_file", request);
    }
    for request in &step.contact_print {
        put_contact_print(out, request);
    }
    if let Some(options) = step.output_options {
        out.tag("output_options");
        out.opt_usize(options.frequency);
        out.opt_usize(options.frequency_f);
        out.end();
    }
    if let Some(options) = step.restart {
        put_restart_options(out, "restart", &options);
    }
    if let Some(options) = &step.substructure {
        out.tag("substructure");
        out.opt_string(options.solver.as_deref());
        out.end();
    }

    for boundary in &step.boundary {
        put_boundary(out, "bnd", boundary);
    }
    for cload in &step.cload {
        put_cload(out, "cload", cload);
    }
    for dload in &step.dload {
        out.tag("dload");
        put_dload(out, dload);
        out.end();
    }
    for equation in &step.equations {
        put_equation(out, "equation", equation);
    }
    for ((node, dof), name) in &step.boundary_amplitude {
        out.tag("boundary_amplitude");
        out.usize(*node);
        out.usize(*dof);
        out.string(name);
        out.end();
    }
    for ((node, dof), name) in &step.cload_amplitude {
        out.tag("cload_amplitude");
        out.usize(*node);
        out.usize(*dof);
        out.string(name);
        out.end();
    }
    for temperature in &step.temperature {
        out.tag("temperature");
        out.opt_string(temperature.amplitude.as_deref());
        out.usize(temperature.values.len());
        for &(node, value) in &temperature.values {
            out.usize(node);
            out.f64(value);
        }
        out.end();
    }
    for dflux in &step.dflux {
        out.tag("dflux");
        out.usizes(&dflux.elements);
        put_heat_label(out, &dflux.label);
        out.f64(dflux.magnitude);
        out.opt_string(dflux.amplitude.as_deref());
        out.end();
    }
    for cflux in &step.cflux {
        out.tag("cflux");
        out.usize(cflux.node);
        out.usize(cflux.dof);
        out.f64(cflux.magnitude);
        out.end();
    }
    for film in &step.film {
        out.tag("film");
        out.usizes(&film.elements);
        put_heat_label(out, &film.label);
        out.f64(film.sink_temperature);
        out.f64(film.coefficient);
        out.opt_usize(film.sink_node);
        out.opt_string(film.amplitude.as_deref());
        out.end();
    }
    for radiate in &step.radiate {
        out.tag("radiate");
        out.usizes(&radiate.elements);
        put_heat_label(out, &radiate.label);
        out.f64(radiate.sink_temperature);
        out.f64(radiate.emissivity);
        out.opt_usize(radiate.sink_node);
        out.opt_usize(radiate.cavity);
        out.opt_string(radiate.amplitude.as_deref());
        out.end();
    }

    let output = &step.output;
    for request in &output.node_print {
        put_output_request(out, "node_print", request);
    }
    for request in &output.el_print {
        put_output_request(out, "el_print", request);
    }
    for request in &output.node_file {
        put_output_request(out, "node_file", request);
    }
    for request in &output.el_file {
        put_output_request(out, "el_file", request);
    }

    out.tag("dload_amplitude");
    out.usize(step.dload_amplitude.len());
    for amplitude in &step.dload_amplitude {
        out.opt_string(amplitude.as_deref());
    }
    out.end();

    out.tag("endstep");
    out.end();
}

fn get_step(r: &mut Reader<'_>, version: u32, first: &mut Fields<'_>) -> Result<Step, DecodeError> {
    first.expect_tag("step")?;
    let mut step = Step {
        name: first.opt_string()?,
        procedure: get_procedure(first)?,
        increments: first.usize()?,
        time_increment: first.opt_f64()?,
        ..Default::default()
    };
    let mut dload_amplitude: Option<Vec<Option<String>>> = None;
    loop {
        let mut f = r.next()?;
        match f.tag()? {
            "flags" => {
                step.nlgeom = f.opt_bool()?;
                step.perturbation = f.bool()?;
                step.max_increment = f.opt_usize()?;
                step.amplitude_step = f.bool()?;
            }
            "frequency" => {
                step.frequency = Some(FrequencyOptions {
                    nev: f.opt_usize()?,
                    lower: f.f64()?,
                    upper: f.f64()?,
                });
            }
            "dynamic" => {
                step.dynamic = Some(DynamicOptions {
                    alpha: f.f64()?,
                    dt: f.opt_f64()?,
                    period: f.f64()?,
                    explicit: f.bool()?,
                    direct: f.opt_bool()?,
                });
            }
            "heat_transfer" => {
                step.heat_transfer = Some(HeatTransferOptions {
                    steady: f.bool()?,
                    dt: f.opt_f64()?,
                    period: f.f64()?,
                    frequency: f.bool()?,
                    modal_dynamic: f.bool()?,
                    storage: f.bool()?,
                    nev: f.opt_usize()?,
                });
            }
            "coupled_options" => {
                let mut options = CoupledOptions {
                    alpha: f.f64()?,
                    dt: f.opt_f64()?,
                    period: f.f64()?,
                    steady: f.bool()?,
                    ..CoupledOptions::default()
                };
                if version >= 3 {
                    options.compressible = f.bool()?;
                    options.direct = f.opt_bool()?;
                    options.thermal_dt = f.opt_f64()?;
                    options.min_increment = f.f64()?;
                    options.max_increment = f.f64()?;
                    options.max_temperature_change = f.opt_f64()?;
                    options.time_reset = f.bool()?;
                    options.total_time_at_start = f.opt_f64()?;
                    options.solver = f.opt_string()?;
                }
                step.coupled = Some(options);
            }
            "visco" => {
                step.visco = Some(ViscoOptions {
                    dt: f.opt_f64()?,
                    period: f.f64()?,
                    min_increment: f.f64()?,
                    max_increment: f.f64()?,
                    direct: f.bool()?,
                    solver: f.opt_string()?,
                    cetol: f.opt_f64()?,
                });
            }
            "static_schedule" => {
                step.static_schedule = Some(StaticSchedule {
                    initial: f.f64()?,
                    period: f.f64()?,
                    min_increment: f.f64()?,
                    max_increment: f.f64()?,
                    direct: f.bool()?,
                });
            }
            "controls" => {
                let mut controls = Controls {
                    reset: f.bool()?,
                    parameters: get_strings(&mut f)?,
                    ..Controls::default()
                };
                if f.bool()? {
                    let mut time = TimeIncrementationControls::default();
                    for slot in &mut time.iteration_limits {
                        *slot = f.opt_usize()?;
                    }
                    for slot in &mut time.convergence_factors {
                        *slot = f.opt_f64()?;
                    }
                    controls.time_incrementation = Some(time);
                }
                let row_count = f.usize()?;
                let mut rows = Vec::with_capacity(capped(row_count));
                for _ in 0..row_count {
                    let count = f.usize()?;
                    let mut row = Vec::with_capacity(capped(count));
                    for _ in 0..count {
                        row.push(f.f64()?);
                    }
                    rows.push(row);
                }
                controls.rows = rows;
                step.controls = Some(controls);
            }
            "complex_frequency" => {
                let kind = match f.tag()? {
                    "coriolis" => ComplexFrequencyKind::Coriolis,
                    "flutter" => ComplexFrequencyKind::Flutter,
                    other => {
                        return Err(DecodeError::Unsupported(format!(
                            "unknown complex-frequency kind '{other}'"
                        )));
                    }
                };
                let nev = f.usize()?;
                let count = f.usize()?;
                let mut parameters = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    parameters.push((f.string()?, f.string()?));
                }
                step.complex_frequency = Some(ComplexFrequencyOptions {
                    kind,
                    nev,
                    parameters,
                });
            }
            "cyclic_mode_selection" => {
                step.cyclic_mode_selection = Some(CyclicModeSelection {
                    nmin: f.usize()?,
                    nmax: f.usize()?,
                });
            }
            "buckling" => {
                step.buckling = Some(get_buckling_options(&mut f)?);
            }
            "buckle" => {
                step.buckle = Some(get_buckling_options(&mut f)?);
            }
            "no_analysis" => step.no_analysis = true,
            "section_print" => step.section_print.push(get_section_print(&mut f)?),
            "modal_damping" => step.modal_damping = Some(get_modal_damping(&mut f)?),
            "contact_file" => step.contact_file.push(get_output_request(&mut f)?),
            "contact_print" => step.contact_print.push(get_contact_print(&mut f)?),
            "output_options" => {
                step.output_options = Some(OutputOptions {
                    frequency: f.opt_usize()?,
                    frequency_f: f.opt_usize()?,
                });
            }
            "restart" => step.restart = Some(get_restart_options(&mut f)?),
            "substructure" => {
                step.substructure = Some(SubstructureOptions {
                    solver: f.opt_string()?,
                });
            }
            "bnd" => step.boundary.push(get_boundary(&mut f)?),
            "cload" => step.cload.push(get_cload(&mut f)?),
            "dload" => step.dload.push(get_dload(&mut f)?),
            "equation" => step.equations.push(get_equation(&mut f)?),
            "boundary_amplitude" => {
                let node = f.usize()?;
                let dof = f.usize()?;
                let name = f.string()?;
                step.boundary_amplitude.insert((node, dof), name);
            }
            "cload_amplitude" => {
                let node = f.usize()?;
                let dof = f.usize()?;
                let name = f.string()?;
                step.cload_amplitude.insert((node, dof), name);
            }
            "temperature" => {
                let amplitude = f.opt_string()?;
                let count = f.usize()?;
                let mut values = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    let node = f.usize()?;
                    values.push((node, f.f64()?));
                }
                step.temperature.push(TemperatureLoad { values, amplitude });
            }
            "dflux" => {
                step.dflux.push(Dflux {
                    elements: f.usizes()?,
                    label: get_heat_label(&mut f)?,
                    magnitude: f.f64()?,
                    amplitude: f.opt_string()?,
                });
            }
            "cflux" => {
                step.cflux.push(Cflux {
                    node: f.usize()?,
                    dof: f.usize()?,
                    magnitude: f.f64()?,
                });
            }
            "film" => {
                step.film.push(Film {
                    elements: f.usizes()?,
                    label: get_heat_label(&mut f)?,
                    sink_temperature: f.f64()?,
                    coefficient: f.f64()?,
                    sink_node: f.opt_usize()?,
                    amplitude: f.opt_string()?,
                });
            }
            "radiate" => {
                step.radiate.push(Radiate {
                    elements: f.usizes()?,
                    label: get_heat_label(&mut f)?,
                    sink_temperature: f.f64()?,
                    emissivity: f.f64()?,
                    sink_node: f.opt_usize()?,
                    cavity: f.opt_usize()?,
                    amplitude: f.opt_string()?,
                });
            }
            "node_print" => step.output.node_print.push(get_output_request(&mut f)?),
            "el_print" => step.output.el_print.push(get_output_request(&mut f)?),
            "node_file" => step.output.node_file.push(get_output_request(&mut f)?),
            "el_file" => step.output.el_file.push(get_output_request(&mut f)?),
            "dload_amplitude" => {
                let count = f.usize()?;
                let mut amplitudes = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    amplitudes.push(f.opt_string()?);
                }
                dload_amplitude = Some(amplitudes);
            }
            "endstep" => {
                if let Some(amplitudes) = dload_amplitude {
                    step.dload_amplitude = amplitudes;
                } else {
                    step.dload_amplitude = vec![None; step.dload.len()];
                }
                return Ok(step);
            }
            other => {
                return Err(DecodeError::Unsupported(format!(
                    "unknown step record '{other}'"
                )));
            }
        }
    }
}

fn encode_steps(steps: &[Step]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(steps.len());
    out.end();
    for step in steps {
        encode_step(&mut out, step);
    }
    out.text
}

fn decode_steps(path: &Path, version: u32, payload: &str) -> Result<Vec<Step>, RestartError> {
    parse_section(path, "steps", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut steps = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut first = r.next()?;
            steps.push(get_step(r, version, &mut first)?);
        }
        Ok(steps)
    })
}

// ---------------------------------------------------------------------------
// Amplitudes
// ---------------------------------------------------------------------------

fn encode_amplitudes(amplitudes: &[Amplitude]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(amplitudes.len());
    out.end();
    for amplitude in amplitudes {
        out.tag("amplitude");
        out.string(&amplitude.name);
        out.bool(amplitude.total_time);
        out.bool(amplitude.user);
        out.f64s(&amplitude.shift);
        put_pairs(&mut out, &amplitude.points);
        out.end();
    }
    out.text
}

fn decode_amplitudes(path: &Path, payload: &str) -> Result<Vec<Amplitude>, RestartError> {
    parse_section(path, "amplitudes", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut amplitudes = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("amplitude")?;
            amplitudes.push(Amplitude {
                name: f.string()?,
                total_time: f.bool()?,
                user: f.bool()?,
                shift: [f.f64()?, f.f64()?],
                points: get_pairs(&mut f)?,
            });
        }
        Ok(amplitudes)
    })
}

// ---------------------------------------------------------------------------
// Contact pairs / surface interactions
// ---------------------------------------------------------------------------

fn put_contact_type(out: &mut Out, kind: ContactType) {
    out.tag(match kind {
        ContactType::NodeToSurface => "node-to-surface",
        ContactType::SurfaceToSurface => "surface-to-surface",
        ContactType::Mortar => "mortar",
        ContactType::Massless => "massless",
    });
}

fn get_contact_type(f: &mut Fields<'_>) -> Result<ContactType, DecodeError> {
    match f.tag()? {
        "node-to-surface" => Ok(ContactType::NodeToSurface),
        "surface-to-surface" => Ok(ContactType::SurfaceToSurface),
        "mortar" => Ok(ContactType::Mortar),
        "massless" => Ok(ContactType::Massless),
        other => Err(DecodeError::Unsupported(format!(
            "unknown contact type '{other}'"
        ))),
    }
}

fn encode_contact(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(model.contact_pairs.len());
    out.end();
    for pair in &model.contact_pairs {
        out.tag("pair");
        out.string(&pair.slave_surface);
        out.string(&pair.master_surface);
        out.string(&pair.interaction);
        put_contact_type(&mut out, pair.kind);
        out.bool(pair.small_sliding);
        out.opt_f64(pair.adjust);
        out.opt_string(pair.adjust_set.as_deref());
        out.bool(pair.linear);
        out.end();
    }
    out.tag("count");
    out.usize(model.interactions.len());
    out.end();
    for interaction in &model.interactions {
        out.tag("interaction");
        out.string(&interaction.name);
        match &interaction.friction {
            Some(friction) => {
                out.bool(true);
                out.f64(friction.coefficient);
                out.opt_f64(friction.stick_slope);
            }
            None => out.bool(false),
        }
        match &interaction.gap_conductance {
            Some(gap) => {
                out.bool(true);
                out.bool(gap.user);
                out.usize(gap.table.len());
                for &(conductance, pressure, temperature) in &gap.table {
                    out.f64(conductance);
                    out.f64(pressure);
                    out.f64(temperature);
                }
            }
            None => out.bool(false),
        }
        out.end();
    }
    out.text
}

fn decode_contact(path: &Path, payload: &str, model: &mut Model) -> Result<(), RestartError> {
    parse_section(path, "contact", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let pair_count = header.usize()?;
        let mut pairs = Vec::with_capacity(capped(pair_count));
        for _ in 0..pair_count {
            let mut f = r.next()?;
            f.expect_tag("pair")?;
            pairs.push(ContactPair {
                slave_surface: f.string()?,
                master_surface: f.string()?,
                interaction: f.string()?,
                kind: get_contact_type(&mut f)?,
                small_sliding: f.bool()?,
                adjust: f.opt_f64()?,
                adjust_set: f.opt_string()?,
                linear: f.bool()?,
            });
        }
        model.contact_pairs = pairs;

        let mut header = r.next()?;
        header.expect_tag("count")?;
        let interaction_count = header.usize()?;
        let mut interactions = Vec::with_capacity(capped(interaction_count));
        for _ in 0..interaction_count {
            let mut f = r.next()?;
            f.expect_tag("interaction")?;
            let name = f.string()?;
            let friction = if f.bool()? {
                Some(Friction {
                    coefficient: f.f64()?,
                    stick_slope: f.opt_f64()?,
                })
            } else {
                None
            };
            let gap_conductance = if f.bool()? {
                let user = f.bool()?;
                let count = f.usize()?;
                let mut table = Vec::with_capacity(capped(count));
                for _ in 0..count {
                    table.push((f.f64()?, f.f64()?, f.f64()?));
                }
                Some(GapConductance { table, user })
            } else {
                None
            };
            interactions.push(SurfaceInteraction {
                name,
                friction,
                gap_conductance,
                surface_behavior: None,
                // The restart interaction codec predates `*CONTACT DAMPING`;
                // keep the additive field at its default here.
                contact_damping: None,
            });
        }
        model.interactions = interactions;
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// Surface behavior (`*SURFACE BEHAVIOR`)
// ---------------------------------------------------------------------------

fn put_pressure_overclosure(out: &mut Out, kind: PressureOverclosure) {
    out.tag(match kind {
        PressureOverclosure::Linear => "linear",
        PressureOverclosure::Exponential => "exponential",
        PressureOverclosure::Tied => "tied",
        PressureOverclosure::Tabular => "tabular",
        PressureOverclosure::Hard => "hard",
    });
}

fn get_pressure_overclosure(f: &mut Fields<'_>) -> Result<PressureOverclosure, DecodeError> {
    match f.tag()? {
        "linear" => Ok(PressureOverclosure::Linear),
        "exponential" => Ok(PressureOverclosure::Exponential),
        "tied" => Ok(PressureOverclosure::Tied),
        "tabular" => Ok(PressureOverclosure::Tabular),
        "hard" => Ok(PressureOverclosure::Hard),
        other => Err(DecodeError::Unsupported(format!(
            "unknown pressure-overclosure law '{other}'"
        ))),
    }
}

fn put_surface_behavior(out: &mut Out, behavior: &SurfaceBehavior) {
    put_pressure_overclosure(out, behavior.pressure_overclosure);
    out.opt_f64(behavior.k);
    out.opt_f64(behavior.p0);
    out.opt_f64(behavior.c0);
    out.opt_f64(behavior.tension);
    out.opt_f64(behavior.c0coef);
    put_rows(out, &behavior.table);
}

fn get_surface_behavior(f: &mut Fields<'_>) -> Result<SurfaceBehavior, DecodeError> {
    Ok(SurfaceBehavior {
        pressure_overclosure: get_pressure_overclosure(f)?,
        k: f.opt_f64()?,
        p0: f.opt_f64()?,
        c0: f.opt_f64()?,
        tension: f.opt_f64()?,
        c0coef: f.opt_f64()?,
        table: get_rows(f)?,
    })
}

fn encode_surface_behavior(model: &Model) -> String {
    let mut out = Out::new();
    let count = model
        .interactions
        .iter()
        .filter(|interaction| interaction.surface_behavior.is_some())
        .count();
    out.tag("count");
    out.usize(count);
    out.end();
    for interaction in &model.interactions {
        if let Some(behavior) = &interaction.surface_behavior {
            out.tag("behavior");
            out.string(&interaction.name);
            put_surface_behavior(&mut out, behavior);
            out.end();
        }
    }
    out.text
}

fn decode_surface_behavior(
    path: &Path,
    payload: &str,
    model: &mut Model,
) -> Result<(), RestartError> {
    parse_section(path, "surface_behavior", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut behaviors = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("behavior")?;
            let name = f.string()?;
            behaviors.push((name, get_surface_behavior(&mut f)?));
        }
        for (name, behavior) in behaviors {
            if let Some(interaction) = model
                .interactions
                .iter_mut()
                .find(|interaction| interaction.name == name)
            {
                interaction.surface_behavior = Some(behavior);
            } else {
                return Err(DecodeError::Unsupported(format!(
                    "surface behaviour refers to unknown interaction '{name}'"
                )));
            }
        }
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// Initial conditions
// ---------------------------------------------------------------------------

fn put_initial_tensor(out: &mut Out, tag: &str, tensor: &InitialTensor) {
    out.tag(tag);
    out.usize(tensor.element);
    out.usize(tensor.integration_point);
    out.f64s(&tensor.values);
    out.end();
}

fn get_initial_tensor(f: &mut Fields<'_>) -> Result<InitialTensor, DecodeError> {
    Ok(InitialTensor {
        element: f.usize()?,
        integration_point: f.usize()?,
        values: f.f64s6()?,
    })
}

fn encode_initial(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("boundary");
    out.usize(model.initial_boundary.len());
    for boundary in &model.initial_boundary {
        out.usize(boundary.node);
        out.usize(boundary.first_dof);
        out.usize(boundary.last_dof);
        out.f64(boundary.value);
        out.bool(boundary.explicit_value);
    }
    out.end();

    out.tag("boundary_amplitude");
    out.usize(model.initial_boundary_amplitude.len());
    for ((node, dof), name) in &model.initial_boundary_amplitude {
        out.usize(*node);
        out.usize(*dof);
        out.string(name);
    }
    out.end();

    out.tag("equations");
    out.usize(model.initial_equations.len());
    for equation in &model.initial_equations {
        out.usize(equation.terms.len());
        for term in &equation.terms {
            put_mpc_term(&mut out, term);
        }
    }
    out.end();

    out.tag("temperature");
    out.usize(model.initial_temperature.len());
    for &(node, value) in &model.initial_temperature {
        out.usize(node);
        out.f64(value);
    }
    out.end();

    out.tag("velocity");
    out.usize(model.initial_velocity.len());
    for &(node, dof, value) in &model.initial_velocity {
        out.usize(node);
        out.usize(dof);
        out.f64(value);
    }
    out.end();

    out.tag("stress");
    out.usize(model.initial_stress.len());
    out.end();
    for tensor in &model.initial_stress {
        put_initial_tensor(&mut out, "tensor", tensor);
    }

    out.tag("plastic_strain");
    out.usize(model.initial_plastic_strain.len());
    out.end();
    for tensor in &model.initial_plastic_strain {
        put_initial_tensor(&mut out, "tensor", tensor);
    }
    out.text
}

fn decode_initial(path: &Path, payload: &str, model: &mut Model) -> Result<(), RestartError> {
    parse_section(path, "initial", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("boundary")?;
        let count = header.usize()?;
        let mut boundary = Vec::with_capacity(capped(count));
        for _ in 0..count {
            boundary.push(Boundary {
                node: header.usize()?,
                first_dof: header.usize()?,
                last_dof: header.usize()?,
                value: header.f64()?,
                explicit_value: header.bool()?,
            });
        }
        model.initial_boundary = boundary;

        let mut header = r.next()?;
        header.expect_tag("boundary_amplitude")?;
        let count = header.usize()?;
        let mut amplitudes = BTreeMap::new();
        for _ in 0..count {
            let node = header.usize()?;
            let dof = header.usize()?;
            amplitudes.insert((node, dof), header.string()?);
        }
        model.initial_boundary_amplitude = amplitudes;

        let mut header = r.next()?;
        header.expect_tag("equations")?;
        let count = header.usize()?;
        let mut equations = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let count = header.usize()?;
            let mut terms = Vec::with_capacity(capped(count));
            for _ in 0..count {
                terms.push(get_mpc_term(&mut header)?);
            }
            equations.push(Equation { terms });
        }
        model.initial_equations = equations;

        let mut header = r.next()?;
        header.expect_tag("temperature")?;
        let count = header.usize()?;
        let mut temperatures = Vec::with_capacity(capped(count));
        for _ in 0..count {
            temperatures.push((header.usize()?, header.f64()?));
        }
        model.initial_temperature = temperatures;

        let mut header = r.next()?;
        header.expect_tag("velocity")?;
        let count = header.usize()?;
        let mut velocities = Vec::with_capacity(capped(count));
        for _ in 0..count {
            velocities.push((header.usize()?, header.usize()?, header.f64()?));
        }
        model.initial_velocity = velocities;

        let mut header = r.next()?;
        header.expect_tag("stress")?;
        let count = header.usize()?;
        let mut stress = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("tensor")?;
            stress.push(get_initial_tensor(&mut f)?);
        }
        model.initial_stress = stress;

        let mut header = r.next()?;
        header.expect_tag("plastic_strain")?;
        let count = header.usize()?;
        let mut plastic = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("tensor")?;
            plastic.push(get_initial_tensor(&mut f)?);
        }
        model.initial_plastic_strain = plastic;
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// Initial temperature gradients
// ---------------------------------------------------------------------------

fn encode_initial_gradient(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(model.initial_temperature_gradient.len());
    out.end();
    for &(node, [g1, g2]) in &model.initial_temperature_gradient {
        out.tag("gradient");
        out.usize(node);
        out.f64(g1);
        out.f64(g2);
        out.end();
    }
    out.text
}

fn decode_initial_gradient(
    path: &Path,
    payload: &str,
) -> Result<Vec<(usize, [f64; 2])>, RestartError> {
    parse_section(path, "initial_gradient", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut gradients = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("gradient")?;
            gradients.push((f.usize()?, [f.f64()?, f.f64()?]));
        }
        Ok(gradients)
    })
}

// ---------------------------------------------------------------------------
// Extended initial conditions (format v3)
// ---------------------------------------------------------------------------

fn encode_initial_extra(model: &Model) -> String {
    let mut out = Out::new();

    out.tag("displacement");
    out.usize(model.initial_displacement.len());
    for &(node, dof, value) in &model.initial_displacement {
        out.usize(node);
        out.usize(dof);
        out.f64(value);
    }
    out.end();

    for (tag, values) in [
        ("pressure", &model.initial_pressure),
        ("total_pressure", &model.initial_total_pressure),
        ("mass_flow", &model.initial_mass_flow),
    ] {
        out.tag(tag);
        out.usize(values.len());
        for &(node, value) in values {
            out.usize(node);
            out.f64(value);
        }
        out.end();
    }

    out.tag("turbulence");
    out.usize(model.initial_turbulence.len());
    for (node, values) in &model.initial_turbulence {
        out.usize(*node);
        put_f64_list(&mut out, values);
    }
    out.end();

    out.tag("solution");
    match &model.initial_solution {
        Some(solution) => {
            out.bool(true);
            out.bool(solution.user);
        }
        None => out.bool(false),
    }
    out.end();

    out.tag("stress_user");
    out.bool(model.initial_stress_user);
    out.end();
    out.text
}

fn decode_initial_extra(path: &Path, payload: &str, model: &mut Model) -> Result<(), RestartError> {
    parse_section(path, "initial_extra", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("displacement")?;
        let count = header.usize()?;
        let mut displacement = Vec::with_capacity(capped(count));
        for _ in 0..count {
            displacement.push((header.usize()?, header.usize()?, header.f64()?));
        }
        model.initial_displacement = displacement;

        for (tag, target) in [
            ("pressure", &mut model.initial_pressure),
            ("total_pressure", &mut model.initial_total_pressure),
            ("mass_flow", &mut model.initial_mass_flow),
        ] {
            let mut header = r.next()?;
            header.expect_tag(tag)?;
            let count = header.usize()?;
            let mut values = Vec::with_capacity(capped(count));
            for _ in 0..count {
                values.push((header.usize()?, header.f64()?));
            }
            *target = values;
        }

        let mut header = r.next()?;
        header.expect_tag("turbulence")?;
        let count = header.usize()?;
        let mut turbulence = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let node = header.usize()?;
            turbulence.push((node, get_f64_list(&mut header)?));
        }
        model.initial_turbulence = turbulence;

        let mut header = r.next()?;
        header.expect_tag("solution")?;
        model.initial_solution = if header.bool()? {
            Some(InitialSolution {
                user: header.bool()?,
            })
        } else {
            None
        };

        let mut header = r.next()?;
        header.expect_tag("stress_user")?;
        model.initial_stress_user = header.bool()?;
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// Gaps (format v3)
// ---------------------------------------------------------------------------

fn put_gap_entry(out: &mut Out, entry: &GapEntry) {
    out.f64(entry.clearance);
    out.f64s(&entry.normal);
    out.f64(entry.spring_constant);
    out.f64(entry.infinite_clearance_force);
    put_f64_list(out, &entry.raw);
}

fn get_gap_entry(f: &mut Fields<'_>) -> Result<GapEntry, DecodeError> {
    Ok(GapEntry {
        clearance: f.f64()?,
        normal: f.f64s3()?,
        spring_constant: f.f64()?,
        infinite_clearance_force: f.f64()?,
        raw: get_f64_list(f)?,
    })
}

fn encode_gaps(gaps: &[GapDefinition]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(gaps.len());
    out.end();
    for gap in gaps {
        out.tag("gap");
        out.string(&gap.elset);
        out.usizes(&gap.elements);
        out.usize(gap.entries.len());
        for entry in &gap.entries {
            put_gap_entry(&mut out, entry);
        }
        out.end();
    }
    out.text
}

fn decode_gaps(path: &Path, payload: &str) -> Result<Vec<GapDefinition>, RestartError> {
    parse_section(path, "gaps", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut gaps = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("gap")?;
            let elset = f.string()?;
            let elements = f.usizes()?;
            let entry_count = f.usize()?;
            let mut entries = Vec::with_capacity(capped(entry_count));
            for _ in 0..entry_count {
                entries.push(get_gap_entry(&mut f)?);
            }
            gaps.push(GapDefinition {
                elset,
                elements,
                entries,
            });
        }
        Ok(gaps)
    })
}

fn encode_gap_heat_generation(items: &[GapHeatGeneration]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(items.len());
    out.end();
    for item in items {
        out.tag("heat");
        out.string(&item.interaction);
        out.bool(item.user);
        out.f64(item.conversion_factor);
        out.f64(item.weighting_factor);
        out.f64(item.differential_velocity);
        out.end();
    }
    out.text
}

fn decode_gap_heat_generation(
    path: &Path,
    payload: &str,
) -> Result<Vec<GapHeatGeneration>, RestartError> {
    parse_section(path, "gap_heat_generation", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut items = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("heat")?;
            items.push(GapHeatGeneration {
                interaction: f.string()?,
                user: f.bool()?,
                conversion_factor: f.f64()?,
                weighting_factor: f.f64()?,
                differential_velocity: f.f64()?,
            });
        }
        Ok(items)
    })
}

// ---------------------------------------------------------------------------
// Miscellaneous model data
// ---------------------------------------------------------------------------

fn put_transform_kind(out: &mut Out, kind: TransformKind) {
    out.tag(match kind {
        TransformKind::Rectangular => "rectangular",
        TransformKind::Cylindrical => "cylindrical",
    });
}

fn get_transform_kind(f: &mut Fields<'_>) -> Result<TransformKind, DecodeError> {
    match f.tag()? {
        "rectangular" => Ok(TransformKind::Rectangular),
        "cylindrical" => Ok(TransformKind::Cylindrical),
        other => Err(DecodeError::Unsupported(format!(
            "unknown transform kind '{other}'"
        ))),
    }
}

fn put_coupling_kind(out: &mut Out, kind: CouplingKind) {
    out.tag(match kind {
        CouplingKind::Kinematic => "kinematic",
        CouplingKind::Distributing => "distributing",
    });
}

fn get_coupling_kind(f: &mut Fields<'_>) -> Result<CouplingKind, DecodeError> {
    match f.tag()? {
        "kinematic" => Ok(CouplingKind::Kinematic),
        "distributing" => Ok(CouplingKind::Distributing),
        other => Err(DecodeError::Unsupported(format!(
            "unknown coupling kind '{other}'"
        ))),
    }
}

fn encode_misc(model: &Model) -> String {
    let mut out = Out::new();

    out.tag("physical_constants");
    out.opt_f64(model.physical_constants.absolute_zero);
    out.opt_f64(model.physical_constants.stefan_boltzmann);
    out.opt_f64(model.physical_constants.newton_gravity);
    out.end();

    out.tag("transforms");
    out.usize(model.transforms.len());
    for transform in &model.transforms {
        out.string(&transform.name);
        put_transform_kind(&mut out, transform.kind);
        out.f64s(&transform.params);
        out.usizes(&transform.nodes);
    }
    out.end();

    out.tag("couplings");
    out.usize(model.couplings.len());
    for coupling in &model.couplings {
        out.string(&coupling.name);
        put_coupling_kind(&mut out, coupling.kind);
        out.usizes(&coupling.nodes);
        out.usize(coupling.ref_node);
        out.usizes(&coupling.dofs);
        out.opt_string(coupling.surface.as_deref());
        out.opt_usize(coupling.orientation);
        out.bool(coupling.cyclic_symmetry);
    }
    out.end();

    out.tag("rigid_bodies");
    out.usize(model.rigid_bodies.len());
    for body in &model.rigid_bodies {
        out.opt_string(body.nset.as_deref());
        out.opt_string(body.elset.as_deref());
        out.opt_usize(body.ref_node);
        out.opt_usize(body.rot_node);
    }
    out.end();

    out.tag("nodal_thickness");
    out.usize(model.nodal_thickness.len());
    for &(node, thickness) in &model.nodal_thickness {
        out.usize(node);
        out.f64s(&thickness);
    }
    out.end();

    out.tag("network_mpcs");
    out.usize(model.network_mpcs.len());
    for mpc in &model.network_mpcs {
        out.string(&mpc.kind);
        out.usize(mpc.terms.len());
        for term in &mpc.terms {
            put_mpc_term(&mut out, term);
        }
    }
    out.end();

    out.tag("user_elements");
    out.usize(model.user_elements.len());
    for element in &model.user_elements {
        out.string(&element.kind);
        out.usize(element.nodes);
        out.usize(element.integration_points);
        out.usize(element.max_dof);
    }
    out.end();

    out.tag("fields");
    out.usize(model.fields.len());
    for field in &model.fields {
        out.usize(field.variable);
        out.usize(field.values.len());
        for &(node, value) in &field.values {
            out.usize(node);
            out.f64(value);
        }
    }
    out.end();

    out.tag("section_controls");
    out.usize(model.section_controls.len());
    for controls in &model.section_controls {
        out.opt_string(controls.name.as_deref());
        out.usize(controls.parameters.len());
        for (key, value) in &controls.parameters {
            out.string(key);
            out.string(value);
        }
    }
    out.end();

    out.tag("restart");
    match &model.restart {
        Some(options) => {
            out.bool(true);
            out.bool(options.read);
            out.bool(options.write);
            out.opt_usize(options.step);
            out.opt_usize(options.frequency);
            out.bool(options.overlay);
        }
        None => out.bool(false),
    }
    out.end();

    // Expanded-element provenance (`gen3delem.f` side table).  Kept inside
    // `misc` so the section list (and its v1/v2 compatibility rules) is
    // unchanged.
    out.tag("expansion_origins");
    out.usize(model.expansion_origins.len());
    for (element, origin) in &model.expansion_origins {
        out.usize(*element);
        out.tag(origin.provenance.as_str());
        out.usize(origin.source_element);
        out.f64(origin.thickness);
        match origin.normal {
            Some(normal) => {
                out.bool(true);
                out.f64s(&normal);
            }
            None => out.bool(false),
        }
        out.f64(origin.offset);
    }
    out.end();
    out.text
}

fn decode_misc(path: &Path, payload: &str, model: &mut Model) -> Result<(), RestartError> {
    parse_section(path, "misc", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("physical_constants")?;
        model.physical_constants = PhysicalConstants {
            absolute_zero: header.opt_f64()?,
            stefan_boltzmann: header.opt_f64()?,
            newton_gravity: header.opt_f64()?,
        };

        let mut header = r.next()?;
        header.expect_tag("transforms")?;
        let count = header.usize()?;
        let mut transforms = Vec::with_capacity(capped(count));
        for _ in 0..count {
            transforms.push(Transform {
                name: header.string()?,
                kind: get_transform_kind(&mut header)?,
                params: [
                    header.f64()?,
                    header.f64()?,
                    header.f64()?,
                    header.f64()?,
                    header.f64()?,
                    header.f64()?,
                ],
                nodes: header.usizes()?,
            });
        }
        model.transforms = transforms;

        let mut header = r.next()?;
        header.expect_tag("couplings")?;
        let count = header.usize()?;
        let mut couplings = Vec::with_capacity(capped(count));
        for _ in 0..count {
            couplings.push(Coupling {
                name: header.string()?,
                kind: get_coupling_kind(&mut header)?,
                nodes: header.usizes()?,
                ref_node: header.usize()?,
                dofs: header.usizes()?,
                surface: header.opt_string()?,
                orientation: header.opt_usize()?,
                cyclic_symmetry: header.bool()?,
            });
        }
        model.couplings = couplings;

        let mut header = r.next()?;
        header.expect_tag("rigid_bodies")?;
        let count = header.usize()?;
        let mut bodies = Vec::with_capacity(capped(count));
        for _ in 0..count {
            bodies.push(RigidBody {
                nset: header.opt_string()?,
                elset: header.opt_string()?,
                ref_node: header.opt_usize()?,
                rot_node: header.opt_usize()?,
            });
        }
        model.rigid_bodies = bodies;

        let mut header = r.next()?;
        header.expect_tag("nodal_thickness")?;
        let count = header.usize()?;
        let mut thickness = Vec::with_capacity(capped(count));
        for _ in 0..count {
            thickness.push((header.usize()?, [header.f64()?, header.f64()?]));
        }
        model.nodal_thickness = thickness;

        let mut header = r.next()?;
        header.expect_tag("network_mpcs")?;
        let count = header.usize()?;
        let mut mpcs = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let kind = header.string()?;
            let term_count = header.usize()?;
            let mut terms = Vec::with_capacity(capped(term_count));
            for _ in 0..term_count {
                terms.push(get_mpc_term(&mut header)?);
            }
            mpcs.push(NetworkMpc { kind, terms });
        }
        model.network_mpcs = mpcs;

        let mut header = r.next()?;
        header.expect_tag("user_elements")?;
        let count = header.usize()?;
        let mut elements = Vec::with_capacity(capped(count));
        for _ in 0..count {
            elements.push(UserElementDef {
                kind: header.string()?,
                nodes: header.usize()?,
                integration_points: header.usize()?,
                max_dof: header.usize()?,
            });
        }
        model.user_elements = elements;

        let mut header = r.next()?;
        header.expect_tag("fields")?;
        let count = header.usize()?;
        let mut fields = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let variable = header.usize()?;
            let value_count = header.usize()?;
            let mut values = Vec::with_capacity(capped(value_count));
            for _ in 0..value_count {
                values.push((header.usize()?, header.f64()?));
            }
            fields.push(Field { variable, values });
        }
        model.fields = fields;

        let mut header = r.next()?;
        header.expect_tag("section_controls")?;
        let count = header.usize()?;
        let mut controls = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let name = header.opt_string()?;
            let parameter_count = header.usize()?;
            let mut parameters = Vec::with_capacity(capped(parameter_count));
            for _ in 0..parameter_count {
                parameters.push((header.string()?, header.string()?));
            }
            controls.push(SectionControls { name, parameters });
        }
        model.section_controls = controls;

        let mut header = r.next()?;
        header.expect_tag("restart")?;
        model.restart = if header.bool()? {
            Some(RestartOptions {
                read: header.bool()?,
                write: header.bool()?,
                step: header.opt_usize()?,
                frequency: header.opt_usize()?,
                overlay: header.bool()?,
            })
        } else {
            None
        };

        // Optional trailing record: files written before the expanded-element
        // provenance was added simply end after `restart`.
        if let Some(mut header) = r.next_optional()? {
            header.expect_tag("expansion_origins")?;
            let count = header.usize()?;
            let mut origins = BTreeMap::new();
            for _ in 0..count {
                let element = header.usize()?;
                let provenance = ExpansionProvenance::parse(header.tag()?).ok_or_else(|| {
                    DecodeError::Unsupported("unknown expansion provenance".into())
                })?;
                let source_element = header.usize()?;
                let thickness = header.f64()?;
                let normal = if header.bool()? {
                    Some(header.f64s3()?)
                } else {
                    None
                };
                let offset = header.f64()?;
                origins.insert(
                    element,
                    ExpansionOrigin {
                        provenance,
                        source_element,
                        thickness,
                        normal,
                        offset,
                    },
                );
            }
            model.expansion_origins = origins;
        }

        Ok(())
    })
}

// ---------------------------------------------------------------------------
// Ties / adjust / distributing couplings / pre-tension
// ---------------------------------------------------------------------------

fn encode_ties(ties: &[Tie]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(ties.len());
    out.end();
    for tie in ties {
        out.tag("tie");
        out.string(&tie.name);
        out.opt_f64(tie.position_tolerance);
        out.bool(tie.adjust);
        out.bool(tie.cyclic_symmetry);
        out.bool(tie.multistage);
        out.string(&tie.slave_surface);
        out.string(&tie.master_surface);
        out.end();
    }
    out.text
}

fn decode_ties(path: &Path, payload: &str) -> Result<Vec<Tie>, RestartError> {
    parse_section(path, "ties", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut ties = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("tie")?;
            ties.push(Tie {
                name: f.string()?,
                position_tolerance: f.opt_f64()?,
                adjust: f.bool()?,
                cyclic_symmetry: f.bool()?,
                multistage: f.bool()?,
                slave_surface: f.string()?,
                master_surface: f.string()?,
            });
        }
        Ok(ties)
    })
}

fn encode_adjust(adjust: &[Adjust]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(adjust.len());
    out.end();
    for entry in adjust {
        out.tag("adjust");
        out.opt_string(entry.nset.as_deref());
        out.opt_string(entry.surface.as_deref());
        out.opt_f64(entry.value);
        out.usizes(&entry.nodes);
        out.end();
    }
    out.text
}

fn decode_adjust(path: &Path, payload: &str) -> Result<Vec<Adjust>, RestartError> {
    parse_section(path, "adjust", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut adjust = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("adjust")?;
            adjust.push(Adjust {
                nset: f.opt_string()?,
                surface: f.opt_string()?,
                value: f.opt_f64()?,
                nodes: f.usizes()?,
            });
        }
        Ok(adjust)
    })
}

fn put_node_weights(out: &mut Out, weights: &[(usize, f64)]) {
    out.usize(weights.len());
    for &(node, weight) in weights {
        out.usize(node);
        out.f64(weight);
    }
}

fn get_node_weights(f: &mut Fields<'_>) -> Result<Vec<(usize, f64)>, DecodeError> {
    let count = f.usize()?;
    let mut weights = Vec::with_capacity(capped(count));
    for _ in 0..count {
        weights.push((f.usize()?, f.f64()?));
    }
    Ok(weights)
}

fn encode_distributing_couplings(couplings: &[ccx_model::DistributingCoupling]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(couplings.len());
    out.end();
    for coupling in couplings {
        out.tag("coupling");
        out.string(&coupling.elset);
        out.opt_usize(coupling.element);
        out.opt_usize(coupling.ref_node);
        put_node_weights(&mut out, &coupling.weights);
        out.end();
    }
    out.text
}

fn decode_distributing_couplings(
    path: &Path,
    payload: &str,
) -> Result<Vec<ccx_model::DistributingCoupling>, RestartError> {
    parse_section(path, "distributing_couplings", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut couplings = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("coupling")?;
            couplings.push(ccx_model::DistributingCoupling {
                elset: f.string()?,
                element: f.opt_usize()?,
                ref_node: f.opt_usize()?,
                weights: get_node_weights(&mut f)?,
            });
        }
        Ok(couplings)
    })
}

fn encode_pretension(sections: &[PretensionSection]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(sections.len());
    out.end();
    for section in sections {
        out.tag("section");
        out.opt_string(section.surface.as_deref());
        out.opt_usize(section.element);
        out.opt_usize(section.node);
        out.f64s(&section.normal);
        out.end();
    }
    out.text
}

fn decode_pretension(path: &Path, payload: &str) -> Result<Vec<PretensionSection>, RestartError> {
    parse_section(path, "pretension", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut sections = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("section")?;
            sections.push(PretensionSection {
                surface: f.opt_string()?,
                element: f.opt_usize()?,
                node: f.opt_usize()?,
                normal: f.f64s3()?,
            });
        }
        Ok(sections)
    })
}

// ---------------------------------------------------------------------------
// Model changes
// ---------------------------------------------------------------------------

fn put_model_change_kind(out: &mut Out, kind: &ModelChangeKind) {
    match kind {
        ModelChangeKind::Material { name } => {
            out.tag("material");
            out.string(name);
        }
        ModelChangeKind::SolidSection {
            elset,
            material,
            orientation,
            thickness,
        } => {
            out.tag("solid_section");
            out.string(elset);
            out.string(material);
            out.opt_string(orientation.as_deref());
            out.opt_f64(*thickness);
        }
        ModelChangeKind::Plastic { material, table } => {
            out.tag("change_plastic");
            out.string(material);
            put_plastic_fields(out, table);
        }
        ModelChangeKind::Friction {
            interaction,
            friction,
        } => {
            out.tag("friction");
            out.string(interaction);
            out.f64(friction.coefficient);
            out.opt_f64(friction.stick_slope);
        }
        ModelChangeKind::SurfaceBehavior {
            interaction,
            behavior,
        } => {
            out.tag("surface_behavior");
            out.string(interaction);
            put_surface_behavior(out, behavior);
        }
        ModelChangeKind::ContactType { kind } => {
            out.tag("contact_type");
            put_contact_type(out, *kind);
        }
        ModelChangeKind::Element {
            references,
            elements,
            add,
            strain_free,
        } => {
            out.tag("element");
            put_strings(out, references);
            out.usizes(elements);
            out.bool(*add);
            out.bool(*strain_free);
        }
        ModelChangeKind::ContactPair {
            slave_surface,
            master_surface,
            add,
        } => {
            out.tag("contact_pair");
            out.string(slave_surface);
            out.string(master_surface);
            out.bool(*add);
        }
        ModelChangeKind::Other {
            keyword,
            parameters,
        } => {
            out.tag("other");
            out.string(keyword);
            out.usize(parameters.len());
            for (key, value) in parameters {
                out.string(key);
                out.string(value);
            }
        }
    }
}

fn get_model_change_kind(f: &mut Fields<'_>) -> Result<ModelChangeKind, DecodeError> {
    match f.tag()? {
        "material" => Ok(ModelChangeKind::Material { name: f.string()? }),
        "solid_section" => Ok(ModelChangeKind::SolidSection {
            elset: f.string()?,
            material: f.string()?,
            orientation: f.opt_string()?,
            thickness: f.opt_f64()?,
        }),
        "change_plastic" => Ok(ModelChangeKind::Plastic {
            material: f.string()?,
            table: get_plastic_fields(f)?,
        }),
        "friction" => Ok(ModelChangeKind::Friction {
            interaction: f.string()?,
            friction: Friction {
                coefficient: f.f64()?,
                stick_slope: f.opt_f64()?,
            },
        }),
        "surface_behavior" => Ok(ModelChangeKind::SurfaceBehavior {
            interaction: f.string()?,
            behavior: get_surface_behavior(f)?,
        }),
        "contact_type" => Ok(ModelChangeKind::ContactType {
            kind: get_contact_type(f)?,
        }),
        "element" => Ok(ModelChangeKind::Element {
            references: get_strings(f)?,
            elements: f.usizes()?,
            add: f.bool()?,
            strain_free: f.bool()?,
        }),
        "contact_pair" => Ok(ModelChangeKind::ContactPair {
            slave_surface: f.string()?,
            master_surface: f.string()?,
            add: f.bool()?,
        }),
        "other" => {
            let keyword = f.string()?;
            let count = f.usize()?;
            let mut parameters = Vec::with_capacity(capped(count));
            for _ in 0..count {
                parameters.push((f.string()?, f.string()?));
            }
            Ok(ModelChangeKind::Other {
                keyword,
                parameters,
            })
        }
        other => Err(DecodeError::Unsupported(format!(
            "unknown model change kind '{other}'"
        ))),
    }
}

fn encode_changes(changes: &[ModelChange]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(changes.len());
    out.end();
    for change in changes {
        out.tag("change");
        out.usize(change.step);
        put_model_change_kind(&mut out, &change.kind);
        out.end();
    }
    out.text
}

fn decode_changes(path: &Path, payload: &str) -> Result<Vec<ModelChange>, RestartError> {
    parse_section(path, "changes", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut changes = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("change")?;
            let step = f.usize()?;
            changes.push(ModelChange {
                step,
                kind: get_model_change_kind(&mut f)?,
            });
        }
        Ok(changes)
    })
}

// ---------------------------------------------------------------------------
// MPC definitions / TRANSFORMF / restart-read options
// ---------------------------------------------------------------------------

fn encode_mpcs(mpcs: &[MpcDefinition]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(mpcs.len());
    out.end();
    for mpc in mpcs {
        out.tag("mpc");
        out.string(&mpc.label);
        out.usizes(&mpc.nodes);
        put_strings(&mut out, &mpc.references);
        out.bool(mpc.nonlinear);
        out.end();
    }
    out.text
}

fn decode_mpcs(path: &Path, payload: &str) -> Result<Vec<MpcDefinition>, RestartError> {
    parse_section(path, "mpcs", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut mpcs = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("mpc")?;
            mpcs.push(MpcDefinition {
                label: f.string()?,
                nodes: f.usizes()?,
                references: get_strings(&mut f)?,
                nonlinear: f.bool()?,
            });
        }
        Ok(mpcs)
    })
}

fn encode_transform_f(transforms: &[TransformF]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(transforms.len());
    out.end();
    for transform in transforms {
        out.tag("transform_f");
        out.opt_string(transform.surface.as_deref());
        put_transform_kind(&mut out, transform.kind);
        out.f64s(&transform.params);
        out.end();
    }
    out.text
}

fn decode_transform_f(path: &Path, payload: &str) -> Result<Vec<TransformF>, RestartError> {
    parse_section(path, "transform_f", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut transforms = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("transform_f")?;
            transforms.push(TransformF {
                surface: f.opt_string()?,
                kind: get_transform_kind(&mut f)?,
                params: f.f64s6()?,
            });
        }
        Ok(transforms)
    })
}

fn encode_restart_read(model: &Model) -> String {
    let mut out = Out::new();
    out.tag("restart_read");
    match &model.restart_read {
        Some(options) => {
            out.bool(true);
            out.bool(options.read);
            out.bool(options.write);
            out.opt_usize(options.step);
            out.opt_usize(options.frequency);
            out.bool(options.overlay);
        }
        None => out.bool(false),
    }
    out.end();
    out.text
}

fn decode_restart_read(path: &Path, payload: &str) -> Result<Option<RestartOptions>, RestartError> {
    parse_section(path, "restart_read", payload, |r| {
        let mut f = r.next()?;
        f.expect_tag("restart_read")?;
        if f.bool()? {
            Ok(Some(RestartOptions {
                read: f.bool()?,
                write: f.bool()?,
                step: f.opt_usize()?,
                frequency: f.opt_usize()?,
                overlay: f.bool()?,
            }))
        } else {
            Ok(None)
        }
    })
}

// ---------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------

pub(crate) fn encode_results(results: &[StepResult]) -> String {
    let mut out = Out::new();
    out.tag("count");
    out.usize(results.len());
    out.end();
    for result in results {
        out.tag("result");
        out.usize(result.step);
        out.usize(result.increment);
        out.f64(result.time);
        out.f64(result.load_factor);
        out.end();

        out.tag("nodal");
        out.usize(result.nodal.displacements.len());
        for displacement in &result.nodal.displacements {
            out.f64s(displacement);
        }
        out.usize(result.nodal.reactions.len());
        for reaction in &result.nodal.reactions {
            out.f64s(reaction);
        }
        out.usize(result.nodal.temperatures.len());
        for &temperature in &result.nodal.temperatures {
            out.f64(temperature);
        }
        out.usize(result.nodal.velocities.len());
        for velocity in &result.nodal.velocities {
            out.f64s(velocity);
        }
        out.usize(result.nodal.accelerations.len());
        for acceleration in &result.nodal.accelerations {
            out.f64s(acceleration);
        }
        out.end();

        for element in &result.elements {
            out.tag("element");
            out.usize(element.element);
            out.usize(element.integration_points.len());
            out.end();
            for point in &element.integration_points {
                out.tag("point");
                out.f64s(&point.point);
                out.f64s(&point.strain);
                out.f64s(&point.stress);
                out.f64(point.energy);
                out.end();
            }
        }

        out.tag("total_force");
        out.f64s(&result.total_force);
        out.end();

        out.tag("endresult");
        out.end();
    }
    out.text
}

pub(crate) fn decode_results(
    path: &Path,
    version: u32,
    payload: &str,
) -> Result<Vec<StepResult>, RestartError> {
    parse_section(path, "results", payload, |r| {
        let mut header = r.next()?;
        header.expect_tag("count")?;
        let count = header.usize()?;
        let mut results = Vec::with_capacity(capped(count));
        for _ in 0..count {
            let mut f = r.next()?;
            f.expect_tag("result")?;
            let mut result = StepResult {
                step: f.usize()?,
                increment: f.usize()?,
                time: f.f64()?,
                load_factor: f.f64()?,
                ..Default::default()
            };

            let mut nodal = r.next()?;
            nodal.expect_tag("nodal")?;
            let displacement_count = nodal.usize()?;
            let mut displacements = Vec::with_capacity(capped(displacement_count));
            for _ in 0..displacement_count {
                displacements.push(nodal.f64s3()?);
            }
            let reaction_count = nodal.usize()?;
            let mut reactions = Vec::with_capacity(capped(reaction_count));
            for _ in 0..reaction_count {
                reactions.push(nodal.f64s3()?);
            }
            let temperature_count = nodal.usize()?;
            let mut temperatures = Vec::with_capacity(capped(temperature_count));
            for _ in 0..temperature_count {
                temperatures.push(nodal.f64()?);
            }
            let mut velocities = Vec::new();
            let mut accelerations = Vec::new();
            if version >= 2 {
                let velocity_count = nodal.usize()?;
                velocities.reserve(capped(velocity_count));
                for _ in 0..velocity_count {
                    velocities.push(nodal.f64s3()?);
                }
                let acceleration_count = nodal.usize()?;
                accelerations.reserve(capped(acceleration_count));
                for _ in 0..acceleration_count {
                    accelerations.push(nodal.f64s3()?);
                }
            }
            result.nodal = NodalResults {
                displacements,
                reactions,
                velocities,
                accelerations,
                temperatures,
            };

            loop {
                let mut record = r.next()?;
                match record.tag()? {
                    "element" => {
                        let element = record.usize()?;
                        let point_count = record.usize()?;
                        let mut points = Vec::with_capacity(capped(point_count));
                        for _ in 0..point_count {
                            let mut point = r.next()?;
                            point.expect_tag("point")?;
                            points.push(IntegrationPointResult {
                                point: point.f64s3()?,
                                strain: point.f64s6()?,
                                stress: point.f64s6()?,
                                energy: point.f64()?,
                            });
                        }
                        result.elements.push(ccx_model::ElementResult {
                            element,
                            integration_points: points,
                        });
                    }
                    "total_force" => result.total_force = record.f64s3()?,
                    "endresult" => break,
                    other => {
                        return Err(DecodeError::Unsupported(format!(
                            "unknown result record '{other}'"
                        )));
                    }
                }
            }
            results.push(result);
        }
        Ok(results)
    })
}
