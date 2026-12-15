//! Element dispatch: one entry point per element family.
//!
//! The linear static driver used to assemble only the continuum and truss
//! elements implemented by [`ccx_fem`].  This module adds the element
//! families of the wave-2/4 crates and gives every caller a single,
//! element-type-independent API:
//!
//! | family                                   | crate / routine                          |
//! |------------------------------------------|------------------------------------------|
//! | `C3D*`, `CPS*`, `CPE*`, `T2D2`, `T3D2`    | [`ccx_fem`]                              |
//! | `CAX*`                                    | [`ccx_elements2::axisym`]                |
//! | `M3D*`, `M2D*`                            | [`ccx_elements2::membrane`]              |
//! | `T3D3`                                    | [`ccx_elements2::truss3`] + mass here    |
//! | `GAPUNI`                                  | [`ccx_elements2::gap`] (closed gap)      |
//! | `B21/B22/B31/B32/B31R/B32R`               | [`ccx_beam`]                             |
//! | `S3/S4/S4R/S6/S8/S8R`                     | [`ccx_shell`]                            |
//! | `SPRING1/2/A`                             | [`ccx_elements3::spring`]                |
//! | `MASS`                                    | [`ccx_elements3::mass`]                  |
//! | `DASHPOTA`                                | [`ccx_elements3::dashpot`] (no static K) |
//! | user elements                             | [`ccx_elements3::user`]                  |
//!
//! # Conventions
//!
//! * Every local matrix/vector uses the local ordering of the element
//!   routine it comes from, which is always node-major / dof-minor with
//!   [`dofs_per_node`] dofs per node.  That is the ordering of
//!   [`crate::DofMap::element_dofs`], so assembly is a direct scatter.
//! * Section data are mapped from [`ccx_model::Section`]:
//!   `*SOLID SECTION` thickness (default 1.0) for plane elements and trusses,
//!   `*MEMBRANE SECTION` thickness, `*SHELL SECTION` thickness (or the mean
//!   `*NODAL THICKNESS` when the section asks for nodal thickness) and
//!   `*BEAM SECTION` shape/two thicknesses.  A `COMPOSITE` shell/membrane
//!   section is homogenised with a thickness-weighted mean Young's modulus
//!   (exact for a symmetric layup, documented approximation otherwise).
//! * `*BEAM SECTION, SECTION=BOX` and `SECTION=GENERAL` have no constructor
//!   in `ccx-beam`; the properties are computed here (thin-walled closed
//!   rectangle, documented in [`box_props`]) and handed to the crate as a
//!   [`ccx_beam::BeamSectionProps`].  This is an adaptation on the solver
//!   side; the element crate was not modified.
//! * `GAPUNI` needs the `*GAP` data line, which `ccx-input` does not parse
//!   yet.  A gap element is assembled only when its section carries the
//!   constants (`*SPRING` or `*USER SECTION`); otherwise a clear
//!   [`SolveError::UnsupportedElement`] is returned.
//! * `DASHPOTA` has damping only.  Its static stiffness is a zero matrix, so
//!   it contributes dofs but no stiffness (a static model made only of
//!   dashpots is singular, exactly as in CalculiX).
//! * `MASS` contributes its mass matrix (and a zero static stiffness).
//!
//! # Body loads
//!
//! [`consistent_body_force`] evaluates `∫ N_a b dV` for a force per unit
//! volume `b`.  Continuum/truss elements use the [`ccx_fem`] routine, beams
//! use [`ccx_beam::body_force`], and every other family uses the consistent
//! mass matrix with a nodal acceleration `b/ρ`: because `Σ_b N_b = 1`,
//! `(M · b/ρ)_a = ∫ ρ N_a Σ_b N_b (b/ρ) dV = ∫ N_a b dV` exactly (up to the
//! mass quadrature).  This also gives the exact consistent centrifugal load
//! for a linearly varying acceleration field.

use ccx_beam::{BeamContext, BeamGeometry, BeamSectionProps};
use ccx_fem::ElementContext;
use ccx_fem::ShapeKind;
use ccx_model::{
    BeamShape, Element, ElementFamily, ElementType, FaceLabel, IntegrationPointResult, Material,
    Model, Section, det3, inv3,
};
use ccx_shell::ShellContext;
use std::ops::Deref;

use crate::SolveError;

/// Maximum number of element nodes stored inline in [`ElementData`] (`C3D20`).
const INLINE_COORDS: usize = 20;

/// Element node coordinates, stored inline for the usual element sizes so
/// that assembling thousands of elements does not allocate once per element.
#[expect(
    clippy::large_enum_variant,
    reason = "the inline array is the hot path; boxing it would reintroduce a heap allocation per element"
)]
#[derive(Debug)]
enum Coords {
    Inline {
        data: [[f64; 3]; INLINE_COORDS],
        len: usize,
    },
    Heap(Vec<[f64; 3]>),
}

impl Deref for Coords {
    type Target = [[f64; 3]];

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Inline { data, len } => &data[..*len],
            Self::Heap(values) => values,
        }
    }
}

/// Number of global dofs a node gets from one element of type `etype`.
///
/// * 6 for beams and shells,
/// * 3 for solids, membranes, `T3D3` and the point elements
///   (`SPRING1/2/A`, `MASS`, `DASHPOTA`, `GAPUNI`),
/// * 2 for plane/axisymmetric elements and `T2D2`,
/// * 0 for unknown/unsupported types.
pub fn dofs_per_node(etype: &ElementType) -> usize {
    if matches!(etype, ElementType::Unsupported(_)) {
        // The built-in user elements carry six dofs per node
        // (`*USER ELEMENT, MAXDOF=6`); other unsupported kinds need the
        // `*USER ELEMENT` definition and are resolved with the model.
        return if ccx_fem::is_us3(etype) || ccx_fem::is_u1(etype) {
            6
        } else {
            0
        };
    }
    match etype.family() {
        ElementFamily::Beam | ElementFamily::Shell => ccx_beam::DOFS_PER_NODE,
        ElementFamily::Membrane => ccx_elements2::membrane_dofs_per_node(),
        ElementFamily::Axisymmetric => ccx_elements2::axisym_dofs_per_node(),
        ElementFamily::Point => 3,
        // Fluid elements are solved by `ccx-solver::fluid`/`ccx-cfd`, not by
        // the structural element assembly.
        ElementFamily::Fluid => 0,
        ElementFamily::Solid3D
        | ElementFamily::PlaneStress
        | ElementFamily::PlaneStrain
        | ElementFamily::Truss => ccx_fem::dofs_per_node(etype),
    }
}

/// True when the element family is assembled by this module.
pub fn is_supported(etype: &ElementType) -> bool {
    dofs_per_node(etype) > 0
}

/// Dofs per node of a model element, including `*USER ELEMENT` definitions.
///
/// A user element is parsed as [`ElementType::Unsupported`] with the
/// `TYPE=` name; its dof count comes from the matching
/// [`ccx_model::UserElementDef`] (`MAXDOF=`).  Unknown types without a
/// definition return 0.
pub fn element_dofs_per_node(model: &Model, element: &Element) -> usize {
    if let ElementType::Unsupported(kind) = &element.etype {
        return model
            .user_elements
            .iter()
            .find(|def| def.kind.eq_ignore_ascii_case(kind))
            .map(|def| def.max_dof.min(crate::dofmap::MAX_DOFS_PER_NODE))
            // The embedded `US3`/`U1` elements are known without a
            // `*USER ELEMENT` record (their six dofs are fixed).
            .unwrap_or_else(|| dofs_per_node(&element.etype));
    }
    dofs_per_node(&element.etype)
}

/// Build the `ccx-elements3` user-element description of a user element.
///
/// `ccx-input` stores `*USER ELEMENT` (`TYPE`, `NODES`, `INTEGRATION
/// POINTS`, `MAXDOF`) and `*USER SECTION` (`CONSTANTS`) separately; the
/// element crate expects both.  The kind is inferred from the constants:
/// a full upper triangle (`n(n+1)/2` values) selects the `*MATRIX ASSEMBLE`
/// matrix, otherwise a two-node axial user spring is assumed.  The built-in
/// `U1`/`US3` kinds are reported as unsupported by `ccx-elements3` itself.
/// `true` when the element is one of the embedded user elements that
/// `ccx-fem` implements directly (`US3`, `U1`).
fn builtin_user_element(data: &ElementData<'_>) -> bool {
    ccx_fem::is_us3(&data.element.etype) || ccx_fem::is_u1(&data.element.etype)
}

/// Context of a built-in `US3`/`U1` element.
///
/// `US3` gets its thickness from the first `*USER SECTION` constant
/// (`us3_thickness`); `U1` ignores the context thickness and uses the
/// generalized `*BEAM SECTION` properties.
fn builtin_user_context<'a>(data: &'a ElementData<'_>) -> ElementContext<'a> {
    ElementContext {
        etype: data.element.etype.clone(),
        coords: &data.coords,
        material: data.material(),
        thickness: match data.section {
            Section::User { constants, .. } => {
                ccx_fem::us3_thickness(constants, solid_thickness(data.section))
            }
            _ => solid_thickness(data.section),
        },
        orientation: None,
    }
}

/// `U1` section properties from `*BEAM SECTION, SECTION=GENERAL`.
fn builtin_u1_props(data: &ElementData<'_>) -> Result<ccx_fem::U1Props, SolveError> {
    ccx_fem::U1Props::from_section(data.section)
        .map_err(|error| SolveError::Fem(format!("element {}: {error}", data.element.id)))
}

fn builtin_user_stiffness(data: &ElementData<'_>) -> Result<Option<Vec<f64>>, SolveError> {
    if !builtin_user_element(data) {
        return Ok(None);
    }
    let ctx = builtin_user_context(data);
    let matrix = if ccx_fem::is_us3(&data.element.etype) {
        ccx_fem::us3_stiffness(&ctx, ctx.thickness)
    } else {
        ccx_fem::u1_stiffness(&ctx, &builtin_u1_props(data)?)
    };
    matrix
        .map(Some)
        .map_err(|error| SolveError::Fem(format!("element {}: {error}", data.element.id)))
}

fn builtin_user_mass(data: &ElementData<'_>, size: usize) -> Result<Option<Vec<f64>>, SolveError> {
    if !builtin_user_element(data) {
        return Ok(None);
    }
    let ctx = builtin_user_context(data);
    let matrix = if ccx_fem::is_us3(&data.element.etype) {
        ccx_fem::us3_mass(&ctx, ctx.thickness)
    } else {
        ccx_fem::u1_mass(&ctx, &builtin_u1_props(data)?)
    };
    matrix
        .map(Some)
        .map_err(|error| SolveError::Fem(format!("element {}: {error}", data.element.id)))
        .map(|value| value.filter(|matrix| matrix.len() == size * size))
}

fn builtin_user_results(
    data: &ElementData<'_>,
    u_local: &[f64],
) -> Result<Option<Vec<IntegrationPointResult>>, SolveError> {
    if !builtin_user_element(data) {
        return Ok(None);
    }
    let ctx = builtin_user_context(data);
    let points = if ccx_fem::is_us3(&data.element.etype) {
        ccx_fem::us3_results(&ctx, ctx.thickness, u_local)
    } else {
        ccx_fem::u1_results(&ctx, &builtin_u1_props(data)?, u_local)
    };
    points
        .map(Some)
        .map_err(|error| SolveError::Fem(format!("element {}: {error}", data.element.id)))
}

fn user_element_spec(
    model: &Model,
    data: &ElementData<'_>,
    kind_name: &str,
) -> Result<ccx_elements3::UserElementSpec, SolveError> {
    let Some(def) = model
        .user_elements
        .iter()
        .find(|def| def.kind.eq_ignore_ascii_case(kind_name))
    else {
        return Err(data.unsupported());
    };
    let mut constants = match data.section {
        Section::User { constants, .. } => constants.clone(),
        _ => Vec::new(),
    };
    let dofs = def.max_dof.clamp(1, crate::dofmap::MAX_DOFS_PER_NODE);
    let entries = def.nodes * dofs * (def.nodes * dofs + 1) / 2;
    // A `*MATRIX ASSEMBLE` superelement stores the stiffness triangle first
    // and, when a MASSFILE is present, the mass triangle second.  The element
    // crate only sees the stiffness half.
    if constants.len() == 2 * entries {
        constants.truncate(entries);
    }
    let kind = if constants.len() == entries && def.nodes * dofs > 1 {
        ccx_elements3::UserKind::Matrix
    } else if def.nodes == 2 {
        ccx_elements3::UserKind::Spring
    } else {
        return Err(SolveError::InvalidSection {
            element: data.element.id,
            detail: format!(
                "*USER ELEMENT '{kind_name}' carries {} constant(s); expected the \
                 {entries}-value upper triangle of a symmetric matrix",
                constants.len()
            ),
        });
    };
    Ok(ccx_elements3::UserElementSpec {
        nodes: def.nodes,
        dofs,
        integration_points: def.integration_points,
        constants,
        kind,
    })
}

fn user_element_stiffness(
    model: &Model,
    data: &ElementData<'_>,
    kind_name: &str,
) -> Result<Vec<f64>, SolveError> {
    let spec = user_element_spec(model, data, kind_name)?;
    if data.coords.len() != spec.nodes {
        return Err(data.invalid_section(format!(
            "*USER ELEMENT '{kind_name}' expects {} nodes, got {}",
            spec.nodes,
            data.coords.len()
        )));
    }
    let zeros = vec![0.0; spec.nodes * spec.dofs];
    ccx_elements3::user_element_stiffness(&spec, &data.coords, &zeros)
        .map_err(|e| SolveError::Fem(e.to_string()))
}

/// First element of the model that cannot be assembled, with its error.
///
/// Used by the drivers to replace the generic
/// [`SolveError::NoSolvableElements`] with the actual cause (missing section,
/// spring without dof, unsupported user element, ...).
pub fn first_element_error(model: &Model) -> Option<SolveError> {
    for (index, element) in model.elements.iter().enumerate() {
        if element_dofs_per_node(model, element) == 0 {
            continue;
        }
        // Deactivated (`*MODEL CHANGE`) elements are no longer part of any
        // section; skip them instead of reporting the missing section.
        if model.section_of(index).is_none() {
            continue;
        }
        if let Err(error) = element_stiffness(model, index) {
            return Some(error);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Element data
// ---------------------------------------------------------------------------

struct ElementData<'a> {
    model: &'a Model,
    element: &'a Element,
    section: &'a Section,
    /// Section material, `None` for `*SPRING`/`*MASS` cards without one.
    material: Option<&'a Material>,
    /// Used when the element is purely discrete (spring/mass/dashpot).
    fallback: Material,
    coords: Coords,
}

impl<'a> ElementData<'a> {
    fn new(model: &'a Model, index: usize) -> Result<Self, SolveError> {
        let element = model
            .elements
            .get(index)
            .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
        let section_index = model.section_of(index).ok_or(SolveError::MissingSection {
            element: element.id,
        })?;
        Self::with_section(model, index, section_index)
    }

    fn with_section(
        model: &'a Model,
        index: usize,
        section_index: usize,
    ) -> Result<Self, SolveError> {
        let element = model
            .elements
            .get(index)
            .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
        let section = model
            .sections
            .get(section_index)
            .ok_or(SolveError::MissingSection {
                element: element.id,
            })?;
        let material = model.materials.get(section.material());
        let mut coords = element.nodes.iter().map(|&node| {
            model
                .nodes
                .get(node)
                .map(|n| n.x)
                .ok_or(ccx_model::ModelError::UnknownNode(element.id))
        });
        let mut collected = [[0.0; 3]; INLINE_COORDS];
        let mut len = 0usize;
        for value in coords.by_ref() {
            if len == INLINE_COORDS {
                let mut heap = collected.to_vec();
                heap.push(value?);
                for remaining in coords {
                    heap.push(remaining?);
                }
                return Ok(Self {
                    model,
                    element,
                    section,
                    material,
                    fallback: Material::default(),
                    coords: Coords::Heap(heap),
                });
            }
            collected[len] = value?;
            len += 1;
        }
        Ok(Self {
            model,
            element,
            section,
            material,
            fallback: Material::default(),
            coords: Coords::Inline {
                data: collected,
                len,
            },
        })
    }

    /// Material of the element, or a default one for discrete elements.
    fn material(&self) -> &Material {
        self.material.unwrap_or(&self.fallback)
    }

    /// Material required by a continuum/beam/shell element.
    fn require_material(&self) -> Result<&Material, SolveError> {
        self.material.ok_or(SolveError::MissingSection {
            element: self.element.id,
        })
    }

    fn unsupported(&self) -> SolveError {
        SolveError::UnsupportedElement {
            element: self.element.id,
            etype: self.element.etype.name().to_string(),
        }
    }

    fn invalid_section(&self, detail: impl Into<String>) -> SolveError {
        SolveError::InvalidSection {
            element: self.element.id,
            detail: detail.into(),
        }
    }
}

// ---------------------------------------------------------------------------
// Section mapping
// ---------------------------------------------------------------------------

/// Plane/truss thickness, membrane thickness or solid-section thickness.
fn solid_thickness(section: &Section) -> f64 {
    match section {
        Section::Solid { thickness, .. } => thickness.unwrap_or(1.0),
        Section::Membrane { thickness, .. } => *thickness,
        Section::Shell { thickness, .. } => *thickness,
        Section::Beam { thickness, .. } => thickness[0],
        Section::Discrete { .. } | Section::Fluid { .. } | Section::User { .. } => 1.0,
    }
}

/// Mean nodal thickness of a shell/membrane element (`*NODAL THICKNESS`).
///
/// Returns `None` when no node of the element has a nodal thickness.
fn mean_nodal_thickness(model: &Model, element: &Element) -> Option<f64> {
    let mut sum = 0.0;
    let mut count = 0usize;
    for &node in &element.nodes {
        if let Some([t, _]) = model.nodal_thickness_of(node)
            && t.is_finite()
            && t > 0.0
        {
            sum += t;
            count += 1;
        }
    }
    (count > 0).then_some(sum / count as f64)
}

/// Material used by a shell/membrane element.
///
/// For a `COMPOSITE` section the layers are homogenised: the thickness is
/// the sum of the layer thicknesses and Young's modulus is the
/// thickness-weighted mean.  For a symmetric layup this reproduces the
/// bending and membrane stiffness of the layered section exactly; the
/// through-thickness stress distribution is not resolved (the shell reports
/// the homogenised material).  A non-composite section returns the section
/// material unchanged.
fn shell_material(model: &Model, data: &ElementData<'_>) -> Material {
    match data.section {
        Section::Shell { layers, .. } | Section::Membrane { layers, .. } if !layers.is_empty() => {
            let mut total = 0.0;
            let mut weighted = 0.0;
            for layer in layers {
                // Each layer carries its own material index; the
                // homogenised modulus is the thickness-weighted mean.
                let young = model
                    .materials
                    .get(layer.material)
                    .and_then(|material| material.elastic.as_ref())
                    .map(|e| e.young)
                    .unwrap_or(0.0);
                total += layer.thickness;
                weighted += layer.thickness * young;
            }
            let mut material = data.material().clone();
            if total > 0.0
                && let Some(elastic) = material.elastic.as_mut()
            {
                elastic.young = weighted / total;
            }
            material
        }
        _ => data.material().clone(),
    }
}

/// Effective shell thickness from the section, nodal thickness or layers.
fn shell_thickness(model: &Model, data: &ElementData<'_>, nodal: bool, base: f64) -> f64 {
    if let Section::Shell { layers, .. } | Section::Membrane { layers, .. } = data.section
        && !layers.is_empty()
    {
        return layers.iter().map(|layer| layer.thickness).sum();
    }
    if nodal && let Some(t) = mean_nodal_thickness(model, data.element) {
        return t;
    }
    if base.is_finite() && base > 0.0 {
        base
    } else {
        1.0
    }
}

/// Local 1-direction of a section (`Option<*ORIENTATION>`), as the first
/// column of the orientation matrix.
fn orientation_axis1(model: &Model, orientation: Option<usize>) -> Option<[f64; 3]> {
    let orientation = model.orientations.get(orientation?)?;
    let matrix = orientation.matrix();
    Some([matrix[0][0], matrix[1][0], matrix[2][0]])
}

/// Average `*NORMAL` direction of a shell element (`normals.f`).
fn shell_normal(model: &Model, element: &Element) -> Option<[f64; 3]> {
    let index = model.element_map.get(&element.id).copied()?;
    let mut sum = [0.0; 3];
    let mut count = 0usize;
    for &node in element.nodes.iter().take(8) {
        if let Some(normal) = model.shell_normals.get(&(index, node)) {
            for (value, component) in sum.iter_mut().zip(normal) {
                *value += *component;
            }
            count += 1;
        }
    }
    if count == 0 {
        return None;
    }
    let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if !norm.is_finite() || norm <= f64::MIN_POSITIVE {
        return None;
    }
    Some([sum[0] / norm, sum[1] / norm, sum[2] / norm])
}

/// `BeamSectionProps` from a `*BEAM SECTION`.
fn beam_props(data: &ElementData<'_>) -> Result<BeamSectionProps, SolveError> {
    let Section::Beam {
        thickness,
        shape,
        general_props,
        nodal_thickness,
        ..
    } = data.section
    else {
        return Err(data.invalid_section("a beam element needs *BEAM SECTION"));
    };
    let mut props = match shape {
        Some(BeamShape::Rectangular { width, height }) => {
            BeamSectionProps::rectangular(*width, *height)
        }
        Some(BeamShape::Circular { radius }) => {
            // `SECTION=CIRC` stores the two principal-axis lengths on the data
            // line (`beamsections.f`); a genuine ellipse keeps both.
            let (d1, d2): (f64, f64) = (thickness[0], thickness[1]);
            if d1.is_finite() && d2.is_finite() && d1 > 0.0 && d2 > 0.0 {
                BeamSectionProps::elliptical(d1, d2)
            } else {
                BeamSectionProps::circular(*radius)
            }
        }
        Some(BeamShape::Pipe { outer, inner }) => BeamSectionProps::pipe(*outer, *inner),
        Some(BeamShape::Box { width, height, t }) => box_props(*width, *height, *t),
        Some(BeamShape::General {
            area,
            i11,
            i12,
            i22,
            j,
        }) => {
            // `SECTION=GENERAL` carries the Timoshenko shear coefficient as
            // its fifth constant (`../../src/beamgeneralsections.f`), not the
            // torsion constant; `j` in `BeamShape` is that fifth deck value.
            // No torsion constant is on the card, so the equivalent-beam
            // closure is the polar inertia (`us3_sub.f` user element).
            let k = general_props
                .as_ref()
                .and_then(|values| values.get(4).copied())
                .unwrap_or(*j);
            let k = if k.is_finite() && k > 0.0 {
                k
            } else {
                5.0 / 6.0
            };
            BeamSectionProps {
                area: *area,
                i11: *i11,
                i22: *i22,
                i12: *i12,
                j: i11 + i22,
                shear_k1: k,
                shear_k2: k,
                geometry: BeamGeometry::Derived,
            }
        }
        None => {
            let t = [thickness[0], thickness[1]];
            if t[0].is_finite() && t[0] > 0.0 && t[1].is_finite() && t[1] > 0.0 {
                BeamSectionProps::from_thickness(t)
            } else {
                return Err(data.invalid_section(
                    "beam section without SECTION= and without two positive thicknesses",
                ));
            }
        }
    };
    // `*NODAL THICKNESS` (`beamsections.f`, `gen3dfrom1d.f`): the equivalent
    // six-dof element uses the section at the element midpoint.  Build the
    // two end sections from the nodal thickness card and average them.
    if *nodal_thickness
        && let (Some(&first), Some(&last)) = (data.element.nodes.first(), data.element.nodes.last())
        && let (Some(t0), Some(t1)) = (
            data.model.nodal_thickness_of(first),
            data.model.nodal_thickness_of(last),
        )
    {
        let start = BeamSectionProps::from_thickness(t0);
        let end = BeamSectionProps::from_thickness(t1);
        if let Some(mean) = BeamSectionProps::mean_of(&start, &end) {
            props = mean;
        }
    }
    Ok(props)
}

/// Thin-walled closed rectangular box `width × height` with wall thicknesses
/// `t = [t1, t2, t3, t4]` (bottom, right, top, left).
///
/// The section algebra and the parent geometry now live in `ccx-beam`
/// ([`BeamSectionProps::box_section`]) so the integration-point scheme and
/// the stiffness use one definition (`beamintscheme.f`).
fn box_props(width: f64, height: f64, t: [f64; 4]) -> BeamSectionProps {
    BeamSectionProps::box_section(width, height, t)
}

/// Beam local axis 1 and optional explicit axis 2 from the section.
fn beam_axes(model: &Model, data: &ElementData<'_>) -> (Option<[f64; 3]>, Option<[f64; 3]>) {
    let Section::Beam {
        orientation,
        normal,
        ..
    } = data.section
    else {
        return (None, None);
    };
    // The third data line of `*BEAM SECTION` is the global direction of the
    // local 1-axis (`beamsections.f`); `*ORIENTATION` is the fallback.
    let axis1 = normal
        .filter(|v| v.iter().any(|c| c.abs() > 0.0))
        .or_else(|| orientation_axis1(model, *orientation));
    (axis1, None)
}

fn beam_context<'a>(
    model: &Model,
    data: &'a ElementData<'a>,
    props: &'a BeamSectionProps,
) -> BeamContext<'a> {
    let (axis1, axis2) = beam_axes(model, data);
    BeamContext {
        etype: data.element.etype.clone(),
        coords: &data.coords,
        props,
        material: data.material(),
        axis1,
        axis2,
    }
}

fn shell_context<'a>(
    model: &Model,
    data: &'a ElementData<'a>,
    material: &'a Material,
    thickness: f64,
) -> ShellContext<'a> {
    let axis1 = match data.section {
        Section::Shell { orientation, .. } | Section::Membrane { orientation, .. } => {
            orientation_axis1(model, *orientation)
        }
        _ => None,
    };
    ShellContext {
        etype: data.element.etype.clone(),
        coords: &data.coords,
        thickness,
        material,
        axis1,
    }
}

/// Ownership of the optional layered / variable-thickness shell data.
struct ShellSectionData<'a> {
    layers: Vec<ccx_shell::ShellLayer<'a>>,
    offset: f64,
    nodal_thickness: Vec<f64>,
}

impl ShellSectionData<'_> {
    fn section(&self) -> ccx_shell::ShellSection<'_> {
        ccx_shell::ShellSection {
            layers: &self.layers,
            offset: self.offset,
            nodal_thickness: &self.nodal_thickness,
        }
    }
}

/// Build the `ccx-shell` section data from a `*SHELL SECTION` /
/// `*MEMBRANE SECTION`.
///
/// Returns `None` for the common homogeneous, constant-thickness, zero-offset
/// case so the plain element functions stay bit-identical.  A `COMPOSITE`
/// layup is passed layer by layer (bottom to top, as `shellsections.f`
/// stores it); `*NODAL THICKNESS` is passed only when every node of the
/// element has a positive value (CalculiX requires a thickness in every
/// expanded node, `gen3delem.f`).
fn shell_section_data<'a>(
    model: &'a Model,
    data: &ElementData<'_>,
) -> Option<ShellSectionData<'a>> {
    let (layer_spec, offset, nodal) = match data.section {
        Section::Shell {
            layers,
            offset,
            nodal_thickness,
            ..
        }
        | Section::Membrane {
            layers,
            offset,
            nodal_thickness,
            ..
        } => (layers, *offset, *nodal_thickness),
        _ => return None,
    };
    let mut layers = Vec::new();
    for layer in layer_spec {
        let material = model
            .materials
            .get(layer.material)
            .or_else(|| model.materials.get(data.section.material()))?;
        layers.push(ccx_shell::ShellLayer {
            thickness: layer.thickness,
            material,
        });
    }
    let mut nodal_thickness = Vec::new();
    if nodal && !layers.iter().any(|layer| layer.thickness <= 0.0) {
        for &node in &data.element.nodes {
            match model.nodal_thickness_of(node) {
                Some([t, _]) if t.is_finite() && t > 0.0 => nodal_thickness.push(t),
                _ => {
                    nodal_thickness.clear();
                    break;
                }
            }
        }
    }
    if layers.is_empty() && nodal_thickness.is_empty() && offset == 0.0 {
        return None;
    }
    Some(ShellSectionData {
        layers,
        offset,
        nodal_thickness,
    })
}

fn axisym_coords(data: &ElementData<'_>) -> Vec<[f64; 2]> {
    data.coords.iter().map(|x| [x[0], x[1]]).collect()
}

// ---------------------------------------------------------------------------
// Expanded B32R: C3D20R with the beam integration rule
// ---------------------------------------------------------------------------

/// Integration scheme of an expanded `B32R` (`C3D20R` brick).
///
/// CalculiX expands a `B32R` beam to a `C3D20RB` and integrates/prints it with
/// the beam rules of `../src/e_c3d.f`, `../src/calcmass.f` and
/// `../src/printoutint.f`: `gauss3d13` (2×5×5 = 50 points) for a
/// rectangular/circular section, and `beamintscheme.f` (16 ring points for a
/// pipe, 32 wall points for a box).  The generic `C3D20R` 2×2×2 rule used by
/// the port for shells is rank deficient for a slender beam (hourglass), which
/// is exactly why CalculiX uses the beam rule there.
///
/// The expanded element keeps the source `Section::Beam` (set by
/// `ccx-expand`), which is the marker that selects this rule.
fn expanded_beam_rule(data: &ElementData<'_>) -> Option<Vec<([f64; 3], f64)>> {
    if data.element.etype != ElementType::C3D20R {
        return None;
    }
    if !matches!(data.section, Section::Beam { .. }) {
        return None;
    }
    let props = beam_props(data).ok()?;
    let scheme = ccx_beam::section_scheme(&ElementType::B32R, &props).ok()?;
    let (s1, s2) = beam_section_scales(props.geometry);
    Some(
        scheme
            .into_iter()
            .map(|point| {
                (
                    // `section_scheme` stores the physical local offsets
                    // `[s1·ζ, -s2·η]`; invert them to the natural brick
                    // coordinates used by the isoparametric expansion.
                    [point.axial, -point.offset[1] / s2, point.offset[0] / s1],
                    point.weight / (s1 * s2),
                )
            })
            .collect(),
    )
}

/// `section_scales` of `ccx-beam` (natural-to-physical section half-widths).
fn beam_section_scales(geometry: BeamGeometry) -> (f64, f64) {
    match geometry {
        BeamGeometry::Rectangular { width, height } => (0.5 * width, 0.5 * height),
        BeamGeometry::Elliptical { width, height } => (
            0.5 * width / std::f64::consts::SQRT_2,
            0.5 * height / std::f64::consts::SQRT_2,
        ),
        BeamGeometry::Pipe { outer, .. } => (outer, outer),
        BeamGeometry::Box { width, height, .. } => (0.5 * width, 0.5 * height),
        BeamGeometry::Derived => (1.0, 1.0),
    }
}

/// One evaluated `C3D20` point: Jacobian determinant, strain-displacement
/// operator, shape functions and physical position.
struct Hex20Point {
    det: f64,
    b: Vec<f64>,
    n: [f64; 20],
    x: [f64; 3],
}

fn hex20_point(
    coords: &[[f64; 3]],
    xi: f64,
    eta: f64,
    zeta: f64,
) -> Result<Hex20Point, SolveError> {
    let values = ccx_fem::shape_functions(ShapeKind::Hex20, xi, eta, zeta);
    let nnode = values.n.len();
    if nnode != 20 || coords.len() != nnode {
        return Err(SolveError::Fem(format!(
            "C3D20R beam point needs 20 nodes, got {}",
            coords.len()
        )));
    }
    let mut j = [[0.0; 3]; 3];
    for (a, x) in coords.iter().enumerate() {
        let d = values.d[a];
        for i in 0..3 {
            for k in 0..3 {
                j[i][k] += x[i] * d[k];
            }
        }
    }
    let det = det3(j);
    if !det.is_finite() || det <= 0.0 {
        return Err(SolveError::Fem(format!(
            "bad Jacobian determinant {det} in expanded beam"
        )));
    }
    let inverse =
        inv3(j).ok_or_else(|| SolveError::Fem("singular expanded-beam Jacobian".into()))?;
    let ndof = nnode * 3;
    let mut b = vec![0.0; 6 * ndof];
    for (a, d) in values.d.iter().enumerate() {
        let dx = d[0] * inverse[0][0] + d[1] * inverse[1][0] + d[2] * inverse[2][0];
        let dy = d[0] * inverse[0][1] + d[1] * inverse[1][1] + d[2] * inverse[2][1];
        let dz = d[0] * inverse[0][2] + d[1] * inverse[1][2] + d[2] * inverse[2][2];
        let c = a * 3;
        b[c] = dx;
        b[ndof + c + 1] = dy;
        b[2 * ndof + c + 2] = dz;
        b[3 * ndof + c] = dy;
        b[3 * ndof + c + 1] = dx;
        b[4 * ndof + c] = dz;
        b[4 * ndof + c + 2] = dx;
        b[5 * ndof + c + 1] = dz;
        b[5 * ndof + c + 2] = dy;
    }
    let mut n = [0.0; 20];
    n.copy_from_slice(&values.n);
    let mut x = [0.0; 3];
    for (a, node) in coords.iter().enumerate() {
        for i in 0..3 {
            x[i] += n[a] * node[i];
        }
    }
    Ok(Hex20Point { det, b, n, x })
}

fn expanded_layered_shell(model: &Model, data: &ElementData<'_>) -> Option<(f64, Vec<[f64; 3]>)> {
    if data.element.etype != ElementType::C3D20R {
        return None;
    }
    let index = model.element_map.get(&data.element.id).copied()?;
    let origin = model.expansion_origins.get(&index)?;
    if origin.provenance != ccx_model::ExpansionProvenance::Shell || origin.thickness <= 0.0 {
        return None;
    }
    let layers = model
        .expansion_origins
        .values()
        .filter(|other| {
            other.provenance == ccx_model::ExpansionProvenance::Shell
                && other.source_element == origin.source_element
                && other.thickness > 0.0
        })
        .count();
    if layers <= 1 {
        return None;
    }
    let count = ccx_fem::expanded_source_nodes(&data.element.etype)?;
    let normal = origin.normal.unwrap_or([0.0, 0.0, 1.0]);
    Some((origin.thickness, vec![normal; count]))
}

/// Stiffness of a composite-shell source element recovered as one
/// `C3D20RLC` brick instead of one independent brick per layer.
///
/// `../src/gen3dfrom2d.f` / `changekon.f` expand a composite shell into a
/// single 20-node brick; `e_c3d.f` then integrates 8 points per layer through
/// that one brick (material and layer-local `ze` remapped into the total
/// thickness).  `ccx-expand` instead creates one brick per layer, which
/// approximates the through-thickness interpolation with a different
/// serendipity mesh.  The solver appends one synthetic brick per composite
/// source element (marked by a negative origin thickness) whose stiffness is
/// this source-faithful single-brick sum; the layer bricks then carry zero
/// stiffness so their results (8 IP per layer from `l_results`) are still
/// recovered without changing the expanded model seen by the writers.
fn expanded_composite_shell_stiffness(
    model: &Model,
    data: &ElementData<'_>,
    out: &mut Vec<f64>,
) -> Result<bool, SolveError> {
    let index = model.element_map.get(&data.element.id).copied();
    let Some(index) = index else {
        return Ok(false);
    };
    let Some(origin) = model.expansion_origins.get(&index) else {
        return Ok(false);
    };
    if origin.provenance != ccx_model::ExpansionProvenance::Shell {
        return Ok(false);
    }
    if origin.thickness < 0.0 {
        *out = composite_single_brick_stiffness(model, origin.source_element, data)?;
        return Ok(true);
    }
    if origin.thickness <= 0.0 {
        return Ok(false);
    }
    let synthetic = model.expansion_origins.values().any(|other| {
        other.provenance == ccx_model::ExpansionProvenance::Shell
            && other.source_element == origin.source_element
            && other.thickness < 0.0
    });
    if synthetic {
        let ndof = data.coords.len() * 3;
        out.clear();
        out.resize(ndof * ndof, 0.0);
        return Ok(true);
    }
    Ok(false)
}

fn composite_single_brick_stiffness(
    model: &Model,
    source_element: usize,
    data: &ElementData<'_>,
) -> Result<Vec<f64>, SolveError> {
    if data.element.etype != ElementType::C3D20R || data.coords.len() != 20 {
        return Err(data.unsupported());
    }
    let mut layers: Vec<usize> = model
        .expansion_origins
        .iter()
        .filter_map(|(&slot, origin)| {
            (origin.provenance == ccx_model::ExpansionProvenance::Shell
                && origin.source_element == source_element
                && origin.thickness > 0.0
                && model.elements.get(slot).is_some())
            .then_some(slot)
        })
        .collect();
    layers.sort_unstable();
    if layers.is_empty() {
        return Err(data.unsupported());
    }
    let ndof = 60usize;
    let mut k = vec![0.0; ndof * ndof];
    let mut total = 0.0;
    for &slot in &layers {
        total += model
            .expansion_origins
            .get(&slot)
            .map_or(0.0, |origin| origin.thickness);
    }
    if !(total.is_finite() && total > 0.0) {
        return Err(data.unsupported());
    }
    let gp = 1.0 / 3.0_f64.sqrt();
    let in_plane = [(-gp, -gp), (gp, -gp), (-gp, gp), (gp, gp)];
    let mut accumulated = 0.0;
    let mut db = vec![0.0; 6 * ndof];
    for &slot in &layers {
        let layer_thickness = model
            .expansion_origins
            .get(&slot)
            .map_or(0.0, |origin| origin.thickness);
        let dlayer = accumulated;
        accumulated += layer_thickness;
        let section_index = model.section_of(slot).ok_or(SolveError::MissingSection {
            element: data.element.id,
        })?;
        let ccx_model::Section::Solid {
            material,
            orientation,
            ..
        } = &model.sections[section_index]
        else {
            return Err(data.unsupported());
        };
        let material = model
            .materials
            .get(*material)
            .ok_or(SolveError::MissingSection {
                element: data.element.id,
            })?;
        let orientation = orientation.and_then(|idx| model.orientations.get(idx));
        let d = ccx_fem::d6_oriented(material, orientation)
            .map_err(|error| SolveError::Fem(error.to_string()))?;
        for &(xi, eta) in &in_plane {
            for z_local in [-gp, gp] {
                let zeta = -1.0 + 2.0 * (dlayer + (z_local + 1.0) * 0.5 * layer_thickness) / total;
                let evaluated = hex20_point(&data.coords, xi, eta, zeta)?;
                let weight = layer_thickness / total;
                let scale = weight * evaluated.det;
                if scale == 0.0 {
                    continue;
                }
                db.fill(0.0);
                for row in 0..6 {
                    for column in 0..ndof {
                        let mut value = 0.0;
                        for m in 0..6 {
                            value += d[row][m] * evaluated.b[m * ndof + column];
                        }
                        db[row * ndof + column] = value;
                    }
                }
                for a in 0..ndof {
                    for b in a..ndof {
                        let mut value = 0.0;
                        for row in 0..6 {
                            value += evaluated.b[row * ndof + a] * db[row * ndof + b];
                        }
                        let value = value * scale;
                        k[a * ndof + b] += value;
                        if b != a {
                            k[b * ndof + a] += value;
                        }
                    }
                }
            }
        }
    }
    Ok(k)
}

fn expanded_layered_shell_results(
    model: &Model,
    data: &ElementData<'_>,
    u_local: &[f64],
) -> Result<Option<Vec<IntegrationPointResult>>, SolveError> {
    let Some((thickness, normals)) = expanded_layered_shell(model, data) else {
        return Ok(None);
    };
    let ctx = ElementContext {
        etype: data.element.etype.clone(),
        coords: &data.coords,
        material: data.material(),
        thickness: solid_thickness(data.section),
        orientation: None,
    };
    let expanded = ccx_fem::ExpandedContext {
        kind: ccx_fem::ExpandedKind::LayeredShell,
        thickness,
        normals: Some(&normals),
        nodal_thickness: None,
    };
    let points =
        ccx_fem::l_results(&ctx, &expanded, u_local).map_err(|e| SolveError::Fem(e.to_string()))?;
    Ok(Some(points))
}

/// True when a solver-inserted synthetic full-thickness composite brick owns
/// the stiffness of this source element.
fn is_synthetic_composite_brick(model: &Model, data: &ElementData<'_>) -> bool {
    model
        .element_map
        .get(&data.element.id)
        .and_then(|index| model.expansion_origins.get(index))
        .is_some_and(|origin| {
            origin.provenance == ccx_model::ExpansionProvenance::Shell && origin.thickness < 0.0
        })
}

fn expanded_beam_stiffness(data: &ElementData<'_>, out: &mut Vec<f64>) -> Result<bool, SolveError> {
    let Some(rule) = expanded_beam_rule(data) else {
        return Ok(false);
    };
    let d = ccx_fem::d6_oriented(data.material(), None)
        .map_err(|error| SolveError::Fem(error.to_string()))?;
    let ndof = data.coords.len() * 3;
    let mut k = vec![0.0; ndof * ndof];
    for (point, weight) in rule {
        let evaluated = hex20_point(&data.coords, point[0], point[1], point[2])?;
        let scale = weight * evaluated.det;
        if scale == 0.0 {
            continue;
        }
        // k += w·det·Bᵀ·D·B.  `db` holds D·B (6 × ndof).
        let mut db = vec![0.0; 6 * ndof];
        for row in 0..6 {
            for column in 0..ndof {
                let mut value = 0.0;
                for m in 0..6 {
                    value += d[row][m] * evaluated.b[m * ndof + column];
                }
                db[row * ndof + column] = value;
            }
        }
        for a in 0..ndof {
            for b in a..ndof {
                let mut value = 0.0;
                for row in 0..6 {
                    value += evaluated.b[row * ndof + a] * db[row * ndof + b];
                }
                let value = value * scale;
                k[a * ndof + b] += value;
                if a != b {
                    k[b * ndof + a] += value;
                }
            }
        }
    }
    *out = k;
    Ok(true)
}

fn expanded_beam_mass(data: &ElementData<'_>) -> Result<Option<Vec<f64>>, SolveError> {
    let Some(rule) = expanded_beam_rule(data) else {
        return Ok(None);
    };
    let density = data.material().density.unwrap_or(0.0);
    if !density.is_finite() || density < 0.0 {
        return Err(SolveError::Fem(format!("invalid density {density}")));
    }
    let ndof = data.coords.len() * 3;
    let mut mass = vec![0.0; ndof * ndof];
    if density == 0.0 {
        return Ok(Some(mass));
    }
    for (point, weight) in rule {
        let evaluated = hex20_point(&data.coords, point[0], point[1], point[2])?;
        let scale = density * weight * evaluated.det;
        for a in 0..data.coords.len() {
            for b in a..data.coords.len() {
                let value = scale * evaluated.n[a] * evaluated.n[b];
                for i in 0..3 {
                    let row = a * 3 + i;
                    let column = b * 3 + i;
                    mass[row * ndof + column] += value;
                    if row != column {
                        mass[column * ndof + row] += value;
                    }
                }
            }
        }
    }
    Ok(Some(mass))
}

fn expanded_beam_results(
    data: &ElementData<'_>,
    u_local: &[f64],
) -> Result<Option<Vec<IntegrationPointResult>>, SolveError> {
    let Some(rule) = expanded_beam_rule(data) else {
        return Ok(None);
    };
    let ndof = data.coords.len() * 3;
    if u_local.len() != ndof {
        return Err(SolveError::Fem(format!(
            "local displacement vector has {} entries, expected {ndof}",
            u_local.len()
        )));
    }
    let d = ccx_fem::d6_oriented(data.material(), None)
        .map_err(|error| SolveError::Fem(error.to_string()))?;
    let mut out = Vec::with_capacity(rule.len());
    for (point, _weight) in rule {
        let evaluated = hex20_point(&data.coords, point[0], point[1], point[2])?;
        let mut strain = [0.0; 6];
        for (row, value) in strain.iter_mut().enumerate() {
            let mut sum = 0.0;
            for column in 0..ndof {
                sum += evaluated.b[row * ndof + column] * u_local[column];
            }
            *value = sum;
        }
        let stress = ccx_fem::mul_d6(&d, &strain);
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(strain, stress)| strain * stress)
                .sum::<f64>();
        out.push(IntegrationPointResult {
            point: evaluated.x,
            strain,
            stress,
            energy,
        });
    }
    Ok(Some(out))
}

// ---------------------------------------------------------------------------
// Stiffness
// ---------------------------------------------------------------------------

/// Element stiffness matrix (`n × n`, row-major, node-major / dof-minor).
pub fn element_stiffness(model: &Model, index: usize) -> Result<Vec<f64>, SolveError> {
    let mut out = Vec::new();
    element_stiffness_into(model, index, &mut out)?;
    Ok(out)
}

/// Fill a caller-owned buffer with the stiffness matrix of one element.
///
/// The continuum/truss hot path writes directly through
/// [`ccx_fem::element_stiffness_into`] and reuses the buffer across elements;
/// the remaining families return their matrix through the same buffer.  This
/// is the allocation-free path used by [`crate::assemble_stiffness`].  The
/// result is identical to [`element_stiffness`].
pub fn element_stiffness_into(
    model: &Model,
    index: usize,
    out: &mut Vec<f64>,
) -> Result<(), SolveError> {
    let data = ElementData::new(model, index)?;
    element_stiffness_data(model, &data, out)
}

/// [`element_stiffness_into`] using a section index resolved once by the
/// caller (`assemble_stiffness` builds the map for the whole model).
pub(crate) fn element_stiffness_into_with_section(
    model: &Model,
    index: usize,
    section: usize,
    out: &mut Vec<f64>,
) -> Result<(), SolveError> {
    let data = ElementData::with_section(model, index, section)?;
    element_stiffness_data(model, &data, out)
}

/// `*ORIENTATION` of a section (local material axes for anisotropic elasticity).
fn material_orientation<'a>(
    model: &'a Model,
    section: &Section,
) -> Option<&'a ccx_model::Orientation> {
    let index = match section {
        Section::Solid { orientation, .. }
        | Section::Shell { orientation, .. }
        | Section::Membrane { orientation, .. }
        | Section::Beam { orientation, .. } => *orientation,
        _ => None,
    }?;
    model.orientations.get(index)
}

fn element_stiffness_data(
    model: &Model,
    data: &ElementData<'_>,
    out: &mut Vec<f64>,
) -> Result<(), SolveError> {
    if let ElementType::Unsupported(kind) = &data.element.etype {
        if let Some(matrix) = builtin_user_stiffness(data)? {
            *out = matrix;
        } else {
            *out = user_element_stiffness(model, data, kind)?;
        }
        return Ok(());
    }
    if !is_supported(&data.element.etype) {
        return Err(data.unsupported());
    }
    if expanded_beam_stiffness(data, out)? {
        return Ok(());
    }
    if expanded_composite_shell_stiffness(model, data, out)? {
        return Ok(());
    }
    let etype = &data.element.etype;
    match etype.family() {
        ElementFamily::Solid3D | ElementFamily::PlaneStress | ElementFamily::PlaneStrain => {
            let ctx = ElementContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
                orientation: material_orientation(model, data.section),
            };
            ccx_fem::element_stiffness_into(&ctx, out).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Truss => match etype {
            ElementType::T3D3 => {
                let material = data.require_material()?;
                let young = young_modulus(material)?;
                let area = check_area(solid_thickness(data.section), data)?;
                *out = ccx_elements2::truss3_stiffness(&data.coords, area, young)
                    .map_err(|e| SolveError::Fem(e.to_string()))?;
                Ok(())
            }
            _ => {
                let ctx = ElementContext {
                    etype: etype.clone(),
                    coords: &data.coords,
                    material: data.material(),
                    thickness: solid_thickness(data.section),
                    orientation: None,
                };
                ccx_fem::element_stiffness_into(&ctx, out)
                    .map_err(|e| SolveError::Fem(e.to_string()))
            }
        },
        ElementFamily::Axisymmetric => {
            let coords = axisym_coords(data);
            let ctx = ccx_elements2::AxisymContext {
                etype: etype.clone(),
                coords: &coords,
                material: data.material(),
            };
            *out = ccx_elements2::axisym_stiffness(&ctx)
                .map_err(|e| SolveError::Fem(e.to_string()))?;
            Ok(())
        }
        ElementFamily::Membrane => {
            let ctx = ccx_elements2::MembraneContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
            };
            *out = ccx_elements2::membrane_stiffness(&ctx)
                .map_err(|e| SolveError::Fem(e.to_string()))?;
            Ok(())
        }
        ElementFamily::Beam => {
            let props = beam_props(data)?;
            let ctx = beam_context(model, data, &props);
            *out = ccx_beam::stiffness(&ctx).map_err(|e| SolveError::Fem(e.to_string()))?;
            Ok(())
        }
        ElementFamily::Shell => {
            let material = shell_material(model, data);
            let (nodal, base) = match data.section {
                Section::Shell {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                Section::Membrane {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                _ => (false, 1.0),
            };
            let thickness = shell_thickness(model, data, nodal, base);
            let section_data = shell_section_data(model, data);
            let ctx = shell_context(model, data, &material, thickness);
            let normal = shell_normal(model, data.element);
            *out = match &section_data {
                Some(section) => {
                    ccx_shell::stiffness_with_section_and_normal(&ctx, &section.section(), normal)
                }
                _ => ccx_shell::stiffness(&ctx),
            }
            .map_err(|e| SolveError::Fem(e.to_string()))?;
            Ok(())
        }
        ElementFamily::Point => {
            *out = point_stiffness(model, data)?;
            Ok(())
        }
        ElementFamily::Fluid => Err(data.unsupported()),
    }
}

fn point_stiffness(model: &Model, data: &ElementData<'_>) -> Result<Vec<f64>, SolveError> {
    match data.element.etype {
        ElementType::SPRING1 | ElementType::SPRING2 | ElementType::SPRINGA => {
            let kind = spring_kind(&data.element.etype);
            let (value, dof) = discrete_spring(data)?;
            let dof = if kind == ccx_elements3::SpringKind::SpringA {
                None
            } else {
                // `Section::Discrete::dof` is 0-based; the element crate uses
                // CalculiX's 1-based dof number.
                dof.map(|d| d + 1)
            };
            ccx_elements3::spring_stiffness(kind, &data.coords, value, dof)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementType::MASS => {
            let _ = model;
            let node_count = data.element.nodes.len();
            Ok(vec![0.0; 9 * node_count * node_count])
        }
        ElementType::DASHPOTA => {
            let node_count = data.element.nodes.len();
            Ok(vec![0.0; 9 * node_count * node_count])
        }
        ElementType::GAPUNI => {
            let (_, direction, stiffness, _) = gap_parameters(model, data)?;
            ccx_elements2::gap_stiffness(&data.coords, stiffness, direction)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        _ => Err(data.unsupported()),
    }
}

fn spring_kind(etype: &ElementType) -> ccx_elements3::SpringKind {
    match etype {
        ElementType::SPRING1 => ccx_elements3::SpringKind::Spring1,
        ElementType::SPRING2 => ccx_elements3::SpringKind::Spring2,
        _ => ccx_elements3::SpringKind::SpringA,
    }
}

fn discrete_spring(data: &ElementData<'_>) -> Result<(f64, Option<usize>), SolveError> {
    match data.section {
        Section::Discrete {
            kind: ccx_model::DiscreteKind::Spring,
            value,
            dof,
            ..
        } => Ok((*value, *dof)),
        Section::User { constants, .. } => constants
            .first()
            .copied()
            .map(|value| (value, None))
            .ok_or_else(|| data.invalid_section("user spring without constants")),
        Section::Solid { thickness, .. } => Ok((thickness.unwrap_or(1.0), None)),
        _ => Err(data.invalid_section("a spring element needs *SPRING with a stiffness value")),
    }
}

/// `(clearance, direction, stiffness, force_at_infinity)` of a `GAPUNI`
/// element.
///
/// The data come from the `*GAP, ELSET=` block (`../src/gaps.f`).  A single
/// data line applies to every element of the set; otherwise the entries are
/// in element order, exactly as the Fortran assigns `elcon` per element.
/// [`gap_parameters`] for an element index (used by the nonlinear driver).
pub(crate) fn gap_element_parameters(
    model: &Model,
    index: usize,
) -> Result<(f64, [f64; 3], f64, f64), SolveError> {
    let element = model
        .elements
        .get(index)
        .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
    let coords: Vec<[f64; 3]> = element
        .nodes
        .iter()
        .map(|&node| model.nodes[node].x)
        .collect();
    if let Some(entry) = model.gaps.iter().find_map(|definition| {
        let position = definition
            .elements
            .iter()
            .position(|&element| element == index)?;
        if definition.entries.len() == definition.elements.len() {
            definition.entries.get(position)
        } else {
            definition.entries.first()
        }
    }) {
        let direction = if entry.normal.iter().all(|value| *value == 0.0) {
            node_direction(&coords).ok_or_else(|| SolveError::InvalidSection {
                element: element.id,
                detail: "GAPUNI with coincident nodes needs an explicit direction".to_string(),
            })?
        } else {
            entry.normal
        };
        return Ok((
            entry.clearance,
            direction,
            entry.spring_constant,
            entry.infinite_clearance_force,
        ));
    }
    let data = ElementData::new(model, index)?;
    gap_parameters(model, &data)
}

fn gap_parameters(
    model: &Model,
    data: &ElementData<'_>,
) -> Result<(f64, [f64; 3], f64, f64), SolveError> {
    let Some(index) = model.element_map.get(&data.element.id).copied() else {
        return Err(data.invalid_section("GAPUNI element is not indexed by the model"));
    };
    for definition in &model.gaps {
        let Some(position) = definition
            .elements
            .iter()
            .position(|&element| element == index)
        else {
            continue;
        };
        let entry = if definition.entries.len() == definition.elements.len() {
            definition.entries.get(position)
        } else {
            definition.entries.first()
        };
        if let Some(entry) = entry {
            let direction = if entry.normal.iter().all(|value| *value == 0.0) {
                node_direction(&data.coords).ok_or_else(|| {
                    data.invalid_section("GAPUNI with coincident nodes needs an explicit direction")
                })?
            } else {
                entry.normal
            };
            return Ok((
                entry.clearance,
                direction,
                entry.spring_constant,
                entry.infinite_clearance_force,
            ));
        }
    }
    // Backwards-compatible fallbacks for decks that supplied the gap law
    // through `*SPRING`/`*USER SECTION` instead of `*GAP`.
    match data.section {
        Section::Discrete {
            kind: ccx_model::DiscreteKind::Spring,
            value,
            dof,
            ..
        } => {
            let direction = match dof {
                Some(0) => [1.0, 0.0, 0.0],
                Some(1) => [0.0, 1.0, 0.0],
                Some(2) => [0.0, 0.0, 1.0],
                _ => node_direction(&data.coords).ok_or_else(|| {
                    data.invalid_section("GAPUNI with coincident nodes needs an explicit direction")
                })?,
            };
            Ok((0.0, direction, *value, 1.0e-3))
        }
        Section::User { constants, .. } => {
            let stiffness = constants.first().copied().unwrap_or(0.0);
            let direction = if constants.len() >= 5 {
                [constants[2], constants[3], constants[4]]
            } else {
                node_direction(&data.coords).ok_or_else(|| {
                    data.invalid_section("GAPUNI with coincident nodes needs a direction")
                })?
            };
            Ok((0.0, direction, stiffness, 1.0e-3))
        }
        _ => Err(SolveError::InvalidSection {
            element: data.element.id,
            detail: "GAPUNI has no *GAP, *SPRING or *USER SECTION data".to_string(),
        }),
    }
}

fn node_direction(coords: &[[f64; 3]]) -> Option<[f64; 3]> {
    if coords.len() < 2 {
        return None;
    }
    let d = [
        coords[1][0] - coords[0][0],
        coords[1][1] - coords[0][1],
        coords[1][2] - coords[0][2],
    ];
    let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    (n > f64::MIN_POSITIVE).then(|| [d[0] / n, d[1] / n, d[2] / n])
}

fn young_modulus(material: &Material) -> Result<f64, SolveError> {
    let elastic = material
        .elastic
        .as_ref()
        .ok_or_else(|| SolveError::Fem(format!("material '{}' has no *ELASTIC", material.name)))?;
    if elastic.kind != ccx_model::ElasticType::Isotropic {
        return Err(SolveError::Fem(format!(
            "material '{}' is not isotropic",
            material.name
        )));
    }
    if !elastic.young.is_finite() || elastic.young <= 0.0 {
        return Err(SolveError::Fem(format!(
            "material '{}' has invalid Young modulus {}",
            material.name, elastic.young
        )));
    }
    Ok(elastic.young)
}

fn check_area(area: f64, data: &ElementData<'_>) -> Result<f64, SolveError> {
    if area.is_finite() && area > 0.0 {
        Ok(area)
    } else {
        Err(data.invalid_section(format!("truss area must be positive, got {area}")))
    }
}

// ---------------------------------------------------------------------------
// Mass
// ---------------------------------------------------------------------------

/// Dofs per node of an element **as numbered for the current model**.
///
/// `MASS` is the exception to the usual maximum rule: CalculiX's
/// `mastruct.c` does not create active dofs for `MASS` elements (only the
/// `nactdof` of the surrounding elements are used).  A mass on a node of an
/// axisymmetric model therefore has two dofs, not three.  Return the active
/// count of the node for such an element, capped at the element's nominal
/// three dofs.
pub(crate) fn active_dofs_per_node(
    model: &Model,
    dofmap: &crate::DofMap,
    element: &Element,
) -> usize {
    let nominal = element_dofs_per_node(model, element);
    if element.etype == ElementType::MASS
        && let Some(&node) = element.nodes.first()
    {
        return dofmap.node_dof_count(node).min(nominal);
    }
    nominal
}

/// Element mass matrix (`n × n`, same ordering as the stiffness).
///
/// Elements without inertia return a zero matrix; a missing density is *not*
/// an error here (a massless model is reported by the frequency driver).
pub fn element_mass(model: &Model, index: usize) -> Result<Vec<f64>, SolveError> {
    let element = model
        .elements
        .get(index)
        .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
    let section_index = model
        .section_of(index)
        .ok_or(SolveError::MissingSection {
            element: element.id,
        })?;
    element_mass_with_section(model, index, section_index)
}

/// [`element_mass`] using a precomputed section index.
pub(crate) fn element_mass_with_section(
    model: &Model,
    index: usize,
    section_index: usize,
) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::with_section(model, index, section_index)?;
    if let ElementType::Unsupported(kind) = &data.element.etype {
        let dofs = element_dofs_per_node(model, data.element);
        if dofs == 0 {
            return Err(SolveError::UnsupportedElement {
                element: data.element.id,
                etype: kind.clone(),
            });
        }
        let size = data.element.nodes.len() * dofs;
        if let Some(matrix) = builtin_user_mass(&data, size)? {
            return Ok(matrix);
        }
        // `*MATRIX ASSEMBLE` with MASSFILE: constants = K triangle + M triangle.
        let entries = size * (size + 1) / 2;
        if let Section::User { constants, .. } = data.section
            && constants.len() == 2 * entries
        {
            let mass = &constants[entries..];
            let mut matrix = vec![0.0; size * size];
            let mut index = 0;
            for row in 0..size {
                for column in row..size {
                    let value = mass[index];
                    index += 1;
                    matrix[row * size + column] = value;
                    matrix[column * size + row] = value;
                }
            }
            return Ok(matrix);
        }
        return Ok(vec![0.0; size * size]);
    }
    if !is_supported(&data.element.etype) {
        return Err(data.unsupported());
    }
    if let Some(mass) = expanded_beam_mass(&data)? {
        return Ok(mass);
    }
    let etype = &data.element.etype;
    match etype.family() {
        ElementFamily::Solid3D
        | ElementFamily::PlaneStress
        | ElementFamily::PlaneStrain
        | ElementFamily::Truss => match etype {
            ElementType::T3D3 => {
                let rho = data.material().density.unwrap_or(0.0);
                if !rho.is_finite() || rho < 0.0 {
                    return Err(SolveError::Fem(format!("invalid density {rho}")));
                }
                let area = check_area(solid_thickness(data.section), &data)?;
                truss3_mass(&data.coords, area, rho)
            }
            _ => {
                let ctx = ElementContext {
                    etype: etype.clone(),
                    coords: &data.coords,
                    material: data.material(),
                    thickness: solid_thickness(data.section),
                    orientation: None,
                };
                Ok(ccx_fem::element_mass(&ctx).map_err(|e| SolveError::Fem(e.to_string()))?)
            }
        },
        ElementFamily::Axisymmetric => {
            let coords = axisym_coords(&data);
            let ctx = ccx_elements2::AxisymContext {
                etype: etype.clone(),
                coords: &coords,
                material: data.material(),
            };
            ccx_elements2::axisym_mass(&ctx).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Membrane => {
            let ctx = ccx_elements2::MembraneContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
            };
            ccx_elements2::membrane_mass(&ctx).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Beam => {
            let props = beam_props(&data)?;
            let ctx = beam_context(model, &data, &props);
            match ccx_beam::mass(&ctx) {
                Ok(mass) => Ok(mass),
                // `ccx-beam` reports a missing density as an error; treat it
                // like every other family (massless) so that assembling the
                // mass matrix never depends on density for solvability.
                Err(ccx_beam::BeamError::MissingDensity { .. }) => {
                    Ok(vec![0.0; 36 * data.element.nodes.len().pow(2)])
                }
                Err(error) => Err(SolveError::Fem(error.to_string())),
            }
        }
        ElementFamily::Shell => {
            let material = shell_material(model, &data);
            let (nodal, base) = match data.section {
                Section::Shell {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                Section::Membrane {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                _ => (false, 1.0),
            };
            let thickness = shell_thickness(model, &data, nodal, base);
            let section_data = shell_section_data(model, &data);
            let ctx = shell_context(model, &data, &material, thickness);
            match &section_data {
                Some(section) => ccx_shell::mass_with_section(&ctx, &section.section())
                    .map_err(|e| SolveError::Fem(e.to_string())),
                None => ccx_shell::mass(&ctx).map_err(|e| SolveError::Fem(e.to_string())),
            }
        }
        ElementFamily::Point => match etype {
            ElementType::MASS => {
                let (value, _) = discrete_mass(&data)?;
                let value = axisymmetric_mass_scale(model, value);
                ccx_elements3::mass_matrix(1, value, None)
                    .map_err(|e| SolveError::Fem(e.to_string()))
            }
            ElementType::SPRING1 => Ok(vec![0.0; 9]),
            ElementType::SPRING2 | ElementType::SPRINGA | ElementType::DASHPOTA => {
                Ok(vec![0.0; 36])
            }
            ElementType::GAPUNI => Ok(vec![0.0; 36]),
            _ => Err(data.unsupported()),
        },
        ElementFamily::Fluid => Err(data.unsupported()),
    }
}

/// Damping matrix of an element (currently only `DASHPOTA`).
pub fn element_damping(model: &Model, index: usize) -> Result<Vec<f64>, SolveError> {
    let element = model
        .elements
        .get(index)
        .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
    let section_index = model
        .section_of(index)
        .ok_or(SolveError::MissingSection {
            element: element.id,
        })?;
    element_damping_with_section(model, index, section_index)
}

/// [`element_damping`] using a precomputed section index.
pub(crate) fn element_damping_with_section(
    model: &Model,
    index: usize,
    section_index: usize,
) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::with_section(model, index, section_index)?;
    if data.element.etype != ElementType::DASHPOTA {
        let n = element_dofs_per_node(model, data.element);
        return Ok(vec![0.0; n * n]);
    }
    let value = match data.section {
        Section::Discrete { value, .. } => *value,
        Section::User { constants, .. } => constants.first().copied().unwrap_or(0.0),
        _ => return Err(data.invalid_section("a DASHPOTA element needs *DASHPOT")),
    };
    ccx_elements3::dashpot_matrix(ccx_elements3::DashpotKind::DashpotA, &data.coords, value)
        .map_err(|e| SolveError::Fem(e.to_string()))
}

/// `masss.f` divides `*MASS` by 180 for axisymmetric structures.  The
/// reference deck `mass3` (`CAX8R` + `MASS`) reproduces the un-scaled value,
/// so this port keeps the deck value; the distinction is documented here
/// because `ccx-model` does not retain the `iaxial` flag that `masss.f` uses.
fn axisymmetric_mass_scale(_model: &Model, value: f64) -> f64 {
    value
}

fn discrete_mass(data: &ElementData<'_>) -> Result<(f64, Option<[f64; 3]>), SolveError> {
    match data.section {
        Section::Discrete {
            kind: ccx_model::DiscreteKind::Mass,
            value,
            ..
        } => Ok((*value, None)),
        Section::User { constants, .. } => constants
            .first()
            .copied()
            .map(|value| (value, None))
            .ok_or_else(|| data.invalid_section("MASS element without a mass value")),
        _ => Err(data.invalid_section("a MASS element needs *MASS with a mass value")),
    }
}

/// Consistent mass matrix of a three-node quadratic bar.
///
/// `coords3` is in CalculiX order `[end1, midside, end2]`; the shape
/// functions of [`ccx_fem::shape::line_shape`] are in `[end1, end2,
/// midside]` order, hence the `order` permutation (the same one used by
/// [`ccx_elements2::truss3_stiffness`]).
fn truss3_mass(coords: &[[f64; 3]], area: f64, density: f64) -> Result<Vec<f64>, SolveError> {
    if coords.len() != 3 {
        return Err(SolveError::Fem(format!(
            "T3D3 expects 3 nodes, got {}",
            coords.len()
        )));
    }
    let ndof = 9;
    let mut m = vec![0.0; ndof * ndof];
    if density == 0.0 {
        return Ok(m);
    }
    let order = [0usize, 2, 1];
    for q in ccx_fem::quadrature::line(3) {
        let (shape, dshape) = ccx_fem::shape::line_shape(3, q.point[0]);
        let mut n = [0.0; 3];
        let mut dn = [0.0; 3];
        for (a, &src) in order.iter().enumerate() {
            n[a] = shape[src];
            dn[a] = dshape[src];
        }
        let mut dx = [0.0; 3];
        for a in 0..3 {
            for i in 0..3 {
                dx[i] += dn[a] * coords[a][i];
            }
        }
        let ds = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
        if !ds.is_finite() || ds <= 0.0 {
            return Err(SolveError::Fem("degenerate T3D3 geometry".to_string()));
        }
        let w = density * area * q.weight * ds;
        for a in 0..3 {
            for b in 0..3 {
                let v = w * n[a] * n[b];
                for i in 0..3 {
                    m[(3 * a + i) * ndof + 3 * b + i] += v;
                }
            }
        }
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------

/// Strain, stress and energy at every integration point of one element.
pub fn element_results(
    model: &Model,
    index: usize,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, SolveError> {
    let element = model
        .elements
        .get(index)
        .ok_or_else(|| SolveError::InvalidLoad(format!("unknown element index {index}")))?;
    let section_index = model
        .section_of(index)
        .ok_or(SolveError::MissingSection {
            element: element.id,
        })?;
    element_results_with_section(model, index, section_index, u_local)
}

/// [`element_results`] using a precomputed section index (the result loop
/// resolves the section table once for the whole model).
pub(crate) fn element_results_with_section(
    model: &Model,
    index: usize,
    section_index: usize,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, SolveError> {
    let data = ElementData::with_section(model, index, section_index)?;
    if let ElementType::Unsupported(kind) = &data.element.etype {
        let dofs = element_dofs_per_node(model, data.element);
        if dofs == 0 {
            return Err(SolveError::UnsupportedElement {
                element: data.element.id,
                etype: kind.clone(),
            });
        }
        if let Some(points) = builtin_user_results(&data, u_local)? {
            return Ok(points);
        }
        return Ok(Vec::new());
    }
    if !is_supported(&data.element.etype) {
        return Err(data.unsupported());
    }
    if let Some(points) = expanded_beam_results(&data, u_local)? {
        return Ok(points);
    }
    if is_synthetic_composite_brick(model, &data) {
        return Ok(Vec::new());
    }
    if let Some(points) = expanded_layered_shell_results(model, &data, u_local)? {
        return Ok(points);
    }
    let etype = &data.element.etype;
    match etype.family() {
        ElementFamily::Solid3D
        | ElementFamily::PlaneStress
        | ElementFamily::PlaneStrain
        | ElementFamily::Truss => match etype {
            ElementType::T3D3 => truss3_results(&data, u_local),
            _ => {
                let ctx = ElementContext {
                    etype: etype.clone(),
                    coords: &data.coords,
                    material: data.material(),
                    thickness: solid_thickness(data.section),
                    orientation: material_orientation(model, data.section),
                };
                ccx_fem::element_results(&ctx, u_local).map_err(|e| SolveError::Fem(e.to_string()))
            }
        },
        ElementFamily::Axisymmetric => {
            let coords = axisym_coords(&data);
            let ctx = ccx_elements2::AxisymContext {
                etype: etype.clone(),
                coords: &coords,
                material: data.material(),
            };
            ccx_elements2::axisym_results(&ctx, u_local).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Membrane => {
            let ctx = ccx_elements2::MembraneContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
            };
            ccx_elements2::membrane_results(&ctx, u_local)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Beam => {
            let props = beam_props(&data)?;
            let ctx = beam_context(model, &data, &props);
            // `printoutint.f` writes every point of the expanded solid's
            // print scheme: `gauss3d2` for B31 (8), one point for B31R,
            // `gauss3d3` for B32 (27), `gauss3d13` for a RECT/CIRC B32R (50)
            // and `beamintscheme.f` for PIPE/BOX B32R (16/32).  See
            // `ccx_beam::section_scheme`.
            ccx_beam::results_section(&ctx, u_local).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Shell => {
            let material = shell_material(model, &data);
            let (nodal, base) = match data.section {
                Section::Shell {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                Section::Membrane {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                _ => (false, 1.0),
            };
            let thickness = shell_thickness(model, &data, nodal, base);
            let section_data = shell_section_data(model, &data);
            let ctx = shell_context(model, &data, &material, thickness);
            let normal = shell_normal(model, data.element);
            match &section_data {
                Some(section) => ccx_shell::results_with_section_and_normal(
                    &ctx,
                    u_local,
                    &section.section(),
                    normal,
                ),
                None => ccx_shell::results(&ctx, u_local),
            }
            .map_err(|e| SolveError::Fem(e.to_string()))
        }
        // Springs, masses and dashpots have no strain state.
        ElementFamily::Point => Ok(Vec::new()),
        ElementFamily::Fluid => Err(data.unsupported()),
    }
}

fn truss3_results(
    data: &ElementData<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, SolveError> {
    if u.len() != 9 {
        return Err(SolveError::Fem(format!(
            "T3D3 local displacement vector has {} entries, expected 9",
            u.len()
        )));
    }
    let young = young_modulus(data.require_material()?)?;
    let order = [0usize, 2, 1];
    let mut out = Vec::with_capacity(3);
    for q in ccx_fem::quadrature::line(3) {
        let (shape, dshape) = ccx_fem::shape::line_shape(3, q.point[0]);
        let mut n = [0.0; 3];
        let mut dn = [0.0; 3];
        for (a, &src) in order.iter().enumerate() {
            n[a] = shape[src];
            dn[a] = dshape[src];
        }
        let mut dx = [0.0; 3];
        let mut point = [0.0; 3];
        for a in 0..3 {
            for i in 0..3 {
                dx[i] += dn[a] * data.coords[a][i];
                point[i] += n[a] * data.coords[a][i];
            }
        }
        let ds = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
        if !ds.is_finite() || ds <= 0.0 {
            return Err(SolveError::Fem("degenerate T3D3 geometry".to_string()));
        }
        let axis = [dx[0] / ds, dx[1] / ds, dx[2] / ds];
        let mut axial_strain = 0.0;
        for a in 0..3 {
            for i in 0..3 {
                axial_strain += dn[a] * u[3 * a + i] * axis[i] / ds;
            }
        }
        let axial_stress = young * axial_strain;
        let tensor = [
            axis[0] * axis[0],
            axis[1] * axis[1],
            axis[2] * axis[2],
            axis[0] * axis[1],
            axis[0] * axis[2],
            axis[1] * axis[2],
        ];
        out.push(IntegrationPointResult {
            point,
            strain: tensor.map(|c| axial_strain * c),
            stress: tensor.map(|c| axial_stress * c),
            energy: 0.5 * axial_strain * axial_stress,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Pressure
// ---------------------------------------------------------------------------

/// Consistent nodal load of a pressure `p` on a face/edge of an element.
pub fn element_pressure(
    model: &Model,
    index: usize,
    face: FaceLabel,
    p: f64,
) -> Result<Vec<f64>, SolveError> {
    element_pressure_displaced(model, index, face, p, None)
}

/// Pressure load on an element whose pressure face follows the deformed
/// nodal positions `model.nodes[node].x + displacement[node]` when
/// `displacement` is given (`../src/e_c3d.f` uses `co + vold` for
/// `NLGEOM` distributed loads).
pub fn element_pressure_displaced(
    model: &Model,
    index: usize,
    face: FaceLabel,
    p: f64,
    displacement: Option<&[[f64; 3]]>,
) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::new(model, index)?;
    if ccx_fem::is_us3(&data.element.etype) {
        // `e_c3d_us3.f`: `pressure * A / 3` on the local `w` dof of every
        // corner.  The source does not rotate it; a negative shell face
        // (`SNEG`) reverses the pressure sign.
        let ctx = builtin_user_context(&data);
        let mut load = ccx_fem::us3_pressure_vector(&ctx, p)
            .map_err(|error| SolveError::Fem(error.to_string()))?;
        if matches!(face, FaceLabel::ShellFace(sign) if sign > 0) {
            for value in &mut load {
                *value = -*value;
            }
        }
        return Ok(load);
    }
    if ccx_fem::is_u1(&data.element.etype) {
        return Err(SolveError::InvalidLoad(format!(
            "U1 element {} has no pressure load",
            data.element.id
        )));
    }
    if !is_supported(&data.element.etype) {
        return Err(data.unsupported());
    }
    let etype = &data.element.etype;
    match etype.family() {
        ElementFamily::Solid3D
        | ElementFamily::PlaneStress
        | ElementFamily::PlaneStrain
        | ElementFamily::Truss => {
            let shifted;
            let coords = if let Some(u) = displacement {
                let mut values = data.coords.to_vec();
                for (coord, &node) in values.iter_mut().zip(&data.element.nodes) {
                    if let Some(du) = u.get(node) {
                        for i in 0..3 {
                            coord[i] += du[i];
                        }
                    }
                }
                shifted = values;
                shifted.as_slice()
            } else {
                &data.coords[..]
            };
            let ctx = ElementContext {
                etype: etype.clone(),
                coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
                orientation: None,
            };
            ccx_fem::pressure_vector(&ctx, face, p).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Axisymmetric => {
            let FaceLabel::P(edge) = face else {
                return Err(SolveError::InvalidLoad(format!(
                    "pressure on axisymmetric element {} needs an edge label P1..P4, got {face}",
                    data.element.id
                )));
            };
            let coords = axisym_coords(&data);
            let ctx = ccx_elements2::AxisymContext {
                etype: etype.clone(),
                coords: &coords,
                material: data.material(),
            };
            ccx_elements2::axisym_edge_load(&ctx, edge, p)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Membrane => {
            let FaceLabel::P(edge) = face else {
                return Err(SolveError::InvalidLoad(format!(
                    "pressure on membrane element {} needs an edge label P1..P4, got {face}",
                    data.element.id
                )));
            };
            let ctx = ccx_elements2::MembraneContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
            };
            ccx_elements2::membrane_edge_load(&ctx, edge, p)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Beam => beam_pressure(model, &data, face, p),
        ElementFamily::Shell => {
            let material = shell_material(model, &data);
            let (nodal, base) = match data.section {
                Section::Shell {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                Section::Membrane {
                    nodal_thickness,
                    thickness,
                    ..
                } => (*nodal_thickness, *thickness),
                _ => (false, 1.0),
            };
            let thickness = shell_thickness(model, &data, nodal, base);
            let ctx = shell_context(model, &data, &material, thickness);
            // CalculiX applies a shell pressure along the shell normal
            // (`*DLOAD` label `P`, `doc/CalculiX.tex` "pressure in the
            // direction of the normal on the shell"): positive `p` pushes
            // along `+e3`.  `ccx-shell` defines `SPOS` as acting along
            // `-e3`, so the SPOS label is negated here.
            let p = if matches!(face, FaceLabel::ShellFace(sign) if sign > 0) {
                -p
            } else {
                p
            };
            ccx_shell::pressure(&ctx, face, p).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Point => Err(SolveError::InvalidLoad(format!(
            "pressure on point element type {}",
            etype.name()
        ))),
        ElementFamily::Fluid => Err(data.unsupported()),
    }
}

/// Pressure on a beam: a line load of intensity `p · t` in the local
/// transverse direction.
///
/// CalculiX expands a beam into a brick and addresses its faces with the
/// `P` labels (`src/dloads.f` maps `P2` to `P5` for `B*` elements).  The
/// equivalent beam has no such faces; the physical meaning is a distributed
/// load `p` per unit *area* acting on the face whose width is the section
/// thickness in that direction, i.e. `p · thickness` per unit length:
///
/// * `P1` → load along local axis 1 of magnitude `p · thickness[0]`,
/// * `P2` → load along local axis 2 of magnitude `p · thickness[1]`,
/// * `P3` → axial load `p · area / thickness` (documented extension for a
///   pressure on the end face; rarely used).
///
/// The result is the consistent nodal vector `∫ N_a q dx`.
fn beam_pressure(
    model: &Model,
    data: &ElementData<'_>,
    face: FaceLabel,
    p: f64,
) -> Result<Vec<f64>, SolveError> {
    let FaceLabel::P(number) = face else {
        return Err(SolveError::InvalidLoad(format!(
            "pressure on beam element {} needs a P1/P2 label, got {face}",
            data.element.id
        )));
    };
    if !(1..=3).contains(&number) {
        return Err(SolveError::InvalidLoad(format!(
            "beam element {} has no face P{number}",
            data.element.id
        )));
    }
    let props = beam_props(data)?;
    let ctx = beam_context(model, data, &props);
    let axes = ccx_beam::local_axes(&ctx).map_err(|e| SolveError::Fem(e.to_string()))?;
    let thickness = match data.section {
        Section::Beam { thickness, .. } => *thickness,
        _ => [1.0, 1.0],
    };
    let mut traction = [0.0; 3];
    match number {
        1 => {
            for (i, t) in traction.iter_mut().enumerate() {
                *t = axes[0][i] * p * thickness[0];
            }
        }
        2 => {
            for (i, t) in traction.iter_mut().enumerate() {
                *t = axes[1][i] * p * thickness[1];
            }
        }
        _ => {
            return Err(SolveError::InvalidLoad(format!(
                "axial pressure on beam element {} is not supported",
                data.element.id
            )));
        }
    }
    // A uniform traction per unit length gives ∫ N_a q dx; the 1-D rule of
    // the element is exact for the linear and quadratic shape functions.
    let nnode = data.element.nodes.len();
    let Some(length) = beam_length(&data.coords) else {
        return Ok(vec![0.0; nnode * 6]);
    };
    let mut f = vec![0.0; nnode * 6];
    let stations: &[(f64, f64)] = if nnode == 2 {
        &[
            (-0.577_350_269_189_625_8, 1.0),
            (0.577_350_269_189_625_8, 1.0),
        ]
    } else {
        &[
            (-0.774_596_669_241_483_4, 5.0 / 9.0),
            (0.0, 8.0 / 9.0),
            (0.774_596_669_241_483_4, 5.0 / 9.0),
        ]
    };
    for &(xi, w) in stations {
        let shape = if nnode == 2 {
            [0.5 * (1.0 - xi), 0.5 * (1.0 + xi), 0.0]
        } else {
            [0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)]
        };
        for a in 0..nnode {
            for (i, &t) in traction.iter().enumerate() {
                f[a * 6 + i] += shape[a] * w * 0.5 * length * t;
            }
        }
    }
    Ok(f)
}

fn beam_length(coords: &[[f64; 3]]) -> Option<f64> {
    if coords.len() < 2 {
        return None;
    }
    let a = coords[0];
    let b = coords[coords.len() - 1];
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    (length.is_finite() && length > 0.0).then_some(length)
}

// ---------------------------------------------------------------------------
// Body loads
// ---------------------------------------------------------------------------

/// Consistent nodal body-force vector for a force per unit volume `b`.
///
/// See the module documentation for the mass-matrix construction used by
/// the families whose crate does not expose a body-force routine.
pub fn consistent_body_force(
    model: &Model,
    index: usize,
    body: [f64; 3],
) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::new(model, index)?;
    if let ElementType::Unsupported(kind) = &data.element.etype {
        if ccx_fem::is_us3(&data.element.etype) {
            let ctx = builtin_user_context(&data);
            return ccx_fem::us3_body_force_vector(&ctx, ctx.thickness, body)
                .map_err(|error| SolveError::Fem(error.to_string()));
        }
        if ccx_fem::is_u1(&data.element.etype) {
            let ctx = builtin_user_context(&data);
            return ccx_fem::u1_body_force_vector(&ctx, &builtin_u1_props(&data)?, body)
                .map_err(|error| SolveError::Fem(error.to_string()));
        }
        return user_element_stiffness(model, &data, kind);
    }
    if !is_supported(&data.element.etype) {
        return Err(data.unsupported());
    }
    let etype = &data.element.etype;
    match etype.family() {
        ElementFamily::Solid3D | ElementFamily::PlaneStress | ElementFamily::PlaneStrain => {
            let ctx = ElementContext {
                etype: etype.clone(),
                coords: &data.coords,
                material: data.material(),
                thickness: solid_thickness(data.section),
                orientation: None,
            };
            ccx_fem::body_force_vector(&ctx, body).map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Truss => match etype {
            // The quadratic bar uses the same mass trick as the other
            // families; its mass matrix is assembled here.
            ElementType::T3D3 => mass_load(model, index, body),
            _ => {
                let ctx = ElementContext {
                    etype: etype.clone(),
                    coords: &data.coords,
                    material: data.material(),
                    thickness: solid_thickness(data.section),
                    orientation: None,
                };
                ccx_fem::body_force_vector(&ctx, body).map_err(|e| SolveError::Fem(e.to_string()))
            }
        },
        ElementFamily::Beam => {
            let props = beam_props(&data)?;
            let ctx = beam_context(model, &data, &props);
            let density = data.material().density.unwrap_or(0.0);
            if !density.is_finite() || density <= 0.0 {
                return Ok(vec![0.0; data.element.nodes.len() * 6]);
            }
            let acceleration = [body[0] / density, body[1] / density, body[2] / density];
            ccx_beam::body_force(&ctx, acceleration, density)
                .map_err(|e| SolveError::Fem(e.to_string()))
        }
        ElementFamily::Axisymmetric => {
            // Physical `(x cosθ, y, x sinθ)`: the global X component is
            // radial, the global Y component is axial and the tangential Z
            // component averages out over the revolution.
            let mut nodal = vec![[0.0; 2]; data.element.nodes.len()];
            for b in nodal.iter_mut() {
                b[0] = body[0];
                b[1] = body[1];
            }
            axisym_nodal_load(&data, &nodal)
        }
        ElementFamily::Membrane | ElementFamily::Shell => mass_load(model, index, body),
        ElementFamily::Point => {
            // A `MASS` element carries its mass without a material density;
            // the caller handles it through `point_mass`.
            let nnode = data.element.nodes.len();
            Ok(vec![0.0; 9 * nnode * nnode])
        }
        ElementFamily::Fluid => Err(data.unsupported()),
    }
}

/// Consistent body load of an axisymmetric element.
///
/// Integrates `∫ 2π r N_a b(ξ) dA` with the element's **stiffness** rule, as
/// CalculiX does for `*DLOAD` (`gauss3d*` of the expanded element; for
/// `CAX8R` that is the reduced 2×2 in-plane rule).  Using the same rule for
/// the load and the stiffness is what reproduces the reference `.dat`
/// displacements of `test/axial.inp`; the mass matrix keeps the full rule
/// (exact total mass).
fn axisym_nodal_load(data: &ElementData<'_>, body: &[[f64; 2]]) -> Result<Vec<f64>, SolveError> {
    let kind = ccx_elements2::AxisymKind::from_etype(&data.element.etype)
        .map_err(|e| SolveError::Fem(e.to_string()))?;
    let coords: Vec<[f64; 2]> = axisym_coords(data);
    let nnode = kind.nnode();
    if coords.len() != nnode || body.len() != nnode {
        return Err(SolveError::Fem(format!(
            "{}: {} nodes in the connectivity and {} body values, expected {nnode}",
            data.element.etype.name(),
            coords.len(),
            body.len()
        )));
    }
    let mut f = vec![0.0; 2 * nnode];
    for q in kind.rule() {
        let sv = ccx_fem::shape::evaluate(kind.shape(), q.point[0], q.point[1], 0.0);
        let mut j = [[0.0; 2]; 2];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..2 {
                for k in 0..2 {
                    j[i][k] += x[i] * sv.d[a][k];
                }
            }
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !det.is_finite() || det <= 0.0 {
            return Err(SolveError::Fem(format!("bad Jacobian determinant {det}")));
        }
        let r: f64 = sv.n.iter().zip(&coords).map(|(n, x)| n * x[0]).sum();
        if !r.is_finite() || r <= 0.0 {
            return Err(SolveError::Fem(format!(
                "axisymmetric integration point has radius r={r}"
            )));
        }
        let w = std::f64::consts::TAU * r * det * q.weight;
        let mut value = [0.0; 2];
        for (b, n) in sv.n.iter().enumerate() {
            value[0] += n * body[b][0];
            value[1] += n * body[b][1];
        }
        for (a, n) in sv.n.iter().enumerate() {
            f[2 * a] += n * value[0] * w;
            f[2 * a + 1] += n * value[1] * w;
        }
    }
    Ok(f)
}

/// `M · (b/ρ)`: consistent load of a body force from the element's mass
/// matrix (exact for a constant or linearly varying field).
fn mass_load(model: &Model, index: usize, body: [f64; 3]) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::new(model, index)?;
    let density = data.material().density.unwrap_or(0.0);
    let nnode = data.element.nodes.len();
    let n = element_dofs_per_node(model, data.element);
    let mut acceleration = vec![0.0; nnode * n];
    if !density.is_finite() || density <= 0.0 {
        return Ok(acceleration);
    }
    for a in 0..nnode {
        for i in 0..3.min(n) {
            acceleration[a * n + i] = body[i] / density;
        }
    }
    let mass = element_mass(model, index)?;
    if mass.len() != acceleration.len() * acceleration.len() {
        return Ok(vec![0.0; acceleration.len()]);
    }
    let ndof = acceleration.len();
    let mut f = vec![0.0; ndof];
    for (i, fi) in f.iter_mut().enumerate() {
        let mut sum = 0.0;
        for (j, &aj) in acceleration.iter().enumerate() {
            sum += mass[i * ndof + j] * aj;
        }
        *fi = sum;
    }
    Ok(f)
}

/// Consistent load of a linearly varying acceleration field
/// `a(x) = ω² r(x)` (centrifugal): `M · a_nodal`.
/// Centrifugal body load integrated at the element's stiffness quadrature
/// (`e_c3d.f` lines 1261-1301): the acceleration varies linearly with the
/// spatial position of the Gauss point, while a consistent-mass projection of
/// the nodal acceleration is only equivalent for rectangular meshes.
fn centrifugal_solid_load(
    data: &ElementData<'_>,
    omega2: f64,
    point: [f64; 3],
    axis: [f64; 3],
) -> Option<Result<Vec<f64>, SolveError>> {
    use ccx_fem::shape::ShapeKind;
    use ccx_model::ElementType::*;
    let density = data.material().density?;
    if !density.is_finite() || density <= 0.0 {
        return Some(Ok(vec![0.0; data.element.nodes.len() * 3]));
    }
    let (shape, rule): (ShapeKind, Vec<ccx_fem::QuadPoint>) = match data.element.etype {
        C3D4 => (ShapeKind::Tet4, ccx_fem::quadrature::tet(1)),
        C3D6 => (ShapeKind::Wedge6, ccx_fem::quadrature::wedge(1, 2)),
        C3D8 | C3D8I => (ShapeKind::Hex8, ccx_fem::quadrature::hex(2)),
        C3D8R => (ShapeKind::Hex8, ccx_fem::quadrature::hex(1)),
        C3D10 => (ShapeKind::Tet10, ccx_fem::quadrature::tet(4)),
        C3D15 => (ShapeKind::Wedge15, ccx_fem::quadrature::wedge(3, 3)),
        C3D20 => (ShapeKind::Hex20, ccx_fem::quadrature::hex(3)),
        C3D20R => (ShapeKind::Hex20, ccx_fem::quadrature::hex(2)),
        _ => return None,
    };
    let nnode = data.coords.len();
    let mut f = vec![0.0; nnode * 3];
    for q in rule {
        let sv = ccx_fem::shape::evaluate(shape, q.point[0], q.point[1], q.point[2]);
        let mut j = [[0.0; 3]; 3];
        for (a, x) in data.coords.iter().enumerate() {
            for i in 0..3 {
                for k in 0..3 {
                    j[i][k] += x[i] * sv.d[a][k];
                }
            }
        }
        let det = ccx_model::det3(j);
        if !det.is_finite() || det <= 0.0 {
            return Some(Err(SolveError::Fem(format!(
                "centrifugal load: bad Jacobian determinant {det}"
            ))));
        }
        let weight = det * q.weight;
        let mut x = [0.0; 3];
        for (a, coord) in data.coords.iter().enumerate() {
            for i in 0..3 {
                x[i] += sv.n[a] * coord[i];
            }
        }
        let r = [x[0] - point[0], x[1] - point[1], x[2] - point[2]];
        let axial = r[0] * axis[0] + r[1] * axis[1] + r[2] * axis[2];
        let body = [
            density * omega2 * (r[0] - axial * axis[0]),
            density * omega2 * (r[1] - axial * axis[1]),
            density * omega2 * (r[2] - axial * axis[2]),
        ];
        for (a, n) in sv.n.iter().enumerate() {
            for i in 0..3 {
                f[a * 3 + i] += n * body[i] * weight;
            }
        }
    }
    Some(Ok(f))
}

pub fn centrifugal_load(
    model: &Model,
    index: usize,
    omega2: f64,
    point: [f64; 3],
    axis: [f64; 3],
) -> Result<Vec<f64>, SolveError> {
    let data = ElementData::new(model, index)?;
    let n = element_dofs_per_node(model, data.element);
    let nnode = data.element.nodes.len();
    if data.element.etype.family() == ElementFamily::Solid3D
        && let Some(load) = centrifugal_solid_load(&data, omega2, point, axis)
    {
        return load;
    }
    let mut acceleration = vec![0.0; nnode * n];
    if data.element.etype.family() == ElementFamily::Axisymmetric {
        // `src/gen3dfrom2d.f` expands a CAX element with
        // `(x cosθ, y, x sinθ)`: the revolution axis is the global y axis
        // and the radius is the global x coordinate of the deck.  A
        // centrifugal load about any other axis is not axisymmetric.
        if axis[1].abs() < 1.0 - 1e-12 {
            return Err(SolveError::InvalidLoad(
                "centrifugal load on axisymmetric elements must rotate about the global y axis"
                    .to_string(),
            ));
        }
        for (a, coord) in data.coords.iter().enumerate() {
            acceleration[a * n] = omega2 * (coord[0] - point[0]);
        }
    } else {
        for (a, coord) in data.coords.iter().enumerate() {
            let r = [
                coord[0] - point[0],
                coord[1] - point[1],
                coord[2] - point[2],
            ];
            let axial = r[0] * axis[0] + r[1] * axis[1] + r[2] * axis[2];
            for i in 0..3.min(n) {
                acceleration[a * n + i] = omega2 * (r[i] - axial * axis[i]);
            }
        }
    }
    // Axisymmetric elements need the hoop weighting `2πr` evaluated at the
    // stiffness Gauss points (the reference implementation integrates the
    // centrifugal load with the element's own reduced rule).
    if data.element.etype.family() == ElementFamily::Axisymmetric {
        let density = data.material().density.unwrap_or(0.0);
        if !density.is_finite() || density <= 0.0 {
            return Ok(vec![0.0; acceleration.len()]);
        }
        let mut body = vec![[0.0; 2]; data.element.nodes.len()];
        for (a, b) in body.iter_mut().enumerate() {
            b[0] = density * acceleration[a * n];
            b[1] = density * acceleration[a * n + 1];
        }
        return axisym_nodal_load(&data, &body);
    }
    let mass = element_mass(model, index)?;
    let ndof = acceleration.len();
    if mass.len() != ndof * ndof {
        return Ok(vec![0.0; ndof]);
    }
    let mut f = vec![0.0; ndof];
    for (i, fi) in f.iter_mut().enumerate() {
        let mut sum = 0.0;
        for (j, &aj) in acceleration.iter().enumerate() {
            sum += mass[i * ndof + j] * aj;
        }
        *fi = sum;
    }
    Ok(f)
}

/// Mass of a one-node `MASS` element, for point body loads.
pub fn point_mass(model: &Model, index: usize) -> Result<Option<f64>, SolveError> {
    let data = ElementData::new(model, index)?;
    if data.element.etype != ElementType::MASS {
        return Ok(None);
    }
    let (value, _) = discrete_mass(&data)?;
    Ok(Some(axisymmetric_mass_scale(model, value)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dofs_by_family() {
        assert_eq!(dofs_per_node(&ElementType::C3D8), 3);
        assert_eq!(dofs_per_node(&ElementType::CPS4), 2);
        assert_eq!(dofs_per_node(&ElementType::CAX8R), 2);
        assert_eq!(dofs_per_node(&ElementType::M3D4), 3);
        assert_eq!(dofs_per_node(&ElementType::T2D2), 2);
        assert_eq!(dofs_per_node(&ElementType::T3D2), 3);
        assert_eq!(dofs_per_node(&ElementType::T3D3), 3);
        assert_eq!(dofs_per_node(&ElementType::B31), 6);
        assert_eq!(dofs_per_node(&ElementType::S8R), 6);
        assert_eq!(dofs_per_node(&ElementType::SPRING1), 3);
        assert_eq!(dofs_per_node(&ElementType::SPRING2), 3);
        assert_eq!(dofs_per_node(&ElementType::MASS), 3);
        assert_eq!(dofs_per_node(&ElementType::Unsupported("C3D8T".into())), 0);
    }

    #[test]
    fn builtin_u1_user_element_routes_to_ccx_fem() {
        use ccx_model::{Elastic, ElasticType};
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [10.0, 0.0, 0.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype: ElementType::Unsupported("U1".into()),
            nodes: vec![0, 1],
            elset: None,
        });
        model.materials.push(Material {
            name: "EL".into(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 1.0e7,
                poisson: 0.3,
                table: Vec::new(),
            }),
            density: None,
            ..Material::default()
        });
        model.sections.push(Section::Beam {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: [0.0, 0.0],
            shape: None,
            normal: Some([0.0, 1.0, 0.0]),
            offset: [0.0, 0.0],
            nodal_thickness: false,
            general_props: Some(vec![0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333]),
        });
        assert_eq!(dofs_per_node(&ElementType::Unsupported("U1".into())), 6);
        let stiffness = element_stiffness(&model, 0).unwrap();
        assert_eq!(stiffness.len(), 12 * 12);
        assert!(stiffness.iter().any(|value| value.abs() > 0.0));
        let mass = element_mass(&model, 0).unwrap();
        assert_eq!(mass.len(), 12 * 12);
        let points = element_results(&model, 0, &[0.0; 12]).unwrap();
        assert_eq!(points.len(), 2);
    }

    #[test]
    fn builtin_us3_user_element_routes_to_ccx_fem() {
        use ccx_model::{Elastic, ElasticType};
        let mut model = Model::new();
        for (index, coords) in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
            .into_iter()
            .enumerate()
        {
            model.add_node(index as i32 + 1, coords).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::Unsupported("US3".into()),
            nodes: vec![0, 1, 2],
            elset: None,
        });
        model.materials.push(Material {
            name: "EL".into(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 2.1e5,
                poisson: 0.3,
                table: Vec::new(),
            }),
            density: Some(7.8e-9),
            ..Material::default()
        });
        model.sections.push(Section::User {
            elements: vec![0],
            material: 0,
            constants: vec![1.0],
        });
        assert_eq!(dofs_per_node(&ElementType::Unsupported("US3".into())), 6);
        let stiffness = element_stiffness(&model, 0).unwrap();
        assert_eq!(stiffness.len(), 18 * 18);
        assert!(stiffness.iter().any(|value| value.abs() > 0.0));
        let mass = element_mass(&model, 0).unwrap();
        assert_eq!(mass.len(), 18 * 18);
        let points = element_results(&model, 0, &[0.0; 18]).unwrap();
        assert_eq!(points.len(), 3);
    }

    #[test]
    fn box_properties_are_positive_and_reasonable() {
        let props = box_props(0.1, 0.2, [0.01; 4]);
        assert!(props.area > 0.0 && props.area < 0.02);
        assert!(props.i11 > 0.0 && props.i22 > 0.0);
        assert!(props.j > 0.0);
        assert_eq!(props.shear_k1, 5.0 / 6.0);
        // A degenerate box (walls thicker than the section) must produce a
        // non-physical section that the beam routines reject.
        let props = box_props(0.1, 0.2, [0.2; 4]);
        assert!(!(props.area > 0.0 && props.i11 > 0.0 && props.i22 > 0.0 && props.j > 0.0));
    }

    #[test]
    fn truss3_mass_total() {
        // Total translational mass of a straight bar must be ρ A L.
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let m = truss3_mass(&coords, 2.0, 3.0).unwrap();
        // Each of the three translational directions carries ρ A L; the
        // full matrix therefore sums to 3 ρ A L.
        let total: f64 = m.iter().sum();
        assert!(
            (total - 3.0 * 3.0 * 2.0 * 2.0).abs() < 1e-12,
            "total = {total}"
        );
    }
}
