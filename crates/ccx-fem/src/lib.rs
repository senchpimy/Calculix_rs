//! `ccx-fem` — finite element formulations for the CalculiX Rust port.
//!
//! The crate provides isoparametric shape functions ([`shape`]), Gaussian
//! quadrature ([`quadrature`]), linear elastic material matrices
//! ([`material`]) and the element-level routines used by the solver:
//!
//! * [`element_stiffness`] — `n x n` stiffness matrix, row-major, with the
//!   node-major / dof-minor local ordering (`u1x, u1y, u1z, u2x, ...`);
//! * [`element_results`] — strain, stress and energy at every integration
//!   point;
//! * [`element_volume`], [`body_force_vector`], [`pressure_vector`] and
//!   [`element_mass`].
//!
//! Supported element types
//! -----------------------
//!
//! * Solids: `C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10, C3D15, C3D20, C3D20R`
//!   (all reduced variants use the reduced quadrature of the SPEC; `C3D6`
//!   uses CalculiX's 2-point wedge rule).  `C3D8R` uses the mean-strain
//!   operator and the orthogonal Flanagan–Belytschko hourglass control of
//!   `../src/shape8hr.f`/`hgstiffness.f`.
//!
//! Expanded 1-D/2-D elements (`lakon(7:7)='L'`, `../src/gen3delem.f:352-376`)
//! are generic `C3D*` solids in `e_c3d.f`; [`expanded`] provides the additive
//! [`ExpandedContext`] descriptor and `l_*` entry points for expansion-aware
//! call sites without changing the native solid matrices.
//! * Plane stress / plane strain: `CPS3/4/4R/6/8/8R` and
//!   `CPE3/4/4R/6/8/8R`. These are two-dimensional: they use `x`/`y` of the
//!   node coordinates (`z` is ignored for the stiffness) and
//!   [`ElementContext::thickness`].  The one-point families `CPS4R`/`CPE4R`
//!   are stabilised against their spurious zero-energy mode as documented in
//!   [`hourglass`].  `CPS8R`/`CPE8R` are **not** stabilised: CalculiX expands
//!   them to `C3D20R`, whose 2x2x2 rule is used without an hourglass term.
//! * Trusses: `T2D2` and `T3D2` (axial stiffness `EA/L`, `thickness` is
//!   interpreted as the cross-sectional area).
//! * Embedded user elements ([`user`]): `ElementType::Unsupported("US3")`
//!   (three-node shell, 6 dofs/node, `*USER SECTION` thickness) and
//!   `ElementType::Unsupported("U1")` (two-node Timoshenko beam, 6 dofs/node,
//!   `*BEAM SECTION, SECTION=GENERAL`).  `US3` is also recognized by the
//!   generic entry points using [`ElementContext::thickness`]; `U1` section
//!   constants are passed to the additive `user_element_*` entry points.
//!
//! Native beams, shells, springs and unsupported user elements otherwise
//! return [`FemError::Unsupported`].
//!
//! `C3D8I` implements the incompatible-modes (enhanced strain) formulation
//! of CalculiX `shape8hu.f`: three bubble modes `1-xi^2`, `1-eta^2`,
//! `1-zeta^2` with the centre-Jacobian scaling `J0/J`, statically condensed
//! out of the 24 external dofs. This passes the patch test and removes
//! volumetric/Shear locking of the plain `C3D8` element.
//!
//! Conventions
//! -----------
//!
//! * Strain/stress order is `[xx, yy, zz, xy, xz, yz]` with **engineering**
//!   shear strains (`gamma_xy = du/dy + dv/dx`, ...).
//! * Plane stress elements report `szz = 0`; plane strain elements report
//!   `szz = nu * (sxx + syy)`.
//! * Pressure is positive when it pushes into the element (inward normal),
//!   with consistent nodal loads.
//! * The optional [`ElementContext::orientation`] rotates orthotropic,
//!   engineering-constants and anisotropic stiffness/expansion tensors from
//!   material to global axes (`*ORIENTATION`, `../src/transformatrix.f`); it
//!   is a no-op for isotropic materials.
//! * Material data come from [`ccx_model::Material::elastic`]; isotropic,
//!   `TYPE=ORTHO`, `TYPE=ENGINEERING CONSTANTS` and `TYPE=ANISO` are
//!   supported (see [`material`]).
//!
//! No `unsafe` code is used. Degenerate/zero/negative Jacobians are reported
//! as [`FemError::BadJacobian`].

pub mod expanded;
pub mod hourglass;
pub mod material;
pub mod membrane;
pub mod quadrature;
pub mod shape;
pub mod user;

pub use expanded::{
    ExpandedContext, ExpandedKind, expanded_source_nodes, is_expanded_volume, l_results,
    l_results_in_user_axes, l_stiffness, l_stiffness_into, local_axes_from_normal,
    source_dimension, tensor_from_local, tensor_to_local,
};
pub use membrane::{
    MembraneKind, MembranePointResult, is_expanded_membrane, membrane_geometric_stiffness,
    membrane_internal_force, membrane_material_stiffness, membrane_nonlinear_results,
    membrane_results, membrane_results_as_ip, membrane_stiffness, membrane_tangent,
};

pub use hourglass::{
    HourglassControl, add_hourglass_stiffness, add_hourglass_stiffness_components,
    orthogonal_hourglass_modes, project_out_hourglass, stabilize_reduced, stiffness_parameter,
    stiffness_parameter_flat,
};

pub use material::{
    ElasticModelKind, ThermalReference, d6, d6_at, d6_at_oriented, d6_at_oriented_with_reference,
    d6_at_oriented_with_zero, d6_at_with_reference, d6_at_with_zero, d6_oriented,
    elastic_model_kind, elastic_params, lame, mul_d3, mul_d4, mul_d6, plane_strain_d3,
    plane_strain_d3_oriented, plane_strain_d4, plane_strain_d4_oriented, plane_stress_d3,
    plane_stress_d3_oriented, plane_stress_d4, plane_stress_d4_oriented, thermal_expansion,
    thermal_expansion_strain, thermal_expansion_strain_with_reference, thermal_strain,
    thermal_strain_with_reference, thermal_strain_with_zero,
};
pub use quadrature::{QuadPoint, hex, line, quad, tet, tri, wedge};
pub use shape::{
    ShapeKind, ShapeValues, evaluate as shape_functions, hex8, hex20, line_shape, quad4, quad8,
    tet4, tet10, tri3, tri6, wedge6, wedge15,
};
pub use user::{
    U1Props, is_u1, is_us3, u1_body_force_vector, u1_internal_force, u1_mass, u1_results,
    u1_stiffness, us3_area, us3_body_force_vector, us3_internal_force, us3_mass,
    us3_pressure_vector, us3_results, us3_stiffness, us3_thickness, user_element_body_force,
    user_element_internal_force, user_element_mass, user_element_pressure, user_element_results,
    user_element_stiffness,
};

use ccx_model::{
    ElementFamily, ElementType, FaceLabel, IntegrationPointResult, Material, Orientation, det3,
    inv3,
};
use std::sync::LazyLock;

/// Maximum node count of the families implemented by this crate (`C3D20`).
const MAX_SHAPE_NODES: usize = 20;

/// Context for one element evaluation.
pub struct ElementContext<'a> {
    /// Element type.
    pub etype: ElementType,
    /// Node coordinates in element order.
    pub coords: &'a [[f64; 3]],
    /// Material assigned to the element (isotropic elasticity).
    pub material: &'a Material,
    /// Thickness for plane sections / membranes (default 1.0), or the
    /// cross-sectional area for trusses.
    pub thickness: f64,
    /// Optional material orientation (ignored for isotropic elasticity).
    pub orientation: Option<&'a Orientation>,
}

/// Errors produced by the element routines.
#[derive(Debug, thiserror::Error)]
pub enum FemError {
    #[error("material '{name}' has no *ELASTIC definition")]
    MissingElastic { name: String },
    #[error("material '{name}' uses elastic type {kind:?}; only isotropic elasticity is supported")]
    NonIsotropic {
        name: String,
        kind: ccx_model::ElasticType,
    },
    #[error("invalid isotropic elastic constants E={young}, nu={poisson}")]
    InvalidElastic { young: f64, poisson: f64 },
    #[error("invalid elastic/expansion data for material '{name}': {reason}")]
    InvalidElasticData { name: String, reason: String },
    #[error("element type {etype:?} expects {expected} nodes, got {got}")]
    NodeCount {
        etype: ElementType,
        expected: usize,
        got: usize,
    },
    #[error("local displacement vector has {got} entries, expected {expected}")]
    DisplacementLength { expected: usize, got: usize },
    #[error("bad Jacobian determinant {det} (must be finite and > 0)")]
    BadJacobian { det: f64 },
    #[error("element type {0:?} is not supported by ccx-fem")]
    Unsupported(ElementType),
    #[error("face {face} is not defined for element type {etype:?}")]
    BadFace { face: FaceLabel, etype: ElementType },
    #[error("the requested load is not applicable to element type {etype:?}")]
    UnsupportedLoad { etype: ElementType },
    #[error("plane/truss thickness must be positive, got {thickness}")]
    InvalidThickness { thickness: f64 },
    #[error("invalid density {density}")]
    InvalidDensity { density: f64 },
    #[error("degenerate element geometry: {0}")]
    Degenerate(String),
    #[error("singular internal system while condensing enhanced strain modes")]
    SingularEnhancement,
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Number of degrees of freedom per node used by the element routines.
///
/// Solids and `T3D2` use 3, plane elements and `T2D2` use 2, beams and
/// shells use 6. Point/spring elements are not assembled by this crate and
/// return 0, as do unknown element types.
pub fn dofs_per_node(etype: &ElementType) -> usize {
    if user::is_us3(etype) || user::is_u1(etype) {
        return 6;
    }
    if matches!(etype, ElementType::Unsupported(_)) {
        return 0;
    }
    match etype.family() {
        ElementFamily::Solid3D => 3,
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain => 2,
        // Axisymmetric elements live in the (r, z) plane, like plane
        // elements; membrane elements are thin 3D sheets with three
        // translational dofs and no rotations.
        ElementFamily::Axisymmetric => 2,
        ElementFamily::Membrane => 3,
        ElementFamily::Truss => match etype {
            ElementType::T2D2 => 2,
            _ => 3,
        },
        ElementFamily::Beam | ElementFamily::Shell => 6,
        // Fluid elements have their own drivers (`ccx-solver::fluid`,
        // `ccx-cfd`) and are never assembled by `ccx-fem`.
        ElementFamily::Fluid => 0,
        ElementFamily::Point => 0,
    }
}

/// Element stiffness matrix (`n x n`, row-major, node-major / dof-minor).
pub fn element_stiffness(ctx: &ElementContext<'_>) -> Result<Vec<f64>, FemError> {
    let mut out = Vec::new();
    element_stiffness_into(ctx, &mut out)?;
    Ok(out)
}

/// Fill a caller-owned buffer with the element stiffness matrix.
///
/// `out` is resized to the exact `n x n` size.  This is the scratch-buffer
/// path used by the solver assembly loop and the nonlinear drivers; it avoids
/// one allocation per element compared with [`element_stiffness`].
pub fn element_stiffness_into(
    ctx: &ElementContext<'_>,
    out: &mut Vec<f64>,
) -> Result<(), FemError> {
    if user::is_us3(&ctx.etype) {
        *out = user::us3_stiffness(ctx, ctx.thickness)?;
        return Ok(());
    }
    if user::is_u1(&ctx.etype) {
        // U1 needs the generalized section constants, which are not part of
        // `ElementContext`; the caller uses `user_element_stiffness`.
        return Err(FemError::Unsupported(ctx.etype.clone()));
    }
    if truss_dim(&ctx.etype).is_some() {
        return truss_stiffness_into(ctx, out);
    }
    let g = geometry(ctx)?;
    let ndof = g.nnode * g.dofs;
    out.clear();
    out.resize(ndof * ndof, 0.0);
    match g.dim {
        Dim::D3 => solid_stiffness_into(ctx, &g, out),
        Dim::D2 => plane_stiffness_into(ctx, &g, out),
    }
}

/// Strain, stress and energy at every integration point of the element.
pub fn element_results(
    ctx: &ElementContext<'_>,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    if user::is_us3(&ctx.etype) {
        return user::us3_results(ctx, ctx.thickness, u_local);
    }
    if user::is_u1(&ctx.etype) {
        return Err(FemError::Unsupported(ctx.etype.clone()));
    }
    if truss_dim(&ctx.etype).is_some() {
        return truss_results(ctx, u_local);
    }
    let g = geometry(ctx)?;
    let ndof = g.nnode * g.dofs;
    if u_local.len() != ndof {
        return Err(FemError::DisplacementLength {
            expected: ndof,
            got: u_local.len(),
        });
    }
    match g.dim {
        Dim::D3 => solid_results(ctx, &g, u_local),
        Dim::D2 => plane_results(ctx, &g, u_local),
    }
}

/// Volume of the element.
///
/// For plane elements this is the area times [`ElementContext::thickness`];
/// for trusses it is the cross-sectional area times the length.
pub fn element_volume(ctx: &ElementContext<'_>) -> Result<f64, FemError> {
    if user::is_us3(&ctx.etype) {
        let thickness = ctx.thickness;
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err(FemError::InvalidThickness { thickness });
        }
        return Ok(user::us3_area(ctx.coords)? * thickness);
    }
    if let Some(dim) = truss_dim(&ctx.etype) {
        let (_, len, area) = truss_geometry(ctx, dim)?;
        return Ok(area * len);
    }
    let g = geometry(ctx)?;
    match g.dim {
        Dim::D3 => {
            let mut vol = 0.0;
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], q.point[2]);
                let (_, det) = jacobian3(ctx.coords, &sv.d)?;
                vol += det * q.weight;
            }
            Ok(vol)
        }
        Dim::D2 => {
            let t = check_thickness(ctx)?;
            let mut vol = 0.0;
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (_, det) = jacobian2(ctx.coords, &sv.d)?;
                vol += det * q.weight * t;
            }
            Ok(vol)
        }
    }
}

/// Consistent nodal body-force vector for a force per unit volume `b`.
///
/// Plane elements only use `b[0]` and `b[1]`; trusses distribute the total
/// force `b * volume` equally between their two nodes.
pub fn body_force_vector(ctx: &ElementContext<'_>, b: [f64; 3]) -> Result<Vec<f64>, FemError> {
    if user::is_us3(&ctx.etype) {
        return user::us3_body_force_vector(ctx, ctx.thickness, b);
    }
    if user::is_u1(&ctx.etype) {
        return Err(FemError::UnsupportedLoad {
            etype: ctx.etype.clone(),
        });
    }
    if let Some(dim) = truss_dim(&ctx.etype) {
        let (_, len, area) = truss_geometry(ctx, dim)?;
        let vol = area * len;
        let ndof = 2 * dim.dofs();
        let mut f = vec![0.0; ndof];
        for a in 0..2 {
            for i in 0..dim.dofs() {
                f[a * dim.dofs() + i] = 0.5 * vol * b[i];
            }
        }
        return Ok(f);
    }
    let g = geometry(ctx)?;
    let ndof = g.nnode * g.dofs;
    let mut f = vec![0.0; ndof];
    match g.dim {
        Dim::D3 => {
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], q.point[2]);
                let (_, det) = jacobian3(ctx.coords, &sv.d)?;
                let w = det * q.weight;
                for (a, na) in sv.n.iter().enumerate() {
                    for i in 0..3 {
                        f[a * 3 + i] += na * b[i] * w;
                    }
                }
            }
        }
        Dim::D2 => {
            let t = check_thickness(ctx)?;
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (_, det) = jacobian2(ctx.coords, &sv.d)?;
                let w = det * q.weight * t;
                for (a, na) in sv.n.iter().enumerate() {
                    for i in 0..2 {
                        f[a * 2 + i] += na * b[i] * w;
                    }
                }
            }
        }
    }
    Ok(f)
}

/// Consistent nodal loads from a pressure `p` on a face / edge.
///
/// CalculiX uses two label families, both accepted for solid faces:
///
/// * `*DLOAD` addresses faces of volume elements with `P1..P6`
///   (`src/addizdofdload.f`, `src/addimdnodedload.f`: the label is read as
///   `sideload(1:1)=='P'` plus the face number in `sideload(2:2)`);
/// * `*SURFACE` / `*DSLOAD` use `S1..S6`.
///
/// Both refer to the same face numbering (`ifaceq`, `ifacet`, `ifacew` in the
/// original sources), so `S(n)` and `P(n)` are equivalent for solids. Plane
/// elements keep the `P1..P4` edge labels (`P1..P3` for triangles). Positive
/// pressure pushes into the element (inward normal).
pub fn pressure_vector(
    ctx: &ElementContext<'_>,
    face: FaceLabel,
    p: f64,
) -> Result<Vec<f64>, FemError> {
    if user::is_us3(&ctx.etype) {
        let _ = face;
        return user::us3_pressure_vector(ctx, p);
    }
    if user::is_u1(&ctx.etype) {
        return Err(FemError::UnsupportedLoad {
            etype: ctx.etype.clone(),
        });
    }
    if truss_dim(&ctx.etype).is_some() {
        return Err(FemError::UnsupportedLoad {
            etype: ctx.etype.clone(),
        });
    }
    let g = geometry(ctx)?;
    match g.dim {
        Dim::D3 => solid_pressure(ctx, &g, face, p),
        Dim::D2 => plane_pressure(ctx, &g, face, p),
    }
}

/// Consistent mass matrix (using [`Material::density`]).
///
/// A missing density yields a zero matrix; a negative density is an error.
/// Plane elements use `rho * thickness`; trusses use the axial contribution
/// only (a bar has no transverse inertia in the truss idealisation). Full
/// quadrature is used regardless of the stiffness rule, so the total mass is
/// exact also for reduced-integration elements.
pub fn element_mass(ctx: &ElementContext<'_>) -> Result<Vec<f64>, FemError> {
    if user::is_us3(&ctx.etype) {
        return user::us3_mass(ctx, ctx.thickness);
    }
    if user::is_u1(&ctx.etype) {
        return Err(FemError::Unsupported(ctx.etype.clone()));
    }
    let rho = match ctx.material.density {
        None => 0.0,
        Some(d) if d.is_finite() && d >= 0.0 => d,
        Some(d) => return Err(FemError::InvalidDensity { density: d }),
    };
    if let Some(dim) = truss_dim(&ctx.etype) {
        let (axis, len, area) = truss_geometry(ctx, dim)?;
        let d = dim.dofs();
        let ndof = 2 * d;
        let mut m = vec![0.0; ndof * ndof];
        let total = rho * area * len;
        for a in 0..2 {
            for b in 0..2 {
                let fac = if a == b { 2.0 } else { 1.0 } * total / 6.0;
                for i in 0..d {
                    for j in 0..d {
                        m[(a * d + i) * ndof + (b * d + j)] += fac * axis[i] * axis[j];
                    }
                }
            }
        }
        return Ok(m);
    }
    let g = geometry(ctx)?;
    let ndof = g.nnode * g.dofs;
    let mut m = vec![0.0; ndof * ndof];
    match g.dim {
        Dim::D3 => {
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], q.point[2]);
                let (_, det) = jacobian3(ctx.coords, &sv.d)?;
                add_consistent_mass(&mut m, g.nnode, 3, &sv.n, rho * det * q.weight);
            }
        }
        Dim::D2 => {
            let t = check_thickness(ctx)?;
            for q in full_rule(&ctx.etype) {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (_, det) = jacobian2(ctx.coords, &sv.d)?;
                add_consistent_mass(&mut m, g.nnode, 2, &sv.n, rho * det * q.weight * t);
            }
        }
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// Internal geometry description
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Dim {
    D2,
    D3,
}

impl Dim {
    fn dofs(self) -> usize {
        match self {
            Dim::D2 => 2,
            Dim::D3 => 3,
        }
    }
}

struct Geometry {
    shape: ShapeKind,
    dim: Dim,
    nnode: usize,
    dofs: usize,
}

fn truss_dim(etype: &ElementType) -> Option<Dim> {
    match etype {
        ElementType::T2D2 => Some(Dim::D2),
        ElementType::T3D2 => Some(Dim::D3),
        _ => None,
    }
}

fn geometry(ctx: &ElementContext<'_>) -> Result<Geometry, FemError> {
    use ElementType::*;
    let (shape, dim) = match &ctx.etype {
        C3D4 => (ShapeKind::Tet4, Dim::D3),
        C3D6 => (ShapeKind::Wedge6, Dim::D3),
        C3D8 | C3D8R | C3D8I => (ShapeKind::Hex8, Dim::D3),
        C3D10 => (ShapeKind::Tet10, Dim::D3),
        C3D15 => (ShapeKind::Wedge15, Dim::D3),
        C3D20 | C3D20R => (ShapeKind::Hex20, Dim::D3),
        CPS3 | CPE3 => (ShapeKind::Tri3, Dim::D2),
        CPS4 | CPS4R | CPE4 | CPE4R => (ShapeKind::Quad4, Dim::D2),
        CPS6 | CPE6 => (ShapeKind::Tri6, Dim::D2),
        CPS8 | CPS8R | CPE8 | CPE8R => (ShapeKind::Quad8, Dim::D2),
        other => return Err(FemError::Unsupported(other.clone())),
    };
    let nnode = shape.nnode();
    if ctx.coords.len() != nnode {
        return Err(FemError::NodeCount {
            etype: ctx.etype.clone(),
            expected: nnode,
            got: ctx.coords.len(),
        });
    }
    Ok(Geometry {
        shape,
        dim,
        nnode,
        dofs: dim.dofs(),
    })
}

fn check_thickness(ctx: &ElementContext<'_>) -> Result<f64, FemError> {
    if ctx.thickness.is_finite() && ctx.thickness > 0.0 {
        Ok(ctx.thickness)
    } else {
        Err(FemError::InvalidThickness {
            thickness: ctx.thickness,
        })
    }
}

/// Quadrature rule used for a solid element type.
///
/// `C3D6` uses the 2-point rule (triangle centroid x two Gauss points in
/// zeta, CalculiX `gauss3d7`), which is exact for its linear shape
/// functions; `C3D15` uses 9 points (3 x 3, CalculiX `gauss3d8`). The
/// 2-point wedge rule is reduced with respect to the triangular direction
/// and, exactly as in CalculiX, leaves one zero-energy mode besides the six
/// rigid-body modes (see the `stiffness_rank_*` test).
///
/// The rules are cached: element assembly evaluates thousands of identical
/// elements and must not rebuild (and allocate) the quadrature table on every
/// call.
fn solid_rule(etype: &ElementType) -> &'static [QuadPoint] {
    use ElementType::*;
    static HEX1: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::hex(1));
    static HEX2: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::hex(2));
    static HEX3: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::hex(3));
    static TET1: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tet(1));
    static TET4: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tet(4));
    static WEDGE12: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::wedge(1, 2));
    static WEDGE33: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::wedge(3, 3));
    match etype {
        C3D8 | C3D8I => &HEX2,
        C3D8R => &HEX1,
        C3D20 => &HEX3,
        C3D20R => &HEX2,
        C3D4 => &TET1,
        C3D10 => &TET4,
        C3D6 => &WEDGE12,
        C3D15 => &WEDGE33,
        _ => &[],
    }
}

/// Quadrature rule used for a plane element type.
fn plane_rule(etype: &ElementType) -> &'static [QuadPoint] {
    use ElementType::*;
    static TRI1: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tri(1));
    static TRI7: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tri(7));
    static QUAD1: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::quad(1));
    static QUAD2: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::quad(2));
    static QUAD3: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::quad(3));
    match etype {
        CPS3 | CPE3 => &TRI1,
        CPS6 | CPE6 => &TRI7,
        CPS4 | CPE4 => &QUAD2,
        CPS4R | CPE4R => &QUAD1,
        CPS8 | CPE8 => &QUAD3,
        CPS8R | CPE8R => &QUAD2,
        _ => &[],
    }
}

/// Full (non-reduced) quadrature rule used for geometric quantities, body
/// loads and consistent masses. Using full integration keeps the total
/// volume, mass and load exact also for reduced-integration elements.
fn full_rule(etype: &ElementType) -> &'static [QuadPoint] {
    use ElementType::*;
    static TET1: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tet(1));
    static TET4: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tet(4));
    static WEDGE32: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::wedge(3, 2));
    static WEDGE33: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::wedge(3, 3));
    static HEX2: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::hex(2));
    static HEX3: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::hex(3));
    static TRI3: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tri(3));
    static TRI7: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::tri(7));
    static QUAD2: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::quad(2));
    static QUAD3: LazyLock<Vec<QuadPoint>> = LazyLock::new(|| quadrature::quad(3));
    match etype {
        C3D4 => &TET1,
        C3D6 => &WEDGE32,
        C3D8 | C3D8R | C3D8I => &HEX2,
        C3D10 => &TET4,
        C3D15 => &WEDGE33,
        C3D20 | C3D20R => &HEX3,
        CPS3 | CPE3 => &TRI3,
        CPS6 | CPE6 => &TRI7,
        CPS4 | CPS4R | CPE4 | CPE4R => &QUAD2,
        CPS8 | CPS8R | CPE8 | CPE8R => &QUAD3,
        _ => &[],
    }
}

// ---------------------------------------------------------------------------
// Kinematics helpers
// ---------------------------------------------------------------------------

/// Jacobian matrix and determinant of a 3D isoparametric mapping.
fn jacobian3(coords: &[[f64; 3]], dlocal: &[[f64; 3]]) -> Result<([[f64; 3]; 3], f64), FemError> {
    let mut j = [[0.0; 3]; 3];
    for (a, x) in coords.iter().enumerate() {
        let dl = dlocal[a];
        for i in 0..3 {
            for k in 0..3 {
                j[i][k] += x[i] * dl[k];
            }
        }
    }
    let det = det3(j);
    if !det.is_finite() || det <= 0.0 {
        return Err(FemError::BadJacobian { det });
    }
    Ok((j, det))
}

/// Jacobian matrix and determinant of a 2D isoparametric mapping (x, y).
fn jacobian2(coords: &[[f64; 3]], dlocal: &[[f64; 3]]) -> Result<([[f64; 2]; 2], f64), FemError> {
    let mut j = [[0.0; 2]; 2];
    for (a, x) in coords.iter().enumerate() {
        let dl = dlocal[a];
        for i in 0..2 {
            for k in 0..2 {
                j[i][k] += x[i] * dl[k];
            }
        }
    }
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    if !det.is_finite() || det <= 0.0 {
        return Err(FemError::BadJacobian { det });
    }
    Ok((j, det))
}

fn inverse2(j: [[f64; 2]; 2], det: f64) -> [[f64; 2]; 2] {
    [
        [j[1][1] / det, -j[0][1] / det],
        [-j[1][0] / det, j[0][0] / det],
    ]
}

fn global_derivatives_into(dlocal: &[[f64; 3]], inv: &[[f64; 3]], dndx: &mut [[f64; 3]]) {
    for (out, dl) in dndx.iter_mut().zip(dlocal) {
        *out = [
            dl[0] * inv[0][0] + dl[1] * inv[1][0] + dl[2] * inv[2][0],
            dl[0] * inv[0][1] + dl[1] * inv[1][1] + dl[2] * inv[2][1],
            dl[0] * inv[0][2] + dl[1] * inv[1][2] + dl[2] * inv[2][2],
        ];
    }
}

/// Global derivatives for a 2D mapping (third component zero).
fn global_derivatives2_into(dlocal: &[[f64; 3]], inv: [[f64; 2]; 2], dndx: &mut [[f64; 3]]) {
    for (out, dl) in dndx.iter_mut().zip(dlocal) {
        *out = [
            dl[0] * inv[0][0] + dl[1] * inv[1][0],
            dl[0] * inv[0][1] + dl[1] * inv[1][1],
            0.0,
        ];
    }
}

fn b_matrix_3d_into(dndx: &[[f64; 3]], nnode: usize, b: &mut [f64]) {
    let ndof = nnode * 3;
    b[..6 * ndof].fill(0.0);
    for (a, d) in dndx.iter().enumerate() {
        let c = a * 3;
        let (dx, dy, dz) = (d[0], d[1], d[2]);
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
}

fn b_matrix_plane_into(dndx: &[[f64; 3]], nnode: usize, b: &mut [f64]) {
    let ndof = nnode * 2;
    b[..3 * ndof].fill(0.0);
    for (a, d) in dndx.iter().enumerate() {
        let c = a * 2;
        b[c] = d[0];
        b[ndof + c + 1] = d[1];
        b[2 * ndof + c] = d[1];
        b[2 * ndof + c + 1] = d[0];
    }
}

/// `out += w * A^T * D * B` for matrices with `m` strain rows.
#[expect(
    clippy::too_many_arguments,
    reason = "dense element matrix dimensions and slices are passed explicitly"
)]
fn add_bt_db_rect(
    out: &mut [f64],
    na: usize,
    nb: usize,
    a: &[f64],
    b: &[f64],
    m: usize,
    d: &[f64],
    w: f64,
) {
    let mut db = vec![0.0; m * nb];
    add_bt_db_rect_into(out, na, nb, a, b, m, d, w, &mut db);
}

/// Scratch-buffer variant of [`add_bt_db_rect`]; `db` must hold `m * nb`
/// values and is fully overwritten.
#[expect(
    clippy::too_many_arguments,
    reason = "dense element matrix dimensions and scratch slices are passed explicitly"
)]
fn add_bt_db_rect_into(
    out: &mut [f64],
    na: usize,
    nb: usize,
    a: &[f64],
    b: &[f64],
    m: usize,
    d: &[f64],
    w: f64,
    db: &mut [f64],
) {
    let db = &mut db[..m * nb];
    db.fill(0.0);
    for i in 0..m {
        for k in 0..m {
            let dik = d[i * m + k];
            if dik != 0.0 {
                for j in 0..nb {
                    db[i * nb + j] += dik * b[k * nb + j];
                }
            }
        }
    }
    for i in 0..na {
        for j in 0..nb {
            let mut s = 0.0;
            for r in 0..m {
                s += a[r * na + i] * db[r * nb + j];
            }
            out[i * nb + j] += w * s;
        }
    }
}

/// `k += w * B^T * D * B` for a square symmetric element matrix.
///
/// Only the upper triangle of `B^T D B` is computed and mirrored, halving the
/// inner products while keeping each stored entry's summation order identical
/// to [`add_bt_db_rect`].
fn add_bt_db_sym_into(
    out: &mut [f64],
    ndof: usize,
    b: &[f64],
    m: usize,
    d: &[f64],
    w: f64,
    db: &mut [f64],
) {
    let db = &mut db[..m * ndof];
    db.fill(0.0);
    for i in 0..m {
        for k in 0..m {
            let dik = d[i * m + k];
            if dik != 0.0 {
                for j in 0..ndof {
                    db[i * ndof + j] += dik * b[k * ndof + j];
                }
            }
        }
    }
    for i in 0..ndof {
        for j in i..ndof {
            let mut s = 0.0;
            for r in 0..m {
                s += b[r * ndof + i] * db[r * ndof + j];
            }
            let value = w * s;
            out[i * ndof + j] += value;
            if j != i {
                out[j * ndof + i] += value;
            }
        }
    }
}

/// `k += w * B^T * D * B`.
fn add_bt_db(k: &mut [f64], ndof: usize, b: &[f64], m: usize, d: &[f64], w: f64) {
    add_bt_db_rect(k, ndof, ndof, b, b, m, d, w);
}

/// `m += w * N_a * N_b` for every displacement component.
fn add_consistent_mass(m: &mut [f64], nnode: usize, dofs: usize, n: &[f64], w: f64) {
    let ndof = nnode * dofs;
    for a in 0..nnode {
        for b in 0..nnode {
            let v = w * n[a] * n[b];
            if v == 0.0 {
                continue;
            }
            for c in 0..dofs {
                m[(a * dofs + c) * ndof + (b * dofs + c)] += v;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Solid elements
// ---------------------------------------------------------------------------

fn solid_stiffness_into(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    k: &mut [f64],
) -> Result<(), FemError> {
    if matches!(ctx.etype, ElementType::C3D8I) {
        return c3d8i_stiffness_into(ctx, k);
    }
    if matches!(ctx.etype, ElementType::C3D8R) {
        return c3d8r_stiffness_into(ctx, k);
    }
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let ndof = g.nnode * 3;
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut b = vec![0.0; 6 * ndof];
    let mut db = vec![0.0; 6 * ndof];
    for q in solid_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            q.point[2],
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian3(ctx.coords, &dloc[..g.nnode])?;
        let Some(inv) = inv3(j) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&dloc[..g.nnode], &inv, &mut dndx[..g.nnode]);
        b_matrix_3d_into(&dndx[..g.nnode], g.nnode, &mut b);
        add_bt_db_sym_into(k, ndof, &b, 6, d.as_flattened(), det * q.weight, &mut db);
    }
    Ok(())
}

fn solid_results(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    if matches!(ctx.etype, ElementType::C3D8I) {
        return c3d8i_results(ctx, u);
    }
    if matches!(ctx.etype, ElementType::C3D8R) {
        return c3d8r_results(ctx, u);
    }
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let ndof = g.nnode * 3;
    let mut out = Vec::with_capacity(solid_rule(&ctx.etype).len());
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut b = vec![0.0; 6 * ndof];
    for q in solid_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            q.point[2],
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian3(ctx.coords, &dloc[..g.nnode])?;
        let Some(inv) = inv3(j) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&dloc[..g.nnode], &inv, &mut dndx[..g.nnode]);
        b_matrix_3d_into(&dndx[..g.nnode], g.nnode, &mut b);
        let mut strain = [0.0; 6];
        for (r, e) in strain.iter_mut().enumerate() {
            let mut s = 0.0;
            for c in 0..ndof {
                s += b[r * ndof + c] * u[c];
            }
            *e = s;
        }
        let stress = material::mul_d6(&d, &strain);
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(e, s)| e * s)
                .sum::<f64>();
        let mut point = [0.0; 3];
        for (a, x) in ctx.coords.iter().enumerate() {
            for i in 0..3 {
                point[i] += n[a] * x[i];
            }
        }
        out.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(out)
}

// --- C3D8R: mean strain + Flanagan-Belytschko hourglass control -----------

/// Volume-averaged strain-displacement operator of an 8-node brick and its
/// volume.
///
/// Reproduces the operator of `../src/shape8hr.f` (eq. 16 of Flanagan &
/// Belytschko, 1981):
///
/// ```text
/// B_avg(i,a) = (1/V) * integral_V dN_a/dx_i dV
///            = (1/V) * surface_integral N_a n_i dS
/// ```
///
/// The surface form is integrated with 2x2 Gauss on each bilinear face,
/// which is exact for the trilinear hexahedron and avoids the very long
/// closed-form expressions of `shape8hr.f`.  For a parallelepiped it is
/// identical (up to round-off) to the centre derivative.
fn hex8_mean_strain(coords: &[[f64; 3]]) -> Result<([[f64; 3]; 8], f64), FemError> {
    let mut volume = 0.0;
    for q in quadrature::hex(2) {
        let sv = shape::hex8(q.point[0], q.point[1], q.point[2]);
        let (_, det) = jacobian3(coords, &sv.d)?;
        volume += det * q.weight;
    }
    if !volume.is_finite() || volume <= 0.0 {
        return Err(FemError::BadJacobian { det: volume });
    }

    let mut centroid = [0.0; 3];
    for x in coords {
        for i in 0..3 {
            centroid[i] += x[i] / coords.len() as f64;
        }
    }

    let mut integral = [[0.0; 3]; 8];
    for face in 1..=6u8 {
        let Some((_, nodes)) = solid_face(&ElementType::C3D8, face) else {
            continue;
        };
        // Outward orientation of this face (the node loop may be clockwise
        // or counter-clockwise depending on the face).
        let sc = shape::quad4(0.0, 0.0);
        let mut fc = [0.0; 3];
        let mut tu = [0.0; 3];
        let mut tv = [0.0; 3];
        for (a, &n) in nodes.iter().enumerate() {
            let x = coords[n];
            for i in 0..3 {
                fc[i] += sc.n[a] * x[i];
                tu[i] += sc.d[a][0] * x[i];
                tv[i] += sc.d[a][1] * x[i];
            }
        }
        let nv = cross(tu, tv);
        let outward = [
            fc[0] - centroid[0],
            fc[1] - centroid[1],
            fc[2] - centroid[2],
        ];
        let sign = if dot(nv, outward) >= 0.0 { 1.0 } else { -1.0 };

        for q in quadrature::quad(2) {
            let sv = shape::quad4(q.point[0], q.point[1]);
            let mut gu = [0.0; 3];
            let mut gv = [0.0; 3];
            for (a, &n) in nodes.iter().enumerate() {
                let x = coords[n];
                for i in 0..3 {
                    gu[i] += sv.d[a][0] * x[i];
                    gv[i] += sv.d[a][1] * x[i];
                }
            }
            let normal = cross(gu, gv);
            for (a, &n) in nodes.iter().enumerate() {
                for i in 0..3 {
                    integral[n][i] += sv.n[a] * sign * normal[i] * q.weight;
                }
            }
        }
    }

    let mut b_avg = [[0.0; 3]; 8];
    for (a, d) in b_avg.iter_mut().enumerate() {
        for i in 0..3 {
            d[i] = integral[a][i] / volume;
        }
    }
    Ok((b_avg, volume))
}

/// The four orthogonal hourglass vectors `gs` of `shape8hr.f`.
fn hex8_hourglass_vectors(b_avg: &[[f64; 3]; 8], coords: &[[f64; 3]]) -> [[f64; 4]; 8] {
    // `gb` from `shape8hr.f`, reshaped column-major (8 rows, 4 columns).
    const GB: [[f64; 4]; 8] = [
        [1.0, 1.0, 1.0, -1.0],
        [1.0, -1.0, -1.0, 1.0],
        [-1.0, -1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0, 1.0],
        [-1.0, -1.0, 1.0, 1.0],
        [-1.0, 1.0, -1.0, -1.0],
        [1.0, 1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0, -1.0],
    ];
    // sum(i,j) = sum_l shp(l,i) * xl(l,j) = (B_avg * x_j^T)(i,j).
    let mut sum = [[0.0; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            sum[i][j] = (0..3).map(|l| b_avg[i][l] * coords[j][l]).sum();
        }
    }
    let mut gs = [[0.0; 4]; 8];
    for i in 0..8 {
        for k in 0..4 {
            gs[i][k] = GB[i][k] - (0..8).map(|j| sum[i][j] * GB[j][k]).sum::<f64>();
        }
    }
    gs
}

/// Hourglass modulus used by CalculiX (`elas(1)`, the isotropic Young's
/// modulus).  For a non-isotropic material `materialdata_me` returns the
/// first elasticity constant instead, which is reproduced by `D[0][0]`.
fn hourglass_modulus(ctx: &ElementContext<'_>, d: &[[f64; 6]; 6]) -> f64 {
    match material::elastic_params(ctx.material) {
        Ok((young, _)) => young,
        Err(_) => d[0][0],
    }
}

fn c3d8r_stiffness_into(ctx: &ElementContext<'_>, k: &mut [f64]) -> Result<(), FemError> {
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let (b_avg, volume) = hex8_mean_strain(ctx.coords)?;
    let ndof = 24;
    let mut b = vec![0.0; 6 * ndof];
    let mut db = vec![0.0; 6 * ndof];
    b_matrix_3d_into(&b_avg, 8, &mut b);
    add_bt_db_sym_into(k, ndof, &b, 6, d.as_flattened(), volume, &mut db);

    let gs = hex8_hourglass_vectors(&b_avg, ctx.coords);
    let mut scalar = Vec::with_capacity(4 * 8);
    for m in 0..4 {
        for node in &gs {
            scalar.push(node[m]);
        }
    }
    let a = hourglass::stiffness_parameter(&b_avg, volume);
    let coefficient = hourglass_modulus(ctx, &d) * a;
    hourglass::add_hourglass_stiffness_components(k, 8, 3, &scalar, coefficient);
    Ok(())
}

fn c3d8r_results(
    ctx: &ElementContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let (b_avg, _) = hex8_mean_strain(ctx.coords)?;
    let mut b = vec![0.0; 6 * 24];
    b_matrix_3d_into(&b_avg, 8, &mut b);
    let mut strain = [0.0; 6];
    for (r, e) in strain.iter_mut().enumerate() {
        *e = (0..24).map(|c| b[r * 24 + c] * u[c]).sum();
    }
    let stress = material::mul_d6(&d, &strain);
    let energy = 0.5
        * strain
            .iter()
            .zip(stress.iter())
            .map(|(e, s)| e * s)
            .sum::<f64>();
    // shape8hr.f sets all shape functions to 1/8, i.e. the element centroid.
    let mut point = [0.0; 3];
    for x in ctx.coords {
        for i in 0..3 {
            point[i] += x[i] / 8.0;
        }
    }
    Ok(vec![IntegrationPointResult {
        point,
        strain,
        stress,
        energy,
    }])
}

// --- C3D20R: expansion-layer hourglass control ---------------------------

/// Stabilise the six (or, for a thin layer, twelve) spurious modes of a
/// `C3D20R` expanded solid.
///
/// `C3D20R` is not hourglass-controlled by `e_c3d.f` (the `hgstiffness.f`
/// call is guarded by `C3D8R` only), but the 2x2x2 rule leaves six zero
/// modes beyond the six rigid-body modes.  A single layer of a composite
/// shell is thin enough that the assembled multi-layer tangent can expose
/// them; this routine adds the orthogonal Flanagan–Belytschko-style modes
/// obtained from the null space of the reduced `B` matrix.
///
/// The native `element_stiffness` path is untouched (bit-identical); only
/// [`crate::expanded::l_stiffness`] calls this for an explicit `L` context.
pub fn c3d20r_hourglass_control(
    ctx: &ElementContext<'_>,
) -> Result<hourglass::HourglassControl, FemError> {
    let g = geometry(ctx)?;
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let ndof = g.nnode * 3;
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];

    let mut b_red = Vec::new();
    for q in solid_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            q.point[2],
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian3(ctx.coords, &dloc[..g.nnode])?;
        let Some(inv) = inv3(j) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&dloc[..g.nnode], &inv, &mut dndx[..g.nnode]);
        let mut b = vec![0.0; 6 * ndof];
        b_matrix_3d_into(&dndx[..g.nnode], g.nnode, &mut b);
        b_red.extend_from_slice(&b);
    }

    // Volume mean operator with the 3x3x3 rule.
    let mut b_avg = vec![[0.0; 3]; g.nnode];
    let mut volume = 0.0;
    for q in full_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            q.point[2],
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian3(ctx.coords, &dloc[..g.nnode])?;
        let Some(inv) = inv3(j) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&dloc[..g.nnode], &inv, &mut dndx[..g.nnode]);
        for (a, dd) in dndx[..g.nnode].iter().enumerate() {
            for i in 0..3 {
                b_avg[a][i] += dd[i] * det * q.weight;
            }
        }
        volume += det * q.weight;
    }
    for row in &mut b_avg {
        for v in row {
            *v /= volume;
        }
    }

    let mut rigid = Vec::with_capacity(6);
    for c in 0..3 {
        let mut m = vec![0.0; ndof];
        for node in 0..g.nnode {
            m[node * 3 + c] = 1.0;
        }
        rigid.push(m);
    }
    for axis in 0..3 {
        let mut m = vec![0.0; ndof];
        for (node, x) in ctx.coords.iter().enumerate() {
            let (i, j) = match axis {
                0 => (1, 2),
                1 => (2, 0),
                _ => (0, 1),
            };
            m[node * 3 + i] = -x[j];
            m[node * 3 + j] = x[i];
        }
        rigid.push(m);
    }
    let refs: Vec<&[f64]> = rigid.iter().map(|v| v.as_slice()).collect();
    let control = hourglass::orthogonal_hourglass_modes(
        &b_red,
        solid_rule(&ctx.etype).len() * 6,
        ndof,
        &refs,
        (g.nnode as f64).sqrt(),
    )?;
    let _ = (b_avg, volume, &d);
    Ok(control)
}

/// Add the `C3D20R` expansion-layer hourglass stiffness to `k`.
pub(crate) fn c3d20r_hourglass_into(
    ctx: &ElementContext<'_>,
    k: &mut [f64],
) -> Result<(), FemError> {
    let g = geometry(ctx)?;
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let ndof = g.nnode * 3;
    let control = c3d20r_hourglass_control(ctx)?;
    if control.is_empty() {
        return Ok(());
    }
    // Mean operator at the full rule (used only for the FB amplitude).
    let mut b_avg = vec![[0.0; 3]; g.nnode];
    let mut volume = 0.0;
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];
    for q in full_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            q.point[2],
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (jac, det) = jacobian3(ctx.coords, &dloc[..g.nnode])?;
        let Some(inv) = inv3(jac) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&dloc[..g.nnode], &inv, &mut dndx[..g.nnode]);
        for (a, dd) in dndx[..g.nnode].iter().enumerate() {
            for i in 0..3 {
                b_avg[a][i] += dd[i] * det * q.weight;
            }
        }
        volume += det * q.weight;
    }
    for row in &mut b_avg {
        for v in row {
            *v /= volume;
        }
    }
    // The through-thickness derivative scales as 1/t.  Drop it and scale the
    // FB parameter by (t/L)^2 so the hourglass energy is of plate-bending
    // order (E t^3/L^2), not membrane/through-thickness order (E t/L^2).
    // The factor 2 calibrates the FB 0.005 constant to the plate-bending
    // stiffness (the uncalibrated 1/t value over-stiffened `shell3` by ~1000x).
    let mut axis_var = [0.0_f64; 3];
    for row in &b_avg {
        for i in 0..3 {
            axis_var[i] += row[i] * row[i];
        }
    }
    let normal_axis = (0..3)
        .max_by(|&a, &b| axis_var[a].total_cmp(&axis_var[b]))
        .unwrap_or(2);
    for row in &mut b_avg {
        row[normal_axis] = 0.0;
    }
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for x in ctx.coords {
        for i in 0..3 {
            lo[i] = lo[i].min(x[i]);
            hi[i] = hi[i].max(x[i]);
        }
    }
    let thickness = hi[normal_axis] - lo[normal_axis];
    let in_plane = (0..3)
        .filter(|&i| i != normal_axis)
        .map(|i| hi[i] - lo[i])
        .fold(0.0_f64, f64::max);
    let aspect = if in_plane > 0.0 && thickness > 0.0 {
        thickness / in_plane
    } else {
        1.0
    };
    let a = hourglass::stiffness_parameter(&b_avg, volume) * aspect * aspect * 2.0;
    let modulus = hourglass_modulus(ctx, &d);
    hourglass::add_hourglass_stiffness(k, ndof, &control, modulus * a);
    Ok(())
}

// --- C3D8I: incompatible modes ---------------------------------------------

struct EnhancedGp {
    point: [f64; 3],
    weight: f64,
    bu: [f64; 6 * 24],
    ba: [f64; 6 * 9],
}

impl EnhancedGp {
    fn zero() -> Self {
        Self {
            point: [0.0; 3],
            weight: 0.0,
            bu: [0.0; 6 * 24],
            ba: [0.0; 6 * 9],
        }
    }
}

/// Build the standard and enhanced strain-displacement matrices of a C3D8I
/// element at all 2x2x2 Gauss points.
fn c3d8i_terms(coords: &[[f64; 3]]) -> Result<[EnhancedGp; 8], FemError> {
    let nnode = 8;
    let center = shape::hex8(0.0, 0.0, 0.0);
    let (j0, det0) = jacobian3(coords, &center.d)?;
    let Some(inv0) = inv3(j0) else {
        return Err(FemError::BadJacobian { det: det0 });
    };
    let mut terms: [EnhancedGp; 8] = std::array::from_fn(|_| EnhancedGp::zero());
    let mut dndx = [[0.0; 3]; 8];
    for (slot, q) in terms.iter_mut().zip(solid_rule(&ElementType::C3D8I)) {
        // `hex8` is cheap at 8 nodes; the per-point vectors are needed for the
        // enhanced modes as well.
        let sv = shape::hex8(q.point[0], q.point[1], q.point[2]);
        let (j, det) = jacobian3(coords, &sv.d)?;
        let Some(inv) = inv3(j) else {
            return Err(FemError::BadJacobian { det });
        };
        global_derivatives_into(&sv.d, &inv, &mut dndx);
        b_matrix_3d_into(&dndx, nnode, &mut slot.bu);

        let (xi, eta, zeta) = (q.point[0], q.point[1], q.point[2]);
        let local_modes = [
            [-2.0 * xi, 0.0, 0.0],
            [0.0, -2.0 * eta, 0.0],
            [0.0, 0.0, -2.0 * zeta],
        ];
        let scale = det0 / det;
        slot.ba.fill(0.0);
        for (m, dml) in local_modes.iter().enumerate() {
            let g = [
                (dml[0] * inv0[0][0] + dml[1] * inv0[1][0] + dml[2] * inv0[2][0]) * scale,
                (dml[0] * inv0[0][1] + dml[1] * inv0[1][1] + dml[2] * inv0[2][1]) * scale,
                (dml[0] * inv0[0][2] + dml[1] * inv0[1][2] + dml[2] * inv0[2][2]) * scale,
            ];
            for c in 0..3 {
                let col = m * 3 + c;
                match c {
                    0 => {
                        slot.ba[col] = g[0];
                        slot.ba[3 * 9 + col] = g[1];
                        slot.ba[4 * 9 + col] = g[2];
                    }
                    1 => {
                        slot.ba[9 + col] = g[1];
                        slot.ba[3 * 9 + col] = g[0];
                        slot.ba[5 * 9 + col] = g[2];
                    }
                    _ => {
                        slot.ba[2 * 9 + col] = g[2];
                        slot.ba[4 * 9 + col] = g[0];
                        slot.ba[5 * 9 + col] = g[1];
                    }
                }
            }
        }
        for (a, x) in coords.iter().enumerate() {
            for i in 0..3 {
                slot.point[i] += sv.n[a] * x[i];
            }
        }
        slot.weight = det * q.weight;
    }
    debug_assert_eq!(terms.len(), 8);
    Ok(terms)
}

fn c3d8i_enhanced_matrices(terms: &[EnhancedGp; 8], d: &[[f64; 6]; 6]) -> (Vec<f64>, Vec<f64>) {
    let mut kaa = vec![0.0; 9 * 9];
    let mut kau = vec![0.0; 9 * 24];
    for t in terms {
        add_bt_db(&mut kaa, 9, &t.ba, 6, d.as_flattened(), t.weight);
        add_bt_db_rect(&mut kau, 9, 24, &t.ba, &t.bu, 6, d.as_flattened(), t.weight);
    }
    (kaa, kau)
}

fn c3d8i_stiffness_into(ctx: &ElementContext<'_>, kuu: &mut [f64]) -> Result<(), FemError> {
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let terms = c3d8i_terms(ctx.coords)?;
    kuu.fill(0.0);
    let mut db = vec![0.0; 6 * 24];
    for t in &terms {
        add_bt_db_sym_into(kuu, 24, &t.bu, 6, d.as_flattened(), t.weight, &mut db);
    }
    let (kaa, kau) = c3d8i_enhanced_matrices(&terms, &d);
    let inv = inverse_n(&kaa, 9)?;
    // tmat = Kaa^-1 * Kau  (9 x 24)
    let mut tmat = vec![0.0; 9 * 24];
    for i in 0..9 {
        for j in 0..24 {
            let mut s = 0.0;
            for k in 0..9 {
                s += inv[i * 9 + k] * kau[k * 24 + j];
            }
            tmat[i * 24 + j] = s;
        }
    }
    // K = Kuu - Kau^T * tmat
    for i in 0..24 {
        for j in 0..24 {
            let mut s = 0.0;
            for k in 0..9 {
                s += kau[k * 24 + i] * tmat[k * 24 + j];
            }
            kuu[i * 24 + j] -= s;
        }
    }
    Ok(())
}

fn c3d8i_results(
    ctx: &ElementContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    let d = material::d6_oriented(ctx.material, ctx.orientation)?;
    let terms = c3d8i_terms(ctx.coords)?;
    let (kaa, kau) = c3d8i_enhanced_matrices(&terms, &d);
    let inv = inverse_n(&kaa, 9)?;
    // alpha = -Kaa^-1 * Kau * u
    let mut rhs = [0.0; 9];
    for (i, r) in rhs.iter_mut().enumerate() {
        let mut s = 0.0;
        for j in 0..24 {
            s += kau[i * 24 + j] * u[j];
        }
        *r = s;
    }
    let mut alpha = [0.0; 9];
    for (i, a) in alpha.iter_mut().enumerate() {
        let mut s = 0.0;
        for k in 0..9 {
            s += inv[i * 9 + k] * rhs[k];
        }
        *a = -s;
    }
    let mut out = Vec::with_capacity(terms.len());
    for t in &terms {
        let mut strain = [0.0; 6];
        for (r, e) in strain.iter_mut().enumerate() {
            let mut s = 0.0;
            for c in 0..24 {
                s += t.bu[r * 24 + c] * u[c];
            }
            for c in 0..9 {
                s += t.ba[r * 9 + c] * alpha[c];
            }
            *e = s;
        }
        let stress = material::mul_d6(&d, &strain);
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(e, s)| e * s)
                .sum::<f64>();
        out.push(IntegrationPointResult {
            point: t.point,
            strain,
            stress,
            energy,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Plane elements
// ---------------------------------------------------------------------------

fn plane_d3(ctx: &ElementContext<'_>) -> Result<[[f64; 3]; 3], FemError> {
    match ctx.etype.family() {
        ElementFamily::PlaneStress => {
            material::plane_stress_d3_oriented(ctx.material, ctx.orientation)
        }
        ElementFamily::PlaneStrain => {
            material::plane_strain_d3_oriented(ctx.material, ctx.orientation)
        }
        _ => Err(FemError::Unsupported(ctx.etype.clone())),
    }
}

fn plane_d4(ctx: &ElementContext<'_>) -> Result<[[f64; 4]; 4], FemError> {
    match ctx.etype.family() {
        ElementFamily::PlaneStress => {
            material::plane_stress_d4_oriented(ctx.material, ctx.orientation)
        }
        ElementFamily::PlaneStrain => {
            material::plane_strain_d4_oriented(ctx.material, ctx.orientation)
        }
        _ => Err(FemError::Unsupported(ctx.etype.clone())),
    }
}

fn plane_stiffness_into(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    k: &mut [f64],
) -> Result<(), FemError> {
    if matches!(ctx.etype, ElementType::CPS4R | ElementType::CPE4R) {
        return plane4r_stiffness_into(ctx, g, k);
    }
    let t = check_thickness(ctx)?;
    let d = plane_d3(ctx)?;
    let ndof = g.nnode * 2;
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut b = vec![0.0; 3 * ndof];
    let mut db = vec![0.0; 3 * ndof];
    for q in plane_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            0.0,
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian2(ctx.coords, &dloc[..g.nnode])?;
        let inv = inverse2(j, det);
        global_derivatives2_into(&dloc[..g.nnode], inv, &mut dndx[..g.nnode]);
        b_matrix_plane_into(&dndx[..g.nnode], g.nnode, &mut b);
        add_bt_db_sym_into(
            k,
            ndof,
            &b,
            3,
            d.as_flattened(),
            det * q.weight * t,
            &mut db,
        );
    }
    Ok(())
}

fn plane_results(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    if matches!(ctx.etype, ElementType::CPS4R | ElementType::CPE4R) {
        return plane4r_results(ctx, u);
    }
    let d4 = plane_d4(ctx)?;
    let ndof = g.nnode * 2;
    let mut out = Vec::with_capacity(plane_rule(&ctx.etype).len());
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut dndx = [[0.0; 3]; MAX_SHAPE_NODES];
    let mut b = vec![0.0; 3 * ndof];
    for q in plane_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            0.0,
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (j, det) = jacobian2(ctx.coords, &dloc[..g.nnode])?;
        let inv = inverse2(j, det);
        global_derivatives2_into(&dloc[..g.nnode], inv, &mut dndx[..g.nnode]);
        b_matrix_plane_into(&dndx[..g.nnode], g.nnode, &mut b);
        let mut e3 = [0.0; 3];
        for (r, e) in e3.iter_mut().enumerate() {
            let mut s = 0.0;
            for c in 0..ndof {
                s += b[r * ndof + c] * u[c];
            }
            *e = s;
        }
        let strain4 = [e3[0], e3[1], 0.0, e3[2]];
        let stress4 = material::mul_d4(&d4, &strain4);
        let strain = [e3[0], e3[1], 0.0, e3[2], 0.0, 0.0];
        let stress = [stress4[0], stress4[1], stress4[2], stress4[3], 0.0, 0.0];
        let energy = 0.5
            * strain
                .iter()
                .zip(stress.iter())
                .map(|(e, s)| e * s)
                .sum::<f64>();
        let mut point = [0.0; 3];
        for (a, x) in ctx.coords.iter().enumerate() {
            for i in 0..3 {
                point[i] += n[a] * x[i];
            }
        }
        out.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Reduced plane elements: mean strain + hourglass control
// ---------------------------------------------------------------------------

/// Area-averaged strain-displacement operator of a quadrilateral and its
/// area.
///
/// Uses the boundary form `integral(dN_a/dx_i dA) = contour(N_a n_i ds)`,
/// which is the two-dimensional counterpart of `shape8hr.f` (eq. 16 of
/// Flanagan & Belytschko).  `coords` are the element nodes; only `x` and `y`
/// are used.
fn plane_mean_strain(
    ctx: &ElementContext<'_>,
    g: &Geometry,
) -> Result<(Vec<[f64; 3]>, f64), FemError> {
    let mut area = 0.0;
    let mut n = [0.0; MAX_SHAPE_NODES];
    let mut dloc = [[0.0; 3]; MAX_SHAPE_NODES];
    for q in full_rule(&ctx.etype) {
        shape::evaluate_into(
            g.shape,
            q.point[0],
            q.point[1],
            0.0,
            &mut n[..g.nnode],
            &mut dloc[..g.nnode],
        );
        let (_, det) = jacobian2(ctx.coords, &dloc[..g.nnode])?;
        area += det * q.weight;
    }
    if !area.is_finite() || area <= 0.0 {
        return Err(FemError::BadJacobian { det: area });
    }

    let mut integral = vec![[0.0; 3]; g.nnode];
    let edges = match ctx.etype {
        ElementType::CPS4R | ElementType::CPE4R => 4,
        _ => {
            return Err(FemError::Unsupported(ctx.etype.clone()));
        }
    };
    for edge in 1..=edges {
        let Some(nodes) = plane_edge(&ctx.etype, edge) else {
            continue;
        };
        // Edges are listed counter-clockwise, so `(t_y, -t_x)` is the
        // outward normal times the line Jacobian (no normalisation needed:
        // `ds = |t| du` cancels `1/|t|`).
        for q in quadrature::line(3) {
            let (n, d) = shape::line_shape(nodes.len(), q.point[0]);
            let mut tangent = [0.0; 2];
            for (a, &node) in nodes.iter().enumerate() {
                tangent[0] += d[a] * ctx.coords[node][0];
                tangent[1] += d[a] * ctx.coords[node][1];
            }
            for (a, &node) in nodes.iter().enumerate() {
                integral[node][0] += n[a] * tangent[1] * q.weight;
                integral[node][1] -= n[a] * tangent[0] * q.weight;
            }
        }
    }

    let mut b_avg = vec![[0.0; 3]; g.nnode];
    for (a, b) in b_avg.iter_mut().enumerate() {
        b[0] = integral[a][0] / area;
        b[1] = integral[a][1] / area;
    }
    Ok((b_avg, area))
}

/// Two-dimensional orthogonal hourglass vector of the 4-node quadrilateral
/// (restriction of the third `gs` column of `shape8hr.f`).
fn quad4_hourglass_vector(b_avg: &[[f64; 3]], coords: &[[f64; 3]]) -> [f64; 4] {
    const GB: [f64; 4] = [1.0, -1.0, 1.0, -1.0];
    let mut sum = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            sum[i][j] = (0..2).map(|l| b_avg[i][l] * coords[j][l]).sum();
        }
    }
    let mut gs = [0.0; 4];
    for i in 0..4 {
        gs[i] = GB[i] - (0..4).map(|j| sum[i][j] * GB[j]).sum::<f64>();
    }
    gs
}

fn plane4r_stiffness_into(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    k: &mut [f64],
) -> Result<(), FemError> {
    let t = check_thickness(ctx)?;
    let d = plane_d3(ctx)?;
    let (b_avg, area) = plane_mean_strain(ctx, g)?;
    let ndof = g.nnode * 2;
    let mut b = vec![0.0; 3 * ndof];
    let mut db = vec![0.0; 3 * ndof];
    b_matrix_plane_into(&b_avg, g.nnode, &mut b);
    add_bt_db_sym_into(k, ndof, &b, 3, d.as_flattened(), area * t, &mut db);

    let gs = quad4_hourglass_vector(&b_avg, ctx.coords);
    let a = hourglass::stiffness_parameter(&b_avg, area * t);
    let mut modulus = d[0][0];
    if let Ok((young, _)) = material::elastic_params(ctx.material) {
        modulus = young;
    }
    hourglass::add_hourglass_stiffness_components(k, g.nnode, 2, &gs, modulus * a);
    Ok(())
}

fn plane4r_results(
    ctx: &ElementContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    let d4 = plane_d4(ctx)?;
    let (b_avg, _) = plane_mean_strain(ctx, &geometry(ctx)?)?;
    let ndof = 8;
    let mut b = vec![0.0; 3 * ndof];
    b_matrix_plane_into(&b_avg, 4, &mut b);
    let mut e3 = [0.0; 3];
    for (r, e) in e3.iter_mut().enumerate() {
        *e = (0..ndof).map(|c| b[r * ndof + c] * u[c]).sum();
    }
    let strain4 = [e3[0], e3[1], 0.0, e3[2]];
    let stress4 = material::mul_d4(&d4, &strain4);
    let strain = [e3[0], e3[1], 0.0, e3[2], 0.0, 0.0];
    let stress = [stress4[0], stress4[1], stress4[2], stress4[3], 0.0, 0.0];
    let energy = 0.5
        * strain
            .iter()
            .zip(stress.iter())
            .map(|(e, s)| e * s)
            .sum::<f64>();
    let mut point = [0.0; 3];
    for x in ctx.coords {
        for i in 0..3 {
            point[i] += x[i] / 4.0;
        }
    }
    Ok(vec![IntegrationPointResult {
        point,
        strain,
        stress,
        energy,
    }])
}

// ---------------------------------------------------------------------------
// Truss elements
// ---------------------------------------------------------------------------

/// Unit axis, length and cross-sectional area of a truss element.
fn truss_geometry(ctx: &ElementContext<'_>, dim: Dim) -> Result<([f64; 3], f64, f64), FemError> {
    if ctx.coords.len() != 2 {
        return Err(FemError::NodeCount {
            etype: ctx.etype.clone(),
            expected: 2,
            got: ctx.coords.len(),
        });
    }
    let area = check_thickness(ctx)?;
    let d = dim.dofs();
    let mut delta = [0.0; 3];
    for i in 0..d {
        delta[i] = ctx.coords[1][i] - ctx.coords[0][i];
    }
    let len = (0..d).map(|i| delta[i] * delta[i]).sum::<f64>().sqrt();
    if !len.is_finite() || len <= 0.0 {
        return Err(FemError::Degenerate(format!("truss length {len}")));
    }
    let mut axis = [0.0; 3];
    for i in 0..d {
        axis[i] = delta[i] / len;
    }
    Ok((axis, len, area))
}

fn truss_stiffness_into(ctx: &ElementContext<'_>, out: &mut Vec<f64>) -> Result<(), FemError> {
    let dim = truss_dim(&ctx.etype).ok_or_else(|| FemError::Unsupported(ctx.etype.clone()))?;
    let (axis, len, area) = truss_geometry(ctx, dim)?;
    let (young, _) = material::elastic_params(ctx.material)?;
    let d = dim.dofs();
    let ndof = 2 * d;
    let scale = young * area / len;
    out.clear();
    out.resize(ndof * ndof, 0.0);
    for a in 0..2 {
        for b in 0..2 {
            let sign = if a == b { 1.0 } else { -1.0 };
            for i in 0..d {
                for j in 0..d {
                    out[(a * d + i) * ndof + (b * d + j)] += sign * scale * axis[i] * axis[j];
                }
            }
        }
    }
    Ok(())
}

fn truss_results(
    ctx: &ElementContext<'_>,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    let dim = truss_dim(&ctx.etype).ok_or_else(|| FemError::Unsupported(ctx.etype.clone()))?;
    let d = dim.dofs();
    let ndof = 2 * d;
    if u.len() != ndof {
        return Err(FemError::DisplacementLength {
            expected: ndof,
            got: u.len(),
        });
    }
    let (axis, len, area) = truss_geometry(ctx, dim)?;
    let (young, _) = material::elastic_params(ctx.material)?;
    let mut rel = 0.0;
    for i in 0..d {
        rel += (u[d + i] - u[i]) * axis[i];
    }
    let axial_strain = rel / len;
    let axial_stress = young * axial_strain;

    let tensor = [
        axis[0] * axis[0],
        axis[1] * axis[1],
        axis[2] * axis[2],
        axis[0] * axis[1],
        axis[0] * axis[2],
        axis[1] * axis[2],
    ];
    let strain = tensor.map(|c| axial_strain * c);
    let stress = tensor.map(|c| axial_stress * c);
    let energy = 0.5 * axial_strain * axial_stress;

    // CalculiX expands 1D elements into a C3D8I brick (`gen3delem.f`,
    // `gen3dfrom1d.f`; the cross-section is a square of side `sqrt(area)`,
    // see `solidsections.f`) and prints the results at its eight 2x2x2
    // Gauss points (`printoutint.f`: C3D8I -> `mint3d=8`).  The truss
    // idealisation has a constant uniaxial state, so all eight points carry
    // the same tensor, exactly as in `test/truss.dat.ref`.
    let side = area.sqrt();
    let mut centroid = [0.0; 3];
    for i in 0..3 {
        centroid[i] = 0.5 * (ctx.coords[0][i] + ctx.coords[1][i]);
    }
    let (e1, e2) = truss_cross_section_frame(axis);

    let mut points = Vec::with_capacity(8);
    for q in quadrature::hex(2) {
        let mut point = [0.0; 3];
        for i in 0..3 {
            point[i] = centroid[i]
                + 0.5 * side * (q.point[0] * e1[i] + q.point[1] * e2[i])
                + 0.5 * len * q.point[2] * axis[i];
        }
        points.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(points)
}

/// Two unit vectors spanning the cross-section of an expanded truss.
///
/// Reproduces the choice of the first normal in `solidsections.f` (the
/// component with largest magnitude decides which axis is used) and completes
/// a right-handed frame with `axis`.
fn truss_cross_section_frame(axis: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut p = if axis[0].abs() > 0.57 {
        [-axis[2], 0.0, axis[0]]
    } else if axis[1].abs() > 0.57 {
        [axis[1], -axis[0], 0.0]
    } else {
        [0.0, axis[2], -axis[1]]
    };
    let norm = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
    if norm > 0.0 {
        for c in &mut p {
            *c /= norm;
        }
    }
    let mut q = cross(axis, p);
    let norm = dot(q, q).sqrt();
    if norm > 0.0 {
        for c in &mut q {
            *c /= norm;
        }
    }
    (p, q)
}

// ---------------------------------------------------------------------------
// Pressure loads
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FaceKind {
    Quad4,
    Quad8,
    Tri3,
    Tri6,
}

impl FaceKind {
    fn shape(self) -> ShapeKind {
        match self {
            FaceKind::Quad4 => ShapeKind::Quad4,
            FaceKind::Quad8 => ShapeKind::Quad8,
            FaceKind::Tri3 => ShapeKind::Tri3,
            FaceKind::Tri6 => ShapeKind::Tri6,
        }
    }

    fn rule(self) -> Vec<QuadPoint> {
        match self {
            FaceKind::Quad4 => quadrature::quad(2),
            FaceKind::Quad8 => quadrature::quad(3),
            FaceKind::Tri3 => quadrature::tri(1),
            FaceKind::Tri6 => quadrature::tri(3),
        }
    }

    fn center(self) -> (f64, f64) {
        match self {
            FaceKind::Quad4 | FaceKind::Quad8 => (0.0, 0.0),
            FaceKind::Tri3 | FaceKind::Tri6 => (1.0 / 3.0, 1.0 / 3.0),
        }
    }
}

/// Face node children (0-based) and face family for solid elements.
fn solid_face(etype: &ElementType, number: u8) -> Option<(FaceKind, Vec<usize>)> {
    use ElementType::*;
    let f = match etype {
        C3D8 | C3D8R | C3D8I => match number {
            1 => (FaceKind::Quad4, vec![0, 1, 2, 3]),
            2 => (FaceKind::Quad4, vec![4, 7, 6, 5]),
            3 => (FaceKind::Quad4, vec![0, 4, 5, 1]),
            4 => (FaceKind::Quad4, vec![1, 5, 6, 2]),
            5 => (FaceKind::Quad4, vec![2, 6, 7, 3]),
            6 => (FaceKind::Quad4, vec![3, 7, 4, 0]),
            _ => return None,
        },
        C3D20 | C3D20R => match number {
            1 => (FaceKind::Quad8, vec![0, 1, 2, 3, 8, 9, 10, 11]),
            2 => (FaceKind::Quad8, vec![4, 7, 6, 5, 15, 14, 13, 12]),
            3 => (FaceKind::Quad8, vec![0, 4, 5, 1, 16, 12, 17, 8]),
            4 => (FaceKind::Quad8, vec![1, 5, 6, 2, 17, 13, 18, 9]),
            5 => (FaceKind::Quad8, vec![2, 6, 7, 3, 18, 14, 19, 10]),
            6 => (FaceKind::Quad8, vec![3, 7, 4, 0, 19, 15, 16, 11]),
            _ => return None,
        },
        C3D4 => match number {
            1 => (FaceKind::Tri3, vec![0, 1, 2]),
            2 => (FaceKind::Tri3, vec![0, 3, 1]),
            3 => (FaceKind::Tri3, vec![1, 3, 2]),
            4 => (FaceKind::Tri3, vec![2, 3, 0]),
            _ => return None,
        },
        C3D10 => match number {
            1 => (FaceKind::Tri6, vec![0, 1, 2, 4, 5, 6]),
            2 => (FaceKind::Tri6, vec![0, 3, 1, 7, 8, 4]),
            3 => (FaceKind::Tri6, vec![1, 3, 2, 8, 9, 5]),
            4 => (FaceKind::Tri6, vec![2, 3, 0, 9, 7, 6]),
            _ => return None,
        },
        C3D6 => match number {
            1 => (FaceKind::Tri3, vec![0, 1, 2]),
            2 => (FaceKind::Tri3, vec![3, 4, 5]),
            3 => (FaceKind::Quad4, vec![0, 1, 4, 3]),
            4 => (FaceKind::Quad4, vec![1, 2, 5, 4]),
            5 => (FaceKind::Quad4, vec![2, 0, 3, 5]),
            _ => return None,
        },
        C3D15 => match number {
            1 => (FaceKind::Tri6, vec![0, 1, 2, 6, 7, 8]),
            2 => (FaceKind::Tri6, vec![3, 4, 5, 9, 10, 11]),
            3 => (FaceKind::Quad8, vec![0, 1, 4, 3, 6, 13, 9, 12]),
            4 => (FaceKind::Quad8, vec![1, 2, 5, 4, 7, 14, 10, 13]),
            5 => (FaceKind::Quad8, vec![2, 0, 3, 5, 8, 12, 11, 14]),
            _ => return None,
        },
        _ => return None,
    };
    Some(f)
}

/// Edge node children (0-based) for plane elements.
fn plane_edge(etype: &ElementType, number: u8) -> Option<Vec<usize>> {
    use ElementType::*;
    let e = match etype {
        CPS3 | CPE3 => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 0],
            _ => return None,
        },
        CPS6 | CPE6 => match number {
            1 => vec![0, 1, 3],
            2 => vec![1, 2, 4],
            3 => vec![2, 0, 5],
            _ => return None,
        },
        CPS4 | CPS4R | CPE4 | CPE4R => match number {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 3],
            4 => vec![3, 0],
            _ => return None,
        },
        CPS8 | CPS8R | CPE8 | CPE8R => match number {
            1 => vec![0, 1, 4],
            2 => vec![1, 2, 5],
            3 => vec![2, 3, 6],
            4 => vec![3, 0, 7],
            _ => return None,
        },
        _ => return None,
    };
    Some(e)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn solid_pressure(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    face: FaceLabel,
    p: f64,
) -> Result<Vec<f64>, FemError> {
    // `*DLOAD` uses `P1..P6` for volume element faces while `*SURFACE`
    // uses `S1..S6`; both share the same face numbering.
    let number = match face {
        FaceLabel::S(number) | FaceLabel::P(number) => number,
        _ => {
            return Err(FemError::BadFace {
                face,
                etype: ctx.etype.clone(),
            });
        }
    };
    let Some((fkind, fnodes)) = solid_face(&ctx.etype, number) else {
        return Err(FemError::BadFace {
            face,
            etype: ctx.etype.clone(),
        });
    };
    let ndof = g.nnode * 3;
    let mut f = vec![0.0; ndof];

    // Element centroid and face-centre normal establish the inward sign.
    let mut centroid = [0.0; 3];
    for x in ctx.coords {
        for i in 0..3 {
            centroid[i] += x[i] / ctx.coords.len() as f64;
        }
    }
    let (cu, cv) = fkind.center();
    let sc = shape::evaluate(fkind.shape(), cu, cv, 0.0);
    let mut face_center = [0.0; 3];
    let mut tang_u = [0.0; 3];
    let mut tang_v = [0.0; 3];
    for (a, &n) in fnodes.iter().enumerate() {
        let x = ctx.coords[n];
        for i in 0..3 {
            face_center[i] += sc.n[a] * x[i];
            tang_u[i] += sc.d[a][0] * x[i];
            tang_v[i] += sc.d[a][1] * x[i];
        }
    }
    let normal = cross(tang_u, tang_v);
    let outward = [
        face_center[0] - centroid[0],
        face_center[1] - centroid[1],
        face_center[2] - centroid[2],
    ];
    let sign = if dot(normal, outward) > 0.0 {
        -1.0
    } else {
        1.0
    };

    for q in fkind.rule() {
        let sv = shape::evaluate(fkind.shape(), q.point[0], q.point[1], 0.0);
        let mut tu = [0.0; 3];
        let mut tv = [0.0; 3];
        for (a, &n) in fnodes.iter().enumerate() {
            let x = ctx.coords[n];
            for i in 0..3 {
                tu[i] += sv.d[a][0] * x[i];
                tv[i] += sv.d[a][1] * x[i];
            }
        }
        let nv = cross(tu, tv);
        for (a, &n) in fnodes.iter().enumerate() {
            for i in 0..3 {
                f[n * 3 + i] += p * sv.n[a] * sign * nv[i] * q.weight;
            }
        }
    }
    Ok(f)
}

fn plane_pressure(
    ctx: &ElementContext<'_>,
    g: &Geometry,
    face: FaceLabel,
    p: f64,
) -> Result<Vec<f64>, FemError> {
    let FaceLabel::P(number) = face else {
        return Err(FemError::BadFace {
            face,
            etype: ctx.etype.clone(),
        });
    };
    let Some(enodes) = plane_edge(&ctx.etype, number) else {
        return Err(FemError::BadFace {
            face,
            etype: ctx.etype.clone(),
        });
    };
    let t = check_thickness(ctx)?;
    let nnode = g.nnode;
    let ndof = nnode * 2;
    let mut f = vec![0.0; ndof];

    let mut centroid = [0.0; 2];
    for x in ctx.coords {
        for i in 0..2 {
            centroid[i] += x[i] / ctx.coords.len() as f64;
        }
    }
    // Edge centre, used to fix the inward in-plane normal once.
    let (nc, _) = shape::line_shape(enodes.len(), 0.0);
    let mut edge_center = [0.0; 2];
    for (a, &n) in enodes.iter().enumerate() {
        for i in 0..2 {
            edge_center[i] += nc[a] * ctx.coords[n][i];
        }
    }
    let out = [edge_center[0] - centroid[0], edge_center[1] - centroid[1]];

    // 3-point Gauss is exact for linear and quadratic edge shape functions
    // of straight edges.
    for q in quadrature::line(3) {
        let u = q.point[0];
        let (n, d) = shape::line_shape(enodes.len(), u);
        let mut tv = [0.0; 2];
        for (a, &nidx) in enodes.iter().enumerate() {
            for i in 0..2 {
                tv[i] += d[a] * ctx.coords[nidx][i];
            }
        }
        let mut rr = [-tv[1], tv[0]];
        if rr[0] * out[0] + rr[1] * out[1] > 0.0 {
            rr = [-rr[0], -rr[1]];
        }
        for (a, &nidx) in enodes.iter().enumerate() {
            for i in 0..2 {
                f[nidx * 2 + i] += p * n[a] * rr[i] * q.weight * t;
            }
        }
    }
    Ok(f)
}

// ---------------------------------------------------------------------------
// Small linear algebra
// ---------------------------------------------------------------------------

/// Inverse of a small dense matrix by Gauss-Jordan elimination with partial
/// pivoting. Returns [`FemError::SingularEnhancement`] when singular.
fn inverse_n(a: &[f64], n: usize) -> Result<Vec<f64>, FemError> {
    let scale = a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if scale <= 0.0 || !scale.is_finite() {
        return Err(FemError::SingularEnhancement);
    }
    let width = 2 * n;
    let mut m = vec![0.0; n * width];
    for i in 0..n {
        for j in 0..n {
            m[i * width + j] = a[i * n + j];
        }
        m[i * width + n + i] = 1.0;
    }
    for col in 0..n {
        let mut piv = col;
        let mut best = m[col * width + col].abs();
        for r in (col + 1)..n {
            let v = m[r * width + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if !best.is_finite() || best <= scale * 1e-13 {
            return Err(FemError::SingularEnhancement);
        }
        if piv != col {
            for j in 0..width {
                m.swap(col * width + j, piv * width + j);
            }
        }
        let pivot = m[col * width + col];
        for j in 0..width {
            m[col * width + j] /= pivot;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = m[r * width + col];
            if factor != 0.0 {
                for j in 0..width {
                    m[r * width + j] -= factor * m[col * width + j];
                }
            }
        }
    }
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            out[i * n + j] = m[i * width + n + j];
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::Elastic;

    fn material() -> Material {
        Material {
            name: "STEEL".into(),
            elastic: Some(Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            density: Some(7.8e-9),
            ..Material::default()
        }
    }

    #[test]
    fn inverse_small_matrix() {
        let a = [4.0, 7.0, 2.0, 6.0];
        let inv = inverse_n(&a, 2).unwrap();
        for i in 0..2 {
            for j in 0..2 {
                let mut s = 0.0;
                for k in 0..2 {
                    s += a[i * 2 + k] * inv[k * 2 + j];
                }
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((s - want).abs() < 1e-12);
            }
        }
        assert!(matches!(
            inverse_n(&[0.0, 0.0, 0.0, 0.0], 2),
            Err(FemError::SingularEnhancement)
        ));
    }

    fn hex8_distorted() -> Vec<[f64; 3]> {
        vec![
            [0.0, 0.0, 0.0],
            [1.1, 0.05, -0.02],
            [1.0, 1.2, 0.1],
            [-0.1, 0.9, 0.05],
            [0.05, -0.05, 1.05],
            [1.2, 0.0, 0.95],
            [1.05, 1.1, 1.15],
            [0.0, 1.0, 1.0],
        ]
    }

    fn volume(coords: &[[f64; 3]]) -> f64 {
        quadrature::hex(2)
            .iter()
            .map(|q| {
                let sv = shape::hex8(q.point[0], q.point[1], q.point[2]);
                jacobian3(coords, &sv.d).unwrap().1 * q.weight
            })
            .sum()
    }

    #[test]
    fn mean_strain_matches_volume_gradient() {
        let coords = hex8_distorted();
        let (b_avg, vol) = hex8_mean_strain(&coords).unwrap();
        assert!((vol - volume(&coords)).abs() < 1e-12);
        let eps = 1e-6;
        for a in 0..8 {
            for i in 0..3 {
                let mut plus = coords.clone();
                plus[a][i] += eps;
                let mut minus = coords.clone();
                minus[a][i] -= eps;
                let fd = (volume(&plus) - volume(&minus)) / (2.0 * eps) / vol;
                assert!(
                    (b_avg[a][i] - fd).abs() < 1e-9,
                    "node {a} component {i}: B_avg={} fd={fd}",
                    b_avg[a][i]
                );
            }
        }
        // Partition of unity: the average derivatives sum to zero.
        for i in 0..3 {
            let sum: f64 = b_avg.iter().map(|d| d[i]).sum();
            assert!(sum.abs() < 1e-13, "sum B_avg[{i}] = {sum}");
        }
    }

    #[test]
    fn c3d8r_hourglass_vectors_match_shape8hr() {
        const GB: [[f64; 4]; 8] = [
            [1.0, 1.0, 1.0, -1.0],
            [1.0, -1.0, -1.0, 1.0],
            [-1.0, -1.0, 1.0, -1.0],
            [-1.0, 1.0, -1.0, 1.0],
            [-1.0, -1.0, 1.0, 1.0],
            [-1.0, 1.0, -1.0, -1.0],
            [1.0, 1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0, -1.0],
        ];
        let coords = hex8_distorted();
        let (b_avg, _) = hex8_mean_strain(&coords).unwrap();
        let gs = hex8_hourglass_vectors(&b_avg, &coords);
        for m in 0..4 {
            // Orthogonal to translations and to the three linear fields, the
            // defining property of the Flanagan-Belytschko vectors.
            assert!(gs.iter().map(|row| row[m]).sum::<f64>().abs() < 1e-12);
            for (l, _) in coords[0].iter().enumerate() {
                let s: f64 = (0..8).map(|i| gs[i][m] * coords[i][l]).sum();
                assert!(s.abs() < 1e-12, "gs col {m} not orthogonal to x{l}: {s}");
            }
        }
        // For an undistorted brick the vectors are exactly `gb`.
        let cube = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let (b_cube, _) = hex8_mean_strain(&cube).unwrap();
        let gs_cube = hex8_hourglass_vectors(&b_cube, &cube);
        for i in 0..8 {
            for m in 0..4 {
                assert!((gs_cube[i][m] - GB[i][m]).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn c3d8r_hourglass_energy_positive_and_bounded() {
        let m = material();
        let coords = hex8_distorted();
        let ctx = ElementContext {
            etype: ElementType::C3D8R,
            coords: &coords,
            material: &m,
            thickness: 1.0,
            orientation: None,
        };
        let k = element_stiffness(&ctx).unwrap();
        let (b_avg, _) = hex8_mean_strain(&coords).unwrap();
        let gs = hex8_hourglass_vectors(&b_avg, &coords);
        let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
        for (mode, _) in gs[0].iter().enumerate() {
            let mut u = [0.0; 24];
            for (node, gs_node) in gs.iter().enumerate() {
                for c in 0..3 {
                    u[node * 3 + c] = gs_node[mode];
                }
            }
            let energy: f64 = (0..24)
                .map(|i| (0..24).map(|j| u[i] * k[i * 24 + j] * u[j]).sum::<f64>())
                .sum();
            let norm2: f64 = u.iter().map(|x| x * x).sum();
            assert!(energy > 0.0, "hourglass mode {mode} has zero energy");
            assert!(
                energy < 2.0 * scale * norm2,
                "hourglass mode {mode} energy {energy} exceeds bound (scale {scale})"
            );
        }
    }

    #[test]
    fn dofs() {
        assert_eq!(dofs_per_node(&ElementType::C3D8), 3);
        assert_eq!(dofs_per_node(&ElementType::CPS4), 2);
        // Axisymmetric elements live in the (r, z) plane and membranes are
        // thin 3D sheets: two and three translational dofs respectively.
        assert_eq!(dofs_per_node(&ElementType::CAX4), 2);
        assert_eq!(dofs_per_node(&ElementType::M3D4), 3);
        assert_eq!(dofs_per_node(&ElementType::T2D2), 2);
        assert_eq!(dofs_per_node(&ElementType::T3D2), 3);
        assert_eq!(dofs_per_node(&ElementType::B31), 6);
        assert_eq!(dofs_per_node(&ElementType::SPRINGA), 0);
        assert_eq!(dofs_per_node(&ElementType::Unsupported("C3D8T".into())), 0);
    }

    #[test]
    fn unsupported_types_error() {
        let m = material();
        let coords = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let ctx = ElementContext {
            etype: ElementType::B31,
            coords: &coords,
            material: &m,
            thickness: 1.0,
            orientation: None,
        };
        assert!(matches!(
            element_stiffness(&ctx),
            Err(FemError::Unsupported(_))
        ));
        assert!(matches!(
            element_volume(&ctx),
            Err(FemError::Unsupported(_))
        ));
        assert!(matches!(
            pressure_vector(&ctx, FaceLabel::P(1), 1.0),
            Err(FemError::Unsupported(_))
        ));
    }

    #[test]
    fn node_count_checked() {
        let m = material();
        let coords = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let ctx = ElementContext {
            etype: ElementType::C3D8,
            coords: &coords,
            material: &m,
            thickness: 1.0,
            orientation: None,
        };
        assert!(matches!(
            element_stiffness(&ctx),
            Err(FemError::NodeCount {
                expected: 8,
                got: 2,
                ..
            })
        ));
    }
}
