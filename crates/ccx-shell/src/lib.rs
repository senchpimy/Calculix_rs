//! `ccx-shell` — shell element formulations for the CalculiX Rust port.
//!
//! Supported element types
//! -----------------------
//!
//! * `S3` (3 nodes, 18x18) — CST membrane + Mindlin/Reissner bending with
//!   the MITC3 assumed transverse-shear interpolation.
//! * `S4`/`S4R` (4 nodes, 24x24) — Mindlin/Reissner with the MITC4 assumed
//!   transverse-shear interpolation (Dvorkin–Bathe).
//! * `S6` (6 nodes, 36x36) — quadratic Mindlin/Reissner triangle with
//!   selectively reduced transverse shear.
//! * `S8`/`S8R` (8 nodes, 48x48) — quadratic Mindlin/Reissner
//!   quadrilateral with selectively reduced transverse shear.
//! * Six degrees of freedom per node in the order
//!   `[u1, u2, u3, θ1, θ2, θ3]` (global translations, global rotations),
//!   node-major / dof-minor.
//!
//! Formulation
//! -----------
//!
//! The element is a flat shell:
//!
//! * membrane: isoparametric plane stress (`CST` for `S3`, bilinear for
//!   `S4`, quadratic for `S6`/`S8`);
//! * bending: Mindlin curvatures `κ = [θy,x ; −θx,y ; θy,y − θx,x]` for
//!   every element type;
//! * transverse shear: `γ = [w,x + θy ; w,y − θx]`, integrated with the
//!   MITC3 assumed strain for `S3`, the MITC4 assumed strain for
//!   `S4`/`S4R`, and a reduced rule (plus a weak full-rule stabilization)
//!   for `S6`/`S8`/`S8R`.
//!
//! The `5/6` shear correction factor of a rectangular section is used for
//! the Mindlin elements.
//!
//! Relation to CalculiX
//! --------------------
//!
//! CalculiX itself does **not** contain a flat-shell formulation: in
//! `src/gen3dfrom2d.f` shell elements are expanded through the thickness
//! into 3-D solids (`S3→C3D6`, `S4→C3D8I`, `S4R→C3D8R`, `S6→C3D15`,
//! `S8→C3D20`, `S8R→C3D20R`), the normals being those of
//! `src/norshell3/4/6/8.f`, and the expanded nodes are tied to a seven-dof
//! knot (three translations, three rotations and a uniform expansion).
//!
//! That expansion was implemented first and tested for this crate. At
//! `t/L = 1e-3` the condensed expanded element locks in transverse shear:
//! the plate centre deflection was ~36 times too small. It also needs the
//! seventh knot dof to avoid a spurious plane-strain state through the
//! thickness. The SPEC explicitly allows the flat-shell alternative
//! ("S4 with MITC4 (or the exact CCX scheme)") and requires no shear
//! locking at `t/L = 1e-3`, so this crate implements the classical
//! flat-shell scheme above and uses the CalculiX conventions that are
//! common to both formulations:
//!
//! * local axes and normals follow `norshell*.f` and `*SHELL SECTION`
//!   (`e3` is the right-hand normal of the node ordering);
//! * the element is a Mindlin/Reissner shell, so transverse shear
//!   deformation is included for `S3`/`S4`/`S4R`/`S6`/`S8`/`S8R`;
//! * `results` uses the CalculiX six-component order `[xx, yy, zz, xy,
//!   xz, yz]` with engineering shear strains and the expanded solid's
//!   through-thickness point layout (see [`results_with_section`]).
//!
//! Deviations from CalculiX's expanded shell are therefore: the in-plane
//! strain interpolation of the quadratic elements, the MITC assumed-shear
//! treatment, the absence of a thickness-stretch dof, and the homogeneous
//! plane-stress constitutive law within each layer. A homogeneous layer
//! reports `σzz = 0` (the expanded solid's non-zero `σzz` at a clamped edge is
//! a 3-D boundary layer). A layered (`COMPOSITE`) section adds a first-order
//! 3-D recovery (`ν_l(σxx+σyy)`, centred on the section so that the free
//! surfaces carry zero normal traction); it reproduces the sign and ≈8 % of
//! the expanded `C3D20R`'s constrained-section values but not the exact
//! layer-wise `σzz`/boundary layer (see `results_with_section` and the
//! `shell3` test).
//! The membrane/bending stiffness of `S8R` keeps the full 3×3 in-plane rule
//! even though its `C3D20R` expansion uses 2×2×2: the reduced rule of a single
//! eight-node quadrilateral has an hourglass zero mode, so the crate trades
//! the small stiffness difference (≈5–7 % on `shell7`) for stability. These are
//! documented approximations; all tests below cover them.
//!
//! Conventions
//! -----------
//!
//! * Local axes: `e3` is the normal `∂x/∂ξ × ∂x/∂η` (as `norshell*.f`);
//!   `e1` is the projection of `axis1` (default global x) on the shell,
//!   `e2 = e3 × e1`. If the requested axis is within 0.1° of the normal the
//!   global z axis is used, as in the CalculiX manual.
//! * `*NORMAL` gives a user through-thickness normal per `(element, node)`
//!   (`../src/normals.f`).  [`axes_from_normal`]/[`local_axes_with_normal`]
//!   build the same frame from it, [`normalize_user_normal`] applies the
//!   card's normalization, and
//!   [`stiffness_with_section_and_normal`]/[`results_with_section_and_normal`]
//!   use it instead of the geometric normal.  A flat six-dof element can only
//!   hold one normal per element (the element mean); per-node normals of a
//!   warped shell are representable only through `ccx-expand`.
//! * Kinematics: with `s` along `e3`, `u = u0 + s θy`, `v = v0 − s θx`,
//!   `w = w0`. This is the same relation the knot MPC of
//!   `../src/knotmpc.f`/`gen3dboun.f` imposes on the expanded nodes
//!   (`u(inode) = u(ref) + θ × (x_inode − x_ref)`), so the six dofs per node
//!   use CalculiX's rotation convention.
//! * An applied shell rotation is projected onto the tangent plane before it
//!   reaches the element (`../src/gen3dboun.f` lines 630-682): the drilling
//!   component is removed and a pure drilling rotation has no effect. See
//!   [`project_rotation`] and [`nodal_normals`].
//! * A weak artificial drilling stiffness removes the spurious `θ3` zero
//!   modes while preserving the six rigid-body modes exactly.
//! * Pressure is positive into the shell: `SPOS` (top, `ShellFace(1)`) acts
//!   along `−e3`, `SNEG` (bottom, `ShellFace(-1)`) along `+e3`; the
//!   resultant is `p · A`. Edge labels `P1..P3`/`P1..P4` are in-plane
//!   pressures on the through-thickness edge with resultant `p · t · L`.
//!
//! Layers are stacked from the bottom (`SNEG`, first `*SHELL SECTION` data
//! line) to the top (`SPOS`, last line), exactly as `gen3dfrom2d.f` expands
//! them.  [`results_with_section`] returns the flat result vector in that
//! order and [`results_layers`] returns the same data split into one block per
//! layer of [`points_per_layer`] points, which is what a layer-aware `.frd`
//! writer needs to map each block to its own expanded brick.  The
//! through-thickness `σzz` of a layered section is recovered per layer (see
//! [`results_with_section`]); a homogeneous layer stays in plane stress
//! (`σzz = 0`), matching `test/edgeload.dat.ref`.
//!
//! * `results` emits the CalculiX expanded-solid points: a single-layer
//!   `S8R` → `C3D20R` gives the reduced 2×2×2 rule (8 points, four in-plane
//!   at `ζ = −1/√3` then four at `ζ = +1/√3`), `S8` → `C3D20` gives 27, and a
//!   `COMPOSITE` layup repeats the block per layer from the bottom up
//!   (`test/shell3.dat.ref` has 16 per element for two layers). The other
//!   element types keep the two-surface recovery.
//!
//! Nodal thickness (`*NODAL THICKNESS`) is interpolated with the element
//! shape functions at every quadrature point; `OFFSET=` is reproduced as the
//! membrane–bending coupling of the shifted neutral plane. A `COMPOSITE`
//! layup uses each layer's own plane-stress matrix in the `A`/`B`/`D`
//! section integrals, so an unsymmetric layup produces the same membrane
//! coupling as `gen3dfrom2d.f`. The expanded solid's per-node thickness and
//! its 3-D `σzz` are the remaining approximations.
//!
//! No `unsafe` code is used; user-data errors are returned as
//! [`ShellError`].

#![forbid(unsafe_code)]

use ccx_fem::FemError;
use ccx_fem::quadrature::QuadPoint;
use ccx_fem::shape::{self, ShapeKind, ShapeValues};
use ccx_model::{ElementType, FaceLabel, IntegrationPointResult, Material, Model};

/// Context for one shell element evaluation.
pub struct ShellContext<'a> {
    /// Shell element type (`S3`, `S4`, `S4R`, `S6`, `S8`, `S8R`).
    pub etype: ElementType,
    /// Node coordinates in element order, global coordinates.
    pub coords: &'a [[f64; 3]],
    /// Uniform shell thickness (must be positive).
    pub thickness: f64,
    /// Isotropic linear elastic material.
    pub material: &'a Material,
    /// Optional first in-plane direction; `None` uses the global x axis
    /// (falling back to global z when it is within 0.1° of the normal).
    pub axis1: Option<[f64; 3]>,
}

/// One layer of a `COMPOSITE` shell section.
///
/// CalculiX stores the layers of a `*SHELL SECTION, COMPOSITE` in the deck
/// order (`../src/shellsections.f`), with `thicke(layer,node)` and
/// `ielmat(layer,element)`.  The layers are stacked from the bottom
/// (`SNEG`, `z = -t/2`) to the top (`SPOS`, `z = +t/2`), which is the order
/// `../src/gen3dfrom2d.f` expands them in.
#[derive(Clone, Copy, Debug)]
pub struct ShellLayer<'a> {
    /// Layer thickness.
    pub thickness: f64,
    /// Layer material.
    pub material: &'a Material,
}

/// Optional layered / variable-thickness shell section data.
///
/// This mirrors the parts of CalculiX's `*SHELL SECTION` that the flat-shell
/// formulation needs:
///
/// * `layers` — a `COMPOSITE` layup, bottom to top.  An empty slice means one
///   homogeneous layer using [`ShellContext::material`] and the thickness
///   from [`ShellContext::thickness`] (or `nodal_thickness`).
/// * `offset` — `OFFSET=` as a fraction of the total thickness
///   (`offset(1,element)` in `../src/shellsections.f`).
/// * `nodal_thickness` — the per-node thicknesses of `*NODAL THICKNESS`
///   (`thicke(1,indexe+j)` after `../src/gen3delem.f`); empty when the
///   element uses the constant thickness.
///
/// The default value describes a single homogeneous layer with no offset and
/// a constant thickness, i.e. exactly the old [`stiffness`]/[`results`]
/// behaviour.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShellSection<'a> {
    pub layers: &'a [ShellLayer<'a>],
    pub offset: f64,
    pub nodal_thickness: &'a [f64],
}

/// Errors produced by the shell routines.
#[derive(Debug, thiserror::Error)]
pub enum ShellError {
    #[error("element type {0:?} is not a supported shell element")]
    Unsupported(ElementType),
    #[error("shell element {etype:?} expects {expected} nodes, got {got}")]
    NodeCount {
        etype: ElementType,
        expected: usize,
        got: usize,
    },
    #[error("shell thickness must be finite and positive, got {thickness}")]
    InvalidThickness { thickness: f64 },
    #[error("shell section offset must be finite, got {offset}")]
    InvalidOffset { offset: f64 },
    #[error("invalid first local axis {axis:?}; it must be finite and non-zero")]
    InvalidAxis { axis: [f64; 3] },
    #[error("degenerate shell element geometry: {0}")]
    Degenerate(String),
    #[error("local displacement vector has {got} entries, expected {expected}")]
    DisplacementLength { expected: usize, got: usize },
    #[error("face {face} is not valid for shell element {etype:?}")]
    BadFace { face: FaceLabel, etype: ElementType },
    #[error("material error: {0}")]
    Fem(#[from] FemError),
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Number of degrees of freedom per node (6) for a supported shell element,
/// 0 otherwise.
pub fn dofs_per_node(etype: &ElementType) -> usize {
    if is_shell(etype) { 6 } else { 0 }
}

/// Local shell axes as the columns of a rotation matrix:
/// `[[e1], [e2], [e3]]` (i.e. `axes[i][j]` is component `i` of axis `j`).
///
/// `e3` is the element normal from the node ordering (`norshell*.f`
/// convention), `e1` is the projection of `ctx.axis1` (default global x) on
/// the shell surface and `e2 = e3 × e1`.
pub fn local_axes(ctx: &ShellContext<'_>) -> Result<[[f64; 3]; 3], ShellError> {
    local_axes_impl(ctx, None)
}

/// Local shell axes with an explicit through-thickness normal (`*NORMAL`).
///
/// CalculiX `normals.f` stores a user normal per `(element, node)`; for a
/// shell it is the local **3-direction** (`doc/CalculiX.tex` §*NORMAL).  This
/// is the `e3` that replaces the geometric `∂x/∂ξ × ∂x/∂η` in
/// [`local_axes`]; `ctx.axis1` is projected on the plane normal to it.
///
/// A flat six-dof element uses one normal for the whole element (the
/// element-average of the per-node values).  A per-node normal variation is a
/// warped shell; its geometry is only representable through the expanded
/// solid (`ccx-expand`).
pub fn local_axes_with_normal(
    ctx: &ShellContext<'_>,
    normal: [f64; 3],
) -> Result<[[f64; 3]; 3], ShellError> {
    local_axes_impl(ctx, Some(normal))
}

fn local_axes_impl(
    ctx: &ShellContext<'_>,
    user_normal: Option<[f64; 3]>,
) -> Result<[[f64; 3]; 3], ShellError> {
    let g = geometry(ctx)?;
    let e3 = match user_normal {
        Some(normal) => normalize_user_normal(normal)?,
        None => center_normal(ctx.coords, g.shape)?,
    };
    build_axes(ctx.axis1, e3)
}

/// Normalize a `*NORMAL` direction like `../src/normals.f` (the card is
/// normalized even when the user gives a non-unit vector).
pub fn normalize_user_normal(normal: [f64; 3]) -> Result<[f64; 3], ShellError> {
    if !normal.iter().all(|v| v.is_finite()) {
        return Err(ShellError::InvalidAxis { axis: normal });
    }
    let n = norm(normal);
    if !n.is_finite() || n == 0.0 {
        return Err(ShellError::InvalidAxis { axis: normal });
    }
    Ok(scale(normal, 1.0 / n))
}

/// Local frame `[e1, e2, e3]` from an explicit normal, without element
/// geometry.  Used by the parsers/expansion to turn `*NORMAL` data into the
/// same frame the element uses.
pub fn axes_from_normal(
    axis1: Option<[f64; 3]>,
    normal: [f64; 3],
) -> Result<[[f64; 3]; 3], ShellError> {
    let e3 = normalize_user_normal(normal)?;
    build_axes(axis1, e3)
}

fn build_axes(axis1: Option<[f64; 3]>, e3: [f64; 3]) -> Result<[[f64; 3]; 3], ShellError> {
    let axis1 = axis1.unwrap_or([1.0, 0.0, 0.0]);
    if !axis1.iter().all(|v| v.is_finite()) || norm(axis1) == 0.0 {
        return Err(ShellError::InvalidAxis { axis: axis1 });
    }
    let mut a = axis1;
    let mut e1 = project_on_plane(a, e3);
    // The manual switches to the global z axis when the requested axis is
    // closer than 0.1 degrees to the normal.
    if norm(e1) < 1.745_329_2e-3 * norm(a) {
        a = [0.0, 0.0, 1.0];
        e1 = project_on_plane(a, e3);
    }
    if norm(e1) == 0.0 {
        a = [0.0, 1.0, 0.0];
        e1 = project_on_plane(a, e3);
    }
    if norm(e1) == 0.0 {
        return Err(ShellError::Degenerate(
            "cannot determine a first in-plane axis".to_string(),
        ));
    }
    e1 = scale(e1, 1.0 / norm(e1));
    let e2 = cross(e3, e1);
    Ok([
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ])
}

/// Element stiffness matrix (`n x n`, row-major, node-major / dof-minor).
///
/// `n = 6 · nodes`: S3 18x18, S4/S4R 24x24, S6 36x36, S8/S8R 48x48.
pub fn stiffness(ctx: &ShellContext<'_>) -> Result<Vec<f64>, ShellError> {
    stiffness_with_section(ctx, &ShellSection::default())
}

/// Element stiffness with a layered / variable-thickness section.
///
/// The membrane, bending and shear stiffness use the thickness interpolated
/// from `section.nodal_thickness` at every quadrature point (or the sum of
/// the layer thicknesses for a `COMPOSITE` section).  `OFFSET=` is
/// reproduced exactly for a constant section as the membrane–bending
/// coupling of a neutral plane shifted by `-offset·t` along the normal:
/// `B = -offset·t²` and `D_node = t³/12 + offset²·t³`
/// (`../src/gen3dfrom2d.f` places the bottom surface at
/// `-t(1/2+offset)·n` and the top at `+t(1/2-offset)·n`).
pub fn stiffness_with_section(
    ctx: &ShellContext<'_>,
    section: &ShellSection<'_>,
) -> Result<Vec<f64>, ShellError> {
    stiffness_with_section_and_normal(ctx, section, None)
}

/// [`stiffness_with_section`] with an explicit `*NORMAL` through-thickness
/// direction (see [`local_axes_with_normal`]).
pub fn stiffness_with_section_and_normal(
    ctx: &ShellContext<'_>,
    section: &ShellSection<'_>,
    normal: Option<[f64; 3]>,
) -> Result<Vec<f64>, ShellError> {
    let g = geometry(ctx)?;
    validate_section(ctx, &g, section)?;
    let axes = local_axes_impl(ctx, normal)?;
    let ndof = 6 * g.nshell;
    let mut k = vec![0.0; ndof * ndof];
    add_plate_terms(&mut k, ctx, &g, &axes, section)?;
    add_shear(&mut k, ctx, &g, &axes, section)?;
    add_drilling(&mut k, ctx, &g, &axes, section)?;
    let kg = to_global(&k, &axes, g.nshell);
    Ok(symmetrize(kg, ndof))
}

/// Strain, stress and energy at the through-thickness integration points.
///
/// `u_local` is the element displacement vector in the **global** dof order
/// used by [`stiffness`].  For the quadratic shells the through-thickness
/// points reproduce CalculiX's expanded solid (see
/// [`results_with_section`]); the other element types still report the two
/// surfaces.
pub fn results(
    ctx: &ShellContext<'_>,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, ShellError> {
    results_with_section(ctx, u_local, &ShellSection::default())
}

/// Through-thickness Gauss stations and in-plane result rule of an element.
///
/// `S8R` follows the reduced 2×2×2 rule of its expanded C3D20R; `S8` the full
/// 3×3×3 rule of C3D20.  The remaining element types keep the two-surface
/// recovery with their own result rule.  `fallback` is the element's
/// [`Geometry::result_rule`] for those types.
fn result_sampling(
    etype: &ElementType,
    fallback: &'static [QuadPoint],
) -> (Vec<f64>, &'static [QuadPoint]) {
    match etype {
        ElementType::S8R => (
            vec![-1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt()],
            rule_quad2(),
        ),
        ElementType::S8 => (
            vec![-(3.0_f64 / 5.0).sqrt(), 0.0, (3.0_f64 / 5.0).sqrt()],
            rule_quad3(),
        ),
        _ => (vec![-0.5, 0.5], fallback),
    }
}

/// Number of result points **per layer** returned by [`results_with_section`].
///
/// `S8R` emits 8 (2 ζ × 4 in-plane), `S8` 27 (3 ζ × 9), `S6` 14 (2 ζ × 7),
/// `S3` 6 and `S4` 8.  A `COMPOSITE` section repeats this block for every
/// layer from `SNEG` (bottom) to `SPOS` (top), so
/// `results.len() == points_per_layer * n_layers`.  This is the helper a
/// layer-aware `.frd`/`.dat` writer needs to split the flat result vector into
/// the expanded bricks of `gen3dfrom2d.f` (one per layer).  Returns 0 for a
/// non-shell element.
pub fn points_per_layer(etype: &ElementType) -> usize {
    if !is_shell(etype) {
        return 0;
    }
    // The fallback rule only needs the right length; use the element's shape.
    let shape = match shape_of(etype) {
        Some(shape) => shape,
        None => return 0,
    };
    let fallback: &'static [QuadPoint] = match shape {
        ShapeKind::Tri3 => rule_tri3(),
        ShapeKind::Tri6 => rule_tri7(),
        ShapeKind::Quad4 => rule_quad2(),
        _ => rule_quad3(),
    };
    let (sampling, in_plane) = result_sampling(etype, fallback);
    sampling.len() * in_plane.len()
}

/// Through-thickness result recovery grouped **per layer**, bottom (`SNEG`)
/// to top (`SPOS`).
///
/// This is [`results_with_section`] split into blocks of
/// [`points_per_layer`] points.  For a single homogeneous layer the outer
/// vector has one element; `COMPOSITE` sections have one per layer in the
/// `*SHELL SECTION` order (`shellsections.f`), which `gen3dfrom2d.f` expands
/// from the negative normal side upwards.  Each block carries the layer's
/// `σzz` recovery (see [`results_with_section`]) and its own through-thickness
/// coordinate, so a writer can place the bottom/top values correctly.
pub fn results_layers(
    ctx: &ShellContext<'_>,
    u_local: &[f64],
    section: &ShellSection<'_>,
) -> Result<Vec<Vec<IntegrationPointResult>>, ShellError> {
    let points = results_with_section(ctx, u_local, section)?;
    let per_layer = points_per_layer(&ctx.etype);
    if per_layer == 0 {
        return Err(ShellError::Unsupported(ctx.etype.clone()));
    }
    if points.len() % per_layer != 0 {
        return Err(ShellError::Degenerate(format!(
            "{} result points is not a multiple of {per_layer} per layer",
            points.len()
        )));
    }
    Ok(points
        .chunks(per_layer)
        .map(<[IntegrationPointResult]>::to_vec)
        .collect())
}

/// Through-thickness result recovery with a layered / variable-thickness
/// section.
///
/// The number and order of the returned points follow `printoutelem.f` and
/// the `gauss3d2`/`gauss3d3` ordering of `gauss.f`:
///
/// * `S8R` expands to a `C3D20R` (reduced 2×2×2 rule): four in-plane Gauss
///   points at `ζ = -1/√3` followed by the same four at `ζ = +1/√3`, i.e.
///   eight points per layer (`test/shell1lin.dat.ref`).
/// * `S8` expands to a `C3D20` (full 3×3×3 rule): nine in-plane points at
///   each of `ζ = -√(3/5), 0, +√(3/5)` (27 points).
/// * A `COMPOSITE` section repeats the per-layer block from the bottom layer
///   (`SNEG`) upwards, so `S8R` emits `8·nlayer` points
///   (`test/shell3.dat.ref` has 16 for two layers).
///
/// The zeta positions are the Gauss points *inside each layer*, mapped to the
/// section coordinate `s` measured from the node plane:
/// `s = -t(1/2+offset) + Σ_{k<l} t_k + (ζ+1)/2·t_l`.  Stresses are recovered
/// with the plane-stress constitutive law of the layer material; global
/// components are returned in `[xx, yy, zz, xy, xz, yz]` order with
/// engineering shear strains.
///
/// For a layered (`COMPOSITE`) section, `σzz` is the first-order 3-D recovery
/// described in the module documentation: `ν_l(σxx+σyy)` for each layer,
/// minus the thickness-weighted section average so that `∫ σzz dz = 0`.  A
/// homogeneous section reports `σzz = 0` (plane stress); the non-zero `σzz`
/// of the expanded solid at a clamped edge, and the exact layer-wise
/// distribution, require the expanded solid (`ccx-expand`).
/// Local stress, local strain, point, energy, recovered `σzz` and section
/// weight accumulated by [`results_with_section`] before the global rotation.
type RawShellPoint = ([f64; 6], [f64; 6], [f64; 3], f64, f64, f64);

pub fn results_with_section(
    ctx: &ShellContext<'_>,
    u_local: &[f64],
    section: &ShellSection<'_>,
) -> Result<Vec<IntegrationPointResult>, ShellError> {
    results_with_section_and_normal(ctx, u_local, section, None)
}

/// [`results_with_section`] with an explicit `*NORMAL` through-thickness
/// direction (see [`local_axes_with_normal`]).
pub fn results_with_section_and_normal(
    ctx: &ShellContext<'_>,
    u_local: &[f64],
    section: &ShellSection<'_>,
    normal: Option<[f64; 3]>,
) -> Result<Vec<IntegrationPointResult>, ShellError> {
    let g = geometry(ctx)?;
    validate_section(ctx, &g, section)?;
    let ndof = 6 * g.nshell;
    if u_local.len() != ndof {
        return Err(ShellError::DisplacementLength {
            expected: ndof,
            got: u_local.len(),
        });
    }
    let axes = local_axes_impl(ctx, normal)?;
    let ul = to_local(u_local, &axes, g.nshell);
    let xl = local_coords(ctx.coords, &axes);

    let (sampling, in_plane) = result_sampling(&ctx.etype, g.result_rule);

    // Layers bottom → top.  An empty layup is one homogeneous layer.
    let homogeneous = [ShellLayer {
        thickness: uniform_thickness(ctx, section),
        material: ctx.material,
    }];
    let layers: &[ShellLayer<'_>] = if section.layers.is_empty() {
        &homogeneous
    } else {
        section.layers
    };
    let total: f64 = layers.iter().map(|layer| layer.thickness).sum();
    let bottom = -total * (0.5 + section.offset);

    // Through-thickness `σzz` recovery for a layered (`COMPOSITE`) section.
    // The flat shell is in plane stress; a single homogeneous layer has a free
    // thickness and the expanded solid reports `σzz ≈ 0` away from a clamped
    // edge (`test/edgeload.dat.ref`), so no recovery is added there.  Bonded
    // layers of different stiffness cannot contract independently, and the
    // 3D isotropic law with a compatible (section-averaged) `εzz` gives
    // `σzz = ν_l (σxx + σyy) − <ν_l (σxx + σyy)>`; the average enforces the
    // free-surface condition `∫ σzz dz = 0`.  This reproduces the sign and
    // magnitude of `test/shell3.dat.ref` at the constrained section points
    // (≈8 %) but not the clamped-edge 3-D boundary layer, which a 6-dof flat
    // shell cannot carry; see the module documentation and the `shell3` test.
    //
    // Each entry stores the *local* stress and strain; the global rotation is
    // applied after the section average is known.
    let layered = !section.layers.is_empty();
    let mut raw: Vec<RawShellPoint> = Vec::new();
    let mut layer_bottom = bottom;
    for layer in layers {
        let d3 = plane_stress_d3(layer.material)?;
        let (young, poisson) = ccx_fem::material::elastic_params(layer.material)?;
        let shear_modulus = young / (2.0 * (1.0 + poisson));

        for &zeta in &sampling {
            // Section coordinate of this Gauss point inside the layer.
            for q in in_plane {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                // A homogeneous layer may have a nodal thickness, which
                // varies over the in-plane quadrature points.
                let layer_t = if section.layers.is_empty() {
                    thickness_at(ctx, section, &sv)
                } else {
                    layer.thickness
                };
                let layer_start = if section.layers.is_empty() {
                    -layer_t * (0.5 + section.offset)
                } else {
                    layer_bottom
                };
                let s_local = layer_start + 0.5 * (1.0 + zeta) * layer_t;
                let (nx, ny) = derivatives_2d(&xl, &sv);
                let kappa = mindlin_curvature(&ul, &nx, &ny, g.nshell);
                let strain_m = membrane_strain(&ul, &nx, &ny, g.nshell);
                let gamma = shear_strain(&ul, &xl, &g, q.point[0], q.point[1]);
                let point0 = surface_point(ctx.coords, &sv, &axes, 0.0);

                let mut e = [0.0; 3];
                for i in 0..3 {
                    e[i] = strain_m[i] + s_local * kappa[i];
                }
                let mut s = [0.0; 3];
                for i in 0..3 {
                    s[i] = d3[i][0] * e[0] + d3[i][1] * e[1] + d3[i][2] * e[2];
                }
                // Transverse shear stress.  The 5/6 factor is a stress
                // factor; at the 2×2×2 Gauss points (ζ²=1/3) the parabolic
                // distribution 3/2·(1-(2s/t)²) of the expanded solid is
                // exactly one, so the constant Mindlin shear is the value
                // CalculiX reports there.
                let t2 = [
                    5.0 / 6.0 * shear_modulus * gamma[0],
                    5.0 / 6.0 * shear_modulus * gamma[1],
                ];
                // Local tensor components `[11,22,33,12,13,23]`; the
                // through-thickness normal stress is a first-order 3D
                // recovery for a layered section, centred after the loop.
                let szz = if layered {
                    poisson * (s[0] + s[1])
                } else {
                    0.0
                };
                let sig = [s[0], s[1], szz, s[2], t2[0], t2[1]];
                let eps = [e[0], e[1], 0.0, 0.5 * e[2], 0.5 * gamma[0], 0.5 * gamma[1]];
                let energy = 0.5
                    * (eps[0] * sig[0]
                        + eps[1] * sig[1]
                        + 2.0 * eps[3] * sig[3]
                        + 2.0 * eps[4] * sig[4]
                        + 2.0 * eps[5] * sig[5]);
                let mut point = point0;
                for i in 0..3 {
                    point[i] += s_local * axes[i][2];
                }
                raw.push((sig, eps, point, energy, szz, layer_t));
            }
        }
        layer_bottom += layer.thickness;
    }

    // Enforce the free-surface condition `∫ σzz dz = 0` and rotate each local
    // tensor to global components.
    let total_weight: f64 = raw.iter().map(|entry| entry.5).sum();
    let mean = if total_weight > 0.0 {
        raw.iter().map(|entry| entry.4 * entry.5).sum::<f64>() / total_weight
    } else {
        0.0
    };
    let mut out = Vec::with_capacity(raw.len());
    for (mut sig, eps, point, energy, szz, _) in raw {
        sig[2] = szz - mean;
        out.push(IntegrationPointResult {
            point,
            strain: strain_to_global(&eps, &axes),
            stress: tensor_to_global(&sig, &axes),
            energy,
        });
    }
    Ok(out)
}

/// Consistent mass matrix (translations plus rotary inertia).
///
/// A missing density yields a zero matrix; a negative density is an error.
pub fn mass(ctx: &ShellContext<'_>) -> Result<Vec<f64>, ShellError> {
    mass_with_section(ctx, &ShellSection::default())
}

/// Consistent mass matrix with a layered / variable-thickness section.
///
/// The translational mass uses the thickness interpolated at each quadrature
/// point (or the layer sum); the rotary inertia uses the section second
/// moment about the node plane, `t³/12 + offset²·t³`.  A `COMPOSITE` layup is
/// homogenised to its thickness-weighted mean density, which is exact for the
/// total mass and for a symmetric layup's rotary inertia.
pub fn mass_with_section(
    ctx: &ShellContext<'_>,
    section: &ShellSection<'_>,
) -> Result<Vec<f64>, ShellError> {
    let g = geometry(ctx)?;
    validate_section(ctx, &g, section)?;
    let axes = local_axes(ctx)?;
    let rho = mean_density(ctx, section)?;
    let ndof = 6 * g.nshell;
    let mut m = vec![0.0; ndof * ndof];
    if rho == 0.0 {
        return Ok(m);
    }
    let xl = local_coords(ctx.coords, &axes);
    for q in g.mass_rule {
        let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
        let det = jacobian_det(&xl, &sv);
        let t = thickness_at(ctx, section, &sv);
        let inertia = t * t * t / 12.0 + section.offset * section.offset * t * t * t;
        let w = rho * det * q.weight;
        for a in 0..g.nshell {
            for b in 0..g.nshell {
                let v = w * sv.n[a] * sv.n[b];
                if v == 0.0 {
                    continue;
                }
                for i in 0..3 {
                    m[(6 * a + i) * ndof + 6 * b + i] += v * t;
                    m[(6 * a + 3 + i) * ndof + 6 * b + 3 + i] += v * inertia;
                }
            }
        }
    }
    Ok(to_global(&m, &axes, g.nshell))
}

/// Consistent nodal load from a pressure on a shell surface or edge.
///
/// * `FaceLabel::ShellFace(1)` = `SPOS` (top), positive `p` acts along `−e3`.
/// * `FaceLabel::ShellFace(-1)` = `SNEG` (bottom), positive `p` acts along
///   `+e3`.
/// * `FaceLabel::P(1..)` = edge pressure (triangles 1..3, quads 1..4);
///   the resultant is `p · t · L` in the in-plane inward normal.
pub fn pressure(ctx: &ShellContext<'_>, face: FaceLabel, p: f64) -> Result<Vec<f64>, ShellError> {
    pressure_with_section(ctx, face, p, &ShellSection::default())
}

/// [`pressure`] with a layered / variable-thickness section.
///
/// Edge pressures use the mean nodal thickness of the loaded edge; surface
/// pressures do not depend on the thickness (the resultant is `p·A`).
pub fn pressure_with_section(
    ctx: &ShellContext<'_>,
    face: FaceLabel,
    p: f64,
    section: &ShellSection<'_>,
) -> Result<Vec<f64>, ShellError> {
    let g = geometry(ctx)?;
    let axes = local_axes(ctx)?;
    let ndof = 6 * g.nshell;
    let mut f = vec![0.0; ndof];
    match face {
        FaceLabel::ShellFace(sign) if sign != 0 => {
            let dir = if sign > 0 { -1.0 } else { 1.0 };
            for q in g.result_rule {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let det = jacobian_det(&local_coords(ctx.coords, &axes), &sv);
                let w = p * dir * det * q.weight;
                for a in 0..g.nshell {
                    // The surface traction is parallel to the normal, so its
                    // moment arm (±t/2 along e3) produces no moment.
                    f[6 * a + 2] += w * sv.n[a];
                }
            }
        }
        FaceLabel::P(n) => {
            let nedge = edge_count(&ctx.etype);
            let e = n as usize;
            if e == 0 || e > nedge {
                return Err(ShellError::BadFace {
                    face,
                    etype: ctx.etype.clone(),
                });
            }
            let xl = local_coords(ctx.coords, &axes);
            let nodes = edge_nodes(&ctx.etype, e);
            let thickness = edge_thickness(ctx, section, &nodes);
            let ci = centroid_2d(&xl);
            for q in ccx_fem::quadrature::line(3) {
                let (nn, dd) = shape::line_shape(nodes.len(), q.point[0]);
                let mut tv = [0.0; 2];
                for (a, &nidx) in nodes.iter().enumerate() {
                    tv[0] += dd[a] * xl[nidx][0];
                    tv[1] += dd[a] * xl[nidx][1];
                }
                let mut rr = [-tv[1], tv[0]];
                let mut em = [0.0; 2];
                for (a, &nidx) in nodes.iter().enumerate() {
                    em[0] += nn[a] * xl[nidx][0];
                    em[1] += nn[a] * xl[nidx][1];
                }
                let outward = [em[0] - ci[0], em[1] - ci[1]];
                if rr[0] * outward[0] + rr[1] * outward[1] > 0.0 {
                    rr = [-rr[0], -rr[1]];
                }
                let w = p * thickness * q.weight;
                for (a, &nidx) in nodes.iter().enumerate() {
                    f[6 * nidx] += w * nn[a] * rr[0];
                    f[6 * nidx + 1] += w * nn[a] * rr[1];
                }
            }
        }
        _ => {
            return Err(ShellError::BadFace {
                face,
                etype: ctx.etype.clone(),
            });
        }
    }
    Ok(to_global_force(&f, &axes, g.nshell))
}

// ---------------------------------------------------------------------------
// Geometry / element description
// ---------------------------------------------------------------------------

struct Geometry {
    shape: ShapeKind,
    nshell: usize,
    membrane_rule: &'static [QuadPoint],
    result_rule: &'static [QuadPoint],
    mass_rule: &'static [QuadPoint],
    /// Reduced shear rule for quadratic elements (empty for S3/S4).
    shear_rule: &'static [QuadPoint],
    /// Full rule used for the weak shear stabilisation of quadratic elements.
    shear_full_rule: &'static [QuadPoint],
}

fn is_shell(etype: &ElementType) -> bool {
    matches!(
        etype,
        ElementType::S3
            | ElementType::S4
            | ElementType::S4R
            | ElementType::S6
            | ElementType::S8
            | ElementType::S8R
    )
}

fn geometry(ctx: &ShellContext<'_>) -> Result<Geometry, ShellError> {
    use ElementType::*;
    // `Rule` is declared inside `rule`; expose the six rules through small
    // wrapper functions to keep call sites readable.
    fn tri3() -> &'static [QuadPoint] {
        rule_tri3()
    }
    fn tri7() -> &'static [QuadPoint] {
        rule_tri7()
    }
    fn quad2() -> &'static [QuadPoint] {
        rule_quad2()
    }
    fn quad3() -> &'static [QuadPoint] {
        rule_quad3()
    }
    let (shape, membrane_rule, result_rule, mass_rule, shear_rule, shear_full_rule) =
        match &ctx.etype {
            S3 => (ShapeKind::Tri3, tri3(), tri3(), tri3(), tri3(), tri3()),
            S4 | S4R => (
                ShapeKind::Quad4,
                quad2(),
                quad2(),
                quad2(),
                &[][..],
                &[][..],
            ),
            S6 => (ShapeKind::Tri6, tri7(), tri7(), tri7(), tri3(), tri7()),
            // `S8R` expands to a `C3D20R`, but a single flat eight-node
            // quadrilateral with the reduced 2×2 in-plane rule has an
            // hourglass zero mode (`exactly_six_zero_modes`); the full 3×3
            // rule is kept for stability.  See the module documentation.
            S8 | S8R => (
                ShapeKind::Quad8,
                quad3(),
                quad3(),
                quad3(),
                quad2(),
                quad3(),
            ),
            other => return Err(ShellError::Unsupported(other.clone())),
        };
    let nshell = shape.nnode();
    if ctx.coords.len() != nshell {
        return Err(ShellError::NodeCount {
            etype: ctx.etype.clone(),
            expected: nshell,
            got: ctx.coords.len(),
        });
    }
    if !ctx.thickness.is_finite() || ctx.thickness <= 0.0 {
        return Err(ShellError::InvalidThickness {
            thickness: ctx.thickness,
        });
    }
    for (a, x) in ctx.coords.iter().enumerate() {
        if !x.iter().all(|v| v.is_finite()) {
            return Err(ShellError::Degenerate(format!(
                "node {} has non-finite coordinates",
                a + 1
            )));
        }
    }
    Ok(Geometry {
        shape,
        nshell,
        membrane_rule,
        result_rule,
        mass_rule,
        shear_rule,
        shear_full_rule,
    })
}

fn rule_tri3() -> &'static [QuadPoint] {
    use std::sync::OnceLock;
    static C: OnceLock<Vec<QuadPoint>> = OnceLock::new();
    C.get_or_init(|| ccx_fem::quadrature::tri(3))
}
fn rule_tri7() -> &'static [QuadPoint] {
    use std::sync::OnceLock;
    static C: OnceLock<Vec<QuadPoint>> = OnceLock::new();
    C.get_or_init(|| ccx_fem::quadrature::tri(7))
}
fn rule_quad2() -> &'static [QuadPoint] {
    use std::sync::OnceLock;
    static C: OnceLock<Vec<QuadPoint>> = OnceLock::new();
    C.get_or_init(|| ccx_fem::quadrature::quad(2))
}
fn rule_quad3() -> &'static [QuadPoint] {
    use std::sync::OnceLock;
    static C: OnceLock<Vec<QuadPoint>> = OnceLock::new();
    C.get_or_init(|| ccx_fem::quadrature::quad(3))
}

fn edge_count(etype: &ElementType) -> usize {
    match etype {
        ElementType::S3 | ElementType::S6 => 3,
        _ => 4,
    }
}

fn edge_nodes(etype: &ElementType, edge: usize) -> Vec<usize> {
    match etype {
        ElementType::S3 => match edge {
            1 => vec![0, 1],
            2 => vec![1, 2],
            _ => vec![2, 0],
        },
        ElementType::S6 => match edge {
            1 => vec![0, 1, 3],
            2 => vec![1, 2, 4],
            _ => vec![2, 0, 5],
        },
        ElementType::S4 | ElementType::S4R => match edge {
            1 => vec![0, 1],
            2 => vec![1, 2],
            3 => vec![2, 3],
            _ => vec![3, 0],
        },
        _ => match edge {
            1 => vec![0, 1, 4],
            2 => vec![1, 2, 5],
            3 => vec![2, 3, 6],
            _ => vec![3, 0, 7],
        },
    }
}

/// Normal at a natural point, using the `norshell*.f` formula
/// `n = ∂x/∂ξ × ∂x/∂η`.
fn normal_at(
    coords: &[[f64; 3]],
    shape_kind: ShapeKind,
    xi: f64,
    eta: f64,
) -> Result<[f64; 3], ShellError> {
    let sv = shape::evaluate(shape_kind, xi, eta, 0.0);
    let mut dr = [0.0; 3];
    let mut ds = [0.0; 3];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            dr[i] += sv.d[a][0] * x[i];
            ds[i] += sv.d[a][1] * x[i];
        }
    }
    let n = cross(dr, ds);
    let len = norm(n);
    if !len.is_finite() || len < 1.0e-14 {
        return Err(ShellError::Degenerate(format!(
            "shell normal has length {len} at (xi, eta) = ({xi}, {eta})"
        )));
    }
    Ok(scale(n, 1.0 / len))
}

fn center_normal(coords: &[[f64; 3]], shape_kind: ShapeKind) -> Result<[f64; 3], ShellError> {
    let (xi, eta) = if shape_kind == ShapeKind::Tri3 || shape_kind == ShapeKind::Tri6 {
        (1.0 / 3.0, 1.0 / 3.0)
    } else {
        (0.0, 0.0)
    };
    normal_at(coords, shape_kind, xi, eta)
}

/// Nodal coordinates in the local `(e1, e2)` frame.
fn local_coords(coords: &[[f64; 3]], axes: &[[f64; 3]; 3]) -> Vec<[f64; 2]> {
    let e1 = [axes[0][0], axes[1][0], axes[2][0]];
    let e2 = [axes[0][1], axes[1][1], axes[2][1]];
    coords.iter().map(|x| [dot(*x, e1), dot(*x, e2)]).collect()
}

fn centroid_2d(xl: &[[f64; 2]]) -> [f64; 2] {
    let n = xl.len() as f64;
    let mut c = [0.0; 2];
    for x in xl {
        c[0] += x[0] / n;
        c[1] += x[1] / n;
    }
    c
}

// ---------------------------------------------------------------------------
// Kinematics helpers
// ---------------------------------------------------------------------------

fn derivatives_2d(xl: &[[f64; 2]], sv: &ShapeValues) -> (Vec<f64>, Vec<f64>) {
    let mut xr = 0.0;
    let mut yr = 0.0;
    let mut xs = 0.0;
    let mut ys = 0.0;
    for (a, x) in xl.iter().enumerate() {
        xr += sv.d[a][0] * x[0];
        yr += sv.d[a][0] * x[1];
        xs += sv.d[a][1] * x[0];
        ys += sv.d[a][1] * x[1];
    }
    let det = xr * ys - yr * xs;
    let n = xl.len();
    let mut nx = vec![0.0; n];
    let mut ny = vec![0.0; n];
    for a in 0..n {
        nx[a] = (ys * sv.d[a][0] - yr * sv.d[a][1]) / det;
        ny[a] = (-xs * sv.d[a][0] + xr * sv.d[a][1]) / det;
    }
    (nx, ny)
}

fn plane_stress_d3(material: &Material) -> Result<[[f64; 3]; 3], ShellError> {
    Ok(ccx_fem::material::plane_stress_d3(material)?)
}

fn membrane_b(nx: &[f64], ny: &[f64], n: usize) -> Vec<f64> {
    let ndof = 6 * n;
    let mut b = vec![0.0; 3 * ndof];
    for a in 0..n {
        let c = 6 * a;
        b[c] = nx[a];
        b[ndof + c + 1] = ny[a];
        b[2 * ndof + c] = ny[a];
        b[2 * ndof + c + 1] = nx[a];
    }
    b
}

fn membrane_strain(u: &[f64], nx: &[f64], ny: &[f64], n: usize) -> [f64; 3] {
    let mut e = [0.0; 3];
    for a in 0..n {
        let c = 6 * a;
        e[0] += nx[a] * u[c];
        e[1] += ny[a] * u[c + 1];
        e[2] += ny[a] * u[c] + nx[a] * u[c + 1];
    }
    e
}

fn bending_b(nx: &[f64], ny: &[f64], n: usize) -> Vec<f64> {
    let ndof = 6 * n;
    let mut b = vec![0.0; 3 * ndof];
    for a in 0..n {
        let c = 6 * a;
        // κ1 = θy,x
        b[c + 4] = nx[a];
        // κ2 = -θx,y
        b[ndof + c + 3] = -ny[a];
        // κ3 = θy,y - θx,x
        b[2 * ndof + c + 4] = ny[a];
        b[2 * ndof + c + 3] = -nx[a];
    }
    b
}

fn mindlin_curvature(u: &[f64], nx: &[f64], ny: &[f64], n: usize) -> [f64; 3] {
    let mut k = [0.0; 3];
    for a in 0..n {
        let c = 6 * a;
        k[0] += nx[a] * u[c + 4];
        k[1] -= ny[a] * u[c + 3];
        k[2] += ny[a] * u[c + 4] - nx[a] * u[c + 3];
    }
    k
}

/// Compatible covariant shear `[γ_rz, γ_sz]` row for one natural point.
fn covariant_shear_row(xl: &[[f64; 2]], sv: &ShapeValues, comp: usize, n: usize) -> Vec<f64> {
    let mut xr = 0.0;
    let mut yr = 0.0;
    let mut xs = 0.0;
    let mut ys = 0.0;
    for (a, x) in xl.iter().enumerate() {
        xr += sv.d[a][0] * x[0];
        yr += sv.d[a][0] * x[1];
        xs += sv.d[a][1] * x[0];
        ys += sv.d[a][1] * x[1];
    }
    let ndof = 6 * n;
    let mut b = vec![0.0; ndof];
    for a in 0..n {
        let c = 6 * a;
        if comp == 0 {
            b[c + 2] = sv.d[a][0];
            b[c + 3] = -sv.n[a] * yr;
            b[c + 4] = sv.n[a] * xr;
        } else {
            b[c + 2] = sv.d[a][1];
            b[c + 3] = -sv.n[a] * ys;
            b[c + 4] = sv.n[a] * xs;
        }
    }
    b
}

fn shear_row(
    xl: &[[f64; 2]],
    g: &Geometry,
    kind: ShearKind,
    xi: f64,
    eta: f64,
) -> Result<[Vec<f64>; 2], ShellError> {
    let n = g.nshell;
    let sv = shape::evaluate(g.shape, xi, eta, 0.0);
    let (brz, bsz) = match kind {
        ShearKind::Mitc3 => {
            let p1 = shape::evaluate(g.shape, 0.5, 0.0, 0.0);
            let p2 = shape::evaluate(g.shape, 0.5, 0.5, 0.0);
            let p3 = shape::evaluate(g.shape, 0.0, 0.5, 0.0);
            let ert1 = covariant_shear_row(xl, &p1, 0, n);
            let est2 = covariant_shear_row(xl, &p2, 1, n);
            let est3 = covariant_shear_row(xl, &p3, 1, n);
            let ert3 = covariant_shear_row(xl, &p3, 0, n);
            let mut cc = vec![0.0; 6 * n];
            for i in 0..6 * n {
                cc[i] = est2[i] - ert1[i] - est3[i] + ert3[i];
            }
            let mut brz = vec![0.0; 6 * n];
            let mut bsz = vec![0.0; 6 * n];
            for i in 0..6 * n {
                brz[i] = ert1[i] + eta * cc[i];
                bsz[i] = est2[i] - xi * cc[i];
            }
            (brz, bsz)
        }
        ShearKind::Mitc4 => {
            let a = covariant_shear_row(xl, &shape::evaluate(g.shape, 0.0, -1.0, 0.0), 0, n);
            let b = covariant_shear_row(xl, &shape::evaluate(g.shape, 0.0, 1.0, 0.0), 0, n);
            let c = covariant_shear_row(xl, &shape::evaluate(g.shape, -1.0, 0.0, 0.0), 1, n);
            let d = covariant_shear_row(xl, &shape::evaluate(g.shape, 1.0, 0.0, 0.0), 1, n);
            let w1 = 0.5 * (1.0 - eta);
            let w2 = 0.5 * (1.0 + eta);
            let w3 = 0.5 * (1.0 - xi);
            let w4 = 0.5 * (1.0 + xi);
            let mut brz = vec![0.0; 6 * n];
            let mut bsz = vec![0.0; 6 * n];
            for i in 0..6 * n {
                brz[i] = w1 * a[i] + w2 * b[i];
                bsz[i] = w3 * c[i] + w4 * d[i];
            }
            (brz, bsz)
        }
        ShearKind::Compatible => (
            covariant_shear_row(xl, &sv, 0, n),
            covariant_shear_row(xl, &sv, 1, n),
        ),
    };
    // Transform covariant → Cartesian at the evaluation point.
    let mut xr = 0.0;
    let mut yr = 0.0;
    let mut xs = 0.0;
    let mut ys = 0.0;
    for (a, x) in xl.iter().enumerate() {
        xr += sv.d[a][0] * x[0];
        yr += sv.d[a][0] * x[1];
        xs += sv.d[a][1] * x[0];
        ys += sv.d[a][1] * x[1];
    }
    let det = xr * ys - yr * xs;
    if !det.is_finite() || det <= 0.0 {
        return Err(ShellError::Degenerate(format!(
            "shear Jacobian determinant {det}"
        )));
    }
    let inv = [[ys / det, -yr / det], [-xs / det, xr / det]];
    let mut bx = vec![0.0; 6 * n];
    let mut by = vec![0.0; 6 * n];
    for i in 0..6 * n {
        bx[i] = inv[0][0] * brz[i] + inv[0][1] * bsz[i];
        by[i] = inv[1][0] * brz[i] + inv[1][1] * bsz[i];
    }
    Ok([bx, by])
}

#[derive(Clone, Copy)]
enum ShearKind {
    Mitc3,
    Mitc4,
    Compatible,
}

fn shear_strain(u: &[f64], xl: &[[f64; 2]], g: &Geometry, xi: f64, eta: f64) -> [f64; 2] {
    let kind = shear_kind(g.shape);
    let b = shear_row(xl, g, kind, xi, eta).unwrap();
    let mut gamma = [0.0; 2];
    for i in 0..u.len() {
        gamma[0] += b[0][i] * u[i];
        gamma[1] += b[1][i] * u[i];
    }
    gamma
}

// ---------------------------------------------------------------------------
// Section helpers (layers, nodal thickness, offset)
// ---------------------------------------------------------------------------

/// Section thickness used where no nodal interpolation is available.
fn uniform_thickness(ctx: &ShellContext<'_>, section: &ShellSection<'_>) -> f64 {
    if section.layers.is_empty() {
        ctx.thickness
    } else {
        section.layers.iter().map(|layer| layer.thickness).sum()
    }
}

/// Thickness interpolated from `section.nodal_thickness` at a natural point.
///
/// `*NODAL THICKNESS` stores `thicke(1,node)` (`../src/nodalthicknesss.f`,
/// applied by `../src/gen3delem.f`); the expanded solid uses that thickness
/// in the node coordinates.  The flat shell interpolates it with the same
/// shape functions (`printoutelem.f` does the same for the output points),
/// which is exact when the thickness varies linearly over the element.
fn thickness_at(ctx: &ShellContext<'_>, section: &ShellSection<'_>, sv: &ShapeValues) -> f64 {
    if section.nodal_thickness.len() == sv.n.len() {
        let mut t = 0.0;
        for (a, n) in sv.n.iter().enumerate() {
            t += n * section.nodal_thickness[a];
        }
        if t.is_finite() && t > 0.0 {
            return t;
        }
    }
    uniform_thickness(ctx, section)
}

/// Mean nodal thickness over an edge (used by edge pressures).
fn edge_thickness(ctx: &ShellContext<'_>, section: &ShellSection<'_>, nodes: &[usize]) -> f64 {
    if section.nodal_thickness.len() > nodes.iter().copied().max().unwrap_or(usize::MAX) {
        let sum: f64 = nodes
            .iter()
            .map(|&node| section.nodal_thickness[node])
            .sum();
        let mean = sum / nodes.len() as f64;
        if mean.is_finite() && mean > 0.0 {
            return mean;
        }
    }
    uniform_thickness(ctx, section)
}

/// Thickness-weighted mean density of the section.
fn mean_density(ctx: &ShellContext<'_>, section: &ShellSection<'_>) -> Result<f64, ShellError> {
    let density = |material: &Material| match material.density {
        None => Ok(0.0),
        Some(d) if d.is_finite() && d >= 0.0 => Ok(d),
        Some(d) => Err(ShellError::Fem(FemError::InvalidDensity { density: d })),
    };
    if section.layers.is_empty() {
        return density(ctx.material);
    }
    let mut total = 0.0;
    let mut weighted = 0.0;
    for layer in section.layers {
        let rho = density(layer.material)?;
        total += layer.thickness;
        weighted += layer.thickness * rho;
    }
    Ok(if total > 0.0 { weighted / total } else { 0.0 })
}

/// Validate the section data once per element evaluation.
fn validate_section(
    ctx: &ShellContext<'_>,
    g: &Geometry,
    section: &ShellSection<'_>,
) -> Result<(), ShellError> {
    for layer in section.layers {
        if !layer.thickness.is_finite() || layer.thickness <= 0.0 {
            return Err(ShellError::InvalidThickness {
                thickness: layer.thickness,
            });
        }
    }
    if !section.nodal_thickness.is_empty() {
        if section.nodal_thickness.len() != g.nshell {
            return Err(ShellError::NodeCount {
                etype: ctx.etype.clone(),
                expected: g.nshell,
                got: section.nodal_thickness.len(),
            });
        }
        for &t in section.nodal_thickness {
            if !t.is_finite() || t <= 0.0 {
                return Err(ShellError::InvalidThickness { thickness: t });
            }
        }
    }
    if !section.offset.is_finite() {
        return Err(ShellError::InvalidOffset {
            offset: section.offset,
        });
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Boundary-condition rotation projection (`gen3dboun.f`)
// ---------------------------------------------------------------------------

/// Project an applied rotation vector onto the shell tangent plane.
///
/// `../src/gen3dboun.f` (lines 630-682) checks whether an applied rotation
/// about an axis `a` has a component `dot = a·n` along the nodal drilling
/// direction `n`: a pure drilling rotation is skipped, otherwise the axis is
/// projected, `a' = a − dot·n`, and the applied angle is scaled by
/// `√(1−dot²)`.  The net rotation vector is therefore the tangential part
/// `r' = r − (r·n)·n` of the applied vector `r`.  This is linear, so the
/// projection of the sum of all applied axes equals the sum of the
/// projections and a single call reproduces CalculiX's per-axis MEANROT
/// MPCs.
pub fn project_rotation(rotation: [f64; 3], normal: [f64; 3]) -> [f64; 3] {
    let len = norm(normal);
    if !len.is_finite() || len == 0.0 {
        return rotation;
    }
    let n = scale(normal, 1.0 / len);
    let dot = dot(rotation, n);
    [
        rotation[0] - dot * n[0],
        rotation[1] - dot * n[1],
        rotation[2] - dot * n[2],
    ]
}

/// Section rotation of an expanded shell node recovered from its two
/// through-thickness faces.
///
/// `../src/knotmpc.f`/`gen3dboun.f` model the section as a rigid body
/// `u_i = u_ref + ω × (x_i − x_ref)`.  For a node of an expanded shell that is
/// not part of a knot (a midside node, or a node of a single merged group such
/// as `test/shellnor.inp`) the through-thickness pair gives
/// `u_top − u_bottom = ω × (t·n)`, hence the tangential part
/// `ω = (n × (u_top − u_bottom)) / t` (the offset cancels in the difference and
/// the drilling component along `n` is unobservable).  This is the rotation
/// `results_with_section_and_normal` expects; without it the recovered source
/// rotation is zero and the flat shell reports a spurious transverse shear.
///
/// `thickness` is the distance between the two faces; `normal` is the
/// `*NORMAL`/expanded through-thickness direction (it is normalized).  Returns
/// [`ShellError::InvalidThickness`] for a non-positive/non-finite thickness and
/// [`ShellError::InvalidAxis`] for a degenerate normal.
pub fn section_rotation_from_shell_faces(
    normal: [f64; 3],
    u_bottom: [f64; 3],
    u_top: [f64; 3],
    thickness: f64,
) -> Result<[f64; 3], ShellError> {
    if !thickness.is_finite() || thickness <= 0.0 {
        return Err(ShellError::InvalidThickness { thickness });
    }
    let n = normalize_user_normal(normal)?;
    let delta = [
        u_top[0] - u_bottom[0],
        u_top[1] - u_bottom[1],
        u_top[2] - u_bottom[2],
    ];
    // `n × Δu` is the rotation perpendicular to `n`; the result is already
    // orthogonal to `n` (a drilling part cannot be seen from the pair).
    let omega = cross(n, delta);
    Ok([
        omega[0] / thickness,
        omega[1] / thickness,
        omega[2] / thickness,
    ])
}

/// Nodal shell normals, used for the rotation projection above.
///
/// A node that belongs to one or more shell elements gets the normalised sum
/// of the centre normals `∂x/∂ξ × ∂x/∂η` of those elements (`norshell*.f`).
/// This is exact for a flat mesh (all element normals coincide, the situation
/// of `test/shell6rot2.inp` and `test/shell7rot.inp`) and the documented
/// approximation for a curved mesh, where CalculiX takes the thickness
/// direction through the expanded nodes of the node itself.
pub fn nodal_normals(model: &Model) -> Vec<Option<[f64; 3]>> {
    let mut normals = vec![None; model.nodes.len()];
    for element in &model.elements {
        if !is_shell(&element.etype) {
            continue;
        }
        let Some(shape_kind) = shape_of(&element.etype) else {
            continue;
        };
        let coords: Vec<[f64; 3]> = element
            .nodes
            .iter()
            .filter_map(|&node| model.nodes.get(node).map(|n| n.x))
            .collect();
        if coords.len() != element.nodes.len() {
            continue;
        }
        let Ok(normal) = center_normal(&coords, shape_kind) else {
            continue;
        };
        for &node in &element.nodes {
            if let Some(slot) = normals.get_mut(node) {
                let mut acc = slot.unwrap_or([0.0; 3]);
                for i in 0..3 {
                    acc[i] += normal[i];
                }
                *slot = Some(acc);
            }
        }
    }
    for normal in normals.iter_mut() {
        let Some(value) = *normal else {
            continue;
        };
        let len = norm(value);
        *normal = if len.is_finite() && len > 1.0e-12 {
            Some(scale(value, 1.0 / len))
        } else {
            None
        };
    }
    normals
}

fn shape_of(etype: &ElementType) -> Option<ShapeKind> {
    match etype {
        ElementType::S3 => Some(ShapeKind::Tri3),
        ElementType::S4 | ElementType::S4R => Some(ShapeKind::Quad4),
        ElementType::S6 => Some(ShapeKind::Tri6),
        ElementType::S8 | ElementType::S8R => Some(ShapeKind::Quad8),
        _ => None,
    }
}

// ---------------------------------------------------------------------------
// Stiffness assembly
// ---------------------------------------------------------------------------

/// Membrane, bending and membrane–bending stiffness of the section.
///
/// `s` is measured from the node plane.  The section occupies
/// `s ∈ [-t(1/2+offset), t(1/2-offset)]`; a `COMPOSITE` layup is stacked
/// from the bottom (`SNEG`) upwards, exactly as `gen3dfrom2d.f` expands it.
/// The three 3x3 blocks are
///
/// * `A = ∫ D(s) ds`, `B = ∫ D(s)·s ds`, `D = ∫ D(s)·s² ds`,
///
/// evaluated analytically for each layer.  For a single homogeneous layer
/// this gives `A = D·t`, `B = -D·offset·t²`,
/// `D = D·(t³/12 + offset²·t³)`, matching the expanded solid's geometry.
/// The three 3x3 section blocks `(A, B, D)`.
type SectionBlocks = ([[f64; 3]; 3], [[f64; 3]; 3], [[f64; 3]; 3]);

fn section_abd(
    ctx: &ShellContext<'_>,
    section: &ShellSection<'_>,
    sv: &ShapeValues,
) -> Result<SectionBlocks, ShellError> {
    let mut a = [[0.0; 3]; 3];
    let mut b = [[0.0; 3]; 3];
    let mut d = [[0.0; 3]; 3];
    if section.layers.is_empty() {
        let t = thickness_at(ctx, section, sv);
        let elastic = plane_stress_d3(ctx.material)?;
        let s0 = -t * (0.5 + section.offset);
        let s1 = t * (0.5 - section.offset);
        add_layer_blocks(&mut a, &mut b, &mut d, &elastic, s0, s1);
    } else {
        let total: f64 = section.layers.iter().map(|layer| layer.thickness).sum();
        let mut s0 = -total * (0.5 + section.offset);
        for layer in section.layers {
            let s1 = s0 + layer.thickness;
            let elastic = plane_stress_d3(layer.material)?;
            add_layer_blocks(&mut a, &mut b, &mut d, &elastic, s0, s1);
            s0 = s1;
        }
    }
    Ok((a, b, d))
}

fn add_layer_blocks(
    a: &mut [[f64; 3]; 3],
    b: &mut [[f64; 3]; 3],
    d: &mut [[f64; 3]; 3],
    elastic: &[[f64; 3]; 3],
    s0: f64,
    s1: f64,
) {
    let i0 = s1 - s0;
    let i1 = 0.5 * (s1 * s1 - s0 * s0);
    let i2 = (s1 * s1 * s1 - s0 * s0 * s0) / 3.0;
    for i in 0..3 {
        for j in 0..3 {
            a[i][j] += elastic[i][j] * i0;
            b[i][j] += elastic[i][j] * i1;
            d[i][j] += elastic[i][j] * i2;
        }
    }
}

/// Membrane and bending stiffness `∫[Bm,Bb]ᵀ[A,B;B,D][Bm,Bb] dA`.
fn add_plate_terms(
    k: &mut [f64],
    ctx: &ShellContext<'_>,
    g: &Geometry,
    axes: &[[f64; 3]; 3],
    section: &ShellSection<'_>,
) -> Result<(), ShellError> {
    let xl = local_coords(ctx.coords, axes);
    let ndof = 6 * g.nshell;
    let mut bm = vec![0.0; 3 * ndof];
    let mut bb = vec![0.0; 3 * ndof];
    for q in g.membrane_rule {
        let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
        let (nx, ny) = derivatives_2d(&xl, &sv);
        let det = jacobian_det(&xl, &sv);
        let (a, b, d) = section_abd(ctx, section, &sv)?;
        bm.copy_from_slice(&membrane_b(&nx, &ny, g.nshell));
        bb.copy_from_slice(&bending_b(&nx, &ny, g.nshell));
        let w = det * q.weight;
        add_bt_db(k, ndof, &bm, 3, &a, w);
        add_bt_db(k, ndof, &bb, 3, &d, w);
        add_bt_db_cross(k, ndof, &bm, &bb, &b, w);
    }
    Ok(())
}

fn add_shear(
    k: &mut [f64],
    ctx: &ShellContext<'_>,
    g: &Geometry,
    axes: &[[f64; 3]; 3],
    section: &ShellSection<'_>,
) -> Result<(), ShellError> {
    let xl = local_coords(ctx.coords, axes);
    let ndof = 6 * g.nshell;
    let kind = shear_kind(g.shape);

    // Reduced (or MITC) rule.  The shear stiffness is 5/6·G·t with the
    // thickness of every quadrature point.
    let mut kr = vec![0.0; ndof * ndof];
    let rule = if kind_is_mitc(kind) {
        g.membrane_rule
    } else {
        g.shear_rule
    };
    for q in rule {
        let b = shear_row(&xl, g, kind, q.point[0], q.point[1])?;
        let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
        let det = jacobian_det(&xl, &sv);
        let gk = section_shear_stiffness(ctx, section, &sv)?;
        add_bt_db_2(&mut kr, ndof, &b, &[[gk, 0.0], [0.0, gk]], det * q.weight);
    }
    if matches!(kind, ShearKind::Mitc4) {
        for (a, b) in k.iter_mut().zip(kr.iter()) {
            *a += *b;
        }
        return Ok(());
    }
    if matches!(kind, ShearKind::Mitc3) {
        // MITC3 alone has one spurious zero-energy mode for some meshes.
        // A very weak compatible-shear contribution removes it without
        // measurable locking (β = 1e-4).
        let mut kc = vec![0.0; ndof * ndof];
        for q in g.membrane_rule {
            let b = shear_row(&xl, g, ShearKind::Compatible, q.point[0], q.point[1])?;
            let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
            let det = jacobian_det(&xl, &sv);
            let gk = section_shear_stiffness(ctx, section, &sv)?;
            add_bt_db_2(&mut kc, ndof, &b, &[[gk, 0.0], [0.0, gk]], det * q.weight);
        }
        let beta = 1.0e-4;
        for i in 0..ndof * ndof {
            k[i] += kr[i] + beta * (kc[i] - kr[i]);
        }
        return Ok(());
    }

    // Weak full-rule stabilisation removes possible hourglass modes of the
    // reduced shear rule without re-introducing locking.
    let mut kf = vec![0.0; ndof * ndof];
    for q in g.shear_full_rule {
        let b = shear_row(&xl, g, kind, q.point[0], q.point[1])?;
        let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
        let det = jacobian_det(&xl, &sv);
        let gk = section_shear_stiffness(ctx, section, &sv)?;
        add_bt_db_2(&mut kf, ndof, &b, &[[gk, 0.0], [0.0, gk]], det * q.weight);
    }
    let beta = 1.0e-4;
    for i in 0..ndof * ndof {
        k[i] += kr[i] + beta * (kf[i] - kr[i]);
    }
    Ok(())
}

/// `5/6·G·t` of the section: `Σ 5/6·G_l·t_l` for a layup.
fn section_shear_stiffness(
    ctx: &ShellContext<'_>,
    section: &ShellSection<'_>,
    sv: &ShapeValues,
) -> Result<f64, ShellError> {
    let shear = |material: &Material| -> Result<f64, ShellError> {
        let (young, poisson) = ccx_fem::material::elastic_params(material)?;
        Ok(5.0 / 6.0 * young / (2.0 * (1.0 + poisson)))
    };
    if section.layers.is_empty() {
        return Ok(shear(ctx.material)? * thickness_at(ctx, section, sv));
    }
    let mut gk = 0.0;
    for layer in section.layers {
        gk += shear(layer.material)? * layer.thickness;
    }
    Ok(gk)
}

fn shear_kind(shape_kind: ShapeKind) -> ShearKind {
    match shape_kind {
        ShapeKind::Tri3 => ShearKind::Mitc3,
        ShapeKind::Quad4 => ShearKind::Mitc4,
        _ => ShearKind::Compatible,
    }
}

fn kind_is_mitc(kind: ShearKind) -> bool {
    matches!(kind, ShearKind::Mitc3 | ShearKind::Mitc4)
}

/// Artificial weak drilling stiffness (see the module documentation).
fn add_drilling(
    k: &mut [f64],
    ctx: &ShellContext<'_>,
    g: &Geometry,
    axes: &[[f64; 3]; 3],
    section: &ShellSection<'_>,
) -> Result<(), ShellError> {
    let ndof = 6 * g.nshell;
    let xl = local_coords(ctx.coords, axes);
    for q in g.mass_rule {
        let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
        let (nx, ny) = derivatives_2d(&xl, &sv);
        let det = jacobian_det(&xl, &sv);
        // 1e-4 · G · t (the shear helper carries an extra 5/6).
        let factor = 1.0e-4 * section_shear_stiffness(ctx, section, &sv)? * 6.0 / 5.0;
        let mut b = vec![0.0; ndof];
        for a in 0..g.nshell {
            let c = 6 * a;
            // γ_drill = θ3 − ½(∂v/∂x − ∂u/∂y) in the local frame.
            b[c] += 0.5 * ny[a];
            b[c + 1] -= 0.5 * nx[a];
            b[c + 5] += sv.n[a];
        }
        let w = factor * det * q.weight;
        for i in 0..ndof {
            if b[i] == 0.0 {
                continue;
            }
            for j in 0..ndof {
                k[i * ndof + j] += w * b[i] * b[j];
            }
        }
    }
    Ok(())
}

fn jacobian_det(xl: &[[f64; 2]], sv: &ShapeValues) -> f64 {
    let mut xr = 0.0;
    let mut yr = 0.0;
    let mut xs = 0.0;
    let mut ys = 0.0;
    for (a, x) in xl.iter().enumerate() {
        xr += sv.d[a][0] * x[0];
        yr += sv.d[a][0] * x[1];
        xs += sv.d[a][1] * x[0];
        ys += sv.d[a][1] * x[1];
    }
    xr * ys - yr * xs
}

// ---------------------------------------------------------------------------
// Small matrix helpers
// ---------------------------------------------------------------------------

fn add_bt_db_2(out: &mut [f64], ndof: usize, b: &[Vec<f64>; 2], d: &[[f64; 2]; 2], w: f64) {
    let mut db = vec![0.0; 2 * ndof];
    for i in 0..2 {
        for j in 0..2 {
            for c in 0..ndof {
                db[i * ndof + c] += d[i][j] * b[j][c];
            }
        }
    }
    for i in 0..ndof {
        for j in 0..ndof {
            out[i * ndof + j] += w * (b[0][i] * db[j] + b[1][i] * db[ndof + j]);
        }
    }
}

fn add_bt_db(out: &mut [f64], ndof: usize, b: &[f64], m: usize, d: &[[f64; 3]; 3], w: f64) {
    let mut db = vec![0.0; m * ndof];
    for i in 0..m {
        for j in 0..m {
            let dij = d[i][j];
            if dij == 0.0 {
                continue;
            }
            for c in 0..ndof {
                db[i * ndof + c] += dij * b[j * ndof + c];
            }
        }
    }
    for i in 0..ndof {
        for j in 0..ndof {
            let mut s = 0.0;
            for r in 0..m {
                s += b[r * ndof + i] * db[r * ndof + j];
            }
            out[i * ndof + j] += w * s;
        }
    }
}

/// `w · (Bmᵀ D Bb + Bbᵀ D Bm)` for the `OFFSET=` membrane–bending coupling.
fn add_bt_db_cross(
    out: &mut [f64],
    ndof: usize,
    bm: &[f64],
    bb: &[f64],
    d: &[[f64; 3]; 3],
    w: f64,
) {
    let mut db = vec![0.0; 3 * ndof];
    for i in 0..3 {
        for j in 0..3 {
            let dij = d[i][j];
            if dij == 0.0 {
                continue;
            }
            for c in 0..ndof {
                db[i * ndof + c] += dij * bb[j * ndof + c];
            }
        }
    }
    for i in 0..ndof {
        for j in 0..ndof {
            let mut s = 0.0;
            for r in 0..3 {
                s += bm[r * ndof + i] * db[r * ndof + j];
            }
            let v = w * s;
            out[i * ndof + j] += v;
            out[j * ndof + i] += v;
        }
    }
}

fn symmetrize(mut k: Vec<f64>, n: usize) -> Vec<f64> {
    for i in 0..n {
        for j in (i + 1)..n {
            let v = 0.5 * (k[i * n + j] + k[j * n + i]);
            k[i * n + j] = v;
            k[j * n + i] = v;
        }
    }
    k
}

/// `K_global = Tᵀ K_local T` for a block-diagonal rotation transform.
fn to_global(kl: &[f64], axes: &[[f64; 3]; 3], nnode: usize) -> Vec<f64> {
    let n = 6 * nnode;
    let mut kg = vec![0.0; n * n];
    for a in 0..nnode {
        for b in 0..nnode {
            for bi in 0..2 {
                for bj in 0..2 {
                    // 3x3 sub-block.
                    let mut x = [[0.0; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            x[i][j] = kl[(6 * a + 3 * bi + i) * n + 6 * b + 3 * bj + j];
                        }
                    }
                    let mut y = [[0.0; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            let mut s = 0.0;
                            for p in 0..3 {
                                for q in 0..3 {
                                    // R * x * Rᵀ
                                    s += axes[i][p] * x[p][q] * axes[j][q];
                                }
                            }
                            y[i][j] = s;
                        }
                    }
                    for i in 0..3 {
                        for j in 0..3 {
                            kg[(6 * a + 3 * bi + i) * n + 6 * b + 3 * bj + j] = y[i][j];
                        }
                    }
                }
            }
        }
    }
    kg
}

fn to_global_force(fl: &[f64], axes: &[[f64; 3]; 3], nnode: usize) -> Vec<f64> {
    let n = 6 * nnode;
    let mut fg = vec![0.0; n];
    for a in 0..nnode {
        for blk in 0..2 {
            for i in 0..3 {
                let mut s = 0.0;
                for p in 0..3 {
                    s += axes[i][p] * fl[6 * a + 3 * blk + p];
                }
                fg[6 * a + 3 * blk + i] = s;
            }
        }
    }
    fg
}

fn to_local(ug: &[f64], axes: &[[f64; 3]; 3], nnode: usize) -> Vec<f64> {
    let n = 6 * nnode;
    let mut ul = vec![0.0; n];
    for a in 0..nnode {
        for blk in 0..2 {
            for i in 0..3 {
                let mut s = 0.0;
                for p in 0..3 {
                    // (Rᵀ u)_i = Σ_p R[p][i] u_p = Σ_p axes[p][i] u_p
                    s += axes[p][i] * ug[6 * a + 3 * blk + p];
                }
                ul[6 * a + 3 * blk + i] = s;
            }
        }
    }
    ul
}

fn surface_point(coords: &[[f64; 3]], sv: &ShapeValues, axes: &[[f64; 3]; 3], z: f64) -> [f64; 3] {
    let mut p = [0.0; 3];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            p[i] += sv.n[a] * x[i];
        }
    }
    for i in 0..3 {
        p[i] += z * axes[i][2];
    }
    p
}

/// Transform a symmetric local tensor (6 components, `[11,22,33,12,13,23]`)
/// to global components `[xx,yy,zz,xy,xz,yz]`.
fn tensor_to_global(s: &[f64; 6], axes: &[[f64; 3]; 3]) -> [f64; 6] {
    let mut m = [[0.0; 3]; 3];
    m[0][0] = s[0];
    m[1][1] = s[1];
    m[2][2] = s[2];
    m[0][1] = s[3];
    m[1][0] = s[3];
    m[0][2] = s[4];
    m[2][0] = s[4];
    m[1][2] = s[5];
    m[2][1] = s[5];
    let mut g = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    sum += axes[i][p] * m[p][q] * axes[j][q];
                }
            }
            g[i][j] = sum;
        }
    }
    [g[0][0], g[1][1], g[2][2], g[0][1], g[0][2], g[1][2]]
}

/// Same as [`tensor_to_global`] but the input shear components are tensor
/// (half) shears and the output uses engineering shear.
fn strain_to_global(e: &[f64; 6], axes: &[[f64; 3]; 3]) -> [f64; 6] {
    let s = tensor_to_global(e, axes);
    [s[0], s[1], s[2], 2.0 * s[3], 2.0 * s[4], 2.0 * s[5]]
}

// ---------------------------------------------------------------------------
// Vector helpers
// ---------------------------------------------------------------------------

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

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn project_on_plane(a: [f64; 3], n: [f64; 3]) -> [f64; 3] {
    [
        a[0] - n[0] * dot(a, n),
        a[1] - n[1] * dot(a, n),
        a[2] - n[2] * dot(a, n),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::Elastic;

    fn steel() -> Material {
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

    fn ctx<'a>(
        etype: ElementType,
        coords: &'a [[f64; 3]],
        t: f64,
        mat: &'a Material,
    ) -> ShellContext<'a> {
        ShellContext {
            etype,
            coords,
            thickness: t,
            material: mat,
            axis1: None,
        }
    }

    #[test]
    fn dofs() {
        for e in [
            ElementType::S3,
            ElementType::S4,
            ElementType::S4R,
            ElementType::S6,
            ElementType::S8,
            ElementType::S8R,
        ] {
            assert_eq!(dofs_per_node(&e), 6);
        }
        assert_eq!(dofs_per_node(&ElementType::CPS4), 0);
    }

    #[test]
    fn axes_of_flat_quad() {
        let m = steel();
        let c = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let a = local_axes(&ctx(ElementType::S4, &c, 0.01, &m)).unwrap();
        assert!((a[0][0] - 1.0).abs() < 1e-14);
        assert!((a[1][1] - 1.0).abs() < 1e-14);
        assert!((a[2][2] - 1.0).abs() < 1e-14);
    }

    #[test]
    fn bad_inputs() {
        let m = steel();
        let c = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        assert!(matches!(
            stiffness(&ctx(ElementType::S4, &c, 0.0, &m)),
            Err(ShellError::InvalidThickness { .. })
        ));
        assert!(matches!(
            stiffness(&ctx(ElementType::S4, &c[..3], 0.01, &m)),
            Err(ShellError::NodeCount { .. })
        ));
        let degenerate = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        assert!(matches!(
            local_axes(&ctx(ElementType::S4, &degenerate, 0.01, &m)),
            Err(ShellError::Degenerate(_))
        ));
        let no_mat = Material::default();
        assert!(matches!(
            stiffness(&ctx(ElementType::S4, &c, 0.01, &no_mat)),
            Err(ShellError::Fem(FemError::MissingElastic { .. }))
        ));
    }
}
