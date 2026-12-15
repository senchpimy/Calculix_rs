//! `ccx-thermal` — heat-transfer element routines for the CalculiX Rust port.
//!
//! The crate implements the element level of a heat-transfer analysis
//! (`*HEAT TRANSFER`, steady state or transient): conduction, heat capacity,
//! surface heat flux (`*DFLUX`), convection (`*FILM`) and grey-body radiation
//! (`*RADIATE`) for every continuum element family supported by
//! [`ccx_fem`], and the heat-flux output at the integration points.
//!
//! Supported elements
//! ------------------
//! * solids `C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10, C3D15, C3D20, C3D20R`;
//! * plane stress `CPS3/4/4R/6/8/8R` and plane strain `CPE3/4/4R/6/8/8R`;
//! * axisymmetric `CAX3/4/4R/6/8/8R`;
//! * membranes `M3D3/4/4R/6/8/8R` and the Abaqus-compatible `M2D3/M2D4`
//!   (see the "Membranes" section below).
//!
//! Everything else (trusses, beams, shells, network elements, point elements)
//! is reported as [`ThermalError::Unsupported`]. The same restriction applies
//! to `ccx-fem`, whose shape functions, quadrature rules and node orders are
//! reused here; `C3D8I` is integrated with the full 2x2x2 rule (the
//! incompatible modes of the mechanical element do not exist for the scalar
//! temperature field, so `C3D8I` and `C3D8` share the same thermal
//! formulation, exactly as in `../src/e_c3d_th.f`).
//!
//! Membranes
//! ---------
//! `M3D*` are 3-D surface elements with a thickness (`../src/gen3dmembrane.f`
//! expands them to zero-bending solid layers; the temperature is constant
//! through the thickness). With `(xi, eta) -> x` the isoparametric map of
//! the surface, `J = [t_xi, t_eta]` (`t_xi = sum dN_a/dxi x_a`), metric
//! `G = J^T J` and `dA = sqrt(det G) dxi deta`:
//!
//! ```text
//! K_ab = integral t k grad(N_a).grad(N_b) dA
//! C_ab = integral t rho c N_a N_b dA
//! f_a  = integral t q N_a ds          (edge flux, heat into the body)
//! ```
//!
//! with `grad(N_a)` the in-plane gradient of the surface (least-squares
//! solution of `J^T grad(N_a) = [dN_a/dxi, dN_a/deta]^T`). Edge loads use the
//! `P1..P4` edge labels of the 2-D families (`P1..P3` for triangles) and the
//! membrane thickness. The volume weight is `dA * thickness`; no membrane
//! reference deck exercises heat transfer in this tree, so the formulation
//! is tested element-wise (`tests/membrane.rs`).
//!
//! Coupled temperature–displacement
//! --------------------------------
//! [`CoupledContext`], [`thermal_expansion_vector`] and
//! [`thermal_expansion_coupling`] provide the thermoelastic coupling element
//! routines (`*EXPANSION` load vector and its temperature derivative); see
//! the `coupled` module documentation for the formulas and the hook for the
//! solver (`*COUPLED TEMPERATURE-DISPLACEMENT` is a staggered scheme in
//! CalculiX, the thermal element matrices are the ones of this crate).
//!
//! Thermal contact (`*GAP CONDUCTANCE`)
//! ------------------------------------
//! [`GapConductanceTable`] evaluates the conductivity-vs-pressure/temperature
//! table (`../src/gapconductances.f`, `materialdata_sp.f`), and
//! [`gap_conductance_point`] / [`gap_conductance_interface`] assemble the
//! symmetric thermal contact interface matrix and internal nodal flow for a
//! face-to-face or node-to-face contact element
//! (`springstiff_*_th.f`, `springforc_*_th.f`); see the `gap` module.
//!
//! Modal heat transfer (`*HEAT TRANSFER, FREQUENCY`)
//! -----------------------------------------------
//! The generalised thermal eigenproblem is `K phi = lambda C phi` with the
//! [`conductivity_matrix`] `K` and the [`capacity_matrix`] `C` of this crate
//! (`heattransfers.f` sets `nmethod = 2`; `e_c3d_th.f` builds both matrices
//! in the same pass with the stiffness rule). `lambda = omega^2`, the
//! frequency is `sqrt(lambda)/(2 pi)` and the modal dynamic step integrates
//! `q_dot + lambda q = phi^T f / (phi^T C phi)`. No element routine is
//! missing for this path: the solver needs the modal flags in the parsed
//! `*HEAT TRANSFER` step (currently dropped by `ccx-input`) and a
//! generalised eigen-solve (`ccx-dynamics::generalized_eigen`). Note that
//! [`capacity_matrix`] uses the full quadrature rule while CalculiX uses the
//! stiffness rule of the element (`hex(2)` for `C3D20R`), which can shift
//! the eigenvalues of reduced elements slightly.
//!
//!
//! Axisymmetric elements
//! ---------------------
//! `(r, z)` are read from `(x, y)`; all matrices and vectors are integrated
//! over the complete revolution. With `N_a(r,z)` the in-plane shape functions
//! and `dV = r dr dz dtheta`:
//!
//! ```text
//! K_ab = 2*pi * integral k (dN_a/dr dN_b/dr + dN_a/dz dN_b/dz) r dr dz
//! C_ab = 2*pi * integral rho c N_a N_b r dr dz
//! f_a  = 2*pi * integral q N_a r ds        (edge flux, heat into the body)
//! ```
//!
//! This is the exact axisymmetric counterpart of the 2-degree wedge expansion
//! of `../src/gen3dfrom2d.f` (`thickness = 2*pi/180`, `../src/solidsections.f`
//! lines 251-264): the full-circle result is `180` times the wedge result,
//! while temperatures and fluxes are identical. No division by `r` occurs in
//! the thermal element, so nodes on the axis (`r = 0`) are allowed; their
//! revolved volume/area weight is simply zero. A negative radius is an error.
//! As in `ccx-elements2::axisym`, the conduction matrix and the reported
//! integration points use the CalculiX stiffness rule (`tri(1)`, `quad(2)`,
//! `quad(1)`, `tri(3)`, `quad(3)`, `quad(2)` for `CAX3..CAX8R`), while the
//! capacity matrix uses the corresponding full rule so that `sum(C)` is exact
//! for straight-sided elements.
//!
//! Degrees of freedom
//! ------------------
//! One per node (the temperature), node-major ordering: row/column `a` of an
//! `n x n` element matrix belongs to local node `a`.
//!
//! Integration rules
//! -----------------
//! The volume integrals use the *full* rules of `ccx-fem`
//! (`hex(2)`/`hex(3)`, `tet(1)`/`tet(4)`, `wedge(3,2)`/`wedge(3,3)`,
//! `tri(3)`/`tri(7)`, `quad(2)`/`quad(3)`). CalculiX uses the stiffness rule
//! of the element in `e_c3d_th.f` instead (1 point for `C3D8R`, 2 points for
//! `C3D6`, 8 points for `C3D20R`, ...); both give the exact total volume and
//! the exact constant gradient, but the full rule also makes
//! `capacity_matrix` exact for distorted elements (total `rho*c*V`). For the
//! transient term this is the same deliberate choice as
//! `ccx_fem::element_mass` and is documented as a deviation.
//!
//! Surface integrals (flux, film, radiation) use the exact rule of the face
//! shape functions (`quad(2)`, `quad(3)`, `tri(1)`, `tri(3)`), i.e. the rule
//! `ccx-fem::pressure_vector` uses. See `src/faces.rs` for the difference with the
//! reduced face rules of CalculiX.
//!
//! Sign conventions (all reproduced from the original sources)
//! -----------------------------------------------------------
//! * [`flux_vector`] — `*DFLUX` surface flux. **A positive `q` is heat
//!   entering the body through the face** (`e_c3d_rhs_th.f`, lines 447-452:
//!   "flux INTO the face is positive (input deck convention) this is
//!   different from the convention in the theory"). The consistent load is
//!   `f_a = q * integral(N_a) dA`.
//!   `*CFLUX` is nodal in CalculiX (it is applied directly to the
//!   right-hand side, one node at a time, `cflux.f`); at element level the
//!   equivalent distributed flux is the same `q * integral(N_a) dA`, which is
//!   what this routine computes.
//! * [`body_flux_vector`] — `*DFLUX, BF` body flux per unit volume. The
//!   consistent load is `f_a = q * integral(N_a) dV`, positive into the body,
//!   the `jltyp = 1` branch of `dflux.f` and `e_c3d_th.f` lines 513-548.
//! * [`film_matrix`] / [`film_vector`] — `*FILM`. `h` is the (positive)
//!   film coefficient and `t_ref` the sink temperature (`*FILM` data line:
//!   `element, F1, sink temperature, film coefficient`, `films.f` lines
//!   214-231). `K += h * integral(N_a N_b) dA`,
//!   `f += h * t_ref * integral(N_a) dA`, see `e_c3d_th.f` lines 752-756 and
//!   782-784.
//! * [`radiation_matrix`] / [`radiation_vector`] — `*RADIATE`. With
//!   `T_abs = T - t_abs_zero` (CalculiX `physcon(1)` is the absolute zero,
//!   typically `-273.15`) the surface loses
//!   `q_out = eps * sigma * (T_abs^4 - T_env_abs^4)` per unit area
//!   (`e_c3d_th.f` lines 757-761). The Newton linearisation at a surface
//!   temperature `t_surface` gives
//!   `h_r = 4 * eps * sigma * (t_surface - t_abs_zero)^3` and the
//!   temperature independent shape integral
//!   `S_ab = eps * sigma * integral(N_a N_b) dA`, returned by
//!   [`radiation_matrix`]. The linearised system is
//!
//!   ```text
//!   (K_cond + 4 T_abs^3 S) T_new = f_other + 4 T_abs^3 S * t_surface
//!                                  + radiation_vector(t_surface, t_env)
//!   ```
//!
//!   with `radiation_vector = integral(N_a) eps sigma (T_env_abs^4 -
//!   T_surface_abs^4) dA`, i.e. the net radiative flux *into* the surface.
//!   [`radiation_matrix_at`] returns `4 T_abs^3 S` directly (the contract's
//!   `radiation_matrix` has no temperature argument, hence the split).
//! * [`results`] — `q = -k * grad(T)` at every integration point
//!   (`calcstressheatfluxfem.f` lines 249-255).
//!
//! Numeric sign tests against the reference decks (see `tests/thermal.rs`):
//!
//! * `oneel20df.inp` (`*DFLUX S1, -100`, `k = 50`, unit cube, opposite face
//!   at `T = 0`): `T = -2` on the loaded face and `qx = +100` — matches
//!   `oneel20df.dat.ref`.
//! * `oneel20fi.inp` (`*FILM F1, -12, 10`): `T = -2` — matches
//!   `oneel20fi.dat.ref`.
//! * `oneel20cf.inp` (`*CFLUX`, total `-120` over the face): `T = -2.4` and
//!   `qx = 120` — matches `oneel20cf.dat.ref`; the consistent nodal values
//!   of a uniform `-120` flux (`-q/12` at corners, `q/3` at midside nodes)
//!   are exactly the deck's concentrated values.
//! * `oneel8ra.inp` (`*RADIATE R1, -12, 1`): steady state `T = -0.9507386`,
//!   `qx = 47.53693` — matches `oneel8ra.dat.ref`.
//!
//! No `unsafe` code. User-data errors are returned as [`ThermalError`];
//! degenerate or inverted elements are reported as
//! [`ThermalError::BadJacobian`].

#![forbid(unsafe_code)]

mod coupled;
mod faces;
mod gap;

pub use coupled::{CoupledContext, thermal_expansion_coupling, thermal_expansion_vector};
pub use gap::{
    GapConductanceTable, GapInterfaceResult, GapPoint, gap_conductance_interface,
    gap_conductance_point,
};

use ccx_fem::quadrature::{self, QuadPoint};
use ccx_fem::shape::{self, ShapeKind};
use ccx_model::{
    ElementType, FaceLabel, Material, PhysicalConstants as ModelPhysicalConstants, det3, inv3,
};
use faces::{plane_edge, solid_face};

/// Number of degrees of freedom per node of a heat-transfer analysis.
///
/// One (the temperature), for every element type and every node.
pub fn dofs_per_node() -> usize {
    1
}

/// Default absolute zero of the temperature scale (`physcon(1)`).
///
/// This is the value of `*PHYSICAL CONSTANTS,ABSOLUTE ZERO=-273.15`; a deck
/// can override it and [`PhysicalConstants::from_model`] carries that value
/// into the radiation routines.
pub const DEFAULT_ABSOLUTE_ZERO: f64 = -273.15;

/// Default Stefan-Boltzmann constant (`physcon(2)`), in the deck units.
pub const DEFAULT_STEFAN_BOLTZMANN: f64 = 5.669e-8;

/// Physical constants used by the radiation routines.
///
/// `absolute_zero` is CalculiX `physcon(1)` and `stefan_boltzmann` is
/// `physcon(2)` (`../src/physicalconstantss.f`). Keeping them in one value
/// lets a caller take the deck settings without repeating the two scalar
/// arguments of [`radiation_matrix`] / [`radiation_vector`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhysicalConstants {
    /// Absolute zero of the temperature scale (`physcon(1)`).
    pub absolute_zero: f64,
    /// Stefan-Boltzmann constant (`physcon(2)`).
    pub stefan_boltzmann: f64,
}

impl Default for PhysicalConstants {
    fn default() -> Self {
        Self {
            absolute_zero: DEFAULT_ABSOLUTE_ZERO,
            stefan_boltzmann: DEFAULT_STEFAN_BOLTZMANN,
        }
    }
}

impl PhysicalConstants {
    /// Build the pair explicitly.
    pub fn new(absolute_zero: f64, stefan_boltzmann: f64) -> Self {
        Self {
            absolute_zero,
            stefan_boltzmann,
        }
    }

    /// Take the values of a parsed `*PHYSICAL CONSTANTS` block.
    ///
    /// Missing entries fall back to CalculiX's defaults
    /// ([`DEFAULT_ABSOLUTE_ZERO`], [`DEFAULT_STEFAN_BOLTZMANN`]).
    pub fn from_model(model: &ModelPhysicalConstants) -> Self {
        Self {
            absolute_zero: model.absolute_zero.unwrap_or(DEFAULT_ABSOLUTE_ZERO),
            stefan_boltzmann: model.stefan_boltzmann.unwrap_or(DEFAULT_STEFAN_BOLTZMANN),
        }
    }

    fn checked(self) -> Result<(f64, f64), ThermalError> {
        let t0 = check_finite("absolute zero", self.absolute_zero)?;
        let sigma = check_parameter("Stefan-Boltzmann constant", self.stefan_boltzmann)?;
        Ok((t0, sigma))
    }
}

/// Context of one heat-transfer element evaluation.
pub struct ThermalContext<'a> {
    /// Element type (must be a continuum type supported by `ccx-fem`).
    pub etype: ElementType,
    /// Node coordinates in element order.
    pub coords: &'a [[f64; 3]],
    /// Isotropic thermal conductivity `k` (units: heat flow per unit
    /// length, area and temperature).
    pub conductivity: f64,
    /// Thickness of a plane element (ignored for solids and axisymmetric
    /// elements, whose thickness is the complete revolution).
    pub thickness: f64,
}

impl<'a> ThermalContext<'a> {
    /// Build a context from an explicit conductivity.
    pub fn new(
        etype: ElementType,
        coords: &'a [[f64; 3]],
        conductivity: f64,
        thickness: f64,
    ) -> Self {
        Self {
            etype,
            coords,
            conductivity,
            thickness,
        }
    }

    /// Build a context taking the conductivity from a [`Material`]
    /// (`*CONDUCTIVITY`, isotropic type).
    ///
    /// Returns [`ThermalError::MissingConductivity`] when the material has no
    /// conductivity definition and [`ThermalError::InvalidConductivity`]
    /// when the value is not a finite, non-negative number.
    pub fn from_material(
        etype: ElementType,
        coords: &'a [[f64; 3]],
        material: &Material,
        thickness: f64,
    ) -> Result<Self, ThermalError> {
        Ok(Self {
            etype,
            coords,
            conductivity: conductivity_from_material(material)?,
            thickness,
        })
    }
}

/// Errors produced by the heat-transfer element routines.
#[derive(Debug, thiserror::Error)]
pub enum ThermalError {
    #[error("material '{name}' has no *CONDUCTIVITY definition")]
    MissingConductivity { name: String },
    #[error("invalid thermal conductivity {value} (must be finite and >= 0)")]
    InvalidConductivity { value: f64 },
    #[error("element type {0:?} is not supported by ccx-thermal")]
    Unsupported(ElementType),
    #[error("element type {etype:?} expects {expected} nodes, got {got}")]
    NodeCount {
        etype: ElementType,
        expected: usize,
        got: usize,
    },
    #[error("bad Jacobian determinant {det} (must be finite and > 0)")]
    BadJacobian { det: f64 },
    #[error("axisymmetric node {node} has negative radius {r}")]
    NegativeRadius { node: usize, r: f64 },
    #[error("negative axisymmetric integration radius {r}")]
    NegativeIntegrationRadius { r: f64 },
    #[error("plane/edge thickness must be positive, got {thickness}")]
    InvalidThickness { thickness: f64 },
    #[error("face {face} is not defined for element type {etype:?}")]
    BadFace { face: FaceLabel, etype: ElementType },
    #[error("degenerate element geometry: {0}")]
    Degenerate(String),
    #[error("invalid {name}: {value}")]
    InvalidParameter { name: &'static str, value: f64 },
    #[error("local temperature vector has {got} entries, expected {expected}")]
    TemperatureLength { expected: usize, got: usize },
    #[error("elasticity/expansion data: {0}")]
    Material(#[from] ccx_fem::FemError),
    #[error("*GAP CONDUCTANCE, USER requires the user subroutine gapcon.f")]
    GapConductanceUser,
    #[error("*GAP CONDUCTANCE has no data lines")]
    EmptyGapConductance,
    #[error("*GAP CONDUCTANCE temperature curves have disjoint pressure ranges")]
    GapConductanceDisjoint,
    #[error(
        "gap integration point expects {expected_master} master and {expected_slave} slave shape values, got {got_master} and {got_slave}"
    )]
    GapShapeLength {
        expected_master: usize,
        expected_slave: usize,
        got_master: usize,
        got_slave: usize,
    },
}

/// Read the isotropic conductivity of a material.
///
/// This is the equivalent of CalculiX `materialdata_th`
/// (`../src/materialdata_th.f`) for the isotropic case: the value of
/// `*CONDUCTIVITY` (the first coefficient of `cocon(1,..)`), independent of
/// the temperature in the linear element routines of this crate.
pub fn conductivity_from_material(material: &Material) -> Result<f64, ThermalError> {
    match material.conductivity {
        Some(k) if k.is_finite() && k >= 0.0 => Ok(k),
        Some(k) => Err(ThermalError::InvalidConductivity { value: k }),
        None => Err(ThermalError::MissingConductivity {
            name: material.name.clone(),
        }),
    }
}

// ---------------------------------------------------------------------------
// Public element routines
// ---------------------------------------------------------------------------

/// Conductivity (stiffness) matrix `K_ab = integral(k grad(N_a).grad(N_b)) dV`.
///
/// The matrix is symmetric, positive semi-definite and has the constant
/// temperature field in its kernel (`K * 1 = 0`). For plane elements the
/// volume integral includes [`ThermalContext::thickness`].
pub fn conductivity_matrix(ctx: &ThermalContext<'_>) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let k = check_conductivity(ctx)?;
    let n = g.shape.nnode();
    let samples = volume_samples(ctx, &g, false)?;
    let mut m = vec![0.0; n * n];
    for s in &samples {
        for (a, da) in s.dndx.iter().enumerate() {
            for (b, db) in s.dndx.iter().enumerate() {
                m[a * n + b] += k * dot3(*da, *db) * s.weight;
            }
        }
    }
    Ok(m)
}

/// Capacity (mass) matrix `C_ab = integral(rho c N_a N_b) dV`.
///
/// `density` is `rho` (`*DENSITY`) and `specific_heat` is `c`
/// (`*SPECIFIC HEAT`). The total heat capacity `sum(C) = rho c V` is exact
/// for every supported element (full integration). CalculiX uses the
/// stiffness rule of the element for this matrix (`e_c3d_th.f` lines
/// 474-479); see the crate documentation.
pub fn capacity_matrix(
    ctx: &ThermalContext<'_>,
    density: f64,
    specific_heat: f64,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let rho = check_parameter("density", density)?;
    let cp = check_parameter("specific heat", specific_heat)?;
    let n = g.shape.nnode();
    let scale = rho * cp;
    let samples = volume_samples(ctx, &g, true)?;
    let mut m = vec![0.0; n * n];
    for s in &samples {
        for (a, na) in s.n.iter().enumerate() {
            for (b, nb) in s.n.iter().enumerate() {
                m[a * n + b] += scale * na * nb * s.weight;
            }
        }
    }
    Ok(m)
}

/// Consistent nodal loads of a surface heat flux `q`.
///
/// `f_a = q * integral(N_a) dA`, with **positive `q` heating the body**
/// (`*DFLUX` input-deck convention, see `e_c3d_rhs_th.f` lines 447-452).
/// `*CFLUX` data are nodal by construction in CalculiX; the equivalent
/// distributed flux is integrated here in the same way.
///
/// Solid elements take the CalculiX `S1..S6` face labels, plane elements the
/// edge labels `P1..P4` (`P1..P3` for triangles); the flux is then per unit
/// area and acts on the edge times the thickness.
pub fn flux_vector(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    q: f64,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let q = check_finite("flux", q)?;
    let fq = face_quadrature(ctx, &g, face)?;
    let n = g.shape.nnode();
    let mut f = vec![0.0; n];
    for s in &fq.samples {
        for (a, &node) in fq.nodes.iter().enumerate() {
            f[node] += q * s.n[a] * s.weight;
        }
    }
    Ok(f)
}

/// Consistent nodal loads of a body heat flux `q` per unit volume.
///
/// `f_a = integral(q N_a) dV`. This is the `*DFLUX, BF` load of
/// `../src/e_c3d_th.f` lines 513-548 (`sideload(id)(1:2) == 'BF'`,
/// `areaj = xsj*weight` is the volume carried by the integration point) and
/// the body-flux branch of `../src/dflux.f` (`jltyp = 1`). For axisymmetric
/// elements the volume element is `2*pi*r dr dz` and for plane elements the
/// thickness is included; `q` is positive when heat enters the body.
///
/// The integral uses the full volume rule of [`capacity_matrix`], so a
/// constant `q` gives `sum(f) = q V` exactly.
pub fn body_flux_vector(ctx: &ThermalContext<'_>, q: f64) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let q = check_finite("body flux", q)?;
    let n = g.shape.nnode();
    let samples = volume_samples(ctx, &g, true)?;
    let mut f = vec![0.0; n];
    for s in &samples {
        for (a, na) in s.n.iter().enumerate() {
            f[a] += q * na * s.weight;
        }
    }
    Ok(f)
}

/// Convection matrix `K_ab = integral(h N_a N_b) dA` of a `*FILM` face.
///
/// `h` is the film coefficient; see [`film_vector`].
pub fn film_matrix(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    h: f64,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let h = check_finite("film coefficient", h)?;
    let fq = face_quadrature(ctx, &g, face)?;
    let n = g.shape.nnode();
    let mut m = vec![0.0; n * n];
    for s in &fq.samples {
        for (a, &na) in fq.nodes.iter().enumerate() {
            for (b, &nb) in fq.nodes.iter().enumerate() {
                m[na * n + nb] += h * s.n[a] * s.n[b] * s.weight;
            }
        }
    }
    Ok(m)
}

/// Consistent nodal loads of a `*FILM` condition: `f_a = h t_ref integral(N_a) dA`.
///
/// `h` is the film coefficient and `t_ref` the sink (environment)
/// temperature. Together with [`film_matrix`] this gives the linearised
/// boundary term `K T = h integral(N_a N_b) T_b dA + f`, i.e.
/// `q_in = h (t_ref - T_surface)`.
pub fn film_vector(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    h: f64,
    t_ref: f64,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let h = check_finite("film coefficient", h)?;
    let t_ref = check_finite("film sink temperature", t_ref)?;
    let fq = face_quadrature(ctx, &g, face)?;
    let n = g.shape.nnode();
    let mut f = vec![0.0; n];
    for s in &fq.samples {
        for (a, &node) in fq.nodes.iter().enumerate() {
            f[node] += h * t_ref * s.n[a] * s.weight;
        }
    }
    Ok(f)
}

/// Temperature independent radiation shape integral
/// `S_ab = eps sigma integral(N_a N_b) dA` of a `*RADIATE` face.
///
/// The linearised matrix at a surface temperature `t_surface` is
/// `h_r S` with `h_r = 4 eps sigma (t_surface - t_abs_zero)^3`; use
/// [`radiation_matrix_at`] to obtain it directly. `t_abs_zero` is the
/// absolute zero of the temperature scale (CalculiX `physcon(1)`, typically
/// `-273.15`) and is validated here; the temperature factor itself belongs to
/// [`radiation_matrix_at`] because this function has no temperature
/// argument.
pub fn radiation_matrix(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    sigma: f64,
    t_abs_zero: f64,
) -> Result<Vec<f64>, ThermalError> {
    radiation_matrix_with_constants(
        ctx,
        face,
        emissivity,
        PhysicalConstants::new(t_abs_zero, sigma),
    )
}

/// [`radiation_matrix`] with the deck physical constants in one argument.
pub fn radiation_matrix_with_constants(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    constants: PhysicalConstants,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let eps = check_parameter("emissivity", emissivity)?;
    let (_, sigma) = constants.checked()?;
    let fq = face_quadrature(ctx, &g, face)?;
    let n = g.shape.nnode();
    let mut m = vec![0.0; n * n];
    for s in &fq.samples {
        for (a, &na) in fq.nodes.iter().enumerate() {
            for (b, &nb) in fq.nodes.iter().enumerate() {
                m[na * n + nb] += eps * sigma * s.n[a] * s.n[b] * s.weight;
            }
        }
    }
    Ok(m)
}

/// Linearised radiation matrix `4 eps sigma (t_surface - t_abs_zero)^3 S`
/// at the surface temperature `t_surface`.
///
/// Equals `film_matrix(ctx, face, h_r)` with
/// `h_r = 4 eps sigma (t_surface - t_abs_zero)^3`.
pub fn radiation_matrix_at(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    sigma: f64,
    t_abs_zero: f64,
    t_surface: f64,
) -> Result<Vec<f64>, ThermalError> {
    radiation_matrix_at_with_constants(
        ctx,
        face,
        emissivity,
        PhysicalConstants::new(t_abs_zero, sigma),
        t_surface,
    )
}

/// [`radiation_matrix_at`] with the deck physical constants in one argument.
pub fn radiation_matrix_at_with_constants(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    constants: PhysicalConstants,
    t_surface: f64,
) -> Result<Vec<f64>, ThermalError> {
    let (t0, _) = constants.checked()?;
    let t_surface = check_finite("surface temperature", t_surface)?;
    let s = radiation_matrix_with_constants(ctx, face, emissivity, constants)?;
    let factor = 4.0 * (t_surface - t0).powi(3);
    Ok(s.into_iter().map(|v| factor * v).collect())
}

/// Consistent nodal loads of the net radiative flux into the surface:
///
/// `f_a = eps sigma integral(N_a) dA * ((t_env - t_abs_zero)^4 -
/// (t_surface - t_abs_zero)^4)`.
///
/// This is minus the heat generation of `e_c3d_th.f` lines 757-761, written
/// as heat *entering* the body; combined with [`radiation_matrix_at`] it
/// gives the Newton update of the surface equation, see the crate
/// documentation.
pub fn radiation_vector(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    sigma: f64,
    t_abs_zero: f64,
    t_surface: f64,
    t_env: f64,
) -> Result<Vec<f64>, ThermalError> {
    radiation_vector_with_constants(
        ctx,
        face,
        emissivity,
        PhysicalConstants::new(t_abs_zero, sigma),
        t_surface,
        t_env,
    )
}

/// [`radiation_vector`] with the deck physical constants in one argument.
pub fn radiation_vector_with_constants(
    ctx: &ThermalContext<'_>,
    face: FaceLabel,
    emissivity: f64,
    constants: PhysicalConstants,
    t_surface: f64,
    t_env: f64,
) -> Result<Vec<f64>, ThermalError> {
    let g = geometry(ctx)?;
    let eps = check_parameter("emissivity", emissivity)?;
    let (t0, sigma) = constants.checked()?;
    let t_surface = check_finite("surface temperature", t_surface)?;
    let t_env = check_finite("environment temperature", t_env)?;
    let q = eps * sigma * ((t_env - t0).powi(4) - (t_surface - t0).powi(4));
    let fq = face_quadrature(ctx, &g, face)?;
    let n = g.shape.nnode();
    let mut f = vec![0.0; n];
    for s in &fq.samples {
        for (a, &node) in fq.nodes.iter().enumerate() {
            f[node] += q * s.n[a] * s.weight;
        }
    }
    Ok(f)
}

/// Temperature and heat flux at every integration point of the element.
///
/// `temperatures` holds the nodal temperatures in element order. The
/// temperature is interpolated with the element shape functions and the flux
/// follows Fourier's law, `q = -k grad(T)` (`calcstressheatfluxfem.f` lines
/// 249-255). The integration points are the full volume rule points of
/// [`conductivity_matrix`].
pub fn results(
    ctx: &ThermalContext<'_>,
    temperatures: &[f64],
) -> Result<Vec<ThermalPointResult>, ThermalError> {
    let g = geometry(ctx)?;
    let k = check_conductivity(ctx)?;
    let n = g.shape.nnode();
    if temperatures.len() != n {
        return Err(ThermalError::TemperatureLength {
            expected: n,
            got: temperatures.len(),
        });
    }
    let samples = volume_samples(ctx, &g, false)?;
    let mut out = Vec::with_capacity(samples.len());
    for s in &samples {
        let mut temperature = 0.0;
        let mut gradient = [0.0; 3];
        for (a, na) in s.n.iter().enumerate() {
            temperature += na * temperatures[a];
            for i in 0..3 {
                gradient[i] += s.dndx[a][i] * temperatures[a];
            }
        }
        out.push(ThermalPointResult {
            point: s.point,
            temperature,
            flux: [-k * gradient[0], -k * gradient[1], -k * gradient[2]],
        });
    }
    Ok(out)
}

/// Temperature and heat flux at one integration point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalPointResult {
    /// Global coordinates of the integration point.
    pub point: [f64; 3],
    /// Interpolated temperature.
    pub temperature: f64,
    /// Heat flux `q = -k grad(T)` (`[qx, qy, qz]`).
    pub flux: [f64; 3],
}

// ---------------------------------------------------------------------------
// Geometry description
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dim {
    D2,
    D3,
    Axisym,
    Membrane,
}

pub(crate) struct Geometry {
    pub(crate) shape: ShapeKind,
    pub(crate) dim: Dim,
}

/// Element family and dimensionality of a supported element type.
pub(crate) fn geometry(ctx: &ThermalContext<'_>) -> Result<Geometry, ThermalError> {
    shape_geometry(&ctx.etype, ctx.coords)
}

/// Element family and dimensionality from type and connectivity.
pub(crate) fn shape_geometry(
    etype: &ElementType,
    coords: &[[f64; 3]],
) -> Result<Geometry, ThermalError> {
    use ElementType::*;
    let (shape, dim) = match etype {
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
        CAX3 => (ShapeKind::Tri3, Dim::Axisym),
        CAX4 | CAX4R => (ShapeKind::Quad4, Dim::Axisym),
        CAX6 => (ShapeKind::Tri6, Dim::Axisym),
        CAX8 | CAX8R => (ShapeKind::Quad8, Dim::Axisym),
        // `M3D*`/`M2D*` membranes are 3-D surfaces with an in-plane
        // conductivity and a thickness (`gen3dmembrane.f` expands them to
        // zero-bending solid layers whose temperature is constant through
        // the thickness).
        M3D3 | M2D3 => (ShapeKind::Tri3, Dim::Membrane),
        M3D4 | M3D4R | M2D4 => (ShapeKind::Quad4, Dim::Membrane),
        M3D6 => (ShapeKind::Tri6, Dim::Membrane),
        M3D8 | M3D8R => (ShapeKind::Quad8, Dim::Membrane),
        other => return Err(ThermalError::Unsupported(other.clone())),
    };
    let nnode = shape.nnode();
    if coords.len() != nnode {
        return Err(ThermalError::NodeCount {
            etype: etype.clone(),
            expected: nnode,
            got: coords.len(),
        });
    }
    if dim == Dim::Axisym {
        for (i, x) in coords.iter().enumerate() {
            if !x[0].is_finite() || x[0] < 0.0 {
                return Err(ThermalError::NegativeRadius {
                    node: i + 1,
                    r: x[0],
                });
            }
        }
    }
    Ok(Geometry { shape, dim })
}

fn check_conductivity(ctx: &ThermalContext<'_>) -> Result<f64, ThermalError> {
    match ctx.conductivity {
        k if k.is_finite() && k >= 0.0 => Ok(k),
        k => Err(ThermalError::InvalidConductivity { value: k }),
    }
}

fn check_thickness(ctx: &ThermalContext<'_>) -> Result<f64, ThermalError> {
    check_thickness_value(ctx.thickness)
}

pub(crate) fn check_thickness_value(thickness: f64) -> Result<f64, ThermalError> {
    if thickness.is_finite() && thickness > 0.0 {
        Ok(thickness)
    } else {
        Err(ThermalError::InvalidThickness { thickness })
    }
}

/// Validate a non-negative, finite coefficient (`density`, `c`, `h`, `eps`,
/// `sigma`).
fn check_parameter(name: &'static str, value: f64) -> Result<f64, ThermalError> {
    if value.is_finite() && value >= 0.0 {
        Ok(value)
    } else {
        Err(ThermalError::InvalidParameter { name, value })
    }
}

/// Validate a finite coefficient (`q`, temperatures).
pub(crate) fn check_finite(name: &'static str, value: f64) -> Result<f64, ThermalError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ThermalError::InvalidParameter { name, value })
    }
}

/// Full volume quadrature of an element type (identical to the private
/// `ccx_fem::full_rule`).
fn full_rule(etype: &ElementType) -> Vec<QuadPoint> {
    use ElementType::*;
    match etype {
        C3D4 => quadrature::tet(1),
        C3D6 => quadrature::wedge(3, 2),
        C3D8 | C3D8R | C3D8I => quadrature::hex(2),
        C3D10 => quadrature::tet(4),
        C3D15 => quadrature::wedge(3, 3),
        C3D20 | C3D20R => quadrature::hex(3),
        CPS3 | CPE3 => quadrature::tri(3),
        CPS6 | CPE6 => quadrature::tri(7),
        CPS4 | CPS4R | CPE4 | CPE4R => quadrature::quad(2),
        CPS8 | CPS8R | CPE8 | CPE8R => quadrature::quad(3),
        CAX3 => quadrature::tri(3),
        CAX4 | CAX4R => quadrature::quad(2),
        CAX6 => quadrature::tri(7),
        CAX8 | CAX8R => quadrature::quad(3),
        M3D3 | M2D3 => quadrature::tri(3),
        M3D4 | M3D4R | M2D4 => quadrature::quad(2),
        M3D6 => quadrature::tri(7),
        M3D8 | M3D8R => quadrature::quad(3),
        _ => Vec::new(),
    }
}

/// Quadrature used for conduction, body loads and the reported flux.
///
/// For solids and plane elements this is the full rule, as documented in the
/// crate description. For axisymmetric elements it is the CalculiX stiffness
/// rule of `../src/e_c3d_th.f` through the 2-degree expansion
/// (`gauss3d1`, `gauss3d2`, `gauss3d8`, ...): `CAX4R` uses one point and
/// `CAX8R` uses 2x2, matching `ccx-elements2::axisym`. The capacity matrix
/// still uses [`full_rule`] so that the total heat capacity is exact.
fn stiffness_rule(etype: &ElementType) -> Vec<QuadPoint> {
    use ElementType::*;
    match etype {
        CAX3 => quadrature::tri(1),
        CAX4 => quadrature::quad(2),
        CAX4R => quadrature::quad(1),
        CAX6 => quadrature::tri(3),
        CAX8 => quadrature::quad(3),
        CAX8R => quadrature::quad(2),
        _ => full_rule(etype),
    }
}

// ---------------------------------------------------------------------------
// Volume integration
// ---------------------------------------------------------------------------

pub(crate) struct VolumeSample {
    pub(crate) point: [f64; 3],
    pub(crate) weight: f64,
    pub(crate) n: Vec<f64>,
    pub(crate) dndx: Vec<[f64; 3]>,
}

pub(crate) fn volume_samples(
    ctx: &ThermalContext<'_>,
    g: &Geometry,
    full: bool,
) -> Result<Vec<VolumeSample>, ThermalError> {
    volume_samples_for(&ctx.etype, ctx.coords, ctx.thickness, g, full)
}

/// Volume integration points of one element, independent of the
/// conductivity/material context (`coupled` reuses it).
pub(crate) fn volume_samples_for(
    etype: &ElementType,
    coords: &[[f64; 3]],
    thickness: f64,
    g: &Geometry,
    full: bool,
) -> Result<Vec<VolumeSample>, ThermalError> {
    let rule = if full {
        full_rule(etype)
    } else {
        stiffness_rule(etype)
    };
    let mut out = Vec::new();
    match g.dim {
        Dim::D3 => {
            for q in rule {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], q.point[2]);
                let (j, det) = jacobian3(coords, &sv.d)?;
                let Some(inv) = inv3(j) else {
                    return Err(ThermalError::BadJacobian { det });
                };
                let dndx = global_derivatives(&sv.d, &inv);
                let point = interpolate(coords, &sv.n);
                out.push(VolumeSample {
                    point,
                    weight: det * q.weight,
                    n: sv.n,
                    dndx,
                });
            }
        }
        Dim::D2 => {
            let t = check_thickness_value(thickness)?;
            for q in rule {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (j, det) = jacobian2(coords, &sv.d)?;
                let inv = inverse2(j, det);
                let dndx = global_derivatives2(&sv.d, inv);
                let point = interpolate(coords, &sv.n);
                out.push(VolumeSample {
                    point,
                    weight: det * q.weight * t,
                    n: sv.n,
                    dndx,
                });
            }
        }
        Dim::Axisym => {
            for q in rule {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (j, det) = jacobian2(coords, &sv.d)?;
                let inv = inverse2(j, det);
                let dndx = global_derivatives2(&sv.d, inv);
                let point = interpolate(coords, &sv.n);
                let r = axisym_radius(coords, &sv.n)?;
                out.push(VolumeSample {
                    point,
                    weight: std::f64::consts::TAU * r * det * q.weight,
                    n: sv.n,
                    dndx,
                });
            }
        }
        Dim::Membrane => {
            let t = check_thickness_value(thickness)?;
            for q in rule {
                let sv = shape::evaluate(g.shape, q.point[0], q.point[1], 0.0);
                let (dndx, area) = surface_gradients(coords, &sv.d)?;
                let point = interpolate(coords, &sv.n);
                out.push(VolumeSample {
                    point,
                    weight: area * q.weight * t,
                    n: sv.n,
                    dndx,
                });
            }
        }
    }
    if out.is_empty() {
        return Err(ThermalError::Unsupported(etype.clone()));
    }
    Ok(out)
}

/// In-plane gradient and area Jacobian of a membrane surface `(xi, eta) -> x`.
///
/// With `t_xi = sum dN_a/dxi x_a`, `t_eta = sum dN_a/deta x_a` and the 2x2
/// metric `G = J^T J` of `J = [t_xi, t_eta]`:
///
/// * `dA = sqrt(det G) dxi deta`;
/// * `grad(N_a) = t_xi a + t_eta b` with
///   `[a, b]^T = G^{-1} [dN_a/dxi, dN_a/deta]^T`, the least-squares in-plane
///   gradient (exact for the mapped surface element).
///
/// For a flat surface this reduces to the usual 2-D gradient rotated into
/// the surface plane.
fn surface_gradients(
    coords: &[[f64; 3]],
    dlocal: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, f64), ThermalError> {
    let mut t_xi = [0.0; 3];
    let mut t_eta = [0.0; 3];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            t_xi[i] += dlocal[a][0] * x[i];
            t_eta[i] += dlocal[a][1] * x[i];
        }
    }
    let g00 = dot3(t_xi, t_xi);
    let g01 = dot3(t_xi, t_eta);
    let g11 = dot3(t_eta, t_eta);
    let det = g00 * g11 - g01 * g01;
    if !det.is_finite() || det <= 0.0 {
        return Err(ThermalError::BadJacobian { det });
    }
    let grad = dlocal
        .iter()
        .map(|dl| {
            let a = (g11 * dl[0] - g01 * dl[1]) / det;
            let b = (-g01 * dl[0] + g00 * dl[1]) / det;
            [
                t_xi[0] * a + t_eta[0] * b,
                t_xi[1] * a + t_eta[1] * b,
                t_xi[2] * a + t_eta[2] * b,
            ]
        })
        .collect();
    Ok((grad, det.sqrt()))
}

// ---------------------------------------------------------------------------
// Surface integration
// ---------------------------------------------------------------------------

struct FaceSample {
    n: Vec<f64>,
    /// Area (length times thickness for plane elements) carried by the point.
    weight: f64,
}

struct FaceQuadrature {
    nodes: Vec<usize>,
    samples: Vec<FaceSample>,
}

fn face_quadrature(
    ctx: &ThermalContext<'_>,
    g: &Geometry,
    face: FaceLabel,
) -> Result<FaceQuadrature, ThermalError> {
    let bad = || ThermalError::BadFace {
        face,
        etype: ctx.etype.clone(),
    };
    let mut samples = Vec::new();
    match g.dim {
        Dim::D3 => {
            let FaceLabel::S(number) = face else {
                return Err(bad());
            };
            let Some((kind, nodes)) = solid_face(&ctx.etype, number) else {
                return Err(bad());
            };
            for q in kind.rule() {
                let sv = shape::evaluate(kind.shape(), q.point[0], q.point[1], 0.0);
                let mut tu = [0.0; 3];
                let mut tv = [0.0; 3];
                for (a, &node) in nodes.iter().enumerate() {
                    for i in 0..3 {
                        tu[i] += sv.d[a][0] * ctx.coords[node][i];
                        tv[i] += sv.d[a][1] * ctx.coords[node][i];
                    }
                }
                let area = norm3(cross3(tu, tv));
                if !area.is_finite() {
                    return Err(ThermalError::Degenerate(format!(
                        "non-finite face Jacobian on face {face}"
                    )));
                }
                samples.push(FaceSample {
                    n: sv.n,
                    weight: area * q.weight,
                });
            }
            Ok(FaceQuadrature { nodes, samples })
        }
        Dim::D2 | Dim::Membrane => {
            let FaceLabel::P(number) = face else {
                return Err(bad());
            };
            let Some(nodes) = plane_edge(&ctx.etype, number) else {
                return Err(bad());
            };
            let t = check_thickness(ctx)?;
            // 3-point Gauss is exact for the quadratic edge shape functions
            // (the edge Jacobian is linear in u, so the integrand is at most
            // quintic); this is the rule `ccx-fem::pressure_vector` uses.
            for q in quadrature::line(3) {
                let (n, d) = shape::line_shape(nodes.len(), q.point[0]);
                let mut tangent = [0.0; 3];
                for (a, &node) in nodes.iter().enumerate() {
                    for i in 0..3 {
                        tangent[i] += d[a] * ctx.coords[node][i];
                    }
                }
                let len = norm3(tangent);
                if !len.is_finite() {
                    return Err(ThermalError::Degenerate(format!(
                        "non-finite edge Jacobian on face {face}"
                    )));
                }
                samples.push(FaceSample {
                    n,
                    weight: len * q.weight * t,
                });
            }
            Ok(FaceQuadrature { nodes, samples })
        }
        Dim::Axisym => {
            let FaceLabel::P(number) = face else {
                return Err(bad());
            };
            let Some(nodes) = plane_edge(&ctx.etype, number) else {
                return Err(bad());
            };
            // The revolved surface element is `2*pi*r ds`, exactly the
            // `2*pi*r*L` resultant of `gen3dfrom2d.f`. On the axis r = 0
            // the weight vanishes, so no division by r is needed.
            for q in quadrature::line(3) {
                let (n, d) = shape::line_shape(nodes.len(), q.point[0]);
                let mut tangent = [0.0; 3];
                let mut r = 0.0;
                for (a, &node) in nodes.iter().enumerate() {
                    for i in 0..3 {
                        tangent[i] += d[a] * ctx.coords[node][i];
                    }
                    r += n[a] * ctx.coords[node][0];
                }
                let len = norm3(tangent);
                if !len.is_finite() {
                    return Err(ThermalError::Degenerate(format!(
                        "non-finite edge Jacobian on face {face}"
                    )));
                }
                let r = checked_radius(r)?;
                samples.push(FaceSample {
                    n,
                    weight: std::f64::consts::TAU * r * len * q.weight,
                });
            }
            Ok(FaceQuadrature { nodes, samples })
        }
    }
}

// ---------------------------------------------------------------------------
// Kinematics helpers (identical to the private `ccx-fem` helpers)
// ---------------------------------------------------------------------------

fn jacobian3(
    coords: &[[f64; 3]],
    dlocal: &[[f64; 3]],
) -> Result<([[f64; 3]; 3], f64), ThermalError> {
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
        return Err(ThermalError::BadJacobian { det });
    }
    Ok((j, det))
}

fn jacobian2(
    coords: &[[f64; 3]],
    dlocal: &[[f64; 3]],
) -> Result<([[f64; 2]; 2], f64), ThermalError> {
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
        return Err(ThermalError::BadJacobian { det });
    }
    Ok((j, det))
}

fn inverse2(j: [[f64; 2]; 2], det: f64) -> [[f64; 2]; 2] {
    [
        [j[1][1] / det, -j[0][1] / det],
        [-j[1][0] / det, j[0][0] / det],
    ]
}

fn global_derivatives(dlocal: &[[f64; 3]], inv: &[[f64; 3]; 3]) -> Vec<[f64; 3]> {
    dlocal
        .iter()
        .map(|dl| {
            [
                dl[0] * inv[0][0] + dl[1] * inv[1][0] + dl[2] * inv[2][0],
                dl[0] * inv[0][1] + dl[1] * inv[1][1] + dl[2] * inv[2][1],
                dl[0] * inv[0][2] + dl[1] * inv[1][2] + dl[2] * inv[2][2],
            ]
        })
        .collect()
}

fn global_derivatives2(dlocal: &[[f64; 3]], inv: [[f64; 2]; 2]) -> Vec<[f64; 3]> {
    dlocal
        .iter()
        .map(|dl| {
            [
                dl[0] * inv[0][0] + dl[1] * inv[1][0],
                dl[0] * inv[0][1] + dl[1] * inv[1][1],
                0.0,
            ]
        })
        .collect()
}

fn interpolate(coords: &[[f64; 3]], n: &[f64]) -> [f64; 3] {
    let mut p = [0.0; 3];
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            p[i] += n[a] * x[i];
        }
    }
    p
}

/// Radius `r = sum(N_a r_a)` at an integration point.
///
/// All nodal radii were checked to be non-negative. A tiny negative value can
/// only come from round-off of the isoparametric map at the axis; it is
/// clamped to zero (the revolved weight is zero there anyway) instead of
/// producing a spurious negative volume. Any larger negative value indicates
/// an inverted/distorted element.
fn axisym_radius(coords: &[[f64; 3]], n: &[f64]) -> Result<f64, ThermalError> {
    let mut r = 0.0;
    for (a, x) in coords.iter().enumerate() {
        r += n[a] * x[0];
    }
    checked_radius(r)
}

pub(crate) fn checked_radius(r: f64) -> Result<f64, ThermalError> {
    if !r.is_finite() {
        return Err(ThermalError::Degenerate(format!(
            "non-finite axisymmetric radius {r}"
        )));
    }
    let scale = r.abs().max(1.0);
    if r < 0.0 {
        if r > -1e-12 * scale {
            Ok(0.0)
        } else {
            Err(ThermalError::NegativeIntegrationRadius { r })
        }
    } else {
        Ok(r)
    }
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}
