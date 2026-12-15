//! `ccx-contact` — contact mechanics for the CalculiX Rust port.
//!
//! Scope
//! -----
//! This crate implements
//!
//! * **node-to-face penalty contact** (`../src/gencontelem_n2f.f`,
//!   `springforc_n2f.f`, `springstiff_n2f.f`), [`evaluate`];
//! * **face-to-face penalty contact** (`../src/gencontelem_f2f.f`,
//!   `springforc_f2f.f`, `springstiff_f2f.f`), [`evaluate_face_to_face`];
//! * **dual mortar contact** (`../src/contactmortar.c`, `mortar.h`,
//!   `gendualcoeffs.f`, `createbd.f`, `bdfill.c`), [`evaluate_mortar`];
//! * **tied contact** (`../src/tiedcontact.c`,
//!   `PRESSURE-OVERCLOSURE=TIED`), [`evaluate_tied`];
//! * **normal contact damping** (`../src/springdamp_f2f.f`,
//!   `*CONTACT DAMPING`), as a positive damping matrix plus a residual force
//!   from the state's normal velocity (`TANGENT FRACTION` is not
//!   implemented);
//! * **gap conductance** (`../src/springforc_f2f_th.f`,
//!   `*GAP CONDUCTANCE`), [`evaluate_gap_conductance`];
//! * **`*ADJUST`** (`../src/adjustcontactnodes.f`),
//!   [`adjust_initial_gap`] (reference projection) and
//!   [`adjust_initial_gap_deformed`] (deformed master);
//! * **large sliding** (`gencontelem_f2f.f`, `nortanslav.f`),
//!   [`LargeSlidingOptions`], [`update_pairing`] and
//!   [`evaluate_face_to_face_deformed`];
//! * **self contact** (`*CONTACT PAIR` on a single surface),
//!   [`self_contact_pairs`] with spatial bucketing;
//! * **thermal contact** (`springforc_f2f_th.f`, `frictionheating.f`),
//!   [`ThermalContactOptions`], [`evaluate_thermal`],
//!   [`friction_heating_flux`];
//! * **formulation dispatch**, [`evaluate_formulation`];
//! * **explicit contact helpers** (`calcstabletimeinccont.f`,
//!   `springforc_*.f`, `nonlingeo.c`), [`scale_contact_springs`],
//!   [`contact_spring_stable_increment`], [`select_explicit_increment`] and
//!   [`explicit_increment_times`];
//! * **contact output**, [`ContactOutput`]: per-point/per-node pressures,
//!   areas, slip and the total force/moment statistics of
//!   `printoutcontact.f` (the `.frd CONTACT` and `.dat *CONTACT PRINT`
//!   blocks consume it).
//!
//! [`ContactFormulation::Massless`] (`mortar == -1`, the explicit-dynamics
//! hard-contact method of `../src/massless.c`) has two entry points:
//!
//! * [`evaluate_massless`] — a **penalty fallback** that reproduces the hard
//!   normal law and the Coulomb projection of the tangential force but not
//!   the massless explicit time integration (used by the historical
//!   `evaluate_formulation` dispatch);
//! * the `massless` module — the **real proximal-point algorithm** of
//!   `massless.c`/`inclusion.f`: [`MasslessPartition`] (`b`/`i` dofs),
//!   [`massless_operator`] (`W_b` from the contact blocks),
//!   [`massless_matrix_g`] (`G = W_b^T K_bb^{-1} W_b / dt`, with a
//!   [`BoundarySolve`] callback), [`massless_multipliers`]
//!   (`lambda = prox_C(lambda - r (G lambda + c))`) and
//!   [`evaluate_massless_proximal`] (complete step with
//!   `U_b = K_bb^{-1}(F_b - K_bi U_i + W_b lambda)`). The solver supplies
//!   `K`, `M` and the dof indices; the crate does not duplicate the solver.
//!
//! Contact damping `TANGENT FRACTION` (`elcon(8)`) is implemented for the
//! face-to-face penalty formulation; see
//! [`FaceContactOptions::tangent_fraction`]. `ContactOptions::friction` is a
//! single constant Coulomb coefficient per contact pair (temperature
//! dependent friction tables are not parsed or applied).
//! `friction_coefficient.f` in `../src` is the *pipe-flow* friction factor,
//! unrelated to contact.
//!
//! Plane and axisymmetric surfaces
//! -------------------------------
//! A `*SURFACE` on `CAX*`/`CPE*`/`CPS*` elements is a meridional **edge**
//! (two nodes, three for the quadratic elements). CalculiX expands the 2-D
//! model to a 3-D wedge (`gen3dfrom2d.f`) before contact detection; this
//! crate accepts the edge directly and, for
//! [`FaceContactOptions::axisymmetric`], evaluates the surface integrals on
//! the 3-D wedge: every integration weight is multiplied by `2 pi r`
//! (`x` is the radius, `y` the axis, exactly as in `gen3dfrom2d.f`). The
//! in-plane outward normal of the counter-clockwise edge `a -> b` is
//! `(t_y, -t_x)`, so the gap/force conventions are unchanged. A three-node
//! face is resolved to an edge when its nodes are collinear and to a `Tri3`
//! otherwise.
//!
//! Zero-gap behaviour
//! ------------------
//! Both `gencontelem_n2f.f` and `gencontelem_f2f.f` generate the contact
//! spring for `clear <= 0`, i.e. `gap >= 0`: an exactly touching slave has
//! **zero force but the full normal stiffness** `K a_p` / `K A`. This crate
//! reproduces that (`pressure_law` uses the right-hand derivative at
//! `gap == 0`; the face-based loops skip only `gap < 0`). It is the reason
//! the solver no longer needs to seed an exactly touching configuration with
//! a `1e-7` artificial penetration.
//!
//! All face-based formulations start from the surface integrals of the
//! manual (`../doc/CalculiX.tex` lines 9680-9986 for the penalty method and
//! 9988-10012 for mortar); the detailed equations, the frozen-projection
//! assumption, the dual basis and every deviation from the original are
//! documented in the private `facecontact` module. In short:
//!
//! * face-to-face penalty integrates `p = K A gap` over the slave faces at
//!   their Gauss points, projects each point onto the master surface and
//!   distributes `R = p n - t` with the slave/master shape functions;
//! * mortar builds the dual slave basis `A = diag(W) M^{-1}`
//!   (`gendualcoeffs.f`), the dual gap `g_p = int Phi~_p gap dGamma`, the
//!   coupling matrices `D_pa`, `B_pb` (`createbd.f`) and condenses the
//!   multiplier with the perturbed-Lagrange penalty `lambda = K g/Z`
//!   (`regularization_gn_c.f`, `regmode = 1`);
//! * tied contact is an all-direction penalty MPC on the relative
//!   displacement of the two surfaces.
//!
//! [`ContactBlock`] keeps the slave-row view (`residual`, `tangent`) and adds
//! the assembly view `node_forces` / `row_tangent`, whose sums over all
//! blocks give the complete nodal contact forces and tangent matrix
//! (including the master rows).
//!
//! Conventions common to all formulations
//! --------------------------------------
//! `gap > 0` means **penetration**, the master normal points out of the
//! master body, and the contact force on the slave is `p n` with `p >= 0`
//! (pushing the slave out of the master). The master face node lists must
//! use the CalculiX winding (`ifaceq`/`ifacet`/`ifacew`, as returned by
//! [`surface_face_nodes`]): counter-clockwise seen from outside the master
//! body, so that `m = dX/dxi x dX/deta` points out of the master body.
//!
//! Geometry, gap sign convention
//! -----------------------------
//! For a slave node at the current position `p` and its orthogonal
//! projection `q` onto a master face (`attach_2d.f`),
//!
//! ```text
//! al    = p - q
//! m     = dX/dxi x dX/deta          (surface Jacobian vector)
//! n     = m / |m|                   (outward master normal)
//! clear = al . n                    (clearance, springforc_n2f.f line 247)
//! gap   = -clear                    (overclosure, > 0 in penetration)
//! ```
//!
//! `gap > 0` therefore means **penetration**, and the contact force on the
//! slave is `p * n` with `p >= 0` (pushing the slave out of the master).
//! This is the convention of the closest-point projection module and is
//! verified numerically in the crate tests.
//!
//! Normal law
//! ----------
//! CalculiX's linear pressure-overclosure relationship is
//! (`../doc/CalculiX.tex`, eq. `prescleareq`, and
//! `springforc_n2f.f` lines 320-329)
//!
//! ```text
//! p = K d [1/2 + atan(d/eps)/pi],   eps = sigma_inf pi / K
//! ```
//!
//! with `d` the overclosure and `sigma_inf` the tension at large
//! clearances. [`ContactOptions`] carries only a penalty stiffness and the
//! activation distance, so:
//!
//! * `smoothing == false` (default): the ideal bilinear penalty law
//!   `p = K d` for `d > 0`, `p = 0` otherwise. This is the law used by the
//!   tests (`F = K * gap`).
//! * `smoothing == true`: the arctan law, with `eps = 1e-3 * max_gap`
//!   (the `c0coef` default of `surfacebehaviors.f` scaled by the activation
//!   distance). This is a port-level choice: CalculiX derives `eps` from
//!   `sigma_inf`, which is not part of the contract. A small tension is
//!   produced for `-max_gap <= d <= 0`, as in the CalculiX law (its
//!   magnitude depends on the `eps` choice).
//! * `exponential = Some(beta)`: `PRESSURE-OVERCLOSURE=EXPONENTIAL`,
//!   `p = p0 a_p exp(beta d)` with `beta = ln(100)/c0`
//!   (`surfacebehaviors.f` lines 148-153 and `springforc_n2f.f` lines
//!   274-294). Here `normal_penalty` is the force at zero gap `p0 a_p` and the
//!   spring is generated for `d >= -c0` (`max_gap = c0`); see
//!   [`ContactOptions::exponential`]. `FaceContactOptions::exponential`
//!   carries the same law for the face-based formulations, where the point
//!   force is `p0 A exp(beta gap)`.
//!
//! The master-face node tables (`ifaceq`, `ifacet`, `ifacew1`, `ifacew2`)
//! are private in `ccx-fem`, so they and the plane-edge lists are
//! re-implemented in the private `face` module from
//! `gencontelem_n2f.f`; `ccx-fem`'s public
//! shape functions and quadrature are reused.
//!
//! `normal_penalty` is the **nodal spring stiffness** `K * a_p`, where
//! `a_p` is the representative slave area of `tiefaccont.f` (for a
//! node-based slave surface: the sum over the external faces containing the
//! node of `A_face / n_corner`; for a face-based slave surface: the sum of
//! `A_face / n_corner` over the adjacent slave faces). CalculiX stores
//! `K` (pressure per length) and multiplies by `springarea(1)` in
//! `springforc_n2f.f`; the contract passes the product directly.
//!
//! Friction
//! --------
//! With the total relative tangential displacement
//!
//! ```text
//! s   = u_slave - sum_j N_j u_master_j
//! s_t = s - (s . n) n
//! ```
//!
//! the additive decomposition `s_t = s_t^e + s_t^p` of
//! `../doc/CalculiX.tex` (tangent contact stiffness section),
//! `springforc_n2f.f` lines 429-528 and `springstiff_n2f.f` lines 559-737
//! is reproduced with a radial return:
//!
//! ```text
//! t_trial = k_t (s_t - s_t^p)
//! if |t_trial| < mu p (or |t_trial| = 0): stick, t = t_trial
//! else                                : slip,  t = mu p t_trial/|t_trial|
//!                                              s_t^p <- s_t - t/k_t
//! ```
//!
//! The contact force on the slave is
//! `R = p n - t` (`springforc_n2f.f` lines 384-387 and 491-513, with the
//! internal/external sign of eq. (forcn2f) of the manual; `R` as returned
//! here is the *external* contact force on the slave, i.e. minus the
//! CalculiX internal spring force `fnl`).
//!
//! Tangents
//! --------
//! [`ContactBlock::tangent`] contains the blocks `dR_slave/dU_node` for the
//! slave node and every node of the selected master face, in that order.
//! They are the linearisation of `R` including the dependence of the
//! projection `(xi, eta)` on the displacements, of the normal orientation
//! and of the pressure, i.e. the same terms as `springstiff_n2f.f`:
//!
//! ```text
//! dR/dU = n (dp/dU) + p (dn/dU) - dt/dU
//! dn/dU = (dm/dU - n (n . dm/dU)) / |m|
//! ```
//!
//! with `dm/dU` including the implicit projection derivative obtained from
//! the orthogonality conditions `(p - q) . dX/dxi = (p - q) . dX/deta = 0`
//! (the `a11/a12/a22`, `b1/b2`, `c11/c12/c22` system of
//! `springstiff_n2f.f` lines 323-349). The friction block is
//! `k_t (I - n n^T ...)` in stick (symmetric apart from the projection
//! terms, which vanish for a flat master face) and the radial-return
//! tangent `mu p/|t_trial| (I - dir dir^T) + mu dir (dp/dU)` in slip
//! (`springstiff_n2f.f` lines 713-735), which is non-symmetric because of
//! the `dp/dU` coupling.
//!
//! The tangential history is measured from the **undeformed configuration**
//! (`s_t` is the total relative displacement, `s_t^p` the accumulated
//! sliding). CalculiX measures the elastic part from the start of the
//! increment (`xstateini`); both agree for small sliding and a tangential
//! history that started at zero. The face-to-face formulation stores the
//! history **per slave integration point** ([`ContactState::points`]), as
//! `xstate` is indexed by `igauss` in `springforc_f2f.f`; the per-node
//! [`SlaveContactState::slip`] is only a diagnostic view (dominant point).
//! [`evaluate_face_to_face_deformed`] re-pairs the surfaces on the deformed
//! configuration but keeps each point's history keyed by slave face/Gauss
//! point, so a change of the selected master face during large sliding does
//! not zero the sliding state.
//!
//! The master-node rows are `dR_master_j/dU = -N_j dR_slave/dU` (action and
//! reaction, `springforc_n2f.f` lines 544-548) plus the term
//! `-R_slave (dN_j/dU)` that `springstiff_n2f.f` lines 747-758 assembles
//! (implemented in [`ContactBlock::row_tangent`]). [`newton_solve_contact`]
//! nevertheless requires the master nodes to be fixed, because it only
//! assembles the slave rows.
//!
//! Large sliding, self contact and thermal contact
//! ------------------------------------------------
//! [`evaluate_face_to_face_deformed`] recomputes the slave integration
//! points, the integration areas, the master projection and the master
//! normal on `coords + u` at every call, like the re-pairing of
//! `gencontelem_f2f.f` (`SMALL SLIDING` not active, `../doc/CalculiX.tex`
//! lines 20740-20750). The gap is measured on the same deformed
//! configuration, so a rigid motion does not drift the gap. Its tangent is
//! still the frozen-projection tangent (the derivative of the projection is
//! not included), which keeps it consistent with the residual; it is not the
//! full large-sliding tangent.
//!
//! [`update_pairing`] stores the re-pairing of an increment in the surfaces
//! themselves (retaining only paired slave/master faces, since
//! [`FaceContactPair`] has no pairing field and its layout is kept for
//! backward compatibility). Because `slave.nodes` may change, rebuild the
//! [`ContactState`] with [`ContactState::new_for_face_pairs`] after calling
//! it. [`self_contact_pairs`] detects the self contact of one surface with a
//! deterministic spatial hash.
//!
//! Thermal contact uses [`evaluate_thermal`] (gap conductance) and
//! [`friction_heating_flux`] (`*GAP HEAT GENERATION`). Both work on the
//! deformed configuration. CalculiX's full large-sliding, mortar and tied
//! formulations keep their reference-configuration behaviour
//! ([`evaluate_face_to_face`], [`evaluate_mortar`], [`evaluate_tied`]); large
//! sliding is implemented for the face-to-face penalty formulation only (no
//! mortar re-pairing).
//!
//! Reference decks
//! ---------------
//! `../test/contact3.dat.ref` (node-to-surface, linear pressure-overclosure,
//! `K = 1e7`, `sigma_inf = 3`) is reproduced from its converged
//! displacements in the integration tests (`tests/contact.rs`,
//! `contact3_reference_force_at_the_converged_state`).
//! `../test/contact4_mortar.dat.ref` (two C3D20 cubes, Quad8 master/slave
//! faces, `TYPE=MORTAR`, `K = 1e7`) is reproduced from its converged
//! displacements in `tests/face_contact.rs`
//! (`contact4_mortar_reference_quadratic_patch_force`): the mortar traction
//! agrees with the face-to-face penalty integration of the same gap field and
//! is positive at every slave node. `../test/contact5.dat.ref` fixes the
//! `*CONTACT PRINT` statistics layout (area, normal/shear force, centre of
//! gravity, moments) which `contact5_reference_statistics_of_a_flat_penalty_patch`
//! reproduces exactly on a flat patch. The `cubesmortar*.dat.ref` and
//! `testmortar.dat.ref` are empty (0 lines) in this checkout; the quadratic
//! patch tests (`quadratic_mortar_patch_has_positive_dual_weights`,
//! `quadratic_mortar_tri6_patch_has_positive_dual_weights`) assert the exact
//! transformed dual weights `W_corner`/`W_edge`. The `../test/gap*.inp`
//! decks use `GAPUNI` elements with `*GAP`, i.e. the axial gap element of
//! `gaps.f`/`gapcon.f` (part of `ccx-elements2`), not contact of this crate.
//! `contact15`/`contact16`/`contact17`/`contact19` use `TYPE=MASSLESS`;
//! [`evaluate_massless`] provides the penalty fallback of the hard-contact
//! law for them (the explicit staggered time integration of `massless.c` is
//! outside this crate). `ring1`, `ring2` and the plates of `bolt` use
//! `CAX8`/`CAX8R` surfaces; their edges are accepted natively and, with
//! [`FaceContactOptions::axisymmetric`], integrated over the `2 pi r` wedge.
//! `contact10` (surface-to-surface, multi-step, `*CONTACT FILE`) exercises
//! the per-increment friction history. `ringfcontact*.dat.ref` contains
//! eigenvalue output of a frequency step which requires the surrounding FE
//! model.

#![forbid(unsafe_code)]

mod explicit;
mod face;
mod facecontact;
mod large_sliding;
mod massless;
mod newton;
mod projection;
mod thermal;

pub use explicit::{
    CONTACT_SAFETY_FACTOR, ContactScalingOptions, ContactSpringKind, ContactSpringScalingResult,
    ExplicitContactError, FACE_TO_FACE_SPRING_FACTOR, NODE_TO_FACE_SPRING_FACTOR,
    contact_block_spring_stable_increment, contact_spring_stable_increment, explicit_critom,
    explicit_increment_times, scale_contact_springs, select_explicit_increment,
};
pub use face::surface_face_nodes;
pub use facecontact::{
    GapConductanceBlock, MortarCoupling, adjust_initial_gap, adjust_initial_gap_and_normals,
    adjust_initial_gap_deformed, evaluate_face_contact, evaluate_face_to_face,
    evaluate_face_to_face_deformed, evaluate_face_to_face_with_velocities, evaluate_formulation,
    evaluate_formulation_deformed, evaluate_formulation_with_velocities, evaluate_gap_conductance,
    evaluate_large_sliding, evaluate_massless, evaluate_mortar, evaluate_mortar_with_exclusions,
    evaluate_tied, mortar_coupling,
};
pub use large_sliding::{LargeSlidingOptions, self_contact_pairs, update_pairing};
pub use massless::{
    BoundarySolve, DenseBoundarySolve, MasslessError, MasslessOperator, MasslessOptions,
    MasslessPartition, MasslessResult, evaluate_massless_proximal, massless_matrix_g,
    massless_multipliers, massless_operator, tangent_basis as massless_tangent_basis,
};
pub use newton::{NewtonContactOptions, newton_solve_contact};
pub use thermal::{
    FrictionHeatingOptions, ThermalContactOptions, evaluate_thermal, friction_heating_flux,
    friction_heating_flux_with, interpolate_gap_conductance, try_interpolate_gap_conductance,
};

use ccx_model::FaceLabel;
use projection::{Degenerate, Projection};

const PI: f64 = std::f64::consts::PI;

/// Options shared by all contact pairs of a step.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactOptions {
    /// Normal penalty stiffness `K * a_p` (force per length): CalculiX's
    /// pressure-overclosure stiffness `K` times the representative slave
    /// area `a_p` (`springarea(1)` of `springforc_n2f.f`). The normal force
    /// of a slave node is therefore `normal_penalty * gap`.
    pub normal_penalty: f64,
    /// Tangential (stick) stiffness `K_t * a_p` (force per length).
    pub tangential_penalty: f64,
    /// Default Coulomb coefficient for pairs without their own value.
    pub friction: Option<f64>,
    /// Activation distance: no contact spring is generated when
    /// `gap < -max_gap` (i.e. `clear > max_gap`), reproducing `c0` of
    /// `gencontelem_n2f.f` lines 755-774.
    pub max_gap: f64,
    /// Use the smoothed (arctan) pressure-overclosure law instead of the
    /// ideal bilinear penalty law (see the crate docs).
    pub smoothing: bool,
    /// Exponential pressure-overclosure law (`PRESSURE-OVERCLOSURE=
    /// EXPONENTIAL`, `springforc_n2f.f` lines 274-294): `beta` such that the
    /// normal force is
    ///
    /// ```text
    /// p = normal_penalty * exp(beta * gap)
    /// ```
    ///
    /// with `normal_penalty = p0 * a_p` (the force at zero gap) and
    /// `beta = ln(100) / c0` (`surfacebehaviors.f` lines 148-153). When set
    /// it takes precedence over `smoothing`; the spring is generated for
    /// `gap >= -max_gap` (`c0`), exactly like `gencontelem_n2f.f`.
    pub exponential: Option<f64>,
}

/// Test-oriented defaults (`K = K_t = 1`, no friction, `max_gap = 1e-3`,
/// ideal bilinear law). A real analysis must set physical penalties.
impl Default for ContactOptions {
    fn default() -> Self {
        Self {
            normal_penalty: 1.0,
            tangential_penalty: 1.0,
            friction: None,
            max_gap: 1e-3,
            smoothing: false,
            exponential: None,
        }
    }
}

/// One master surface: its node set and its element faces.
///
/// `faces` holds `(node indices, face label)`. The node indices are 0-based
/// and must be ordered with the CalculiX winding (see
/// [`surface_face_nodes`]); the face label is informational and is kept for
/// output/diagnostics. The number of nodes of a face fixes its family:
/// 3 = `Tri3`, 4 = `Quad4`, 6 = `Tri6`, 8 = `Quad8`.
#[derive(Debug, Clone, PartialEq)]
pub struct MasterSurface {
    /// All nodes belonging to the surface (0-based).
    pub nodes: Vec<usize>,
    /// `(face nodes, face label)` for every face of the surface.
    pub faces: Vec<(Vec<usize>, FaceLabel)>,
}

/// One node-to-surface contact pair (`*CONTACT PAIR`).
#[derive(Debug, Clone, PartialEq)]
pub struct ContactPairDefinition {
    /// Slave nodes (0-based).
    pub slave_nodes: Vec<usize>,
    /// Master surface.
    pub master: MasterSurface,
    /// Pair-specific Coulomb coefficient; overrides
    /// [`ContactOptions::friction`] when present.
    pub friction: Option<f64>,
}

/// One face-based contact pair: `TYPE=SURFACE TO SURFACE` (face-to-face
/// penalty), `TYPE=MORTAR` or a tied surface pair.
///
/// Both sides are full surfaces (node set + element faces) and must use the
/// CalculiX face winding (counter-clockwise seen from outside the body, see
/// [`surface_face_nodes`]). `slave.nodes` fixes the ordering of the contact
/// state: [`ContactState::new_for_face_pairs`] allocates one entry per slave
/// node, in that order.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceContactPair {
    /// Slave surface.
    pub slave: MasterSurface,
    /// Master surface.
    pub master: MasterSurface,
    /// Pair-specific Coulomb coefficient; overrides
    /// [`FaceContactOptions::friction`] when present.
    pub friction: Option<f64>,
}

/// Options of the face-based formulations (face-to-face penalty, mortar,
/// tied, gap conductance).
///
/// The penalties are **stiffnesses per unit area** (pressure per length), as
/// `elcon(2,1,imat)` of `springforc_f2f.f` line 191 and
/// `springstiff_f2f.f` line 180: they are multiplied by the integration area
/// (or by the dual slave area in [`evaluate_mortar`]) to obtain forces.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceContactOptions {
    /// Normal penalty stiffness `K` (pressure per length).
    pub normal_penalty: f64,
    /// Tangential (stick) stiffness `K_t` (pressure per length).
    pub tangential_penalty: f64,
    /// Default Coulomb coefficient for pairs without their own value.
    pub friction: Option<f64>,
    /// Contact damping coefficient `c` (force * time / length^3, i.e. the
    /// coefficient of `springdamp_f2f.f` line 171 divided by the area).
    pub damping: Option<f64>,
    /// `*CONTACT DAMPING, TANGENT FRACTION=f` (`elcon(8)`): fraction of the
    /// normal damping coefficient also applied in the tangential direction,
    /// `c_t = f * c` (`springdamp_f2f.f` lines 186-260:
    /// `stickslope = elcon(8)*elcon(5)`, `xk = stickslope*area`). `None`
    /// disables tangential damping.
    pub tangent_fraction: Option<f64>,
    /// Gap conductance `h` (energy / (time * area * temperature)).
    pub thermal_conductance: Option<f64>,
    /// `PRESSURE-OVERCLOSURE=EXPONENTIAL`: `beta = ln(100)/c0`
    /// (`surfacebehaviors.f` lines 148-153). The point force is
    /// `normal_penalty * A * exp(beta * gap)` and the spring exists for
    /// `gap >= -c0`; `None` selects the bilinear law of `normal_penalty`.
    pub exponential: Option<f64>,
    /// `*ADJUST` tolerance (length). Slave nodes whose initial clearance is
    /// `<= adjust` are shifted onto the master surface, see
    /// [`adjust_initial_gap`]. `None` disables the adjustment,
    /// `Some(f64::INFINITY)` reproduces the node-set form of `*ADJUST`
    /// (every slave node is moved onto the master surface).
    ///
    /// Extension with respect to the wave-4 contract, needed by the
    /// `*ADJUST` routine (`adjustcontactnodes.f` lines 242-256) which reads
    /// its tolerance from `tietol(1,itie)`.
    pub adjust: Option<f64>,
    /// Axisymmetric (CAX) model: a two-/three-node slave or master face is
    /// the meridional edge of a surface of revolution about the `y` axis
    /// (`gen3dfrom2d.f`: `x` is the radius, `y` the axial coordinate). The
    /// contact integrals are evaluated on the 3-D wedge, i.e. every
    /// integration weight is multiplied by `2 pi r`. Ignored for the ordinary
    /// 3-/4-/6-/8-node solid faces.
    pub axisymmetric: bool,
}

impl Default for FaceContactOptions {
    /// Test-oriented defaults: unit penalties, no friction, no damping, no
    /// conductance, no adjustment. A real analysis must set physical values.
    fn default() -> Self {
        Self {
            normal_penalty: 1.0,
            tangential_penalty: 1.0,
            friction: None,
            damping: None,
            tangent_fraction: None,
            thermal_conductance: None,
            adjust: None,
            axisymmetric: false,
            exponential: None,
        }
    }
}

/// CalculiX contact formulations.
///
/// * [`ContactFormulation::NodeToSurface`] — [`evaluate`];
/// * [`ContactFormulation::SurfaceToSurface`] — [`evaluate_face_to_face`];
/// * [`ContactFormulation::Mortar`] — [`evaluate_mortar`];
/// * [`ContactFormulation::Tied`] — [`evaluate_tied`];
/// * [`ContactFormulation::Massless`] — [`evaluate_massless`], the penalty
///   fallback of the explicit-dynamics massless method.
///
/// [`ContactFormulation::validate`] is kept for the node-to-surface entry
/// point: it reports whether [`evaluate`] handles the formulation. Use
/// [`ContactFormulation::validate_implemented`] for "does this crate have an
/// entry point for it at all".
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactFormulation {
    /// `*CONTACT PAIR, TYPE=NODE TO SURFACE` (`gencontelem_n2f.f`).
    NodeToSurface,
    /// `*CONTACT PAIR, TYPE=SURFACE TO SURFACE` (`gencontelem_f2f.f`).
    SurfaceToSurface,
    /// `*CONTACT PAIR, TYPE=MORTAR` (`contactmortar.c`, `mortar.h`).
    Mortar,
    /// `*CONTACT PAIR, TYPE=MASSLESS` (`mortar == -1`).
    Massless,
    /// Tied contact (`tiedcontact.c`).
    Tied,
}

impl ContactFormulation {
    /// Validate that [`evaluate`] (node-to-surface penalty contact) handles
    /// this formulation.
    pub fn validate(self) -> Result<(), ContactError> {
        match self {
            ContactFormulation::NodeToSurface => Ok(()),
            ContactFormulation::SurfaceToSurface => {
                Err(ContactError::Unsupported("face-to-face penalty contact"))
            }
            ContactFormulation::Mortar => Err(ContactError::Unsupported("mortar contact")),
            ContactFormulation::Massless => Err(ContactError::Unsupported("massless contact")),
            ContactFormulation::Tied => Err(ContactError::Unsupported("tied contact")),
        }
    }

    /// `true` when this crate has a dedicated entry point for the
    /// formulation.
    ///
    /// `Massless` is covered by [`evaluate_massless`], a statically
    /// equivalent penalty fallback of the hard-contact law (see that
    /// function's documentation).
    pub fn is_implemented(self) -> bool {
        true
    }

    /// Validate that this crate implements the formulation.
    ///
    /// Unlike [`ContactFormulation::validate`] this accepts the face-based
    /// formulations, which are evaluated by [`evaluate_formulation`] and not
    /// by [`evaluate`].
    pub fn validate_implemented(self) -> Result<(), ContactError> {
        Ok(())
    }
}

/// Errors produced by the contact routines.
#[derive(Debug, thiserror::Error)]
pub enum ContactError {
    #[error("contact pair {pair} has an empty master surface")]
    EmptySurface { pair: usize },
    #[error(
        "contact face {face} of pair {pair} has {nodes} nodes; supported are 3 (Tri3), 4 (Quad4), 6 (Tri6) and 8 (Quad8), i.e. 2D face elements; a 2-node plane/axisymmetric edge needs the 3D expansion of `gen3d*.f`"
    )]
    UnsupportedFace {
        pair: usize,
        face: usize,
        nodes: usize,
    },
    #[error(
        "master face {face} of contact pair {pair} references node {node}, but only {n_nodes} coordinates were given"
    )]
    NodeOutOfRange {
        pair: usize,
        face: usize,
        node: usize,
        n_nodes: usize,
    },
    #[error(
        "slave node {node} of contact pair {pair} is out of range (only {n_nodes} coordinates were given)"
    )]
    SlaveOutOfRange {
        pair: usize,
        node: usize,
        n_nodes: usize,
    },
    #[error("normal penalty must be finite and > 0, got {0}")]
    InvalidPenalty(f64),
    #[error("tangential penalty must be finite and > 0, got {0}")]
    InvalidTangentialPenalty(f64),
    #[error("max_gap must be finite and >= 0, got {0}")]
    InvalidMaxGap(f64),
    #[error("the exponential contact coefficient beta must be finite and > 0, got {0}")]
    InvalidExponential(f64),
    #[error("friction coefficient must be finite and >= 0, got {0}")]
    InvalidFriction(f64),
    #[error("contact damping coefficient must be finite and >= 0, got {0}")]
    InvalidDamping(f64),
    #[error("gap conductance must be finite and >= 0, got {0}")]
    InvalidConductance(f64),
    #[error("the *ADJUST tolerance must be finite and >= 0 (or infinite), got {0}")]
    InvalidAdjust(f64),
    #[error("max_slip_increment must be finite and >= 0 (or infinite), got {0}")]
    InvalidMaxSlipIncrement(f64),
    #[error("bucket_size must be finite and >= 0, got {0}")]
    InvalidBucketSize(f64),
    #[error("the heat conversion factor must be finite and in [0, 1], got {0}")]
    InvalidHeatConversion(f64),
    #[error("the surface weighting factor must be finite and in [0, 1], got {0}")]
    InvalidSurfaceFraction(f64),
    #[error("temperature of node {node} is out of range (only {n_nodes} temperatures were given)")]
    TemperatureOutOfRange { node: usize, n_nodes: usize },
    #[error("non-finite temperature at index {index}")]
    NonFiniteTemperature { index: usize },
    #[error("contact pair {pair} has an empty slave surface")]
    EmptySlaveSurface { pair: usize },
    #[error(
        "the dual basis of master face {face} of contact pair {pair} is singular (degenerate slave face geometry)"
    )]
    SingularDualBasis { pair: usize, face: usize },
    #[error("non-finite {what} at index {index}")]
    NonFinite { what: &'static str, index: usize },
    #[error("contact pair {pair}: {what} has length {got}, expected {expected}")]
    SizeMismatch {
        pair: usize,
        what: &'static str,
        expected: usize,
        got: usize,
    },
    #[error(
        "contact state was built for a different number of pairs/slave nodes (pair {pair}: expected {expected}, got {got})"
    )]
    StateMismatch {
        pair: usize,
        expected: usize,
        got: usize,
    },
    #[error("degenerate master face {face} of contact pair {pair}: |m| = {jacobian}")]
    DegenerateFace {
        pair: usize,
        face: usize,
        jacobian: f64,
    },
    #[error("face label {face} is not valid for element type {etype:?}")]
    InvalidFace {
        face: FaceLabel,
        etype: ccx_model::ElementType,
    },
    #[error(
        "contact formulation '{0}' is not implemented by ccx-contact (node-to-surface, face-to-face penalty, mortar and tied are)"
    )]
    Unsupported(&'static str),
    #[error("newton_solve_contact: {0}")]
    InvalidSystem(&'static str),
    #[error("newton_solve_contact: singular reduced tangent at iteration {iteration}")]
    SingularSystem { iteration: usize },
    #[error(
        "newton_solve_contact did not converge after {iterations} iterations (residual {residual:e})"
    )]
    NotConverged { iterations: usize, residual: f64 },
}

/// Accumulated state of one slave node.
#[derive(Debug, Clone, PartialEq)]
pub struct SlaveContactState {
    /// A contact spring was generated in the last evaluation.
    pub active: bool,
    /// Last normal force `p = normal_penalty * gap`: the CalculiX pressure
    /// multiplied by the representative slave area `a_p` (the contract calls
    /// it `pressure`; with the nodal stiffness `K * a_p` it has force
    /// units).
    pub pressure: f64,
    /// Last clearance (negative in penetration).
    pub gap: f64,
    /// Last contact force on the slave node (`p n - t`).
    pub traction: [f64; 3],
    /// Last outward master normal.
    pub normal: [f64; 3],
    /// Total relative tangential displacement `s_t` (diagnostic).
    pub tangential: [f64; 3],
    /// Accumulated plastic (sliding) tangential displacement `s_t^p`.
    ///
    /// As in CalculiX, the state is kept when contact is lost (`xstate` is
    /// indexed by the slave node and not regenerated with the contact
    /// element), so a re-activated slave node resumes its previous sliding
    /// history.
    pub slip: [f64; 3],
    /// Normal velocity `v_n = d(clear)/dt` of the slave node (length/time),
    /// used by the contact damping of the face-based formulations
    /// (`springdamp_f2f.f`). Zero by default.
    ///
    /// The velocity is part of the state because the evaluation entry points
    /// of this crate have no velocity argument; the static-equivalent
    /// damping tangent is described in the crate docs.
    pub normal_velocity: f64,
    /// Relative tangential velocity of the contact point `v_t` (length/time),
    /// used by the frictional heating of `*GAP HEAT GENERATION`
    /// (`frictionheating.f` lines 279-281). Zero by default.
    pub tangential_velocity: [f64; 3],
}

impl Default for SlaveContactState {
    fn default() -> Self {
        Self {
            active: false,
            pressure: 0.0,
            gap: 0.0,
            traction: [0.0; 3],
            normal: [0.0; 3],
            tangential: [0.0; 3],
            slip: [0.0; 3],
            normal_velocity: 0.0,
            tangential_velocity: [0.0; 3],
        }
    }
}

/// Sliding history of one slave **integration point**.
///
/// CalculiX keeps the friction state per contact spring, i.e. per slave
/// integration point (`xstate(:,1,ne0+igauss)` in `springforc_f2f.f`), not per
/// slave node. A quadratic slave face has several Gauss points whose stress
/// share the same nodes, so a per-node history would make the result depend
/// on the evaluation order of the points. [`ContactState::points`] stores the
/// per-point state; [`SlaveContactState::slip`] remains the per-node view
/// (the history of the dominant point of the node) for diagnostics and for
/// the node-to-surface/mortar formulations.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PointContactState {
    /// Accumulated plastic (sliding) tangential displacement `s_t^p`.
    pub slip: [f64; 3],
    /// Last total relative tangential displacement `s_t` of the point.
    pub tangential: [f64; 3],
    /// Last normal contact force `p = K A gap` of the point (external force
    /// on the slave, positive in compression). Used by the per-point
    /// frictional heating and the pressure-dependent gap conductance.
    pub pressure: f64,
    /// Last integration area `A` of the point.
    pub area: f64,
}

/// Mutable contact state, one entry per pair and slave node.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ContactState {
    /// `pairs[pair][slave_index]`.
    pub pairs: Vec<Vec<SlaveContactState>>,
    /// Per-integration-point friction history of the face-based penalty
    /// formulation: `points[pair][slave_face][gauss_point]`.
    ///
    /// Empty for the node-to-surface and mortar formulations (they keep the
    /// history per slave node in [`ContactState::pairs`]). The vectors are
    /// resized lazily by [`evaluate_face_to_face`](crate::evaluate_face_to_face)
    /// so a state remains usable after
    /// [`update_pairing`](crate::update_pairing) changed the faces.
    pub points: Vec<Vec<Vec<PointContactState>>>,
    /// Freeze the face-based active set at the start of the current
    /// increment (`gencontelem_f2f.f` generates the contact elements once per
    /// increment and keeps them during the Newton iterations). Enabled by
    /// [`ContactState::begin_increment`].
    pub freeze_active: bool,
    /// The next evaluation of each pair snapshots the active set.
    pub freeze_pending: bool,
    /// Per-point active set snapshot (`[pair][face][gauss]`).
    pub(crate) locked_points: Vec<Vec<Vec<bool>>>,
    /// Per-node active set snapshot of the mortar formulation
    /// (`[pair][slave_node]`).
    pub(crate) locked_nodes: Vec<Vec<bool>>,
    /// Slave-face node sets that [`ContactState::points`] and
    /// [`ContactState::locked_points`] are currently keyed by
    /// (`[pair][face]`). Large sliding
    /// ([`update_pairing`](crate::update_pairing)) reorders the faces; the
    /// keys let the friction history follow its face instead of its slot.
    pub(crate) face_keys: Vec<Vec<Vec<usize>>>,
    /// Last geometric mortar active set (`[pair][slave_node]`), used as the
    /// initial set of the next increment.
    pub(crate) last_nodes: Vec<Vec<bool>>,
}

impl ContactState {
    /// Start a new increment: freeze the face-based active set on the next
    /// evaluation.
    ///
    /// CalculiX calls `gencontelem_f2f` once per increment (not per Newton
    /// iteration): a point that touches at the start keeps its spring during
    /// the iterations even if it separates slightly, and a separated point
    /// does not acquire one mid-increment. Calling this method reproduces
    /// that behaviour for [`evaluate_face_to_face`],
    /// [`evaluate_face_to_face_deformed`] and [`evaluate_mortar`]. Without
    /// it the active set is recomputed on every evaluation (the historical
    /// crate behaviour, needed by callers without increment information).
    /// Node-to-surface contact is always recomputed, as `gencontelem_n2f.f`
    /// is called per iteration. [`evaluate_mortar`] recomputes its active set
    /// from the dual gap on every call: a transiently negative dual gap at a
    /// mid-side node must not remove that node for the whole increment (the
    /// mortar counterpart of the variational inequality).
    pub fn begin_increment(&mut self) {
        self.freeze_active = true;
        self.freeze_pending = true;
    }

    /// Return to the per-evaluation active set (the default).
    pub fn end_increment(&mut self) {
        self.freeze_active = false;
        self.freeze_pending = false;
    }

    /// Create a zeroed state matching `pairs`.
    pub fn new(pairs: &[ContactPairDefinition]) -> Self {
        Self {
            pairs: pairs
                .iter()
                .map(|p| vec![SlaveContactState::default(); p.slave_nodes.len()])
                .collect(),
            points: Vec::new(),
            freeze_active: false,
            freeze_pending: false,
            locked_points: Vec::new(),
            locked_nodes: Vec::new(),
            face_keys: Vec::new(),
            last_nodes: Vec::new(),
        }
    }

    /// Create a zeroed state matching face-based `pairs`: one entry per slave
    /// node of each pair, in `pair.slave.nodes` order.
    ///
    /// Used by [`evaluate_face_to_face`], [`evaluate_mortar`],
    /// [`evaluate_tied`] and [`evaluate_formulation`].
    pub fn new_for_face_pairs(pairs: &[FaceContactPair]) -> Self {
        let points = pairs
            .iter()
            .map(|p| {
                p.slave
                    .faces
                    .iter()
                    .map(|(nodes, _)| {
                        let n = face::FaceKind::from_nodes(nodes.len())
                            .map_or(0, |kind| face::quadrature(kind).len());
                        vec![PointContactState::default(); n]
                    })
                    .collect()
            })
            .collect();
        Self {
            pairs: pairs
                .iter()
                .map(|p| vec![SlaveContactState::default(); p.slave.nodes.len()])
                .collect(),
            points,
            freeze_active: false,
            freeze_pending: false,
            locked_points: Vec::new(),
            locked_nodes: Vec::new(),
            face_keys: pairs
                .iter()
                .map(|p| p.slave.faces.iter().map(|(n, _)| n.clone()).collect())
                .collect(),
            last_nodes: Vec::new(),
        }
    }

    /// Reset every slave entry, keeping the dimensions.
    pub fn reset(&mut self) {
        for pair in &mut self.pairs {
            for slave in pair {
                *slave = SlaveContactState::default();
            }
        }
        for pair in &mut self.points {
            for face in pair {
                for point in face {
                    *point = PointContactState::default();
                }
            }
        }
    }

    /// Per-increment snapshot of the mechanical contact history.
    ///
    /// The dynamic driver (`ccx-solver::dynamic`) keeps the contact state
    /// between time increments; this value is what it needs to store next to
    /// a [`ContactSnapshot`](https://docs.rs/ccx-solver) for restart, output
    /// and the next increment: node active flag/pressure/gap/traction/
    /// normals/slip/velocities and the per-integration-point pressure, slip
    /// and area. The increment-local active-set bookkeeping
    /// (`locked_*`, `last_nodes`, `freeze_*`) is **not** part of the snapshot:
    /// it is regenerated by `begin_increment`.
    pub fn snapshot(&self) -> ContactStateSnapshot {
        ContactStateSnapshot {
            pairs: self.pairs.clone(),
            points: self.points.clone(),
        }
    }

    /// Restore a snapshot produced by [`ContactState::snapshot`].
    ///
    /// The dimensions must match the state (same pairs/slave nodes); only the
    /// mechanical history is replaced, the increment-local active-set state is
    /// left untouched.
    pub fn restore(&mut self, snapshot: &ContactStateSnapshot) -> Result<(), ContactError> {
        if snapshot.pairs.len() != self.pairs.len() {
            return Err(ContactError::StateMismatch {
                pair: snapshot.pairs.len().min(self.pairs.len()),
                expected: self.pairs.len(),
                got: snapshot.pairs.len(),
            });
        }
        for (pi, (target, source)) in self.pairs.iter().zip(&snapshot.pairs).enumerate() {
            if target.len() != source.len() {
                return Err(ContactError::StateMismatch {
                    pair: pi,
                    expected: target.len(),
                    got: source.len(),
                });
            }
        }
        self.pairs.clone_from(&snapshot.pairs);
        self.points.clone_from(&snapshot.points);
        Ok(())
    }
}

/// Per-increment mechanical contact history (see
/// [`ContactState::snapshot`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ContactStateSnapshot {
    /// `pairs[pair][slave_index]` nodal state.
    pub pairs: Vec<Vec<SlaveContactState>>,
    /// `points[pair][slave_face][gauss]` integration-point state.
    pub points: Vec<Vec<Vec<PointContactState>>>,
}

/// One evaluated slave node.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactBlock {
    /// Contact pair index inside the evaluated pair slice.
    pub pair: usize,
    /// Slave node (0-based).
    pub slave: usize,
    /// Nodes of the selected master face (0-based, in face order).
    pub master_nodes: Vec<usize>,
    /// Position of the contact point at which the traction is evaluated
    /// (`x_slave = sum_a phi_a (coords_a + u_a)`); for the node-to-surface
    /// and mortar formulations this is the slave node position.
    pub position: [f64; 3],
    /// Representative integration area of the block: `|m| w` at the slave
    /// Gauss point (face-based formulations) or the dual area `Z_p` (mortar).
    /// `None` for node-to-surface contact, whose contract carries the
    /// representative area inside [`ContactOptions::normal_penalty`] and does
    /// not expose it.
    pub area: Option<f64>,
    /// Outward master normal at the contact point.
    pub normal: [f64; 3],
    /// Accumulated sliding history `s_t^p` of the block's contact point
    /// (`CSLIP` of the `CONTACT` FRD block, resolved on the surface tangent
    /// basis by [`ContactOutput`]).
    pub slip: [f64; 3],
    /// Contact force on the slave node (`p n - t`) **of the block's slave
    /// node**, i.e. the assembled nodal force (for face-based blocks this is
    /// the slave shape function times the point traction).
    pub residual: [f64; 3],
    /// Contact force of the **contact point/integration point** itself
    /// (`p n - t`). For node-to-surface and mortar blocks this equals
    /// [`ContactBlock::residual`]; for face-based blocks it includes the
    /// whole point traction before its distribution by the slave shape
    /// functions. Used by [`ContactOutput`] for the `*CONTACT PRINT`
    /// statistics.
    pub point_force: [f64; 3],
    /// `d(residual)/d(displacement)` of the block's slave node: the slave
    /// node first, followed by the other nodes of the contact point.
    ///
    /// For node-to-surface contact these are the master nodes in
    /// `master_nodes` order. For the face-based formulations the contact
    /// point may involve several slave-face nodes, which are listed after the
    /// block's slave node (before the master nodes); use
    /// [`ContactBlock::row_tangent`] for the complete row set.
    pub tangent: Vec<(usize, [[f64; 3]; 3])>,
    /// Overclosure `gap = -clear` (positive in penetration).
    pub gap: f64,
    /// Normal force `p = normal_penalty * gap` (zero when not in contact),
    /// i.e. the normal pressure multiplied by the representative area.
    pub pressure: f64,
    /// Same vector as `residual` (the contact traction/force on the slave).
    pub traction: [f64; 3],
    /// Force contributions of every node touched by this block,
    /// `(node, force)`. Summing this field over all blocks of a pair yields
    /// the assembled nodal contact forces.
    ///
    /// For node-to-surface the master nodes carry `-N_j * residual`
    /// (`springforc_n2f.f` lines 544-548), for the face-based formulations
    /// the weights of the integration point (or the dual mortar couplings)
    /// are used.
    pub node_forces: Vec<(usize, [f64; 3])>,
    /// Scalar shape-function weights of the contact point on every node
    /// touched by it: `+phi_a` for the slave face nodes, `-psi_b` for the
    /// master face nodes (node-to-surface: the slave has weight 1 and the
    /// master nodes `-N_b`). Used to build the `W_b` operator of the
    /// massless/proximal method; the directional frame is
    /// [`ContactBlock::normal`] and the two tangents of
    /// [`crate::massless::tangent_basis`].
    pub node_weights: Vec<(usize, f64)>,
    /// Tangent rows owned by this block,
    /// `(row node, column node, 3x3 block)`, i.e. the linearisation of
    /// [`ContactBlock::node_forces`]. Summing this field over all blocks of a
    /// pair yields the assembled tangent matrix.
    pub row_tangent: Vec<(usize, usize, [[f64; 3]; 3])>,
}

/// Per-node contact quantities of a slave surface.
///
/// The layout matches the `CONTACT` FRD block of `../src/frd.c`
/// (`COPEN`, `CSLIP1`, `CSLIP2`, `CPRESS`, `CSHEAR1`, `CSHEAR2`) and the
/// nodal view of `extrapolatecontact.f`. Values are those of the block whose
/// [`ContactBlock::slave`] is this node (the dominant point of node-to-surface
/// and mortar contact, the peak/dominant Gauss point of face-to-face
/// contact). Summing [`NodeContactOutput::force`] over a slave surface yields
/// the nodal contact forces.
#[derive(Debug, Clone, PartialEq)]
pub struct NodeContactOutput {
    /// Node (0-based).
    pub node: usize,
    /// `COPEN`: current clearance (negative in penetration, i.e.
    /// `-ContactBlock::gap`).
    pub open: f64,
    /// `CSLIP1`, `CSLIP2`: accumulated sliding in the local tangent basis.
    pub slip: [f64; 2],
    /// `CPRESS`: normal pressure (force per area; for node-to-surface the
    /// representative area is not part of the block, so this is the nodal
    /// normal force, as documented on [`ContactBlock::pressure`]).
    pub pressure: f64,
    /// `CSHEAR1`, `CSHEAR2`: tangential pressure in the local tangent basis.
    pub shear: [f64; 2],
    /// Representative area of the node (0 for node-to-surface).
    pub area: f64,
    /// Total contact force on the node.
    pub force: [f64; 3],
}

/// One contact point/integration point of the output.
#[derive(Debug, Clone, PartialEq)]
pub struct PointContactOutput {
    /// Contact pair index.
    pub pair: usize,
    /// Dominant slave node of the point.
    pub slave: usize,
    /// Master face nodes.
    pub master_nodes: Vec<usize>,
    /// Contact point position.
    pub position: [f64; 3],
    /// Outward master normal.
    pub normal: [f64; 3],
    /// Representative area (`None` for node-to-surface).
    pub area: Option<f64>,
    /// Overclosure (`-COPEN`).
    pub gap: f64,
    /// Normal force magnitude.
    pub normal_force: f64,
    /// Normal pressure (`normal_force / area`, `None` without an area).
    pub pressure: Option<f64>,
    /// Tangential force vector.
    pub shear_force: [f64; 3],
    /// Total contact force on the slave point.
    pub force: [f64; 3],
}

impl PointContactOutput {
    /// Local stress components `stx(4:6,1,i)` of `printoutcontact.f`, in the
    /// master tangent frame of `ccx_io::contact::local_frame`.
    ///
    /// Returns `(normal_stress, shear_stress_1, shear_stress_2)`. The
    /// normal stress is the positive contact pressure `normal_force / area`
    /// and the shear components are those of the force **exerted by the
    /// slave on the master** (`-t/area`; [`Self::shear_force`] is the force
    /// on the slave, `-t`). This is exactly the neutral data
    /// `ccx_io::contact::ContactPoint` needs:
    ///
    /// ```text
    /// coordinates = position
    /// normal      = normal            (outward master normal, before the
    ///                                  sign flip of the io writer)
    /// area        = area.unwrap_or(0)
    /// stx[0..3]   = local_stresses()
    /// ```
    ///
    /// The `None` area of a node-to-surface block returns zero stresses (the
    /// representative area belongs to the caller's `normal_penalty`).
    pub fn local_stresses(&self) -> (f64, f64, f64) {
        let area = self.area.unwrap_or(0.0);
        if !(area.is_finite() && area > 0.0) {
            return (0.0, 0.0, 0.0);
        }
        let (t1, t2) = tangent_basis(self.normal);
        (
            self.normal_force / area,
            -dot(self.shear_force, t1) / area,
            -dot(self.shear_force, t2) / area,
        )
    }

    /// Reconstruct the external contact force on the slave from
    /// [`Self::local_stresses`], with the sign convention of
    /// `ccx_io::contact::ContactForces::integrate`:
    /// `force = -normal_stress * normal * area + shear_1 t1 + shear_2 t2`.
    /// Used by the regression tests to prove that the `ccx-io` data is
    /// complete.
    pub fn force_from_stresses(&self) -> [f64; 3] {
        let area = self.area.unwrap_or(0.0);
        let (t1, t2) = tangent_basis(self.normal);
        let (ns, s1, s2) = self.local_stresses();
        let mut f = [0.0; 3];
        for i in 0..3 {
            f[i] = ns * self.normal[i] * area + (s1 * t1[i] + s2 * t2[i]) * area;
        }
        f
    }
}

/// Aggregated contact output of one pair, matching the `*CONTACT PRINT`
/// statistics of `../src/printoutcontact.f` lines 200-292.
#[derive(Debug, Clone, PartialEq)]
pub struct PairContactOutput {
    /// Contact pair index.
    pub pair: usize,
    /// Point-wise data, in evaluation order.
    pub points: Vec<PointContactOutput>,
    /// Nodal data, ordered by ascending node index.
    pub nodes: Vec<NodeContactOutput>,
    /// Integrated contact area.
    pub area: f64,
    /// Total contact force `(fx, fy, fz)`.
    pub force: [f64; 3],
    /// Total moment about the origin `(mx, my, mz)`.
    pub moment: [f64; 3],
    /// Centre of gravity of the contact area.
    pub center_of_gravity: [f64; 3],
    /// Area-averaged normal.
    pub mean_normal: [f64; 3],
    /// Moment about the centre of gravity.
    pub moment_about_cg: [f64; 3],
    /// Normal force (`+` = tension) along the mean normal.
    pub normal_force: f64,
    /// Magnitude of the shear force.
    pub shear_force: f64,
}

/// Contact output of all pairs of an evaluation.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ContactOutput {
    /// One entry per pair actually present in the blocks, ordered by index.
    pub pairs: Vec<PairContactOutput>,
}

impl ContactOutput {
    /// Build the output view of the blocks returned by [`evaluate`],
    /// [`evaluate_face_to_face`](crate::evaluate_face_to_face),
    /// [`evaluate_mortar`](crate::evaluate_mortar) or
    /// [`evaluate_tied`](crate::evaluate_tied).
    ///
    /// The totals are the discrete sums of `printoutcontact.f`: each contact
    /// point contributes `force = R` (the block residual) at `position`, over
    /// the area stored in [`ContactBlock::area`]. Node-to-surface blocks carry
    /// no area, so their `area`/`pressure` fields are zero/absent and the
    /// totals are force sums only (the representative area belongs to the
    /// caller's `normal_penalty`).
    pub fn from_blocks(blocks: &[ContactBlock]) -> Self {
        let mut pairs: Vec<PairContactOutput> = Vec::new();
        for block in blocks {
            if pairs.last().is_none_or(|p| p.pair != block.pair) {
                // Evaluation order is pair-major; keep the list sorted by
                // pair index but tolerate interleaved input.
                if let Some(existing) = pairs.iter_mut().find(|p| p.pair == block.pair) {
                    add_block(existing, block);
                    continue;
                }
                pairs.push(new_pair(block.pair));
            }
            let pair = pairs.last_mut().expect("pair just pushed");
            add_block(pair, block);
        }
        pairs.sort_by_key(|p| p.pair);
        for pair in &mut pairs {
            finish_pair(pair);
        }
        Self { pairs }
    }
}

fn new_pair(pair: usize) -> PairContactOutput {
    PairContactOutput {
        pair,
        points: Vec::new(),
        nodes: Vec::new(),
        area: 0.0,
        force: [0.0; 3],
        moment: [0.0; 3],
        center_of_gravity: [0.0; 3],
        mean_normal: [0.0; 3],
        moment_about_cg: [0.0; 3],
        normal_force: 0.0,
        shear_force: 0.0,
    }
}

/// Orthonormal tangent basis `(t1, t2)` of a normal, as
/// `printoutcontact.f` lines 148-165 and `springforc_f2f.f` lines 287-305.
fn tangent_basis(normal: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut t1 = if 1.0 - normal[0].abs() < 1.5231e-6 {
        [
            -normal[2] * normal[0],
            -normal[2] * normal[1],
            1.0 - normal[2] * normal[2],
        ]
    } else {
        [
            1.0 - normal[0] * normal[0],
            -normal[0] * normal[1],
            -normal[0] * normal[2],
        ]
    };
    let d = dot(t1, t1).sqrt();
    if d > 0.0 {
        for v in &mut t1 {
            *v /= d;
        }
    }
    let t2 = cross(normal, t1);
    (t1, t2)
}

fn add_block(pair: &mut PairContactOutput, block: &ContactBlock) {
    let force = block.point_force;
    let shear_force = [
        force[0] - block.pressure * block.normal[0],
        force[1] - block.pressure * block.normal[1],
        force[2] - block.pressure * block.normal[2],
    ];
    let pressure = block.area.map(|a| block.pressure / a);
    pair.points.push(PointContactOutput {
        pair: block.pair,
        slave: block.slave,
        master_nodes: block.master_nodes.clone(),
        position: block.position,
        normal: block.normal,
        area: block.area,
        gap: block.gap,
        normal_force: block.pressure,
        pressure,
        shear_force,
        force,
    });
    if let Some(area) = block.area
        && area > 0.0
    {
        pair.area += area;
        pair.force[0] += force[0];
        pair.force[1] += force[1];
        pair.force[2] += force[2];
        pair.moment[0] += block.position[1] * force[2] - block.position[2] * force[1];
        pair.moment[1] += block.position[2] * force[0] - block.position[0] * force[2];
        pair.moment[2] += block.position[0] * force[1] - block.position[1] * force[0];
        for i in 0..3 {
            pair.center_of_gravity[i] += block.position[i] * area;
            pair.mean_normal[i] += block.normal[i] * area;
        }
    } else {
        // Node-to-surface: no area. Use the point count for the centroid and
        // the mean normal so that the normal/shear split is still defined.
        for i in 0..3 {
            pair.force[i] += force[i];
            pair.center_of_gravity[i] += block.position[i];
            pair.mean_normal[i] += block.normal[i];
        }
        pair.moment[0] += block.position[1] * force[2] - block.position[2] * force[1];
        pair.moment[1] += block.position[2] * force[0] - block.position[0] * force[2];
        pair.moment[2] += block.position[0] * force[1] - block.position[1] * force[0];
    }
    // Nodal view: all slave nodes touched by the block (the slave shape
    // functions distribute the point traction), excluding the master nodes
    // of the selected face. Metadata (`gap`, `pressure`, `slip`) belongs to
    // the dominant slave node of the block.
    for &(node, f) in &block.node_forces {
        if block.master_nodes.contains(&node) {
            continue;
        }
        let entry = nodal_entry(pair, node);
        for i in 0..3 {
            entry.force[i] += f[i];
        }
    }
    let (t1, t2) = tangent_basis(block.normal);
    let node = nodal_entry(pair, block.slave);
    node.open = -block.gap;
    node.slip = [dot(block.slip, t1), dot(block.slip, t2)];
    node.pressure = pressure.unwrap_or(block.pressure);
    node.shear = [
        dot(shear_force, t1) / block.area.unwrap_or(1.0),
        dot(shear_force, t2) / block.area.unwrap_or(1.0),
    ];
    node.area = block.area.unwrap_or(0.0);
}

/// Find or create the nodal output entry of `node`.
fn nodal_entry(pair: &mut PairContactOutput, node: usize) -> &mut NodeContactOutput {
    if let Some(index) = pair.nodes.iter().position(|n| n.node == node) {
        return &mut pair.nodes[index];
    }
    pair.nodes.push(NodeContactOutput {
        node,
        open: 0.0,
        slip: [0.0; 2],
        pressure: 0.0,
        shear: [0.0; 2],
        area: 0.0,
        force: [0.0; 3],
    });
    pair.nodes.last_mut().expect("node just pushed")
}

fn finish_pair(pair: &mut PairContactOutput) {
    pair.nodes.sort_by_key(|n| n.node);
    if pair.area > 0.0 {
        for i in 0..3 {
            pair.center_of_gravity[i] /= pair.area;
            pair.mean_normal[i] /= pair.area;
        }
    } else if !pair.points.is_empty() {
        let count = pair.points.len() as f64;
        for i in 0..3 {
            pair.center_of_gravity[i] /= count;
            pair.mean_normal[i] /= count;
        }
    }
    if pair.area > 0.0 || !pair.points.is_empty() {
        pair.moment_about_cg = [
            pair.moment[0] - pair.center_of_gravity[1] * pair.force[2]
                + pair.center_of_gravity[2] * pair.force[1],
            pair.moment[1] - pair.center_of_gravity[2] * pair.force[0]
                + pair.center_of_gravity[0] * pair.force[2],
            pair.moment[2] - pair.center_of_gravity[0] * pair.force[1]
                + pair.center_of_gravity[1] * pair.force[0],
        ];
    }
    pair.normal_force = dot(pair.force, pair.mean_normal);
    let residual = [
        pair.force[0] - pair.normal_force * pair.mean_normal[0],
        pair.force[1] - pair.normal_force * pair.mean_normal[1],
        pair.force[2] - pair.normal_force * pair.mean_normal[2],
    ];
    pair.shear_force = dot(residual, residual).sqrt();
}

// ---------------------------------------------------------------------------
// Validation
// ---------------------------------------------------------------------------

fn check_options(opts: &ContactOptions) -> Result<(), ContactError> {
    if !(opts.normal_penalty.is_finite() && opts.normal_penalty > 0.0) {
        return Err(ContactError::InvalidPenalty(opts.normal_penalty));
    }
    if !(opts.tangential_penalty.is_finite() && opts.tangential_penalty > 0.0) {
        return Err(ContactError::InvalidTangentialPenalty(
            opts.tangential_penalty,
        ));
    }
    if !(opts.max_gap.is_finite() && opts.max_gap >= 0.0) {
        return Err(ContactError::InvalidMaxGap(opts.max_gap));
    }
    if let Some(beta) = opts.exponential
        && !(beta.is_finite() && beta > 0.0)
    {
        return Err(ContactError::InvalidExponential(beta));
    }
    if let Some(mu) = opts.friction
        && !(mu.is_finite() && mu >= 0.0)
    {
        return Err(ContactError::InvalidFriction(mu));
    }
    Ok(())
}

fn check_finite(values: &[[f64; 3]], what: &'static str) -> Result<(), ContactError> {
    for (index, v) in values.iter().enumerate() {
        if !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite()) {
            return Err(ContactError::NonFinite { what, index });
        }
    }
    Ok(())
}

fn check_pairs(pairs: &[ContactPairDefinition], n_nodes: usize) -> Result<(), ContactError> {
    for (pi, pair) in pairs.iter().enumerate() {
        if pair.master.faces.is_empty() {
            return Err(ContactError::EmptySurface { pair: pi });
        }
        if let Some(mu) = pair.friction
            && !(mu.is_finite() && mu >= 0.0)
        {
            return Err(ContactError::InvalidFriction(mu));
        }
        for (fi, (nodes, _)) in pair.master.faces.iter().enumerate() {
            if nodes.is_empty() {
                return Err(ContactError::UnsupportedFace {
                    pair: pi,
                    face: fi,
                    nodes: 0,
                });
            }
            if face::FaceKind::from_nodes(nodes.len()).is_none() {
                return Err(ContactError::UnsupportedFace {
                    pair: pi,
                    face: fi,
                    nodes: nodes.len(),
                });
            }
            for &node in nodes {
                if node >= n_nodes {
                    return Err(ContactError::NodeOutOfRange {
                        pair: pi,
                        face: fi,
                        node,
                        n_nodes,
                    });
                }
            }
        }
        for &node in &pair.slave_nodes {
            if node >= n_nodes {
                return Err(ContactError::SlaveOutOfRange {
                    pair: pi,
                    node,
                    n_nodes,
                });
            }
        }
    }
    Ok(())
}

fn resolve_friction(pair: &ContactPairDefinition, opts: &ContactOptions) -> Option<f64> {
    pair.friction.or(opts.friction)
}

// ---------------------------------------------------------------------------
// Local pressure-overclosure law
// ---------------------------------------------------------------------------

/// Normal pressure and its derivative with respect to the overclosure.
pub(crate) fn pressure_law(gap: f64, opts: &ContactOptions) -> (f64, f64) {
    if let Some(beta) = opts.exponential {
        // `springforc_n2f.f` lines 274-294: `p = alpha exp(beta*overclosure)`
        // with `alpha = p0 a_p` and `beta = ln(100)/c0`. The Fortran limits
        // the exponent to `23 - ln(alpha)` to avoid overflow.
        let limit = 23.0 - opts.normal_penalty.ln();
        let e = if beta * gap > limit {
            limit
        } else {
            beta * gap
        };
        let p = opts.normal_penalty * e.exp();
        return (p, p * beta);
    }
    if opts.smoothing && opts.max_gap > 0.0 {
        // `springforc_n2f.f` lines 320-329 with eps = 1e-3 * c0.
        let eps = 1e-3 * opts.max_gap;
        let t = gap / eps;
        let bracket = 0.5 + t.atan() / PI;
        let dp = opts.normal_penalty * (bracket + t / (PI * (1.0 + t * t)));
        (opts.normal_penalty * gap * bracket, dp)
    } else if gap >= 0.0 {
        // At the exactly touching configuration (`gap == 0`) the ideal
        // bilinear law has zero force but the full stiffness `K`; this is the
        // spring `gencontelem_n2f.f`/`gencontelem_f2f.f` generate for
        // `clear <= 0`. The right-hand derivative is used.
        (opts.normal_penalty * gap, opts.normal_penalty)
    } else {
        (0.0, 0.0)
    }
}

// ---------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `e_c x a` for the Cartesian unit vector `e_c`.
fn unit_cross(c: usize, a: [f64; 3]) -> [f64; 3] {
    match c {
        0 => [0.0, -a[2], a[1]],
        1 => [a[2], 0.0, -a[0]],
        _ => [-a[1], a[0], 0.0],
    }
}

/// The selected master face of one slave node.
struct SelectedFace {
    pair_face: usize,
    proj: Projection,
}

/// Select the master face whose (constrained) projection is closest to the
/// slave node. Ties are broken by the more penetrating face, then by the
/// face index, which makes the result deterministic.
fn select_face(
    pair_index: usize,
    master: &MasterSurface,
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    p: [f64; 3],
) -> Result<SelectedFace, ContactError> {
    let mut best: Option<SelectedFace> = None;
    for (fi, (nodes, _)) in master.faces.iter().enumerate() {
        let kind = face::resolve_kind(nodes, coords).ok_or(ContactError::UnsupportedFace {
            pair: pair_index,
            face: fi,
            nodes: nodes.len(),
        })?;
        let proj = projection::project(kind, nodes, coords, u, p).map_err(|d| {
            let Degenerate { dm } = d;
            ContactError::DegenerateFace {
                pair: pair_index,
                face: fi,
                jacobian: dm,
            }
        })?;
        let better = match &best {
            None => true,
            Some(current) => {
                let dt = proj.dist2 - current.proj.dist2;
                if dt.abs() > 1e-14 * proj.dist2.max(1.0) {
                    dt < 0.0
                } else {
                    proj.clear < current.proj.clear
                }
            }
        };
        if better {
            best = Some(SelectedFace {
                pair_face: fi,
                proj,
            });
        }
    }
    // `master.faces` is non-empty (validated), so `best` is always Some.
    best.ok_or(ContactError::EmptySurface { pair: pair_index })
}

/// Projection-dependent quantities of one slave node.
struct Linearisation {
    /// `d(clear)/d(u_node)[component]`.
    dclear: Vec<[f64; 3]>,
    /// `d(n_i)/d(u_node)[component]`.
    dn: Vec<[[f64; 3]; 3]>,
    /// `d(xi)/d(u_node)[component]`, one entry per face node and the slave.
    dxi: Vec<[f64; 3]>,
    /// `d(eta)/d(u_node)[component]`.
    deta: Vec<[f64; 3]>,
}

impl Linearisation {
    /// Build the implicit projection derivatives of
    /// `springstiff_n2f.f` lines 297-404.
    fn new(proj: &Projection) -> Self {
        let nm = proj.n.len();
        let al = proj.al;
        let xxi = proj.xxi;
        let xeta = proj.xeta;
        let x2 = proj.x2;
        let m = proj.m;
        let dm = proj.dm;
        let normal = proj.normal;

        let a11 = dot(al, x2[0]) - dot(xxi, xxi);
        let a12 = dot(al, x2[1]) - dot(xxi, xeta);
        let a22 = dot(al, x2[2]) - dot(xeta, xeta);
        let det = a11 * a22 - a12 * a12;

        let mut dxi = vec![[0.0; 3]; nm + 1];
        let mut deta = vec![[0.0; 3]; nm + 1];
        let scale = xxi[0] * xxi[0]
            + xxi[1] * xxi[1]
            + xxi[2] * xxi[2]
            + xeta[0] * xeta[0]
            + xeta[1] * xeta[1]
            + xeta[2] * xeta[2];
        if det.abs() > 1e-14 * scale * scale && det.is_finite() {
            let c11 = a22 / det;
            let c12 = -a12 / det;
            let c22 = a11 / det;
            for k in 0..=nm {
                let (nval, nxi, neta) = if k < nm {
                    (proj.n[k], proj.dxi[k], proj.deta[k])
                } else {
                    (0.0, 0.0, 0.0)
                };
                for j in 0..3 {
                    // b1 = N X,xi - N,xi al (springstiff_n2f.f line 332);
                    // for the slave node b1 = -X,xi (line 335).
                    let b1 = if k < nm {
                        nval * xxi[j] - nxi * al[j]
                    } else {
                        -xxi[j]
                    };
                    let b2 = if k < nm {
                        nval * xeta[j] - neta * al[j]
                    } else {
                        -xeta[j]
                    };
                    dxi[k][j] = c11 * b1 + c12 * b2;
                    deta[k][j] = c12 * b1 + c22 * b2;
                }
            }
        }
        // else: the projection sits at a singular point of the distance
        // function (see `projection.rs`); the frozen-projection tangent is
        // used, i.e. the projection derivatives are zero.

        let dm_dxi = [
            cross(x2[0], xeta)[0] + cross(xxi, x2[1])[0],
            cross(x2[0], xeta)[1] + cross(xxi, x2[1])[1],
            cross(x2[0], xeta)[2] + cross(xxi, x2[1])[2],
        ];
        let dm_deta = [
            cross(x2[1], xeta)[0] + cross(xxi, x2[2])[0],
            cross(x2[1], xeta)[1] + cross(xxi, x2[2])[1],
            cross(x2[1], xeta)[2] + cross(xxi, x2[2])[2],
        ];

        let mut dclear = vec![[0.0; 3]; nm + 1];
        let mut dn = vec![[[0.0; 3]; 3]; nm + 1];
        for k in 0..=nm {
            for c in 0..3 {
                // d m / d u_k[c] (springstiff_n2f.f lines 493-522).
                let mut xm = [0.0; 3];
                if k < nm {
                    let f = unit_cross(c, xeta);
                    let g = unit_cross(c, xxi);
                    for i in 0..3 {
                        xm[i] += proj.dxi[k] * f[i] - proj.deta[k] * g[i];
                    }
                }
                for i in 0..3 {
                    xm[i] += dm_dxi[i] * dxi[k][c] + dm_deta[i] * deta[k][c];
                }

                let dxmu = dot(normal, xm);
                let coeff = if k < nm { -proj.n[k] } else { 1.0 };
                let mut dal = [0.0; 3];
                for i in 0..3 {
                    dal[i] = -xxi[i] * dxi[k][c] - xeta[i] * deta[k][c];
                    if i == c {
                        dal[i] += coeff;
                    }
                }
                let dval = dot(al, xm) - proj.clear * dxmu + dot(m, dal);
                dclear[k][c] = dval / dm;
                for i in 0..3 {
                    dn[k][c][i] = (xm[i] - normal[i] * dxmu) / dm;
                }
            }
        }
        Self {
            dclear,
            dn,
            dxi,
            deta,
        }
    }
}

/// Evaluate the node-to-face penalty contact of every slave node.
///
/// For every pair and slave node (in that order) one [`ContactBlock`] is
/// returned, also when the slave is not in contact (then `pressure`,
/// `traction` and `residual` are zero and `tangent` is empty). The selected
/// master face is the one whose constrained orthogonal projection is
/// closest; ties are resolved towards the more penetrating face.
///
/// * `coords` — reference coordinates of **all** nodes of the model
///   (0-based, as in [`ccx_model::Model::nodes`]);
/// * `displacements` — current total displacements, same length as
///   `coords` (small strains, infinitesimal rotations);
/// * `state` — persistent contact state, see [`ContactState::new`];
/// * `opts` — penalties and activation distance.
///
/// Validation errors are reported with the pair/face/node indices. Master
/// faces must have 3 (`Tri3`), 4 (`Quad4`), 6 (`Tri6`) or 8 (`Quad8`)
/// nodes: a `*SURFACE` on plane elements yields 2-node edges, which cannot
/// be master faces of a node-to-surface contact (CalculiX expands 2D models
/// to 3D before contact detection).
pub fn evaluate(
    pairs: &[ContactPairDefinition],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &ContactOptions,
) -> Result<Vec<ContactBlock>, ContactError> {
    check_options(opts)?;
    if displacements.len() != coords.len() {
        return Err(ContactError::SizeMismatch {
            pair: 0,
            what: "displacements",
            expected: coords.len(),
            got: displacements.len(),
        });
    }
    check_finite(coords, "coordinate")?;
    check_finite(displacements, "displacement")?;
    check_pairs(pairs, coords.len())?;
    if state.pairs.len() != pairs.len() {
        return Err(ContactError::StateMismatch {
            pair: 0,
            expected: pairs.len(),
            got: state.pairs.len(),
        });
    }
    for (pi, pair) in pairs.iter().enumerate() {
        if state.pairs[pi].len() != pair.slave_nodes.len() {
            return Err(ContactError::StateMismatch {
                pair: pi,
                expected: pair.slave_nodes.len(),
                got: state.pairs[pi].len(),
            });
        }
    }

    let mut blocks = Vec::new();
    for (pi, pair) in pairs.iter().enumerate() {
        let mu = resolve_friction(pair, opts);
        for (si, &slave) in pair.slave_nodes.iter().enumerate() {
            let p = [
                coords[slave][0] + displacements[slave][0],
                coords[slave][1] + displacements[slave][1],
                coords[slave][2] + displacements[slave][2],
            ];
            let selected = select_face(pi, &pair.master, coords, displacements, p)?;
            let proj = &selected.proj;
            let master_nodes = pair.master.faces[selected.pair_face].0.clone();
            let gap = -proj.clear;
            let active = gap >= -opts.max_gap;
            let (pressure, dp_dgap) = if active {
                pressure_law(gap, opts)
            } else {
                (0.0, 0.0)
            };
            let normal = proj.normal;

            // Relative displacement (displacements only, current weights:
            // `../doc/CalculiX.tex` eq. (84) and `springforc_n2f.f` 429-434).
            let mut s = displacements[slave];
            for (a, &node) in master_nodes.iter().enumerate() {
                for i in 0..3 {
                    s[i] -= proj.n[a] * displacements[node][i];
                }
            }
            let s_dot_n = dot(s, normal);
            let s_t = [
                s[0] - s_dot_n * normal[0],
                s[1] - s_dot_n * normal[1],
                s[2] - s_dot_n * normal[2],
            ];
            let st = &state.pairs[pi][si];
            let slip_old = st.slip;
            let mut slip = slip_old;
            let mut tangential_force = [0.0; 3];
            let mut stick = true;
            if let Some(mu) = mu
                && mu > 0.0
                && active
                && pressure > 0.0
            {
                let kt = opts.tangential_penalty;
                let trial = [
                    kt * (s_t[0] - slip[0]),
                    kt * (s_t[1] - slip[1]),
                    kt * (s_t[2] - slip[2]),
                ];
                let trial_norm = dot(trial, trial).sqrt();
                let limit = mu * pressure;
                // `springforc_n2f.f` line 486 tests `dftrial.lt.dfshear`
                // (strictly); equality therefore belongs to the slip branch
                // (with dg = 0, i.e. no extra sliding).
                if trial_norm < limit || trial_norm <= 0.0 {
                    tangential_force = trial;
                } else {
                    stick = false;
                    let dir = [
                        trial[0] / trial_norm,
                        trial[1] / trial_norm,
                        trial[2] / trial_norm,
                    ];
                    tangential_force = [limit * dir[0], limit * dir[1], limit * dir[2]];
                    for i in 0..3 {
                        slip[i] = s_t[i] - tangential_force[i] / kt;
                    }
                }
            }
            // `R = p n - t`: external contact force on the slave.
            let mut residual = [0.0; 3];
            for i in 0..3 {
                residual[i] = pressure * normal[i] - tangential_force[i];
            }

            let (tangent, node_forces, row_tangent) = if active {
                let lin = Linearisation::new(proj);
                let nm = master_nodes.len();
                let mut entries: Vec<(usize, usize)> = Vec::with_capacity(nm + 1);
                // Slave first, then the master nodes in face order.
                entries.push((nm, slave));
                for (k, &node) in master_nodes.iter().enumerate() {
                    entries.push((k, node));
                }
                let mut blocks_out = Vec::with_capacity(nm + 1);
                for &(k, node) in &entries {
                    let mut block = [[0.0; 3]; 3];
                    // d(s)/d(u_k) = coeff * I with coeff = +1 for the slave
                    // node and -N_k for a master node (the tangential
                    // relative displacement uses the weights frozen at the
                    // current projection, `../doc/CalculiX.tex` eq. (84)).
                    let coeff = if k == nm { 1.0 } else { -proj.n[k] };
                    let mut ds_t = [[0.0; 3]; 3];
                    for c in 0..3 {
                        let s_dot_dn = dot(s, lin.dn[k][c]);
                        for i in 0..3 {
                            let delta = if i == c { 1.0 } else { 0.0 };
                            ds_t[i][c] = coeff * (delta - normal[i] * normal[c])
                                - normal[i] * s_dot_dn
                                - s_dot_n * lin.dn[k][c][i];
                        }
                    }
                    let dp_du = |c: usize| -dp_dgap * lin.dclear[k][c];
                    // Normal part: d(p n) = n (dp) + p (dn).
                    for c in 0..3 {
                        for i in 0..3 {
                            block[i][c] += normal[i] * dp_du(c) + pressure * lin.dn[k][c][i];
                        }
                    }
                    if let Some(mu) = mu
                        && mu > 0.0
                        && pressure > 0.0
                    {
                        let kt = opts.tangential_penalty;
                        if stick {
                            // t = k_t s_t^e, R = p n - t.
                            for c in 0..3 {
                                for i in 0..3 {
                                    block[i][c] -= kt * ds_t[i][c];
                                }
                            }
                        } else {
                            // Radial return: t = mu p dir with
                            // dir = (s_t - s_t^p)/|s_t - s_t^p|.
                            let te = [
                                s_t[0] - slip_old[0],
                                s_t[1] - slip_old[1],
                                s_t[2] - slip_old[2],
                            ];
                            let te_norm = dot(te, te).sqrt();
                            let dir = [te[0] / te_norm, te[1] / te_norm, te[2] / te_norm];
                            let c1 = mu * pressure / te_norm;
                            for c in 0..3 {
                                let v = [ds_t[0][c], ds_t[1][c], ds_t[2][c]];
                                let vd = dot(v, dir);
                                for i in 0..3 {
                                    let dt_c = c1 * (v[i] - dir[i] * vd) + mu * dir[i] * dp_du(c);
                                    block[i][c] -= dt_c;
                                }
                            }
                        }
                    }
                    blocks_out.push((node, block));
                }
                // Assembly view: master nodes carry `-N_k * R_slave`
                // (`springforc_n2f.f` lines 544-548); their rows follow from
                // the product rule, `dR_k/dU = -N_k dR_s/dU - R_s (x) dN_k/dU`.
                let mut forces = Vec::with_capacity(nm + 1);
                for (idx, &(k, node)) in entries.iter().enumerate() {
                    let f = if idx == 0 {
                        residual
                    } else {
                        let n_k = proj.n[k];
                        [-n_k * residual[0], -n_k * residual[1], -n_k * residual[2]]
                    };
                    forces.push((node, f));
                }
                let mut rows = Vec::with_capacity((nm + 1) * (nm + 1));
                for (k_pos, &(row_idx, row_node)) in entries.iter().enumerate() {
                    for (l_pos, &(col_idx, col_node)) in entries.iter().enumerate() {
                        let mut block = blocks_out[l_pos].1;
                        if k_pos > 0 {
                            let n_k = proj.n[row_idx];
                            for c in 0..3 {
                                let dn_k = proj.dxi[row_idx] * lin.dxi[col_idx][c]
                                    + proj.deta[row_idx] * lin.deta[col_idx][c];
                                for i in 0..3 {
                                    block[i][c] = -n_k * block[i][c] - residual[i] * dn_k;
                                }
                            }
                        }
                        rows.push((row_node, col_node, block));
                    }
                }
                (blocks_out, forces, rows)
            } else {
                (Vec::new(), Vec::new(), Vec::new())
            };

            let mut node_weights = vec![(slave, 1.0)];
            for (k, &node) in master_nodes.iter().enumerate() {
                node_weights.push((node, -proj.n[k]));
            }
            let st = &mut state.pairs[pi][si];
            st.active = active;
            st.pressure = pressure;
            st.gap = gap;
            st.normal = normal;
            st.traction = residual;
            st.tangential = s_t;
            st.slip = slip;
            blocks.push(ContactBlock {
                pair: pi,
                slave,
                master_nodes,
                position: p,
                area: None,
                normal,
                slip,
                residual,
                point_force: residual,
                tangent,
                gap,
                pressure,
                traction: residual,
                node_forces,
                node_weights,
                row_tangent,
            });
        }
    }
    Ok(blocks)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_master() -> ContactPairDefinition {
        // Quad face at z=0, winding such that m = +z.
        ContactPairDefinition {
            slave_nodes: vec![4],
            master: MasterSurface {
                nodes: vec![0, 1, 2, 3],
                faces: vec![(vec![0, 1, 2, 3], FaceLabel::S(5))],
            },
            friction: None,
        }
    }

    fn coords() -> Vec<[f64; 3]> {
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.5, -0.1],
        ]
    }

    #[test]
    fn gap_sign_and_force_direction() {
        let pair = flat_master();
        let opts = ContactOptions {
            normal_penalty: 1000.0,
            ..Default::default()
        };
        let u = vec![[0.0; 3]; 5];
        let mut state = ContactState::new(std::slice::from_ref(&pair));
        let blocks = evaluate(
            std::slice::from_ref(&pair),
            &coords(),
            &u,
            &mut state,
            &opts,
        )
        .unwrap();
        assert_eq!(blocks.len(), 1);
        let b = &blocks[0];
        assert!((b.gap - 0.1).abs() < 1e-12, "gap={}", b.gap);
        assert!((b.pressure - 100.0).abs() < 1e-10);
        assert!((b.residual[2] - 100.0).abs() < 1e-10);
        assert!(b.residual[0].abs() < 1e-14);
        // A node above the face is free.
        let mut u2 = vec![[0.0; 3]; 5];
        u2[4][2] = 0.5;
        let mut state2 = ContactState::new(std::slice::from_ref(&pair));
        let blocks = evaluate(&[pair], &coords(), &u2, &mut state2, &opts).unwrap();
        assert_eq!(blocks[0].traction, [0.0; 3]);
        assert!(blocks[0].gap < 0.0);
        assert!(blocks[0].tangent.is_empty());
    }

    #[test]
    fn pressure_law_is_continuous() {
        let opts = ContactOptions {
            normal_penalty: 10.0,
            max_gap: 0.01,
            ..Default::default()
        };
        let (p0, _) = pressure_law(0.0, &opts);
        let (pm, _) = pressure_law(-1e-9, &opts);
        let (pp, dpp) = pressure_law(1e-9, &opts);
        assert!(p0.abs() < 1e-20);
        assert!(pm.abs() < 1e-20);
        assert!((pp - 1e-8).abs() < 1e-14);
        assert!((dpp - 10.0).abs() < 1e-6);
        let smooth = ContactOptions {
            smoothing: true,
            ..opts
        };
        let (ps, _) = pressure_law(0.05, &smooth);
        assert!(ps > 0.0 && ps < 10.0 * 0.05);
        let (neg, _) = pressure_law(-0.005, &smooth);
        assert!(neg < 0.0 && neg > -1e-2);
    }

    #[test]
    fn slip_returns_to_the_friction_cone() {
        let pair = ContactPairDefinition {
            friction: Some(0.3),
            ..flat_master()
        };
        let opts = ContactOptions {
            normal_penalty: 1000.0,
            tangential_penalty: 500.0,
            ..Default::default()
        };
        let mut u = vec![[0.0; 3]; 5];
        u[4] = [0.2, 0.0, 0.0];
        let mut state = ContactState::new(std::slice::from_ref(&pair));
        let blocks = evaluate(
            std::slice::from_ref(&pair),
            &coords(),
            &u,
            &mut state,
            &opts,
        )
        .unwrap();
        let b = &blocks[0];
        let t_norm = (b.residual[0] * b.residual[0] + b.residual[1] * b.residual[1]).sqrt();
        assert!((t_norm - 0.3 * 100.0).abs() < 1e-8, "t={t_norm}");
        assert!(state.pairs[0][0].slip[0].abs() > 0.0);
    }
}

#[cfg(test)]
mod exponential_law_tests {
    use super::*;

    #[test]
    fn exponential_law_matches_springforc_n2f() {
        // `p = alpha exp(beta*d)`, `alpha = p0 a_p`, `beta = ln(100)/c0`.
        let c0 = 1.0e-4;
        let beta = 100.0_f64.ln() / c0;
        let opts = ContactOptions {
            normal_penalty: 25.0, // p0 * a_p
            max_gap: c0,
            exponential: Some(beta),
            ..Default::default()
        };
        let gap = 2.0e-5;
        let (p, dp) = pressure_law(gap, &opts);
        let expected = 25.0 * (beta * gap).exp();
        assert!((p - expected).abs() < 1e-10 * expected);
        assert!((dp - p * beta).abs() < 1e-10 * p * beta);
        // At the characteristic clearance the pressure is p0/100.
        let (open, _) = pressure_law(-c0, &opts);
        assert!((open - 0.25).abs() < 1e-9, "open {open}");
        // Validation rejects a non-positive beta.
        let bad = ContactOptions {
            exponential: Some(0.0),
            ..opts.clone()
        };
        assert!(matches!(
            check_options(&bad),
            Err(ContactError::InvalidExponential(_))
        ));
    }
}

/// Per-node diagonal of the assembled contact tangent, for the explicit
/// stability limit / selective mass scaling.
///
/// Returns `max_i |row_tangent(node,node)[i][i]|` over the blocks, i.e. the
/// largest normal/tangential contact stiffness attached to each node. The
/// explicit central-difference driver can combine it with the nodal mass
/// `m` (`dt <= 2 sqrt(m / k)`) and scale the mass of the nodes that would
/// otherwise control the step (`calcstabletimeincvol.f`, `mscalmethod`).
pub fn contact_diagonal_stiffness(blocks: &[ContactBlock], n_nodes: usize) -> Vec<f64> {
    let mut diagonal = vec![0.0_f64; n_nodes];
    for block in blocks {
        for &(row, col, m) in &block.row_tangent {
            if row != col {
                continue;
            }
            if row < n_nodes {
                let value = m
                    .iter()
                    .enumerate()
                    .map(|(i, line)| line[i].abs())
                    .fold(0.0_f64, f64::max);
                if value.is_finite() {
                    diagonal[row] = diagonal[row].max(value);
                }
            }
        }
    }
    diagonal
}
