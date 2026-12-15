//! Incompressible Navier-Stokes (CFD) solver for the CalculiX Rust port.
//!
//! The crate implements the incompressible branch of
//! `src/compfluidfem.c` — the characteristic-based split (CBS) of
//! Zienkiewicz, Taylor and Nithiarasu, *The Finite Element Method for Fluid
//! Dynamics* (6th ed., 2006), which is the reference quoted by the original
//! routine.
//!
//! Scheme
//! ------
//!
//! For the velocity `u` (Dirichlet conditions on walls/inlets) and the static
//! pressure `p` (only determined up to a constant, so at least one pressure
//! node must be prescribed) one pseudo-time step of size `dt` is
//!
//! ```text
//!   (1)  M du* = dt [ -(rho u . grad) u + div(2 mu eps(u))
//!                     + rho g ] + dt integral_dOmega N (t . n) dA
//!   (2)  (grad N_a, grad p) = (rho/dt) [ (grad N_a, u^n + du*)
//!                                        - integral_dOmega N_a u^n . n dA ]
//!   (3)  u = u* - (dt/rho) grad p
//! ```
//!
//! with the lumped velocity mass matrix `M` of `src/lump.f`.  The convective
//! weighting is `N_a + (dt/2)(u . grad N_a)` (`src/e_c3d_v1rhs.f`, variable
//! `shps`), i.e. the characteristic/SUPG stabilisation of the CBS method; the
//! pressure operator of step (2) is the PSPG stabilisation of the equal-order
//! velocity/pressure pair.  Step (3) makes the discrete weighted divergence
//! vanish for every free pressure dof, so mass is conserved at every step
//! (see [`net_outflow`]).
//!
//! Two details of the projection are essential for curved domains.  First,
//! the pressure right-hand side uses the **unconstrained** momentum predictor
//! `u^n + M^{-1} R` at every node (the `V^n + theta1 Delta V*` of equation
//! (97) of `doc/CalculiX.tex`), not the predictor after imposing velocity
//! Dirichlet/MPC values: wall momentum balances therefore contribute to the
//! pressure Poisson equation.  The velocity Dirichlet and linear constraint
//! values are imposed on the final corrected velocity.  Second, the momentum
//! weak form includes the viscous boundary traction `integral N (t . n) dA`
//! of `src/e_c3d_v1rhs.f` on velocity-Dirichlet faces (physical walls); it is
//! skipped on faces whose nodes are not effectively fixed (periodic cut
//! planes and free pressure outlets).  Both terms are needed for the radial
//! pressure equilibrium of annular Couette flow (`coucyl`, `couseg`,
//! `coucylcent`), where omitting the wall predictor leaves the pressure
//! gradient ~14 % low.
//!
//! Steady calculations iterate the same semi-implicit scheme in pseudo-time
//! (as `src/compfluidfem.c` does with `*CFD,STEADY STATE`), with the
//! automatic stable step of `src/compdt.f` when [`CfdOptions::dt`] is
//! non-positive.  Transient calculations use the theta-method of
//! [`CfdOptions::theta`] on the pressure splitting.
//!
//! Element support
//! ---------------
//!
//! `F3D8`, `F3D8R`, `F3D4` and `F3D6` (and their `C3D*` aliases) are the
//! element types of the original CFD solver.  Plane `CPS4`/`CPE4` and
//! `CPS3`/`CPE3` elements are additionally accepted as a one-element-thick
//! planar fluid layer with the thickness of [`CfdMesh::thickness`]; this is a
//! Rust-port convenience for the 2D benchmarks (CalculiX itself has no 2D
//! fluid element).
//!
//! Periodic/linear constraints
//! ---------------------------
//!
//! [`CfdConstraint`] is the additive API for the `*EQUATION` blocks of the
//! CalculiX Couette decks: a dependent velocity, pressure or temperature dof
//! is expressed as a linear combination of masters.  The reduced systems are
//! formed with the transformation matrix `T` (`T^T A T`, `T^T f`), matching
//! `src/mafillplhs.f`/`src/mafillprhs.f`; velocity constraints are the
//! variational form of the post-processing of `src/applybounfem.f`.
//! `CfdConstraint` acts on **global** degrees of freedom; a caller wiring
//! `*TRANSFORM` rotates local relations to global ones with
//! [`CfdLocalFrame::axes_at`].
//!
//! Body forces and local frames
//! ----------------------------
//!
//! [`CfdBodyForce`] implements the volumetric force of `src/e_c3d_v1rhs.f`:
//! a constant acceleration plus, when `omega_squared > 0`, the centrifugal
//! force `rho omega^2 r_perp` and the Coriolis acceleration
//! `2 rho omega (u x e3)` in a rotating frame.  The entry points
//! [`solve_steady_with_body_force`], [`solve_steady_history_with_body_force`]
//! and [`solve_cfd_with_body_force`] take it explicitly; the other solve
//! functions use no body force.
//!
//! [`CfdLocalFrame`] follows `src/transformatrix.f` (`*TRANSFORM,TYPE=R/C`).
//! [`CfdBc::LocalVelocity`] and [`CfdBc::LocalVelocityComponent`] prescribe
//! velocities in a local frame; local components are rotated node by node and
//! turned into global Dirichlet values or linear constraints.  Pressure and
//! temperature are scalars and need no frame.
//!
//! Energy equation
//! ---------------
//!
//! Supplying [`CfdThermal`] solves the non-conservative total-enthalpy form
//!
//! ```text
//!   rho cp u.grad T + u.grad p + rho u.grad(|u|^2/2)
//!       = div(k grad T) + div(t.u),
//! ```
//!
//! i.e. `u.grad(vcon(0) + p)` with `vcon(0) = rho(cp T + |u|^2/2)`, exactly
//! the `enthalpy` of `src/e_c3d_v1rhs.f`, together with the `t.u` stress-work
//! term.  Dirichlet, `*DFLUX` (`CfdBc::HeatFlux`) and `*FILM`
//! (`CfdBc::Film`) boundary data are supported.  This reproduces the `TSF`
//! profile of `test/couette1.dat.ref` (`T = 1 + y(1-y)/2`, maximum `1.125`)
//! and the `couette5` temperature to `3.6e-4`.
//!
//! Turbulence
//! ----------
//!
//! [`CfdTurbulenceModel`] selects k-epsilon, k-omega, BSL or SST.  The
//! transport equations, constants, wall/freestream conditions and the
//! `TURB3DF` outputs (`K`, `OM`, `NUT`, `Y+`, `U+`) follow
//! `src/e_c3d_v1rhs.f`, `src/applybounfem.f`, `src/initialcfdfem.f` and
//! `src/frdfluidfem.f`; see the `turbulence` module documentation.  The
//! eddy viscosity enters the momentum stress and the turbulent conductivity
//! `k + c_p rho nu_t / Pr_t` (`Pr_t = 0.9`) enters the energy equation.
//! Periodic turbulence constraints are supported through
//! [`CfdDof::TurbulentKineticEnergy`]/[`CfdDof::SpecificDissipation`]; in
//! addition the cyclic fluid pressure MPCs are reused for `k` and `omega` as
//! in `src/applybounfem.f`.
//!
//! Viscous stress output
//! ---------------------
//!
//! [`CfdResult::stress`] is the nodal field (`VSTRES`): the integration-point
//! stresses are extrapolated to the vertices with the matrices of
//! `src/extrapolatefem.f` (trilinear `a8` for `F3D8`, `a2` for `F3D6`,
//! constant for reduced/first-order rules) and averaged over the elements
//! sharing each node.  [`CfdResult::stress_points`] (and the additive
//! [`integration_point_stress`]) exposes the **per-element, per-integration-
//! point** data of `*EL PRINT` `SVF` in the exact order of
//! `src/calcstressheatfluxfem.f`/`src/printoutintfluidfem.f`:
//! `[sxx, syy, szz, sxy, sxz, syz]`.  This is what `couette5` prints; the
//! first element's `sxy = 3.849998` and the last element's `sxy = -1.849998`
//! are reproduced by `tests/stress.rs`.
//!
//! Deviations from `src/compfluidfem.c`
//! ------------------------------------
//!
//! * Compressible flow (`*CFD,COMPRESSIBLE`), shallow water and the free
//!   surface are out of scope.
//! * Body forces (`*DLOAD`, gravity, Coriolis) are not part of the API.
//! * The pressure solve uses a preconditioned conjugate-gradient iteration
//!   instead of the direct sparse factorisation of the original.
//! * The velocity step uses the lumped mass matrix; this is the explicit CBS
//!   update of the original, so the stable time step is the one of
//!   `src/compdt.f`.  At steady state the lumped-mass-weighted Galerkin
//!   momentum balance of `src/e_c3d_v1rhs.f` is recovered.
//! * The turbulence transport equations are integrated implicitly (Galerkin
//!   diffusion plus a linearised positive sink) instead of the explicit CBS
//!   update.  The steady fixed point is the same and the implicit diffusion
//!   is needed for robust convergence on the coarse test meshes.
//!
//! Known limitations
//! -----------------
//!
//! * A velocity-Dirichlet inlet combined with a free (pressure-only) outlet
//!   needs the pressure boundary flux `-rho/dt integral(N u.n)` on the
//!   prescribed-velocity faces; it is included, which removes the
//!   plug-like/recirculating steady state of the earlier port.  Closed
//!   domains (cavity) and pressure-driven channels are unaffected.
//! * The pressure equation is the **increment** form of equation (97) of
//!   `doc/CalculiX.tex` used by `src/e_c3d_prhs.f`/`src/applybounp.f`
//!   (`A dp = (bp - rho flux)/dt - A p^n`, `dp = 0` on a pressure-Dirichlet
//!   node).  This reproduces the pressure-driven `couette5` velocity to
//!   print precision (it was 3.2e-3 with the former absolute projection).
//! * A pressure-Dirichlet **outlet plane** with free velocity uses the
//!   consistent natural outflow condition of the correction step: the
//!   tangential velocity component is extrapolated (zero tangential
//!   gradient) from the adjacent interior nodes, while the normal component
//!   and every velocity-Dirichlet component keep their momentum/mass
//!   meaning.  This removes the former odd-even cross-flow in the last
//!   element of `cou2d`/`slant` (outlet `|v|` was 0.19/0.15, now below
//!   `1e-5`; the whole velocity block matches the reference to `1e-3`).
//! * The equal-order Q1/Q1 pressure has an odd-even mode on a uniform
//!   pressure-outlet plane.  When the converged pressure is nearly constant
//!   and its relative intra-element fluctuation is below
//!   `2e-2`, the steady iteration is continued with the Brezzi-Pitkaranta
//!   operator `L + alpha S` (`S_ab = integral (N_a-1/n)(N_b-1/n)`,
//!   `alpha = 1e3/h^2`).  `S` annihilates constant and locally linear
//!   fields, so the odd-even component is removed without flattening a
//!   genuine pressure gradient.  Developing flows (larger fluctuation) and
//!   non-uniform pressure-driven channels keep the source operator
//!   `src/e_c3d_plhs.f`.  `cou2d`/`slant` now match the uniform reference
//!   pressure within `2e-4`.  This outlet-mode switch is independent of the
//!   consistent predictor/traction coupling above, which removes the
//!   annular pressure underestimation and radial-velocity drift without
//!   changing the source pressure operator.
//! * A single fixed pressure node removes the constant mode of a closed
//!   domain; the net boundary flux is only conserved to the accuracy of the
//!   pressure-Dirichlet rows (`CfdResult` reports no flux diagnostic; use
//!   [`net_outflow`] to check it).
//! * The steady state depends on the pseudo-time step through the `dt/2`
//!   characteristic term and the pressure splitting (an O(dt) artificial
//!   diffusion, as in the original).  The automatic step keeps it small; a
//!   user-supplied `dt` trades robustness for accuracy.
//! * The turbulence wall distance is the interpolated nodal distance to the
//!   nearest `SOLIDSURFACE` node (as `calcshapef.c`), not a true wall-normal
//!   distance.  The singular wall values (`k = 0`,
//!   `omega = 800 mu/(rho y^2)`) are imposed through a one-sided
//!   wall-function gradient so they do not diffuse into the first interior
//!   node of the coarse reference meshes.  Wall nodes get `k = 0`,
//!   `omega = 800 mu/(rho y_wall^2)`; every node of the `FREESTREAM SURFACE`
//!   set, including the outlet nodes of `poi2dturb`, gets `k_inf`,
//!   `omega_inf`.  Periodic constraints on `k`/`omega` (explicit or through
//!   the cyclic fluid pressure MPCs of `src/applybounfem.f`) are applied in
//!   the transport solve.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod constraint;
mod element;
mod error;
mod linalg;
mod solver;
mod turbulence;
mod types;

pub use element::element_stokes_stiffness;
pub use error::CfdError;
pub use solver::{
    integration_point_stress, net_outflow, solve_cfd, solve_cfd_advanced,
    solve_cfd_with_body_force, solve_steady, solve_steady_advanced, solve_steady_history,
    solve_steady_history_advanced, solve_steady_history_with_body_force,
    solve_steady_with_body_force,
};
pub use types::{
    CfdBc, CfdBodyForce, CfdConstraint, CfdDof, CfdLocalFrame, CfdMesh, CfdOptions, CfdProperties,
    CfdResult, CfdSetup, CfdStressPoint, CfdThermal, CfdTurbulence, CfdTurbulenceInput,
    CfdTurbulenceModel, Stabilization,
};
