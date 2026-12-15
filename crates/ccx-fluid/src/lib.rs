//! Fluid elements and one-dimensional fluid networks for the CalculiX Rust
//! port.
//!
//! This crate implements the parts of CalculiX that live outside the
//! structural solver:
//!
//! * the incompressible Stokes / Oseen brick element `F3D8` / `F3D8R`
//!   ([`stokes_stiffness`], [`oseen_stiffness`], [`mass_matrix`]);
//! * one-dimensional network elements (`D` elements in CalculiX) with
//!   laminar, Colebrook, Moody (Haaland) and constant friction
//!   ([`network_residual`], [`solve_network`]);
//! * the adiabatic/isothermal Fanno gas pipe
//!   ([`fanno_mass_flow`], [`FannoPipe`]) and its static temperature
//!   ([`static_temperature`]);
//! * free-surface channel networks with the Bresse marching solver of
//!   `src/initialchannel.f`/`src/straightchannel.f` ([`solve_channel`]);
//! * the friction and discharge-coefficient correlations of
//!   `src/friction_coefficient.f`, `src/cd_lab_radius.f` and
//!   `src/cd_lichtarowicz.f`.
//!
//! Degrees of freedom
//! ------------------
//!
//! CalculiX numbers the fluid dofs as `1..3 = vx,vy,vz`, `11 = temperature`
//! and `8 = pressure` (user manual, section "Three-dimensional Navier-Stokes
//! Calculations"). The network element `D` uses dof `1` of its midside node
//! for the mass flow, dof `2` for pressure and dof `11` for temperature
//! (`doc/CalculiX.tex`, section "Three-node network element (D)").
//!
//! This crate exposes the *isothermal mechanical* subset of the brick:
//! [`fluid_dofs_per_node`] is **4** and the local ordering is
//! `[vx, vy, vz, p]` per node, node-major.  Temperature and turbulence
//! variables are not part of that local vector.  The same four-dof layout is
//! used by the CBS solver in `src/compfluidfem.c` for the velocity/pressure
//! block.
//!
//! Network sign conventions
//! ------------------------
//!
//! `NetworkElement::nodes` contains the two *corner* nodes of the CalculiX
//! three-node `D` element (`local node 1` and `local node 3`).  A positive
//! mass flow runs from `nodes[0]` to `nodes[1]`; this is the convention of
//! `networkforc.f` / `networkstiff.f` (`voldl(1,2) > 0` means flow from
//! local node 1 to local node 3).  Pressures are the network pressures of
//! CalculiX: total pressure for gases, static pressure for liquids.
//!
//! Scope and limitations
//! ---------------------
//!
//! * The brick routines are steady Stokes/Oseen operators, not the complete
//!   transient CBS compressible solver of `compfluidfem.c`.  Equal-order
//!   `Q1/Q1` interpolation is used, exactly as the velocity/pressure block
//!   of the original fluid element; no pressure stabilisation, turbulence or
//!   energy equation is added here.
//! * Network elements implement circular constant-area liquid pipes, Fanno
//!   gas pipes (including the Lockhart-Martinelli two-phase correction),
//!   orifices, preswirl nozzles, carbon seals, empiric characteristics,
//!   labyrinth seals, liquid pumps and the partial-mass-flow element
//!   (`ccx-fluid::network_laws`).  Free-surface channels live in
//!   `ccx-fluid::channel`, including the three-channel junctions of
//!   `channeljointfront/back.f`.  Rotating gas pipes, the Idelchik/Miller
//!   restrictor and branch tables (`zeta_calc.f`, `wye.f`), vortices/Moehring
//!   and user network elements are explicitly out of scope and are reported
//!   with a precise error rather than guessed.
//! * `FrictionLaw::Moody` is the explicit Haaland approximation which
//!   `src/friction_coefficient.f` uses as the starting value of its
//!   Colebrook iteration; CalculiX has no separate "Moody" branch.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod branch;
mod channel;
mod element;
mod error;
mod friction;
mod gaspipe;
mod gaspipe_rot;
mod network;
mod network_laws;
mod restrictor;

pub use branch::{BranchGeometry, BranchKind, branch_zeta};
pub use channel::{
    ChannelCflux, ChannelElement, ChannelFluid, ChannelGeometry, ChannelHeat, ChannelHeatKind,
    ChannelSection, ChannelSolution, solve_channel, solve_channel_with_heat,
};
pub use element::{
    FluidContext, fluid_dofs_per_node, mass_matrix, oseen_stiffness, stokes_stiffness,
};
pub use error::FluidError;
pub use friction::{
    FrictionLaw, friction_factor, friction_factor_form, labyrinth_radius_correction,
    lichtarowicz_discharge_coefficient,
};
pub use gaspipe::{
    FannoMode, FannoPipe, FannoSolution, GasState, fanno_mass_flow, fanno_solution,
    static_temperature,
};
pub use gaspipe_rot::{RotatingPipe, RotatingSolution};
pub use network::{
    NetworkElement, NetworkKind, NetworkOptions, NetworkProperties, network_residual, solve_network,
};
pub use network_laws::{
    Characteristic, LabyrinthGeometry, LabyrinthKind, PumpCurve, bend_zeta, carbon_seal_mass_flow,
    interpolate, isentropic_mass_flow, liquid_restrictor_zeta, preswirl_discharge_coefficient,
};
pub use restrictor::{RestrictorGeometry, RestrictorKind, pt2_lim, restrictor_zeta, ts_calc};
