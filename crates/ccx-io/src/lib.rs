//! Result writers for the CalculiX Rust port.
//!
//! * [`dat`] writes the ASCII `.dat` file driven by `*NODE PRINT`,
//!   `*EL PRINT` and `*SECTION PRINT` requests ([`write_dat`],
//!   [`write_dat_with_options`], [`write_dat_with_sections`]), including the
//!   `*STEADY STATE DYNAMICS` participation/response blocks
//!   ([`write_dat_with_harmonics`]).
//! * [`frd`] writes the ASCII `.frd` file consumed by CGX/CalculiX GraphiX
//!   ([`write_frd`]): the mesh after the 3-D expansion of 1-D/2-D elements,
//!   and the `DISP`, `NDTEMP`, `STRESS`, `TOSTRAIN`, `FORC`, `ENER`, `FLUX`,
//!   `ERROR`, `PE`, `SDV`, `CONTACT`, `VSTRES`, `TURB3DF`, `DISP`/`DISPI`
//!   (SSSD) blocks requested by `*NODE FILE` / `*EL FILE` /
//!   `*CONTACT FILE` ([`write_frd_with_outputs`],
//!   [`write_frd_with_harmonics`], or the expanded-model entry points
//!   [`write_frd_expanded`] / [`write_frd_expanded_with_outputs`]).
//! * [`nodal_section_forces`] computes the `*EL FILE, SECTION FORCES`
//!   resultants written on the compact beam mesh (`map3dto1d2d.f`).
//! * [`contact`] writes the `.dat` `*CONTACT PRINT` statistics and the `.frd`
//!   `CONTACT` block (`../src/printoutcontact.f`, `../src/frd.c`) from a small
//!   neutral description of the solved contact state.
//! * [`expand`] reproduces `src/gen3delem.f` / `gen3dnor.f` /
//!   `gen3dfrom1d.f` / `gen3dfrom2d.f` for the `.frd` mesh
//!   ([`build_output_mesh`], [`three_dimensional_output`]).
//! * [`error_estimator`] transcribes the gradient estimator of
//!   `src/errorestimator.f` for the `ERROR` block ([`error_estimator`]).
//! * [`extrapolate`] transfers integration-point stresses, strains and energy
//!   to nodes ([`nodal_stress`], [`nodal_strain`], [`nodal_energy`],
//!   [`nodal_field`]).
//! * the `*SECTION PRINT` surface statistics (total force/moment, centre of
//!   gravity, area) and heat flux of `src/printoutface.f` are written by the
//!   same module; see [`SectionPrint`].
//! * [`formats`] writes the secondary driver files (`.cvg`, `.sta`, `.12d`,
//!   `.mtx`, `.rfn`).
//! * [`net`] writes the channel `.net` file of `src/flowoutput.f`
//!   ([`write_channel_net`], [`channel_net_output`]); the `.dat` convenience
//!   writers create it next to `<job>.dat` when the model is a channel
//!   network.
//!
//! All writers are deterministic, use no `unsafe` and depend only on
//! `ccx-model` (plus `ccx-fem` for the natural coordinates of the
//! integration points used by [`extrapolate`]).

#![forbid(unsafe_code)]

pub mod contact;
pub mod dat;
pub mod error;
pub mod error_estimator;
pub mod expand;
pub mod extrapolate;
pub mod formats;
pub mod frd;
mod net;
mod section;
mod section_forces;

pub use contact::{
    ContactForces, ContactFrdBlock, ContactFrdNode, ContactFrdRequest, ContactPoint,
    ContactPrintKind, ContactPrintRequest, contact_file_requests, contact_print_requests_from_deck,
};
pub use dat::{
    ContactPrintSet, ContactSpringEnergy, DatOptions, ElementEnergy, HarmonicFrequency,
    HarmonicSet, IncrementEnergy, ModalMode, ModalSet, SectionPrint, format_e12, format_e14_7,
    format_e20_13, format_f6, section_prints_from_model, write_dat, write_dat_with_all,
    write_dat_with_all_and_energies, write_dat_with_contact, write_dat_with_harmonics,
    write_dat_with_modes, write_dat_with_options, write_dat_with_sections,
};
pub use error::IoError;
pub use error_estimator::{error_estimator, expanded_error_on_source};
pub use expand::{
    ExpandedKind, OutElement, OutNode, OutputMesh, build_output_mesh, element_kind,
    three_dimensional_output,
};
pub use extrapolate::{Extrapolation, nodal_energy, nodal_field, nodal_strain, nodal_stress};
pub use formats::{ConvergenceRow, StaRow, write_12d, write_cvg, write_mtx, write_rfn, write_sta};
pub use frd::{
    FrdExtraResult, FrdOptions, write_frd, write_frd_expanded, write_frd_expanded_with_outputs,
    write_frd_nodal, write_frd_with_harmonics, write_frd_with_modes, write_frd_with_outputs,
};
pub use net::{
    NetElementOutput, NetNodeOutput, NetOutput, channel_net_output, format_e11_4, write_channel_net,
};
pub use section::section_prints_from_deck;
pub use section_forces::nodal_section_forces;
