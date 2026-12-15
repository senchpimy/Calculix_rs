//! Submodel boundary interpolation for the CalculiX Rust port.
//!
//! # What submodeling does in CalculiX
//!
//! A submodel re-analyses a part of a larger ("global") model with a finer
//! mesh.  At the cut boundary the displacements (and, for a purely mechanical
//! analysis, the temperatures of all nodes) are taken from a previous global
//! solution stored in an FRD file.  The relevant original routines are
//!
//! * `../src/submodels.f` — reads `*SUBMODEL, TYPE=NODE, INPUT=<frd>,
//!   [GLOBAL ELSET=<elset>]`,
//! * `../src/getglobalresults.c` — reads the FRD file, selects the global
//!   step from the `1PSTEP` header and the last `DISP` / `NDTEMP` / `STRESS` /
//!   `FORC` dataset of that step, and remeshes the global elements into
//!   tetrahedra,
//! * `../src/interpolsubmodel.f` + `../src/basis.f` — locate the tetrahedron
//!   containing the submodel node and interpolate the field,
//! * `../src/tempload.f` / `../src/temploadfem.f` — apply the interpolated
//!   value of component `ndirboun` for every `*BOUNDARY, SUBMODEL` entry at
//!   the **undeformed** node coordinates.
//!
//! This crate provides the data flow up to (and including) the creation of
//! the [`ccx_model::Boundary`] entries.  Reading uses its own minimal FRD
//! parser ([`read_frd_field`]); no dependency on `ccx-io` is needed.
//!
//! # Example
//!
//! ```no_run
//! use ccx_submodel::{boundary_from_field, read_frd_field};
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let global_model = ccx_model::Model::default();
//! let field = read_frd_field(std::path::Path::new("global.frd"), 1)?;
//! let boundaries = boundary_from_field(&global_model, &field, 1e-6)?;
//! # Ok(())
//! # }
//! ```
//!
//! # Conventions reproduced / deviations
//!
//! * `FrdField` keys are the node ids of the FRD file, not 0-based indices.
//! * Within a step the last `DISP` (`NDTEMP`) dataset wins, as in
//!   `getglobalresults.c`.
//! * The FRD reader is ASCII-only.  Binary FRD (`format flag` 2/3) is
//!   rejected with a clear error; `../src/readfrd.c` supports it.
//! * Interpolation is isoparametric on the original elements instead of the
//!   tetrahedral remeshing of `getglobalresults.c`; see [`interpolate`] for
//!   the exact outside/extrapolation rules.
//! * `*SUBMODEL, TYPE=SURFACE` (stress mapping), `FORC` mapping, the 2D
//!   master-model coordinate transformation of `tempload.f` and modal
//!   (`*BOUNDARY, SUBMODEL, DATASET=n`) datasets are out of scope for this
//!   crate.

#![forbid(unsafe_code)]

mod error;
mod frd;
mod interp;
mod shape;

pub use error::SubmodelError;
pub use frd::{FrdField, read_frd_field};
pub use interp::{boundary_from_field, interpolate_displacements, interpolate_temperatures};
