//! `ccx-dynamics` — generalized eigenvalues and Newmark time integration.
//!
//! This crate is the dense numerical core of the CalculiX dynamics procedures
//! (`*FREQUENCY` and `*DYNAMIC`).  It works exclusively on caller-provided
//! dense, row-major `n x n` matrices, so it can be tested and reused without
//! the sparse assembly.  Integration with the global sparse matrices lives in
//! `ccx-solver`; the solver extracts the reduced dense blocks and calls this
//! crate.  This limitation is intentional and mirrors the wave-2 contract.
//!
//! Public API
//! ----------
//!
//! * [`generalized_eigen`] — `K φ = λ M φ` via Cholesky of `M` + Jacobi,
//!   with modes sorted by ascending eigenvalue and mass-normalised
//!   eigenvectors ([`Mode`], [`EigenOptions`]);
//! * [`newmark`] — Newmark-β average-acceleration integration
//!   ([`NewmarkOptions`]);
//! * [`rayleigh_damping`] — `C = α M + β K`.
//! * [`modal_superposition`] — `*MODAL DYNAMIC`: exact piecewise-linear
//!   response of the decoupled modal equations ([`ModalOptions`]);
//! * [`steady_state`] — `*STEADY STATE DYNAMICS`:
//!   `(−ω² M + iωC + K) û = f̂` ([`HarmonicResponse`]);
//! * [`complex_eigen`] — complex eigenpairs of
//!   `λ² M + λ(C+G) + K` through the state-space linearisation
//!   ([`ComplexMode`]);
//! * [`central_difference`] — explicit central-difference integration,
//!   conditionally stable for `Δt < 2/ω_max`;
//! * [`rotating_frame`] — Coriolis (`G`) and centrifugal
//!   (`K − Ω² M P`, `Ω² M P r₀`) terms of a frame rotating about a fixed axis
//!   ([`RotatingFrame`], [`RotatingFrameOptions`]).
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/dyna.c`, `src/fsub.f`, `src/fcrit.f`, `src/fsuper.f` — modal
//!   superposition, modal damping ratios, exact piecewise-linear recurrence;
//! * `src/steadystate.c` — harmonic solves and the real/imaginary output
//!   convention;
//! * `src/complexfreq.c`, `src/coriolissolve.f`, `src/add_sm_st_corio.f` —
//!   Coriolis/gyroscopic eigenvalue problem and the rotating-frame terms;
//! * `src/dyna.c`, `src/nonlingeo.c`, `src/prediction.c` — Newmark/HHT
//!   predictor, effective stiffness, Rayleigh damping;
//! * `src/arpack.c` (and `arpackbu.c`, `arpackcs.c`) — eigenvalue
//!   normalisation and frequency output;
//! * `doc/CalculiX.tex`, sections "Frequency analysis", "Complex frequency
//!   analysis", "Modal dynamic analysis", "Steady state dynamics" and
//!   "Direct integration dynamic analysis".
//!
//! Missing piece (by design)
//! -------------------------
//!
//! `mass_matrix_from_density` is **not** implemented here.  It would need the
//! global finite-element assembly (element loops, section/material lookup,
//! constraint elimination), which belongs to `ccx-solver` and does not exist
//! as a reusable mass-assembly API yet.  Implementing it in this numeric crate
//! would duplicate `ccx-fem::element_mass` and the solver's DOF map.  The
//! SPEC explicitly allows omitting it: the solver will assemble the consistent
//! mass matrix and pass it to [`generalized_eigen`]/[`newmark`].

#![forbid(unsafe_code)]
// The numerical kernels index matrices explicitly, which is clearer and
// faster than iterator gymnastics for row-major storage.
#![allow(clippy::needless_range_loop)]

mod complex;
mod dense;
mod eigen;
mod error;
mod explicit;
mod harmonic;
mod modal;
mod newmark;
mod rotating;

pub use complex::{ComplexMode, complex_eigen};
pub use eigen::{EigenOptions, Mode, generalized_eigen};
pub use error::DynError;
pub use explicit::central_difference;
pub use harmonic::{HarmonicResponse, steady_state};
pub use modal::{ModalOptions, modal_superposition};
pub use newmark::{NewmarkOptions, newmark, rayleigh_damping};
pub use rotating::{RotatingFrame, RotatingFrameOptions, rotating_frame};
