//! `ccx-remesh` — error estimation and adaptive remeshing for the CalculiX
//! Rust port.
//!
//! Two independent pieces live here:
//!
//! * [`zienkiewicz_zhu`]: a Zienkiewicz–Zhu (ZZ) stress-recovery error
//!   estimator driven by the integration-point stresses of a [`StepResult`].
//!   The smoothed stress field is recovered with a moving least-squares patch
//!   fit (SPR) around every element, and the error is measured in the energy
//!   norm of the isotropic elasticity matrix (or in the von Mises norm).
//! * [`refine`] / [`refine_uniform`]: deterministic red refinement of
//!   tetrahedra and hexahedra (1 → 8), plus [`write_rfn_mesh`], which writes a
//!   refined mesh in the `jobname.rfn.inp` layout produced by
//!   `../src/writerefinemesh.f`.
//!
//! Reference sources
//! -----------------
//! * `../src/errorestimator.f` — CalculiX' built-in estimator is *not* the ZZ
//!   estimator: it is the empirical gradient estimator (max difference of the
//!   selected principal stress across the integration points of an element,
//!   mapped to a stress error in percent through element-specific heuristic
//!   curves).  That estimator is reproduced nowhere here; the contract for
//!   this crate asks for the ZZ energy-norm estimator of
//!   `../doc/CalculiX.tex` §"Error estimators".
//! * `../src/writerefinemesh.f`, `../src/calinput_rfn.f` — `.rfn.inp` format.
//! * `../src/refinemesh.c`, `../src/generatetet_refine.f` — the original
//!   refinement is an edge-bisection/cavity algorithm for tetrahedra only,
//!   followed by mid-node generation, projection and smoothing.  This crate
//!   implements the simpler deterministic red split required by the wave-7
//!   contract (see [`refine`]) and documents the differences.
//!
//! Simplifications / deviations (all documented at the relevant function):
//! * the estimator integrates with one equal weight per available integration
//!   point instead of the exact Gauss weights (the shape functions are not
//!   available in `ccx-model`);
//! * quadratic elements are measured with their corner-node geometry;
//! * `refine` produces a non-conforming (hanging-node) interface with
//!   unrefined neighbours — no green/transition templates are generated;
//! * refinement supports C3D4 and C3D8/C3D8R/C3D8I only.

#![forbid(unsafe_code)]

mod estimate;
mod refine;
mod rfn;

pub use estimate::{ElementError, ErrorEstimate, ErrorNorm, element_volume, zienkiewicz_zhu};
pub use refine::{refine, refine_uniform};
pub use rfn::write_rfn_mesh;

use ccx_model::ModelError;

/// Errors produced by the error estimator or the refinement routines.
#[derive(Debug, thiserror::Error)]
pub enum RemeshError {
    #[error("the model has no elements to work on")]
    EmptyModel,
    #[error("no step results were supplied (the last converged increment is used)")]
    NoResults,
    #[error("the results do not contain element {element} (id {id})")]
    MissingElementResult { element: usize, id: i32 },
    #[error("element {element} (id {id}) has no integration points in the results")]
    NoIntegrationPoints { element: usize, id: i32 },
    #[error("element {element} (id {id}) has no isotropic *ELASTIC material")]
    MissingMaterial { element: usize, id: i32 },
    #[error(
        "element {element} (id {id}) uses a non-isotropic elastic law, which the ZZ estimator does not support"
    )]
    UnsupportedMaterial { element: usize, id: i32 },
    #[error("element {element} (id {id}) has invalid elastic constants (E={young}, nu={poisson})")]
    InvalidElastic {
        element: usize,
        id: i32,
        young: f64,
        poisson: f64,
    },
    #[error("element {element} (id {id}) of type {etype} is not supported by this operation")]
    UnsupportedElement {
        element: usize,
        id: i32,
        etype: String,
    },
    #[error("element {element} (id {id}) has a non-positive or degenerate volume ({volume})")]
    DegenerateElement {
        element: usize,
        id: i32,
        volume: f64,
    },
    #[error("the error estimate has {given} entries but the model has {expected} elements")]
    EstimateSizeMismatch { given: usize, expected: usize },
    #[error("the error estimate refers to element index {0}, which is out of range")]
    EstimateOutOfRange(usize),
    #[error("invalid refinement target {0}: expected 0 < target <= 1")]
    InvalidTarget(f64),
    #[error("refinement level {0} is too large (maximum {1})")]
    TooManyLevels(usize, usize),
    #[error("node or element id overflow while refining")]
    IdOverflow,
    #[error("the refined model is invalid: {0}")]
    Model(#[from] ModelError),
}
