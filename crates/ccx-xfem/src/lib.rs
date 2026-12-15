//! `ccx-xfem` — extended finite element method support for the CalculiX Rust
//! port.
//!
//! Contents
//! --------
//!
//! * [`CrackSegment`], [`Crack`]: a straight-segment representation of a crack
//!   polyline, following the tangent/normal convention of
//!   `src/crackprop.f`.
//! * [`signed_distance`], [`level_sets`], [`LevelSet`]: robust nodal signed
//!   distance `phi` to the crack surface and front distance `psi`.
//! * [`XfemOptions`], [`enriched_nodes`], [`heaviside`], [`tip_functions`]:
//!   Heaviside and near-tip enrichment sets.
//! * [`stress_intensity`], [`j_integral`], [`PlaneKind`],
//!   [`DomainOptions`], [`domain_j_integral`],
//!   [`domain_stress_intensity`]: J-integral and interaction integral on an
//!   annular domain with a smooth weight `q`, and the resulting `K_I`/`K_II`.
//! * [`propagate`], [`CrackAngle`]: maximum hoop-stress / maximum energy
//!   release-rate propagation angles and the crack update.
//!
//! The equations and their sources are documented in each module.
//!
//! Limitations
//! -----------
//!
//! * A single crack is modelled.  A polyline is supported (all segments enter
//!   the signed distance), but only the last segment defines the crack front
//!   used for `K`, the J-integral and propagation.
//! * The J-integral and interaction integral are two-dimensional plane stress
//!   / plane strain evaluations; out-of-plane stress and strain components are
//!   ignored.
//! * Enrichment nodes are selected with a radius band around the crack, not
//!   from element connectivity (the contract does not provide a mesh).
//! * No contact enrichment (crack-face contact / friction) is modelled.
//! * The propagation angle uses the maximum hoop-stress or maximum energy
//!   release-rate criterion; CalculiX's Richard approximation is documented in
//!   [`propagate`] but not used.
#![forbid(unsafe_code)]

mod enrichment;
mod error;
mod geometry;
mod integral;
mod propagate;

pub use enrichment::{heaviside, tip_functions};
pub use error::XfemError;
pub use geometry::{
    Crack, CrackSegment, LevelSet, XfemOptions, enriched_nodes, level_sets, signed_distance,
};
pub use integral::{
    DomainOptions, PlaneKind, domain_j_integral, domain_stress_intensity, j_integral,
    stress_intensity,
};
pub use propagate::{CrackAngle, propagate};
