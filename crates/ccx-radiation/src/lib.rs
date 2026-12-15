//! `ccx-radiation` — cavity radiation for the CalculiX Rust port.
//!
//! The crate implements the grey-diffuse cavity radiation subsystem of
//! CalculiX: view factors between surface patches, the radiosity system and
//! the net radiative heat rates.
//!
//! # Physical model and conventions
//!
//! CalculiX assumes **diffuse** (direction independent) and **grey**
//! (wavelength independent) radiation (`doc/CalculiX.tex`, "Radiative heat
//! flux").  A surface patch `i` with emissivity `eps_i` in `(0, 1]` and
//! absolute temperature `T_i` emits `eps_i * sigma * T_i^4`.  The radiosity
//! `J_i` (outgoing flux, W/m²) satisfies
//!
//! ```text
//! J_i = eps_i sigma T_i^4 + (1 - eps_i) sum_j F_ij J_j
//! ```
//!
//! or, in matrix form,
//!
//! ```text
//! (I - (1 - eps) F) J = eps sigma T^4 .
//! ```
//!
//! The net heat rate leaving patch `i` is `Q_i = A_i (J_i - sum_j F_ij J_j)`
//! (see [`radiosity`] and `../src/radresult.f`).
//!
//! # View factors
//!
//! [`view_factors`] computes `F_ij` with a deterministic Monte Carlo
//! estimator (explicit seed, cosine-weighted hemisphere sampling, opaque
//! visibility test) and analytic closed forms for two congruent parallel
//! rectangles.  The area-weighted factors are symmetrised so that
//! `A_i F_ij = A_j F_ji`, and a closed cavity is scaled to `sum_j F_ij = 1`.
//! See [`view_factors`] and [`view_factors_monte_carlo`] for the exact
//! semantics of open versus closed geometries.
//!
//! # Physical constants (`physcon`)
//!
//! `../src/physicalconstantss.f` reads `physcon(1)` (absolute zero in the
//! user's temperature scale) and `physcon(2)` (Stefan-Boltzmann constant)
//! from `*PHYSICAL CONSTANTS`.  `radmatrix.f` converts a user temperature to
//! kelvin with `T_abs = T_user - physcon(1)` and uses
//!
//! ```text
//! bcr = physcon(2) * (eps * T_abs^4 + (1 - eps) * fenv * T_env_abs^4)
//! ```
//!
//! The documentation (`doc/CalculiX.tex`, §"*RADIATE") quotes
//! `sigma = 5.67e-8 W m^-2 K^-4`; the reference decks (`oneel8ra.inp`,
//! `furnace.inp`) pass `STEFAN BOLTZMANN=5.669E-8` explicitly.  CalculiX has
//! no built-in default: the value is always taken from the deck.  This crate
//! exposes [`STEFAN_BOLTZMANN_SI`] and [`PhysicalConstants`] for convenience,
//! but every function takes `sigma` as an argument so the deck value is
//! reproduced exactly (`5.669e-8` for the reference decks).
//!
//! # Deviations from the original
//!
//! * CalculiX samples a `1280 x 1280` direction grid per triangle, whereas
//!   this crate uses a seeded Monte Carlo estimator.  The estimator is
//!   unbiased and its error decreases as `1/sqrt(samples)`.  Analytic results
//!   for two parallel rectangles are reproduced exactly.
//! * CalculiX integrates exactly over the *target* triangle (Ashdown's
//!   formula, `calcview.f`) and uses one point on the base triangle; this
//!   crate traces rays against the triangulated patches, which converges to
//!   the same view factor integral.
//! * CalculiX groups equal cavity labels (`R1`, `R2`, ...) and only couples
//!   patches of the same cavity (`mastructrad.c`).  The Rust API operates on a
//!   flat list of patches, so the caller is expected to call it once per
//!   cavity.
//! * Open geometries lose energy to a black environment at `0 K`; CalculiX
//!   optionally uses the `*RADIATE` sink temperature via `fenv`
//!   (`radmatrix.f`).  For closed cavities the two formulations coincide.

#![forbid(unsafe_code)]

mod error;
mod face;
mod geometry;
mod rng;
mod solve;
mod view;

pub use error::RadiationError;
pub use face::face_vertices;
pub use solve::{radiosity, solve_enclosure};
pub use view::{check_reciprocity, view_factors, view_factors_monte_carlo};

use geometry::PatchGeometry;

/// Stefan-Boltzmann constant quoted by `doc/CalculiX.tex` in SI units
/// (W m^-2 K^-4).
pub const STEFAN_BOLTZMANN_SI: f64 = 5.67e-8;

/// Absolute zero in degrees Celsius (`physcon(1)` of the reference decks).
pub const ABSOLUTE_ZERO_CELSIUS: f64 = -273.15;

/// The two physical constants used by the radiation subsystem.
///
/// Mirrors `physcon(1)` and `physcon(2)` of `../src/physicalconstantss.f`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhysicalConstants {
    /// Absolute zero in the user's temperature scale (`physcon(1)`).
    pub absolute_zero: f64,
    /// Stefan-Boltzmann constant (`physcon(2)`).
    pub stefan_boltzmann: f64,
}

impl PhysicalConstants {
    /// SI values: `absolute_zero = -273.15`, `sigma = 5.67e-8`.
    ///
    /// The reference decks use `5.669e-8` instead; pass
    /// [`PhysicalConstants::SI`] only when the deck does not define the
    /// constant (which CalculiX would reject for `*RADIATE`).
    pub const SI: Self = Self {
        absolute_zero: ABSOLUTE_ZERO_CELSIUS,
        stefan_boltzmann: STEFAN_BOLTZMANN_SI,
    };

    /// `T_abs = T_user - absolute_zero`, as in `radmatrix.f`
    /// (`tarea = ... - physcon(1)`).
    pub fn absolute_temperature(&self, user_temperature: f64) -> f64 {
        user_temperature - self.absolute_zero
    }

    /// Inverse of [`Self::absolute_temperature`], as in `radresult.f`
    /// (`xloadact = T_abs + physcon(1)`).
    pub fn user_temperature(&self, absolute_temperature: f64) -> f64 {
        absolute_temperature + self.absolute_zero
    }
}

impl Default for PhysicalConstants {
    fn default() -> Self {
        Self::SI
    }
}

/// A planar radiating surface patch.
///
/// * `nodes` are external (deck) node labels; they are only used for
///   identification and may be empty, otherwise they must have the same
///   length as `coords`.
/// * `coords` are the patch vertices in deck order.  The polygon must be
///   planar and convex (element faces are; a warped face has to be split).
///   The normal follows the right-hand rule of that order (`geomview.f`) and
///   defines the emitting side.
/// * `emissivity` must be in `(0, 1]`: `1` is a black body, `0` a perfect
///   mirror.
/// * `temperature` is the **absolute** temperature in kelvin.  CalculiX
///   stores temperatures in the user's scale and converts with
///   `T_abs = T_user - physcon(1)`; use
///   [`PhysicalConstants::absolute_temperature`] for deck data.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfacePatch {
    /// External node labels of the vertices (may be empty).
    pub nodes: Vec<usize>,
    /// Vertex coordinates, in the same order as `nodes`.
    pub coords: Vec<[f64; 3]>,
    /// Emissivity in `(0, 1]`.
    pub emissivity: f64,
    /// Absolute temperature in kelvin.
    pub temperature: f64,
}

impl SurfacePatch {
    /// Convenience constructor without node labels.
    pub fn new(coords: Vec<[f64; 3]>, emissivity: f64, temperature: f64) -> Self {
        Self {
            nodes: Vec::new(),
            coords,
            emissivity,
            temperature,
        }
    }

    /// Surface area of the (planar) patch.
    pub fn area(&self) -> Result<f64, RadiationError> {
        Ok(PatchGeometry::new(0, &self.coords)?.area)
    }

    /// Area centroid of the patch.
    pub fn centroid(&self) -> Result<[f64; 3], RadiationError> {
        Ok(PatchGeometry::new(0, &self.coords)?.centroid)
    }

    /// Unit normal defined by the vertex order (emitting side).
    pub fn normal(&self) -> Result<[f64; 3], RadiationError> {
        Ok(PatchGeometry::new(0, &self.coords)?.normal)
    }
}

/// Options of the view factor estimator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ViewFactorOptions {
    /// Number of rays traced per patch (`>= 1`).
    pub samples: usize,
    /// Seed of the deterministic pseudo random number generator.
    pub seed: u64,
    /// View factors below this value are set to zero.
    pub min_factor: f64,
}

impl Default for ViewFactorOptions {
    fn default() -> Self {
        Self {
            samples: 100_000,
            seed: 0,
            min_factor: 0.0,
        }
    }
}

/// Validates the thermal data of a patch.  Used by all public entry points so
/// that invalid input is reported uniformly.
pub(crate) fn validate_surface_patch(
    patch: &SurfacePatch,
    index: usize,
) -> Result<(), RadiationError> {
    if !patch.nodes.is_empty() && patch.nodes.len() != patch.coords.len() {
        return Err(RadiationError::NodeCountMismatch {
            patch: index,
            nodes: patch.nodes.len(),
            coords: patch.coords.len(),
        });
    }
    if !patch.emissivity.is_finite() || patch.emissivity <= 0.0 || patch.emissivity > 1.0 {
        return Err(RadiationError::InvalidEmissivity {
            patch: index,
            value: patch.emissivity,
        });
    }
    if !patch.temperature.is_finite() || patch.temperature < 0.0 {
        return Err(RadiationError::InvalidTemperature {
            patch: index,
            value: patch.temperature,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_constants_roundtrip() {
        let constants = PhysicalConstants::SI;
        let kelvin = constants.absolute_temperature(-12.0);
        assert!((kelvin - 261.15).abs() < 1e-12);
        assert!((constants.user_temperature(kelvin) + 12.0).abs() < 1e-12);
    }

    #[test]
    fn patch_geometry_accessors() {
        let patch = SurfacePatch::new(
            vec![
                [0.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            0.8,
            500.0,
        );
        assert!((patch.area().unwrap() - 2.0).abs() < 1e-14);
        assert!((patch.centroid().unwrap()[0] - 1.0).abs() < 1e-14);
        assert_eq!(patch.normal().unwrap(), [0.0, 0.0, 1.0]);
    }

    #[test]
    fn default_options_are_sane() {
        let opts = ViewFactorOptions::default();
        assert!(opts.samples > 0);
        assert!(opts.min_factor >= 0.0);
    }
}
