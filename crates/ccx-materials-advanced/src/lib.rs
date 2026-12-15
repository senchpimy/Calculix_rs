//! Advanced (rate-dependent, pressure-sensitive and damaged) material models
//! for the CalculiX Rust port.
//!
//! This crate is a pure material-point library: it does not depend on element
//! assembly or on the solver.  The caller supplies the total mechanical strain
//! at the end of an increment, the state at the beginning of the increment and
//! the time increment; it receives the stress, the consistent tangent
//! `d sigma / d epsilon` and a convergence flag.
//!
//! # Conventions
//!
//! Everything follows `ccx-fem::material` and `ccx-material`:
//!
//! * six-component order `[xx, yy, zz, xy, xz, yz]`;
//! * stress vectors hold the physical shear stresses;
//! * strain vectors hold **engineering** shears (`gamma_xy = 2 e_xy`), so the
//!   isotropic elastic matrix has `D[3][3] = D[4][4] = D[5][5] = mu`;
//! * tension is positive (as in all of CalculiX; the Mohr-Coulomb section of
//!   `doc/CalculiX.tex` uses the same sign convention);
//! * angles are given in **degrees**, as on the `*MOHR COULOMB` card.
//!
//! # Models and sources
//!
//! | Model | Source |
//! |---|---|
//! | [`NortonCreep`] | `src/incplas_lin.f` eq. (5.139) / `src/creeps.f` |
//! | [`GarofaloCreep`] | Garofalo hyperbolic-sine law, same radial-return structure as `src/incplas_lin.f` |
//! | [`LemaitreDamage`] | Lemaitre isotropic ductile damage, coupled to J2 plasticity |
//! | [`DruckerPrager`] | Drucker-Prager cone, parameters matched to Mohr-Coulomb |
//! | [`MohrCoulomb`] | `src/mohrcoulomb.f`, `doc/CalculiX.tex` §"Mohr-Coulomb plasticity" |
//! | [`ConcreteDamagedPlasticity`] | simplified model; CalculiX has no `concrete*.f` (see its docs) |
//! | [`AnisotropicElastic`] | `src/anisotropic.f`, `*ELASTIC,TYPE=ANISOTROPIC` |
//! | [`JohnsonCook`] | `src/umat_johnson_cook.f`, `src/ratedependents.f` |
//! | [`DamageInitiation`] / [`DamageState`] / [`DamageModel`] | `src/calcdamage.f`, `src/damageinitiations.f` |
//! | [`UserMaterialModel`] | `src/umat_main.f`, `src/umat_*.f` |
//!
//! # Solver hooks
//!
//! The nonlinear driver should construct the point model in this order
//! (`t` is the integration-point temperature, `orientation` the section
//! `*ORIENTATION`):
//!
//! 1. `material.mohr_coulomb` → [`MohrCoulomb::from_material`] (hardening
//!    curve included; currently the first temperature curve).
//! 2. `material.hyperelastic` with `OGDEN` → [`Ogden::from_material`]
//!    (first temperature row; isotropic, orientation ignored).
//! 3. `material.johnson_cook` → [`JohnsonCook::from_material`] then
//!    `.at_temperature(t)` (rate table and thermal softening depend on `t`).
//! 4. `material.user_material` → [`UserMaterialModel::from_material_with_orientation`]
//!    `(material, orientation)`; this applies `*ORIENTATION` to
//!    `SINGLE_CRYSTAL[_CREEP]`, `ELASTIC_FIBER` and anisotropic
//!    `LIN_EL_COROT`/`UNDO_NLGEOM_*`, and returns a precise error for external
//!    subroutines.  `SINGLE_CRYSTAL` additionally has
//!    [`SingleCrystal::with_orientation`].
//! 5. otherwise the existing `*ELASTIC`/`*PLASTIC`/`*CREEP` path
//!    (`OrthotropicVonMises`, `VonMises`, `NortonCreep`).
//!
//! `*RATE DEPENDENT` is read inside [`JohnsonCook::from_material`];
//! `*DAMAGE INITIATION` via [`DamageModel::from_material`].  `ANISO_CREEP`
//! remains an external `creep`/`ucreep` subroutine and is reported as such.
//!
//! # State handling
//!
//! [`AdvancedMaterial::update`] updates the state **only when it converges**.
//! On failure (internal iteration exhausted, singular local system or
//! non-finite input) the incoming state is left untouched, the returned
//! stress/tangent are the elastic predictor and the third tuple element is
//! `false`.  Models never panic on user data.
//!
//! [`MaterialState`] is deliberately generic: each model documents which
//! fields (and which slots of [`MaterialState::internal`]) it uses.
//! [`DamageState`] is the separate point state of the damage-initiation
//! criterion (it does not alter the stress field; see its documentation for
//! the element-removal hook of `calcdamage.f`).
//!
//! # Example
//!
//! ```
//! use ccx_materials_advanced::{AdvancedMaterial, MaterialState, NortonCreep};
//!
//! let material = NortonCreep::new(1.0e-12, 4.0, 0.0, 200_000.0, 0.3).unwrap();
//! let mut state = MaterialState::new();
//! let (stress, tangent, converged) =
//!     material.update(&[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &mut state, 1.0);
//! assert!(converged);
//! assert!(stress[0] > 0.0);
//! assert!(tangent[0][0] > 0.0);
//! ```

#![forbid(unsafe_code)]

mod aniso;
mod concrete;
mod cone;
mod creep;
mod damage;
mod damage_initiation;
mod drucker_prager;
mod error;
mod johnson_cook;
mod mohr_coulomb;
mod ogden;
mod single_crystal;
mod user_material;
pub mod voigt;

pub use aniso::AnisotropicElastic;
pub use concrete::ConcreteDamagedPlasticity;
pub use creep::{GarofaloCreep, NortonCreep};
pub use damage::LemaitreDamage;
pub use damage_initiation::{DamageInitiation, DamageModel, DamageState};
pub use drucker_prager::DruckerPrager;
pub use error::AdvancedError;
pub use johnson_cook::{JohnsonCook, RateDependence};
pub use mohr_coulomb::MohrCoulomb;
pub use ogden::Ogden;
pub use single_crystal::{CrystalSlipParameters, SingleCrystal, SingleCrystalCreep};
pub use user_material::{
    BiotLinearUserMaterial, CiarletUserMaterial, ElasticFiber, ElasticFiberUserMaterial,
    IdealGasUserMaterial, LinearUserMaterial, OneSidedKind, OneSidedUserMaterial,
    SingleCrystalParameters, UserMaterialModel, elastic_matrix_from_constants,
};
pub use voigt::numerical_tangent;

/// Six-component stress vector `[sxx, syy, szz, sxy, sxz, syz]`.
pub type Stress6 = [f64; 6];

/// Six-component strain vector `[exx, eyy, ezz, gxy, gxz, gyz]`.
///
/// The shear components are engineering shears (`gamma = 2 e`).
pub type Strain6 = [f64; 6];

/// Path-dependent internal state of an advanced material.
///
/// * `plastic_strain` / `eq_plastic` — [`DruckerPrager`], [`MohrCoulomb`],
///   [`LemaitreDamage`] and [`ConcreteDamagedPlasticity`].
/// * `creep_strain` — [`NortonCreep`] and [`GarofaloCreep`].
/// * `damage` — [`LemaitreDamage`] and [`ConcreteDamagedPlasticity`].
/// * `internal` — model-specific extra variables (documented on each model).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MaterialState {
    /// Plastic strain tensor (engineering shear convention).
    pub plastic_strain: Strain6,
    /// Accumulated equivalent plastic strain `epsilon_peq`.
    pub eq_plastic: f64,
    /// Creep strain tensor (engineering shear convention).
    pub creep_strain: Strain6,
    /// Isotropic damage variable `D` (0 = virgin, 1 = fully damaged).
    pub damage: f64,
    /// Model-specific internal variables.
    pub internal: Vec<f64>,
}

impl MaterialState {
    /// Create a virgin state.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// `true` when no irreversible deformation or damage is stored.
    #[must_use]
    pub fn is_virgin(&self) -> bool {
        self.plastic_strain.iter().all(|v| *v == 0.0)
            && self.eq_plastic == 0.0
            && self.creep_strain.iter().all(|v| *v == 0.0)
            && self.damage == 0.0
            && self.internal.iter().all(|v| *v == 0.0)
    }
}

/// A constitutive law evaluated at a material point.
pub trait AdvancedMaterial {
    /// Integrate one increment.
    ///
    /// `strain` is the total mechanical strain at the end of the increment,
    /// `state` the state at the beginning of the increment and `dt` the time
    /// increment (used only by the creep models; negative or non-finite values
    /// are treated as no creep).
    ///
    /// Returns `(stress, d(stress)/d(strain), converged)`.  The tangent is
    /// written for engineering shear strains.  On `converged == false` the
    /// state is not modified.
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool);

    /// `true` when the model expects a finite-strain measure.  All models in
    /// this crate are small-strain (Lagrange) models, so the default is
    /// `false`.
    fn is_finite_strain(&self) -> bool {
        false
    }

    /// `true` when the stored damage has reached the failure threshold.
    ///
    /// Only [`LemaitreDamage`] and [`ConcreteDamagedPlasticity`] override this.
    fn is_failed(&self, _state: &MaterialState) -> bool {
        false
    }

    /// Short model name, used in diagnostics.
    fn name(&self) -> &'static str {
        "advanced"
    }
}

/// Read `internal[index]`, defaulting to zero.
pub(crate) fn internal_get(state: &MaterialState, index: usize) -> f64 {
    state.internal.get(index).copied().unwrap_or(0.0)
}

/// Write `internal[index]`, growing the vector when needed.
pub(crate) fn internal_set(state: &mut MaterialState, index: usize, value: f64) {
    if state.internal.len() <= index {
        state.internal.resize(index + 1, 0.0);
    }
    state.internal[index] = value;
}

/// Common validation of `E` and `nu`.
pub(crate) fn validate_isotropic(young: f64, poisson: f64) -> Result<(), AdvancedError> {
    if !young.is_finite() || young <= 0.0 {
        return Err(AdvancedError::InvalidParameter {
            name: "young",
            value: young,
            reason: "must be finite and strictly positive",
        });
    }
    if !poisson.is_finite() || poisson <= -1.0 || poisson >= 0.5 {
        return Err(AdvancedError::InvalidParameter {
            name: "poisson",
            value: poisson,
            reason: "must be finite and satisfy -1 < nu < 0.5",
        });
    }
    Ok(())
}

/// Validate an angle in degrees restricted to `[lower, upper)`.
pub(crate) fn validate_angle(
    name: &'static str,
    degrees: f64,
    lower: f64,
    upper: f64,
) -> Result<f64, AdvancedError> {
    if !degrees.is_finite() || degrees < lower || degrees >= upper {
        return Err(AdvancedError::InvalidParameter {
            name,
            value: degrees,
            reason: "angle in degrees outside its admissible range",
        });
    }
    Ok(degrees.to_radians())
}
