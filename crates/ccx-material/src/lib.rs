//! Constitutive models and Newton-Raphson driver for the CalculiX Rust port.
//!
//! The crate is a pure numerical constitutive library: it has no dependency on
//! element assembly or on the solver, so it can be unit tested at the material
//! point and integrated later.
//!
//! # Conventions
//!
//! All six-component tensors use the CalculiX order
//!
//! ```text
//! [xx, yy, zz, xy, xz, yz]
//! ```
//!
//! and strain vectors use **engineering** shear strains
//! (`gamma_xy = 2 e_xy`, ...), exactly like `ccx-fem::material`.  Stress
//! vectors store the physical shear stresses.  With this convention the
//! isotropic elastic matrix has `D[3][3] = D[4][4] = D[5][5] = mu`.
//!
//! # Models
//!
//! * [`LinearElastic`] — small-strain isotropic elasticity (`linel.f`).
//! * [`OrthotropicElastic`] — orthotropic, engineering-constants and fully
//!   anisotropic linear elasticity (`orthotropic.f`, `anisotropic.f`,
//!   `elastics.f`) with a Voigt rotation for `*ORIENTATION`.
//! * [`VonMises`] — small-strain J2 plasticity with radial return and
//!   tabulated hardening (`incplas_lin.f`).
//! * [`NeoHookean`] — compressible neo-Hookean hyperelasticity with Cauchy
//!   stress (`rubber.f`, `*HYPERELASTIC, NEOHOOKE`).
//! * [`newton_raphson`] — dense Newton solver with partial pivoting.
//!
//! # Internal state
//!
//! [`State`] is cloneable and evolves consistently: the caller passes the state
//! at the beginning of the increment and receives the updated state together
//! with the stress and consistent tangent.  Unloading is elastic and leaves the
//! accumulated plastic strain in place.

#![forbid(unsafe_code)]

mod error;
mod hyperelastic;
mod linear;
mod newton;
mod orthoplastic;
mod orthotropic;
mod plastic;
mod voigt;

pub use error::MaterialError;
pub use hyperelastic::NeoHookean;
pub use linear::LinearElastic;
pub use newton::{NewtonOptions, NewtonResult, newton_raphson};
pub use orthoplastic::{NortonParameters, OrthotropicVonMises};
pub use orthotropic::OrthotropicElastic;
pub use plastic::{Hardening, VonMises};
pub use voigt::{rotate_strain, rotate_stress, strain_transform, stress_transform};

use voigt::SHEAR_WEIGHT;

/// Six-component stress vector `[sxx, syy, szz, sxy, sxz, syz]`.
pub type Stress6 = [f64; 6];

/// Six-component strain vector `[exx, eyy, ezz, gxy, gxz, gyz]`.
///
/// The shear components are engineering shears (`gamma = 2 e`).
pub type Strain6 = [f64; 6];

/// Internal variables of the constitutive models.
///
/// For [`LinearElastic`] and [`NeoHookean`] the state is ignored and returned
/// unchanged.  For [`VonMises`] it carries the additive plastic strain, the
/// accumulated equivalent plastic strain and the back stress.  All six
/// components follow the crate convention (engineering shear).
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    /// Plastic strain tensor `epsilon^p` (engineering shear convention).
    pub plastic_strain: Strain6,
    /// Accumulated equivalent plastic strain `epsilon^peq`.
    pub equivalent_plastic_strain: f64,
    /// Kinematic back stress `alpha` (zero for isotropic hardening).
    pub back_stress: Stress6,
    /// Total time at the end of the last committed increment.
    ///
    /// Only rate-dependent models ([`OrthotropicVonMises`] with a Norton law)
    /// read this field; the rate-independent models leave it untouched.
    pub time: f64,
}

impl Default for State {
    fn default() -> Self {
        Self {
            plastic_strain: [0.0; 6],
            equivalent_plastic_strain: 0.0,
            back_stress: [0.0; 6],
            time: 0.0,
        }
    }
}

impl State {
    /// Create a virgin (elastic) state.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// `true` when no plastic deformation has been accumulated.
    #[must_use]
    pub fn is_elastic(&self) -> bool {
        self.equivalent_plastic_strain == 0.0
            && self.plastic_strain.iter().all(|v| *v == 0.0)
            && self.back_stress.iter().all(|v| *v == 0.0)
    }
}

/// A constitutive law evaluated at a material point.
///
/// `stress` receives the total (mechanical) strain at the end of the increment
/// and the state at the beginning of the increment.  It returns the stress,
/// the consistent tangent `d sigma / d epsilon` (`6 x 6`, engineering shear
/// convention) and the state at the end of the increment.
pub trait Constitutive {
    /// Stress, consistent tangent and updated state.
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State);

    /// Stress, consistent tangent and updated state for an increment of length
    /// `dt` ending at total time `time` (`ttime + time` in the Fortran).
    ///
    /// The default ignores both arguments, so rate-independent models keep
    /// their existing behaviour and call [`Constitutive::stress`].
    fn stress_increment(
        &self,
        strain: &Strain6,
        state: &State,
        dt: f64,
        time: f64,
    ) -> (Stress6, [[f64; 6]; 6], State) {
        let _ = (dt, time);
        self.stress(strain, state)
    }

    /// `true` for models whose input is a finite-strain measure (Green-Lagrange
    /// strain for [`NeoHookean`]).
    fn is_finite_strain(&self) -> bool {
        false
    }
}

/// Von Mises equivalent stress `sqrt(3/2 s : s)`.
#[must_use]
pub fn von_mises(stress: &Stress6) -> f64 {
    let s = voigt::deviatoric(stress);
    let mut norm2 = 0.0;
    for i in 0..6 {
        norm2 += SHEAR_WEIGHT[i] * s[i] * s[i];
    }
    (1.5 * norm2).sqrt()
}
