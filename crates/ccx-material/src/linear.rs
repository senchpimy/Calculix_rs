//! Isotropic linear elasticity (small strains).
//!
//! Reproduces `linel.f` (`kode = 2`, mechanically isotropic) and
//! `ccx-fem::material::d6`: six-component ordering `[xx, yy, zz, xy, xz, yz]`
//! with engineering shear strains.

use crate::error::MaterialError;
use crate::voigt::{isotropic_d6, mat_vec};
use crate::{Constitutive, State, Strain6, Stress6};

/// Isotropic linear elastic material.
///
/// The default `struct` literal is allowed (all fields are public), but
/// [`LinearElastic::new`] is the validating constructor.  An invalid material
/// built by hand is not rejected by [`Constitutive::stress`], which is
/// infallible by contract; it will simply produce non-physical numbers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearElastic {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
}

impl LinearElastic {
    /// Validate and create an isotropic elastic material.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidParameter`] when `E <= 0`, when `nu` is
    /// outside `(-1, 0.5)` or when either value is not finite.  The admissible
    /// range is the one used by `ccx-fem::material::elastic_params`.
    pub fn new(young: f64, poisson: f64) -> Result<Self, MaterialError> {
        validate_isotropic(young, poisson)?;
        Ok(Self { young, poisson })
    }

    /// Lamé parameters `(lambda, mu)`.
    #[must_use]
    pub fn lame(&self) -> (f64, f64) {
        let lambda =
            self.young * self.poisson / ((1.0 + self.poisson) * (1.0 - 2.0 * self.poisson));
        let mu = self.young / (2.0 * (1.0 + self.poisson));
        (lambda, mu)
    }

    /// Engineering strain elasticity matrix `D` (6x6).
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        let (lambda, mu) = self.lame();
        isotropic_d6(lambda, mu)
    }
}

impl Constitutive for LinearElastic {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State) {
        let d = self.d_matrix();
        (mat_vec(&d, strain), d, state.clone())
    }
}

/// Shared validation for isotropic elastic constants.
pub(crate) fn validate_isotropic(young: f64, poisson: f64) -> Result<(), MaterialError> {
    if !young.is_finite() || young <= 0.0 {
        return Err(MaterialError::invalid(
            "young",
            young,
            "must be finite and strictly positive",
        ));
    }
    if !poisson.is_finite() || poisson <= -1.0 || poisson >= 0.5 {
        return Err(MaterialError::invalid(
            "poisson",
            poisson,
            "must be finite and satisfy -1 < nu < 0.5",
        ));
    }
    Ok(())
}
