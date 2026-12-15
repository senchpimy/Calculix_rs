//! Design variables and design responses.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/objectives.f`, `src/constraint.f` — reading of `*OBJECTIVE` and
//!   `*CONSTRAINT`; only one objective is allowed and constraints are `LE`
//!   (smaller than or equal) or `GE` (larger than or equal) inequalities on a
//!   design response.
//! * `src/objective_disp.f`, `src/objective_disp_tot.f` — `ALL-DISP`,
//!   `X-DISP`, `Y-DISP`, `Z-DISP`: the square root of the sum of the squared
//!   displacement components of a node set.
//! * `src/objective_stress.f`, `src/objective_stress_se.f`,
//!   `src/objective_peeq.f`, `src/calcstress.f` — the
//!   Kreisselmeier-Steinhauser (KS) approximation of the maximum response:
//!   `f = ln(sum exp(rho * sigma_i / sigma_ref)) / rho`.
//! * `src/objective_mass_dx.f`, `src/objective_shapeener_tot.f`,
//!   `src/objective_freq.f` — mass, strain energy and eigenvalue responses.
//! * `doc/CalculiX.tex`, subsections `*DESIGN VARIABLES`,
//!   `*DESIGN RESPONSE` and `*CONSTRAINT`.
//!
//! CalculiX distinguishes two kinds of design variables: `COORDINATE` (a
//! surface node is moved along the local normal) and `ORIENTATION` (the
//! material orientation of an element is varied).  The Rust API keeps those
//! two plus a scalar `Thickness` kind, which is the natural design variable of
//! the section-thickness optimisations described in the manual.  The
//! evaluation of the finite-element responses (mass, strain energy, ...) is
//! intentionally left to the integration layer; this module only provides the
//! definitions, validation and the response kernels that are independent of
//! the mesh.

use crate::error::OptError;
use crate::sensitivity::{principal_stresses, von_mises};

/// Kind of a design variable.
///
/// Mirrors `TYPE=COORDINATE`/`TYPE=ORIENTATION` on `*DESIGN VARIABLES` and
/// adds the scalar section-size kind used by the optimisation examples in the
/// manual.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DesignKind {
    /// Nodal coordinate moved along the local surface normal
    /// (`*DESIGN VARIABLES, TYPE=COORDINATE`).
    Coordinate,
    /// Material orientation angle in an anisotropic material
    /// (`*DESIGN VARIABLES, TYPE=ORIENTATION`).
    Orientation,
    /// Scalar section size (thickness), moved between its lower and upper
    /// bounds.  This kind is an extension for the integration layer; it is not
    /// a current CalculiX `*DESIGN VARIABLES` type.
    Thickness,
}

impl DesignKind {
    /// `true` for orientation variables, for which `dG/ds` contains no direct
    /// geometric term (manual, sensitivity section).
    pub fn is_orientation(self) -> bool {
        matches!(self, Self::Orientation)
    }
}

/// A single design variable.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignVariable {
    pub name: String,
    pub kind: DesignKind,
    pub value: f64,
    pub lower: f64,
    pub upper: f64,
}

impl DesignVariable {
    /// Creates a design variable and validates it.
    pub fn new(
        name: impl Into<String>,
        kind: DesignKind,
        value: f64,
        lower: f64,
        upper: f64,
    ) -> Result<Self, OptError> {
        let variable = Self {
            name: name.into(),
            kind,
            value,
            lower,
            upper,
        };
        variable.validate()?;
        Ok(variable)
    }

    /// Validates the bounds and the current value.
    ///
    /// CalculiX requires a lower and an upper bound for every design variable
    /// (`*DESIGN VARIABLES`); degenerate (equal) bounds are allowed and freeze
    /// the variable.
    pub fn validate(&self) -> Result<(), OptError> {
        if !self.lower.is_finite() || !self.upper.is_finite() || self.lower > self.upper {
            return Err(OptError::InvalidBounds {
                index: 0,
                name: self.name.clone(),
                lower: self.lower,
                upper: self.upper,
            });
        }
        if !self.value.is_finite() {
            return Err(OptError::NonFiniteVariable {
                index: 0,
                name: self.name.clone(),
            });
        }
        if self.value < self.lower || self.value > self.upper {
            return Err(OptError::StartOutsideBounds {
                index: 0,
                name: self.name.clone(),
                value: self.value,
                lower: self.lower,
                upper: self.upper,
            });
        }
        Ok(())
    }

    /// Width of the admissible interval.
    pub fn range(&self) -> f64 {
        self.upper - self.lower
    }
}

/// Displacement component used by the `*-DISP` design responses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DisplacementComponent {
    /// All three components (`ALL-DISP`).
    All,
    /// x component (`X-DISP`).
    X,
    /// y component (`Y-DISP`).
    Y,
    /// z component (`Z-DISP`).
    Z,
}

/// Design response function.
///
/// The variants follow the list of functions admitted by `*DESIGN RESPONSE`
/// in the CalculiX manual for `TYPE=COORDINATE`.  `rho` and `reference` are
/// the two Kreisselmeier-Steinhauser parameters (the manual's `rho` and
/// `sigma_bar`); CalculiX stores them as fields 41-60 and 61-80 of the
/// `*DESIGN RESPONSE` data line (`objective_stress.f`,
/// `objective_peeq.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ResponseKind {
    /// Total mass (`MASS`).
    Mass,
    /// Internal (strain) energy (`STRAIN ENERGY`).
    StrainEnergy,
    /// Square root of the summed squared displacements of a node set.
    Displacement(DisplacementComponent),
    /// Eigenvalue response (`EIGENFREQUENCY`; CalculiX reports eigenvalues,
    /// i.e. the square of the eigenfrequency).
    EigenFrequency,
    /// Green-function response (`GREEN`; requires a preceding `*GREEN` step
    /// and is only available for `TYPE=ORIENTATION` design variables, see
    /// `sensi_orien.c` and `doc/CalculiX.tex`).
    Green,
    /// KS approximation of the maximum von Mises stress (`MISESSTRESS`).
    MisesStress { rho: f64, reference: f64 },
    /// KS approximation of the maximum highest principal stress
    /// (`PS1STRESS`; `reference` must be positive).
    Ps1Stress { rho: f64, reference: f64 },
    /// KS approximation of the minimum lowest principal stress
    /// (`PS3STRESS`; `reference` must be negative).
    Ps3Stress { rho: f64, reference: f64 },
    /// KS approximation of the maximum von Mises modal stress
    /// (`MODALSTRESS`).
    ModalStress { rho: f64, reference: f64 },
    /// KS approximation of the maximum equivalent plastic strain
    /// (`EQUIVALENT PLASTIC STRAIN`).
    EquivalentPlasticStrain { rho: f64, reference: f64 },
}

impl ResponseKind {
    /// `true` if the response is evaluated from a nodal stress tensor.
    pub fn is_stress_response(self) -> bool {
        matches!(
            self,
            Self::MisesStress { .. }
                | Self::Ps1Stress { .. }
                | Self::Ps3Stress { .. }
                | Self::ModalStress { .. }
        )
    }

    /// Kreisselmeier-Steinhauser `(rho, reference)` of a KS response.
    pub fn ks_parameters(self) -> Option<(f64, f64)> {
        match self {
            Self::MisesStress { rho, reference }
            | Self::Ps1Stress { rho, reference }
            | Self::Ps3Stress { rho, reference }
            | Self::ModalStress { rho, reference }
            | Self::EquivalentPlasticStrain { rho, reference } => Some((rho, reference)),
            _ => None,
        }
    }

    /// `true` if the response is a Kreisselmeier-Steinhauser approximation.
    pub fn is_ks(self) -> bool {
        matches!(
            self,
            Self::MisesStress { .. }
                | Self::Ps1Stress { .. }
                | Self::Ps3Stress { .. }
                | Self::ModalStress { .. }
                | Self::EquivalentPlasticStrain { .. }
        )
    }

    /// `true` if the response is admitted by `*DESIGN RESPONSE` for
    /// `TYPE=ORIENTATION` design variables (`designresponses.f` and the
    /// manual): `ALL-DISP`, `EIGENFREQUENCY`, `GREEN`, `MASS`,
    /// `STRAINENERGY` and `MISESSTRESS`.
    pub fn supports_orientation(self) -> bool {
        matches!(
            self,
            Self::Mass
                | Self::StrainEnergy
                | Self::Displacement(DisplacementComponent::All)
                | Self::EigenFrequency
                | Self::Green
                | Self::MisesStress { .. }
        )
    }

    /// Validates a response for an orientation-variable sensitivity step.
    ///
    /// In CalculiX the orientation responses `MISESSTRESS` and the
    /// displacement norm are evaluated without the Kreisselmeier-Steinhauser
    /// approximation (all nodal values are written, `frd_sen.c`); a KS
    /// response is still accepted by the numerical kernel, but the deck
    /// response list must be one of [`Self::supports_orientation`].
    pub fn validate_orientation(&self) -> Result<(), OptError> {
        if !self.supports_orientation() {
            return Err(OptError::Message(
                "this design response is not available for TYPE=ORIENTATION design variables"
                    .into(),
            ));
        }
        self.validate()
    }

    /// Validates the KS parameters, following `objective_stress.f` and the
    /// manual: `rho > 0`, the reference must be non-zero, positive for maxima
    /// and negative for the `PS3STRESS` minimum.
    pub fn validate(&self) -> Result<(), OptError> {
        let (rho, reference, negative_reference) = match *self {
            Self::MisesStress { rho, reference }
            | Self::Ps1Stress { rho, reference }
            | Self::ModalStress { rho, reference }
            | Self::EquivalentPlasticStrain { rho, reference } => (rho, reference, false),
            Self::Ps3Stress { rho, reference } => (rho, reference, true),
            _ => return Ok(()),
        };
        if !rho.is_finite() || rho <= 0.0 {
            return Err(OptError::InvalidKsParameters {
                rho,
                reference,
                reason: "rho must be finite and positive",
            });
        }
        if !reference.is_finite() || reference == 0.0 {
            return Err(OptError::InvalidKsParameters {
                rho,
                reference,
                reason: "reference must be finite and non-zero",
            });
        }
        if negative_reference && reference > 0.0 {
            return Err(OptError::InvalidKsParameters {
                rho,
                reference,
                reason: "PS3STRESS requires a negative reference",
            });
        }
        if !negative_reference
            && matches!(
                self,
                Self::MisesStress { .. }
                    | Self::Ps1Stress { .. }
                    | Self::ModalStress { .. }
                    | Self::EquivalentPlasticStrain { .. }
            )
            && reference < 0.0
        {
            return Err(OptError::InvalidKsParameters {
                rho,
                reference,
                reason: "the reference stress must be positive",
            });
        }
        Ok(())
    }

    /// Validates the KS parameters for `TYPE=COORDINATE` design variables.
    ///
    /// `designresponses.f` additionally requires `rho >= 1` for coordinate
    /// variables (the mathematical KS formula only needs `rho > 0`, which
    /// [`Self::validate`] enforces).  This method is the input-deck check.
    pub fn validate_coordinate(&self) -> Result<(), OptError> {
        self.validate()?;
        if let Self::MisesStress { rho, reference }
        | Self::Ps1Stress { rho, reference }
        | Self::Ps3Stress { rho, reference }
        | Self::ModalStress { rho, reference }
        | Self::EquivalentPlasticStrain { rho, reference } = *self
            && rho < 1.0
        {
            return Err(OptError::InvalidKsParameters {
                rho,
                reference,
                reason: "designresponses.f requires rho >= 1 for coordinate variables",
            });
        }
        Ok(())
    }

    /// Evaluates the response measure for one stress tensor `[sxx, syy, szz,
    /// sxy, syz, szx]` (Mises/PS1/PS3 and their modal variant).
    ///
    /// This is the per-node value passed to the KS sum in
    /// `objective_stress.f`; it is *not* the KS response itself.  For the
    /// displacement, mass, energy and plastic-strain variants the caller
    /// supplies the quantity directly (see [`DesignResponse::value`]).
    pub fn stress_measure(&self, stress: &[f64; 6]) -> Result<f64, OptError> {
        match *self {
            Self::MisesStress { .. } | Self::ModalStress { .. } => von_mises(stress),
            Self::Ps1Stress { .. } => Ok(principal_stresses(stress)?[0]),
            Self::Ps3Stress { .. } => Ok(principal_stresses(stress)?[2]),
            _ => Err(OptError::Message(
                "the response is not a stress response".into(),
            )),
        }
    }
}

/// A design response value together with its optional constraint target.
///
/// `target` is the admissible bound when the response is used as an `LE`
/// constraint (`value <= target`).  For `GE` constraints the caller negates
/// both sides, exactly as `feasibledirection` does after reading
/// `*CONSTRAINT`.  `None` means "used as the objective".
#[derive(Debug, Clone, PartialEq)]
pub struct DesignResponse {
    pub kind: ResponseKind,
    pub value: f64,
    pub target: Option<f64>,
}

impl DesignResponse {
    /// Creates a response without a constraint target.
    pub fn new(kind: ResponseKind, value: f64) -> Result<Self, OptError> {
        let response = Self {
            kind,
            value,
            target: None,
        };
        response.validate()?;
        Ok(response)
    }

    /// Adds (or replaces) the constraint target.
    pub fn with_target(mut self, target: f64) -> Result<Self, OptError> {
        if !target.is_finite() {
            return Err(OptError::NonFinite("constraint target"));
        }
        self.target = Some(target);
        self.validate()?;
        Ok(self)
    }

    /// Validates the finite value, the KS parameters and the target.
    pub fn validate(&self) -> Result<(), OptError> {
        if !self.value.is_finite() {
            return Err(OptError::NonFinite("design response value"));
        }
        if let Some(target) = self.target
            && !target.is_finite()
        {
            return Err(OptError::NonFinite("constraint target"));
        }
        self.kind.validate()
    }

    /// Constraint violation of an `LE` constraint with a small tolerance.
    ///
    /// Returns `0` when `value <= target + tolerance`, otherwise
    /// `value - target - tolerance`.  Responses without a target are never
    /// violated.
    pub fn violation(&self, tolerance: f64) -> f64 {
        match self.target {
            Some(target) => (self.value - target - tolerance).max(0.0),
            None => 0.0,
        }
    }

    /// `true` if the `LE` constraint is satisfied within `tolerance`.
    pub fn is_satisfied(&self, tolerance: f64) -> bool {
        self.violation(tolerance) == 0.0
    }
}

/// `ALL-DISP`/`X-DISP`/`Y-DISP`/`Z-DISP` response.
///
/// Reproduces `objective_disp.f`: sum the squares of the requested
/// displacement components over all nodes and take the square root.  The
/// input is one `[ux, uy, uz]` triple per node.
pub fn displacement_norm(
    displacements: &[[f64; 3]],
    component: DisplacementComponent,
) -> Result<f64, OptError> {
    let mut sum = 0.0;
    for u in displacements {
        match component {
            DisplacementComponent::All => {
                sum += u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            }
            DisplacementComponent::X => sum += u[0] * u[0],
            DisplacementComponent::Y => sum += u[1] * u[1],
            DisplacementComponent::Z => sum += u[2] * u[2],
        }
    }
    let value = sum.sqrt();
    if !value.is_finite() {
        return Err(OptError::NonFinite("displacement norm"));
    }
    Ok(value)
}

/// Total mass response.
///
/// Reproduces the accumulation in `objective_mass_dx.f`:
/// `m = sum_e rho_e V_e`.  The integration layer supplies the element
/// densities and volumes; this helper is mesh-independent.
pub fn total_mass(density: f64, volumes: &[f64]) -> Result<f64, OptError> {
    if !density.is_finite() || density < 0.0 {
        return Err(OptError::NonFinite("density"));
    }
    let mut mass = 0.0;
    for &volume in volumes {
        if !volume.is_finite() || volume < 0.0 {
            return Err(OptError::NonFinite("element volume"));
        }
        mass += density * volume;
    }
    if !mass.is_finite() {
        return Err(OptError::NonFinite("mass response"));
    }
    Ok(mass)
}

/// Kreisselmeier-Steinhauser maximum/minimum approximation.
///
/// Implements the formula from `objective_stress.f` and the manual:
///
/// ```text
/// f = (1/rho) * ln( sum_i exp(rho * x_i / x_ref) )
/// ```
///
/// The Fortran routine aborts when `rho*x_i/x_ref > 600` (the exponential of
/// a larger argument exceeds the representable range on the reference
/// platform); the translated routine returns [`OptError::KsOverflow`]
/// instead.  A negative `reference` turns the approximation into a smooth
/// minimum, which is how `PS3STRESS` is evaluated (manual: the target stress
/// for `PS3STRESS` must be negative).
pub fn kreisselmeier_steinhauser(
    values: &[f64],
    rho: f64,
    reference: f64,
) -> Result<f64, OptError> {
    if values.is_empty() {
        return Err(OptError::Empty("Kreisselmeier-Steinhauser values"));
    }
    if !rho.is_finite() || rho <= 0.0 {
        return Err(OptError::InvalidKsParameters {
            rho,
            reference,
            reason: "rho must be finite and positive",
        });
    }
    if !reference.is_finite() || reference == 0.0 {
        return Err(OptError::InvalidKsParameters {
            rho,
            reference,
            reason: "reference must be finite and non-zero",
        });
    }

    let mut sum = 0.0;
    for &value in values {
        if !value.is_finite() {
            return Err(OptError::NonFinite("Kreisselmeier-Steinhauser value"));
        }
        let argument = rho * value / reference;
        if argument > 600.0 {
            return Err(OptError::KsOverflow(argument));
        }
        sum += argument.exp();
    }
    let value = sum.ln() / rho;
    if !value.is_finite() {
        return Err(OptError::NonFinite("Kreisselmeier-Steinhauser response"));
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinate_responses_require_rho_at_least_one() {
        let kind = ResponseKind::MisesStress {
            rho: 0.5,
            reference: 100.0,
        };
        assert!(kind.validate().is_ok());
        assert!(matches!(
            kind.validate_coordinate(),
            Err(OptError::InvalidKsParameters { .. })
        ));
        let kind = ResponseKind::Ps3Stress {
            rho: 10.0,
            reference: -150.0,
        };
        assert!(kind.validate_coordinate().is_ok());
        assert!(kind.is_stress_response());
        assert_eq!(kind.ks_parameters(), Some((10.0, -150.0)));
        assert!(!ResponseKind::Mass.is_stress_response());
        assert_eq!(ResponseKind::Mass.ks_parameters(), None);
    }

    #[test]
    fn orientation_responses_follow_designresponses_f() {
        assert!(ResponseKind::Green.supports_orientation());
        assert!(ResponseKind::Displacement(DisplacementComponent::All).supports_orientation());
        assert!(!ResponseKind::Displacement(DisplacementComponent::X).supports_orientation());
        assert!(
            !ResponseKind::Ps1Stress {
                rho: 10.0,
                reference: 100.0,
            }
            .supports_orientation()
        );
        assert!(ResponseKind::Green.validate_orientation().is_ok());
        assert!(
            ResponseKind::Displacement(DisplacementComponent::Z)
                .validate_orientation()
                .is_err()
        );
    }

    #[test]
    fn design_variable_rejects_bad_bounds() {
        let err = DesignVariable::new("t", DesignKind::Thickness, 1.0, 2.0, 1.0).unwrap_err();
        assert!(matches!(err, OptError::InvalidBounds { .. }));

        let err = DesignVariable::new("t", DesignKind::Thickness, 3.0, 0.0, 1.0).unwrap_err();
        assert!(matches!(err, OptError::StartOutsideBounds { .. }));
    }

    #[test]
    fn displacement_norm_matches_objective_disp() {
        let u = [[3.0, 0.0, 4.0], [0.0, 0.0, 0.0]];
        assert!((displacement_norm(&u, DisplacementComponent::All).unwrap() - 5.0).abs() < 1e-14);
        assert!((displacement_norm(&u, DisplacementComponent::X).unwrap() - 3.0).abs() < 1e-14);
        assert!((displacement_norm(&u, DisplacementComponent::Z).unwrap() - 4.0).abs() < 1e-14);
        assert!(displacement_norm(&u, DisplacementComponent::Y).unwrap() == 0.0);
    }

    #[test]
    fn ks_approximation_of_constant_field_is_exact() {
        // sum_i exp(rho*c/xref) = n*exp(rho*c/xref), hence
        // ln(sum)/rho = c/xref + ln(n)/rho.
        let values = [10.0; 4];
        let value = kreisselmeier_steinhauser(&values, 10.0, 10.0).unwrap();
        let expected = 1.0 + (4.0f64).ln() / 10.0;
        assert!((value - expected).abs() < 1e-14);
    }

    #[test]
    fn ks_approaches_maximum_for_large_rho() {
        // The KS value is normalised by the reference: max(sigma)/reference.
        let value = kreisselmeier_steinhauser(&[1.0, 2.0, 3.0], 100.0, 3.0).unwrap();
        assert!((value - 1.0).abs() < 1e-3);
    }

    #[test]
    fn ks_rejects_overflow_and_bad_parameters() {
        assert!(matches!(
            kreisselmeier_steinhauser(&[1.0], 10.0, 0.0),
            Err(OptError::InvalidKsParameters { .. })
        ));
        assert!(matches!(
            kreisselmeier_steinhauser(&[100.0], 10.0, 1.0),
            Err(OptError::KsOverflow(_))
        ));
        assert!(matches!(
            kreisselmeier_steinhauser(&[], 10.0, 1.0),
            Err(OptError::Empty(_))
        ));
    }

    #[test]
    fn response_validation() {
        let response = DesignResponse::new(
            ResponseKind::MisesStress {
                rho: 10.0,
                reference: 100.0,
            },
            42.0,
        )
        .unwrap();
        assert!(response.is_satisfied(0.0));
        let response = response.with_target(40.0).unwrap();
        assert!((response.violation(0.0) - 2.0).abs() < 1e-14);
        assert!(!response.is_satisfied(0.0));

        assert!(
            DesignResponse::new(
                ResponseKind::Ps3Stress {
                    rho: 10.0,
                    reference: -150.0,
                },
                -20.0
            )
            .is_ok()
        );
        assert!(
            DesignResponse::new(
                ResponseKind::Ps3Stress {
                    rho: 10.0,
                    reference: 150.0,
                },
                -20.0
            )
            .is_err()
        );
    }
}
