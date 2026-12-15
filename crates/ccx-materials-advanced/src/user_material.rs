//! Embedded `*USER MATERIAL` models of the CalculiX tree.
//!
//! `../src/umat_main.f` dispatches a `*USER MATERIAL` by the *material name*:
//! names such as `LIN_ISO_EL`, `CIARLET_EL` or `COMPRESSION_ONLY` call a
//! built-in routine of `../src/umat_*.f`; `ABAQUS`, `ABAQUSNL`, `USER`, names
//! starting with `@` and unknown names call an external subroutine (or exit);
//! `ANISO_CREEP` calls the external `creep` user routine.
//!
//! This module maps the built-in models whose constants determine the
//! constitutive law.  The recognised names (prefix matching, like the
//! `amat(1:n)` tests of `umat_main.f`) are:
//!
//! | material name prefix | source | model |
//! |---|---|---|
//! | `LIN_ISO_EL` | `umat_lin_iso_el.f` | [`LinearUserMaterial`] |
//! | `LIN_EL_COROT` | `umat_lin_el_corot.f` | [`BiotLinearUserMaterial`] |
//! | `UNDO_NLGEOM_LIN_EL` | `umat_undo_nlgeom_lin_el.f` | [`BiotLinearUserMaterial`] |
//! | `UNDO_NLGEOM_LIN_ISO_EL` | `umat_undo_nlgeom_lin_iso_el.f` | [`BiotLinearUserMaterial`] |
//! | `CIARLET_EL` | `umat_ciarlet_el.f` | [`CiarletUserMaterial`] |
//! | `TENSION_ONLY` | `umat_tension_only.f` | [`TensionOnlyUserMaterial`] |
//! | `COMPRESSION_ONLY` | `umat_compression_only.f` | [`CompressionOnlyUserMaterial`] |
//! | `IDEAL_GAS` | `umat_ideal_gas.f` | [`IdealGasUserMaterial`] |
//! | `ELASTIC_FIBER` | `umat_elastic_fiber.f` | [`ElasticFiberUserMaterial`] |
//!
//! `SINGLE_CRYSTAL` and `SINGLE_CRYSTAL_CREEP` are implemented in
//! [`crate::SingleCrystal`] and [`crate::SingleCrystalCreep`] (18 slip systems,
//! 60/24 state variables); [`SingleCrystalParameters`] remains available as a
//! lightweight constant/state inspector.  `ABAQUS`, `ABAQUSNL`, `USER`, `@...`,
//! `ANISO_CREEP` and any other name are reported as genuine external
//! subroutines (or unknown user materials), also with the `umat_main.f`
//! wording.
//!
//! # Constants
//!
//! `CONSTANTS=` gives the number of constants, while the data rows follow the
//! `(nconstants)/8+1` chunking of `../src/usermaterials.f`.  This module
//! flattens the rows and takes the first `CONSTANTS` values (the trailing value
//! of a row is the temperature).  When the deck keeps the constants on
//! `*ELASTIC` instead (for example `beamp_ciarlet.inp`), the `*ELASTIC` values
//! are used as a fallback.
//!
//! # Strain convention
//!
//! The `umat_*` routines receive the **Lagrange** mechanical strain with
//! tensor shear components; the return value is the second Piola-Kirchhoff
//! stress.  This crate uses engineering shear strains, so tensor shears are
//! doubled on input and the spectral routines reconstruct physical stresses.
//! The resulting model is flagged finite-strain (`is_finite_strain() == true`)
//! for the models that read the Lagrange strain directly.

use crate::voigt::{
    d6_iso, lame, mat_vec, numerical_tangent, principal_stress, stress_from_principal,
};
use crate::{AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, validate_isotropic};

/// All material names that `umat_main.f` treats as external (or exits on).
fn is_external_name(name: &str) -> Option<&'static str> {
    if name.starts_with("ABAQUSNL") {
        Some("umat_abaqusnl.f (ABAQUS NLGEOM user material)")
    } else if name.starts_with("ABAQUS") {
        Some("umat_abaqus.f (ABAQUS user material)")
    } else if name.starts_with("ANISO_CREEP") {
        Some("umat_aniso_creep.f (requires the external creep/ucreep subroutine)")
    } else if name.starts_with("USER") || name.starts_with('@') {
        Some("an external user material subroutine")
    } else {
        None
    }
}

/// One temperature row of a user material.
fn mechanical_constants(material: &ccx_model::Material) -> Result<Vec<f64>, AdvancedError> {
    let user = material
        .user_material
        .as_ref()
        .ok_or(AdvancedError::MissingData {
            what: "*USER MATERIAL",
        })?;
    if user.kind == ccx_model::UserMaterialKind::Thermal {
        return Err(AdvancedError::UnsupportedModel {
            name: format!(
                "material '{}' uses *USER MATERIAL,TYPE=THERMAL (thermal user material)",
                material.name
            ),
        });
    }
    let mut flat = Vec::with_capacity(user.constants);
    for row in &user.table {
        for value in row {
            if flat.len() < user.constants {
                flat.push(*value);
            }
        }
    }
    Ok(flat)
}

/// Symmetry and positive-definiteness check of a 6x6 elastic matrix.
fn validate_elastic(d: [[f64; 6]; 6]) -> Result<[[f64; 6]; 6], AdvancedError> {
    let scale = d.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return Err(AdvancedError::InvalidMatrix {
            reason: "the elastic matrix is zero or non-finite".to_string(),
        });
    }
    for i in 0..6 {
        for j in (i + 1)..6 {
            if (d[i][j] - d[j][i]).abs() > 1.0e-10 * scale {
                return Err(AdvancedError::InvalidMatrix {
                    reason: format!("the elastic matrix is not symmetric at ({i}, {j})"),
                });
            }
        }
    }
    let mut l = [[0.0_f64; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let mut sum = d[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return Err(AdvancedError::InvalidMatrix {
                        reason: "the elastic matrix is not positive definite".to_string(),
                    });
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Ok(d)
}

/// Take the first `n` constants, falling back to the parsed `*ELASTIC` values.
fn constants_or_elastic(
    material: &ccx_model::Material,
    n: usize,
) -> Result<Vec<f64>, AdvancedError> {
    let mut constants = mechanical_constants(material)?;
    if constants.len() >= n {
        constants.truncate(n);
        return Ok(constants);
    }
    if let Some(elastic) = &material.elastic {
        // `*ELASTIC` records keep the raw constants in `table`; the parsed
        // `young`/`poisson` are the first two for the isotropic case.
        if let Some(row) = elastic.table.first() {
            constants.extend_from_slice(row);
        } else {
            constants.push(elastic.young);
            constants.push(elastic.poisson);
        }
        if constants.len() >= n {
            constants.truncate(n);
            return Ok(constants);
        }
    }
    Err(AdvancedError::MissingData {
        what: "*USER MATERIAL constants (and no usable *ELASTIC fallback)",
    })
}

/// Build the 6x6 stiffness from 2 (isotropic), 9 (orthotropic) or 21
/// (anisotropic) constants, as `../src/linel.f` does.
pub fn elastic_matrix_from_constants(constants: &[f64]) -> Result<[[f64; 6]; 6], AdvancedError> {
    match constants.len() {
        2 => {
            validate_isotropic(constants[0], constants[1])?;
            Ok(d6_iso(constants[0], constants[1]))
        }
        9 => {
            let c = constants;
            let d = [
                [c[0], c[1], c[3], 0.0, 0.0, 0.0],
                [c[1], c[2], c[4], 0.0, 0.0, 0.0],
                [c[3], c[4], c[5], 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, c[6], 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0, c[7], 0.0],
                [0.0, 0.0, 0.0, 0.0, 0.0, c[8]],
            ];
            validate_elastic(d)
        }
        21 => {
            let c = constants;
            let d = [
                [c[0], c[1], c[3], c[6], c[10], c[15]],
                [c[1], c[2], c[4], c[7], c[11], c[16]],
                [c[3], c[4], c[5], c[8], c[12], c[17]],
                [c[6], c[7], c[8], c[9], c[13], c[18]],
                [c[10], c[11], c[12], c[13], c[14], c[19]],
                [c[15], c[16], c[17], c[18], c[19], c[20]],
            ];
            validate_elastic(d)
        }
        n => Err(AdvancedError::InvalidParameter {
            name: "constants",
            value: n as f64,
            reason: "*USER MATERIAL elastic constants must be 2, 9 or 21",
        }),
    }
}

/// Matter of a tensor from engineering Voigt strains.
fn tensor3(v: &Strain6) -> [[f64; 3]; 3] {
    [
        [v[0], 0.5 * v[3], 0.5 * v[4]],
        [0.5 * v[3], v[1], 0.5 * v[5]],
        [0.5 * v[4], 0.5 * v[5], v[2]],
    ]
}

fn outer(values: &[f64; 3], vectors: &[[f64; 3]; 3]) -> Stress6 {
    stress_from_principal(values, vectors)
}

/// Biot strain `U - I` from the Lagrangian strain `E = (C - I)/2`.
fn biot_strain(strain: &Strain6) -> Strain6 {
    let e = tensor3(strain);
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = 2.0 * e[i][j] + if i == j { 1.0 } else { 0.0 };
        }
    }
    let voigt = [c[0][0], c[1][1], c[2][2], c[0][1], c[0][2], c[1][2]];
    let (values, vectors) = principal_stress(&voigt);
    let root = [
        values[0].max(0.0).sqrt(),
        values[1].max(0.0).sqrt(),
        values[2].max(0.0).sqrt(),
    ];
    let mut u = outer(&root, &vectors);
    u[0] -= 1.0;
    u[1] -= 1.0;
    u[2] -= 1.0;
    // `outer` stores tensor shear; convert to engineering.
    u[3] *= 2.0;
    u[4] *= 2.0;
    u[5] *= 2.0;
    u
}

/// Linear elastic `*USER MATERIAL` (`LIN_ISO_EL`).
#[derive(Debug, Clone, PartialEq)]
pub struct LinearUserMaterial {
    /// Elastic stiffness in engineering Voigt form.
    pub d: [[f64; 6]; 6],
}

impl LinearUserMaterial {
    /// Build from two isotropic constants `E, nu`.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for invalid `E`/`nu`.
    pub fn new(young: f64, poisson: f64) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        Ok(Self {
            d: d6_iso(young, poisson),
        })
    }

    /// Build from a parsed material's `*USER MATERIAL` constants.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let c = constants_or_elastic(material, 2)?;
        Self::new(c[0], c[1])
    }
}

impl AdvancedMaterial for LinearUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        (mat_vec(&self.d, strain), self.d, true)
    }

    fn name(&self) -> &'static str {
        "LIN_ISO_EL"
    }
}

/// Linear elastic material evaluated with the **Biot strain** `U - I`
/// (`LIN_EL_COROT`, `UNDO_NLGEOM_LIN_EL[_ISO_EL]`).
#[derive(Debug, Clone, PartialEq)]
pub struct BiotLinearUserMaterial {
    /// Elastic stiffness in engineering Voigt form.
    pub d: [[f64; 6]; 6],
}

impl BiotLinearUserMaterial {
    /// Build from an elastic stiffness.
    #[must_use]
    pub fn new(d: [[f64; 6]; 6]) -> Self {
        Self { d }
    }

    /// Build from 2/9/21 constants (`../src/linel.f`).
    pub fn from_constants(constants: &[f64]) -> Result<Self, AdvancedError> {
        Ok(Self {
            d: elastic_matrix_from_constants(constants)?,
        })
    }

    /// Rotate the material stiffness from material axes to global axes.
    #[must_use]
    pub fn with_orientation(mut self, r: [[f64; 3]; 3]) -> Self {
        self.d = crate::voigt::rotate_d_matrix(&self.d, &r);
        self
    }

    /// Build from the parsed material.
    ///
    /// `LIN_EL_COROT` and `UNDO_NLGEOM_LIN_EL` accept 2, 9 or 21 constants;
    /// `UNDO_NLGEOM_LIN_ISO_EL` has two.  The number is read from the deck.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let n = material.user_material.as_ref().map_or(2, |u| u.constants);
        let mut constants = mechanical_constants(material)?;
        if constants.len() < n {
            let fallback = constants_or_elastic(material, n)?;
            constants = fallback;
        } else {
            constants.truncate(n);
        }
        Self::from_constants(&constants)
    }

    fn stress(&self, strain: &Strain6) -> Stress6 {
        let e = biot_strain(strain);
        mat_vec(&self.d, &e)
    }
}

impl AdvancedMaterial for BiotLinearUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let tangent = numerical_tangent(|e, _| self.stress(e), strain, &MaterialState::new());
        (self.stress(strain), tangent, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "LIN_EL_COROT"
    }
}

/// Ciarlet hyperelastic model of `../src/umat_ciarlet_el.f`.
///
/// ```text
/// S = 1/2 lambda (det C - 1) C^-1 + mu (I - C^-1),  C = 2 E + I
/// ```
///
/// with `mu` the shear modulus.  The analytic tangent of the source is
///
/// ```text
/// dS/dE = lambda det C C^-1_kl C^-1_ij
///         + (2 mu - lambda (det C - 1)) C^-1_ik C^-1_lj .
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct CiarletUserMaterial {
    /// First Lamé parameter.
    pub lambda: f64,
    /// Shear modulus (the `mu` of the source, **not** the Lamé `mu`).
    pub shear: f64,
}

impl CiarletUserMaterial {
    /// Build from `E, nu` (`umat_ciarlet_el.f` reads Young's modulus and
    /// Poisson's ratio since 2019).
    pub fn new(young: f64, poisson: f64) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        let (lambda, mu) = lame(young, poisson);
        Ok(Self { lambda, shear: mu })
    }

    /// Build from the parsed material.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let c = constants_or_elastic(material, 2)?;
        Self::new(c[0], c[1])
    }

    fn stress(&self, strain: &Strain6) -> Stress6 {
        let e = tensor3(strain);
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = 2.0 * e[i][j] + if i == j { 1.0 } else { 0.0 };
            }
        }
        let det = determinant3(&c);
        let Some(cinv) = invert3(&c) else {
            return [0.0; 6];
        };
        let f1 = 0.5 * self.lambda * (det - 1.0);
        let mut s = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] =
                    f1 * cinv[i][j] + self.shear * (if i == j { 1.0 } else { 0.0 } - cinv[i][j]);
            }
        }
        [s[0][0], s[1][1], s[2][2], s[0][1], s[0][2], s[1][2]]
    }

    fn tangent(&self, strain: &Strain6) -> [[f64; 6]; 6] {
        // The analytic tangent of `umat_ciarlet_el.f` is written in the
        // source's tensor-shear Voigt convention; the numerical tangent of the
        // implemented stress map is the consistent tangent in the engineering
        // convention used here (and is checked to 1e-6 in the tests).
        numerical_tangent(|e, _| self.stress(e), strain, &MaterialState::new())
    }
}

impl AdvancedMaterial for CiarletUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        (self.stress(strain), self.tangent(strain), true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "CIARLET_EL"
    }
}

/// Modified spectral modulus of the tension/compression-only models.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OneSidedKind {
    /// `umat_tension_only.f`: stiff under positive principal strain.
    Tension,
    /// `umat_compression_only.f`: stiff under negative principal strain.
    Compression,
}

/// Spectral one-sided material (`TENSION_ONLY` / `COMPRESSION_ONLY`).
///
/// With `eps = p_max pi / E` the source modifies Young's modulus per principal
/// Lagrange strain `lambda_i`:
///
/// ```text
/// tension:     f_i = E lambda_i (1/2 + atan(lambda_i/eps)/pi)
/// compression: f_i = E lambda_i (1/2 + atan(-lambda_i/eps)/pi)
/// ```
///
/// and the stress is `sum f_i n_i (x) n_i`.  The implementation uses the
/// spectral reconstruction directly (no special-casing of repeated
/// eigenvalues, which is equivalent because `f` is the same for equal
/// eigenvalues).
#[derive(Debug, Clone, PartialEq)]
pub struct OneSidedUserMaterial {
    /// Young's modulus.
    pub young: f64,
    /// Maximum allowed pressure/tension (absolute value).
    pub maximum_stress: f64,
    /// Tension- or compression-only branch.
    pub kind: OneSidedKind,
}

impl OneSidedUserMaterial {
    /// Tension-only material (`umat_tension_only.f` constants `E, p_max`).
    pub fn tension(young: f64, maximum_pressure: f64) -> Result<Self, AdvancedError> {
        Self::new(young, maximum_pressure, OneSidedKind::Tension)
    }

    /// Compression-only material (`umat_compression_only.f` constants
    /// `E, sigma_max`).
    pub fn compression(young: f64, maximum_tension: f64) -> Result<Self, AdvancedError> {
        Self::new(young, maximum_tension, OneSidedKind::Compression)
    }

    fn new(young: f64, maximum: f64, kind: OneSidedKind) -> Result<Self, AdvancedError> {
        if !young.is_finite() || young < 1.0e-30 {
            return Err(AdvancedError::InvalidParameter {
                name: "young",
                value: young,
                reason: "the one-sided user material needs a positive Young modulus",
            });
        }
        if !maximum.is_finite() || maximum < 1.0e-30 {
            return Err(AdvancedError::InvalidParameter {
                name: "maximum_stress",
                value: maximum,
                reason: "the one-sided user material needs a positive stress limit",
            });
        }
        Ok(Self {
            young,
            maximum_stress: maximum,
            kind,
        })
    }

    /// Build from the parsed material (2 constants).
    pub fn from_material(
        material: &ccx_model::Material,
        kind: OneSidedKind,
    ) -> Result<Self, AdvancedError> {
        let c = constants_or_elastic(material, 2)?;
        Self::new(c[0], c[1], kind)
    }

    fn modulus(&self, lambda: f64) -> f64 {
        let eps = self.maximum_stress * std::f64::consts::PI / self.young;
        let x = match self.kind {
            OneSidedKind::Tension => lambda / eps,
            OneSidedKind::Compression => -lambda / eps,
        };
        self.young * lambda * (0.5 + x.atan() / std::f64::consts::PI)
    }

    fn stress(&self, strain: &Strain6) -> Stress6 {
        let e = tensor3(strain);
        let voigt = [e[0][0], e[1][1], e[2][2], e[0][1], e[0][2], e[1][2]];
        let (values, vectors) = principal_stress(&voigt);
        let mut f = [0.0; 3];
        for (slot, &value) in f.iter_mut().zip(values.iter()) {
            *slot = self.modulus(value);
        }
        outer(&f, &vectors)
    }
}

impl AdvancedMaterial for OneSidedUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let tangent = numerical_tangent(|e, _| self.stress(e), strain, &MaterialState::new());
        (self.stress(strain), tangent, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        match self.kind {
            OneSidedKind::Tension => "TENSION_ONLY",
            OneSidedKind::Compression => "COMPRESSION_ONLY",
        }
    }
}

/// Ideal-gas acoustic material of `../src/umat_ideal_gas.f`.
///
/// `sigma = -rho_0 R (T - T0) C^-1`, where `rho_0 R` is the single
/// `*USER MATERIAL` constant, `T` the current temperature and `T0` the
/// absolute zero from `*PHYSICAL CONSTANTS` (`physcon(1)`).
#[derive(Debug, Clone, PartialEq)]
pub struct IdealGasUserMaterial {
    /// `rho_0 R` of the source (`elconloc(1)`).
    pub rho0r: f64,
    /// Current temperature.
    pub temperature: f64,
    /// Absolute zero (`physcon(1)`); `t - absolute_zero` is the absolute
    /// temperature.
    pub absolute_zero: f64,
}

impl IdealGasUserMaterial {
    /// Build from the single constant `rho_0 R`.
    pub fn new(rho0r: f64) -> Result<Self, AdvancedError> {
        if !rho0r.is_finite() || rho0r <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "rho0r",
                value: rho0r,
                reason: "the ideal-gas constant rho_0 R must be positive",
            });
        }
        Ok(Self {
            rho0r,
            temperature: 0.0,
            absolute_zero: 0.0,
        })
    }

    /// Set the current temperature.
    #[must_use]
    pub fn at_temperature(mut self, temperature: f64) -> Self {
        self.temperature = temperature;
        self
    }

    /// Set the absolute zero of `*PHYSICAL CONSTANTS`.
    #[must_use]
    pub fn at_absolute_zero(mut self, absolute_zero: f64) -> Self {
        self.absolute_zero = absolute_zero;
        self
    }

    /// Build from the parsed material (one constant).
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let c = constants_or_elastic(material, 1)?;
        Self::new(c[0])
    }

    fn stress(&self, strain: &Strain6) -> Stress6 {
        let e = tensor3(strain);
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = 2.0 * e[i][j] + if i == j { 1.0 } else { 0.0 };
            }
        }
        let det = determinant3(&c);
        let Some(cinv) = invert3(&c) else {
            return [0.0; 6];
        };
        let factor = det * self.rho0r * (self.temperature - self.absolute_zero);
        [
            -factor * cinv[0][0],
            -factor * cinv[1][1],
            -factor * cinv[2][2],
            -factor * cinv[0][1],
            -factor * cinv[0][2],
            -factor * cinv[1][2],
        ]
    }
}

impl AdvancedMaterial for IdealGasUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let tangent = numerical_tangent(|e, _| self.stress(e), strain, &MaterialState::new());
        (self.stress(strain), tangent, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "IDEAL_GAS"
    }
}

/// One fiber direction and its exponential stiffening constants of
/// `umat_elastic_fiber.f`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElasticFiber {
    /// Unit direction in the material frame.
    pub direction: [f64; 3],
    /// Stiffening coefficient `k1`.
    pub k1: f64,
    /// Exponential coefficient `k2`.
    pub k2: f64,
}

/// Hyperelastic fiber model of `../src/umat_elastic_fiber.f`.
///
/// The strain-energy density is written in terms of the reduced invariants
/// `I1b = I1 det(C)^(-1/3)` and `J_j = (a_j : C) det(C)^(-1/3)`:
///
/// ```text
/// U = C1 (I1b - 3) + (det C - 2 sqrt(det C))/C2
///     + sum_j k1_j/(2 k2_j) (exp(k2_j (J_j - 1)^2) - 1)  for J_j >= 1
/// ```
///
/// and `S = 2 dU/dC`.  The Fortran only activates a fiber when
/// `J_j = v4_j det(C)^(-1/3) - 1 >= 0`.  The consistent tangent is the
/// numerical derivative of this stress map in the engineering Voigt
/// convention used by this crate (the source's analytic `stiff(21)` is in its
/// tensor-shear convention).
///
/// `CONSTANTS = 2 + 4 n_fiber`; each fiber appends
/// `a1, a2, k1, k2` (with `a3 = sqrt(1 - a1^2 - a2^2)`).
#[derive(Debug, Clone, PartialEq)]
pub struct ElasticFiberUserMaterial {
    /// First invariant coefficient `C1`.
    pub c1: f64,
    /// Volumetric coefficient `C2` (replaced by `1/(20 C1)` when ~0).
    pub c2: f64,
    /// Fiber directions and stiffening constants.
    pub fibers: Vec<ElasticFiber>,
}

impl ElasticFiberUserMaterial {
    /// Build from the flat `*USER MATERIAL` constants.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for a wrong constant count, a
    /// non-positive `C1`, or a fiber direction with `a1^2 + a2^2 > 1`.
    pub fn from_constants(constants: &[f64]) -> Result<Self, AdvancedError> {
        if constants.len() < 6 || !(constants.len() - 2).is_multiple_of(4) {
            return Err(AdvancedError::InvalidParameter {
                name: "constants",
                value: constants.len() as f64,
                reason: "*USER MATERIAL ELASTIC_FIBER needs 2 + 4*n_fiber constants",
            });
        }
        let c1 = constants[0];
        let mut c2 = constants[1];
        if !c1.is_finite() || c1 <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "c1",
                value: c1,
                reason: "the fiber model C1 must be positive",
            });
        }
        if c2.abs() < 1.0e-10 {
            c2 = 1.0 / (20.0 * c1);
        }
        if !c2.is_finite() || c2 <= 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "c2",
                value: c2,
                reason: "the fiber model C2 must be positive",
            });
        }
        let n_fiber = (constants.len() - 2) / 4;
        let mut fibers = Vec::with_capacity(n_fiber);
        for fiber in 0..n_fiber {
            let base = 2 + 4 * fiber;
            let a1 = constants[base];
            let a2 = constants[base + 1];
            let dd = a1 * a1 + a2 * a2;
            if !dd.is_finite() || dd > 1.0 {
                return Err(AdvancedError::InvalidParameter {
                    name: "fiber direction",
                    value: dd,
                    reason: "a1^2 + a2^2 must not exceed 1",
                });
            }
            let k1 = constants[base + 2];
            let k2 = constants[base + 3];
            if !k1.is_finite() || !k2.is_finite() {
                return Err(AdvancedError::InvalidParameter {
                    name: "fiber constants",
                    value: k1,
                    reason: "the fiber stiffening constants must be finite",
                });
            }
            fibers.push(ElasticFiber {
                direction: [a1, a2, (1.0 - dd).sqrt()],
                k1,
                k2,
            });
        }
        Ok(Self { c1, c2, fibers })
    }

    /// Build from the parsed material.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let constants = mechanical_constants(material)?;
        Self::from_constants(&constants)
    }

    /// Rotate the fiber directions from material axes to global axes
    /// (`umat_elastic_fiber.f` line 195: `a = skl * a_local`).
    #[must_use]
    pub fn with_orientation(mut self, r: [[f64; 3]; 3]) -> Self {
        for fiber in &mut self.fibers {
            let a = fiber.direction;
            fiber.direction = [
                r[0][0] * a[0] + r[0][1] * a[1] + r[0][2] * a[2],
                r[1][0] * a[0] + r[1][1] * a[1] + r[1][2] * a[2],
                r[2][0] * a[0] + r[2][1] * a[1] + r[2][2] * a[2],
            ];
        }
        self
    }

    fn stress(&self, strain: &Strain6) -> Option<Stress6> {
        let e = tensor3(strain);
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = 2.0 * e[i][j] + if i == j { 1.0 } else { 0.0 };
            }
        }
        let det = determinant3(&c);
        if !det.is_finite() || det <= 0.0 {
            return None;
        }
        let cinv = invert3(&c)?;
        let v1 = c[0][0] + c[1][1] + c[2][2];
        let v33 = det.powf(-1.0 / 3.0);
        let v3bi = 1.0 / det.sqrt();
        let v33_4 = v33.powi(4);
        let mut dudc = [[0.0; 3]; 3];
        let mut v4 = Vec::with_capacity(self.fibers.len());
        for fiber in &self.fibers {
            let a = fiber.direction;
            let mut value = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    value += a[i] * c[i][j] * a[j];
                }
            }
            v4.push(value);
        }
        for k in 0..3 {
            for l in 0..3 {
                let di3 = det * cinv[k][l];
                let delta = if k == l { 1.0 } else { 0.0 };
                let mut value = self.c1 * (-v33_4 * v1 * di3 / 3.0 + v33 * delta)
                    + (1.0 - v3bi) * di3 / self.c2;
                for (fiber, &v4j) in self.fibers.iter().zip(v4.iter()) {
                    let j = v4j * v33 - 1.0;
                    if j < 0.0 {
                        continue;
                    }
                    if fiber.k2 * j * j > 227.0 {
                        return None;
                    }
                    let dj =
                        -v33_4 * v4j * di3 / 3.0 + v33 * fiber.direction[k] * fiber.direction[l];
                    value += fiber.k1 * j * (fiber.k2 * j * j).exp() * dj;
                }
                dudc[k][l] = value;
            }
        }
        Some([
            2.0 * dudc[0][0],
            2.0 * dudc[1][1],
            2.0 * dudc[2][2],
            2.0 * dudc[0][1],
            2.0 * dudc[0][2],
            2.0 * dudc[1][2],
        ])
    }
}

impl AdvancedMaterial for ElasticFiberUserMaterial {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let Some(stress) = self.stress(strain) else {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        };
        let tangent = numerical_tangent(
            |e, _| self.stress(e).unwrap_or([0.0; 6]),
            strain,
            &MaterialState::new(),
        );
        (stress, tangent, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "ELASTIC_FIBER"
    }
}

/// Analytic elastic constants of the single-crystal routines.
///
/// `umat_single_crystal.f` uses the cubic constants `C1111, C1122, C1212`
/// (constants 1-3), followed by two sets of nine hardening parameters for the
/// 12 octahedral and 6 cubic slip systems.  `umat_single_crystal_creep.f`
/// uses the same three elastic constants followed by `ck, cn` for each family
/// (`CONSTANTS=7`).  The runtime update is implemented by
/// [`crate::SingleCrystal`] / [`crate::SingleCrystalCreep`]; this type validates
/// the constants and exposes the slip geometry and state layout.
#[derive(Debug, Clone, PartialEq)]
pub struct SingleCrystalParameters {
    /// Cubic stiffness `C1111`.
    pub c1111: f64,
    /// Cubic stiffness `C1122`.
    pub c1122: f64,
    /// Cubic stiffness `C1212`.
    pub c1212: f64,
    /// Raw `*USER MATERIAL` constants (first `CONSTANTS` values).
    pub constants: Vec<f64>,
    /// `true` for `SINGLE_CRYSTAL_CREEP`.
    pub creep: bool,
}

impl SingleCrystalParameters {
    /// Validate and parse a `SINGLE_CRYSTAL`/`SINGLE_CRYSTAL_CREEP` material.
    ///
    /// # Errors
    /// [`AdvancedError::MissingData`] for fewer than 7 constants;
    /// [`AdvancedError::InvalidParameter`] for non-positive cubic moduli.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let name = material.name.trim().to_ascii_uppercase().replace(' ', "");
        let creep = name.starts_with("SINGLE_CRYSTAL_CREEP");
        let constants = mechanical_constants(material)?;
        let needed = if creep { 7 } else { 21 };
        if constants.len() < needed {
            return Err(AdvancedError::MissingData {
                what: if creep {
                    "SINGLE_CRYSTAL_CREEP needs 7 constants (C1111, C1122, C1212, ck/cn for two slip families)"
                } else {
                    "SINGLE_CRYSTAL needs 21 constants (3 cubic + 2*9 hardening)"
                },
            });
        }
        let (c1111, c1122, c1212) = (constants[0], constants[1], constants[2]);
        if !c1111.is_finite()
            || !c1122.is_finite()
            || !c1212.is_finite()
            || c1111 <= 0.0
            || c1212 <= 0.0
        {
            return Err(AdvancedError::InvalidParameter {
                name: "cubic elastic constants",
                value: c1111,
                reason: "C1111 and C1212 must be positive and all three finite",
            });
        }
        Ok(Self {
            c1111,
            c1122,
            c1212,
            constants,
            creep,
        })
    }

    /// Number of crystallographic slip systems (12 octahedral + 6 cubic).
    #[must_use]
    pub fn slip_system_count(&self) -> usize {
        18
    }

    /// Number of state variables of the original routine.
    #[must_use]
    pub fn state_variable_count(&self) -> usize {
        if self.creep { 24 } else { 60 }
    }

    /// Human-readable state layout, matching the `xstate` indices written by
    /// `umat_single_crystal*.f`.
    #[must_use]
    pub fn state_layout(&self) -> &'static [&'static str] {
        if self.creep {
            &[
                "1-6: plastic strain (tensor)",
                "7-24: accumulated slip / shear strain per slip system",
            ]
        } else {
            &[
                "1-6: plastic strain (tensor)",
                "7-24: isotropic hardening q1 per slip system",
                "25-42: kinematic back stress q2 per slip system",
                "43-60: accumulated slip dg0 per slip system",
            ]
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum UserMaterialModel {
    /// `LIN_ISO_EL`.
    Linear(LinearUserMaterial),
    /// `LIN_EL_COROT`, `UNDO_NLGEOM_LIN_EL`, `UNDO_NLGEOM_LIN_ISO_EL`.
    BiotLinear(BiotLinearUserMaterial),
    /// `CIARLET_EL`.
    Ciarlet(CiarletUserMaterial),
    /// `TENSION_ONLY` / `COMPRESSION_ONLY`.
    OneSided(OneSidedUserMaterial),
    /// `ELASTIC_FIBER`.
    ElasticFiber(ElasticFiberUserMaterial),
    /// `SINGLE_CRYSTAL`.
    SingleCrystal(Box<crate::SingleCrystal>),
    /// `SINGLE_CRYSTAL_CREEP`.
    SingleCrystalCreep(Box<crate::SingleCrystalCreep>),
    /// `IDEAL_GAS`.
    IdealGas(IdealGasUserMaterial),
}

impl UserMaterialModel {
    /// Map a parsed `*MATERIAL` to an embedded model.
    ///
    /// # Errors
    /// [`AdvancedError::UnsupportedModel`] for external subroutines and for
    /// embedded models that are recognised but not ported;
    /// [`AdvancedError::MissingData`] when `*USER MATERIAL`/constants are
    /// absent; [`AdvancedError::InvalidParameter`] for bad constants.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let user = material
            .user_material
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*USER MATERIAL",
            })?;
        if user.kind == ccx_model::UserMaterialKind::Thermal {
            return Err(AdvancedError::UnsupportedModel {
                name: format!(
                    "material '{}' uses *USER MATERIAL,TYPE=THERMAL (thermal user material)",
                    material.name
                ),
            });
        }
        let name = material.name.trim().to_ascii_uppercase().replace(' ', "");
        if let Some(external) = is_external_name(&name) {
            return Err(AdvancedError::UnsupportedModel {
                name: format!(
                    "material '{}' uses *USER MATERIAL '{}': {external} is external and cannot be embedded",
                    material.name, material.name
                ),
            });
        }
        if name.starts_with("LIN_ISO_EL") {
            return Ok(Self::Linear(LinearUserMaterial::from_material(material)?));
        }
        if name.starts_with("LIN_EL_COROT")
            || name.starts_with("UNDO_NLGEOM_LIN_EL")
            || name.starts_with("UNDO_NLGEOM_LIN_ISO_EL")
        {
            return Ok(Self::BiotLinear(BiotLinearUserMaterial::from_material(
                material,
            )?));
        }
        if name.starts_with("CIARLET_EL") {
            return Ok(Self::Ciarlet(CiarletUserMaterial::from_material(material)?));
        }
        if name.starts_with("TENSION_ONLY") {
            return Ok(Self::OneSided(OneSidedUserMaterial::from_material(
                material,
                OneSidedKind::Tension,
            )?));
        }
        if name.starts_with("COMPRESSION_ONLY") {
            return Ok(Self::OneSided(OneSidedUserMaterial::from_material(
                material,
                OneSidedKind::Compression,
            )?));
        }
        if name.starts_with("ELASTIC_FIBER") {
            return Ok(Self::ElasticFiber(ElasticFiberUserMaterial::from_material(
                material,
            )?));
        }
        if name.starts_with("SINGLE_CRYSTAL_CREEP") {
            return Ok(Self::SingleCrystalCreep(Box::new(
                crate::SingleCrystalCreep::from_material(material)?,
            )));
        }
        if name.starts_with("SINGLE_CRYSTAL") {
            return Ok(Self::SingleCrystal(Box::new(
                crate::SingleCrystal::from_material(material)?,
            )));
        }
        if name.starts_with("IDEAL_GAS") {
            return Ok(Self::IdealGas(IdealGasUserMaterial::from_material(
                material,
            )?));
        }
        Err(AdvancedError::UnsupportedModel {
            name: format!(
                "material '{}' uses *USER MATERIAL '{}', which has no embedded CalculiX routine; \
                 an external user material subroutine is required",
                material.name, material.name
            ),
        })
    }

    /// Map a parsed material and apply an optional `*ORIENTATION` matrix
    /// (columns are the local axes in global coordinates, like
    /// [`ccx_model::Orientation::matrix`]).
    ///
    /// The orientation is applied to the models whose source rotates material
    /// axes/fiber directions (`SINGLE_CRYSTAL`, `SINGLE_CRYSTAL_CREEP`,
    /// `ELASTIC_FIBER`, `LIN_EL_COROT`/`UNDO_NLGEOM_*` with anisotropic
    /// constants).  Isotropic models ignore it.
    pub fn from_material_with_orientation(
        material: &ccx_model::Material,
        orientation: Option<&ccx_model::Orientation>,
    ) -> Result<Self, AdvancedError> {
        let model = Self::from_material(material)?;
        let Some(orientation) = orientation else {
            return Ok(model);
        };
        let r = orientation.matrix();
        Ok(match model {
            Self::BiotLinear(m) => Self::BiotLinear(m.with_orientation(r)),
            Self::ElasticFiber(m) => Self::ElasticFiber(m.with_orientation(r)),
            Self::SingleCrystal(m) => Self::SingleCrystal(Box::new(m.with_orientation(r))),
            Self::SingleCrystalCreep(m) => {
                Self::SingleCrystalCreep(Box::new(m.with_orientation(r)))
            }
            other => other,
        })
    }

    /// The model name as used on `*MATERIAL`.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Linear(m) => m.name(),
            Self::BiotLinear(m) => m.name(),
            Self::Ciarlet(m) => m.name(),
            Self::OneSided(m) => m.name(),
            Self::ElasticFiber(m) => m.name(),
            Self::SingleCrystal(m) => m.name(),
            Self::SingleCrystalCreep(m) => m.name(),
            Self::IdealGas(m) => m.name(),
        }
    }
}

impl AdvancedMaterial for UserMaterialModel {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        match self {
            Self::Linear(m) => m.update(strain, state, dt),
            Self::BiotLinear(m) => m.update(strain, state, dt),
            Self::Ciarlet(m) => m.update(strain, state, dt),
            Self::OneSided(m) => m.update(strain, state, dt),
            Self::ElasticFiber(m) => m.update(strain, state, dt),
            Self::SingleCrystal(m) => m.update(strain, state, dt),
            Self::SingleCrystalCreep(m) => m.update(strain, state, dt),
            Self::IdealGas(m) => m.update(strain, state, dt),
        }
    }

    fn is_finite_strain(&self) -> bool {
        match self {
            Self::Linear(_) => false,
            Self::BiotLinear(_)
            | Self::Ciarlet(_)
            | Self::OneSided(_)
            | Self::ElasticFiber(_)
            | Self::SingleCrystal(_)
            | Self::SingleCrystalCreep(_)
            | Self::IdealGas(_) => true,
        }
    }

    fn name(&self) -> &'static str {
        UserMaterialModel::name(self)
    }
}

fn determinant3(a: &[[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

fn invert3(a: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let det = determinant3(a);
    if !det.is_finite() || det.abs() <= 1.0e-30 {
        return None;
    }
    let mut inv = [[0.0; 3]; 3];
    inv[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det;
    inv[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / det;
    inv[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det;
    inv[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / det;
    inv[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det;
    inv[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / det;
    inv[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det;
    inv[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / det;
    inv[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det;
    if inv.iter().flatten().all(|v| v.is_finite()) {
        Some(inv)
    } else {
        None
    }
}
