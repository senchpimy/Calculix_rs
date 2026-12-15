//! Linear elastic material matrices and thermal expansion.
//!
//! All matrices use the CalculiX stress/strain ordering
//! `[xx, yy, zz, xy, xz, yz]` with **engineering** shear strains
//! (`gamma_xy = 2 e_xy`, ...), so the shear terms of the elasticity matrix
//! are the shear modulus `mu = E / (2 (1 + nu))`.
//!
//! # Elastic types
//!
//! * `*ELASTIC, TYPE=ISO` — [`d6`], [`plane_stress_d3`], ...
//! * `*ELASTIC, TYPE=ORTHO` — nine `D` constants in the order of
//!   `../src/orthotropic.f`.
//! * `*ELASTIC, TYPE=ENGINEERING CONSTANTS` — nine engineering constants,
//!   converted with the expressions of `../src/elastics.f`.
//! * `*ELASTIC, TYPE=ANISO` — the 21 constants of `../src/anisotropic.f`.
//!
//! `ccx-input` historically stored `TYPE=ORTHO` and `TYPE=ANISOTROPIC` as
//! `ElasticType::Isotropic` (it only recognises the spelling
//! `TYPE=ORTHOTROPIC`).  [`elastic_model_kind`] therefore also classifies by
//! the number of constants on the first data line, so those decks reach the
//! correct branch without changing the parser.
//!
//! A material orientation (`*ORIENTATION`) rotates the 3×3 fourth-order
//! tensor from material to global axes with the Voigt transform
//! `D' = S D Sᵀ` of [`ccx_material::stress_transform`], exactly as
//! `../src/linel.f` and `../src/transformatrix.f`.

use ccx_material::OrthotropicElastic;
use ccx_model::{DataTableKind, Elastic, ElasticType, Material, Orientation};

use crate::FemError;

const ORTHO_CONSTANTS: usize = 9;
const ANISO_CONSTANTS: usize = 21;

/// Constitutive elastic model selected by an `*ELASTIC` definition.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElasticModelKind {
    /// `TYPE=ISO`.
    Isotropic,
    /// `TYPE=ORTHO`, nine `D` constants.
    Orthotropic,
    /// `TYPE=ENGINEERING CONSTANTS`, nine engineering constants.
    EngineeringConstants,
    /// `TYPE=ANISO`, 21 `D` constants.
    Anisotropic,
}

impl ElasticModelKind {
    /// `true` for the isotropic model.
    #[must_use]
    pub fn is_isotropic(self) -> bool {
        matches!(self, Self::Isotropic)
    }
}

/// Reference temperature for `*EXPANSION, ZERO=` (`alzero` in
/// `../src/expansions.f:37,71-77`).
///
/// CalculiX uses this value only in the thermal-expansion branch of
/// `../src/materialdata_me.f:246-300`:
///
/// ```text
/// eps_th(T0 -> T1) = alpha(T1) (T1 - ZERO) - alpha(T0) (T0 - ZERO)
/// ```
///
/// The `*ELASTIC` table is still interpolated at the absolute temperature
/// (`materialdata_me.f:409-431`), not at `T - ZERO`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ThermalReference {
    /// `ZERO=` value; `0.0` is the CalculiX default.
    pub zero: f64,
}

impl ThermalReference {
    /// Default reference temperature `0.0`.
    pub const ZERO: Self = Self { zero: 0.0 };

    /// Explicit reference temperature.
    #[must_use]
    pub const fn new(zero: f64) -> Self {
        Self { zero }
    }

    /// Reference stored on `Material::expansion_zero` (`None` means `0.0`).
    #[must_use]
    pub fn from_material(material: &Material) -> Self {
        Self {
            zero: material.expansion_zero.unwrap_or(0.0),
        }
    }

    /// Temperature increment relative to the reference: `T - ZERO`.
    #[must_use]
    pub const fn delta(self, temperature: f64) -> f64 {
        temperature - self.zero
    }

    /// [`d6_at_oriented`] with this reference (absolute-temperature elastic
    /// lookup; see [`d6_at_oriented_with_reference`]).
    pub fn d6_at_oriented(
        self,
        material: &Material,
        orientation: Option<&Orientation>,
        temperature: f64,
    ) -> Result<[[f64; 6]; 6], FemError> {
        d6_at_oriented_with_reference(material, orientation, temperature, self)
    }

    /// [`thermal_expansion`] coefficient at this reference (the coefficient
    /// itself is reference-independent; use [`Self::thermal_expansion_strain`]
    /// for the strain).
    pub fn thermal_expansion(
        self,
        material: &Material,
        orientation: Option<&Orientation>,
        temperature: f64,
    ) -> Result<[f64; 6], FemError> {
        thermal_expansion(material, orientation, temperature)
    }

    /// [`thermal_expansion_strain`] relative to this reference.
    pub fn thermal_expansion_strain(
        self,
        material: &Material,
        orientation: Option<&Orientation>,
        temperature: f64,
    ) -> Result<[f64; 6], FemError> {
        thermal_expansion_strain_with_reference(material, orientation, temperature, self)
    }

    /// [`thermal_strain`] between `t0` and `t1` with this reference.
    pub fn thermal_strain(
        self,
        material: &Material,
        t0: f64,
        t1: f64,
        orientation: Option<&Orientation>,
    ) -> Result<[f64; 6], FemError> {
        thermal_strain_with_reference(material, t0, t1, orientation, self)
    }
}

#[derive(Debug, Clone)]
struct ElasticRecord {
    constants: Vec<f64>,
    temperature: f64,
}

/// Classify an `*ELASTIC` definition.
///
/// This accepts both the parser's explicit types and the historical mapping of
/// `TYPE=ORTHO` / `TYPE=ANISOTROPIC` to [`ElasticType::Isotropic`].
///
/// # Errors
/// Returns [`FemError::MissingElastic`] when the material has no `*ELASTIC`.
pub fn elastic_model_kind(material: &Material) -> Result<ElasticModelKind, FemError> {
    let elastic = material
        .elastic
        .as_ref()
        .ok_or_else(|| FemError::MissingElastic {
            name: material.name.clone(),
        })?;
    let first_len = elastic.table.first().map_or(0, Vec::len);
    let second_len = elastic.table.get(1).map_or(0, Vec::len);
    let looks_nonisotropic = first_len >= 8;
    let kind = match elastic.kind {
        ElasticType::EngineeringConstants => ElasticModelKind::EngineeringConstants,
        // The parser now distinguishes `TYPE=ANISOTROPIC`/`ANISO` explicitly.
        ElasticType::Anisotropic => ElasticModelKind::Anisotropic,
        ElasticType::Orthotropic => {
            if second_len >= 8 || (elastic.table.len() == 1 && first_len >= ANISO_CONSTANTS) {
                ElasticModelKind::Anisotropic
            } else {
                ElasticModelKind::Orthotropic
            }
        }
        ElasticType::Isotropic => {
            if !looks_nonisotropic {
                ElasticModelKind::Isotropic
            } else if second_len >= 8 || (elastic.table.len() == 1 && first_len >= ANISO_CONSTANTS)
            {
                ElasticModelKind::Anisotropic
            } else {
                ElasticModelKind::Orthotropic
            }
        }
    };
    Ok(kind)
}

/// Isotropic Young's modulus and Poisson ratio of a material.
///
/// This intentionally keeps the old contract (isotropic-only): code that
/// needs a single `E`/`nu` (truss, beam shear correction, ...) must not receive
/// numbers taken from an anisotropic tensor.  Use [`d6_at`] for the general
/// elastic response.
///
/// # Errors
/// Returns [`FemError::MissingElastic`] when no `*ELASTIC` is present,
/// [`FemError::NonIsotropic`] for other elastic types and
/// [`FemError::InvalidElastic`] for invalid constants.
pub fn elastic_params(material: &Material) -> Result<(f64, f64), FemError> {
    let elastic = material
        .elastic
        .as_ref()
        .ok_or_else(|| FemError::MissingElastic {
            name: material.name.clone(),
        })?;
    if elastic_model_kind(material)? != ElasticModelKind::Isotropic {
        return Err(FemError::NonIsotropic {
            name: material.name.clone(),
            kind: elastic.kind,
        });
    }
    let (young, poisson) = (elastic.young, elastic.poisson);
    if !young.is_finite()
        || young <= 0.0
        || !poisson.is_finite()
        || poisson <= -1.0
        || poisson >= 0.5
    {
        return Err(FemError::InvalidElastic { young, poisson });
    }
    Ok((young, poisson))
}

/// Lamé parameters `(lambda, mu)` of an isotropic material.
pub fn lame(material: &Material) -> Result<(f64, f64), FemError> {
    let (young, poisson) = elastic_params(material)?;
    let lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let mu = young / (2.0 * (1.0 + poisson));
    Ok((lambda, mu))
}

/// Full three-dimensional isotropic elasticity matrix `D` (6x6).
pub fn d6(material: &Material) -> Result<[[f64; 6]; 6], FemError> {
    d6_at(material, 0.0)
}

/// Full three-dimensional elasticity matrix `D` at temperature `temperature`.
///
/// Temperature-dependent `*ELASTIC` tables are linearly interpolated with the
/// `ident2` clamp of `../src/materialdata_me.f` (constant outside the table).
/// For orthotropic/anisotropic records the 9/21 constants are interpolated
/// directly; for engineering constants the nine values are converted to `D`
/// at read time by CalculiX, so each record is converted first and the `D`
/// entries are interpolated.
pub fn d6_at(material: &Material, temperature: f64) -> Result<[[f64; 6]; 6], FemError> {
    d6_at_oriented(material, None, temperature)
}

/// Full three-dimensional elasticity matrix with a material orientation.
pub fn d6_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
) -> Result<[[f64; 6]; 6], FemError> {
    d6_at_oriented(material, orientation, 0.0)
}

/// Full three-dimensional elasticity matrix at `temperature`, rotated by
/// `orientation` (`*ORIENTATION`, local axes as columns).
pub fn d6_at_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
) -> Result<[[f64; 6]; 6], FemError> {
    let elastic = material
        .elastic
        .as_ref()
        .ok_or_else(|| FemError::MissingElastic {
            name: material.name.clone(),
        })?;
    let kind = elastic_model_kind(material)?;
    let d = if kind == ElasticModelKind::Isotropic {
        let (young, poisson) = isotropic_at(elastic, temperature)?;
        isotropic_d6(young, poisson)
    } else {
        anisotropic_at(material, elastic, kind, temperature)?
    };
    let Some(orientation) = orientation else {
        return Ok(d);
    };
    if kind == ElasticModelKind::Isotropic {
        // Rotating an isotropic tensor is a no-op; skip it so the isotropic
        // path stays bit-identical.
        return Ok(d);
    }
    let model = OrthotropicElastic::from_d6(d)
        .map_err(|error| invalid_data(material, format!("invalid elastic tensor: {error}")))?;
    Ok(model.rotated(&orientation.matrix()).d_matrix())
}

/// [`d6_at_oriented`] with an explicit [`ThermalReference`].
///
/// The reference temperature does **not** shift the `*ELASTIC` lookup:
/// `materialdata_me.f:409-431` interpolates `elcon` at the absolute
/// `t1l`, unlike the expansion branch which uses `t1l - alzero`.  The
/// argument is accepted so thermal-context code can thread one reference
/// through all material queries without special-casing; the elastic matrix
/// is identical to [`d6_at_oriented`] at the same absolute `temperature`.
pub fn d6_at_oriented_with_reference(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
    reference: ThermalReference,
) -> Result<[[f64; 6]; 6], FemError> {
    let _ = reference;
    d6_at_oriented(material, orientation, temperature)
}

/// [`d6_at_oriented`] with an explicit `t_zero: f64` (see
/// [`d6_at_oriented_with_reference`] for the absolute-temperature contract).
pub fn d6_at_oriented_with_zero(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
    t_zero: f64,
) -> Result<[[f64; 6]; 6], FemError> {
    d6_at_oriented_with_reference(
        material,
        orientation,
        temperature,
        ThermalReference::new(t_zero),
    )
}

/// [`d6_at`] with a [`ThermalReference`] (reference-independent; see
/// [`d6_at_oriented_with_reference`]).
pub fn d6_at_with_reference(
    material: &Material,
    temperature: f64,
    reference: ThermalReference,
) -> Result<[[f64; 6]; 6], FemError> {
    d6_at_oriented_with_reference(material, None, temperature, reference)
}

/// [`d6_at`] with an explicit `t_zero: f64` (reference-independent; see
/// [`d6_at_oriented_with_reference`]).
pub fn d6_at_with_zero(
    material: &Material,
    temperature: f64,
    t_zero: f64,
) -> Result<[[f64; 6]; 6], FemError> {
    d6_at_oriented_with_zero(material, None, temperature, t_zero)
}

/// Reduced plane-stress matrix for `[exx, eyy, gamma_xy]` (3x3).
///
/// The out-of-plane stress is condensed out: `szz = 0`.  This is valid for
/// orthotropic and anisotropic `D` as well as isotropic `D`.
pub fn plane_stress_d3(material: &Material) -> Result<[[f64; 3]; 3], FemError> {
    plane_stress_d3_oriented(material, None)
}

/// Plane-stress matrix for a material orientation.
pub fn plane_stress_d3_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
) -> Result<[[f64; 3]; 3], FemError> {
    let d = d6_oriented(material, orientation)?;
    Ok(condense_plane_stress(&d))
}

/// Reduced plane-strain matrix for `[exx, eyy, gamma_xy]` (3x3).
pub fn plane_strain_d3(material: &Material) -> Result<[[f64; 3]; 3], FemError> {
    plane_strain_d3_oriented(material, None)
}

/// Plane-strain matrix for a material orientation.
pub fn plane_strain_d3_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
) -> Result<[[f64; 3]; 3], FemError> {
    let d = d6_oriented(material, orientation)?;
    Ok([
        [d[0][0], d[0][1], d[0][3]],
        [d[1][0], d[1][1], d[1][3]],
        [d[3][0], d[3][1], d[3][3]],
    ])
}

/// Plane-stress 4x4 form on `[exx, eyy, ezz, gamma_xy]`.
///
/// The out-of-plane stress is identically zero (`szz = 0`), so the third row
/// and column vanish. It is used to build the six-component output vector.
pub fn plane_stress_d4(material: &Material) -> Result<[[f64; 4]; 4], FemError> {
    plane_stress_d4_oriented(material, None)
}

/// Plane-stress 4x4 form for a material orientation.
pub fn plane_stress_d4_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
) -> Result<[[f64; 4]; 4], FemError> {
    let d3 = plane_stress_d3_oriented(material, orientation)?;
    Ok([
        [d3[0][0], d3[0][1], 0.0, d3[0][2]],
        [d3[1][0], d3[1][1], 0.0, d3[1][2]],
        [0.0, 0.0, 0.0, 0.0],
        [d3[2][0], d3[2][1], 0.0, d3[2][2]],
    ])
}

/// Plane-strain 4x4 form on `[exx, eyy, ezz, gamma_xy]`.
pub fn plane_strain_d4(material: &Material) -> Result<[[f64; 4]; 4], FemError> {
    plane_strain_d4_oriented(material, None)
}

/// Plane-strain 4x4 form for a material orientation.
pub fn plane_strain_d4_oriented(
    material: &Material,
    orientation: Option<&Orientation>,
) -> Result<[[f64; 4]; 4], FemError> {
    let d = d6_oriented(material, orientation)?;
    let idx = [0usize, 1, 2, 3];
    let mut out = [[0.0; 4]; 4];
    for (i, &a) in idx.iter().enumerate() {
        for (j, &b) in idx.iter().enumerate() {
            out[i][j] = d[a][b];
        }
    }
    Ok(out)
}

/// Thermal expansion coefficient tensor at `temperature`, in global axes.
///
/// The result is an engineering Voigt vector: `[a11, a22, a33, 2 a12,
/// 2 a13, 2 a23]`.  An `*ORIENTATION` rotates the tensor with the strain
/// transform of `../src/materialdata_me.f` (lines 433-465).
///
/// This function returns the coefficient `alpha(T)`, which is independent of
/// `*EXPANSION, ZERO=`.  The reference temperature enters
/// [`thermal_strain`] / [`thermal_expansion_strain`] as
/// `alpha(T) * (T - ZERO)`, following `materialdata_me.f:246-300`.
pub fn thermal_expansion(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
) -> Result<[f64; 6], FemError> {
    let kind = material.expansion_kind.unwrap_or(DataTableKind::Isotropic);
    let components = match kind {
        DataTableKind::Isotropic => 1,
        DataTableKind::Orthotropic => 3,
        DataTableKind::Anisotropic => 6,
    };
    let records = expansion_records(material, components);
    let alpha = if records.is_empty() {
        // Fall back to the scalar `*EXPANSION` field.
        match material.expansion {
            Some(value) => vec![value],
            None => return Ok([0.0; 6]),
        }
    } else {
        interpolate_record(&records, temperature)
    };
    let mut local = [0.0; 6];
    match kind {
        DataTableKind::Isotropic => {
            let a = alpha.first().copied().unwrap_or(0.0);
            local[..3].fill(a);
        }
        DataTableKind::Orthotropic => {
            local[0] = alpha.first().copied().unwrap_or(0.0);
            local[1] = alpha.get(1).copied().unwrap_or(0.0);
            local[2] = alpha.get(2).copied().unwrap_or(0.0);
        }
        DataTableKind::Anisotropic => {
            local[0] = alpha.first().copied().unwrap_or(0.0);
            local[1] = alpha.get(1).copied().unwrap_or(0.0);
            local[2] = alpha.get(2).copied().unwrap_or(0.0);
            // `alpha_ij` is a tensor component; the engineering shear is
            // gamma_ij = 2 alpha_ij.
            local[3] = 2.0 * alpha.get(3).copied().unwrap_or(0.0);
            local[4] = 2.0 * alpha.get(4).copied().unwrap_or(0.0);
            local[5] = 2.0 * alpha.get(5).copied().unwrap_or(0.0);
        }
    }
    if let Some(orientation) = orientation
        && !kind_reduces_to_isotropic(local)
    {
        return Ok(ccx_material::rotate_strain(&orientation.matrix(), &local));
    }
    Ok(local)
}

/// One-temperature thermal expansion strain relative to `t_zero`:
/// `alpha(T) * (T - t_zero)`.
///
/// This is the single-temperature term used by the `materialdata_me.f`
/// difference for `*EXPANSION, ZERO=`: subtract the value at `T0` from the
/// value at `T1` to obtain [`thermal_strain`].
pub fn thermal_expansion_strain(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
    t_zero: f64,
) -> Result<[f64; 6], FemError> {
    thermal_expansion_strain_with_reference(
        material,
        orientation,
        temperature,
        ThermalReference::new(t_zero),
    )
}

/// [`thermal_expansion_strain`] with a [`ThermalReference`].
pub fn thermal_expansion_strain_with_reference(
    material: &Material,
    orientation: Option<&Orientation>,
    temperature: f64,
    reference: ThermalReference,
) -> Result<[f64; 6], FemError> {
    let alpha = thermal_expansion(material, orientation, temperature)?;
    let delta = reference.delta(temperature);
    let mut out = [0.0; 6];
    for (index, value) in out.iter_mut().enumerate() {
        *value = alpha[index] * delta;
    }
    if !out.iter().all(|value| value.is_finite()) {
        return Err(invalid_data(
            material,
            "thermal expansion produced a non-finite strain",
        ));
    }
    Ok(out)
}

/// Thermal strain between `t0` and `t1`:
/// `alpha(T1)(T1 - Tref) - alpha(T0)(T0 - Tref)`.
///
/// The reference `Tref` is `material.expansion_zero.unwrap_or(0.0)`
/// (`*EXPANSION, ZERO=`; `../src/expansions.f:37,71-77`).  This keeps the
/// existing signature and defaults to the old `Tref = 0` when the field is
/// `None` or `Some(0.0)`, while making the parser data visible to existing
/// callers automatically.
pub fn thermal_strain(
    material: &Material,
    t0: f64,
    t1: f64,
    orientation: Option<&Orientation>,
) -> Result<[f64; 6], FemError> {
    thermal_strain_with_reference(
        material,
        t0,
        t1,
        orientation,
        ThermalReference::from_material(material),
    )
}

/// [`thermal_strain`] with an explicit reference temperature `t_zero`.
pub fn thermal_strain_with_zero(
    material: &Material,
    t0: f64,
    t1: f64,
    orientation: Option<&Orientation>,
    t_zero: f64,
) -> Result<[f64; 6], FemError> {
    thermal_strain_with_reference(material, t0, t1, orientation, ThermalReference::new(t_zero))
}

/// [`thermal_strain`] with an explicit [`ThermalReference`].
///
/// Reproduces `../src/materialdata_me.f:246-300`:
/// `alpha(T1)*(T1 - ZERO) - alpha(T0)*(T0 - ZERO)`.  When `ZERO == 0.0`
/// the arithmetic is kept as `alpha(T1)*T1 - alpha(T0)*T0` so the result is
/// bit-for-bit identical to the previous implementation.
pub fn thermal_strain_with_reference(
    material: &Material,
    t0: f64,
    t1: f64,
    orientation: Option<&Orientation>,
    reference: ThermalReference,
) -> Result<[f64; 6], FemError> {
    let alpha0 = thermal_expansion(material, orientation, t0)?;
    let alpha1 = thermal_expansion(material, orientation, t1)?;
    let mut eth = [0.0; 6];
    if reference.zero == 0.0 {
        for (index, value) in eth.iter_mut().enumerate() {
            *value = alpha1[index] * t1 - alpha0[index] * t0;
        }
    } else {
        let d0 = reference.delta(t0);
        let d1 = reference.delta(t1);
        for (index, value) in eth.iter_mut().enumerate() {
            *value = alpha1[index] * d1 - alpha0[index] * d0;
        }
    }
    if !eth.iter().all(|value| value.is_finite()) {
        return Err(invalid_data(
            material,
            "thermal expansion produced a non-finite strain",
        ));
    }
    Ok(eth)
}

/// Multiply a 6x6 matrix by a 6-vector.
pub fn mul_d6(d: &[[f64; 6]; 6], v: &[f64; 6]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (i, o) in out.iter_mut().enumerate() {
        for (j, vj) in v.iter().enumerate() {
            *o += d[i][j] * vj;
        }
    }
    out
}

/// Multiply a 4x4 matrix by a 4-vector.
pub fn mul_d4(d: &[[f64; 4]; 4], v: &[f64; 4]) -> [f64; 4] {
    let mut out = [0.0; 4];
    for (i, o) in out.iter_mut().enumerate() {
        for (j, vj) in v.iter().enumerate() {
            *o += d[i][j] * vj;
        }
    }
    out
}

/// Multiply a 3x3 matrix by a 3-vector.
pub fn mul_d3(d: &[[f64; 3]; 3], v: &[f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (i, o) in out.iter_mut().enumerate() {
        for (j, vj) in v.iter().enumerate() {
            *o += d[i][j] * vj;
        }
    }
    out
}

fn isotropic_d6(young: f64, poisson: f64) -> [[f64; 6]; 6] {
    let lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let mu = young / (2.0 * (1.0 + poisson));
    let d = lambda + 2.0 * mu;
    [
        [d, lambda, lambda, 0.0, 0.0, 0.0],
        [lambda, d, lambda, 0.0, 0.0, 0.0],
        [lambda, lambda, d, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, mu, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, mu, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, mu],
    ]
}

fn condense_plane_stress(d: &[[f64; 6]; 6]) -> [[f64; 3]; 3] {
    let idx = [0usize, 1, 3];
    let d22 = d[2][2];
    if d22.abs() <= f64::MIN_POSITIVE {
        return [
            [d[0][0], d[0][1], d[0][3]],
            [d[1][0], d[1][1], d[1][3]],
            [d[3][0], d[3][1], d[3][3]],
        ];
    }
    let mut out = [[0.0; 3]; 3];
    for (i, &a) in idx.iter().enumerate() {
        for (j, &b) in idx.iter().enumerate() {
            out[i][j] = d[a][b] - d[a][2] * d[2][b] / d22;
        }
    }
    out
}

fn isotropic_at(elastic: &Elastic, temperature: f64) -> Result<(f64, f64), FemError> {
    let records: Vec<ElasticRecord> = elastic
        .table
        .iter()
        .filter(|row| row.len() >= 2)
        .map(|row| ElasticRecord {
            constants: vec![row[0], row[1]],
            temperature: row.get(2).copied().unwrap_or(0.0),
        })
        .collect();
    let (young, poisson) = if records.is_empty() {
        (elastic.young, elastic.poisson)
    } else {
        let values = interpolate_record(&records, temperature);
        (
            values.first().copied().unwrap_or(elastic.young),
            values.get(1).copied().unwrap_or(elastic.poisson),
        )
    };
    if !young.is_finite()
        || young <= 0.0
        || !poisson.is_finite()
        || poisson <= -1.0
        || poisson >= 0.5
    {
        return Err(FemError::InvalidElastic { young, poisson });
    }
    Ok((young, poisson))
}

fn anisotropic_at(
    material: &Material,
    elastic: &Elastic,
    kind: ElasticModelKind,
    temperature: f64,
) -> Result<[[f64; 6]; 6], FemError> {
    let records = elastic_records(elastic, kind);
    if records.is_empty() {
        return Err(invalid_data(material, "empty *ELASTIC table"));
    }
    let matrices: Vec<[[f64; 6]; 6]> = records
        .iter()
        .map(|record| record_d6(material, kind, &record.constants).map(|model| model.d_matrix()))
        .collect::<Result<_, _>>()?;
    if matrices.len() == 1 {
        return Ok(matrices[0]);
    }
    let temperatures: Vec<f64> = records.iter().map(|r| r.temperature).collect();
    let (i0, i1, factor) = interpolation_interval(&temperatures, temperature);
    let mut d = [[0.0; 6]; 6];
    for (row, values) in d.iter_mut().enumerate() {
        for (col, value) in values.iter_mut().enumerate() {
            *value =
                matrices[i0][row][col] + (matrices[i1][row][col] - matrices[i0][row][col]) * factor;
        }
    }
    Ok(d)
}

fn record_d6(
    material: &Material,
    kind: ElasticModelKind,
    constants: &[f64],
) -> Result<OrthotropicElastic, FemError> {
    let needed = match kind {
        ElasticModelKind::Isotropic => 2,
        ElasticModelKind::Orthotropic | ElasticModelKind::EngineeringConstants => ORTHO_CONSTANTS,
        ElasticModelKind::Anisotropic => ANISO_CONSTANTS,
    };
    if constants.len() < needed {
        return Err(invalid_data(
            material,
            format!(
                "{kind:?} elasticity needs {needed} constants, found {}",
                constants.len()
            ),
        ));
    }
    let model = match kind {
        ElasticModelKind::Isotropic => OrthotropicElastic::isotropic(constants[0], constants[1]),
        ElasticModelKind::Orthotropic => {
            let mut values = [0.0; ORTHO_CONSTANTS];
            values.copy_from_slice(&constants[..ORTHO_CONSTANTS]);
            OrthotropicElastic::from_orthotropic(&values)
                .map_err(|error| invalid_data(material, format!("{error}")))?
        }
        ElasticModelKind::EngineeringConstants => {
            let mut values = [0.0; ORTHO_CONSTANTS];
            values.copy_from_slice(&constants[..ORTHO_CONSTANTS]);
            OrthotropicElastic::from_engineering_constants(&values)
                .map_err(|error| invalid_data(material, format!("{error}")))?
        }
        ElasticModelKind::Anisotropic => {
            let mut values = [0.0; ANISO_CONSTANTS];
            values.copy_from_slice(&constants[..ANISO_CONSTANTS]);
            OrthotropicElastic::from_anisotropic(&values)
                .map_err(|error| invalid_data(material, format!("{error}")))?
        }
    };
    Ok(model)
}

fn elastic_records(elastic: &Elastic, kind: ElasticModelKind) -> Vec<ElasticRecord> {
    let table = &elastic.table;
    match kind {
        ElasticModelKind::Isotropic => table
            .iter()
            .filter(|row| row.len() >= 2)
            .map(|row| ElasticRecord {
                constants: vec![row[0], row[1]],
                temperature: row.get(2).copied().unwrap_or(0.0),
            })
            .collect(),
        ElasticModelKind::Orthotropic | ElasticModelKind::EngineeringConstants => {
            if table.len() == 1 && table[0].len() >= ORTHO_CONSTANTS {
                vec![ElasticRecord {
                    constants: table[0][..ORTHO_CONSTANTS].to_vec(),
                    temperature: table[0].get(ORTHO_CONSTANTS).copied().unwrap_or(0.0),
                }]
            } else {
                table
                    .chunks(2)
                    .filter(|pair| !pair[0].is_empty())
                    .filter_map(|pair| {
                        let mut constants = pair[0].clone();
                        let second = pair.get(1)?;
                        constants.push(second.first().copied()?);
                        Some(ElasticRecord {
                            constants,
                            temperature: second.get(1).copied().unwrap_or(0.0),
                        })
                    })
                    .collect()
            }
        }
        ElasticModelKind::Anisotropic => {
            if table.len() == 1 && table[0].len() >= ANISO_CONSTANTS {
                vec![ElasticRecord {
                    constants: table[0][..ANISO_CONSTANTS].to_vec(),
                    temperature: table[0].get(ANISO_CONSTANTS).copied().unwrap_or(0.0),
                }]
            } else {
                table
                    .chunks(3)
                    .filter(|set| set[0].len() >= 8)
                    .filter_map(|set| {
                        let mut constants = set[0].clone();
                        constants.extend_from_slice(&set.get(1)?[..8.min(set.get(1)?.len())]);
                        let third = set.get(2)?;
                        constants.extend_from_slice(&third[..5.min(third.len())]);
                        Some(ElasticRecord {
                            constants,
                            temperature: third.get(5).copied().unwrap_or(0.0),
                        })
                    })
                    .collect()
            }
        }
    }
}

fn expansion_records(material: &Material, components: usize) -> Vec<ElasticRecord> {
    if !material.expansion_table_rows.is_empty() {
        return material
            .expansion_table_rows
            .iter()
            .filter(|row| row.len() >= components)
            .map(|row| ElasticRecord {
                constants: row[..components].to_vec(),
                temperature: row.get(components).copied().unwrap_or(0.0),
            })
            .collect();
    }
    if !material.expansion_table.is_empty() {
        return material
            .expansion_table
            .iter()
            .map(|&(alpha, temperature)| ElasticRecord {
                constants: vec![alpha],
                temperature,
            })
            .collect();
    }
    Vec::new()
}

fn interpolation_interval(temperatures: &[f64], value: f64) -> (usize, usize, f64) {
    let last = temperatures.len() - 1;
    if value <= temperatures[0] {
        return (0, 0, 0.0);
    }
    if value >= temperatures[last] {
        return (last, last, 0.0);
    }
    for i in 0..last {
        let t0 = temperatures[i];
        let t1 = temperatures[i + 1];
        if value <= t1 {
            if (t1 - t0).abs() <= f64::MIN_POSITIVE {
                return (i, i, 0.0);
            }
            return (i, i + 1, (value - t0) / (t1 - t0));
        }
    }
    (last, last, 0.0)
}

fn interpolate_record(records: &[ElasticRecord], temperature: f64) -> Vec<f64> {
    if records.len() == 1 {
        return records[0].constants.clone();
    }
    let temperatures: Vec<f64> = records.iter().map(|r| r.temperature).collect();
    let (i0, i1, factor) = interpolation_interval(&temperatures, temperature);
    if i0 == i1 {
        return records[i0].constants.clone();
    }
    let mut out = records[i0].constants.clone();
    for (index, value) in out.iter_mut().enumerate() {
        let a = records[i0].constants.get(index).copied().unwrap_or(0.0);
        let b = records[i1].constants.get(index).copied().unwrap_or(a);
        *value = a + (b - a) * factor;
    }
    out
}

fn kind_reduces_to_isotropic(alpha: [f64; 6]) -> bool {
    (alpha[0] - alpha[1]).abs() <= f64::EPSILON
        && (alpha[1] - alpha[2]).abs() <= f64::EPSILON
        && alpha[3] == 0.0
        && alpha[4] == 0.0
        && alpha[5] == 0.0
}

fn invalid_data(material: &Material, reason: impl Into<String>) -> FemError {
    FemError::InvalidElasticData {
        name: material.name.clone(),
        reason: reason.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::Elastic;

    fn steel() -> Material {
        Material {
            name: "STEEL".into(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            density: Some(7.8e-9),
            ..Material::default()
        }
    }

    fn ortho_material(kind: ElasticType, rows: Vec<Vec<f64>>) -> Material {
        Material {
            name: "ORTHO".into(),
            elastic: Some(Elastic {
                kind,
                young: rows[0][0],
                poisson: rows[0].get(1).copied().unwrap_or(0.0),
                table: rows,
            }),
            ..Material::default()
        }
    }

    #[test]
    fn symmetry_and_positive_definiteness() {
        let m = steel();
        let d = d6(&m).unwrap();
        for (i, row) in d.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                assert!((v - d[j][i]).abs() < 1e-9);
            }
        }
        let s = mul_d6(&d, &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!(s[0] > 0.0 && s[1] > 0.0);
        assert!((s[1] / s[0] - 0.3 / 0.7).abs() < 1e-12);
    }

    #[test]
    fn plane_stress_vs_strain() {
        let m = steel();
        let (e, nu) = elastic_params(&m).unwrap();
        let d4s = plane_stress_d4(&m).unwrap();
        let d4e = plane_strain_d4(&m).unwrap();
        let strain = [1e-3, 0.0, 0.0, 0.0];
        let s = mul_d4(&d4s, &strain);
        let p = mul_d4(&d4e, &strain);
        assert!(s[2].abs() < 1e-9, "plane stress szz must vanish");
        assert!((p[0] - e * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu)) * 1e-3).abs() < 1e-9);
        assert!(p[2] > 0.0);
        assert!((p[2] - nu * (p[0] + p[1])).abs() < 1e-9);
    }

    #[test]
    fn missing_or_nonisotropic_material() {
        let mut m = steel();
        m.elastic = None;
        assert!(matches!(
            elastic_params(&m),
            Err(FemError::MissingElastic { .. })
        ));

        let mut m = steel();
        if let Some(e) = m.elastic.as_mut() {
            e.kind = ElasticType::Orthotropic;
        }
        assert!(matches!(
            elastic_params(&m),
            Err(FemError::NonIsotropic { .. })
        ));
    }

    #[test]
    fn ortho_deck_rows_are_classified_and_assemble_d() {
        // Two physical lines: eight constants + D2323 (no temperature).
        let m = ortho_material(
            ElasticType::Isotropic,
            vec![
                vec![
                    500_000.0, 157_200.0, 500_000.0, 157_200.0, 157_200.0, 500_000.0, 126_200.0,
                    126_200.0,
                ],
                vec![126_200.0],
            ],
        );
        assert_eq!(
            elastic_model_kind(&m).unwrap(),
            ElasticModelKind::Orthotropic
        );
        let d = d6(&m).unwrap();
        assert_eq!(d[0][0], 500_000.0);
        assert_eq!(d[0][1], 157_200.0);
        assert_eq!(d[0][2], 157_200.0);
        assert_eq!(d[3][3], 126_200.0);
        assert_eq!(d[5][5], 126_200.0);
    }

    #[test]
    fn aniso_deck_rows_are_classified() {
        let mut rows = vec![vec![0.0; 8], vec![0.0; 8], vec![0.0; 5]];
        rows[0][0] = 300_000.0;
        rows[0][1] = 110_000.0;
        rows[0][2] = 320_000.0;
        rows[0][3] = 130_000.0;
        rows[0][4] = 140_000.0;
        rows[0][5] = 350_000.0;
        rows[0][6] = 0.0;
        rows[0][7] = 0.0;
        rows[1][1] = 300_000.0;
        rows[1][6] = 300_000.0;
        rows[2][4] = 300_000.0;
        let m = ortho_material(ElasticType::Isotropic, rows);
        assert_eq!(
            elastic_model_kind(&m).unwrap(),
            ElasticModelKind::Anisotropic
        );
        assert_eq!(d6(&m).unwrap()[0][0], 300_000.0);
    }

    #[test]
    fn anisotropic_deck_constants_are_positive_definite() {
        // `../test/aniso.inp`, 21 constants in three physical lines.
        let m = ortho_material(
            ElasticType::Isotropic,
            vec![
                vec![
                    300_000.0, 110_000.0, 320_000.0, 130_000.0, 140_000.0, 350_000.0, 160_000.0,
                    170_000.0,
                ],
                vec![
                    180_000.0, 390_000.0, 200_000.0, 210_000.0, 220_000.0, 230_000.0, 440_000.0,
                    250_000.0,
                ],
                vec![260_000.0, 270_000.0, 280_000.0, 290_000.0, 500_000.0],
            ],
        );
        assert_eq!(
            elastic_model_kind(&m).unwrap(),
            ElasticModelKind::Anisotropic
        );
        let d = d6(&m).unwrap();
        assert_eq!(d[0][3], 160_000.0);
        assert_eq!(d[0][4], 200_000.0);
        assert_eq!(d[3][3], 390_000.0);
        assert_eq!(d[5][5], 500_000.0);
    }

    #[test]
    fn engineering_constants_round_trip() {
        let rows = vec![
            vec![
                140_000.0, 10_000.0, 10_000.0, 0.3, 0.3, 0.3, 5_000.0, 5_000.0,
            ],
            vec![4_000.0],
        ];
        let m = ortho_material(ElasticType::EngineeringConstants, rows);
        let d = d6(&m).unwrap();
        // D1111 = E1 (1 - nu23 nu32) gam; check against the orthotropic
        // constructor with the values of `../src/elastics.f`.
        let reference = OrthotropicElastic::from_engineering_constants(&[
            140_000.0, 10_000.0, 10_000.0, 0.3, 0.3, 0.3, 5_000.0, 5_000.0, 4_000.0,
        ])
        .unwrap();
        for (i, row) in d.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                assert!((value - reference.d_matrix()[i][j]).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn plane_stress_ortho_condenses_szz() {
        let rows = vec![
            vec![
                500_000.0, 157_200.0, 400_000.0, 120_000.0, 100_000.0, 300_000.0, 126_200.0,
                110_000.0,
            ],
            vec![90_000.0],
        ];
        let m = ortho_material(ElasticType::Orthotropic, rows);
        let d = d6(&m).unwrap();
        let d3 = plane_stress_d3(&m).unwrap();
        // Pick in-plane strain, recover ezz from the plane-stress condition
        // and verify the full 3D stress has szz = 0 and the same in-plane
        // components as the reduced matrix.
        let e = [1e-3, 2e-4, 4e-4];
        let ezz = -(d[2][0] * e[0] + d[2][1] * e[1] + d[2][3] * e[2]) / d[2][2];
        let full = mul_d6(&d, &[e[0], e[1], ezz, e[2], 0.0, 0.0]);
        assert!(full[2].abs() < 1e-8);
        let reduced = mul_d3(&d3, &e);
        assert!((full[0] - reduced[0]).abs() < 1e-8);
        assert!((full[1] - reduced[1]).abs() < 1e-8);
        assert!((full[3] - reduced[2]).abs() < 1e-8);
    }

    #[test]
    fn orientation_rotates_ortho_tensor() {
        let rows = vec![
            vec![
                500_000.0, 157_200.0, 400_000.0, 120_000.0, 100_000.0, 300_000.0, 126_200.0,
                110_000.0,
            ],
            vec![90_000.0],
        ];
        let m = ortho_material(ElasticType::Orthotropic, rows);
        let o = Orientation {
            name: "ROT".into(),
            point_a: [0.0, 1.0, 0.0],
            point_b: [1.0, 0.0, 0.0],
            rotation_deg: 0.0,
            distribution: None,
        };
        let rotated = d6_oriented(&m, Some(&o)).unwrap();
        let local = d6(&m).unwrap();
        // Local x is global y: D'_yyyy = D_xxxx.
        assert!((rotated[1][1] - local[0][0]).abs() < 1e-9);
        assert!((rotated[0][0] - local[1][1]).abs() < 1e-9);
    }

    #[test]
    fn anisotropic_expansion_tensor_rotation() {
        // alpha = (1, 2, 3) e-5 in local axes, rotated so that local x is
        // global y.
        let mut m = ortho_material(ElasticType::Isotropic, vec![vec![210_000.0, 0.3]]);
        m.expansion_kind = Some(DataTableKind::Orthotropic);
        m.expansion_table_rows = vec![vec![1e-5, 2e-5, 3e-5, 0.0]];
        m.expansion = Some(1e-5);
        let o = Orientation {
            name: "ROT".into(),
            point_a: [0.0, 1.0, 0.0],
            point_b: [1.0, 0.0, 0.0],
            rotation_deg: 0.0,
            distribution: None,
        };
        let alpha = thermal_expansion(&m, Some(&o), 0.0).unwrap();
        assert!((alpha[0] - 2e-5).abs() < 1e-15);
        assert!((alpha[1] - 1e-5).abs() < 1e-15);
        assert!((alpha[2] - 3e-5).abs() < 1e-15);
        let eth = thermal_strain(&m, 0.0, 100.0, Some(&o)).unwrap();
        assert!((eth[0] - 2e-3).abs() < 1e-15);
        assert!((eth[1] - 1e-3).abs() < 1e-15);
    }

    #[test]
    fn anisotropic_shear_expansion_doubles_engineering_component() {
        let mut m = ortho_material(ElasticType::Isotropic, vec![vec![210_000.0, 0.3]]);
        m.expansion_kind = Some(DataTableKind::Anisotropic);
        m.expansion_table_rows = vec![vec![1e-5, 2e-5, 3e-5, 4e-6, 5e-6, 6e-6, 0.0]];
        let alpha = thermal_expansion(&m, None, 0.0).unwrap();
        assert!((alpha[3] - 8e-6).abs() < 1e-18);
        assert!((alpha[4] - 1e-5).abs() < 1e-18);
        assert!((alpha[5] - 1.2e-5).abs() < 1e-18);
    }
}
