//! Mohr-Coulomb perfect plasticity in principal stress space.
//!
//! # Model (source: `src/mohrcoulomb.f`, `doc/CalculiX.tex` §"Mohr-Coulomb
//! plasticity")
//!
//! With the principal stresses ordered `sigma_1 >= sigma_2 >= sigma_3`
//! (tension positive, the CalculiX convention), the yield surface is the
//! pyramid
//!
//! ```text
//! f = k sigma_1 - sigma_3 - 2 c sqrt(k) = 0 ,
//! k = (1 + sin(phi)) / (1 - sin(phi)) ,
//! ```
//!
//! and the non-associated plastic potential is
//!
//! ```text
//! g = m sigma_1 - sigma_3 ,   m = (1 + sin(psi)) / (1 - sin(psi)) .
//! ```
//!
//! All six faces are obtained by permuting the principal stresses, exactly as
//! described in the manual.  The apex is at
//! `sigma_1 = sigma_2 = sigma_3 = c / tan(phi)`.
//!
//! The return mapping works in principal stress space (the manual's
//! "reduction to vectors").  Because both surfaces are linear and the
//! elasticity is isotropic, the return to one face, to an edge (two faces) or
//! to the apex is a small linear system; this implementation enumerates those
//! candidates and keeps the admissible one closest to the trial stress.  That
//! is the exact closest-point return of the classical Mohr-Coulomb pyramid
//! (Sørensen/Clausen algorithms described in the manual), without the
//! hardening curve.
//!
//! Plasticity is perfectly plastic by default; [`MohrCoulomb::with_hardening`]
//! / [`MohrCoulomb::from_material`] attach the `*MOHR COULOMB HARDENING`
//! table `cohesion(eps_peq)` (linear interpolation, constant outside the table,
//! as the `ident` lookup of `src/mohrcoulomb.f`).
//!
//! # State
//!
//! `plastic_strain`, `eq_plastic`; everything else is untouched.
//! The equivalent plastic strain increment is
//! `Delta epsilon_peq = sqrt(2/3) ||Delta epsilon_p||`, which for a face
//! return equals `sqrt(2(1+m^2)/3) Delta gamma`, matching the manual's
//! `m* = sqrt(2(1+m^2)/3)`.
//!
//! # Tangent
//!
//! The algorithmic tangent of the multi-surface return is obtained by central
//! differences of the complete return map ([`numerical_tangent`]).  The
//! principal-space closed form is not used because the rotation of the
//! eigenvectors contributes to the fourth-order tensor; the central-difference
//! tangent is the exact derivative of the implemented algorithm.

use crate::voigt::{
    d6_iso, lame, mat_vec, principal_stress, strain_from_principal, stress_from_principal,
    tensor_norm,
};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, numerical_tangent,
    validate_angle, validate_isotropic,
};

/// Mohr-Coulomb material with an optional tabulated cohesion hardening curve.
#[derive(Debug, Clone, PartialEq)]
pub struct MohrCoulomb {
    /// Young's modulus `E > 0`.
    pub young: f64,
    /// Poisson's ratio `-1 < nu < 0.5`.
    pub poisson: f64,
    /// Cohesion `c >= 0` at zero plastic strain (constant if no curve).
    pub cohesion: f64,
    /// Friction angle `phi` in degrees, `0 <= phi < 90`.
    pub friction_angle: f64,
    /// Dilation angle `psi` in degrees, `-90 < psi < 90`.
    pub dilation_angle: f64,
    /// `*MOHR COULOMB HARDENING` curve `(plastic strain, cohesion)`.
    ///
    /// Empty for a perfectly plastic constant-cohesion material.
    pub hardening: Vec<(f64, f64)>,
}

/// One pyramid face in the ordered principal basis.
#[derive(Clone, Copy)]
struct Face {
    /// Normal `a` of the yield plane.
    a: [f64; 3],
    /// Normal `b` of the plastic potential.
    b: [f64; 3],
    /// `D b`.
    db: [f64; 3],
}

/// A candidate stress state returned by the multi-surface projection.
struct Candidate {
    stress: [f64; 3],
    multiplier: [f64; 3],
    apex: bool,
}

/// `(principal stress, principal plastic increment, eq increment, apex)`.
type PrincipalReturn = ([f64; 3], [f64; 3], f64, bool);

impl MohrCoulomb {
    /// Validate and create a Mohr-Coulomb material.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for `E`, `nu`, `c`, `phi` or `psi`
    /// outside their admissible ranges.  `src/mohrcoulomb.f` rejects a
    /// non-positive cohesion in the same way.
    pub fn new(
        young: f64,
        poisson: f64,
        cohesion: f64,
        friction_angle: f64,
        dilation_angle: f64,
    ) -> Result<Self, AdvancedError> {
        validate_isotropic(young, poisson)?;
        if !cohesion.is_finite() || cohesion < 0.0 {
            return Err(AdvancedError::InvalidParameter {
                name: "cohesion",
                value: cohesion,
                reason: "must be finite and non-negative",
            });
        }
        validate_angle("friction_angle", friction_angle, 0.0, 90.0)?;
        validate_angle("dilation_angle", dilation_angle, -90.0, 90.0)?;
        Ok(Self {
            young,
            poisson,
            cohesion,
            friction_angle,
            dilation_angle,
            hardening: Vec::new(),
        })
    }

    /// Attach a `*MOHR COULOMB HARDENING` curve `(plastic strain, cohesion)`.
    ///
    /// Rows are sorted by plastic strain; the curve must have strictly
    /// increasing plastic strain and non-decreasing cohesion (softening is
    /// not part of the source's `ident` lookup).
    pub fn with_hardening(mut self, mut hardening: Vec<(f64, f64)>) -> Result<Self, AdvancedError> {
        hardening.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        for &(ep, cohesion) in &hardening {
            if !ep.is_finite() || !cohesion.is_finite() || ep < 0.0 || cohesion < 0.0 {
                return Err(AdvancedError::InvalidParameter {
                    name: "hardening",
                    value: cohesion,
                    reason: "hardening rows need finite non-negative plastic strain and cohesion",
                });
            }
        }
        for pair in hardening.windows(2) {
            if pair[1].0 <= pair[0].0 {
                return Err(AdvancedError::InvalidParameter {
                    name: "hardening",
                    value: pair[1].0,
                    reason: "plastic strain must be strictly increasing",
                });
            }
            if pair[1].1 < pair[0].1 {
                return Err(AdvancedError::InvalidParameter {
                    name: "hardening",
                    value: pair[1].1,
                    reason: "cohesion hardening must be non-decreasing",
                });
            }
        }
        if let Some(&(_, first)) = hardening.first() {
            self.cohesion = first;
        }
        self.hardening = hardening;
        Ok(self)
    }

    /// Cohesion and its derivative at equivalent plastic strain `ep`
    /// (`ident` lookup of `../src/mohrcoulomb.f`: constant outside the table).
    #[must_use]
    pub fn cohesion_at(&self, ep: f64) -> (f64, f64) {
        let table = &self.hardening;
        if table.is_empty() {
            return (self.cohesion, 0.0);
        }
        if ep < table[0].0 {
            return (table[0].1, 0.0);
        }
        let last = table[table.len() - 1];
        if ep >= last.0 {
            return (last.1, 0.0);
        }
        let mut i = 0;
        while i + 1 < table.len() && table[i + 1].0 <= ep {
            i += 1;
        }
        let (x0, y0) = table[i];
        let (x1, y1) = table[i + 1];
        let slope = (y1 - y0) / (x1 - x0);
        (y0 + slope * (ep - x0), slope)
    }

    /// Build from a parsed `ccx_model::Material`.
    ///
    /// Reads `*ELASTIC` (isotropic) and `*MOHR COULOMB` /
    /// `*MOHR COULOMB HARDENING` (`../src/mohrcoulombs.f`,
    /// `../src/mohrcoulombhardenings.f`).  The first temperature curve of the
    /// hardening table is used, as the source evaluates `plconloc` at the
    /// point temperature before the return.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        use ccx_model::ElasticType;
        let elastic = material
            .elastic
            .as_ref()
            .ok_or(AdvancedError::MissingData { what: "*ELASTIC" })?;
        if elastic.kind != ElasticType::Isotropic {
            return Err(AdvancedError::UnsupportedModel {
                name: format!(
                    "Mohr-Coulomb with *ELASTIC type {:?} (source requires isotropic elasticity)",
                    elastic.kind
                ),
            });
        }
        let mohr = material
            .mohr_coulomb
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*MOHR COULOMB",
            })?;
        let cohesion = if let Some(hardening) = &mohr.hardening {
            let first_temperature = hardening.rows.first().map_or(0.0, |row| row.temperature);
            let mut curve: Vec<(f64, f64)> = hardening
                .rows
                .iter()
                .filter(|row| (row.temperature - first_temperature).abs() <= f64::EPSILON)
                .map(|row| (row.plastic_strain, row.cohesion))
                .collect();
            if curve.is_empty() {
                mohr.cohesion
            } else {
                curve.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
                let initial = curve[0].1;
                let model = Self::new(
                    elastic.young,
                    elastic.poisson,
                    initial,
                    mohr.friction_angle,
                    mohr.dilation_angle,
                )?
                .with_hardening(curve)?;
                return Ok(model);
            }
        } else {
            mohr.cohesion
        };
        Self::new(
            elastic.young,
            elastic.poisson,
            cohesion,
            mohr.friction_angle,
            mohr.dilation_angle,
        )
    }

    /// `(k, m)` of the yield surface and plastic potential.
    #[must_use]
    pub fn coefficients(&self) -> (f64, f64) {
        let phi = self.friction_angle.to_radians();
        let psi = self.dilation_angle.to_radians();
        let k = (1.0 + phi.sin()) / (1.0 - phi.sin());
        let m = (1.0 + psi.sin()) / (1.0 - psi.sin());
        (k, m)
    }

    /// Apex `c / tan(phi)` (`+infinity` for a frictionless material).
    #[must_use]
    pub fn apex_stress(&self) -> f64 {
        let phi = self.friction_angle.to_radians();
        if phi.sin().abs() < 1.0e-12 {
            f64::INFINITY
        } else {
            self.cohesion / phi.tan()
        }
    }

    /// Elasticity matrix.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        d6_iso(self.young, self.poisson)
    }

    /// Yield function: maximum over the six ordered faces.
    #[must_use]
    pub fn yield_function(&self, stress: &Stress6) -> f64 {
        let (k, _) = self.coefficients();
        let (values, _) = principal_stress(stress);
        let rhs = 2.0 * self.cohesion * k.sqrt();
        let mut best = f64::NEG_INFINITY;
        for i in 0..3 {
            for j in 0..3 {
                if i != j {
                    best = best.max(k * values[i] - values[j] - rhs);
                }
            }
        }
        best
    }

    fn faces(&self) -> [Face; 3] {
        let (k, m) = self.coefficients();
        let (lambda, mu) = lame(self.young, self.poisson);
        let d3 = [
            [lambda + 2.0 * mu, lambda, lambda],
            [lambda, lambda + 2.0 * mu, lambda],
            [lambda, lambda, lambda + 2.0 * mu],
        ];
        let mut faces = [
            Face {
                a: [k, 0.0, -1.0],
                b: [m, 0.0, -1.0],
                db: [0.0; 3],
            },
            Face {
                a: [k, -1.0, 0.0],
                b: [m, -1.0, 0.0],
                db: [0.0; 3],
            },
            Face {
                a: [0.0, k, -1.0],
                b: [0.0, m, -1.0],
                db: [0.0; 3],
            },
        ];
        for face in &mut faces {
            for (i, value) in face.db.iter_mut().enumerate() {
                *value = d3[i][0] * face.b[0] + d3[i][1] * face.b[1] + d3[i][2] * face.b[2];
            }
        }
        faces
    }

    /// Solve the `n x n` subsystem `A d = rhs` with partial pivoting.
    fn solve(a: &[[f64; 3]; 3], rhs: &[f64; 3], n: usize) -> Option<[f64; 3]> {
        let mut m = *a;
        let mut x = *rhs;
        for col in 0..n {
            let mut pivot = col;
            let mut best = m[col][col].abs();
            for (r, row) in m.iter().enumerate().skip(col + 1) {
                if row[col].abs() > best {
                    best = row[col].abs();
                    pivot = r;
                }
            }
            if !best.is_finite() || best <= f64::MIN_POSITIVE {
                return None;
            }
            if pivot != col {
                m.swap(col, pivot);
                x.swap(col, pivot);
            }
            let diagonal = m[col][col];
            for value in m[col].iter_mut().skip(col) {
                *value /= diagonal;
            }
            x[col] /= diagonal;
            for r in 0..n {
                if r == col {
                    continue;
                }
                let factor = m[r][col];
                if factor == 0.0 {
                    continue;
                }
                for c in col..n {
                    m[r][c] -= factor * m[col][c];
                }
                x[r] -= factor * x[col];
            }
        }
        Some(x)
    }

    /// Return mapping in the ordered principal basis.
    ///
    /// Returns the principal stress, the principal plastic-strain increment,
    /// the equivalent plastic-strain increment and a flag telling whether the
    /// return went to the apex (in which case the caller must use the full
    /// trial elastic strain as plastic increment).
    fn return_with_cohesion(
        &self,
        sigma_trial: &[f64; 3],
        cohesion: f64,
    ) -> Result<Option<PrincipalReturn>, ()> {
        let (k, _) = self.coefficients();
        let faces = self.faces();
        let rhs = 2.0 * cohesion * k.sqrt();
        let mut f_trial = [0.0; 3];
        for (value, face) in f_trial.iter_mut().zip(faces.iter()) {
            *value = face.a[0] * sigma_trial[0]
                + face.a[1] * sigma_trial[1]
                + face.a[2] * sigma_trial[2]
                - rhs;
        }
        let scale = 1.0 + rhs.abs() + sigma_trial.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
        let tolerance = 1.0e-9 * scale;
        if f_trial.iter().all(|f| *f <= tolerance) {
            return Ok(None);
        }

        // All faces produce a candidate; edges and the apex are added below.
        let subsets: [&[usize]; 7] = [&[0], &[1], &[2], &[0, 1], &[0, 2], &[1, 2], &[0, 1, 2]];
        let mut best: Option<(f64, Candidate)> = None;

        for subset in subsets {
            let n = subset.len();
            let mut a = [[0.0; 3]; 3];
            let mut b = [0.0; 3];
            for (row, &face_j) in subset.iter().enumerate() {
                b[row] = f_trial[face_j];
                for (col, &face_i) in subset.iter().enumerate() {
                    a[row][col] = faces[face_j].a[0] * faces[face_i].db[0]
                        + faces[face_j].a[1] * faces[face_i].db[1]
                        + faces[face_j].a[2] * faces[face_i].db[2];
                }
            }
            let Some(solution) = Self::solve(&a, &b, n) else {
                continue;
            };
            let mut stress = *sigma_trial;
            let mut multiplier = [0.0; 3];
            let mut admissible = true;
            for (slot, &face_i) in subset.iter().enumerate() {
                let value = solution[slot];
                if !value.is_finite() || value < -tolerance {
                    admissible = false;
                    break;
                }
                multiplier[face_i] = value;
                for (component, dbi) in faces[face_i].db.iter().enumerate() {
                    stress[component] -= value * dbi;
                }
            }
            if !admissible {
                continue;
            }
            // Every face of the pyramid must be satisfied.
            for face in &faces {
                let value =
                    face.a[0] * stress[0] + face.a[1] * stress[1] + face.a[2] * stress[2] - rhs;
                if value > tolerance {
                    admissible = false;
                    break;
                }
            }
            // The six permutations are required because the returned stress is
            // no longer sorted.
            for i in 0..3 {
                for j in 0..3 {
                    if i != j && k * stress[i] - stress[j] - rhs > tolerance {
                        admissible = false;
                    }
                }
            }
            if !admissible {
                continue;
            }
            let distance: f64 = stress
                .iter()
                .zip(sigma_trial.iter())
                .map(|(a, b)| (a - b) * (a - b))
                .sum();
            if best
                .as_ref()
                .is_none_or(|(best_distance, _)| distance < *best_distance)
            {
                best = Some((
                    distance,
                    Candidate {
                        stress,
                        multiplier,
                        apex: false,
                    },
                ));
            }
        }

        // Apex projection.
        let apex = if self.friction_angle.sin().abs() < 1.0e-12 {
            f64::INFINITY
        } else {
            cohesion / self.friction_angle.to_radians().tan()
        };
        if apex.is_finite() {
            let stress = [apex; 3];
            let mut admissible = true;
            for i in 0..3 {
                for j in 0..3 {
                    if i != j && k * stress[i] - stress[j] - rhs > tolerance {
                        admissible = false;
                    }
                }
            }
            if admissible {
                let distance: f64 = stress
                    .iter()
                    .zip(sigma_trial.iter())
                    .map(|(a, b)| (a - b) * (a - b))
                    .sum();
                if best
                    .as_ref()
                    .is_none_or(|(best_distance, _)| distance < *best_distance)
                {
                    best = Some((
                        distance,
                        Candidate {
                            stress,
                            multiplier: [0.0; 3],
                            apex: true,
                        },
                    ));
                }
            }
        }

        let (_, candidate) = best.ok_or(())?;
        if candidate.apex {
            // Vertex: the flow direction is not unique; the stress is
            // projected to the apex and the plastic increment is the whole
            // trial elastic strain (handled by the caller).
            return Ok(Some((candidate.stress, [0.0; 3], 0.0, true)));
        }
        let mut plastic = [0.0; 3];
        for (face, &value) in faces.iter().zip(candidate.multiplier.iter()) {
            for (component, bi) in face.b.iter().enumerate() {
                plastic[component] += value * bi;
            }
        }
        let eq = (2.0 / 3.0 * plastic.iter().map(|v| v * v).sum::<f64>()).sqrt();
        Ok(Some((candidate.stress, plastic, eq, false)))
    }

    /// Apply the cohesion hardening curve to the principal return.
    ///
    /// `return_with_cohesion` is linear for a fixed cohesion; the hardening
    /// curve makes the relevant cohesion `c(ep0 + Delta)` depend on the
    /// equivalent plastic increment.  The fixed-point iteration below is the
    /// scalar version of the Newton loop in `../src/mohrcoulomb.f`
    /// (`fiso`/`dfiso` in the face, edge and apex returns).
    fn return_principal(
        &self,
        sigma_trial: &[f64; 3],
        elastic: &Strain6,
        ep0: f64,
    ) -> Result<Option<PrincipalReturn>, ()> {
        let mut eq_guess = 0.0;
        for _ in 0..80 {
            let (cohesion, _) = self.cohesion_at(ep0 + eq_guess);
            let Some((sigma, plastic, eq, apex)) =
                self.return_with_cohesion(sigma_trial, cohesion)?
            else {
                return Ok(None);
            };
            let eq_new = if apex {
                (2.0 / 3.0f64).sqrt() * tensor_norm(elastic)
            } else {
                eq
            };
            if (eq_new - eq_guess).abs() <= 1.0e-11 * (1.0 + eq_new.abs()) {
                return Ok(Some((sigma, plastic, eq_new, apex)));
            }
            eq_guess = 0.5 * eq_guess + 0.5 * eq_new;
        }
        let (cohesion, _) = self.cohesion_at(ep0 + eq_guess);
        self.return_with_cohesion(sigma_trial, cohesion)
    }

    fn stress_only(&self, strain: &Strain6, state: &MaterialState) -> Stress6 {
        let d = self.d_matrix();
        let mut elastic = [0.0; 6];
        for (value, (total, plastic)) in elastic
            .iter_mut()
            .zip(strain.iter().zip(state.plastic_strain.iter()))
        {
            *value = total - plastic;
        }
        let sigma_trial = mat_vec(&d, &elastic);
        let (values, vectors) = principal_stress(&sigma_trial);
        match self.return_principal(&values, &elastic, state.eq_plastic) {
            Ok(Some((sigma, _, _, _))) => stress_from_principal(&sigma, &vectors),
            Ok(None) => sigma_trial,
            Err(()) => sigma_trial,
        }
    }
}

impl AdvancedMaterial for MohrCoulomb {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let d = self.d_matrix();
        if strain.iter().any(|v| !v.is_finite())
            || state.plastic_strain.iter().any(|v| !v.is_finite())
        {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let mut elastic = [0.0; 6];
        for (value, (total, plastic)) in elastic
            .iter_mut()
            .zip(strain.iter().zip(state.plastic_strain.iter()))
        {
            *value = total - plastic;
        }
        let sigma_trial = mat_vec(&d, &elastic);
        let (values, vectors) = principal_stress(&sigma_trial);

        let return_map = match self.return_principal(&values, &elastic, state.eq_plastic) {
            Ok(result) => result,
            Err(()) => return (sigma_trial, d, false),
        };
        let Some((sigma_principal, plastic_principal, eq_increment, apex)) = return_map else {
            return (sigma_trial, d, true);
        };

        let stress = stress_from_principal(&sigma_principal, &vectors);
        let (plastic_increment, eq_increment) = if apex {
            // Projection to the pyramid vertex: the whole trial elastic strain
            // becomes plastic, so the final stress is exactly the apex.
            let eq = (2.0 / 3.0f64).sqrt() * tensor_norm(&elastic);
            (elastic, eq)
        } else {
            (
                strain_from_principal(&plastic_principal, &vectors),
                eq_increment,
            )
        };
        if !eq_increment.is_finite() || plastic_increment.iter().any(|v| !v.is_finite()) {
            return (sigma_trial, d, false);
        }
        let tangent = numerical_tangent(|s, st| self.stress_only(s, st), strain, state);

        for (target, increment) in state
            .plastic_strain
            .iter_mut()
            .zip(plastic_increment.iter())
        {
            *target += increment;
        }
        state.eq_plastic += eq_increment;
        (stress, tangent, true)
    }

    fn name(&self) -> &'static str {
        "MohrCoulomb"
    }
}
