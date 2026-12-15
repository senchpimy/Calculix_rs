//! Ogden hyperelastic material (`../src/rubber.f`, `*HYPERELASTIC,OGDEN`).
//!
//! With principal stretches `lambda_i` of `C = 2E + I`, `J = lambda1 lambda2
//! lambda3` and deviatoric stretches `lbar_i = J^(-1/3) lambda_i`,
//!
//! ```text
//! U = sum_m 2 mu_m / alpha_m^2 (lbar1^alpha + lbar2^alpha + lbar3^alpha - 3)
//!     + sum_m 1/D_m (J - 1)^(2m)
//! S = 2 dU/dC = sum_i (1/lambda_i) dU/dlambda_i n_i (x) n_i .
//! ```
//!
//! `D_1 < 1e-30` is replaced by the default of `doc/CalculiX.tex`
//! (Poisson ratio 0.475); `D_m < 1e-30` for `m > 1` is rejected.  The tangent
//! is the numerical derivative of the stress map in the engineering Voigt
//! convention of this crate.

use crate::voigt::{principal_stress, stress_from_principal};
use crate::{AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, numerical_tangent};

/// Ogden hyperelastic material.
#[derive(Debug, Clone, PartialEq)]
pub struct Ogden {
    /// `(mu_m, alpha_m)` of each term.
    pub terms: Vec<(f64, f64)>,
    /// Compressibility coefficients `D_m`.
    pub d: Vec<f64>,
}

impl Ogden {
    /// Validate and create an Ogden material.
    pub fn new(terms: Vec<(f64, f64)>, mut d: Vec<f64>) -> Result<Self, AdvancedError> {
        if terms.is_empty() || terms.len() != d.len() || terms.len() > 3 {
            return Err(AdvancedError::InvalidParameter {
                name: "terms",
                value: terms.len() as f64,
                reason: "Ogden needs 1..3 terms, each with one D coefficient",
            });
        }
        for &(mu, alpha) in &terms {
            if !mu.is_finite() || mu <= 0.0 {
                return Err(AdvancedError::InvalidParameter {
                    name: "mu",
                    value: mu,
                    reason: "Ogden mu must be finite and positive",
                });
            }
            if !alpha.is_finite() || alpha == 0.0 {
                return Err(AdvancedError::InvalidParameter {
                    name: "alpha",
                    value: alpha,
                    reason: "Ogden alpha must be finite and non-zero",
                });
            }
        }
        if !d[0].is_finite() {
            return Err(AdvancedError::InvalidParameter {
                name: "d1",
                value: d[0],
                reason: "Ogden D1 must be finite",
            });
        }
        if d[0] < 1.0e-30 {
            let mu = 2.0 * terms[0].0;
            let nu = 0.475_f64;
            let kappa = 2.0 * mu * (1.0 + nu) / (3.0 * (1.0 - 2.0 * nu));
            d[0] = 2.0 / kappa;
        }
        for &value in &d[1..] {
            if !value.is_finite() || value < 1.0e-30 {
                return Err(AdvancedError::InvalidParameter {
                    name: "d",
                    value,
                    reason: "Ogden D_m for m > 1 must be finite and non-zero",
                });
            }
        }
        Ok(Self { terms, d })
    }

    /// Build from a parsed `ccx_model::Material` (`*HYPERELASTIC,OGDEN[,N=]`).
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        use ccx_model::{HyperelasticBase, HyperelasticKind};
        let hyper = material
            .hyperelastic
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*HYPERELASTIC",
            })?;
        let order = match hyper.model {
            HyperelasticKind::Ogden => 1,
            HyperelasticKind::Option2(HyperelasticBase::Ogden) => 2,
            HyperelasticKind::Option3(HyperelasticBase::Ogden) => 3,
            _ => {
                return Err(AdvancedError::UnsupportedModel {
                    name: format!("material '{}' is not *HYPERELASTIC,OGDEN", material.name),
                });
            }
        };
        let flat: Vec<f64> = hyper.table.iter().flatten().copied().collect();
        match order {
            1 => {
                if flat.len() < 3 {
                    return Err(AdvancedError::MissingData {
                        what: "Ogden N=1 needs mu, alpha, D1",
                    });
                }
                Self::new(vec![(flat[0], flat[1])], vec![flat[2]])
            }
            2 => {
                if flat.len() < 6 {
                    return Err(AdvancedError::MissingData {
                        what: "Ogden N=2 needs mu1, alpha1, mu2, alpha2, D1, D2",
                    });
                }
                Self::new(
                    vec![(flat[0], flat[1]), (flat[2], flat[3])],
                    vec![flat[4], flat[5]],
                )
            }
            _ => {
                if flat.len() < 9 {
                    return Err(AdvancedError::MissingData {
                        what: "Ogden N=3 needs 3 (mu, alpha) pairs and D1, D2, D3",
                    });
                }
                Self::new(
                    vec![(flat[0], flat[1]), (flat[2], flat[3]), (flat[4], flat[5])],
                    vec![flat[6], flat[7], flat[8]],
                )
            }
        }
    }

    fn stress_only(&self, strain: &Strain6) -> Stress6 {
        let c = [
            1.0 + 2.0 * strain[0],
            1.0 + 2.0 * strain[1],
            1.0 + 2.0 * strain[2],
            strain[3],
            strain[4],
            strain[5],
        ];
        let (values, vectors) = principal_stress(&c);
        let lambda = [
            values[0].max(0.0).sqrt(),
            values[1].max(0.0).sqrt(),
            values[2].max(0.0).sqrt(),
        ];
        let j = lambda[0] * lambda[1] * lambda[2];
        if !j.is_finite() || j <= 0.0 {
            return [0.0; 6];
        }
        let mut d_lambda = [0.0; 3];
        let mut d_vol = 0.0;
        for &(mu, alpha) in &self.terms {
            let mut sum = 0.0;
            for (i, value) in lambda.iter().enumerate() {
                let lbar = value * j.powf(-1.0 / 3.0);
                sum += lbar.powf(alpha);
                d_lambda[i] += 2.0 * mu / alpha * lbar.powf(alpha - 1.0) * j.powf(-1.0 / 3.0);
            }
            d_vol += -2.0 * mu / (3.0 * alpha) * j.powf(-alpha / 3.0 - 1.0) * sum;
        }
        for (m, dm) in self.d.iter().enumerate() {
            let power = 2 * (m + 1);
            d_vol += power as f64 / dm * (j - 1.0).powi((power - 1) as i32);
        }
        let mut principal = [0.0; 3];
        for i in 0..3 {
            d_lambda[i] += d_vol * j / lambda[i];
            principal[i] = d_lambda[i] / lambda[i];
        }
        stress_from_principal(&principal, &vectors)
    }
}

impl AdvancedMaterial for Ogden {
    fn update(
        &self,
        strain: &Strain6,
        _state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let stress = self.stress_only(strain);
        if stress.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let tangent = numerical_tangent(|e, _| self.stress_only(e), strain, &MaterialState::new());
        (stress, tangent, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "Ogden"
    }
}
