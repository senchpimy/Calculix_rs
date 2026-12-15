//! Shared Drucker-Prager cone return mapping.
//!
//! The yield surface is
//!
//! ```text
//! f(sigma) = q + 3 alpha p - k ,
//! ```
//!
//! with `q` the von Mises stress, `p = tr(sigma)/3` and tension positive.  The
//! non-associated plastic potential is `g = q + 3 alpha_psi p`, so the flow
//! direction is
//!
//! ```text
//! dot(epsilon)_p = dot(lambda) [ (3/2) s/q + alpha_psi I ] .
//! ```
//!
//! Because the deviatoric direction is preserved by the return, the implicit
//! consistency equation is linear:
//!
//! ```text
//! Delta lambda = f_trial / (3 mu + 9 K alpha alpha_psi)
//! q = q_trial - 3 mu Delta lambda
//! p = p_trial - 3 K alpha_psi Delta lambda
//! ```
//!
//! This is the exact backward-Euler solution for this cone (the usual
//! "return to the cone").  The apex (`q = 0`, hydrostatic tension
//! `p = k/(3 alpha)`) is handled by a purely volumetric projection; the flow
//! direction there is not unique and is documented as a simplification.

use crate::voigt::{IDENTITY6, bulk, deviatoric, lame, mat_vec, tensor_norm};
use crate::{Strain6, Stress6};

/// Parameters of a Drucker-Prager cone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ConeParams {
    /// Friction coefficient `alpha` of the yield surface.
    pub alpha: f64,
    /// Dilation coefficient `alpha_psi` of the plastic potential.
    pub alpha_psi: f64,
    /// Cohesion-like intercept `k`.
    pub k: f64,
}

/// Result of a cone return mapping.
pub(crate) struct ConeStep {
    /// Effective (undamaged) stress at the end of the increment.
    pub stress: Stress6,
    /// Analytic consistent tangent, absent at the apex.
    pub tangent: Option<[[f64; 6]; 6]>,
    /// Plastic strain increment (engineering shear).
    pub plastic_increment: Strain6,
    /// Equivalent plastic strain increment.
    pub eq_increment: f64,
    /// Final mean stress.
    pub p: f64,
}

/// Perform the implicit cone return.
///
/// `elastic_strain` is `epsilon - epsilon_p` at the beginning of the increment
/// (the trial elastic strain).  Returns `Ok(None)` when the step is elastic,
/// `Err(())` when the local system is ill-conditioned (the caller must report
/// non-convergence).
pub(crate) fn cone_return(
    young: f64,
    poisson: f64,
    elastic_strain: &Strain6,
    params: &ConeParams,
) -> Result<Option<ConeStep>, ()> {
    let (_, mu) = lame(young, poisson);
    let k_bulk = bulk(young, poisson);
    let d = crate::voigt::d6_iso(young, poisson);
    let sigma_trial = mat_vec(&d, elastic_strain);
    let p_trial = (sigma_trial[0] + sigma_trial[1] + sigma_trial[2]) / 3.0;
    let s_trial = deviatoric(&sigma_trial);
    let q_trial = 1.5f64.sqrt() * tensor_norm(&s_trial);
    if !q_trial.is_finite() || !p_trial.is_finite() {
        return Err(());
    }
    let f_trial = q_trial + 3.0 * params.alpha * p_trial - params.k;
    let tolerance = 1.0e-10 * (1.0 + params.k.abs() + q_trial.abs());
    if f_trial <= tolerance {
        return Ok(None);
    }

    let denominator = 3.0 * mu + 9.0 * k_bulk * params.alpha * params.alpha_psi;
    if !denominator.is_finite() || denominator <= 0.0 {
        return Err(());
    }
    let delta_lambda = f_trial / denominator;
    if !delta_lambda.is_finite() || delta_lambda < 0.0 {
        return Err(());
    }
    let q = q_trial - 3.0 * mu * delta_lambda;
    let p = p_trial - 3.0 * k_bulk * params.alpha_psi * delta_lambda;

    if q <= 0.0 {
        // Apex of the cone: q = 0, p = k/(3 alpha).  The flow direction is
        // not unique at a vertex; the stress is projected to the apex, so the
        // plastic increment is the whole trial elastic strain.
        if params.alpha <= 1.0e-12 {
            return Err(());
        }
        let p_apex = params.k / (3.0 * params.alpha);
        let mut stress = [0.0; 6];
        for (value, m) in stress.iter_mut().zip(IDENTITY6.iter()) {
            *value = p_apex * m;
        }
        let plastic_increment = *elastic_strain;
        let eq_increment = (2.0 / 3.0f64).sqrt() * tensor_norm(elastic_strain);
        return Ok(Some(ConeStep {
            stress,
            tangent: None,
            plastic_increment,
            eq_increment,
            p: p_apex,
        }));
    }

    let mut n = [0.0; 6];
    for (ni, si) in n.iter_mut().zip(s_trial.iter()) {
        *ni = si / q_trial;
    }
    let beta = q / q_trial;
    let mut stress = [0.0; 6];
    for (i, value) in stress.iter_mut().enumerate() {
        *value = beta * s_trial[i] + p * IDENTITY6[i];
    }

    // Plastic increment: Delta lambda [(3/2) n + alpha_psi m], with the
    // factor two of the engineering shear applied to the shear part.
    let mut plastic_increment = [0.0; 6];
    for (i, value) in plastic_increment.iter_mut().enumerate() {
        *value = if i < 3 {
            delta_lambda * (1.5 * n[i] + params.alpha_psi)
        } else {
            3.0 * delta_lambda * n[i]
        };
    }
    let eq_increment = delta_lambda * (1.0 + 2.0 * params.alpha_psi * params.alpha_psi).sqrt();

    // Analytic consistent tangent.  In engineering-strain space:
    //   C = K m m^T + 2 mu beta P_eng
    //       + (3 mu)^2 (Delta lambda / q_trial) n n^T
    //       - (3 K alpha_psi m + 3 mu n)(3 mu n^T + 3 alpha K m^T) / den
    // where den = 3 mu + 9 K alpha alpha_psi.
    let a = 3.0 * mu;
    let b = 3.0 * params.alpha * k_bulk;
    let c_psi = 3.0 * k_bulk * params.alpha_psi;
    let mut tangent = [[0.0; 6]; 6];
    for (i, row) in tangent.iter_mut().enumerate() {
        let mi = if i < 3 { 1.0 } else { 0.0 };
        for (j, value) in row.iter_mut().enumerate() {
            let mj = if j < 3 { 1.0 } else { 0.0 };
            // Deviatoric projector in engineering-strain space: shear
            // diagonals are 1/2 because gamma = 2 e.
            let p_ij = if i < 3 && j < 3 {
                (if i == j { 1.0 } else { 0.0 }) - 1.0 / 3.0
            } else if i == j {
                0.5
            } else {
                0.0
            };
            // Flow vector c_i = 3 K alpha_psi m_i + 3 mu n_i.
            let flow_i = c_psi * mi + a * n[i];
            // d(Delta lambda)/d(epsilon)_j.
            let gradient_j = (a * n[j] + b * mj) / denominator;
            *value = k_bulk * mi * mj
                + 2.0 * mu * beta * p_ij
                + a * a * (delta_lambda / q_trial) * n[i] * n[j]
                - flow_i * gradient_j;
        }
    }

    Ok(Some(ConeStep {
        stress,
        tangent: Some(tangent),
        plastic_increment,
        eq_increment,
        p,
    }))
}

/// `elastic_strain = strain - plastic_strain`.
pub(crate) fn trial_elastic_strain(strain: &Strain6, plastic_strain: &Strain6) -> Strain6 {
    let mut out = [0.0; 6];
    for (value, (total, plastic)) in out.iter_mut().zip(strain.iter().zip(plastic_strain.iter())) {
        *value = total - plastic;
    }
    out
}
