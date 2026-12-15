//! Design-response kernels common to the sensitivity and optimisation steps.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/objective_stress.f`, `src/objective_modalstress.f`,
//!   `src/objective_peeq.f` — Kreisselmeier-Steinhauser response value.
//! * `src/objective_stress_dx_dy.f`, `src/objective_stress_se.f` — response
//!   derivative.  The Fortran computes the KS derivative as
//!
//!   ```text
//!   dG/ds = exp(-rho G) / sigma_ref * sum_i exp(rho sigma_i / sigma_ref)
//!           * dsigma_i/ds,
//!   ```
//!
//!   where `G = ln(sum_i exp(rho sigma_i / sigma_ref)) / rho`.
//! * `src/stress_sen_dx.c`, `src/stress_sen_dv.c` — the perturbed nodal
//!   stress field.  For `MISESSTRESS` the chain rule of
//!   `objective_stress_dx_dy.f` is used; for `PS1STRESS`/`PS3STRESS` and
//!   `MODALSTRESS` the original evaluates `calcstress.f` on the perturbed
//!   stress (`objective_stress_se.f`), which is what
//!   [`stress_measure_sensitivity`] reproduces.
//! * `src/peeq_sen_dx.c`, `src/objective_peeq_se.f` — the equivalent plastic
//!   strain response only involves the scalar `epn` field, not a stress
//!   tensor.
//! * `src/objective_freq.f` — eigenvalue derivative
//!   `dλ/ds = Uᵀ(∂K/∂s - λ ∂M/∂s)U / (Uᵀ M U)`; CalculiX reports eigenvalues
//!   (squared frequencies), as stated in `doc/CalculiX.tex`.
//! * `src/objective_modalstress.f` — modal superposition of the modal-stress
//!   response derivative.
//!
//! Conventions
//! -----------
//!
//! * Stress tensors are `[sxx, syy, szz, sxy, syz, szx]`.
//! * `PS1STRESS` is the largest and `PS3STRESS` the smallest principal
//!   stress (`calcstress.f`); the reference `beam_sens_ps13` confirms that
//!   the FRD writer prints the shear components in the order
//!   `[sxy, szx, syz]` (`icomptensoro = {0,1,2,3,5,4}`), which must be
//!   undone before calling these kernels.

use crate::design::ResponseKind;
use crate::error::OptError;
use crate::sensitivity::{principal_stresses, von_mises_sensitivity};

/// Value and analytic gradient of a Kreisselmeier-Steinhauser response.
#[derive(Debug, Clone, PartialEq)]
pub struct KsResponse {
    /// `ln(sum exp(rho * x_i / reference)) / rho`.
    pub value: f64,
    /// Normalised weights `exp(rho x_i / reference) / sum`.
    pub weights: Vec<f64>,
    /// Gradient with respect to the design variables.
    pub gradient: Vec<f64>,
}

/// Evaluates a KS response and its exact gradient.
///
/// `measures[i]` is the response measure (`sigma_vm`, `PS1`, `PEEQ`, ...) and
/// `derivatives[i][j]` its derivative w.r.t. design variable `j`.
pub fn ks_response_and_gradient(
    measures: &[f64],
    derivatives: &[Vec<f64>],
    rho: f64,
    reference: f64,
) -> Result<KsResponse, OptError> {
    if measures.is_empty() {
        return Err(OptError::Empty("Kreisselmeier-Steinhauser measures"));
    }
    if derivatives.len() != measures.len() {
        return Err(OptError::DimensionMismatch {
            context: "KS measure derivatives",
            expected: measures.len(),
            got: derivatives.len(),
        });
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
    let n_design = derivatives.first().map_or(0, |derivative| derivative.len());
    if derivatives
        .iter()
        .any(|derivative| derivative.len() != n_design)
    {
        return Err(OptError::DimensionMismatch {
            context: "KS design-variable dimension",
            expected: n_design,
            got: derivatives
                .iter()
                .map(|derivative| derivative.len())
                .find(|&length| length != n_design)
                .unwrap_or(n_design),
        });
    }

    let mut terms = Vec::with_capacity(measures.len());
    let mut sum = 0.0;
    for &measure in measures {
        if !measure.is_finite() {
            return Err(OptError::NonFinite("Kreisselmeier-Steinhauser measure"));
        }
        let argument = rho * measure / reference;
        if argument > 600.0 {
            return Err(OptError::KsOverflow(argument));
        }
        let term = argument.exp();
        terms.push(term);
        sum += term;
    }
    if sum <= 0.0 || !sum.is_finite() {
        return Err(OptError::NonFinite("Kreisselmeier-Steinhauser sum"));
    }
    let value = sum.ln() / rho;

    let mut gradient = vec![0.0; n_design];
    for (term, derivative) in terms.iter().zip(derivatives.iter()) {
        if derivative.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("KS measure derivative"));
        }
        let factor = term / (reference * sum);
        for (component, value) in gradient.iter_mut().zip(derivative.iter()) {
            *component += factor * value;
        }
    }
    Ok(KsResponse {
        value,
        weights: terms.into_iter().map(|term| term / sum).collect(),
        gradient,
    })
}

/// KS response for the equivalent plastic strain field (`objective_peeq.f`).
pub fn equivalent_plastic_strain_response(
    values: &[f64],
    rho: f64,
    reference: f64,
) -> Result<f64, OptError> {
    if values.is_empty() {
        return Err(OptError::Empty("equivalent plastic strain values"));
    }
    if !rho.is_finite() || rho <= 0.0 || !reference.is_finite() || reference == 0.0 {
        return Err(OptError::InvalidKsParameters {
            rho,
            reference,
            reason: "invalid Kreisselmeier-Steinhauser parameters",
        });
    }
    let mut sum = 0.0;
    for &value in values {
        if !value.is_finite() {
            return Err(OptError::NonFinite("equivalent plastic strain"));
        }
        let argument = rho * value / reference;
        if argument > 600.0 {
            return Err(OptError::KsOverflow(argument));
        }
        sum += argument.exp();
    }
    if sum <= 0.0 || !sum.is_finite() {
        return Err(OptError::NonFinite("Kreisselmeier-Steinhauser sum"));
    }
    Ok(sum.ln() / rho)
}

/// Derivative of the stress measure of `kind` along a stress perturbation.
///
/// * `MISESSTRESS`/`MODALSTRESS`: exact von Mises chain rule of
///   `objective_stress_dx_dy.f`;
/// * `PS1STRESS`/`PS3STRESS`: `calcstress` evaluated on the perturbed stress
///   minus its value on the unperturbed stress, exactly like
///   `objective_stress_se.f` (this also reproduces `calcstress.f`'s
///   conventions for repeated principal stresses);
/// * other response kinds are rejected.
pub fn stress_measure_sensitivity(
    kind: &ResponseKind,
    stress: &[f64; 6],
    d_stress: &[f64; 6],
) -> Result<f64, OptError> {
    match *kind {
        ResponseKind::MisesStress { .. } | ResponseKind::ModalStress { .. } => {
            von_mises_sensitivity(stress, d_stress)
        }
        ResponseKind::Ps1Stress { .. } => {
            let perturbed: [f64; 6] = std::array::from_fn(|index| stress[index] + d_stress[index]);
            let before = principal_stresses(stress)?[0];
            let after = principal_stresses(&perturbed)?[0];
            Ok(after - before)
        }
        ResponseKind::Ps3Stress { .. } => {
            let perturbed: [f64; 6] = std::array::from_fn(|index| stress[index] + d_stress[index]);
            let before = principal_stresses(stress)?[2];
            let after = principal_stresses(&perturbed)?[2];
            Ok(after - before)
        }
        _ => Err(OptError::Message(
            "the response kind is not a stress response".into(),
        )),
    }
}

/// Convenience: KS of a stress response from per-node stresses and their
/// derivatives along one design direction.
///
/// `stress_derivatives[i]` is `d sigma_i / d s`.  This is the quantity
/// `objective_stress_se.f` accumulates for `MISESSTRESS`, `PS1STRESS`,
/// `PS3STRESS` and `MODALSTRESS`.
pub fn ks_stress_response(
    kind: &ResponseKind,
    stresses: &[[f64; 6]],
    stress_derivatives: &[[f64; 6]],
    rho: f64,
    reference: f64,
) -> Result<KsResponse, OptError> {
    if stresses.len() != stress_derivatives.len() {
        return Err(OptError::DimensionMismatch {
            context: "stress response derivatives",
            expected: stresses.len(),
            got: stress_derivatives.len(),
        });
    }
    let mut measures = Vec::with_capacity(stresses.len());
    let mut derivatives = Vec::with_capacity(stresses.len());
    for (stress, derivative) in stresses.iter().zip(stress_derivatives.iter()) {
        measures.push(kind.stress_measure(stress)?);
        derivatives.push(vec![stress_measure_sensitivity(kind, stress, derivative)?]);
    }
    ks_response_and_gradient(&measures, &derivatives, rho, reference)
}

/// Eigenvalue derivative `dλ/ds` (`objective_freq.f`).
///
/// `modal_mass = Uᵀ M U`, `d_stiffness_term = Uᵀ (∂K/∂s) U` and
/// `d_mass_term = Uᵀ (∂M/∂s) U`.
pub fn eigenvalue_sensitivity(
    lambda: f64,
    modal_mass: f64,
    d_stiffness_term: f64,
    d_mass_term: f64,
) -> Result<f64, OptError> {
    if !lambda.is_finite()
        || !modal_mass.is_finite()
        || !d_stiffness_term.is_finite()
        || !d_mass_term.is_finite()
    {
        return Err(OptError::NonFinite("eigenvalue sensitivity"));
    }
    if modal_mass <= 0.0 {
        return Err(OptError::Message("the modal mass must be positive".into()));
    }
    Ok((d_stiffness_term - lambda * d_mass_term) / modal_mass)
}

/// Derivative of the angular eigenfrequency `ω = sqrt(λ)`.
///
/// CalculiX stores the eigenvalue derivative; this helper is provided for
/// callers that want the frequency derivative (`dω/ds = dλ/ds / (2ω)`).
pub fn eigenfrequency_sensitivity(
    lambda: f64,
    modal_mass: f64,
    d_stiffness_term: f64,
    d_mass_term: f64,
) -> Result<f64, OptError> {
    if lambda < 0.0 {
        return Err(OptError::Message(
            "cannot take the square root of a negative eigenvalue".into(),
        ));
    }
    let d_lambda = eigenvalue_sensitivity(lambda, modal_mass, d_stiffness_term, d_mass_term)?;
    if lambda == 0.0 {
        return Ok(0.0);
    }
    Ok(d_lambda / (2.0 * lambda.sqrt()))
}

/// Input of [`modal_stress_sensitivity`].
///
/// This is the mesh-independent part of `objective_modalstress.f`: the
/// caller supplies the modal basis (`eigenvectors`, `eigenvalues`), the
/// scalar products `dgduz_i = (∂G/∂u)·U_i`, the eigenvalue derivatives
/// `daldx`, the vectors `M U_target` and `(∂M/∂s) U_target`, and the
/// applied `-(∂K/∂s - λ ∂M/∂s) U_target` (`force`).  All vectors are full
/// length `neq`; `design_dofs` are the rows belonging to the current design
/// variable.
pub struct ModalStressSensitivity<'a> {
    /// 0-based index of the target mode.
    pub target_mode: usize,
    /// Eigenvalues of all retained modes.
    pub eigenvalues: &'a [f64],
    /// Eigenvectors, one per retained mode.
    pub eigenvectors: &'a [Vec<f64>],
    /// `(∂G/∂u)·U_i` for every mode.
    pub dgduz: &'a [f64],
    /// Eigenvalue derivative of the target mode.
    pub daldx: f64,
    /// `M U_target`.
    pub mass_times_target: &'a [f64],
    /// `-(∂K/∂s - λ ∂M/∂s) U_target`.
    pub force: &'a [f64],
    /// `(∂M/∂s) U_target`.
    pub mass_derivative_times_target: &'a [f64],
    /// Rows (dofs) associated with the current design variable.
    pub design_dofs: &'a [usize],
}

/// Modal-stress sensitivity for one design variable
/// (`objective_modalstress.f`).
///
/// ```text
/// b = daldx * M U_target + force
/// sensi = -Σ_{dofs} U_target·(∂M/∂s U_target) * dgduz_target / 2
///       + Σ_{i != target} (U_iᵀ b) * dgduz_i / (λ_target - λ_i)
/// ```
pub fn modal_stress_sensitivity(input: &ModalStressSensitivity<'_>) -> Result<f64, OptError> {
    let modes = input.eigenvalues.len();
    if input.target_mode >= modes || input.eigenvectors.len() != modes || input.dgduz.len() != modes
    {
        return Err(OptError::DimensionMismatch {
            context: "modal-stress sensitivity modes",
            expected: modes,
            got: input.eigenvectors.len(),
        });
    }
    let neq = input.mass_times_target.len();
    if input.eigenvectors.iter().any(|vector| vector.len() != neq)
        || input.force.len() != neq
        || input.mass_derivative_times_target.len() != neq
    {
        return Err(OptError::DimensionMismatch {
            context: "modal-stress sensitivity dofs",
            expected: neq,
            got: input.force.len(),
        });
    }
    if !input.daldx.is_finite()
        || input
            .eigenvalues
            .iter()
            .chain(input.dgduz.iter())
            .any(|value| !value.is_finite())
    {
        return Err(OptError::NonFinite("modal-stress sensitivity"));
    }

    let mut b = vec![0.0; neq];
    for index in 0..neq {
        b[index] = input.daldx * input.mass_times_target[index] + input.force[index];
    }

    let target = input.target_mode;
    let mut sum = 0.0;
    for &dof in input.design_dofs {
        if dof >= neq {
            return Err(OptError::DimensionMismatch {
                context: "modal-stress design dof",
                expected: neq,
                got: dof + 1,
            });
        }
        sum += input.eigenvectors[target][dof] * input.mass_derivative_times_target[dof];
    }
    let mut sensitivity = -sum * input.dgduz[target] / 2.0;

    for mode in 0..modes {
        if mode == target {
            continue;
        }
        let denominator = input.eigenvalues[target] - input.eigenvalues[mode];
        if denominator == 0.0 {
            return Err(OptError::Message(
                "repeated eigenvalues in the modal-stress sensitivity".into(),
            ));
        }
        let projection: f64 = input.eigenvectors[mode]
            .iter()
            .zip(b.iter())
            .map(|(vector, force)| vector * force)
            .sum();
        sensitivity += projection * input.dgduz[mode] / denominator;
    }
    if !sensitivity.is_finite() {
        return Err(OptError::NonFinite("modal-stress sensitivity"));
    }
    Ok(sensitivity)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ks_gradient_matches_a_finite_difference() {
        let measures = [10.0, 20.0, 15.0];
        let derivatives = vec![vec![1.0, 0.0], vec![0.0, 2.0], vec![-1.0, 1.0]];
        let response = ks_response_and_gradient(&measures, &derivatives, 10.0, 100.0).unwrap();

        let eval = |x: f64, y: f64| {
            let values = [
                measures[0] + x * derivatives[0][0] + y * derivatives[0][1],
                measures[1] + x * derivatives[1][0] + y * derivatives[1][1],
                measures[2] + x * derivatives[2][0] + y * derivatives[2][1],
            ];
            let mut sum = 0.0;
            for value in values {
                sum += (10.0 * value / 100.0).exp();
            }
            sum.ln() / 10.0
        };
        let h = 1e-5;
        let dfdx = (eval(h, 0.0) - eval(-h, 0.0)) / (2.0 * h);
        let dfdy = (eval(0.0, h) - eval(0.0, -h)) / (2.0 * h);
        assert!((response.gradient[0] - dfdx).abs() < 1e-6);
        assert!((response.gradient[1] - dfdy).abs() < 1e-6);
    }

    #[test]
    fn ks_value_of_a_constant_field_matches_the_closed_form() {
        let measures = [150.0; 3];
        let derivatives = vec![vec![0.0]; 3];
        let response = ks_response_and_gradient(&measures, &derivatives, 10.0, 150.0).unwrap();
        let expected = 1.0 + 3.0_f64.ln() / 10.0;
        assert!((response.value - expected).abs() < 1e-14);
    }

    #[test]
    fn ps1_sensitivity_follows_the_perturbed_principal_stress() {
        // Uniaxial tension along x: d(PS1) = d(sxx).
        let kind = ResponseKind::Ps1Stress {
            rho: 10.0,
            reference: 150.0,
        };
        let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let derivative = [2.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let value = stress_measure_sensitivity(&kind, &stress, &derivative).unwrap();
        assert!((value - 2.0).abs() < 1e-12);

        let kind = ResponseKind::Ps3Stress {
            rho: 10.0,
            reference: -150.0,
        };
        let value = stress_measure_sensitivity(&kind, &stress, &derivative).unwrap();
        assert!(value.abs() < 1e-12);
    }

    #[test]
    fn ks_stress_response_uses_the_measure_sensitivity() {
        let kind = ResponseKind::MisesStress {
            rho: 10.0,
            reference: 100.0,
        };
        let stresses = [
            [100.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [50.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        ];
        let derivatives = [
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0, 0.0, 0.0, 0.0],
        ];
        let response = ks_stress_response(&kind, &stresses, &derivatives, 10.0, 100.0).unwrap();
        let direct =
            ks_response_and_gradient(&[100.0, 50.0], &[vec![1.0], vec![0.5]], 10.0, 100.0).unwrap();
        assert!((response.value - direct.value).abs() < 1e-14);
        assert!((response.gradient[0] - direct.gradient[0]).abs() < 1e-14);
    }

    #[test]
    fn equivalent_plastic_strain_is_a_ks_response() {
        let value = equivalent_plastic_strain_response(&[0.01; 4], 10.0, 0.01).unwrap();
        let expected = 1.0 + 4.0_f64.ln() / 10.0;
        assert!((value - expected).abs() < 1e-14);
    }

    #[test]
    fn eigenvalue_sensitivity_matches_the_rayleigh_quotient() {
        // k = 100, m = 2 -> lambda = 50; dk = 10, dm = 0.5.
        let value = eigenvalue_sensitivity(50.0, 2.0, 10.0, 1.0).unwrap();
        assert!((value - (10.0 - 50.0 * 1.0) / 2.0).abs() < 1e-14);
        let omega = eigenfrequency_sensitivity(50.0, 2.0, 10.0, 1.0).unwrap();
        assert!((omega + 20.0 / (2.0 * 50.0_f64.sqrt())).abs() < 1e-14);
    }

    #[test]
    fn modal_stress_sensitivity_reproduces_objective_modalstress() {
        // Two modes, target 0.  b = daldx * M u0 + force.
        let eigenvalues = [1.0, 4.0];
        let eigenvectors = vec![vec![1.0, 0.0], vec![0.0, 1.0]];
        let dgduz = [1.0, 1.0];
        let mass_times_target = [1.0, 0.0];
        let force = [2.0, 3.0];
        let mass_derivative_times_target = [3.0, 0.0];
        let design_dofs = [0];
        let input = ModalStressSensitivity {
            target_mode: 0,
            eigenvalues: &eigenvalues,
            eigenvectors: &eigenvectors,
            dgduz: &dgduz,
            daldx: 0.5,
            mass_times_target: &mass_times_target,
            force: &force,
            mass_derivative_times_target: &mass_derivative_times_target,
            design_dofs: &design_dofs,
        };
        // b = [2.5, 3.0]; target term = -3 * 1 / 2 = -1.5;
        // mode 1 term = (e1·b) * 1 / (1 - 4) = 3 / -3 = -1.
        assert!((modal_stress_sensitivity(&input).unwrap() + 2.5).abs() < 1e-14);
    }
}
