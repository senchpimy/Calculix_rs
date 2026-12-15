//! Numerical sensitivities, von Mises stress and principal stresses.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/stress_sen_dx.c` and `src/stress_sen_dv.c` — the perturbed stresses
//!   are obtained from a perturbed finite-element solution and the response
//!   derivative is formed by the chain rule.
//! * `src/objective_stress_dx_dy.f` — derivative of the von Mises stress with
//!   respect to a design variable:
//!
//!   ```text
//!   dsvm = ((2 sxx - syy - szz) dsxx
//!         + (2 syy - sxx - szz) dsyy
//!         + (2 szz - sxx - syy) dszz
//!         + 6 (sxy dsxy + syz dsyz + szx dszx)) / (2 svm)
//!   ```
//!
//! * `src/calcstress.f` — von Mises measure
//!   `sqrt(1.5 * ((sxx+p)^2 + (syy+p)^2 + (szz+p)^2 + 2(sxy^2 + syz^2 + szx^2)))`
//!   with `p = -(sxx+syy+szz)/3`, and the principal stresses.
//!
//! The finite-difference gradient is a numerical utility for the optimisation
//! driver; it has no direct Fortran counterpart.  CalculiX uses the adjoint
//! (`dgdu * K^{-1} * ...`) instead, which is the exact counterpart of
//! equation `sensitivityeq` in `doc/CalculiX.tex`.  The finite-difference
//! version is provided so that the integration layer can cross-check the
//! adjoint sensitivities and so that [`crate::optimize_slp`] can work with
//! black-box response evaluations.

use crate::error::OptError;

/// Central finite-difference gradient of a scalar function.
///
/// For each component `i` the derivative is approximated by
///
/// ```text
/// df/dx_i ~= (f(x + h e_i) - f(x - h e_i)) / (2 h)
/// ```
///
/// with the **absolute** step `step` supplied by the caller.  The truncation
/// error is `O(h^2)`; for smooth responses a step of `1e-6` relative to the
/// variable scale typically gives six to ten correct digits.  The evaluation
/// closure is called `2 n` times.
pub fn finite_difference_sensitivity<F>(
    x: &[f64],
    mut eval: F,
    step: f64,
) -> Result<Vec<f64>, OptError>
where
    F: FnMut(&[f64]) -> Result<f64, OptError>,
{
    if x.is_empty() {
        return Err(OptError::Empty("finite-difference point"));
    }
    if !step.is_finite() || step <= 0.0 {
        return Err(OptError::InvalidStep(step));
    }
    for (i, &value) in x.iter().enumerate() {
        if !value.is_finite() {
            return Err(OptError::NonFiniteVariable {
                index: i,
                name: "finite-difference point".into(),
            });
        }
    }

    let mut work = x.to_vec();
    let mut gradient = vec![0.0; x.len()];
    for i in 0..x.len() {
        let original = work[i];
        let plus = original + step;
        let minus = original - step;
        if plus == original || minus == original {
            return Err(OptError::StepTooSmall(step));
        }

        work[i] = plus;
        let f_plus = eval(&work)?;
        work[i] = minus;
        let f_minus = eval(&work)?;
        work[i] = original;

        if !f_plus.is_finite() || !f_minus.is_finite() {
            return Err(OptError::NonFinite("finite-difference evaluation"));
        }
        gradient[i] = (f_plus - f_minus) / (2.0 * step);
        if !gradient[i].is_finite() {
            return Err(OptError::NonFinite("finite-difference derivative"));
        }
    }
    Ok(gradient)
}

/// Von Mises equivalent stress, reproducing `calcstress.f`.
///
/// The stress vector is ordered `[sxx, syy, szz, sxy, syz, szx]`, the same
/// order used by CalculiX for nodal stresses.  The hydrostatic part is
/// computed exactly as in the Fortran source; the formula is algebraically
/// equivalent to the usual `sqrt(3 J2)` expression.
pub fn von_mises(stress: &[f64; 6]) -> Result<f64, OptError> {
    if stress.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("stress tensor"));
    }
    let q = -(stress[0] + stress[1] + stress[2]) / 3.0;
    let value = (1.5
        * ((stress[0] + q).powi(2)
            + (stress[1] + q).powi(2)
            + (stress[2] + q).powi(2)
            + 2.0 * (stress[3].powi(2) + stress[4].powi(2) + stress[5].powi(2))))
    .sqrt();
    if !value.is_finite() {
        return Err(OptError::NonFinite("von Mises stress"));
    }
    Ok(value)
}

/// Derivative of the von Mises stress with respect to a design variable.
///
/// `stress` is the unperturbed stress tensor and `d_stress` its derivative
/// with respect to the design variable, both ordered
/// `[sxx, syy, szz, sxy, syz, szx]`.  This is the `dsvmd1`/`dsvmd2` expression
/// of `objective_stress_dx_dy.f`.
///
/// A zero von Mises stress makes the derivative undefined; if both the stress
/// and its perturbation vanish the derivative is taken as zero, otherwise
/// [`OptError::SingularStress`] is returned (the Fortran code would divide by
/// zero).
pub fn von_mises_sensitivity(stress: &[f64; 6], d_stress: &[f64; 6]) -> Result<f64, OptError> {
    if stress.iter().chain(d_stress.iter()).any(|v| !v.is_finite()) {
        return Err(OptError::NonFinite("stress sensitivity"));
    }
    let svm = von_mises(stress)?;
    if svm <= f64::EPSILON {
        if d_stress.iter().all(|v| v.abs() <= f64::EPSILON) {
            return Ok(0.0);
        }
        return Err(OptError::SingularStress);
    }
    let value = ((2.0 * stress[0] - stress[1] - stress[2]) * d_stress[0]
        + (2.0 * stress[1] - stress[0] - stress[2]) * d_stress[1]
        + (2.0 * stress[2] - stress[0] - stress[1]) * d_stress[2]
        + 6.0 * (stress[3] * d_stress[3] + stress[4] * d_stress[4] + stress[5] * d_stress[5]))
        / (2.0 * svm);
    if !value.is_finite() {
        return Err(OptError::NonFinite("von Mises sensitivity"));
    }
    Ok(value)
}

/// Stress sensitivities for up to six design variables.
///
/// `strain` is the six-component stress state at the point of interest.  The
/// name follows the wave-4 contract; CalculiX stores nodal stresses (not
/// strains) in this slot when it evaluates `calcstress`/`objective_stress`,
/// and the chain-rule expression below is the stress-based derivative of
/// `objective_stress_dx_dy.f`.  `d_stress_d_x[j]` is the derivative of the
/// stress tensor with respect to design variable `j`.
///
/// The result contains `d(sigma_vm)/dx_j` in entry `j`; entries beyond
/// `d_stress_d_x.len()` are zero.  More than six design variables are
/// rejected because the contract fixes the return type to `[f64; 6]`.
///
/// For a uniaxial field `sigma = [s, 0, 0, 0, 0, 0]` the formula reduces to
/// `d(sigma_vm) = ds`, i.e. the sensitivity of the equivalent stress equals
/// the sensitivity of the axial stress.
pub fn stress_sensitivity(
    strain: &[f64; 6],
    d_stress_d_x: &[[f64; 6]],
) -> Result<[f64; 6], OptError> {
    if d_stress_d_x.is_empty() {
        return Err(OptError::Empty("stress sensitivities"));
    }
    if d_stress_d_x.len() > 6 {
        return Err(OptError::DimensionMismatch {
            context: "stress_sensitivity design variables",
            expected: 6,
            got: d_stress_d_x.len(),
        });
    }
    let mut result = [0.0; 6];
    for (index, derivative) in d_stress_d_x.iter().enumerate() {
        result[index] = von_mises_sensitivity(strain, derivative)?;
    }
    Ok(result)
}

/// Principal stresses of a symmetric stress tensor, sorted descending.
///
/// Uses a Jacobi eigenvalue iteration on the symmetric `3 x 3` matrix.  The
/// input order is `[sxx, syy, szz, sxy, syz, szx]`.  The principal values are
/// the per-node `PS1STRESS`/`PS3STRESS` measures of `calcstress.f`
/// (`PS1` = largest, `PS3` = smallest).
pub fn principal_stresses(stress: &[f64; 6]) -> Result<[f64; 3], OptError> {
    if stress.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("stress tensor"));
    }
    let mut a = [
        [stress[0], stress[3], stress[5]],
        [stress[3], stress[1], stress[4]],
        [stress[5], stress[4], stress[2]],
    ];

    // Jacobi rotations: at most 32 sweeps; convergence is quadratic and a
    // 3x3 matrix needs only a handful in practice.
    for _ in 0..32 {
        let (p, q) = {
            let mut p = 0usize;
            let mut q = 1usize;
            let mut largest = a[0][1].abs();
            for (i, j) in [(0usize, 2usize), (1usize, 2usize)] {
                if a[i][j].abs() > largest {
                    largest = a[i][j].abs();
                    p = i;
                    q = j;
                }
            }
            if largest <= 1e-15 * (1.0 + a[0][0].abs() + a[1][1].abs() + a[2][2].abs()) {
                break;
            }
            (p, q)
        };

        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        let t = if theta >= 0.0 {
            1.0 / (theta + (1.0 + theta * theta).sqrt())
        } else {
            1.0 / (theta - (1.0 + theta * theta).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        // A <- J^T A J with J the Givens rotation in the (p,q) plane.
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for r in 0..3 {
            if r == p || r == q {
                continue;
            }
            let arp = a[r][p];
            let arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];
        }
    }

    let mut values = [a[0][0], a[1][1], a[2][2]];
    values.sort_by(|left, right| right.total_cmp(left));
    if values.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("principal stresses"));
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn central_difference_is_second_order_accurate() {
        let eval = |x: &[f64]| Ok(x[0].sin() * x[1].exp());
        let x = [0.3, -0.4];
        let gradient = finite_difference_sensitivity(&x, eval, 1e-6).unwrap();
        let exact = [x[0].cos() * x[1].exp(), x[0].sin() * x[1].exp()];
        assert!((gradient[0] - exact[0]).abs() < 1e-9);
        assert!((gradient[1] - exact[1]).abs() < 1e-9);
    }

    #[test]
    fn von_mises_matches_hand_computation() {
        let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        assert!((von_mises(&stress).unwrap() - 100.0).abs() < 1e-12);

        // Pure shear: svm = sqrt(3) * sxy.
        let shear = [0.0, 0.0, 0.0, 10.0, 0.0, 0.0];
        assert!((von_mises(&shear).unwrap() - 10.0 * 3.0f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn von_mises_sensitivity_uniaxial() {
        let stress = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        assert!(
            (von_mises_sensitivity(&stress, &[2.0, 0.0, 0.0, 0.0, 0.0, 0.0]).unwrap() - 2.0).abs()
                < 1e-12
        );
        // d(svm)/d(syy) = -sxx/(2 svm) = -0.5
        assert!(
            (von_mises_sensitivity(&stress, &[0.0, 1.0, 0.0, 0.0, 0.0, 0.0]).unwrap() + 0.5).abs()
                < 1e-12
        );
        // For a state with sxy = 50 the shear derivative is
        // 6*sxy/(2*svm) = sqrt(3).
        let shear = [0.0, 0.0, 0.0, 50.0, 0.0, 0.0];
        assert!(
            (von_mises_sensitivity(&shear, &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]).unwrap()
                - 3.0_f64.sqrt())
            .abs()
                < 1e-12
        );
    }

    #[test]
    fn principal_stresses_diagonal_and_shear() {
        let diagonal = [3.0, 1.0, 2.0, 0.0, 0.0, 0.0];
        let values = principal_stresses(&diagonal).unwrap();
        assert!((values[0] - 3.0).abs() < 1e-12);
        assert!((values[1] - 2.0).abs() < 1e-12);
        assert!((values[2] - 1.0).abs() < 1e-12);

        let shear = [0.0, 0.0, 0.0, 10.0, 0.0, 0.0];
        let values = principal_stresses(&shear).unwrap();
        assert!((values[0] - 10.0).abs() < 1e-12);
        assert!(values[1].abs() < 1e-12);
        assert!((values[2] + 10.0).abs() < 1e-12);
    }

    #[test]
    fn stress_sensitivity_rejects_zero_stress_with_perturbation() {
        assert!(matches!(
            stress_sensitivity(&[0.0; 6], &[[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]]),
            Err(OptError::SingularStress)
        ));
        assert!(
            stress_sensitivity(&[0.0; 6], &[[0.0; 6]])
                .unwrap()
                .iter()
                .all(|v| *v == 0.0)
        );
    }
}
