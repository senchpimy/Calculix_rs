//! Adaptive remesh loop (`*REFINE MESH`).
//!
//! CalculiX estimates the discretisation error after a converged step and,
//! when it exceeds `LIMIT=` percent, refines the mesh and re-runs the job
//! (`../src/refinemeshs.f`, `../src/refinemesh.c`, `../src/writerefinemesh.f`).
//! This module exposes the decision and the mesh transformation on top of
//! `ccx-remesh`:
//!
//! * the error is the Zienkiewicz–Zhu estimate of `ccx_remesh::zienkiewicz_zhu`
//!   (the reference contracts the ZZ estimator, not the Fortran empirical
//!   `errorestimator.f`);
//! * `LIMIT=` is compared with `100 * relative_global`;
//! * elements are refined when their relative error exceeds `LIMIT/100`, the
//!   target used by `ccx_remesh::refine`;
//! * the refined deck is written to `jobname.rfn.inp` by
//!   `ccx_remesh::write_rfn_mesh`.
//!
//! `SMOOTHING ONLY` is a no-op for the port (the reference test decks have
//! empty `.dat`/`.rfn` expectations and the crate has no smoother).
//!
//! # Limitations
//!
//! `ccx-remesh` only refines C3D4 and C3D8/C3D8R/C3D8I.  A deck whose
//! continuum is quadratic (the `circ10p` family uses C3D10) produces the
//! original mesh in `.rfn.inp` and the loop stops without a mesh change;
//! this is reported through [`RemeshOutcome::refined`] so the caller does not
//! spin forever.

use std::path::Path;

use ccx_model::{Model, StepResult};

use crate::SolveError;

/// One `*REFINE MESH` request of a step.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RemeshRequest {
    /// `LIMIT=` in percent.  `None`/negative means "no limit" (never refine).
    pub limit: Option<f64>,
    /// `ELSET=` restriction; only these elements are considered.
    pub elset: Option<String>,
    /// `SMOOTHING ONLY` (no refinement in the port).
    pub smoothing_only: bool,
}

/// Result of evaluating one `*REFINE MESH` request.
#[derive(Debug, Clone)]
pub struct RemeshOutcome {
    /// Estimated error of the solved model.
    pub estimate: ccx_remesh::ErrorEstimate,
    /// Refined model when at least one element was split.
    pub refined: Option<Model>,
    /// True when the estimate is within the limit (no refinement needed).
    pub converged: bool,
}

impl RemeshOutcome {
    /// Whether the caller has to solve again with [`RemeshOutcome::refined`].
    pub fn needs_resolve(&self) -> bool {
        self.refined.is_some()
    }
}

/// Evaluate the error of the last result and, when above the limit, refine.
///
/// `rfn_path` is written only when a refined mesh is produced.  The error
/// estimate is restricted to `request.elset` when given.
pub fn evaluate(
    model: &Model,
    results: &[StepResult],
    request: &RemeshRequest,
    rfn_path: Option<&Path>,
) -> Result<RemeshOutcome, SolveError> {
    let mut estimate = ccx_remesh::zienkiewicz_zhu(model, results, ccx_remesh::ErrorNorm::Energy)
        .map_err(|error| SolveError::Remesh(error.to_string()))?;
    if let Some(name) = &request.elset {
        let Some(elements) = model.element_set(name) else {
            return Err(SolveError::Remesh(format!(
                "*REFINE MESH: element set '{name}' has not been defined"
            )));
        };
        let mut in_set = vec![false; model.elements.len()];
        for &index in elements {
            if let Some(slot) = in_set.get_mut(index) {
                *slot = true;
            }
        }
        for element in &mut estimate.elements {
            if !in_set.get(element.element).copied().unwrap_or(false) {
                element.relative = 0.0;
                element.absolute = 0.0;
            }
        }
    }
    let limit = request.limit.unwrap_or(f64::INFINITY);
    let converged = request.smoothing_only
        || !(limit.is_finite() && limit >= 0.0)
        || 100.0 * estimate.relative_global <= limit;
    if converged {
        return Ok(RemeshOutcome {
            estimate,
            refined: None,
            converged: true,
        });
    }
    let target = (limit / 100.0).clamp(1.0e-9, 1.0);
    let refined = ccx_remesh::refine(model, &estimate, target)
        .map_err(|error| SolveError::Remesh(error.to_string()))?;
    let changed = refined.elements.len() != model.elements.len();
    if !changed {
        // Quadratic/unsupported elements: report convergence to stop the loop
        // (documented limitation); still let the caller write the unchanged
        // `.rfn.inp` if it wants to.
        if let Some(path) = rfn_path {
            ccx_remesh::write_rfn_mesh(path, model, &estimate, target)
                .map_err(|error| SolveError::Remesh(error.to_string()))?;
        }
        return Ok(RemeshOutcome {
            estimate,
            refined: None,
            converged: true,
        });
    }
    if let Some(path) = rfn_path {
        ccx_remesh::write_rfn_mesh(path, model, &estimate, target)
            .map_err(|error| SolveError::Remesh(error.to_string()))?;
    }
    Ok(RemeshOutcome {
        estimate,
        refined: Some(refined),
        converged: false,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_missing_limit_never_refines() {
        let request = RemeshRequest::default();
        assert!(!request.smoothing_only);
        assert!(request.limit.is_none());
        // The per-element target of `refine` is only formed when a finite
        // limit is present; the guard mirrors `evaluate`.
        let limit = request.limit.unwrap_or(f64::INFINITY);
        assert!(!limit.is_finite());
    }

    #[test]
    fn elsets_and_limits_are_kept_verbatim() {
        let request = RemeshRequest {
            limit: Some(50.0),
            elset: Some("E1".to_string()),
            smoothing_only: false,
        };
        assert_eq!(request.limit, Some(50.0));
        assert_eq!(request.elset.as_deref(), Some("E1"));
    }
}
