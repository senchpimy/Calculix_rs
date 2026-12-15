//! Adapters that present a structural problem to the Newton driver.
//!
//! [`StructuralProblem`] assembles a global residual and a global tangent from
//! three contributions:
//!
//! ```text
//! r(u) = K u + f_material(u) + f_contact(u) - f_external
//! J(u) = K + d f_material/du + d f_contact/du
//! ```
//!
//! `K` is the initial (elastic or consistent) stiffness, `f_material` the
//! internal force of the constitutive update and `f_contact` the contact
//! contribution.  This is the sign convention of
//! [`crate::NonlinearSystem`]; CalculiX's `b = f_ext - f_int` is `-r`.
//!
//! The adapter is deliberately topology-free: it does not know about
//! elements, Gauss points or degree-of-freedom maps.  A later integration
//! layer is expected to assemble `K`, `f_external` and the constitutive
//! response.  For the same reason the material contribution is applied per
//! global degree of freedom as a **uniaxial** material point: degree of
//! freedom `i` has strain `[u_i, 0, 0, 0, 0, 0]` and its normal stress is
//! added to internal force `i`.  That is enough for nonlinear springs and
//! scalar constitutive laws used in the tests; a real element assembly would
//! supply its own [`NonlinearSystem`] instead.

use crate::error::NlError;
use crate::newton::NonlinearSystem;

/// Constitutive update at a material point.
///
/// `strain` follows the CalculiX order `[xx, yy, zz, xy, xz, yz]` with
/// engineering shear strains, and `state` is the internal-variable vector of
/// the point.  The return value is the stress vector and the consistent
/// tangent `d sigma / d epsilon` (both `6 x 6`, row-major).
pub trait MaterialPoint {
    /// Stress and consistent tangent for a given strain and internal state.
    fn update(&self, strain: &[f64; 6], state: &mut [f64]) -> ([f64; 6], [[f64; 6]; 6]);
}

/// Contact contribution to the global residual and tangent.
///
/// The first returned vector is the contact internal force `f_contact`
/// (length `n`), the second one the tangent triplets
/// `(row, column, value)`.  Triplets outside `0..n` are ignored, like
/// `ccx-solver`'s `SparseMatrix::add`.
pub trait ContactContribution {
    /// Contact internal force and tangent triplets for the current solution.
    fn residual_tangent(&self, u: &[f64]) -> (Vec<f64>, Vec<(usize, usize, f64)>);
}

/// Topology-free structural problem for [`crate::solve`].
///
/// Construct it with [`StructuralProblem::new`]; `state` holds one internal
/// variable per degree of freedom for the uniaxial material idealisation and
/// is updated in place on every residual evaluation.
pub struct StructuralProblem<'a> {
    /// Number of degrees of freedom.
    pub n: usize,
    /// Row-major `n x n` initial (elastic/consistent) stiffness.
    pub stiffness: &'a [f64],
    /// External force vector.
    pub external: &'a [f64],
    /// Optional constitutive law applied per degree of freedom.
    pub material: Option<&'a dyn MaterialPoint>,
    /// Optional contact contribution.
    pub contact: Option<&'a dyn ContactContribution>,
    /// Internal state of the uniaxial material points, one entry per dof.
    pub state: Vec<f64>,
}

impl<'a> StructuralProblem<'a> {
    /// Create the adapter with a zeroed state vector.
    #[must_use]
    pub fn new(
        n: usize,
        stiffness: &'a [f64],
        external: &'a [f64],
        material: Option<&'a dyn MaterialPoint>,
        contact: Option<&'a dyn ContactContribution>,
    ) -> Self {
        Self {
            n,
            stiffness,
            external,
            material,
            contact,
            state: vec![0.0; n],
        }
    }

    fn check_solution(&self, u: &[f64]) -> Result<(), NlError> {
        if u.len() != self.n {
            return Err(NlError::DimensionMismatch {
                context: "the solution",
                expected: self.n,
                found: u.len(),
            });
        }
        if self.stiffness.len() != self.n * self.n {
            return Err(NlError::DimensionMismatch {
                context: "the structural stiffness",
                expected: self.n * self.n,
                found: self.stiffness.len(),
            });
        }
        if self.external.len() != self.n {
            return Err(NlError::DimensionMismatch {
                context: "the external force vector",
                expected: self.n,
                found: self.external.len(),
            });
        }
        Ok(())
    }

    /// Add the contact force and tangent, validating sizes.
    fn contact_terms(&self, u: &[f64]) -> Result<(Vec<f64>, Vec<f64>), NlError> {
        let mut force = vec![0.0; self.n];
        let mut tangent = vec![0.0; self.n * self.n];
        let Some(contact) = self.contact else {
            return Ok((force, tangent));
        };
        let (contact_force, triplets) = contact.residual_tangent(u);
        if contact_force.len() != self.n {
            return Err(NlError::DimensionMismatch {
                context: "the contact force",
                expected: self.n,
                found: contact_force.len(),
            });
        }
        if contact_force.iter().any(|v| !v.is_finite()) {
            return Err(NlError::NonFinite {
                context: "the contact force",
            });
        }
        force.copy_from_slice(&contact_force);
        for (row, column, value) in triplets {
            if row >= self.n || column >= self.n {
                continue;
            }
            if !value.is_finite() {
                return Err(NlError::NonFinite {
                    context: "the contact tangent",
                });
            }
            tangent[row * self.n + column] += value;
        }
        Ok((force, tangent))
    }

    /// Evaluate the uniaxial material contribution per degree of freedom.
    ///
    /// When `commit` is `false` the internal state is evaluated on a copy, so
    /// a tangent evaluation does not advance a path-dependent material twice.
    fn material_terms(&mut self, u: &[f64], commit: bool) -> Result<(Vec<f64>, Vec<f64>), NlError> {
        let mut force = vec![0.0; self.n];
        let mut tangent = vec![0.0; self.n * self.n];
        let Some(material) = self.material else {
            return Ok((force, tangent));
        };
        if self.state.len() < self.n {
            self.state.resize(self.n, 0.0);
        }
        let mut scratch;
        let state: &mut [f64] = if commit {
            &mut self.state
        } else {
            scratch = self.state.clone();
            &mut scratch
        };
        for i in 0..self.n {
            let mut strain = [0.0; 6];
            strain[0] = u[i];
            let (stress, modulus) = material.update(&strain, &mut state[i..=i]);
            if stress.iter().any(|v| !v.is_finite())
                || modulus.iter().flatten().any(|v| !v.is_finite())
            {
                return Err(NlError::NonFinite {
                    context: "the material response",
                });
            }
            force[i] = stress[0];
            tangent[i * self.n + i] = modulus[0][0];
        }
        Ok((force, tangent))
    }
}

impl NonlinearSystem for StructuralProblem<'_> {
    fn len(&self) -> usize {
        self.n
    }

    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        self.check_solution(u)?;
        let n = self.n;
        let mut residual = vec![0.0; n];
        for i in 0..n {
            let mut sum = 0.0;
            for j in 0..n {
                sum += self.stiffness[i * n + j] * u[j];
            }
            residual[i] = sum - self.external[i];
        }
        let (material_force, _) = self.material_terms(u, true)?;
        let (contact_force, _) = self.contact_terms(u)?;
        for i in 0..n {
            residual[i] += material_force[i] + contact_force[i];
        }
        Ok(residual)
    }

    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
        self.check_solution(u)?;
        let n = self.n;
        let mut tangent = self.stiffness.to_vec();
        let (_, material_tangent) = self.material_terms(u, false)?;
        let (_, contact_tangent) = self.contact_terms(u)?;
        for i in 0..n * n {
            tangent[i] += material_tangent[i] + contact_tangent[i];
        }
        Ok(tangent)
    }
}
