//! Fully anisotropic (triclinic) linear elasticity.
//!
//! The 6x6 matrix uses the CalculiX ordering `[xx, yy, zz, xy, xz, yz]` and
//! **engineering** shear strains, exactly like `src/anisotropic.f` and
//! `*ELASTIC,TYPE=ANISOTROPIC` (21 independent constants).
//!
//! Rotation of the matrix follows the `*ORIENTATION` convention: with
//! `rotation[i][j]` the component of the new basis vector `e'_j` along the old
//! axis `e_i`, the fourth-order tensor transforms as
//! `C'_ijkl = Q_iI Q_jJ Q_kK Q_lL C_IJKL`.  `src/anisotropic.f` expands the 21
//! constants to that tensor, and the same expansion/contraction is used here
//! (`voigt::rotate_d_matrix`).
//!
//! # State
//!
//! The state is ignored and returned unchanged.

use crate::voigt::{d6_iso, invert6, mat_vec, rotate_d_matrix};
use crate::{AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6};

/// Linear elastic material with a general 6x6 stiffness matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AnisotropicElastic {
    /// Stiffness matrix in the material frame (engineering shear).
    pub d_matrix: [[f64; 6]; 6],
}

impl AnisotropicElastic {
    /// Validate and create an anisotropic elastic material.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidMatrix`] when the matrix is not finite,
    /// non-symmetric to working precision or not positive definite.
    pub fn new(d_matrix: [[f64; 6]; 6]) -> Result<Self, AdvancedError> {
        if d_matrix.iter().flatten().any(|v| !v.is_finite()) {
            return Err(AdvancedError::InvalidMatrix {
                reason: "all stiffness entries must be finite".to_string(),
            });
        }
        let mut largest = 0.0f64;
        for row in &d_matrix {
            for value in row {
                largest = largest.max(value.abs());
            }
        }
        if largest <= 0.0 {
            return Err(AdvancedError::InvalidMatrix {
                reason: "the stiffness matrix is zero".to_string(),
            });
        }
        for i in 0..6 {
            for j in 0..6 {
                if (d_matrix[i][j] - d_matrix[j][i]).abs() > 1.0e-10 * largest {
                    return Err(AdvancedError::InvalidMatrix {
                        reason: format!("matrix is not symmetric at ({i}, {j})"),
                    });
                }
            }
        }
        if !is_positive_definite(&d_matrix) {
            return Err(AdvancedError::InvalidMatrix {
                reason: "matrix is not positive definite".to_string(),
            });
        }
        Ok(Self { d_matrix })
    }

    /// Isotropic convenience constructor.
    ///
    /// # Errors
    /// Same validation as [`AnisotropicElastic::new`].
    pub fn isotropic(young: f64, poisson: f64) -> Result<Self, AdvancedError> {
        crate::validate_isotropic(young, poisson)?;
        Self::new(d6_iso(young, poisson))
    }

    /// Build the stiffness matrix from orthotropic engineering constants.
    ///
    /// `e1,e2,e3` are the Young moduli, `nu12,nu13,nu23` the Poisson ratios
    /// for loading along 1, 2 and 3 (so that `S12 = -nu12/E1`, ...), and
    /// `g12,g13,g23` the shear moduli (xy, xz, yz).
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for non-positive moduli or a
    /// Poisson ratio outside `(-1, 0.5)`, and [`AdvancedError::InvalidMatrix`]
    /// when the resulting compliance is not positive definite.
    #[allow(clippy::too_many_arguments)]
    pub fn from_engineering_constants(
        e1: f64,
        e2: f64,
        e3: f64,
        nu12: f64,
        nu13: f64,
        nu23: f64,
        g12: f64,
        g13: f64,
        g23: f64,
    ) -> Result<Self, AdvancedError> {
        for (name, value) in [
            ("e1", e1),
            ("e2", e2),
            ("e3", e3),
            ("g12", g12),
            ("g13", g13),
            ("g23", g23),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(AdvancedError::InvalidParameter {
                    name,
                    value,
                    reason: "must be finite and strictly positive",
                });
            }
        }
        for (name, value) in [("nu12", nu12), ("nu13", nu13), ("nu23", nu23)] {
            if !value.is_finite() || value <= -1.0 || value >= 0.5 {
                return Err(AdvancedError::InvalidParameter {
                    name,
                    value,
                    reason: "must satisfy -1 < nu < 0.5",
                });
            }
        }
        let mut compliance = [[0.0; 6]; 6];
        compliance[0][0] = 1.0 / e1;
        compliance[1][1] = 1.0 / e2;
        compliance[2][2] = 1.0 / e3;
        compliance[3][3] = 1.0 / g12;
        compliance[4][4] = 1.0 / g13;
        compliance[5][5] = 1.0 / g23;
        compliance[0][1] = -nu12 / e1;
        compliance[1][0] = compliance[0][1];
        compliance[0][2] = -nu13 / e1;
        compliance[2][0] = compliance[0][2];
        compliance[1][2] = -nu23 / e2;
        compliance[2][1] = compliance[1][2];
        let stiffness = invert6(&compliance)?;
        Self::new(stiffness)
    }

    /// Compliance matrix (inverse of [`AnisotropicElastic::d_matrix`]).
    ///
    /// # Errors
    /// [`AdvancedError::InvalidMatrix`] when the matrix is singular.
    pub fn compliance(&self) -> Result<[[f64; 6]; 6], AdvancedError> {
        invert6(&self.d_matrix)
    }

    /// Stiffness matrix in a frame rotated by `rotation`.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidMatrix`] when `rotation` is not a proper
    /// orthonormal matrix, or when the rotated matrix fails validation.
    pub fn rotated(&self, rotation: [[f64; 3]; 3]) -> Result<Self, AdvancedError> {
        if rotation.iter().flatten().any(|v| !v.is_finite()) {
            return Err(AdvancedError::InvalidMatrix {
                reason: "rotation entries must be finite".to_string(),
            });
        }
        for i in 0..3 {
            for j in 0..3 {
                let mut dot = 0.0;
                for k in 0..3 {
                    dot += rotation[i][k] * rotation[j][k];
                }
                let expected = if i == j { 1.0 } else { 0.0 };
                if (dot - expected).abs() > 1.0e-9 {
                    return Err(AdvancedError::InvalidMatrix {
                        reason: "rotation matrix is not orthonormal".to_string(),
                    });
                }
            }
        }
        let determinant = rotation[0][0]
            * (rotation[1][1] * rotation[2][2] - rotation[1][2] * rotation[2][1])
            - rotation[0][1] * (rotation[1][0] * rotation[2][2] - rotation[1][2] * rotation[2][0])
            + rotation[0][2] * (rotation[1][0] * rotation[2][1] - rotation[1][1] * rotation[2][0]);
        if (determinant - 1.0).abs() > 1.0e-9 {
            return Err(AdvancedError::InvalidMatrix {
                reason: "rotation matrix is not a proper rotation (det != 1)".to_string(),
            });
        }
        Self::new(rotate_d_matrix(&self.d_matrix, &rotation))
    }
}

/// Cholesky test for symmetry-positive-definiteness (no pivoting needed for a
/// symmetric positive definite matrix).
fn is_positive_definite(d: &[[f64; 6]; 6]) -> bool {
    let mut a = *d;
    for i in 0..6 {
        let pivot = a[i][i];
        if !pivot.is_finite() || pivot <= 0.0 {
            return false;
        }
        for j in (i + 1)..6 {
            let factor = a[j][i] / pivot;
            for k in i..6 {
                a[j][k] -= factor * a[i][k];
            }
        }
    }
    true
}

impl AdvancedMaterial for AnisotropicElastic {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        _dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        let _ = state;
        if strain.iter().any(|v| !v.is_finite()) {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        (mat_vec(&self.d_matrix, strain), self.d_matrix, true)
    }

    fn name(&self) -> &'static str {
        "AnisotropicElastic"
    }
}
