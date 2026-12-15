//! Orthotropic, engineering-constants and fully anisotropic linear elasticity.
//!
//! The constants and their order reproduce `../src/elastics.f`,
//! `../src/orthotropic.f` and `../src/anisotropic.f`:
//!
//! * `TYPE=ORTHO`: `D1111, D1122, D2222, D1133, D2233, D3333, D1212, D1313,
//!   D2323`;
//! * `TYPE=ENGINEERING CONSTANTS`: `E1, E2, E3, nu12, nu13, nu23, G12, G13,
//!   G23`, converted with the `gam` expressions of `../src/elastics.f`;
//! * `TYPE=ANISO`: the 21 constants `D1111, D1122, D2222, D1133, D2233, D3333,
//!   D1112, D2212, D3312, D1212, D1113, D2213, D3313, D1213, D1313, D1123,
//!   D2223, D3323, D1223, D1323, D2323`.
//!
//! Stress/strain vectors use the CalculiX order `[xx, yy, zz, xy, xz, yz]` and
//! engineering shear strains.  The off-diagonal constants that couple a
//! normal stress with a shear strain are **not** doubled: the tensor
//! contraction contains both `C_1112 e_12` and `C_1121 e_21`, i.e.
//! `C_1112 gamma_12`.  This is exactly the `stiff` layout of
//! `../src/linel.f`, where `fxy = 2 emec(4)` multiplies `stiff(7) = D1212`
//! and `stiff(1..6)` contains the normal/shear coupling directly.
//!
//! The fourth-order tensor rotates with
//! `D'_ijkl = D_abcd R_ia R_jb R_kc R_ld`, as in `../src/linel.f` and
//! `../src/transformatrix.f`.  In Voigt form this is `D' = S D Sᵀ` with
//! [`crate::voigt::stress_transform`] (and the strain transform is `Sᵀ`).

use crate::error::MaterialError;
use crate::voigt::{isotropic_d6, mat_vec, stress_transform};
use crate::{Constitutive, State, Strain6, Stress6};

/// Linear elastic material with a general (possibly anisotropic) stiffness.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrthotropicElastic {
    d: [[f64; 6]; 6],
}

impl OrthotropicElastic {
    /// Build from the nine `TYPE=ORTHO` constants.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidElastic`] when the resulting matrix is
    /// not symmetric positive definite.
    pub fn from_orthotropic(constants: &[f64; 9]) -> Result<Self, MaterialError> {
        let d = [
            [constants[0], constants[1], constants[3], 0.0, 0.0, 0.0],
            [constants[1], constants[2], constants[4], 0.0, 0.0, 0.0],
            [constants[3], constants[4], constants[5], 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, constants[6], 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, constants[7], 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, constants[8]],
        ];
        Self::from_d6(d)
    }

    /// Build the orthotropic stiffness from the nine `TYPE=ENGINEERING
    /// CONSTANTS` values.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidElastic`] for non-positive moduli,
    /// non-finite Poisson ratios or a non-positive-definite result.
    pub fn from_engineering_constants(constants: &[f64; 9]) -> Result<Self, MaterialError> {
        let (e1, e2, e3) = (constants[0], constants[1], constants[2]);
        let (nu12, nu13, nu23) = (constants[3], constants[4], constants[5]);
        let (g12, g13, g23) = (constants[6], constants[7], constants[8]);
        if !e1.is_finite()
            || !e2.is_finite()
            || !e3.is_finite()
            || e1 <= 0.0
            || e2 <= 0.0
            || e3 <= 0.0
        {
            return Err(MaterialError::elastic(
                "engineering-constants Young's moduli must be finite and positive",
            ));
        }
        if !g12.is_finite()
            || !g13.is_finite()
            || !g23.is_finite()
            || g12 <= 0.0
            || g13 <= 0.0
            || g23 <= 0.0
        {
            return Err(MaterialError::elastic(
                "engineering-constants shear moduli must be finite and positive",
            ));
        }
        if !nu12.is_finite() || !nu13.is_finite() || !nu23.is_finite() {
            return Err(MaterialError::elastic(
                "engineering-constants Poisson ratios must be finite",
            ));
        }
        // `../src/elastics.f` lines 208-224.
        let un21 = nu12 * e2 / e1;
        let un31 = nu13 * e3 / e1;
        let un32 = nu23 * e3 / e2;
        let denominator = 1.0 - nu12 * un21 - nu23 * un32 - un31 * nu13 - 2.0 * un21 * un32 * nu13;
        let gam = 1.0 / denominator;
        if !gam.is_finite() || gam <= 0.0 {
            return Err(MaterialError::elastic(
                "engineering-constants Poisson ratios give a singular compliance",
            ));
        }
        let d = [
            [
                e1 * (1.0 - nu23 * un32) * gam,
                e1 * (un21 + un31 * nu23) * gam,
                e1 * (un31 + un21 * un32) * gam,
                0.0,
                0.0,
                0.0,
            ],
            [
                e1 * (un21 + un31 * nu23) * gam,
                e2 * (1.0 - nu13 * un31) * gam,
                e2 * (un32 + nu12 * un31) * gam,
                0.0,
                0.0,
                0.0,
            ],
            [
                e1 * (un31 + un21 * un32) * gam,
                e2 * (un32 + nu12 * un31) * gam,
                e3 * (1.0 - nu12 * un21) * gam,
                0.0,
                0.0,
                0.0,
            ],
            [0.0, 0.0, 0.0, g12, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, g13, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, g23],
        ];
        Self::from_d6(d)
    }

    /// Build from the 21 `TYPE=ANISO` constants in `../src/anisol.f` order.
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidElastic`] when the matrix is not
    /// symmetric positive definite.
    pub fn from_anisotropic(constants: &[f64; 21]) -> Result<Self, MaterialError> {
        let c = constants;
        // `../src/anisotropic.f` stores the *tensor* components.  With
        // engineering shear strains the coupling entries are not doubled:
        // `sigma_11 = C_1112 e_12 + C_1121 e_21 = C_1112 gamma_12`, while the
        // diagonal shear entry is `D_44 = C_1212` (`linel.f` multiplies the
        // engineering shear by `stiff(7) = C_1212`).
        let d = [
            [c[0], c[1], c[3], c[6], c[10], c[15]],
            [c[1], c[2], c[4], c[7], c[11], c[16]],
            [c[3], c[4], c[5], c[8], c[12], c[17]],
            [c[6], c[7], c[8], c[9], c[13], c[18]],
            [c[10], c[11], c[12], c[13], c[14], c[19]],
            [c[15], c[16], c[17], c[18], c[19], c[20]],
        ];
        Self::from_d6(d)
    }

    /// Wrap an existing 6x6 stiffness (engineering Voigt convention).
    ///
    /// # Errors
    /// Returns [`MaterialError::InvalidElastic`] when the matrix is not
    /// symmetric positive definite.
    pub fn from_d6(d: [[f64; 6]; 6]) -> Result<Self, MaterialError> {
        validate_symmetric_positive_definite(&d)?;
        Ok(Self { d })
    }

    /// Isotropic stiffness (used for comparisons and for the fallback of
    /// models that only need an equivalent isotropic tensor).
    #[must_use]
    pub fn isotropic(young: f64, poisson: f64) -> Self {
        let lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
        let mu = young / (2.0 * (1.0 + poisson));
        Self {
            d: isotropic_d6(lambda, mu),
        }
    }

    /// The 6x6 stiffness in material axes.
    #[must_use]
    pub fn d_matrix(&self) -> [[f64; 6]; 6] {
        self.d
    }

    /// Rotate the stiffness from material axes to global axes.
    ///
    /// `r` has the local axes as columns (`local = rᵀ global`), matching
    /// [`ccx_model::Orientation::matrix`].
    #[must_use]
    pub fn rotated(&self, r: &[[f64; 3]; 3]) -> Self {
        let s = stress_transform(r);
        let mut sd = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                sd[i][j] = (0..6).map(|k| s[i][k] * self.d[k][j]).sum();
            }
        }
        let mut d = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                d[i][j] = (0..6).map(|k| sd[i][k] * s[j][k]).sum();
            }
        }
        Self { d }
    }

    /// Equivalent isotropic Lamé parameters (volume average of the tensor).
    ///
    /// This is only used by procedures that require an isotropic model (for
    /// example the current von Mises / Norton fallbacks of the nonlinear
    /// driver); the exact anisotropic response is returned by
    /// [`Self::d_matrix`].
    #[must_use]
    pub fn equivalent_lame(&self) -> (f64, f64) {
        let lambda = (self.d[0][1] + self.d[0][2] + self.d[1][2]) / 3.0;
        let mu = (self.d[3][3] + self.d[4][4] + self.d[5][5]) / 3.0;
        (lambda, mu)
    }
}

impl Constitutive for OrthotropicElastic {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State) {
        (mat_vec(&self.d, strain), self.d, state.clone())
    }
}

fn validate_symmetric_positive_definite(d: &[[f64; 6]; 6]) -> Result<(), MaterialError> {
    let scale = d
        .iter()
        .flatten()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return Err(MaterialError::elastic(
            "the stiffness tensor is zero or non-finite",
        ));
    }
    for i in 0..6 {
        for j in (i + 1)..6 {
            if (d[i][j] - d[j][i]).abs() > 1.0e-10 * scale {
                return Err(MaterialError::elastic(format!(
                    "the stiffness tensor is not symmetric at ({i}, {j})"
                )));
            }
        }
    }
    // Cholesky factorisation; a failure means the tensor is not positive
    // definite (a negative or zero pivot).
    let mut l = [[0.0_f64; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let mut sum = d[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return Err(MaterialError::elastic(
                        "the stiffness tensor is not positive definite",
                    ));
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::voigt::{rotate_strain, rotate_stress};

    fn ortho() -> OrthotropicElastic {
        OrthotropicElastic::from_orthotropic(&[
            500_000.0, 157_200.0, 400_000.0, 120_000.0, 100_000.0, 300_000.0, 126_200.0, 110_000.0,
            90_000.0,
        ])
        .unwrap()
    }

    #[test]
    fn isotropic_constants_reproduce_d6() {
        let m = OrthotropicElastic::isotropic(210_000.0, 0.3);
        let lambda = 210_000.0 * 0.3 / (1.3 * 0.4);
        let mu = 210_000.0 / 2.6;
        assert!((m.d_matrix()[0][0] - (lambda + 2.0 * mu)).abs() < 1e-9);
        assert!((m.d_matrix()[0][1] - lambda).abs() < 1e-9);
        assert!((m.d_matrix()[3][3] - mu).abs() < 1e-9);
    }

    #[test]
    fn engineering_constants_match_ortho_tensor() {
        // Build a tensor from engineering constants and read it back through
        // the compliance: uniaxial stress along 1 gives strain 1/E1.
        let e = OrthotropicElastic::from_engineering_constants(&[
            140_000.0, 10_000.0, 10_000.0, 0.3, 0.3, 0.3, 5_000.0, 5_000.0, 4_000.0,
        ])
        .unwrap();
        let compliance = inverse6(e.d_matrix());
        assert!((compliance[0][0] - 1.0 / 140_000.0).abs() < 1e-14);
        assert!((compliance[1][0] + 0.3 / 140_000.0).abs() < 1e-14);
    }

    #[test]
    fn rigid_rotation_preserves_energy_and_rotates_stress() {
        let m = ortho();
        // 90 degrees about z: local x -> global y.
        let r = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let rotated = m.rotated(&r);
        let strain_local = [1e-3, 2e-4, -3e-4, 4e-4, 5e-5, -2e-5];
        let stress_local = mat_vec(&m.d_matrix(), &strain_local);
        let stress_global = mat_vec(&rotated.d_matrix(), &rotate_strain(&r, &strain_local));
        let expected = rotate_stress(&r, &stress_local);
        for i in 0..6 {
            assert!((stress_global[i] - expected[i]).abs() < 1e-8, "row {i}");
        }
    }

    #[test]
    fn anisotropic_constants_follow_calculix_order() {
        // D1112 = 7: a shear strain gamma_xy = 1 induces sxx = 7.
        let mut c = [0.0; 21];
        c[0] = 1000.0;
        c[2] = 1000.0;
        c[5] = 1000.0;
        c[9] = 400.0;
        c[14] = 400.0;
        c[20] = 400.0;
        c[6] = 7.0;
        let m = OrthotropicElastic::from_anisotropic(&c).unwrap();
        let stress = mat_vec(&m.d_matrix(), &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
        assert!((stress[0] - 7.0).abs() < 1e-12);
    }

    #[test]
    fn rejects_non_positive_definite_tensor() {
        let bad = [[0.0; 6]; 6];
        assert!(OrthotropicElastic::from_d6(bad).is_err());
    }

    fn inverse6(m: [[f64; 6]; 6]) -> [[f64; 6]; 6] {
        let mut a = m;
        let mut inv = [[0.0; 6]; 6];
        for (i, row) in inv.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        for col in 0..6 {
            let mut pivot = col;
            for row in (col + 1)..6 {
                if a[row][col].abs() > a[pivot][col].abs() {
                    pivot = row;
                }
            }
            a.swap(col, pivot);
            inv.swap(col, pivot);
            let p = a[col][col];
            for j in 0..6 {
                a[col][j] /= p;
                inv[col][j] /= p;
            }
            for row in 0..6 {
                if row == col {
                    continue;
                }
                let f = a[row][col];
                for j in 0..6 {
                    a[row][j] -= f * a[col][j];
                    inv[row][j] -= f * inv[col][j];
                }
            }
        }
        inv
    }
}
