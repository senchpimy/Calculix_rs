//! Small dense helpers for the six-component Voigt notation used by CalculiX.
//!
//! Component order is `[xx, yy, zz, xy, xz, yz]` and all *strain* vectors use
//! engineering shear strains (`gamma_xy = 2 e_xy`, ...), exactly as
//! `ccx-fem::material`.  Stress vectors store the physical shear stresses
//! `s_xy`, `s_xz`, `s_yz`.
//!
//! For a symmetric second order tensor the double contraction is
//!
//! ```text
//! a : b = sum_i a_i b_i  +  2 sum_{i=4..6} a_i b_i
//! ```
//!
//! i.e. the shear components carry a weight of two.  This is encoded in
//! [`SHEAR_WEIGHT`].

use crate::Stress6;

/// Weight of each Voigt component in a tensor double contraction.
pub const SHEAR_WEIGHT: [f64; 6] = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// Mapping from a Voigt index to the symmetric tensor index pair.
pub const TENSOR_PAIR: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// Weighted inner product `a : b` of two symmetric tensors in Voigt form.
#[inline]
pub fn double_contract(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    let mut sum = 0.0;
    for i in 0..6 {
        sum += SHEAR_WEIGHT[i] * a[i] * b[i];
    }
    sum
}

/// Weighted norm `sqrt(a : a)`.
#[inline]
pub fn tensor_norm(a: &[f64; 6]) -> f64 {
    double_contract(a, a).sqrt()
}

/// Deviatoric part of a stress tensor: `s = sigma - tr(sigma)/3 * I`.
#[inline]
pub fn deviatoric(sigma: &Stress6) -> Stress6 {
    let p = (sigma[0] + sigma[1] + sigma[2]) / 3.0;
    [
        sigma[0] - p,
        sigma[1] - p,
        sigma[2] - p,
        sigma[3],
        sigma[4],
        sigma[5],
    ]
}

/// Isotropic elasticity matrix for engineering shear strains.
///
/// `lambda` is the first Lamé parameter and `mu` the shear modulus.  This is
/// identical to `ccx_fem::material::d6`, with `D[3][3] = D[4][4] = D[5][5] =
/// mu` because the shear strain components are engineering shears.
#[inline]
pub fn isotropic_d6(lambda: f64, mu: f64) -> [[f64; 6]; 6] {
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

/// Voigt transform of a stress tensor for the rotation matrix `r`.
///
/// `r` has the local axes as its **columns** (`local = rᵀ global`), exactly
/// like [`ccx_model::Orientation::matrix`] and `../src/transformatrix.f`.  The
/// returned matrix `S` satisfies `sigma_global = S sigma_local` for the
/// Voigt order `[xx, yy, zz, xy, xz, yz]`.  The entries coupling a normal
/// component with a shear component carry the factor two of the engineering
/// strain convention.
#[must_use]
pub fn stress_transform(r: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let mut s = [[0.0; 6]; 6];
    for (row, (i, j)) in TENSOR_PAIR.iter().copied().enumerate() {
        for (col, (k, l)) in TENSOR_PAIR.iter().copied().enumerate() {
            let value = if k == l {
                r[i][k] * r[j][k]
            } else {
                r[i][k] * r[j][l] + r[i][l] * r[j][k]
            };
            s[row][col] = value;
        }
    }
    s
}

/// Voigt transform of an **engineering strain** tensor for the rotation `r`.
///
/// This is the transpose of [`stress_transform`]: `epsilon_global =
/// T epsilon_local`.  It is the transform used by `materialdata_me.f` for the
/// thermal expansion tensor (`eth` is rotated as a second-order tensor and the
/// shear components are engineering shears).
#[must_use]
pub fn strain_transform(r: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let mut t = [[0.0; 6]; 6];
    for (row, (i, j)) in TENSOR_PAIR.iter().copied().enumerate() {
        let row_is_shear = i != j;
        for (col, (k, l)) in TENSOR_PAIR.iter().copied().enumerate() {
            let col_is_shear = k != l;
            let value = match (row_is_shear, col_is_shear) {
                (false, false) => r[i][k] * r[j][k],
                (false, true) => r[i][k] * r[i][l],
                (true, false) => 2.0 * r[i][k] * r[j][k],
                (true, true) => r[i][k] * r[j][l] + r[i][l] * r[j][k],
            };
            t[row][col] = value;
        }
    }
    t
}

/// Rotate a stress vector from material axes to global axes.
#[must_use]
pub fn rotate_stress(r: &[[f64; 3]; 3], stress: &[f64; 6]) -> [f64; 6] {
    mat_vec(&stress_transform(r), stress)
}

/// Rotate an engineering strain vector from material axes to global axes.
#[must_use]
pub fn rotate_strain(r: &[[f64; 3]; 3], strain: &[f64; 6]) -> [f64; 6] {
    mat_vec(&strain_transform(r), strain)
}

/// Multiply a 6x6 matrix by a 6-vector.
#[inline]
pub fn mat_vec(d: &[[f64; 6]; 6], v: &[f64; 6]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (i, o) in out.iter_mut().enumerate() {
        for (j, vj) in v.iter().enumerate() {
            *o += d[i][j] * vj;
        }
    }
    out
}
