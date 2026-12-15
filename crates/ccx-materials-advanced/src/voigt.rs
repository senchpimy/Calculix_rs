//! Six-component Voigt algebra with engineering shear strains.
//!
//! Component order is `[xx, yy, zz, xy, xz, yz]` (the CalculiX order, see
//! `ccx-fem::material::d6`).  Stress vectors hold the physical shear stresses
//! while strain vectors hold **engineering** shears
//! (`gamma_xy = 2 e_xy`, ...).  The double contraction therefore weights the
//! shear components by two ([`SHEAR_WEIGHT`]).
//!
//! Everything here is fixed-size and panics only on impossible internal
//! invariants (the caller never supplies array indices).

use crate::{AdvancedError, Strain6, Stress6};

/// Weight of each Voigt component in a tensor double contraction.
pub const SHEAR_WEIGHT: [f64; 6] = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// Mapping from a Voigt index to the symmetric tensor index pair.
pub const TENSOR_PAIR: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// Kronecker delta written on the six normal/shear components.
pub const IDENTITY6: [f64; 6] = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0];

/// Lamé parameters `(lambda, mu)` of an isotropic material.
#[must_use]
pub fn lame(young: f64, poisson: f64) -> (f64, f64) {
    let lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let mu = young / (2.0 * (1.0 + poisson));
    (lambda, mu)
}

/// Bulk modulus `K = E / (3 (1 - 2 nu))`.
#[must_use]
pub fn bulk(young: f64, poisson: f64) -> f64 {
    young / (3.0 * (1.0 - 2.0 * poisson))
}

/// Isotropic elasticity matrix for engineering shear strains.
#[must_use]
pub fn d6_iso(young: f64, poisson: f64) -> [[f64; 6]; 6] {
    let (lambda, mu) = lame(young, poisson);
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

/// Weighted inner product `a : b` of two symmetric tensors in Voigt form.
#[must_use]
pub fn double_contract(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    let mut sum = 0.0;
    for (w, (x, y)) in SHEAR_WEIGHT.iter().zip(a.iter().zip(b.iter())) {
        sum += w * x * y;
    }
    sum
}

/// Weighted tensor norm `sqrt(a : a)`.
#[must_use]
pub fn tensor_norm(a: &[f64; 6]) -> f64 {
    double_contract(a, a).sqrt()
}

/// Deviatoric part `s = sigma - tr(sigma)/3 I`.
#[must_use]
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

/// Von Mises equivalent stress `sqrt(3/2 s : s)`.
#[must_use]
pub fn von_mises(sigma: &Stress6) -> f64 {
    let s = deviatoric(sigma);
    (1.5 * double_contract(&s, &s)).sqrt()
}

/// Matrix-vector product for a six-component Voigt matrix.
#[must_use]
pub fn mat_vec(d: &[[f64; 6]; 6], v: &[f64; 6]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (i, row) in d.iter().enumerate() {
        let mut sum = 0.0;
        for (dij, vj) in row.iter().zip(v.iter()) {
            sum += dij * vj;
        }
        out[i] = sum;
    }
    out
}

/// Matrix product `a b` of two six-component Voigt matrices.
#[must_use]
pub fn mat_mul(a: &[[f64; 6]; 6], b: &[[f64; 6]; 6]) -> [[f64; 6]; 6] {
    let mut out = [[0.0; 6]; 6];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            let mut sum = 0.0;
            for k in 0..6 {
                sum += a[i][k] * b[k][j];
            }
            *value = sum;
        }
    }
    out
}

/// Transpose of a six-component Voigt matrix.
#[must_use]
pub fn transpose(a: &[[f64; 6]; 6]) -> [[f64; 6]; 6] {
    let mut out = [[0.0; 6]; 6];
    for (i, row) in a.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            out[j][i] = *value;
        }
    }
    out
}

/// Invert a six-component matrix with partial-pivoting Gauss elimination.
///
/// # Errors
/// Returns [`AdvancedError::InvalidMatrix`] when the matrix is singular to
/// working precision.
pub fn invert6(a: &[[f64; 6]; 6]) -> Result<[[f64; 6]; 6], AdvancedError> {
    let mut m = *a;
    let mut inv = [[0.0; 6]; 6];
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for col in 0..6 {
        // Largest pivot in this column.
        let mut pivot = col;
        let mut best = m[col][col].abs();
        for (r, row) in m.iter().enumerate().skip(col + 1) {
            if row[col].abs() > best {
                best = row[col].abs();
                pivot = r;
            }
        }
        if !best.is_finite() || best <= f64::MIN_POSITIVE {
            return Err(AdvancedError::InvalidMatrix {
                reason: format!("matrix is singular at column {col}"),
            });
        }
        if pivot != col {
            m.swap(col, pivot);
            inv.swap(col, pivot);
        }
        let diagonal = m[col][col];
        for value in m[col].iter_mut() {
            *value /= diagonal;
        }
        for value in inv[col].iter_mut() {
            *value /= diagonal;
        }
        for r in 0..6 {
            if r == col {
                continue;
            }
            let factor = m[r][col];
            if factor == 0.0 {
                continue;
            }
            for c in 0..6 {
                m[r][c] -= factor * m[col][c];
                inv[r][c] -= factor * inv[col][c];
            }
        }
    }
    Ok(inv)
}

/// Eigenvalues and eigenvectors of a symmetric 3x3 tensor.
///
/// Returns the eigenvalues in **descending** order and the corresponding
/// eigenvectors as columns (`vectors[i][k]` is component `i` of eigenvector
/// `k`).  The cyclic Jacobi method is used; no iteration can fail.
#[must_use]
pub fn principal_stress(sigma: &Stress6) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut a = [
        [sigma[0], sigma[3], sigma[4]],
        [sigma[3], sigma[1], sigma[5]],
        [sigma[4], sigma[5], sigma[2]],
    ];
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    for _ in 0..64 {
        // Largest off-diagonal entry.
        let mut p = 0;
        let mut q = 1;
        let mut max = a[0][1].abs();
        if a[0][2].abs() > max {
            max = a[0][2].abs();
            p = 0;
            q = 2;
        }
        if a[1][2].abs() > max {
            max = a[1][2].abs();
            p = 1;
            q = 2;
        }
        let scale = a[0][0].abs() + a[1][1].abs() + a[2][2].abs() + 1.0;
        if max <= 1.0e-15 * scale {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let theta = 0.5 * (aqq - app) / apq;
        let t = if theta >= 0.0 {
            1.0 / (theta + (1.0 + theta * theta).sqrt())
        } else {
            -1.0 / (-theta + (1.0 + theta * theta).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        for k in 0..3 {
            if k != p && k != q {
                let akp = a[k][p];
                let akq = a[k][q];
                a[k][p] = c * akp - s * akq;
                a[p][k] = a[k][p];
                a[k][q] = s * akp + c * akq;
                a[q][k] = a[k][q];
            }
        }
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for row in v.iter_mut() {
            let vkp = row[p];
            let vkq = row[q];
            row[p] = c * vkp - s * vkq;
            row[q] = s * vkp + c * vkq;
        }
    }

    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| {
        a[j][j]
            .partial_cmp(&a[i][i])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut values = [0.0; 3];
    let mut vectors = [[0.0; 3]; 3];
    for (slot, &k) in order.iter().enumerate() {
        values[slot] = a[k][k];
        for i in 0..3 {
            vectors[i][slot] = v[i][k];
        }
    }
    // Normalise: Jacobi keeps the columns orthonormal, but round-off may
    // accumulate after many rotations.
    for k in 0..3 {
        let norm = (vectors[0][k] * vectors[0][k]
            + vectors[1][k] * vectors[1][k]
            + vectors[2][k] * vectors[2][k])
            .sqrt();
        if norm > 0.0 {
            for row in &mut vectors {
                row[k] /= norm;
            }
        }
    }
    (values, vectors)
}

/// Rebuild a stress tensor from principal values and eigenvectors.
#[must_use]
pub fn stress_from_principal(values: &[f64; 3], vectors: &[[f64; 3]; 3]) -> Stress6 {
    let mut sigma = [0.0; 6];
    for (a, &(i, j)) in TENSOR_PAIR.iter().enumerate() {
        let mut sum = 0.0;
        for k in 0..3 {
            sum += values[k] * vectors[i][k] * vectors[j][k];
        }
        sigma[a] = sum;
    }
    sigma
}

/// Rebuild an engineering strain tensor from principal values and
/// eigenvectors (off-diagonal components are doubled).
#[must_use]
pub fn strain_from_principal(values: &[f64; 3], vectors: &[[f64; 3]; 3]) -> Strain6 {
    let mut strain = stress_from_principal(values, vectors);
    for (a, &(i, j)) in TENSOR_PAIR.iter().enumerate() {
        if i != j {
            strain[a] *= 2.0;
        }
    }
    strain
}

/// Rotate a six-component stiffness matrix.
///
/// `rotation[i][j]` is the component of the new basis vector `e'_j` along the
/// old axis `e_i`, so the fourth-order tensor transforms as
/// `C'_ijkl = Q_iI Q_jJ Q_kK Q_lL C_IJKL`.  This is the transformation used by
/// `*ORIENTATION` in CalculiX (`anisotropic.f` + `transformatrix.f`).
#[must_use]
pub fn rotate_d_matrix(d: &[[f64; 6]; 6], rotation: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    // Expand the Voigt matrix to the fourth-order tensor.
    let mut c = [[[[0.0f64; 3]; 3]; 3]; 3];
    for (a, &(i, j)) in TENSOR_PAIR.iter().enumerate() {
        for (b, &(k, l)) in TENSOR_PAIR.iter().enumerate() {
            c[i][j][k][l] = d[a][b];
            c[j][i][k][l] = d[a][b];
            c[i][j][l][k] = d[a][b];
            c[j][i][l][k] = d[a][b];
        }
    }
    let mut rotated = [[[[0.0f64; 3]; 3]; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    let mut sum = 0.0;
                    for big_i in 0..3 {
                        for big_j in 0..3 {
                            for big_k in 0..3 {
                                for big_l in 0..3 {
                                    sum += rotation[i][big_i]
                                        * rotation[j][big_j]
                                        * rotation[k][big_k]
                                        * rotation[l][big_l]
                                        * c[big_i][big_j][big_k][big_l];
                                }
                            }
                        }
                    }
                    rotated[i][j][k][l] = sum;
                }
            }
        }
    }
    let mut out = [[0.0; 6]; 6];
    for (a, &(i, j)) in TENSOR_PAIR.iter().enumerate() {
        for (b, &(k, l)) in TENSOR_PAIR.iter().enumerate() {
            out[a][b] = rotated[i][j][k][l];
        }
    }
    out
}

/// Central-difference algorithmic tangent of a stress update.
///
/// The map is evaluated with a fresh copy of `state` for every perturbation,
/// so `state` itself is never modified.  A relative step of `1e-7` is used,
/// which keeps truncation and round-off errors below `1e-8` for the material
/// models of this crate.  This is the consistent tangent of the *algorithm*
/// (including any damage or principal-axis update) to machine precision.
#[must_use]
pub fn numerical_tangent<F>(
    mut evaluate: F,
    strain: &Strain6,
    state: &crate::MaterialState,
) -> [[f64; 6]; 6]
where
    F: FnMut(&Strain6, &mut crate::MaterialState) -> Stress6,
{
    const STEP: f64 = 1.0e-7;
    let mut tangent = [[0.0; 6]; 6];
    #[allow(clippy::needless_range_loop)]
    for j in 0..6 {
        let h = STEP * strain[j].abs().max(1.0);
        let mut plus = *strain;
        let mut minus = *strain;
        plus[j] += h;
        minus[j] -= h;
        let sp = evaluate(&plus, &mut state.clone());
        let sm = evaluate(&minus, &mut state.clone());
        for i in 0..6 {
            tangent[i][j] = (sp[i] - sm[i]) / (2.0 * h);
        }
    }
    tangent
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobi_recovers_principal_triaxial() {
        let sigma = [3.0, 1.0, 2.0, 0.0, 0.0, 0.0];
        let (values, _) = principal_stress(&sigma);
        assert!((values[0] - 3.0).abs() < 1e-14);
        assert!((values[1] - 2.0).abs() < 1e-14);
        assert!((values[2] - 1.0).abs() < 1e-14);
    }

    #[test]
    fn jacobi_recovers_rotated_tensor() {
        let angle: f64 = 0.37;
        let (s, c) = angle.sin_cos();
        let rotation = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let principal = [5.0, -2.0, 1.0];
        let sigma = stress_from_principal(&principal, &rotation);
        let (values, _) = principal_stress(&sigma);
        assert!((values[0] - 5.0).abs() < 1e-12);
        assert!((values[1] - 1.0).abs() < 1e-12);
        assert!((values[2] + 2.0).abs() < 1e-12);
    }

    #[test]
    fn identity_rotation_keeps_matrix() {
        let d = d6_iso(210_000.0, 0.3);
        let rotated = rotate_d_matrix(&d, &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        for i in 0..6 {
            for j in 0..6 {
                assert!((rotated[i][j] - d[i][j]).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn invert_round_trip() {
        let d = d6_iso(210_000.0, 0.3);
        let inv = invert6(&d).unwrap();
        let identity = mat_mul(&d, &inv);
        for (i, row) in identity.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((value - expected).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn singular_matrix_is_rejected() {
        let zero = [[0.0; 6]; 6];
        assert!(invert6(&zero).is_err());
    }
}
