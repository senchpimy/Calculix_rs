//! One-node mass element `MASS`.
//!
//! CalculiX stores the nodal mass of a `MASS` element in `rhcon(1,1,imat)`
//! (`src/masss.f`) and assembles only the three translational diagonal terms
//! in `src/e_c3d.f`:
//!
//! ```text
//! sm(i1,i1) = rhcon(1,1,imat),  i1 = 1..3
//! ```
//!
//! with `nope = 1` and `ndof = 3` (`src/mafilldmss.f`). The `*MASS` value is
//! divided by 180 for axisymmetric structures (`iaxial = 180`); that scaling
//! belongs to the input stage and is not repeated here.
//!
//! CalculiX has **no** rotary inertia input for `MASS`. The `inertia`
//! argument of [`mass_matrix`] is a documented extension: when
//! `Some([Ix, Iy, Iz])` the matrix becomes 6×6 with a diagonal
//! `[m, m, m, Ix, Iy, Iz]`, i.e. rotational dofs 4..6 (`*USER ELEMENT`
//! convention) are activated. When `None` the result is the 3×3 matrix of
//! CalculiX.

use crate::Elem3Error;

/// Number of dofs of a `MASS` element matrix: 3 without rotary inertia
/// (CalculiX), 6 with it (extension).
pub fn mass_dofs(inertia: Option<[f64; 3]>) -> usize {
    if inertia.is_some() { 6 } else { 3 }
}

/// Consistent mass matrix of a `MASS` element, row-major.
///
/// * `node_count` must be `1`: CalculiX's `MASS` element has exactly one node
///   (`src/e_c3d.f`, `nope = 1`).
/// * `mass` must be finite and strictly positive.
/// * `inertia = None` returns the 3×3 translational matrix
///   `diag(m, m, m)`; `Some([Ix, Iy, Iz])` returns the 6×6 matrix
///   `diag(m, m, m, Ix, Iy, Iz)`.
pub fn mass_matrix(
    node_count: usize,
    mass: f64,
    inertia: Option<[f64; 3]>,
) -> Result<Vec<f64>, Elem3Error> {
    if node_count != 1 {
        return Err(Elem3Error::NodeCount {
            kind: "MASS",
            expected: 1,
            got: node_count,
        });
    }
    if !mass.is_finite() || mass <= 0.0 {
        return Err(Elem3Error::InvalidMass { mass });
    }
    let n = mass_dofs(inertia);
    let mut m = vec![0.0; n * n];
    for d in 0..3 {
        m[d * n + d] = mass;
    }
    if let Some(rot) = inertia {
        for (k, value) in rot.iter().enumerate() {
            if !value.is_finite() || *value < 0.0 {
                return Err(Elem3Error::InvalidInertia {
                    component: k + 1,
                    value: *value,
                });
            }
            m[(3 + k) * n + 3 + k] = *value;
        }
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translational_only() {
        let m = mass_matrix(1, 2.5, None).unwrap();
        assert_eq!(m.len(), 9);
        assert_eq!((m[0], m[4], m[8]), (2.5, 2.5, 2.5));
        assert_eq!(m.iter().filter(|v| **v != 0.0).count(), 3);
    }

    #[test]
    fn rotary_inertia() {
        let m = mass_matrix(1, 2.0, Some([0.1, 0.2, 0.3])).unwrap();
        assert_eq!(m.len(), 36);
        let diag: Vec<f64> = (0..6).map(|i| m[7 * i]).collect();
        assert_eq!(diag, vec![2.0, 2.0, 2.0, 0.1, 0.2, 0.3]);
        assert_eq!(m.iter().filter(|v| **v != 0.0).count(), 6);
        assert_eq!(mass_dofs(Some([1.0; 3])), 6);
    }

    #[test]
    fn rejects_bad_data() {
        assert!(matches!(
            mass_matrix(2, 1.0, None),
            Err(Elem3Error::NodeCount { .. })
        ));
        assert!(matches!(
            mass_matrix(1, 0.0, None),
            Err(Elem3Error::InvalidMass { .. })
        ));
        assert!(matches!(
            mass_matrix(1, 1.0, Some([1.0, -1.0, 1.0])),
            Err(Elem3Error::InvalidInertia { component: 2, .. })
        ));
    }
}
