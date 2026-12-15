//! Spring elements `SPRING1`, `SPRING2`, `SPRINGA`.
//!
//! Sources
//! -------
//!
//! * `src/springs.f` — input reading. The first line under `*SPRING` holds
//!   the dof(s) for `SPRING1`/`SPRING2`; for `SPRINGA` it is left blank and
//!   the next line holds the spring constant. With `ORIENTATION=` the dofs
//!   are local; this crate takes global axes and leaves the rotation to the
//!   caller (the direction would otherwise have to be passed in as well).
//! * `src/springstiff_n2f.f` — tangent stiffness.
//! * `src/springforc_n2f.f` — internal forces.
//! * `doc/CalculiX.tex`, sections `spring1`, `spring2`, `springa`.
//!
//! Conventions reproduced
//! ----------------------
//!
//! `SPRING1` (one node, 3 dofs): with `n = e_dof`,
//!
//! ```text
//! F   = k (u . n) n          ->   K = k n n^T          (3 x 3)
//! ```
//!
//! `SPRING2` (two nodes, 6 dofs): with `n1 = e_dof1`, `n2 = e_dof2`,
//!
//! ```text
//! K = k [[ n1 n1^T, -n1 n2^T ],
//!        [ -n2 n1^T,  n2 n2^T ]]
//! ```
//!
//! CalculiX lets both dofs be chosen independently. The contract of this
//! crate has a single `dof` argument, which is used for **both** nodes; this
//! is the only physically sensible choice for a spring
//! (`doc/CalculiX.tex`: "Usually, it does not make sense to take a different
//! degree of freedom in node 1 and node 2").
//!
//! `SPRINGA` (two nodes, 6 dofs): `n = (x2 - x1)/|x2 - x1|`, and the
//! linearised tangent is
//!
//! ```text
//! K = k [[ n n^T, -n n^T ],
//!        [ -n n^T,  n n^T ]]
//! ```
//!
//! The geometrically nonlinear tangent of `src/springstiff_n2f.f` is
//!
//! ```text
//! L0 = |x2 - x1|,  L = |(x2 + u2) - (x1 + u1)|,  n = ((x2 + u2) - (x1 + u1)) / L
//! f  = k (L - L0)
//! c1 = f / L,  c2 = k - c1
//! K3 = c2 n n^T + c1 I                 (3 x 3, for one node pair)
//! ```
//!
//! and the 6×6 matrix is built from `K3` with the same `+/-` block pattern.
//! This is exactly the `c1`/`c2` block of `src/springstiff_n2f.f`; it is
//! exposed as [`spring_stiffness_geometric`] because the contract entry point
//! has no displacement argument and therefore returns the linearised form.
//!
//! In the Fortran the material data is interpolated for every temperature;
//! this crate receives the already-selected constant `k`. A nonlinear
//! `*SPRING,NONLINEAR` curve (`calcspringforc.f`, `src/springs.f`) is not
//! part of the contract; `k` is the tangent at the current elongation.

use crate::{Elem3Error, add_axis_blocks6, axis, check_finite, dof_axis, positive};

/// The three spring element types.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpringKind {
    /// `SPRING1`: one node, acts along the degree of freedom `dof`.
    Spring1,
    /// `SPRING2`: two nodes, acts along `dof` on both nodes.
    Spring2,
    /// `SPRINGA`: two nodes, acts along the line joining them.
    SpringA,
}

impl SpringKind {
    /// Name used in error messages.
    pub fn name(self) -> &'static str {
        match self {
            SpringKind::Spring1 => "SPRING1",
            SpringKind::Spring2 => "SPRING2",
            SpringKind::SpringA => "SPRINGA",
        }
    }

    /// Number of nodes of the element.
    pub fn node_count(self) -> usize {
        match self {
            SpringKind::Spring1 => 1,
            SpringKind::Spring2 | SpringKind::SpringA => 2,
        }
    }
}

/// Number of dofs per node of the element's stiffness matrix.
///
/// `SPRING1` contributes a 3×3 matrix (one node, `nope = 1` in
/// `src/springstiff_n2f.f`); `SPRING2` and `SPRINGA` contribute 6×6.
pub fn spring_dofs_per_node(kind: SpringKind) -> usize {
    match kind {
        SpringKind::Spring1 => 3,
        SpringKind::Spring2 | SpringKind::SpringA => 6,
    }
}

/// Number of nodes of the element (`1` for `SPRING1`, `2` otherwise).
pub fn spring_node_count(kind: SpringKind) -> usize {
    kind.node_count()
}

/// Validate the node count, the coordinates and the spring constant.
fn validate(kind: SpringKind, coords: &[[f64; 3]], k: f64) -> Result<f64, Elem3Error> {
    if coords.len() != kind.node_count() {
        return Err(Elem3Error::NodeCount {
            kind: kind.name(),
            expected: kind.node_count(),
            got: coords.len(),
        });
    }
    check_finite(coords)?;
    positive(k, |stiffness| Elem3Error::InvalidStiffness { stiffness })
}

/// Linear spring stiffness matrix.
///
/// * `SPRING1`: 3×3, `k n n^T` with `n = e_dof`. `dof` is required (1..3).
/// * `SPRING2`: 6×6, see the module docs. `dof` is required (1..3).
/// * `SPRINGA`: 6×6, `dof` must be `None` (CalculiX has no dof line for
///   `SPRINGA`); a zero-length spring is rejected.
///
/// The returned matrix is the linearised tangent. Use
/// [`spring_stiffness_geometric`] for the `NLGEOM` tangent of `SPRINGA`.
pub fn spring_stiffness(
    kind: SpringKind,
    coords: &[[f64; 3]],
    k: f64,
    dof: Option<usize>,
) -> Result<Vec<f64>, Elem3Error> {
    let k = validate(kind, coords, k)?;
    match kind {
        SpringKind::Spring1 => {
            let dof = dof.ok_or(Elem3Error::MissingDof { kind: kind.name() })?;
            let n = dof_axis(dof)?;
            let mut s = vec![0.0; 9];
            for i in 0..3 {
                for j in 0..3 {
                    s[3 * i + j] = k * n[i] * n[j];
                }
            }
            Ok(s)
        }
        SpringKind::Spring2 => {
            let dof = dof.ok_or(Elem3Error::MissingDof { kind: kind.name() })?;
            let n = dof_axis(dof)?;
            let mut s = vec![0.0; 36];
            add_axis_blocks6(&mut s, k, n);
            Ok(s)
        }
        SpringKind::SpringA => {
            if dof.is_some() {
                return Err(Elem3Error::UnexpectedDof { kind: kind.name() });
            }
            let (n, _) = axis(coords)?;
            let mut s = vec![0.0; 36];
            add_axis_blocks6(&mut s, k, n);
            Ok(s)
        }
    }
}

/// Tangent stiffness at the deformed configuration `u` (node-major,
/// dof-minor, `3 * nodes` entries).
///
/// * `SPRING1`/`SPRING2` are geometry independent, so this is identical to
///   [`spring_stiffness`] (the Fortran returns the constant matrix for them).
/// * `SPRINGA` reproduces the `c1`/`c2` block of
///   `src/springstiff_n2f.f` (see the module docs). At `u = 0` it equals the
///   linear matrix; for a rigid-body translation it returns the same
///   (translation-invariant) tangent.
pub fn spring_stiffness_geometric(
    kind: SpringKind,
    coords: &[[f64; 3]],
    k: f64,
    dof: Option<usize>,
    u: &[f64],
) -> Result<Vec<f64>, Elem3Error> {
    let k = validate(kind, coords, k)?;
    let expected = 3 * kind.node_count();
    if u.len() != expected {
        return Err(Elem3Error::VectorLength {
            expected,
            got: u.len(),
        });
    }
    if kind != SpringKind::SpringA {
        return spring_stiffness(kind, coords, k, dof);
    }
    if dof.is_some() {
        return Err(Elem3Error::UnexpectedDof { kind: kind.name() });
    }
    let (_, l0) = axis(coords)?;
    let deformed = [
        [
            coords[0][0] + u[0],
            coords[0][1] + u[1],
            coords[0][2] + u[2],
        ],
        [
            coords[1][0] + u[3],
            coords[1][1] + u[4],
            coords[1][2] + u[5],
        ],
    ];
    let (n, l) = axis(&deformed)?;
    let f = k * (l - l0);
    let c1 = f / l;
    let c2 = k - c1;
    let mut s3 = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            s3[i][j] = c2 * n[i] * n[j] + if i == j { c1 } else { 0.0 };
        }
    }
    // Same block assembly as lines 151-157 of src/springstiff_n2f.f.
    let mut s = vec![0.0; 36];
    for a in 0..2 {
        for b in 0..2 {
            let sign = if a == b { 1.0 } else { -1.0 };
            for i in 0..3 {
                for j in 0..3 {
                    s[(3 * a + i) * 6 + (3 * b + j)] += sign * s3[i][j];
                }
            }
        }
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spring1_single_dof() {
        let coords = [[1.0, 2.0, 3.0]];
        let s = spring_stiffness(SpringKind::Spring1, &coords, 10.0, Some(1)).unwrap();
        assert_eq!(s.len(), 9);
        assert_eq!(s[0], 10.0);
        assert!(s[1..].iter().all(|v| *v == 0.0));

        let s = spring_stiffness(SpringKind::Spring1, &coords, 10.0, Some(2)).unwrap();
        assert_eq!(s[4], 10.0);
        assert_eq!(s[0], 0.0);
    }

    #[test]
    fn springa_direction_and_rigid_body() {
        let coords = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let s = spring_stiffness(SpringKind::SpringA, &coords, 10.0, None).unwrap();
        assert_eq!(s.len(), 36);
        assert!((s[0] - 10.0).abs() < 1e-12);
        assert!((s[3] + 10.0).abs() < 1e-12);
        assert!((s[21] - 10.0).abs() < 1e-12);
        assert!((s[18] + 10.0).abs() < 1e-12);
        // Rigid-body translations are in the null space.
        for d in 0..3 {
            let mut v = [0.0; 6];
            v[d] = 1.0;
            v[3 + d] = 1.0;
            let mut w = [0.0; 6];
            for i in 0..6 {
                for j in 0..6 {
                    w[i] += s[6 * i + j] * v[j];
                }
            }
            assert!(w.iter().all(|x| x.abs() < 1e-12));
        }
    }

    #[test]
    fn spring1_requires_dof() {
        let coords = [[0.0, 0.0, 0.0]];
        assert!(matches!(
            spring_stiffness(SpringKind::Spring1, &coords, 1.0, None),
            Err(Elem3Error::MissingDof { .. })
        ));
        assert!(matches!(
            spring_stiffness(SpringKind::Spring1, &coords, 1.0, Some(4)),
            Err(Elem3Error::InvalidDof { dof: 4 })
        ));
    }

    #[test]
    fn springa_rejects_dof() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        assert!(matches!(
            spring_stiffness(SpringKind::SpringA, &coords, 1.0, Some(1)),
            Err(Elem3Error::UnexpectedDof { .. })
        ));
    }

    #[test]
    fn geometric_matches_linear_at_zero() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 2.0, 2.0]];
        let lin = spring_stiffness(SpringKind::SpringA, &coords, 7.0, None).unwrap();
        let geo =
            spring_stiffness_geometric(SpringKind::SpringA, &coords, 7.0, None, &[0.0; 6]).unwrap();
        for (a, b) in lin.iter().zip(geo.iter()) {
            assert!((a - b).abs() < 1e-12);
        }
    }
}
