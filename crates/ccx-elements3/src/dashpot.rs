//! Dashpot element `DASHPOTA`.
//!
//! Sources
//! -------
//!
//! * `src/dashpots.f` — input reading (`*DASHPOT`).
//! * `src/e_damp.f` / `src/dashdamp.f` — damping matrix.
//! * `src/mafilldmss.f` — the matrix is scaled by the frequency for
//!   `*STEADY STATE DYNAMICS` and assembled like a stiffness matrix.
//! * `doc/CalculiX.tex`, section `dashpota`.
//!
//! Convention
//! ----------
//!
//! CalculiX's only dashpot element is the two-node `DASHPOTA`
//! (`src/elements.f` maps it to the internal label `EDSHPTA1`). With
//!
//! ```text
//! n = (x2 - x1)/L,   L = |x2 - x1|
//! ```
//!
//! `src/dashdamp.f` assembles
//!
//! ```text
//! C = c [[ n n^T, -n n^T ],
//!        [ -n n^T, n n^T ]]                       (6 x 6)
//! ```
//!
//! so the internal nodal forces are `f = C v`, i.e.
//!
//! ```text
//! f1 = -c [(v2 - v1) . n] n
//! f2 = +c [(v2 - v1) . n] n = -f1
//! ```
//!
//! This is the sign of the Fortran. The manual writes the force on node 2 as
//! `-c [(v2-v1).n] n`; the manual's expression is the *external* force
//! (opposite to the internal resisting force returned here and assembled by
//! `src/mafilldmss.f`).
//!
//! The element uses the original geometry unless `iperturb(1) <> 0`, in
//! which case `src/dashdamp.f` evaluates `n` at `x + u`. That branch is
//! [`dashpot_matrix_deformed`].

use crate::{Elem3Error, add_axis_blocks6, axis, check_finite, positive};

/// Dashpot element types.
///
/// CalculiX implements a single type, `DASHPOTA` (`src/elements.f`,
/// `src/dashdamp.f`); the enum exists so that future types remain additive.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DashpotKind {
    /// `DASHPOTA`: two nodes, axial damping.
    DashpotA,
}

impl DashpotKind {
    /// Name used in error messages.
    pub fn name(self) -> &'static str {
        match self {
            DashpotKind::DashpotA => "DASHPOTA",
        }
    }

    /// Number of nodes (always 2).
    pub fn node_count(self) -> usize {
        match self {
            DashpotKind::DashpotA => 2,
        }
    }
}

/// Dofs per node of the damping matrix (always 3).
pub fn dashpot_dofs_per_node(_kind: DashpotKind) -> usize {
    3
}

fn validate(kind: DashpotKind, coords: &[[f64; 3]], c: f64) -> Result<([f64; 3], f64), Elem3Error> {
    if coords.len() != kind.node_count() {
        return Err(Elem3Error::NodeCount {
            kind: kind.name(),
            expected: kind.node_count(),
            got: coords.len(),
        });
    }
    check_finite(coords)?;
    positive(c, |damping| Elem3Error::InvalidDamping { damping })?;
    axis(coords)
}

/// Damping matrix `C` of a `DASHPOTA` element, 6×6 row-major, at the
/// original (undeformed) geometry.
///
/// `c` must be finite and strictly positive.
pub fn dashpot_matrix(
    kind: DashpotKind,
    coords: &[[f64; 3]],
    c: f64,
) -> Result<Vec<f64>, Elem3Error> {
    let (n, _) = validate(kind, coords, c)?;
    let mut m = vec![0.0; 36];
    add_axis_blocks6(&mut m, c, n);
    Ok(m)
}

/// Damping matrix at the deformed geometry `x + u` (`u` node-major,
/// dof-minor, 6 entries). This is the `iperturb(1) <> 0` branch of
/// `src/dashdamp.f`. At `u = 0` it equals [`dashpot_matrix`].
pub fn dashpot_matrix_deformed(
    kind: DashpotKind,
    coords: &[[f64; 3]],
    c: f64,
    u: &[f64],
) -> Result<Vec<f64>, Elem3Error> {
    validate(kind, coords, c)?;
    if u.len() != 6 {
        return Err(Elem3Error::VectorLength {
            expected: 6,
            got: u.len(),
        });
    }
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
    let (n, _) = axis(&deformed)?;
    let mut m = vec![0.0; 36];
    add_axis_blocks6(&mut m, c, n);
    Ok(m)
}

/// Internal damping force `f = C v` of a `DASHPOTA` element.
///
/// `v` is the nodal velocity vector (`6` entries, node-major / dof-minor).
/// The result obeys `f1 = -f2`, i.e. the element transmits no net force.
pub fn dashpot_damping_force(
    kind: DashpotKind,
    coords: &[[f64; 3]],
    c: f64,
    v: &[f64],
) -> Result<[f64; 6], Elem3Error> {
    let (n, _) = validate(kind, coords, c)?;
    if v.len() != 6 {
        return Err(Elem3Error::VectorLength {
            expected: 6,
            got: v.len(),
        });
    }
    let dv = [v[3] - v[0], v[4] - v[1], v[5] - v[2]];
    let axial = c * (dv[0] * n[0] + dv[1] * n[1] + dv[2] * n[2]);
    let mut f = [0.0; 6];
    for i in 0..3 {
        f[i] = -axial * n[i];
        f[3 + i] = axial * n[i];
    }
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_blocks_along_y() {
        let coords = [[0.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let c = dashpot_matrix(DashpotKind::DashpotA, &coords, 5.0).unwrap();
        assert_eq!(c[7], 5.0);
        assert_eq!(c[10], -5.0);
        assert_eq!(c[25], -5.0);
        assert_eq!(c[28], 5.0);
        // x and z directions are free.
        for idx in [0usize, 2, 3, 5, 30, 32, 33, 35] {
            assert_eq!(c[idx], 0.0);
        }
    }

    #[test]
    fn force_convention() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let v = [0.0, 0.0, 0.0, 3.0, 0.0, 0.0];
        let f = dashpot_damping_force(DashpotKind::DashpotA, &coords, 5.0, &v).unwrap();
        assert_eq!(f, [-15.0, 0.0, 0.0, 15.0, 0.0, 0.0]);
        // f = C v.
        let c = dashpot_matrix(DashpotKind::DashpotA, &coords, 5.0).unwrap();
        for i in 0..6 {
            let mut sum = 0.0;
            for j in 0..6 {
                sum += c[6 * i + j] * v[j];
            }
            assert!((sum - f[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn rigid_translation_has_no_force() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
        let v = [2.0, -1.0, 0.5, 2.0, -1.0, 0.5];
        let f = dashpot_damping_force(DashpotKind::DashpotA, &coords, 8.0, &v).unwrap();
        assert!(f.iter().all(|x| x.abs() < 1e-12));
    }

    #[test]
    fn deformed_direction() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        // Rotate the element towards +y by displacing node 2.
        let u = [0.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let c = dashpot_matrix_deformed(DashpotKind::DashpotA, &coords, 2.0, &u).unwrap();
        let n = 1.0 / 2.0_f64.sqrt();
        assert!((c[0] - 2.0 * n * n).abs() < 1e-12);
        assert!((c[1] - 2.0 * n * n).abs() < 1e-12);
    }

    #[test]
    fn rejects_bad_data() {
        let one = [[0.0; 3]];
        assert!(matches!(
            dashpot_matrix(DashpotKind::DashpotA, &one, 1.0),
            Err(Elem3Error::NodeCount { .. })
        ));
        let coords = [[0.0; 3], [0.0, 0.0, 0.0]];
        assert!(matches!(
            dashpot_matrix(DashpotKind::DashpotA, &coords, 1.0),
            Err(Elem3Error::Degenerate { .. })
        ));
        let coords = [[0.0; 3], [1.0, 0.0, 0.0]];
        assert!(matches!(
            dashpot_matrix(DashpotKind::DashpotA, &coords, 0.0),
            Err(Elem3Error::InvalidDamping { .. })
        ));
    }
}
