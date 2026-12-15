//! User elements (`*USER ELEMENT`) and substructures (`*MATRIX ASSEMBLE`).
//!
//! Sources
//! -------
//!
//! * `src/userelements.f` — reads `TYPE=Uxxxx`, `NODES=`, `MAXDOF=` and
//!   `INTEGRATION POINTS=` and stores
//!   `iuel(1..4) = {type, integration points, maxdof, nodes}`. The code
//!   rejects more than 255 integration points, dofs or nodes.
//! * `src/matrix2userelem.f` — reads a stiffness file with one entry
//!   `row node, row dof, column node, column dof, value` per line
//!   (upper or lower triangle, including the diagonal) and turns it into a
//!   user element with `dofs` equal to 3 or 6.
//! * `doc/CalculiX.tex`, sections `userelement` and `matrixassemble`.
//!
//! A general user element gets its stiffness from a Fortran routine
//! `e_c3d_uxxxx.f` supplied by the user, which cannot exist in this port.
//! [`user_element_stiffness`] therefore supports the two shapes that are
//! completely described by element data:
//!
//! * [`UserKind::Spring`] — a two-node axial spring with
//!   `constants[0] = k`, evaluated at the deformed configuration with the
//!   `SPRINGA` tangent of `src/springstiff_n2f.f` (the natural "known
//!   stiffness" user element);
//! * [`UserKind::Matrix`] — a fully user-supplied symmetric matrix in the
//!   `*MATRIX ASSEMBLE` layout (upper triangle, row-major).
//!
//! The built-in CalculiX user elements [`UserKind::Us3`] (3-node shell,
//! `src/e_c3d_us3.f` + `src/us3_sub.f`) and [`UserKind::U1`] (2-node
//! Timoshenko beam, `src/e_c3d_u1.f`) need `*USER SECTION` / `*BEAM SECTION`
//! properties (area, moments of inertia, shear factor, offset, thickness)
//! and a material, none of which is representable in [`UserElementSpec`].
//! They are reported as [`Elem3Error::UnsupportedUserElement`] rather than
//! silently approximated.
//!
//! Ordering
//! --------
//!
//! Both kinds use CalculiX's node-major / dof-minor local order: the local
//! index of dof `d` (1-based, 1..dofs) of node `a` (1-based) is
//! `(a-1)*dofs + (d-1)`. Translational dofs are 1..3, rotational dofs 4..6.

use crate::spring::{SpringKind, spring_stiffness_geometric};
use crate::{Elem3Error, check_finite};

/// Description of a user element, mirroring the `*USER ELEMENT` card.
#[derive(Debug, Clone, PartialEq)]
pub struct UserElementSpec {
    /// Number of nodes (`NODES=`).
    pub nodes: usize,
    /// Dofs per node (`MAXDOF=`); 1..6 in this port.
    pub dofs: usize,
    /// Number of integration points (`INTEGRATION POINTS=`); informational
    /// for the implemented kinds, validated against CalculiX's limit.
    pub integration_points: usize,
    /// Element constants (`*USER SECTION`, `CONSTANTS=`); meaning depends on
    /// [`UserElementSpec::kind`].
    pub constants: Vec<f64>,
    /// Kind of element.
    pub kind: UserKind,
}

/// Kinds of user element understood by this crate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UserKind {
    /// Two-node axial spring: `constants[0] = k`, direction from node 1 to
    /// node 2 at the deformed configuration. Requires `nodes = 2` and
    /// `dofs >= 3`; the remaining (rotational) dofs are unstressed.
    Spring,
    /// Symmetric stiffness matrix supplied through `constants` as the upper
    /// triangle (diagonal included) in row-major order, exactly the
    /// `*MATRIX ASSEMBLE` entry order after sorting into the element's node
    /// order. Needs `nodes * dofs * (nodes * dofs + 1) / 2` constants.
    Matrix,
    /// CalculiX built-in `US3` shell: recognised, not implemented.
    Us3,
    /// CalculiX built-in `U1` Timoshenko beam: recognised, not implemented.
    U1,
}

impl UserKind {
    /// Name used in error messages.
    pub fn name(self) -> &'static str {
        match self {
            UserKind::Spring => "user spring",
            UserKind::Matrix => "user matrix",
            UserKind::Us3 => "US3",
            UserKind::U1 => "U1",
        }
    }
}

/// Number of dofs per node of a user element.
///
/// This is `MAXDOF`, i.e. the highest dof number used by the element; the
/// matrix therefore has `spec.nodes * spec.dofs` rows and columns.
pub fn user_element_dofs_per_node(spec: &UserElementSpec) -> usize {
    spec.dofs
}

/// Validate the element description and the local vectors.
fn validate(spec: &UserElementSpec, coords: &[[f64; 3]], u: &[f64]) -> Result<usize, Elem3Error> {
    if spec.nodes == 0 {
        return Err(Elem3Error::NodeCount {
            kind: spec.kind.name(),
            expected: 1,
            got: 0,
        });
    }
    if spec.nodes > 255 {
        return Err(Elem3Error::NodeCount {
            kind: spec.kind.name(),
            expected: 255,
            got: spec.nodes,
        });
    }
    if spec.dofs == 0 || spec.dofs > 6 {
        return Err(Elem3Error::UnsupportedDofs { dofs: spec.dofs });
    }
    if spec.integration_points > 255 {
        return Err(Elem3Error::InvalidIntegrationPoints {
            points: spec.integration_points,
        });
    }
    if coords.len() != spec.nodes {
        return Err(Elem3Error::NodeCount {
            kind: spec.kind.name(),
            expected: spec.nodes,
            got: coords.len(),
        });
    }
    check_finite(coords)?;
    let n = spec.nodes * spec.dofs;
    if u.len() != n {
        return Err(Elem3Error::VectorLength {
            expected: n,
            got: u.len(),
        });
    }
    Ok(n)
}

/// Stiffness matrix of a user element, `n × n` row-major with
/// `n = spec.nodes * spec.dofs`.
///
/// * [`UserKind::Spring`]: `coords` are the initial nodal coordinates and
///   `u` the current displacements; the matrix is the `SPRINGA` tangent at
///   `coords + u`.
/// * [`UserKind::Matrix`]: `u` is ignored (linear element); `constants`
///   holds the upper triangle of the symmetric matrix.
/// * [`UserKind::Us3`] / [`UserKind::U1`]: unsupported.
pub fn user_element_stiffness(
    spec: &UserElementSpec,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<Vec<f64>, Elem3Error> {
    let n = validate(spec, coords, u)?;
    let mut s = vec![0.0; n * n];

    match spec.kind {
        UserKind::Us3 | UserKind::U1 => {
            return Err(Elem3Error::UnsupportedUserElement {
                kind: spec.kind.name(),
            });
        }
        UserKind::Spring => {
            if spec.nodes != 2 {
                return Err(Elem3Error::NodeCount {
                    kind: spec.kind.name(),
                    expected: 2,
                    got: spec.nodes,
                });
            }
            if spec.dofs < 3 {
                return Err(Elem3Error::UnsupportedDofs { dofs: spec.dofs });
            }
            if spec.constants.is_empty() {
                return Err(Elem3Error::MissingConstants {
                    kind: spec.kind.name(),
                    needed: 1,
                    got: 0,
                });
            }
            let k = spec.constants[0];
            let base = spring_stiffness_geometric(SpringKind::SpringA, coords, k, None, u)?;
            for a in 0..2 {
                for i in 0..3 {
                    for b in 0..2 {
                        for j in 0..3 {
                            s[(a * spec.dofs + i) * n + (b * spec.dofs + j)] =
                                base[(3 * a + i) * 6 + (3 * b + j)];
                        }
                    }
                }
            }
        }
        UserKind::Matrix => {
            let entries = n * (n + 1) / 2;
            if spec.constants.len() != entries {
                return Err(Elem3Error::ConstantsLength {
                    kind: spec.kind.name(),
                    expected: entries,
                    got: spec.constants.len(),
                });
            }
            let mut c = 0;
            for row in 0..n {
                for col in row..n {
                    let value = spec.constants[c];
                    c += 1;
                    s[row * n + col] = value;
                    s[col * n + row] = value;
                }
            }
        }
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spring_spec(k: f64) -> UserElementSpec {
        UserElementSpec {
            nodes: 2,
            dofs: 3,
            integration_points: 0,
            constants: vec![k],
            kind: UserKind::Spring,
        }
    }

    #[test]
    fn user_spring_matches_springa() {
        let coords = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let s = user_element_stiffness(&spring_spec(4.0), &coords, &[0.0; 6]).unwrap();
        assert_eq!(s.len(), 36);
        assert_eq!(s[7], 4.0);
        assert_eq!(s[10], -4.0);
        assert_eq!(s[25], -4.0);
        assert_eq!(s[28], 4.0);
    }

    #[test]
    fn user_matrix_round_trip() {
        // A 2-node, 3-dof spring matrix fed back through the upper triangle.
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let reference =
            crate::spring::spring_stiffness(SpringKind::SpringA, &coords, 3.0, None).unwrap();
        let mut constants = Vec::new();
        for row in 0..6 {
            for col in row..6 {
                constants.push(reference[row * 6 + col]);
            }
        }
        let spec = UserElementSpec {
            nodes: 2,
            dofs: 3,
            integration_points: 2,
            constants,
            kind: UserKind::Matrix,
        };
        let s = user_element_stiffness(&spec, &coords, &[0.0; 6]).unwrap();
        assert_eq!(s, reference);
    }

    #[test]
    fn errors() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let mut spec = spring_spec(1.0);
        spec.kind = UserKind::Us3;
        assert!(matches!(
            user_element_stiffness(&spec, &coords, &[0.0; 6]),
            Err(Elem3Error::UnsupportedUserElement { kind: "US3" })
        ));

        let spec = spring_spec(1.0);
        assert!(matches!(
            user_element_stiffness(&spec, &coords, &[0.0; 3]),
            Err(Elem3Error::VectorLength { .. })
        ));

        let spec = UserElementSpec {
            nodes: 2,
            dofs: 3,
            integration_points: 0,
            constants: vec![1.0, 2.0],
            kind: UserKind::Matrix,
        };
        assert!(matches!(
            user_element_stiffness(&spec, &coords, &[0.0; 6]),
            Err(Elem3Error::ConstantsLength { .. })
        ));

        let spec = UserElementSpec {
            nodes: 2,
            dofs: 3,
            integration_points: 0,
            constants: vec![],
            kind: UserKind::Spring,
        };
        assert!(matches!(
            user_element_stiffness(&spec, &coords, &[0.0; 6]),
            Err(Elem3Error::MissingConstants { .. })
        ));
    }
}
