//! `ccx-elements3` — special and user elements of the CalculiX port.
//!
//! This crate implements the element families that are neither continuum
//! elements nor beams/shells:
//!
//! * [`spring`] — `SPRING1`, `SPRING2` and `SPRINGA`
//!   (`src/springstiff_n2f.f`, `src/springforc_n2f.f`, `src/springs.f`);
//! * [`mass`] — the one-node `MASS` element (`src/masss.f`, `src/e_c3d.f`);
//! * [`dashpot`] — `DASHPOTA` (`src/dashdamp.f`, `src/e_damp.f`,
//!   `src/dashpots.f`);
//! * [`user`] — the user-element interface `*USER ELEMENT` /
//!   `*MATRIX ASSEMBLE` (`src/userelements.f`, `src/matrix2userelem.f`),
//!   plus the two built-in simple cases that can be expressed through
//!   element data;
//! * [`gasket`] — a bilinear gasket element (documented extension, see
//!   below).
//!
//! Conventions
//! ===========
//!
//! * Every matrix is **row-major** and uses CalculiX's node-major /
//!   dof-minor ordering: for a two-node element with three dofs per node the
//!   index of dof `d` (0-based) of node `a` (0-based) is `3*a + d`. This is
//!   the ordering of `s(i1, j+(l-1)*3)` in the Fortran routines.
//! * Translational dofs are 1..3 (0..2 in this crate), rotational dofs are
//!   4..6 (3..5 in this crate). See `*USER ELEMENT` in `doc/CalculiX.tex`.
//! * All element routines work in three dimensions. A "2-D" spring is simply
//!   a spring whose nodes have `z = 0` and whose direction has no `z`
//!   component (`SPRINGA`), or whose dof is 1 or 2 (`SPRING1`/`SPRING2`);
//!   the third dof stays in the matrix and is restrained by the model, as in
//!   CalculiX (`doc/CalculiX.tex`, SPRINGA: "the two-node three-dimensional
//!   spring element is considered as a genuine three-dimensional element").
//! * Stiffness/damping matrices are the **internal** force matrices:
//!   `f_int = K u` (resp. `f_int = C v`). They are symmetric.
//! * No `unsafe` code. Invalid user data never panics: it is reported
//!   through [`Elem3Error`].
//!
//! Fidelity notes
//! ==============
//!
//! * The `SPRINGA` stiffness returned by [`spring::spring_stiffness`] is the
//!   **linearised** one of `src/springstiff_n2f.f` (`val = L - L0 = 0`, so
//!   `c1 = 0`, `c2 = k`). The geometrically nonlinear tangent — the one used
//!   by `NLGEOM` decks such as `test/spring1.inp` — is available through
//!   [`spring::spring_stiffness_geometric`], which reproduces the
//!   `c1 = f_k/L`, `c2 = k - c1` terms of the Fortran verbatim.
//! * `SPRING1` and `SPRING2` return 3×3 and 6×6 matrices respectively, i.e.
//!   the size CalculiX allocates from `nope = 1` / `nope = 2`
//!   (`src/springstiff_n2f.f`), while `SPRINGA` returns 6×6.
//! * `DASHPOTA` uses the initial geometry in
//!   [`dashpot::dashpot_matrix`] and the deformed geometry in
//!   [`dashpot::dashpot_matrix_deformed`], mirroring the
//!   `iperturb(1)` branch of `src/dashdamp.f`.
//! * CalculiX has **no gasket element** (`grep -ri gasket src doc` is
//!   empty). [`gasket`] implements the contract's bilinear gasket as a
//!   documented extension; the equations are stated in the module docs.
//! * The built-in "user elements" `US3` (3-node shell, `src/e_c3d_us3.f`)
//!   and `U1` (2-node Timoshenko beam, `src/e_c3d_u1.f`) are recognised but
//!   **not** reproduced: they need `*BEAM SECTION` / `*USER SECTION`
//!   properties and the full CS-DSG/ANDES formulation, neither of which is
//!   part of [`user::UserElementSpec`]. [`user::user_element_stiffness`]
//!   returns [`Elem3Error::UnsupportedUserElement`] for them. The two
//!   built-in shapes that *can* be driven purely by element constants are
//!   implemented: an axial two-node spring and a fully user-supplied
//!   symmetric matrix (the `*MATRIX ASSEMBLE` layout).

#![forbid(unsafe_code)]

pub mod dashpot;
pub mod gasket;
pub mod mass;
pub mod spring;
pub mod user;

pub use dashpot::{
    DashpotKind, dashpot_damping_force, dashpot_dofs_per_node, dashpot_matrix,
    dashpot_matrix_deformed,
};
pub use gasket::{
    GasketProperties, GasketResponse, gasket_closure, gasket_dofs_per_node, gasket_response,
    gasket_stiffness,
};
pub use mass::{mass_dofs, mass_matrix};
pub use spring::{
    SpringKind, spring_dofs_per_node, spring_node_count, spring_stiffness,
    spring_stiffness_geometric,
};
pub use user::{UserElementSpec, UserKind, user_element_dofs_per_node, user_element_stiffness};

/// Errors produced by the element routines of this crate.
#[derive(Debug, thiserror::Error)]
pub enum Elem3Error {
    #[error("element '{kind}' expects {expected} node(s), got {got}")]
    NodeCount {
        kind: &'static str,
        expected: usize,
        got: usize,
    },

    #[error("spring stiffness must be finite and > 0, got {stiffness}")]
    InvalidStiffness { stiffness: f64 },

    #[error("dashpot coefficient must be finite and > 0, got {damping}")]
    InvalidDamping { damping: f64 },

    #[error("mass must be finite and > 0, got {mass}")]
    InvalidMass { mass: f64 },

    #[error("rotary inertia component {component} must be finite and >= 0, got {value}")]
    InvalidInertia { component: usize, value: f64 },

    #[error("gasket property '{field}' is invalid: {value}")]
    InvalidGasket { field: &'static str, value: f64 },

    #[error("element '{kind}' requires a degree of freedom (1..3)")]
    MissingDof { kind: &'static str },

    #[error("element '{kind}' does not take a degree of freedom")]
    UnexpectedDof { kind: &'static str },

    #[error("degree of freedom {dof} is invalid; translational dofs are 1..3")]
    InvalidDof { dof: usize },

    #[error("local vector has {got} entries, expected {expected}")]
    VectorLength { expected: usize, got: usize },

    #[error("degenerate element geometry: {detail}")]
    Degenerate { detail: String },

    #[error("user element with {dofs} dofs per node is not supported (1..6 only)")]
    UnsupportedDofs { dofs: usize },

    #[error("node coordinate is not finite: ({x}, {y}, {z})")]
    NonFiniteCoordinate { x: f64, y: f64, z: f64 },

    #[error("user element kind '{kind}' is not implemented in this port")]
    UnsupportedUserElement { kind: &'static str },

    #[error("user element kind '{kind}' constant list has {got} entries, expected {expected}")]
    ConstantsLength {
        kind: &'static str,
        expected: usize,
        got: usize,
    },

    #[error("user element kind '{kind}' needs at least {needed} constant(s), got {got}")]
    MissingConstants {
        kind: &'static str,
        needed: usize,
        got: usize,
    },

    #[error("*USER ELEMENT allows at most 255 integration points, got {points}")]
    InvalidIntegrationPoints { points: usize },
}

/// Reject `NaN`/infinite node coordinates.
pub(crate) fn check_finite(coords: &[[f64; 3]]) -> Result<(), Elem3Error> {
    for c in coords {
        if !c.iter().all(|v| v.is_finite()) {
            return Err(Elem3Error::NonFiniteCoordinate {
                x: c[0],
                y: c[1],
                z: c[2],
            });
        }
    }
    Ok(())
}

/// Unit vector `n = (x2 - x1) / |x2 - x1|` and the length `|x2 - x1|`.
///
/// This is the direction convention of `SPRINGA` and `DASHPOTA`
/// (`src/springstiff_n2f.f`, `src/dashdamp.f`): `n` points from node 1 to
/// node 2. A zero length is rejected because CalculiX aborts in that case
/// (`"spring connects two nodes at the same location"`).
pub(crate) fn axis(coords: &[[f64; 3]]) -> Result<([f64; 3], f64), Elem3Error> {
    let d = [
        coords[1][0] - coords[0][0],
        coords[1][1] - coords[0][1],
        coords[1][2] - coords[0][2],
    ];
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if !len.is_finite() || len <= 0.0 {
        return Err(Elem3Error::Degenerate {
            detail: format!("element connects two nodes at the same location (length {len})"),
        });
    }
    Ok(([d[0] / len, d[1] / len, d[2] / len], len))
}

/// Unit basis vector `e_dof` for a 1-based translational dof, as used by the
/// `iorien = 0` branch of `SPRING1`/`SPRING2` in `src/springstiff_n2f.f`.
pub(crate) fn dof_axis(dof: usize) -> Result<[f64; 3], Elem3Error> {
    match dof {
        1 => Ok([1.0, 0.0, 0.0]),
        2 => Ok([0.0, 1.0, 0.0]),
        3 => Ok([0.0, 0.0, 1.0]),
        _ => Err(Elem3Error::InvalidDof { dof }),
    }
}

/// Validate a strictly positive, finite stiffness-like constant.
pub(crate) fn positive(value: f64, make: impl Fn(f64) -> Elem3Error) -> Result<f64, Elem3Error> {
    if !value.is_finite() || value <= 0.0 {
        return Err(make(value));
    }
    Ok(value)
}

/// Add the `[[n n^T, -n n^T], [-n n^T, n n^T]]` pattern of
/// `src/springstiff_n2f.f` / `src/dashdamp.f` to a 6×6 matrix.
pub(crate) fn add_axis_blocks6(s: &mut [f64], scale: f64, n: [f64; 3]) {
    debug_assert_eq!(s.len(), 36);
    for a in 0..2 {
        for b in 0..2 {
            let sign = if a == b { 1.0 } else { -1.0 };
            for i in 0..3 {
                for j in 0..3 {
                    s[(3 * a + i) * 6 + (3 * b + j)] += sign * scale * n[i] * n[j];
                }
            }
        }
    }
}
