//! Rotating-frame reduction: Coriolis and centrifugal terms.
//!
//! In a frame rotating with constant angular velocity `Ω` about an axis
//! through the origin, the equation of motion of a small displacement `u`
//! about the rotating equilibrium reads (`doc/CalculiX.tex`, "Complex
//! frequency analysis"; `src/complexfreq.c`, `src/add_sm_st_corio.f`)
//!
//! ```text
//! M ü + 2 M (Ω × u̇) + (K − Ω² M P) u = Ω² M P r₀,
//! ```
//!
//! where `r₀` is the position vector of the undeformed nodes, `P = I − a aᵀ`
//! projects onto the plane perpendicular to the unit spin axis `a`, and the
//! term `−Ω² M P` is the **spin softening (centrifugal stiffness)**.  The
//! Coriolis matrix is
//!
//! ```text
//! G = 2 Ω S M,      S = blockdiag([a]×),      [a]× u = a × u,
//! ```
//!
//! so that `G u̇ = 2 Ω × (M u̇)`.  `S` is antisymmetric, hence `G` is
//! antisymmetric for a symmetric mass matrix that commutes with `S` (lumped
//! translational mass).  The right-hand side is the centrifugal load
//! `f_c = Ω² M P r₀`.
//!
//! The returned `stiffness`/`gyroscopic` matrices are ready for
//! [`crate::complex_eigen`]:
//!
//! ```text
//! complex_eigen(&frame.stiffness, m, &[], Some(&frame.gyroscopic), n, nev, &opts)
//! ```
//!
//! # Documented assumptions
//!
//! * a single constant spin rate about a fixed axis through the origin;
//! * small displacements, linearised about the rotating equilibrium
//!   (`Ω² M P` and `Ω² M P r₀` are the linearised centrifugal terms);
//! * `n = 3 · nodes` with DOF order `[x, y, z]` per node and only
//!   translational DOFs;
//! * the mass matrix is symmetric; for an antisymmetric `G` (and therefore
//!   the standard gyroscopic eigenvalue problem) it must be lumped, i.e. a
//!   `3 x 3` block-diagonal matrix with scalar-diagonal blocks.
//!
//! Rotor decks `rotor*.inp` exercise this path through `*DLOAD,CENTRIF`
//! followed by `*COMPLEX FREQUENCY,CORIOLIS`.

use crate::DynError;
use crate::dense::validate_square;

/// Parameters of the rotating-frame reduction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotatingFrameOptions {
    /// Angular velocity `Ω` about `axis` (radians per unit time).  Its sign
    /// selects the direction of rotation.
    pub omega: f64,
    /// Rotation axis (need not be normalised).
    pub axis: [f64; 3],
}

impl Default for RotatingFrameOptions {
    fn default() -> Self {
        Self {
            omega: 0.0,
            axis: [0.0, 0.0, 1.0],
        }
    }
}

/// Rotating-frame matrices and load derived from `K`, `M` and the geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct RotatingFrame {
    /// Effective stiffness `K − Ω² M P` (spin softening included).
    pub stiffness: Vec<f64>,
    /// Gyroscopic/Coriolis matrix `G = 2 S M` (antisymmetric for lumped `M`).
    pub gyroscopic: Vec<f64>,
    /// Centrifugal load `Ω² M P r₀` (length `n`).
    pub centrifugal_force: Vec<f64>,
}

/// Build the rotating-frame stiffness, gyroscopic matrix and centrifugal load.
///
/// `k` and `m` are `n x n` row-major matrices with `n = 3 · coords.len()`;
/// `coords[i]` is the undeformed position of node `i`.  See the module
/// documentation for the equations and assumptions.
///
/// # Errors
///
/// * `n == 0` or `n` not a multiple of three
///   ([`DynError::EmptySystem`], [`DynError::Dimension`]);
/// * a coordinate count inconsistent with `n` ([`DynError::Length`]);
/// * a non-finite `Ω` or a zero/non-finite axis
///   ([`DynError::InvalidRotation`]);
/// * mismatched/non-finite matrices ([`DynError::Dimension`],
///   [`DynError::NonFinite`]);
/// * asymmetric `K`/`M` ([`DynError::NotSymmetric`]).
pub fn rotating_frame(
    k: &[f64],
    m: &[f64],
    n: usize,
    coords: &[[f64; 3]],
    opts: &RotatingFrameOptions,
) -> Result<RotatingFrame, DynError> {
    if n == 0 {
        return Err(DynError::EmptySystem);
    }
    if !n.is_multiple_of(3) {
        return Err(DynError::Dimension {
            matrix: "K",
            n,
            expected: n.div_ceil(3) * 3,
            got: n,
        });
    }
    let nodes = n / 3;
    if coords.len() != nodes {
        return Err(DynError::Length {
            name: "coords",
            expected: nodes,
            got: coords.len(),
        });
    }
    if !opts.omega.is_finite() {
        return Err(DynError::InvalidRotation {
            name: "omega",
            value: opts.omega,
        });
    }
    let axis = opts.axis;
    if axis.iter().any(|value| !value.is_finite()) {
        return Err(DynError::InvalidRotation {
            name: "axis",
            value: f64::NAN,
        });
    }
    let length = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    if length == 0.0 || !length.is_finite() {
        return Err(DynError::InvalidRotation {
            name: "axis",
            value: length,
        });
    }
    validate_square("K", k, n)?;
    validate_square("M", m, n)?;

    let a = [axis[0] / length, axis[1] / length, axis[2] / length];
    // Skew matrix S = [a]×, such that S w = a × w.
    let s = [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]];
    // Projection P = I − a aᵀ.
    let mut p = [[0.0; 3]; 3];
    for (i, row) in p.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (if i == j { 1.0 } else { 0.0 }) - a[i] * a[j];
        }
    }

    let w2 = opts.omega * opts.omega;
    let mut stiffness = k.to_vec();
    let mut gyroscopic = vec![0.0; n * n];
    for bi in 0..nodes {
        for bj in 0..nodes {
            // K_eff = K − Ω² M P.
            let mut mp = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    for l in 0..3 {
                        mp[i][j] += m[(3 * bi + i) * n + 3 * bj + l] * p[l][j];
                    }
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    stiffness[(3 * bi + i) * n + 3 * bj + j] -= w2 * mp[i][j];
                }
            }
            // G = 2 Ω S M.
            for i in 0..3 {
                for j in 0..3 {
                    let mut value = 0.0;
                    for l in 0..3 {
                        value += s[i][l] * m[(3 * bi + l) * n + 3 * bj + j];
                    }
                    gyroscopic[(3 * bi + i) * n + 3 * bj + j] += 2.0 * opts.omega * value;
                }
            }
        }
    }

    // Centrifugal load Ω² M P r₀.
    let mut pr = vec![0.0; n];
    for (node, coord) in coords.iter().enumerate() {
        for i in 0..3 {
            for j in 0..3 {
                pr[3 * node + i] += p[i][j] * coord[j];
            }
        }
    }
    let mut centrifugal_force = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            centrifugal_force[i] += w2 * m[i * n + j] * pr[j];
        }
    }

    Ok(RotatingFrame {
        stiffness,
        gyroscopic,
        centrifugal_force,
    })
}
