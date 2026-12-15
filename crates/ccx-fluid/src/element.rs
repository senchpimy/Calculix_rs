//! `F3D8` / `F3D8R` incompressible brick element.
//!
//! The element is the velocity/pressure block of the CalculiX fluid brick
//! (`F3D8`, full `2x2x2` integration; `F3D8R`, one integration point).  The
//! weak form is the steady Stokes problem
//!
//! ```text
//!   mu * (grad u, grad v) - (p, div v) = (f, v)
//!   -(q, div u) = 0
//! ```
//!
//! with equal-order `Q1` velocity and pressure, matching the node-major
//! `[vx, vy, vz, p]` layout used by the CBS solver in
//! `src/compfluidfem.c`.  The pressure rows are written with the explicit
//! minus sign of the weak continuity equation, which makes the matrix
//! symmetric; it has the same kernel as the textbook `[B^T; B 0]` form.
//!
//! The Stokes matrix has the constant-pressure vector in its null space
//! (mass conservation): for constant `p`,
//! `sum_b dN_b/dx_i = 0` because the shape functions form a partition of
//! unity.  This is tested in `tests/element.rs`.
//!
//! The eight-node shape functions and the tensor-product Gauss rules are a
//! local copy of `src/shape8.f` / `src/gauss.f` equivalent to the ones in
//! `ccx-fem`; keeping them here makes the fluid crate independent of the
//! structural element crate (the public types are still `ccx-model`'s).

use ccx_model::{ElementType, det3, inv3};

use crate::FluidError;

/// Geometry of one fluid brick.
///
/// `etype` must be `F3D8` / `F3D8R` (accepted as
/// `ElementType::Unsupported("F3D8")` until the parser crate exposes the
/// variant) or the structurally identical `C3D8` / `C3D8R` aliases.
/// `coords` follows the CalculiX eight-node brick ordering
/// (`src/shape8.f`): corners at `(-1,-1,-1)`, `(1,-1,-1)`, ... .
#[derive(Debug, Clone)]
pub struct FluidContext<'a> {
    /// Element type.
    pub etype: ElementType,
    /// Global coordinates of the element nodes.
    pub coords: &'a [[f64; 3]],
}

/// Number of degrees of freedom per fluid node: `vx, vy, vz, p`.
///
/// This is the isothermal mechanical fluid layout of the `F3D8` brick.
/// Temperature (dof 11 in CalculiX) and turbulence variables are not part
/// of this local vector.
pub const fn fluid_dofs_per_node() -> usize {
    4
}

/// Value and natural derivatives of the eight linear brick shape functions.
///
/// Node order is the CalculiX `F3D8` / `C3D8` order: bottom face
/// `(-1,-1,-1), (1,-1,-1), (1,1,-1), (-1,1,-1)`, top face in the same
/// order.
fn hex8(xi: f64, eta: f64, zeta: f64) -> ([f64; 8], [[f64; 3]; 8]) {
    let (omg, opg) = (1.0 - xi, 1.0 + xi);
    let (omh, oph) = (1.0 - eta, 1.0 + eta);
    let (omr, opr) = (1.0 - zeta, 1.0 + zeta);
    let n = [
        omg * omh * omr,
        opg * omh * omr,
        opg * oph * omr,
        omg * oph * omr,
        omg * omh * opr,
        opg * omh * opr,
        opg * oph * opr,
        omg * oph * opr,
    ]
    .map(|v| v / 8.0);
    let d = [
        [-omh * omr, -omg * omr, -omg * omh],
        [omh * omr, -opg * omr, -opg * omh],
        [oph * omr, opg * omr, -opg * oph],
        [-oph * omr, omg * omr, -omg * oph],
        [-omh * opr, -omg * opr, omg * omh],
        [omh * opr, -opg * opr, opg * omh],
        [oph * opr, opg * opr, opg * oph],
        [-oph * opr, omg * opr, omg * oph],
    ]
    .map(|v| [v[0] / 8.0, v[1] / 8.0, v[2] / 8.0]);
    (n, d)
}

/// One-dimensional Gauss points/weights on `[-1,1]`.
fn gauss_1d(n: usize) -> Vec<(f64, f64)> {
    match n {
        1 => vec![(0.0, 2.0)],
        2 => {
            let a = 0.577_350_269_189_625_7;
            vec![(-a, 1.0), (a, 1.0)]
        }
        _ => {
            let a = 0.774_596_669_241_483_4;
            vec![(-a, 5.0 / 9.0), (0.0, 8.0 / 9.0), (a, 5.0 / 9.0)]
        }
    }
}

/// `n x n x n` Gauss rule on the reference brick.
fn hex_rule(n: usize) -> Vec<([f64; 3], f64)> {
    let g = gauss_1d(n);
    let mut out = Vec::with_capacity(g.len().pow(3));
    for &(z, wz) in &g {
        for &(y, wy) in &g {
            for &(x, wx) in &g {
                out.push(([x, y, z], wx * wy * wz));
            }
        }
    }
    out
}

/// Return the shape family and number of integration points of a fluid
/// brick.
///
/// `ccx-model` currently has no `F3D8` variant, so the CalculiX names are
/// also accepted through [`ElementType::Unsupported`].  The `C3D8` /
/// `C3D8R` aliases use the same geometry and shape functions and are
/// accepted for convenience when a deck is shared with the structural
/// solver.
fn fluid_brick(etype: &ElementType) -> Option<usize> {
    match etype {
        ElementType::C3D8 | ElementType::C3D8I => Some(2),
        ElementType::C3D8R => Some(1),
        ElementType::Unsupported(name) => {
            let name = name.trim().to_ascii_uppercase();
            match name.as_str() {
                "F3D8" => Some(2),
                "F3D8R" => Some(1),
                _ => None,
            }
        }
        _ => None,
    }
}

/// Check the coordinates and return the number of integration points.
fn brick_geometry(ctx: &FluidContext<'_>) -> Result<usize, FluidError> {
    let npoints =
        fluid_brick(&ctx.etype).ok_or_else(|| FluidError::Unsupported(ctx.etype.clone()))?;
    if ctx.coords.len() != 8 {
        return Err(FluidError::NodeCount {
            etype: ctx.etype.clone(),
            expected: 8,
            got: ctx.coords.len(),
        });
    }
    Ok(npoints)
}

/// Shape values and global derivatives at one integration point.
struct HexGrad {
    n: [f64; 8],
    dndx: [[f64; 3]; 8],
    det: f64,
}

/// Jacobian and global shape-function derivatives at a local point.
fn derivatives(coords: &[[f64; 3]], xi: f64, eta: f64, zeta: f64) -> Result<HexGrad, FluidError> {
    let (n, dlocal) = hex8(xi, eta, zeta);
    let mut j = [[0.0; 3]; 3];
    for a in 0..8 {
        for i in 0..3 {
            for k in 0..3 {
                j[i][k] += coords[a][i] * dlocal[a][k];
            }
        }
    }
    let det = det3(j);
    if !det.is_finite() || det <= 0.0 {
        return Err(FluidError::BadJacobian { det });
    }
    let inv = inv3(j).ok_or(FluidError::BadJacobian { det })?;
    let mut dndx = [[0.0; 3]; 8];
    for (a, dl) in dlocal.iter().enumerate() {
        dndx[a] = [
            dl[0] * inv[0][0] + dl[1] * inv[1][0] + dl[2] * inv[2][0],
            dl[0] * inv[0][1] + dl[1] * inv[1][1] + dl[2] * inv[2][1],
            dl[0] * inv[0][2] + dl[1] * inv[1][2] + dl[2] * inv[2][2],
        ];
    }
    Ok(HexGrad { n, dndx, det })
}

/// Add the Stokes velocity/pressure blocks at one integration point.
fn add_stokes(k: &mut [f64], n: &[f64; 8], dndx: &[[f64; 3]; 8], viscosity: f64, weight: f64) {
    let ndof = 32;
    // Velocity Laplacian: mu * (dN_a/dx_j)(dN_b/dx_j) on each component.
    for a in 0..8 {
        for b in 0..8 {
            let mut s = 0.0;
            for j in 0..3 {
                s += dndx[a][j] * dndx[b][j];
            }
            let v = viscosity * weight * s;
            if v != 0.0 {
                for c in 0..3 {
                    k[(a * 4 + c) * ndof + (b * 4 + c)] += v;
                }
            }
        }
    }
    // Pressure gradient coupling: -q * div(u), written symmetrically.
    for a in 0..8 {
        for b in 0..8 {
            for i in 0..3 {
                let v = -weight * n[a] * dndx[b][i];
                if v != 0.0 {
                    k[(a * 4 + 3) * ndof + (b * 4 + i)] += v;
                    k[(b * 4 + i) * ndof + (a * 4 + 3)] += v;
                }
            }
        }
    }
}

/// Steady Stokes stiffness matrix of an `F3D8` / `F3D8R` element.
///
/// The returned matrix is `32 x 32`, row-major, with the local ordering
/// `[vx, vy, vz, p]` per node (node-major).  It is symmetric and has the
/// constant-pressure vector in its null space.
///
/// # Errors
///
/// Unsupported element type, wrong number of coordinates, a non-positive
/// Jacobian determinant, or a non-positive/non-finite viscosity.
pub fn stokes_stiffness(ctx: &FluidContext<'_>, viscosity: f64) -> Result<Vec<f64>, FluidError> {
    if !viscosity.is_finite() || viscosity <= 0.0 {
        return Err(FluidError::InvalidViscosity { viscosity });
    }
    let npoints = brick_geometry(ctx)?;
    let mut k = vec![0.0; 32 * 32];
    for (point, weight) in hex_rule(npoints) {
        let g = derivatives(ctx.coords, point[0], point[1], point[2])?;
        add_stokes(&mut k, &g.n, &g.dndx, viscosity, g.det * weight);
    }
    Ok(k)
}

/// Oseen stiffness matrix, i.e. the Stokes matrix plus the linearised
/// convection `rho * (u . grad) u`.
///
/// `velocity` contains the three velocity components at every element node
/// (local node order of the `F3D8` brick).  The convective block is
/// non-symmetric, as in the original Oseen linearisation; the pressure
/// coupling is the same as in [`stokes_stiffness`].
///
/// # Errors
///
/// The Stokes errors plus a wrong length of `velocity`, and a negative or
/// non-finite density.
pub fn oseen_stiffness(
    ctx: &FluidContext<'_>,
    viscosity: f64,
    density: f64,
    velocity: &[[f64; 3]],
) -> Result<Vec<f64>, FluidError> {
    if !density.is_finite() || density < 0.0 {
        return Err(FluidError::InvalidDensity { density });
    }
    let npoints = brick_geometry(ctx)?;
    if velocity.len() != 8 {
        return Err(FluidError::NodeCount {
            etype: ctx.etype.clone(),
            expected: 8,
            got: velocity.len(),
        });
    }
    let mut k = stokes_stiffness(ctx, viscosity)?;
    for (point, weight) in hex_rule(npoints) {
        let g = derivatives(ctx.coords, point[0], point[1], point[2])?;
        let w = density * g.det * weight;
        for a in 0..8 {
            for b in 0..8 {
                let mut conv = 0.0;
                for j in 0..3 {
                    conv += velocity[b][j] * g.dndx[b][j];
                }
                let v = w * g.n[a] * conv;
                if v != 0.0 {
                    for c in 0..3 {
                        k[(a * 4 + c) * 32 + (b * 4 + c)] += v;
                    }
                }
            }
        }
    }
    Ok(k)
}

/// Consistent mass matrix of an `F3D8` / `F3D8R` element.
///
/// Only the velocity block is populated:
/// `M_ab = rho * integral(N_a N_b) * I_3`.  Pressure has no time derivative
/// in the incompressible Stokes formulation, so the pressure rows and
/// columns are zero.  Full `2x2x2` quadrature is used even for `F3D8R` so
/// that the total mass is exact.
///
/// A zero density gives a zero matrix; a negative or non-finite density is
/// an error.
pub fn mass_matrix(ctx: &FluidContext<'_>, density: f64) -> Result<Vec<f64>, FluidError> {
    if !density.is_finite() || density < 0.0 {
        return Err(FluidError::InvalidDensity { density });
    }
    brick_geometry(ctx)?;
    let mut m = vec![0.0; 32 * 32];
    for (point, weight) in hex_rule(2) {
        let g = derivatives(ctx.coords, point[0], point[1], point[2])?;
        let w = density * g.det * weight;
        for a in 0..8 {
            for b in 0..8 {
                let v = w * g.n[a] * g.n[b];
                if v != 0.0 {
                    for c in 0..3 {
                        m[(a * 4 + c) * 32 + (b * 4 + c)] += v;
                    }
                }
            }
        }
    }
    Ok(m)
}
