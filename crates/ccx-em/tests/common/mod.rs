//! Shared mesh helpers for the `ccx-em` integration tests.
//!
//! Each integration test binary includes this module and uses only part of it.
#![allow(dead_code)]

use ccx_em::{EmMesh, MU0};
use ccx_model::ElementType;

/// Structured hexahedral grid of `nx x ny x nz` `C3D8` elements spanning
/// `[0, lx] x [0, ly] x [0, lz]`.
///
/// Node `(i, j, k)` has the index `i + (nx + 1) * (j + (ny + 1) * k)`.
pub fn grid(nx: usize, ny: usize, nz: usize, l: [f64; 3]) -> EmMesh {
    let mut mesh = EmMesh::default();
    let nxp = nx + 1;
    let nyp = ny + 1;
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                mesh.coords.push([
                    l[0] * i as f64 / nx as f64,
                    l[1] * j as f64 / ny as f64,
                    l[2] * k as f64 / nz as f64,
                ]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let n = |i: usize, j: usize, k: usize| i + nxp * (j + nyp * k);
                mesh.connectivity.push(vec![
                    n(i, j, k),
                    n(i + 1, j, k),
                    n(i + 1, j + 1, k),
                    n(i, j + 1, k),
                    n(i, j, k + 1),
                    n(i + 1, j, k + 1),
                    n(i + 1, j + 1, k + 1),
                    n(i, j + 1, k + 1),
                ]);
            }
        }
    }
    mesh.etypes = vec![ElementType::C3D8; mesh.connectivity.len()];
    mesh
}

/// Grid spanning `[-lx/2, lx/2] x [-ly/2, ly/2] x [0, lz]`.
pub fn centred_grid(nx: usize, ny: usize, nz: usize, l: [f64; 3]) -> EmMesh {
    let mut mesh = grid(nx, ny, nz, l);
    for c in mesh.coords.iter_mut() {
        c[0] -= 0.5 * l[0];
        c[1] -= 0.5 * l[1];
    }
    mesh
}

/// Node index of a structured `grid`.
pub fn node_index(nx: usize, ny: usize, i: usize, j: usize, k: usize) -> usize {
    i + (nx + 1) * (j + (ny + 1) * k)
}

/// Closed annular mesh in the `xy` plane (a 2D axisymmetric-looking model of an
/// infinitely long cylinder, discretised with `C3D8` elements).
///
/// `rs` are the radial grid lines (strictly increasing), `n_theta` the number
/// of elements around the circumference and `length` the extent in `z`.
/// Nodes: `(r cos(theta), r sin(theta), z)` with `theta = 2 pi j / n_theta`.
pub struct Annulus {
    pub mesh: EmMesh,
    /// Number of radial element rings.
    pub nr: usize,
    /// Number of angular elements.
    pub n_theta: usize,
    /// Radial grid lines.
    pub rs: Vec<f64>,
    /// Extent along `z`.
    pub z_size: f64,
}

impl Annulus {
    /// Node index `(i = radial, j = angular, k = axial)`.
    pub fn node(&self, i: usize, j: usize, k: usize) -> usize {
        (j % self.n_theta) + self.n_theta * (i + (self.rs.len()) * k)
    }

    /// Element index `(i = radial, j = angular, k = axial)`.
    pub fn element(&self, i: usize, j: usize, k: usize) -> usize {
        j + self.n_theta * (i + self.nr * k)
    }

    /// Mid radius of radial ring `i`.
    pub fn mid_radius(&self, i: usize) -> f64 {
        0.5 * (self.rs[i] + self.rs[i + 1])
    }

    /// Exact volume of the element `(i, j, k)`.
    pub fn volume(&self, i: usize) -> f64 {
        let dtheta = 2.0 * std::f64::consts::PI / self.n_theta as f64;
        0.5 * (self.rs[i + 1] * self.rs[i + 1] - self.rs[i] * self.rs[i]) * dtheta * self.z_size
    }

    /// Circumference of the node ring `i`.
    pub fn angle(&self, j: usize) -> f64 {
        2.0 * std::f64::consts::PI * j as f64 / self.n_theta as f64
    }
}

/// Builds an [`Annulus`] with one element through the length.
pub fn annulus(rs: &[f64], n_theta: usize, length: f64) -> Annulus {
    let nr = rs.len() - 1;
    let mut coords = Vec::with_capacity(n_theta * (nr + 1) * 2);
    for k in 0..=1 {
        for &radius in rs.iter() {
            for j in 0..n_theta {
                let th = 2.0 * std::f64::consts::PI * j as f64 / n_theta as f64;
                coords.push([radius * th.cos(), radius * th.sin(), length * k as f64]);
            }
        }
    }
    let idx = |i: usize, j: usize, k: usize| (j % n_theta) + n_theta * (i + (nr + 1) * k);
    let mut connectivity = Vec::with_capacity(n_theta * nr);
    for i in 0..nr {
        for j in 0..n_theta {
            connectivity.push(vec![
                idx(i, j, 0),
                idx(i + 1, j, 0),
                idx(i + 1, j + 1, 0),
                idx(i, j + 1, 0),
                idx(i, j, 1),
                idx(i + 1, j, 1),
                idx(i + 1, j + 1, 1),
                idx(i, j + 1, 1),
            ]);
        }
    }
    Annulus {
        mesh: EmMesh {
            etypes: vec![ElementType::C3D8; connectivity.len()],
            connectivity,
            coords,
        },
        nr,
        n_theta,
        rs: rs.to_vec(),
        z_size: length,
    }
}

/// Sector of an annulus: `theta` from 0 to `dtheta`, `nr` radial rings and
/// `x_lines` along the third axis (the axial direction of the original deck).
///
/// Used by the capacitor test, which reproduces the geometry of
/// `../test/capacitor.inp` (a 1 degree wedge of a cylindrical capacitor).
pub fn sector(rs: &[f64], dtheta: f64, x_lines: &[f64]) -> EmMesh {
    let nr = rs.len() - 1;
    let nk = x_lines.len() - 1;
    let mut coords = Vec::new();
    for &x in x_lines.iter() {
        for &radius in rs.iter() {
            for j in 0..=1 {
                let th = dtheta * j as f64;
                coords.push([radius * th.cos(), radius * th.sin(), x]);
            }
        }
    }
    let idx = |i: usize, j: usize, k: usize| j + 2 * (i + (nr + 1) * k);
    let mut connectivity = Vec::new();
    for k in 0..nk {
        for i in 0..nr {
            connectivity.push(vec![
                idx(i, 0, k),
                idx(i + 1, 0, k),
                idx(i + 1, 1, k),
                idx(i, 1, k),
                idx(i, 0, k + 1),
                idx(i + 1, 0, k + 1),
                idx(i + 1, 1, k + 1),
                idx(i, 1, k + 1),
            ]);
        }
    }
    EmMesh {
        etypes: vec![ElementType::C3D8; connectivity.len()],
        connectivity,
        coords,
    }
}

/// Vacuum properties.
pub fn vacuum() -> ccx_em::EmProperties {
    ccx_em::EmProperties {
        conductivity: 0.0,
        permeability: MU0,
        permittivity: 8.854_187_817e-12,
    }
}

/// Exact volume of a `C3D8` element with straight faces (the mesh geometry,
/// which differs slightly from an annular sector because the faces are chords).
pub fn hex_volume(coords: &[[f64; 3]; 8]) -> f64 {
    // Split the hexahedron into two prisms, each split into tetrahedra.
    let p = |i: usize| [coords[i][0], coords[i][1], coords[i][2]];
    let tet = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
        (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))
            / 6.0
    };
    let (p0, p1, p2, p3, p4, p5, p6, p7) = (p(0), p(1), p(2), p(3), p(4), p(5), p(6), p(7));
    tet(p0, p1, p2, p3).abs()
        + tet(p0, p1, p2, p6).abs()
        + tet(p0, p2, p3, p6).abs()
        + tet(p0, p1, p6, p5).abs()
        + tet(p0, p3, p6, p7).abs()
        + tet(p0, p4, p5, p6).abs()
        + tet(p0, p4, p6, p7).abs()
}

/// Relative error `|a - b| / |b|`.
pub fn rel_err(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}
