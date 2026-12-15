//! Global channel tests: plane Poiseuille flow and Couette flow.
//!
//! The element matrices are assembled into a small `F3D8` channel mesh and
//! the Stokes saddle-point system is solved directly.  The `z` faces are
//! free-slip (`vz = 0` only), so the three-dimensional solution is the
//! plane channel solution.
//!
//! Equal-order `Q1/Q1` Stokes has a checkerboard pressure mode.  The test
//! assembly therefore adds a small diagonal pressure regularisation
//! (test-only; the element itself is the pure Stokes operator tested in
//! `element.rs`).  The channel flow is driven by a body force, which keeps
//! the pressure field at zero and makes the check insensitive to the
//! pressure regularisation.

use ccx_fluid::{FluidContext, stokes_stiffness};
use ccx_model::ElementType;

struct Mesh {
    coords: Vec<[f64; 3]>,
    elems: Vec<[usize; 8]>,
    nx: usize,
    ny: usize,
    nz: usize,
}

impl Mesh {
    fn new(nx: usize, ny: usize, nz: usize) -> Self {
        let mut coords = Vec::new();
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    coords.push([
                        i as f64 / nx as f64,
                        j as f64 / ny as f64,
                        k as f64 / nz as f64,
                    ]);
                }
            }
        }
        let idx = |i: usize, j: usize, k: usize| (k * (ny + 1) + j) * (nx + 1) + i;
        let mut elems = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    elems.push([
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ]);
                }
            }
        }
        Self {
            coords,
            elems,
            nx,
            ny,
            nz,
        }
    }

    fn node(&self, i: usize, j: usize, k: usize) -> usize {
        (k * (self.ny + 1) + j) * (self.nx + 1) + i
    }

    fn volume(&self, e: &[usize; 8]) -> f64 {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for &n in e {
            for i in 0..3 {
                lo[i] = lo[i].min(self.coords[n][i]);
                hi[i] = hi[i].max(self.coords[n][i]);
            }
        }
        (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2])
    }
}

fn assemble(mesh: &Mesh, viscosity: f64) -> Vec<f64> {
    let nnode = mesh.coords.len();
    let ndof = 4 * nnode;
    let mut k = vec![0.0; ndof * ndof];
    let beta = 1.0e-2;
    for e in &mesh.elems {
        let coords: Vec<[f64; 3]> = e.iter().map(|&n| mesh.coords[n]).collect();
        let ctx = FluidContext {
            etype: ElementType::Unsupported("F3D8".into()),
            coords: &coords,
        };
        let ke = stokes_stiffness(&ctx, viscosity).unwrap();
        let mut map = [0usize; 32];
        for (a, &n) in e.iter().enumerate() {
            for c in 0..4 {
                map[a * 4 + c] = n * 4 + c;
            }
        }
        for a in 0..32 {
            for b in 0..32 {
                k[map[a] * ndof + map[b]] += ke[a * 32 + b];
            }
        }
        // Test-only pressure regularisation (lumped, negative definite for
        // a positive pressure block).
        let volume = mesh.volume(e);
        for a in 0..8 {
            let dof = map[a * 4 + 3];
            k[dof * ndof + dof] -= beta * volume;
        }
    }
    k
}

fn body_load(mesh: &Mesh, fx: f64) -> Vec<f64> {
    let ndof = 4 * mesh.coords.len();
    let mut f = vec![0.0; ndof];
    for e in &mesh.elems {
        let volume = mesh.volume(e);
        for &n in e {
            f[n * 4] += fx * volume / 8.0;
        }
    }
    f
}

fn solve_linear(mut a: Vec<f64>, mut b: Vec<f64>, n: usize) -> Vec<f64> {
    for col in 0..n {
        let mut pivot = col;
        let mut best = a[col * n + col].abs();
        for row in (col + 1)..n {
            let v = a[row * n + col].abs();
            if v > best {
                best = v;
                pivot = row;
            }
        }
        assert!(best > 1e-13, "singular at column {col}");
        if pivot != col {
            for j in 0..n {
                a.swap(col * n + j, pivot * n + j);
            }
            b.swap(col, pivot);
        }
        let p = a[col * n + col];
        for row in (col + 1)..n {
            let f = a[row * n + col] / p;
            if f != 0.0 {
                for j in col..n {
                    a[row * n + j] -= f * a[col * n + j];
                }
                b[row] -= f * b[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i * n + j] * x[j];
        }
        x[i] = s / a[i * n + i];
    }
    x
}

/// Solve with Dirichlet data `(dof, value)`.
fn solve_with_dirichlet(
    mut k: Vec<f64>,
    mut rhs: Vec<f64>,
    bcs: &[(usize, f64)],
    n: usize,
) -> Vec<f64> {
    for &(dof, value) in bcs {
        for j in 0..n {
            rhs[j] -= k[j * n + dof] * value;
        }
        for j in 0..n {
            k[dof * n + j] = 0.0;
            k[j * n + dof] = 0.0;
        }
        k[dof * n + dof] = 1.0;
        rhs[dof] = value;
    }
    solve_linear(k, rhs, n)
}

fn channel_bcs(mesh: &Mesh, lid: Option<f64>) -> Vec<(usize, f64)> {
    let mut bcs = Vec::new();
    // No-slip (or moving lid) on the y walls; free-slip on the z faces.
    for i in 0..=mesh.nx {
        for k in 0..=mesh.nz {
            let bottom = mesh.node(i, 0, k) * 4;
            let top = mesh.node(i, mesh.ny, k) * 4;
            for c in 0..3 {
                bcs.push((bottom + c, 0.0));
            }
            bcs.push((top, lid.unwrap_or(0.0)));
            bcs.push((top + 1, 0.0));
            bcs.push((top + 2, 0.0));
        }
    }
    for i in 0..=mesh.nx {
        for j in 0..=mesh.ny {
            bcs.push((mesh.node(i, j, 0) * 4 + 2, 0.0));
            bcs.push((mesh.node(i, j, mesh.nz) * 4 + 2, 0.0));
        }
    }
    // Pin the pressure constant at one node.
    bcs.push((mesh.node(0, 0, 0) * 4 + 3, 0.0));
    bcs
}

/// Flux through the mid-plane x = 1/2.
fn midplane_flux(mesh: &Mesh, u: &[f64]) -> f64 {
    let face_nodes = [1usize, 2, 6, 5];
    let dy = 1.0 / mesh.ny as f64;
    let dz = 1.0 / mesh.nz as f64;
    let area = dy * dz;
    let mut q = 0.0;
    for j in 0..mesh.ny {
        for k in 0..mesh.nz {
            let cell = &mesh.elems[k * mesh.nx * mesh.ny + j * mesh.nx];
            let mut vx = 0.0;
            for &a in &face_nodes {
                vx += u[cell[a] * 4];
            }
            q += vx * area / 4.0;
        }
    }
    q
}

#[test]
fn plane_poiseuille_flux_matches_the_analytic_value() {
    let mesh = Mesh::new(2, 8, 1);
    let k = assemble(&mesh, 1.0);
    let n = 4 * mesh.coords.len();
    let f = body_load(&mesh, 1.0);
    let bcs = channel_bcs(&mesh, None);
    let u = solve_with_dirichlet(k, f, &bcs, n);
    let q = midplane_flux(&mesh, &u);
    // Body force 1, H = W = 1, mu = 1: Q = f H^3 W/(12 mu).  This is the
    // plane-channel counterpart of the pipe formula
    // Q = pi D^4 dp/(128 mu L), also check in tests/network.rs.
    let q_want = 1.0 / 12.0;
    assert!(
        (q - q_want).abs() / q_want < 0.02,
        "Q = {q}, analytic = {q_want}"
    );
    for j in 1..mesh.ny {
        let y = j as f64 / mesh.ny as f64;
        let ux = u[mesh.node(1, j, 0) * 4];
        let want = 0.5 * (y - y * y);
        assert!((ux - want).abs() < 0.06, "y={y}: ux={ux}, want={want}");
    }
}

#[test]
fn couette_flow_is_linear_and_gives_the_right_flux() {
    let mesh = Mesh::new(2, 4, 1);
    let k = assemble(&mesh, 1.0);
    let n = 4 * mesh.coords.len();
    let f = vec![0.0; n];
    let bcs = channel_bcs(&mesh, Some(1.0));
    let u = solve_with_dirichlet(k, f, &bcs, n);
    let q = midplane_flux(&mesh, &u);
    // Q = U H W / 2.
    assert!((q - 0.5).abs() < 1e-8, "Q = {q}");
    for j in 0..=mesh.ny {
        let y = j as f64 / mesh.ny as f64;
        let ux = u[mesh.node(1, j, 0) * 4];
        assert!(
            (ux - y).abs() < 2e-6,
            "y={y}: Couette profile ux={ux}, want {y}"
        );
    }
}
