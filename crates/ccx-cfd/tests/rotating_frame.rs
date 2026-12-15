//! Volumetric body forces (centrifugal + Coriolis + gravity) and local-frame
//! boundary conditions (`*TRANSFORM` hook).
//!
//! The annular Couette tests follow `test/coucyl.inp` / `test/coucylcent.inp`
//! (`src/e_c3d_v1rhs.f`): in the inertial frame the inner wall (r = 0.5) moves
//! with tangential velocity 2 and the outer wall (r = 1) with 1, giving
//! `v_theta = 1/r`, `p(r) = 3 - 1/(2 r^2)` with `p(0.5) = 1`.  In the frame
//! rotating at `omega = 4 rad/s` the walls have relative velocities
//! `2 - omega r_0 = 0` and `1 - omega r_1 = -3`, and the centrifugal/Coriolis
//! body force reproduces the same absolute flow and pressure.

mod common;

use ccx_cfd::{
    CfdBc, CfdBodyForce, CfdLocalFrame, CfdMesh, CfdOptions, CfdProperties, CfdSetup, net_outflow,
    solve_steady, solve_steady_with_body_force,
};
use ccx_model::ElementType;

const R_IN: f64 = 0.5;
const R_OUT: f64 = 1.0;

struct Annulus {
    mesh: CfdMesh,
    nr: usize,
    nt: usize,
}

impl Annulus {
    fn new(nr: usize, nt: usize) -> Self {
        let mut coords = Vec::with_capacity((nr + 1) * nt);
        for j in 0..nt {
            let theta = 2.0 * std::f64::consts::PI * j as f64 / nt as f64;
            for i in 0..=nr {
                let r = R_IN + (R_OUT - R_IN) * i as f64 / nr as f64;
                coords.push([r * theta.cos(), r * theta.sin(), 0.0]);
            }
        }
        let idx = |i: usize, j: usize| j * (nr + 1) + i;
        let mut connectivity = Vec::with_capacity(nr * nt);
        for j in 0..nt {
            let j1 = (j + 1) % nt;
            for i in 0..nr {
                connectivity.push(vec![idx(i, j), idx(i + 1, j), idx(i + 1, j1), idx(i, j1)]);
            }
        }
        let ne = connectivity.len();
        Self {
            mesh: CfdMesh {
                etypes: vec![ElementType::CPS4; ne],
                connectivity,
                coords,
                thickness: vec![1.0; ne],
            },
            nr,
            nt,
        }
    }

    fn idx(&self, i: usize, j: usize) -> usize {
        j * (self.nr + 1) + i
    }

    fn inner(&self) -> Vec<usize> {
        (0..self.nt).map(|j| self.idx(0, j)).collect()
    }

    fn outer(&self) -> Vec<usize> {
        (0..self.nt).map(|j| self.idx(self.nr, j)).collect()
    }
}

fn options() -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    }
}

fn props() -> CfdProperties {
    CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    }
}

fn cylindrical() -> CfdLocalFrame {
    CfdLocalFrame::Cylindrical {
        origin: [0.0, 0.0, 0.0],
        axis: [0.0, 0.0, 1.0],
    }
}

fn annulus_bcs(ann: &Annulus, frame: CfdLocalFrame, inner_v: f64, outer_v: f64) -> Vec<CfdBc> {
    vec![
        CfdBc::LocalVelocityComponent {
            nodes: ann.inner(),
            frame,
            component: 0,
            value: 0.0,
        },
        CfdBc::LocalVelocityComponent {
            nodes: ann.inner(),
            frame,
            component: 1,
            value: inner_v,
        },
        CfdBc::LocalVelocityComponent {
            nodes: ann.outer(),
            frame,
            component: 0,
            value: 0.0,
        },
        CfdBc::LocalVelocityComponent {
            nodes: ann.outer(),
            frame,
            component: 1,
            value: outer_v,
        },
        CfdBc::Pressure {
            nodes: ann.inner(),
            value: 1.0,
        },
    ]
}

#[test]
fn cylindrical_frame_axes_and_rotations() {
    let frame = cylindrical();
    let axes = frame.axes_at([2.0, 0.0, 0.0]).unwrap();
    assert!((axes[0][0] - 1.0).abs() < 1e-12 && axes[0][1].abs() < 1e-12);
    assert!(axes[1][0].abs() < 1e-12 && (axes[1][1] - 1.0).abs() < 1e-12);
    assert!((axes[2][2] - 1.0).abs() < 1e-12);

    // At (0, r, 0): e_r = +y, e_theta = -x, so local [1.5, -2, 0]
    // maps to global [2, 1.5, 0].
    let g = frame.to_global([0.0, 2.0, 0.0], [1.5, -2.0, 0.0]).unwrap();
    assert!((g[0] - 2.0).abs() < 1e-12 && (g[1] - 1.5).abs() < 1e-12);
    let local = frame.to_local([0.0, 2.0, 0.0], g).unwrap();
    assert!((local[0] - 1.5).abs() < 1e-12 && (local[1] + 2.0).abs() < 1e-12);

    // A rectangular frame is Gram-Schmidt orthonormalised like
    // `transformatrix.f`.
    let rect = CfdLocalFrame::Rectangular {
        e1: [1.0, 0.0, 0.0],
        e2: [1.0, 1.0, 0.0],
    };
    let axes = rect.axes_at([0.0, 0.0, 0.0]).unwrap();
    assert!(axes[1][0].abs() < 1e-12 && (axes[1][1] - 1.0).abs() < 1e-12);
    assert!((axes[2][2] - 1.0).abs() < 1e-12);
}

#[test]
fn local_frame_annulus_matches_analytic_inertial_couette() {
    let ann = Annulus::new(6, 24);
    let frame = cylindrical();
    let bcs = annulus_bcs(&ann, frame, 2.0, 1.0);
    let result = solve_steady(&ann.mesh, &props(), &bcs, &options()).unwrap();
    assert!(result.converged);

    let mut max_err = 0.0_f64;
    for i in 1..ann.nr {
        let r = R_IN + (R_OUT - R_IN) * i as f64 / ann.nr as f64;
        for j in 0..ann.nt {
            let node = ann.idx(i, j);
            let expected = frame
                .to_global(ann.mesh.coords[node], [0.0, 1.0 / r, 0.0])
                .unwrap();
            for c in 0..2 {
                max_err = max_err.max((result.velocities[node][c] - expected[c]).abs());
            }
        }
    }
    assert!(
        max_err < 5e-2,
        "annular local-BC velocity error {max_err:e}"
    );

    let q = net_outflow(&ann.mesh, &result.velocities).unwrap();
    assert!(q.abs() < 1e-6, "net outflow {q:e}");

    // Radial pressure equilibrium dp/dr = v_theta^2 / r = 1/r^3 with p(0.5)=1.
    let mid = ann.idx(ann.nr, 0);
    assert!(
        (result.pressures[mid] - 2.5).abs() < 0.35,
        "outer pressure {} vs analytic 2.5",
        result.pressures[mid]
    );
}

#[test]
fn rotating_annulus_body_force_matches_inertial_couette() {
    let ann = Annulus::new(6, 24);
    let frame = cylindrical();
    let omega = 4.0;
    // Walls in the rotating frame: v_rel = v_inertial - omega r.
    let bcs = annulus_bcs(&ann, frame, 2.0 - omega * R_IN, 1.0 - omega * R_OUT);
    let body = CfdBodyForce::rotation([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], omega);
    let result = solve_steady_with_body_force(
        &ann.mesh,
        &props(),
        &bcs,
        &options(),
        &CfdSetup::default(),
        &body,
    )
    .unwrap();
    assert!(result.converged);

    let mut max_err = 0.0_f64;
    for i in 1..ann.nr {
        let r = R_IN + (R_OUT - R_IN) * i as f64 / ann.nr as f64;
        for j in 0..ann.nt {
            let node = ann.idx(i, j);
            let expected = frame
                .to_global(ann.mesh.coords[node], [0.0, 1.0 / r - omega * r, 0.0])
                .unwrap();
            for c in 0..2 {
                max_err = max_err.max((result.velocities[node][c] - expected[c]).abs());
            }
        }
    }
    assert!(
        max_err < 8e-2,
        "rotating-frame annular velocity error {max_err:e}"
    );
}

#[test]
fn uniform_body_acceleration_drives_plane_poiseuille_flow() {
    let grid = common::Grid::new(2.0, 1.0, 8, 8);
    let bcs = vec![
        CfdBc::Wall {
            nodes: grid.bottom(),
        },
        CfdBc::Wall { nodes: grid.top() },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: 0.0,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: 0.0,
        },
    ];
    let body = CfdBodyForce::gravity([1.0, 0.0, 0.0]);
    let result = solve_steady_with_body_force(
        &grid.mesh,
        &props(),
        &bcs,
        &options(),
        &CfdSetup::default(),
        &body,
    )
    .unwrap();
    assert!(result.converged);

    // u(y) = rho g / (2 mu) y (H - y) = 0.5 y (1 - y), u_max = 0.125.
    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let y = grid.y(j);
        let expected = 0.5 * y * (1.0 - y);
        let node = grid.node(grid.nx / 2, j);
        max_err = max_err.max((result.velocities[node][0] - expected).abs());
        assert!(
            result.velocities[node][1].abs() < 1e-3,
            "transverse velocity {} at y={y}",
            result.velocities[node][1]
        );
    }
    assert!(
        max_err < 2e-2,
        "body-force Poiseuille profile error {max_err:e}"
    );
}

#[test]
fn invalid_local_frames_are_reported() {
    let mesh = common::unit_cube();
    let bcs = vec![
        CfdBc::LocalVelocityComponent {
            nodes: vec![0],
            frame: CfdLocalFrame::Cylindrical {
                origin: [0.0; 3],
                axis: [0.0; 3],
            },
            component: 0,
            value: 0.0,
        },
        CfdBc::Pressure {
            nodes: vec![0],
            value: 0.0,
        },
    ];
    let opts = options();
    let err = solve_steady(&mesh, &props(), &bcs, &opts).unwrap_err();
    assert!(matches!(err, ccx_cfd::CfdError::InvalidLocalFrame { .. }));

    let bcs = vec![
        CfdBc::Pressure {
            nodes: vec![0],
            value: 0.0,
        },
        CfdBc::Wall {
            nodes: vec![1, 2, 3, 4, 5, 6, 7],
        },
    ];
    let bad = CfdBodyForce {
        omega_squared: -1.0,
        ..CfdBodyForce::default()
    };
    let err =
        solve_steady_with_body_force(&mesh, &props(), &bcs, &opts, &CfdSetup::default(), &bad)
            .unwrap_err();
    assert!(matches!(
        err,
        ccx_cfd::CfdError::InvalidProperty { what, .. } if what.contains("omega")
    ));
}

#[test]
fn local_velocity_vector_is_rotated_node_by_node() {
    let grid = common::Grid::new(1.0, 1.0, 2, 2);
    let frame = CfdLocalFrame::Rectangular {
        e1: [1.0, 1.0, 0.0],
        e2: [-1.0, 1.0, 0.0],
    };
    let bcs = vec![
        CfdBc::LocalVelocity {
            nodes: (0..grid.mesh.coords.len()).collect(),
            frame,
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: vec![grid.node(0, 0)],
            value: 0.0,
        },
    ];
    let result = solve_steady(&grid.mesh, &props(), &bcs, &options()).unwrap();
    assert!(result.converged);
    let expected = std::f64::consts::FRAC_1_SQRT_2;
    for (node, velocity) in result.velocities.iter().enumerate() {
        assert!(
            (velocity[0] - expected).abs() < 1e-10
                && (velocity[1] - expected).abs() < 1e-10
                && velocity[2].abs() < 1e-12,
            "node {node}: {velocity:?}"
        );
    }
}

#[test]
fn body_force_constructors_store_omega_and_direction() {
    let none = CfdBodyForce::none();
    assert!(none.is_zero());
    let g = CfdBodyForce::gravity([0.0, -9.81, 0.0]);
    assert!(!g.is_zero());
    assert_eq!(g.acceleration, [0.0, -9.81, 0.0]);

    let rot = CfdBodyForce::rotation([0.0, 0.0, 0.0], [0.0, 0.0, 2.0], -4.0);
    assert_eq!(rot.omega_squared, 16.0);
    // Negative angular speed reverses the stored unit axis.
    assert_eq!(rot.axis_direction, [0.0, 0.0, -2.0]);
    let pos = CfdBodyForce::rotation([0.0, 0.0, 0.0], [0.0, 0.0, 2.0], 4.0);
    assert_eq!(pos.omega_squared, 16.0);
    assert_eq!(pos.axis_direction, [0.0, 0.0, 2.0]);
}
