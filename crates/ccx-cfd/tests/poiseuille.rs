//! Plane Poiseuille flow: the pressure-driven channel between two no-slip
//! plates must reproduce the parabolic profile and the exact flow rate
//! `Q = G H^3 / (12 mu)` per unit width.

mod common;

use ccx_cfd::{CfdBc, CfdOptions, CfdProperties, Stabilization, net_outflow, solve_steady};

fn bcs(grid: &common::Grid, p_in: f64, p_out: f64) -> Vec<CfdBc> {
    let mut walls = grid.bottom();
    walls.extend(grid.top());
    vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(0, j)).collect(),
            value: p_in,
        },
        CfdBc::Pressure {
            nodes: (0..=grid.ny).map(|j| grid.node(grid.nx, j)).collect(),
            value: p_out,
        },
    ]
}

fn options(stabilization: Stabilization) -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 20_000,
        tol: 1e-8,
        stabilization,
    }
}

#[test]
fn plane_poiseuille_profile_and_flow_rate() {
    // A long channel (L = 8 H) so that the end effects of the pressure
    // boundary do not reach the measurement section at x = L/2.
    let grid = common::Grid::new(8.0, 1.0, 32, 8);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = options(Stabilization::SupgPspg { tau_scale: 1.0 });
    let result = solve_steady(&grid.mesh, &props, &bcs(&grid, 1.0, 0.0), &opts).unwrap();
    assert!(result.converged, "steady run did not converge");

    let gradient = 1.0 / grid.lx;
    let u_max = gradient / (8.0 * props.viscosity);
    let q_exact = gradient / (12.0 * props.viscosity);

    // Parabolic profile at the mid section.
    let mut max_err = 0.0_f64;
    for j in 0..=grid.ny {
        let node = grid.node(grid.nx / 2, j);
        let y = grid.y(j);
        let exact = 4.0 * u_max * y * (1.0 - y);
        max_err = max_err.max((result.velocities[node][0] - exact).abs());
    }
    assert!(
        max_err < 0.05 * u_max,
        "profile error {max_err:e} exceeds 5% of {u_max:e}"
    );

    // Exact flow rate within 5 %.
    let q = grid.mid_flow_rate(&result.velocities);
    assert!(
        (q - q_exact).abs() < 0.05 * q_exact,
        "flow rate {q:e} vs exact {q_exact:e}"
    );

    // Global mass conservation of the converged field.
    let q_net = net_outflow(&grid.mesh, &result.velocities).unwrap();
    assert!(q_net.abs() < 1e-4 * q_exact, "net outflow {q_net:e}");
}

#[test]
fn poiseuille_without_stabilization_converges() {
    // The Stokes limit is diffusion dominated; plain Galerkin must work too.
    // L = 4 H leaves the entrance region outside the measurement section.
    let grid = common::Grid::new(4.0, 1.0, 32, 8);
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = options(Stabilization::None);
    let result = solve_steady(&grid.mesh, &props, &bcs(&grid, 1.0, 0.0), &opts).unwrap();
    assert!(result.converged);
    let q = grid.mid_flow_rate(&result.velocities);
    let q_exact = (1.0 / grid.lx) / 12.0;
    assert!(
        (q - q_exact).abs() < 0.05 * q_exact,
        "flow rate {q:e} vs exact {q_exact:e}"
    );
}

#[test]
fn poiseuille_in_3d_brick_mesh() {
    // The same problem discretised with F3D8 bricks: one element through the
    // thickness with the two z faces held by walls.
    let nx = 16;
    let ny = 8;
    // One element through the thickness: the z faces are left free (natural
    // zero-traction boundary), so this is the plane channel of the 2D test.
    let nz = 1;
    let mut coords = Vec::new();
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                coords.push([4.0 * i as f64 / nx as f64, j as f64 / ny as f64, k as f64]);
            }
        }
    }
    let idx = |i: usize, j: usize, k: usize| (k * (ny + 1) + j) * (nx + 1) + i;
    let mut connectivity = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                connectivity.push(vec![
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
    let ne = connectivity.len();
    let mesh = ccx_cfd::CfdMesh {
        etypes: vec![ccx_model::ElementType::C3D8; ne],
        connectivity,
        coords,
        thickness: Vec::new(),
    };
    let mut walls = Vec::new();
    for i in 0..=nx {
        for k in 0..=nz {
            walls.push(idx(i, 0, k));
            walls.push(idx(i, ny, k));
        }
    }
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Pressure {
            nodes: (0..=ny)
                .flat_map(|j| (0..=nz).map(move |k| idx(0, j, k)))
                .collect(),
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: (0..=ny)
                .flat_map(|j| (0..=nz).map(move |k| idx(nx, j, k)))
                .collect(),
            value: 0.0,
        },
    ];
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = options(Stabilization::SupgPspg { tau_scale: 1.0 });
    let result = solve_steady(&mesh, &props, &bcs, &opts).unwrap();
    assert!(result.converged);
    // Flow rate through the mid plane (thickness 1).
    let dy = 1.0 / ny as f64;
    let q: f64 = (0..ny)
        .map(|j| {
            let k = nz / 2;
            let a = result.velocities[idx(nx / 2, j, k)][0];
            let b = result.velocities[idx(nx / 2, j + 1, k)][0];
            0.5 * (a + b) * dy
        })
        .sum();
    let q_exact = (1.0 / 4.0) / 12.0;
    assert!((q - q_exact).abs() < 0.05 * q_exact, "3D flow rate {q:e}");
    assert!(result.velocities.iter().all(|v| v[2].abs() < 1e-12));
}

/// `test/poi2dturb.frd.ref`: a `6 x 1 x 0.1` channel discretised with
/// `F3D8` bricks (`10 x 10 x 1`), uniform inlet `u_x = 1`, pressure outlet.
/// The fully developed profile has the analytic maximum `1.5` for a unit mean
/// velocity.  The reference is laminar in practice (Re = 1); the requested
/// SST model only adds a small freestream eddy viscosity.
#[test]
fn poi2dturb_velocity_profile_and_peak() {
    let nx = 10;
    let ny = 10;
    let nz = 1;
    let mut coords = Vec::new();
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                coords.push([
                    6.0 * i as f64 / nx as f64,
                    j as f64 / ny as f64,
                    0.1 * k as f64 / nz as f64,
                ]);
            }
        }
    }
    let idx = |i: usize, j: usize, k: usize| (k * (ny + 1) + j) * (nx + 1) + i;
    let mut connectivity = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                connectivity.push(vec![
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
    let ne = connectivity.len();
    let mesh = ccx_cfd::CfdMesh {
        etypes: vec![ccx_model::ElementType::F3D8; ne],
        connectivity,
        coords,
        thickness: Vec::new(),
    };
    let mut inlet = Vec::new();
    let mut outlet = Vec::new();
    let mut walls = Vec::new();
    for j in 0..=ny {
        for k in 0..=nz {
            inlet.push(idx(0, j, k));
            outlet.push(idx(nx, j, k));
        }
    }
    for i in 1..nx {
        for k in 0..=nz {
            walls.push(idx(i, 0, k));
            walls.push(idx(i, ny, k));
        }
    }
    let bcs = vec![
        CfdBc::Wall { nodes: walls },
        CfdBc::Velocity {
            nodes: inlet,
            value: [1.0, 0.0, 0.0],
        },
        CfdBc::Pressure {
            nodes: outlet,
            value: 1.0,
        },
    ];
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        dt: 0.0,
        max_iter: 20_000,
        tol: 1e-9,
        ..CfdOptions::default()
    };
    let result = solve_steady(&mesh, &props, &bcs, &opts).unwrap();
    assert!(result.converged);

    let mid = nx / 2;
    let mut peak: f64 = 0.0;
    let mut mean = 0.0;
    for j in 0..ny {
        let a = result.velocities[idx(mid, j, 0)][0];
        let b = result.velocities[idx(mid, j + 1, 0)][0];
        mean += 0.5 * (a + b) / ny as f64;
        peak = peak.max(a).max(b);
    }
    assert!(
        (peak - 1.5).abs() < 0.03,
        "poi2dturb peak {peak:e} vs analytic 1.5"
    );
    assert!((mean - 1.0).abs() < 0.03, "mean velocity {mean:e} vs 1.0");
}
