//! Turbulence models against `test/poi2dturb`.
//!
//! The deck is a `6 x 1 x 0.1` half-channel (`y = 0` is the only solid
//! surface, `y = 1` the symmetry plane) with a uniform inlet and a pressure
//! outlet.  `*VALUES AT INFINITY` gives `U_inf = L = 1`, so
//! `src/initialcfdfem.f` sets
//!
//! ```text
//!   omega_inf = 10 U_inf / L = 10,   k_inf = 10^-3.5 omega_inf = 3.1623e-3,
//!   nu_t = k/omega = 3.1623e-4,
//!   omega_wall = 800 mu / (rho y_wall^2) = 8e4   (y_wall = 0.1).
//! ```
//!
//! These are the values of `test/poi2dturb.frd.ref` (`TURB3DF` block).  The
//! flow is laminar in practice (Re = 1), so the SST run must still reproduce
//! the analytic Poiseuille peak `1.5` and mean `1`.

mod common;

use ccx_cfd::{
    CfdBc, CfdConstraint, CfdDof, CfdMesh, CfdOptions, CfdProperties, CfdSetup, CfdTurbulenceInput,
    CfdTurbulenceModel, net_outflow, solve_steady_advanced,
};
use ccx_model::ElementType;

struct Channel {
    mesh: CfdMesh,
    nx: usize,
    ny: usize,
    nz: usize,
}

impl Channel {
    fn new(nx: usize, ny: usize) -> Self {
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
        Self {
            mesh: CfdMesh {
                etypes: vec![ElementType::F3D8; ne],
                connectivity,
                coords,
                thickness: Vec::new(),
            },
            nx,
            ny,
            nz,
        }
    }

    fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        (k * (self.ny + 1) + j) * (self.nx + 1) + i
    }

    fn inlet(&self) -> Vec<usize> {
        (1..=self.ny)
            .flat_map(|j| (0..=self.nz).map(move |k| (j, k)))
            .map(|(j, k)| self.idx(0, j, k))
            .collect()
    }

    fn outlet(&self) -> Vec<usize> {
        (0..=self.ny)
            .flat_map(|j| (0..=self.nz).map(move |k| (j, k)))
            .map(|(j, k)| self.idx(self.nx, j, k))
            .collect()
    }

    fn wall(&self) -> Vec<usize> {
        (0..=self.nx)
            .flat_map(|i| (0..=self.nz).map(move |k| (i, k)))
            .map(|(i, k)| self.idx(i, 0, k))
            .collect()
    }

    fn bcs(&self) -> Vec<CfdBc> {
        // Fully developed half-channel profile: u = 1.5 (2 y - y^2) gives the
        // parabolic peak 1.5 at the symmetry plane y = 1 and unit mean flow.
        // Both ends are prescribed so the pressure outlet cannot drive a
        // spurious recirculation.
        let mut bcs = vec![
            CfdBc::Wall { nodes: self.wall() },
            CfdBc::Pressure {
                nodes: vec![self.idx(self.nx, 0, 0)],
                value: 1.0,
            },
            CfdBc::VelocityComponent {
                nodes: (0..self.mesh.coords.len()).collect(),
                component: 2,
                value: 0.0,
            },
            CfdBc::VelocityComponent {
                nodes: (0..=self.nx).map(|i| self.idx(i, self.ny, 0)).collect(),
                component: 1,
                value: 0.0,
            },
        ];
        for i in [0, self.nx] {
            for j in 1..self.ny {
                let y = j as f64 / self.ny as f64;
                let value = 1.5 * (2.0 * y - y * y);
                for k in 0..=self.nz {
                    let node = self.idx(i, j, k);
                    bcs.push(CfdBc::VelocityComponent {
                        nodes: vec![node],
                        component: 0,
                        value,
                    });
                    bcs.push(CfdBc::VelocityComponent {
                        nodes: vec![node],
                        component: 1,
                        value: 0.0,
                    });
                }
            }
        }
        bcs
    }

    fn setup<'a>(&self, input: &'a CfdTurbulenceInput<'a>) -> CfdSetup<'a> {
        CfdSetup {
            constraints: &[],
            thermal: None,
            turbulence: CfdTurbulenceModel::Sst,
            turbulence_input: Some(*input),
        }
    }
}

fn options() -> CfdOptions {
    CfdOptions {
        steady: true,
        dt: 0.0,
        steps: 1,
        theta: 1.0,
        max_iter: 4_000,
        tol: 1e-7,
        ..CfdOptions::default()
    }
}

fn props() -> CfdProperties {
    CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    }
}

#[test]
fn poi2dturb_sst_matches_the_source_freestream_and_wall_values() {
    let channel = Channel::new(6, 6);
    let inlet = channel.inlet();
    let outlet = channel.outlet();
    let mut freestream = inlet.clone();
    freestream.extend(&outlet);
    let wall = channel.wall();
    let input = CfdTurbulenceInput {
        freestream_velocity: 1.0,
        reference_length: 1.0,
        wall_nodes: &wall,
        freestream_nodes: &freestream,
    };
    let result = solve_steady_advanced(
        &channel.mesh,
        &props(),
        &channel.bcs(),
        &options(),
        &channel.setup(&input),
    )
    .unwrap();
    if let Some(t) = &result.turbulence {
        eprintln!(
            "conv={} it={} k[{},{}] w[{},{}] nutmax={} vmax={}",
            result.converged,
            result.iterations,
            t.kinetic_energy
                .iter()
                .cloned()
                .fold(f64::INFINITY, f64::min),
            t.kinetic_energy
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max),
            t.specific_dissipation
                .iter()
                .cloned()
                .fold(f64::INFINITY, f64::min),
            t.specific_dissipation
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max),
            t.eddy_viscosity
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max),
            result
                .velocities
                .iter()
                .map(|v| v[0])
                .fold(f64::NEG_INFINITY, f64::max),
        );
    }
    assert!(result.converged, "SST run did not converge");
    let turb = result
        .turbulence
        .as_ref()
        .expect("turbulence fields must be present");
    assert_eq!(turb.kinetic_energy.len(), channel.mesh.coords.len());

    // Freestream values of the deck (`test/poi2dturb.frd.ref`).
    let k_inf = 10.0_f64.powf(-3.5) * 10.0;
    let omega_inf = 10.0;
    let nut_inf = k_inf / omega_inf;
    let mid = channel.idx(channel.nx / 2, channel.ny / 2, 0);

    assert!(
        (turb.kinetic_energy[mid] - k_inf).abs() < 0.25 * k_inf,
        "k = {} vs {}",
        turb.kinetic_energy[mid],
        k_inf
    );
    assert!(
        (turb.specific_dissipation[mid] - omega_inf).abs() < 0.1 * omega_inf,
        "omega = {} vs {}",
        turb.specific_dissipation[mid],
        omega_inf
    );
    assert!(
        (turb.eddy_viscosity[mid] - nut_inf).abs() < 0.25 * nut_inf,
        "nut = {} vs {}",
        turb.eddy_viscosity[mid],
        nut_inf
    );

    // Wall values: k = 0 and omega = 800 mu / (rho y_wall^2).
    let wall = channel.idx(0, 0, 0);
    assert!(turb.kinetic_energy[wall].abs() < 1e-12);
    let omega_wall = 800.0 * (channel.ny as f64).powi(2);
    assert!(
        (turb.specific_dissipation[wall] - omega_wall).abs() < 0.05 * omega_wall,
        "omega_wall = {} vs {}",
        turb.specific_dissipation[wall],
        omega_wall
    );
    assert!(turb.y_plus[wall] == 0.0 && turb.u_plus[wall] == 0.0);

    // The `FREESTREAM SURFACE` outlet is fixed to the same inflow values as
    // the inlet (`src/applybounfem.f` applies the freestream condition to
    // both; the deck lists `Nout` in that set).  The wall corner node of the
    // outlet keeps the solid-surface values.
    let solid = channel.wall();
    for &node in outlet.iter().filter(|n| !solid.contains(n)) {
        assert!(
            (turb.kinetic_energy[node] - k_inf).abs() < 1e-12,
            "outlet k = {} vs {}",
            turb.kinetic_energy[node],
            k_inf
        );
        assert!(
            (turb.specific_dissipation[node] - omega_inf).abs() < 1e-12,
            "outlet omega = {} vs {}",
            turb.specific_dissipation[node],
            omega_inf
        );
    }

    // The velocity still matches the laminar analytic solution.
    let mut peak = 0.0_f64;
    let mut mean = 0.0;
    for j in 0..channel.ny {
        let a = result.velocities[channel.idx(channel.nx / 2, j, 0)][0];
        let b = result.velocities[channel.idx(channel.nx / 2, j + 1, 0)][0];
        peak = peak.max(a).max(b);
        mean += 0.5 * (a + b) / channel.ny as f64;
    }
    assert!((peak - 1.5).abs() < 0.05, "peak {peak} vs 1.5");
    assert!((mean - 1.0).abs() < 0.05, "mean {mean} vs 1.0");

    let q = net_outflow(&channel.mesh, &result.velocities).unwrap();
    assert!(q.abs() < 1e-3, "net outflow {q:e}");

    // Y+ and U+ are defined away from the wall and finite.
    let core = channel.idx(channel.nx / 2, channel.ny / 2, 0);
    assert!(turb.y_plus[core] > 0.0 && turb.y_plus[core].is_finite());
    assert!(turb.u_plus[core] > 0.0 && turb.u_plus[core].is_finite());
}

#[test]
fn every_turbulence_model_runs_and_stays_positive() {
    let channel = Channel::new(6, 6);
    let inlet = channel.inlet();
    let outlet = channel.outlet();
    let mut freestream = inlet.clone();
    freestream.extend(&outlet);
    let wall = channel.wall();
    let input = CfdTurbulenceInput {
        freestream_velocity: 1.0,
        reference_length: 1.0,
        wall_nodes: &wall,
        freestream_nodes: &freestream,
    };
    for model in [
        CfdTurbulenceModel::KEpsilon,
        CfdTurbulenceModel::KOmega,
        CfdTurbulenceModel::Bsl,
        CfdTurbulenceModel::Sst,
    ] {
        let setup = CfdSetup {
            constraints: &[],
            thermal: None,
            turbulence: model,
            turbulence_input: Some(input),
        };
        let mut opts = options();
        opts.max_iter = 1_000;
        opts.tol = 1e-5;
        let result =
            solve_steady_advanced(&channel.mesh, &props(), &channel.bcs(), &opts, &setup).unwrap();
        let turb = result.turbulence.unwrap_or_else(|| {
            panic!("{model:?} did not produce turbulence fields");
        });
        assert!(
            turb.kinetic_energy
                .iter()
                .all(|k| k.is_finite() && *k >= 0.0)
        );
        assert!(
            turb.specific_dissipation
                .iter()
                .all(|w| w.is_finite() && *w > 0.0)
        );
        assert!(
            turb.eddy_viscosity
                .iter()
                .all(|n| n.is_finite() && *n >= 0.0)
        );
    }
}

#[test]
fn invalid_freestream_data_are_rejected() {
    let channel = Channel::new(2, 2);
    let wall = channel.wall();
    let inlet = channel.inlet();
    let input = CfdTurbulenceInput {
        freestream_velocity: 0.0,
        reference_length: 1.0,
        wall_nodes: &wall,
        freestream_nodes: &inlet,
    };
    let error = solve_steady_advanced(
        &channel.mesh,
        &props(),
        &channel.bcs(),
        &options(),
        &channel.setup(&input),
    )
    .unwrap_err();
    assert!(matches!(error, ccx_cfd::CfdError::InvalidProperty { .. }));
}

#[test]
fn explicit_periodic_turbulence_constraints_are_applied() {
    let channel = Channel::new(4, 4);
    let inlet = channel.inlet();
    let outlet = channel.outlet();
    let mut freestream = inlet.clone();
    freestream.extend(&outlet);
    let wall = channel.wall();
    let input = CfdTurbulenceInput {
        freestream_velocity: 1.0,
        reference_length: 1.0,
        wall_nodes: &wall,
        freestream_nodes: &freestream,
    };
    let (k_dep, k_master) = (channel.idx(2, 2, 0), channel.idx(1, 2, 0));
    let (w_dep, w_master) = (channel.idx(2, 3, 0), channel.idx(1, 3, 0));
    let constraints = [
        CfdConstraint {
            dependent: CfdDof::TurbulentKineticEnergy { node: k_dep },
            masters: vec![(CfdDof::TurbulentKineticEnergy { node: k_master }, 1.0)],
            offset: 0.0,
        },
        CfdConstraint {
            dependent: CfdDof::SpecificDissipation { node: w_dep },
            masters: vec![(CfdDof::SpecificDissipation { node: w_master }, 1.0)],
            offset: 0.0,
        },
    ];
    let setup = CfdSetup {
        constraints: &constraints,
        thermal: None,
        turbulence: CfdTurbulenceModel::Sst,
        turbulence_input: Some(input),
    };
    let mut opts = options();
    opts.max_iter = 1_200;
    opts.tol = 1e-5;
    let result =
        solve_steady_advanced(&channel.mesh, &props(), &channel.bcs(), &opts, &setup).unwrap();
    let turb = result.turbulence.expect("turbulence fields");
    assert!(
        (turb.kinetic_energy[k_dep] - turb.kinetic_energy[k_master]).abs() < 1e-8,
        "k constraint violated: {} vs {}",
        turb.kinetic_energy[k_dep],
        turb.kinetic_energy[k_master]
    );
    assert!(
        (turb.specific_dissipation[w_dep] - turb.specific_dissipation[w_master]).abs() < 1e-8,
        "omega constraint violated: {} vs {}",
        turb.specific_dissipation[w_dep],
        turb.specific_dissipation[w_master]
    );
}

#[test]
fn cyclic_pressure_mpcs_are_reused_for_turbulence() {
    // `src/applybounfem.f` applies the cyclic fluid pressure MPCs to the
    // turbulence conservative variables as well.
    let channel = Channel::new(4, 4);
    let inlet = channel.inlet();
    let outlet = channel.outlet();
    let mut freestream = inlet.clone();
    freestream.extend(&outlet);
    let wall = channel.wall();
    let input = CfdTurbulenceInput {
        freestream_velocity: 1.0,
        reference_length: 1.0,
        wall_nodes: &wall,
        freestream_nodes: &freestream,
    };
    let (dep, master) = (channel.idx(2, 2, 0), channel.idx(1, 2, 0));
    let constraints = [CfdConstraint {
        dependent: CfdDof::Pressure { node: dep },
        masters: vec![(CfdDof::Pressure { node: master }, 1.0)],
        offset: 0.0,
    }];
    let setup = CfdSetup {
        constraints: &constraints,
        thermal: None,
        turbulence: CfdTurbulenceModel::Sst,
        turbulence_input: Some(input),
    };
    let mut opts = options();
    opts.max_iter = 1_200;
    opts.tol = 1e-5;
    let result =
        solve_steady_advanced(&channel.mesh, &props(), &channel.bcs(), &opts, &setup).unwrap();
    let turb = result.turbulence.expect("turbulence fields");
    assert!(
        (turb.kinetic_energy[dep] - turb.kinetic_energy[master]).abs() < 1e-8,
        "pressure MPC not reused for k: {} vs {}",
        turb.kinetic_energy[dep],
        turb.kinetic_energy[master]
    );
    assert!(
        (turb.specific_dissipation[dep] - turb.specific_dissipation[master]).abs() < 1e-8,
        "pressure MPC not reused for omega: {} vs {}",
        turb.specific_dissipation[dep],
        turb.specific_dissipation[master]
    );
}
