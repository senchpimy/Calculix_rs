//! Assembly-level checks: symmetry, the dof layout, the patch test and the
//! magnetic energy.

mod common;

use ccx_em::{
    Complex, EmMesh, EmOptions, EmProperties, assemble_em, assemble_system, assemble_with_sources,
    element_fields, magnetic_energy, solve_em,
};
use ccx_model::ElementType;
use common::*;

#[test]
fn dof_layout() {
    let non_conducting = vacuum();
    assert_eq!(non_conducting.dofs_per_node(), 3);
    assert_eq!(ccx_em::em_dofs_per_node(&non_conducting), 3);
    let conducting = EmProperties {
        conductivity: 5.8e7,
        ..vacuum()
    };
    assert_eq!(conducting.dofs_per_node(), 4);
    let mesh = grid(2, 1, 1, [1.0, 1.0, 1.0]);
    assert_eq!(mesh.n_dofs(&non_conducting), 3 * mesh.n_nodes());
    assert_eq!(mesh.n_dofs(&conducting), 4 * mesh.n_nodes());
    assert_eq!(mesh.dof_index(&conducting, 5, 3), 4 * 5 + 3);
    // The permittivity is accepted but does not change the layout.
    let with_eps = EmProperties {
        permittivity: 8.854e-12,
        ..non_conducting
    };
    assert_eq!(with_eps.dofs_per_node(), 3);
}

#[test]
fn assembled_operator_is_symmetric() {
    // A distorted mesh so that no symmetry of the geometry can hide a bug.
    let mut mesh = grid(3, 2, 2, [1.0, 0.7, 0.4]);
    for (i, c) in mesh.coords.iter_mut().enumerate() {
        let w = 0.03 * ((7 * i) % 5) as f64;
        c[0] += w;
        c[1] -= 0.5 * w;
        c[2] += 0.25 * w;
    }
    for props in [
        vacuum(),
        EmProperties {
            conductivity: 1.0e3,
            ..vacuum()
        },
    ] {
        let system = assemble_system(&mesh, &props, 1.0e3).unwrap();
        let n = system.n_dofs();
        assert_eq!(system.dofs_per_node(), props.dofs_per_node());
        for i in 0..n {
            for j in 0..n {
                let a = system.get(i, j);
                let b = system.get(j, i);
                assert!(
                    (a.re - b.re).abs() <= 1e-10 * (1.0 + a.re.abs()),
                    "K not symmetric at ({i},{j}): {a:?} vs {b:?}"
                );
                assert!(
                    (a.im - b.im).abs() <= 1e-10 * (1.0 + a.im.abs()),
                    "M not symmetric at ({i},{j}): {a:?} vs {b:?}"
                );
            }
        }
        // The diagonal must be nonzero (a zero row would be singular).
        for i in 0..n {
            assert!(system.get(i, i).abs() > 0.0);
        }
        assert!(system.nnz() >= n);
        // Permutation is a bijection.
        let mut perm = system.permutation().to_vec();
        perm.sort_unstable();
        assert_eq!(perm, (0..n).collect::<Vec<_>>());
    }
}

#[test]
fn assemble_em_descriptor() {
    let mesh = grid(2, 2, 2, [1.0, 1.0, 1.0]);
    let props = vacuum();
    let (stats, rhs) = assemble_em(&mesh, &props, 0.0).unwrap();
    assert_eq!(stats[0], mesh.n_dofs(&props) as f64);
    assert_eq!(stats[1], 3.0);
    assert!(stats[2] >= stats[0]);
    assert_eq!(rhs.len(), 2 * mesh.n_dofs(&props));
    assert!(rhs.iter().all(|v| *v == 0.0));

    // Same size for the imaginary (harmonic) operator.
    let (harmonic, _) = assemble_em(&mesh, &props, 100.0).unwrap();
    assert_eq!(harmonic[0], stats[0]);
    assert_eq!(harmonic[2], stats[2]);

    // Conducting meshes carry the fourth dof.
    let conducting = EmProperties {
        conductivity: 1.0,
        ..props
    };
    let (stats, _) = assemble_em(&mesh, &conducting, 0.0).unwrap();
    assert_eq!(stats[1], 4.0);
}

#[test]
fn uniform_field_patch_test() {
    // A = (0, x, 0) is the exact solution for B = (0, 0, 1) and zero source.
    // It is reproduced exactly on any mesh (including a distorted one) once
    // the boundary values are prescribed.
    let mut mesh = grid(3, 2, 2, [1.0, 1.0, 1.0]);
    for (i, c) in mesh.coords.iter_mut().enumerate() {
        if i != 0 {
            c[0] += 0.02 * ((3 * i) % 4) as f64;
        }
    }
    let props = vacuum();
    let nx = 3;
    let ny = 2;
    let nz = 2;
    let mut bcs = Vec::new();
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                if i == 0 || j == 0 || k == 0 || i == nx || j == ny || k == nz {
                    let node = node_index(nx, ny, i, j, k);
                    let x = mesh.coords[node][0];
                    bcs.push((3 * node, 0.0));
                    bcs.push((3 * node + 1, x));
                    bcs.push((3 * node + 2, 0.0));
                }
            }
        }
    }
    let opts = EmOptions::default();
    let result = solve_em(&mesh, &props, &bcs, &opts).unwrap();
    for node in 0..mesh.n_nodes() {
        let x = mesh.coords[node][0];
        assert!((result[0].potential[3 * node + 1] - x).abs() < 1e-12 * (1.0 + x.abs()));
        assert!(result[0].potential[3 * node].abs() < 1e-12);
        assert!(result[0].potential[3 * node + 2].abs() < 1e-12);
        let b = result[0].flux_density[node];
        assert!((b[2] - 1.0).abs() < 1e-10, "B_z = {} at node {node}", b[2]);
    }
    // Energy of the uniform field: B^2/(2 mu) times the volume (computed from
    // the distorted mesh).
    let mut volume = 0.0;
    for conn in &mesh.connectivity {
        let mut coords = [[0.0f64; 3]; 8];
        for (a, &n) in conn.iter().enumerate() {
            coords[a] = mesh.coords[n];
        }
        volume += hex_volume(&coords);
    }
    let energy = magnetic_energy(&mesh, &props, &result[0].potential).unwrap();
    let exact = 1.0 / (2.0 * ccx_em::MU0) * volume;
    assert!(rel_err(energy, exact) < 1e-12, "{energy:e} vs {exact:e}");

    // The per-element fields reproduce the same uniform flux density and the
    // element centroids are inside the box.
    for f in element_fields(&mesh, &props, &result[0].potential).unwrap() {
        assert!((f.flux_density[2] - 1.0).abs() < 1e-10);
        assert!((f.magnetic_energy_density - 1.0 / (2.0 * ccx_em::MU0)).abs() < 1e-6);
        assert!(f.centroid.iter().all(|c| c.is_finite()));
        assert_eq!(f.electric_field, [0.0; 3]);
    }
}

#[test]
fn sources_add_linearly() {
    // Two identical sources in a linear problem: the field must double.
    let mesh = grid(2, 1, 1, [1.0, 0.5, 0.5]);
    let props = vacuum();
    // Flux confinement (A = 0 on the outer boundary) fixes the gauge and is
    // satisfied by the source field of an interior element.
    let mut bcs = Vec::new();
    for k in 0..=1 {
        for j in 0..=1 {
            for i in 0..=2 {
                if i == 0 || j == 0 || k == 0 || i == 2 || j == 1 || k == 1 {
                    let node = node_index(2, 1, i, j, k);
                    for c in 0..3 {
                        bcs.push((3 * node + c, 0.0));
                    }
                }
            }
        }
    }
    let source = |density: [f64; 3]| {
        vec![ccx_em::EmCurrentSource {
            element: 1,
            density,
        }]
    };
    let opts = EmOptions::default();
    let one = ccx_em::solve_em_with_sources(&mesh, &props, &bcs, &source([1.0, 0.0, 0.0]), &opts)
        .unwrap();
    let two = ccx_em::solve_em_with_sources(&mesh, &props, &bcs, &source([2.0, 0.0, 0.0]), &opts)
        .unwrap();
    for node in 0..mesh.n_nodes() {
        for c in 0..3 {
            let a = one[0].potential[3 * node + c];
            let b = two[0].potential[3 * node + c];
            assert!(
                (b - 2.0 * a).abs() < 1e-10,
                "linearity broken at node {node} dof {c}: {a} vs {b}"
            );
        }
    }
    let _ = assemble_with_sources;
    let _ = Complex::ZERO;
    let _: Option<EmMesh> = None;
    let _ = ElementType::C3D8;
}
