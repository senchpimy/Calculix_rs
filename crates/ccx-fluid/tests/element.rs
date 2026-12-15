//! Element-level tests for the `F3D8` Stokes/Oseen brick.

use ccx_fluid::{
    FluidContext, FluidError, fluid_dofs_per_node, mass_matrix, oseen_stiffness, stokes_stiffness,
};
use ccx_model::ElementType;

fn unit_cube() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn ctx<'a>(coords: &'a [[f64; 3]], etype: ElementType) -> FluidContext<'a> {
    FluidContext { etype, coords }
}

fn f3d8() -> ElementType {
    ElementType::Unsupported("F3D8".into())
}

#[test]
fn dofs_are_four() {
    assert_eq!(fluid_dofs_per_node(), 4);
}

#[test]
fn stiffness_is_symmetric() {
    let coords = unit_cube();
    let k = stokes_stiffness(&ctx(&coords, f3d8()), 1.0).unwrap();
    let n = 8 * 4;
    assert_eq!(k.len(), n * n);
    for i in 0..n {
        for j in 0..n {
            assert!(
                (k[i * n + j] - k[j * n + i]).abs() < 1e-11,
                "K[{i}][{j}] != K[{j}][{i}]"
            );
        }
    }
}

#[test]
fn constant_pressure_is_in_the_kernel_of_an_assembled_patch() {
    // A single element has a free boundary, so its weak continuity row
    // contains the boundary pressure flux.  Constant pressure is in the
    // kernel of the *assembled interior* equations, which is the discrete
    // mass-conservation statement.  Use a 2x2x2 patch and check the
    // velocity rows of the interior nodes.
    let nx = 2;
    let ny = 2;
    let nz = 2;
    let idx = |i: usize, j: usize, k: usize| (k * (ny + 1) + j) * (nx + 1) + i;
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
    let nnode = coords.len();
    let ndof = 4 * nnode;
    let mut k = vec![0.0; ndof * ndof];
    for e in &elems {
        let ec: Vec<[f64; 3]> = e.iter().map(|&n| coords[n]).collect();
        let ke = stokes_stiffness(&ctx(&ec, f3d8()), 1.0).unwrap();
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
    }
    let mut p = vec![0.0; ndof];
    for a in 0..nnode {
        p[a * 4 + 3] = 1.0;
    }
    let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    for kk in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                if i == 0 || i == nx || j == 0 || j == ny || kk == 0 || kk == nz {
                    continue;
                }
                let node = idx(i, j, kk);
                for c in 0..3 {
                    let row = node * 4 + c;
                    let s: f64 = (0..ndof).map(|j| k[row * ndof + j] * p[j]).sum();
                    assert!(s.abs() < 1e-10 * scale, "row {row}: K*p = {s}");
                }
            }
        }
    }
}

#[test]
fn uniform_translation_is_in_the_velocity_kernel() {
    let coords = unit_cube();
    let k = stokes_stiffness(&ctx(&coords, f3d8()), 2.5).unwrap();
    let n = 8 * 4;
    let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    for c in 0..3 {
        let mut u = vec![0.0; n];
        for a in 0..8 {
            u[a * 4 + c] = 1.0;
        }
        for i in 0..n {
            let s: f64 = (0..n).map(|j| k[i * n + j] * u[j]).sum();
            assert!(s.abs() < 1e-10 * scale, "component {c}, row {i}: {s}");
        }
    }
}

#[test]
fn mass_matrix_totals_the_volume() {
    let coords = unit_cube();
    let m = mass_matrix(&ctx(&coords, f3d8()), 2.0).unwrap();
    let n = 32;
    let mut total_xx = 0.0;
    let mut total_yy = 0.0;
    let mut total_zz = 0.0;
    for a in 0..8 {
        for b in 0..8 {
            total_xx += m[(a * 4) * n + b * 4];
            total_yy += m[(a * 4 + 1) * n + b * 4 + 1];
            total_zz += m[(a * 4 + 2) * n + b * 4 + 2];
        }
    }
    assert!((total_xx - 2.0).abs() < 1e-12);
    assert!((total_yy - 2.0).abs() < 1e-12);
    assert!((total_zz - 2.0).abs() < 1e-12);
    // Pressure block is zero.
    for a in 0..8 {
        for b in 0..8 {
            assert_eq!(m[(a * 4 + 3) * n + b * 4 + 3], 0.0);
        }
    }
}

#[test]
fn reduced_and_full_bricks_have_the_same_interface() {
    let coords = unit_cube();
    let full = stokes_stiffness(&ctx(&coords, f3d8()), 1.0).unwrap();
    let reduced =
        stokes_stiffness(&ctx(&coords, ElementType::Unsupported("F3D8R".into())), 1.0).unwrap();
    assert_eq!(full.len(), reduced.len());
    // The reduced rule is not identical, but both are symmetric and have the
    // same constant-pressure null space.
    let n = 32;
    for i in 0..n {
        for j in 0..n {
            assert!((reduced[i * n + j] - reduced[j * n + i]).abs() < 1e-11);
        }
    }
}

#[test]
fn oseen_adds_convection_and_is_asymmetric_for_shear() {
    let coords = unit_cube();
    let mut velocity = vec![[0.0; 3]; 8];
    for v in &mut velocity {
        v[0] = 1.0;
    }
    let k = oseen_stiffness(&ctx(&coords, f3d8()), 1.0, 1.0, &velocity).unwrap();
    let n = 32;
    let mut asym = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            asym = asym.max((k[i * n + j] - k[j * n + i]).abs());
        }
    }
    assert!(asym > 1e-8, "the Oseen matrix should not be symmetric");
    // For uniform convection the velocity kernel still contains a uniform
    // translation in the convection direction.
    let mut u = vec![0.0; n];
    for a in 0..8 {
        u[a * 4] = 1.0;
    }
    let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    for i in 0..n {
        let s: f64 = (0..n).map(|j| k[i * n + j] * u[j]).sum();
        assert!(s.abs() < 1e-10 * scale, "row {i}: {s}");
    }
}

#[test]
fn invalid_inputs_are_reported() {
    let coords = unit_cube();
    assert!(matches!(
        stokes_stiffness(&ctx(&coords, ElementType::C3D4), 1.0),
        Err(FluidError::Unsupported(_))
    ));
    assert!(matches!(
        stokes_stiffness(&ctx(&coords, f3d8()), 0.0),
        Err(FluidError::InvalidViscosity { .. })
    ));
    assert!(matches!(
        mass_matrix(&ctx(&coords, f3d8()), -1.0),
        Err(FluidError::InvalidDensity { .. })
    ));
    let short = vec![[0.0, 0.0, 0.0]; 2];
    assert!(matches!(
        stokes_stiffness(&ctx(&short, f3d8()), 1.0),
        Err(FluidError::NodeCount { .. })
    ));
    // Degenerate (flat) brick.
    let flat = vec![[0.0, 0.0, 0.0]; 8];
    assert!(matches!(
        stokes_stiffness(&ctx(&flat, f3d8()), 1.0),
        Err(FluidError::BadJacobian { .. })
    ));
}
