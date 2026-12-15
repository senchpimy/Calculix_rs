//! Integration tests for the membrane elements.
//!
//! The decks `test/membrane1.inp`, `membrane2.inp` and `membrane3.inp` are
//! geometrically nonlinear (`*STEP,NLGEOM`) transverse-load problems on
//! flat membranes; their `.dat.ref` files are empty, so no linear membrane
//! reference value can be reproduced from them. The tests below use
//! hand-built biaxial-traction and patch models with closed-form answers.

mod common;

use ccx_elements2::{
    ElemError, MembraneContext, MembraneKind, membrane_edge_load, membrane_mass, membrane_results,
    membrane_stiffness,
};
use ccx_model::ElementType;
use common::{component_mass, matrix_rank, matvec, rel_err, solve, steel};

fn etype(name: &str) -> ElementType {
    ElementType::Unsupported(name.to_string())
}

fn kind_name(kind: MembraneKind) -> &'static str {
    match kind {
        MembraneKind::M3d3 => "M3D3",
        MembraneKind::M3d4 => "M3D4",
        MembraneKind::M3d4R => "M3D4R",
        MembraneKind::M3d6 => "M3D6",
        MembraneKind::M3d8 => "M3D8",
        MembraneKind::M3d8R => "M3D8R",
    }
}

fn square4() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
}

fn square8() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]
}

// ---------------------------------------------------------------------------
// Uniform-strain patch test (all element variants)
// ---------------------------------------------------------------------------

#[test]
fn membrane_uniform_strain_patch() {
    let material = steel();
    let (e, nu) = (210_000.0_f64, 0.3_f64);
    let sigma = 50.0_f64;
    let t = 0.02_f64;
    let eps = sigma * (1.0 - nu) / e;
    let gamma = 4.0e-6_f64;

    for (kind, coords) in [
        (MembraneKind::M3d4, square4()),
        (MembraneKind::M3d4R, square4()),
        (MembraneKind::M3d8, square8()),
        (MembraneKind::M3d8R, square8()),
    ] {
        let nnode = coords.len();
        let ctx = MembraneContext {
            etype: etype(kind_name(kind)),
            coords: &coords,
            material: &material,
            thickness: t,
        };
        // u_x = eps*x + gamma/2*y, u_y = eps*y + gamma/2*x: a uniform
        // biaxial strain eps and engineering shear gamma.
        let mut u = vec![0.0; 3 * nnode];
        for (a, x) in coords.iter().enumerate() {
            u[3 * a] = eps * x[0] + 0.5 * gamma * x[1];
            u[3 * a + 1] = eps * x[1] + 0.5 * gamma * x[0];
        }
        for ip in membrane_results(&ctx, &u).unwrap() {
            assert!((ip.strain[0] - eps).abs() < 1e-12, "{kind:?} exx");
            assert!((ip.strain[1] - eps).abs() < 1e-12, "{kind:?} eyy");
            assert!((ip.strain[3] - gamma).abs() < 1e-12, "{kind:?} gxy");
            assert!(ip.stress[2].abs() < 1e-9, "{kind:?} szz");
            // Plane-stress material on the exact uniform strain.
            let sxx = e / (1.0 - nu * nu) * (eps + nu * eps);
            let sxy = e / (2.0 * (1.0 + nu)) * gamma;
            assert!((ip.stress[0] - sxx).abs() < 1e-7, "{kind:?} sxx");
            assert!((ip.stress[1] - sxx).abs() < 1e-7, "{kind:?} syy");
            assert!((ip.stress[3] - sxy).abs() < 1e-9, "{kind:?} sxy");
        }
    }
}

// ---------------------------------------------------------------------------
// Biaxial traction patch test
// ---------------------------------------------------------------------------

#[test]
fn membrane_biaxial_traction_patch() {
    let material = steel();
    let (e, nu) = (210_000.0_f64, 0.3_f64);
    let sigma = 50.0_f64;
    let t = 0.02_f64;
    let eps = sigma * (1.0 - nu) / e;

    for (kind, coords) in [
        (MembraneKind::M3d4, square4()),
        (MembraneKind::M3d8, square8()),
    ] {
        let nnode = coords.len();
        let ctx = MembraneContext {
            etype: etype(kind_name(kind)),
            coords: &coords,
            material: &material,
            thickness: t,
        };
        let k = membrane_stiffness(&ctx).unwrap();
        let n = 3 * nnode;
        // Outward biaxial traction sigma on the four edges: pressure is
        // positive inwards, hence p = -sigma.
        let mut f = vec![0.0; n];
        for edge in 1..=4u8 {
            let fe = membrane_edge_load(&ctx, edge, -sigma).unwrap();
            for i in 0..n {
                f[i] += fe[i];
            }
        }
        // Remove the in-plane rigid-body modes and the transverse
        // translation (a flat membrane has no bending stiffness, so all
        // out-of-plane dofs are zero-energy).
        let mut kc = k.clone();
        let mut fc = f.clone();
        let mut fixed: Vec<usize> = (0..nnode).map(|a| 3 * a + 2).collect();
        fixed.extend([0usize, 1, 4]);
        for dof in fixed {
            for j in 0..n {
                kc[dof * n + j] = 0.0;
                kc[j * n + dof] = 0.0;
            }
            kc[dof * n + dof] = 1.0;
            fc[dof] = 0.0;
        }
        let u = solve(&kc, &fc, n);

        // Exact uniform strain state.
        for a in 0..nnode {
            let x = coords[a];
            assert!((u[3 * a] - eps * x[0]).abs() < 1e-12, "{kind:?} ux");
            assert!((u[3 * a + 1] - eps * x[1]).abs() < 1e-12, "{kind:?} uy");
            assert!(u[3 * a + 2].abs() < 1e-12, "{kind:?} uz");
        }
        for ip in membrane_results(&ctx, &u).unwrap() {
            assert!((ip.stress[0] - sigma).abs() < 1e-8);
            assert!((ip.stress[1] - sigma).abs() < 1e-8);
            assert!(ip.stress[2].abs() < 1e-10);
            assert!(ip.stress[3].abs() < 1e-10);
            assert!(ip.stress[4].abs() < 1e-10);
            assert!(ip.stress[5].abs() < 1e-10);
            assert!((ip.strain[0] - eps).abs() < 1e-12);
            assert!((ip.strain[1] - eps).abs() < 1e-12);
            assert!(ip.strain[3].abs() < 1e-12);
        }

        // Total applied force on the right edge is sigma*t*L.
        let fe = membrane_edge_load(&ctx, 2, -sigma).unwrap();
        let sum: f64 = (0..nnode).map(|a| fe[3 * a]).sum();
        assert!(rel_err(sum, sigma * t * 1.0) < 1e-12, "{kind:?} edge force");
    }
}

// ---------------------------------------------------------------------------
// Rigid-body modes, symmetry and row sums
// ---------------------------------------------------------------------------

fn rotate(coords: &[[f64; 3]], ax: f64, ay: f64) -> Vec<[f64; 3]> {
    let (ca, sa) = (ax.cos(), ax.sin());
    let (cb, sb) = (ay.cos(), ay.sin());
    coords
        .iter()
        .map(|p| {
            // Rx(ax) * Ry(ay) * p
            let (x, y, z) = (p[0], p[1], p[2]);
            let x1 = cb * x + sb * z;
            let y1 = y;
            let z1 = -sb * x + cb * z;
            [x1, ca * y1 - sa * z1, sa * y1 + ca * z1]
        })
        .collect()
}

#[test]
fn membrane_rigid_modes_and_symmetry() {
    let material = steel();
    for (kind, base) in [
        (MembraneKind::M3d4, square4()),
        (MembraneKind::M3d8, square8()),
    ] {
        for coords in [base.clone(), rotate(&base, 0.4, -0.7)] {
            let nnode = coords.len();
            let ctx = MembraneContext {
                etype: etype(kind_name(kind)),
                coords: &coords,
                material: &material,
                thickness: 0.1,
            };
            let k = membrane_stiffness(&ctx).unwrap();
            let n = 3 * nnode;
            // Symmetry.
            for i in 0..n {
                for j in 0..n {
                    let scale = k[i * n + i].abs().max(k[j * n + j].abs()).max(1.0);
                    assert!(
                        (k[i * n + j] - k[j * n + i]).abs() < 1e-9 * scale,
                        "{kind:?} K not symmetric at ({i},{j})"
                    );
                }
            }
            // Centroid.
            let mut c = [0.0; 3];
            for x in &coords {
                for i in 0..3 {
                    c[i] += x[i] / nnode as f64;
                }
            }
            // Three translations and three rotations about the centroid.
            let mut modes: Vec<Vec<f64>> = Vec::new();
            for comp in 0..3 {
                let mut u = vec![0.0; n];
                for a in 0..nnode {
                    u[3 * a + comp] = 1.0;
                }
                modes.push(u);
            }
            for w in 0..3 {
                let omega = match w {
                    0 => [1.0, 0.0, 0.0],
                    1 => [0.0, 1.0, 0.0],
                    _ => [0.0, 0.0, 1.0],
                };
                let mut u = vec![0.0; n];
                for a in 0..nnode {
                    let r = [
                        coords[a][0] - c[0],
                        coords[a][1] - c[1],
                        coords[a][2] - c[2],
                    ];
                    let rot = [
                        omega[1] * r[2] - omega[2] * r[1],
                        omega[2] * r[0] - omega[0] * r[2],
                        omega[0] * r[1] - omega[1] * r[0],
                    ];
                    for i in 0..3 {
                        u[3 * a + i] = rot[i];
                    }
                }
                modes.push(u);
            }
            let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            for (m, u) in modes.iter().enumerate() {
                let ku = matvec(&k, u, n);
                for (i, v) in ku.iter().enumerate() {
                    assert!(
                        v.abs() < 1e-9 * scale,
                        "{kind:?} mode {m} dof {i}: K u = {v}"
                    );
                }
            }
            // Row sums vanish (a rigid translation is load free).
            for i in 0..n {
                let s: f64 = (0..n).map(|j| k[i * n + j]).sum();
                assert!(s.abs() < 1e-9 * scale, "{kind:?} row sum {i} = {s}");
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Reduced-integration hourglass control (in-plane modes only)
// ---------------------------------------------------------------------------

#[test]
fn membrane_reduced_hourglass_rank() {
    let material = steel();
    let t = 0.1;
    // M3D4R: rank 3 without control, 5 with the two in-plane hourglass
    // modes.  M3D8R: rank 12 without, 13 with its single mode.  The whole
    // transverse subspace remains zero-energy (no bending stiffness), so
    // the nullity is 3 + nnode for both.
    for (kind, coords, expected_rank) in [
        (MembraneKind::M3d4R, square4(), 5),
        (MembraneKind::M3d8R, square8(), 13),
    ] {
        let nnode = coords.len();
        let ctx = MembraneContext {
            etype: etype(kind_name(kind)),
            coords: &coords,
            material: &material,
            thickness: t,
        };
        let k = membrane_stiffness(&ctx).unwrap();
        let n = 3 * nnode;
        assert_eq!(matrix_rank(&k, n), expected_rank, "{kind:?} rank");

        // An in-plane hourglass pattern must carry positive energy.
        let mut u = vec![0.0; n];
        for a in 0..nnode {
            u[3 * a] = if a % 2 == 0 { 1.0 } else { -1.0 };
        }
        let ku = matvec(&k, &u, n);
        let energy: f64 = u.iter().zip(&ku).map(|(a, b)| a * b).sum();
        assert!(energy > 1e-8, "{kind:?} hourglass energy {energy}");

        // A transverse (checkerboard) displacement stays free.
        let mut w = vec![0.0; n];
        for a in 0..nnode {
            w[3 * a + 2] = if a % 2 == 0 { 1.0 } else { -1.0 };
        }
        let kw = matvec(&k, &w, n);
        let energy: f64 = w.iter().zip(&kw).map(|(a, b)| a * b).sum();
        assert!(
            energy.abs() < 1e-9 * k.iter().fold(0.0_f64, |s, v| s.max(v.abs())),
            "{kind:?} transverse energy {energy}"
        );
    }
}

// ---------------------------------------------------------------------------
// Mass
// ---------------------------------------------------------------------------

#[test]
fn membrane_mass_total() {
    let material = steel();
    let rho = material.density.unwrap();
    let t = 0.02;
    let expected = rho * t * 1.0;
    for (kind, coords) in [
        (MembraneKind::M3d4, square4()),
        (MembraneKind::M3d4R, square4()),
        (MembraneKind::M3d8, square8()),
        (MembraneKind::M3d8R, square8()),
    ] {
        let ctx = MembraneContext {
            etype: etype(kind_name(kind)),
            coords: &coords,
            material: &material,
            thickness: t,
        };
        let m = membrane_mass(&ctx).unwrap();
        assert!(rel_err(component_mass(&m, coords.len(), 3, 0), expected) < 1e-11);
        assert!(rel_err(component_mass(&m, coords.len(), 3, 1), expected) < 1e-11);
        assert!(rel_err(component_mass(&m, coords.len(), 3, 2), expected) < 1e-11);
    }
}

// ---------------------------------------------------------------------------
// Edge loads: normals and resultant
// ---------------------------------------------------------------------------

#[test]
fn membrane_edge_loads() {
    let material = steel();
    let coords = square4();
    let t = 0.02;
    let p = 300.0;
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &coords,
        material: &material,
        thickness: t,
    };
    let sum = |f: &[f64], comp: usize| -> f64 { (0..coords.len()).map(|a| f[3 * a + comp]).sum() };
    // Edge 1 (bottom, y = 0): inward +y.
    let f = membrane_edge_load(&ctx, 1, p).unwrap();
    assert!(rel_err(sum(&f, 1), p * t * 1.0) < 1e-12);
    assert!(sum(&f, 0).abs() < 1e-12);
    // Edge 2 (right, x = 1): inward -x.
    let f = membrane_edge_load(&ctx, 2, p).unwrap();
    assert!(rel_err(sum(&f, 0), -p * t * 1.0) < 1e-12);
    // Edge 3 (top): inward -y.
    let f = membrane_edge_load(&ctx, 3, p).unwrap();
    assert!(rel_err(sum(&f, 1), -p * t * 1.0) < 1e-12);
    // Edge 4 (left): inward +x.
    let f = membrane_edge_load(&ctx, 4, p).unwrap();
    assert!(rel_err(sum(&f, 0), p * t * 1.0) < 1e-12);
    // The out-of-plane component is always zero (no bending / pressure
    // normal to the membrane).
    for f in [
        membrane_edge_load(&ctx, 1, p).unwrap(),
        membrane_edge_load(&ctx, 2, p).unwrap(),
        membrane_edge_load(&ctx, 3, p).unwrap(),
        membrane_edge_load(&ctx, 4, p).unwrap(),
    ] {
        assert!(sum(&f, 2).abs() < 1e-12);
    }
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn membrane_errors() {
    let material = steel();
    let coords = square4();
    for t in [0.0, -0.02] {
        let ctx = MembraneContext {
            etype: etype("M3D4"),
            coords: &coords,
            material: &material,
            thickness: t,
        };
        assert!(matches!(
            membrane_stiffness(&ctx),
            Err(ElemError::InvalidThickness { .. })
        ));
        assert!(matches!(
            membrane_mass(&ctx),
            Err(ElemError::InvalidThickness { .. })
        ));
    }
    // Missing material.
    let mut no_elastic = steel();
    no_elastic.elastic = None;
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &coords,
        material: &no_elastic,
        thickness: 0.1,
    };
    assert!(matches!(membrane_stiffness(&ctx), Err(ElemError::Fem(_))));
    // Bad node count and unsupported type.
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &coords[..3],
        material: &material,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_stiffness(&ctx),
        Err(ElemError::NodeCount { .. })
    ));
    let ctx = MembraneContext {
        etype: etype("M3D9"),
        coords: &coords,
        material: &material,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_stiffness(&ctx),
        Err(ElemError::Unsupported { .. })
    ));
    // Degenerate (collinear) element.
    let flat = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &flat,
        material: &material,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_stiffness(&ctx),
        Err(ElemError::Degenerate(_)) | Err(ElemError::BadJacobian { .. })
    ));
    // Non-planar quadratic element.
    let mut warped = square8();
    warped[4][2] = 0.05;
    let ctx = MembraneContext {
        etype: etype("M3D8"),
        coords: &warped,
        material: &material,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_stiffness(&ctx),
        Err(ElemError::NonPlanarMembrane { .. })
    ));
    // Bad edge and displacement length.
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &coords,
        material: &material,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_edge_load(&ctx, 5, 1.0),
        Err(ElemError::BadEdge { .. })
    ));
    assert!(matches!(
        membrane_results(&ctx, &[0.0; 4]),
        Err(ElemError::DisplacementLength { .. })
    ));
    // Negative density.
    let mut bad_rho = steel();
    bad_rho.density = Some(-1.0);
    let ctx = MembraneContext {
        etype: etype("M3D4"),
        coords: &coords,
        material: &bad_rho,
        thickness: 0.1,
    };
    assert!(matches!(
        membrane_mass(&ctx),
        Err(ElemError::InvalidDensity { .. })
    ));
}
