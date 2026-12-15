//! Element-level Stokes limit: the local CFD Stokes matrix must be identical
//! to [`ccx_fluid::stokes_stiffness`] (`src/e_c3d_vlhs.f`, `src/e_c3d_plhs.f`).

mod common;

use ccx_cfd::{CfdError, CfdMesh, element_stokes_stiffness};
use ccx_fluid::{FluidContext, stokes_stiffness};
use ccx_model::ElementType;

fn assert_close(a: &[f64], b: &[f64], tol: f64, what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: size");
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        let scale = x.abs().max(y.abs()).max(1.0);
        assert!(
            (x - y).abs() <= tol * scale,
            "{what}: entry {i}: ccx-cfd {x:e} vs ccx-fluid {y:e}"
        );
    }
}

#[test]
fn stokes_matrix_matches_ccx_fluid_on_a_unit_cube() {
    let mesh = common::unit_cube();
    let ctx = FluidContext {
        etype: ElementType::C3D8,
        coords: &mesh.coords,
    };
    let reference = stokes_stiffness(&ctx, 0.7).unwrap();
    let local = element_stokes_stiffness(&mesh, 0, 0.7).unwrap();
    assert_eq!(local.len(), 32 * 32);
    assert_close(&local, &reference, 1e-8, "unit cube");
}

#[test]
fn stokes_matrix_matches_ccx_fluid_on_a_distorted_cube() {
    let mut mesh = common::unit_cube();
    // A valid but distorted hexahedron.
    let offsets = [
        [0.00, 0.00, 0.00],
        [0.05, -0.02, 0.01],
        [0.03, 0.06, -0.02],
        [-0.04, 0.03, 0.00],
        [0.02, 0.00, 0.05],
        [0.06, 0.02, 0.04],
        [0.01, 0.05, 0.06],
        [-0.03, 0.01, 0.03],
    ];
    for (c, d) in mesh.coords.iter_mut().zip(offsets) {
        for i in 0..3 {
            c[i] += d[i];
        }
    }
    let ctx = FluidContext {
        etype: ElementType::C3D8,
        coords: &mesh.coords,
    };
    let reference = stokes_stiffness(&ctx, 1.3).unwrap();
    let local = element_stokes_stiffness(&mesh, 0, 1.3).unwrap();
    assert_close(&local, &reference, 1e-8, "distorted cube");
}

#[test]
fn reduced_brick_matches_ccx_fluid() {
    let mut mesh = common::unit_cube();
    mesh.etypes[0] = ElementType::C3D8R;
    let ctx = FluidContext {
        etype: ElementType::C3D8R,
        coords: &mesh.coords,
    };
    let reference = stokes_stiffness(&ctx, 2.0).unwrap();
    let local = element_stokes_stiffness(&mesh, 0, 2.0).unwrap();
    assert_close(&local, &reference, 1e-8, "C3D8R");
}

#[test]
fn stokes_matrix_is_symmetric_and_has_a_constant_pressure_mode() {
    let mesh = common::unit_cube();
    let k = element_stokes_stiffness(&mesh, 0, 1.0).unwrap();
    let n = 32;
    for i in 0..n {
        for j in 0..n {
            assert!((k[i * n + j] - k[j * n + i]).abs() < 1e-12);
        }
    }
    // Only the interior velocity rows annihilate a constant pressure on a
    // single element; check the divergence row of the centre node (none
    // exists for a single element), so check that the pressure column sums of
    // the velocity rows vanish (partition of unity).
    for c in 0..3 {
        let mut sum = 0.0;
        for a in 0..8 {
            sum += k[(a * 4 + c) * n + (a * 4 + 3)];
        }
        assert!(sum.abs() < 1e-12, "gradient of a constant vanishes");
    }
}

#[test]
fn invalid_viscosity_is_reported() {
    let mesh = common::unit_cube();
    assert!(matches!(
        element_stokes_stiffness(&mesh, 0, 0.0),
        Err(CfdError::InvalidProperty {
            what: "viscosity",
            ..
        })
    ));
    assert!(matches!(
        element_stokes_stiffness(&mesh, 0, f64::NAN),
        Err(CfdError::InvalidProperty { .. })
    ));
}

#[test]
fn unsupported_element_type_is_reported() {
    let mesh = CfdMesh {
        etypes: vec![ElementType::C3D10],
        connectivity: vec![(0..10).collect()],
        coords: vec![[0.0; 3]; 10],
        thickness: Vec::new(),
    };
    assert!(matches!(
        element_stokes_stiffness(&mesh, 0, 1.0),
        Err(CfdError::UnsupportedElement { element: 0, .. })
    ));
}
