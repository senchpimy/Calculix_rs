//! Coupled temperature–displacement elementary tests
//! (`../src/couptempdisps.f`, `../src/materialdata_me.f`, `../src/e_c3d.f`).
//!
//! The thermoelastic load `f_th = integral B^T D eps_th dV` is checked
//! against the exact free-expansion field of `ccx-fem` (`K u = f_th`), the
//! restrained stress of the reference decks (`thermomech.inp` uses
//! `E = 210000`, `nu = 0.3`, `alpha = 25e-6`, a prescribed temperature of
//! `500` on `Nt1000`), and the tangent matrix against finite differences.

use ccx_fem::{ElementContext, element_results, element_stiffness};
use ccx_model::{Elastic, ElasticType, ElementType, Material};
use ccx_thermal::{
    CoupledContext, ThermalError, thermal_expansion_coupling, thermal_expansion_vector,
};

fn solve(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let w = n + 1;
    let mut m = vec![0.0; n * w];
    for i in 0..n {
        m[i * w..i * w + n].copy_from_slice(&a[i * n..i * n + n]);
        m[i * w + n] = b[i];
    }
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if m[r * w + col].abs() > m[piv * w + col].abs() {
                piv = r;
            }
        }
        assert!(
            m[piv * w + col].abs() > 1e-13,
            "singular reduced system at column {col}"
        );
        if piv != col {
            for j in 0..=n {
                m.swap(col * w + j, piv * w + j);
            }
        }
        let p = m[col * w + col];
        for j in col..=n {
            m[col * w + j] /= p;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = m[r * w + col];
            if f != 0.0 {
                for j in col..=n {
                    m[r * w + j] -= f * m[col * w + j];
                }
            }
        }
    }
    (0..n).map(|i| m[i * w + n]).collect()
}

fn assert_close(got: f64, want: f64, tol: f64, what: &str) {
    let scale = got.abs().max(want.abs()).max(1.0);
    assert!(
        (got - want).abs() <= tol * scale,
        "{what}: got {got:.15e}, want {want:.15e} (|diff| = {:.3e} > {:.3e})",
        (got - want).abs(),
        tol * scale
    );
}

fn material(e: f64, nu: f64, alpha: f64) -> Material {
    Material {
        name: "EL".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young: e,
            poisson: nu,
            table: Vec::new(),
        }),
        expansion: Some(alpha),
        ..Material::default()
    }
}

/// Solve `K u = f` of `ccx-fem` with the listed mechanical dofs fixed to 0
/// and return the full displacement vector.
fn fem_solve(
    etype: &ElementType,
    coords: &[[f64; 3]],
    material: &Material,
    thickness: f64,
    f: &[f64],
    fixed: &[usize],
) -> Vec<f64> {
    let ctx = ElementContext {
        etype: etype.clone(),
        coords,
        material,
        thickness,
        orientation: None,
    };
    let n = f.len();
    let k = element_stiffness(&ctx).unwrap();
    let free: Vec<usize> = (0..n).filter(|i| !fixed.contains(i)).collect();
    let m = free.len();
    let mut a = vec![0.0; m * m];
    let mut b = vec![0.0; m];
    for (r, &i) in free.iter().enumerate() {
        b[r] = f[i];
        for (c, &j) in free.iter().enumerate() {
            a[r * m + c] = k[i * n + j];
        }
    }
    let x = solve(&a, &b, m);
    let mut u = vec![0.0; n];
    for (r, &i) in free.iter().enumerate() {
        u[i] = x[r];
    }
    u
}

fn hex8() -> Vec<[f64; 3]> {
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

fn quad4() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
}

fn matvec(m: &[f64], v: &[f64], n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| (0..n).map(|j| m[i * n + j] * v[j]).sum())
        .collect()
}

#[test]
fn free_expansion_of_a_cube_matches_the_exact_field() {
    let (e, nu, alpha) = (210_000.0, 0.3, 1.0e-5);
    let dtemp = 100.0;
    let m = material(e, nu, alpha);
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);
    let t0 = [0.0; 8];
    let t1 = [dtemp; 8];
    let f = thermal_expansion_vector(&ctx, &t0, &t1).unwrap();
    assert_eq!(f.len(), 24);

    // Sum of the x-loads on the x = 1 face (nodes 1, 2, 5, 6): sigma_th * A
    // with sigma_th = E alpha dT / (1 - 2 nu).
    let total_x: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    let sigma_th = e * alpha * dtemp / (1.0 - 2.0 * nu);
    assert_close(total_x, sigma_th, 1e-10, "x-face thermal load");
    // The face at x = 0 carries the opposite load.
    let total_x0: f64 = [0usize, 3, 4, 7].iter().map(|&a| f[a * 3]).sum();
    assert_close(total_x0, -sigma_th, 1e-10, "x = 0 face thermal load");
    // No net force in any direction.
    for i in 0..3 {
        let sum: f64 = (0..8).map(|a| f[a * 3 + i]).sum();
        assert_close(sum, 0.0, 1e-10, "net thermal load");
    }

    // Solve K u = f with the six rigid-body modes removed and check the
    // exact free-expansion field u = alpha dT (x - x_0):
    //   node 0: ux = uy = uz = 0;  node 1: uy = uz = 0;  node 3: uz = 0.
    let fixed = [0usize, 1, 2, 4, 5, 11];
    let u = fem_solve(&ElementType::C3D8, &coords, &m, 1.0, &f, &fixed);
    for (a, x) in coords.iter().enumerate() {
        for i in 0..3 {
            assert_close(
                u[a * 3 + i],
                alpha * dtemp * (x[i] - coords[0][i]),
                1e-10,
                "free expansion displacement",
            );
        }
    }
    // K u = f also holds on the supported rows: zero stress everywhere.
    let k = element_stiffness(&ElementContext {
        etype: ElementType::C3D8,
        coords: &coords,
        material: &m,
        thickness: 1.0,
        orientation: None,
    })
    .unwrap();
    let ku = matvec(&k, &u, 24);
    for i in 0..24 {
        assert_close(ku[i], f[i], 1e-9, "K u - f_th");
    }
    // Total strain = alpha dT I; `ccx_fem::element_results` returns
    // D * eps_total (the physical stress is zero because the thermal load
    // cancels D * eps_th).
    let results = element_results(
        &ElementContext {
            etype: ElementType::C3D8,
            coords: &coords,
            material: &m,
            thickness: 1.0,
            orientation: None,
        },
        &u,
    )
    .unwrap();
    for point in &results {
        for i in 0..3 {
            assert_close(point.strain[i], alpha * dtemp, 1e-10, "free strain");
            assert_close(point.stress[i], sigma_th, 1e-9, "D eps_total");
        }
        assert!(
            point.stress[3..6].iter().all(|v| v.abs() < 1e-9),
            "free shear stress: {:?}",
            &point.stress[3..6]
        );
    }
}

#[test]
fn restrained_cube_thermal_load() {
    // Fully restrained cube: the reaction holding u = 0 is -f_th and equals
    // the uniform stress -E alpha dT / (1 - 2 nu) = -525.
    let (e, nu, alpha) = (210_000.0, 0.3, 1.0e-5);
    let m = material(e, nu, alpha);
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);
    let f = thermal_expansion_vector(&ctx, &[0.0; 8], &[100.0; 8]).unwrap();
    let sigma = e * alpha * 100.0 / (1.0 - 2.0 * nu);
    let reaction_x0: f64 = [0usize, 3, 4, 7].iter().map(|&a| -f[a * 3]).sum();
    assert_close(reaction_x0 / 1.0, sigma, 1e-10, "restrained stress");
    // T1 = T0: no thermal load at all.
    let zero = thermal_expansion_vector(&ctx, &[50.0; 8], &[50.0; 8]).unwrap();
    assert!(zero.iter().all(|v| v.abs() < 1e-12));
}

#[test]
fn thermomech_deck_material_expansion() {
    // `thermomech.inp`: *ELASTIC 210000., .3; *EXPANSION 25.E-6;
    // *BOUNDARY Nt1000,11,11,500. (step 1).
    let m = material(210_000.0, 0.3, 25.0e-6);
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);
    let f = thermal_expansion_vector(&ctx, &[0.0; 8], &[500.0; 8]).unwrap();
    let sigma = 210_000.0 * 25.0e-6 * 500.0 / (1.0 - 2.0 * 0.3);
    let total: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    assert_close(total, sigma, 1e-10, "thermomech restrained stress");
    assert_close(sigma, 6562.5, 1e-12, "analytic E alpha dT / (1 - 2 nu)");
}

#[test]
fn expansion_table_and_initial_temperature() {
    // alpha(T): 1e-5 at T = 0, 2e-5 at T = 100 (linear in between).
    let mut m = material(210_000.0, 0.3, 1.0e-5);
    m.expansion_table = vec![(1.0e-5, 0.0), (2.0e-5, 100.0)];
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);

    // T0 = 0, T1 = 100: eps_th = alpha(100) * 100 = 2e-3.
    let f = thermal_expansion_vector(&ctx, &[0.0; 8], &[100.0; 8]).unwrap();
    let total: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    let stress = |eth: f64| 210_000.0 * eth / (1.0 - 2.0 * 0.3);
    assert_close(total, stress(2.0e-3), 1e-10, "alpha(100) * 100");

    // T0 = 0, T1 = 50: alpha(50) = 1.5e-5 -> 7.5e-4.
    let f = thermal_expansion_vector(&ctx, &[0.0; 8], &[50.0; 8]).unwrap();
    let total: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    assert_close(total, stress(7.5e-4), 1e-10, "alpha(50) * 50");

    // T0 = 20, T1 = 50: alpha(50)*50 - alpha(20)*20 = 5.1e-4.
    let f = thermal_expansion_vector(&ctx, &[20.0; 8], &[50.0; 8]).unwrap();
    let total: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    assert_close(total, stress(5.1e-4), 1e-10, "alpha(50)*50 - alpha(20)*20");

    // Above the table the last alpha is kept: T1 = 200 -> 2e-5 * 200.
    let f = thermal_expansion_vector(&ctx, &[0.0; 8], &[200.0; 8]).unwrap();
    let total: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
    assert_close(total, stress(4.0e-3), 1e-10, "clamped alpha");
}

#[test]
fn plane_stress_free_expansion() {
    let (e, nu, alpha, thickness) = (1000.0, 0.3, 1.0e-5, 0.2);
    let dtemp = 100.0;
    let m = material(e, nu, alpha);
    let coords = quad4();
    let ctx = CoupledContext::new(ElementType::CPS4, &coords, thickness, &m);
    let f = thermal_expansion_vector(&ctx, &[0.0; 4], &[dtemp; 4]).unwrap();
    assert_eq!(f.len(), 8);
    // sigma_th = E alpha dT / (1 - nu) in both in-plane directions.
    let sigma_th = e * alpha * dtemp / (1.0 - nu);
    let total_x: f64 = [1usize, 2].iter().map(|&a| f[a * 2]).sum();
    let total_y: f64 = [2usize, 3].iter().map(|&a| f[a * 2 + 1]).sum();
    assert_close(
        total_x,
        sigma_th * 1.0 * thickness,
        1e-10,
        "plane stress fx",
    );
    assert_close(
        total_y,
        sigma_th * 1.0 * thickness,
        1e-10,
        "plane stress fy",
    );

    // Free expansion: K u = f with the three planar rigid-body constraints
    // (node 0: u_x = u_y = 0; node 1: u_y = 0).
    let fixed = [0usize, 1, 3];
    let u = fem_solve(&ElementType::CPS4, &coords, &m, thickness, &f, &fixed);
    for (a, x) in coords.iter().enumerate() {
        assert_close(
            u[a * 2],
            alpha * dtemp * (x[0] - coords[0][0]),
            1e-10,
            "u_x",
        );
        assert_close(
            u[a * 2 + 1],
            alpha * dtemp * (x[1] - coords[0][1]),
            1e-10,
            "u_y",
        );
    }
    let results = element_results(
        &ElementContext {
            etype: ElementType::CPS4,
            coords: &coords,
            material: &m,
            thickness,
            orientation: None,
        },
        &u,
    )
    .unwrap();
    for point in &results {
        // D plane-stress * eps_total = sigma_th I in-plane; the physical
        // in-plane stress is zero because the thermal load cancels it.
        assert_close(point.stress[0], sigma_th, 1e-9, "plane stress sxx");
        assert_close(point.stress[1], sigma_th, 1e-9, "plane stress syy");
        assert_close(point.stress[2], 0.0, 1e-12, "plane stress szz");
    }
}

#[test]
fn plane_strain_restrained_thermal_load() {
    // Plane strain: the lateral strain is zero but the thermal strain in zz
    // is not, so the restrained in-plane stress is -E alpha dT / (1 - 2 nu).
    let (e, nu, alpha, thickness) = (1000.0, 0.3, 1.0e-5, 0.2);
    let m = material(e, nu, alpha);
    let coords = quad4();
    let ctx = CoupledContext::new(ElementType::CPE4, &coords, thickness, &m);
    let f = thermal_expansion_vector(&ctx, &[0.0; 4], &[100.0; 4]).unwrap();
    let sigma_th = e * alpha * 100.0 / (1.0 - 2.0 * nu);
    let total_x: f64 = [1usize, 2].iter().map(|&a| f[a * 2]).sum();
    let total_y: f64 = [2usize, 3].iter().map(|&a| f[a * 2 + 1]).sum();
    assert_close(total_x, sigma_th * thickness, 1e-10, "plane strain fx");
    assert_close(total_y, sigma_th * thickness, 1e-10, "plane strain fy");
    // The same load with fixed dofs: quadratic form check, no net force.
    let zero = thermal_expansion_vector(&ctx, &[10.0; 4], &[10.0; 4]).unwrap();
    assert!(zero.iter().all(|v| v.abs() < 1e-12));
}

#[test]
fn axisymmetric_thermal_load_is_equilibrated() {
    // Annulus r in [1, 2], z in [0, 1], uniform dT: the total radial load is
    // 2 pi sigma_theta and the total axial load is zero.
    let (e, nu, alpha) = (210_000.0, 0.3, 1.0e-5);
    let dtemp = 100.0;
    let m = material(e, nu, alpha);
    let coords = vec![
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    let ctx = CoupledContext::new(ElementType::CAX4, &coords, 1.0, &m);
    let f = thermal_expansion_vector(&ctx, &[0.0; 4], &[dtemp; 4]).unwrap();
    let sigma = e * alpha * dtemp / (1.0 - 2.0 * nu);
    let total_r: f64 = (0..4).map(|a| f[a * 2]).sum();
    let total_z: f64 = (0..4).map(|a| f[a * 2 + 1]).sum();
    assert_close(
        total_r,
        std::f64::consts::TAU * sigma * 1.0,
        1e-10,
        "axisymmetric radial resultant",
    );
    assert_close(total_z, 0.0, 1e-10, "axisymmetric axial resultant");
    let zero = thermal_expansion_vector(&ctx, &[0.0; 4], &[0.0; 4]).unwrap();
    assert!(zero.iter().all(|v| v.abs() < 1e-12));
}

#[test]
fn coupling_matrix_matches_finite_differences() {
    let m = material(210_000.0, 0.3, 1.0e-5);
    type Case = (ElementType, Vec<[f64; 3]>, f64, Vec<f64>);
    let cases: Vec<Case> = vec![
        (
            ElementType::C3D8,
            hex8(),
            1.0,
            vec![10.0, 30.0, 20.0, 40.0, 50.0, 15.0, 25.0, 35.0],
        ),
        (
            ElementType::CPS4,
            quad4(),
            0.2,
            vec![10.0, 30.0, 20.0, 40.0],
        ),
        (
            ElementType::CPE4,
            quad4(),
            0.2,
            vec![10.0, 30.0, 20.0, 40.0],
        ),
        (
            ElementType::CAX4,
            vec![
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
            1.0,
            vec![10.0, 30.0, 20.0, 40.0],
        ),
    ];
    for (etype, coords, thickness, t1) in cases {
        let nnode = coords.len();
        let t0 = vec![0.0; nnode];
        let ctx = CoupledContext::new(etype.clone(), &coords, thickness, &m);
        let f0 = thermal_expansion_vector(&ctx, &t0, &t1).unwrap();
        let n = f0.len();
        let c = thermal_expansion_coupling(&ctx, &t0, &t1).unwrap();
        assert_eq!(c.len(), n * nnode);
        let h = 1.0e-4;
        let mut fd = vec![0.0; n * nnode];
        for b in 0..nnode {
            let mut plus = t1.clone();
            let mut minus = t1.clone();
            plus[b] += h;
            minus[b] -= h;
            let fp = thermal_expansion_vector(&ctx, &t0, &plus).unwrap();
            let fm = thermal_expansion_vector(&ctx, &t0, &minus).unwrap();
            for i in 0..n {
                fd[i * nnode + b] = (fp[i] - fm[i]) / (2.0 * h);
            }
        }
        let scale = fd.iter().fold(1.0_f64, |acc, v| acc.max(v.abs()));
        for (i, (a, b)) in c.iter().zip(&fd).enumerate() {
            assert!(
                (a - b).abs() <= 1e-6 * scale,
                "{etype:?} coupling[{i}]: {a:.9e} vs fd {b:.9e}"
            );
        }
    }
}

#[test]
fn coupling_matrix_with_expansion_table() {
    // Linear alpha table: the derivative is smooth between the breakpoints;
    // check against a wider finite difference.
    let mut m = material(210_000.0, 0.3, 1.0e-5);
    m.expansion_table = vec![(1.0e-5, 0.0), (2.0e-5, 100.0)];
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);
    let t0 = [0.0; 8];
    let t1 = [20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0];
    let c = thermal_expansion_coupling(&ctx, &t0, &t1).unwrap();
    let h = 1.0e-3;
    let mut plus = t1;
    plus[0] += h;
    let mut minus = t1;
    minus[0] -= h;
    let fp = thermal_expansion_vector(&ctx, &t0, &plus).unwrap();
    let fm = thermal_expansion_vector(&ctx, &t0, &minus).unwrap();
    for i in 0..24 {
        let fd = (fp[i] - fm[i]) / (2.0 * h);
        assert_close(c[i * 8], fd, 1e-5, "table coupling derivative");
    }
}

#[test]
fn coupled_errors() {
    let m = material(210_000.0, 0.3, 1.0e-5);
    let coords = hex8();
    let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &m);
    // Temperature vector length.
    assert!(matches!(
        thermal_expansion_vector(&ctx, &[0.0; 4], &[0.0; 8]),
        Err(ThermalError::TemperatureLength { .. })
    ));
    assert!(matches!(
        thermal_expansion_coupling(&ctx, &[0.0; 8], &[0.0; 7]),
        Err(ThermalError::TemperatureLength { .. })
    ));
    // Missing *ELASTIC.
    let no_elastic = Material {
        name: "NOELASTIC".into(),
        expansion: Some(1.0e-5),
        ..Material::default()
    };
    let c = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &no_elastic);
    assert!(matches!(
        thermal_expansion_vector(&c, &[0.0; 8], &[0.0; 8]),
        Err(ThermalError::Material(_))
    ));
    // Unsupported family (membrane / beam).
    for etype in [ElementType::M3D4, ElementType::B31] {
        let c = CoupledContext::new(etype, &coords, 1.0, &m);
        assert!(matches!(
            thermal_expansion_vector(&c, &[0.0; 8], &[0.0; 8]),
            Err(ThermalError::Unsupported(_))
        ));
    }
    // Plane element with a non-positive thickness.
    let q = quad4();
    let cq = CoupledContext::new(ElementType::CPS4, &q, 0.0, &m);
    assert!(matches!(
        thermal_expansion_vector(&cq, &[0.0; 4], &[0.0; 4]),
        Err(ThermalError::InvalidThickness { .. })
    ));
    // Inverted element.
    let mut inverted = hex8();
    for p in &mut inverted {
        p[0] = -p[0];
    }
    let ci = CoupledContext::new(ElementType::C3D8, &inverted, 1.0, &m);
    assert!(matches!(
        thermal_expansion_vector(&ci, &[0.0; 8], &[100.0; 8]),
        Err(ThermalError::BadJacobian { .. })
    ));
    // Without *EXPANSION the load is zero (materialdata_me: alpha = 0).
    let mut elastic_only = material(210_000.0, 0.3, 0.0);
    elastic_only.expansion = None;
    let ce = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &elastic_only);
    let f = thermal_expansion_vector(&ce, &[0.0; 8], &[100.0; 8]).unwrap();
    assert!(f.iter().all(|v| v.abs() < 1e-12));
}

// ---------------------------------------------------------------------------
// Free-expansion patch test over every solid / plane family
// ---------------------------------------------------------------------------

fn tet4() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
}

fn tet10() -> Vec<[f64; 3]> {
    let mut c = tet4();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ]);
    c
}

fn wedge6() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

fn wedge15() -> Vec<[f64; 3]> {
    let mut c = wedge6();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [0.5, 0.5, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

fn hex20() -> Vec<[f64; 3]> {
    let mut c = hex8();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 0.5, 1.0],
        [0.5, 1.0, 1.0],
        [0.0, 0.5, 1.0],
        [0.0, 0.0, 0.5],
        [1.0, 0.0, 0.5],
        [1.0, 1.0, 0.5],
        [0.0, 1.0, 0.5],
    ]);
    c
}

fn tri3() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

fn tri6() -> Vec<[f64; 3]> {
    let mut c = tri3();
    c.extend_from_slice(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]]);
    c
}

fn quad8() -> Vec<[f64; 3]> {
    let mut c = quad4();
    c.extend_from_slice(&[
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
    ]);
    c
}

#[test]
fn free_expansion_patch_test_all_families() {
    use ElementType::*;
    let (e, nu, alpha) = (210_000.0, 0.3, 1.0e-5);
    let dtemp = 100.0;
    let m = material(e, nu, alpha);
    let solids: Vec<(ElementType, Vec<[f64; 3]>)> = vec![
        (C3D4, tet4()),
        (C3D6, wedge6()),
        (C3D8, hex8()),
        (C3D8R, hex8()),
        (C3D8I, hex8()),
        (C3D10, tet10()),
        (C3D15, wedge15()),
        (C3D20, hex20()),
        (C3D20R, hex20()),
    ];
    for (etype, coords) in solids {
        let n = coords.len();
        let thickness = 1.0;
        let ctx = CoupledContext::new(etype.clone(), &coords, thickness, &m);
        let t0 = vec![0.0; n];
        let t1 = vec![dtemp; n];
        let f = thermal_expansion_vector(&ctx, &t0, &t1).unwrap();
        assert_eq!(f.len(), n * 3, "{etype:?} dofs");
        // Exact free-expansion field u = alpha dT x (node 0 is the origin).
        let mut u = vec![0.0; n * 3];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..3 {
                u[a * 3 + i] = alpha * dtemp * x[i];
            }
        }
        let k = element_stiffness(&ElementContext {
            etype: etype.clone(),
            coords: &coords,
            material: &m,
            thickness,
            orientation: None,
        })
        .unwrap();
        let ku = matvec(&k, &u, n * 3);
        for i in 0..n * 3 {
            assert_close(ku[i], f[i], 1e-8, "K u - f_th (solid)");
        }
    }
    let planes: Vec<(ElementType, Vec<[f64; 3]>)> = vec![
        (CPS3, tri3()),
        (CPS4, quad4()),
        (CPS4R, quad4()),
        (CPS6, tri6()),
        (CPS8, quad8()),
        (CPS8R, quad8()),
        (CPE3, tri3()),
        (CPE4, quad4()),
        (CPE4R, quad4()),
        (CPE6, tri6()),
        (CPE8, quad8()),
        (CPE8R, quad8()),
    ];
    for (etype, coords) in planes {
        let n = coords.len();
        let thickness = 0.2;
        let ctx = CoupledContext::new(etype.clone(), &coords, thickness, &m);
        let t0 = vec![0.0; n];
        let t1 = vec![dtemp; n];
        let f = thermal_expansion_vector(&ctx, &t0, &t1).unwrap();
        assert_eq!(f.len(), n * 2, "{etype:?} dofs");
        // Free in-plane field: plane stress expands by alpha dT; plane
        // strain by (1 + nu) alpha dT (the lateral strain is zero and the
        // in-plane stress vanishes for that in-plane strain).
        let factor = if etype.family() == ccx_model::ElementFamily::PlaneStrain {
            (1.0 + nu) * alpha * dtemp
        } else {
            alpha * dtemp
        };
        let mut u = vec![0.0; n * 2];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..2 {
                u[a * 2 + i] = factor * x[i];
            }
        }
        let k = element_stiffness(&ElementContext {
            etype: etype.clone(),
            coords: &coords,
            material: &m,
            thickness,
            orientation: None,
        })
        .unwrap();
        let ku = matvec(&k, &u, n * 2);
        for i in 0..n * 2 {
            assert_close(ku[i], f[i], 1e-8, "K u - f_th (plane)");
        }
    }
}
