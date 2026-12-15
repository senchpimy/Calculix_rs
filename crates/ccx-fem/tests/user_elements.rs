//! Embedded user elements `US3` and `U1`, using geometry and material data
//! from the real regression decks `freq_test`, `lin_stat_cooks_beam_128`,
//! `lin_stat_pres_load`, `lin_stat_twisted_beam`, `userbeam`, `userbeam2`
//! and `userbeam3`.

use ccx_fem::{
    U1Props, body_force_vector, element_mass, element_results, element_stiffness, element_volume,
    pressure_vector, u1_internal_force, u1_mass, u1_results, u1_stiffness, us3_body_force_vector,
    us3_internal_force, us3_mass, us3_pressure_vector, us3_results, us3_stiffness, us3_thickness,
    user_element_body_force, user_element_mass, user_element_results, user_element_stiffness,
};
use ccx_model::{Elastic, ElasticType, ElementType, FaceLabel, Material};

fn material(young: f64, poisson: f64, density: Option<f64>) -> Material {
    Material {
        name: "deck".into(),
        elastic: Some(Elastic {
            kind: ElasticType::Isotropic,
            young,
            poisson,
            table: Vec::new(),
        }),
        density,
        ..Material::default()
    }
}

fn ctx<'a>(
    etype: ElementType,
    coords: &'a [[f64; 3]],
    material: &'a Material,
    thickness: f64,
) -> ccx_fem::ElementContext<'a> {
    ccx_fem::ElementContext {
        etype,
        coords,
        material,
        thickness,
        orientation: None,
    }
}

fn symmetry(k: &[f64], n: usize, what: &str) {
    let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for i in 0..n {
        for j in 0..n {
            assert!(
                (k[i * n + j] - k[j * n + i]).abs() <= 1e-10 * scale,
                "{what}: K[{i},{j}] is not symmetric"
            );
        }
    }
}

fn energy(k: &[f64], u: &[f64]) -> f64 {
    let n = u.len();
    (0..n)
        .map(|i| (0..n).map(|j| u[i] * k[i * n + j] * u[j]).sum::<f64>())
        .sum()
}

fn rigid_u(coords: &[[f64; 3]], omega: [f64; 3], translation: [f64; 3]) -> Vec<f64> {
    let mut u = Vec::with_capacity(coords.len() * 6);
    for x in coords {
        let rotation = [
            omega[1] * x[2] - omega[2] * x[1],
            omega[2] * x[0] - omega[0] * x[2],
            omega[0] * x[1] - omega[1] * x[0],
        ];
        for i in 0..3 {
            u.push(translation[i] + rotation[i]);
        }
        u.extend_from_slice(&omega);
    }
    u
}

fn solve(mut a: Vec<f64>, n: usize, mut b: Vec<f64>) -> Vec<f64> {
    for column in 0..n {
        let mut pivot = column;
        let mut best = a[column * n + column].abs();
        for row in (column + 1)..n {
            let value = a[row * n + column].abs();
            if value > best {
                best = value;
                pivot = row;
            }
        }
        assert!(best > 1e-14, "singular system at column {column}");
        if pivot != column {
            for j in 0..n {
                a.swap(column * n + j, pivot * n + j);
            }
            b.swap(column, pivot);
        }
        let diagonal = a[column * n + column];
        for row in (column + 1)..n {
            let factor = a[row * n + column] / diagonal;
            if factor == 0.0 {
                continue;
            }
            for j in column..n {
                a[row * n + j] -= factor * a[column * n + j];
            }
            b[row] -= factor * b[column];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for j in (row + 1)..n {
            sum -= a[row * n + j] * x[j];
        }
        x[row] = sum / a[row * n + row];
    }
    x
}

fn cantilever_tip(k: &[f64]) -> [f64; 6] {
    // Clamp node 1 (first six dofs); apply FY=1 at node 2.
    let n = 12;
    let free = 6;
    let mut reduced = vec![0.0; free * free];
    for i in 0..free {
        for j in 0..free {
            reduced[i * free + j] = k[(6 + i) * n + 6 + j];
        }
    }
    let mut load = vec![0.0; free];
    load[1] = 1.0;
    let x = solve(reduced, free, load);
    let mut out = [0.0; 6];
    out.copy_from_slice(&x);
    out
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    let scale = expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{what}: {actual} vs {expected}"
    );
}

struct Us3Case {
    coords: Vec<[f64; 3]>,
    mat: Material,
    thickness: f64,
    label: &'static str,
}

fn us3_cases() -> Vec<Us3Case> {
    vec![
        Us3Case {
            coords: vec![[5.0, 5.0, 0.0], [4.5, 5.0, 0.0], [4.5, 4.5, 0.0]],
            mat: material(2.1e11, 0.3, Some(9000.0)),
            thickness: 0.01,
            label: "lin_stat_pres_load element 1",
        },
        Us3Case {
            // The initial-temperature-condition deck shares this 21x21
            // triangle mesh and the same 0.01 *USER SECTION thickness; its
            // linear stiffness/mass at the reference temperature are these
            // same US3 matrices.
            coords: vec![[5.0, 5.0, 0.0], [4.5, 5.0, 0.0], [4.5, 4.5, 0.0]],
            mat: material(2.1e11, 0.3, Some(9000.0)),
            thickness: 0.01,
            label: "lin_stat_initial_temp_condition element 1",
        },
        Us3Case {
            coords: vec![[0.0, 0.0, 0.0], [4.5, 0.0, 0.0], [4.5, 4.166_666_51, 0.0]],
            mat: material(2.1e11, 0.3, Some(9000.0)),
            thickness: 1.0,
            label: "freq_test element 1",
        },
        Us3Case {
            coords: vec![[48.0, 52.0, 0.0], [42.0, 48.25, 0.0], [48.0, 50.0, 0.0]],
            mat: material(1.0, 0.333_333, Some(1.0)),
            thickness: 1.0,
            label: "lin_stat_cooks_beam_128 element 1",
        },
        Us3Case {
            coords: vec![
                [0.0, -0.55, 12.0],
                [0.0, -0.275, 12.0],
                [-0.017_995_685_3, -0.549_705_505, 11.749_997_1],
            ],
            mat: material(2.9e7, 0.22, Some(7800.0)),
            thickness: 0.05,
            label: "lin_stat_twisted_beam element 1",
        },
    ]
}

#[test]
fn us3_deck_stiffness_is_symmetric_rigid_and_positive() {
    let etype = ElementType::Unsupported("US3".into());
    for Us3Case {
        coords,
        mat,
        thickness,
        label,
    } in us3_cases()
    {
        let context = ctx(etype.clone(), &coords, &mat, thickness);
        let k = us3_stiffness(&context, thickness).unwrap();
        assert_eq!(k.len(), 18 * 18, "{label}");
        symmetry(&k, 18, label);

        // A rigid translation and a rigid rotation (with matching nodal
        // rotations) must carry no energy.
        for (omega, translation) in [([0.0; 3], [1.0, -2.0, 0.5]), ([0.3, -0.5, 0.8], [0.0; 3])] {
            let u = rigid_u(&coords, omega, translation);
            let e = energy(&k, &u);
            let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
                * u.iter().fold(0.0_f64, |m, v| m.max(v.abs())).powi(2);
            assert!(
                e.abs() <= 1e-9 * scale,
                "{label}: rigid-body energy {e} (scale {scale})"
            );
        }

        // The generic dispatch uses the context thickness for US3.
        let dispatch = element_stiffness(&context).unwrap();
        assert_eq!(dispatch, k, "{label}: generic dispatch differs");
        assert_eq!(ccx_fem::dofs_per_node(&etype), 6, "{label}: dofs/node");
    }
}

#[test]
fn us3_deck_mass_pressure_and_body_force() {
    let etype = ElementType::Unsupported("US3".into());
    for Us3Case {
        coords,
        mat,
        thickness,
        label,
    } in us3_cases()
    {
        let context = ctx(etype.clone(), &coords, &mat, thickness);
        let area = ccx_fem::us3_area(&coords).unwrap();
        let rho = mat.density.unwrap();
        // `us3_M` uses the single-precision literal 0.333333333333333
        // promoted to REAL*8, so three-point weights sum to `3*w3`.
        let source_w3 = 0.333_333_34_f32 as f64;
        let mass = us3_mass(&context, thickness).unwrap();
        symmetry(&mass, 18, label);
        for component in 0..3 {
            let total: f64 = (0..18)
                .filter(|&i| i % 6 == component)
                .map(|i| {
                    (0..18)
                        .filter(|&j| j % 6 == component)
                        .map(|j| mass[i * 18 + j])
                        .sum::<f64>()
                })
                .sum();
            assert_close(
                total,
                rho * area * thickness * 3.0 * source_w3,
                1e-10,
                &format!("{label}: translational mass component {component}"),
            );
        }
        assert_eq!(
            mass,
            element_mass(&context).unwrap(),
            "{label}: mass dispatch"
        );
        assert_eq!(
            mass,
            user_element_mass(&context, &[thickness]).unwrap(),
            "{label}: user_element_mass dispatch"
        );

        let pressure = 100.0;
        let load = us3_pressure_vector(&context, pressure).unwrap();
        let total: f64 = load.iter().skip(2).step_by(6).sum();
        assert_close(total, pressure * area, 1e-12, &format!("{label}: pressure"));
        let generic = pressure_vector(&context, FaceLabel::P(1), pressure).unwrap();
        assert_eq!(generic, load, "{label}: pressure dispatch");

        let body = [2.0, -3.0, 0.7];
        let body_load = us3_body_force_vector(&context, thickness, body).unwrap();
        for (component, value) in body.iter().enumerate() {
            let total: f64 = body_load.iter().skip(component).step_by(6).sum();
            assert_close(
                total,
                value * area * thickness,
                1e-12,
                &format!("{label}: body force component {component}"),
            );
        }
        assert_eq!(
            body_force_vector(&context, body).unwrap(),
            body_load,
            "{label}: body-force dispatch"
        );
        assert_eq!(
            user_element_body_force(&context, &[thickness], body).unwrap(),
            body_load,
            "{label}: user_element_body_force dispatch"
        );
        assert_close(
            element_volume(&context).unwrap(),
            area * thickness,
            1e-12,
            &format!("{label}: volume"),
        );
    }
}

#[test]
fn us3_deck_patch_and_results() {
    // First element of lin_stat_pres_load: local x/y axes coincide with
    // global x/y.  A linear in-plane field gives constant plane-stress
    // strain/stress at every thickness point.
    let coords = [[5.0, 5.0, 0.0], [4.5, 5.0, 0.0], [4.5, 4.5, 0.0]];
    let mat = material(2.1e11, 0.3, Some(9000.0));
    let context = ctx(ElementType::Unsupported("US3".into()), &coords, &mat, 0.01);
    let ex = 1.0e-3;
    let ey = -5.0e-4;
    let mut u = vec![0.0; 18];
    for (node, x) in coords.iter().enumerate() {
        u[node * 6] = ex * (x[0] - coords[0][0]);
        u[node * 6 + 1] = ey * (x[1] - coords[0][1]);
    }
    let results = us3_results(&context, 0.01, &u).unwrap();
    assert_eq!(results.len(), 3);
    let q1 = 2.1e11 / (1.0 - 0.3 * 0.3);
    let expected_stress = [
        q1 * (ex + 0.3 * ey),
        q1 * (0.3 * ex + ey),
        0.0,
        0.0,
        0.0,
        0.0,
    ];
    for (point, result) in results.iter().enumerate() {
        assert_close(result.strain[0], ex, 1e-10, &format!("ip{point} exx"));
        assert_close(result.strain[1], ey, 1e-10, &format!("ip{point} eyy"));
        assert!(result.strain[2].abs() < 1e-14);
        assert!(result.strain[3].abs() < 1e-12);
        for component in 0..6 {
            assert_close(
                result.stress[component],
                expected_stress[component],
                1e-9,
                &format!("ip{point} stress[{component}]"),
            );
        }
        assert!(result.energy > 0.0);
    }
    // `us3_thickness` reads the first *USER SECTION constant.
    assert_eq!(us3_thickness(&[0.01], 1.0), 0.01);
    assert_eq!(us3_thickness(&[], 0.02), 0.02);
    assert!(us3_internal_force(&context, 0.01, &u).is_ok());
    let dispatched = element_results(&context, &u).unwrap();
    let user_dispatched = user_element_results(&context, &[0.01], &u).unwrap();
    assert_eq!(dispatched.len(), results.len());
    assert_eq!(user_dispatched.len(), results.len());
    for i in 0..results.len() {
        assert_eq!(results[i].strain, dispatched[i].strain);
        assert_eq!(results[i].stress, dispatched[i].stress);
        assert_eq!(results[i].strain, user_dispatched[i].strain);
        assert_eq!(results[i].stress, user_dispatched[i].stress);
    }
}

#[test]
fn u1_userbeam_reference_displacement_and_section_forces() {
    let coords = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    let mat = material(1.0e7, 0.3, None);
    let etype = ElementType::Unsupported("U1".into());
    let context = ctx(etype.clone(), &coords, &mat, 1.0);
    let props = U1Props::from_constants(&[
        0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333, 0.0, 1.0, 0.0, 0.0, 0.0,
    ])
    .unwrap();
    let k = u1_stiffness(&context, &props).unwrap();
    symmetry(&k, 12, "userbeam U1");
    for (omega, translation) in [([0.0; 3], [1.0, -2.0, 0.5]), ([0.3, -0.5, 0.8], [0.0; 3])] {
        let u = rigid_u(&coords, omega, translation);
        let scale = k.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
            * u.iter().fold(0.0_f64, |m, v| m.max(v.abs())).powi(2);
        let e = energy(&k, &u);
        assert!(e.abs() <= 1e-9 * scale, "U1 rigid-body energy {e}");
    }
    let tip = cantilever_tip(&k);
    assert_close(tip[1], 0.1022509, 1e-6, "userbeam tip v");
    assert_close(tip[5], 0.01536004, 1e-6, "userbeam tip rz");

    // The same deck also includes the source's end section forces.  They are
    // printed in the order [N, M2, M1, Q1, Q2, T].
    let mut u = vec![0.0; 12];
    u[6..12].copy_from_slice(&tip);
    let results = u1_results(&context, &props, &u).unwrap();
    assert_eq!(results.len(), 2);
    let reference = [
        [0.0, -9.980537, 0.0, -0.9961074, 0.0, 0.0],
        [0.0, -0.01946278, 0.0, -0.9961074, 0.0, 0.0],
    ];
    for (ip, expected) in reference.iter().enumerate() {
        for component in 0..6 {
            assert_close(
                results[ip].stress[component],
                expected[component],
                2e-5,
                &format!("userbeam ip{ip} section force {component}"),
            );
        }
    }

    // Generic dispatch through the constants slice.
    let constants = [
        0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333, 0.0, 1.0, 0.0, 0.0, 0.0,
    ];
    assert_eq!(
        user_element_stiffness(&context, &constants).unwrap(),
        k,
        "U1 generic dispatch"
    );
    assert_eq!(
        user_element_mass(&context, &constants).unwrap(),
        u1_mass(&context, &props).unwrap(),
        "U1 mass dispatch"
    );
    let user_results = user_element_results(&context, &constants, &u).unwrap();
    for (a, b) in results.iter().zip(user_results.iter()) {
        assert_eq!(a.strain, b.strain);
        assert_eq!(a.stress, b.stress);
    }
    let body = user_element_body_force(&context, &constants, [2.0, -3.0, 0.7]).unwrap();
    let expected_total = [1.25, -1.875, 0.4375]; // A*L*b
    for (component, expected) in expected_total.iter().enumerate() {
        let total: f64 = body.iter().skip(component).step_by(6).sum();
        assert_close(
            total,
            *expected,
            1e-12,
            &format!("U1 body force {component}"),
        );
    }
    assert!(u1_internal_force(&context, &props, &u).is_ok());
}

#[test]
fn u1_userbeam2_different_section_axis() {
    let coords = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    let mat = material(1.0e7, 0.3, None);
    let context = ctx(ElementType::Unsupported("U1".into()), &coords, &mat, 1.0);
    let props = U1Props::from_constants(&[
        0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333, 0.0, 0.0, 1.0, 0.0, 0.0,
    ])
    .unwrap();
    let k = u1_stiffness(&context, &props).unwrap();
    let tip = cantilever_tip(&k);
    assert_close(tip[1], 0.1022509, 1e-6, "userbeam2 tip v");
    assert_close(tip[5], 0.01536004, 1e-6, "userbeam2 tip rz");
    let mut u = vec![0.0; 12];
    u[6..12].copy_from_slice(&tip);
    let results = u1_results(&context, &props, &u).unwrap();
    let reference = [
        [0.0, 0.0, 9.980537, 0.0, 0.9961074, 0.0],
        [0.0, 0.0, 0.01946278, 0.0, 0.9961074, 0.0],
    ];
    for (ip, expected) in reference.iter().enumerate() {
        for component in 0..6 {
            assert_close(
                results[ip].stress[component],
                expected[component],
                2e-5,
                &format!("userbeam2 ip{ip} section force {component}"),
            );
        }
    }
}

#[test]
fn u1_userbeam3_mass_and_section_properties() {
    let coords = [[0.0, 0.0, 0.0], [0.2165064, 0.125, 0.0]];
    let mat = material(2.1e5, 0.0, Some(7.8e-9));
    let context = ctx(ElementType::Unsupported("U1".into()), &coords, &mat, 1.0);
    let props = U1Props::from_constants(&[
        0.50, 4.1667e-2, 0.0, 1.0417e-2, 0.833333, 0.0, 1.0, 0.0, 0.0, 0.0,
    ])
    .unwrap();
    let mass = u1_mass(&context, &props).unwrap();
    symmetry(&mass, 12, "userbeam3 U1 mass");
    let length = (coords[1][0].powi(2) + coords[1][1].powi(2)).sqrt();
    let e1 = [coords[1][0] / length, coords[1][1] / length, 0.0];
    let e2 = props.e2;
    let e3 = [
        e1[1] * e2[2] - e1[2] * e2[1],
        e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0],
    ];
    let axes = [e1, e2, e3];
    for component in 0..3 {
        let total: f64 = (0..12)
            .filter(|&i| i % 6 == component)
            .map(|i| {
                (0..12)
                    .filter(|&j| j % 6 == component)
                    .map(|j| mass[i * 12 + j])
                    .sum::<f64>()
            })
            .sum();
        // `e2` is not perpendicular to the slanted beam axis in userbeam3,
        // so the source's non-orthogonal `tmg` makes the per-component total
        // `rho*A*L * sum_r tm[r][c]^2`.  Straight beams (userbeam) reduce to
        // the usual `rho*A*L` for all three components.
        let factor: f64 = axes
            .iter()
            .map(|axis| axis[component] * axis[component])
            .sum();
        assert_close(
            total,
            7.8e-9 * 0.50 * length * factor,
            1e-10,
            &format!("userbeam3 translational mass {component}"),
        );
    }
    // Axial stiffness of the first userbeam3 element.  The slanted axis makes
    // the global-x entry receive the `e1_x^2` projection of the local EA/L.
    let k = u1_stiffness(&context, &props).unwrap();
    assert_close(
        k[0],
        2.1e5 * 0.50 / length * e1[0] * e1[0],
        1e-10,
        "userbeam3 axial stiffness",
    );
    // `from_beam_section` accepts the split representation used by the
    // parser: general_props (5) + normal + offsets.
    let split = U1Props::from_beam_section(
        &[0.50, 4.1667e-2, 0.0, 1.0417e-2, 0.833333],
        [0.0, 1.0, 0.0],
        [0.0, 0.0],
    )
    .unwrap();
    assert_eq!(split, props);
    // The source rejects non-zero I12 and offsets.
    assert!(
        U1Props::from_constants(&[
            0.50, 4.1667e-2, 1.0e-4, 1.0417e-2, 0.833333, 0.0, 1.0, 0.0, 0.0, 0.0
        ])
        .is_err()
    );
    assert!(
        U1Props::from_constants(&[
            0.50, 4.1667e-2, 0.0, 1.0417e-2, 0.833333, 0.0, 1.0, 0.0, 0.1, 0.0
        ])
        .is_err()
    );
}
