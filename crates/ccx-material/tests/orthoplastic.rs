//! Tests for the `ortho_plas.f` model: anisotropic elasticity with isotropic
//! von Mises plasticity and Norton viscoplasticity.

use ccx_material::{
    Constitutive, Hardening, NortonParameters, OrthotropicElastic, OrthotropicVonMises, State,
    VonMises,
};

/// `TYPE=ORTHO` tensor of `../test/anipla.inp` in engineering Voigt form.
fn anipla_tensor() -> [[f64; 6]; 6] {
    OrthotropicElastic::from_orthotropic(&[
        500_000.0, 157_200.0, 500_000.0, 157_200.0, 157_200.0, 500_000.0, 126_200.0, 126_200.0,
        126_200.0,
    ])
    .unwrap()
    .d_matrix()
}

fn isotropic_tensor(e: f64, nu: f64) -> [[f64; 6]; 6] {
    OrthotropicElastic::isotropic(e, nu).d_matrix()
}

fn central_difference<F>(f: F, base: &[f64; 6]) -> [[f64; 6]; 6]
where
    F: Fn(&[f64; 6]) -> [f64; 6],
{
    // Richardson-extrapolated central differences: the leading O(h^2) term
    // is cancelled, so the reference itself is accurate to well below 1e-6.
    let mut jac = [[0.0; 6]; 6];
    for j in 0..6 {
        let h = 2.0e-6 * (1.0 + base[j].abs());
        let mut d1 = [0.0; 6];
        let mut d2 = [0.0; 6];
        for (step, target) in [(h, &mut d1), (0.5 * h, &mut d2)] {
            let mut plus = *base;
            let mut minus = *base;
            plus[j] += step;
            minus[j] -= step;
            let fp = f(&plus);
            let fm = f(&minus);
            for i in 0..6 {
                target[i] = (fp[i] - fm[i]) / (2.0 * step);
            }
        }
        for i in 0..6 {
            jac[i][j] = (4.0 * d2[i] - d1[i]) / 3.0;
        }
    }
    for i in 0..6 {
        for j in (i + 1)..6 {
            let value = 0.5 * (jac[i][j] + jac[j][i]);
            jac[i][j] = value;
            jac[j][i] = value;
        }
    }
    jac
}

#[test]
fn isotropic_tensor_reproduces_von_mises() {
    let d = isotropic_tensor(210_000.0, 0.3);
    let curve = vec![(0.0, 200.0), (0.1, 400.0)];
    let ortho = OrthotropicVonMises::new(d, curve.clone(), Hardening::Isotropic, None).unwrap();
    let von = VonMises::new(210_000.0, 0.3, curve, Hardening::Isotropic).unwrap();
    let strain = [2.0e-3, -5.0e-4, -5.0e-4, 1.0e-4, 0.0, 0.0];
    let (s1, _t1, st1) = ortho.stress(&strain, &State::new());
    let (s2, _, st2) = von.stress(&strain, &State::new());
    for i in 0..6 {
        assert!((s1[i] - s2[i]).abs() <= 1e-7 * (1.0 + s2[i].abs()));
    }
    assert!((st1.equivalent_plastic_strain - st2.equivalent_plastic_strain).abs() < 1e-9);
}

#[test]
fn anisotropic_tangent_matches_central_difference() {
    let model = OrthotropicVonMises::new(
        anipla_tensor(),
        vec![(0.0, 100.0), (1.0, 1100.0)],
        Hardening::Isotropic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    // First increment establishes a plastic state.
    let strain = [1.0e-3, -2.0e-4, -2.0e-4, 3.0e-4, 0.0, 0.0];
    let (_, _, next) = model.stress(&strain, &state);
    assert!(next.equivalent_plastic_strain > 0.0);
    state = next;
    // A second increment from that state: central-difference the tangent.
    let strain2 = [1.5e-3, -3.0e-4, -3.0e-4, 3.5e-4, 1.0e-5, -2.0e-5];
    let (_, tangent, _) = model.stress(&strain2, &state);
    let reference = central_difference(
        |e| {
            let (s, _, _) = model.stress(e, &state);
            s
        },
        &strain2,
    );
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn kinematic_unloading_and_reloading_is_path_dependent() {
    let d = isotropic_tensor(200_000.0, 0.3);
    let model = OrthotropicVonMises::new(
        d,
        vec![(0.0, 100.0), (0.5, 600.0)],
        Hardening::Kinematic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    // Load well beyond yield.
    let (s_load, _, next) = model.stress(&[1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &state);
    assert!(s_load[0] > 100.0);
    assert!(next.equivalent_plastic_strain > 0.0);
    let plastic_after_load = next.plastic_strain;
    state = next;
    // Unload back to the plastic strain: the stress is inside the shifted
    // yield surface (elastic) and the plastic strain is frozen.
    let unload_strain = state.plastic_strain;
    let (s_unload, t_unload, st_unload) = model.stress(&unload_strain, &state);
    assert!(s_unload[0].abs() < 1e-6 * s_load[0].abs());
    assert_eq!(st_unload.plastic_strain, plastic_after_load);
    assert_eq!(
        st_unload.equivalent_plastic_strain,
        state.equivalent_plastic_strain
    );
    // Elastic tangent must be a multiple of the elastic tensor.
    for i in 0..6 {
        for j in 0..6 {
            assert!((t_unload[i][j] - d[i][j]).abs() < 1e-9 * (1.0 + d[i][j].abs()));
        }
    }
    // Reload past the shifted yield surface: plastic flow resumes.
    let (_, _, st_reload) = model.stress(&[1.2e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &state);
    assert!(st_reload.equivalent_plastic_strain > state.equivalent_plastic_strain);
}

#[test]
fn norton_viscoplasticity_relaxes_stress_and_satisfies_overstress_law() {
    let d = anipla_tensor();
    let law = NortonParameters::new(1.0e-10, 5.0, 0.0).unwrap();
    let model = OrthotropicVonMises::new(d, Vec::new(), Hardening::Isotropic, Some(law)).unwrap();
    let state = State::new();
    let strain = [0.0, 0.0, 1.0e-4, 0.0, 0.0, 0.0];
    let dt = 0.1;
    let (stress, _, next) = model.stress_increment(&strain, &state, dt, dt);
    let eq = next.equivalent_plastic_strain;
    assert!(eq > 0.0, "no viscoplastic strain accumulated");
    // Recover the von Mises stress and verify the Perzyna/Norton overstress
    // relation q = (d_eq / (A T^m dt))^(1/n).
    let q = ccx_material::von_mises(&stress);
    let over = (eq / (law.a * dt)).powf(1.0 / law.n);
    assert!((q - over).abs() <= 1e-6 * (1.0 + q));
    // A longer hold at the same total strain must relax further.
    let (stress2, _, next2) = model.stress_increment(&strain, &next, dt, 2.0 * dt);
    assert!(next2.equivalent_plastic_strain > eq);
    assert!(ccx_material::von_mises(&stress2) < q);
}

#[test]
fn viscoplastic_tangent_matches_central_difference() {
    let law = NortonParameters::new(1.0e-8, 3.0, 0.0).unwrap();
    let model =
        OrthotropicVonMises::new(anipla_tensor(), Vec::new(), Hardening::Isotropic, Some(law))
            .unwrap();
    let state = State::new();
    let strain = [0.0, 0.0, 5.0e-4, 0.0, 0.0, 0.0];
    let (_, tangent, _) = model.stress_increment(&strain, &state, 0.1, 0.1);
    let reference = central_difference(|e| model.stress_increment(e, &state, 0.1, 0.1).0, &strain);
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "viscous tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn validates_parameters() {
    assert!(NortonParameters::new(0.0, 5.0, 0.0).is_err());
    assert!(NortonParameters::new(1.0, 0.0, 0.0).is_err());
    let bad = [[0.0; 6]; 6];
    assert!(OrthotropicVonMises::new(bad, Vec::new(), Hardening::Isotropic, None).is_err());
}

#[test]
fn isotropic_hardening_large_strain_converges() {
    let model = OrthotropicVonMises::new(
        anipla_tensor(),
        vec![(0.0, 100.0), (1.0, 1100.0)],
        Hardening::Isotropic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    for strain in [2.4e-4, 5.0e-3, 2.0e-2] {
        let (s, t, next) = model.stress(&[0.0, 0.0, strain, 0.0, 0.0, 0.0], &state);
        assert!(s.iter().all(|v| v.is_finite()));
        assert!(t.iter().flatten().all(|v| v.is_finite()));
        assert!(next.equivalent_plastic_strain >= state.equivalent_plastic_strain);
        state = next;
    }
    assert!(
        state.equivalent_plastic_strain > 0.01,
        "ep={}",
        state.equivalent_plastic_strain
    );
}

#[test]
fn large_strain_tangent_matches_difference() {
    let model = OrthotropicVonMises::new(
        anipla_tensor(),
        vec![(0.0, 100.0), (1.0, 1100.0)],
        Hardening::Isotropic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    for strain in [2.4e-4, 5.0e-3] {
        let (_, _, next) = model.stress(&[0.0, 0.0, strain, 0.0, 0.0, 0.0], &state);
        state = next;
    }
    let strain = [1.0e-4, 2.0e-4, 2.0e-2, 3.0e-3, 1.0e-3, -2.0e-3];
    let (_, tangent, _) = model.stress(&strain, &state);
    let reference = central_difference(|e| model.stress(e, &state).0, &strain);
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    let mut worst = 0.0f64;
    for i in 0..6 {
        for j in 0..6 {
            worst = worst.max((tangent[i][j] - reference[i][j]).abs() / scale);
        }
    }
    assert!(worst < 1e-6, "worst {worst:e}");
}

#[test]
fn non_proportional_kinematic_matches_full_vector_j2() {
    // Two-segment load: uniaxial tension followed by reversed/orthogonal
    // straining.  For an isotropic tensor the scalar back-stress direction of
    // `OrthotropicVonMises` is the same as the full six-component back stress
    // of `VonMises`; this test guards that the non-proportional path is not
    // silently different from the exact isotropic J2 return.
    let curve = vec![(0.0, 200.0), (0.2, 1000.0)];
    let ortho = OrthotropicVonMises::new(
        isotropic_tensor(210_000.0, 0.3),
        curve.clone(),
        Hardening::Kinematic,
        None,
    )
    .unwrap();
    let von = VonMises::new(210_000.0, 0.3, curve, Hardening::Kinematic).unwrap();
    let first = [0.004, 0.0, 0.0, 0.0, 0.0, 0.0];
    for second in [
        [-0.002, 0.003, 0.0, 0.0, 0.0, 0.0],
        [0.003, 0.0, 0.0, 0.003, 0.0, 0.0],
        [0.0, 0.002, 0.0, 0.0, 0.0, 0.0],
    ] {
        let (_, _, ortho_state) = ortho.stress(&first, &State::new());
        let (_, _, von_state) = von.stress(&first, &State::new());
        let (ortho_stress, ortho_tangent, ortho_next) = ortho.stress(&second, &ortho_state);
        let (von_stress, _, von_next) = von.stress(&second, &von_state);
        let scale = von_stress.iter().fold(1.0_f64, |m, v| m.max(v.abs()));
        for i in 0..6 {
            assert!(
                (ortho_stress[i] - von_stress[i]).abs() <= 1e-6 * scale,
                "path {:?} component {i}: {} vs {}",
                second,
                ortho_stress[i],
                von_stress[i]
            );
        }
        assert!(
            (ortho_next.equivalent_plastic_strain - von_next.equivalent_plastic_strain).abs()
                <= 1e-6 * (1.0 + von_next.equivalent_plastic_strain)
        );
        // The tangent remains a consistent derivative along the path.
        let reference = central_difference(|e| ortho.stress(e, &ortho_state).0, &second);
        let tangent_scale = reference
            .iter()
            .flatten()
            .fold(1.0_f64, |m, v| m.max(v.abs()));
        for i in 0..6 {
            for j in 0..6 {
                assert!(
                    (ortho_tangent[i][j] - reference[i][j]).abs() <= 1e-6 * tangent_scale,
                    "non-proportional tangent[{i}][{j}] {} vs {}",
                    ortho_tangent[i][j],
                    reference[i][j]
                );
            }
        }
    }
}

#[test]
fn kinematic_hardening_follows_the_tabulated_curve_once() {
    // `ortho_plas.f`: the consistency surface is `dsg + c0*q1 = 0`, i.e. the
    // back-stress increment reduces the trial radius exactly once.  The total
    // von Mises stress of a proportional load must follow `sigma_y(ep)`, not
    // twice the kinematic shift.
    let model = OrthotropicVonMises::new(
        isotropic_tensor(200_000.0, 0.3),
        vec![(0.0, 100.0), (0.5, 600.0)],
        Hardening::Kinematic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    for strain in [3.0e-3, 1.0e-2, 3.0e-2] {
        let (stress, _, next) = model.stress(&[0.0, 0.0, strain, 0.0, 0.0, 0.0], &state);
        let q = ccx_material::von_mises(&stress);
        let ep = next.equivalent_plastic_strain;
        let expected = 100.0 + 1000.0 * ep;
        assert!(
            (q - expected).abs() < 1e-6 * expected,
            "q={q} expected={expected} ep={ep}"
        );
        state = next;
    }
}

#[test]
fn return_mapping_consistency_large() {
    let model = OrthotropicVonMises::new(
        anipla_tensor(),
        vec![(0.0, 100.0), (1.0, 1100.0)],
        Hardening::Isotropic,
        None,
    )
    .unwrap();
    let mut state = State::new();
    for strain in [2.4e-4, 5.0e-3, 2.0e-2] {
        let (s, _, next) = model.stress(&[0.0, 0.0, strain, 0.0, 0.0, 0.0], &state);
        let q = ccx_material::von_mises(&s);
        let ep = next.equivalent_plastic_strain;
        let expected = 100.0 + 1000.0 * ep;
        if ep > 0.0 {
            assert!(
                (q - expected).abs() < 1e-5 * expected,
                "q={q} expected={expected}"
            );
        }
        state = next;
    }
}

#[test]
fn parsed_anipla_visco_constants_satisfy_perzyna_law() {
    // `../test/anipla.inp`: *CREEP / 1.e-10,5,0. under a *VISCO step.  The
    // parsed constants must produce the Perzyna/Norton overstress relation
    // `q = (d_eq / (A T^m dt))^(1/n)` of `../src/ortho_plas.f`.
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test/anipla.inp");
    let deck = ccx_input::parse_file(&path).unwrap_or_else(|e| panic!("parse anipla: {e}"));
    let material = &deck.materials[0];
    let creep = material.creep.as_ref().expect("*CREEP");
    assert_eq!(creep.constants, [1.0e-10, 5.0, 0.0]);
    let law =
        NortonParameters::new(creep.constants[0], creep.constants[1], creep.constants[2]).unwrap();
    let model =
        OrthotropicVonMises::new(anipla_tensor(), Vec::new(), Hardening::Isotropic, Some(law))
            .unwrap();
    let dt = 0.1;
    let (stress, tangent, next) =
        model.stress_increment(&[0.0, 0.0, 1.0e-4, 0.0, 0.0, 0.0], &State::new(), dt, dt);
    let q = ccx_material::von_mises(&stress);
    let eq = next.equivalent_plastic_strain;
    let over = (eq / (law.a * dt)).powf(1.0 / law.n);
    assert!((q - over).abs() <= 1e-6 * (1.0 + q), "q={q} over={over}");
    let reference = central_difference(
        |e| model.stress_increment(e, &State::new(), dt, dt).0,
        &[0.0, 0.0, 1.0e-4, 0.0, 0.0, 0.0],
    );
    let scale = reference
        .iter()
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    for i in 0..6 {
        for j in 0..6 {
            assert!(
                (tangent[i][j] - reference[i][j]).abs() <= 1e-6 * scale,
                "parsed visco tangent[{i}][{j}] = {} vs {}",
                tangent[i][j],
                reference[i][j]
            );
        }
    }
}
