//! Craig-Bampton reduction tests.

mod common;

use ccx_substructure::{SubstructureError, check_orthogonality, craig_bampton, guyan, recover};
use common::{
    axial_bar, gather, generalized_eigenvalues, max_abs, project, relative, solve_linear,
};

/// 20-dof consistent-mass axial bar.  The superelement keeps both end dofs
/// (0 and 19) as interface; the base dof is then constrained when the
/// frequencies are compared with the full cantilever.  With five
/// fixed-interface modes the first five frequencies must agree with the full
/// model within 2 %.
#[test]
fn craig_bampton_beam_frequencies_within_two_percent() {
    let nnode = 20;
    let (k, m, _h) = axial_bar(nnode);
    let interface = [0usize, nnode - 1];
    let modes = 5;
    let reduced = craig_bampton(&k, &m, &interface, modes).expect("beam reduction");
    assert_eq!(reduced.n_full, nnode);
    assert_eq!(reduced.retained, vec![0, nnode - 1]);
    assert_eq!(reduced.n_reduced(), 2 + modes);

    // Full-model cantilever: node 0 fixed, dofs 1..19 free.
    let free: Vec<usize> = (1..nnode).collect();
    let k_full = gather(&k, nnode, &free, &free);
    let m_full = gather(&m, nnode, &free, &free);
    let full = generalized_eigenvalues(&k_full, &m_full, free.len());

    // Reduced model: constrain the base interface dof (reduced index 0),
    // keeping the tip dof and the five modal coordinates.
    let keep: Vec<usize> = (1..reduced.n_reduced()).collect();
    let nr = reduced.n_reduced();
    let k_r = gather(&reduced.k, nr, &keep, &keep);
    let m_r = gather(reduced.m.as_ref().expect("mass"), nr, &keep, &keep);
    let reduced_values = generalized_eigenvalues(&k_r, &m_r, keep.len());

    for i in 0..modes {
        let f_full = full[i].sqrt() / std::f64::consts::TAU;
        let f_reduced = reduced_values[i].sqrt() / std::f64::consts::TAU;
        let error = relative(f_reduced, f_full);
        assert!(
            error < 0.02,
            "mode {i}: full {f_full} vs reduced {f_reduced} ({:.3} %)",
            error * 100.0
        );
    }

    // Internal eigenvalues are exactly the fixed-interface eigenproblem.
    let internal: Vec<usize> = (1..(nnode - 1)).collect();
    let kii = gather(&k, nnode, &internal, &internal);
    let mii = gather(&m, nnode, &internal, &internal);
    let reference = generalized_eigenvalues(&kii, &mii, nnode - 2);
    let eigenvalues = reduced.eigenvalues.as_ref().expect("eigenvalues");
    assert_eq!(eigenvalues.len(), modes);
    for (a, b) in eigenvalues.iter().zip(&reference) {
        assert!(relative(*a, *b) < 1e-9, "{a} vs {b}");
    }
}

/// `Tᵀ K T = K_r`, `Tᵀ M T = M_r`, and the modal block is mass-orthonormal
/// and stiffness-diagonal (`K_ΦΦ = diag(Λ)`, `M_ΦΦ = I`).
#[test]
fn craig_bampton_orthogonality() {
    let nnode = 12;
    let (k, m, _h) = axial_bar(nnode);
    let reduced = craig_bampton(&k, &m, &[0, nnode - 1], 4).expect("reduction");
    let nr = reduced.n_reduced();
    let reduced_m = reduced.m.as_ref().expect("mass");

    let projected_k = project(&k, &reduced.transform, nnode, nr);
    let projected_m = project(&m, &reduced.transform, nnode, nr);
    let k_tolerance = 1e-10 * max_abs(&reduced.k);
    let m_tolerance = 1e-10 * max_abs(reduced_m);
    for i in 0..nr * nr {
        assert!((projected_k[i] - reduced.k[i]).abs() < k_tolerance);
        assert!((projected_m[i] - reduced_m[i]).abs() < m_tolerance);
    }

    let values = reduced.eigenvalues.as_ref().expect("eigenvalues");
    let offset = nr - values.len();
    for i in 0..values.len() {
        for j in 0..values.len() {
            let expected_k = if i == j { values[i] } else { 0.0 };
            let expected_m = if i == j { 1.0 } else { 0.0 };
            let k_entry = reduced.k[(offset + i) * nr + offset + j];
            let m_entry = reduced_m[(offset + i) * nr + offset + j];
            assert!(
                (k_entry - expected_k).abs() < 1e-9 * expected_k.abs().max(1.0),
                "K_ΦΦ[{i},{j}] = {k_entry} vs {expected_k}"
            );
            assert!(
                (m_entry - expected_m).abs() < 1e-10,
                "M_ΦΦ[{i},{j}] = {m_entry} vs {expected_m}"
            );
        }
    }
    assert!(check_orthogonality(&reduced, 1e-8));

    // Interface columns carry a unit entry on the retained row; modal
    // columns vanish on the interface rows.
    for (j, &row) in reduced.retained.iter().enumerate() {
        assert!((reduced.transform[row * nr + j] - 1.0).abs() < 1e-14);
        for (c, _) in values.iter().enumerate() {
            assert!(reduced.transform[row * nr + 2 + c].abs() < 1e-14);
        }
    }
}

/// The Craig-Bampton transform contains the exact static response, so a
/// static load on the interface is recovered exactly with modal coordinates
/// at zero.
#[test]
fn craig_bampton_static_recovery_exact() {
    let k = [
        8.0, 1.0, 0.5, 0.0, 0.2, //
        1.0, 6.0, 1.0, 0.3, 0.0, //
        0.5, 1.0, 5.0, 1.0, 0.1, //
        0.0, 0.3, 1.0, 4.0, 1.0, //
        0.2, 0.0, 0.1, 1.0, 3.0,
    ];
    let m = [
        2.0, 0.1, 0.0, 0.0, 0.0, //
        0.1, 2.0, 0.1, 0.0, 0.0, //
        0.0, 0.1, 2.0, 0.1, 0.0, //
        0.0, 0.0, 0.1, 2.0, 0.1, //
        0.0, 0.0, 0.0, 0.1, 2.0,
    ];
    let interface = [0usize, 3];
    let reduced = craig_bampton(&k, &m, &interface, 2).expect("reduction");
    let nr = reduced.n_reduced();
    assert_eq!(nr, 4);

    let f = [5.0, 0.0, 0.0, -2.0, 0.0];
    // RHS of the reduced system: Tᵀ f = [f_b; Φᵀ f_i] = [f_0, f_3, 0, 0].
    let rhs = [f[0], f[3], 0.0, 0.0];
    let q = solve_linear(&reduced.k, &rhs, nr);
    // The modal coordinates must be zero for a pure static interface load.
    assert!(q[2].abs() < 1e-12 && q[3].abs() < 1e-12);

    let u = recover(&reduced, &q).expect("recovery");
    let reference = solve_linear(&k, &f, 5);
    for (a, b) in u.iter().zip(&reference) {
        assert!(relative(*a, *b) < 1e-11, "{u:?} vs {reference:?}");
    }
}

#[test]
fn craig_bampton_zero_modes_equals_guyan() {
    let nnode = 8;
    let (k, m, _h) = axial_bar(nnode);
    let interface = [0usize, nnode - 1];
    let cb = craig_bampton(&k, &m, &interface, 0).expect("cb");
    let gu = guyan(&k, Some(&m), &interface).expect("guyan");
    assert_eq!(cb.k, gu.k);
    assert_eq!(cb.m, gu.m);
    assert_eq!(cb.transform, gu.transform);
    assert_eq!(cb.eigenvalues, Some(Vec::new()));
}

#[test]
fn craig_bampton_is_deterministic() {
    let nnode = 10;
    let (k, m, _h) = axial_bar(nnode);
    let first = craig_bampton(&k, &m, &[0, nnode - 1], 3).expect("first");
    let second = craig_bampton(&k, &m, &[0, nnode - 1], 3).expect("second");
    assert_eq!(first.k, second.k);
    assert_eq!(first.m, second.m);
    assert_eq!(first.transform, second.transform);
    assert_eq!(first.eigenvalues, second.eigenvalues);
    assert!(
        first
            .eigenvalues
            .as_ref()
            .is_some_and(|values| values.windows(2).all(|w| w[0] <= w[1]))
    );
}

#[test]
fn craig_bampton_errors() {
    let nnode = 6;
    let (k, m, _h) = axial_bar(nnode);
    let interface = [0usize, nnode - 1];
    assert_eq!(
        craig_bampton(&k, &m, &interface, nnode),
        Err(SubstructureError::TooManyModes {
            requested: nnode,
            available: nnode - 2
        })
    );
    assert_eq!(
        craig_bampton(&k, &m, &[], 1),
        Err(SubstructureError::EmptyInterface)
    );
    // Singular internal mass: internal dof 2 carries no mass.
    let mut bad_mass = m.clone();
    let bad = 2;
    for i in 0..nnode {
        bad_mass[bad * nnode + i] = 0.0;
        bad_mass[i * nnode + bad] = 0.0;
    }
    assert!(matches!(
        craig_bampton(&k, &bad_mass, &interface, 1),
        Err(SubstructureError::NotPositiveDefinite { .. })
    ));
    // Craig-Bampton needs a mass matrix in the dispatcher.
    use ccx_substructure::{ReductionMethod, SubstructOptions, reduce};
    let options = SubstructOptions {
        method: ReductionMethod::CraigBampton,
        modes: 1,
        interface: interface.to_vec(),
    };
    assert_eq!(
        reduce(&k, None, &options),
        Err(SubstructureError::MassRequired)
    );
}

/// `check_orthogonality` must reject an inconsistent reduced model and a
/// non-positive tolerance.
#[test]
fn check_orthogonality_rejects_corruption() {
    let nnode = 8;
    let (k, m, _h) = axial_bar(nnode);
    let reduced = craig_bampton(&k, &m, &[0, nnode - 1], 2).expect("reduction");
    assert!(check_orthogonality(&reduced, 1e-8));
    assert!(!check_orthogonality(&reduced, 0.0));
    assert!(!check_orthogonality(&reduced, f64::NAN));

    let nr = reduced.n_reduced();
    let offset = nr - 2;
    let mut corrupted = reduced.clone();
    corrupted.k[offset * nr + offset] += 1.0;
    assert!(!check_orthogonality(&corrupted, 1e-8));

    let mut wrong_shape = reduced.clone();
    wrong_shape.transform.pop();
    assert!(!check_orthogonality(&wrong_shape, 1e-8));
}
