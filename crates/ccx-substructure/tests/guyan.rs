//! Guyan / static-condensation tests.

mod common;

use ccx_substructure::{SubstructureError, guyan, recover};
use common::{max_abs, project, relative, solve_linear};

/// Analytic 3-dof reference:
///
/// ```text
/// K = [10 1 2; 1 5 1; 2 1 4],  M = diag(1, 2, 3),  interface = {0}
/// K_ii = [5 1; 1 4],  K_ib = [1; 2]
/// Ψ = -K_ii⁻¹ K_ib = [-2/19; -9/19]
/// K_r = 10 - [1 2] K_ii⁻¹ [1; 2] = 10 - 20/19 = 170/19
/// ```
#[test]
fn guyan_three_dof_analytic() {
    let k = [10.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 4.0];
    let m = [
        1.0, 0.0, 0.0, //
        0.0, 2.0, 0.0, //
        0.0, 0.0, 3.0,
    ];
    let reduced = guyan(&k, Some(&m), &[0]).expect("3-dof reduction");

    assert_eq!(reduced.n_full, 3);
    assert_eq!(reduced.n_reduced(), 1);
    assert_eq!(reduced.retained, vec![0]);
    assert_eq!(reduced.k.len(), 1);
    assert!((reduced.k[0] - 170.0 / 19.0).abs() < 1e-12);

    // Transformation column: interface entry one, internal entries Ψ.
    assert_eq!(reduced.transform.len(), 3);
    assert!((reduced.transform[0] - 1.0).abs() < 1e-15);
    assert!((reduced.transform[1] - (-2.0 / 19.0)).abs() < 1e-14);
    assert!((reduced.transform[2] - (-9.0 / 19.0)).abs() < 1e-14);

    // M_r = 1 + 2*(2/19)² + 3*(9/19)² = 612/361.
    let reduced_m = reduced.m.as_ref().expect("mass should be reduced");
    assert!((reduced_m[0] - 612.0 / 361.0).abs() < 1e-14);
}

/// Static recovery must reproduce the exact full solution when no internal
/// load is applied: `K_r q = f_b` gives `u = T q` with `K u = f`.
#[test]
fn guyan_recovery_matches_full_static_solve() {
    let k = [10.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 4.0];
    let reduced = guyan(&k, None, &[0]).expect("reduction");
    let f = [7.0, 0.0, 0.0];

    let q = solve_linear(&reduced.k, &f[..1], 1);
    let u = recover(&reduced, &q).expect("recovery");
    let reference = solve_linear(&k, &f, 3);

    for (a, b) in u.iter().zip(&reference) {
        assert!(relative(*a, *b) < 1e-12, "{u:?} vs {reference:?}");
    }
    // Equilibrium residual.
    for i in 0..3 {
        let residual: f64 = (0..3).map(|j| k[i * 3 + j] * u[j]).sum::<f64>() - f[i];
        assert!(residual.abs() < 1e-10);
    }
}

/// Multiple interface dofs, user-supplied order, and the general
/// `Tᵀ K T` / `Tᵀ M T` identity.
#[test]
fn guyan_multi_interface_orthogonality_and_order() {
    let k = [
        6.0, -1.0, 0.5, 0.0, //
        -1.0, 5.0, -1.0, 0.5, //
        0.5, -1.0, 4.0, -1.0, //
        0.0, 0.5, -1.0, 3.0,
    ];
    let m = [
        2.0, 0.2, 0.0, 0.0, //
        0.2, 2.0, 0.2, 0.0, //
        0.0, 0.2, 2.0, 0.2, //
        0.0, 0.0, 0.2, 2.0,
    ];
    // Deliberately not sorted: retained order must be preserved.
    let interface = vec![2, 0];
    let reduced = guyan(&k, Some(&m), &interface).expect("reduction");
    assert_eq!(reduced.retained, interface);
    assert_eq!(reduced.n_reduced(), 2);

    let projected_k = project(&k, &reduced.transform, 4, 2);
    let projected_m = project(&m, &reduced.transform, 4, 2);
    let reduced_m = reduced.m.as_ref().expect("mass");
    let k_tolerance = 1e-11 * max_abs(&reduced.k);
    let m_tolerance = 1e-11 * max_abs(reduced_m);
    for i in 0..4 {
        assert!((projected_k[i] - reduced.k[i]).abs() < k_tolerance);
        assert!((projected_m[i] - reduced_m[i]).abs() < m_tolerance);
    }
    // Symmetry.
    assert!((reduced.k[1] - reduced.k[2]).abs() < 1e-14);

    // Static recovery with loads on both interface dofs only.
    let f = [4.0, 0.0, -3.0, 0.0];
    let rhs = [f[2], f[0]];
    let q = solve_linear(&reduced.k, &rhs, 2);
    let u = recover(&reduced, &q).expect("recovery");
    let reference = solve_linear(&k, &f, 4);
    for (a, b) in u.iter().zip(&reference) {
        assert!(relative(*a, *b) < 1e-11, "{u:?} vs {reference:?}");
    }
}

#[test]
fn guyan_all_retained_is_identity() {
    let k = [4.0, 1.0, 1.0, 3.0];
    let m = [2.0, 0.5, 0.5, 2.0];
    let reduced = guyan(&k, Some(&m), &[0, 1]).expect("reduction");
    assert_eq!(reduced.n_reduced(), 2);
    assert_eq!(reduced.transform, vec![1.0, 0.0, 0.0, 1.0]);
    assert_eq!(reduced.k, k.to_vec());
    assert_eq!(reduced.m.as_deref(), Some(&m[..]));
}

#[test]
fn guyan_errors() {
    let k = [4.0, 1.0, 1.0, 3.0];
    assert_eq!(guyan(&k, None, &[]), Err(SubstructureError::EmptyInterface));
    assert_eq!(
        guyan(&k, None, &[0, 0]),
        Err(SubstructureError::DuplicateInterface { dof: 0 })
    );
    assert_eq!(
        guyan(&k, None, &[5]),
        Err(SubstructureError::InterfaceOutOfRange { dof: 5, n: 2 })
    );
    assert_eq!(
        guyan(&k, Some(&[1.0]), &[0]),
        Err(SubstructureError::DimensionMismatch {
            name: "M",
            expected: 4,
            got: 1
        })
    );
    assert!(matches!(
        guyan(&[1.0, 2.0, 3.0], None, &[0]),
        Err(SubstructureError::NotSquare { .. })
    ));
    assert!(matches!(
        guyan(&[4.0, 1.0, 2.0, 3.0], None, &[0]),
        Err(SubstructureError::NotSymmetric { .. })
    ));
    assert!(matches!(
        guyan(&[f64::NAN, 0.0, 0.0, 1.0], None, &[0]),
        Err(SubstructureError::NonFinite { .. })
    ));
    assert_eq!(guyan(&[], None, &[0]), Err(SubstructureError::EmptySystem));
}

/// Singular internal block: the second internal dof has no stiffness.
#[test]
fn guyan_singular_internal_block() {
    let k = [
        2.0, 0.0, 0.0, //
        0.0, 1.0, 0.0, //
        0.0, 0.0, 0.0,
    ];
    assert_eq!(
        guyan(&k, None, &[0]),
        Err(SubstructureError::SingularMatrix {
            matrix: "K_ii",
            dof: 1
        })
    );
}

/// A recovered vector of the wrong length is rejected.
#[test]
fn recover_rejects_wrong_length() {
    let k = [4.0, 1.0, 1.0, 3.0];
    let reduced = guyan(&k, None, &[0]).expect("reduction");
    assert_eq!(
        recover(&reduced, &[1.0, 2.0]),
        Err(SubstructureError::ReducedVectorLength {
            expected: 1,
            got: 2
        })
    );
}

/// The convenience dispatcher must route `Static` through stiffness-only
/// condensation, ignoring the mass.
#[test]
fn static_reduction_drops_mass() {
    use ccx_substructure::{ReductionMethod, SubstructOptions, reduce};

    let k = [
        6.0, -1.0, 0.5, 0.0, -1.0, 5.0, -1.0, 0.5, 0.5, -1.0, 4.0, -1.0, 0.0, 0.5, -1.0, 3.0,
    ];
    let m = [1.0; 16];
    let options = SubstructOptions {
        method: ReductionMethod::Static,
        modes: 0,
        interface: vec![0, 3],
    };
    let reduced = reduce(&k, Some(&m), &options).expect("static reduction");
    let guyan_reference = guyan(&k, None, &[0, 3]).expect("reference");
    assert_eq!(reduced.m, None);
    assert_eq!(reduced.k, guyan_reference.k);
    assert_eq!(reduced.transform, guyan_reference.transform);
    assert_eq!(reduced.eigenvalues, None);
}

/// Interface order must not change the physics, only the row/column order.
#[test]
fn guyan_interface_order_permutes_reduction() {
    let k = [
        6.0, -1.0, 0.5, 0.0, -1.0, 5.0, -1.0, 0.5, 0.5, -1.0, 4.0, -1.0, 0.0, 0.5, -1.0, 3.0,
    ];
    let a = guyan(&k, None, &[0, 3]).expect("reduction a");
    let b = guyan(&k, None, &[3, 0]).expect("reduction b");
    // b = P a Pᵀ for the swap permutation.
    assert!((a.k[0] - b.k[3]).abs() < 1e-13);
    assert!((a.k[3] - b.k[0]).abs() < 1e-13);
    assert!((a.k[1] - b.k[2]).abs() < 1e-13);
    assert!(a.transform.len() == 8 && b.transform.len() == 8);
}
