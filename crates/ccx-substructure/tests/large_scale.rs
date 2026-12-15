//! Large-scale regression tests for the static-condensation kernels.
//!
//! The `substructure` reference deck (`../test/substructure.inp`) is a
//! 240-node `C3D20R` mesh with 720 displacement dofs and exactly two retained
//! dofs (`N1,1,3`).  This module builds synthetic sparse SPD matrices of the
//! same size (and a 1000-dof companion) with a similar three-dimensional
//! bandwidth, deliberately ill-scaled so that the LU factorisation of `K_ii`
//! must pivot.  That reproduces the back-substitution defect reported in
//! `reports/BACKLOG_SOLVER4.md`: the old pivot bookkeeping composed the row
//! permutation with its inverse, which only becomes observable once two
//! pivot swaps cross (large meshes, never the 2x2/3x3 unit tests).
//!
//! Every reduced quantity is compared with an independent dense solve from
//! [`common`], at a relative tolerance of `1e-10`.

mod common;

use ccx_substructure::{SubstructureError, check_orthogonality, craig_bampton, guyan, recover};
use common::{
    axial_bar, condition_estimate, gather, max_abs, project, relative, solve_linear,
    solve_linear_multi,
};

/// 3D grid graph Laplacian with a small identity shift, so it is SPD.
fn grid_laplacian(nx: usize, ny: usize, nz: usize) -> Vec<f64> {
    let n = nx * ny * nz;
    let index = |x: usize, y: usize, z: usize| x + nx * (y + ny * z);
    let mut a = vec![0.0; n * n];
    let mut edge = |i: usize, j: usize| {
        a[i * n + i] += 1.0;
        a[j * n + j] += 1.0;
        a[i * n + j] -= 1.0;
        a[j * n + i] -= 1.0;
    };
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                let i = index(x, y, z);
                if x + 1 < nx {
                    edge(i, index(x + 1, y, z));
                }
                if y + 1 < ny {
                    edge(i, index(x, y + 1, z));
                }
                if z + 1 < nz {
                    edge(i, index(x, y, z + 1));
                }
            }
        }
    }
    for i in 0..n {
        a[i * n + i] += 0.1;
    }
    a
}

/// Expand a scalar 3D grid matrix to three dofs per node and apply the
/// symmetric scaling `K <- S K S` with `s = 1, 7` alternating on the
/// displacement index (so neighbouring nodes are differently scaled and the
/// factorisation must pivot).
fn synth_mesh(nx: usize, ny: usize, nz: usize) -> (Vec<f64>, usize) {
    let scalar = grid_laplacian(nx, ny, nz);
    let nodes = nx * ny * nz;
    let n = 3 * nodes;
    let mut k = vec![0.0; n * n];
    for i in 0..nodes {
        for j in 0..nodes {
            let value = scalar[i * nodes + j];
            if value == 0.0 {
                continue;
            }
            for c in 0..3 {
                k[(3 * i + c) * n + 3 * j + c] = value;
            }
        }
    }
    let scale = |d: usize| if d.is_multiple_of(2) { 1.0 } else { 7.0 };
    for i in 0..n {
        for j in 0..n {
            k[i * n + j] *= scale(i) * scale(j);
        }
    }
    (k, n)
}

fn synth_720() -> (Vec<f64>, usize) {
    synth_mesh(20, 4, 3)
}

/// A 1000-dof scalar 3D grid with the same alternating symmetric scaling.
fn synth_scalar_1000() -> (Vec<f64>, usize) {
    let n = 1000;
    let mut k = grid_laplacian(10, 10, 10);
    assert_eq!(k.len(), n * n);
    let scale = |d: usize| if d.is_multiple_of(2) { 1.0 } else { 7.0 };
    for i in 0..n {
        for j in 0..n {
            k[i * n + j] *= scale(i) * scale(j);
        }
    }
    (k, n)
}

/// The static condensation and its transformation must match an independent
/// dense Schur complement for the 720-dof substructure size.
#[test]
fn guyan_720_dof_matches_independent_schur_complement() {
    let (k, n) = synth_720();
    assert_eq!(n, 720);
    let interface = vec![0usize, 2];
    let reduced = guyan(&k, None, &interface).expect("720-dof condensation");
    let nr = reduced.n_reduced();
    assert_eq!(nr, 2);
    assert_eq!(reduced.retained, interface);

    let internal: Vec<usize> = (0..n).filter(|d| !interface.contains(d)).collect();
    let ni = internal.len();
    let kii = gather(&k, n, &internal, &internal);
    let kib = gather(&k, n, &internal, &interface);
    let kbi = gather(&k, n, &interface, &internal);
    let kbb = gather(&k, n, &interface, &interface);

    // X = K_ii^-1 K_ib.
    let x = solve_linear_multi(&kii, &kib, ni, nr);
    let mut schur = kbb.clone();
    for i in 0..nr {
        for j in 0..nr {
            let mut value = 0.0;
            for p in 0..ni {
                value += kbi[i * ni + p] * x[p * nr + j];
            }
            schur[i * nr + j] -= value;
        }
    }

    let scale = max_abs(&schur);
    for i in 0..nr * nr {
        assert!(
            (reduced.k[i] - schur[i]).abs() <= 1e-10 * scale,
            "K_r[{i}] = {:.16e}, independent {:.16e}",
            reduced.k[i],
            schur[i]
        );
    }

    // The transformation columns are [I; -K_ii^-1 K_ib].
    let t_scale = max_abs(&reduced.transform);
    for (j, &dof) in interface.iter().enumerate() {
        for i in 0..n {
            let expected = if i == dof {
                1.0
            } else if let Some(p) = internal.iter().position(|&d| d == i) {
                -x[p * nr + j]
            } else {
                0.0
            };
            let got = reduced.transform[i * nr + j];
            assert!(
                (got - expected).abs() <= 1e-10 * t_scale,
                "T[{i},{j}] = {got:.16e}, independent {expected:.16e}"
            );
        }
    }

    assert!(check_orthogonality(&reduced, 1e-10));
    let mut corrupted = reduced.clone();
    corrupted.k[1] += 1.0;
    assert!(!check_orthogonality(&corrupted, 1e-10));
}

/// `recover` must reproduce the exact full static solution of the 720-dof
/// system for an interface-only load (`f_i = 0`).
#[test]
fn recover_720_dof_matches_independent_full_solve() {
    let (k, n) = synth_720();
    let interface = vec![0usize, 2];
    let reduced = guyan(&k, None, &interface).expect("condensation");

    let mut f = vec![0.0; n];
    f[0] = 1.0;
    f[2] = -0.5;

    let reference = solve_linear(&k, &f, n);
    let rhs = [f[interface[0]], f[interface[1]]];
    let q = solve_linear(&reduced.k, &rhs, 2);
    let u = recover(&reduced, &q).expect("recovery");

    let scale = max_abs(&reference);
    for i in 0..n {
        assert!(
            (u[i] - reference[i]).abs() <= 1e-10 * scale,
            "u[{i}] = {:.16e}, independent {:.16e}",
            u[i],
            reference[i]
        );
    }
    // A wrong transformation can still be symmetric; the residual is the
    // direct physical check.
    let residual: f64 = (0..n)
        .map(|i| {
            let ku: f64 = (0..n).map(|j| k[i * n + j] * u[j]).sum();
            (ku - f[i]).abs()
        })
        .fold(0.0, f64::max);
    assert!(residual <= 1e-8 * max_abs(&f).max(max_abs(&u).max(1.0)));
}

/// A matrix that needs a pivot swap: the old bookkeeping returned a wrong
/// back-substitution here even at 3x3, so this guards the minimal case.
#[test]
fn lu_pivoting_small_forced_swap() {
    let k = [
        1.0, 2.0, 0.0, //
        2.0, 5.0, 1.0, //
        0.0, 1.0, 3.0,
    ];
    let reduced = guyan(&k, None, &[2]).expect("reduction");
    let ni = 2;
    let internal = [0usize, 1];
    let kii = gather(&k, 3, &internal, &internal);
    let kib = gather(&k, 3, &internal, &[2]);
    let x = solve_linear_multi(&kii, &kib, ni, 1);
    let nr = reduced.n_reduced();
    for i in 0..ni {
        let got = reduced.transform[internal[i] * nr];
        assert!((got + x[i]).abs() < 1e-14, "psi {got} vs {}", -x[i]);
    }
    assert_eq!(
        guyan(&k, None, &[2]).expect("repeat").k,
        reduced.k,
        "deterministic"
    );
    assert!(matches!(
        recover(&reduced, &[0.0, 0.0]),
        Err(SubstructureError::ReducedVectorLength { .. })
    ));
}

/// A 1000-dof interface reduction (10x10x10 grid, 10 retained dofs) against
/// the independent Schur complement, with an explicit conditioning check on
/// the reduced matrix.
#[test]
fn guyan_1000_dof_schur_and_conditioning() {
    let (k, n) = synth_scalar_1000();
    assert_eq!(n, 1000);
    let interface: Vec<usize> = (0..10).map(|i| i * 111).collect();
    let reduced = guyan(&k, None, &interface).expect("1000-dof condensation");
    let nr = interface.len();
    assert_eq!(reduced.n_reduced(), nr);

    let condition = condition_estimate(&reduced.k, nr, 40);
    assert!(
        condition < 1e8,
        "reduced system is too ill-conditioned for a 1e-10 comparison: {condition:e}"
    );
    assert!(check_orthogonality(&reduced, 1e-9));

    let internal: Vec<usize> = (0..n).filter(|d| !interface.contains(d)).collect();
    let ni = internal.len();
    let kii = gather(&k, n, &internal, &internal);
    let kib = gather(&k, n, &internal, &interface);
    let kbi = gather(&k, n, &interface, &internal);
    let mut schur = gather(&k, n, &interface, &interface);
    let x = solve_linear_multi(&kii, &kib, ni, nr);
    for i in 0..nr {
        for j in 0..nr {
            let mut value = 0.0;
            for p in 0..ni {
                value += kbi[i * ni + p] * x[p * nr + j];
            }
            schur[i * nr + j] -= value;
        }
    }
    let scale = max_abs(&schur);
    for i in 0..nr * nr {
        assert!(
            (reduced.k[i] - schur[i]).abs() <= 1e-10 * scale,
            "K_r[{i}] = {:.16e}, independent {:.16e}",
            reduced.k[i],
            schur[i]
        );
    }
}

/// Analytic fixed-fixed bar eigenvalues, used to validate the Craig-Bampton
/// fixed-interface eigensolver at a size representative of the internal
/// partition of `beampsuper2`/`segmentsuper`.
fn bar_eigenvalues(nnode: usize, count: usize) -> Vec<f64> {
    let segments = (nnode - 1) as f64;
    let h = 1.0 / segments;
    (1..=count)
        .map(|k| {
            let theta = k as f64 * std::f64::consts::PI / segments;
            6.0 * (1.0 - theta.cos()) / (h * h * (2.0 + theta.cos()))
        })
        .collect()
}

/// Craig-Bampton at 302 nodes (300 fixed-interface dofs, one more than the
/// 300-dof internal partition of `beampsuper2`'s 3D mesh) against the exact
/// consistent-mass bar eigenvalues; also verifies the Galerkin identities and
/// the conditioning of the reduced system.
#[test]
fn craig_bampton_300_internal_dofs_analytic_and_conditioned() {
    let nnode = 302;
    let modes = 8;
    let (k, m, _h) = axial_bar(nnode);
    let interface = [0usize, nnode - 1];
    let reduced = craig_bampton(&k, &m, &interface, modes).expect("large CB reduction");
    let nr = reduced.n_reduced();
    assert_eq!(nr, 2 + modes);

    let reference = bar_eigenvalues(nnode, modes);
    let eigenvalues = reduced.eigenvalues.as_ref().expect("eigenvalues");
    for (i, (got, want)) in eigenvalues.iter().zip(&reference).enumerate() {
        assert!(
            relative(*got, *want) < 1e-9,
            "mode {i}: {got:.12e} vs analytic {want:.12e}"
        );
    }

    let projected_k = project(&k, &reduced.transform, nnode, nr);
    let projected_m = project(&m, &reduced.transform, nnode, nr);
    let reduced_m = reduced.m.as_ref().expect("mass");
    let scale_k = max_abs(&reduced.k);
    let scale_m = max_abs(reduced_m);
    for i in 0..nr * nr {
        assert!((projected_k[i] - reduced.k[i]).abs() <= 1e-10 * scale_k);
        assert!((projected_m[i] - reduced_m[i]).abs() <= 1e-10 * scale_m);
    }
    assert!(check_orthogonality(&reduced, 1e-8));

    // The free-free bar keeps a rigid-body mode, so the reduced matrix is
    // singular; ground the first interface dof to obtain the SPD system that
    // a cantilever analysis would use, then check its conditioning.
    let keep: Vec<usize> = (1..nr).collect();
    let grounded = gather(&reduced.k, nr, &keep, &keep);
    let condition = condition_estimate(&grounded, keep.len(), 40);
    assert!(
        condition < 1e9,
        "reduced CB system is too ill-conditioned: {condition:e}"
    );
}

/// A representative-size (200-dof) Guyan reduction must preserve a
/// well-conditioned reduced system and pass the orthogonality check.
#[test]
fn guyan_200_dof_check_orthogonality_and_recovery() {
    let nnode = 201;
    let (mut k, _m, _h) = axial_bar(nnode);
    // Ground the free-free bar (unit diagonal) so both the full and the
    // reduced system are SPD and have a finite condition number.
    for i in 0..nnode {
        k[i * nnode + i] += 1.0;
    }
    let interface: Vec<usize> = vec![0, 50, 100, 150, nnode - 1];
    let reduced = guyan(&k, None, &interface).expect("200-dof reduction");
    let nr = interface.len();
    assert!(check_orthogonality(&reduced, 1e-9));
    let condition = condition_estimate(&reduced.k, nr, 40);
    assert!(condition < 1e9, "condition {condition:e}");

    let mut f = vec![0.0; nnode];
    for (j, &dof) in interface.iter().enumerate() {
        f[dof] = 1.0 + j as f64;
    }
    let reference = solve_linear(&k, &f, nnode);
    let rhs: Vec<f64> = interface.iter().map(|&d| f[d]).collect();
    let q = solve_linear(&reduced.k, &rhs, nr);
    let u = recover(&reduced, &q).expect("recovery");
    let scale = max_abs(&reference);
    for i in 0..nnode {
        assert!(
            (u[i] - reference[i]).abs() <= 1e-10 * scale,
            "u[{i}] = {:.16e}, independent {:.16e}",
            u[i],
            reference[i]
        );
    }
}
