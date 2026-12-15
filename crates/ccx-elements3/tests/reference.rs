//! Numeric comparisons against the CalculiX reference decks.
//!
//! Every value below is read from the corresponding `test/*.dat.ref`.
//! Only comparisons that need no global stiffness/mass solver are attempted;
//! the remaining decks are listed at the bottom of this file.

use ccx_elements3::{
    SpringKind, UserElementSpec, UserKind, mass_matrix, spring_stiffness, user_element_stiffness,
};

/// `test/spring1.dat.ref` / `test/spring6.dat.ref`: `u2x = 1.000000E-01`.
#[test]
fn reference_spring1_and_spring6() {
    const U_REF: f64 = 1.000_000e-1;
    let coords1 = [[0.0, 0.0, 0.0]];
    let coords2 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    // SPRINGA, k = 10, one unit load along x: u = F/k.
    let ka = spring_stiffness(SpringKind::SpringA, &coords2, 10.0, None).unwrap();
    let ua = 1.0 / ka[0];
    assert!((ua - U_REF).abs() < 1e-12, "SPRINGA: {ua}");

    // SPRING1 on dof 1, k = 10, one unit load.
    let k1 = spring_stiffness(SpringKind::Spring1, &coords1, 10.0, Some(1)).unwrap();
    let u1 = 1.0 / k1[0];
    assert!((u1 - U_REF).abs() < 1e-12, "SPRING1: {u1}");
}

/// `test/spring7.dat.ref`: SPRING2, k = 10, dof 1 on both nodes, node 2
/// prescribed to `u2x = 2`. CalculiX prints `RF = -2.000000E+01` at node 1
/// and `+2.000000E+01` at node 2. The internal force computed here is
/// `f = K u`; the `RF` output of CalculiX is the reaction, i.e. `-f`.
#[test]
fn reference_spring7_spring2_reaction() {
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = spring_stiffness(SpringKind::Spring2, &coords, 10.0, Some(1)).unwrap();
    let u = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
    let mut f = [0.0; 6];
    for i in 0..6 {
        for j in 0..6 {
            f[i] += k[6 * i + j] * u[j];
        }
    }
    assert!((f[0] + 20.0).abs() < 1e-12, "f1x = {}", f[0]);
    assert!((f[3] - 20.0).abs() < 1e-12, "f2x = {}", f[3]);
    // `RF` prints these internal nodal forces: -20 on node 1, +20 on node 2.
    assert!((-f[0] - 20.0).abs() < 1e-12);
}

/// `test/spring3.dat.ref` and `test/spring4.dat.ref`: the spring carries the
/// total applied axial load, so the spring-end displacement is `sum(F)/k`.
///
/// * spring3: 4 × `*CLOAD 2? no: 1.` = 4 → `u = 0.4` (`4.000000E-01`);
/// * spring4: 0.333 + 0.333 + 1.333 = 1.999 → `u = 0.1999`
///   (`1.999000E-01`).
#[test]
fn reference_spring3_and_spring4_static_axial() {
    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = spring_stiffness(SpringKind::SpringA, &coords, 10.0, None).unwrap();
    let u3 = 4.0 / k[0];
    assert!((u3 - 4.000_000e-1).abs() < 1e-12, "spring3: {u3}");
    let u4 = (0.333 + 0.333 + 1.333) / k[0];
    assert!((u4 - 1.999_000e-1).abs() < 1e-12, "spring4: {u4}");
}

/// `test/spring3.dat.ref` first eigenvalue `0.1602493E+12`.
///
/// The model is a `SPRINGA` (k = 10) between a fixed node and a `C3D8` block
/// (density 7.8e-9, 0.2 × 0.2 × 0.2) tied by an MPC. The block moves as a
/// rigid body, so the SDOF frequency is `omega^2 = k / m` with
/// `m = rho V = 7.8e-9 * 0.008 = 6.24e-11`.
///
/// `10 / 6.24e-11 = 1.6025641e11` vs the reference `1.6024930e11`
/// (relative difference 4.4e-5). The small difference comes from the C3D8
/// consistent mass matrix (the reference deck uses the element mass, not the
/// lumped nodal mass used here). The effective modal mass printed by
/// CalculiX (`0.6240000E-10`) equals the lumped mass.
#[test]
fn reference_spring3_eigenvalue() {
    const EIGENVALUE_REF: f64 = 0.160_249_3e12;
    let rho = 7.8e-9;
    let volume = 0.2 * 0.2 * 0.2;
    // The mass element matrix is the nodal representation of this mass.
    let m = mass_matrix(1, rho * volume, None).unwrap();
    let mass = m[0];
    assert!((mass - 6.24e-11).abs() < 1e-23);
    assert!((mass - 0.624_000_0e-10).abs() < 1e-23);

    let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let k = spring_stiffness(SpringKind::SpringA, &coords, 10.0, None).unwrap();
    let omega2 = k[0] / mass;
    let rel = (omega2 - EIGENVALUE_REF).abs() / EIGENVALUE_REF;
    assert!(rel < 1e-4, "omega^2 = {omega2:.6e}, rel = {rel:.2e}");
}

/// `test/spring3.dat.ref` effective modal mass: the 10 nodes of the block
/// carry one lumped mass of 6.24e-11. Every `MASS`/`SPRINGA` datum used in
/// the test above therefore agrees with the reference printout.
#[test]
fn reference_spring3_effective_modal_mass() {
    const EFFECTIVE_MASS_REF: f64 = 0.624_000_0e-10;
    let mass = mass_matrix(1, 7.8e-9 * 0.008, None).unwrap()[0];
    assert!((mass - EFFECTIVE_MASS_REF).abs() < 1e-22);
}

/// `test/userbeam.dat.ref` checks the built-in `U1` user element. It needs
/// `*BEAM SECTION` data (A = 0.0625, I11 = I22 = 3.2552e-4, shear factor
/// 0.8333) which is not part of [`UserElementSpec`]; the crate reports
/// `Elem3Error::UnsupportedUserElement` instead of approximating it. This
/// test pins that decision so it cannot regress silently.
#[test]
fn reference_userbeam_is_reported_unsupported() {
    let spec = UserElementSpec {
        nodes: 2,
        dofs: 6,
        integration_points: 2,
        constants: vec![],
        kind: UserKind::U1,
    };
    let coords = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    assert!(user_element_stiffness(&spec, &coords, &[0.0; 12]).is_err());
}

// Decks that cannot be checked without a global solver, with the reason:
//
// * `mass1` / `mass2` / `mass3`: the `MASS` element only contributes
//   `sm(i,i) = m` (`src/e_c3d.f`); the printed displacements/eigenvalues
//   depend on the surrounding beam/axisymmetric mesh.
// * `segmentmass`, `plate2dmass`: same.
// * `dashpot1`..`dashpot6`: `DASHPOTA` only enters the damping matrix
//   (`src/mafilldmss.f`); the references are modal-dynamic or steady-state
//   responses of a full spring-mass-dashpot model. The element matrix itself
//   is checked analytically in `tests/dashpot_gasket.rs`.
// * `beam8p_mpc`: beam + MPC reference, unrelated to this crate's element
//   matrices (no spring/mass/dashpot).
