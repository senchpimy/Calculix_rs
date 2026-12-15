//! Reference check against `../test/oneel8ra.dat.ref`.
//!
//! `oneel8ra` is a single `C3D8` cube with a `*RADIATE` face (label `R1`,
//! sink temperature `-12`, emissivity `1`), `*PHYSICAL CONSTANTS,
//! ABSOLUTE ZERO=-273.15, STEFAN BOLTZMANN=5.669E-8` and a converged surface
//! temperature of `-9.507386E-01`.  This is *not* a cavity (no view factors
//! are needed), but it pins the two physical constants and the temperature
//! conversion used by the whole subsystem:
//!
//! ```text
//! q = eps sigma (T_abs^4 - T_env_abs^4)
//! ```
//!
//! The deck's heat flux output is `4.753693E+01 W/m^2` (first block of
//! `oneel8ra.dat.ref`).

use ccx_radiation::PhysicalConstants;

#[test]
fn oneel8ra_surface_flux_matches_dat_ref() {
    let constants = PhysicalConstants {
        absolute_zero: -273.15,
        stefan_boltzmann: 5.669e-8,
    };
    let surface = constants.absolute_temperature(-9.507386e-1);
    let environment = constants.absolute_temperature(-12.0);
    let q = constants.stefan_boltzmann * (surface.powi(4) - environment.powi(4));

    // 4.753693E+01 in the reference file.
    let expected = 47.53693;
    assert!(
        (q - expected).abs() < 1e-5 * expected,
        "q = {q}, expected {expected}"
    );
}
