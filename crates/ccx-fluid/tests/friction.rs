//! Friction-factor, labyrinth and discharge-coefficient tests.

use ccx_fluid::{
    FrictionLaw, friction_factor, labyrinth_radius_correction, lichtarowicz_discharge_coefficient,
};

#[test]
fn laminar_friction_is_64_over_re() {
    for re in [1.0, 100.0, 999.0, 1999.0] {
        let f = friction_factor(re, 0.0, FrictionLaw::Laminar);
        assert!((f - 64.0 / re).abs() < 1e-12);
    }
}

#[test]
fn constant_law_and_zero_reynolds() {
    let f = friction_factor(123.0, 0.0, FrictionLaw::Constant(0.031));
    assert_eq!(f, 0.031);
    assert!(friction_factor(0.0, 0.0, FrictionLaw::Laminar).is_infinite());
}

#[test]
fn colebrook_matches_an_independent_bisection() {
    // Independent reference: solve 1/sqrt(f) = -2 log10(rel/3.7 + 2.51/(Re sqrt f))
    // by bisection on g(f) = 1/sqrt(f) + 2 log10(...).
    fn reference(re: f64, rel: f64) -> f64 {
        let g = |f: f64| {
            let s = f.sqrt();
            1.0 / s + 2.0 * (rel / 3.7 + 2.51 / (re * s)).log10()
        };
        let mut lo = 1e-6;
        let mut hi = 1.0;
        assert!(g(lo) > 0.0 && g(hi) < 0.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if g(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
    for (re, rel) in [
        (4000.0, 0.0),
        (1.0e4, 0.0),
        (1.0e5, 1.0e-4),
        (1.0e6, 1.0e-3),
        (1.0e7, 0.02),
    ] {
        let got = friction_factor(re, rel, FrictionLaw::Colebrook);
        let want = reference(re, rel);
        // The Fortran Newton loop stops at a 1e-3 relative decrement, so
        // the tabulated value is slightly less converged than the
        // bisection reference.
        assert!(
            (got - want).abs() < 5e-4 * want,
            "Re={re}, rel={rel}: got {got}, want {want}"
        );
    }
}

#[test]
fn moody_is_the_haaland_initial_value() {
    for (re, rel) in [(1.0e4, 0.0), (1.0e5, 1.0e-3), (1.0e6, 0.01)] {
        let got = friction_factor(re, rel, FrictionLaw::Moody);
        let want = (-1.8 * (6.9 / re + (rel / 3.7_f64).powf(1.11)).log10()).powi(-2);
        assert!((got - want).abs() < 1e-12);
    }
}

#[test]
fn transition_is_continuous_at_the_end_points() {
    let laminar = friction_factor(2000.0, 0.0, FrictionLaw::Colebrook);
    let turbulent = friction_factor(4000.0, 0.0, FrictionLaw::Colebrook);
    // At Re=2000 the source takes the turbulent branch, at Re=4000 the
    // interpolation ends exactly on the turbulent value.
    assert!((friction_factor(3999.999, 0.0, FrictionLaw::Colebrook) - turbulent).abs() < 1e-5);
    assert!(
        (friction_factor(2000.0 + 1e-9, 0.0, FrictionLaw::Colebrook) - 64.0 / 2000.0).abs() < 1e-6
    );
    assert!(laminar.is_finite());
}

#[test]
fn labyrinth_radius_tables_and_interpolation() {
    // Below the second table point the Fortran `ident` returns table entry 1.
    assert_eq!(labyrinth_radius_correction(0.03, 1.0, false).unwrap(), 1.0);
    // Between 0.05 and 1.0 the routine interpolates linearly.
    let got = labyrinth_radius_correction(0.07, 1.0, false).unwrap();
    let want = 1.025 + (1.10 - 1.025) * (0.07 - 0.05) / 0.05;
    assert!((got - want).abs() < 1e-14, "got {got}, want {want}");
    // Stepped labyrinth table.
    let got = labyrinth_radius_correction(0.07, 1.0, true).unwrap();
    let want = 1.10 + (1.15 - 1.10) * (0.07 - 0.05) / 0.025;
    assert!((got - want).abs() < 1e-14);
    assert_eq!(labyrinth_radius_correction(0.5, 1.0, false).unwrap(), 1.127);
    assert!(labyrinth_radius_correction(0.1, 0.0, false).is_err());
}

#[test]
fn lichtarowicz_matches_its_own_fixed_point_definition() {
    let (cdu, re, amod, bdh) = (0.8, 1.0e5, 0.5, 0.1);
    let got = lichtarowicz_discharge_coefficient(cdu, re, amod, bdh).unwrap();
    // Independent transcription of src/cd_lichtarowicz.f.
    let root = (1.0 - amod * amod).sqrt();
    let a1 = 20.0 / (re * root) * (1.0 + 2.25 * bdh);
    let mut cd0 = cdu;
    let mut cd = cdu;
    for _ in 0..500 {
        cd = cd0;
        let log_arg = 0.00015 * re * root / cd;
        let eps = 0.005 * bdh / (1.0 + 7.5 * log_arg.log10().powi(2));
        let base = 1.0 / cdu - eps;
        cd = 2.0 / (base + (base * base + 4.0 * a1).sqrt());
        if (cd - cd0).abs() < 1e-3 {
            break;
        }
        cd0 = cd;
    }
    assert!((got - cd).abs() < 1e-12, "got {got}, want {cd}");
    assert!(lichtarowicz_discharge_coefficient(0.8, 0.0, 0.5, 0.1).is_err());
}
