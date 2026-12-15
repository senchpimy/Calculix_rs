//! Tests of the explicit-dynamics contact helpers
//! (`calcstabletimeinccont.f`, `springforc_f2f.f`, `nonlingeo.c`).

use ccx_contact::{
    CONTACT_SAFETY_FACTOR, ContactScalingOptions, ContactSpringKind, ExplicitContactError,
    contact_spring_stable_increment, explicit_critom, explicit_increment_times,
    scale_contact_springs, select_explicit_increment,
};

#[test]
fn critom_matches_calcstabletimeinccont() {
    // damping = 0: bet = (1-a)^2/4, gam = 1/2-a,
    // critom = 0.98*sqrt(2*(gam+2a(gam-bet)))/(gam+2a(gam-bet)).
    let c0 = explicit_critom(0.0).unwrap();
    assert!((c0 - 1.96).abs() < 1e-14, "critom(0)={c0}");
    let alpha: f64 = -0.05;
    let bet = (1.0 - alpha).powi(2) / 4.0;
    let gam = 0.5 - alpha;
    let denom = gam + 2.0 * alpha * (gam - bet);
    let expected = 0.98 * (2.0 * denom).sqrt() / denom;
    let got = explicit_critom(alpha).unwrap();
    assert!((got - expected).abs() < 1e-14);
    assert!(matches!(
        explicit_critom(f64::NAN),
        Err(ExplicitContactError::NonFinite("alpha"))
    ));
}

#[test]
fn contact_spring_stable_increment_matches_source_formula() {
    let k = 1.0e7;
    let area = 0.01;
    let m = 5.0e-11;

    for (kind, springfac) in [
        (ContactSpringKind::NodeToFace, 1.0),
        (ContactSpringKind::FaceToFace, 0.1),
    ] {
        assert_eq!(kind.spring_factor(), springfac);
        // For node-to-face the slave side is summed (a single node here);
        // for face-to-face both sides are averaged. With one node per side
        // both give the same formula with `m_m = m_s = m`.
        let dt = contact_spring_stable_increment(kind, k, area, &[m], &[m], 0.0)
            .unwrap()
            .unwrap();
        let critom = explicit_critom(0.0).unwrap();
        let mm = m / 2.0;
        let ms = m / 2.0;
        let expected = springfac * critom * (mm * ms / ((mm + ms) * k * area)).sqrt();
        assert!(
            (dt - expected).abs() <= 1e-15 * expected,
            "{kind:?}: dt={dt:e}, expected={expected:e}"
        );
    }

    // Master average: `springmm = sum / n_master`; the slave side is a sum
    // for N2F. With [2m, 4m] master average is 3m; slave [m] -> sum m.
    let mm = 3.0 * m / 2.0;
    let ms = m / 2.0;
    let critom = explicit_critom(0.0).unwrap();
    let expected = critom * (mm * ms / ((mm + ms) * k * area)).sqrt();
    let got = contact_spring_stable_increment(
        ContactSpringKind::NodeToFace,
        k,
        area,
        &[2.0 * m, 4.0 * m],
        &[m],
        0.0,
    )
    .unwrap()
    .unwrap();
    assert!((got - expected).abs() <= 1e-15 * expected);

    // A zero side inherits the other side (`springmm <= 0 -> springmm=springms`).
    let got_fallback = contact_spring_stable_increment(
        ContactSpringKind::FaceToFace,
        k,
        area,
        &[0.0, 0.0],
        &[m, m],
        0.0,
    )
    .unwrap()
    .unwrap();
    let mm = m / 2.0;
    let expected_fallback = 0.1 * critom * (mm * mm / ((2.0 * mm) * k * area)).sqrt();
    assert!((got_fallback - expected_fallback).abs() <= 1e-15 * expected_fallback);

    // Both sides without inertia: source `cycle` -> None.
    assert_eq!(
        contact_spring_stable_increment(
            ContactSpringKind::NodeToFace,
            k,
            area,
            &[0.0],
            &[0.0],
            0.0
        )
        .unwrap(),
        None
    );
    // Invalid inputs are rejected.
    assert!(
        contact_spring_stable_increment(ContactSpringKind::NodeToFace, 0.0, area, &[m], &[m], 0.0)
            .is_err()
    );
    assert!(
        contact_spring_stable_increment(ContactSpringKind::NodeToFace, k, area, &[], &[m], 0.0)
            .is_err()
    );
    assert!(
        contact_spring_stable_increment(ContactSpringKind::NodeToFace, k, area, &[-1.0], &[m], 0.0)
            .is_err()
    );
}

#[test]
fn contact12_like_springs_scale_stiffness_and_select_the_user_dt() {
    // Contact12-like face-to-face C3D20 values: K = 1e7, Gauss area ~4.4e-3,
    // nodal masses ~5e-11 and user minimum increment dtset = 1e-8.
    let k = 1.0e7;
    let area = 4.4e-3;
    let master_masses = [5.0e-11, 4.0e-11, 6.0e-11, 5.0e-11];
    let slave_masses = [5.0e-11, 4.5e-11, 5.5e-11, 4.0e-11];
    let raw = contact_spring_stable_increment(
        ContactSpringKind::FaceToFace,
        k,
        area,
        &master_masses,
        &slave_masses,
        0.0,
    )
    .unwrap()
    .unwrap();
    // Two springs: the second has half the masses, hence a smaller dt.
    let raw2 = raw / 2.0_f64.sqrt();
    let stable = [Some(raw), Some(raw2)];
    let dtset = 1.0e-8;
    let options = ContactScalingOptions::new(dtset, 0);
    let result = scale_contact_springs(&stable, &options).unwrap();
    assert!(result.contact_scaling_active);
    assert_eq!(result.mscalmethod, 2);
    assert_eq!(result.scaled_count, 2);
    assert_eq!(result.dtset, dtset);
    assert_eq!(result.scaling_target, dtset / CONTACT_SAFETY_FACTOR);
    assert_eq!(result.dtcont_raw, Some(raw2));
    assert!((result.dtcont - raw2 * CONTACT_SAFETY_FACTOR).abs() <= 1e-30);

    // Both normal stiffness and stick slope use the same factor; the
    // reduced spring recovers the target stable increment.
    let scale = result.smscale[1];
    assert!(scale > 0.0 && scale < 1.0);
    assert!(result.scaled[1]);
    let effective_normal = result.scaled_penalty(1, k * area);
    let effective_stick = result.scaled_penalty(1, 1.0e5 * area);
    assert!((effective_normal / (k * area) - scale).abs() < 1e-14);
    assert!((effective_stick / (1.0e5 * area) - scale).abs() < 1e-14);
    let scaled_dt = raw2 / scale.sqrt();
    assert!(
        (scaled_dt - result.scaling_target).abs() <= 1e-15 * result.scaling_target,
        "scaled dt {scaled_dt:e} target {:e}",
        result.scaling_target
    );

    // Automatic increment: `min(dtvol, dtcont)` below the user minimum is
    // replaced by `dtset` (nonlingeo.c); here dtcont < dtset.
    let selected =
        select_explicit_increment(1.0e6, result.dtcont, result.dtset, Some(1.0e6)).unwrap();
    assert_eq!(selected, dtset);
    // Without the user minimum the contact dtcont would be selected.
    let selected_contact =
        select_explicit_increment(1.0e6, result.dtcont, 1.0e-20, Some(1.0e6)).unwrap();
    assert_eq!(selected_contact, result.dtcont);
    // The upper clamp `tmax*tper` still applies.
    let clamped = select_explicit_increment(1.0e6, result.dtcont, 1.0e-20, Some(1.0e-10)).unwrap();
    assert_eq!(clamped, 1.0e-10);
}

#[test]
fn scaling_inactive_and_mscalmethod_transitions() {
    let raw = 1.0e-7;
    let stable = [Some(raw)];
    for (input, expected_output, comment) in [
        (0, 0, "no scaling stays none"),
        (1, 1, "volumetric scaling stays active"),
        (2, 0, "contact scaling turns off"),
        (3, 1, "contact+volumetric becomes volumetric only"),
    ] {
        let options = ContactScalingOptions::new(1.0e-8, input);
        let result = scale_contact_springs(&stable, &options).unwrap();
        assert!(!result.contact_scaling_active, "{comment}");
        assert_eq!(result.mscalmethod, expected_output, "{comment}");
        assert_eq!(result.smscale, vec![1.0], "{comment}");
        assert_eq!(result.dtcont, raw * CONTACT_SAFETY_FACTOR, "{comment}");
        assert_eq!(result.dtset, 1.0e-8, "{comment}");
    }
    // Volumetric -> volumetric+contact when reduction becomes necessary.
    let options = ContactScalingOptions::new(1.0e-7, 1);
    let result = scale_contact_springs(&[Some(1.0e-9)], &options).unwrap();
    assert!(result.contact_scaling_active);
    assert_eq!(result.mscalmethod, 3);
    // A spring already above the threshold keeps scale 1.
    let result = scale_contact_springs(&[Some(2.0e-7), Some(1.0e-10)], &options).unwrap();
    assert_eq!(result.smscale[0], 1.0);
    assert!(!result.scaled[0]);
    assert!(result.scaled[1]);
    assert_eq!(result.scaled_count, 1);
    // No springs / no inertia: no scaling, dtcont infinite.
    let result = scale_contact_springs(&[None, None], &options).unwrap();
    assert!(!result.contact_scaling_active);
    assert!(result.dtcont.is_infinite());
    assert_eq!(result.smscale, vec![1.0, 1.0]);
    // The source divergence guard `dtset/dtcont > 1e10`.
    let err = scale_contact_springs(&[Some(1.0e-30)], &ContactScalingOptions::new(1.0e-8, 0))
        .unwrap_err();
    assert!(matches!(err, ExplicitContactError::Divergence { .. }));
}

#[test]
fn explicit_schedule_keeps_the_final_pressure_increment() {
    // contact12: dt = 1e-8, period = 1e-6 -> 100 increments; CalculiX
    // appends increment 101 at the same end time (`0.1000000E-05` is
    // 1.0e-6) when the pressure ratio is below -0.05 (`nonlingeo.c`
    // "zero-size increment").
    let times = explicit_increment_times(1.0e-8, 1.0e-6, false).unwrap();
    assert_eq!(times.len(), 100);
    assert!((times[0] - 1.0e-8).abs() < 1e-22);
    assert!((times[99] - 1.0e-6).abs() < 1e-18);
    let appended = explicit_increment_times(1.0e-8, 1.0e-6, true).unwrap();
    assert_eq!(appended.len(), 101);
    assert_eq!(appended[99], appended[100]);
    assert!((appended[100] - 1.0e-6).abs() < 1e-20);

    // Non-integer ratio: the final increment is clamped to the period.
    let partial = explicit_increment_times(3.0, 10.0, false).unwrap();
    assert_eq!(partial, vec![3.0, 6.0, 9.0, 10.0]);
    let partial_appended = explicit_increment_times(3.0, 10.0, true).unwrap();
    assert_eq!(partial_appended, vec![3.0, 6.0, 9.0, 10.0, 10.0]);
    assert!(explicit_increment_times(0.0, 1.0, false).is_err());
}
