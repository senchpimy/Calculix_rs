//! Parser regressions for `*CONTROLS`/`*STATIC` schedules, `*NORMAL`,
//! `*CONTACT DAMPING` and the `ADJUST=` semantics of `*CONTACT PAIR`.
//!
//! References: `../src/controlss.f`, `statics.f`, `normals.f`,
//! `contactdampings.f`, `contactpairs.f`, `adjustcontactnodes.f` and the decks
//! `truss2`, `shellnor`, `contdamp1`–`3`, `punch1`, `punch2`.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::Model;

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// `*STATIC` schedule and `*CONTROLS, PARAMETERS=TIME INCREMENTATION`
// ---------------------------------------------------------------------------

#[test]
fn truss2_static_schedule_and_time_incrementation_controls() {
    // `truss2` step 1 has a data-less `*STATIC`; `statics.f` then uses the
    // nonlinear defaults (1, 1) and `controlss.f` reads the two control lines.
    let model = parse_real("truss2.inp");
    let step = &model.steps[0];
    let schedule = step.static_schedule.expect("static schedule");
    assert_eq!(schedule.initial, 1.0);
    assert_eq!(schedule.period, 1.0);
    assert_eq!(schedule.min_increment, 1.0e-6);
    assert_eq!(schedule.max_increment, 1.0e30);
    assert!(!schedule.direct);
    // No `*STATIC` data line: `time_increment` stays `None` so the linear
    // solver keeps its single-increment default; the schedule has the
    // nonlinear defaults for the driver.
    assert_eq!(step.time_increment, None);

    let controls = step.controls.as_ref().expect("*CONTROLS");
    assert!(
        controls
            .parameters
            .iter()
            .any(|parameter| parameter == "TIMEINCREMENTATION")
    );
    let time = controls
        .time_incrementation
        .as_ref()
        .expect("time incrementation parameters");
    assert_eq!(
        time.iteration_limits,
        [
            Some(30),
            Some(30),
            Some(9),
            Some(100),
            Some(30),
            Some(10),
            None,
            Some(5)
        ]
    );
    assert_eq!(
        time.convergence_factors,
        [
            Some(0.25),
            Some(0.5),
            Some(0.75),
            Some(0.85),
            None,
            None,
            Some(1.5),
            None
        ]
    );

    // Step 2 has an explicit `0.5,1.` schedule: automatic stepping defaults.
    let schedule = model.steps[1]
        .static_schedule
        .expect("second static schedule");
    assert_eq!(schedule.initial, 0.5);
    assert_eq!(schedule.period, 1.0);
    assert_eq!(schedule.min_increment, 1.0e-6);
    assert_eq!(schedule.max_increment, 1.0e30);
}

#[test]
fn static_direct_schedule_keeps_the_given_limits() {
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
*ELEMENT, TYPE=T3D2, ELSET=EALL
1,1,2
*STEP
*STATIC,DIRECT
0.1,1.0,1e-4,0.2
*END STEP
",
    )
    .unwrap();
    let step = &model.steps[0];
    let schedule = step.static_schedule.expect("schedule");
    assert!(schedule.direct);
    assert_eq!(schedule.initial, 0.1);
    assert_eq!(schedule.period, 1.0);
    assert_eq!(schedule.min_increment, 1.0e-4);
    assert_eq!(schedule.max_increment, 0.2);
}

// ---------------------------------------------------------------------------
// `*NORMAL`
// ---------------------------------------------------------------------------

#[test]
fn shellnor_user_normals_are_stored_and_normalized() {
    let model = parse_real("shellnor.inp");
    assert_eq!(model.shell_normals.len(), 6);
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    for normal in model.shell_normals.values() {
        assert!((norm(*normal) - 1.0).abs() < 1e-12, "{normal:?}");
    }
    // `1,1,-0.1,1.,0.` -> element 1 node 1, normalised.
    let element = model
        .elements
        .iter()
        .position(|element| element.id == 1)
        .unwrap();
    let node = model.node_index(1).unwrap();
    let expected = [
        -0.1 / (0.1_f64 * 0.1 + 1.0).sqrt(),
        1.0 / (0.1_f64 * 0.1 + 1.0).sqrt(),
        0.0,
    ];
    assert_eq!(model.shell_normals.get(&(element, node)), Some(&expected));

    // A zero-length card is discarded instead of producing NaN.
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,0.,1.,0.
*ELEMENT, TYPE=S3, ELSET=EALL
1,1,2,3
*NORMAL
1,1,0.,0.,0.
",
    )
    .unwrap();
    assert!(model.shell_normals.is_empty());
}

// ---------------------------------------------------------------------------
// `*CONTACT DAMPING`
// ---------------------------------------------------------------------------

#[test]
fn contact_damping_normal_and_tangent_fraction() {
    // `contdamp1`: normal damping only.
    let model = parse_real("contdamp1.inp");
    let interaction = model.interaction("SI1").expect("SI1");
    let damping = interaction.contact_damping.expect("contact damping");
    assert_eq!(damping.normal, 2.5e-4);
    assert_eq!(damping.tangent_fraction, 0.0);
    assert_eq!(damping.tangential(), 0.0);

    // `contdamp2`: `TANGENTFRACTION=1.` scales the normal coefficient.
    let model = parse_real("contdamp2.inp");
    let damping = model
        .interaction("SI1")
        .expect("SI1")
        .contact_damping
        .expect("contact damping");
    assert_eq!(damping.normal, 5.0e-5);
    assert_eq!(damping.tangent_fraction, 1.0);
    assert_eq!(damping.tangential(), 5.0e-5);

    // `contdamp3` stores the same law; last data line would win in the Fortran.
    let model = parse_real("contdamp3.inp");
    assert!(model.interaction("SI1").unwrap().contact_damping.is_some());
}

// ---------------------------------------------------------------------------
// `ADJUST=CONTACT` vs numeric `ADJUST=n`
// ---------------------------------------------------------------------------

#[test]
fn punch_adjust_numeric_and_node_set_semantics() {
    // `punch1`: numeric distance limit on the slave surface.
    let model = parse_real("punch1.inp");
    let pair = model
        .contact_pairs
        .iter()
        .find(|pair| pair.adjust.is_some())
        .expect("numeric ADJUST");
    assert_eq!(pair.adjust, Some(0.005));
    assert_eq!(pair.adjust_set, None);
    let request = model
        .adjust
        .iter()
        .find(|request| request.value == Some(0.005))
        .expect("canonical numeric record");
    assert_eq!(request.surface.as_deref(), Some("SSLAV"));
    assert_eq!(request.nset, None);

    // `punch2`: `ADJUST=CONTACT` is the ordinary `*NSET,NSET=CONTACT`, used
    // without a distance limit (`adjustcontactnodes.f` `iset != 0` branch).
    let model = parse_real("punch2.inp");
    let pair = model
        .contact_pairs
        .iter()
        .find(|pair| pair.adjust_set.is_some())
        .expect("set ADJUST");
    assert_eq!(pair.adjust, None);
    assert_eq!(pair.adjust_set.as_deref(), Some("CONTACT"));
    let request = model
        .adjust
        .iter()
        .find(|request| request.nset.as_deref() == Some("CONTACT"))
        .expect("canonical set record");
    assert_eq!(request.surface, None);
    assert_eq!(request.value, None);
    let mut expected = model.node_set("CONTACT").expect("CONTACT set").clone();
    expected.sort_unstable();
    expected.dedup();
    let mut nodes = request.nodes.clone();
    nodes.sort_unstable();
    nodes.dedup();
    assert_eq!(nodes, expected);
    // The canonical set record has no surface: the solver must apply it to
    // these nodes only (the old duplicate used `surface = SSLAV`, i.e. every
    // slave node).
}
