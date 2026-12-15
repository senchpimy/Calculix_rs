//! Mohr-Coulomb, `*EXPANSION, ZERO=`, modal heat transfer and the richer
//! `*CHANGE ...` records.
//!
//! References: `../src/mohrcoulombs.f`, `mohrcoulombhardenings.f`,
//! `expansions.f`, `heattransfers.f`, `changeplastics.f`,
//! `changefrictions.f`, `changesurfacebehaviors.f`.

use std::path::{Path, PathBuf};

use ccx_input::parse_file;
use ccx_model::{HardeningKind, HeatTransferOptions, Model, ModelChangeKind, PressureOverclosure};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// Mohr-Coulomb
// ---------------------------------------------------------------------------

#[test]
fn mohr_coulomb_angles_and_hardening_from_decks() {
    // mohr1: phi=20, psi=0; hardening 0 at eps 0 and 0 at eps 1.
    let model = parse_real("mohr1.inp");
    let material = model
        .materials
        .iter()
        .find(|material| material.name == "MC")
        .expect("MC material");
    let mohr = material.mohr_coulomb.as_ref().expect("mohr coulomb");
    assert_eq!(mohr.friction_angle, 20.0);
    assert_eq!(mohr.dilation_angle, 0.0);
    assert_eq!(mohr.cohesion, 0.0);
    assert_eq!(
        mohr.table,
        [ccx_model::MohrCoulombRow {
            friction_angle: 20.0,
            dilation_angle: 0.0,
            temperature: 0.0
        }]
    );
    let hardening = mohr.hardening.as_ref().expect("hardening");
    assert_eq!(hardening.rows.len(), 2);
    assert_eq!(hardening.rows[0].plastic_strain, 0.0);
    assert_eq!(hardening.rows[1].plastic_strain, 1.0);
    let (k, m) = mohr.coefficients();
    assert!(
        (k - (1.0 + 20.0_f64.to_radians().sin()) / (1.0 - 20.0_f64.to_radians().sin())).abs()
            < 1e-12
    );
    assert_eq!(m, 1.0, "psi=0 gives m=1");

    // mohr2: phi=psi=10, hardening 10 at eps 0 and 100 at eps 1.
    let model = parse_real("mohr2.inp");
    let mohr = model
        .materials
        .iter()
        .find_map(|material| material.mohr_coulomb.as_ref())
        .expect("mohr2 coulomb");
    assert_eq!(mohr.friction_angle, 10.0);
    assert_eq!(mohr.dilation_angle, 10.0);
    assert_eq!(mohr.cohesion, 10.0);
    let (k, m) = mohr.coefficients();
    assert!((k - m).abs() < 1e-12, "phi=psi is associative");
    let hardening = mohr.hardening.as_ref().expect("hardening");
    assert_eq!(
        hardening
            .rows
            .iter()
            .map(|row| (row.plastic_strain, row.cohesion))
            .collect::<Vec<_>>(),
        [(0.0, 10.0), (1.0, 100.0)]
    );
    assert_eq!(hardening.initial_cohesion(), Some(10.0));
}

// ---------------------------------------------------------------------------
// `*EXPANSION, ZERO=`
// ---------------------------------------------------------------------------

#[test]
fn expansion_zero_temperature_is_stored() {
    for (name, zero) in [
        ("beamt3.inp", 293.0),
        ("beam8t.inp", 293.0),
        ("contactdeleteelement.inp", 20.0),
        ("beamt4.inp", 0.0),
    ] {
        let model = parse_real(name);
        assert!(
            model
                .materials
                .iter()
                .any(|material| material.expansion_zero == Some(zero)),
            "{name}: expansion_zero {zero} missing"
        );
    }
    // No ZERO= parameter: None means the default 0.0.
    let model = parse_real("beam20t.inp");
    assert!(
        model
            .materials
            .iter()
            .filter(|material| material.expansion.is_some())
            .all(|material| material.expansion_zero.is_none())
    );
}

// ---------------------------------------------------------------------------
// Modal heat transfer
// ---------------------------------------------------------------------------

#[test]
fn modal_heat_transfer_flags_from_decks() {
    // aircolumn: *HEAT TRANSFER,FREQUENCY / 7
    let model = parse_real("aircolumn.inp");
    let options = model.steps[0]
        .heat_transfer
        .expect("aircolumn heat transfer");
    assert!(options.frequency);
    assert!(!options.modal_dynamic);
    assert_eq!(options.nev, Some(7));
    assert_eq!(options.dt, None);
    assert_eq!(options.period, 0.0);

    // acou1: FREQUENCY,STORAGE=YES / 10 followed by MODAL DYNAMIC / 1e-3,1e-1
    let model = parse_real("acou1.inp");
    let frequency = model.steps[0].heat_transfer.expect("frequency step");
    assert!(frequency.frequency);
    assert!(frequency.storage);
    assert_eq!(frequency.nev, Some(10));
    let modal = model.steps[1].heat_transfer.expect("modal dynamic step");
    assert!(modal.modal_dynamic);
    assert!(!modal.frequency);
    assert_eq!(modal.dt, Some(1.0e-3));
    assert_eq!(modal.period, 1.0e-1);

    // acou2: FREQUENCY / 10
    let model = parse_real("acou2.inp");
    let options = model.steps[0].heat_transfer.expect("acou2 frequency");
    assert!(options.frequency);
    assert_eq!(options.nev, Some(10));
}

// ---------------------------------------------------------------------------
// Rich `*CHANGE ...` records
// ---------------------------------------------------------------------------

#[test]
fn change_plastic_carries_the_new_table() {
    // anipla5: *CHANGE MATERIAL,NAME=EL then *CHANGE PLASTIC / 0.,0. / 0.,1.01
    let model = parse_real("anipla5.inp");
    let change = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::Plastic { material, table } => Some((material, table)),
            _ => None,
        })
        .expect("change plastic");
    assert_eq!(change.0, "EL");
    assert_eq!(change.1.hardening, HardeningKind::Isotropic);
    assert_eq!(change.1.yield_stress, [(0.0, 0.0), (1.01, 0.0)]);

    // beampiso2: rows `0.,0.` and `0.,100.` (yield stress, plastic strain).
    let model = parse_real("beampiso2.inp");
    let table = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::Plastic { table, .. } => Some(table),
            _ => None,
        })
        .expect("change plastic");
    assert_eq!(table.yield_stress, [(0.0, 0.0), (100.0, 0.0)]);
}

#[test]
fn change_friction_and_surface_behavior_carry_their_data() {
    // changefric: *CHANGE FRICTION,INTERACTION=SI1 then *FRICTION 0.2, 1.e3
    let model = parse_real("changefric.inp");
    let (interaction, friction) = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::Friction {
                interaction,
                friction,
            } => Some((interaction, *friction)),
            _ => None,
        })
        .expect("change friction");
    assert_eq!(interaction, "SI1");
    assert_eq!(friction.coefficient, 0.2);
    assert_eq!(friction.stick_slope, Some(1.0e3));

    // friction2: 0.1, 80
    let model = parse_real("friction2.inp");
    let friction = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::Friction { friction, .. } => Some(*friction),
            _ => None,
        })
        .expect("change friction");
    assert_eq!(friction.coefficient, 0.1);
    assert_eq!(friction.stick_slope, Some(80.0));

    // changesurfbeh: LINEAR with k=1e9.
    let model = parse_real("changesurfbeh.inp");
    let (interaction, behavior) = model
        .changes
        .iter()
        .find_map(|change| match &change.kind {
            ModelChangeKind::SurfaceBehavior {
                interaction,
                behavior,
            } => Some((interaction, behavior)),
            _ => None,
        })
        .expect("change surface behavior");
    assert_eq!(interaction, "SI1");
    assert_eq!(behavior.pressure_overclosure, PressureOverclosure::Linear);
    assert_eq!(behavior.k, Some(1.0e9));

    // The global interaction still reflects the applied sub-card (legacy
    // parser behaviour).
    assert_eq!(
        model
            .interaction("SI1")
            .unwrap()
            .surface_behavior
            .as_ref()
            .unwrap()
            .k,
        Some(1.0e9)
    );
}

#[test]
fn heat_transfer_options_are_copyable_and_defaulted() {
    let options = HeatTransferOptions::default();
    assert!(!options.steady);
    assert!(!options.frequency);
    assert!(!options.modal_dynamic);
    assert!(!options.storage);
    assert_eq!(options.nev, None);
}
