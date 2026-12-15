//! Parser coverage for the advanced material/procedure cards:
//! `*VISCO`, `*RATE DEPENDENT`, `*DAMAGE INITIATION`, `*DAMAGE EVOLUTION`,
//! `*USER MATERIAL`, `*GAP`, `*GAP HEAT GENERATION`, the extended
//! `*COUPLED TEMPERATURE-DISPLACEMENT` options, `*MODEL CHANGE` details and
//! the remaining `*INITIAL CONDITIONS` variants.
//!
//! Every expectation is taken from the deck and from the reader quoted in the
//! test (`../src/*.f`).

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::{DamageCriterion, Model, ModelChangeKind, UserMaterialKind};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> Model {
    parse_file(&test_dir().join(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

fn element_change(model: &Model, index: usize) -> (bool, bool, Vec<usize>) {
    match &model.changes[index].kind {
        ModelChangeKind::Element {
            add,
            strain_free,
            elements,
            ..
        } => (*add, *strain_free, elements.clone()),
        other => panic!("expected an element model change, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------
// `*VISCO`
// ---------------------------------------------------------------------------

#[test]
fn visco_time_lines_from_reference_decks() {
    // `anipla.inp`: `*VISCO,CETOL=1.` / `0.1,1.` (`../src/viscos.f`).
    let model = parse_real("anipla.inp");
    let step = &model.steps[0];
    let visco = step.visco.as_ref().expect("*VISCO data");
    assert_eq!(visco.dt, Some(0.1));
    assert_eq!(visco.period, 1.0);
    assert_eq!(visco.cetol, Some(1.0));
    assert!(!visco.direct);
    // `tmin` defaults to min(tinc, 1e-6 tper); `tmax` defaults to 1e30.
    assert_eq!(visco.min_increment, 1.0e-6);
    assert_eq!(visco.max_increment, 1.0e30);
    // The period is exposed to the driver like `*STATIC`'s second field.
    assert_eq!(step.time_increment, Some(1.0));

    // `beamcr.inp`: `*VISCO,CETOL=8.e-4` / `0.001,0.001`.
    let model = parse_real("beamcr.inp");
    let visco = model.steps[0].visco.as_ref().expect("*VISCO data");
    assert_eq!(visco.dt, Some(0.001));
    assert_eq!(visco.period, 0.001);
    assert_eq!(visco.cetol, Some(8.0e-4));
    assert_eq!(visco.min_increment, 1.0e-9);
    assert_eq!(model.steps[0].time_increment, Some(0.001));

    // `anipla5.inp` has the card in its second step.
    let model = parse_real("anipla5.inp");
    let visco = model.steps[1].visco.as_ref().expect("*VISCO data");
    assert_eq!(visco.dt, Some(1.0e-2));
    assert_eq!(visco.period, 1.0e-2);
    assert_eq!(model.steps[1].time_increment, Some(1.0e-2));
}

#[test]
fn visco_direct_and_explicit_min_max() {
    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
*MATERIAL,NAME=M
*ELASTIC
1.,.3
*STEP
*VISCO,DIRECT,CETOL=1e-3,SOLVER=PARDISO
0.01,1.,1e-5,0.5
*END STEP
",
    )
    .unwrap();
    let visco = model.steps[0].visco.as_ref().unwrap();
    assert!(visco.direct);
    assert_eq!(visco.solver.as_deref(), Some("PARDISO"));
    assert_eq!(visco.dt, Some(0.01));
    assert_eq!(visco.min_increment, 1.0e-5);
    assert_eq!(visco.max_increment, 0.5);
}

#[test]
fn anipla_static_variants_and_beamcr_variants_parse() {
    // `anipla2/3/4` use `*STATIC`, not `*VISCO`; the plastic/kinematic
    // material and the period must still be kept.
    for name in ["anipla2.inp", "anipla3.inp", "anipla4.inp"] {
        let model = parse_real(name);
        assert!(model.materials[0].plastic.is_some(), "{name}");
        assert!(!model.steps.is_empty(), "{name}");
        assert_eq!(model.steps[0].time_increment, Some(1.0), "{name}");
        assert!(model.steps[0].visco.is_none(), "{name}");
    }
    // `beamcr2/3/4` are the further `*VISCO` creep patches.
    for name in ["beamcr2.inp", "beamcr3.inp", "beamcr4.inp"] {
        let model = parse_real(name);
        let visco = model
            .steps
            .iter()
            .find_map(|step| step.visco.as_ref())
            .unwrap_or_else(|| panic!("{name}: no *VISCO data"));
        assert!(visco.period > 0.0, "{name}");
        assert!(visco.dt.is_some(), "{name}");
    }
}

// ---------------------------------------------------------------------------
// `*RATE DEPENDENT`
// ---------------------------------------------------------------------------

#[test]
fn johnson_cook_rate_dependent_constants() {
    // `beam8pjc.inp` and `scheibejc.inp`:
    //   *PLASTIC,HARDENING=JOHNSON COOK / 240.,1220.,.66,0.77
    //   *RATE DEPENDENT,TYPE=JOHNSON COOK / 0.0298,1.
    for name in ["beam8pjc.inp", "scheibejc.inp"] {
        let model = parse_real(name);
        let material = model
            .materials
            .iter()
            .find(|material| material.johnson_cook.is_some())
            .unwrap_or_else(|| panic!("{name}: no Johnson-Cook material"));
        assert_eq!(
            material.johnson_cook.as_deref(),
            Some([240.0, 1220.0, 0.66, 0.77].as_slice()),
            "{name}"
        );
        let rate = material
            .rate_dependent
            .as_ref()
            .unwrap_or_else(|| panic!("{name}: no *RATE DEPENDENT data"));
        assert!(rate.johnson_cook);
        assert_eq!(rate.c, 0.0298);
        assert_eq!(rate.reference_strain_rate, 1.0);
        assert_eq!(rate.temperatures, [0.0]);
        assert_eq!(rate.table, [vec![0.0298, 1.0]]);
    }
}

#[test]
fn rate_dependent_rejects_non_johnson_cook_and_non_positive_rate() {
    let missing_type = parse_deck(
        "\
*MATERIAL,NAME=M
*ELASTIC
1.,.3
*RATE DEPENDENT
0.1,1.
",
    );
    assert!(missing_type.is_err());

    let bad_rate = parse_deck(
        "\
*MATERIAL,NAME=M
*ELASTIC
1.,.3
*RATE DEPENDENT,TYPE=JOHNSON COOK
0.1,0.
",
    );
    assert!(bad_rate.is_err());
}

// ---------------------------------------------------------------------------
// `*DAMAGE INITIATION` / `*DAMAGE EVOLUTION`
// ---------------------------------------------------------------------------

#[test]
fn damage_initiation_from_damage_decks() {
    // `damage1.inp`: Johnson-Cook constants on one line, the criterion limit
    // and the temperature on the next (`../src/damageinitiations.f`).
    let model = parse_real("damage1.inp");
    let damage = model.materials[0]
        .damage_initiation
        .as_ref()
        .expect("*DAMAGE INITIATION");
    assert_eq!(damage.criterion, DamageCriterion::JohnsonCook);
    assert_eq!(
        damage.constants,
        [1.0, 1.0, -1.0, 0.0, 1.0, 1000.0, 500.0, 1.0e-2]
    );
    assert_eq!(damage.limit, 0.045);
    assert_eq!(damage.temperatures, [293.0]);
    let jc = damage.johnson_cook().expect("Johnson-Cook parameters");
    assert_eq!(jc.d1, 1.0);
    assert_eq!(jc.d5, 1.0);
    assert_eq!(jc.melt_temperature, 1000.0);
    assert_eq!(jc.transition_temperature, 500.0);
    assert_eq!(jc.reference_strain_rate, 1.0e-2);
    assert_eq!(jc.limit, 0.045);
    assert!(damage.rice_tracey().is_none() || damage.criterion != DamageCriterion::JohnsonCook);

    // `damage2.inp`: Rice-Tracey `eps0_RT, limit, temperature`.
    let model = parse_real("damage2.inp");
    let damage = model.materials[0]
        .damage_initiation
        .as_ref()
        .expect("*DAMAGE INITIATION");
    assert_eq!(damage.criterion, DamageCriterion::RiceTracey);
    assert_eq!(damage.constants, [1.0]);
    assert_eq!(damage.limit, 1.0);
    assert_eq!(damage.temperatures, [293.0]);
    assert_eq!(damage.rice_tracey(), Some((1.0, 1.0)));
    assert!(damage.johnson_cook().is_none());
}

#[test]
fn damage_evolution_is_kept_verbatim() {
    // The original has no reader for `*DAMAGE EVOLUTION`; the card is accepted
    // and its parameters/data rows are stored without interpretation.
    let model = parse_deck(
        "\
*MATERIAL,NAME=M
*ELASTIC
1.,.3
*DAMAGE INITIATION,CRITERION=RICE TRACEY
1.,1.,293.
*DAMAGE EVOLUTION,TYPE=ENERGY,SOFTENING=LINEAR
0.1,2.0
",
    )
    .unwrap();
    let damage = model.materials[0].damage_evolution.as_ref().unwrap();
    assert_eq!(damage.kind.as_deref(), Some("ENERGY"));
    assert!(
        damage
            .parameters
            .iter()
            .any(|(key, value)| key == "SOFTENING" && value == "LINEAR")
    );
    assert_eq!(damage.table, [vec![0.1, 2.0]]);
}

// ---------------------------------------------------------------------------
// `*USER MATERIAL`
// ---------------------------------------------------------------------------

#[test]
fn user_material_kind_constants_and_temperature() {
    let model = parse_deck(
        "\
*MATERIAL,NAME=MECH
*USER MATERIAL,CONSTANTS=2
1.,2.,300.
*MATERIAL,NAME=THERM
*USER MATERIAL,CONSTANTS=3,TYPE=THERMAL
4.,5.,6.,400.
",
    )
    .unwrap();
    let mechanical = model.materials[0].user_material.as_ref().unwrap();
    assert_eq!(mechanical.kind, UserMaterialKind::Mechanical);
    assert_eq!(mechanical.constants, 2);
    // The trailing field is the temperature of the row, as in
    // `../src/usermaterials.f` (`elcon(0,ntmat,nmat)`).
    assert_eq!(mechanical.table, [vec![1.0, 2.0, 300.0]]);

    let thermal = model.materials[1].user_material.as_ref().unwrap();
    assert_eq!(thermal.kind, UserMaterialKind::Thermal);
    assert_eq!(thermal.constants, 3);
    assert_eq!(thermal.table, [vec![4.0, 5.0, 6.0, 400.0]]);
}

// ---------------------------------------------------------------------------
// `*GAP` / `*GAP HEAT GENERATION`
// ---------------------------------------------------------------------------

#[test]
fn gap_definition_and_defaults() {
    // `gap.inp`: `*GAP,ELSET=G1` / `0.5,0.,1.,0.` (fields 6/7 absent).
    let model = parse_real("gap.inp");
    let gap = model.gaps.first().expect("*GAP definition");
    assert_eq!(gap.elset, "G1");
    assert!(
        gap.elements
            .iter()
            .any(|&index| { model.elements[index].etype == ccx_model::ElementType::GAPUNI })
    );
    let entry = &gap.entries[0];
    assert_eq!(entry.clearance, 0.5);
    assert_eq!(entry.normal, [0.0, 1.0, 0.0]);
    assert_eq!(entry.spring_constant, 1.0e12);
    assert_eq!(entry.infinite_clearance_force, 1.0e-3);

    // `gap2.inp`: `0.,0.,0.,1.,,1.e5,0.1` - field 5 is ignored and fields
    // 6/7 override the spring constant and the force at infinite clearance.
    let model = parse_real("gap2.inp");
    let gap = model.gaps.first().expect("*GAP definition");
    assert_eq!(gap.entries.len(), 1);
    let entry = &gap.entries[0];
    assert_eq!(entry.clearance, 0.0);
    assert_eq!(entry.normal, [0.0, 0.0, 1.0]);
    assert_eq!(entry.spring_constant, 1.0e5);
    assert_eq!(entry.infinite_clearance_force, 0.1);
    assert_eq!(entry.raw[4], 0.0, "blank field 5 reads as zero");
}

#[test]
fn gap_heat_generation_from_ring_decks() {
    // `ring3.inp`: `*GAP HEAT GENERATION` / `0.9,0.3,200.` under
    // `*SURFACE INTERACTION,NAME=I1`.
    let model = parse_real("ring3.inp");
    let heat = model.gap_heat_generation.first().unwrap();
    assert_eq!(heat.interaction, "I1");
    assert!(!heat.user);
    assert_eq!(heat.conversion_factor, 0.9);
    assert_eq!(heat.weighting_factor, 0.3);
    assert_eq!(heat.differential_velocity, 200.0);

    // `ring4.inp`: `,USER` with no data; `vnorm = -0.01`.
    let model = parse_real("ring4.inp");
    let heat = model.gap_heat_generation.first().unwrap();
    assert!(heat.user);
    assert_eq!(heat.differential_velocity, -0.01);
}

// ---------------------------------------------------------------------------
// `*COUPLED TEMPERATURE-DISPLACEMENT`
// ---------------------------------------------------------------------------

#[test]
fn coupled_options_from_beamheatplas_and_full_line() {
    // `beamheatplas.inp`:
    //   *COUPLED TEMPERATURE-DISPLACEMENT,STEADY STATE,DIRECT / .1,1.
    let model = parse_real("beamheatplas.inp");
    let coupled = model.steps[0].coupled.as_ref().expect("coupled options");
    assert!(coupled.steady);
    assert_eq!(coupled.direct, Some(true));
    assert_eq!(coupled.alpha, -0.05);
    assert_eq!(coupled.dt, Some(0.1));
    assert_eq!(coupled.period, 1.0);
    assert_eq!(model.steps[0].time_increment, Some(1.0));

    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
*STEP
*COUPLED TEMPERATURE-DISPLACEMENT,STEADY STATE,COMPRESSIBLE,DELTMX=20.,TIMERESET,TOTALTIMEATSTART=3.,ALPHA=-0.2,SOLVER=SPOOLES
0.05,2.,1e-5,0.2,0.01
*END STEP
",
    )
    .unwrap();
    let coupled = model.steps[0].coupled.as_ref().unwrap();
    assert!(coupled.steady);
    assert!(coupled.compressible);
    assert!(coupled.time_reset);
    assert_eq!(coupled.alpha, -0.2);
    assert_eq!(coupled.dt, Some(0.05));
    assert_eq!(coupled.period, 2.0);
    assert_eq!(coupled.min_increment, 1.0e-5);
    assert_eq!(coupled.max_increment, 0.2);
    assert_eq!(coupled.thermal_dt, Some(0.01));
    assert_eq!(coupled.max_temperature_change, Some(20.0));
    assert_eq!(coupled.total_time_at_start, Some(3.0));
    assert_eq!(coupled.solver.as_deref(), Some("SPOOLES"));
}

// ---------------------------------------------------------------------------
// `*MODEL CHANGE`
// ---------------------------------------------------------------------------

#[test]
fn model_change_strain_free_forms() {
    // `modelchel2.inp`: REMOVE then a bare ADD.  `modelchanges.f` makes a
    // bare ADD strain-free.
    let model = parse_real("modelchel2.inp");
    let (add, strain_free, elements) = element_change(&model, 0);
    assert!(!add && !strain_free);
    assert_eq!(elements.len(), 4);
    let (add, strain_free, _) = element_change(&model, 1);
    assert!(add && strain_free);

    // `modelchel.inp`: ADD=WITH STRAIN keeps the strain.
    let model = parse_real("modelchel.inp");
    let (add, strain_free, _) = element_change(&model, 1);
    assert!(add && !strain_free);

    // `modelchel3.inp`: MECHSTRAINTORESIDUAL is the stress-removal form.
    let model = parse_real("modelchel3.inp");
    let last = model.changes.len() - 1;
    let (add, strain_free, _) = element_change(&model, last);
    assert!(!add && strain_free);

    // Contact-pair removal/activation.
    let model = parse_real("contact13.inp");
    let pairs: Vec<_> = model
        .changes
        .iter()
        .filter_map(|change| match &change.kind {
            ModelChangeKind::ContactPair {
                slave_surface,
                master_surface,
                add,
            } => Some((slave_surface.as_str(), master_surface.as_str(), *add)),
            _ => None,
        })
        .collect();
    assert_eq!(pairs, [("SSLAV", "SMAST", false), ("SSLAV", "SMAST", true)]);
}

// ---------------------------------------------------------------------------
// `*INITIAL CONDITIONS`
// ---------------------------------------------------------------------------

#[test]
fn initial_conditions_solution_and_stress_user() {
    // `resstress2.inp`: `*INITIAL CONDITIONS,TYPE=STRESS,USER`.
    let model = parse_real("resstress2.inp");
    assert!(model.initial_stress_user);
    assert!(model.initial_stress.is_empty());

    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
*INITIAL CONDITIONS,TYPE=SOLUTION,USER
*INITIAL CONDITIONS,TYPE=TURBULENCE
1,0.1,0.2,0.3
",
    )
    .unwrap();
    assert_eq!(
        model.initial_solution,
        Some(ccx_model::InitialSolution { user: true })
    );
    assert_eq!(model.initial_turbulence, [(0, vec![0.1, 0.2, 0.3])]);
}

#[test]
fn initial_displacement_pressure_and_massflow_from_decks() {
    // `dyncubeexp.inp`: `Nall,1,0.` etc. (1-based dof in the deck).
    let model = parse_real("dyncubeexp.inp");
    assert!(!model.initial_displacement.is_empty());
    assert_eq!(model.initial_displacement[0].1, 0);
    assert!(
        model
            .initial_displacement
            .iter()
            .any(|(_, dof, _)| *dof == 1)
    );

    // `artery1.inp`: `*INITIAL CONDITIONS,TYPE=TOTAL PRESSURE` / `12,0.1287`.
    let model = parse_real("artery1.inp");
    let node = *model.node_map.get(&12).expect("node 12");
    assert!(
        model
            .initial_total_pressure
            .iter()
            .any(|&(index, value)| index == node && value == 0.1287)
    );

    // `gaspipe11.inp`: `*INITIAL CONDITIONS,TYPE=MASSFLOW` / `3,1.`.
    let model = parse_real("gaspipe11.inp");
    let node = *model.node_map.get(&3).expect("node 3");
    assert!(
        model
            .initial_mass_flow
            .iter()
            .any(|&(index, value)| index == node && value == 1.0)
    );

    let model = parse_deck(
        "\
*NODE
1,0.,0.,0.
*INITIAL CONDITIONS,TYPE=PRESSURE
1,2.5
",
    )
    .unwrap();
    assert_eq!(model.initial_pressure, [(0, 2.5)]);
}

// ---------------------------------------------------------------------------
// `sc123` / `changesolidsection` smoke coverage
// ---------------------------------------------------------------------------

#[test]
fn sc123_and_changesolidsection_parse() {
    // `sc123.inp` is a single-crystal `*USER MATERIAL,CONSTANTS=21` deck; the
    // constants and the mechanical kind must be kept for the user routine.
    let model = parse_real("sc123.inp");
    let user = model.materials[0]
        .user_material
        .as_ref()
        .expect("*USER MATERIAL");
    assert_eq!(user.kind, UserMaterialKind::Mechanical);
    assert_eq!(user.constants, 21);
    assert_eq!(user.table[0][0], 135468.0);
    assert_eq!(model.steps.len(), 1);

    // `changesolidsection.inp` records `*CHANGE SOLID SECTION`.
    let model = parse_real("changesolidsection.inp");
    assert!(model.changes.iter().any(|change| matches!(
        &change.kind,
        ModelChangeKind::SolidSection { elset, material, .. }
            if elset == "EALL" && material == "EL2"
    )));
}
