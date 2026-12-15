//! Parser-fidelity regressions for the decks listed in
//! `rust/reports/TRIAGE.md` (ERROR groups and the parser-defect backlog).
//!
//! Every expected value below is taken from the deck itself and from the
//! Fortran reader quoted in the test.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::{Dload, ElementType, MISSING_NODE, Section};

fn test_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test")
}

fn parse_real(name: &str) -> ccx_model::Model {
    let path = test_dir().join(name);
    parse_file(&path).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// 1. `*ELEMENT` lines with more values than `nope+1`
// ---------------------------------------------------------------------------

#[test]
fn element_surplus_values_are_ignored() {
    // `../src/elements.f`:
    //     do j=2,min(n,nope+1)
    // The two extra values on every line of `dloadlinI` are not
    // connectivity and must not shift the next element id.
    let model = parse_real("dloadlinI.inp");
    assert_eq!(model.elements.len(), 15);
    for element in &model.elements {
        assert_eq!(element.etype, ElementType::C3D8I);
        assert_eq!(element.nodes.len(), 8, "element {}", element.id);
    }
    assert_eq!(model.elements[14].id, 15);
    assert_eq!(model.elements[14].nodes.len(), 8);

    let deck = "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
9,9.,9.,9.
10,9.,9.,9.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1, 1,2,3,4,5,6,7,8, 9, 10
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.elements.len(), 1);
    assert_eq!(model.elements[0].nodes, [0, 1, 2, 3, 4, 5, 6, 7]);
}

#[test]
fn element_connectivity_can_wrap_after_a_short_first_line() {
    // The line-based reader continues reading while `nteller < nope`.
    let deck = "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
*ELEMENT, TYPE=C3D8, ELSET=EALL
1, 1,2,3
4,5,6,7,8
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.elements.len(), 1);
    assert_eq!(model.elements[0].nodes, [0, 1, 2, 3, 4, 5, 6, 7]);
}

// ---------------------------------------------------------------------------
// 2. `*NSET` / `*ELSET` tolerate ids that do not exist
// ---------------------------------------------------------------------------

#[test]
fn nset_generate_ignores_undefined_node_ids() {
    // `achtel2`: `*NSET,NSET=SET1,GENERATE` over 1..180 while only 98 of
    // those node ids are defined.  `../src/noelsets.f` warns (end > nk) and
    // keeps the range; ids without a `*NODE` entry are not an error.
    let model = parse_real("achtel2.inp");
    let set = &model.node_sets["SET1"];
    assert!(!set.is_empty());
    assert!(set.len() <= model.nodes.len());
    assert!(set.iter().all(|&index| index < model.nodes.len()));
    // Every defined node id in 1..=180 is in the set.
    for (index, node) in model.nodes.iter().enumerate() {
        if node.id <= 180 {
            assert!(set.contains(&index), "node {} missing from SET1", node.id);
        }
    }

    // `scheibe` names node 29 in a plain `*NSET`, but `*NODE` stops at 28.
    let model = parse_real("scheibe.inp");
    let set = &model.node_sets["N1"];
    assert_eq!(
        set.iter()
            .map(|&index| model.nodes[index].id)
            .collect::<Vec<_>>(),
        [4, 10]
    );

    // Other decks with ids that no `*NODE` line defines.
    for name in ["multistage_radial.inp", "planestress3dsens.inp"] {
        let model = parse_real(name);
        for (set_name, set) in &model.node_sets {
            assert!(
                set.iter().all(|&index| index < model.nodes.len()),
                "{name}: set '{set_name}' has an out-of-range index"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// 3. `*EQUATION, REMOVE` and the `node, dof` data form
// ---------------------------------------------------------------------------

#[test]
fn equation_remove_by_node_and_dof() {
    // `equrem2` removes `9,3` and `10,3` in the second step.
    let model = parse_real("equrem2.inp");
    assert_eq!(model.steps.len(), 2);
    // Four MPCs depend on nodes 9, 10, 13 and 14; removing `9,3` and `10,3`
    // leaves the two equations of nodes 13 and 14.
    assert_eq!(model.steps[1].equations.len(), 2);
    let mut dependents: Vec<i32> = model.steps[1]
        .equations
        .iter()
        .map(|equation| model.nodes[equation.terms[0].node].id)
        .collect();
    dependents.sort_unstable();
    assert_eq!(dependents, [13, 14]);

    let deck = "\
*NODE
1,0.,0.,0.
2,1.,0.,0.
*ELEMENT, TYPE=T3D2
1, 1, 2
*EQUATION
2
1,1,1.,2,1,-1.
*STEP
*STATIC
*EQUATION, REMOVE
1, 1
*END STEP
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.steps[0].equations.len(), 0);
}

#[test]
fn equation_remove_accepts_a_node_set() {
    // `equrem3`: the removal data line is `N1,3` with `N1 = 9,10`.
    let model = parse_real("equrem3.inp");
    assert_eq!(model.steps[1].equations.len(), 2);
}

#[test]
fn equation_remove_multiple_lines() {
    // `equrem4`: `2,3` and `4,3` on two data lines remove the two MPCs
    // defined before the first step.
    let model = parse_real("equrem4.inp");
    assert_eq!(model.steps[1].equations.len(), 0);
}

#[test]
fn equation_first_term_may_be_a_node_set() {
    // `beamequset`: `LOAD,3,1.,100,3,-1.` generates one equation per node
    // of the LOAD set (`../src/equations.f`).
    let model = parse_real("beamequset.inp");
    let equations = &model.initial_equations;
    assert!(!equations.is_empty());
    let load_nodes = model.node_sets["LOAD"].len();
    assert_eq!(equations.len(), load_nodes);
    for equation in equations {
        assert_eq!(equation.terms.len(), 2);
        assert_eq!(equation.terms[0].dof, 2);
        assert_eq!(equation.terms[0].coef, 1.0);
        assert_eq!(equation.terms[1].node, model.node_map[&100]);
        assert_eq!(equation.terms[1].coef, -1.0);
    }
}

// ---------------------------------------------------------------------------
// 4. `*ORIENTATION`
// ---------------------------------------------------------------------------

#[test]
fn orientation_six_numbers_and_rotation_line() {
    let model = parse_real("beampo2.inp");
    let orientation = &model.orientations[0];
    assert_eq!(orientation.point_a, [0.0, 0.0, 1.0]);
    assert_eq!(orientation.point_b, [1.0, 0.0, 0.0]);
    assert_eq!(orientation.distribution, None);

    // `beampo6` adds `3, 90.` on a second line.  The base frame is
    // x=(0,0,1), y=(1,0,0), z=(0,1,0), so the extra rotation is about the
    // global y axis: x -> (1,0,0) and y -> (0,0,-1)
    // (`../src/orientations.f`, Rodrigues matrix `c`).
    let model = parse_real("beampo6.inp");
    let orientation = &model.orientations[0];
    assert_eq!(orientation.rotation_deg, 90.0);
    for (got, expected) in orientation.point_a.iter().zip([1.0, 0.0, 0.0]) {
        assert!((got - expected).abs() < 1e-12, "{:?}", orientation.point_a);
    }
    for (got, expected) in orientation.point_b.iter().zip([0.0, 0.0, -1.0]) {
        assert!((got - expected).abs() < 1e-12, "{:?}", orientation.point_b);
    }
}

#[test]
fn orientation_can_reference_a_distribution() {
    // `beampo4/5` use `*DISTRIBUTION` for per-element axes; the orientation
    // data line is the distribution name.
    let model = parse_real("beampo4.inp");
    assert_eq!(model.distributions.len(), 1);
    assert_eq!(model.distributions[0].name, "DI");
    assert_eq!(model.distributions[0].rows.len(), 2);
    assert_eq!(model.distributions[0].rows[0].elset, None);
    assert_eq!(
        model.distributions[0].rows[0].values,
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
    );
    assert_eq!(model.distributions[0].rows[1].elset.as_deref(), Some("E2"));
    let orientation = &model.orientations[0];
    assert_eq!(orientation.name, "OR");
    assert_eq!(orientation.distribution.as_deref(), Some("DI"));

    let model = parse_real("beampo5.inp");
    assert_eq!(model.distributions.len(), 2);
    assert_eq!(model.orientations.len(), 2);
    assert_eq!(model.orientations[1].distribution.as_deref(), Some("DI2"));
}

// ---------------------------------------------------------------------------
// 5. Blank fields in `*BOUNDARY`
// ---------------------------------------------------------------------------

#[test]
fn boundary_blank_fields_follow_fortran_positions() {
    // `patch_c3d8i`: `9,1,,0` and `10,1,,0.0005`.
    let model = parse_real("patch_c3d8i.inp");
    let node10 = model.node_map[&10];
    let boundary = model.steps[0]
        .boundary
        .iter()
        .find(|b| b.node == node10 && b.first_dof == 0)
        .expect("node 10 dof 1 boundary");
    assert_eq!(boundary.last_dof, 0);
    assert_eq!(boundary.value, 0.0005);
    assert!(boundary.explicit_value);

    // `hueeber1`: `7443, 2, , -5e-07` and `7706, 1, ,` (blank value = 0).
    let model = parse_real("hueeber1.inp");
    let node = model.node_map[&7443];
    let boundary = model.steps[0]
        .boundary
        .iter()
        .find(|b| b.node == node && b.first_dof == 1)
        .expect("7443 dof 2 boundary");
    assert_eq!(boundary.last_dof, 1);
    assert!((boundary.value + 5.0e-7).abs() < 1e-19);
    let node = model.node_map[&7706];
    let boundary = model.steps[0]
        .boundary
        .iter()
        .find(|b| b.node == node && b.first_dof == 0)
        .expect("7706 dof 1 boundary");
    assert_eq!(boundary.value, 0.0);
}

// ---------------------------------------------------------------------------
// 6. `*DLOAD` without a magnitude
// ---------------------------------------------------------------------------

#[test]
fn dload_newton_without_magnitude() {
    // `cubenewt`: `Eall,NEWTON`.  `../src/dloads.f` always reads field 3 as
    // the magnitude, so the missing (blank) field is zero.
    let model = parse_real("cubenewt.inp");
    let loads = &model.steps[0].dload;
    assert_eq!(loads.len(), 1);
    match &loads[0] {
        Dload::Newton {
            elements,
            magnitude,
        } => {
            assert_eq!(*magnitude, 0.0);
            assert_eq!(elements.len(), 2);
        }
        other => panic!("expected a NEWTON load, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------
// 7. The ERROR decks must all parse
// ---------------------------------------------------------------------------

#[test]
fn triage_error_decks_parse() {
    for name in [
        "achtel2.inp",
        "achtel9.inp",
        "achtel29.inp",
        "achtelcas.inp",
        "dloadlinI.inp",
        "dloadlinIf.inp",
        "beamequset.inp",
        "cubenewt.inp",
        "equrem2.inp",
        "equrem3.inp",
        "equrem4.inp",
        "patch_c3d8i.inp",
        "planestress3.inp",
        "scheibe.inp",
    ] {
        let model = parse_real(name);
        assert!(!model.nodes.is_empty(), "{name}: no nodes");
        assert!(!model.elements.is_empty(), "{name}: no elements");
        assert!(!model.steps.is_empty(), "{name}: no steps");
    }
}

#[test]
fn node_without_coordinates_defaults_to_zero() {
    // `planestress3`: `1` alone under `*NODE` (all coordinates zero).
    let model = parse_real("planestress3.inp");
    assert_eq!(model.nodes[0].x, [0.0, 0.0, 0.0]);
    assert_eq!(model.nodes[1].x, [10.0, 0.0, 0.0]);
}

// ---------------------------------------------------------------------------
// 8. `*SPRING` data line
// ---------------------------------------------------------------------------

#[test]
fn spring_dof_line_precedes_the_stiffness() {
    // `spring7`: `*SPRING, ELSET=EALL` / `1,1` / `10.` is a SPRING2 with
    // stiffness 10 acting on dofs 1 and 1 (`../src/springs.f`).
    let model = parse_real("spring7.inp");
    match &model.sections[0] {
        Section::Discrete {
            kind,
            value,
            dof,
            dof2,
            ..
        } => {
            assert_eq!(*kind, ccx_model::DiscreteKind::Spring);
            assert_eq!(*value, 10.0);
            assert_eq!(*dof, Some(0));
            assert_eq!(*dof2, Some(0));
        }
        other => panic!("expected a spring section, got {other:?}"),
    }

    // `spring6`: a single `1` is the SPRING1 degree of freedom.
    let model = parse_real("spring6.inp");
    match &model.sections[0] {
        Section::Discrete {
            value, dof, dof2, ..
        } => {
            assert_eq!(*value, 10.0);
            assert_eq!(*dof, Some(0));
            assert_eq!(*dof2, None);
        }
        other => panic!("expected a spring section, got {other:?}"),
    }

    // `spring1`: `10.` only, a SPRINGA without degrees of freedom.
    let model = parse_real("spring1.inp");
    match &model.sections[0] {
        Section::Discrete {
            value, dof, dof2, ..
        } => {
            assert_eq!(*value, 10.0);
            assert_eq!(*dof, None);
            assert_eq!(*dof2, None);
        }
        other => panic!("expected a spring section, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------
// 9. Fluid / network / user decks
// ---------------------------------------------------------------------------

#[test]
fn network_elements_keep_their_three_entries() {
    // `channel1`: `1,0,1,2` - node 0 is the free entry of a `D` element
    // (`../src/elements.f` accepts node 0 at entries 1 and 3).
    let model = parse_real("channel1.inp");
    assert_eq!(model.elements.len(), 5);
    let first = &model.elements[0];
    assert_eq!(first.etype, ElementType::D);
    assert_eq!(first.nodes[0], MISSING_NODE);
    assert_eq!(first.nodes.len(), 3);
    assert_eq!(first.nodes[2], model.node_map[&2]);

    let last = &model.elements[4];
    assert_eq!(last.nodes[0], model.node_map[&10]);
    assert_eq!(last.nodes[2], MISSING_NODE);

    // A parse through the CLI validation path must accept the placeholder.
    model.validate().unwrap();

    // `*FLUID SECTION` data are stored in deck order (8 values per line).
    let fluid = model
        .sections
        .iter()
        .find(|section| {
            matches!(section, Section::Fluid { kind: Some(kind), .. } if kind == "CHANNEL STRAIGHT")
        })
        .expect("CHANNEL STRAIGHT fluid section");
    match fluid {
        Section::Fluid {
            kind, constants, ..
        } => {
            assert_eq!(kind.as_deref(), Some("CHANNEL STRAIGHT"));
            assert_eq!(constants.len(), 5);
        }
        _ => unreachable!(),
    }
}

#[test]
fn other_fluid_and_user_decks_parse() {
    for name in ["pipe.inp", "gaspipe1.inp", "branch1.inp", "artery1.inp"] {
        let model = parse_real(name);
        assert!(!model.elements.is_empty(), "{name}");
        assert!(
            model
                .elements
                .iter()
                .any(|element| element.etype == ElementType::D),
            "{name}"
        );
    }

    // `freq_test`: user element `US3` declared with `*USER ELEMENT`.
    let model = parse_real("freq_test.inp");
    assert_eq!(model.user_elements.len(), 1);
    assert_eq!(model.user_elements[0].kind, "US3");
    assert_eq!(model.user_elements[0].nodes, 3);
    assert!(model.elements.iter().all(|element| {
        matches!(&element.etype, ElementType::Unsupported(name) if name == "US3")
    }));
    model.validate().unwrap();
}
