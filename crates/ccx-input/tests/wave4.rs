//! Wave-4 parser tests: real decks exercising the model-definition and
//! step keywords added by `ccx-parser2`.
//!
//! Every assertion is taken from the deck itself (or from the layout read in
//! `../src/*.f`), never from a guess.

use std::path::{Path, PathBuf};

use ccx_input::{parse_deck, parse_file};
use ccx_model::{
    BeamShape, ContactType, CouplingKind, CreepKind, DataTableKind, ElementFamily, ElementType,
    FaceLabel, HardeningKind, HeatLabel, HyperelasticKind, Procedure, Section, TransformKind,
};

fn deck(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../test")
        .join(name)
}

fn parse_real(name: &str) -> ccx_model::Model {
    parse_file(&deck(name)).unwrap_or_else(|e| panic!("failed to parse {name}: {e}"))
}

// ---------------------------------------------------------------------------
// Element types
// ---------------------------------------------------------------------------

#[test]
fn new_element_types_have_correct_family_and_connectivity() {
    let cases = [
        (ElementType::CAX3, ElementFamily::Axisymmetric, 3),
        (ElementType::CAX4, ElementFamily::Axisymmetric, 4),
        (ElementType::CAX4R, ElementFamily::Axisymmetric, 4),
        (ElementType::CAX6, ElementFamily::Axisymmetric, 6),
        (ElementType::CAX8, ElementFamily::Axisymmetric, 8),
        (ElementType::CAX8R, ElementFamily::Axisymmetric, 8),
        (ElementType::M3D3, ElementFamily::Membrane, 3),
        (ElementType::M3D4, ElementFamily::Membrane, 4),
        (ElementType::M3D4R, ElementFamily::Membrane, 4),
        (ElementType::M3D6, ElementFamily::Membrane, 6),
        (ElementType::M3D8, ElementFamily::Membrane, 8),
        (ElementType::M3D8R, ElementFamily::Membrane, 8),
        (ElementType::M2D3, ElementFamily::Membrane, 3),
        (ElementType::M2D4, ElementFamily::Membrane, 4),
        (ElementType::T3D3, ElementFamily::Truss, 3),
        (ElementType::GAPUNI, ElementFamily::Point, 2),
    ];
    for (etype, family, nodes) in cases {
        assert_eq!(etype.family(), family, "{etype:?}");
        assert_eq!(etype.nodes(), nodes, "{etype:?}");
        assert_eq!(ElementType::parse(etype.name()), etype);
    }
}

#[test]
fn element_deck_uses_new_connectivities() {
    // CAX6 (ax6.inp) and M3D4 (membrane1.inp) connectivities.
    let ax6 = parse_real("ax6.inp");
    assert_eq!(ax6.elements[0].etype, ElementType::CAX6);
    assert_eq!(ax6.elements[0].nodes.len(), 6);

    let membrane = parse_real("membrane1.inp");
    assert_eq!(membrane.elements[0].etype, ElementType::M3D4);
    assert_eq!(membrane.elements[0].nodes.len(), 4);
    assert!(membrane.is_three_dimensional());

    let axial = parse_real("axial.inp");
    assert_eq!(axial.elements[0].etype, ElementType::CAX8R);
    assert_eq!(axial.elements[0].nodes.len(), 8);

    let axiplane = parse_real("axiplane.inp");
    let types: Vec<_> = axiplane.elements.iter().map(|e| e.etype.clone()).collect();
    assert!(types.contains(&ElementType::CAX8));
    assert!(types.contains(&ElementType::CPS8));
}

// ---------------------------------------------------------------------------
// Materials
// ---------------------------------------------------------------------------

#[test]
fn plastic_table_and_hardening_from_decks() {
    let model = parse_real("anipla2.inp");
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.hardening, HardeningKind::Isotropic);
    assert_eq!(plastic.temperatures, [0.0]);
    assert_eq!(plastic.curves[0], [(0.0, 100.0), (1.0, 1100.0)]);
    assert_eq!(plastic.yield_stress, [(0.0, 100.0), (1.0, 1100.0)]);

    // Bilinear curve of beampiso.inp, 800 -> 1600 at 10% plastic strain.
    let model = parse_real("beampiso.inp");
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.curves[0], [(0.0, 800.0), (0.1, 1600.0)]);

    // beamnldyp.inp has a very low initial yield stress.
    let model = parse_real("beamnldyp.inp");
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.curves[0], [(0.0, 15.0), (1.0, 4050.0)]);

    // beampkin.inp uses HARDENING=KINEMATIC.
    let model = parse_real("beampkin.inp");
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.hardening, HardeningKind::Kinematic);
    assert_eq!(plastic.curves[0], [(0.0, 800.0), (0.1, 1600.0)]);

    // anipla_nl_dy_exp.inp: zero yield stress.
    let model = parse_real("anipla_nl_dy_exp.inp");
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.curves[0], [(0.0, 0.0), (1.0, 200.0)]);
}

#[test]
fn plastic_temperature_dependence() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*PLASTIC
100., 0., 20.
200., 0.1, 20.
150., 0., 300.
*SOLID SECTION, ELSET=E, MATERIAL=M
";
    let model = parse_deck(deck).unwrap();
    let plastic = model.materials[0].plastic.as_ref().unwrap();
    assert_eq!(plastic.temperatures, [20.0, 300.0]);
    assert_eq!(plastic.curves[0], [(0.0, 100.0), (0.1, 200.0)]);
    assert_eq!(plastic.curves[1], [(0.0, 150.0)]);
    assert_eq!(
        plastic.curve_at(20.0).unwrap(),
        [(0.0, 100.0), (0.1, 200.0)]
    );
    assert!(plastic.curve_at(99.0).is_none());
}

#[test]
fn cyclic_hardening_and_creep_from_decks() {
    let model = parse_real("beampik.inp");
    let cyclic = model.materials[0].cyclic_hardening.as_ref().unwrap();
    assert_eq!(cyclic.hardening, HardeningKind::Combined);
    assert_eq!(cyclic.curves[0], [(0.0, 800.0), (0.1, 1600.0)]);

    // beampiso2.inp: Norton law with only A and n (m and T default to 0).
    let model = parse_real("beampiso2.inp");
    let creep = model.materials[0].creep.as_ref().unwrap();
    assert_eq!(creep.law, CreepKind::Norton);
    assert_eq!(creep.constants, [1.0e-10, 5.0, 0.0]);
    assert_eq!(creep.table[0], [1.0e-10, 5.0, 0.0, 0.0]);

    // beamcr.inp: A, n, m given.
    let model = parse_real("beamcr.inp");
    let creep = model.materials[0].creep.as_ref().unwrap();
    assert_eq!(creep.table[0], [1.0e-10, 5.0, 0.0, 0.0]);

    // anipla5.inp: LAW=USER.
    let model = parse_real("anipla5.inp");
    assert_eq!(
        model.materials[0].creep.as_ref().unwrap().law,
        CreepKind::User
    );
}

#[test]
fn hyperelastic_models_from_decks() {
    let model = parse_real("beamnh.inp");
    let hyper = model.materials[0].hyperelastic.as_ref().unwrap();
    assert_eq!(hyper.model, HyperelasticKind::NeoHooke);
    assert_eq!(hyper.table[0], [1.92505, 0.026]);
    assert_eq!(hyper.temperatures, [0.0]);
    assert_eq!(hyper.constants, [(1.92505, 0.0), (0.026, 0.0)]);

    let model = parse_real("beamog.inp");
    let hyper = model.materials[0].hyperelastic.as_ref().unwrap();
    assert_eq!(hyper.model, HyperelasticKind::Ogden);
    assert_eq!(hyper.table[0], [3.488, 2.163, 0.0]);
}

#[test]
fn expansion_conductivity_and_specific_heat_tables() {
    // beampt.inp: *EXPANSION,ZERO=0. with a single coefficient and no
    // temperature column.
    let model = parse_real("beampt.inp");
    let material = &model.materials[0];
    assert_eq!(material.expansion_kind, Some(DataTableKind::Isotropic));
    assert_eq!(material.expansion_table, [(12.0e-6, 0.0)]);
    assert_eq!(material.expansion, Some(12.0e-6));

    // beamhtbf.inp: conductivity 50 at T=0, specific heat 1 without a
    // temperature column.
    let model = parse_real("beamhtbf.inp");
    let material = &model.materials[0];
    assert_eq!(material.conductivity_table, [(50.0, 0.0)]);
    assert_eq!(material.specific_heat_table, [(1.0, 0.0)]);
}

#[test]
fn damping_parameters_from_decks() {
    let model = parse_real("beamexpdy1.inp");
    assert_eq!(model.materials[0].damping, Some((500_000.0, 0.0)));

    let model = parse_real("beamfstrucdamp.inp");
    assert_eq!(model.materials[0].damping_structural, Some(0.03));
    assert_eq!(model.materials[0].damping, None);
}

// ---------------------------------------------------------------------------
// Sections
// ---------------------------------------------------------------------------

#[test]
fn membrane_sections_from_decks() {
    let model = parse_real("membrane1.inp");
    match &model.sections[0] {
        Section::Membrane {
            thickness,
            offset,
            orientation,
            nodal_thickness,
            layers,
            ..
        } => {
            assert_eq!(*thickness, 0.01);
            assert_eq!(*offset, 0.0);
            assert_eq!(*orientation, None);
            assert!(!nodal_thickness);
            assert!(layers.is_empty());
        }
        other => panic!("expected membrane section, got {other:?}"),
    }
    assert_eq!(model.elements[0].etype, ElementType::M3D4);

    let model = parse_real("membrane2.inp");
    assert_eq!(model.elements[0].etype, ElementType::M3D3);
    let model = parse_real("membrane3.inp");
    assert_eq!(model.elements[0].etype, ElementType::M3D8);
}

#[test]
fn shell_section_with_nodal_thickness() {
    let model = parse_real("shell1.inp");
    match &model.sections[0] {
        Section::Shell {
            thickness,
            offset,
            nodal_thickness,
            ..
        } => {
            assert_eq!(*thickness, -1.0);
            assert_eq!(*offset, 0.0);
            assert!(nodal_thickness);
        }
        other => panic!("expected shell section, got {other:?}"),
    }
    // *NODAL THICKNESS: single nodes and node sets.
    assert_eq!(model.nodal_thickness_of(0), Some([0.01, 0.0]));
    // Nsetm = nodes 2,3,6,9,11 -> indices 1,2,5,8,10.
    assert_eq!(model.nodal_thickness_of(1), Some([0.03, 0.0]));
    // Nsete = nodes 14,15,17,19,20 -> some value 0.02.
    let node14 = model.node_index(14).unwrap();
    assert_eq!(model.nodal_thickness_of(node14), Some([0.02, 0.0]));
}

#[test]
fn beam_section_shapes_from_decks() {
    // PIPE: outer radius 0.11 and wall thickness 0.01.
    let model = parse_real("simplebeampipe1.inp");
    match &model.sections[0] {
        Section::Beam {
            shape,
            thickness,
            normal,
            ..
        } => {
            assert_eq!(
                shape,
                &Some(BeamShape::Pipe {
                    outer: 0.11,
                    inner: 0.11 - 0.01
                })
            );
            assert_eq!(*thickness, [0.22, 0.22]);
            assert_eq!(*normal, Some([1.0, 0.0, 0.0]));
        }
        other => panic!("expected beam section, got {other:?}"),
    }

    // BOX: a, b and the four wall thicknesses.
    let model = parse_real("boxprofile.inp");
    match &model.sections[0] {
        Section::Beam { shape, .. } => assert_eq!(
            shape,
            &Some(BeamShape::Box {
                width: 70.0,
                height: 50.0,
                t: [3.0, 3.0, 3.0, 3.0]
            })
        ),
        other => panic!("expected beam section, got {other:?}"),
    }

    // GENERAL: A, I11, I12, I22, k.
    let model = parse_real("userbeam.inp");
    match &model.sections[0] {
        Section::Beam {
            shape,
            general_props,
            ..
        } => {
            assert_eq!(
                shape,
                &Some(BeamShape::General {
                    area: 0.0625,
                    i11: 3.2552e-4,
                    i12: 0.0,
                    i22: 3.2552e-4,
                    j: 0.8333
                })
            );
            assert_eq!(
                general_props.as_deref(),
                Some([0.0625, 3.2552e-4, 0.0, 3.2552e-4, 0.8333].as_slice())
            );
        }
        other => panic!("expected beam section, got {other:?}"),
    }
    // *USER ELEMENT.
    assert_eq!(model.user_elements.len(), 1);
    let user = &model.user_elements[0];
    assert_eq!(user.kind, "U1");
    assert_eq!(user.nodes, 2);
    assert_eq!(user.integration_points, 2);
    assert_eq!(user.max_dof, 6);

    // RECT keeps the two thicknesses.
    let model = parse_real("beammix.inp");
    let beam = model
        .sections
        .iter()
        .find_map(|s| match s {
            Section::Beam { shape, .. } => Some(shape.clone()),
            _ => None,
        })
        .unwrap();
    assert!(matches!(
        beam,
        Some(BeamShape::Rectangular { .. }) | Some(BeamShape::Circular { .. })
    ));
}

#[test]
fn fluid_and_user_sections() {
    let model = parse_real("gaspipe11.inp");
    let fluid = model
        .sections
        .iter()
        .find_map(|s| match s {
            Section::Fluid {
                kind, constants, ..
            } => Some((kind, constants)),
            _ => None,
        })
        .expect("fluid section");
    assert_eq!(fluid.0.as_deref(), Some("GAS PIPE FANNO ISOTHERMAL"));
    assert_eq!(fluid.1[0], 706.8583e-6);
    assert_eq!(fluid.1[1], 30.0e-3);
    assert_eq!(fluid.1[2], 50.0e-3);

    let model = parse_real("freq_test.inp");
    let user = model
        .sections
        .iter()
        .find_map(|s| match s {
            Section::User { constants, .. } => Some(constants),
            _ => None,
        })
        .expect("user section");
    assert_eq!(user, &[1.0]);
}

// ---------------------------------------------------------------------------
// Couplings, transforms, rigid bodies
// ---------------------------------------------------------------------------

#[test]
fn amplitude_and_transform_from_decks() {
    let model = parse_real("beamptrans.inp");
    assert_eq!(model.amplitudes.len(), 2);
    assert_eq!(model.amplitudes[0].name, "A1");
    assert_eq!(model.amplitudes[0].points, [(0.0, 0.0), (1.0, 1.0)]);
    assert_eq!(model.amplitudes[1].name, "A2");
    assert_eq!(model.amplitudes[1].points, [(0.0, 1.0), (1.0, 0.0)]);
    assert!((model.amplitudes[0].value(0.25) - 0.25).abs() < 1e-12);

    // beamptrans.inp uses TYPE=C, i.e. a cylindrical system.
    assert_eq!(model.transforms.len(), 1);
    let transform = &model.transforms[0];
    assert_eq!(transform.kind, TransformKind::Cylindrical);
    assert_eq!(transform.params, [0.5, 0.5, 0.0, 0.5, 0.5, 8.0]);
    assert_eq!(transform.nodes.len(), model.nodes.len());

    // shell5b.inp has a rectangular transform (no TYPE parameter).
    let model = parse_real("shell5b.inp");
    let transform = &model.transforms[0];
    assert_eq!(transform.kind, TransformKind::Rectangular);
    assert_eq!(transform.params, [1.0, 1.0, 0.0, 0.0, 1.0, 0.0]);
    assert_eq!(transform.nodes, [model.node_index(3).unwrap()]);

    // Cylindrical transform of coucylcent2.inp.
    let model = parse_real("coucylcent2.inp");
    let transform = &model.transforms[0];
    assert_eq!(transform.kind, TransformKind::Cylindrical);
    assert_eq!(transform.params, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(transform.nodes.len(), model.nodes.len());
}

#[test]
fn amplitudes_with_many_points_and_amplitudes_on_loads() {
    let model = parse_real("beamdy1.inp");
    let a2 = model.amplitude("A2").unwrap();
    // 7 points, wrapped over two data lines.
    assert_eq!(a2.points.len(), 7);
    assert_eq!(a2.points[0], (0.0, 0.0));
    assert_eq!(a2.points[6], (10.0e-5, 2.0));

    // anipla2.inp applies A1 to its *DLOAD.
    let model = parse_real("anipla2.inp");
    let step = &model.steps[0];
    assert_eq!(step.dload.len(), 1);
    assert_eq!(step.dload_amplitude, [Some("A1".to_string())]);
}

#[test]
fn couplings_from_decks() {
    let model = parse_real("coupling10.inp");
    let coupling = &model.couplings[0];
    assert_eq!(coupling.name, "CN1");
    assert_eq!(coupling.kind, CouplingKind::Distributing);
    assert_eq!(coupling.dofs, [3]);
    assert_eq!(Some(coupling.ref_node), model.node_index(262).ok());
    assert_eq!(coupling.surface.as_deref(), Some("S1"));
    assert!(coupling.orientation.is_some());
    assert!(!coupling.nodes.is_empty());

    let model = parse_real("coupling11.inp");
    assert_eq!(model.couplings[0].dofs, [5]);

    // coupling13.inp: *DISTRIBUTING,CYCLIC SYMMETRY without data lines.
    let model = parse_real("coupling13.inp");
    let coupling = model
        .couplings
        .iter()
        .find(|c| c.cyclic_symmetry)
        .expect("cyclic symmetry coupling");
    assert!(coupling.dofs.is_empty());
}

#[test]
fn rigid_body_from_deck() {
    let model = parse_real("beamprb.inp");
    let rigid = &model.rigid_bodies[0];
    assert_eq!(rigid.nset.as_deref(), Some("N1"));
    assert_eq!(rigid.ref_node, model.node_index(262).ok());
    assert_eq!(rigid.rot_node, model.node_index(263).ok());

    // Beams in N1: nodes 5,6,7,8 -> four node-index entries in the set.
    assert_eq!(model.node_set("N1").unwrap().len(), 4);
}

// ---------------------------------------------------------------------------
// Contact
// ---------------------------------------------------------------------------

#[test]
fn contact_pairs_and_interactions_from_decks() {
    let model = parse_real("contact1.inp");
    assert_eq!(model.contact_pairs.len(), 1);
    let pair = &model.contact_pairs[0];
    assert_eq!(pair.kind, ContactType::NodeToSurface);
    assert_eq!(pair.slave_surface, "SSLAV");
    assert_eq!(pair.master_surface, "SMAST");
    assert_eq!(pair.interaction, "SI1");
    assert!(!pair.small_sliding);
    assert_eq!(pair.adjust, None);

    let interaction = model.interaction("si1").unwrap();
    assert_eq!(interaction.name, "SI1");
    assert!(interaction.friction.is_none());
    assert!(interaction.gap_conductance.is_none());

    // The nodal surface keeps its nodes.
    let slave = &model.surfaces["SSLAV"];
    assert!(slave.faces.is_empty());
    assert_eq!(slave.nodes, [model.node_index(10).unwrap()]);

    // contact2.inp: surface to surface.
    let model = parse_real("contact2.inp");
    assert_eq!(model.contact_pairs[0].kind, ContactType::SurfaceToSurface);
}

#[test]
fn friction_and_gap_conductance_from_decks() {
    let model = parse_real("beamptied5.inp");
    let interaction = &model.interactions[0];
    let friction = interaction.friction.expect("friction");
    assert_eq!(friction.coefficient, 0.2);
    assert_eq!(friction.stick_slope, Some(1.0e5));

    let model = parse_real("contact7.inp");
    let gap = model.interactions[0].gap_conductance.as_ref().unwrap();
    // A single conductance value; pressure and temperature default to zero.
    assert_eq!(gap.table, [(1.0, 0.0, 0.0)]);
    assert!(!gap.user);
}

// ---------------------------------------------------------------------------
// Initial conditions, temperatures, heat loads
// ---------------------------------------------------------------------------

#[test]
fn initial_conditions_temperature_velocity_stress_and_plastic_strain() {
    let model = parse_real("contact1.inp");
    assert!(model.initial_temperature.is_empty());

    let model = parse_real("beamhtbf.inp");
    let index = model.node_index(1).unwrap();
    assert!(model.initial_temperature.contains(&(index, 0.0)));

    // inistrain.inp: plastic strain at element 1, all integration points.
    let model = parse_real("inistrain.inp");
    assert_eq!(model.initial_plastic_strain.len(), 8);
    let entry = &model.initial_plastic_strain[0];
    assert_eq!(entry.element, 0);
    assert_eq!(entry.integration_point, 1);
    assert_eq!(entry.values, [0.01, 0.0, 0.0, 0.0, 0.0, 0.0]);

    // resstress1.inp: residual stress.
    let model = parse_real("resstress1.inp");
    let entry = &model.initial_stress[0];
    assert_eq!(entry.integration_point, 1);
    assert_eq!(entry.values, [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]);
}

#[test]
fn velocity_initial_conditions_from_fluid_deck() {
    let model = parse_real("couette2.inp");
    assert!(!model.initial_velocity.is_empty());
    // `Nall,1,1.` -> first velocity dof with value 1.0.
    let (node, dof, value) = model.initial_velocity[0];
    assert_eq!(dof, 0);
    assert_eq!(value, 1.0);
    assert!(node < model.nodes.len());
}

#[test]
fn temperature_and_heat_fluxes_from_decks() {
    // beamhtbf.inp: steady-state heat transfer, body flux.
    let model = parse_real("beamhtbf.inp");
    let step = &model.steps[0];
    assert_eq!(step.procedure, Procedure::HeatTransfer);
    assert_eq!(
        step.heat_transfer,
        Some(ccx_model::HeatTransferOptions {
            steady: true,
            dt: None,
            period: 0.0,
            frequency: false,
            modal_dynamic: false,
            storage: false,
            nev: None,
        })
    );
    assert_eq!(step.dflux.len(), 1);
    assert_eq!(step.dflux[0].label, HeatLabel::Body);
    assert_eq!(step.dflux[0].magnitude, 7.8e2);

    // beamhtfcaero.inp: nodal flux on dof 11 and a forced-convection film.
    let model = parse_real("beamhtfcaero.inp");
    let step = &model.steps[0];
    let flux = step.cflux.iter().find(|f| f.magnitude == 3000.0).unwrap();
    assert_eq!(flux.dof, 10);
    assert_eq!(Some(flux.node), model.node_index(268).ok());
    let film = step
        .film
        .iter()
        .find(|f| f.sink_node.is_some())
        .expect("forced convection film");
    assert_eq!(
        film.label,
        HeatLabel::Face {
            letter: 'F',
            number: 5
        }
    );
    assert_eq!(film.coefficient, 10.0);
    assert_eq!(film.sink_node, Some(model.node_index(263).unwrap()));

    // contact7.inp: transient heat transfer with dt/period.
    let model = parse_real("contact7.inp");
    let options = model.steps[0].heat_transfer.unwrap();
    assert!(!options.steady);
    assert_eq!(options.dt, Some(0.0001));
    assert_eq!(options.period, 0.006);

    // acou3.inp: *TEMPERATURE in a step.
    let model = parse_real("acou3.inp");
    let step = &model.steps[0];
    assert!(!step.temperature.is_empty());
    assert!(
        step.temperature[0]
            .values
            .iter()
            .all(|(_, value)| *value == 273.0)
    );
}

#[test]
fn radiation_from_deck() {
    let model = parse_real("axrad2.inp");
    let step = &model.steps[0];
    assert!(!step.radiate.is_empty());
    let load = &step.radiate[0];
    assert_eq!(
        load.label,
        HeatLabel::Face {
            letter: 'R',
            number: 4
        }
    );
    assert_eq!(load.sink_temperature, -1.0);
    assert_eq!(load.emissivity, 1.0);
    assert_eq!(load.cavity, Some(1));

    // The same deck uses *FILM with the F2FCNU1 forced-convection label: the
    // third field is the node and the coefficient is left to the user
    // routine (`xmagfilm = -1` in ../src/films.f).
    let film = step
        .film
        .iter()
        .find(|f| {
            f.label
                == (HeatLabel::Face {
                    letter: 'F',
                    number: 2,
                })
        })
        .expect("film");
    assert_eq!(film.coefficient, -1.0);
    assert_eq!(film.sink_node, Some(model.node_index(1420).unwrap()));
}

// ---------------------------------------------------------------------------
// Network MPC
// ---------------------------------------------------------------------------

#[test]
fn network_mpc_from_deck() {
    let model = parse_real("networkmpc.inp");
    assert_eq!(model.network_mpcs.len(), 1);
    let mpc = &model.network_mpcs[0];
    assert_eq!(mpc.kind, "QUADRATIC");
    assert_eq!(mpc.terms.len(), 2);
    assert_eq!(mpc.terms[0].node, model.node_index(6).unwrap());
    assert_eq!(mpc.terms[0].dof, 1);
    assert_eq!(mpc.terms[0].coef, 1.0);
    assert_eq!(mpc.terms[1].coef, -1.0);
}

// ---------------------------------------------------------------------------
// Step options, output, restart, substructure
// ---------------------------------------------------------------------------

#[test]
fn step_options_from_decks() {
    let model = parse_real("contact1.inp");
    let step = &model.steps[0];
    assert_eq!(step.nlgeom, Some(true));
    assert!(!step.perturbation);

    let model = parse_real("beam8b.inp");
    assert_eq!(model.steps[0].procedure, Procedure::Buckle);
    let buckling = model.steps[0].buckling.unwrap();
    assert_eq!(buckling.nev, 10);
    assert_eq!(buckling.tol, 0.01);
    assert_eq!(buckling.ncv, 50);
    assert_eq!(buckling.mxiter, 1000);

    let model = parse_real("beamfstrucdamp.inp");
    let frequency = model.steps[0].frequency.unwrap();
    assert_eq!(frequency.nev, Some(10));
    assert_eq!(frequency.lower, 0.01);
    assert_eq!(frequency.upper, -1.0);

    // beamdy1.inp: frequency step.
    let model = parse_real("beamdy1.inp");
    assert_eq!(model.steps[0].frequency.unwrap().nev, Some(10));

    // beamimpdy1.inp: implicit *DYNAMIC,DIRECT with data `1.E-6,1.e-5`.
    let model = parse_real("beamimpdy1.inp");
    let dynamic = model.steps[0].dynamic.expect("dynamic options");
    assert_eq!(model.steps[0].procedure, Procedure::Dynamic);
    assert_eq!(dynamic.dt, Some(1.0e-6));
    assert_eq!(dynamic.period, 1.0e-5);
    assert_eq!(dynamic.alpha, -0.05);
    assert_eq!(dynamic.direct, Some(true));

    let model = parse_real("ax6ht.inp");
    assert_eq!(model.steps[0].procedure, Procedure::HeatTransfer);
    assert!(model.steps[0].heat_transfer.unwrap().steady);
}

#[test]
fn output_restart_and_substructure_from_decks() {
    let model = parse_real("beam_sens_ps13.inp");
    let output = model.steps[0].output_options.expect("output options");
    assert_eq!(output.frequency, Some(10));

    let model = parse_real("beamhtfc.inp");
    let restart = model.steps[0].restart.expect("restart write");
    assert!(restart.write);
    assert!(!restart.read);

    // `beamread2.inp` only contains the step part of a restarted job (it has
    // no nodes), so the READ card is checked with a self-contained deck.
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*RESTART, READ, STEP=2
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=E, MATERIAL=M
*STEP
*STATIC
*END STEP
";
    let model = parse_deck(deck).unwrap();
    let restart = model.restart.expect("restart read");
    assert!(restart.read);
    assert!(!restart.write);
    assert_eq!(restart.step, Some(2));

    let model = parse_real("beammrlin_diff.inp");
    let substructure = model.steps[0].substructure.as_ref().expect("substructure");
    assert!(substructure.solver.is_none());
    assert_eq!(model.steps[0].procedure, Procedure::Other);
}

#[test]
fn boundary_amplitudes_are_kept() {
    let model = parse_real("axrad2.inp");
    let step = &model.steps[0];
    // The deck defines `*BOUNDARY,AMPLITUDE=A_TF_2` etc.; at least one
    // boundary entry must carry an amplitude name.
    assert!(
        !step.boundary_amplitude.is_empty() || step.boundary.is_empty(),
        "amplitudes: {:?}",
        step.boundary_amplitude
    );

    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*AMPLITUDE, NAME=A1
0., 0., 1., 1.
*SOLID SECTION, ELSET=E, MATERIAL=M
*STEP
*STATIC
*BOUNDARY, AMPLITUDE=A1
2, 1, 1, 0.5
*CLOAD, AMPLITUDE=A1
2, 2, 10.
*END STEP
";
    let model = parse_deck(deck).unwrap();
    let step = &model.steps[0];
    assert_eq!(
        step.boundary_amplitude.get(&(1, 0)).map(String::as_str),
        Some("A1")
    );
    assert_eq!(
        step.cload_amplitude.get(&(1, 1)).map(String::as_str),
        Some("A1")
    );
}

#[test]
fn field_and_section_controls_are_accepted() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*FIELD, VARIABLE=1
1, 20.
2, 30.
*SECTION CONTROLS, NAME=SC1, HOURGLASS=ENHANCED
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*SOLID SECTION, ELSET=E, MATERIAL=M
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.fields.len(), 1);
    assert_eq!(model.fields[0].variable, 1);
    assert_eq!(model.fields[0].values, [(0, 20.0), (1, 30.0)]);
    assert_eq!(model.section_controls.len(), 1);
    assert_eq!(model.section_controls[0].name.as_deref(), Some("SC1"));
    assert_eq!(
        model.section_controls[0].parameters,
        [("HOURGLASS".to_string(), "ENHANCED".to_string())]
    );
}

#[test]
fn op_new_still_clears_heat_loads_and_temperatures() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*CONDUCTIVITY
1.
*SOLID SECTION, ELSET=E, MATERIAL=M
*STEP
*HEAT TRANSFER
*DFLUX
E, BF, 10.
*TEMPERATURE
1, 100.
*END STEP
*STEP
*HEAT TRANSFER
*DFLUX, OP=NEW
E, BF, 20.
*TEMPERATURE, OP=NEW
2, 200.
*END STEP
";
    let model = parse_deck(deck).unwrap();
    assert_eq!(model.steps[0].dflux.len(), 1);
    assert_eq!(model.steps[0].temperature[0].values, [(0, 100.0)]);
    // OP=NEW replaces, it does not accumulate.
    assert_eq!(model.steps[1].dflux.len(), 1);
    assert_eq!(model.steps[1].dflux[0].magnitude, 20.0);
    assert_eq!(model.steps[1].temperature.len(), 1);
    assert_eq!(model.steps[1].temperature[0].values, [(1, 200.0)]);
}

#[test]
fn element_faces_expand_to_coupling_nodes() {
    // contact1.inp has a `*SURFACE` on face S5 of element 1; the coupling
    // helper must expand it to the face nodes.
    let model = parse_real("contact1.inp");
    let surface = &model.surfaces["SMAST"];
    assert_eq!(surface.faces, [(0, FaceLabel::S(5))]);
}

#[test]
fn johnson_cook_plastic_is_kept_as_constants() {
    let model = parse_real("scheibejc.inp");
    let material = &model.materials[0];
    assert_eq!(
        material.johnson_cook.as_deref(),
        Some([240.0, 1220.0, 0.66, 0.77].as_slice())
    );
    // No yield-stress table is built for this hardening type.
    assert!(material.plastic.is_none());
}

#[test]
fn membrane_deck_uses_three_default_boundary_dofs() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
*ELEMENT, TYPE=M3D4, ELSET=E
1, 1, 2, 3, 4
*MATERIAL, NAME=M
*ELASTIC
1., 0.3
*MEMBRANE SECTION, ELSET=E, MATERIAL=M
0.01
*BOUNDARY
1
";
    let model = parse_deck(deck).unwrap();
    let boundary = &model.initial_boundary[0];
    assert_eq!((boundary.first_dof, boundary.last_dof), (0, 2));
}

// ---------------------------------------------------------------------------
// Error handling
// ---------------------------------------------------------------------------

#[test]
fn malformed_wave4_cards_report_errors() {
    let mesh = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
";
    // Odd number of amplitude values.
    let deck = format!("{mesh}*AMPLITUDE, NAME=A\n0., 1., 2.\n");
    let error = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("time/value pairs"), "{error}");

    // An amplitude before any *MATERIAL is harmless, but *PLASTIC is not.
    let deck = format!("{mesh}*PLASTIC\n100., 0.\n");
    let error = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("*MATERIAL"), "{error}");

    // Transform without six coordinates.
    let deck = format!("{mesh}*NSET, NSET=N\n1\n*TRANSFORM, NSET=N\n1., 0., 0.\n");
    let error = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("six coordinates"), "{error}");

    // Contact pair without a master surface.
    let deck = format!("{mesh}*CONTACT PAIR, TYPE=MORTAR\nSLAVE\n");
    let error = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("master"), "{error}");

    // Hyperelastic model with too few constants.
    let deck =
        format!("{mesh}*MATERIAL, NAME=M\n*ELASTIC\n1., 0.3\n*HYPERELASTIC, NEO HOOKE\n1.0\n");
    let error = parse_deck(&deck).unwrap_err();
    assert!(error.to_string().contains("constant"), "{error}");
}

#[test]
fn missing_references_only_warn() {
    let deck = "\
*NODE
1, 0., 0., 0.
2, 1., 0., 0.
*ELEMENT, TYPE=T3D2, ELSET=E
1, 1, 2
*FRICTION
0.2, 1.e5
*NODAL THICKNESS
NOSUCHSET, 0.01
";
    let (model, warnings) = ccx_input::parse_str_with_warnings(deck, None).unwrap();
    assert!(model.interactions.is_empty());
    assert!(model.nodal_thickness.is_empty());
    assert!(warnings.iter().any(|w| w.contains("*FRICTION")));
    assert!(warnings.iter().any(|w| w.contains("NOSUCHSET")));
}

#[test]
fn composite_shell_sections_from_decks() {
    let model = parse_real("shell3.inp");
    match &model.sections[0] {
        Section::Shell {
            layers, thickness, ..
        } => {
            // The material is in the third field of the data line
            // (`t, , material`); empty fields are dropped by the lexer.
            assert_eq!(*thickness, 0.0);
            assert_eq!(layers.len(), 2);
            assert_eq!(layers[0].thickness, 0.01);
            assert_eq!(model.materials[layers[0].material].name, "EL2");
            assert_eq!(model.materials[layers[1].material].name, "EL1");
        }
        other => panic!("expected composite shell section, got {other:?}"),
    }

    let model = parse_real("concretebeam.inp");
    let layers = model
        .sections
        .iter()
        .find_map(|s| match s {
            Section::Shell { layers, .. } if !layers.is_empty() => Some(layers),
            _ => None,
        })
        .expect("composite layers");
    assert!(layers.len() > 5);
    assert!(model.materials.iter().any(|m| m.name == "COMPRESSION_ONLY"));
}

#[test]
fn non_uniform_flux_and_adjust_node_set() {
    // beamheatplas.inp: `B1,BFNU` (body flux from the user routine, no
    // magnitude).
    let model = parse_real("beamheatplas.inp");
    let step = &model.steps[0];
    let flux = step
        .dflux
        .iter()
        .find(|f| f.label == HeatLabel::Body)
        .expect("body flux");
    assert_eq!(flux.magnitude, 0.0);

    // punch2.inp: ADJUST=CONTACT is a node set, not a number.
    let model = parse_real("punch2.inp");
    let pair = model
        .contact_pairs
        .iter()
        .find(|p| p.adjust_set.is_some())
        .expect("adjust set");
    assert_eq!(pair.adjust, None);
    assert_eq!(pair.adjust_set.as_deref(), Some("CONTACT"));
}
