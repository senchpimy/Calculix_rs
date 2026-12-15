//! Integration-point viscous stress (`SVF`/`VSTRES`) tests.
//!
//! `test/couette5.inp` prints `*EL PRINT, ELSET=Eall` `SVF`: one row per
//! element and integration point.  The reference file
//! `test/couette5.dat.ref` therefore has 20 x 8 = 160 rows with the shear
//! `sxy = mu du/dy` (the deck is Couette flow with an adverse pressure
//! gradient).  The first element sits between the moving plate (`u = 1`) and
//! `y = 0.95` (`u = 0.8075001`), so `sxy = 3.849998`; the last element has
//! `sxy = -1.849998`.
//!
//! The mesh and the periodic equation are read from the deck itself so the
//! test cannot drift away from `../test`.

use ccx_cfd::{
    CfdBc, CfdConstraint, CfdDof, CfdMesh, CfdOptions, CfdProperties, CfdSetup, CfdStressPoint,
    CfdThermal, integration_point_stress, solve_steady_advanced,
};
use ccx_model::ElementType;

/// Minimal reader for the parts of a Couette deck the stress test needs.
struct Deck {
    coords: Vec<[f64; 3]>,
    connectivity: Vec<Vec<usize>>,
    sets: Vec<(String, Vec<usize>)>,
    constraints: Vec<CfdConstraint>,
}

fn parse_deck(text: &str) -> Deck {
    let mut coords: Vec<(usize, [f64; 3])> = Vec::new();
    let mut elements: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut sets: Vec<(String, Vec<usize>)> = Vec::new();
    let mut constraints = Vec::new();
    let mut block = String::new();
    let mut set_name = String::new();
    let mut set_nodes: Vec<usize> = Vec::new();
    let mut equation_terms: Vec<(usize, usize, f64)> = Vec::new();
    let mut equation_remaining = 0usize;
    let flush_set =
        |sets: &mut Vec<(String, Vec<usize>)>, name: &mut String, nodes: &mut Vec<usize>| {
            if !name.is_empty() {
                sets.push((std::mem::take(name), std::mem::take(nodes)));
            }
        };
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if trimmed.starts_with('*') {
            flush_set(&mut sets, &mut set_name, &mut set_nodes);
            let mut words = trimmed.split(',');
            block = words.next().unwrap_or("").trim().to_ascii_uppercase();
            if block == "*NSET" {
                for word in words {
                    if let Some(value) = word.trim().strip_prefix("NSET=") {
                        set_name = value.to_ascii_uppercase();
                    }
                }
            } else if block == "*EQUATION" {
                equation_terms.clear();
                equation_remaining = 0;
            }
            continue;
        }
        if block == "*NODE" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if fields.len() >= 4
                && let (Ok(id), Ok(x), Ok(y), Ok(z)) = (
                    fields[0].parse::<usize>(),
                    fields[1].parse::<f64>(),
                    fields[2].parse::<f64>(),
                    fields[3].parse::<f64>(),
                )
            {
                coords.push((id, [x, y, z]));
            }
        } else if block == "*ELEMENT" {
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if let Ok(id) = fields[0].parse::<usize>() {
                let nodes: Vec<usize> = fields[1..]
                    .iter()
                    .filter_map(|field| field.parse::<usize>().ok())
                    .map(|node| node - 1)
                    .collect();
                elements.push((id, nodes));
            }
        } else if block == "*NSET" {
            for field in trimmed.split(',') {
                if let Ok(node) = field.trim().parse::<usize>() {
                    set_nodes.push(node - 1);
                }
            }
        } else if block == "*BOUNDARY" {
            // Boundary data are derived from coordinates and the Nin/Nout
            // sets; the velocities are the standard Couette ones.
        } else if block == "*EQUATION" {
            if equation_remaining == 0 {
                equation_remaining = trimmed.parse::<usize>().unwrap_or(0);
            } else {
                let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
                if fields.len() >= 3
                    && let (Ok(node), Ok(dof), Ok(coef)) = (
                        fields[0].parse::<usize>(),
                        fields[1].parse::<usize>(),
                        fields[2].parse::<f64>(),
                    )
                    && coef != 0.0
                {
                    equation_terms.push((node - 1, dof - 1, coef));
                }
                equation_remaining -= 1;
                if equation_remaining == 0 {
                    // Dependent = first term with a negative coefficient;
                    // the masters are the positive terms (the zero terms in
                    // the deck are no-ops).  `couette5` has both velocity
                    // equations (dof 1..3) and periodic temperature equations
                    // (dof 11).
                    let map = |node: usize, dof: usize| -> Option<CfdDof> {
                        match dof {
                            0..=2 => Some(CfdDof::Velocity {
                                node,
                                component: dof,
                            }),
                            10 => Some(CfdDof::Temperature { node }),
                            _ => None,
                        }
                    };
                    if let Some(dep) = equation_terms.iter().find(|(_, _, c)| *c < 0.0)
                        && let Some(dependent) = map(dep.0, dep.1)
                    {
                        let masters = equation_terms
                            .iter()
                            .filter(|(_, _, c)| *c > 0.0)
                            .filter_map(|(node, dof, coef)| {
                                map(*node, *dof).map(|m| (m, coef / -dep.2))
                            })
                            .collect();
                        constraints.push(CfdConstraint {
                            dependent,
                            masters,
                            offset: 0.0,
                        });
                    }
                }
            }
        }
    }
    flush_set(&mut sets, &mut set_name, &mut set_nodes);
    coords.sort_by_key(|(id, _)| *id);
    elements.sort_by_key(|(id, _)| *id);
    let coords: Vec<[f64; 3]> = coords.into_iter().map(|(_, c)| c).collect();
    Deck {
        coords,
        connectivity: elements.into_iter().map(|(_, nodes)| nodes).collect(),
        sets,
        constraints,
    }
}

fn set(deck: &Deck, name: &str) -> Vec<usize> {
    deck.sets
        .iter()
        .find(|(set, _)| set == name)
        .map(|(_, nodes)| nodes.clone())
        .unwrap_or_default()
}

fn couette5() -> (Deck, CfdMesh, Vec<CfdBc>) {
    let deck = parse_deck(include_str!("../../../../test/couette5.inp"));
    let ne = deck.connectivity.len();
    let mesh = CfdMesh {
        etypes: vec![ElementType::F3D8; ne],
        connectivity: deck.connectivity.clone(),
        coords: deck.coords.clone(),
        thickness: Vec::new(),
    };
    let nin = set(&deck, "NIN");
    let nout = set(&deck, "NOUT");
    assert!(!nin.is_empty() && !nout.is_empty());
    let bottom: Vec<usize> = (0..deck.coords.len())
        .filter(|&node| deck.coords[node][1].abs() < 1e-12)
        .collect();
    let top: Vec<usize> = (0..deck.coords.len())
        .filter(|&node| (deck.coords[node][1] - 1.0).abs() < 1e-12)
        .collect();
    let bcs = vec![
        CfdBc::Wall { nodes: bottom },
        CfdBc::Pressure {
            nodes: nin,
            value: 1.0,
        },
        CfdBc::Pressure {
            nodes: nout,
            value: 1.6,
        },
        CfdBc::VelocityComponent {
            nodes: (0..deck.coords.len()).collect(),
            component: 2,
            value: 0.0,
        },
        CfdBc::VelocityComponent {
            nodes: top.clone(),
            component: 0,
            value: 1.0,
        },
        CfdBc::VelocityComponent {
            nodes: top,
            component: 1,
            value: 0.0,
        },
    ];
    // The moving plate is not a no-slip wall for the y velocity (the deck
    // fixes `Nup,2,2,0`); the Wall entry above only covers the bottom.
    (deck, mesh, bcs)
}

#[test]
fn couette5_svf_matches_the_reference_integration_point_values() {
    let (deck, mesh, bcs) = couette5();
    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    };
    let result =
        solve_steady_advanced_with_constraints(&mesh, &props, &bcs, &opts, &deck.constraints);
    assert!(result.converged, "couette5 did not converge");

    // Reference velocity at node 2 (y = 0.95): 0.8075001 (the port is within
    // 0.4 %, as `test/couette5.dat.ref`).
    assert!(
        (result.velocities[1][0] - 0.807_500_1).abs() < 4e-3,
        "node 2 u = {}",
        result.velocities[1][0]
    );

    assert_eq!(result.stress_points.len(), 20 * 8);
    let first = &result.stress_points[..8];
    let last = &result.stress_points[152..160];
    for point in first {
        assert_eq!(point.element, 0);
        assert!(
            (point.stress[3] - 3.849_998).abs() < 0.02,
            "first element sxy = {}",
            point.stress[3]
        );
        for (component, value) in point.stress.iter().enumerate() {
            if component != 3 {
                assert!(
                    value.abs() < 0.02,
                    "first element component {component} = {value}"
                );
            }
        }
    }
    for point in last {
        assert_eq!(point.element, 19);
        assert!(
            (point.stress[3] + 1.849_998).abs() < 0.02,
            "last element sxy = {}",
            point.stress[3]
        );
    }

    // The additive free function reproduces the field from the velocities.
    let ip = integration_point_stress(&mesh, &props, &result.velocities).unwrap();
    assert_eq!(ip.len(), result.stress_points.len());
    for (a, b) in ip.iter().zip(&result.stress_points) {
        assert_eq!(a.element, b.element);
        assert_eq!(a.point, b.point);
        for (x, y) in a.stress.iter().zip(&b.stress) {
            assert!((x - y).abs() < 1e-12);
        }
    }
}

/// `solve_steady_advanced` with only the linear constraints (the helper keeps
/// the test readable).
fn solve_steady_advanced_with_constraints(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    constraints: &[CfdConstraint],
) -> ccx_cfd::CfdResult {
    let setup = ccx_cfd::CfdSetup {
        constraints,
        ..ccx_cfd::CfdSetup::default()
    };
    ccx_cfd::solve_steady_advanced(mesh, props, bcs, opts, &setup).unwrap()
}

#[test]
fn linear_shear_has_the_reference_component_order() {
    // Unit cube with u = (y, 0, 0): sxy = mu du/dy = mu, all else zero.
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let mesh = CfdMesh {
        etypes: vec![ElementType::C3D8],
        connectivity: vec![(0..8).collect()],
        coords: coords.clone(),
        thickness: Vec::new(),
    };
    let velocities: Vec<[f64; 3]> = coords.iter().map(|c| [c[1], 0.0, 0.0]).collect();
    let props = CfdProperties {
        density: 2.0,
        viscosity: 3.0,
    };
    let points: Vec<CfdStressPoint> = integration_point_stress(&mesh, &props, &velocities).unwrap();
    assert_eq!(points.len(), 8);
    for point in &points {
        assert!((point.stress[3] - 3.0).abs() < 1e-12, "{:?}", point.stress);
        for (component, value) in point.stress.iter().enumerate() {
            if component != 3 {
                assert!(value.abs() < 1e-12, "{:?}", point.stress);
            }
        }
    }
}

/// Parse the `static temperatures` block of a `.dat.ref` file.
fn reference_temperatures(text: &str) -> Vec<f64> {
    let mut out = Vec::new();
    let mut on = false;
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.contains("static temperatures") {
            on = true;
            continue;
        }
        if trimmed.contains("static pressures") || trimmed.contains("viscous stresses") {
            on = false;
        }
        if on {
            let fields: Vec<&str> = trimmed.split_whitespace().collect();
            if fields.len() >= 2
                && let (Ok(_), Ok(value)) = (fields[0].parse::<usize>(), fields[1].parse::<f64>())
            {
                out.push(value);
            }
        }
    }
    out
}

/// Energy equation regression for `couette5`: the periodic temperature
/// `*EQUATION`s and the fixed wall temperature reproduce the `.dat.ref`
/// profile, including the enthalpy/pressure-work term of
/// `src/e_c3d_v1rhs.f` (`enthalpy = sum shpv*(vcon(0)+p)`).  Without that
/// term the peak temperature is off by ~0.11.
#[test]
fn couette5_energy_matches_the_reference_temperature_profile() {
    let (deck, mesh, bcs) = couette5();
    let reference = reference_temperatures(include_str!("../../../../test/couette5.dat.ref"));
    assert_eq!(reference.len(), mesh.coords.len());

    let bottom: Vec<usize> = (0..deck.coords.len())
        .filter(|&node| deck.coords[node][1].abs() < 1e-12)
        .collect();
    let top: Vec<usize> = (0..deck.coords.len())
        .filter(|&node| (deck.coords[node][1] - 1.0).abs() < 1e-12)
        .collect();
    let mut thermal_bcs = bcs.clone();
    thermal_bcs.push(CfdBc::Temperature {
        nodes: bottom,
        value: 1.0,
    });
    thermal_bcs.push(CfdBc::Temperature {
        nodes: top,
        value: 1.0,
    });

    let props = CfdProperties {
        density: 1.0,
        viscosity: 1.0,
    };
    let opts = CfdOptions {
        steady: true,
        dt: 0.0,
        max_iter: 20_000,
        tol: 1e-8,
        ..CfdOptions::default()
    };
    let setup = CfdSetup {
        constraints: &deck.constraints,
        thermal: Some(CfdThermal {
            conductivity: 1.0,
            specific_heat: 1.0,
            reference_temperature: 1.0,
        }),
        ..CfdSetup::default()
    };
    let result = solve_steady_advanced(&mesh, &props, &thermal_bcs, &opts, &setup).unwrap();
    assert!(result.converged, "couette5 thermal run did not converge");

    let mut max_diff = 0.0_f64;
    for (a, b) in result.temperatures.iter().zip(&reference) {
        max_diff = max_diff.max((a - b).abs());
    }
    assert!(
        max_diff < 1e-3,
        "couette5 temperature max diff {max_diff:e} (reference block max 1.371)"
    );

    // The wall temperature is the Dirichlet value and the peak is the
    // reference hot spot.
    let wall = deck.coords.iter().position(|c| c[1].abs() < 1e-12).unwrap();
    assert!((result.temperatures[wall] - 1.0).abs() < 1e-12);
    let peak = result
        .temperatures
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let reference_peak = reference.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (peak - reference_peak).abs() < 1e-3,
        "peak temperature {peak} vs reference {reference_peak}"
    );
}
