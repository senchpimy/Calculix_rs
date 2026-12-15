//! One-dimensional network tests.

use ccx_fluid::{
    FluidError, FrictionLaw, GasState, NetworkElement, NetworkKind, NetworkOptions,
    NetworkProperties, network_residual, solve_network,
};
use std::f64::consts::PI;

fn water() -> NetworkProperties {
    NetworkProperties {
        density: 1000.0,
        viscosity: 1.0e-2,
        gas_constant: 0.0,
        specific_heat: 0.0,
    }
}

fn pipe(nodes: [usize; 2], length: f64, diameter: f64, law: FrictionLaw) -> NetworkElement {
    NetworkElement {
        kind: NetworkKind::LiquidPipe,
        nodes,
        length,
        diameter,
        area: 0.25 * PI * diameter * diameter,
        friction_law: law,
        roughness: 0.0,
    }
}

#[test]
fn hagen_poiseuille_flow_from_the_network_element() {
    // Q = pi D^4 dp / (128 mu L) is exactly the laminar Darcy law with
    // f = 64/Re.  One element, fixed pressures at both ends.
    let d = 0.01;
    let length = 1.0;
    let mu = 1.0e-2;
    let rho = 1000.0;
    let dp = 1.0;
    let element = pipe([0, 1], length, d, FrictionLaw::Laminar);
    let state = [
        GasState {
            pressure: dp,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 0.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
    ];
    let (residual, jacobian) = network_residual(&[element], &state, &water()).unwrap();
    let q_want = PI * d.powi(4) * dp / (128.0 * mu * length);
    let mdot_want = rho * q_want;
    assert!((residual[0] - mdot_want).abs() < 1e-7 * mdot_want.abs());
    assert!((residual[1] + mdot_want).abs() < 1e-7 * mdot_want.abs());
    // The Jacobian must be finite and non-degenerate.
    assert!(jacobian.iter().all(|v| v.is_finite()));
    assert!(jacobian[0].abs() > 0.0);
}

#[test]
fn t_junction_conserves_mass() {
    // Node 3 injects 0.01 kg/s, the junction 0 splits it between the two
    // outlets 1 and 2 (equal resistance), all pressures are gauge.
    let network = vec![
        pipe([3, 0], 2.0, 0.02, FrictionLaw::Laminar),
        pipe([0, 1], 1.0, 0.02, FrictionLaw::Laminar),
        pipe([0, 2], 1.0, 0.02, FrictionLaw::Laminar),
    ];
    let initial = [
        GasState {
            pressure: 500.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 0.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 0.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 1000.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
    ];
    let mut opts = NetworkOptions::new(water(), 4);
    opts.fixed_pressure[1] = Some(0.0);
    opts.fixed_pressure[2] = Some(0.0);
    opts.fixed_mass_flow[3] = Some(0.01);
    opts.tol = 1e-10;
    opts.max_iter = 80;
    let result = solve_network(&network, &initial, &opts).unwrap();
    // Junction net outflow is zero.
    assert!(result[0].mass_flow.abs() < 1e-9, "{:?}", result[0]);
    // Injected flow leaves through both outlets; outgoing flows are
    // reported as negative net outflow at the fixed-pressure nodes.
    let out = -(result[1].mass_flow + result[2].mass_flow);
    assert!((out - 0.01).abs() < 1e-9, "out = {out}");
    // Symmetry of the two identical branches.
    assert!((result[1].mass_flow - result[2].mass_flow).abs() < 1e-9);
    // Global conservation.
    let sum: f64 = result.iter().map(|s| s.mass_flow).sum();
    assert!(sum.abs() < 1e-9, "sum = {sum}");
    // The inlet pipe carries the full injection.
    assert!(result[3].pressure > result[0].pressure);
}

#[test]
fn gas_pipes_are_available_but_require_gas_properties() {
    let element = NetworkElement {
        kind: NetworkKind::GasPipeAdiabatic,
        nodes: [0, 1],
        length: 1.0,
        diameter: 0.03,
        area: 0.25 * PI * 0.03 * 0.03,
        friction_law: FrictionLaw::Colebrook,
        roughness: 0.0,
    };
    let state = [
        GasState {
            pressure: 2.0e5,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 1.9e5,
            temperature: 300.0,
            mass_flow: 0.0,
        },
    ];
    let mut props = water();
    props.gas_constant = 287.0;
    props.specific_heat = 1004.5;
    props.viscosity = 1.8e-5;
    let (residual, _) = network_residual(&[element], &state, &props).unwrap();
    assert!(residual[0].is_finite());
    assert!(residual[0] > 0.0);
}

#[test]
fn error_cases() {
    assert!(matches!(
        network_residual(&[], &[], &water()),
        Err(FluidError::EmptyNetwork)
    ));
    let e = pipe([0, 1], 1.0, 0.01, FrictionLaw::Laminar);
    let state = [GasState {
        pressure: 1.0,
        temperature: 300.0,
        mass_flow: 0.0,
    }];
    assert!(matches!(
        network_residual(std::slice::from_ref(&e), &state, &water()),
        Err(FluidError::InvalidState { .. })
    ));
    let bad = NetworkElement {
        diameter: 0.0,
        ..e.clone()
    };
    let two = [
        GasState {
            pressure: 1.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
        GasState {
            pressure: 0.0,
            temperature: 300.0,
            mass_flow: 0.0,
        },
    ];
    assert!(matches!(
        network_residual(&[bad], &two, &water()),
        Err(FluidError::InvalidElement { .. })
    ));
    // No fixed pressure => singular.
    let opts = NetworkOptions::new(water(), 2);
    assert!(matches!(
        solve_network(&[e], &two, &opts),
        Err(FluidError::SingularSystem)
    ));
}
