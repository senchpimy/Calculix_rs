//! Fanno gas-pipe tests, including a comparison with
//! `../test/gaspipe-fanno9.dat.ref`.

use ccx_fluid::{
    FannoMode, FannoPipe, FrictionLaw, GasState, NetworkElement, NetworkKind, NetworkOptions,
    NetworkProperties, fanno_mass_flow, solve_network,
};

// Data of test/gaspipe-fanno9.inp (units: mm, t, s, K, MPa -> N/mm^2).
const R: f64 = 287.0e6;
const CP_550: f64 = 1.0399e9; // linear interpolation of the deck's table at 550 K
const MU_550: f64 = 2.84304e-11; // idem
const AREA: f64 = 706.86;
const DIAMETER: f64 = 30.0;
const LENGTH: f64 = 55.55;

fn pipe() -> FannoPipe {
    FannoPipe {
        area: AREA,
        diameter: DIAMETER,
        length: LENGTH,
        roughness: 0.0,
        form_factor: 1.0,
        gas_constant: R,
        specific_heat: CP_550,
        viscosity: MU_550,
        friction_law: FrictionLaw::Colebrook,
        friction_multiplier: 1.0,
    }
}

#[test]
fn fanno_isothermal_solution_matches_gaspipe1_reference() {
    // test/gaspipe1.inp: isothermal pipe A=706.8583 mm^2, D=30 mm, L=50 mm,
    // pt1=0.5443 MPa, pt2=0.54 MPa, Tt1=819 K.  The reference mass flow is
    // 4.857449e-1 kg/s, the constant static temperature 755.4806 K and the
    // downstream total temperature 821.561 K.
    let cp = 1087.65e0;
    let mu = 3.49664e-5;
    let pipe = FannoPipe {
        area: 706.8583e-6,
        diameter: 30e-3,
        length: 50e-3,
        roughness: 0.0,
        form_factor: 1.0,
        gas_constant: 287.0,
        specific_heat: cp,
        viscosity: mu,
        friction_law: FrictionLaw::Colebrook,
        friction_multiplier: 1.0,
    };
    let inlet = GasState {
        pressure: 5.443e5,
        temperature: 819.0,
        mass_flow: 0.0,
    };
    let solution = ccx_fluid::fanno_solution(&pipe, &inlet, 5.4e5, FannoMode::Isothermal).unwrap();
    assert!(
        (solution.mass_flow - 4.857449e-1).abs() / 4.857449e-1 < 2.0e-3,
        "mass flow = {}",
        solution.mass_flow
    );
    assert!(
        (solution.static_temperature_inlet - 755.4806).abs() / 755.4806 < 2.0e-3,
        "static temperature = {}",
        solution.static_temperature_inlet
    );
    assert!(
        (solution.total_temperature_outlet - 821.561).abs() / 821.561 < 2.0e-3,
        "outlet total temperature = {}",
        solution.total_temperature_outlet
    );
}

#[test]
fn fanno_single_element_matches_gaspipe_fanno9_reference() {
    // First element of gaspipe-fanno9: p1 = 0.47, p2 = 0.4678554 (the
    // reference pressure at node 7002).  The reference mass flow through
    // every element is 4.447562e-4.
    let inlet = GasState {
        pressure: 0.47,
        temperature: 550.0,
        mass_flow: 0.0,
    };
    let mdot = fanno_mass_flow(&pipe(), &inlet, 0.4678554, FannoMode::Adiabatic).unwrap();
    assert!(
        (mdot - 4.447562e-4).abs() / 4.447562e-4 < 2.0e-3,
        "mdot = {mdot}, reference = 4.447562e-4"
    );
}

#[test]
fn fanno_series_network_reproduces_the_reference_mass_flow_and_pressures() {
    // Corner nodes 0..=9 correspond to the chain 3, 7002, ..., 7016, 4 of
    // gaspipe-fanno9.inp.
    let network: Vec<NetworkElement> = (0..9)
        .map(|i| NetworkElement {
            kind: NetworkKind::GasPipeAdiabatic,
            nodes: [i, i + 1],
            length: LENGTH,
            diameter: DIAMETER,
            area: AREA,
            friction_law: FrictionLaw::Colebrook,
            roughness: 0.0,
        })
        .collect();
    let mut initial = Vec::new();
    for i in 0..=9 {
        let p = 0.47 + (0.45 - 0.47) * i as f64 / 9.0;
        initial.push(GasState {
            pressure: p,
            temperature: 550.0,
            mass_flow: 0.0,
        });
    }
    let mut opts = NetworkOptions::new(
        NetworkProperties {
            density: 1.0,
            viscosity: MU_550,
            gas_constant: R,
            specific_heat: CP_550,
        },
        10,
    );
    opts.fixed_pressure[0] = Some(0.47);
    opts.fixed_pressure[9] = Some(0.45);
    opts.max_iter = 100;
    opts.tol = 1e-12;
    let result = solve_network(&network, &initial, &opts).unwrap();
    // Net outflow is +mdot at the inlet node and -mdot at the outlet.
    let mdot = 0.5 * (result[0].mass_flow - result[9].mass_flow);
    assert!(
        (mdot - 4.447562e-4).abs() / 4.447562e-4 < 3.0e-3,
        "mdot = {mdot}, reference = 4.447562e-4"
    );
    // Reference pressures at the first two interior nodes.
    assert!(
        (result[1].pressure - 0.4678554).abs() < 5e-5,
        "p1 = {}, reference = 0.4678554",
        result[1].pressure
    );
    assert!(
        (result[2].pressure - 0.4656989).abs() < 5e-5,
        "p2 = {}, reference = 0.4656989",
        result[2].pressure
    );
    // Interior nodes conserve mass (net outflow ~ 0).
    for s in &result[1..9] {
        assert!(
            s.mass_flow.abs() < 1e-12,
            "interior outflow {}",
            s.mass_flow
        );
    }
}

#[test]
fn fanno_errors_are_reported() {
    let inlet = GasState {
        pressure: 0.47,
        temperature: 550.0,
        mass_flow: 0.0,
    };
    let mut p = pipe();
    p.diameter = 0.0;
    assert!(fanno_mass_flow(&p, &inlet, 0.45, FannoMode::Adiabatic).is_err());
    let mut p = pipe();
    p.specific_heat = p.gas_constant;
    assert!(fanno_mass_flow(&p, &inlet, 0.45, FannoMode::Adiabatic).is_err());
    assert!(fanno_mass_flow(&pipe(), &inlet, -1.0, FannoMode::Adiabatic).is_err());
    assert!(fanno_mass_flow(&pipe(), &inlet, 0.47, FannoMode::Adiabatic).unwrap() == 0.0);
}

#[test]
fn static_temperature_matches_the_gaspipe9_reference() {
    // gaspipe9 node 7002: Tt = 550 K, pt = 0.4678554, A = 706.8583 and
    // mdot = 4.447552e-4; the reference static temperature is 521.1474 K.
    let cp = 1.0292e9_f64;
    let r = 287.0e6_f64;
    let kappa = cp / (cp - r);
    let ts =
        ccx_fluid::static_temperature(4.447552e-4, 550.0, 0.4678554, kappa, r, 706.8583, false);
    assert!(
        (ts - 521.1474).abs() < 0.5,
        "static temperature {ts}, reference 521.1474"
    );
}

#[test]
fn static_temperature_is_the_total_value_at_zero_flow() {
    let cp = 1.0292e9_f64;
    let r = 287.0e6_f64;
    let kappa = cp / (cp - r);
    let ts = ccx_fluid::static_temperature(0.0, 550.0, 0.4678554, kappa, r, 706.8583, false);
    assert_eq!(ts, 550.0);
}
