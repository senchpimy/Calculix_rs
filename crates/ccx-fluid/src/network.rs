//! One-dimensional network elements (`D` elements).
//!
//! A CalculiX network element has two corner nodes and one midside node.
//! The midside degree of freedom is the element mass flow (positive from
//! local node 1 to local node 3), while the corner nodes carry pressure and
//! temperature (`doc/CalculiX.tex`, "Three-node network element (D)";
//! `src/networkstiff.f`, `src/networkforc.f`).  This crate stores only the
//! two corner nodes in [`NetworkElement::nodes`] and derives the element
//! flow from the pressure difference, which is the one-dimensional element
//! equation of the corresponding fluid section.
//!
//! Sign convention: `network_residual` returns the **net outflow** of every
//! node.  A positive element flow leaves `nodes[0]` and enters
//! `nodes[1]`.  Hence a converged network satisfies `outflow = injection`
//! at every free node, which is the discrete continuity equation.

use crate::{
    FannoMode, FannoPipe, FluidError, FrictionLaw, GasState, fanno_mass_flow, friction_factor,
};

/// Type of a one-dimensional network element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NetworkKind {
    /// Incompressible liquid pipe (Darcy-Weisbach).
    LiquidPipe,
    /// Adiabatic Fanno gas pipe (`GAPFA`).
    GasPipeAdiabatic,
    /// Isothermal Fanno gas pipe (`GAPFI`).
    GasPipeIsothermal,
}

/// A two-node network element.
///
/// The fields are exactly the data needed by the generic `D` element for a
/// circular constant-area pipe.  The missing midside node of CalculiX is
/// not needed here because the mass flow is recovered from the element
/// equation.
#[derive(Debug, Clone, PartialEq)]
pub struct NetworkElement {
    /// Element kind.
    pub kind: NetworkKind,
    /// Corner nodes: flow is positive from `nodes[0]` to `nodes[1]`.
    pub nodes: [usize; 2],
    /// Pipe length.
    pub length: f64,
    /// Hydraulic diameter.
    pub diameter: f64,
    /// Cross-sectional area.
    pub area: f64,
    /// Friction law.
    pub friction_law: FrictionLaw,
    /// Absolute wall roughness (`ks`).
    pub roughness: f64,
}

/// Fluid data shared by all elements of a network.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NetworkProperties {
    /// Liquid density (ignored for gases).
    pub density: f64,
    /// Dynamic viscosity.
    pub viscosity: f64,
    /// Specific gas constant (gases only).
    pub gas_constant: f64,
    /// Specific heat at constant pressure (gases only).
    pub specific_heat: f64,
}

/// Boundary conditions and iteration control for [`solve_network`].
///
/// The three boundary vectors have one entry per network node.  An empty
/// vector is equivalent to `vec![None; n_nodes]`.
#[derive(Debug, Clone, PartialEq)]
pub struct NetworkOptions {
    /// Fluid properties.
    pub properties: NetworkProperties,
    /// Fixed nodal pressures (at least one is required).
    pub fixed_pressure: Vec<Option<f64>>,
    /// Fixed nodal temperatures.
    pub fixed_temperature: Vec<Option<f64>>,
    /// Fixed net mass-flow injection (positive into the network).
    pub fixed_mass_flow: Vec<Option<f64>>,
    /// Maximum Newton iterations.
    pub max_iter: usize,
    /// Absolute residual tolerance.
    pub tol: f64,
    /// Under-relaxation factor in `(0, 1]`.
    pub relaxation: f64,
}

impl NetworkOptions {
    /// Options for a network with `nodes` nodes and default iteration
    /// control (`50`, `1e-9`, `1.0`).
    pub fn new(properties: NetworkProperties, nodes: usize) -> Self {
        Self {
            properties,
            fixed_pressure: vec![None; nodes],
            fixed_temperature: vec![None; nodes],
            fixed_mass_flow: vec![None; nodes],
            max_iter: 50,
            tol: 1.0e-9,
            relaxation: 1.0,
        }
    }
}

fn validate_element(element: &NetworkElement, index: usize) -> Result<(), FluidError> {
    for (what, value) in [
        ("length", element.length),
        ("diameter", element.diameter),
        ("area", element.area),
    ] {
        if !value.is_finite() || value <= 0.0 {
            return Err(FluidError::InvalidElement {
                element: index,
                message: format!("{what} must be finite and > 0, got {value}"),
            });
        }
    }
    if !element.roughness.is_finite() || element.roughness < 0.0 {
        return Err(FluidError::InvalidElement {
            element: index,
            message: format!(
                "roughness must be finite and >= 0, got {}",
                element.roughness
            ),
        });
    }
    if element.nodes[0] == element.nodes[1] {
        return Err(FluidError::InvalidElement {
            element: index,
            message: "the two corner nodes must be different".into(),
        });
    }
    if let FrictionLaw::Constant(c) = element.friction_law
        && (!c.is_finite() || c <= 0.0)
    {
        return Err(FluidError::InvalidElement {
            element: index,
            message: format!("constant friction factor must be > 0, got {c}"),
        });
    }
    Ok(())
}

/// Number of nodes of a network and validation of element indices.
fn node_count(network: &[NetworkElement]) -> Result<usize, FluidError> {
    if network.is_empty() {
        return Err(FluidError::EmptyNetwork);
    }
    let mut n = 0;
    for (i, element) in network.iter().enumerate() {
        validate_element(element, i)?;
        n = n.max(element.nodes[0] + 1).max(element.nodes[1] + 1);
    }
    Ok(n)
}

/// Darcy-Weisbach flow of an incompressible pipe.
fn liquid_pipe_flow(
    element: &NetworkElement,
    p1: f64,
    p2: f64,
    properties: &NetworkProperties,
) -> Result<f64, FluidError> {
    if !properties.density.is_finite() || properties.density <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "network density",
            value: properties.density,
        });
    }
    if !properties.viscosity.is_finite() || properties.viscosity <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "network viscosity",
            value: properties.viscosity,
        });
    }
    let dp = p1 - p2;
    if dp == 0.0 {
        return Ok(0.0);
    }
    let sign = dp.signum();
    let abs_dp = dp.abs();
    let l_over_d = element.length / element.diameter;
    let roughness_rel = element.roughness / element.diameter;
    let coefficient = 2.0 * properties.density * element.area * element.area * abs_dp;
    let mut mdot = sign * (coefficient / (0.02 * l_over_d)).sqrt();
    for _ in 0..200 {
        let re = (mdot.abs() * element.diameter) / (properties.viscosity * element.area);
        let f = friction_factor(re, roughness_rel, element.friction_law);
        if !f.is_finite() || f <= 0.0 {
            return Err(FluidError::InvalidElement {
                element: 0,
                message: format!("friction factor is not positive ({f})"),
            });
        }
        let target = sign * (coefficient / (f * l_over_d)).sqrt();
        let next = 0.5 * (mdot + target);
        if (next - mdot).abs() <= 1.0e-13 * next.abs().max(1.0) {
            return Ok(next);
        }
        mdot = next;
    }
    Err(FluidError::NoConvergence {
        routine: "liquid_pipe_flow",
        iterations: 200,
    })
}

/// Flow of a Fanno gas pipe between two nodal states.
fn gas_pipe_flow(
    element: &NetworkElement,
    s1: &GasState,
    s2: &GasState,
    properties: &NetworkProperties,
) -> Result<f64, FluidError> {
    let temperature = 0.5 * (s1.temperature + s2.temperature);
    if !temperature.is_finite() || temperature <= 0.0 {
        return Err(FluidError::InvalidProperty {
            what: "gas pipe temperature",
            value: temperature,
        });
    }
    let mode = match element.kind {
        NetworkKind::GasPipeAdiabatic => FannoMode::Adiabatic,
        NetworkKind::GasPipeIsothermal => FannoMode::Isothermal,
        NetworkKind::LiquidPipe => {
            return Err(FluidError::InvalidElement {
                element: 0,
                message: "liquid pipe passed to the gas flow routine".into(),
            });
        }
    };
    let pipe = FannoPipe {
        area: element.area,
        diameter: element.diameter,
        length: element.length,
        roughness: element.roughness,
        form_factor: 1.0,
        gas_constant: properties.gas_constant,
        specific_heat: properties.specific_heat,
        viscosity: properties.viscosity,
        friction_law: element.friction_law,
        friction_multiplier: 1.0,
    };
    let inlet = GasState {
        pressure: s1.pressure,
        temperature,
        mass_flow: 0.0,
    };
    fanno_mass_flow(&pipe, &inlet, s2.pressure, mode)
}

/// Mass flow of one element for the given nodal states.
fn element_flow(
    element: &NetworkElement,
    s1: &GasState,
    s2: &GasState,
    properties: &NetworkProperties,
) -> Result<f64, FluidError> {
    match element.kind {
        NetworkKind::LiquidPipe => liquid_pipe_flow(element, s1.pressure, s2.pressure, properties),
        NetworkKind::GasPipeAdiabatic | NetworkKind::GasPipeIsothermal => {
            gas_pipe_flow(element, s1, s2, properties)
        }
    }
}

/// Net outflow residual of every node.
fn mass_balance(
    network: &[NetworkElement],
    states: &[GasState],
    properties: &NetworkProperties,
) -> Result<Vec<f64>, FluidError> {
    let n = node_count(network)?;
    if states.len() != n {
        return Err(FluidError::InvalidState {
            node: 0,
            message: format!("{} states supplied for {n} nodes", states.len()),
        });
    }
    for (i, s) in states.iter().enumerate() {
        if !s.pressure.is_finite() {
            return Err(FluidError::InvalidState {
                node: i,
                message: format!("pressure is not finite ({})", s.pressure),
            });
        }
        if !s.temperature.is_finite() {
            return Err(FluidError::InvalidState {
                node: i,
                message: format!("temperature is not finite ({})", s.temperature),
            });
        }
    }
    let mut residual = vec![0.0; n];
    for (i, element) in network.iter().enumerate() {
        let [a, b] = element.nodes;
        if a >= n || b >= n {
            return Err(FluidError::NodeOutOfRange {
                element: i,
                node: a.max(b),
                nodes: n,
            });
        }
        if element.kind != NetworkKind::LiquidPipe
            && (states[a].pressure <= 0.0 || states[b].pressure <= 0.0)
        {
            return Err(FluidError::InvalidState {
                node: if states[a].pressure <= 0.0 { a } else { b },
                message: "gas network pressures must be > 0".into(),
            });
        }
        let flow = element_flow(element, &states[a], &states[b], properties)?;
        residual[a] += flow;
        residual[b] -= flow;
    }
    Ok(residual)
}

/// Residual and Jacobian of the nodal mass balance.
///
/// `state` has one [`GasState`] per node (the number of nodes is
/// `max(nodes)+1`).  The residual is the net mass outflow of every node;
/// the Jacobian is differentiated with respect to the nodal pressures at
/// constant nodal temperatures.  The element mass flows themselves are
/// obtained from the one-dimensional element laws, so the Jacobian is
/// `n_nodes x n_nodes`.
///
/// # Errors
///
/// Empty network, wrong state length, out-of-range node, invalid element
/// data, non-positive gas pressure, or a failed element/Fanno iteration.
pub fn network_residual(
    network: &[NetworkElement],
    state: &[GasState],
    properties: &NetworkProperties,
) -> Result<(Vec<f64>, Vec<f64>), FluidError> {
    let n = node_count(network)?;
    if state.len() != n {
        return Err(FluidError::InvalidState {
            node: 0,
            message: format!("{} states supplied for {n} nodes", state.len()),
        });
    }
    let residual = mass_balance(network, state, properties)?;
    let mut jacobian = vec![0.0; n * n];
    let mut perturbed = state.to_vec();
    for i in 0..n {
        let eps = 1.0e-7 * (1.0 + state[i].pressure.abs());
        perturbed[i].pressure = state[i].pressure + eps;
        let r2 = mass_balance(network, &perturbed, properties)?;
        perturbed[i].pressure = state[i].pressure;
        for row in 0..n {
            jacobian[row * n + i] = (r2[row] - residual[row]) / eps;
        }
    }
    Ok((residual, jacobian))
}

/// Dense Gaussian elimination with partial pivoting.
fn solve_dense(a: &[f64], b: &[f64], n: usize) -> Result<Vec<f64>, FluidError> {
    let mut m = vec![0.0; n * (n + 1)];
    for i in 0..n {
        for j in 0..n {
            m[i * (n + 1) + j] = a[i * n + j];
        }
        m[i * (n + 1) + n] = b[i];
    }
    let scale = a.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return Err(FluidError::SingularSystem);
    }
    for col in 0..n {
        let mut pivot = col;
        let mut best = m[col * (n + 1) + col].abs();
        for row in (col + 1)..n {
            let v = m[row * (n + 1) + col].abs();
            if v > best {
                best = v;
                pivot = row;
            }
        }
        if !best.is_finite() || best <= scale * 1.0e-14 {
            return Err(FluidError::SingularSystem);
        }
        if pivot != col {
            for j in col..=n {
                m.swap(col * (n + 1) + j, pivot * (n + 1) + j);
            }
        }
        let p = m[col * (n + 1) + col];
        for row in (col + 1)..n {
            let factor = m[row * (n + 1) + col] / p;
            if factor != 0.0 {
                for j in col..=n {
                    m[row * (n + 1) + j] -= factor * m[col * (n + 1) + j];
                }
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = m[i * (n + 1) + n];
        for j in (i + 1)..n {
            s -= m[i * (n + 1) + j] * x[j];
        }
        x[i] = s / m[i * (n + 1) + i];
    }
    Ok(x)
}

fn get_or_none<T: Copy>(v: &[Option<T>], i: usize, n: usize) -> Option<T> {
    if v.is_empty() {
        None
    } else {
        debug_assert_eq!(v.len(), n);
        v[i]
    }
}

/// Solve a steady one-dimensional network.
///
/// `state` supplies the initial nodal pressures and temperatures.  Fixed
/// pressures replace the initial values.  At free nodes the continuity
/// equation `net outflow = fixed_mass_flow` is solved; at fixed-pressure
/// nodes the pressure equation replaces continuity and the returned
/// `mass_flow` is the reaction (net outflow).
///
/// Gas elements use [`NetworkKind::GasPipeAdiabatic`] or
/// [`NetworkKind::GasPipeIsothermal`]; all other elements are
/// incompressible Darcy-Weisbach pipes.  The nodal temperature is held
/// constant during the pressure solve, exactly as the thermal and flow
/// equations are split in the network solver of CalculiX.
///
/// # Errors
///
/// Empty network, inconsistent state/option lengths, invalid properties,
/// singular system (e.g. no fixed pressure) or non-convergence.
pub fn solve_network(
    network: &[NetworkElement],
    state: &[GasState],
    options: &NetworkOptions,
) -> Result<Vec<GasState>, FluidError> {
    let n = node_count(network)?;
    if state.len() != n {
        return Err(FluidError::InvalidState {
            node: 0,
            message: format!("{} states supplied for {n} nodes", state.len()),
        });
    }
    for (name, len) in [
        ("fixed_pressure", options.fixed_pressure.len()),
        ("fixed_temperature", options.fixed_temperature.len()),
        ("fixed_mass_flow", options.fixed_mass_flow.len()),
    ] {
        if len != 0 && len != n {
            return Err(FluidError::InvalidState {
                node: 0,
                message: format!("{name} has {len} entries for {n} nodes"),
            });
        }
    }
    if !(options.relaxation > 0.0 && options.relaxation <= 1.0) {
        return Err(FluidError::InvalidProperty {
            what: "network relaxation",
            value: options.relaxation,
        });
    }
    if options.tol <= 0.0 || !options.tol.is_finite() {
        return Err(FluidError::InvalidProperty {
            what: "network tolerance",
            value: options.tol,
        });
    }
    if !options.fixed_pressure.is_empty() && options.fixed_pressure.iter().all(Option::is_none) {
        return Err(FluidError::SingularSystem);
    }

    let mut pressures: Vec<f64> = state.iter().map(|s| s.pressure).collect();
    let mut temperatures: Vec<f64> = state.iter().map(|s| s.temperature).collect();
    let mut fixed_flow = vec![0.0; n];
    for i in 0..n {
        if let Some(p) = get_or_none(&options.fixed_pressure, i, n) {
            if !p.is_finite() {
                return Err(FluidError::InvalidState {
                    node: i,
                    message: format!("fixed pressure is not finite ({p})"),
                });
            }
            pressures[i] = p;
        }
        if let Some(t) = get_or_none(&options.fixed_temperature, i, n) {
            if !t.is_finite() {
                return Err(FluidError::InvalidState {
                    node: i,
                    message: format!("fixed temperature is not finite ({t})"),
                });
            }
            temperatures[i] = t;
        }
        if let Some(f) = get_or_none(&options.fixed_mass_flow, i, n) {
            if !f.is_finite() {
                return Err(FluidError::InvalidState {
                    node: i,
                    message: format!("fixed mass flow is not finite ({f})"),
                });
            }
            fixed_flow[i] = f;
        }
    }

    let mut states: Vec<GasState> = pressures
        .iter()
        .zip(temperatures.iter())
        .map(|(&pressure, &temperature)| GasState {
            pressure,
            temperature,
            mass_flow: 0.0,
        })
        .collect();

    for iteration in 0..=options.max_iter {
        let (mut residual, mut jacobian) = network_residual(network, &states, &options.properties)?;
        for i in 0..n {
            residual[i] -= fixed_flow[i];
            if let Some(p) = get_or_none(&options.fixed_pressure, i, n) {
                residual[i] = states[i].pressure - p;
                for j in 0..n {
                    jacobian[i * n + j] = 0.0;
                }
                jacobian[i * n + i] = 1.0;
            }
        }
        let norm = residual.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
        if norm <= options.tol {
            let outflow = mass_balance(network, &states, &options.properties)?;
            for (i, s) in states.iter_mut().enumerate() {
                s.mass_flow = outflow[i];
            }
            return Ok(states);
        }
        if iteration == options.max_iter {
            return Err(FluidError::NonConvergence {
                iterations: options.max_iter,
                residual: norm,
            });
        }
        let rhs: Vec<f64> = residual.iter().map(|v| -v).collect();
        let delta = solve_dense(&jacobian, &rhs, n)?;
        let mut step = options.relaxation;
        for _ in 0..30 {
            let mut trial = Vec::with_capacity(n);
            let mut ok = true;
            for i in 0..n {
                let p = states[i].pressure + step * delta[i];
                if !p.is_finite() {
                    ok = false;
                    break;
                }
                if network.iter().any(|e| {
                    e.kind != NetworkKind::LiquidPipe && (e.nodes[0] == i || e.nodes[1] == i)
                }) && p <= 0.0
                {
                    ok = false;
                    break;
                }
                trial.push(p);
            }
            if ok {
                for (i, p) in trial.into_iter().enumerate() {
                    states[i].pressure = p;
                }
                break;
            }
            step *= 0.5;
            if step < 1.0e-8 {
                return Err(FluidError::SingularSystem);
            }
        }
    }
    Err(FluidError::NonConvergence {
        iterations: options.max_iter,
        residual: f64::INFINITY,
    })
}
