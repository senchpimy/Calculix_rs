//! Characteristic-based split (CBS) solver for incompressible flow.
//!
//! The scheme follows the incompressible branch of
//! `src/compfluidfem.c` and its element routines:
//!
//! 1. **Momentum (step 1, `src/e_c3d_v1rhs.f`).**  With a lumped mass
//!    matrix `M` (`src/lump.f`) the velocity increment is
//!    `M du* = dt [ -(rho u . grad) u + div(2 mu eps(u)) + rho g ]`
//!    plus the boundary traction `dt integral_dOmega N (t . n) dA` of the
//!    source area integrals (kept on velocity-Dirichlet faces; skipped on
//!    periodic cut planes and free pressure outlets).  The convective term
//!    is weighted with the characteristic (CBS/SUPG) function
//!    `N_a + (dt/2) (u . grad N_a)`, exactly the `shps` of
//!    `src/e_c3d_v1rhs.f`; `Stabilization::None` drops the second term.
//! 2. **Pressure (step 2, `src/e_c3d_plhs.f` / `src/e_c3d_prhs.f`).**
//!    The incremental Poisson equation of equation (97) of
//!    `doc/CalculiX.tex` (with the reference pressure fixed by the
//!    `CfdBc::Pressure` nodes).  Its right-hand side uses the
//!    **unconstrained** momentum predictor `u^n + M^{-1} R` at every node
//!    (`V^n + theta1 Delta V*` in the source) rather than the predictor
//!    after enforcing velocity Dirichlet/MPC values: wall momentum balances
//!    then enter the pressure equation, which is required for the radial
//!    equilibrium pressure of curved/annular domains.  The operator
//!    `(grad q, grad p)` is the PSPG stabilisation of the equal-order
//!    velocity/pressure pair: in a pressure-projection scheme the pressure
//!    equation *is* the PSPG operator, so no additional term is required.
//! 3. **Velocity correction (step 3, `src/e_c3d_v2rhs.f`).**
//!    `u = u* - (dt/rho) grad p`, which makes the discrete weighted
//!    divergence `(grad N_a, u)` vanish for every free pressure dof, i.e. the
//!    scheme conserves mass per step; the velocity Dirichlet values and
//!    linear constraints are then imposed on the corrected field.  On a
//!    pressure-Dirichlet face with free velocity this correction is completed
//!    with the natural outflow condition (zero tangential velocity gradient
//!    from the interior); see [`Solver::step`].
//!
//! The theta-method of the pressure splitting reproduces the
//! `theta1`/`theta2` factors of `src/compfluidfem.c` (`theta = 1` is the
//! value used there for incompressible flow) and keeps the mass-conservation
//! property for any `theta in (0, 1]`.
//!
//! Linear constraints are eliminated with the transformation matrix `T`
//! described in [`crate::constraint`] (the pressure treatment of
//! `src/mafillplhs.f` / `src/mafillprhs.f`; the velocity MPCs of
//! `src/applybounfem.f` are its post-processing equivalent).  The energy
//! equation is documented in [`CfdThermal`].

use std::collections::BTreeMap;
use std::collections::HashMap;
use std::collections::HashSet;

use crate::constraint::{Elimination, RawConstraint};
use crate::element::{self, Elem};
use crate::error::CfdError;
use crate::linalg::{Csr, conjugate_gradient};
use crate::turbulence::TurbulenceField;
use crate::types::{
    CfdBc, CfdBodyForce, CfdConstraint, CfdDof, CfdMesh, CfdOptions, CfdProperties, CfdResult,
    CfdSetup, CfdStressPoint, CfdThermal, CfdTurbulenceModel, Stabilization,
};

/// Relative tolerance of the inner pressure solve.
const PRESSURE_RTOL: f64 = 1e-10;
/// Relative tolerance of the implicit energy solve.
const TEMPERATURE_RTOL: f64 = 1e-10;
/// Dimensionless coefficient of the Brezzi-Pitkaranta pressure-output
/// stabilisation `alpha = coeff / h^2` (see [`Solver::new`]).
const PRESSURE_STABILISATION: f64 = 1.0e3;
/// Relative element-fluctuation level below which a uniform-pressure outlet
/// is treated as a checkerboard-prone, essentially constant pressure field
/// and the in-flow stabilisation is switched on.
const PRESSURE_OSCILLATION_TOL: f64 = 2.0e-2;

/// Validate properties, options and the advanced setup.
fn validate(props: &CfdProperties, opts: &CfdOptions, setup: &CfdSetup) -> Result<(), CfdError> {
    if !props.density.is_finite() || props.density <= 0.0 {
        return Err(CfdError::InvalidProperty {
            what: "density",
            value: props.density,
        });
    }
    if !props.viscosity.is_finite() || props.viscosity <= 0.0 {
        return Err(CfdError::InvalidProperty {
            what: "viscosity",
            value: props.viscosity,
        });
    }
    if !opts.dt.is_finite() || opts.dt < 0.0 {
        return Err(CfdError::InvalidOption {
            what: "dt",
            value: opts.dt,
        });
    }
    if !opts.theta.is_finite() || opts.theta <= 0.0 || opts.theta > 1.0 {
        return Err(CfdError::InvalidOption {
            what: "theta",
            value: opts.theta,
        });
    }
    if !opts.tol.is_finite() || opts.tol <= 0.0 {
        return Err(CfdError::InvalidOption {
            what: "tol",
            value: opts.tol,
        });
    }
    if opts.steady {
        if opts.max_iter == 0 {
            return Err(CfdError::InvalidOption {
                what: "max_iter",
                value: 0.0,
            });
        }
    } else {
        if opts.dt <= 0.0 {
            return Err(CfdError::InvalidOption {
                what: "dt (transient)",
                value: opts.dt,
            });
        }
        if opts.steps == 0 {
            return Err(CfdError::InvalidOption {
                what: "steps",
                value: 0.0,
            });
        }
    }
    match opts.stabilization {
        Stabilization::None => {}
        Stabilization::SupgPspg { tau_scale } => {
            if !tau_scale.is_finite() || tau_scale <= 0.0 {
                return Err(CfdError::InvalidOption {
                    what: "tau_scale",
                    value: tau_scale,
                });
            }
        }
    }
    if setup.turbulence != CfdTurbulenceModel::None
        && let Some(input) = setup.turbulence_input
    {
        for (what, value) in [
            ("turbulence freestream velocity", input.freestream_velocity),
            ("turbulence reference length", input.reference_length),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(CfdError::InvalidProperty { what, value });
            }
        }
    }
    if let Some(thermal) = setup.thermal {
        for (what, value) in [
            ("conductivity", thermal.conductivity),
            ("specific_heat", thermal.specific_heat),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(CfdError::InvalidThermalProperty { what, value });
            }
        }
        if !thermal.reference_temperature.is_finite() {
            return Err(CfdError::InvalidThermalProperty {
                what: "reference_temperature",
                value: thermal.reference_temperature,
            });
        }
    }
    for constraint in setup.constraints {
        if !constraint.offset.is_finite() {
            return Err(CfdError::InvalidOption {
                what: "constraint offset",
                value: constraint.offset,
            });
        }
    }
    Ok(())
}

/// A single local-frame velocity component condition
/// `row . u_global = value` at one node.
struct LocalVelocitySpec {
    node: usize,
    row: [f64; 3],
    value: f64,
}

/// Prescribed velocity components, pressures and temperatures.
struct BoundaryData {
    velocity: Vec<[Option<f64>; 3]>,
    local_velocity: Vec<LocalVelocitySpec>,
    pressure: Vec<Option<f64>>,
    temperature: Vec<Option<f64>>,
    films: Vec<(Vec<usize>, f64, f64)>,
    heat_fluxes: Vec<(Vec<usize>, f64)>,
}

/// Collect and validate the boundary conditions.
fn boundary_data(
    nnode: usize,
    is_2d: bool,
    bcs: &[CfdBc],
    coords: &[[f64; 3]],
) -> Result<BoundaryData, CfdError> {
    let mut velocity = vec![[None; 3]; nnode];
    let mut local_velocity = Vec::new();
    let mut pressure = vec![None; nnode];
    let mut temperature = vec![None; nnode];
    let mut films = Vec::new();
    let mut heat_fluxes = Vec::new();
    let check_nodes = |nodes: &[usize]| -> Result<(), CfdError> {
        for &node in nodes {
            if node >= nnode {
                return Err(CfdError::BoundaryNodeOutOfRange { node, nodes: nnode });
            }
        }
        Ok(())
    };
    for bc in bcs {
        match bc {
            CfdBc::Velocity { nodes, value } => {
                if is_2d && value[2] != 0.0 {
                    let node = nodes.first().copied().unwrap_or(0);
                    return Err(CfdError::OutOfPlaneVelocity { node });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    for (c, &v) in value.iter().enumerate() {
                        set_velocity(&mut velocity, node, c, v)?;
                    }
                }
            }
            CfdBc::VelocityComponent {
                nodes,
                component,
                value,
            } => {
                if *component > 2 {
                    return Err(CfdError::InvalidOption {
                        what: "velocity component",
                        value: *component as f64,
                    });
                }
                if is_2d && *component == 2 && *value != 0.0 {
                    let node = nodes.first().copied().unwrap_or(0);
                    return Err(CfdError::OutOfPlaneVelocity { node });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    set_velocity(&mut velocity, node, *component, *value)?;
                }
            }
            CfdBc::LocalVelocity {
                nodes,
                frame,
                value,
            } => {
                if !value.iter().all(|v| v.is_finite()) {
                    return Err(CfdError::InvalidOption {
                        what: "local velocity boundary value",
                        value: value[0],
                    });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    let global = frame.to_global(coords[node], *value)?;
                    if is_2d && global[2] != 0.0 {
                        return Err(CfdError::OutOfPlaneVelocity { node });
                    }
                    for (c, &v) in global.iter().enumerate() {
                        set_velocity(&mut velocity, node, c, v)?;
                    }
                }
            }
            CfdBc::LocalVelocityComponent {
                nodes,
                frame,
                component,
                value,
            } => {
                if *component > 2 {
                    return Err(CfdError::InvalidOption {
                        what: "velocity component",
                        value: *component as f64,
                    });
                }
                if !value.is_finite() {
                    return Err(CfdError::InvalidOption {
                        what: "local velocity component value",
                        value: *value,
                    });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    let axes = frame.axes_at(coords[node])?;
                    local_velocity.push(LocalVelocitySpec {
                        node,
                        row: axes[*component],
                        value: *value,
                    });
                }
            }
            CfdBc::Wall { nodes } => {
                check_nodes(nodes)?;
                for &node in nodes {
                    for c in 0..3 {
                        set_velocity(&mut velocity, node, c, 0.0)?;
                    }
                }
            }
            CfdBc::Pressure { nodes, value } => {
                if !value.is_finite() {
                    return Err(CfdError::InvalidOption {
                        what: "pressure boundary value",
                        value: *value,
                    });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    match pressure[node] {
                        Some(old) if old != *value => {
                            return Err(CfdError::ConflictingPressure {
                                node,
                                first: old,
                                second: *value,
                            });
                        }
                        _ => pressure[node] = Some(*value),
                    }
                }
            }
            CfdBc::Temperature { nodes, value } => {
                if !value.is_finite() {
                    return Err(CfdError::InvalidOption {
                        what: "temperature boundary value",
                        value: *value,
                    });
                }
                check_nodes(nodes)?;
                for &node in nodes {
                    match temperature[node] {
                        Some(old) if old != *value => {
                            return Err(CfdError::ConflictingBoundary {
                                node,
                                component: 10,
                                first: old,
                                second: *value,
                            });
                        }
                        _ => temperature[node] = Some(*value),
                    }
                }
            }
            CfdBc::HeatFlux { nodes, value } => {
                if !value.is_finite() {
                    return Err(CfdError::InvalidOption {
                        what: "heat flux",
                        value: *value,
                    });
                }
                check_nodes(nodes)?;
                heat_fluxes.push((nodes.clone(), *value));
            }
            CfdBc::Film {
                nodes,
                coefficient,
                sink_temperature,
            } => {
                if !coefficient.is_finite() || *coefficient < 0.0 {
                    return Err(CfdError::InvalidOption {
                        what: "film coefficient",
                        value: *coefficient,
                    });
                }
                if !sink_temperature.is_finite() {
                    return Err(CfdError::InvalidOption {
                        what: "film sink temperature",
                        value: *sink_temperature,
                    });
                }
                check_nodes(nodes)?;
                films.push((nodes.clone(), *coefficient, *sink_temperature));
            }
        }
    }
    Ok(BoundaryData {
        velocity,
        local_velocity,
        pressure,
        temperature,
        films,
        heat_fluxes,
    })
}

fn set_velocity(
    velocity: &mut [[Option<f64>; 3]],
    node: usize,
    component: usize,
    value: f64,
) -> Result<(), CfdError> {
    match velocity[node][component] {
        Some(old) if old != value => Err(CfdError::ConflictingBoundary {
            node,
            component,
            first: old,
            second: value,
        }),
        _ => {
            velocity[node][component] = Some(value);
            Ok(())
        }
    }
}

/// Constraints split by field.
struct SplitConstraints {
    velocity: Vec<RawConstraint>,
    pressure: Vec<RawConstraint>,
    temperature: Vec<RawConstraint>,
    turbulent_kinetic_energy: Vec<RawConstraint>,
    specific_dissipation: Vec<RawConstraint>,
}

/// Translate the public constraints into flattened dof constraints.
fn translate_constraints(
    nnode: usize,
    constraints: &[CfdConstraint],
    thermal: bool,
) -> Result<SplitConstraints, CfdError> {
    let mut velocity = Vec::new();
    let mut pressure = Vec::new();
    let mut temperature = Vec::new();
    let mut turbulent_kinetic_energy = Vec::new();
    let mut specific_dissipation = Vec::new();
    for c in constraints {
        let (kind, dep, target, convert) = match c.dependent {
            CfdDof::Velocity { node, component } => {
                if node >= nnode || component > 2 {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind: "velocity",
                        dof: node * 3 + component,
                        dofs: nnode * 3,
                    });
                }
                ("velocity", node * 3 + component, &mut velocity, 0_u8)
            }
            CfdDof::Pressure { node } => {
                if node >= nnode {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind: "pressure",
                        dof: node,
                        dofs: nnode,
                    });
                }
                ("pressure", node, &mut pressure, 1_u8)
            }
            CfdDof::Temperature { node } => {
                if node >= nnode {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind: "temperature",
                        dof: node,
                        dofs: nnode,
                    });
                }
                ("temperature", node, &mut temperature, 2_u8)
            }
            CfdDof::TurbulentKineticEnergy { node } => {
                if node >= nnode {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind: "turbulent kinetic energy",
                        dof: node,
                        dofs: nnode,
                    });
                }
                (
                    "turbulent kinetic energy",
                    node,
                    &mut turbulent_kinetic_energy,
                    3_u8,
                )
            }
            CfdDof::SpecificDissipation { node } => {
                if node >= nnode {
                    return Err(CfdError::ConstraintDofOutOfRange {
                        kind: "specific dissipation",
                        dof: node,
                        dofs: nnode,
                    });
                }
                (
                    "specific dissipation",
                    node,
                    &mut specific_dissipation,
                    4_u8,
                )
            }
        };
        let mut masters = Vec::with_capacity(c.masters.len());
        for &(master, coefficient) in &c.masters {
            let converted = match (convert, master) {
                (0, CfdDof::Velocity { node, component }) => {
                    if node >= nnode || component > 2 {
                        return Err(CfdError::ConstraintDofOutOfRange {
                            kind: "velocity",
                            dof: node * 3 + component,
                            dofs: nnode * 3,
                        });
                    }
                    node * 3 + component
                }
                (1, CfdDof::Pressure { node }) => {
                    if node >= nnode {
                        return Err(CfdError::ConstraintDofOutOfRange {
                            kind: "pressure",
                            dof: node,
                            dofs: nnode,
                        });
                    }
                    node
                }
                (2, CfdDof::Temperature { node }) => {
                    if node >= nnode {
                        return Err(CfdError::ConstraintDofOutOfRange {
                            kind: "temperature",
                            dof: node,
                            dofs: nnode,
                        });
                    }
                    node
                }
                (3, CfdDof::TurbulentKineticEnergy { node }) => {
                    if node >= nnode {
                        return Err(CfdError::ConstraintDofOutOfRange {
                            kind: "turbulent kinetic energy",
                            dof: node,
                            dofs: nnode,
                        });
                    }
                    node
                }
                (4, CfdDof::SpecificDissipation { node }) => {
                    if node >= nnode {
                        return Err(CfdError::ConstraintDofOutOfRange {
                            kind: "specific dissipation",
                            dof: node,
                            dofs: nnode,
                        });
                    }
                    node
                }
                _ => return Err(CfdError::MixedConstraintField { kind }),
            };
            masters.push((converted, coefficient));
        }
        if convert == 2 && !thermal {
            // Without thermal data the temperature is only a prescribed
            // field; periodic temperature constraints are irrelevant.
            continue;
        }
        target.push(RawConstraint::new(dep, masters, c.offset));
    }
    Ok(SplitConstraints {
        velocity,
        pressure,
        temperature,
        turbulent_kinetic_energy,
        specific_dissipation,
    })
}

/// Convert local-frame velocity-component conditions into global Dirichlet
/// values (when the conditions at a node determine all remaining global
/// components) or linear constraints `raw_constraint` on the global velocity
/// dofs.  Each node is reduced independently with Gauss-Jordan elimination so
/// rotated conditions never form a constraint cycle.
fn resolve_local_velocity(
    specs: &[LocalVelocitySpec],
    ufixed: &mut [Option<f64>],
) -> Result<Vec<RawConstraint>, CfdError> {
    if specs.is_empty() {
        return Ok(Vec::new());
    }
    let mut by_node: BTreeMap<usize, Vec<([f64; 3], f64)>> = BTreeMap::new();
    for spec in specs {
        by_node
            .entry(spec.node)
            .or_default()
            .push((spec.row, spec.value));
    }
    let mut out = Vec::new();
    const EPS: f64 = 1e-12;
    for (node, rows) in by_node {
        let mut unknown = Vec::with_capacity(3);
        for c in 0..3 {
            if ufixed[node * 3 + c].is_none() {
                unknown.push(c);
            }
        }
        let nu = unknown.len();
        let mut matrix: Vec<Vec<f64>> = rows
            .iter()
            .map(|&(row, value)| {
                let mut line = Vec::with_capacity(nu + 1);
                let mut rhs = value;
                for c in 0..3 {
                    if let Some(fixed) = ufixed[node * 3 + c] {
                        rhs -= row[c] * fixed;
                    }
                }
                for &c in &unknown {
                    line.push(row[c]);
                }
                line.push(rhs);
                line
            })
            .collect();
        let m = matrix.len();
        let mut pivots: Vec<(usize, usize)> = Vec::new();
        let mut pivot_row = 0usize;
        for col in 0..nu {
            if pivot_row >= m {
                break;
            }
            let mut best_row = pivot_row;
            let mut best = 0.0_f64;
            for (r, line) in matrix.iter().enumerate().skip(pivot_row) {
                let v = line[col].abs();
                if v > best {
                    best = v;
                    best_row = r;
                }
            }
            if best <= EPS {
                continue;
            }
            matrix.swap(pivot_row, best_row);
            let d = matrix[pivot_row][col];
            for v in &mut matrix[pivot_row] {
                *v /= d;
            }
            for r in 0..m {
                if r == pivot_row {
                    continue;
                }
                let factor = matrix[r][col];
                if factor.abs() <= 1e-300 {
                    continue;
                }
                for j in 0..=nu {
                    matrix[r][j] -= factor * matrix[pivot_row][j];
                }
            }
            pivots.push((pivot_row, col));
            pivot_row += 1;
        }
        // A zero row with a non-zero right-hand side is inconsistent.
        let value_scale = rows.iter().map(|&(_, v)| v.abs()).fold(1.0_f64, f64::max);
        for line in matrix.iter().take(m).skip(pivots.len()) {
            let zero = line.iter().take(nu).all(|v| v.abs() <= EPS);
            if zero && line[nu].abs() > 1e-9 * value_scale {
                return Err(CfdError::ConflictingLocalConstraint { node });
            }
        }
        if pivots.len() == nu {
            let mut solution = vec![0.0_f64; nu];
            for &(r, col) in &pivots {
                solution[col] = matrix[r][nu];
            }
            for (j, &c) in unknown.iter().enumerate() {
                ufixed[node * 3 + c] = Some(solution[j]);
            }
        } else {
            let pivot_cols: Vec<usize> = pivots.iter().map(|&(_, c)| c).collect();
            for &(r, col) in &pivots {
                let masters: Vec<(usize, f64)> = (0..nu)
                    .filter(|j| !pivot_cols.contains(j) && matrix[r][*j].abs() > 1e-14)
                    .map(|j| (node * 3 + unknown[j], -matrix[r][j]))
                    .collect();
                out.push(RawConstraint::new(
                    node * 3 + unknown[col],
                    masters,
                    matrix[r][nu],
                ));
            }
        }
    }
    Ok(out)
}

/// A face whose nodes are all velocity-Dirichlet but with different values.
fn mixed_velocity_faces(faces: &[BoundaryFace], bounds: &BoundaryData) -> Vec<bool> {
    faces
        .iter()
        .map(|face| {
            // Only 2D edges can have one node on a moving lid and one on a
            // no-slip wall.  In 3D the lid and the walls are separate faces;
            // a quad with a varying prescribed profile (an inlet) is a valid
            // Dirichlet face.
            if face.nodes.len() > 2 {
                return false;
            }
            let values: Vec<Option<[f64; 3]>> = face
                .nodes
                .iter()
                .map(|&node| {
                    let v = bounds.velocity[node];
                    v.iter()
                        .all(Option::is_some)
                        .then(|| [v[0].unwrap(), v[1].unwrap(), v[2].unwrap()])
                })
                .collect();
            if values.iter().any(Option::is_none) {
                return false;
            }
            let first = values[0].unwrap();
            values.iter().any(|v| v.unwrap() != first)
        })
        .collect()
}

/// A boundary face of the mesh (node list, area, thickness factor).
#[derive(Debug, Clone)]
struct BoundaryFace {
    nodes: Vec<usize>,
    area: f64,
    element: usize,
    local_face: usize,
}

/// Consistent `integral(N_a u . n)` on a boundary face for an arbitrary
/// nodal velocity field.
fn face_flux(
    coords: &[[f64; 3]],
    face: &BoundaryFace,
    element_nodes: &[usize],
    velocity: &[[f64; 3]],
) -> Option<Vec<f64>> {
    let n = face.nodes.len();
    if n < 3 {
        return None;
    }
    let p: Vec<[f64; 3]> = face.nodes.iter().map(|&node| coords[node]).collect();
    let u: Vec<[f64; 3]> = face.nodes.iter().map(|&node| velocity[node]).collect();
    let outward = outward_normal(coords, &face.nodes, element_nodes)?;
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mut out = vec![0.0; n];
    if n == 3 {
        let points = [
            (1.0 / 6.0, 1.0 / 6.0),
            (2.0 / 3.0, 1.0 / 6.0),
            (1.0 / 6.0, 2.0 / 3.0),
        ];
        for (xi, eta) in points {
            let shape = [1.0 - xi - eta, xi, eta];
            let t1 = sub(p[1], p[0]);
            let t2 = sub(p[2], p[0]);
            let mut area_normal = cross(t1, t2);
            if dot(area_normal, outward) < 0.0 {
                area_normal = [-area_normal[0], -area_normal[1], -area_normal[2]];
            }
            let un = (0..3)
                .map(|c| shape.iter().zip(&u).map(|(s, u)| s * u[c]).sum::<f64>() * area_normal[c])
                .sum::<f64>();
            for a in 0..3 {
                out[a] += shape[a] * un * (1.0 / 6.0);
            }
        }
        return Some(out);
    }
    if n == 4 {
        let g = 1.0 / 3.0_f64.sqrt();
        let points = [(-g, -g), (g, -g), (g, g), (-g, g)];
        for (xi, eta) in points {
            let shape = [
                0.25 * (1.0 - xi) * (1.0 - eta),
                0.25 * (1.0 + xi) * (1.0 - eta),
                0.25 * (1.0 + xi) * (1.0 + eta),
                0.25 * (1.0 - xi) * (1.0 + eta),
            ];
            let mut dxi = [0.0; 3];
            let mut deta = [0.0; 3];
            for c in 0..3 {
                dxi[c] =
                    0.25 * ((p[1][c] - p[0][c]) * (1.0 - eta) + (p[2][c] - p[3][c]) * (1.0 + eta));
                deta[c] =
                    0.25 * ((p[3][c] - p[0][c]) * (1.0 - xi) + (p[2][c] - p[1][c]) * (1.0 + xi));
            }
            let mut area_normal = cross(dxi, deta);
            if dot(area_normal, outward) < 0.0 {
                area_normal = [-area_normal[0], -area_normal[1], -area_normal[2]];
            }
            let un = (0..3)
                .map(|c| shape.iter().zip(&u).map(|(s, u)| s * u[c]).sum::<f64>() * area_normal[c])
                .sum::<f64>();
            for a in 0..4 {
                out[a] += shape[a] * un;
            }
        }
        return Some(out);
    }
    None
}

/// Unit outward normal of a boundary face, based on its node coordinates and
/// the centroid of the owning element.
fn outward_normal(
    coords: &[[f64; 3]],
    face: &[usize],
    element_nodes: &[usize],
) -> Option<[f64; 3]> {
    let pts: Vec<[f64; 3]> = face.iter().map(|&n| coords[n]).collect();
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let norm = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let mut normal = match pts.len() {
        2 => {
            let d = sub(pts[1], pts[0]);
            [d[1], -d[0], 0.0]
        }
        3 => cross(sub(pts[1], pts[0]), sub(pts[2], pts[0])),
        _ => cross(sub(pts[2], pts[0]), sub(pts[3], pts[1])),
    };
    let len = norm(normal);
    if len <= 0.0 {
        return None;
    }
    for value in &mut normal {
        *value /= len;
    }
    let face_center = pts.iter().fold([0.0; 3], |mut acc, p| {
        for i in 0..3 {
            acc[i] += p[i] / pts.len() as f64;
        }
        acc
    });
    let elem_center = element_nodes.iter().fold([0.0; 3], |mut acc, &n| {
        for i in 0..3 {
            acc[i] += coords[n][i] / element_nodes.len() as f64;
        }
        acc
    });
    if sub(face_center, elem_center)
        .iter()
        .zip(normal)
        .map(|(a, b)| a * b)
        .sum::<f64>()
        < 0.0
    {
        for value in &mut normal {
            *value = -*value;
        }
    }
    Some(normal)
}

/// Find the faces that occur in exactly one element, i.e. the exterior
/// boundary of the mesh.
fn boundary_faces(elems: &[Elem]) -> Vec<BoundaryFace> {
    let mut counts: HashMap<Vec<usize>, usize> = HashMap::new();
    for e in elems {
        for face in &e.face_global {
            let mut key = face.clone();
            key.sort_unstable();
            *counts.entry(key).or_insert(0) += 1;
        }
    }
    let mut out = Vec::new();
    for (ei, e) in elems.iter().enumerate() {
        for (face_index, (face, &area)) in e.face_global.iter().zip(&e.face_areas).enumerate() {
            let mut key = face.clone();
            key.sort_unstable();
            if counts.get(&key) == Some(&1) {
                out.push(BoundaryFace {
                    nodes: face.clone(),
                    area: area * e.thickness,
                    element: ei,
                    local_face: face_index,
                });
            }
        }
    }
    out
}

/// Film and heat-flux contributions on the mesh boundary.
struct ThermalBcs {
    /// Diagonal film contribution `h * integral(N_a)`.
    film_stiffness: Vec<f64>,
    /// `h * T_sink * integral(N_a)`.
    film_rhs: Vec<f64>,
    /// Heat flux into the fluid.
    heat_rhs: Vec<f64>,
}

fn thermal_bcs(
    elems: &[Elem],
    nnode: usize,
    bounds: &BoundaryData,
) -> Result<ThermalBcs, CfdError> {
    let faces = boundary_faces(elems);
    let mut film_stiffness = vec![0.0; nnode];
    let mut film_rhs = vec![0.0; nnode];
    let mut heat_rhs = vec![0.0; nnode];
    for (nodes, coefficient, sink) in &bounds.films {
        let set: HashSet<usize> = nodes.iter().copied().collect();
        let mut matched = false;
        for face in &faces {
            if !face.nodes.iter().all(|n| set.contains(n)) {
                continue;
            }
            matched = true;
            let share = face.area / face.nodes.len() as f64;
            for &node in &face.nodes {
                film_stiffness[node] += coefficient * share;
                film_rhs[node] += coefficient * sink * share;
            }
        }
        if !matched {
            return Err(CfdError::BoundaryFaceNotFound {
                what: "film",
                nodes: nodes.len(),
            });
        }
    }
    for (nodes, value) in &bounds.heat_fluxes {
        let set: HashSet<usize> = nodes.iter().copied().collect();
        let mut matched = false;
        for face in &faces {
            if !face.nodes.iter().all(|n| set.contains(n)) {
                continue;
            }
            matched = true;
            let share = face.area / face.nodes.len() as f64;
            for &node in &face.nodes {
                heat_rhs[node] += value * share;
            }
        }
        if !matched {
            return Err(CfdError::BoundaryFaceNotFound {
                what: "heat flux",
                nodes: nodes.len(),
            });
        }
    }
    Ok(ThermalBcs {
        film_stiffness,
        film_rhs,
        heat_rhs,
    })
}

/// Validated body force with a normalized rotation axis and `omega`.
#[derive(Debug, Clone, Copy, Default)]
struct ResolvedBodyForce {
    acceleration: [f64; 3],
    axis_point: [f64; 3],
    axis: [f64; 3],
    omega_squared: f64,
    omega: f64,
}

impl ResolvedBodyForce {
    fn resolve(force: &CfdBodyForce) -> Result<Self, CfdError> {
        for &value in &force.acceleration {
            if !value.is_finite() {
                return Err(CfdError::InvalidProperty {
                    what: "body force acceleration",
                    value,
                });
            }
        }
        if !force.omega_squared.is_finite() || force.omega_squared < 0.0 {
            return Err(CfdError::InvalidProperty {
                what: "body force omega_squared",
                value: force.omega_squared,
            });
        }
        if force.omega_squared == 0.0 {
            return Ok(Self {
                acceleration: force.acceleration,
                ..Self::default()
            });
        }
        for &value in force.axis_point.iter().chain(force.axis_direction.iter()) {
            if !value.is_finite() {
                return Err(CfdError::InvalidProperty {
                    what: "body force rotation",
                    value,
                });
            }
        }
        let norm = (force.axis_direction[0].powi(2)
            + force.axis_direction[1].powi(2)
            + force.axis_direction[2].powi(2))
        .sqrt();
        if norm <= 1e-30 {
            return Err(CfdError::InvalidProperty {
                what: "body force rotation axis norm",
                value: norm,
            });
        }
        Ok(Self {
            acceleration: force.acceleration,
            axis_point: force.axis_point,
            axis: [
                force.axis_direction[0] / norm,
                force.axis_direction[1] / norm,
                force.axis_direction[2] / norm,
            ],
            omega_squared: force.omega_squared,
            omega: force.omega_squared.sqrt(),
        })
    }

    /// Force density `bf` of `src/e_c3d_v1rhs.f` at a point and velocity.
    fn density(&self, rho: f64, point: [f64; 3], velocity: [f64; 3]) -> [f64; 3] {
        let mut bf = [
            rho * self.acceleration[0],
            rho * self.acceleration[1],
            rho * self.acceleration[2],
        ];
        if self.omega_squared > 0.0 {
            let q = [
                point[0] - self.axis_point[0],
                point[1] - self.axis_point[1],
                point[2] - self.axis_point[2],
            ];
            let axial = q[0] * self.axis[0] + q[1] * self.axis[1] + q[2] * self.axis[2];
            let radial = [
                q[0] - axial * self.axis[0],
                q[1] - axial * self.axis[1],
                q[2] - axial * self.axis[2],
            ];
            let centrifugal = self.omega_squared * rho;
            let coriolis = 2.0 * self.omega * rho;
            let cross = [
                velocity[1] * self.axis[2] - velocity[2] * self.axis[1],
                velocity[2] * self.axis[0] - velocity[0] * self.axis[2],
                velocity[0] * self.axis[1] - velocity[1] * self.axis[0],
            ];
            for i in 0..3 {
                bf[i] += centrifugal * radial[i] + coriolis * cross[i];
            }
        }
        bf
    }
}

/// The assembled solver state.
struct Solver {
    props: CfdProperties,
    opts: CfdOptions,
    thermal: Option<CfdThermal>,
    elems: Vec<Elem>,
    is_2d: bool,
    nnode: usize,
    /// `rho * integral(N_a)`, the lumped mass of every node.
    lump: Vec<f64>,
    /// Full pressure Laplacian.
    pmat: Csr,
    /// Pressure Laplacian reduced by the constraints (and Dirichlet data).
    pred: Csr,
    /// Pressure elimination (free list, Dirichlet values).
    p_elim: Elimination,
    /// Whether the problem has a uniform-pressure exterior outlet face; only
    /// such a configuration is eligible for the in-flow pressure
    /// stabilisation of [`Solver::try_enable_inflow_stabilisation`].
    uniform_pressure_face: bool,
    /// Homogeneous pressure elimination: solves for the pressure increment
    /// `dp`, which is zero on every pressure-Dirichlet node
    /// (`src/applybounp.f` sets `v(node,4) = p_bc - vold(4,node)`).
    p_inc_elim: Elimination,
    /// Velocity elimination.
    u_elim: Elimination,
    /// Temperature elimination (present when thermal data are supplied).
    t_elim: Option<Elimination>,
    /// Temperature lumped mass `rho cp integral(N_a)`.
    t_mass: Vec<f64>,
    /// Nodal coordinates (needed by the `Y+`/`U+` output).
    coords: Vec<[f64; 3]>,
    /// Turbulence model state (`None` for a laminar run).
    turb: Option<TurbulenceField>,
    /// Validated volumetric body force.
    body_force: ResolvedBodyForce,
    /// Film stiffness and right-hand side.
    film_stiffness: Vec<f64>,
    film_rhs: Vec<f64>,
    /// Heat flux right-hand side.
    heat_rhs: Vec<f64>,
    /// Exterior boundary faces (for the pressure boundary flux).
    bfaces: Vec<BoundaryFace>,
    /// Faces carrying the viscous traction area term: physical walls and
    /// other velocity-Dirichlet faces.  Periodic cut faces and free
    /// pressure outlets are excluded (their velocity is not effectively
    /// fixed by a Dirichlet condition).
    traction_faces: Vec<bool>,
    /// Nodes with a pressure Dirichlet value.
    pressure_nodes: Vec<bool>,
    /// Unique node neighbours (element connectivity).
    neighbours: Vec<Vec<usize>>,
    /// Faces whose velocity-Dirichlet values disagree (a moving lid meets a
    /// no-slip wall); their normal flux is ambiguous and is skipped, as in
    /// `src/applybounfem.f`.
    mixed_faces: Vec<bool>,
    /// Current and previous velocity.
    u: Vec<[f64; 3]>,
    uold: Vec<[f64; 3]>,
    /// Current and previous pressure.
    p: Vec<f64>,
    pold: Vec<f64>,
    /// Current and previous temperature.
    t: Vec<f64>,
    told: Vec<f64>,
    /// Relative change of the velocity and pressure after every pseudo-time
    /// step of a steady run.
    history: Vec<[f64; 2]>,
}

impl Solver {
    fn new(
        mesh: &CfdMesh,
        props: CfdProperties,
        bcs: &[CfdBc],
        opts: CfdOptions,
        setup: &CfdSetup,
        body_force: CfdBodyForce,
    ) -> Result<Self, CfdError> {
        validate(&props, &opts, setup)?;
        let body_force = ResolvedBodyForce::resolve(&body_force)?;
        let elems = element::build_all(mesh)?;
        let is_2d = elems[0].family.is_2d();
        if elems.iter().any(|e| e.family.is_2d() != is_2d) {
            return Err(CfdError::MixedDimension);
        }
        let nnode = mesh.coords.len();
        let mut lump = vec![0.0; nnode];
        for e in &elems {
            for gp in &e.gauss {
                for (a, &node) in e.nodes.iter().enumerate() {
                    lump[node] += gp.w * gp.n[a];
                }
            }
        }
        for (node, m) in lump.iter_mut().enumerate() {
            if !m.is_finite() || *m <= 0.0 {
                return Err(CfdError::UnusedNode { node });
            }
            *m *= props.density;
        }
        let bounds = boundary_data(nnode, is_2d, bcs, &mesh.coords)?;
        if setup.thermal.is_none() && !bounds.films.is_empty() {
            return Err(CfdError::ThermalDataMissing { what: "film" });
        }
        if setup.thermal.is_none() && !bounds.heat_fluxes.is_empty() {
            return Err(CfdError::ThermalDataMissing { what: "heat flux" });
        }
        let split = translate_constraints(nnode, setup.constraints, setup.thermal.is_some())?;
        let mut vconstraints = split.velocity;
        let pconstraints = split.pressure;
        let tconstraints = split.temperature;
        let kconstraints = split.turbulent_kinetic_energy;
        let wconstraints = split.specific_dissipation;

        // Velocity: Dirichlet components and linear constraints.
        let mut ufixed = vec![None; nnode * 3];
        for node in 0..nnode {
            for c in 0..3 {
                if let Some(v) = bounds.velocity[node][c] {
                    ufixed[node * 3 + c] = Some(v);
                }
            }
        }
        if is_2d {
            for node in 0..nnode {
                ufixed[node * 3 + 2] = Some(0.0);
            }
        }
        let local_constraints = resolve_local_velocity(&bounds.local_velocity, &mut ufixed)?;
        vconstraints.extend(local_constraints);
        let u_elim = Elimination::new(nnode * 3, &vconstraints, ufixed.clone(), "velocity")?;

        // Exterior faces are used by the pressure boundary flux
        // `integral(N u.n)` of the corrected fractional step.
        let bfaces = boundary_faces(&elems);
        let mixed_faces = mixed_velocity_faces(&bfaces, &bounds);
        let pressure_nodes: Vec<bool> = bounds.pressure.iter().map(Option::is_some).collect();
        let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); nnode];
        for e in &elems {
            for &a in &e.nodes {
                for &b in &e.nodes {
                    if a != b && !neighbours[a].contains(&b) {
                        neighbours[a].push(b);
                    }
                }
            }
        }
        // Pressure: Dirichlet reference and linear constraints.
        let uniform_pressure = {
            let mut values = bounds.pressure.iter().flatten();
            match values.next() {
                Some(&first) => values.all(|&v| v == first),
                None => false,
            }
        };
        let uniform_pressure_face = uniform_pressure
            && bfaces.iter().any(|face| {
                face.nodes
                    .iter()
                    .all(|&node| bounds.pressure[node].is_some())
            });
        let pmat = build_pressure_matrix(&elems, nnode);
        if bounds.pressure.iter().all(Option::is_none) {
            return Err(CfdError::MissingPressureReference);
        }
        let p_elim = Elimination::new(nnode, &pconstraints, bounds.pressure.clone(), "pressure")?;
        let p_inc_values: Vec<Option<f64>> = bounds
            .pressure
            .iter()
            .map(|value| value.map(|_| 0.0))
            .collect();
        let p_inc_elim = Elimination::new(nnode, &pconstraints, p_inc_values, "pressure")?;
        let (pred, pfixed_rhs) = p_elim.reduce_matrix(&pmat);

        let prescribed = if uniform_pressure {
            bounds.pressure.iter().flatten().copied().next()
        } else {
            None
        };

        // Thermal boundary data.
        let thermal_bcs = thermal_bcs(&elems, nnode, &bounds)?;
        let t_mass = if setup.thermal.is_some() {
            let cp = setup.thermal.map_or(1.0, |t| t.specific_heat);
            lump.iter().map(|m| cp * m).collect()
        } else {
            vec![0.0; nnode]
        };
        let t_elim = if setup.thermal.is_some() {
            if bounds.temperature.iter().all(Option::is_none) && bounds.films.is_empty() {
                return Err(CfdError::MissingTemperatureReference);
            }
            Some(Elimination::new(
                nnode,
                &tconstraints,
                bounds.temperature.clone(),
                "temperature",
            )?)
        } else {
            None
        };
        let reference = setup.thermal.map_or(0.0, |t| t.reference_temperature);
        let mut t = vec![reference; nnode];
        for (node, value) in bounds.temperature.iter().enumerate() {
            if let Some(value) = value {
                t[node] = *value;
            }
        }

        let mut u = vec![[0.0; 3]; nnode];
        {
            let mut flat = vec![0.0; nnode * 3];
            u_elim.project(&mut flat);
            for node in 0..nnode {
                for c in 0..3 {
                    u[node][c] = flat[node * 3 + c];
                }
            }
        }

        let mut p = vec![0.0; nnode];
        match prescribed {
            // A uniform pressure boundary is a reference level: start from
            // that constant field, as `*INITIAL CONDITIONS,TYPE=PRESSURE`
            // does in the Couette decks.
            Some(value) => {
                p.fill(value);
                p_elim.project(&mut p);
            }
            // Non-uniform pressure boundary (pressure-driven channel):
            // harmonic extension of the Dirichlet data, i.e. the solution of
            // the pressure Laplacian with a zero right-hand side.
            None => {
                p_elim.project(&mut p);
                let mut x: Vec<f64> = p_elim.free().iter().map(|&g| p[g]).collect();
                if !x.is_empty() {
                    let b = pfixed_rhs.clone();
                    let max_iter = (2 * x.len() + 100).max(200);
                    conjugate_gradient(&pred, &b, &mut x, PRESSURE_RTOL, max_iter)
                        .map_err(|residual| CfdError::SingularPressureSystem { residual })?;
                }
                p = p_elim.expand(&x);
            }
        }

        let traction_faces: Vec<bool> = bfaces
            .iter()
            .map(|face| {
                face.nodes.iter().all(|&node| {
                    (0..3).all(|component| u_elim.is_effectively_fixed(node * 3 + component))
                })
            })
            .collect();
        let velocity_bc: Vec<[Option<f64>; 3]> = (0..nnode)
            .map(|node| [ufixed[node * 3], ufixed[node * 3 + 1], ufixed[node * 3 + 2]])
            .collect();
        let turb = if setup.turbulence == CfdTurbulenceModel::None {
            None
        } else {
            Some(TurbulenceField::new(
                mesh,
                &elems,
                &velocity_bc,
                &bounds.pressure,
                props,
                setup.turbulence,
                setup.turbulence_input,
                &pconstraints,
                &kconstraints,
                &wconstraints,
            )?)
        };

        Ok(Self {
            props,
            opts,
            thermal: setup.thermal,
            elems,
            is_2d,
            nnode,
            lump,
            pmat,
            pred,
            p_elim,
            uniform_pressure_face,
            p_inc_elim,
            u_elim,
            t_elim,
            t_mass,
            coords: mesh.coords.clone(),
            turb,
            body_force,
            film_stiffness: thermal_bcs.film_stiffness,
            film_rhs: thermal_bcs.film_rhs,
            heat_rhs: thermal_bcs.heat_rhs,
            bfaces,
            traction_faces,
            pressure_nodes,
            neighbours,
            mixed_faces,
            u,
            uold: vec![[0.0; 3]; nnode],
            p,
            pold: vec![0.0; nnode],
            t: t.clone(),
            told: t,
            history: Vec::new(),
        })
    }

    /// Characteristic time of the convective stabilisation.
    fn ctau(&self, dt: f64) -> f64 {
        match self.opts.stabilization {
            Stabilization::None => 0.0,
            Stabilization::SupgPspg { tau_scale } => 0.5 * dt * tau_scale,
        }
    }

    /// Automatic pseudo-time step, following `src/compdt.f`.
    ///
    /// For every element the convective limit `h/|u|` and the diffusive limit
    /// `h^2 rho / (4 mu)` are combined harmonically; the smallest value over
    /// the mesh is used.  The diffusive limit is twice as strict as the
    /// `h^2 rho / (2 mu)` of `src/compdt.f` because the velocity update uses
    /// the lumped mass matrix, for which the explicit stability limit of the
    /// bilinear element is `h^2 / (4 nu)` (the original's consistent mass is
    /// not used in the solve).
    fn auto_dt(&self) -> f64 {
        let rho = self.props.density;
        let mu = self.props.viscosity;
        let nu_t = self
            .turb
            .as_ref()
            .map(|t| {
                t.k.iter()
                    .zip(&t.omega)
                    .map(|(k, w)| k / w.max(1e-30))
                    .fold(0.0_f64, f64::max)
            })
            .unwrap_or(0.0);
        let mu_eff = mu + rho * nu_t;
        let mut dt = f64::INFINITY;
        for e in &self.elems {
            let vmax = e
                .nodes
                .iter()
                .map(|&n| {
                    let v = self.u[n];
                    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
                })
                .fold(0.0_f64, f64::max);
            let dt_conv = e.h / vmax.max(1e-10);
            let dt_diff = e.h * e.h * rho / (4.0 * mu_eff);
            let dte = 1.0 / (1.0 / dt_conv + 1.0 / dt_diff);
            dt = dt.min(dte);
        }
        dt.max(1e-30)
    }

    /// Flatten and project the velocity, restoring the Dirichlet data.
    fn project_velocity(&self, u: &mut [[f64; 3]]) {
        let mut flat = vec![0.0; self.nnode * 3];
        for node in 0..self.nnode {
            for c in 0..3 {
                flat[node * 3 + c] = u[node][c];
            }
        }
        self.u_elim.project(&mut flat);
        for node in 0..self.nnode {
            for c in 0..3 {
                u[node][c] = flat[node * 3 + c];
            }
        }
        if self.is_2d {
            for values in u.iter_mut() {
                values[2] = 0.0;
            }
        }
    }

    /// Solve the reduced pressure-increment system `(grad N, grad dp) = rhs`
    /// with `dp = 0` on the pressure-Dirichlet nodes.
    fn solve_pressure_increment(&self, rhs_global: &[f64]) -> Result<Vec<f64>, CfdError> {
        let b = self.p_inc_elim.reduce_rhs(rhs_global);
        let mut x = vec![0.0; self.p_inc_elim.free().len()];
        if !x.is_empty() {
            let max_iter = (2 * x.len() + 100).max(200);
            conjugate_gradient(&self.pred, &b, &mut x, PRESSURE_RTOL, max_iter)
                .map_err(|residual| CfdError::SingularPressureSystem { residual })?;
        }
        Ok(self.p_inc_elim.expand(&x))
    }

    /// Weighted boundary flux `integral(N_a u . n)` of a nodal velocity
    /// field over every exterior face.
    fn boundary_flux(&self, velocity: &[[f64; 3]]) -> Vec<f64> {
        let mut flux = vec![0.0; self.nnode];
        for (fi, face) in self.bfaces.iter().enumerate() {
            if self.mixed_faces[fi] {
                continue;
            }
            if face.nodes.len() <= 2 {
                // 2D edge: a uniform edge integral is exact for the linear
                // interpolation of the nodal values.
                let un = face
                    .nodes
                    .iter()
                    .map(|&node| {
                        let v = velocity[node];
                        let normal = outward_normal(
                            &self.coords,
                            &face.nodes,
                            &self.elems[face.element].nodes,
                        )
                        .unwrap_or([0.0; 3]);
                        v[0] * normal[0] + v[1] * normal[1] + v[2] * normal[2]
                    })
                    .sum::<f64>()
                    / face.nodes.len() as f64;
                let share = face.area / face.nodes.len() as f64;
                for &node in &face.nodes {
                    flux[node] += share * un;
                }
            } else if let Some(values) = face_flux(
                &self.coords,
                face,
                &self.elems[face.element].nodes,
                velocity,
            ) {
                for (&node, value) in face.nodes.iter().zip(values) {
                    flux[node] += value;
                }
            }
        }
        flux
    }

    /// Viscous traction integral `integral_face N_a (t . n) dA` on the
    /// exterior faces, the boundary area term of `src/e_c3d_v1rhs.f`
    /// (`t = mu (grad u + grad u^T)`).
    fn boundary_traction(&self, velocity: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mu = self.props.viscosity;
        let mut out = vec![[0.0; 3]; self.nnode];
        for (fi, face) in self.bfaces.iter().enumerate() {
            if !self.traction_faces[fi] {
                continue;
            }
            let e = &self.elems[face.element];
            for qp in e.face_gauss(&self.coords, face.local_face) {
                let mut grad = [[0.0; 3]; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, row) in grad.iter_mut().enumerate() {
                        for (j, gij) in row.iter_mut().enumerate() {
                            *gij += velocity[node][i] * qp.dndx[a][j];
                        }
                    }
                }
                let mut traction = [0.0; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        traction[i] += mu * (grad[i][j] + grad[j][i]) * qp.area_normal[j];
                    }
                }
                for (k, &node) in face.nodes.iter().enumerate() {
                    let w = qp.n_face[k];
                    for i in 0..3 {
                        out[node][i] += w * traction[i];
                    }
                }
            }
        }
        out
    }

    /// Weighted divergence right-hand side `(grad N_a, rho u)` for the
    /// pressure equation.
    fn pressure_rhs(&self, velocity: &[[f64; 3]]) -> Vec<f64> {
        let rho = self.props.density;
        let mut bp = vec![0.0; self.nnode];
        for e in &self.elems {
            for gp in &e.gauss {
                let mut ug = [0.0; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, ugi) in ug.iter_mut().enumerate() {
                        *ugi += gp.n[a] * velocity[node][i];
                    }
                }
                for (a, &node) in e.nodes.iter().enumerate() {
                    let dot = gp.dndx[a][0] * ug[0] + gp.dndx[a][1] * ug[1] + gp.dndx[a][2] * ug[2];
                    bp[node] += gp.w * rho * dot;
                }
            }
        }
        bp
    }

    /// Advance one pseudo-time/time step.
    fn step(&mut self, dt: f64, theta: f64) -> Result<(), CfdError> {
        let rho = self.props.density;
        let mu = self.props.viscosity;
        let ctau = self.ctau(dt);
        let nnode = self.nnode;

        // ---------------- step 1: momentum, no pressure ----------------
        let mut rhs = vec![[0.0; 3]; nnode];
        for e in &self.elems {
            let nloc = e.nodes.len();
            for (gp_index, gp) in e.gauss.iter().enumerate() {
                // Interpolated velocity and velocity gradient at the point.
                let mut ug = [0.0; 3];
                let mut xg = [0.0; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, ugi) in ug.iter_mut().enumerate() {
                        *ugi += gp.n[a] * self.u[node][i];
                    }
                    for (i, xi) in xg.iter_mut().enumerate() {
                        *xi += gp.n[a] * self.coords[node][i];
                    }
                }
                let bf = self.body_force.density(rho, xg, ug);
                let mut grad = [[0.0; 3]; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, row) in grad.iter_mut().enumerate() {
                        for (j, gij) in row.iter_mut().enumerate() {
                            *gij += self.u[node][i] * gp.dndx[a][j];
                        }
                    }
                }
                // shpv_a = dN_a/dx . u  (div u = 0 for incompressible flow).
                let mut shpv = [0.0_f64; 8];
                for (a, s) in shpv.iter_mut().enumerate().take(nloc) {
                    *s = gp.dndx[a][0] * ug[0] + gp.dndx[a][1] * ug[1] + gp.dndx[a][2] * ug[2];
                }
                // cvel_i = sum_a shpv_a * rho * u_a,i
                let mut cvel = [0.0; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, ci) in cvel.iter_mut().enumerate() {
                        *ci += shpv[a] * rho * self.u[node][i];
                    }
                }
                // Viscous (laminar + turbulent) stress
                // t_ij = (mu + rho nu_t) (du_i/dx_j + du_j/dx_i) - 2/3 rho k delta_ij,
                // exactly the `umttot`/`t(i,j)` treatment of
                // `src/e_c3d_v1rhs.f`.
                let mut t = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        t[i][j] = mu * (grad[i][j] + grad[j][i]);
                    }
                }
                if let Some(turb) = &self.turb {
                    let y = turb.y_at(e, gp_index);
                    let mut k = 0.0;
                    let mut omega = 0.0;
                    let mut grad_k = [0.0; 3];
                    let mut grad_omega = [0.0; 3];
                    for (a, &node) in e.nodes.iter().enumerate() {
                        k += gp.n[a] * turb.k[node];
                        omega += gp.n[a] * turb.omega[node];
                        for (j, g) in grad_k.iter_mut().enumerate() {
                            *g += turb.k[node] * gp.dndx[a][j];
                        }
                        for (j, g) in grad_omega.iter_mut().enumerate() {
                            *g += turb.omega[node] * gp.dndx[a][j];
                        }
                    }
                    let pt = turb.point(self.props, k, omega, y, grad_k, grad_omega, grad);
                    let umttot = mu + pt.nut * rho;
                    for i in 0..3 {
                        for j in 0..3 {
                            t[i][j] = umttot * (grad[i][j] + grad[j][i]);
                        }
                        t[i][i] -= 2.0 / 3.0 * rho * k;
                    }
                }
                for (a, &node) in e.nodes.iter().enumerate() {
                    let shps = dt * gp.w * (gp.n[a] + ctau * shpv[a]);
                    let ga = &gp.dndx[a];
                    for (i, ri) in rhs[node].iter_mut().enumerate() {
                        let mut acc = (bf[i] - cvel[i]) * shps;
                        for (j, tij) in t[i].iter().enumerate() {
                            acc -= dt * gp.w * ga[j] * tij;
                        }
                        *ri += acc;
                    }
                }
            }
        }

        // Boundary viscous traction of `src/e_c3d_v1rhs.f` (area term
        // `integral N_a t.n dA`), evaluated with the current velocity.
        {
            let traction = self.boundary_traction(&self.u);
            for node in 0..nnode {
                for c in 0..3 {
                    rhs[node][c] += dt * traction[node][c];
                }
            }
        }

        // Reduced lumped momentum solve: M (u* - u) = rhs, with the linear
        // constraints and the Dirichlet values imposed through T.
        let mut mass = vec![0.0; nnode * 3];
        let mut rhs_total = vec![0.0; nnode * 3];
        for node in 0..nnode {
            for c in 0..3 {
                mass[node * 3 + c] = self.lump[node];
                rhs_total[node * 3 + c] = rhs[node][c] + self.lump[node] * self.u[node][c];
            }
        }
        let ustar_flat = self.u_elim.solve_diagonal(&mass, &rhs_total)?;
        let mut ustar = vec![[0.0; 3]; nnode];
        for node in 0..nnode {
            for c in 0..3 {
                ustar[node][c] = ustar_flat[node * 3 + c];
            }
        }
        // Raw momentum predictor `u^n + M^{-1} R`: the source code forms
        // the pressure right-hand side from the unconstrained increment
        // and imposes the velocity Dirichlet/MPC values only after the
        // complete increment, so wall momentum balances contribute to the
        // pressure equation (needed for the radial pressure gradient on
        // curved walls).
        let mut u_pressure = vec![[0.0; 3]; nnode];
        for node in 0..nnode {
            for c in 0..3 {
                u_pressure[node][c] = self.u[node][c] + rhs[node][c] / self.lump[node];
            }
        }

        // ---------------- step 2: pressure Poisson ----------------
        // Incremental form of equation (97) of `doc/CalculiX.tex` with
        // `theta1 = theta2 = 1`:
        //
        //   (grad N, grad dp) = (1/dt)[(grad N, rho u*) - integral(N rho u^n.n)]
        //                       - (grad N, grad p^n)
        //
        // The last term is what makes the right-hand side a genuine
        // **increment**: at a pressure-Dirichlet node `dp = 0`, so the outlet
        // plane keeps its reference level instead of being over-constrained by
        // the absolute pressure.  This is `src/e_c3d_prhs.f` +
        // `src/applybounp.f` (`v(:,4) = p_bc - p^n`).
        let bp = self.pressure_rhs(&u_pressure);
        let mut a_pold = vec![0.0; nnode];
        self.pmat.mul(&self.p, &mut a_pold);
        let pflux = self.boundary_flux(&self.u);
        let mut rhs_global = vec![0.0; nnode];
        for a in 0..nnode {
            rhs_global[a] = (bp[a] - rho * pflux[a]) / (theta * dt) - a_pold[a] / theta;
        }
        let dp = self.solve_pressure_increment(&rhs_global)?;
        let pnew: Vec<f64> = self.p.iter().zip(&dp).map(|(po, d)| po + d).collect();

        // ---------------- step 3: velocity correction ----------------
        // This port omits pressure from step 1, so the pressure gradient is
        // applied here (the source splits it between the `bb` term of
        // `src/e_c3d_v1rhs.f` and the `dp` of `src/e_c3d_v2rhs.f`).  The
        // theta-weighted field `(1-theta) p^n + theta p^{n+1}` is the one of
        // equation (98) of `doc/CalculiX.tex`.
        let ptheta: Vec<f64> = pnew
            .iter()
            .zip(&self.p)
            .map(|(pn, po)| (1.0 - theta) * po + theta * pn)
            .collect();
        let mut corr = vec![[0.0; 3]; nnode];
        for e in &self.elems {
            for gp in &e.gauss {
                let mut g = [0.0; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (j, gj) in g.iter_mut().enumerate() {
                        *gj += gp.dndx[a][j] * ptheta[node];
                    }
                }
                for (a, &node) in e.nodes.iter().enumerate() {
                    let f = -dt * gp.w * gp.n[a];
                    for (i, ci) in corr[node].iter_mut().enumerate() {
                        *ci += f * g[i];
                    }
                }
            }
        }
        for (a, us) in ustar.iter_mut().enumerate() {
            for (i, usi) in us.iter_mut().enumerate() {
                *usi += corr[a][i] / self.lump[a];
            }
        }

        {
            // Consistent pressure-outlet treatment of the correction step.
            //
            // At a pressure-Dirichlet boundary the pressure only fixes the
            // normal momentum balance; the tangential velocity is a free
            // outflow quantity.  Applying the nodal pressure gradient there
            // leaves the tangential component produced by step 1 untouched,
            // which on `cou2d`/`slant` grows into an odd-even cross-flow in
            // the last element (the whole outlet plane is pressure-Dirichlet
            // and its velocity is free).  The natural outflow condition is a
            // zero tangential gradient, so the tangential part of the
            // correction is taken from the neighbouring interior nodes.  The
            // normal component (mass flux) and every velocity-Dirichlet
            // component are kept, and `project_velocity` re-imposes the
            // prescribed values afterwards.
            let mut normal = vec![[0.0_f64; 3]; nnode];
            for face in &self.bfaces {
                if !face.nodes.iter().all(|&n| self.pressure_nodes[n]) {
                    continue;
                }
                if let Some(nrm) =
                    outward_normal(&self.coords, &face.nodes, &self.elems[face.element].nodes)
                {
                    for &node in &face.nodes {
                        for (i, v) in normal[node].iter_mut().enumerate() {
                            *v += nrm[i];
                        }
                    }
                }
            }
            let old = ustar.clone();
            for node in 0..nnode {
                if !self.pressure_nodes[node] {
                    continue;
                }
                let nlen =
                    (normal[node][0].powi(2) + normal[node][1].powi(2) + normal[node][2].powi(2))
                        .sqrt();
                if nlen <= 1e-30 {
                    continue;
                }
                let nrm = [
                    normal[node][0] / nlen,
                    normal[node][1] / nlen,
                    normal[node][2] / nlen,
                ];
                // Use the nearest interior neighbour on the inward side of
                // the face (the same streamline).  Averaging all neighbours
                // mixes different wall-normal positions on a slanted mesh and
                // reintroduces an O(h) profile error at the outlet.
                let mut best: Option<(usize, f64)> = None;
                let mut fallback: Option<(usize, f64)> = None;
                for &nb in &self.neighbours[node] {
                    if self.pressure_nodes[nb] {
                        continue;
                    }
                    let dx = [
                        self.coords[nb][0] - self.coords[node][0],
                        self.coords[nb][1] - self.coords[node][1],
                        self.coords[nb][2] - self.coords[node][2],
                    ];
                    let dist = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                    let inward = dx[0] * nrm[0] + dx[1] * nrm[1] + dx[2] * nrm[2];
                    if inward < 0.0 && best.is_none_or(|(_, d)| dist < d) {
                        best = Some((nb, dist));
                    }
                    if fallback.is_none_or(|(_, d)| dist < d) {
                        fallback = Some((nb, dist));
                    }
                }
                let Some((donor, _)) = best.or(fallback) else {
                    continue;
                };
                let acc = old[donor];
                let dot_avg = acc[0] * nrm[0] + acc[1] * nrm[1] + acc[2] * nrm[2];
                let dot_cur =
                    ustar[node][0] * nrm[0] + ustar[node][1] * nrm[1] + ustar[node][2] * nrm[2];
                for i in 0..3 {
                    ustar[node][i] = acc[i] - dot_avg * nrm[i] + dot_cur * nrm[i];
                }
            }
        }

        self.uold.clone_from(&self.u);
        self.pold.clone_from(&self.p);
        self.told.clone_from(&self.t);
        self.project_velocity(&mut ustar);
        self.u = ustar;
        self.p = pnew;

        self.solve_temperature(dt)?;
        if let Some(turb) = self.turb.as_mut() {
            turb.solve(&self.elems, &self.u, self.props, &self.opts, dt)?;
        }
        Ok(())
    }

    /// Solve the energy equation with the current velocity field.
    fn solve_temperature(&mut self, dt: f64) -> Result<(), CfdError> {
        let Some(thermal) = self.thermal else {
            return Ok(());
        };
        let Some(elim) = self.t_elim.as_ref() else {
            return Ok(());
        };
        let rho = self.props.density;
        let mu = self.props.viscosity;
        let cp = thermal.specific_heat;
        let cond = thermal.conductivity;
        let ctau = self.ctau(dt);
        let nnode = self.nnode;
        let transient = !self.opts.steady;

        let mut rows = vec![Vec::<(usize, f64)>::new(); nnode];
        let mut rhs = self.heat_rhs.clone();
        for (node, value) in self.film_rhs.iter().enumerate() {
            rhs[node] += *value;
        }
        if transient {
            for node in 0..nnode {
                rhs[node] += self.t_mass[node] / dt * self.told[node];
                rows[node].push((node, self.t_mass[node] / dt));
            }
        }
        for (node, value) in self.film_stiffness.iter().enumerate() {
            if *value != 0.0 {
                rows[node].push((node, *value));
            }
        }

        for e in &self.elems {
            let nloc = e.nodes.len();
            for (gp_index, gp) in e.gauss.iter().enumerate() {
                let mut ug = [0.0; 3];
                let mut xg = [0.0; 3];
                let mut grad_t = [0.0; 3];
                let mut grad_p = [0.0; 3];
                let mut grad_u = [[0.0; 3]; 3];
                for (a, &node) in e.nodes.iter().enumerate() {
                    for (i, ugi) in ug.iter_mut().enumerate() {
                        *ugi += gp.n[a] * self.u[node][i];
                    }
                    for (i, xi) in xg.iter_mut().enumerate() {
                        *xi += gp.n[a] * self.coords[node][i];
                    }
                    for (i, row) in grad_u.iter_mut().enumerate() {
                        for (j, gij) in row.iter_mut().enumerate() {
                            *gij += self.u[node][i] * gp.dndx[a][j];
                        }
                    }
                    for (j, gj) in grad_t.iter_mut().enumerate() {
                        *gj += self.t[node] * gp.dndx[a][j];
                    }
                    for (j, gj) in grad_p.iter_mut().enumerate() {
                        *gj += self.p[node] * gp.dndx[a][j];
                    }
                }
                // Turbulent conductivity `k + cp rho nu_t / Pr_t` with
                // Pr_t = 0.9 (`src/e_c3d_v1rhs.f`).
                let mut cond_eff = cond;
                let mut umttot = mu;
                let mut k_turb = 0.0;
                if let Some(turb) = &self.turb {
                    let y = turb.y_at(e, gp_index);
                    let mut k = 0.0;
                    let mut omega = 0.0;
                    let mut grad_k = [0.0; 3];
                    let mut grad_omega = [0.0; 3];
                    for (a, &node) in e.nodes.iter().enumerate() {
                        k += gp.n[a] * turb.k[node];
                        omega += gp.n[a] * turb.omega[node];
                        for (j, g) in grad_k.iter_mut().enumerate() {
                            *g += turb.k[node] * gp.dndx[a][j];
                        }
                        for (j, g) in grad_omega.iter_mut().enumerate() {
                            *g += turb.omega[node] * gp.dndx[a][j];
                        }
                    }
                    let pt = turb.point(self.props, k, omega, y, grad_k, grad_omega, grad_u);
                    umttot = mu + pt.nut * rho;
                    cond_eff = cond + cp * rho * pt.nut / 0.9;
                    k_turb = k;
                }
                // Conduction matrix.
                for a in 0..nloc {
                    let ga = &gp.dndx[a];
                    for (b, gb) in gp.dndx.iter().enumerate() {
                        let dot = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
                        rows[e.nodes[a]].push((e.nodes[b], cond_eff * gp.w * dot));
                    }
                }
                // Total stress `t` of `e_c3d_v1rhs.f` (laminar + turbulent).
                let mut stress = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        stress[i][j] = umttot * (grad_u[i][j] + grad_u[j][i]);
                    }
                    stress[i][i] -= 2.0 / 3.0 * rho * k_turb;
                }
                // `e_c3d_v1rhs.f` convects the total enthalpy
                // `vcon(0) + p = rho cp T + rho |u|^2 / 2 + p` and subtracts
                // the total energy flux `t . u + k grad T`.  The conduction
                // matrix above is the `k grad T` part; the two remaining
                // terms are the pressure/kinetic work and the stress work.
                let ugradt = ug[0] * grad_t[0] + ug[1] * grad_t[1] + ug[2] * grad_t[2];
                let ugradp = ug[0] * grad_p[0] + ug[1] * grad_p[1] + ug[2] * grad_p[2];
                let mut kinetic = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        kinetic += ug[i] * ug[j] * grad_u[j][i];
                    }
                }
                let ugradh = rho * cp * ugradt + ugradp + rho * kinetic;
                let bf = self.body_force.density(rho, xg, ug);
                let body_work = bf[0] * ug[0] + bf[1] * ug[1] + bf[2] * ug[2];
                let mut tv = [0.0; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        tv[i] += stress[i][j] * ug[j];
                    }
                }
                for (a, &node) in e.nodes.iter().enumerate() {
                    let shpv_a =
                        gp.dndx[a][0] * ug[0] + gp.dndx[a][1] * ug[1] + gp.dndx[a][2] * ug[2];
                    let weight = gp.w * (gp.n[a] + ctau * shpv_a);
                    rhs[node] -= weight * ugradh;
                    // `+ integral N_a (bf . u)` (body-force work).
                    rhs[node] += weight * body_work;
                    // `- integral grad N_a . (t . u)`.
                    rhs[node] -= gp.w
                        * (gp.dndx[a][0] * tv[0] + gp.dndx[a][1] * tv[1] + gp.dndx[a][2] * tv[2]);
                }
            }
        }

        let mat = Csr::from_rows(rows);
        let (ared, arhs) = elim.reduce_matrix(&mat);
        let mut b = elim.reduce_rhs(&rhs);
        for (bk, ak) in b.iter_mut().zip(&arhs) {
            *bk += *ak;
        }
        let mut x: Vec<f64> = elim.free().iter().map(|&g| self.t[g]).collect();
        if x.is_empty() {
            let tnew = elim.expand(&x);
            self.t = tnew;
            return Ok(());
        }
        let max_iter = (2 * x.len() + 100).max(200);
        conjugate_gradient(&ared, &b, &mut x, TEMPERATURE_RTOL, max_iter)
            .map_err(|residual| CfdError::SingularTemperatureSystem { residual })?;
        let tnew = elim.expand(&x);
        self.t = tnew;
        Ok(())
    }

    /// Check all dofs for non-finite values.
    fn check_finite(&self, iteration: usize) -> Result<(), CfdError> {
        if self.u.iter().flatten().any(|v| !v.is_finite())
            || self.p.iter().any(|v| !v.is_finite())
            || self.t.iter().any(|v| !v.is_finite())
            || self
                .turb
                .as_ref()
                .is_some_and(|t| t.k.iter().chain(&t.omega).any(|v| !v.is_finite()))
        {
            return Err(CfdError::Diverged { iteration });
        }
        Ok(())
    }

    /// Relative change of the solution since the previous step.
    fn change_ratios(&self) -> (f64, f64, f64) {
        let (mut du2, mut u2) = (0.0, 0.0);
        for (new, old) in self.u.iter().zip(&self.uold) {
            for (v, o) in new.iter().zip(old) {
                let d = v - o;
                du2 += d * d;
                u2 += v * v;
            }
        }
        let (mut dp2, mut p2) = (0.0, 0.0);
        for &g in self.p_elim.free() {
            let d = self.p[g] - self.pold[g];
            dp2 += d * d;
            p2 += self.p[g] * self.p[g];
        }
        let (mut dt2, mut t2) = (0.0, 0.0);
        for (new, old) in self.t.iter().zip(&self.told) {
            let d = new - old;
            dt2 += d * d;
            t2 += new * new;
        }
        let relative = |change: f64, norm: f64| {
            let ratio = (change / norm.max(1e-30)).sqrt();
            // Relative changes in the round-off range are not meaningful;
            // reporting them as zero keeps the residual history stable once
            // a field has converged to working precision.
            if ratio < 1e-12 { 0.0 } else { ratio }
        };
        (relative(du2, u2), relative(dp2, p2), relative(dt2, t2))
    }

    /// Total (laminar + turbulent) viscous stress at one integration point,
    /// in the `calcstressheatfluxfem.f` order `[sxx, syy, szz, sxy, sxz, syz]`.
    fn stress_at_point(
        &self,
        e: &Elem,
        gp_index: usize,
        gp: &crate::element::GaussPoint,
    ) -> [f64; 6] {
        let mu = self.props.viscosity;
        let rho = self.props.density;
        let mut grad = [[0.0; 3]; 3];
        for (a, &node) in e.nodes.iter().enumerate() {
            for (i, row) in grad.iter_mut().enumerate() {
                for (j, gij) in row.iter_mut().enumerate() {
                    *gij += self.u[node][i] * gp.dndx[a][j];
                }
            }
        }
        let mut umttot = mu;
        let mut k_turb = 0.0;
        if let Some(turb) = &self.turb {
            let y = turb.y_at(e, gp_index);
            let mut k = 0.0;
            let mut omega = 0.0;
            let mut grad_k = [0.0; 3];
            let mut grad_omega = [0.0; 3];
            for (a, &node) in e.nodes.iter().enumerate() {
                k += gp.n[a] * turb.k[node];
                omega += gp.n[a] * turb.omega[node];
                for (j, g) in grad_k.iter_mut().enumerate() {
                    *g += turb.k[node] * gp.dndx[a][j];
                }
                for (j, g) in grad_omega.iter_mut().enumerate() {
                    *g += turb.omega[node] * gp.dndx[a][j];
                }
            }
            let pt = turb.point(self.props, k, omega, y, grad_k, grad_omega, grad);
            umttot = mu + pt.nut * rho;
            k_turb = k;
        }
        let mut t = [0.0; 6];
        t[0] = 2.0 * umttot * grad[0][0] - 2.0 / 3.0 * rho * k_turb;
        t[1] = 2.0 * umttot * grad[1][1] - 2.0 / 3.0 * rho * k_turb;
        t[2] = 2.0 * umttot * grad[2][2] - 2.0 / 3.0 * rho * k_turb;
        t[3] = umttot * (grad[0][1] + grad[1][0]);
        t[4] = umttot * (grad[0][2] + grad[2][0]);
        t[5] = umttot * (grad[1][2] + grad[2][1]);
        t
    }

    /// Viscous stress at every element integration point (`SVF` output).
    fn integration_point_stress(&self) -> Vec<CfdStressPoint> {
        let total = self.elems.iter().map(|e| e.gauss.len()).sum();
        let mut out = Vec::with_capacity(total);
        for (element, e) in self.elems.iter().enumerate() {
            for (point, gp) in e.gauss.iter().enumerate() {
                out.push(CfdStressPoint {
                    element,
                    point,
                    stress: self.stress_at_point(e, point, gp),
                });
            }
        }
        out
    }

    /// Nodal viscous stress `[sxx, syy, szz, sxy, syz, szx]`.
    fn nodal_stress(&self) -> Vec<[f64; 6]> {
        // Extrapolation from the integration points to the element vertices
        // of `src/extrapolatefem.f`, then the arithmetic mean over the
        // elements sharing a node.  Component order is the FRD `VSTRES`
        // order `[sxx, syy, szz, sxy, syz, szx]`.
        let mut acc = vec![[0.0; 6]; self.nnode];
        let mut count = vec![0usize; self.nnode];
        for e in &self.elems {
            let nloc = e.nodes.len();
            let ng = e.gauss.len();
            let mut points = Vec::with_capacity(ng);
            for (gp_index, gp) in e.gauss.iter().enumerate() {
                let t = self.stress_at_point(e, gp_index, gp);
                // `[sxx, syy, szz, sxy, sxz, syz]` -> `[.., sxy, syz, szx]`.
                points.push([t[0], t[1], t[2], t[3], t[5], t[4]]);
            }
            let mut field = vec![[0.0; 6]; nloc];
            match e.family {
                crate::element::Family::Hex8 if ng == 8 && nloc == 8 => {
                    for (g, point) in points.iter().enumerate() {
                        for a in 0..8 {
                            let w = A8_EXTRAPOLATION[g * 8 + a];
                            for c in 0..6 {
                                field[a][c] += w * point[c];
                            }
                        }
                    }
                }
                crate::element::Family::Wedge6 if ng == 2 && nloc == 6 => {
                    for (g, point) in points.iter().enumerate() {
                        for a in 0..6 {
                            let w = A2_EXTRAPOLATION[g * 6 + a];
                            for c in 0..6 {
                                field[a][c] += w * point[c];
                            }
                        }
                    }
                }
                crate::element::Family::Quad4 if ng == 4 && nloc == 4 => {
                    for (g, point) in points.iter().enumerate() {
                        for a in 0..4 {
                            let w = A4_2D_EXTRAPOLATION[a][g];
                            for c in 0..6 {
                                field[a][c] += w * point[c];
                            }
                        }
                    }
                }
                _ => {
                    // Single-point rules and unsupported families: constant
                    // value in the element (`extrapolatefem.f`).
                    field.fill(points[0]);
                }
            }
            for (a, &node) in e.nodes.iter().enumerate() {
                for c in 0..6 {
                    acc[node][c] += field[a][c];
                }
                count[node] += 1;
            }
        }
        for (node, n) in count.iter().enumerate() {
            if *n != 0 {
                for value in &mut acc[node] {
                    *value /= *n as f64;
                }
            }
        }
        acc
    }

    fn make_result(&self, iterations: usize, converged: bool, time: f64) -> CfdResult {
        let stress = self.nodal_stress();
        let turbulence = self
            .turb
            .as_ref()
            .map(|turb| turb.output(&self.coords, &self.u, &stress, self.props));
        CfdResult {
            velocities: self.u.clone(),
            pressures: self.p.clone(),
            temperatures: self.t.clone(),
            stress,
            stress_points: self.integration_point_stress(),
            turbulence,
            iterations,
            converged,
            time,
        }
    }

    /// Relative intra-element pressure fluctuation
    /// `sqrt(p^T S p / p^T M p)`.  It is small for a nearly constant
    /// pressure with an odd-even (checkerboard) mode and large for a genuine
    /// developing-flow pressure gradient.
    fn pressure_oscillation(&self) -> f64 {
        let (mut fluct, mut total) = (0.0, 0.0);
        for e in &self.elems {
            let nloc = e.nodes.len();
            let mean = 1.0 / nloc as f64;
            for gp in &e.gauss {
                let mut value = 0.0;
                let mut fluctuation = 0.0;
                for (a, &node) in e.nodes.iter().enumerate() {
                    value += gp.n[a] * self.p[node];
                    fluctuation += (gp.n[a] - mean) * self.p[node];
                }
                fluct += gp.w * fluctuation * fluctuation;
                total += gp.w * value * value;
            }
        }
        (fluct / total.max(1e-300)).sqrt()
    }

    /// Switch the flow to the Brezzi-Pitkaranta pressure operator when a
    /// uniform-pressure outlet carries an essentially constant pressure with
    /// a residual odd-even mode.  Returns `true` if the operator was changed.
    ///
    /// The decision is made from the converged unstabilised field: a genuine
    /// internal pressure gradient (developing flow) has a much larger
    /// element fluctuation and is left on the source `e_c3d_plhs.f` operator.
    fn try_enable_inflow_stabilisation(&mut self) -> bool {
        if !self.uniform_pressure_face || self.pressure_oscillation() >= PRESSURE_OSCILLATION_TOL {
            return false;
        }
        let h = self.elems.iter().map(|e| e.h).fold(f64::INFINITY, f64::min);
        let fluctuation =
            build_fluctuation_matrix(&self.elems, self.nnode, PRESSURE_STABILISATION / (h * h));
        let stabilised = add_matrices(&self.pmat, &fluctuation, self.nnode);
        let (pred, _) = self.p_elim.reduce_matrix(&stabilised);
        self.pmat = stabilised;
        self.pred = pred;
        self.uold.clone_from(&self.u);
        self.pold.clone_from(&self.p);
        true
    }

    fn run_steady(&mut self) -> Result<(CfdResult, Vec<[f64; 2]>), CfdError> {
        let mut converged = false;
        let mut iterations = 0;
        let mut time = 0.0;
        let mut switched = false;
        self.history.clear();
        let fixed_dt = if self.opts.dt > 0.0 {
            Some(self.opts.dt)
        } else {
            None
        };
        while iterations < self.opts.max_iter {
            let dt = fixed_dt.unwrap_or_else(|| self.auto_dt());
            self.step(dt, 1.0)?;
            iterations += 1;
            time += dt;
            self.check_finite(iterations)?;
            let (ru, rp, rt) = self.change_ratios();
            self.history.push([ru, rp]);
            let thermal_converged = self.thermal.is_none() || rt < self.opts.tol;
            let turbulent_converged = self
                .turb
                .as_ref()
                .is_none_or(|t| t.change() < self.opts.tol);
            if iterations > 1
                && ru < self.opts.tol
                && rp < self.opts.tol
                && thermal_converged
                && turbulent_converged
            {
                if !switched {
                    switched = true;
                    if self.try_enable_inflow_stabilisation() {
                        // Continue the pseudo-time iteration with the
                        // stabilised pressure operator from the converged
                        // state.
                        converged = false;
                        continue;
                    }
                }
                converged = true;
                break;
            }
        }
        let result = self.make_result(iterations, converged, time);
        Ok((result, self.history.clone()))
    }

    fn run_transient(&mut self) -> Result<Vec<CfdResult>, CfdError> {
        let dt = self.opts.dt;
        let theta = self.opts.theta;
        let mut out = Vec::with_capacity(self.opts.steps);
        let mut time = 0.0;
        for k in 0..self.opts.steps {
            self.step(dt, theta)?;
            time += dt;
            self.check_finite(k + 1)?;
            out.push(self.make_result(k + 1, true, time));
        }
        Ok(out)
    }
}

/// `a8` trilinear extrapolation matrix of `src/extrapolatefem.f`
/// (column-major: index `g * 8 + a` is the weight of integration point `g`
/// for vertex `a`).
const A8_EXTRAPOLATION: [f64; 64] = [
    2.549, -0.683, 0.183, -0.683, -0.683, 0.183, -0.04904, 0.183, -0.683, 2.549, -0.683, 0.183,
    0.183, -0.683, 0.183, -0.04904, -0.683, 0.183, -0.683, 2.549, 0.183, -0.04904, 0.183, -0.683,
    0.183, -0.683, 2.549, -0.683, -0.04904, 0.183, -0.683, 0.183, -0.683, 0.183, -0.04904, 0.183,
    2.549, -0.683, 0.183, -0.683, 0.183, -0.683, 0.183, -0.04904, -0.683, 2.549, -0.683, 0.183,
    0.183, -0.04904, 0.183, -0.683, -0.683, 0.183, -0.683, 2.549, -0.04904, 0.183, -0.683, 0.183,
    0.183, -0.683, 2.549, -0.683,
];

/// `a2` wedge extrapolation matrix of `src/extrapolatefem.f`
/// (column-major: `g * 6 + a`).
const A2_EXTRAPOLATION: [f64; 12] = [
    1.1455, -0.1455, 1.1455, -0.1455, 1.1455, -0.1455, -0.1455, 1.1455, -0.1455, 1.1455, -0.1455,
    1.1455,
];

/// Bilinear `2x2` extrapolation for the planar `CPS4`/`CPE4` convenience
/// elements (the 2-D counterpart of the trilinear `a8`).
const A4_2D_EXTRAPOLATION: [[f64; 4]; 4] = [
    [1.866_025_403_784_438, -0.5, -0.5, 0.133_974_596_215_562],
    [-0.5, 1.866_025_403_784_438, 0.133_974_596_215_562, -0.5],
    [0.133_974_596_215_562, -0.5, -0.5, 1.866_025_403_784_438],
    [-0.5, 0.133_974_596_215_562, 1.866_025_403_784_438, -0.5],
];

/// Assemble the pressure Laplacian `(grad N_a, grad N_b)` over the mesh.
fn build_pressure_matrix(elems: &[Elem], nnode: usize) -> Csr {
    let mut rows = vec![Vec::<(usize, f64)>::new(); nnode];
    for e in elems {
        let nloc = e.nodes.len();
        let mut local = vec![0.0; nloc * nloc];
        for gp in &e.gauss {
            for a in 0..nloc {
                for b in 0..nloc {
                    local[a * nloc + b] += gp.w
                        * (gp.dndx[a][0] * gp.dndx[b][0]
                            + gp.dndx[a][1] * gp.dndx[b][1]
                            + gp.dndx[a][2] * gp.dndx[b][2]);
                }
            }
        }
        for (a, &na) in e.nodes.iter().enumerate() {
            for (b, &nb) in e.nodes.iter().enumerate() {
                let v = local[a * nloc + b];
                if v != 0.0 {
                    rows[na].push((nb, v));
                }
            }
        }
    }
    Csr::from_rows(rows)
}

/// Element fluctuation mass `integral (N_a - 1/n)(N_b - 1/n)`, the
/// Brezzi-Pitkaranta pressure stabilisation.  It annihilates constant fields
/// and penalises the equal-order pressure oscillation.
fn build_fluctuation_matrix(elems: &[Elem], nnode: usize, alpha: f64) -> Csr {
    let mut rows = vec![Vec::<(usize, f64)>::new(); nnode];
    for e in elems {
        let nloc = e.nodes.len();
        let mut local = vec![0.0; nloc * nloc];
        let mean = 1.0 / nloc as f64;
        for gp in &e.gauss {
            for a in 0..nloc {
                for b in 0..nloc {
                    local[a * nloc + b] += alpha * gp.w * (gp.n[a] - mean) * (gp.n[b] - mean);
                }
            }
        }
        for (a, &na) in e.nodes.iter().enumerate() {
            for (b, &nb) in e.nodes.iter().enumerate() {
                let v = local[a * nloc + b];
                if v != 0.0 {
                    rows[na].push((nb, v));
                }
            }
        }
    }
    Csr::from_rows(rows)
}

/// Sum two sparse matrices of the same dimension.
fn add_matrices(a: &Csr, b: &Csr, nnode: usize) -> Csr {
    let mut rows = vec![Vec::<(usize, f64)>::new(); nnode];
    for (i, row) in rows.iter_mut().enumerate() {
        row.extend(a.row(i));
        row.extend(b.row(i));
    }
    Csr::from_rows(rows)
}

/// Iterate the pseudo-transient CBS scheme to steady state.
///
/// The iteration stops when the relative change of every velocity component
/// and of the pressure (measured as `||x^{n+1} - x^n|| / ||x^{n+1}||`, as in
/// `src/cfdconv.f`) is below [`CfdOptions::tol`].  A non-positive
/// [`CfdOptions::dt`] selects the automatic time step of `src/compdt.f`.
///
/// Non-convergence after [`CfdOptions::max_iter`] pseudo-time steps is
/// reported through [`CfdResult::converged`], so the last iterate remains
/// available; a non-finite state is returned as [`CfdError::Diverged`].
///
/// # Errors
///
/// [`CfdError::MissingPressureReference`], invalid properties or options,
/// unsupported elements, malformed connectivity and singular pressure
/// systems.
pub fn solve_steady(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
) -> Result<CfdResult, CfdError> {
    solve_steady_advanced(mesh, props, bcs, opts, &CfdSetup::default())
}

/// [`solve_steady`] with linear constraints, the energy equation and the
/// turbulence selector.
///
/// # Errors
///
/// The errors of [`solve_steady`] plus the constraint errors, the
/// unsupported-turbulence error and the thermal boundary errors.
pub fn solve_steady_advanced(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
) -> Result<CfdResult, CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, CfdBodyForce::default())?;
    Ok(solver.run_steady()?.0)
}

/// [`solve_steady_advanced`] with a volumetric body force (gravity and/or a
/// rotating frame with centrifugal and Coriolis acceleration, as in
/// `src/e_c3d_v1rhs.f`).
///
/// # Errors
///
/// The errors of [`solve_steady_advanced`] plus invalid body-force data.
pub fn solve_steady_with_body_force(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
    body_force: &CfdBodyForce,
) -> Result<CfdResult, CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, *body_force)?;
    Ok(solver.run_steady()?.0)
}

/// Iterate the pseudo-transient CBS scheme to steady state and return the
/// convergence history.
///
/// This is [`solve_steady`] plus the relative change
/// `[||u^{n+1} - u^n|| / ||u^{n+1}||, ||p^{n+1} - p^n|| / ||p^{n+1}||]` after
/// every pseudo-time step, one entry per iteration.  The history decreases
/// towards zero and reaches [`CfdOptions::tol`] when [`CfdResult::converged`]
/// is `true`.
///
/// # Errors
///
/// The same conditions as [`solve_steady`].
pub fn solve_steady_history(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
) -> Result<(CfdResult, Vec<[f64; 2]>), CfdError> {
    solve_steady_history_advanced(mesh, props, bcs, opts, &CfdSetup::default())
}

/// [`solve_steady_history`] with the advanced setup.
///
/// # Errors
///
/// The same conditions as [`solve_steady_advanced`].
pub fn solve_steady_history_advanced(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
) -> Result<(CfdResult, Vec<[f64; 2]>), CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, CfdBodyForce::default())?;
    solver.run_steady()
}

/// [`solve_steady_history_advanced`] with a volumetric body force.
///
/// # Errors
///
/// The errors of [`solve_steady_history_advanced`] plus invalid body-force
/// data.
pub fn solve_steady_history_with_body_force(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
    body_force: &CfdBodyForce,
) -> Result<(CfdResult, Vec<[f64; 2]>), CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, *body_force)?;
    solver.run_steady()
}

/// Solve an incompressible flow problem.
///
/// When [`CfdOptions::steady`] is set a single [`CfdResult`] from
/// [`solve_steady`] is returned; otherwise one result per time step of
/// length [`CfdOptions::dt`] is returned, using the theta-method of
/// [`CfdOptions::theta`].
///
/// # Errors
///
/// The same conditions as [`solve_steady`]; transient runs additionally
/// require a positive `dt` and a positive `steps`.
pub fn solve_cfd(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
) -> Result<Vec<CfdResult>, CfdError> {
    solve_cfd_advanced(mesh, props, bcs, opts, &CfdSetup::default())
}

/// [`solve_cfd`] with the advanced setup.
///
/// # Errors
///
/// The same conditions as [`solve_cfd`] plus the errors of
/// [`solve_steady_advanced`].
pub fn solve_cfd_advanced(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
) -> Result<Vec<CfdResult>, CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, CfdBodyForce::default())?;
    if solver.opts.steady {
        Ok(vec![solver.run_steady()?.0])
    } else {
        solver.run_transient()
    }
}

/// [`solve_cfd_advanced`] with a volumetric body force.
///
/// # Errors
///
/// The errors of [`solve_cfd_advanced`] plus invalid body-force data.
pub fn solve_cfd_with_body_force(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
    body_force: &CfdBodyForce,
) -> Result<Vec<CfdResult>, CfdError> {
    let mut solver = Solver::new(mesh, *props, bcs, *opts, setup, *body_force)?;
    if solver.opts.steady {
        Ok(vec![solver.run_steady()?.0])
    } else {
        solver.run_transient()
    }
}

/// Viscous stress at every element integration point for a laminar flow.
///
/// This is the additive, integration-point counterpart of
/// [`CfdResult::stress_points`]: it recomputes the `SVF`/`VSTRES` data from a
/// velocity field without running the solver.  The component order is
/// `[sxx, syy, szz, sxy, sxz, syz]`, exactly as
/// `src/calcstressheatfluxfem.f` stores `sti` and as
/// `src/printoutintfluidfem.f` writes the `SVF` rows.  Turbulence is not
/// included (use the `stress_points` of a solved [`CfdResult`] for a turbulent
/// run).
///
/// # Errors
///
/// Invalid properties, unsupported elements, a malformed mesh or a velocity
/// array that does not match the nodes.
pub fn integration_point_stress(
    mesh: &CfdMesh,
    props: &CfdProperties,
    velocities: &[[f64; 3]],
) -> Result<Vec<CfdStressPoint>, CfdError> {
    if !props.viscosity.is_finite() || props.viscosity <= 0.0 {
        return Err(CfdError::InvalidProperty {
            what: "viscosity",
            value: props.viscosity,
        });
    }
    if velocities.len() != mesh.coords.len() {
        return Err(CfdError::VelocityCount {
            expected: mesh.coords.len(),
            got: velocities.len(),
        });
    }
    let elems = element::build_all(mesh)?;
    let mu = props.viscosity;
    let mut out = Vec::with_capacity(elems.iter().map(|e| e.gauss.len()).sum());
    for (element, e) in elems.iter().enumerate() {
        for (point, gp) in e.gauss.iter().enumerate() {
            let mut grad = [[0.0; 3]; 3];
            for (a, &node) in e.nodes.iter().enumerate() {
                for (i, row) in grad.iter_mut().enumerate() {
                    for (j, gij) in row.iter_mut().enumerate() {
                        *gij += velocities[node][i] * gp.dndx[a][j];
                    }
                }
            }
            out.push(CfdStressPoint {
                element,
                point,
                stress: [
                    2.0 * mu * grad[0][0],
                    2.0 * mu * grad[1][1],
                    2.0 * mu * grad[2][2],
                    mu * (grad[0][1] + grad[1][0]),
                    mu * (grad[0][2] + grad[2][0]),
                    mu * (grad[1][2] + grad[2][1]),
                ],
            });
        }
    }
    Ok(out)
}

/// Net volume outflow `∮ u . n dA` through the boundary of the mesh.
///
/// The divergence theorem is applied to the piecewise-linear velocity field,
/// so the value is the exact flux of the finite element field.  It is zero
/// for a mass-conserving solution; multiply by the density for a mass flow.
///
/// # Errors
///
/// Malformed mesh or a velocity array that does not match the nodes.
pub fn net_outflow(mesh: &CfdMesh, velocities: &[[f64; 3]]) -> Result<f64, CfdError> {
    if velocities.len() != mesh.coords.len() {
        return Err(CfdError::VelocityCount {
            expected: mesh.coords.len(),
            got: velocities.len(),
        });
    }
    let elems = element::build_all(mesh)?;
    let mut q = 0.0;
    for e in &elems {
        for gp in &e.gauss {
            for (a, &node) in e.nodes.iter().enumerate() {
                let u = velocities[node];
                q += gp.w * (gp.dndx[a][0] * u[0] + gp.dndx[a][1] * u[1] + gp.dndx[a][2] * u[2]);
            }
        }
    }
    Ok(q)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::ElementType;

    fn linear_fields(coords: &[[f64; 3]]) -> Vec<Vec<f64>> {
        let n = coords.len();
        vec![
            vec![1.0; n],
            coords.iter().map(|c| c[0]).collect(),
            coords.iter().map(|c| c[1]).collect(),
            coords.iter().map(|c| c[2]).collect(),
        ]
    }

    fn check_extrapolation(etype: ElementType, coords: Vec<[f64; 3]>, weights: &[Vec<f64>]) {
        let n = coords.len();
        let mesh = CfdMesh {
            etypes: vec![etype],
            connectivity: vec![(0..n).collect()],
            coords: coords.clone(),
            thickness: if n == 4 { vec![1.0] } else { Vec::new() },
        };
        let elem = element::build_element(&mesh, 0).unwrap();
        let fields = linear_fields(&coords);
        for field in fields {
            let gauss: Vec<f64> = elem
                .gauss
                .iter()
                .map(|gp| gp.n.iter().zip(&field).map(|(n, f)| n * f).sum())
                .collect();
            for a in 0..n {
                let value: f64 = gauss.iter().zip(&weights[a]).map(|(v, w)| v * w).sum();
                assert!(
                    (value - field[a]).abs() < 2e-4,
                    "extrapolation failed for node {a}: {value} vs {}",
                    field[a]
                );
            }
        }
    }

    #[test]
    fn hex8_extrapolation_is_exact_for_linear_fields() {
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
        let weights: Vec<Vec<f64>> = (0..8)
            .map(|a| (0..8).map(|g| A8_EXTRAPOLATION[g * 8 + a]).collect())
            .collect();
        check_extrapolation(ElementType::F3D8, coords, &weights);
    }

    #[test]
    fn quad4_extrapolation_is_exact_for_linear_fields() {
        let coords = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let weights: Vec<Vec<f64>> = A4_2D_EXTRAPOLATION.iter().map(|row| row.to_vec()).collect();
        check_extrapolation(ElementType::CPS4, coords, &weights);
    }
}
