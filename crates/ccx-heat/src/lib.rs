//! `ccx-heat` — heat-transfer analysis drivers for the CalculiX Rust port.
//!
//! This crate is the assembly/solve layer on top of [`ccx_thermal`]: it builds
//! the one-degree-of-freedom-per-node (temperature) system of a `*HEAT
//! TRANSFER` step, applies the temperature boundary conditions by elimination,
//! adds the `*CFLUX`/`*DFLUX`/`*FILM`/`*RADIATE` contributions, solves it and
//! recovers the nodal heat flux.
//!
//! Formulation
//! -----------
//! The governing equation is the one documented in `doc/CalculiX.tex`
//! (section "Heat transfer", equation for the energy balance):
//!
//! ```text
//! div(-kappa grad(T)) + rho c dT/dt = rho h
//! ```
//!
//! In weak form, with the heat-flux convention of [`ccx_thermal`]:
//!
//! ```text
//! C Tdot + K T = f_ext + f_rad(T)
//! K = K_cond + K_film,   f_ext = f_cflux + f_dflux + f_film_sink
//! ```
//!
//! * `K_cond` is [`ccx_thermal::conductivity_matrix`];
//! * `K_film` / `f_film_sink` are [`ccx_thermal::film_matrix`] and
//!   [`ccx_thermal::film_vector`], i.e. `q = h (T_ref - T)`;
//! * `f_cflux` is the nodal `*CFLUX` value applied directly to the node
//!   (`cflux.f`), positive into the body;
//! * `f_dflux` is the consistent vector of `*DFLUX`,
//!   [`ccx_thermal::flux_vector`], positive into the body (input-deck
//!   convention of `e_c3d_rhs_th.f`);
//! * `C` is [`ccx_thermal::capacity_matrix`], `rho c N_a N_b`.
//!
//! The driver options mirror `*HEAT TRANSFER` as read by `heattransfers.f`
//! (`STEADY STATE` vs. transient, `tinc`/`tper`, `theta`); the flux recovery
//! follows `resultstherm.f` (`qfx` from `thermmodel`) and `printoutnode.f`.
//!
//! # Steady state
//! `solve_steady` solves `K T = f_ext + f_rad(T)`.
//!
//! # Transient analysis
//! `solve_transient` uses the theta method of the original driver
//! (`*HEAT TRANSFER` time integration, `theta` from [`HeatOptions`]):
//!
//! ```text
//! C (T^{n+1} - T^n)/dt + K_cond (theta T^{n+1} + (1-theta) T^n)
//!     + K_film T^{n+1} = f_ext + f_rad(T^{n+1})
//! ```
//!
//! i.e. conduction is weighted by `theta`, while film and radiation are always
//! evaluated at the end of the increment (that is what CalculiX does with the
//! boundary loads of a heat-transfer increment). `theta = 1` is backward
//! Euler (the CalculiX default for transient heat transfer), `theta = 0.5` is
//! Crank–Nicolson. The steady solution is the `theta = 1` fixed point.
//!
//! # Radiation
//! Radiation is nonlinear and is solved with Newton iterations in
//! `solve_steady`, `solve_transient` and `solve_nonlinear`. The surface loses
//!
//! ```text
//! q_out = eps sigma ((T - t_abs_zero)^4 - (T_env - t_abs_zero)^4)
//! ```
//!
//! with `t_abs_zero` and `sigma` taken from the CalculiX physical constants
//! (`physcon(1) = -273.15`, `physcon(2) = 5.669e-8`; `e_c3d_th.f` lines
//! 757-761). Note that the deck stores *both* temperatures relative to the
//! absolute-zero constant, which is why the reference deck `oneel8ra`
//! (`T_env = -12`) radiates against a 261.15 K environment.
//!
//! [`ccx_thermal::radiation_vector`] takes a single scalar surface
//! temperature, so the radiation term is **lumped per face node** here: the
//! nodal area `A_a = integral(N_a) dA` is obtained from
//! [`ccx_thermal::flux_vector`] with unit flux and the flux is evaluated with
//! the temperature of node `a`. For a uniform face temperature — in
//! particular all the reference decks — this is exact; for a strongly
//! non-uniform face temperature it is a first-order lumping, documented as a
//! deviation. The resulting tangent `4 eps sigma (T_a - t_abs_zero)^3 A_a` is
//! diagonal, positive and therefore keeps the reduced matrix symmetric
//! positive definite.
//!
//! # Linear solver
//! The reduced system is solved with a dense, unpivoted `LDL^T`
//! factorisation. This is intentionally simple: it is `O(n^3)` in time and
//! `O(n^2)` in memory, so it is meant for the small/medium verification models
//! of this crate, not for large production meshes. A sparse solver belongs to
//! the integrator (`ccx-solver`); the assembly/solve split here keeps the
//! physics testable in isolation. Unpivoted `LDL^T` requires a symmetric
//! positive-definite reduced matrix, which holds for conduction + film +
//! capacity + the lumped radiation tangent whenever at least one temperature
//! is prescribed (or the transient capacity term is present). A zero pivot is
//! reported as [`HeatError::Singular`].
//!
//! # Flux recovery and reactions
//! Nodal heat fluxes are recovered from [`ccx_thermal::results`]
//! (`q = -k grad(T)`, `calcstressheatfluxfem.f`) and averaged over the
//! elements incident on each node. Reaction fluxes are computed at the
//! prescribed nodes as `K T - f` of the discrete system that was solved
//! (for radiation this converges to the physical residual, because the
//! tangent terms cancel); they are zero at the free nodes.
//!
//! Reference values reproduced by the test suite (`crates/ccx-heat/tests/`):
//!
//! * `oneel20df` — `*DFLUX S1, -100`: `T = -2`, `HFL = 100`;
//! * `oneel20cf` — `*CFLUX`: `T = -2.4`, `HFL = 120`;
//! * `oneel20fi` — `*FILM F1, -12, 10`: `T = -2`;
//! * `oneel8ra` — `*RADIATE R1, -12, 1`: `T = -0.9507386`,
//!   `HFL = 47.53693`.
//!
//! No `unsafe` code; all user-data problems are reported as [`HeatError`].
//! Temperatures are in the units of the model (the correlation with Kelvin is
//! made through [`ABSOLUTE_ZERO`]).

#![forbid(unsafe_code)]

use ccx_model::{ElementType, FaceLabel};
use ccx_thermal::{
    ThermalContext, ThermalError, capacity_matrix, conductivity_matrix, film_matrix, film_vector,
    flux_vector, results,
};

/// Absolute zero of the temperature scale, CalculiX `physcon(1)`.
///
/// Used only by the radiation model: `T_abs = T - ABSOLUTE_ZERO`.
pub const ABSOLUTE_ZERO: f64 = -273.15;

/// Stefan–Boltzmann constant, CalculiX `physcon(2)`.
///
/// The value is the one of `*PHYSICAL CONSTANTS,STEFAN BOLTZMANN=5.669E-8` in
/// the reference decks (`oneel8ra.inp`).
pub const STEFAN_BOLTZMANN: f64 = 5.669e-8;

// ---------------------------------------------------------------------------
// Public data types
// ---------------------------------------------------------------------------

/// Boundary condition of a single node.
///
/// The solver works with [`HeatModel::bcs`]; this record is the per-node form
/// used by the input layer (`*BOUNDARY, DOF 11`). `None` means "free".
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct HeatNode {
    /// Prescribed temperature, or `None` for an unknown temperature.
    pub temperature: Option<f64>,
}

/// Heat fluxes applied to the model.
///
/// * `nodal_flux` — `*CFLUX`: `(node, flux)`, positive heat **into** the body.
///   In CalculiX the concentrated flux is added directly to the right-hand
///   side (`cflux.f`).
/// * `face_flux` — `*DFLUX`: `(element, face, q)`, `q` positive into the body
///   (the input-deck convention of `e_c3d_rhs_th.f`, lines 447-452). The
///   consistent nodal vector is `q integral(N_a) dA`.
/// * `film` — `*FILM`: `(element, face, h, T_ref)`, `h >= 0`.
/// * `radiation` — `*RADIATE`: `(element, face, eps, T_env)`, `eps >= 0`.
///   Both temperatures are in the same scale as the model (see
///   [`ABSOLUTE_ZERO`]).
#[derive(Debug, Clone, Default)]
pub struct HeatLoads {
    /// `*CFLUX` entries, `(node, flux)`, positive into the body.
    pub nodal_flux: Vec<(usize, f64)>,
    /// `*DFLUX` entries, `(element, face, flux)`, positive into the body.
    pub face_flux: Vec<(usize, FaceLabel, f64)>,
    /// `*FILM` entries, `(element, face, h, T_ref)`.
    pub film: Vec<(usize, FaceLabel, f64, f64)>,
    /// `*RADIATE` entries, `(element, face, emissivity, T_env)`.
    pub radiation: Vec<(usize, FaceLabel, f64, f64)>,
}

/// Complete description of a heat-transfer model.
///
/// `connectivity[e]` holds the global (0-based) node indices of element `e` in
/// the CalculiX node order; `coords` holds all nodal coordinates. The material
/// vectors are either of length one (same value for every element) or of
/// length `etypes.len()` (one value per element); `conductivity` is mandatory,
/// while `density` and `specific_heat` are only needed for a transient
/// analysis. `thickness` may be empty (CalculiX default of 1.0) and is ignored
/// for solids.
#[derive(Debug, Clone, Default)]
pub struct HeatModel {
    /// Element type of every element.
    pub etypes: Vec<ElementType>,
    /// Global node indices of every element, in CalculiX order.
    pub connectivity: Vec<Vec<usize>>,
    /// Global node coordinates, indexed by node.
    pub coords: Vec<[f64; 3]>,
    /// Isotropic `*CONDUCTIVITY` per element.
    pub conductivity: Vec<f64>,
    /// `*DENSITY` per element (transient only).
    pub density: Vec<f64>,
    /// `*SPECIFIC HEAT` per element (transient only).
    pub specific_heat: Vec<f64>,
    /// Thickness of plane elements (ignored for solids).
    pub thickness: Vec<f64>,
    /// Prescribed temperatures, `(node, T)` (`*BOUNDARY, DOF 11`).
    pub bcs: Vec<(usize, f64)>,
    /// External heat fluxes.
    pub loads: HeatLoads,
    /// Initial nodal temperature (`*INITIAL CONDITIONS,TYPE=TEMPERATURE`).
    /// Empty means all zeros.
    pub initial_temperature: Vec<f64>,
}

/// Options of a heat-transfer solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatOptions {
    /// `true`: steady state (`*HEAT TRANSFER, STEADY STATE`); `false`:
    /// transient (`*HEAT TRANSFER`).
    pub steady: bool,
    /// Time increment of a transient analysis.
    pub dt: f64,
    /// Number of time increments of a transient analysis.
    pub steps: usize,
    /// Theta of the time integration: 1 = backward Euler, 0.5 = Crank–Nicolson.
    pub theta: f64,
    /// Relative residual tolerance of the Newton iterations.
    pub tol: f64,
    /// Maximum number of Newton iterations per increment.
    pub max_iter: usize,
}

impl Default for HeatOptions {
    fn default() -> Self {
        Self {
            steady: true,
            dt: 1.0,
            steps: 1,
            theta: 1.0,
            tol: 1e-8,
            max_iter: 50,
        }
    }
}

/// Result of a heat-transfer solution.
#[derive(Debug, Clone)]
pub struct HeatResult {
    /// Nodal temperatures, indexed by node.
    pub temperatures: Vec<f64>,
    /// Nodal heat fluxes `q = -k grad(T)`, averaged over the incident
    /// elements, indexed by node.
    pub fluxes: Vec<[f64; 3]>,
    /// Reaction flux `K T - f` at the prescribed nodes (zero elsewhere).
    pub reactions: Vec<f64>,
    /// Number of Newton iterations used for this result (`0` for the initial
    /// state of a transient analysis).
    pub iterations: usize,
    /// Time of the result: `0` for a steady state and `step * dt` for a
    /// transient increment.
    pub time: f64,
    /// Whether the Newton iterations converged.
    pub converged: bool,
}

/// Errors of the heat-transfer driver.
#[derive(Debug, thiserror::Error)]
pub enum HeatError {
    /// An error of the element routines of `ccx-thermal`.
    #[error("element {element}: {source}")]
    Thermal {
        /// Index of the offending element.
        element: usize,
        /// Underlying element error.
        #[source]
        source: ThermalError,
    },
    /// A vector of the model has the wrong length.
    #[error("{context} has {got} entries, expected {expected}")]
    Dimension {
        /// Name of the offending field.
        context: &'static str,
        /// Expected length.
        expected: usize,
        /// Actual length.
        got: usize,
    },
    /// A node index is outside the mesh.
    #[error("node {node} is out of range (mesh has {nodes} nodes)")]
    NodeOutOfRange {
        /// Offending node index.
        node: usize,
        /// Number of nodes in the mesh.
        nodes: usize,
    },
    /// An element index is outside the mesh.
    #[error("element {element} is out of range (mesh has {elements} elements)")]
    ElementOutOfRange {
        /// Offending element index.
        element: usize,
        /// Number of elements in the mesh.
        elements: usize,
    },
    /// The connectivity of an element does not match its type.
    #[error("element {element} of type {etype:?} expects {expected} nodes, got {got}")]
    ElementNodes {
        /// Element index.
        element: usize,
        /// Element type.
        etype: ElementType,
        /// Number of nodes of the type.
        expected: usize,
        /// Number of nodes in the connectivity.
        got: usize,
    },
    /// The model has no nodes.
    #[error("the model has no nodes")]
    EmptyModel,
    /// A required material/geometry vector is missing.
    #[error("missing {name}: the model needs one value per element")]
    MissingProperty {
        /// Name of the missing property.
        name: &'static str,
    },
    /// A material/geometry value is not finite.
    #[error("invalid {name} for element {element}: {value}")]
    InvalidProperty {
        /// Element index.
        element: usize,
        /// Name of the property.
        name: &'static str,
        /// Offending value.
        value: f64,
    },
    /// Two different temperatures are prescribed at the same node.
    #[error("incompatible temperature boundary conditions at node {node}: {first} and {second}")]
    IncompatibleBc {
        /// Node index.
        node: usize,
        /// First prescribed value.
        first: f64,
        /// Second prescribed value.
        second: f64,
    },
    /// A prescribed/initial temperature is not finite.
    #[error("invalid temperature {value} at node {node}")]
    InvalidTemperature {
        /// Node index.
        node: usize,
        /// Offending value.
        value: f64,
    },
    /// The reduced matrix has a zero pivot.
    #[error(
        "singular heat-transfer matrix: zero pivot {pivot:.3e} at node {node}; \
         check that every free node is connected to an element and that at \
         least one temperature is prescribed"
    )]
    Singular {
        /// Global node of the zero pivot.
        node: usize,
        /// Value of the pivot.
        pivot: f64,
    },
    /// The Newton iterations did not converge.
    #[error(
        "Newton iteration did not converge after {iterations} iterations \
         (residual {residual:.3e}, tolerance {tol:.3e})"
    )]
    NonConverged {
        /// Number of iterations performed.
        iterations: usize,
        /// Residual norm reached.
        residual: f64,
        /// Requested relative tolerance.
        tol: f64,
    },
    /// An option value is invalid.
    #[error("invalid option {name}: {value}")]
    InvalidOption {
        /// Name of the option.
        name: &'static str,
        /// Offending value.
        value: f64,
    },
}

// ---------------------------------------------------------------------------
// Public driver
// ---------------------------------------------------------------------------

/// Solve a steady-state heat-transfer problem.
///
/// Solves `K T = f_ext + f_rad(T)` with the boundary conditions applied by
/// elimination and Newton iterations for radiation. The `steady`, `dt`,
/// `steps` and `theta` fields of `opts` are ignored; `tol` and `max_iter` are
/// used by the Newton loop. The returned `time` is `0`.
pub fn solve_steady(model: &HeatModel, opts: &HeatOptions) -> Result<HeatResult, HeatError> {
    validate_options(opts, false)?;
    validate_model(model, false)?;
    let system = assemble(model, false)?;
    let bcs = BoundaryConditions::new(model, system.n)?;
    let t0 = initial_temperatures(model, system.n)?;
    let (temperatures, iterations, reactions) = newton_step(&system, opts, &bcs, &t0, None, 0.0)?;
    let fluxes = nodal_fluxes(model, &temperatures)?;
    Ok(HeatResult {
        temperatures,
        fluxes,
        reactions,
        iterations,
        time: 0.0,
        converged: true,
    })
}

/// Solve a transient heat-transfer problem with the theta method.
///
/// Returns `steps + 1` results: the initial state at `time = 0` followed by one
/// result per increment (`time = step * dt`). Film and radiation are always
/// implicit; conduction is weighted by `opts.theta`.
///
/// The first state has `iterations = 0`, zero reactions and the fluxes of the
/// initial temperature field.
pub fn solve_transient(
    model: &HeatModel,
    opts: &HeatOptions,
) -> Result<Vec<HeatResult>, HeatError> {
    validate_options(opts, true)?;
    validate_model(model, true)?;
    let system = assemble(model, true)?;
    let bcs = BoundaryConditions::new(model, system.n)?;
    let mut temperatures = initial_temperatures(model, system.n)?;
    let initial_fluxes = nodal_fluxes(model, &temperatures)?;
    let mut history = Vec::with_capacity(opts.steps + 1);
    history.push(HeatResult {
        temperatures: temperatures.clone(),
        fluxes: initial_fluxes,
        reactions: vec![0.0; system.n],
        iterations: 0,
        time: 0.0,
        converged: true,
    });
    for step in 1..=opts.steps {
        let time = step as f64 * opts.dt;
        let (next, iterations, reactions) = newton_step(
            &system,
            opts,
            &bcs,
            &temperatures,
            Some(&temperatures),
            opts.dt,
        )?;
        temperatures = next;
        let fluxes = nodal_fluxes(model, &temperatures)?;
        history.push(HeatResult {
            temperatures: temperatures.clone(),
            fluxes,
            reactions,
            iterations,
            time,
            converged: true,
        });
    }
    Ok(history)
}

/// Solve a heat-transfer problem including radiation.
///
/// This is the explicit nonlinear entry point. For `opts.steady` it is
/// [`solve_steady`]; otherwise it runs [`solve_transient`] and returns its last
/// state. Radiation is also handled by the other two functions, so this is a
/// convenience alias with the same numerics.
pub fn solve_nonlinear(model: &HeatModel, opts: &HeatOptions) -> Result<HeatResult, HeatError> {
    if opts.steady {
        solve_steady(model, opts)
    } else {
        let mut history = solve_transient(model, opts)?;
        history.pop().ok_or(HeatError::EmptyModel)
    }
}

// ---------------------------------------------------------------------------
// Validation
// ---------------------------------------------------------------------------

fn validate_options(opts: &HeatOptions, transient: bool) -> Result<(), HeatError> {
    if !opts.tol.is_finite() || opts.tol <= 0.0 {
        return Err(HeatError::InvalidOption {
            name: "tol",
            value: opts.tol,
        });
    }
    if opts.max_iter == 0 {
        return Err(HeatError::InvalidOption {
            name: "max_iter",
            value: 0.0,
        });
    }
    if !opts.theta.is_finite() || !(0.0..=1.0).contains(&opts.theta) {
        return Err(HeatError::InvalidOption {
            name: "theta",
            value: opts.theta,
        });
    }
    if transient {
        if !opts.dt.is_finite() || opts.dt <= 0.0 {
            return Err(HeatError::InvalidOption {
                name: "dt",
                value: opts.dt,
            });
        }
        if opts.steps == 0 {
            return Err(HeatError::InvalidOption {
                name: "steps",
                value: 0.0,
            });
        }
    }
    Ok(())
}

fn validate_model(model: &HeatModel, capacity: bool) -> Result<(), HeatError> {
    let n = model.coords.len();
    if n == 0 {
        return Err(HeatError::EmptyModel);
    }
    let ne = model.etypes.len();
    if model.connectivity.len() != ne {
        return Err(HeatError::Dimension {
            context: "connectivity",
            expected: ne,
            got: model.connectivity.len(),
        });
    }
    for (e, etype) in model.etypes.iter().enumerate() {
        let expected = etype.nodes();
        let conn = &model.connectivity[e];
        if conn.len() != expected {
            return Err(HeatError::ElementNodes {
                element: e,
                etype: etype.clone(),
                expected,
                got: conn.len(),
            });
        }
        for &node in conn {
            if node >= n {
                return Err(HeatError::NodeOutOfRange { node, nodes: n });
            }
        }
    }
    if model.conductivity.is_empty() {
        return Err(HeatError::MissingProperty {
            name: "conductivity",
        });
    }
    validate_property_len(&model.conductivity, ne, "conductivity")?;
    validate_property_len(&model.thickness, ne, "thickness")?;
    if capacity {
        if model.density.is_empty() {
            return Err(HeatError::MissingProperty { name: "density" });
        }
        if model.specific_heat.is_empty() {
            return Err(HeatError::MissingProperty {
                name: "specific heat",
            });
        }
        validate_property_len(&model.density, ne, "density")?;
        validate_property_len(&model.specific_heat, ne, "specific heat")?;
    }
    if !model.initial_temperature.is_empty() && model.initial_temperature.len() != n {
        return Err(HeatError::Dimension {
            context: "initial_temperature",
            expected: n,
            got: model.initial_temperature.len(),
        });
    }
    for (node, &value) in model.initial_temperature.iter().enumerate() {
        if !value.is_finite() {
            return Err(HeatError::InvalidTemperature { node, value });
        }
    }
    for &(node, value) in &model.bcs {
        if node >= n {
            return Err(HeatError::NodeOutOfRange { node, nodes: n });
        }
        if !value.is_finite() {
            return Err(HeatError::InvalidTemperature { node, value });
        }
    }
    for &(node, flux) in &model.loads.nodal_flux {
        if node >= n {
            return Err(HeatError::NodeOutOfRange { node, nodes: n });
        }
        if !flux.is_finite() {
            return Err(HeatError::InvalidProperty {
                element: 0,
                name: "nodal flux",
                value: flux,
            });
        }
    }
    for &(element, _face, flux) in &model.loads.face_flux {
        check_element(element, ne)?;
        if !flux.is_finite() {
            return Err(HeatError::InvalidProperty {
                element,
                name: "surface flux",
                value: flux,
            });
        }
    }
    for &(element, _face, h, t_ref) in &model.loads.film {
        check_element(element, ne)?;
        if !h.is_finite() || h < 0.0 {
            return Err(HeatError::InvalidProperty {
                element,
                name: "film coefficient",
                value: h,
            });
        }
        if !t_ref.is_finite() {
            return Err(HeatError::InvalidProperty {
                element,
                name: "film sink temperature",
                value: t_ref,
            });
        }
    }
    for &(element, _face, emissivity, t_env) in &model.loads.radiation {
        check_element(element, ne)?;
        if !emissivity.is_finite() || emissivity < 0.0 {
            return Err(HeatError::InvalidProperty {
                element,
                name: "emissivity",
                value: emissivity,
            });
        }
        if !t_env.is_finite() {
            return Err(HeatError::InvalidProperty {
                element,
                name: "radiation environment temperature",
                value: t_env,
            });
        }
    }
    Ok(())
}

fn validate_property_len(
    values: &[f64],
    elements: usize,
    context: &'static str,
) -> Result<(), HeatError> {
    if values.is_empty() || values.len() == 1 || values.len() == elements {
        Ok(())
    } else {
        Err(HeatError::Dimension {
            context,
            expected: elements,
            got: values.len(),
        })
    }
}

fn check_element(element: usize, elements: usize) -> Result<(), HeatError> {
    if element < elements {
        Ok(())
    } else {
        Err(HeatError::ElementOutOfRange { element, elements })
    }
}

fn initial_temperatures(model: &HeatModel, n: usize) -> Result<Vec<f64>, HeatError> {
    if model.initial_temperature.is_empty() {
        Ok(vec![0.0; n])
    } else {
        Ok(model.initial_temperature.clone())
    }
}

/// Value of a per-element property, accepting either a single value or one
/// entry per element. `default` is used for an empty slice when allowed.
fn property(
    values: &[f64],
    element: usize,
    elements: usize,
    name: &'static str,
    default: Option<f64>,
) -> Result<f64, HeatError> {
    let value = match values.len() {
        0 => match default {
            Some(value) => value,
            None => return Err(HeatError::MissingProperty { name }),
        },
        1 => values[0],
        len if len == elements => values[element],
        len => {
            return Err(HeatError::Dimension {
                context: name,
                expected: elements,
                got: len,
            });
        }
    };
    if !value.is_finite() {
        return Err(HeatError::InvalidProperty {
            element,
            name,
            value,
        });
    }
    Ok(value)
}

// ---------------------------------------------------------------------------
// Assembly
// ---------------------------------------------------------------------------

struct RadiationSurface {
    /// `(global node, nodal area)` pairs of the radiating face.
    nodes: Vec<(usize, f64)>,
    emissivity: f64,
    environment: f64,
}

struct System {
    n: usize,
    /// Conduction matrix (only `K_cond`).
    conduction: Vec<f64>,
    /// Film (convection) matrix.
    film: Vec<f64>,
    /// Capacity matrix (zero for a steady analysis).
    capacity: Vec<f64>,
    /// External nodal loads: `*CFLUX` + consistent `*DFLUX` + film sink.
    load: Vec<f64>,
    /// Radiating faces with their nodal areas.
    radiation: Vec<RadiationSurface>,
}

/// Node coordinates, global connectivity and material data of one element.
type ElementGeometry = (Vec<[f64; 3]>, Vec<usize>, f64, f64);

/// Node coordinates, global connectivity and material data of one element.
///
/// The coordinates are returned by value so that the caller keeps them alive
/// while the [`ThermalContext`] borrows them; this avoids any unsafe lifetime
/// extension.
fn element_geometry(model: &HeatModel, element: usize) -> Result<ElementGeometry, HeatError> {
    let ne = model.etypes.len();
    check_element(element, ne)?;
    let conn = &model.connectivity[element];
    let coords = conn.iter().map(|&node| model.coords[node]).collect();
    let conductivity = property(&model.conductivity, element, ne, "conductivity", None)?;
    let thickness = property(&model.thickness, element, ne, "thickness", Some(1.0))?;
    Ok((coords, conn.clone(), conductivity, thickness))
}

fn assemble(model: &HeatModel, with_capacity: bool) -> Result<System, HeatError> {
    let n = model.coords.len();
    let ne = model.etypes.len();
    let mut system = System {
        n,
        conduction: vec![0.0; n * n],
        film: vec![0.0; n * n],
        capacity: vec![0.0; n * n],
        load: vec![0.0; n],
        radiation: Vec::new(),
    };

    for e in 0..ne {
        let (coords, conn, conductivity, thickness) = element_geometry(model, e)?;
        let ctx = ThermalContext::new(model.etypes[e].clone(), &coords, conductivity, thickness);
        let k = conductivity_matrix(&ctx)
            .map_err(|source| HeatError::Thermal { element: e, source })?;
        add_local(&mut system.conduction, n, &conn, &k, 1.0);
        if with_capacity {
            let density = property(&model.density, e, ne, "density", None)?;
            let specific_heat = property(&model.specific_heat, e, ne, "specific heat", None)?;
            let c = capacity_matrix(&ctx, density, specific_heat)
                .map_err(|source| HeatError::Thermal { element: e, source })?;
            add_local(&mut system.capacity, n, &conn, &c, 1.0);
        }
    }

    for &(node, flux) in &model.loads.nodal_flux {
        system.load[node] += flux;
    }

    for &(element, face, flux) in &model.loads.face_flux {
        let (coords, conn, conductivity, thickness) = element_geometry(model, element)?;
        let ctx = ThermalContext::new(
            model.etypes[element].clone(),
            &coords,
            conductivity,
            thickness,
        );
        let f = flux_vector(&ctx, face, flux)
            .map_err(|source| HeatError::Thermal { element, source })?;
        for (a, &node) in conn.iter().enumerate() {
            system.load[node] += f[a];
        }
    }

    for &(element, face, h, t_ref) in &model.loads.film {
        let (coords, conn, conductivity, thickness) = element_geometry(model, element)?;
        let ctx = ThermalContext::new(
            model.etypes[element].clone(),
            &coords,
            conductivity,
            thickness,
        );
        let matrix =
            film_matrix(&ctx, face, h).map_err(|source| HeatError::Thermal { element, source })?;
        add_local(&mut system.film, n, &conn, &matrix, 1.0);
        let vector = film_vector(&ctx, face, h, t_ref)
            .map_err(|source| HeatError::Thermal { element, source })?;
        for (a, &node) in conn.iter().enumerate() {
            system.load[node] += vector[a];
        }
    }

    for &(element, face, emissivity, environment) in &model.loads.radiation {
        let (coords, conn, conductivity, thickness) = element_geometry(model, element)?;
        let ctx = ThermalContext::new(
            model.etypes[element].clone(),
            &coords,
            conductivity,
            thickness,
        );
        // Unit flux: the consistent vector is `integral(N_a) dA`, i.e. the
        // nodal areas used by the lumped radiation model.
        let areas = flux_vector(&ctx, face, 1.0)
            .map_err(|source| HeatError::Thermal { element, source })?;
        let nodes = conn
            .iter()
            .enumerate()
            .filter_map(|(a, &node)| {
                if areas[a] != 0.0 {
                    Some((node, areas[a]))
                } else {
                    None
                }
            })
            .collect();
        system.radiation.push(RadiationSurface {
            nodes,
            emissivity,
            environment,
        });
    }

    Ok(system)
}

/// Add a local element matrix to a global dense matrix.
fn add_local(global: &mut [f64], n: usize, conn: &[usize], local: &[f64], scale: f64) {
    let count = conn.len();
    for a in 0..count {
        let row = conn[a] * n;
        for b in 0..count {
            global[row + conn[b]] += scale * local[a * count + b];
        }
    }
}

/// `out += scale * matrix * x` for a dense row-major matrix.
fn matrix_vector_add(matrix: &[f64], x: &[f64], scale: f64, out: &mut [f64]) {
    let n = x.len();
    for (i, o) in out.iter_mut().enumerate() {
        let row = &matrix[i * n..(i + 1) * n];
        let mut sum = 0.0;
        for (a, b) in row.iter().zip(x.iter()) {
            sum += a * b;
        }
        *o += scale * sum;
    }
}

/// Radiative load `f_a = A_a eps sigma (T_env_abs^4 - T_a_abs^4)` into the body.
fn radiation_load(surfaces: &[RadiationSurface], temperatures: &[f64]) -> Vec<f64> {
    let mut load = vec![0.0; temperatures.len()];
    add_radiation_load(surfaces, temperatures, &mut load);
    load
}

fn add_radiation_load(surfaces: &[RadiationSurface], temperatures: &[f64], load: &mut [f64]) {
    for surface in surfaces {
        let environment = surface.environment - ABSOLUTE_ZERO;
        let env4 = environment.powi(4);
        for &(node, area) in &surface.nodes {
            let absolute = temperatures[node] - ABSOLUTE_ZERO;
            load[node] += area * surface.emissivity * STEFAN_BOLTZMANN * (env4 - absolute.powi(4));
        }
    }
}

/// Diagonal radiation tangent `4 A_a eps sigma (T_a - t_abs_zero)^3`.
///
/// This is `-d f_rad/dT_a`, added to the left-hand side by the Newton update
/// `(K + K_rad) T_new = f + f_rad(T) + K_rad T`.
fn radiation_tangent(surfaces: &[RadiationSurface], temperatures: &[f64], n: usize) -> Vec<f64> {
    let mut tangent = vec![0.0; n];
    for surface in surfaces {
        let factor = 4.0 * surface.emissivity * STEFAN_BOLTZMANN;
        for &(node, area) in &surface.nodes {
            let absolute = temperatures[node] - ABSOLUTE_ZERO;
            tangent[node] += factor * area * absolute.powi(3);
        }
    }
    tangent
}

// ---------------------------------------------------------------------------
// Boundary conditions
// ---------------------------------------------------------------------------

struct BoundaryConditions {
    prescribed: Vec<Option<f64>>,
    free: Vec<usize>,
}

impl BoundaryConditions {
    fn new(model: &HeatModel, n: usize) -> Result<Self, HeatError> {
        let mut prescribed = vec![None; n];
        for &(node, value) in &model.bcs {
            match prescribed[node] {
                Some(previous) if previous != value => {
                    return Err(HeatError::IncompatibleBc {
                        node,
                        first: previous,
                        second: value,
                    });
                }
                _ => prescribed[node] = Some(value),
            }
        }
        let mut free = Vec::new();
        for (node, value) in prescribed.iter().enumerate() {
            if value.is_none() {
                free.push(node);
            }
        }
        Ok(Self { prescribed, free })
    }

    fn apply(&self, temperatures: &mut [f64]) {
        for (node, value) in self.prescribed.iter().enumerate() {
            if let Some(value) = value {
                temperatures[node] = *value;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Newton / theta-method step
// ---------------------------------------------------------------------------

fn newton_step(
    system: &System,
    opts: &HeatOptions,
    bcs: &BoundaryConditions,
    start: &[f64],
    previous: Option<&[f64]>,
    dt: f64,
) -> Result<(Vec<f64>, usize, Vec<f64>), HeatError> {
    let n = system.n;
    let transient = previous.is_some();

    // Constant part of the discrete operator and of the right-hand side.
    let mut a0 = vec![0.0; n * n];
    for i in 0..n * n {
        a0[i] = system.film[i]
            + if transient {
                opts.theta * system.conduction[i] + system.capacity[i] / dt
            } else {
                system.conduction[i]
            };
    }
    let mut b0 = system.load.clone();
    if let Some(previous) = previous {
        matrix_vector_add(&system.capacity, previous, 1.0 / dt, &mut b0);
        matrix_vector_add(&system.conduction, previous, -(1.0 - opts.theta), &mut b0);
    }

    let mut temperatures = start.to_vec();
    bcs.apply(&mut temperatures);

    let mut iterations = 0;
    let mut last_residual = f64::INFINITY;
    let mut converged = bcs.free.is_empty();

    for _ in 0..opts.max_iter {
        iterations += 1;
        let tangent = radiation_tangent(&system.radiation, &temperatures, n);
        let rad = radiation_load(&system.radiation, &temperatures);

        // Newton linearisation around the current temperature:
        // (A0 + K_rad) T_new = b0 + f_rad(T) + K_rad T.
        let mut matrix = a0.clone();
        let mut rhs = b0.clone();
        for i in 0..n {
            matrix[i * n + i] += tangent[i];
            rhs[i] += rad[i] + tangent[i] * temperatures[i];
        }

        // Elimination of the prescribed temperatures.
        for &node in &bcs.free {
            let row = node * n;
            for (fixed, value) in bcs.prescribed.iter().enumerate() {
                if let Some(value) = value {
                    rhs[node] -= matrix[row + fixed] * value;
                }
            }
        }

        if bcs.free.is_empty() {
            converged = true;
            last_residual = 0.0;
            break;
        }

        let nf = bcs.free.len();
        let mut reduced = vec![0.0; nf * nf];
        let mut reduced_rhs = vec![0.0; nf];
        for (ii, &i) in bcs.free.iter().enumerate() {
            reduced_rhs[ii] = rhs[i];
            for (jj, &j) in bcs.free.iter().enumerate() {
                reduced[ii * nf + jj] = matrix[i * n + j];
            }
        }
        let solution = dense_ldl_solve(&reduced, nf, &reduced_rhs).map_err(|(row, pivot)| {
            HeatError::Singular {
                node: bcs.free[row],
                pivot,
            }
        })?;
        for (ii, &node) in bcs.free.iter().enumerate() {
            temperatures[node] = solution[ii];
        }

        // Physical/discrete residual at the new temperatures. The tangent
        // terms cancel, so this is `A0 T - b0 - f_rad(T)`.
        let rad = radiation_load(&system.radiation, &temperatures);
        let mut residual = vec![0.0; n];
        matrix_vector_add(&a0, &temperatures, 1.0, &mut residual);
        for i in 0..n {
            residual[i] -= b0[i] + rad[i];
        }
        let mut max_residual: f64 = 0.0;
        for &node in &bcs.free {
            max_residual = max_residual.max(residual[node].abs());
        }
        let mut scale: f64 = 1.0;
        for value in &b0 {
            scale = scale.max(value.abs());
        }
        for value in &rad {
            scale = scale.max(value.abs());
        }
        last_residual = max_residual / scale;
        if last_residual <= opts.tol {
            converged = true;
            break;
        }
    }

    if !converged {
        return Err(HeatError::NonConverged {
            iterations,
            residual: last_residual,
            tol: opts.tol,
        });
    }

    // Reaction flux at the prescribed nodes: residual of the discrete system.
    let rad = radiation_load(&system.radiation, &temperatures);
    let mut reactions = vec![0.0; n];
    matrix_vector_add(&a0, &temperatures, 1.0, &mut reactions);
    for i in 0..n {
        reactions[i] -= b0[i] + rad[i];
    }
    for (node, value) in reactions.iter_mut().enumerate() {
        if bcs.prescribed[node].is_none() {
            *value = 0.0;
        }
    }
    Ok((temperatures, iterations, reactions))
}

// ---------------------------------------------------------------------------
// Flux recovery
// ---------------------------------------------------------------------------

/// Nodal heat flux, averaged over the elements incident on each node.
fn nodal_fluxes(model: &HeatModel, temperatures: &[f64]) -> Result<Vec<[f64; 3]>, HeatError> {
    let n = model.coords.len();
    let mut sum = vec![[0.0; 3]; n];
    let mut count = vec![0usize; n];
    for element in 0..model.etypes.len() {
        let (coords, conn, conductivity, thickness) = element_geometry(model, element)?;
        let ctx = ThermalContext::new(
            model.etypes[element].clone(),
            &coords,
            conductivity,
            thickness,
        );
        let local: Vec<f64> = conn.iter().map(|&node| temperatures[node]).collect();
        let points =
            results(&ctx, &local).map_err(|source| HeatError::Thermal { element, source })?;
        if points.is_empty() {
            continue;
        }
        let mut mean = [0.0; 3];
        for point in &points {
            for i in 0..3 {
                mean[i] += point.flux[i];
            }
        }
        let scale = 1.0 / points.len() as f64;
        for value in &mut mean {
            *value *= scale;
        }
        for &node in &conn {
            for i in 0..3 {
                sum[node][i] += mean[i];
            }
            count[node] += 1;
        }
    }
    for (node, &hits) in count.iter().enumerate() {
        if hits > 0 {
            let scale = 1.0 / hits as f64;
            for value in &mut sum[node] {
                *value *= scale;
            }
        }
    }
    Ok(sum)
}

// ---------------------------------------------------------------------------
// Dense LDL^T
// ---------------------------------------------------------------------------

/// Solve a symmetric matrix with an unpivoted `LDL^T` factorisation.
///
/// Returns the solution, or `(row, pivot)` when a zero (or non-finite) pivot is
/// found. See the crate documentation for the `O(n^3)`/`O(n^2)` limitation.
fn dense_ldl_solve(matrix: &[f64], n: usize, rhs: &[f64]) -> Result<Vec<f64>, (usize, f64)> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut l = matrix.to_vec();
    let mut d = vec![0.0; n];
    let mut max_diagonal: f64 = 0.0;
    for i in 0..n {
        max_diagonal = max_diagonal.max(matrix[i * n + i].abs());
    }
    let threshold = max_diagonal * 1e-12;

    for j in 0..n {
        let mut pivot = l[j * n + j];
        for k in 0..j {
            let value = l[j * n + k];
            pivot -= value * value * d[k];
        }
        if !pivot.is_finite() || pivot.abs() <= threshold {
            return Err((j, pivot));
        }
        d[j] = pivot;
        l[j * n + j] = 1.0;
        for i in (j + 1)..n {
            let mut value = l[i * n + j];
            for k in 0..j {
                value -= l[i * n + k] * l[j * n + k] * d[k];
            }
            l[i * n + j] = value / pivot;
        }
    }

    // Forward substitution: L y = b.
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut value = rhs[i];
        for k in 0..i {
            value -= l[i * n + k] * y[k];
        }
        y[i] = value;
    }
    // Diagonal: D z = y.
    for i in 0..n {
        y[i] /= d[i];
    }
    // Back substitution: L^T x = z.
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut value = y[i];
        for k in (i + 1)..n {
            value -= l[k * n + i] * x[k];
        }
        x[i] = value;
    }
    Ok(x)
}
