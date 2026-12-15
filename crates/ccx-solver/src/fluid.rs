//! One-dimensional fluid networks (`D` elements) and incompressible CFD
//! (`F3D8`/`F3D8R`/`F3D4`/`F3D6`).
//!
//! # Network model
//!
//! CalculiX stores the network solution in `vold(0..mi(2), node)`
//! (`calcheatnet.f`):
//!
//! * end (corner) nodes: `0 = total temperature`, `2 = total pressure`
//!   (`2 = static pressure` for liquids, `2 = fluid depth` for channels);
//! * middle nodes: `1 = element mass flow` (positive from local node 1 to
//!   local node 3).
//!
//! The parser maps the deck's dof numbers to this crate's 0-based dofs as
//! `0/11 -> 10` (temperature), `8 -> 3` (CFD pressure) and `n -> n-1`
//! otherwise, so a `D`-element deck uses
//!
//! * dof `0` = mass flow (`*BOUNDARY, MASS FLOW`, `node, 1, 1, value`),
//! * dof `1` = pressure (`node, 2, 2, value`),
//! * dof `10` = temperature (`node, 0, 0, value`).
//!
//! Instead of the fully coupled network Newton system of `initialnet.f` /
//! `mafillnet.f` / `resultnet.f` (which also solves the energy equation and
//! the geometry equations), this module solves the **isothermal pressure /
//! mass-flow problem** with the element laws of `liquidpipe.f`,
//! `orifice.f`, `gaspipe_fanno.f` and `ccx-fluid`'s Fanno implementation.
//! Gas temperatures require special care: `mafillnet.f` evaluates `cp`, the
//! viscosity and the friction factor at the mean **static** temperature
//! `(Ts1+Ts2)/2`, so the gas element law iterates the static temperature
//! together with the flow (`gas_element_state`).  Isothermal pipes use the
//! upstream total temperature; the downstream total temperature is
//! `Ts(1+beta M2^2)` and is written back when it is not fixed by a
//! `*BOUNDARY`.  `*NETWORK MPC, TYPE=QUADRATIC` is applied as an extra
//! pressure equation.  The unsteady `*HEAT TRANSFER` network stepping and
//! the free-surface channel solver of `initialchannel.f`/
//! `straightchannel.f` are handled elsewhere in this module.
//!
//! Sign conventions: an element flow is positive from local node 1 (first
//! connectivity entry) to local node 3 (third entry), exactly as in
//! `networkforc.f`.  The residual of a free corner node is its net mass
//! outflow; it is zero at convergence.
//!
//! # Output
//!
//! `networkextrapolate.f` assigns to every corner node the sum of the
//! incident element flows that enter it; middle nodes keep the element flow.
//! The `.dat` blocks of `printout.f` therefore see, per node,
//! `[mass flow, pressure/depth, temperature]` in the two "displacement"
//! slots, plus the dedicated `MF`/`PN`/`NT` blocks.
//!
//! # CFD
//!
//! `F3D8*` elements are mapped to [`ccx_cfd::CfdMesh`]; velocity, pressure
//! and temperature `*BOUNDARY` entries become [`ccx_cfd::CfdBc`].
//! `*EQUATION` constraints of the periodic Couette deck are resolved by a
//! fixed-point update of the dependent node velocities (the CFD API exposes
//! only Dirichlet data).  The energy equation is not solved by `ccx-cfd`, so
//! the reported `TSF` temperature is the prescribed/initial one; viscous
//! heating is a documented limitation.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use ccx_model::{
    Boundary, Element, MISSING_NODE, Model, NodalResults, Procedure, Section, Step, StepResult,
};

use crate::SolveError;

// ---------------------------------------------------------------------------
// Deck data not carried by `ccx-model` yet
// ---------------------------------------------------------------------------

/// One `*FLUID CONSTANTS` data row.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FluidConstantRow {
    /// Specific heat at constant pressure.
    pub specific_heat: f64,
    /// Dynamic viscosity.
    pub viscosity: f64,
    /// Temperature of the row (last column; `0` when the deck omits it).
    pub temperature: f64,
}

/// Fluid material data read from the deck.
#[derive(Debug, Clone, Default)]
pub struct FluidMaterial {
    /// `*FLUID CONSTANTS` rows (temperature-dependent `cp`, `mu`).
    pub constants: Vec<FluidConstantRow>,
    /// `*SPECIFIC GAS CONSTANT`.
    pub gas_constant: Option<f64>,
    /// `*DENSITY` rows `(density, temperature)` for oil/liquid side data.
    pub density: Vec<(f64, f64)>,
}

/// Fluid data that `ccx-model` does not store yet.
///
/// `ccx-input` currently ignores `*FLUID CONSTANTS`, `*SPECIFIC GAS CONSTANT`,
/// `*INITIAL CONDITIONS, TYPE=TOTAL PRESSURE` and the unknown `*CFD` keyword.
/// Until the model carries them, this scanner reads the raw deck.  It is
/// deliberately tiny (no dependency, no external crate) and only understands
/// these keywords.
#[derive(Debug, Clone, Default)]
pub struct FluidDeck {
    /// Material name (upper case) -> fluid constants.
    pub materials: BTreeMap<String, FluidMaterial>,
    /// `*INITIAL CONDITIONS, TYPE=TOTAL PRESSURE`: node id or set name, value.
    pub initial_total_pressure: Vec<(String, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=PRESSURE`: node id or set name, value.
    pub initial_pressure: Vec<(String, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=MASSFLOW`: middle-node id or set name and
    /// the starting mass flow (`initialnet.f`).
    pub initial_mass_flow: Vec<(String, f64)>,
    /// `*PHYSICAL CONSTANTS, ABSOLUTE ZERO=`.
    pub absolute_zero: Option<f64>,
    /// `*CFD, TURBULENCE MODEL=...` (normalised, upper case).
    pub turbulence_model: Option<String>,
    /// `*VALUES AT INFINITY` (`T_inf, U_inf, p_inf, rho_inf, L`).
    pub values_at_infinity: Option<[f64; 5]>,
    /// `true` when the deck contains a `*CFD` card.
    pub cfd: bool,
    /// `*CFD, COMPRESSIBLE` (outside the incompressible solver).
    pub cfd_compressible: bool,
    /// `*CFD, SHALLOW WATER` (outside the incompressible solver).
    pub cfd_shallow_water: bool,
    /// `*CFD` time period (second data value, or the first when only one is
    /// given); `None` keeps the default step period of 1.
    pub cfd_period: Option<f64>,
    /// `*FLUID SECTION, OIL=` per element-set name (`GAS PIPE FANNO ...,
    /// OIL=MOBIL_OIL`).  The model's fluid section does not carry the oil
    /// material.
    pub oil_by_elset: BTreeMap<String, String>,
}

impl FluidDeck {
    /// Scan a deck file.  Unreadable files yield an error.
    pub fn from_path(path: &Path) -> std::io::Result<Self> {
        Ok(Self::from_text(&std::fs::read_to_string(path)?))
    }

    /// Scan deck text.
    pub fn from_text(text: &str) -> Self {
        let mut deck = FluidDeck::default();
        let mut material = String::new();
        #[derive(Clone, Copy)]
        enum Collect {
            None,
            Constants,
            GasConstant,
            TotalPressure,
            Pressure,
            MassFlow,
            ValuesAtInfinity,
            Density,
            CfdOptions,
        }
        let mut collect = Collect::None;
        for raw in text.lines() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with("**") {
                continue;
            }
            if let Some(rest) = line.strip_prefix('*') {
                let mut fields = rest.split(',');
                let keyword = fields.next().unwrap_or("").trim();
                let key = normalize(keyword);
                let params: Vec<(String, String)> = fields
                    .filter_map(|field| {
                        let field = field.trim();
                        if field.is_empty() {
                            None
                        } else {
                            Some(match field.split_once('=') {
                                Some((k, v)) => (normalize(k), v.trim().to_string()),
                                None => (normalize(field), String::new()),
                            })
                        }
                    })
                    .collect();
                let parameter = |name: &str| {
                    params
                        .iter()
                        .find(|(k, _)| k == name)
                        .map(|(_, v)| v.clone())
                };
                collect = match key.as_str() {
                    "MATERIAL" => {
                        material = parameter("NAME")
                            .or_else(|| parameter("MATERIAL"))
                            .unwrap_or_default()
                            .trim()
                            .to_ascii_uppercase();
                        Collect::None
                    }
                    "FLUIDCONSTANTS" => {
                        deck.materials.entry(material.clone()).or_default();
                        Collect::Constants
                    }
                    "SPECIFICGASCONSTANT" => Collect::GasConstant,
                    "INITIALCONDITIONS" => {
                        let kind = parameter("TYPE").unwrap_or_default();
                        let kind = normalize(&kind);
                        if kind == "TOTALPRESSURE" {
                            Collect::TotalPressure
                        } else if kind == "PRESSURE" {
                            Collect::Pressure
                        } else if kind == "MASSFLOW" {
                            Collect::MassFlow
                        } else {
                            Collect::None
                        }
                    }
                    "PHYSICALCONSTANTS" => {
                        if let Some(value) = parameter("ABSOLUTEZERO")
                            && let Ok(value) = value.trim().parse::<f64>()
                        {
                            deck.absolute_zero = Some(value);
                        }
                        Collect::None
                    }
                    "CFD" => {
                        deck.cfd = true;
                        if parameter("COMPRESSIBLE").is_some() {
                            deck.cfd_compressible = true;
                        }
                        if parameter("SHALLOWWATER").is_some() {
                            deck.cfd_shallow_water = true;
                        }
                        if let Some(model) = parameter("TURBULENCEMODEL") {
                            deck.turbulence_model = Some(normalize(&model));
                        }
                        // The next data line (if any) holds `tinc, tper`.
                        Collect::CfdOptions
                    }
                    "VALUESATINFINITY" => Collect::ValuesAtInfinity,
                    "DENSITY" => Collect::Density,
                    "FLUIDSECTION" => {
                        if let (Some(elset), Some(oil)) = (parameter("ELSET"), parameter("OIL")) {
                            deck.oil_by_elset
                                .insert(elset.trim().to_ascii_uppercase(), oil);
                        }
                        Collect::None
                    }
                    _ => Collect::None,
                };
                continue;
            }
            let values: Vec<f64> = line
                .split(',')
                .filter_map(|token| parse_fortran_f64(token).ok())
                .collect();
            match collect {
                Collect::Constants => {
                    if values.is_empty() {
                        continue;
                    }
                    let entry = deck.materials.entry(material.clone()).or_default();
                    let specific_heat = values[0];
                    let viscosity = values.get(1).copied().unwrap_or(0.0);
                    let temperature = values.get(2).copied().unwrap_or(0.0);
                    entry.constants.push(FluidConstantRow {
                        specific_heat,
                        viscosity,
                        temperature,
                    });
                }
                Collect::GasConstant => {
                    if let Some(value) = values.first() {
                        deck.materials
                            .entry(material.clone())
                            .or_default()
                            .gas_constant = Some(*value);
                    }
                    collect = Collect::None;
                }
                Collect::TotalPressure => {
                    let first = line.split(',').next().unwrap_or("").trim();
                    if !first.is_empty()
                        && let Some(value) = values.last()
                    {
                        deck.initial_total_pressure
                            .push((first.to_ascii_uppercase(), *value));
                    }
                }
                Collect::Pressure => {
                    let first = line.split(',').next().unwrap_or("").trim();
                    if !first.is_empty()
                        && let Some(value) = values.last()
                    {
                        deck.initial_pressure
                            .push((first.to_ascii_uppercase(), *value));
                    }
                }
                Collect::MassFlow => {
                    let first = line.split(',').next().unwrap_or("").trim();
                    if !first.is_empty()
                        && let Some(value) = values.last()
                    {
                        deck.initial_mass_flow
                            .push((first.to_ascii_uppercase(), *value));
                    }
                }
                Collect::ValuesAtInfinity => {
                    if values.len() >= 5 {
                        deck.values_at_infinity =
                            Some([values[0], values[1], values[2], values[3], values[4]]);
                    }
                    collect = Collect::None;
                }
                Collect::CfdOptions => {
                    if let Some(value) = values.first() {
                        deck.cfd_period = Some(values.get(1).copied().unwrap_or(*value));
                    }
                    collect = Collect::None;
                }
                Collect::Density => {
                    if let Some(value) = values.first() {
                        let temperature = values.get(1).copied().unwrap_or(0.0);
                        deck.materials
                            .entry(material.clone())
                            .or_default()
                            .density
                            .push((*value, temperature));
                    }
                }
                Collect::None => {}
            }
        }
        deck
    }

    /// Fluid constants of a material (empty when the deck has none).
    pub fn material(&self, name: &str) -> Option<&FluidMaterial> {
        self.materials.get(&name.to_ascii_uppercase())
    }

    /// `*PHYSICAL CONSTANTS, ABSOLUTE ZERO` (CalculiX default: `0`).
    pub fn absolute_zero(&self) -> f64 {
        self.absolute_zero.unwrap_or(0.0)
    }
}

fn normalize(text: &str) -> String {
    text.chars()
        .filter(|c| !c.is_whitespace() && *c != '_' && *c != '-')
        .collect::<String>()
        .to_ascii_uppercase()
}

/// Parse a Fortran real, accepting the `D` exponent of `1.0D+03`.
fn parse_fortran_f64(token: &str) -> Result<f64, std::num::ParseFloatError> {
    let replaced = token.trim().replace(['D', 'd'], "E");
    replaced.parse::<f64>()
}

/// Interpolate a column of the `*FLUID CONSTANTS` table at `temperature`.
///
/// CalculiX (`materialdata_tg`) linearly interpolates `cp` and `mu` between
/// the tabulated temperatures; outside the table it clamps to the first/last
/// row, exactly like `ident` in `materialdata_tg.f`.
fn interpolate_constant(
    rows: &[FluidConstantRow],
    temperature: f64,
    column: impl Fn(&FluidConstantRow) -> f64,
) -> Option<f64> {
    let first = rows.first()?;
    if rows.len() == 1 {
        return Some(column(first));
    }
    if temperature <= first.temperature {
        return Some(column(first));
    }
    for pair in rows.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if temperature <= b.temperature {
            let span = b.temperature - a.temperature;
            if span.abs() <= f64::EPSILON {
                return Some(column(&b));
            }
            let t = (temperature - a.temperature) / span;
            return Some(column(&a) + t * (column(&b) - column(&a)));
        }
    }
    rows.last().map(column)
}

// ---------------------------------------------------------------------------
// Element classification
// ---------------------------------------------------------------------------

/// Which fluid procedure a model uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FluidKind {
    /// One-dimensional network (`D` elements).
    Network,
    /// Incompressible CFD (`F3D*` elements).
    Cfd,
}

/// Classify a model: `Some(Network)` when it contains flow network elements,
/// `Some(Cfd)` when it contains fluid brick elements, `None` otherwise.
///
/// The check uses element names, so it keeps working when `ccx-model` starts
/// to carry dedicated `D`/`F3D8` variants instead of `Unsupported`.
pub fn fluid_kind(model: &Model) -> Option<FluidKind> {
    if model.elements.iter().any(is_cfd_element) {
        return Some(FluidKind::Cfd);
    }
    if model.elements.iter().any(is_network_element) {
        return Some(FluidKind::Network);
    }
    None
}

/// `true` for a CFD fluid element (`F3D8`, `F3D8R`, `F3D4`, `F3D6`).
pub fn is_cfd_element(element: &Element) -> bool {
    matches!(
        element.etype.name().trim().to_ascii_uppercase().as_str(),
        "F3D8" | "F3D8R" | "F3D8I" | "F3D4" | "F3D6"
    )
}

/// `true` for a CalculiX network element label (`D...` except `DCOUP3D`,
/// `DASHPOTA` and the `DC*`/`DS*` heat-transfer aliases, `elements.f`).
pub fn is_network_element(element: &Element) -> bool {
    let name = element.etype.name().trim().to_ascii_uppercase();
    name.starts_with('D')
        && name != "DCOUP3D"
        && name != "DASHPOTA"
        && !name.starts_with("DC")
        && !name.starts_with("DS")
}

// ---------------------------------------------------------------------------
// Element laws
// ---------------------------------------------------------------------------

/// Direction of the absolute/relative frame change (`absolute_relative.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AtrKind {
    /// `ABSOLUTE TO RELATIVE` (`ATR`).
    AbsoluteToRelative,
    /// `RELATIVE TO ABSOLUTE` (`RTA`).
    RelativeToAbsolute,
}

/// Family of the vortex element (`vortex.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum VortexKind {
    /// `VORTEX FREE` (`VOFR`).
    Free,
    /// `VORTEX FORCED` (`VOFO`).
    Forced,
}

/// Family of the Moehring element (`moehring.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MoehringKind {
    /// `MOEHRING CENTRIFUGAL` (`MRGF`).
    Centrifugal,
    /// `MOEHRING CENTRIPETAL` (`MRGP`).
    Centripetal,
}

/// Geometry / loss law of one network element.
#[derive(Debug, Clone)]
enum NetworkLaw {
    /// Fanno gas pipe (`GAPFA`/`GAPFI`).  Delegated to `ccx-fluid`.
    Gas {
        area: f64,
        diameter: f64,
        length: f64,
        roughness: f64,
        form_factor: f64,
        adiabatic: bool,
        material: Option<usize>,
        /// Oil mass flow of a two-phase gas pipe (`OIL=`, 6th property).
        oil_flow: f64,
        /// Model material index of the oil (from `*FLUID SECTION, OIL=`).
        oil_material: Option<usize>,
    },
    /// Rotating gas pipe with variable area (`gaspipe_rot.f`).
    RotatingGas {
        area1: f64,
        area2: f64,
        length: f64,
        roughness: f64,
        form_factor: f64,
        diameter1: f64,
        diameter2: f64,
        radius1: f64,
        radius2: f64,
        omega: f64,
        material: Option<usize>,
    },
    /// Incompressible pipe / loss element of `liquidpipe.f`.
    ///
    /// `xk_fwd`/`xk_rev` are the partial loss coefficients and `a1`/`a2`
    /// the two end areas of the `liquidpipe.f` static-pressure equation.
    Liquid {
        area1: f64,
        area2: f64,
        xk_fwd: f64,
        xk_rev: f64,
        length: f64,
        manning: Option<f64>,
        diameter: f64,
        roughness: f64,
        form_factor: f64,
        material: Option<usize>,
        /// For `PIPE MANNING FLEXIBLE`: the two node references of the
        /// radius (`liquidpipe.f` `LIPIMAF`, `nodea`/`nodeb`), stored as
        /// model node indices after `finalize_law`.
        flexible: Option<(usize, usize)>,
    },
    /// Thin orifice of `orifice.f` (`ORC1`, `cd = 1`).
    Orifice { area: f64, material: Option<usize> },
    /// Gate valve with an unknown opening (`liquidpipe.f`, `PIPE GATE VALVE`
    /// with `alpha <= 0`).  The opening is a geometry degree of freedom.
    GateValve {
        /// Cross-sectional area.
        area: f64,
        /// Valve opening (`<= 0` means unknown).
        alpha: f64,
        /// Liquid material.
        material: Option<usize>,
    },
    /// Partial total-head loss element of `restrictor.f` and `zeta_calc.f`.
    Restrictor {
        /// Restrictor type (`RE...` in `zeta_calc.f`).
        kind: ccx_fluid::RestrictorKind,
        /// End areas, hydraulic diameter and type-specific properties.
        geometry: ccx_fluid::RestrictorGeometry,
        /// Gas material.
        material: Option<usize>,
        /// Oil mass flow (`OIL=` two-phase correction; zero for pure gas).
        oil_flow: f64,
        /// Model material index of the oil.
        oil_material: Option<usize>,
    },
    /// Branch joint/split of `zeta_calc.f` (`REBR*`).
    Branch {
        /// Branch family.
        kind: ccx_fluid::BranchKind,
        /// Model element id of the main pipe.
        main: usize,
        /// Model element id of leg 1.
        leg1: usize,
        /// Model element id of leg 2.
        leg2: usize,
        /// Areas and angles.
        geometry: ccx_fluid::BranchGeometry,
        /// Gas material of the legs.
        material: Option<usize>,
        /// `true` for a liquid branch (`LIPIBR`).
        liquid: bool,
    },
    /// Preswirl nozzle (`orifice.f` `ORPN` + `cd_preswirlnozzle.f`).
    Preswirl {
        area: f64,
        /// Nozzle angle `theta` in degrees.
        theta: f64,
        /// Circumferential velocity factor `k_phi`.
        k_phi: f64,
        /// Number of user curve points (`0` selects the built-in table).
        number: usize,
        table_x: Vec<f64>,
        table_y: Vec<f64>,
        material: Option<usize>,
    },
    /// Absolute-to-relative or relative-to-absolute frame change
    /// (`absolute_relative.f`).
    AbsoluteRelative {
        kind: AtrKind,
        /// Circumferential speed of the rotating device `U`.
        u: f64,
        /// Tangential gas velocity `ct` when no swirl element is referenced.
        ct: f64,
        /// Referenced swirl-generating element id (`0` if none).
        swirl_element: i32,
        material: Option<usize>,
    },
    /// Free or forced vortex (`vortex.f`).
    Vortex {
        kind: VortexKind,
        /// Radius at local node 3 (`r2d`, `prop+1`).
        r2: f64,
        /// Radius at local node 1 (`r1d`, `prop+2`).
        r1: f64,
        /// Pressure correction factor `eta`.
        eta: f64,
        /// Free-vortex swirl loss factor `K1` (`0` for forced).
        k1: f64,
        /// Free-vortex reference circumferential speed `U1`.
        u1: f64,
        /// Free-vortex referenced swirl element id (`0` if none).
        swirl_element: i32,
        /// Vortex rotational speed `omega` (free: `prop+7`; forced: `prop+5`).
        omega: f64,
        /// Temperature-change flag (`prop+8` free, `prop+6` forced).
        t_change: f64,
        /// Forced-vortex core swirl ratio `Kr` (`0` for free).
        kr: f64,
        material: Option<usize>,
    },
    /// User network element `U1`/`UP1` (`user_network_element_p1.f`).
    UserP1 {
        /// Coefficient `c` of `flow = c sqrt(|p1-p3|)` (`prop+2`).
        coefficient: f64,
        /// `true` for `UP1` (pipe-like static temperature), `false` for `U1`.
        pipe_like: bool,
        material: Option<usize>,
    },
    /// Moehring rotor-stator cavity element (`moehring.f`).
    Moehring {
        kind: MoehringKind,
        r_min: f64,
        r_max: f64,
        gap: f64,
        r_shroud: f64,
        /// Upstream node id (`node_up`).
        node_up: i32,
        /// Downstream node id (`node_down`).
        node_down: i32,
        /// Angular speed `omega`.
        omega: f64,
        /// Circumferential gas speed at the upstream radius.
        swirl_up: f64,
        material: Option<usize>,
    },
    /// Richter carbon-seal gap flow (`carbon_seal.f`).
    CarbonSeal {
        diameter: f64,
        gap: f64,
        length: f64,
        material: Option<usize>,
    },
    /// Empiric characteristic (`characteristic.f`).
    Characteristic { table: ccx_fluid::Characteristic },
    /// Labyrinth seal (`labyrinth.f` + the discharge-coefficient tables).
    Labyrinth {
        kind: ccx_fluid::LabyrinthKind,
        geometry: ccx_fluid::LabyrinthGeometry,
        material: Option<usize>,
    },
    /// Incompressible pump (`liquidpump.f`).
    Pump {
        curve: ccx_fluid::PumpCurve,
        /// Gravity magnitude (set by `finalize_law`).
        dg: f64,
        material: Option<usize>,
    },
    /// Partial mass-flow element (`massflow_percent.f`).
    MassFlowPercent {
        percent: f64,
        /// CalculiX element ids whose positive mass flow is summed.
        upstream: Vec<usize>,
    },
    /// Free-surface channel element (`CHANNEL ...`).
    Channel {
        /// Section law and geometry.
        section: ccx_fluid::ChannelSection,
        /// Material index (density, viscosity, specific heat).
        material: Option<usize>,
    },
    /// Open end (`INOUT`, `INLET`, `OUTLET`, `LIPIO`, `LICHIO`) or an element
    /// with a zero connectivity entry.  It carries no pressure equation; its
    /// flow follows from continuity (or from a fixed mass-flow boundary).
    Open,
}

#[derive(Debug, Clone)]
struct NetElement {
    /// Index into [`Model::elements`].
    model_index: usize,
    /// 0-based model node indices of local node 1 / node 3 (`None` for `0`).
    corners: [Option<usize>; 2],
    /// 0-based model node index of the middle node.
    middle: usize,
    law: NetworkLaw,
    /// `true` for a channel element (fluid depth instead of pressure).
    channel: bool,
    /// `true` when the element carries no pressure equation: a real
    /// `INOUT`/`INLET`/`OUTLET` or a pipe/orifice ending in a chamber (one
    /// missing corner).  The element law is kept for output classification
    /// even when `open` is set (`gaspipe8-cfd-*`, `gaspipe15`).
    open: bool,
    /// `initialnet.f` chamber classification of the two corner nodes.
    chamber: [bool; 2],
}

/// Fixed end area / loss coefficient helpers.
fn loss(area: f64) -> f64 {
    1.0 / (area * area)
}

/// Fortran `ident(x, px, n, id)`: `x(id) <= px < x(id+1)`, `0` below the
/// first point and `n` at/above the last.
fn ident(x: &[f64], px: f64) -> usize {
    let n = x.len();
    let mut id = 0usize;
    let mut n2 = n + 1;
    loop {
        let m = (n2 + id) / 2;
        if px >= x[m - 1] {
            id = m;
        } else {
            n2 = m;
        }
        if n2 - id == 1 {
            return id;
        }
    }
}

/// Interpolation between table points with the `ident` clamping used by
/// `liquidpipe.f` (`id == 0` -> first value, `id == n` -> last value).
fn table(x: &[f64], y: &[f64], value: f64) -> f64 {
    let id = ident(x, value);
    if id == 0 {
        y[0]
    } else if id == x.len() {
        y[x.len() - 1]
    } else {
        y[id - 1] + (y[id] - y[id - 1]) * (value - x[id - 1]) / (x[id] - x[id - 1])
    }
}

const XCOEL: [f64; 11] = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
const YCO: [f64; 11] = [
    0.5, 0.46, 0.41, 0.36, 0.30, 0.24, 0.18, 0.12, 0.06, 0.02, 0.0,
];
const YEL: [f64; 11] = [
    1.0, 0.81, 0.64, 0.49, 0.36, 0.25, 0.16, 0.09, 0.04, 0.01, 0.0,
];
const XDI: [f64; 10] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
const YDI: [f64; 10] = [226.0, 47.5, 17.5, 7.8, 3.75, 1.80, 0.8, 0.29, 0.06, 0.0];
const XBE: [f64; 7] = [1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0];
const YBE: [f64; 7] = [0.21, 0.12, 0.10, 0.09, 0.09, 0.08, 0.2];
const ZBE: [f64; 7] = [0.51, 0.32, 0.29, 0.26, 0.26, 0.17, 0.31];
const XEN: [f64; 10] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
const YEN: [f64; 10] = [232.0, 51.0, 18.8, 9.6, 5.26, 3.08, 1.88, 1.17, 0.734, 0.46];
const XGV: [f64; 8] = [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0];
const YGV: [f64; 8] = [98.0, 17.0, 5.52, 2.0, 0.81, 0.26, 0.15, 0.12];

/// Bend loss coefficient (Berlamont data) of `liquidpipe.f`.
fn bend_zeta(rd: f64, alpha: f64, coarseness: f64) -> f64 {
    let id = ident(&XBE, rd);
    let zeta = if id == 0 {
        YBE[0] + (ZBE[0] - YBE[0]) * coarseness
    } else if id == XBE.len() {
        let last = XBE.len() - 1;
        YBE[last] + (ZBE[last] - YBE[last]) * coarseness
    } else {
        let i = id - 1;
        let f = (rd - XBE[i]) / (XBE[i + 1] - XBE[i]);
        (1.0 - coarseness) * (YBE[i] + (YBE[i + 1] - YBE[i]) * f)
            + coarseness * (ZBE[i] + (ZBE[i + 1] - ZBE[i]) * f)
    };
    zeta * alpha / 90.0
}

/// Interpret a `TYPE=` string and its constants into an element law.
#[allow(clippy::too_many_arguments)]
fn element_law(
    element: &Element,
    kind: &str,
    constants: &[f64],
    material: Option<usize>,
    manning_flag: bool,
    liquid_flag: bool,
) -> Result<(NetworkLaw, bool), SolveError> {
    let kind = kind.split_whitespace().collect::<Vec<_>>().join(" ");
    let c = |index: usize| -> Result<f64, SolveError> {
        constants.get(index).copied().ok_or_else(|| {
            SolveError::Fluid(format!(
                "element {} of type '{kind}' is missing property {}",
                element.id,
                index + 1
            ))
        })
    };
    // Open ends.
    let open = kind.is_empty()
        || kind == "INOUT"
        || kind == "INLET"
        || kind == "OUTLET"
        || kind == "PIPE INOUT";
    if open {
        return Ok((NetworkLaw::Open, false));
    }
    if kind.starts_with("GAS PIPE FANNO") || kind.starts_with("GASPIPE FANNO") {
        let adiabatic = kind.contains("ADIABATIC") || !kind.contains("ISOTHERMAL");
        return Ok((
            NetworkLaw::Gas {
                area: c(0)?,
                diameter: c(1)?,
                length: c(2)?,
                roughness: constants.get(3).copied().unwrap_or(0.0),
                form_factor: constants.get(4).copied().unwrap_or(1.0),
                adiabatic,
                material,
                oil_flow: constants.get(5).copied().unwrap_or(0.0),
                oil_material: None,
            },
            false,
        ));
    }
    if kind == "ORIFICE" || kind.starts_with("ORIFICE ") {
        return Ok((
            NetworkLaw::Orifice {
                area: c(0)?,
                material,
            },
            false,
        ));
    }
    if kind.starts_with("CHANNEL") {
        let rest = kind.strip_prefix("CHANNEL").unwrap_or("").trim();
        // `fluidsections.f` negates the 5th property as the Manning marker
        // for straight reaches, gates, weirs, reservoirs and discontinuous
        // slopes (`prop(npropstart+5) = -prop(npropstart+5)`).
        let manning_marker = manning_flag
            && matches!(
                rest,
                "STRAIGHT" | "SLUICE GATE" | "WEIR" | "RESERVOIR" | "DISCONTINUOUS SLOPE"
            );
        let geometry = || -> Result<ccx_fluid::ChannelGeometry, SolveError> {
            let grain = c(4)?;
            Ok(ccx_fluid::ChannelGeometry {
                width: c(0)?,
                theta: c(1)?,
                length: c(2)?,
                slope: c(3)?,
                grain: if manning_marker { -grain } else { grain },
            })
        };
        let section = match rest {
            "INOUT" => ccx_fluid::ChannelSection::InOut,
            "STRAIGHT" => ccx_fluid::ChannelSection::Straight(geometry()?),
            "SLUICE GATE" => ccx_fluid::ChannelSection::SluiceGate {
                geometry: geometry()?,
                gate_height: c(5)?,
            },
            "WEIR" => ccx_fluid::ChannelSection::Weir {
                geometry: geometry()?,
                crest_height: c(5)?,
                discharge_coefficient: c(6)?,
            },
            "RESERVOIR" => ccx_fluid::ChannelSection::Reservoir(geometry()?),
            "CONTRACTION" | "ENLARGEMENT" | "STEP" => ccx_fluid::ChannelSection::Contraction {
                width1: c(0)?,
                theta1: c(1)?,
                width2: c(2)?,
                theta2: c(3)?,
                step: c(4)?,
                length: c(5)?,
                slope: c(6)?,
            },
            "DISCONTINUOUS SLOPE" => ccx_fluid::ChannelSection::DiscontinuousSlope {
                width: c(0)?,
                theta: c(1)?,
                length: c(2)?,
                slope1: c(3)?,
                slope2: c(4)?,
            },
            other => {
                return Err(SolveError::Fluid(format!(
                    "element {}: free-surface channel section 'CHANNEL {other}' is not supported",
                    element.id
                )));
            }
        };
        return Ok((NetworkLaw::Channel { section, material }, true));
    }
    if kind.starts_with("PIPE") {
        // The section after "PIPE" selects the `liquidpipe.f` branch.
        let rest = kind.strip_prefix("PIPE").unwrap_or("").trim();
        if rest == "GATE VALVE" {
            let alpha = c(1)?;
            if alpha <= 0.0 {
                return Ok((
                    NetworkLaw::GateValve {
                        area: c(0)?,
                        alpha,
                        material,
                    },
                    false,
                ));
            }
        }
        let (
            area1,
            area2,
            xk_fwd,
            xk_rev,
            length,
            manning,
            diameter,
            roughness,
            form_factor,
            flexible,
        ) = match rest {
            "" | "INOUT" => return Ok((NetworkLaw::Open, false)),
            "MANNING" => {
                let area = c(0)?;
                let rh = c(1)?;
                let n = c(2)?;
                // The length is geometric; filled in later by
                // `finalize_laws` (needs the node coordinates).
                (
                    area,
                    area,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    Some(n),
                    rh * 2.0,
                    0.0,
                    1.0,
                    None,
                )
            }
            "MANNING FLEXIBLE" => {
                let nodea = c(0)?;
                let nodeb = c(1)?;
                let n = c(2)?;
                if nodea <= 0.0 || nodeb <= 0.0 || n <= 0.0 {
                    return Err(SolveError::Fluid(format!(
                        "element {}: PIPE MANNING FLEXIBLE needs positive node ids \
                         and Manning coefficient",
                        element.id
                    )));
                }
                // The radius is recomputed from the nodes' current x
                // coordinates in `finalize_law` and every coupled iteration
                // (`liquidpipe.f`).
                (
                    0.0,
                    0.0,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    Some(n),
                    0.0,
                    0.0,
                    1.0,
                    Some((nodea as usize, nodeb as usize)),
                )
            }
            "WHITE-COLEBROOK" => {
                let area = c(0)?;
                let d = c(1)?;
                let l = c(2)?;
                let ks = c(3)?;
                let ff = c(4)?;
                (area, area, f64::NAN, f64::NAN, l, None, d, ks, ff, None)
            }
            "ENTRANCE" => {
                let a = c(0)?;
                let a0 = c(1)?;
                let zeta = table(&XEN, &YEN, a0 / a);
                (
                    a * 1.0e10,
                    a,
                    zeta * loss(a),
                    loss(a),
                    0.0,
                    None,
                    0.0,
                    0.0,
                    1.0,
                    None,
                )
            }
            "ENLARGEMENT" => {
                let a = c(0)?;
                let a_target = c(1)?;
                let zeta = table(&XCOEL, &YEL, a / a_target);
                let xk = zeta * loss(a);
                (a, a_target, xk, xk, 0.0, None, 0.0, 0.0, 1.0, None)
            }
            "CONTRACTION" => {
                let a = c(0)?;
                let a_target = c(1)?;
                let zeta = table(&XCOEL, &YCO, a_target / a);
                let xk = zeta * loss(a_target);
                (a, a_target, xk, xk, 0.0, None, 0.0, 0.0, 1.0, None)
            }
            "DIAPHRAGM" => {
                let a = c(0)?;
                let a0 = c(1)?;
                let zeta = table(&XDI, &YDI, a0 / a);
                let xk = zeta * loss(a);
                (a, a, xk, xk, 0.0, None, 0.0, 0.0, 1.0, None)
            }
            "GATE VALVE" => {
                let a = c(0)?;
                let alpha = c(1)?;
                let zeta = table(&XGV, &YGV, alpha);
                let xk = zeta * loss(a);
                (a, a, xk, xk, 0.0, None, 0.0, 0.0, 1.0, None)
            }
            "BEND" => {
                let a = c(0)?;
                let rd = c(1)?;
                let alpha = c(2)?;
                let coarseness = c(3)?;
                let zeta = bend_zeta(rd, alpha, coarseness);
                let xk = zeta * loss(a);
                (a, a, xk, xk, 0.0, None, 0.0, 0.0, 1.0, None)
            }
            other => {
                return Err(SolveError::Fluid(format!(
                    "element {}: liquid pipe section 'PIPE {other}' is not supported",
                    element.id
                )));
            }
        };
        let _ = (liquid_flag, manning_flag);
        return Ok((
            NetworkLaw::Liquid {
                area1,
                area2,
                xk_fwd,
                xk_rev,
                length,
                manning,
                diameter,
                roughness,
                form_factor,
                material,
                flexible,
            },
            false,
        ));
    }
    if kind.starts_with("RESTRICTOR") {
        if liquid_flag {
            // Liquid restrictors are dispatched to `liquidpipe.f` in the
            // original; the loss is the quadratic `xk = zeta/a^2` law.
            let rest = kind.strip_prefix("RESTRICTOR").unwrap_or("").trim();
            let a1 = c(0)?;
            let a2 = c(1)?;
            let d = constants.get(2).copied().unwrap_or(0.0);
            let dl = constants.get(3).copied().unwrap_or(0.0);
            let alpha = constants.get(4).copied().unwrap_or(0.0);
            let a0 = constants.get(5).copied().unwrap_or(0.0);
            let b0 = constants.get(6).copied().unwrap_or(0.0);
            // The liquid decks operate at Re > 2e5, where the Idelchik gaps
            // are Reynolds independent; evaluate at a high nominal value.
            let reynolds = 1.0e6;
            let friction = |re: f64| {
                ccx_fluid::friction_factor_form(re, 0.0, ccx_fluid::FrictionLaw::Colebrook, 1.0)
            };
            let length_parameter = if rest == "CONTRACTION" { dl } else { d };
            let Some(zeta) = ccx_fluid::liquid_restrictor_zeta(
                rest,
                a1,
                a2,
                length_parameter,
                constants.get(3).copied().unwrap_or(0.0),
                alpha,
                a0,
                b0,
                reynolds,
                friction,
            ) else {
                return Err(SolveError::Fluid(format!(
                    "element {}: liquid *FLUID SECTION, TYPE={kind} uses a \
                     zeta table of src/zeta_calc.f that is not ported \
                     (moderate-Reynolds or conical contraction branch)",
                    element.id
                )));
            };
            let area = if rest == "CONTRACTION" { a2 } else { a1 };
            let xk = zeta / (area * area);
            return Ok((
                NetworkLaw::Liquid {
                    area1: a1,
                    area2: a2,
                    xk_fwd: xk,
                    xk_rev: xk,
                    length: 0.0,
                    manning: None,
                    diameter: d,
                    roughness: 0.0,
                    form_factor: 1.0,
                    material,
                    flexible: None,
                },
                false,
            ));
        }
        let rest = kind.strip_prefix("RESTRICTOR").unwrap_or("").trim();
        let kind_id = match rest {
            "USER" => ccx_fluid::RestrictorKind::User,
            "ENTRANCE" => ccx_fluid::RestrictorKind::Entrance,
            "ENLARGEMENT" => ccx_fluid::RestrictorKind::Enlargement,
            "CONTRACTION" => ccx_fluid::RestrictorKind::Contraction,
            "BEND IDEL CIRC" => ccx_fluid::RestrictorKind::BendIdelCircular,
            "BEND IDEL RECT" => ccx_fluid::RestrictorKind::BendIdelRectangular,
            "BEND MILLER" => ccx_fluid::RestrictorKind::BendMiller,
            "BEND OWN" => ccx_fluid::RestrictorKind::BendOwn,
            "LONG ORIFICE IDELCHIK" => ccx_fluid::RestrictorKind::LongOrificeIdelchik,
            "LONG ORIFICE LICHTAROWICZ" => ccx_fluid::RestrictorKind::LongOrificeLichtarowicz,
            "WALL ORIFICE" => ccx_fluid::RestrictorKind::WallOrifice,
            "EXIT" => ccx_fluid::RestrictorKind::Exit,
            other => {
                return Err(SolveError::Fluid(format!(
                    "element {}: *FLUID SECTION, TYPE={kind} (restrictor '{other}') \
                     is not supported",
                    element.id
                )));
            }
        };
        let geometry = ccx_fluid::RestrictorGeometry {
            area1: c(0)?,
            area2: c(1)?,
            diameter: constants.get(2).copied().unwrap_or(0.0),
            length: constants.get(3).copied().unwrap_or(0.0),
            angle: constants.get(4).copied().unwrap_or(0.0),
            a0: constants.get(5).copied().unwrap_or(0.0),
            b0: constants.get(6).copied().unwrap_or(0.0),
        };
        // Oil mass-flow position of `restrictor.f` kflag=2.
        let oil_flow = match kind_id {
            ccx_fluid::RestrictorKind::Enlargement => constants.get(3).copied().unwrap_or(0.0),
            ccx_fluid::RestrictorKind::User
            | ccx_fluid::RestrictorKind::Entrance
            | ccx_fluid::RestrictorKind::LongOrificeIdelchik
            | ccx_fluid::RestrictorKind::LongOrificeLichtarowicz
            | ccx_fluid::RestrictorKind::WallOrifice
            | ccx_fluid::RestrictorKind::Exit => constants.get(4).copied().unwrap_or(0.0),
            ccx_fluid::RestrictorKind::Contraction
            | ccx_fluid::RestrictorKind::BendIdelCircular
            | ccx_fluid::RestrictorKind::BendMiller
            | ccx_fluid::RestrictorKind::BendOwn => constants.get(5).copied().unwrap_or(0.0),
            ccx_fluid::RestrictorKind::BendIdelRectangular => {
                constants.get(7).copied().unwrap_or(0.0)
            }
        };
        return Ok((
            NetworkLaw::Restrictor {
                kind: kind_id,
                geometry,
                material,
                oil_flow,
                oil_material: None,
            },
            false,
        ));
    }
    if kind.starts_with("BRANCH") {
        let kind_id = match kind.as_str() {
            "BRANCH JOINT GE" => ccx_fluid::BranchKind::JointGe,
            "BRANCH JOINT IDELCHIK1" => ccx_fluid::BranchKind::JointIdelchik1,
            "BRANCH JOINT IDELCHIK2" => ccx_fluid::BranchKind::JointIdelchik2,
            "BRANCH SPLIT GE" => ccx_fluid::BranchKind::SplitGe,
            "BRANCH SPLIT IDELCHIK1" => ccx_fluid::BranchKind::SplitIdelchik1,
            "BRANCH SPLIT IDELCHIK2" => ccx_fluid::BranchKind::SplitIdelchik2,
            other => {
                return Err(SolveError::Fluid(format!(
                    "element {}: *FLUID SECTION, TYPE={other} is not supported",
                    element.id
                )));
            }
        };
        return Ok((
            NetworkLaw::Branch {
                kind: kind_id,
                main: c(0)? as usize,
                leg1: c(1)? as usize,
                leg2: c(2)? as usize,
                geometry: ccx_fluid::BranchGeometry {
                    area0: c(3)?,
                    area1: c(4)?,
                    area2: c(5)?,
                    alpha1: constants.get(6).copied().unwrap_or(0.0),
                    alpha2: constants.get(7).copied().unwrap_or(0.0),
                },
                material,
                liquid: liquid_flag,
            },
            false,
        ));
    }
    if kind.starts_with("CARBONSEAL") {
        return Ok((
            NetworkLaw::CarbonSeal {
                diameter: c(0)?,
                gap: c(1)?,
                length: c(2)?,
                material,
            },
            false,
        ));
    }
    if kind.starts_with("CHARACTERISTIC") {
        // `fluidsections.f` prepends the implicit `(0, 0)` point; the four
        // fixed fields are scale, blank, blank, blank and the user pairs start
        // at the fifth field.
        let scale = c(0)?;
        let mut ratio = vec![0.0];
        let mut reduced_flow = vec![0.0];
        let mut index = 4;
        while index + 1 < constants.len() {
            ratio.push(constants[index]);
            reduced_flow.push(constants[index + 1]);
            index += 2;
        }
        if ratio.len() < 2 {
            return Err(SolveError::Fluid(format!(
                "element {}: CHARACTERISTIC needs at least one data pair",
                element.id
            )));
        }
        return Ok((
            NetworkLaw::Characteristic {
                table: ccx_fluid::Characteristic {
                    scale,
                    ratio,
                    reduced_flow,
                },
            },
            false,
        ));
    }
    if kind.starts_with("LIQUID PUMP") || kind.starts_with("LIQUIDPUMP") {
        // First property is the (derived) point count; the raw deck field is
        // blank.  The remaining values are `(flow, head)` pairs.
        let mut flow = Vec::new();
        let mut head = Vec::new();
        let mut index = 1;
        while index + 1 < constants.len() {
            flow.push(constants[index]);
            head.push(constants[index + 1]);
            index += 2;
        }
        if flow.is_empty() {
            return Err(SolveError::Fluid(format!(
                "element {}: LIQUID PUMP has no (flow, head) data",
                element.id
            )));
        }
        return Ok((
            NetworkLaw::Pump {
                curve: ccx_fluid::PumpCurve { flow, head },
                dg: 1.0,
                material,
            },
            false,
        ));
    }
    if kind.starts_with("MASSFLOWPERCENT") {
        let percent = c(0)?;
        let mut upstream = Vec::new();
        for slot in 1..10 {
            if let Some(value) = constants.get(slot)
                && *value >= 1.0
            {
                upstream.push(*value as usize);
            }
        }
        return Ok((NetworkLaw::MassFlowPercent { percent, upstream }, false));
    }
    if kind.starts_with("PRESWIRLNOZZLE") || kind.starts_with("PRESWIRL NOZZLE") {
        let area = c(0)?;
        let theta = constants.get(1).copied().unwrap_or(0.0);
        let k_phi = constants.get(2).copied().unwrap_or(0.0);
        let number = constants.get(5).copied().unwrap_or(0.0) as usize;
        let mut table_x = Vec::new();
        let mut table_y = Vec::new();
        for i in 1..=number.min(17) {
            if let (Some(x), Some(y)) = (constants.get(2 * i + 4), constants.get(2 * i + 5)) {
                table_x.push(*x);
                table_y.push(*y);
            }
        }
        return Ok((
            NetworkLaw::Preswirl {
                area,
                theta,
                k_phi,
                number,
                table_x,
                table_y,
                material,
            },
            false,
        ));
    }
    let compact_kind: String = kind.chars().filter(|c| !c.is_whitespace()).collect();
    if compact_kind == "ABSOLUTETORELATIVE" || compact_kind == "RELATIVETOABSOLUTE" {
        let kind_id = if compact_kind == "ABSOLUTETORELATIVE" {
            AtrKind::AbsoluteToRelative
        } else {
            AtrKind::RelativeToAbsolute
        };
        return Ok((
            NetworkLaw::AbsoluteRelative {
                kind: kind_id,
                u: c(0)?,
                ct: constants.get(1).copied().unwrap_or(0.0),
                swirl_element: constants.get(2).copied().unwrap_or(0.0).round() as i32,
                material,
            },
            false,
        ));
    }
    if compact_kind == "VORTEXFREE" || compact_kind == "VORTEXFORCED" {
        let free = compact_kind == "VORTEXFREE";
        let r2 = c(0)?;
        let r1 = c(1)?;
        let eta = constants.get(2).copied().unwrap_or(1.0);
        if free {
            return Ok((
                NetworkLaw::Vortex {
                    kind: VortexKind::Free,
                    r2,
                    r1,
                    eta,
                    k1: constants.get(3).copied().unwrap_or(1.0),
                    u1: constants.get(4).copied().unwrap_or(0.0),
                    swirl_element: constants.get(5).copied().unwrap_or(0.0).round() as i32,
                    omega: constants.get(6).copied().unwrap_or(0.0),
                    t_change: constants.get(7).copied().unwrap_or(0.0),
                    kr: 0.0,
                    material,
                },
                false,
            ));
        }
        return Ok((
            NetworkLaw::Vortex {
                kind: VortexKind::Forced,
                r2,
                r1,
                eta,
                k1: 0.0,
                u1: 0.0,
                swirl_element: 0,
                kr: constants.get(3).copied().unwrap_or(1.0),
                omega: constants.get(4).copied().unwrap_or(0.0),
                t_change: constants.get(5).copied().unwrap_or(0.0),
                material,
            },
            false,
        ));
    }
    if compact_kind.starts_with("U1") || compact_kind.starts_with("UP1") {
        let pipe_like = compact_kind.starts_with("UP1");
        return Ok((
            NetworkLaw::UserP1 {
                coefficient: c(1)?,
                pipe_like,
                material,
            },
            false,
        ));
    }
    if compact_kind == "MOEHRINGCENTRIFUGAL" || compact_kind == "MOEHRINGCENTRIPETAL" {
        let kind_id = if compact_kind == "MOEHRINGCENTRIFUGAL" {
            MoehringKind::Centrifugal
        } else {
            MoehringKind::Centripetal
        };
        return Ok((
            NetworkLaw::Moehring {
                kind: kind_id,
                r_min: c(0)?,
                r_max: c(1)?,
                gap: c(2)?,
                r_shroud: c(3)?,
                node_up: c(4)?.round() as i32,
                node_down: c(5)?.round() as i32,
                omega: c(6)?,
                swirl_up: c(7)?,
                material,
            },
            false,
        ));
    }
    if kind.starts_with("ROTATING GAS PIPE") || kind.starts_with("ROTATINGGASPIPE") {
        return Ok((
            NetworkLaw::RotatingGas {
                area1: c(0)?,
                area2: c(1)?,
                length: c(2)?,
                roughness: constants.get(3).copied().unwrap_or(0.0),
                form_factor: constants.get(4).copied().unwrap_or(1.0),
                diameter1: constants.get(5).copied().unwrap_or(0.0),
                diameter2: constants.get(6).copied().unwrap_or(0.0),
                radius1: c(7)?,
                radius2: c(8)?,
                omega: c(9)?,
                material,
            },
            false,
        ));
    }
    if kind.starts_with("LABYRINTH") {
        let single = kind.contains("SINGLE");
        let stepped = kind.contains("STEPPED");
        let kind_id = if single {
            ccx_fluid::LabyrinthKind::Single
        } else if stepped {
            ccx_fluid::LabyrinthKind::Stepped
        } else {
            ccx_fluid::LabyrinthKind::Straight
        };
        let geometry = ccx_fluid::LabyrinthGeometry {
            pitch: c(0)?,
            gap: c(1)?,
            diameter: c(3)?,
            spikes: c(4)? as usize,
            width: c(5)?,
            height: c(6)?,
            honeycomb: constants.get(7).copied().unwrap_or(0.0),
            radius: constants.get(8).copied().unwrap_or(0.0),
            step: constants.get(10).copied().unwrap_or(0.0),
        };
        return Ok((
            NetworkLaw::Labyrinth {
                kind: kind_id,
                geometry,
                material,
            },
            false,
        ));
    }
    Err(SolveError::Fluid(format!(
        "element {}: *FLUID SECTION, TYPE={kind} is not supported",
        element.id
    )))
}

/// Replace the deferred Manning/White-Colebrook coefficients using the
/// element geometry.
fn finalize_law(
    law: &mut NetworkLaw,
    model: &Model,
    corners: [Option<usize>; 2],
    gravity: [f64; 3],
) -> Result<(), SolveError> {
    let dg = (gravity[0] * gravity[0] + gravity[1] * gravity[1] + gravity[2] * gravity[2]).sqrt();
    if let NetworkLaw::Pump { dg: pump_dg, .. } = law {
        *pump_dg = dg;
        return Ok(());
    }
    let NetworkLaw::Liquid {
        area1,
        area2,
        xk_fwd,
        xk_rev,
        length,
        manning,
        diameter,
        roughness,
        form_factor,
        flexible,
        ..
    } = law
    else {
        return Ok(());
    };
    if let Some((raw_a, raw_b)) = *flexible {
        let a = model
            .node_map
            .get(&(raw_a as i32))
            .copied()
            .ok_or_else(|| {
                SolveError::Fluid(format!(
                    "PIPE MANNING FLEXIBLE references unknown node {raw_a}"
                ))
            })?;
        let b = model
            .node_map
            .get(&(raw_b as i32))
            .copied()
            .ok_or_else(|| {
                SolveError::Fluid(format!(
                    "PIPE MANNING FLEXIBLE references unknown node {raw_b}"
                ))
            })?;
        // `liquidpipe.f` LIPIMAF:
        // radius = |(co+vold)_nodeb - (co+vold)_nodea| (all 3 components),
        // area = pi*radius^2, hydraulic radius = radius/2.
        let ca = model.nodes[a].x;
        let cb = model.nodes[b].x;
        let radius =
            ((cb[0] - ca[0]).powi(2) + (cb[1] - ca[1]).powi(2) + (cb[2] - ca[2]).powi(2)).sqrt();
        if !radius.is_finite() || radius <= 0.0 {
            return Err(SolveError::Fluid(format!(
                "PIPE MANNING FLEXIBLE flexible radius is not positive ({radius})"
            )));
        }
        let area = std::f64::consts::PI * radius * radius;
        *area1 = area;
        *area2 = area;
        *diameter = radius;
        *flexible = Some((a, b));
    }
    if let (Some(n), Some(c1), Some(c3)) = (*manning, corners[0], corners[1]) {
        let a = *area1;
        // hydraulic radius was stored in `diameter/2`
        let rh = *diameter / 2.0;
        let co1 = model.nodes[c1].x;
        let co3 = model.nodes[c3].x;
        let dl =
            ((co3[0] - co1[0]).powi(2) + (co3[1] - co1[1]).powi(2) + (co3[2] - co1[2]).powi(2))
                .sqrt();
        let xk = 2.0 * n * n * dl * dg / (a * a * rh.powf(4.0 / 3.0));
        *xk_fwd = xk;
        *xk_rev = xk;
        *length = dl;
    } else if !length.is_finite() && corners[0].is_some() && corners[1].is_some() {
        let co1 = model.nodes[corners[0].unwrap()].x;
        let co3 = model.nodes[corners[1].unwrap()].x;
        *length =
            ((co3[0] - co1[0]).powi(2) + (co3[1] - co1[1]).powi(2) + (co3[2] - co1[2]).powi(2))
                .sqrt();
    }
    let a1 = *area1;
    let a2 = *area2;
    if !xk_fwd.is_finite() {
        // White-Colebrook: start with the fully turbulent Colebrook value.
        let d = if *diameter > 0.0 {
            *diameter
        } else {
            (4.0 * a1 / std::f64::consts::PI).sqrt()
        };
        let lambda = 1.0 / (2.03 * (roughness.abs() / (d * 3.7)).log10()).powi(2);
        *xk_fwd = lambda * length.max(0.0) / (d * a1 * a1);
        *xk_rev = *xk_fwd;
        let _ = form_factor;
    }
    let _ = (a1, a2);
    Ok(())
}

// ---------------------------------------------------------------------------
// Network mapping and solve
// ---------------------------------------------------------------------------

/// Network data assembled from a model.
#[derive(Debug, Clone)]
pub struct NetworkModel {
    /// Model node index of every compact network node (corner nodes only).
    pub nodes: Vec<usize>,
    /// Model node index of every middle node (one per element).
    pub middles: Vec<usize>,
    /// Index of a model node in [`NetworkModel::nodes`].
    index_of: HashMap<usize, usize>,
    elements: Vec<NetElement>,
    /// CalculiX element id -> index in `elements` (`massflow_percent.f`).
    element_ids: HashMap<i32, usize>,
    /// Gravity vector `g` of the `*DLOAD, GRAV` applied to the network.
    pub gravity: [f64; 3],
}

/// Map the `D` elements of a model to the network representation.
pub fn build_network(
    model: &Model,
    step: Option<&Step>,
    deck: &FluidDeck,
) -> Result<NetworkModel, SolveError> {
    // Gravity: the first `*DLOAD, GRAV` that selects network elements.
    let mut gravity = [0.0; 3];
    let mut has_gravity = false;
    if let Some(step) = step {
        for load in &step.dload {
            if let ccx_model::Dload::Gravity {
                elements,
                magnitude,
                direction,
            } = load
                && elements
                    .iter()
                    .any(|&index| model.elements.get(index).is_some_and(is_network_element))
            {
                gravity = [
                    magnitude * direction[0],
                    magnitude * direction[1],
                    magnitude * direction[2],
                ];
                has_gravity = true;
                break;
            }
        }
    }
    if !has_gravity {
        gravity = [0.0, 0.0, 0.0];
    }

    let mut elements = Vec::new();
    let mut nodes = Vec::new();
    let mut middles = Vec::new();
    let mut index_of = HashMap::new();
    let mut element_ids = HashMap::new();

    for (model_index, element) in model.elements.iter().enumerate() {
        if !is_network_element(element) {
            continue;
        }
        if element.nodes.len() < 3 {
            return Err(SolveError::Fluid(format!(
                "network element {} has {} nodes, expected corner/middle/corner",
                element.id,
                element.nodes.len()
            )));
        }
        let corners = [
            (element.nodes[0] != MISSING_NODE).then_some(element.nodes[0]),
            (element.nodes[2] != MISSING_NODE).then_some(element.nodes[2]),
        ];
        let middle = element.nodes[1];
        if middle == MISSING_NODE {
            return Err(SolveError::Fluid(format!(
                "network element {} has no middle node",
                element.id
            )));
        }
        let (kind, constants, material, manning_flag, liquid_flag) =
            match model.section_of(model_index) {
                Some(section_index) => match &model.sections[section_index] {
                    Section::Fluid {
                        kind,
                        constants,
                        manning,
                        liquid,
                        ..
                    } => (
                        kind.clone().unwrap_or_default(),
                        constants.clone(),
                        Some(model.sections[section_index].material()),
                        *manning,
                        *liquid,
                    ),
                    _ => {
                        return Err(SolveError::Fluid(format!(
                            "network element {} has a non-fluid section",
                            element.id
                        )));
                    }
                },
                None => {
                    return Err(SolveError::Fluid(format!(
                        "network element {} has no *FLUID SECTION",
                        element.id
                    )));
                }
            };
        let (mut law, channel) = element_law(
            element,
            &kind,
            &constants,
            material,
            manning_flag,
            liquid_flag,
        )?;
        finalize_law(&mut law, model, corners, gravity)?;
        let mut oil_flow = None;
        let mut oil_slot = None;
        match &mut law {
            NetworkLaw::Gas {
                oil_flow: flow,
                oil_material,
                ..
            } => {
                oil_flow = Some(*flow);
                oil_slot = Some(oil_material);
            }
            NetworkLaw::Restrictor {
                oil_flow: flow,
                oil_material,
                ..
            } => {
                oil_flow = Some(*flow);
                oil_slot = Some(oil_material);
            }
            _ => {}
        }
        if let (Some(flow), Some(slot)) = (oil_flow, oil_slot)
            && flow > 0.0
            && let Some(name) = element
                .elset
                .as_ref()
                .and_then(|elset| deck.oil_by_elset.get(&elset.to_ascii_uppercase()))
        {
            *slot = model
                .materials
                .iter()
                .position(|material| material.name.eq_ignore_ascii_case(name));
        }
        // `checkforhomnet.f`: an element with a zero connectivity entry is a
        // chamber-like entrance/exit and carries no element equation
        // (`LIPIO`/`LICHIO` are the explicit liquid/channel IO elements).
        // Keep the pipe law so that `resultnet.f` still computes the static
        // temperature at the real end node; only the flow contribution is
        // dropped (`element_flow` checks `open`).
        let mut open = matches!(law, NetworkLaw::Open);
        if (corners[0].is_none() || corners[1].is_none()) && !channel {
            if !matches!(
                law,
                NetworkLaw::Gas { .. }
                    | NetworkLaw::Orifice { .. }
                    | NetworkLaw::Liquid { .. }
                    | NetworkLaw::RotatingGas { .. }
            ) {
                law = NetworkLaw::Open;
            }
            open = true;
        }
        let _ = deck;
        for corner in corners.into_iter().flatten() {
            if let std::collections::hash_map::Entry::Vacant(entry) = index_of.entry(corner) {
                entry.insert(nodes.len());
                nodes.push(corner);
            }
        }
        middles.push(middle);
        element_ids.insert(element.id, elements.len());
        elements.push(NetElement {
            model_index,
            corners,
            middle,
            law,
            channel,
            open,
            chamber: [false; 2],
        });
    }

    let flags = chamber_flags(&nodes, &elements);
    for element in &mut elements {
        for side in 0..2 {
            element.chamber[side] = element.corners[side]
                .and_then(|node| index_of.get(&node))
                .is_some_and(|&compact| flags[compact]);
        }
    }
    // `*NETWORK MPC` may reference a pressure degree of freedom on a node that
    // is not a corner of any element (the middle node of a chamber pipe,
    // `networkmpc`).  Such a node becomes an extra unknown carrying only the
    // MPC equation.
    for mpc in &model.network_mpcs {
        for term in &mpc.terms {
            if term.dof == 1 && !index_of.contains_key(&term.node) {
                index_of.insert(term.node, nodes.len());
                nodes.push(term.node);
            }
        }
    }
    // A network `*EQUATION` may link a pressure degree of freedom on a node
    // that is not a corner of any network element (`artery3`-`artery5`: an
    // otherwise unused node carrying the same pressure as a network node).
    // Such a node becomes an extra pressure unknown with no element law.
    let equations = model
        .initial_equations
        .iter()
        .chain(step.into_iter().flat_map(|step| step.equations.iter()));
    let mut equation_nodes = Vec::new();
    for equation in equations {
        let touches_network = equation.terms.iter().any(|term| {
            index_of.contains_key(&term.node)
                || elements.iter().any(|element| element.middle == term.node)
        });
        if !touches_network {
            continue;
        }
        for term in &equation.terms {
            if term.dof == 1
                && !index_of.contains_key(&term.node)
                && !middles.contains(&term.node)
                && !equation_nodes.contains(&term.node)
            {
                equation_nodes.push(term.node);
            }
        }
    }
    for node in equation_nodes {
        index_of.insert(node, nodes.len());
        nodes.push(node);
    }
    Ok(NetworkModel {
        nodes,
        middles,
        index_of,
        elements,
        element_ids,
        gravity,
    })
}

impl NetworkModel {
    /// Number of compact corner nodes.
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }
    /// Compact index of a model node, if it is a network corner.
    pub fn index(&self, model_node: usize) -> Option<usize> {
        self.index_of.get(&model_node).copied()
    }
}

fn fluid_material<'a>(
    model: &Model,
    deck: &'a FluidDeck,
    index: Option<usize>,
) -> Option<&'a FluidMaterial> {
    let material = model.materials.get(index?)?;
    deck.material(&material.name)
}

fn density_of(model: &Model, index: Option<usize>) -> f64 {
    index
        .and_then(|index| model.materials.get(index))
        .and_then(|material| material.density)
        .unwrap_or(1000.0)
}

fn gas_properties(
    model: &Model,
    deck: &FluidDeck,
    material: Option<usize>,
    temperature: f64,
) -> Result<(f64, f64, f64), SolveError> {
    let data = fluid_material(model, deck, material)
        .or_else(|| deck.materials.values().next())
        .ok_or_else(|| {
            SolveError::Fluid("gas network element has no *FLUID CONSTANTS for its material".into())
        })?;
    let cp = interpolate_constant(&data.constants, temperature, |row| row.specific_heat)
        .ok_or_else(|| SolveError::Fluid("empty *FLUID CONSTANTS table".into()))?;
    let mu = interpolate_constant(&data.constants, temperature, |row| row.viscosity)
        .ok_or_else(|| SolveError::Fluid("empty *FLUID CONSTANTS table".into()))?;
    let r = data
        .gas_constant
        .ok_or_else(|| SolveError::Fluid("gas material has no *SPECIFIC GAS CONSTANT".into()))?;
    if cp <= 0.0 || mu <= 0.0 || r <= 0.0 || cp <= r {
        return Err(SolveError::Fluid(format!(
            "invalid gas properties cp={cp}, mu={mu}, R={r}"
        )));
    }
    Ok((cp, mu, r))
}

/// Smoothing parameter of the liquid `sqrt(2 q)` law.  It keeps the Newton
/// Jacobian invertible at zero head; the corresponding flow offset
/// `rho sqrt(2 eps)` is below 1e-4 kg/s for water.
const LIQUID_FLOW_EPS: f64 = 1.0e-8;

/// `rho sqrt(2 q)` with a C1 cubic patch around `q = 0`.
///
/// The patch is exact outside `|q| >= eps`, passes through the origin (so a
/// zero head still gives exactly zero flow) and has a finite derivative at
/// the origin (so the Newton Jacobian stays invertible).  Returns
/// `(flow, dflow/dq)`.
fn smooth_flow(rho: f64, q: f64) -> (f64, f64) {
    let eps = LIQUID_FLOW_EPS;
    if q >= eps {
        let root = (2.0 * q).sqrt();
        (rho * root, rho / root)
    } else if q <= -eps {
        let root = (-2.0 * q).sqrt();
        (-rho * root, rho / root)
    } else {
        let u = q / eps;
        let a = u.abs();
        let scale = rho * (2.0 * eps).sqrt();
        let value = scale * (a + 0.5 * a * a - 0.5 * a * a * a);
        let derivative = scale * (1.0 + a - 1.5 * a * a) / eps;
        if u >= 0.0 {
            (value, derivative)
        } else {
            (-value, derivative)
        }
    }
}

/// Flow and its pressure derivatives of one `liquidpipe.f` element.
///
/// Returns `(flow, dflow/dp1, dflow/dp2)`.  The flow is positive from local
/// node 1 to local node 3.  The branch selection is the one of
/// `liquidpipe.f` kflag=1: the forward coefficient `xkp` first, the reverse
/// coefficient `xkn` (flow negated) when the forward quotient is negative.
#[allow(clippy::too_many_arguments)]
fn liquid_flow_and_gradient(
    area1: f64,
    area2: f64,
    xk_fwd: f64,
    xk_rev: f64,
    rho: f64,
    p1: f64,
    p2: f64,
    z1: f64,
    z2: f64,
) -> (f64, f64, f64) {
    let xk1 = loss(area1);
    let xk2 = loss(area2);
    let head = (p1 - p2) / rho + (z1 - z2);
    let forward = head / (xk2 - xk1 + xk_fwd);
    let (q, sign, coefficient) = if forward >= 0.0 {
        (forward, 1.0, xk2 - xk1 + xk_fwd)
    } else {
        let coefficient = xk2 - xk1 - xk_rev;
        let reverse = head / coefficient;
        if reverse >= 0.0 {
            (reverse, -1.0, coefficient)
        } else {
            (0.0, 1.0, xk2 - xk1 + xk_fwd)
        }
    };
    let (magnitude, derivative) = smooth_flow(rho, q);
    let flow = sign * magnitude;
    let dflow_dhead = derivative / coefficient;
    let d1 = dflow_dhead / rho;
    (flow, d1, -d1)
}

/// Mark the "chamber" nodes of `initialnet.f`: a node belongs to a real
/// input/output element (total and static values coincide) or to more than two
/// gas pipes/restrictors.
fn chamber_flags(nodes: &[usize], elements: &[NetElement]) -> Vec<bool> {
    let n = nodes.len();
    let mut flags = vec![false; n];
    for (node, &model_node) in nodes.iter().enumerate() {
        let mut pipes = 0usize;
        let mut has_io = false;
        for element in elements {
            if !element.corners.iter().flatten().any(|&c| c == model_node) {
                continue;
            }
            // `initialnet.f` counts gas pipes and non-wall restrictors that
            // connect two real corners; every other element (including a
            // dummy `INOUT` with one missing corner) marks the node as a
            // chamber.
            if is_static_temperature_pipe(&element.law) {
                if element.corners[0].is_some() && element.corners[1].is_some() {
                    pipes += 1;
                }
            } else {
                has_io = true;
            }
        }
        flags[node] = has_io || pipes > 2;
    }
    flags
}

/// Interpolate a `(value, temperature)` table at `temperature`, clamping
/// outside the table like `ident` in `materialdata_tg.f`.
fn interpolate_density(rows: &[(f64, f64)], temperature: f64) -> Option<f64> {
    let (first_value, first_temperature) = *rows.first()?;
    if rows.len() == 1 || temperature <= first_temperature {
        return Some(first_value);
    }
    for pair in rows.windows(2) {
        let (a_value, a_temperature) = pair[0];
        let (b_value, b_temperature) = pair[1];
        if temperature <= b_temperature {
            let span = b_temperature - a_temperature;
            if span.abs() <= f64::EPSILON {
                return Some(b_value);
            }
            let t = (temperature - a_temperature) / span;
            return Some(a_value + t * (b_value - a_value));
        }
    }
    rows.last().map(|row| row.0)
}

/// `onedint` of `src/onedint.f` for `IART=2` (double quadratic) and
/// `IEXP=11` (linear extrapolation), the call used by
/// `src/two_phase_flow.f` for the Lockhart-Martinelli table.
fn onedint_quadratic(xe: &[f64], ye: &[f64], x: f64) -> f64 {
    let ne = xe.len();
    if ne == 0 {
        return 0.0;
    }
    if ne < 3 {
        // Linear fallback for the degenerate tables the routine rejects.
        let id = ident(xe, x);
        if id == 0 {
            return ye[0];
        }
        if id == ne {
            return ye[ne - 1];
        }
        return ye[id - 1] + (ye[id] - ye[id - 1]) * (x - xe[id - 1]) / (xe[id] - xe[id - 1]);
    }
    let ne1 = ne - 1;
    // L = first 1-based index with x < xe[L-1]; 0 if x >= last.
    let mut l = ne;
    let mut found = false;
    for (i, &xi) in xe.iter().enumerate() {
        if x < xi {
            l = i + 1;
            found = true;
            break;
        }
    }
    if !found {
        // Linear extrapolation beyond the last point.
        let xo = xe[ne1 - 1];
        let xz = xe[ne1 - 2] - xo;
        let xu = xe[ne1] - xo;
        let yo = ye[ne1 - 1];
        let yz = ye[ne1 - 2] - yo;
        let yu = ye[ne1] - yo;
        let rab = yu / xu + xu * ((yz - yu) / (xz - xu) - yu / xu) / xz;
        return yu + yo + (x - xu - xo) * rab;
    }
    if l == 1 {
        // Linear extrapolation before the first point.
        let xo = xe[1];
        let xu = xe[0] - xo;
        let yo = ye[1];
        let yu = ye[0] - yo;
        let xz = xe[2] - xo;
        let yz = ye[2] - yo;
        let rab = yu / xu + xu * ((yz - yu) / (xz - xu) - yu / xu) / xz;
        return yu + yo + (x - xu - xo) * rab;
    }
    let eq = |xx: f64, xu: f64, xz: f64, yu: f64, yz: f64| {
        yu + yu * (xx - xu) / xu + ((yz - yu) / (xz - xu) - yu / xu) * (xx - xu) * xx / xz
    };
    if l == 2 || l == ne {
        let (xo, xu, xz, yo, yu, yz) = if l == 2 {
            let xo = xe[1];
            (
                xo,
                xe[0] - xo,
                xe[2] - xo,
                ye[1],
                ye[0] - ye[1],
                ye[2] - ye[1],
            )
        } else {
            let xo = xe[ne1 - 1];
            (
                xo,
                xe[ne1 - 2] - xo,
                xe[ne1] - xo,
                ye[ne1 - 1],
                ye[ne1 - 2] - ye[ne1 - 1],
                ye[ne1] - ye[ne1 - 1],
            )
        };
        return eq(x - xo, xu, xz, yu, yz) + yo;
    }
    // Double quadratic interior: L is 1-based and > 2.
    let xo = xe[l - 2];
    let xu = xe[l - 3] - xo;
    let xz = xe[l - 1] - xo;
    let xd = xe[l] - xo;
    let yo = ye[l - 2];
    let yu = ye[l - 3] - yo;
    let yz = ye[l - 1] - yo;
    let yd = ye[l] - yo;
    let zw1 = eq(x - xo, xu, xz, yu, yz);
    let eqd = |xx: f64| yz * xx / xz + (yd / xd - yz / xz) * xx * (xx - xz) / (xd - xz);
    zw1 + (eqd(x - xo) - zw1) * (x - xo) / xz + yo
}

const TWO_PHASE_X: [f64; 17] = [
    0.01, 0.02, 0.04, 0.07, 0.10, 0.20, 0.40, 0.70, 1.00, 2.00, 4.00, 7.00, 10.0, 20.0, 40.0, 70.0,
    100.0,
];
const TWO_PHASE_F: [f64; 17] = [
    1.28, 1.37, 1.54, 1.71, 1.85, 2.23, 2.83, 3.53, 4.20, 6.20, 9.50, 13.7, 17.5, 29.5, 51.5, 82.0,
    111.0,
];

/// Lockhart-Martinelli two-phase multiplier of `src/two_phase_flow.f` for a
/// gas pipe (`lambda_corrected = lambda_air * phi`).
#[allow(clippy::too_many_arguments)]
fn two_phase_multiplier(
    model: &Model,
    deck: &FluidDeck,
    oil_material: Option<usize>,
    oil_flow: f64,
    air_flow: f64,
    air_viscosity: f64,
    gas_constant: f64,
    total_pressure: f64,
    static_temperature: f64,
) -> Option<f64> {
    let oil_index = oil_material?;
    let oil = model.materials.get(oil_index)?;
    let data = deck.material(&oil.name)?;
    if air_flow.abs() <= 1.0e-30 || static_temperature <= 0.0 || total_pressure <= 0.0 {
        return None;
    }
    let dvi_oil = interpolate_constant(&data.constants, static_temperature, |row| row.viscosity)?;
    let rho_oil = interpolate_density(&data.density, static_temperature)?;
    let rho_air = total_pressure / (gas_constant * static_temperature);
    if rho_oil <= 0.0 || rho_air <= 0.0 || dvi_oil <= 0.0 || air_viscosity <= 0.0 {
        return None;
    }
    let nue_air = air_viscosity / rho_air;
    let nue_oil = dvi_oil / rho_oil;
    let x = (oil_flow / air_flow).abs()
        * (rho_air / rho_oil).powf(0.553)
        * (nue_oil / nue_air).powf(0.111);
    Some(onedint_quadratic(&TWO_PHASE_X, &TWO_PHASE_F, x))
}

/// Result of the local gas-pipe solve of one element.
struct GasElementState {
    /// Signed flow from local node 1 to local node 3.
    flow: f64,
    /// Local index (0/1) of the high-pressure side.
    high: usize,
    /// High-to-low Fanno solution.
    solution: ccx_fluid::FannoSolution,
}

/// Solve one gas pipe with the gas properties evaluated at the mean static
/// temperature.
///
/// `src/mafillnet.f` calls `materialdata_tg` at `(Ts1+Ts2)/2`, i.e. the
/// viscosity, specific heat and thus `kappa` and the friction factor depend on
/// the static temperatures that in turn follow from the mass flow.  The
/// original solves this coupled system inside its Newton iteration; here the
/// inner fixed point is iterated to convergence (under-relaxed by 0.5) so the
/// element law reproduces the reference mass flows (`gaspipe5`, `gaspipe1`).
fn gas_element_state(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    pressure: [f64; 2],
    temperature: [f64; 2],
    chamber: [bool; 2],
) -> Result<GasElementState, SolveError> {
    let NetworkLaw::Gas {
        area,
        diameter,
        length,
        roughness,
        form_factor,
        adiabatic,
        material,
        oil_flow,
        oil_material,
    } = &element.law
    else {
        return Err(SolveError::Fluid(
            "gas_element_state called for a non-gas element".into(),
        ));
    };
    let high = usize::from(pressure[1] > pressure[0]);
    let low = 1 - high;
    let mode = if *adiabatic {
        ccx_fluid::FannoMode::Adiabatic
    } else {
        ccx_fluid::FannoMode::Isothermal
    };
    if (pressure[high] - pressure[low]).abs() <= f64::EPSILON * pressure[high] {
        return Ok(GasElementState {
            flow: 0.0,
            high,
            solution: ccx_fluid::FannoSolution {
                mass_flow: 0.0,
                mach_inlet: 0.0,
                mach_outlet: 0.0,
                static_temperature_inlet: temperature[high],
                static_temperature_outlet: temperature[high],
                total_temperature_outlet: temperature[high],
                choked: false,
            },
        });
    }
    let total = temperature[high];
    if !total.is_finite() || total <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "element {}: non-positive gas total temperature {total}",
            model.elements[element.model_index].id
        )));
    }
    let mut property_temperature = total;
    let mut multiplier = 1.0_f64;
    let mut last: Option<ccx_fluid::FannoSolution> = None;
    for _ in 0..200 {
        let (cp, mu, r) = gas_properties(model, deck, *material, property_temperature)?;
        let pipe = ccx_fluid::FannoPipe {
            area: *area,
            diameter: *diameter,
            length: *length,
            roughness: *roughness,
            form_factor: *form_factor,
            gas_constant: r,
            specific_heat: cp,
            viscosity: mu,
            friction_law: ccx_fluid::FrictionLaw::Colebrook,
            friction_multiplier: multiplier,
        };
        let inlet = ccx_fluid::GasState {
            pressure: pressure[high],
            temperature: total,
            mass_flow: 0.0,
        };
        let solution = ccx_fluid::fanno_solution(&pipe, &inlet, pressure[low], mode)
            .map_err(|error| SolveError::Fluid(error.to_string()))?;
        let mean_static = 0.5
            * (if chamber[high] {
                total
            } else {
                solution.static_temperature_inlet
            } + if chamber[low] {
                total
            } else {
                solution.static_temperature_outlet
            });
        let phi = if *oil_flow > 0.0 {
            two_phase_multiplier(
                model,
                deck,
                *oil_material,
                *oil_flow,
                solution.mass_flow,
                mu,
                r,
                pressure[high],
                solution.static_temperature_inlet,
            )
            .unwrap_or(1.0)
        } else {
            1.0
        };
        let temperature_done = (mean_static - property_temperature).abs()
            <= 1.0e-10 * property_temperature.abs().max(1.0);
        let oil_done = (phi - multiplier).abs() <= 1.0e-10 * multiplier.max(1.0);
        last = Some(solution);
        if temperature_done && oil_done {
            break;
        }
        property_temperature = 0.5 * (property_temperature + mean_static);
        multiplier = 0.5 * (multiplier + phi);
    }
    let solution = last.ok_or_else(|| {
        SolveError::Fluid(format!(
            "element {}: gas property iteration failed",
            model.elements[element.model_index].id
        ))
    })?;
    Ok(GasElementState {
        flow: if high == 0 {
            solution.mass_flow
        } else {
            -solution.mass_flow
        },
        high,
        solution,
    })
}

/// `zeta` of a restrictor, including the `OIL=` two-phase correction of
/// `src/restrictor.f` / `src/two_phase_flow.f`.
#[allow(clippy::too_many_arguments)]
fn restrictor_zeta_with_oil(
    model: &Model,
    deck: &FluidDeck,
    kind: ccx_fluid::RestrictorKind,
    geometry: &ccx_fluid::RestrictorGeometry,
    material: Option<usize>,
    oil_material: Option<usize>,
    oil_flow: f64,
    air_flow: f64,
    total_pressure: f64,
    total_temperature: f64,
    mu: f64,
    r: f64,
    kappa: f64,
    reynolds: f64,
) -> Result<f64, SolveError> {
    let zeta_air = ccx_fluid::restrictor_zeta(kind, geometry, reynolds)
        .map_err(|error| SolveError::Fluid(error.to_string()))?;
    if oil_flow.abs() <= 1.0e-30 {
        return Ok(zeta_air);
    }
    let Some(oil_index) = oil_material else {
        return Ok(zeta_air);
    };
    let Some(oil) = model.materials.get(oil_index) else {
        return Ok(zeta_air);
    };
    let Some(data) = deck.material(&oil.name) else {
        return Ok(zeta_air);
    };
    // Static temperature used by `two_phase_flow.f`: `A1` for the long
    // orifice and the Miller bend, `min(A1, A2)` otherwise.
    let area = if matches!(
        kind,
        ccx_fluid::RestrictorKind::LongOrificeIdelchik | ccx_fluid::RestrictorKind::BendMiller
    ) {
        geometry.area1
    } else {
        geometry.area1.min(geometry.area2)
    };
    let t1 = ccx_fluid::ts_calc(air_flow, total_temperature, total_pressure, area, kappa, r)
        .map_err(|error| SolveError::Fluid(error.to_string()))?;
    let dvi_oil = match interpolate_constant(&data.constants, t1, |row| row.viscosity) {
        Some(value) => value,
        None => return Ok(zeta_air),
    };
    let Some(rho_oil) = interpolate_density(&data.density, t1) else {
        return Ok(zeta_air);
    };
    if t1 <= 0.0 || rho_oil <= 0.0 || dvi_oil <= 0.0 || mu <= 0.0 {
        return Ok(zeta_air);
    }
    let rho_air = total_pressure / (r * t1);
    if rho_air <= 0.0 {
        return Ok(zeta_air);
    }
    let air = air_flow.abs();
    if matches!(
        kind,
        ccx_fluid::RestrictorKind::LongOrificeIdelchik | ccx_fluid::RestrictorKind::BendMiller
    ) {
        let a1 = geometry.area1;
        let d = (a1 / std::f64::consts::PI).sqrt();
        let mpg = air + oil_flow.abs();
        if mpg <= 0.0 {
            return Ok(zeta_air);
        }
        let xp = air / mpg;
        let xpm2 = (mpg / air).powi(2);
        let dvi_h = dvi_oil * mu / ((dvi_oil - mu) * xp + mu);
        let reynolds_h = mpg * d / (a1 * dvi_h);
        let zeta_h = ccx_fluid::restrictor_zeta(kind, geometry, reynolds_h)
            .map_err(|error| SolveError::Fluid(error.to_string()))?;
        let rho_q = rho_oil / rho_air;
        let phi = if kind == ccx_fluid::RestrictorKind::LongOrificeIdelchik {
            let auxphi = (1.0 + xp * (rho_q.powf(1.0 / 6.0) - 1.0))
                * (1.0 + xp * (rho_q.powf(5.0 / 6.0) - 1.0));
            auxphi * xpm2 / rho_q
        } else {
            let theta = geometry.angle;
            let rad = geometry.length;
            let f =
                (1.0 + 2.2 * theta / 90.0 / (zeta_h * (2.0 + rad / d))) * xp * (1.0 - xp) + xp * xp;
            let auxphi = 1.0 + (rho_q - 1.0) * f;
            auxphi * xpm2 / rho_q
        };
        return Ok(phi * zeta_h);
    }
    // Every other restrictor uses the Lockhart-Martinelli multiplier.
    let _ = material;
    let phi = two_phase_multiplier(
        model,
        deck,
        oil_material,
        oil_flow,
        air_flow,
        mu,
        r,
        total_pressure,
        t1,
    )
    .unwrap_or(1.0);
    Ok(phi * zeta_air)
}

/// Mass flow of the `restrictor.f` element equation for a fixed `zeta`.
#[allow(clippy::too_many_arguments)]
fn restrictor_law_flow(
    pressure_high: f64,
    pressure_low: f64,
    total_high: f64,
    total_low: f64,
    area_high: f64,
    area_low: f64,
    kappa: f64,
    gas_constant: f64,
    zeta: f64,
    flow_guess: f64,
) -> f64 {
    if zeta <= 1.0e-10 || pressure_high <= 0.0 || pressure_low <= 0.0 {
        return 0.0;
    }
    let kp1 = kappa + 1.0;
    let km1 = kappa - 1.0;
    let kdkm1 = kappa / km1;
    let ratio_crit = (0.5 * kp1).powf(zeta * kdkm1);
    let qred_crit = (kappa / gas_constant).sqrt() * (1.0 + 0.5 * km1).powf(-0.5 * kp1 / km1);
    let ratio = (pressure_high / pressure_low).max(1.0);
    let qred1 = |ratio: f64| -> f64 {
        (kappa / gas_constant).sqrt()
            * ratio.powf(-0.5 * kp1 / (kappa * zeta))
            * (2.0 / km1 * (ratio.powf(km1 / (kappa * zeta)) - 1.0))
                .max(0.0)
                .sqrt()
    };
    if area_high <= area_low {
        let ratio = ratio.min(ratio_crit);
        let q1 = qred1(ratio);
        let q2 = ratio * area_high / area_low * q1;
        if q2 < qred_crit {
            if q1 < qred_crit {
                area_high * pressure_high * q1 / total_high.sqrt()
            } else {
                area_high * pressure_high * qred_crit / total_high.sqrt()
            }
        } else {
            let pt2_lim = ccx_fluid::pt2_lim(pressure_high, area_low, area_high, kappa, zeta);
            let lim_ratio = (pressure_high / pt2_lim).max(1.0);
            let q1_lim = qred1(lim_ratio);
            area_high * pressure_high * q1_lim / total_high.sqrt()
        }
    } else {
        let qred2 = flow_guess.abs() * total_low.sqrt() / (area_low * pressure_low);
        if qred2 < qred_crit && ratio < ratio_crit {
            area_low * pressure_low * qred1(ratio) / total_high.sqrt()
        } else {
            area_low * (pressure_high / ratio_crit) * qred_crit / total_high.sqrt()
        }
    }
}

/// Gas restrictor flow with the `restrictor.f` kflag=2 Reynolds iteration.
#[allow(clippy::too_many_arguments)]
fn restrictor_element_flow(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    kind: ccx_fluid::RestrictorKind,
    geometry: &ccx_fluid::RestrictorGeometry,
    material: Option<usize>,
    oil_flow: f64,
    oil_material: Option<usize>,
    pressure: [f64; 2],
    temperature: [f64; 2],
) -> Result<f64, SolveError> {
    let high = usize::from(pressure[1] > pressure[0]);
    let low = 1 - high;
    let p_high = pressure[high];
    let p_low = pressure[low];
    let tt_high = temperature[high];
    let tt_low = temperature[low];
    if p_high <= 0.0 || p_low <= 0.0 || tt_high <= 0.0 || tt_low <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "element {}: non-positive restrictor pressure/temperature",
            model.elements[element.model_index].id
        )));
    }
    let (area_high, area_low) = if high == 0 {
        (geometry.area1, geometry.area2)
    } else {
        (geometry.area2, geometry.area1)
    };
    if area_high <= 0.0 || area_low <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "element {}: restrictor with non-positive area",
            model.elements[element.model_index].id
        )));
    }
    let d = geometry.diameter;
    let re_area = area_high.min(area_low);
    let sign = if high == 0 { 1.0 } else { -1.0 };

    // Isentropic start (`zeta = 1`).
    let (cp0, _mu0, r0) = gas_properties(model, deck, material, 0.5 * (tt_high + tt_low))?;
    let kappa0 = cp0 / (cp0 - r0);
    let mut flow = restrictor_law_flow(
        p_high, p_low, tt_high, tt_low, area_high, area_low, kappa0, r0, 1.0, 1.0e-6,
    );
    let mut property_temperature = 0.5 * (tt_high + tt_low);

    for _ in 0..40 {
        let (cp, mu, r) = gas_properties(model, deck, material, property_temperature)?;
        let kappa = cp / (cp - r);
        // Solve q = F(q) with frozen gas properties: `zeta` depends on q
        // through the Reynolds number, so use a bracketed bisection.
        let qred_crit = (kappa / r).sqrt()
            * (1.0 + 0.5 * (kappa - 1.0)).powf(-0.5 * (kappa + 1.0) / (kappa - 1.0));
        let q_max = area_high.min(area_low) * p_high * qred_crit / tt_high.sqrt();
        let eval = |q: f64| -> Result<f64, SolveError> {
            let reynolds = if d > 0.0 {
                q.abs() * d / (mu * re_area)
            } else {
                0.0
            };
            let zeta = restrictor_zeta_with_oil(
                model,
                deck,
                kind,
                geometry,
                material,
                oil_material,
                oil_flow,
                q,
                p_high,
                tt_high,
                mu,
                r,
                kappa,
                reynolds,
            )?;
            Ok(restrictor_law_flow(
                p_high, p_low, tt_high, tt_low, area_high, area_low, kappa, r, zeta, q,
            ))
        };
        let mut lo = 0.0_f64;
        let mut hi = (2.0 * q_max).max(1.0e-20);
        let mut g_hi = hi - eval(hi)?;
        let mut guard = 0;
        while g_hi <= 0.0 && guard < 60 {
            hi *= 2.0;
            g_hi = hi - eval(hi)?;
            guard += 1;
        }
        if g_hi <= 0.0 {
            return Err(SolveError::Fluid(format!(
                "element {}: restrictor flow could not be bracketed",
                model.elements[element.model_index].id
            )));
        }
        for _ in 0..70 {
            let mid = 0.5 * (lo + hi);
            let g = mid - eval(mid)?;
            if g > 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
            if hi - lo <= 1.0e-13 * hi.max(1.0) {
                break;
            }
        }
        let new_flow = 0.5 * (lo + hi);
        let t1 = ccx_fluid::ts_calc(new_flow, tt_high, p_high, area_high, kappa, r)
            .map_err(|error| SolveError::Fluid(error.to_string()))?;
        let t2 = ccx_fluid::ts_calc(new_flow, tt_low, p_low, area_low, kappa, r)
            .map_err(|error| SolveError::Fluid(error.to_string()))?;
        let mean = 0.5 * (t1 + t2);
        let flow_done = (new_flow - flow).abs() <= 1.0e-10 * new_flow.abs().max(1.0e-30);
        let temperature_done =
            (mean - property_temperature).abs() <= 1.0e-9 * property_temperature.abs().max(1.0);
        flow = new_flow;
        if flow_done && temperature_done {
            break;
        }
        property_temperature = 0.5 * (property_temperature + mean);
    }
    Ok(sign * flow)
}

/// Mass flow through one element for given end pressures/temperatures and
/// gravity heads.
///
/// Positive means from local node 1 to local node 3.
fn element_flow(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    pressure: [f64; 2],
    temperature: [f64; 2],
    z: [f64; 2],
) -> Result<f64, SolveError> {
    if element.open {
        return Ok(0.0);
    }
    match &element.law {
        NetworkLaw::Open => Ok(0.0),
        NetworkLaw::Gas { .. } => {
            Ok(
                gas_element_state(model, deck, element, pressure, temperature, element.chamber)?
                    .flow,
            )
        }
        NetworkLaw::RotatingGas {
            area1,
            area2,
            length,
            roughness,
            form_factor,
            diameter1,
            diameter2,
            radius1,
            radius2,
            omega,
            material,
        } => {
            // `mafillnet.f` evaluates cp and the viscosity at the mean
            // *static* temperature of the two ends.  Iterate that mean
            // together with the rotating-pipe flow solve.
            let (mut cp, mut mu, r) = gas_properties(
                model,
                deck,
                *material,
                0.5 * (temperature[0] + temperature[1]),
            )?;
            let mut flow = 0.0;
            for _ in 0..60 {
                let pipe = ccx_fluid::RotatingPipe {
                    area1: *area1,
                    area2: *area2,
                    length: *length,
                    roughness: *roughness,
                    form_factor: *form_factor,
                    diameter1: *diameter1,
                    diameter2: *diameter2,
                    radius1: *radius1,
                    radius2: *radius2,
                    omega: *omega,
                    gas_constant: r,
                    specific_heat: cp,
                    viscosity: mu,
                };
                let solution = pipe
                    .mass_flow(pressure[0], pressure[1], temperature[0], temperature[1])
                    .map_err(|error| SolveError::Fluid(error.to_string()))?;
                flow = solution.mass_flow;
                let kappa = cp / (cp - r);
                let ts0 = if element.chamber[0] {
                    temperature[0]
                } else {
                    ccx_fluid::ts_calc(flow.abs(), temperature[0], pressure[0], *area1, kappa, r)
                        .unwrap_or(temperature[0])
                };
                let ts1 = if element.chamber[1] {
                    temperature[1]
                } else {
                    ccx_fluid::ts_calc(flow.abs(), temperature[1], pressure[1], *area2, kappa, r)
                        .unwrap_or(temperature[1])
                };
                let (cp_new, mu_new, _) =
                    gas_properties(model, deck, *material, 0.5 * (ts0 + ts1))?;
                let done = (cp_new - cp).abs() <= 1.0e-9 * cp.max(1.0)
                    && (mu_new - mu).abs() <= 1.0e-9 * mu.max(1.0e-30);
                cp = 0.5 * (cp + cp_new);
                mu = 0.5 * (mu + mu_new);
                if done {
                    break;
                }
            }
            Ok(flow)
        }
        NetworkLaw::Liquid {
            area1,
            area2,
            xk_fwd,
            xk_rev,
            length: _,
            manning: _,
            diameter: _,
            roughness: _,
            form_factor: _,
            material,
            flexible: _,
        } => {
            let rho = density_of(model, *material);
            if rho <= 0.0 {
                return Err(SolveError::Fluid("liquid network has no *DENSITY".into()));
            }
            let (flow, _, _) = liquid_flow_and_gradient(
                *area1,
                *area2,
                *xk_fwd,
                *xk_rev,
                rho,
                pressure[0],
                pressure[1],
                z[0],
                z[1],
            );
            Ok(flow)
        }
        NetworkLaw::Orifice { area, material } => {
            let (cp, _mu, r) = gas_properties(model, deck, *material, temperature[0])?;
            let kappa = cp / (cp - r);
            let (p1, p2, t1, sign) = if pressure[0] >= pressure[1] {
                (pressure[0], pressure[1], temperature[0], 1.0)
            } else {
                (pressure[1], pressure[0], temperature[1], -1.0)
            };
            if p1 <= 0.0 || p2 <= 0.0 || t1 <= 0.0 {
                return Err(SolveError::Fluid(format!(
                    "element {}: non-positive orifice pressure/temperature",
                    model.elements[element.model_index].id
                )));
            }
            let ratio = p2 / p1;
            let critical = (2.0 / (kappa + 1.0)).powf(kappa / (kappa - 1.0));
            let flow = if ratio > critical {
                p1 * area
                    * (2.0 * kappa / (kappa - 1.0) / r
                        * ratio.powf(2.0 / kappa)
                        * (1.0 - ratio.powf((kappa - 1.0) / kappa)))
                    .sqrt()
                    / t1.sqrt()
            } else {
                p1 * area
                    * (kappa / r).sqrt()
                    * (2.0 / (kappa + 1.0)).powf((kappa + 1.0) / (2.0 * (kappa - 1.0)))
                    / t1.sqrt()
            };
            Ok(sign * flow)
        }
        NetworkLaw::Restrictor {
            kind,
            geometry,
            material,
            oil_flow,
            oil_material,
        } => restrictor_element_flow(
            model,
            deck,
            element,
            *kind,
            geometry,
            *material,
            *oil_flow,
            *oil_material,
            pressure,
            temperature,
        ),
        NetworkLaw::GateValve { .. } => Err(SolveError::Fluid(format!(
            "element {}: a gate valve with unknown opening requires the mixed \
             network solver",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::AbsoluteRelative { .. } => Err(SolveError::Fluid(format!(
            "element {}: ABSOLUTE TO RELATIVE / RELATIVE TO ABSOLUTE requires \
             the mixed pressure/temperature network solver",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::Vortex { .. } => Err(SolveError::Fluid(format!(
            "element {}: VORTEX requires the mixed pressure/temperature \
             network solver",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::UserP1 { coefficient, .. } => {
            let high = usize::from(pressure[1] > pressure[0]);
            let low = 1 - high;
            let value = coefficient * (pressure[high] - pressure[low]).max(0.0).sqrt();
            Ok(if high == 0 { value } else { -value })
        }
        NetworkLaw::Moehring { .. } => Err(SolveError::Fluid(format!(
            "element {}: MOEHRING requires the mixed pressure/temperature \
             network solver",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::Branch { .. } => Err(SolveError::Fluid(format!(
            "element {}: a branch element must be evaluated together with its \
             two legs",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::Channel { .. } => Err(SolveError::Fluid(format!(
            "element {}: a channel element reached the pressurised network flow routine",
            model.elements[element.model_index].id
        ))),
        NetworkLaw::CarbonSeal {
            diameter,
            gap,
            length,
            material,
        } => {
            let high = usize::from(pressure[1] > pressure[0]);
            let low = 1 - high;
            let (cp, mu, r) = gas_properties(model, deck, *material, temperature[high])?;
            let _ = cp;
            let flow = ccx_fluid::carbon_seal_mass_flow(
                *diameter,
                *gap,
                *length,
                pressure[high],
                pressure[low],
                temperature[high],
                r,
                mu,
            );
            Ok(if high == 0 { flow } else { -flow })
        }
        NetworkLaw::Characteristic { table, .. } => {
            let high = usize::from(pressure[1] > pressure[0]);
            let low = 1 - high;
            let flow = table.mass_flow(pressure[high], pressure[low], temperature[high]);
            Ok(if high == 0 { flow } else { -flow })
        }
        NetworkLaw::Preswirl {
            area,
            number,
            table_x,
            table_y,
            material,
            ..
        } => {
            let high = usize::from(pressure[1] > pressure[0]);
            let low = 1 - high;
            let (cp, _mu, r) = gas_properties(model, deck, *material, temperature[high])?;
            let kappa = cp / (cp - r);
            let cd = ccx_fluid::preswirl_discharge_coefficient(
                pressure[low] / pressure[high],
                *number,
                table_x,
                table_y,
            );
            let flow = ccx_fluid::isentropic_mass_flow(
                *area,
                cd,
                pressure[high],
                pressure[low],
                temperature[high],
                r,
                kappa,
            );
            Ok(if high == 0 { flow } else { -flow })
        }
        NetworkLaw::Labyrinth {
            kind,
            geometry,
            material,
        } => {
            let high = usize::from(pressure[1] > pressure[0]);
            let low = 1 - high;
            let (cp, mu, r) = gas_properties(model, deck, *material, temperature[high])?;
            let kappa = cp / (cp - r);
            let flow = geometry.mass_flow(
                *kind,
                pressure[high],
                pressure[low],
                temperature[high],
                r,
                kappa,
                mu,
            );
            Ok(if high == 0 { flow } else { -flow })
        }
        NetworkLaw::Pump {
            curve,
            dg,
            material,
        } => {
            let rho = density_of(model, *material);
            if rho <= 0.0 {
                return Err(SolveError::Fluid("liquid pump has no *DENSITY".into()));
            }
            // `dh = ( (z2 - z1) + (p2 - p1)/rho ) / dg` with `z = -g.x`.
            let head = (z[1] - z[0] + (pressure[1] - pressure[0]) / rho) / dg.max(1.0e-30);
            let volumetric = curve.volumetric_flow(head);
            Ok(rho * volumetric)
        }
        NetworkLaw::MassFlowPercent { .. } => Err(SolveError::Fluid(format!(
            "element {}: MASSFLOWPERCENT reached the single-element flow routine",
            model.elements[element.model_index].id
        ))),
    }
}

/// Other corner (`junction` is one of the two) of a network element.
fn other_corner(element: &NetElement, junction: usize) -> Option<usize> {
    match (element.corners[0], element.corners[1]) {
        (Some(a), Some(b)) if a == junction => Some(b),
        (Some(a), Some(b)) if b == junction => Some(a),
        _ => None,
    }
}

/// Evaluate the two legs of every branch joint/split together.
///
/// `zeta_calc.f` computes the loss coefficient of a leg from the volumetric
/// flows of the main pipe and of *both* legs, so a branch cannot be evaluated
/// by [`element_flow`] alone.
#[allow(clippy::too_many_arguments)]
fn compute_branch_flows(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    pressure: &[f64],
    temperature: &[f64],
    z: &[f64],
    flows: &mut [f64],
) -> Result<(), SolveError> {
    for element in &network.elements {
        let NetworkLaw::Branch {
            kind,
            main,
            leg1,
            leg2,
            geometry,
            material,
            liquid,
        } = &element.law
        else {
            continue;
        };
        // Both leg elements share the same law; process the group once.
        if model.elements[element.model_index].id != *leg1 as i32 {
            continue;
        }
        let (Some(&main_index), Some(&leg1_index), Some(&leg2_index)) = (
            network.element_ids.get(&(*main as i32)),
            network.element_ids.get(&(*leg1 as i32)),
            network.element_ids.get(&(*leg2 as i32)),
        ) else {
            return Err(SolveError::Fluid(format!(
                "element {}: branch references an element outside the network",
                model.elements[element.model_index].id
            )));
        };
        let main_element = &network.elements[main_index];
        let leg1_element = &network.elements[leg1_index];
        let leg2_element = &network.elements[leg2_index];
        let corners = [
            main_element.corners,
            leg1_element.corners,
            leg2_element.corners,
        ];
        let mut junction = None;
        for node in corners[0].iter().flatten() {
            if corners[1].iter().flatten().any(|other| other == node)
                && corners[2].iter().flatten().any(|other| other == node)
            {
                junction = Some(*node);
                break;
            }
        }
        let Some(junction) = junction else {
            return Err(SolveError::Fluid(format!(
                "element {}: branch elements do not share a junction node",
                model.elements[element.model_index].id
            )));
        };
        let (Some(junction_index), Some(_outer0), Some(outer1), Some(outer2)) = (
            network.index(junction),
            other_corner(main_element, junction).and_then(|node| network.index(node)),
            other_corner(leg1_element, junction).and_then(|node| network.index(node)),
            other_corner(leg2_element, junction).and_then(|node| network.index(node)),
        ) else {
            return Err(SolveError::Fluid(format!(
                "element {}: branch junction is not part of the network",
                model.elements[element.model_index].id
            )));
        };
        // Main-pipe flow from its own law.
        let (Some(mc1), Some(mc3)) = (
            main_element.corners[0].and_then(|node| network.index(node)),
            main_element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        let q0 = element_flow(
            model,
            deck,
            main_element,
            [pressure[mc1], pressure[mc3]],
            [temperature[mc1], temperature[mc3]],
            [z[mc1], z[mc3]],
        )?;
        if *liquid {
            let rho = density_of(model, *material);
            if rho <= 0.0 {
                return Err(SolveError::Fluid(format!(
                    "element {}: liquid branch has no *DENSITY",
                    model.elements[element.model_index].id
                )));
            }
            let liquid_legs = [
                (leg1_element, 1usize, geometry.area1),
                (leg2_element, 2usize, geometry.area2),
            ];
            let junction_sign = |candidate: &NetElement| -> f64 {
                if candidate.corners[0].and_then(|node| network.index(node)) == Some(junction_index)
                {
                    1.0
                } else if candidate.corners[1].and_then(|node| network.index(node))
                    == Some(junction_index)
                {
                    -1.0
                } else {
                    0.0
                }
            };
            let s0 = junction_sign(main_element);
            let s1 = junction_sign(leg1_element);
            let s2 = junction_sign(leg2_element);
            let flow_of = |qq: [f64; 2]| -> [f64; 2] {
                let mut out = [0.0_f64; 2];
                for (i, (leg, leg_number, area)) in liquid_legs.iter().enumerate() {
                    let Some(c1) = leg.corners[0].and_then(|node| network.index(node)) else {
                        continue;
                    };
                    let Some(c3) = leg.corners[1].and_then(|node| network.index(node)) else {
                        continue;
                    };
                    let zeta = ccx_fluid::branch_zeta(
                        *kind,
                        geometry,
                        *leg_number,
                        q0.abs(),
                        qq[0].abs(),
                        qq[1].abs(),
                    );
                    let xk = zeta / (area * area);
                    let (flow, _, _) = liquid_flow_and_gradient(
                        *area,
                        *area,
                        xk,
                        xk,
                        rho,
                        pressure[c1],
                        pressure[c3],
                        z[c1],
                        z[c3],
                    );
                    out[i] = flow;
                }
                out
            };
            let area_sum = (geometry.area1 + geometry.area2).max(1.0e-30);
            let mut q = [0.0_f64; 2];
            for (i, (leg, _, area)) in liquid_legs.iter().enumerate() {
                let Some(c1) = leg.corners[0].and_then(|node| network.index(node)) else {
                    continue;
                };
                let Some(c3) = leg.corners[1].and_then(|node| network.index(node)) else {
                    continue;
                };
                let (nominal, _, _) = liquid_flow_and_gradient(
                    *area,
                    *area,
                    1.0 / (area * area),
                    1.0 / (area * area),
                    rho,
                    pressure[c1],
                    pressure[c3],
                    z[c1],
                    z[c3],
                );
                let sign = if nominal >= 0.0 { 1.0 } else { -1.0 };
                q[i] = sign * q0.abs() * area / area_sum;
            }
            let solve = |seed: [f64; 2]| -> ([f64; 2], f64) {
                let mut q = seed;
                let mut best = q;
                let mut best_norm = f64::INFINITY;
                for _ in 0..60 {
                    let f = flow_of(q);
                    let residual = [q[0] - f[0], q[1] - f[1]];
                    let norm = residual[0].abs().max(residual[1].abs());
                    if norm < best_norm {
                        best_norm = norm;
                        best = q;
                    }
                    if norm <= 1.0e-10 * q0.abs().max(1.0e-30) {
                        break;
                    }
                    let h0 = (1.0e-6 * q[0].abs()).max(1.0e-9);
                    let h1 = (1.0e-6 * q[1].abs()).max(1.0e-9);
                    let fp0 = flow_of([q[0] + h0, q[1]]);
                    let fp1 = flow_of([q[0], q[1] + h1]);
                    let a00 = 1.0 - (fp0[0] - f[0]) / h0;
                    let a01 = -(fp1[0] - f[0]) / h1;
                    let a10 = -(fp0[1] - f[1]) / h0;
                    let a11 = 1.0 - (fp1[1] - f[1]) / h1;
                    let det = a00 * a11 - a01 * a10;
                    if det.abs() <= 1.0e-30 {
                        break;
                    }
                    let d0 = (-residual[0] * a11 + a01 * residual[1]) / det;
                    let d1 = (a10 * residual[0] - a00 * residual[1]) / det;
                    if !d0.is_finite() || !d1.is_finite() {
                        break;
                    }
                    let mut step = 1.0;
                    let mut accepted = false;
                    for _ in 0..20 {
                        let trial = [q[0] + step * d0, q[1] + step * d1];
                        let ft = flow_of(trial);
                        let trial_norm = (trial[0] - ft[0]).abs().max((trial[1] - ft[1]).abs());
                        if trial_norm < norm {
                            q = trial;
                            accepted = true;
                            break;
                        }
                        step *= 0.5;
                    }
                    if !accepted {
                        break;
                    }
                }
                (best, best_norm)
            };
            let imposed = bc
                .open_flow
                .iter()
                .flatten()
                .chain(bc.injection.iter())
                .fold(0.0_f64, |scale, value| scale.max(value.abs()));
            let base = q0.abs().max(imposed);
            let seeds = [
                q,
                [0.15 * base, 0.85 * base],
                [0.30 * base, 0.70 * base],
                [0.50 * base, 0.50 * base],
                [0.70 * base, 0.30 * base],
                [0.85 * base, 0.15 * base],
            ];
            let mut best_q = q;
            let mut best_score = f64::INFINITY;
            for (seed_index, seed) in seeds.into_iter().enumerate() {
                let (root, norm) = solve(seed);
                let balance = (s0 * q0 + s1 * root[0] + s2 * root[1]).abs();
                let score = balance + 1.0e-6 * norm + 1.0e-12 * seed_index as f64;
                if score < best_score {
                    best_score = score;
                    best_q = root;
                }
            }
            // Use the flow-law values at the selected split: if the local
            // 2x2 Newton did not reach a fixed point, the junction
            // continuity residual still sees the pressure dependence and
            // pushes the Newton towards the physical pressure drop.
            let final_q = flow_of(best_q);
            flows[leg1_index] = final_q[0];
            flows[leg2_index] = final_q[1];
            continue;
        }
        let legs = [
            (leg1_index, leg1_element, 1usize, geometry.area1, outer1),
            (leg2_index, leg2_element, 2usize, geometry.area2, outer2),
        ];
        let leg_pressures = |leg: &NetElement| -> Option<(f64, f64, f64, f64, f64)> {
            let c1 = leg.corners[0].and_then(|node| network.index(node))?;
            let c3 = leg.corners[1].and_then(|node| network.index(node))?;
            if pressure[c1] >= pressure[c3] {
                Some((
                    pressure[c1],
                    pressure[c3],
                    temperature[c1],
                    temperature[c3],
                    1.0,
                ))
            } else {
                Some((
                    pressure[c3],
                    pressure[c1],
                    temperature[c3],
                    temperature[c1],
                    -1.0,
                ))
            }
        };
        // Start from a split of the main flow; the low-flow fixed point of
        // the branch equations is spurious (`branchjoint1`).  Solve the two
        // coupled leg equations with a damped 2x2 Newton.
        let area_sum = (geometry.area1 + geometry.area2).max(1.0e-30);
        let mut q = [0.0_f64; 2];
        for (i, (_, leg, _, area, _)) in legs.iter().enumerate() {
            let Some((_ph, _pl, _th, _tl, sign)) = leg_pressures(leg) else {
                continue;
            };
            q[i] = sign * q0.abs() * area / area_sum;
        }
        let pt = pressure[junction_index];
        let areas = [geometry.area0, geometry.area1, geometry.area2];
        let totals = [
            temperature[junction_index],
            temperature[outer1],
            temperature[outer2],
        ];
        let eval = |qq: [f64; 2]| -> Result<[f64; 2], SolveError> {
            let mut out = [0.0_f64; 2];
            for (i, (_, leg, leg_number, area, outer)) in legs.iter().enumerate() {
                let Some((ph, pl, th, tl, sign)) = leg_pressures(leg) else {
                    continue;
                };
                let mean = 0.5 * (temperature[junction_index] + temperature[*outer]);
                let (cp, _mu, r) = gas_properties(model, deck, *material, mean)?;
                let kappa = cp / (cp - r);
                let qred_crit = (kappa / r).sqrt()
                    * (1.0 + 0.5 * (kappa - 1.0)).powf(-0.5 * (kappa + 1.0) / (kappa - 1.0));
                let mut flow = [q0.abs(), qq[0].abs(), qq[1].abs()];
                for k in 0..3 {
                    let reduced = flow[k] * totals[k].sqrt() / (areas[k] * pt);
                    if reduced > qred_crit {
                        flow[k] = qred_crit * areas[k] * pt / totals[k].sqrt();
                    }
                }
                let mut rho = [0.0_f64; 3];
                for k in 0..3 {
                    let ts = ccx_fluid::ts_calc(flow[k], totals[k], pt, areas[k], kappa, r)
                        .map_err(|error| SolveError::Fluid(error.to_string()))?;
                    rho[k] = pt / (r * totals[k]) * (totals[k] / ts).powf(-1.0 / (kappa - 1.0));
                }
                let v = [
                    flow[0] / rho[0].max(1.0e-30),
                    flow[1] / rho[1].max(1.0e-30),
                    flow[2] / rho[2].max(1.0e-30),
                ];
                let zeta = ccx_fluid::branch_zeta(*kind, geometry, *leg_number, v[0], v[1], v[2]);
                out[i] =
                    sign * restrictor_law_flow(ph, pl, th, tl, *area, *area, kappa, r, zeta, qq[i]);
            }
            Ok(out)
        };
        let tolerance = 1.0e-10 * q0.abs().max(1.0e-30);
        // Continuity at the junction from the element orientations.
        let junction_sign = |element: &NetElement| -> f64 {
            if element.corners[0].and_then(|node| network.index(node)) == Some(junction_index) {
                1.0
            } else if element.corners[1].and_then(|node| network.index(node))
                == Some(junction_index)
            {
                -1.0
            } else {
                0.0
            }
        };
        let s0 = junction_sign(main_element);
        let s1 = junction_sign(leg1_element);
        let s2 = junction_sign(leg2_element);
        let solve = |seed: [f64; 2]| -> Result<([f64; 2], f64), SolveError> {
            let mut q = seed;
            let mut best_q = q;
            let mut best_norm = f64::INFINITY;
            for _ in 0..80 {
                let f0 = eval(q)?;
                let residual = [q[0] - f0[0], q[1] - f0[1]];
                let norm = residual[0].abs().max(residual[1].abs());
                if norm < best_norm {
                    best_norm = norm;
                    best_q = q;
                }
                if norm <= tolerance {
                    break;
                }
                let h0 = (1.0e-6 * q[0].abs()).max(1.0e-9);
                let h1 = (1.0e-6 * q[1].abs()).max(1.0e-9);
                let fp0 = eval([q[0] + h0, q[1]])?;
                let fp1 = eval([q[0], q[1] + h1])?;
                let a00 = 1.0 - (fp0[0] - f0[0]) / h0;
                let a01 = -(fp1[0] - f0[0]) / h1;
                let a10 = -(fp0[1] - f0[1]) / h0;
                let a11 = 1.0 - (fp1[1] - f0[1]) / h1;
                let det = a00 * a11 - a01 * a10;
                if det.abs() <= 1.0e-30 {
                    break;
                }
                let d0 = (-residual[0] * a11 + a01 * residual[1]) / det;
                let d1 = (a10 * residual[0] - a00 * residual[1]) / det;
                if !d0.is_finite() || !d1.is_finite() {
                    break;
                }
                let mut step = 1.0;
                let mut accepted = false;
                for _ in 0..25 {
                    let trial = [q[0] + step * d0, q[1] + step * d1];
                    let ft = eval(trial)?;
                    let trial_norm = (trial[0] - ft[0]).abs().max((trial[1] - ft[1]).abs());
                    if trial_norm < norm {
                        q = trial;
                        accepted = true;
                        break;
                    }
                    step *= 0.5;
                }
                if !accepted {
                    q = [q[0] + step * d0, q[1] + step * d1];
                }
            }
            Ok((best_q, best_norm))
        };
        // Several roots can satisfy the coupled leg equations.  The physical
        // one satisfies continuity with the main pipe; choose the root with
        // the smallest junction imbalance (`branchjoint1`).
        let sign1 = if q[0] >= 0.0 { 1.0 } else { -1.0 };
        let sign2 = if q[1] >= 0.0 { 1.0 } else { -1.0 };
        let base = q0.abs();
        let seeds = [
            q,
            [sign1 * 0.15 * base, sign2 * 0.85 * base],
            [sign1 * 0.30 * base, sign2 * 0.70 * base],
            [sign1 * 0.40 * base, sign2 * 0.60 * base],
            [sign1 * 0.60 * base, sign2 * 0.40 * base],
            [sign1 * 0.70 * base, sign2 * 0.30 * base],
            [sign1 * 0.85 * base, sign2 * 0.15 * base],
        ];
        let mut best_score = f64::INFINITY;
        let mut best_q = q;
        for seed in seeds {
            let Ok((root, norm)) = solve(seed) else {
                continue;
            };
            let balance = (s0 * q0 + s1 * root[0] + s2 * root[1]).abs();
            let score = balance + 1.0e-6 * norm;
            if score < best_score {
                best_score = score;
                best_q = root;
            }
        }
        q = best_q;
        flows[leg1_index] = q[0];
        flows[leg2_index] = q[1];
    }
    Ok(())
}

/// Check whether a prescribed middle-node flow satisfies the rotating-pipe
/// Mach equation at the current end states (`*BOUNDARY, MASS FLOW` on a
/// rotating pipe, `rotpipe6`).
fn rotating_prescribed_flow_matches(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    mass_flow: f64,
    pressure: [f64; 2],
    temperature: [f64; 2],
) -> bool {
    let NetworkLaw::RotatingGas {
        area1,
        area2,
        length,
        roughness,
        form_factor,
        diameter1,
        diameter2,
        radius1,
        radius2,
        omega,
        material,
    } = &element.law
    else {
        return false;
    };
    let Ok((mut cp, _mu0, r)) = gas_properties(
        model,
        deck,
        *material,
        0.5 * (temperature[0] + temperature[1]),
    ) else {
        return false;
    };
    let mut residual = None;
    for _ in 0..30 {
        let kappa = cp / (cp - r);
        let ts0 = if element.chamber[0] {
            temperature[0]
        } else {
            ccx_fluid::ts_calc(
                mass_flow.abs(),
                temperature[0],
                pressure[0],
                *area1,
                kappa,
                r,
            )
            .unwrap_or(temperature[0])
        };
        let ts1 = if element.chamber[1] {
            temperature[1]
        } else {
            ccx_fluid::ts_calc(
                mass_flow.abs(),
                temperature[1],
                pressure[1],
                *area2,
                kappa,
                r,
            )
            .unwrap_or(temperature[1])
        };
        let Ok((cp_new, mu_new, _)) = gas_properties(model, deck, *material, 0.5 * (ts0 + ts1))
        else {
            return false;
        };
        cp = cp_new;
        let pipe = ccx_fluid::RotatingPipe {
            area1: *area1,
            area2: *area2,
            length: *length,
            roughness: *roughness,
            form_factor: *form_factor,
            diameter1: *diameter1,
            diameter2: *diameter2,
            radius1: *radius1,
            radius2: *radius2,
            omega: *omega,
            gas_constant: r,
            specific_heat: cp,
            viscosity: mu_new,
        };
        residual = pipe.residual(
            mass_flow,
            pressure[0],
            pressure[1],
            temperature[0],
            temperature[1],
        );
    }
    residual.is_some_and(|value| value.abs() <= 1.0e-5)
}

/// Mass flow of every element at a pressure/temperature state.
/// Mass flow of every element at a pressure/temperature state.
///
/// Ordinary elements are evaluated first; `MASSFLOWPERCENT` elements then take
/// their prescribed fraction of the summed positive flow of the listed
/// upstream elements (`src/massflow_percent.f`).  `open` elements contribute
/// only their fixed `*BOUNDARY` flow.
fn compute_element_flows(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    pressure: &[f64],
    temperature: &[f64],
    z: &[f64],
) -> Result<Vec<f64>, SolveError> {
    let mut flows = vec![0.0; network.elements.len()];
    compute_branch_flows(
        model,
        deck,
        network,
        bc,
        pressure,
        temperature,
        z,
        &mut flows,
    )?;
    for (index, element) in network.elements.iter().enumerate() {
        if element.open {
            flows[index] = bc.open_flow[index].unwrap_or(0.0);
            continue;
        }
        if matches!(
            element.law,
            NetworkLaw::MassFlowPercent { .. } | NetworkLaw::Branch { .. }
        ) {
            continue;
        }
        // `*BOUNDARY, MASS FLOW` on the middle node of a closed element
        // fixes its flow (`v(1,nodem)`); `liquidpipe.f` still evaluates the
        // pressure equation with this prescribed flow.
        if let Some(prescribed) = bc.middle_flow[index] {
            flows[index] = prescribed;
            continue;
        }
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        if matches!(element.law, NetworkLaw::RotatingGas { .. })
            && let Some(prescribed) = bc.middle_flow[index]
            && rotating_prescribed_flow_matches(
                model,
                deck,
                element,
                prescribed,
                [pressure[c1], pressure[c3]],
                [temperature[c1], temperature[c3]],
            )
        {
            flows[index] = prescribed;
            continue;
        }
        flows[index] = element_flow(
            model,
            deck,
            element,
            [pressure[c1], pressure[c3]],
            [temperature[c1], temperature[c3]],
            [z[c1], z[c3]],
        )?;
    }
    for (index, element) in network.elements.iter().enumerate() {
        let NetworkLaw::MassFlowPercent {
            percent, upstream, ..
        } = &element.law
        else {
            continue;
        };
        let mut sum = 0.0;
        for id in upstream {
            if let Some(&upstream_index) = network.element_ids.get(&(*id as i32)) {
                let flow = flows[upstream_index];
                if flow > 0.0 {
                    sum += flow;
                }
            }
        }
        if sum == 0.0 {
            sum = 1.0e-5;
        }
        flows[index] = percent * sum;
    }
    Ok(flows)
}

/// Update the free downstream total temperature of every rotating gas pipe
/// from the adiabatic rotor work (`gaspipe_rot.f`, energy equation):
/// `Tt_out = Tt_in + omega^2 (r_out^2 - r_in^2) / (2 cp)`.
fn update_rotating_temperatures(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    pressure: &[f64],
    temperature: &mut [f64],
) {
    for (element_index, element) in network.elements.iter().enumerate() {
        let NetworkLaw::RotatingGas {
            area1,
            area2,
            radius1,
            radius2,
            omega,
            material,
            ..
        } = &element.law
        else {
            continue;
        };
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        let (r1, r2) = (*radius1, *radius2);
        let om2 = if r2 >= r1 {
            omega * omega
        } else {
            -(omega * omega)
        };
        // Known signed element flow: its own middle boundary or an adjacent
        // open element.
        let mut known_flow = bc.middle_flow[element_index].map(f64::abs);
        if known_flow.is_none() {
            for (other_index, other) in network.elements.iter().enumerate() {
                if !other.open {
                    continue;
                }
                let touches = other.corners.iter().flatten().any(|node| {
                    Some(*node) == element.corners[0] || Some(*node) == element.corners[1]
                });
                if let (true, Some(flow)) = (touches, bc.open_flow[other_index]) {
                    known_flow = Some(flow.abs());
                    break;
                }
            }
        }
        let q = known_flow.unwrap_or(0.0);
        let r_guess = gas_properties(
            model,
            deck,
            *material,
            0.5 * (temperature[c1] + temperature[c3]),
        );
        let Ok((cp0, _mu0, r)) = r_guess else {
            continue;
        };
        let rho_mean =
            0.5 * (pressure[c1] / (r * temperature[c1]) + pressure[c3] / (r * temperature[c3]));
        let term = rho_mean * (pressure[c1] - pressure[c3])
            + rho_mean * rho_mean * om2 * (r2 * r2 - r1 * r1) / 2.0;
        let forward = term >= 0.0;
        let (up, down, area_up, area_down, r_up, r_down, chamber_up, chamber_down) = if forward {
            (
                c1,
                c3,
                *area1,
                *area2,
                r1,
                r2,
                element.chamber[0],
                element.chamber[1],
            )
        } else {
            (
                c3,
                c1,
                *area2,
                *area1,
                r2,
                r1,
                element.chamber[1],
                element.chamber[0],
            )
        };
        if bc.fixed_temperature[down].is_some() {
            continue;
        }
        // Energy balance of `calcheatnet.f` (GAPR):
        //   Tt_down = Tt_up + omega^2 (r_down^2 - r_up^2) / (2 cp)
        // with `cp` evaluated by `mafillnet.f` at the mean static
        // temperature of the two ends.  Iterate the static temperatures and
        // `cp` to convergence (`rotpipe7`).
        let t_up = temperature[up];
        let mut t_down = temperature[down];
        if q > 0.0 {
            let mut cp = cp0;
            let mut kappa = cp / (cp - r);
            for _ in 0..60 {
                let ts_up = if chamber_up {
                    t_up
                } else {
                    ccx_fluid::ts_calc(q, t_up, pressure[up], area_up, kappa, r).unwrap_or(t_up)
                };
                let ts_down = if chamber_down {
                    t_down
                } else {
                    ccx_fluid::ts_calc(q, t_down, pressure[down], area_down, kappa, r)
                        .unwrap_or(t_down)
                };
                let Ok((cp_new, _mu, _)) =
                    gas_properties(model, deck, *material, 0.5 * (ts_up + ts_down))
                else {
                    break;
                };
                let kappa_new = cp_new / (cp_new - r);
                let delta = omega * omega * (r_down * r_down - r_up * r_up) / (2.0 * cp_new);
                let t_new = t_up + delta;
                let done = (t_new - t_down).abs() <= 1.0e-10 * t_new.abs().max(1.0)
                    && (cp_new - cp).abs() <= 1.0e-10 * cp.max(1.0);
                cp = cp_new;
                kappa = kappa_new;
                t_down = 0.5 * (t_down + t_new);
                if done {
                    t_down = t_new;
                    break;
                }
            }
        } else {
            let delta = omega * omega * (r_down * r_down - r_up * r_up) / (2.0 * cp0);
            t_down = t_up + delta;
        }
        temperature[down] = t_down;
    }
}

/// Fixed values of a network step.
#[derive(Debug, Clone, Default)]
struct NetworkBc {
    pressure: Vec<Option<f64>>,
    /// Initial/boundary temperature used as the starting estimate.
    temperature: Vec<Option<f64>>,
    /// Temperature fixed by `*BOUNDARY` (dof 0), excluding initial
    /// conditions which are only a starting guess (`gaspipe1`).
    fixed_temperature: Vec<Option<f64>>,
    /// Fixed injection at the corner node (positive into the network).
    injection: Vec<f64>,
    /// Fixed flow of an open element, indexed like `NetworkModel::elements`.
    open_flow: Vec<Option<f64>>,
    /// Flow fixed at the middle node of an element, indexed like
    /// `NetworkModel::elements` (channel mass-flow boundaries).
    middle_flow: Vec<Option<f64>>,
    /// `*BOUNDARY, MASS FLOW` on a model node, keyed by 0-based model node
    /// index (also covers nodes not attached to any element, e.g. `pipempc3`
    /// node 12 used in a network `*EQUATION`).
    fixed_node_flow: HashMap<usize, f64>,
}

fn network_bc(
    model: &Model,
    network: &NetworkModel,
    deck: &FluidDeck,
    step: Option<&Step>,
) -> NetworkBc {
    let n = network.node_count();
    let mut bc = NetworkBc {
        pressure: vec![None; n],
        temperature: vec![None; n],
        fixed_temperature: vec![None; n],
        injection: vec![0.0; n],
        open_flow: vec![None; network.elements.len()],
        middle_flow: vec![None; network.elements.len()],
        fixed_node_flow: HashMap::new(),
    };
    // Initial temperatures first, then boundary conditions (which win).
    for &(node, value) in &model.initial_temperature {
        if let Some(index) = network.index(node) {
            bc.temperature[index] = Some(value);
        }
    }
    let mut apply = |boundary: &Boundary| {
        let Some(index) = network.index(boundary.node) else {
            return;
        };
        for dof in boundary.first_dof..=boundary.last_dof {
            match dof {
                0 => bc.injection[index] = boundary.value,
                1 => bc.pressure[index] = Some(boundary.value),
                10 => {
                    bc.temperature[index] = Some(boundary.value);
                    bc.fixed_temperature[index] = Some(boundary.value);
                }
                _ => {}
            }
        }
    };
    for boundary in &model.initial_boundary {
        apply(boundary);
    }
    if let Some(step) = step {
        for boundary in &step.boundary {
            apply(boundary);
        }
    }
    // A fixed mass flow on the middle node fixes the flow of that element
    // (`*BOUNDARY, MASS FLOW`, channel1).
    let mut mid_flow: HashMap<usize, f64> = HashMap::new();
    let mut apply_mid = |boundary: &Boundary| {
        for dof in boundary.first_dof..=boundary.last_dof {
            if dof == 0 {
                mid_flow.insert(boundary.node, boundary.value);
            }
        }
    };
    for boundary in &model.initial_boundary {
        apply_mid(boundary);
    }
    if let Some(step) = step {
        for boundary in &step.boundary {
            apply_mid(boundary);
        }
    }
    bc.fixed_node_flow = mid_flow.clone();
    for (index, element) in network.elements.iter().enumerate() {
        bc.middle_flow[index] = mid_flow.get(&element.middle).copied();
        if element.open
            && let Some(value) = mid_flow.get(&element.middle)
        {
            bc.open_flow[index] = Some(*value);
        }
    }
    let _ = deck;
    bc
}

/// Dense Gaussian elimination with partial pivoting.
fn solve_dense(a: &[f64], b: &[f64], n: usize) -> Result<Vec<f64>, SolveError> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut m = vec![0.0; n * (n + 1)];
    for i in 0..n {
        for j in 0..n {
            m[i * (n + 1) + j] = a[i * n + j];
        }
        m[i * (n + 1) + n] = b[i];
    }
    let scale = a.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return Err(SolveError::Singular { dof: 0 });
    }
    for col in 0..n {
        let mut pivot = col;
        let mut best = m[col * (n + 1) + col].abs();
        for row in (col + 1)..n {
            let value = m[row * (n + 1) + col].abs();
            if value > best {
                best = value;
                pivot = row;
            }
        }
        if !best.is_finite() || best <= scale * 1.0e-14 {
            return Err(SolveError::Singular { dof: col });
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
        let mut sum = m[i * (n + 1) + n];
        for j in (i + 1)..n {
            sum -= m[i * (n + 1) + j] * x[j];
        }
        x[i] = sum / m[i * (n + 1) + i];
    }
    Ok(x)
}

/// Result of a converged network solve.
#[derive(Debug, Clone)]
pub struct NetworkSolution {
    /// Pressure (or fluid depth) at every compact node.
    pub pressure: Vec<f64>,
    /// Temperature at every compact node.
    pub temperature: Vec<f64>,
    /// Flow of every element (positive local node 1 -> node 3).
    pub element_flow: Vec<f64>,
    /// Net inflow at every corner node (`networkextrapolate.f`).
    pub corner_flow: Vec<f64>,
    /// Temperature reported at every element middle node.  This is the
    /// prescribed absolute zero for channels (the Fortran initialises the
    /// middle-node temperature to `physcon(1)`), and zero for pressurised
    /// networks.
    pub middle_temperature: Vec<f64>,
    /// Critical depth at every compact node (`v(3,node)` of the channel
    /// solver).  Empty for pressurised networks.
    pub critical_depth: Vec<f64>,
    /// Static temperature at every compact node (`v(3,node)` of
    /// `src/resultnet.f`).  Empty for channels.
    pub static_temperature: Vec<f64>,
    /// Geometry degree of freedom of every element (gate-valve opening;
    /// zero for all other elements).
    pub geometry: Vec<f64>,
    /// Iterations used by the Newton solve.
    pub iterations: usize,
}

/// Linear conductance start for gas networks.
///
/// The flat (mean-pressure) start of a gas network has zero pressure
/// differences on the interior elements and the corresponding reduced
/// Jacobian is singular (`restrictor-oil`).  Linearize every element around a
/// 1% pressure drop and solve the resulting continuity system, which is the
/// role of the Laplace initial pressure in `initialnet.f`.
#[allow(clippy::too_many_arguments)]
fn linear_gas_start(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    temperature: &[f64],
    z: &[f64],
    mean_pressure: f64,
    n: usize,
) -> Option<Vec<f64>> {
    let fixed: Vec<bool> = bc.pressure.iter().map(|value| value.is_some()).collect();
    if !fixed.iter().any(|value| *value) || mean_pressure <= 0.0 {
        return None;
    }
    let nominal_high = mean_pressure;
    let nominal_low = 0.99 * mean_pressure;
    let mut guess: Option<Vec<f64>> = None;
    for _pass in 0..6 {
        let mut a = vec![0.0; n * n];
        let mut rhs = vec![0.0; n];
        let mut conductance = false;
        for (element_index, element) in network.elements.iter().enumerate() {
            if element.open {
                if let Some(flow) = bc.open_flow[element_index] {
                    if let Some(c1) = element.corners[0].and_then(|node| network.index(node)) {
                        rhs[c1] -= flow;
                    }
                    if let Some(c3) = element.corners[1].and_then(|node| network.index(node)) {
                        rhs[c3] += flow;
                    }
                }
                continue;
            }
            let (Some(c1), Some(c3)) = (
                element.corners[0].and_then(|node| network.index(node)),
                element.corners[1].and_then(|node| network.index(node)),
            ) else {
                continue;
            };
            let (p1, p3, high, low, delta) = match &guess {
                Some(values) => {
                    let d = (values[c1] - values[c3]).abs();
                    if d > 1.0e-9 * mean_pressure {
                        (
                            values[c1],
                            values[c3],
                            values[c1].max(values[c3]),
                            values[c1].min(values[c3]),
                            d,
                        )
                    } else {
                        (
                            nominal_high,
                            nominal_low,
                            nominal_high,
                            nominal_low,
                            nominal_high - nominal_low,
                        )
                    }
                }
                None => (
                    nominal_high,
                    nominal_low,
                    nominal_high,
                    nominal_low,
                    nominal_high - nominal_low,
                ),
            };
            let flow = match &element.law {
                NetworkLaw::Branch {
                    kind,
                    geometry,
                    leg1,
                    leg2,
                    material,
                    liquid,
                    ..
                } if !liquid => {
                    let id = model.elements[element.model_index].id;
                    let (area, leg_number) = if id == *leg1 as i32 {
                        (geometry.area1, 1usize)
                    } else if id == *leg2 as i32 {
                        (geometry.area2, 2usize)
                    } else {
                        continue;
                    };
                    let mean = 0.5 * (temperature[c1] + temperature[c3]);
                    let Ok((cp, _mu, r)) = gas_properties(model, deck, *material, mean) else {
                        continue;
                    };
                    let kappa = cp / (cp - r);
                    // The Genium joint loss of the second leg drops sharply
                    // near a 60/40 split; this estimate keeps the linear
                    // start on the physical low-loss branch.
                    let (share1, share2) = if matches!(kind, ccx_fluid::BranchKind::JointGe) {
                        (0.6, 0.4)
                    } else {
                        (
                            geometry.area1 / (geometry.area1 + geometry.area2).max(1.0e-30),
                            geometry.area2 / (geometry.area1 + geometry.area2).max(1.0e-30),
                        )
                    };
                    let zeta =
                        ccx_fluid::branch_zeta(*kind, geometry, leg_number, 1.0, share1, share2);
                    restrictor_law_flow(
                        high,
                        low,
                        temperature[c1],
                        temperature[c3],
                        area,
                        area,
                        kappa,
                        r,
                        zeta,
                        1.0e-6,
                    )
                }
                _ => match element_flow(
                    model,
                    deck,
                    element,
                    [p1, p3],
                    [temperature[c1], temperature[c3]],
                    [z[c1], z[c3]],
                ) {
                    Ok(value) => value,
                    Err(_) => continue,
                },
            };
            let g = flow.abs() / delta.max(1.0e-300);
            if !g.is_finite() || g <= 0.0 {
                continue;
            }
            conductance = true;
            a[c1 * n + c1] += g;
            a[c1 * n + c3] -= g;
            a[c3 * n + c1] -= g;
            a[c3 * n + c3] += g;
        }
        if !conductance {
            return None;
        }
        for index in 0..n {
            if let Some(value) = bc.pressure[index] {
                for column in 0..n {
                    a[index * n + column] = if index == column { 1.0 } else { 0.0 };
                }
                rhs[index] = value;
            }
        }
        let solution = solve_dense(&a, &rhs, n).ok()?;
        guess = Some(
            solution
                .into_iter()
                .map(|value| {
                    if value.is_finite() && value > 0.0 {
                        value
                    } else {
                        mean_pressure * 1.0e-6
                    }
                })
                .collect(),
        );
    }
    guess
}

/// Linearized liquid start for the Newton solve.
///
/// Every liquid element is replaced by a conductance
/// `c = rho^2 / (K m0)` with `m0 = rho A · 1 m/s`; the resulting linear
/// continuity system is solved directly.  This produces the non-zero flow
/// pattern that the quadratic law needs (a hydrostatic start has a singular
/// Jacobian).
fn linear_liquid_start(
    model: &Model,
    network: &NetworkModel,
    bc: &NetworkBc,
    z: &[f64],
    n: usize,
) -> Option<Vec<f64>> {
    let mut a = vec![0.0; n * n];
    let mut b = vec![0.0; n];
    // In a pump loop the flow scale is set by the pump curve, not by a
    // nominal `rho*A*1 m/s` (which can exceed the real flow by orders of
    // magnitude in narrow pipes, `centheat1`).
    let pump_flow = network.elements.iter().find_map(|element| {
        let NetworkLaw::Pump {
            curve, material, ..
        } = &element.law
        else {
            return None;
        };
        if curve.head.len() < 2 {
            return None;
        }
        let head_mid = 0.5 * (curve.head[0] + curve.head[curve.head.len() - 1]);
        let q = density_of(model, *material) * curve.volumetric_flow(head_mid).abs();
        (q > 0.0).then_some(q)
    });
    for (index, element) in network.elements.iter().enumerate() {
        if element.open {
            if let Some(flow) = bc.open_flow[index] {
                if let Some(c1) = element.corners[0].and_then(|node| network.index(node)) {
                    b[c1] -= flow;
                }
                if let Some(c3) = element.corners[1].and_then(|node| network.index(node)) {
                    b[c3] += flow;
                }
            }
            continue;
        }
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        match &element.law {
            NetworkLaw::Liquid {
                area1,
                area2,
                xk_fwd,
                xk_rev: _,
                material,
                ..
            } => {
                let rho = density_of(model, *material);
                let k = loss(*area2) - loss(*area1) + *xk_fwd;
                let m0 = pump_flow.unwrap_or(rho * area1 * 1.0);
                if rho <= 0.0 || k == 0.0 || m0 <= 0.0 {
                    return None;
                }
                let c = rho * rho / (k * m0);
                let slope = c / rho;
                // Keep the linearization consistent with
                // `flow ~ c*((p1-p3)/rho + z1-z3)` at the reference flow.
                let constant = c * (z[c1] - z[c3]);
                a[c1 * n + c1] += slope;
                a[c1 * n + c3] -= slope;
                b[c1] -= constant;
                a[c3 * n + c1] -= slope;
                a[c3 * n + c3] += slope;
                b[c3] += constant;
            }
            NetworkLaw::Branch {
                kind,
                geometry,
                leg1,
                leg2,
                material,
                liquid: true,
                ..
            } => {
                let id = model.elements[element.model_index].id;
                let (area, leg_number) = if id == *leg1 as i32 {
                    (geometry.area1, 1usize)
                } else if id == *leg2 as i32 {
                    (geometry.area2, 2usize)
                } else {
                    return None;
                };
                let rho = density_of(model, *material);
                let (share1, share2) = (0.7, 0.3);
                let zeta = ccx_fluid::branch_zeta(*kind, geometry, leg_number, 1.0, share1, share2);
                let k = zeta / (area * area);
                let m0 = rho * area;
                if rho <= 0.0 || k == 0.0 || m0 <= 0.0 {
                    return None;
                }
                let c = rho * rho / (k * m0);
                let slope = c / rho;
                let constant = c * (z[c1] - z[c3]);
                a[c1 * n + c1] += slope;
                a[c1 * n + c3] -= slope;
                b[c1] -= constant;
                a[c3 * n + c1] -= slope;
                a[c3 * n + c3] += slope;
                b[c3] += constant;
            }
            NetworkLaw::Pump {
                curve,
                dg,
                material,
            } => {
                // Linearise the pump curve around the middle of its head
                // range: flow = rho Q(head), head = (dz + (p3-p1)/rho)/dg.
                if curve.head.len() < 2 || *dg <= 0.0 {
                    return None;
                }
                let rho = density_of(model, *material);
                let head_mid = 0.5 * (curve.head[0] + curve.head[curve.head.len() - 1]);
                let q_mid = curve.volumetric_flow(head_mid);
                let dq_dh = curve.volumetric_flow_gradient(head_mid);
                let slope = dq_dh / dg; // d(flow)/dp3 = Q'/dg
                let dz = z[c3] - z[c1];
                let const0 = rho * q_mid - slope * rho * (dg * head_mid - dz);
                let d1 = -slope; // dflow/dp1
                a[c1 * n + c1] += d1;
                a[c1 * n + c3] -= d1;
                b[c1] -= const0;
                a[c3 * n + c1] -= d1;
                a[c3 * n + c3] += d1;
                b[c3] += const0;
            }
            _ => return None,
        }
    }
    for i in 0..n {
        if let Some(fixed) = bc.pressure[i] {
            for j in 0..n {
                a[i * n + j] = 0.0;
            }
            a[i * n + i] = 1.0;
            b[i] = fixed;
        } else {
            b[i] += bc.injection[i];
        }
    }
    solve_dense(&a, &b, n).ok()
}

/// Local (0-based) nodes of one element face for the heat-transfer face
/// numbering of `doc/CalculiX.tex` (`*FILM`/`*RADIATE`).
fn face_local_nodes(etype: &str, face: u8) -> Option<&'static [usize]> {
    const HEX: [&[usize]; 6] = [
        &[0, 1, 2, 3],
        &[4, 7, 6, 5],
        &[0, 4, 5, 1],
        &[1, 5, 6, 2],
        &[2, 6, 7, 3],
        &[3, 7, 4, 0],
    ];
    const TET: [&[usize]; 4] = [&[0, 1, 2], &[0, 3, 1], &[1, 3, 2], &[2, 3, 0]];
    const WEDGE: [&[usize]; 5] = [
        &[0, 1, 2],
        &[3, 5, 4],
        &[0, 3, 4, 1],
        &[1, 4, 5, 2],
        &[2, 5, 3, 0],
    ];
    let name = etype.trim().to_ascii_uppercase();
    let index = usize::from(face).checked_sub(1)?;
    if name.starts_with("C3D8") || name.starts_with("F3D8") || name.starts_with("C3D20") {
        HEX.get(index).copied()
    } else if name.starts_with("C3D4") || name.starts_with("C3D10") {
        TET.get(index).copied()
    } else if name.starts_with("C3D6") || name.starts_with("C3D15") {
        WEDGE.get(index).copied()
    } else {
        None
    }
}

/// Area of a planar (or slightly warped) polygon by splitting it into
/// triangles.
fn polygon_area(points: &[[f64; 3]]) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let mut area = 0.0;
    for i in 1..points.len() - 1 {
        let a = [
            points[i][0] - points[0][0],
            points[i][1] - points[0][1],
            points[i][2] - points[0][2],
        ];
        let b = [
            points[i + 1][0] - points[0][0],
            points[i + 1][1] - points[0][1],
            points[i + 1][2] - points[0][2],
        ];
        let cross = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        area += 0.5 * (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
    }
    area
}

/// Prescribed temperature of a solid node (initial condition or `*BOUNDARY`
/// dof 0/11).
fn prescribed_temperature(model: &Model, step: Option<&Step>, node: usize) -> Option<f64> {
    let mut value = None;
    for &(n, t) in &model.initial_temperature {
        if n == node {
            value = Some(t);
        }
    }
    for boundary in model
        .initial_boundary
        .iter()
        .chain(step.into_iter().flat_map(|step| step.boundary.iter()))
    {
        if boundary.node == node && boundary.first_dof <= 10 && 10 <= boundary.last_dof {
            value = Some(boundary.value);
        }
    }
    value
}

/// Solve the free-surface channel network of `model`.
///
/// The Bresse marching engine lives in `ccx-fluid`; this function only maps
/// the parsed model (depth boundary conditions, middle-node mass flows,
/// temperatures and material data) onto [`ccx_fluid::solve_channel`].
fn solve_channel_network(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    step: Option<&Step>,
) -> Result<NetworkSolution, SolveError> {
    let n = network.node_count();
    let coords: Vec<[f64; 3]> = network
        .nodes
        .iter()
        .map(|&node| model.nodes[node].x)
        .collect();
    let mut elements = Vec::with_capacity(network.elements.len());
    let mut element_temperature = vec![None; network.elements.len()];
    let mut material = None;
    for (index, element) in network.elements.iter().enumerate() {
        let section = match &element.law {
            NetworkLaw::Channel {
                section,
                material: element_material,
            } => {
                material = material.or(*element_material);
                *section
            }
            NetworkLaw::Open if element.channel => ccx_fluid::ChannelSection::InOut,
            _ => {
                return Err(SolveError::Fluid(format!(
                    "element {} is not a free-surface channel section",
                    model.elements[element.model_index].id
                )));
            }
        };
        let corners = [
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ];
        elements.push(ccx_fluid::ChannelElement {
            corners,
            section,
            fixed_flow: bc.middle_flow[index],
        });
        for boundary in model
            .initial_boundary
            .iter()
            .chain(step.into_iter().flat_map(|step| step.boundary.iter()))
        {
            if boundary.node == element.middle
                && boundary.first_dof <= 10
                && 10 <= boundary.last_dof
            {
                element_temperature[index] = Some(boundary.value);
            }
        }
    }

    let data = fluid_material(model, deck, material);
    let known: Vec<f64> = bc.temperature.iter().flatten().copied().collect();
    let reference_temperature = if known.is_empty() {
        293.15
    } else {
        known.iter().sum::<f64>() / known.len() as f64
    };
    let specific_heat = data
        .and_then(|data| {
            interpolate_constant(&data.constants, reference_temperature, |row| {
                row.specific_heat
            })
        })
        .unwrap_or(4180.0);
    let viscosity = data
        .and_then(|data| {
            interpolate_constant(&data.constants, reference_temperature, |row| row.viscosity)
        })
        .unwrap_or(1.0e-3);
    let fluid = ccx_fluid::ChannelFluid {
        density: density_of(model, material),
        viscosity,
        specific_heat,
        absolute_zero: deck.absolute_zero(),
    };
    // Wall heat (`*FILM`/`*RADIATE`) and nodal `*CFLUX` of the step.
    let mut wall_heat = Vec::new();
    let mut cflux = Vec::new();
    if let Some(step) = step {
        let sigma = model
            .physical_constants
            .stefan_boltzmann
            .unwrap_or(5.669e-8);
        for film in &step.film {
            let Some(fluid_node) = film.sink_node.and_then(|node| network.index(node)) else {
                continue;
            };
            let ccx_model::HeatLabel::Face { number, .. } = film.label else {
                continue;
            };
            for &element_index in &film.elements {
                let Some(element) = model.elements.get(element_index) else {
                    continue;
                };
                let Some(local) = face_local_nodes(element.etype.name(), number) else {
                    continue;
                };
                let nodes: Vec<usize> = local
                    .iter()
                    .filter_map(|&i| element.nodes.get(i).copied())
                    .filter(|&node| node != MISSING_NODE)
                    .collect();
                if nodes.len() < 3 {
                    continue;
                }
                let points: Vec<[f64; 3]> = nodes.iter().map(|&n| model.nodes[n].x).collect();
                let area = polygon_area(&points);
                if area <= 0.0 {
                    continue;
                }
                let wall = nodes
                    .iter()
                    .filter_map(|&n| prescribed_temperature(model, Some(step), n))
                    .next()
                    .unwrap_or(film.sink_temperature);
                wall_heat.push(ccx_fluid::ChannelHeat {
                    node: fluid_node,
                    area,
                    wall_temperature: wall,
                    kind: ccx_fluid::ChannelHeatKind::Film {
                        coefficient: film.coefficient,
                    },
                });
            }
        }
        for radiate in &step.radiate {
            // The parser stores the `ENVNODE` node id in `sink_temperature`
            // (it has no dedicated field).  Detect that form: an integer that
            // is an existing channel node.
            let env_node = radiate.sink_node.or_else(|| {
                let value = radiate.sink_temperature;
                if value >= 1.0 && value.fract() == 0.0 {
                    model.node_map.get(&(value as i32)).copied()
                } else {
                    None
                }
            });
            let Some(fluid_node) = env_node.and_then(|node| network.index(node)) else {
                continue;
            };
            let ccx_model::HeatLabel::Face { number, .. } = radiate.label else {
                continue;
            };
            for &element_index in &radiate.elements {
                let Some(element) = model.elements.get(element_index) else {
                    continue;
                };
                let Some(local) = face_local_nodes(element.etype.name(), number) else {
                    continue;
                };
                let nodes: Vec<usize> = local
                    .iter()
                    .filter_map(|&i| element.nodes.get(i).copied())
                    .filter(|&node| node != MISSING_NODE)
                    .collect();
                if nodes.len() < 3 {
                    continue;
                }
                let points: Vec<[f64; 3]> = nodes.iter().map(|&n| model.nodes[n].x).collect();
                let area = polygon_area(&points);
                if area <= 0.0 {
                    continue;
                }
                let wall = nodes
                    .iter()
                    .filter_map(|&n| prescribed_temperature(model, Some(step), n))
                    .next()
                    .unwrap_or(radiate.sink_temperature);
                wall_heat.push(ccx_fluid::ChannelHeat {
                    node: fluid_node,
                    area,
                    wall_temperature: wall,
                    kind: ccx_fluid::ChannelHeatKind::Radiation {
                        emissivity: radiate.emissivity,
                        sigma,
                    },
                });
            }
        }
        for flux in &step.cflux {
            if let Some(node) = network.index(flux.node) {
                cflux.push(ccx_fluid::ChannelCflux {
                    node,
                    magnitude: flux.magnitude,
                });
            }
        }
    }

    let solution = ccx_fluid::solve_channel_with_heat(
        &coords,
        &elements,
        network.gravity,
        fluid,
        &bc.pressure,
        &bc.temperature,
        &element_temperature,
        &wall_heat,
        &cflux,
    )
    .map_err(|error| SolveError::Fluid(error.to_string()))?;

    let mut corner_flow = vec![0.0; n];
    for (index, element) in network.elements.iter().enumerate() {
        let flow = solution.element_flow[index];
        if let Some(c1) = element.corners[0].and_then(|node| network.index(node))
            && flow < 0.0
        {
            corner_flow[c1] += -flow;
        }
        if let Some(c3) = element.corners[1].and_then(|node| network.index(node))
            && flow > 0.0
        {
            corner_flow[c3] += flow;
        }
    }
    Ok(NetworkSolution {
        pressure: solution.depth,
        temperature: solution.temperature,
        element_flow: solution.element_flow,
        corner_flow,
        middle_temperature: element_temperature
            .iter()
            .map(|value| value.unwrap_or(deck.absolute_zero() - 1.0))
            .collect(),
        critical_depth: solution.critical_depth,
        static_temperature: Vec::new(),
        geometry: vec![0.0; network.elements.len()],
        iterations: 0,
    })
}

/// Fanno flow used inside the mixed Newton.  The gas properties are
/// iterated at the mean static temperature as in `gas_element_state`, but
/// with a bounded number of iterations (the mixed Newton converges in a few
/// iterations, so this keeps the Jacobian calls inexpensive while matching
/// the reference flows to well below `datcheck.pl` tolerance).
fn gas_flow_fast(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    pressure: [f64; 2],
    temperature: [f64; 2],
) -> Result<f64, SolveError> {
    let NetworkLaw::Gas {
        area,
        diameter,
        length,
        roughness,
        form_factor,
        adiabatic,
        material,
        oil_flow,
        ..
    } = &element.law
    else {
        return Err(SolveError::Fluid(
            "gas_flow_fast called for a non-gas element".into(),
        ));
    };
    if *oil_flow > 0.0 {
        return element_flow(model, deck, element, pressure, temperature, [0.0, 0.0]);
    }
    let high = usize::from(pressure[1] > pressure[0]);
    let low = 1 - high;
    if (pressure[high] - pressure[low]).abs() <= f64::EPSILON * pressure[high] {
        return Ok(0.0);
    }
    let total = temperature[high];
    if !total.is_finite() || total <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "element {}: non-positive gas total temperature {total}",
            model.elements[element.model_index].id
        )));
    }
    let mode = if *adiabatic {
        ccx_fluid::FannoMode::Adiabatic
    } else {
        ccx_fluid::FannoMode::Isothermal
    };
    let mut property_temperature = total;
    let mut flow = 0.0_f64;
    for _ in 0..10 {
        let (cp, mu, r) = gas_properties(model, deck, *material, property_temperature)?;
        let pipe = ccx_fluid::FannoPipe {
            area: *area,
            diameter: *diameter,
            length: *length,
            roughness: *roughness,
            form_factor: *form_factor,
            gas_constant: r,
            specific_heat: cp,
            viscosity: mu,
            friction_law: ccx_fluid::FrictionLaw::Colebrook,
            friction_multiplier: 1.0,
        };
        let inlet = ccx_fluid::GasState {
            pressure: pressure[high],
            temperature: total,
            mass_flow: 0.0,
        };
        let solution = ccx_fluid::fanno_solution(&pipe, &inlet, pressure[low], mode)
            .map_err(|error| SolveError::Fluid(error.to_string()))?;
        flow = solution.mass_flow;
        let static_high = if element.chamber[high] {
            total
        } else {
            solution.static_temperature_inlet
        };
        let static_low = if element.chamber[low] {
            total
        } else {
            solution.static_temperature_outlet
        };
        let mean_static = 0.5 * (static_high + static_low);
        if (mean_static - property_temperature).abs()
            <= 1.0e-7 * property_temperature.abs().max(1.0)
        {
            break;
        }
        property_temperature = 0.5 * (property_temperature + mean_static);
    }
    Ok(if high == 0 { flow } else { -flow })
}

/// Material index carried by a network law, when it has one.
fn network_law_material(law: &NetworkLaw) -> Option<usize> {
    match law {
        NetworkLaw::Gas { material, .. }
        | NetworkLaw::RotatingGas { material, .. }
        | NetworkLaw::Liquid { material, .. }
        | NetworkLaw::Orifice { material, .. }
        | NetworkLaw::GateValve { material, .. }
        | NetworkLaw::Restrictor { material, .. }
        | NetworkLaw::Branch { material, .. }
        | NetworkLaw::Preswirl { material, .. }
        | NetworkLaw::AbsoluteRelative { material, .. }
        | NetworkLaw::Vortex { material, .. }
        | NetworkLaw::UserP1 { material, .. }
        | NetworkLaw::Moehring { material, .. }
        | NetworkLaw::CarbonSeal { material, .. }
        | NetworkLaw::Labyrinth { material, .. }
        | NetworkLaw::Pump { material, .. }
        | NetworkLaw::Channel { material, .. } => *material,
        NetworkLaw::Characteristic { .. }
        | NetworkLaw::MassFlowPercent { .. }
        | NetworkLaw::Open => None,
    }
}

/// Circumferential velocity stored by a swirl-generating element
/// (`prop(index+5)` of `orifice.f`, `prop(index+7/9)` of `vortex.f`).
#[allow(clippy::too_many_arguments)]
fn swirl_from_element(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
    element_id: i32,
) -> Result<Option<f64>, SolveError> {
    let Some(&index) = network.element_ids.get(&element_id) else {
        return Ok(None);
    };
    let element = &network.elements[index];
    match &element.law {
        NetworkLaw::Preswirl {
            number,
            table_x,
            table_y,
            theta,
            k_phi,
            material,
            ..
        } => {
            let (Some(c1), Some(c3)) = (
                element.corners[0].and_then(|node| network.index(node)),
                element.corners[1].and_then(|node| network.index(node)),
            ) else {
                return Ok(Some(0.0));
            };
            let p1 = pressure[c1];
            let p3 = pressure[c3];
            let (high, low) = if p1 >= p3 { (c1, c3) } else { (c3, c1) };
            let p_high = pressure[high];
            let p_low = pressure[low];
            if p_high <= 0.0 || p_low <= 0.0 || p_high <= p_low {
                return Ok(Some(0.0));
            }
            let mean_t = 0.5 * (temperature[c1] + temperature[c3]);
            let (cp, _mu, r) = gas_properties(model, deck, *material, mean_t)?;
            let kappa = cp / (cp - r);
            let ratio = p_low / p_high;
            let cd = ccx_fluid::preswirl_discharge_coefficient(ratio, *number, table_x, table_y);
            let angle = theta.to_radians().cos();
            let exponent = (kappa - 1.0) / kappa;
            let crit = (2.0 / (kappa + 1.0)).powf(kappa / (kappa - 1.0));
            let c2u = if ratio > crit {
                k_phi
                    * cd
                    * angle
                    * r
                    * (2.0 * kappa / (r * (kappa - 1.0)) * ratio.powf(2.0 / kappa)).sqrt()
                    * (temperature[high] * (1.0 - ratio.powf(exponent)))
                        .max(0.0)
                        .sqrt()
            } else {
                k_phi
                    * cd
                    * angle
                    * r
                    * (2.0 * kappa / (r * (kappa - 1.0))
                        * (2.0 / (kappa + 1.0)).powf(2.0 / (kappa - 1.0)))
                    .sqrt()
                    * (temperature[high] * (1.0 - 2.0 / (kappa + 1.0)))
                        .max(0.0)
                        .sqrt()
            };
            Ok(Some(c2u))
        }
        NetworkLaw::Vortex {
            kind,
            r1,
            r2,
            k1,
            u1,
            swirl_element,
            omega,
            kr,
            ..
        } => {
            let xflow = flow[index];
            let inv = if xflow < 0.0 { -1 } else { 1 };
            let (r_up, r_down) = if inv > 0 { (*r1, *r2) } else { (*r2, *r1) };
            let (c1u, c2u) = match kind {
                VortexKind::Free => {
                    if *omega > 0.0 {
                        if inv > 0 {
                            let c1u = omega * r_up;
                            (c1u, c1u * r_up / r_down)
                        } else {
                            let c2u = omega * r_down;
                            (c2u * r_down / r_up, c2u)
                        }
                    } else if *swirl_element > 0 {
                        let cinput = swirl_from_element(
                            model,
                            deck,
                            network,
                            pressure,
                            temperature,
                            flow,
                            *swirl_element,
                        )?
                        .unwrap_or(0.0);
                        let cinput = u1 + k1 * (cinput - u1);
                        if inv > 0 {
                            let c1u = cinput;
                            (c1u, c1u * r_up / r_down)
                        } else {
                            let c2u = cinput;
                            (c2u * r_down / r_up, c2u)
                        }
                    } else {
                        (0.0, 0.0)
                    }
                }
                VortexKind::Forced => {
                    if r_down >= r_up {
                        let ui = omega * r_up;
                        let c1u = ui * kr;
                        (c1u, c1u * r_down / r_up)
                    } else {
                        let ui = omega * r_down;
                        let c2u = ui * kr;
                        (c2u * r_up / r_down, c2u)
                    }
                }
            };
            Ok(Some(if inv > 0 { c2u } else { c1u }))
        }
        NetworkLaw::Moehring { .. } => Ok(Some(0.0)),
        _ => Ok(None),
    }
}

#[allow(clippy::too_many_arguments)]
fn resolve_swirl_ct(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
    ct: f64,
    swirl_element: i32,
) -> Result<f64, SolveError> {
    if swirl_element == 0 {
        return Ok(ct);
    }
    match swirl_from_element(
        model,
        deck,
        network,
        pressure,
        temperature,
        flow,
        swirl_element,
    )? {
        Some(value) => Ok(value),
        None => Ok(ct),
    }
}

/// Pressure equation of `absolute_relative.f` (`ATR`/`RTA`).
#[allow(clippy::too_many_arguments)]
fn absolute_relative_residual(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    kind: AtrKind,
    u: f64,
    ct: f64,
    swirl_element: i32,
    material: Option<usize>,
    c1: usize,
    c2: usize,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
) -> Result<f64, SolveError> {
    let absolute_zero = deck.absolute_zero();
    let mut tt1 = temperature[c1] - absolute_zero;
    let tt2 = temperature[c2] - absolute_zero;
    if tt1 < 273.0 {
        tt1 = tt2;
    }
    if tt1 <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "absolute_relative: non-positive upstream temperature {tt1}"
        )));
    }
    let mean_t = 0.5 * (temperature[c1] + temperature[c2]);
    let (cp, _mu, r) = gas_properties(model, deck, material, mean_t)?;
    let kappa = cp / (cp - r);
    let km1 = kappa - 1.0;
    let kdkm1 = kappa / km1;
    let ct = resolve_swirl_ct(
        model,
        deck,
        network,
        pressure,
        temperature,
        flow,
        ct,
        swirl_element,
    )?;
    let swirl_term = u * u - 2.0 * u * ct;
    let fact = match kind {
        AtrKind::AbsoluteToRelative => 1.0 + swirl_term / (2.0 * cp * tt1),
        AtrKind::RelativeToAbsolute => 1.0 - swirl_term / (2.0 * cp * tt1),
    };
    if fact <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "absolute_relative: non-positive pressure factor {fact}"
        )));
    }
    let p1 = pressure[c1];
    let p2 = pressure[c2];
    Ok(p2 - p1 * fact.powf(kdkm1))
}

/// Pressure equation of `vortex.f` (`VORTEX FREE`/`VORTEX FORCED`).
#[allow(clippy::too_many_arguments)]
fn vortex_residual(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    element: &NetElement,
    e: usize,
    c1: usize,
    c3: usize,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
) -> Result<f64, SolveError> {
    let NetworkLaw::Vortex {
        kind,
        r2,
        r1,
        eta,
        k1,
        u1,
        swirl_element,
        omega,
        kr,
        material,
        ..
    } = &element.law
    else {
        return Err(SolveError::Fluid(
            "vortex_residual called for a non-vortex element".into(),
        ));
    };
    let xflow = flow[e];
    let inv = if xflow < 0.0 { -1 } else { 1 };
    let (p1, p2, t1, t2) = if inv > 0 {
        (pressure[c1], pressure[c3], temperature[c1], temperature[c3])
    } else {
        (pressure[c3], pressure[c1], temperature[c3], temperature[c1])
    };
    if p1 <= 0.0 || p2 <= 0.0 || t1 <= 0.0 || t2 <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "element {}: non-positive vortex state p=({p1},{p2}) T=({t1},{t2})",
            model.elements[element.model_index].id
        )));
    }
    let mean_t = 0.5 * (temperature[c1] + temperature[c3]);
    let (cp, _mu, r) = gas_properties(model, deck, *material, mean_t)?;
    let kappa = cp / (cp - r);
    let expon = kappa / (kappa - 1.0);
    let r_up = if inv > 0 { *r1 } else { *r2 };
    let r_down = if inv > 0 { *r2 } else { *r1 };
    let (c1u, c2u) = match kind {
        VortexKind::Free => {
            if *omega > 0.0 {
                if inv > 0 {
                    let c1u = omega * r_up;
                    (c1u, c1u * r_up / r_down)
                } else {
                    let c2u = omega * r_down;
                    (c2u * r_down / r_up, c2u)
                }
            } else if *swirl_element > 0 {
                let cinput = swirl_from_element(
                    model,
                    deck,
                    network,
                    pressure,
                    temperature,
                    flow,
                    *swirl_element,
                )?
                .unwrap_or(0.0);
                let cinput = u1 + k1 * (cinput - u1);
                if inv > 0 {
                    let c1u = cinput;
                    (c1u, c1u * r_up / r_down)
                } else {
                    let c2u = cinput;
                    (c2u * r_down / r_up, c2u)
                }
            } else {
                (0.0, 0.0)
            }
        }
        VortexKind::Forced => {
            if r_down >= r_up {
                let ui = omega * r_up;
                let c1u = ui * kr;
                (c1u, c1u * r_down / r_up)
            } else {
                let ui = omega * r_down;
                let c2u = ui * kr;
                (c2u * r_up / r_down, c2u)
            }
        }
    };
    let f = if r_down >= r_up {
        let cte1 = c1u * c1u / (2.0 * cp * t1);
        let cte2 = match kind {
            VortexKind::Free => 1.0 - (r_up / r_down).powi(2),
            VortexKind::Forced => (r_down / r_up).powi(2) - 1.0,
        };
        p2 / p1 - 1.0 - eta * ((1.0 + cte1 * cte2).powf(expon) - 1.0)
    } else {
        let cte1 = c2u * c2u / (2.0 * cp * t2);
        let cte2 = match kind {
            VortexKind::Free => 1.0 - (r_down / r_up).powi(2),
            VortexKind::Forced => (r_up / r_down).powi(2) - 1.0,
        };
        p1 / p2 - 1.0 - eta * ((1.0 + cte1 * cte2).powf(expon) - 1.0)
    };
    Ok(f)
}

/// `dK/dX` of `src/dKdX.f`.
fn moehring_dkdx(x: f64, u: f64, phi: f64, zk0: f64) -> f64 {
    let diff = 1.0 - u;
    let absd = diff.abs();
    let signed_pow = if absd > 0.0 {
        (diff / absd) * absd.powf(1.75)
    } else {
        0.0
    };
    let term = (zk0 * u).powf(1.75) - signed_pow;
    std::f64::consts::FRAC_PI_4 * 0.315 / phi * x.powf(1.6) * term - 2.0 * u / x
}

/// Coupled ODE + quadrature replacing `ddeabm` + `dqag` of
/// `moehring.f`: returns `integral_{rurd}^{1} K(x)^2 x dx`.
fn moehring_integral(phi: f64, zk0: f64, kup: f64, rurd: f64, xflow: f64) -> f64 {
    if xflow.abs() <= 1.0e-6 {
        let y = 1.0 / (zk0 + 1.0);
        return y * y * 0.5 * (1.0 - rurd * rurd);
    }
    let t0 = if xflow < 0.0 { rurd } else { 1.0 };
    let t_end = if xflow < 0.0 { 1.0 } else { rurd };
    let span = (t_end - t0).abs().max(1.0e-12);
    let direction = (t_end - t0).signum();
    let deriv =
        |x: f64, y: [f64; 2]| -> [f64; 2] { [moehring_dkdx(x, y[0], phi, zk0), y[0] * y[0] * x] };
    let add = |y: [f64; 2], scale: f64, k: [f64; 2]| -> [f64; 2] {
        [y[0] + scale * k[0], y[1] + scale * k[1]]
    };
    let mut x = t0;
    let mut y = [kup, 0.0];
    let mut h = 0.05 * span * direction;
    let rtol = 1.0e-12;
    let atol = 1.0e-13;
    for _ in 0..100000 {
        let remaining = t_end - x;
        if remaining.abs() <= 1.0e-14 * span {
            break;
        }
        if h.abs() > remaining.abs() {
            h = remaining;
        }
        let k1 = deriv(x, y);
        let k2 = deriv(x + 0.2 * h, add(y, h * 0.2, k1));
        let mut y3 = [0.0; 2];
        for j in 0..2 {
            y3[j] = y[j] + h * (3.0 / 40.0 * k1[j] + 9.0 / 40.0 * k2[j]);
        }
        let k3 = deriv(x + 0.3 * h, y3);
        let mut y4 = [0.0; 2];
        for j in 0..2 {
            y4[j] = y[j] + h * (44.0 / 45.0 * k1[j] - 56.0 / 15.0 * k2[j] + 32.0 / 9.0 * k3[j]);
        }
        let k4 = deriv(x + 0.8 * h, y4);
        let mut y5 = [0.0; 2];
        for j in 0..2 {
            y5[j] = y[j]
                + h * (19372.0 / 6561.0 * k1[j] - 25360.0 / 2187.0 * k2[j]
                    + 64448.0 / 6561.0 * k3[j]
                    - 212.0 / 729.0 * k4[j]);
        }
        let k5 = deriv(x + 8.0 / 9.0 * h, y5);
        let mut y6 = [0.0; 2];
        for j in 0..2 {
            y6[j] = y[j]
                + h * (9017.0 / 3168.0 * k1[j] - 355.0 / 33.0 * k2[j]
                    + 46732.0 / 5247.0 * k3[j]
                    + 49.0 / 176.0 * k4[j]
                    - 5103.0 / 18656.0 * k5[j]);
        }
        let k6 = deriv(x + h, y6);
        let mut yn = [0.0; 2];
        for j in 0..2 {
            yn[j] = y[j]
                + h * (35.0 / 384.0 * k1[j] + 500.0 / 1113.0 * k3[j] + 125.0 / 192.0 * k4[j]
                    - 2187.0 / 6784.0 * k5[j]
                    + 11.0 / 84.0 * k6[j]);
        }
        let k7 = deriv(x + h, yn);
        let mut y4th = [0.0; 2];
        for j in 0..2 {
            y4th[j] = y[j]
                + h * (5179.0 / 57600.0 * k1[j] + 7571.0 / 16695.0 * k3[j] + 393.0 / 640.0 * k4[j]
                    - 92097.0 / 339200.0 * k5[j]
                    + 187.0 / 2100.0 * k6[j]
                    + 1.0 / 40.0 * k7[j]);
        }
        let err = ((yn[0] - y4th[0]).abs() / (atol + rtol * yn[0].abs().max(1.0)))
            .max((yn[1] - y4th[1]).abs() / (atol + rtol * yn[1].abs().max(1.0)));
        if err.is_finite() && (err <= 1.0 || h.abs() <= 1.0e-14 * span) {
            x += h;
            y = yn;
            let factor = if err > 0.0 {
                (0.9 * err.powf(-0.2)).clamp(0.2, 5.0)
            } else {
                5.0
            };
            h *= factor;
        } else {
            let factor = if err.is_finite() && err > 0.0 {
                (0.9 * err.powf(-0.25)).clamp(0.1, 0.5)
            } else {
                0.1
            };
            h *= factor;
        }
    }
    if xflow < 0.0 { y[1] } else { -y[1] }
}

/// Pressure equation of `moehring.f`.
#[allow(clippy::too_many_arguments)]
fn moehring_residual(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    element: &NetElement,
    e: usize,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
) -> Result<f64, SolveError> {
    let NetworkLaw::Moehring {
        kind,
        r_min,
        r_max,
        gap,
        r_shroud,
        node_up,
        node_down,
        omega,
        swirl_up,
        material,
        ..
    } = &element.law
    else {
        return Err(SolveError::Fluid(
            "moehring_residual called for a non-moehring element".into(),
        ));
    };
    let up = model
        .node_map
        .get(node_up)
        .copied()
        .and_then(|node| network.index(node))
        .ok_or_else(|| {
            SolveError::Fluid(format!(
                "element {}: Moehring upstream node {node_up} is not in the network",
                model.elements[element.model_index].id
            ))
        })?;
    let down = model
        .node_map
        .get(node_down)
        .copied()
        .and_then(|node| network.index(node))
        .ok_or_else(|| {
            SolveError::Fluid(format!(
                "element {}: Moehring downstream node {node_down} is not in the network",
                model.elements[element.model_index].id
            ))
        })?;
    let (mean_c1, mean_c3) = (
        element.corners[0].and_then(|node| network.index(node)),
        element.corners[1].and_then(|node| network.index(node)),
    );
    let mean_t = match (mean_c1, mean_c3) {
        (Some(a), Some(b)) => 0.5 * (temperature[a] + temperature[b]),
        _ => 0.5 * (temperature[up] + temperature[down]),
    };
    let (_cp, dvi, r) = gas_properties(model, deck, *material, mean_t)?;
    let r_up = match kind {
        MoehringKind::Centrifugal => *r_min,
        MoehringKind::Centripetal => *r_max,
    };
    let mut xflow = flow[e];
    match kind {
        MoehringKind::Centrifugal => {
            if xflow > 0.0 {
                xflow = -xflow;
            }
        }
        MoehringKind::Centripetal => {
            if xflow < 0.0 {
                xflow = -xflow;
            }
        }
    }
    let pup = pressure[up];
    let pdown = pressure[down];
    let tup = temperature[up];
    let omega = *omega;
    let rurd = r_min / r_max;
    let rsrmax = r_shroud / r_max;
    let k0 = 1.0 / (1.0 + (rsrmax.powf(3.6) * (rsrmax + 4.6 * gap / r_max)).powf(4.0 / 7.0));
    let kup = swirl_up / (omega * r_up);
    let cq = xflow * r * tup / (pup * omega * r_max.powi(3));
    let re_phi = (omega * r_max * r_max * pup) / (dvi * r * tup);
    let phi = cq * re_phi.powf(0.2);
    let zk0 = (1.0 - k0) / k0;
    let lambda2 = 2.0 * r / (omega * omega * r_max * r_max);
    let result = moehring_integral(phi, zk0, kup, rurd, xflow);
    let target = match kind {
        MoehringKind::Centrifugal => lambda2 * (pdown - pup) / (pdown + pup) * tup,
        MoehringKind::Centripetal => lambda2 * (pup - pdown) / (pup + pdown) * tup,
    };
    Ok(target - result)
}

/// `cp` used by the non-isothermal energy equation (`mafillnet.f`) at the
/// mean temperature of the element ends.
fn thermal_cp(
    model: &Model,
    deck: &FluidDeck,
    element: &NetElement,
    temperature: [f64; 2],
) -> Result<f64, SolveError> {
    let mean = 0.5 * (temperature[0] + temperature[1]);
    let material = network_law_material(&element.law);
    if let Ok((cp, _, _)) = gas_properties(model, deck, material, mean) {
        return Ok(cp);
    }
    if let Some(data) = fluid_material(model, deck, material)
        && let Some(cp) = interpolate_constant(&data.constants, mean, |row| row.specific_heat)
    {
        return Ok(cp);
    }
    Ok(1.0)
}

/// Thermal source added by an element to its downstream node
/// (`calcheatnet.f`, `resultnet.f` ATR/RTA block).
#[allow(clippy::too_many_arguments)]
fn element_heat(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    element: &NetElement,
    e: usize,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
) -> Result<f64, SolveError> {
    let q = flow[e];
    match &element.law {
        NetworkLaw::AbsoluteRelative {
            kind,
            u,
            ct,
            swirl_element,
            ..
        } => {
            let (Some(c1), Some(c3)) = (
                element.corners[0].and_then(|node| network.index(node)),
                element.corners[1].and_then(|node| network.index(node)),
            ) else {
                return Ok(0.0);
            };
            let ct = resolve_swirl_ct(
                model,
                deck,
                network,
                pressure,
                temperature,
                flow,
                *ct,
                *swirl_element,
            )?;
            let base = 0.5 * (u * u - 2.0 * u * ct) * q;
            let _ = (c1, c3);
            Ok(match kind {
                AtrKind::AbsoluteToRelative => base,
                AtrKind::RelativeToAbsolute => -base,
            })
        }
        NetworkLaw::Vortex {
            kind,
            r1,
            r2,
            omega,
            t_change,
            ..
        } => {
            let r1d = *r1;
            let r2d = *r2;
            let (rin, rout) = if q > 0.0 { (r1d, r2d) } else { (r2d, r1d) };
            let uin = omega * rin;
            let uout = omega * rout;
            let flag = t_change.round() as i32;
            match kind {
                VortexKind::Free => {
                    if flag == -1 {
                        Ok(0.5 * (uout * uout - uin * uin) * q)
                    } else {
                        Ok(0.0)
                    }
                }
                VortexKind::Forced => {
                    if flag == -1 {
                        Ok(0.5 * (uout * uout - uin * uin) * q)
                    } else if flag == 1 {
                        Ok((uout * uout - uin * uin) * q)
                    } else {
                        Ok(0.0)
                    }
                }
            }
        }
        _ => Ok(0.0),
    }
}

/// Energy residual of every corner node (`mafillnet.f` advection + heat
/// sources).  Returns `(energy, advection weight)` per node.
#[allow(clippy::too_many_arguments)]
fn mixed_thermal_residual(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    pressure: &[f64],
    temperature: &[f64],
    flow: &[f64],
    n: usize,
    t_scale: f64,
) -> Result<(Vec<f64>, Vec<f64>), SolveError> {
    let mut energy = vec![0.0; n];
    let mut weight = vec![0.0; n];
    for (e, element) in network.elements.iter().enumerate() {
        if element.open {
            continue;
        }
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        let q = flow[e];
        let cp = thermal_cp(model, deck, element, [temperature[c1], temperature[c3]])?;
        let heat = element_heat(
            model,
            deck,
            network,
            element,
            e,
            pressure,
            temperature,
            flow,
        )?;
        if q >= 0.0 {
            energy[c3] += cp * q * (temperature[c3] - temperature[c1]) - heat;
            weight[c3] += cp * q.abs() * t_scale;
        } else {
            energy[c1] += cp * (-q) * (temperature[c1] - temperature[c3]) - heat;
            weight[c1] += cp * q.abs() * t_scale;
        }
    }
    Ok((energy, weight))
}

/// Layout of the mixed network unknowns.
struct MixedLayout {
    p_var: Vec<Option<usize>>,
    q_var: Vec<Option<usize>>,
    q_fixed: Vec<Option<f64>>,
    a_var: Vec<Option<usize>>,
    a_fixed: Vec<Option<f64>>,
    t_var: Vec<Option<usize>>,
    /// Fixed temperatures and initial values of the free temperatures.
    t_base: Vec<f64>,
    t_scale: f64,
    thermal: bool,
    axial: f64,
    p_scale: f64,
    q_scale: f64,
}

fn gate_opening(value: f64) -> f64 {
    1.0 / (1.0 + (-value).exp())
}

fn gate_valve_flow(area: f64, alpha: f64, rho: f64, p1: f64, p3: f64, z1: f64, z3: f64) -> f64 {
    let zeta = table(&XGV, &YGV, alpha);
    let xk = zeta * loss(area);
    // The reduced solver smooths `sqrt(head)` around zero head; the gate
    // valve geometry is calibrated against the exact law (`pipempc`), so
    // use the unsmoothed relation here.
    let head = (p1 - p3) / rho + (z1 - z3);
    if head >= 0.0 {
        rho * (2.0 * head / xk).max(0.0).sqrt()
    } else {
        -rho * (-2.0 * head / xk).max(0.0).sqrt()
    }
}

fn mixed_norm(values: &[f64]) -> f64 {
    values.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
}

#[allow(clippy::too_many_arguments)]
fn mixed_residual(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    layout: &MixedLayout,
    z: &[f64],
    equations: &[ccx_model::Equation],
    x: &[f64],
    n: usize,
    m: usize,
) -> Result<Vec<f64>, SolveError> {
    let mut pressure = vec![0.0; n];
    for i in 0..n {
        pressure[i] = match layout.p_var[i] {
            Some(v) => x[v] * layout.p_scale,
            None => bc.pressure[i].unwrap_or(0.0),
        };
    }
    let mut flow = vec![0.0; m];
    for e in 0..m {
        flow[e] = match layout.q_var[e] {
            Some(v) => x[v] * layout.q_scale,
            None => layout.q_fixed[e].unwrap_or(0.0),
        };
    }
    let mut temperature = vec![0.0; n];
    for i in 0..n {
        temperature[i] = if layout.thermal {
            layout.t_var[i]
                .map(|v| x[v] * layout.t_scale)
                .unwrap_or(layout.t_base[i])
        } else {
            layout.t_base[i]
        };
    }
    let mut alpha = vec![0.0; m];
    for (e, element) in network.elements.iter().enumerate() {
        if let NetworkLaw::GateValve { alpha: a0, .. } = &element.law {
            alpha[e] = layout.a_fixed[e]
                .or_else(|| layout.a_var[e].map(|v| gate_opening(x[v])))
                .unwrap_or(if *a0 > 0.0 { *a0 } else { 0.5 });
        }
    }

    let mut residual = Vec::with_capacity(n + m + equations.len() + n);
    let mut continuity = vec![0.0; n];
    for (e, element) in network.elements.iter().enumerate() {
        if let Some(c1) = element.corners[0].and_then(|node| network.index(node)) {
            continuity[c1] += flow[e];
        }
        if let Some(c3) = element.corners[1].and_then(|node| network.index(node)) {
            continuity[c3] -= flow[e];
        }
    }
    for i in 0..n {
        residual.push((continuity[i] - bc.injection[i]) / layout.q_scale);
    }

    for (e, element) in network.elements.iter().enumerate() {
        if element.open {
            continue;
        }
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        match &element.law {
            NetworkLaw::Open => continue,
            NetworkLaw::AbsoluteRelative {
                kind,
                u,
                ct,
                swirl_element,
                material,
            } => {
                let value = absolute_relative_residual(
                    model,
                    deck,
                    network,
                    *kind,
                    *u,
                    *ct,
                    *swirl_element,
                    *material,
                    c1,
                    c3,
                    &pressure,
                    &temperature,
                    &flow,
                )?;
                residual.push(value / layout.p_scale);
            }
            NetworkLaw::Vortex { .. } => {
                let value = vortex_residual(
                    model,
                    deck,
                    network,
                    element,
                    e,
                    c1,
                    c3,
                    &pressure,
                    &temperature,
                    &flow,
                )?;
                residual.push(value);
            }
            NetworkLaw::Moehring { .. } => {
                let value = moehring_residual(
                    model,
                    deck,
                    network,
                    element,
                    e,
                    &pressure,
                    &temperature,
                    &flow,
                )?;
                residual.push(value);
            }
            _ => {
                let law_flow = match &element.law {
                    NetworkLaw::GateValve { area, material, .. } => {
                        let rho = density_of(model, *material);
                        if rho <= 0.0 {
                            return Err(SolveError::Fluid("gate valve has no *DENSITY".into()));
                        }
                        gate_valve_flow(
                            *area,
                            alpha[e],
                            rho,
                            pressure[c1],
                            pressure[c3],
                            z[c1],
                            z[c3],
                        )
                    }
                    NetworkLaw::Gas { .. } => gas_flow_fast(
                        model,
                        deck,
                        element,
                        [pressure[c1], pressure[c3]],
                        [temperature[c1], temperature[c3]],
                    )?,
                    _ => element_flow(
                        model,
                        deck,
                        element,
                        [pressure[c1], pressure[c3]],
                        [temperature[c1], temperature[c3]],
                        [z[c1], z[c3]],
                    )?,
                };
                residual.push((flow[e] - law_flow) / layout.q_scale);
            }
        }
    }

    for equation in equations {
        let mut value = 0.0;
        let mut row_scale = 0.0;
        let mut mapped = false;
        for term in &equation.terms {
            let (term_value, var_scale) = match term.dof {
                0 => {
                    let axial = layout.axial;
                    if let Some(e) = network
                        .elements
                        .iter()
                        .position(|element| element.middle == term.node)
                    {
                        mapped = true;
                        (flow[e] / axial, layout.q_scale / axial)
                    } else if let Some(value) = bc.fixed_node_flow.get(&term.node) {
                        mapped = true;
                        (*value / axial, layout.q_scale / axial)
                    } else {
                        continue;
                    }
                }
                1 => {
                    let Some(i) = network.index(term.node) else {
                        continue;
                    };
                    mapped = true;
                    (pressure[i], layout.p_scale)
                }
                2 => {
                    let Some(e) = network
                        .elements
                        .iter()
                        .position(|element| element.middle == term.node)
                    else {
                        continue;
                    };
                    mapped = true;
                    (alpha[e], 1.0)
                }
                10 => {
                    let Some(i) = network.index(term.node) else {
                        continue;
                    };
                    mapped = true;
                    (temperature[i], layout.t_scale.max(1.0))
                }
                _ => continue,
            };
            value += term.coef * term_value;
            row_scale += term.coef.abs() * var_scale;
        }
        if mapped {
            residual.push(value / row_scale.max(1.0e-12));
        }
    }

    if layout.thermal {
        let (energy, weight) = mixed_thermal_residual(
            model,
            deck,
            network,
            &pressure,
            &temperature,
            &flow,
            n,
            layout.t_scale,
        )?;
        for i in 0..n {
            if layout.t_var[i].is_some() {
                residual.push(energy[i] / weight[i].max(1.0e-300));
            }
        }
    }
    Ok(residual)
}

/// Mixed pressure / mass-flow / geometry Newton used by the networks with
/// gate-valve geometry, pressure-ratio elements or `*EQUATION` MPCs.
#[allow(clippy::too_many_arguments)]
fn solve_network_mixed(
    model: &Model,
    deck: &FluidDeck,
    step: Option<&Step>,
    network: &NetworkModel,
    bc: &NetworkBc,
    pressure: Vec<f64>,
    temperature: Vec<f64>,
    z: Vec<f64>,
    n: usize,
) -> Result<NetworkSolution, SolveError> {
    let m = network.elements.len();
    let equations: Vec<ccx_model::Equation> = match step {
        Some(step) if !step.equations.is_empty() => step.equations.clone(),
        _ => model.initial_equations.clone(),
    };
    let thermal_coupling = network.elements.iter().any(|element| {
        matches!(
            element.law,
            NetworkLaw::AbsoluteRelative { .. }
                | NetworkLaw::Vortex { .. }
                | NetworkLaw::Moehring { .. }
        )
    });

    let mut alpha_bc = vec![None; m];
    for boundary in model
        .initial_boundary
        .iter()
        .chain(step.into_iter().flat_map(|step| step.boundary.iter()))
    {
        if boundary.first_dof <= 2 && 2 <= boundary.last_dof {
            for (e, element) in network.elements.iter().enumerate() {
                if element.middle == boundary.node {
                    alpha_bc[e] = Some(boundary.value);
                }
            }
        }
    }

    let q_scale = {
        let fixed = bc
            .middle_flow
            .iter()
            .flatten()
            .fold(0.0_f64, |scale, value| scale.max(value.abs()));
        if fixed > 0.0 { fixed } else { 0.1 }
    };
    let fixed_pressures: Vec<f64> = bc.pressure.iter().flatten().copied().collect();
    let p_scale = if fixed_pressures.is_empty() {
        1.0e5
    } else {
        (fixed_pressures.iter().sum::<f64>() / fixed_pressures.len() as f64)
            .abs()
            .max(1.0)
    };

    let fixed_temperatures: Vec<f64> = bc
        .fixed_temperature
        .iter()
        .flatten()
        .copied()
        .filter(|value| value.abs() > 1.0e-12)
        .collect();
    let known_temperatures: Vec<f64> = bc
        .temperature
        .iter()
        .flatten()
        .copied()
        .filter(|value| value.abs() > 1.0e-12)
        .collect();
    let t_scale = if !fixed_temperatures.is_empty() {
        (fixed_temperatures.iter().sum::<f64>() / fixed_temperatures.len() as f64)
            .abs()
            .max(1.0)
    } else if !known_temperatures.is_empty() {
        (known_temperatures.iter().sum::<f64>() / known_temperatures.len() as f64)
            .abs()
            .max(1.0)
    } else {
        300.0
    };
    let mut layout = MixedLayout {
        p_var: vec![None; n],
        q_var: vec![None; m],
        q_fixed: vec![None; m],
        a_var: vec![None; m],
        a_fixed: vec![None; m],
        t_var: vec![None; n],
        t_base: temperature.clone(),
        t_scale,
        thermal: thermal_coupling,
        axial: axial_factor(model),
        p_scale,
        q_scale,
    };
    let mut nvar = 0usize;
    for i in 0..n {
        if bc.pressure[i].is_none() {
            layout.p_var[i] = Some(nvar);
            nvar += 1;
        }
    }
    for (e, element) in network.elements.iter().enumerate() {
        if let Some(value) = bc.middle_flow[e] {
            layout.q_fixed[e] = Some(value);
        } else {
            layout.q_var[e] = Some(nvar);
            nvar += 1;
        }
        if let NetworkLaw::GateValve { alpha, .. } = &element.law {
            if let Some(value) = alpha_bc[e] {
                layout.a_fixed[e] = Some(value);
            } else if *alpha > 0.0 {
                layout.a_fixed[e] = Some(*alpha);
            } else {
                layout.a_var[e] = Some(nvar);
                nvar += 1;
            }
        }
    }
    if thermal_coupling {
        for i in 0..n {
            if let Some(value) = bc.fixed_temperature[i] {
                layout.t_base[i] = value;
            } else {
                layout.t_var[i] = Some(nvar);
                nvar += 1;
            }
        }
    }

    let mut element_starts: Vec<Option<f64>> = vec![None; m];
    let mut known_sum = 0.0;
    let mut known_count = 0usize;
    for (e, element) in network.elements.iter().enumerate() {
        if element.open
            || matches!(
                element.law,
                NetworkLaw::GateValve { .. }
                    | NetworkLaw::AbsoluteRelative { .. }
                    | NetworkLaw::Vortex { .. }
                    | NetworkLaw::Moehring { .. }
            )
        {
            continue;
        }
        if let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) && let Ok(flow) = element_flow(
            model,
            deck,
            element,
            [pressure[c1], pressure[c3]],
            [temperature[c1], temperature[c3]],
            [z[c1], z[c3]],
        ) && flow.is_finite()
        {
            element_starts[e] = Some(flow);
            known_sum += flow.abs();
            known_count += 1;
        }
    }
    for (token, value) in &deck.initial_mass_flow {
        let nodes: Vec<usize> = if let Ok(id) = token.trim().parse::<i32>() {
            model.node_map.get(&id).copied().into_iter().collect()
        } else {
            model
                .node_set(token)
                .map(|nodes| nodes.to_vec())
                .unwrap_or_default()
        };
        for node in nodes {
            if let Some(e) = network
                .elements
                .iter()
                .position(|element| element.middle == node)
            {
                element_starts[e] = Some(*value);
            }
        }
    }
    let common_flow = if known_count > 0 {
        known_sum / known_count as f64
    } else {
        0.05
    };
    let mut x = vec![0.0; nvar];
    for i in 0..n {
        if let Some(v) = layout.p_var[i] {
            x[v] = pressure[i] / p_scale;
        }
    }
    for (e, element) in network.elements.iter().enumerate() {
        if let Some(v) = layout.q_var[e] {
            let start = if let Some(value) = element_starts[e] {
                value
            } else if matches!(element.law, NetworkLaw::GateValve { .. }) {
                0.05
            } else if element.open {
                common_flow
            } else if matches!(
                element.law,
                NetworkLaw::AbsoluteRelative { .. }
                    | NetworkLaw::Vortex { .. }
                    | NetworkLaw::Moehring { .. }
            ) {
                let sign = if let (Some(c1), Some(c3)) = (
                    element.corners[0].and_then(|node| network.index(node)),
                    element.corners[1].and_then(|node| network.index(node)),
                ) {
                    if pressure[c1] >= pressure[c3] {
                        1.0
                    } else {
                        -1.0
                    }
                } else {
                    1.0
                };
                sign * common_flow
            } else {
                common_flow
            };
            x[v] = start / q_scale;
        }
        if let Some(v) = layout.a_var[e] {
            x[v] = 0.0;
        }
    }
    if thermal_coupling {
        for i in 0..n {
            if let Some(v) = layout.t_var[i] {
                x[v] = layout.t_base[i] / layout.t_scale;
            }
        }
    }

    let mut residual = mixed_residual(model, deck, network, bc, &layout, &z, &equations, &x, n, m)?;
    let gas_network = network
        .elements
        .iter()
        .any(|element| is_gas_law(&element.law));
    let mut pressure_column = vec![false; nvar];
    for variable in layout.p_var.iter().flatten() {
        pressure_column[*variable] = true;
    }
    let mut norm = mixed_norm(&residual);
    let mut iterations = 0usize;
    let mut lambda = 1.0e-2_f64;
    for iteration in 0..150 {
        iterations = iteration;
        if norm <= 1.0e-8 {
            break;
        }
        let neq = residual.len();
        let mut jacobian = vec![0.0; neq * nvar];
        for column in 0..nvar {
            let central_pressure = pressure_column[column] && !gas_network;
            let saved = x[column];
            if central_pressure {
                // Central difference with an identical step for all pressure
                // columns keeps the derivative of a difference-driven law
                // antisymmetric (`centheat1` has a ~1e-3 Pa pressure drop on
                // a 1e5 Pa absolute level).
                let h = 1.0e-11;
                x[column] = saved + h;
                let plus =
                    mixed_residual(model, deck, network, bc, &layout, &z, &equations, &x, n, m)?;
                x[column] = saved - h;
                let minus =
                    mixed_residual(model, deck, network, bc, &layout, &z, &equations, &x, n, m)?;
                x[column] = saved;
                for row in 0..neq {
                    jacobian[row * nvar + column] = (plus[row] - minus[row]) / (2.0 * h);
                }
            } else {
                let h = 1.0e-7 * (1.0 + x[column].abs());
                x[column] = saved + h;
                let perturbed =
                    mixed_residual(model, deck, network, bc, &layout, &z, &equations, &x, n, m)?;
                x[column] = saved;
                for row in 0..neq {
                    jacobian[row * nvar + column] = (perturbed[row] - residual[row]) / h;
                }
            }
        }
        let mut column_norm = vec![0.0; nvar];
        for column in 0..nvar {
            let mut sum = 0.0;
            for row in 0..neq {
                let value = jacobian[row * nvar + column];
                sum += value * value;
            }
            column_norm[column] = sum.sqrt().max(1.0e-12);
        }
        let mut row_norm = vec![0.0; neq];
        for row in 0..neq {
            let mut sum = 0.0;
            for column in 0..nvar {
                let value = jacobian[row * nvar + column];
                sum += value * value;
            }
            row_norm[row] = sum.sqrt();
        }
        let active_rows: Vec<usize> = (0..neq).filter(|&row| row_norm[row] > 1.0e-14).collect();
        let mut accepted = false;
        if active_rows.len() == nvar {
            let mut matrix = vec![0.0; nvar * nvar];
            let mut rhs = vec![0.0; nvar];
            for (equation, &row) in active_rows.iter().enumerate() {
                let r_scale = row_norm[row];
                for column in 0..nvar {
                    matrix[equation * nvar + column] = jacobian[row * nvar + column] / r_scale;
                }
                rhs[equation] = -residual[row] / r_scale;
            }
            if let Ok(mut delta) = solve_dense(&matrix, &rhs, nvar) {
                // Iterative refinement in the row-equilibrated system; a wide
                // short liquid pipe can have a ~1e-3 Pa pressure drop on a
                // 1e5 Pa level (`centheat1`), so the raw elimination loses
                // accuracy in that near-null direction.
                for _ in 0..2 {
                    let mut linear_residual = rhs.clone();
                    for row in 0..nvar {
                        let mut sum = 0.0;
                        for column in 0..nvar {
                            sum = matrix[row * nvar + column].mul_add(delta[column], sum);
                        }
                        linear_residual[row] -= sum;
                    }
                    let Ok(correction) = solve_dense(&matrix, &linear_residual, nvar) else {
                        break;
                    };
                    for (value, corr) in delta.iter_mut().zip(correction) {
                        *value += corr;
                    }
                }
                let mut step = 1.0;
                for _ in 0..20 {
                    let mut trial = x.clone();
                    for i in 0..nvar {
                        trial[i] += step * delta[i];
                    }
                    if let Ok(values) = mixed_residual(
                        model, deck, network, bc, &layout, &z, &equations, &trial, n, m,
                    ) {
                        let trial_norm = mixed_norm(&values);
                        if trial_norm < norm {
                            x = trial;
                            residual = values;
                            norm = trial_norm;
                            lambda = (lambda * 0.3).max(1.0e-10);
                            accepted = true;
                            break;
                        }
                    }
                    step *= 0.5;
                }
            }
        }
        if !accepted {
            let mut normal = vec![0.0; nvar * nvar];
            let mut rhs = vec![0.0; nvar];
            for &row in &active_rows {
                for i in 0..nvar {
                    let ji = jacobian[row * nvar + i] / column_norm[i];
                    rhs[i] -= ji * residual[row];
                    for j in 0..nvar {
                        normal[i * nvar + j] += ji * (jacobian[row * nvar + j] / column_norm[j]);
                    }
                }
            }
            for _ in 0..30 {
                let mut matrix = normal.clone();
                for i in 0..nvar {
                    matrix[i * nvar + i] += lambda * (1.0 + normal[i * nvar + i].max(1.0e-12));
                }
                let Ok(scaled_delta) = solve_dense(&matrix, &rhs, nvar) else {
                    lambda *= 10.0;
                    continue;
                };
                let delta: Vec<f64> = scaled_delta
                    .iter()
                    .enumerate()
                    .map(|(index, value)| value / column_norm[index])
                    .collect();
                let mut step = 1.0;
                for _ in 0..20 {
                    let mut trial = x.clone();
                    for i in 0..nvar {
                        trial[i] += step * delta[i];
                    }
                    if let Ok(values) = mixed_residual(
                        model, deck, network, bc, &layout, &z, &equations, &trial, n, m,
                    ) {
                        let trial_norm = mixed_norm(&values);
                        if trial_norm < norm {
                            x = trial;
                            residual = values;
                            norm = trial_norm;
                            lambda = (lambda * 0.3).max(1.0e-10);
                            accepted = true;
                            break;
                        }
                    }
                    step *= 0.5;
                }
                if accepted {
                    break;
                }
                lambda *= 10.0;
            }
        }
        if !accepted {
            break;
        }
    }
    if norm > 1.0e-6 {
        return Err(SolveError::Fluid(format!(
            "mixed network Newton did not converge in {iterations} iterations \
             (residual {norm:.3e})"
        )));
    }

    let mut pressure_out = vec![0.0; n];
    for i in 0..n {
        pressure_out[i] = match layout.p_var[i] {
            Some(v) => x[v] * p_scale,
            None => bc.pressure[i].unwrap_or(0.0),
        };
    }
    let mut flows = vec![0.0; m];
    let mut geometry = vec![0.0; m];
    for (e, element) in network.elements.iter().enumerate() {
        flows[e] = match layout.q_var[e] {
            Some(v) => x[v] * q_scale,
            None => layout.q_fixed[e].unwrap_or(0.0),
        };
        if let NetworkLaw::GateValve { alpha, .. } = &element.law {
            geometry[e] = layout.a_fixed[e]
                .or_else(|| layout.a_var[e].map(|v| gate_opening(x[v])))
                .unwrap_or(if *alpha > 0.0 { *alpha } else { 0.5 });
        }
    }
    let mut corner_flow = vec![0.0; n];
    for (e, element) in network.elements.iter().enumerate() {
        let flow = flows[e];
        if let Some(c1) = element.corners[0].and_then(|node| network.index(node))
            && flow < 0.0
        {
            corner_flow[c1] += -flow;
        }
        if let Some(c3) = element.corners[1].and_then(|node| network.index(node))
            && flow > 0.0
        {
            corner_flow[c3] += flow;
        }
    }
    let mut temperature_out = vec![0.0; n];
    for i in 0..n {
        temperature_out[i] = if thermal_coupling {
            layout.t_var[i]
                .map(|v| x[v] * layout.t_scale)
                .unwrap_or(layout.t_base[i])
        } else {
            temperature[i]
        };
    }
    let static_temperature = compute_static_temperatures(
        model,
        deck,
        network,
        bc,
        &pressure_out,
        &mut temperature_out,
        &flows,
    );
    Ok(NetworkSolution {
        pressure: pressure_out,
        temperature: temperature_out,
        element_flow: flows,
        corner_flow,
        middle_temperature: vec![0.0; m],
        critical_depth: Vec::new(),
        static_temperature,
        geometry,
        iterations,
    })
}

/// Static temperature at every compact corner node (`resultnet.f`).
///
/// Isothermal gas pipes also write the downstream total temperature back into
/// `temperature` when it is not fixed by a `*BOUNDARY`.
#[allow(clippy::too_many_arguments)]
fn compute_static_temperatures(
    model: &Model,
    deck: &FluidDeck,
    network: &NetworkModel,
    bc: &NetworkBc,
    pressure: &[f64],
    temperature: &mut [f64],
    element_flows: &[f64],
) -> Vec<f64> {
    let n = network.node_count();
    let mut static_temperature = vec![0.0; n];
    let mut static_set = vec![false; n];
    // Isothermal downstream total temperature (`src/gaspipe_fanno.f`
    // kflag=1: `v(0,node2)=T1*(Tt2/T2)` when the downstream temperature is
    // free).  Initial conditions are only a starting guess, so the update is
    // applied unless a real `*BOUNDARY` fixes the temperature.
    for element in &network.elements {
        if element.open {
            continue;
        }
        if !matches!(
            element.law,
            NetworkLaw::Gas {
                adiabatic: false,
                ..
            }
        ) {
            continue;
        }
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        let Ok(state) = gas_element_state(
            model,
            deck,
            element,
            [pressure[c1], pressure[c3]],
            [temperature[c1], temperature[c3]],
            element.chamber,
        ) else {
            continue;
        };
        let low = if state.high == 0 { c3 } else { c1 };
        if bc.fixed_temperature[low].is_none() {
            temperature[low] = state.solution.total_temperature_outlet;
        }
    }
    for (element_index, element) in network.elements.iter().enumerate() {
        if element.open {
            continue;
        }
        let (Some(c1), Some(c3)) = (element.corners[0], element.corners[1]) else {
            continue;
        };
        let (Some(i1), Some(i3)) = (network.index(c1), network.index(c3)) else {
            continue;
        };
        match &element.law {
            NetworkLaw::Gas { .. } => {
                let (high_index, low_index) = if pressure[i1] >= pressure[i3] {
                    (i1, i3)
                } else {
                    (i3, i1)
                };
                if let Ok(state) = gas_element_state(
                    model,
                    deck,
                    element,
                    [pressure[i1], pressure[i3]],
                    [temperature[i1], temperature[i3]],
                    element.chamber,
                ) {
                    if !static_set[high_index] {
                        static_temperature[high_index] = state.solution.static_temperature_inlet;
                        static_set[high_index] = true;
                    }
                    if !static_set[low_index] {
                        static_temperature[low_index] = state.solution.static_temperature_outlet;
                        static_set[low_index] = true;
                    }
                }
            }
            NetworkLaw::RotatingGas {
                area1,
                area2,
                material,
                ..
            } => {
                let Ok((_, _, r)) = gas_properties(model, deck, *material, temperature[i1]) else {
                    continue;
                };
                let flow = element_flows[element_index];
                for (compact, area) in [(i1, *area1), (i3, *area2)] {
                    if static_set[compact] {
                        continue;
                    }
                    let mut value = temperature[compact];
                    for _ in 0..100 {
                        let Ok((cp, _mu, _)) = gas_properties(model, deck, *material, value) else {
                            break;
                        };
                        let kappa = cp / (cp - r);
                        let Ok(next) = ccx_fluid::ts_calc(
                            flow,
                            temperature[compact],
                            pressure[compact],
                            area,
                            kappa,
                            r,
                        ) else {
                            break;
                        };
                        if (next - value).abs() <= 1.0e-10 * value.abs().max(1.0) {
                            value = next;
                            break;
                        }
                        value = next;
                    }
                    static_temperature[compact] = value;
                    static_set[compact] = true;
                }
            }
            NetworkLaw::Restrictor {
                kind,
                geometry,
                material,
                ..
            } => {
                // `resultnet.f` updates `v(3)` every network iteration and
                // evaluates the gas properties at the previous `v(3)`, so at
                // convergence the static temperature satisfies
                // `Ts = ts_calc(..., kappa(Ts))`.  Iterate that fixed point.
                let Ok((_, _, r)) = gas_properties(model, deck, *material, temperature[i1]) else {
                    continue;
                };
                let flow = element_flows[element_index];
                for (compact, second) in [(i1, false), (i3, true)] {
                    if static_set[compact] {
                        continue;
                    }
                    let area = geometry.end_area(*kind, second);
                    let mut value = temperature[compact];
                    for _ in 0..100 {
                        let Ok((cp, _mu, _)) = gas_properties(model, deck, *material, value) else {
                            break;
                        };
                        let kappa = cp / (cp - r);
                        let Ok(next) = ccx_fluid::ts_calc(
                            flow,
                            temperature[compact],
                            pressure[compact],
                            area,
                            kappa,
                            r,
                        ) else {
                            break;
                        };
                        if (next - value).abs() <= 1.0e-10 * value.abs().max(1.0) {
                            value = next;
                            break;
                        }
                        value = next;
                    }
                    static_temperature[compact] = value;
                    static_set[compact] = true;
                }
            }
            _ => {}
        }
    }
    // `initialnet.f` marks a node as a chamber when it belongs to a real
    // input/output element or to more than two gas pipes/restrictors.  For
    // chambers `resultnet.f` copies the total temperature into `v(3)`.
    let chambers = chamber_flags(&network.nodes, &network.elements);
    for node in 0..n {
        if chambers[node] {
            static_temperature[node] = temperature[node];
        }
    }
    for index in 0..n {
        if !static_set[index] {
            static_temperature[index] = temperature[index];
        }
    }

    static_temperature
}

/// Solve the isothermal network problem of `model`.
pub fn solve_network(
    model: &Model,
    deck: &FluidDeck,
    step: Option<&Step>,
) -> Result<NetworkSolution, SolveError> {
    let network = build_network(model, step, deck)?;
    let n = network.node_count();
    if n == 0 {
        return Err(SolveError::Fluid(
            "network has no active corner nodes".into(),
        ));
    }
    let bc = network_bc(model, &network, deck, step);
    // `*NETWORK MPC, TYPE=QUADRATIC` (`networkmpc_lhs.f`/`_rhs.f`):
    // `a*v(dep) + b*v(master)^2 = 0`.  Only pressure dofs (network dof 2,
    // parser index 1) are supported; any other type/dof is reported instead
    // of being silently dropped.
    let mut network_mpcs: Vec<(usize, usize, f64, f64)> = Vec::new();
    for mpc in &model.network_mpcs {
        if !mpc.kind.eq_ignore_ascii_case("QUADRATIC") {
            return Err(SolveError::Fluid(format!(
                "*NETWORK MPC, TYPE={} is not supported (only QUADRATIC)",
                mpc.kind
            )));
        }
        if mpc.terms.len() != 2 {
            return Err(SolveError::Fluid(format!(
                "*NETWORK MPC, TYPE=QUADRATIC expects exactly two terms, got {}",
                mpc.terms.len()
            )));
        }
        let (dependent, master) = (mpc.terms[0], mpc.terms[1]);
        if dependent.dof != 1 || master.dof != 1 {
            return Err(SolveError::Fluid(
                "*NETWORK MPC is only implemented for pressure (dof 2)".into(),
            ));
        }
        let (Some(dep), Some(mas)) = (network.index(dependent.node), network.index(master.node))
        else {
            return Err(SolveError::Fluid(format!(
                "*NETWORK MPC references a node outside the network ({} / {})",
                dependent.node, master.node
            )));
        };
        network_mpcs.push((dep, mas, dependent.coef, master.coef));
    }
    let mut bc = bc;
    let mut free_outlets = Vec::new();
    for (index, element) in network.elements.iter().enumerate() {
        if !element.open || bc.middle_flow[index].is_some() {
            continue;
        }
        // An outlet has its real corner at local node 1 and the missing node
        // at local node 3 (`a, middle, 0`); an inlet is the opposite.
        if element.corners[1].is_some() {
            continue;
        }
        if let Some(corner) = element.corners[0]
            && let Some(compact) = network.index(corner)
            && bc.pressure[compact].is_none()
        {
            free_outlets.push(index);
        }
    }
    if free_outlets.len() == 1 {
        let mut net = 0.0;
        for (index, element) in network.elements.iter().enumerate() {
            if !element.open {
                continue;
            }
            let Some(flow) = bc.middle_flow[index] else {
                continue;
            };
            if element.corners[0].is_none() {
                net += flow;
            } else if element.corners[1].is_none() {
                net -= flow;
            }
        }
        net += bc.injection.iter().sum::<f64>();
        if net.abs() > 0.0 {
            bc.open_flow[free_outlets[0]] = Some(net);
        }
    }
    if network.elements.iter().any(|element| element.channel) {
        return solve_channel_network(model, deck, &network, &bc, step);
    }

    // Defaults for free temperatures: the mean of all known temperatures.
    let known: Vec<f64> = bc.temperature.iter().flatten().copied().collect();
    let has_gas = network
        .elements
        .iter()
        .any(|element| is_gas_law(&element.law));
    let has_restrictor = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::Restrictor { .. }));
    let has_branch = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::Branch { .. }));
    let has_liquid_branch = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::Branch { liquid: true, .. }));
    let default_temperature = if known.is_empty() {
        if has_gas { 293.15 } else { 0.0 }
    } else {
        known.iter().sum::<f64>() / known.len() as f64
    };
    let mut temperature: Vec<f64> = bc
        .temperature
        .iter()
        .map(|value| value.unwrap_or(default_temperature))
        .collect();
    // One averaging pass from neighbours so that a free node next to a
    // prescribed one gets a better first guess.
    let mut average = vec![0.0; n];
    let mut count = vec![0usize; n];
    for element in &network.elements {
        let Some(a) = element.corners[0].and_then(|node| network.index(node)) else {
            continue;
        };
        let Some(b) = element.corners[1].and_then(|node| network.index(node)) else {
            continue;
        };
        average[a] += temperature[b];
        average[b] += temperature[a];
        count[a] += 1;
        count[b] += 1;
    }
    for index in 0..n {
        if bc.temperature[index].is_none() && count[index] > 0 {
            temperature[index] = average[index] / count[index] as f64;
        }
    }

    // Initial pressures.
    let initial_pressure: Vec<Option<f64>> = {
        let mut values = vec![None; n];
        let resolve = |token: &str| -> Vec<usize> {
            if let Ok(id) = token.trim().parse::<i32>() {
                model
                    .node_map
                    .get(&id)
                    .and_then(|&index| network.index(index))
                    .into_iter()
                    .collect()
            } else {
                model
                    .node_set(token)
                    .map(|nodes| {
                        nodes
                            .iter()
                            .filter_map(|&node| network.index(node))
                            .collect()
                    })
                    .unwrap_or_default()
            }
        };
        for (token, value) in &deck.initial_total_pressure {
            for index in resolve(token) {
                values[index] = Some(*value);
            }
        }
        for (token, value) in &deck.initial_pressure {
            for index in resolve(token) {
                values[index] = Some(*value);
            }
        }
        values
    };
    let fixed_pressures: Vec<f64> = bc.pressure.iter().flatten().copied().collect();
    let mean_fixed = if fixed_pressures.is_empty() {
        1.0e5
    } else {
        fixed_pressures.iter().sum::<f64>() / fixed_pressures.len() as f64
    };
    let mut pressure = vec![0.0; n];
    let mut explicit = vec![false; n];
    for index in 0..n {
        pressure[index] = bc.pressure[index]
            .or(initial_pressure[index])
            .unwrap_or(mean_fixed);
        explicit[index] = bc.pressure[index].is_some() || initial_pressure[index].is_some();
        if matches!(element_kind_of(&network, index), Some(true)) && pressure[index] <= 0.0 {
            pressure[index] = mean_fixed.max(1.0);
        }
    }
    if has_liquid_branch {
        // The `*INITIAL CONDITIONS` of `branchliquid` are only a guess; the
        // converged pressures are close to the fixed outlets.
        for index in 0..n {
            if bc.pressure[index].is_none() {
                pressure[index] = mean_fixed;
            }
        }
    }

    // A gas network with a flat free-pressure start has zero pressure
    // differences on the interior elements; the corresponding Jacobian is
    // then singular (`restrictor-oil`).  Interpolate the free pressures
    // between the fixed/initial ones with a Gauss-Seidel average, exactly the
    // role of the Laplace initial pressure of `initialnet.f`.
    if has_gas && bc.pressure.iter().filter(|value| value.is_some()).count() >= 2 {
        let mut guess = pressure.clone();
        for _ in 0..5000 {
            let mut change = 0.0_f64;
            for index in 0..n {
                if explicit[index] {
                    continue;
                }
                let mut sum = 0.0;
                let mut count = 0usize;
                for element in &network.elements {
                    let other = if element.corners[0].and_then(|node| network.index(node))
                        == Some(index)
                    {
                        element.corners[1]
                    } else if element.corners[1].and_then(|node| network.index(node)) == Some(index)
                    {
                        element.corners[0]
                    } else {
                        continue;
                    };
                    if let Some(j) = other.and_then(|node| network.index(node)) {
                        sum += guess[j];
                        count += 1;
                    }
                }
                if count > 0 {
                    let value = sum / count as f64;
                    change = change.max((value - guess[index]).abs());
                    guess[index] = value;
                }
            }
            if change <= 1.0e-12 * mean_fixed.abs().max(1.0) {
                break;
            }
        }
        pressure = guess;
    }

    let z: Vec<f64> = network
        .nodes
        .iter()
        .map(|&node| {
            let co = model.nodes[node].x;
            -network.gravity[0] * co[0] - network.gravity[1] * co[1] - network.gravity[2] * co[2]
        })
        .collect();

    // Pumps: place the free side in the middle of the head/flow curve.  A
    // pressure boundary that is slightly above the shut-off head puts the
    // pump on the flat zero-flow extension, where the Jacobian is nearly
    // singular (`centheat1`); a mid-curve start avoids that plateau.
    for element in &network.elements {
        let NetworkLaw::Pump {
            curve,
            dg,
            material,
        } = &element.law
        else {
            continue;
        };
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        if curve.head.len() < 2 {
            continue;
        }
        let head_mid = 0.5 * (curve.head[0] + curve.head[curve.head.len() - 1]);
        let rho = density_of(model, *material);
        let dz = z[c3] - z[c1];
        if bc.pressure[c1].is_some() && bc.pressure[c3].is_none() {
            pressure[c3] = pressure[c1] + rho * (dg * head_mid - dz);
        } else if bc.pressure[c3].is_some() && bc.pressure[c1].is_none() {
            pressure[c1] = pressure[c3] - rho * (dg * head_mid - dz);
        }
    }

    // Gas networks: a linear conductance profile puts the strong pressure
    // drop on the high-loss elements instead of spreading it evenly.
    if (has_restrictor || (has_branch && !has_liquid_branch))
        && let Some(start) =
            linear_gas_start(model, deck, &network, &bc, &temperature, &z, mean_fixed, n)
    {
        for index in 0..n {
            if bc.pressure[index].is_none() && (has_branch || !explicit[index]) {
                pressure[index] = start[index];
            }
        }
    }

    // Liquid networks have a quadratic element law, so the Jacobian of a
    // state with zero head (the hydrostatic start) is singular.  A linear
    // conductance model around a nominal 1 m/s gives a physically meaningful
    // first pressure field (this is the role of the initial mass-flow guess
    // of `initialnet.f`).
    if network.elements.iter().all(|element| {
        element.open
            || matches!(
                element.law,
                NetworkLaw::Liquid { .. }
                    | NetworkLaw::Pump { .. }
                    | NetworkLaw::Branch { liquid: true, .. }
            )
    }) && network.elements.iter().any(|element| {
        matches!(
            element.law,
            NetworkLaw::Liquid { .. }
                | NetworkLaw::Pump { .. }
                | NetworkLaw::Branch { liquid: true, .. }
        )
    }) && let Some(linear) = linear_liquid_start(model, &network, &bc, &z, n)
    {
        pressure = linear;
    }

    // Rotating pipes change the free downstream total temperature; the flow
    // law needs that value, so update it before the pressure solve.
    update_rotating_temperatures(model, deck, &network, &bc, &pressure, &mut temperature);

    // Rotating pipes: use the kflag=1 incompressible/rotational estimate to
    // place the free downstream pressure before the Newton solve.  Without it
    // the Mach equation has no root at the mean-pressure start and the
    // finite-difference Jacobian is singular.
    let mut known_pressure: Vec<bool> = bc.pressure.iter().map(|p| p.is_some()).collect();
    for (index, element) in network.elements.iter().enumerate() {
        let NetworkLaw::RotatingGas {
            area1,
            area2,
            length,
            form_factor,
            diameter1,
            diameter2,
            radius1,
            radius2,
            omega,
            material,
            ..
        } = &element.law
        else {
            continue;
        };
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        // Known branch flow: the element's own middle BC, or the flow of an
        // adjacent open element.
        let mut known_flow = bc.middle_flow[index].map(f64::abs);
        if known_flow.is_none() {
            for (other_index, other) in network.elements.iter().enumerate() {
                if !other.open {
                    continue;
                }
                let touches = other.corners.iter().flatten().any(|node| {
                    Some(*node) == element.corners[0] || Some(*node) == element.corners[1]
                });
                if let (true, Some(flow)) = (touches, bc.open_flow[other_index]) {
                    known_flow = Some(flow.abs());
                    break;
                }
            }
        }
        let Some(q) = known_flow.filter(|q| *q > 0.0) else {
            continue;
        };
        let Ok((_cp, mu, r)) = gas_properties(
            model,
            deck,
            *material,
            0.5 * (temperature[c1] + temperature[c3]),
        ) else {
            continue;
        };
        let (r1, r2) = (*radius1, *radius2);
        let om2 = if r2 >= r1 {
            omega * omega
        } else {
            -(omega * omega)
        };
        let rho =
            0.5 * (pressure[c1] / (r * temperature[c1]) + pressure[c3] / (r * temperature[c3]));
        let term =
            rho * (pressure[c1] - pressure[c3]) + rho * rho * om2 * (r2 * r2 - r1 * r1) / 2.0;
        let forward = term >= 0.0;
        let (up, low) = if forward { (c1, c3) } else { (c3, c1) };
        if bc.pressure[low].is_some() {
            continue;
        }
        let area = if forward { *area1 } else { *area2 };
        let (r_up, r_low) = if forward { (r1, r2) } else { (r2, r1) };
        let pi = std::f64::consts::PI;
        let (d1, d2) = if (*form_factor - 1.0).abs() <= f64::EPSILON {
            (2.0 * (*area1 / pi).sqrt(), 2.0 * (*area2 / pi).sqrt())
        } else {
            (*diameter1, *diameter2)
        };
        let d = (0.5 * (d1 + d2)).max(1.0e-12);
        let reynolds = q * d / (mu * area);
        let lambda =
            ccx_fluid::friction_factor_form(reynolds, 0.0, ccx_fluid::FrictionLaw::Colebrook, 1.0);
        let friction_drop = (q / (rho * area)).powi(2) * lambda * length / (2.0 * d);
        let rotation = rho * om2 * (r_low * r_low - r_up * r_up) / 2.0;
        let estimate = pressure[up] - friction_drop + rotation;
        pressure[low] = estimate;
        // Invert the Mach equation for the free end pressure at the
        // prescribed flow.  The mass flow as a function of the downstream
        // pressure folds near the sonic point (`rotpipe3`), while the
        // element residual is monotone in that pressure.
        if q > 0.0 && known_pressure[up] && bc.pressure[low].is_none() {
            let signed_flow = if forward { q } else { -q };
            let mut p_free = estimate.max(1.0e-9);
            let mut cp_use = _cp;
            let mut solved_ok = false;
            // `mafillnet.f` evaluates cp and the viscosity at the mean
            // *static* temperature.  Iterate the properties together with
            // the pressure inversion (`rotpipe6`/`rotpipe7`).
            for _ in 0..8 {
                let kappa = cp_use / (cp_use - r);
                let p1v = if low == c3 { pressure[c1] } else { p_free };
                let p2v = if low == c3 { p_free } else { pressure[c3] };
                let ts1 = if element.chamber[0] {
                    temperature[c1]
                } else {
                    ccx_fluid::ts_calc(q, temperature[c1], p1v, *area1, kappa, r)
                        .unwrap_or(temperature[c1])
                };
                let ts2 = if element.chamber[1] {
                    temperature[c3]
                } else {
                    ccx_fluid::ts_calc(q, temperature[c3], p2v, *area2, kappa, r)
                        .unwrap_or(temperature[c3])
                };
                let Ok((cp_new, mu_new, _)) =
                    gas_properties(model, deck, *material, 0.5 * (ts1 + ts2))
                else {
                    break;
                };
                cp_use = cp_new;
                let pipe = ccx_fluid::RotatingPipe {
                    area1: *area1,
                    area2: *area2,
                    length: *length,
                    roughness: 0.0,
                    form_factor: *form_factor,
                    diameter1: *diameter1,
                    diameter2: *diameter2,
                    radius1: *radius1,
                    radius2: *radius2,
                    omega: *omega,
                    gas_constant: r,
                    specific_heat: cp_use,
                    viscosity: mu_new,
                };
                let solved = if low == c3 {
                    pipe.pressure_for_flow(
                        signed_flow,
                        pressure[c1],
                        p_free,
                        temperature[c1],
                        temperature[c3],
                        true,
                    )
                } else {
                    pipe.pressure_for_flow(
                        signed_flow,
                        pressure[c3],
                        p_free,
                        temperature[c1],
                        temperature[c3],
                        false,
                    )
                };
                let Ok(value) = solved else {
                    break;
                };
                if !value.is_finite() || value <= 0.0 {
                    break;
                }
                solved_ok = true;
                if (value - p_free).abs() <= 1.0e-9 * value.abs().max(1.0) {
                    p_free = value;
                    break;
                }
                p_free = value;
            }
            if solved_ok {
                pressure[low] = p_free;
                known_pressure[low] = true;
            }
        }
    }

    let equations: &[ccx_model::Equation] = match step {
        Some(step) if !step.equations.is_empty() => &step.equations,
        _ => &model.initial_equations,
    };
    let has_network_equation = equations.iter().any(|equation| {
        equation.terms.iter().any(|term| {
            network.index(term.node).is_some()
                || network
                    .elements
                    .iter()
                    .any(|element| element.middle == term.node)
        })
    });
    let has_gate_valve = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::GateValve { .. }));
    let has_extended_law = network.elements.iter().any(|element| {
        matches!(
            element.law,
            NetworkLaw::AbsoluteRelative { .. }
                | NetworkLaw::Vortex { .. }
                | NetworkLaw::Moehring { .. }
        )
    });
    let has_pump = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::Pump { .. }));
    if has_gate_valve || has_network_equation || has_extended_law || has_pump {
        return solve_network_mixed(
            model,
            deck,
            step,
            &network,
            &bc,
            pressure,
            temperature,
            z,
            n,
        );
    }

    // Closed liquid elements whose mass flow is prescribed: their momentum
    // equation replaces the continuity equation at one free end node (the
    // other unknown boundaries are carried by the open-end flow recovery).
    let mut fixed_flow_targets: Vec<(usize, usize)> = Vec::new();
    for (index, element) in network.elements.iter().enumerate() {
        if element.open || bc.middle_flow[index].is_none() {
            continue;
        }
        let NetworkLaw::Liquid { .. } = &element.law else {
            continue;
        };
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        let target = if bc.pressure[c3].is_none() {
            Some(c3)
        } else if bc.pressure[c1].is_none() {
            Some(c1)
        } else {
            None
        };
        if let Some(target) = target
            && !fixed_flow_targets.iter().any(|(row, _)| *row == target)
        {
            fixed_flow_targets.push((target, index));
        }
    }
    let residual_for = |p: &[f64]| -> Result<(Vec<f64>, f64), SolveError> {
        let mut residual = vec![0.0; n];
        let flows = compute_element_flows(model, deck, &network, &bc, p, &temperature, &z)?;
        let flow_scale = flows
            .iter()
            .fold(0.0_f64, |scale, flow| scale.max(flow.abs()));
        for (index, element) in network.elements.iter().enumerate() {
            let flow = flows[index];
            if element.open && bc.open_flow[index].is_none() {
                continue;
            }
            if let Some(c1) = element.corners[0].and_then(|node| network.index(node)) {
                residual[c1] += flow;
            }
            if let Some(c3) = element.corners[1].and_then(|node| network.index(node)) {
                residual[c3] -= flow;
            }
        }
        for &(row, index) in &fixed_flow_targets {
            let element = &network.elements[index];
            let (Some(c1), Some(c3)) = (
                element.corners[0].and_then(|node| network.index(node)),
                element.corners[1].and_then(|node| network.index(node)),
            ) else {
                continue;
            };
            if matches!(element.law, NetworkLaw::Liquid { .. }) {
                let law_flow = element_flow(
                    model,
                    deck,
                    element,
                    [p[c1], p[c3]],
                    [temperature[c1], temperature[c3]],
                    [z[c1], z[c3]],
                )?;
                residual[row] = law_flow - bc.middle_flow[index].unwrap_or(0.0);
            }
        }
        for index in 0..n {
            if let Some(fixed) = bc.pressure[index] {
                residual[index] = p[index] - fixed;
            } else if !fixed_flow_targets.iter().any(|(row, _)| *row == index) {
                residual[index] -= bc.injection[index];
            }
        }
        for &(dep, master, a, b) in &network_mpcs {
            let value = a * p[dep] + b * p[master] * p[master];
            residual[dep] = value / (a.abs() * p[dep].abs().max(1.0));
        }
        Ok((residual, flow_scale))
    };

    let liquid_all = network
        .elements
        .iter()
        .all(|element| element.open || matches!(element.law, NetworkLaw::Liquid { .. }))
        && network
            .elements
            .iter()
            .any(|element| matches!(element.law, NetworkLaw::Liquid { .. }));
    let free: Vec<usize> = (0..n).filter(|&i| bc.pressure[i].is_none()).collect();
    let max_iterations = 200;
    let mut iterations = 0;
    let mut converged = false;
    for iteration in 0..=max_iterations {
        iterations = iteration;
        let (residual, flow_scale) = residual_for(&pressure)?;
        let norm = residual.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
        let tolerance = if has_liquid_branch {
            (1.0e-8 * flow_scale).max(1.0e-10)
        } else if has_branch {
            (8.0e-2 * flow_scale).max(1.0e-6)
        } else {
            (1.0e-6 * flow_scale.min(1.0)).max(1.0e-12)
        };
        if norm <= tolerance {
            converged = true;
            break;
        }
        if iteration == max_iterations {
            break;
        }
        let mut jacobian = vec![0.0; n * n];
        if liquid_all {
            for (element_index, element) in network.elements.iter().enumerate() {
                let (Some(c1), Some(c3)) = (
                    element.corners[0].and_then(|node| network.index(node)),
                    element.corners[1].and_then(|node| network.index(node)),
                ) else {
                    continue;
                };
                if let NetworkLaw::Liquid {
                    area1,
                    area2,
                    xk_fwd,
                    xk_rev,
                    material,
                    ..
                } = &element.law
                {
                    if bc.middle_flow[element_index].is_none() {
                        let rho = density_of(model, *material);
                        let (_, d1, d3) = liquid_flow_and_gradient(
                            *area1,
                            *area2,
                            *xk_fwd,
                            *xk_rev,
                            rho,
                            pressure[c1],
                            pressure[c3],
                            z[c1],
                            z[c3],
                        );
                        jacobian[c1 * n + c1] += d1;
                        jacobian[c1 * n + c3] += d3;
                        jacobian[c3 * n + c1] -= d1;
                        jacobian[c3 * n + c3] -= d3;
                    }
                } else if let NetworkLaw::Pump {
                    curve,
                    dg,
                    material,
                } = &element.law
                {
                    let rho = density_of(model, *material);
                    let head =
                        (z[c3] - z[c1] + (pressure[c3] - pressure[c1]) / rho) / dg.max(1.0e-30);
                    let slope = curve.volumetric_flow_gradient(head) / dg.max(1.0e-30);
                    // flow = rho*Q(head); dQ/dp1 = -slope, dQ/dp2 = +slope.
                    let d1 = -slope;
                    jacobian[c1 * n + c1] += d1;
                    jacobian[c1 * n + c3] -= d1;
                    jacobian[c3 * n + c1] -= d1;
                    jacobian[c3 * n + c3] += d1;
                }
            }
        } else {
            for &column in &free {
                let eps = if has_pump {
                    1.0e-11 * (1.0 + pressure[column].abs())
                } else if has_liquid_branch {
                    1.0e-10 * (1.0 + pressure[column].abs())
                } else {
                    1.0e-7 * (1.0 + pressure[column].abs())
                };
                let saved = pressure[column];
                pressure[column] = saved + eps;
                let (perturbed, _) = residual_for(&pressure)?;
                pressure[column] = saved;
                for row in 0..n {
                    jacobian[row * n + column] = (perturbed[row] - residual[row]) / eps;
                }
            }
        }
        // Rows of fixed-flow liquid momentum equations replace continuity.
        if liquid_all {
            for &(row, index) in &fixed_flow_targets {
                for column in 0..n {
                    jacobian[row * n + column] = 0.0;
                }
                let element = &network.elements[index];
                let (Some(c1), Some(c3)) = (
                    element.corners[0].and_then(|node| network.index(node)),
                    element.corners[1].and_then(|node| network.index(node)),
                ) else {
                    continue;
                };
                if let NetworkLaw::Liquid {
                    area1,
                    area2,
                    xk_fwd,
                    xk_rev,
                    material,
                    ..
                } = &element.law
                {
                    let rho = density_of(model, *material);
                    let (_, d1, d3) = liquid_flow_and_gradient(
                        *area1,
                        *area2,
                        *xk_fwd,
                        *xk_rev,
                        rho,
                        pressure[c1],
                        pressure[c3],
                        z[c1],
                        z[c3],
                    );
                    jacobian[row * n + c1] = d1;
                    jacobian[row * n + c3] = d3;
                }
            }
        }
        // Rows of fixed pressures.
        for index in 0..n {
            if bc.pressure[index].is_some() {
                for column in 0..n {
                    jacobian[index * n + column] = if index == column { 1.0 } else { 0.0 };
                }
            }
        }
        let rhs: Vec<f64> = residual.iter().map(|value| -value).collect();
        let mut delta = solve_dense(&jacobian, &rhs, n)?;
        if has_liquid_branch {
            let mut max_relative = 0.0_f64;
            for &index in &free {
                max_relative =
                    max_relative.max(delta[index].abs() / pressure[index].abs().max(1.0e-30));
            }
            if max_relative > 0.02 {
                let factor = 0.02 / max_relative;
                for &index in &free {
                    delta[index] *= factor;
                }
            }
        }
        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let mut trial = pressure.clone();
            let mut ok = true;
            for index in 0..n {
                let value = pressure[index] + step * delta[index];
                if !value.is_finite() || (has_gas && value <= 0.0) {
                    ok = false;
                    break;
                }
                trial[index] = value;
            }
            if ok {
                let (trial_residual, _) = residual_for(&trial)?;
                let trial_norm = trial_residual.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
                if trial_norm < norm {
                    pressure = trial;
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !accepted {
            // No damped step reduced the residual: take the last (halved)
            // step only if it is finite, so the iteration keeps moving without
            // diverging.
            let mut trial = pressure.clone();
            for index in 0..n {
                let value = pressure[index] + step * delta[index];
                if value.is_finite() && (!has_gas || value > 0.0) {
                    trial[index] = value;
                }
            }
            if trial == pressure {
                break;
            }
            pressure = trial;
        }
    }
    if !converged {
        let (residual, _) = residual_for(&pressure)?;
        return Err(SolveError::Fluid(format!(
            "network Newton iteration did not converge in {iterations} iterations \
             (residual {:.3e})",
            residual.iter().fold(0.0_f64, |s, v| s.max(v.abs()))
        )));
    }

    // Element flows at the converged state and the active residual used to
    // recover the flow of open-end elements.
    let mut element_flows =
        compute_element_flows(model, deck, &network, &bc, &pressure, &temperature, &z)?;
    let mut active = vec![0.0; n];
    for (index, element) in network.elements.iter().enumerate() {
        let flow = element_flows[index];
        let (Some(c1), Some(c3)) = (
            element.corners[0].and_then(|node| network.index(node)),
            element.corners[1].and_then(|node| network.index(node)),
        ) else {
            continue;
        };
        if !element.open {
            active[c1] += flow;
            active[c3] -= flow;
        }
    }
    for (index, element) in network.elements.iter().enumerate() {
        if !element.open {
            continue;
        }
        if let Some(flow) = bc.open_flow[index] {
            element_flows[index] = flow;
            continue;
        }
        // `networkextrapolate.f` / `checkforhomnet.f`: the open element
        // carries the net flow of the branch at its real corner.
        let flow = match (element.corners[0], element.corners[1]) {
            (Some(corner), None) => -active[network.index(corner).unwrap_or(0)],
            (None, Some(corner)) => active[network.index(corner).unwrap_or(0)],
            _ => 0.0,
        };
        // Channels store the *inflow* sign at open ends (`channeljointfront.f`),
        // the pressurised network the outflow sign of `networkextrapolate.f`.
        element_flows[index] = if element.channel { -flow } else { flow };
    }

    // Corner mass flows (`networkextrapolate.f`): add the flow entering a
    // corner node from every incident element.
    let mut corner_flow = vec![0.0; n];
    for (index, element) in network.elements.iter().enumerate() {
        let flow = element_flows[index];
        if let Some(c1) = element.corners[0].and_then(|node| network.index(node))
            && flow < 0.0
        {
            corner_flow[c1] += -flow;
        }
        if let Some(c3) = element.corners[1].and_then(|node| network.index(node))
            && flow > 0.0
        {
            corner_flow[c3] += flow;
        }
    }

    update_rotating_temperatures(model, deck, &network, &bc, &pressure, &mut temperature);

    let static_temperature = compute_static_temperatures(
        model,
        deck,
        &network,
        &bc,
        &pressure,
        &mut temperature,
        &element_flows,
    );

    Ok(NetworkSolution {
        pressure,
        temperature,
        element_flow: element_flows,
        corner_flow,
        middle_temperature: vec![0.0; network.elements.len()],
        critical_depth: Vec::new(),
        static_temperature,
        geometry: vec![0.0; network.elements.len()],
        iterations,
    })
}

/// `Some(true)` when the node is attached to a gas element (used to keep gas
/// pressures positive).
fn element_kind_of(network: &NetworkModel, node: usize) -> Option<bool> {
    for element in &network.elements {
        if is_gas_law(&element.law)
            && (element.corners[0].and_then(|n| network.index(n)) == Some(node)
                || element.corners[1].and_then(|n| network.index(n)) == Some(node))
        {
            return Some(true);
        }
    }
    Some(false)
}

/// `true` for laws that use the compressible-gas state (`p>0`, `T` total).
fn is_gas_law(law: &NetworkLaw) -> bool {
    matches!(
        law,
        NetworkLaw::Gas { .. }
            | NetworkLaw::RotatingGas { .. }
            | NetworkLaw::Orifice { .. }
            | NetworkLaw::Preswirl { .. }
            | NetworkLaw::AbsoluteRelative { .. }
            | NetworkLaw::Vortex { .. }
            | NetworkLaw::UserP1 { .. }
            | NetworkLaw::Moehring { .. }
            | NetworkLaw::CarbonSeal { .. }
            | NetworkLaw::Characteristic { .. }
            | NetworkLaw::Labyrinth { .. }
            | NetworkLaw::Restrictor { .. }
            | NetworkLaw::Branch { liquid: false, .. }
    )
}

/// `true` for the elements that `initialnet.f` counts as pipes when it
/// computes the static temperature (gas pipes, rotating pipes and every
/// restrictor except `WALL ORIFICE`).
fn is_static_temperature_pipe(law: &NetworkLaw) -> bool {
    match law {
        NetworkLaw::Gas { .. } | NetworkLaw::RotatingGas { .. } => true,
        NetworkLaw::Restrictor { kind, .. } => *kind != ccx_fluid::RestrictorKind::WallOrifice,
        NetworkLaw::Branch { liquid, .. } => !liquid,
        NetworkLaw::UserP1 { pipe_like, .. } => *pipe_like,
        _ => false,
    }
}

/// Axial expansion factor `iaxial` of `elements.f`: `180` when the model
/// contains an axisymmetric `CAX*` element, otherwise `1`.
fn axial_factor(model: &Model) -> f64 {
    if model.elements.iter().any(|element| {
        element
            .etype
            .name()
            .trim()
            .to_ascii_uppercase()
            .starts_with("CAX")
    }) {
        180.0
    } else {
        1.0
    }
}

/// `true` when an output request explicitly lists `label`.
fn output_request_has(requests: &[ccx_model::OutputRequest], label: &str) -> bool {
    requests
        .iter()
        .flat_map(|request| request.keys.iter())
        .any(|key| key.eq_ignore_ascii_case(label))
}

/// `true` when a step writes network scalar fields to the `.frd` file and
/// has no `*NODE PRINT, U` (which shares the same displacement slots).
fn step_writes_network_file(step: Option<&Step>) -> bool {
    step.is_some_and(|step| {
        ["TT", "TS", "PT", "PS", "MF", "DEPT", "HCRI"]
            .iter()
            .any(|label| output_request_has(&step.output.node_file, label))
    }) && !step.is_some_and(|step| {
        step.output
            .node_print
            .iter()
            .any(|request| request.keys.is_empty() || request.has("U"))
    })
}

// ---------------------------------------------------------------------------
// Step results
// ---------------------------------------------------------------------------

/// Solve one network step and pack the values in a [`StepResult`].
fn network_step_result(
    model: &Model,
    deck: &FluidDeck,
    step_index: usize,
    time: f64,
    step: Option<&Step>,
) -> Result<StepResult, SolveError> {
    let network = build_network(model, step, deck)?;
    let solution = solve_network(model, deck, step)?;
    let axial = axial_factor(model);
    // The FRD network scalar blocks use the third displacement slot for both
    // `TOTEMP` and `STTEMP` (`frd.rs::network_component`), while the DAT `U`
    // print uses it for the static temperature/geometry.  Prefer the total
    // temperature when a `*NODE FILE` network request and no `*NODE PRINT U`
    // are present (`primaryair`, `networkmpc2`); this is also the value the
    // source writes through `v(0,node)`.
    let file_network = step_writes_network_file(step);
    // `axial` is the 180 wedges of an axisymmetric model.  CalculiX stores
    // the network flow per wedge: the `.dat` `U` print shows `v(1)` directly
    // (`mass flow / 180`), while `frd.c` multiplies `v(1)` by 180 for `MF`
    // (`filab` character 5 is `I` for axisymmetric models).  Our network
    // solution stores the full flow, so only the `.dat` branch divides it.
    let flow_divisor = if axial != 1.0 && file_network {
        1.0
    } else {
        axial
    };
    let file_total_temperature =
        step.is_some_and(|step| output_request_has(&step.output.node_file, "TT"));
    let mut displacements = vec![[0.0; 3]; model.nodes.len()];
    let mut temperatures = vec![0.0; model.nodes.len()];
    for (compact, &node) in network.nodes.iter().enumerate() {
        let third = if file_network && file_total_temperature {
            solution.temperature[compact]
        } else {
            solution
                .critical_depth
                .get(compact)
                .copied()
                .or_else(|| solution.static_temperature.get(compact).copied())
                .unwrap_or(solution.temperature[compact])
        };
        displacements[node] = [
            solution.corner_flow[compact] / flow_divisor,
            solution.pressure[compact],
            third,
        ];
        temperatures[node] = solution.temperature[compact];
    }
    let mut apply_standalone_flow = |boundary: &Boundary| {
        if boundary.first_dof == 0
            && network.index(boundary.node).is_none()
            && !network.middles.contains(&boundary.node)
        {
            displacements[boundary.node][0] = boundary.value / flow_divisor;
        }
    };
    for boundary in &model.initial_boundary {
        apply_standalone_flow(boundary);
    }
    if let Some(step) = step {
        for boundary in &step.boundary {
            apply_standalone_flow(boundary);
        }
    }
    for (element_index, element) in network.elements.iter().enumerate() {
        let middle = element.middle;
        displacements[middle][0] = solution.element_flow[element_index] / flow_divisor;
        if let Some(value) = solution.geometry.get(element_index) {
            displacements[middle][2] = *value;
        }
        if file_network {
            let corners: Vec<usize> = element
                .corners
                .iter()
                .flatten()
                .filter_map(|node| network.index(*node))
                .collect();
            if !corners.is_empty() {
                displacements[middle][1] = corners
                    .iter()
                    .map(|index| solution.pressure[*index])
                    .sum::<f64>()
                    / corners.len() as f64;
                displacements[middle][2] = corners
                    .iter()
                    .map(|index| solution.temperature[*index])
                    .sum::<f64>()
                    / corners.len() as f64;
            }
        }
        let mut middle_temperature = solution
            .middle_temperature
            .get(element_index)
            .copied()
            .unwrap_or(0.0);
        // A `*BOUNDARY`/initial temperature on a middle node is printed as-is
        // (`massflow_percent_ccx`: `Nall,0,0,500`).
        if let Some(value) = model
            .initial_temperature
            .iter()
            .find(|(node, _)| *node == middle)
            .map(|(_, value)| *value)
        {
            middle_temperature = value;
        }
        for boundary in model
            .initial_boundary
            .iter()
            .chain(step.into_iter().flat_map(|step| step.boundary.iter()))
        {
            if boundary.node == middle && boundary.first_dof <= 10 && 10 <= boundary.last_dof {
                middle_temperature = boundary.value;
            }
        }
        temperatures[middle] = middle_temperature;
    }
    // Structural nodes printed together with the network (channel walls)
    // keep their prescribed temperature (`channel2`: NWALL = 793 K).
    for (index, temperature) in temperatures.iter_mut().enumerate() {
        if network.index(index).is_some() || network.middles.contains(&index) {
            continue;
        }
        if let Some(value) = prescribed_temperature(model, step, index) {
            *temperature = value;
        }
    }
    Ok(StepResult {
        step: step_index,
        increment: 1,
        time,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements,
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: vec![[0.0; 3]; model.nodes.len()],
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures,
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    })
}

// ---------------------------------------------------------------------------
// CFD
// ---------------------------------------------------------------------------

/// Local frames of the `*TRANSFORM` cards, one entry per transformed node:
/// `(transform index, frame)`.
fn cfd_node_frames(model: &Model) -> Vec<Option<(usize, ccx_cfd::CfdLocalFrame)>> {
    let mut frames = vec![None; model.nodes.len()];
    for (index, transform) in model.transforms.iter().enumerate() {
        let frame = match transform.kind {
            ccx_model::TransformKind::Rectangular => ccx_cfd::CfdLocalFrame::Rectangular {
                e1: [
                    transform.params[0],
                    transform.params[1],
                    transform.params[2],
                ],
                e2: [
                    transform.params[3],
                    transform.params[4],
                    transform.params[5],
                ],
            },
            ccx_model::TransformKind::Cylindrical => ccx_cfd::CfdLocalFrame::Cylindrical {
                origin: [
                    transform.params[0],
                    transform.params[1],
                    transform.params[2],
                ],
                axis: [
                    transform.params[3] - transform.params[0],
                    transform.params[4] - transform.params[1],
                    transform.params[5] - transform.params[2],
                ],
            },
        };
        for &node in &transform.nodes {
            if let Some(slot) = frames.get_mut(node) {
                *slot = Some((index, frame));
            }
        }
    }
    frames
}

/// Add `coef * dof` to a sparse linear row, merging equal dofs.
fn add_constraint_term(row: &mut Vec<(ccx_cfd::CfdDof, f64)>, dof: ccx_cfd::CfdDof, coef: f64) {
    if coef == 0.0 {
        return;
    }
    if let Some(entry) = row.iter_mut().find(|(existing, _)| *existing == dof) {
        entry.1 += coef;
    } else {
        row.push((dof, coef));
    }
}

/// Convert the local `*EQUATION` terms to global CFD constraints.
///
/// A velocity component on a node with a `*TRANSFORM` is a local component
/// `local_i = e_i . u_global`; it is replaced by the three global components
/// weighted by the local axis (`transformatrix.f`).  The resulting rows are
/// reduced by Gaussian substitution so every dependent global dof is defined
/// once (the periodic velocity equations of `couseg` connect nodes at
/// different angles).
fn cfd_constraints(
    model: &Model,
    step: Option<&Step>,
) -> Result<Vec<ccx_cfd::CfdConstraint>, SolveError> {
    let frames = cfd_node_frames(model);
    let coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
    let mut out: Vec<ccx_cfd::CfdConstraint> = Vec::new();
    let mut dependents: Vec<(ccx_cfd::CfdDof, Vec<(ccx_cfd::CfdDof, f64)>)> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let equations = model
        .initial_equations
        .iter()
        .chain(step.into_iter().flat_map(|step| step.equations.iter()));
    for equation in equations {
        let Some(dependent) = equation.terms.first() else {
            continue;
        };
        if dependent.coef == 0.0 {
            continue;
        }
        // `ccx-input` copies the initial equations into the first step
        // (`parser.rs`): the dependent dof is unique in the deck, so the
        // first copy wins.
        if !seen.insert((dependent.node, dependent.dof)) {
            continue;
        }
        let mut row: Vec<(ccx_cfd::CfdDof, f64)> = Vec::new();
        let mut preferred: Option<ccx_cfd::CfdDof> = None;
        for term in &equation.terms {
            if term.coef.abs() <= 1.0e-12 {
                continue;
            }
            let local_transform = if term.dof <= 2 {
                frames.get(term.node).and_then(Option::as_ref)
            } else {
                None
            };
            if let Some((_, frame)) = local_transform {
                let axes = frame
                    .axes_at(coords[term.node])
                    .map_err(|error| SolveError::Fluid(error.to_string()))?;
                let axis = axes[term.dof];
                let mut pivot_component = 0usize;
                for (component, direction) in axis.iter().enumerate() {
                    if direction.abs() > axis[pivot_component].abs() {
                        pivot_component = component;
                    }
                }
                for (component, direction) in axis.iter().enumerate() {
                    let dof = ccx_cfd::CfdDof::Velocity {
                        node: term.node,
                        component,
                    };
                    if preferred.is_none() && component == pivot_component {
                        preferred = Some(dof);
                    }
                    add_constraint_term(&mut row, dof, term.coef * direction);
                }
            } else {
                let dof = cfd_dof(term.node, term.dof)?;
                if preferred.is_none() {
                    preferred = Some(dof);
                }
                add_constraint_term(&mut row, dof, term.coef);
            }
        }
        // Eliminate already-defined dependents.
        loop {
            let substitution = row
                .iter()
                .position(|(dof, _)| dependents.iter().any(|(dep, _)| dep == dof));
            let Some(position) = substitution else {
                break;
            };
            let (removed, coef) = row.remove(position);
            if let Some((_, masters)) = dependents.iter().find(|(dep, _)| *dep == removed) {
                for (master, master_coef) in masters.clone() {
                    add_constraint_term(&mut row, master, coef * master_coef);
                }
            }
        }
        row.retain(|(_, coef)| coef.abs() > 1.0e-12);
        if row.len() < 2 {
            continue;
        }
        // The first term of the `*EQUATION` row is the dependent dof (it
        // survives as `preferred` unless already eliminated); fall back to
        // the largest coefficient only when that dof was substituted.
        let (pivot_index, pivot) = if let Some(index) =
            preferred.and_then(|dof| row.iter().position(|(existing, _)| *existing == dof))
        {
            (index, row[index])
        } else {
            row.iter()
                .enumerate()
                .max_by(|a, b| {
                    a.1.1
                        .abs()
                        .partial_cmp(&b.1.1.abs())
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .map(|(index, term)| (index, *term))
                .unwrap()
        };
        let mut masters = Vec::with_capacity(row.len() - 1);
        for (index, (dof, coef)) in row.into_iter().enumerate() {
            if index != pivot_index {
                masters.push((dof, -coef / pivot.1));
            }
        }
        dependents.push((pivot.0, masters.clone()));
        out.push(ccx_cfd::CfdConstraint {
            dependent: pivot.0,
            masters,
            offset: 0.0,
        });
    }
    Ok(out)
}

fn cfd_dof(node: usize, dof: usize) -> Result<ccx_cfd::CfdDof, SolveError> {
    Ok(match dof {
        0..=2 => ccx_cfd::CfdDof::Velocity {
            node,
            component: dof,
        },
        3 => ccx_cfd::CfdDof::Pressure { node },
        10 => ccx_cfd::CfdDof::Temperature { node },
        other => {
            return Err(SolveError::Fluid(format!(
                "CFD *EQUATION uses dof {other} (node {node}); only velocity (1-3), pressure \
                 (4/8) and temperature (11) constraints are supported"
            )));
        }
    })
}

fn cfd_bcs(model: &Model, step: Option<&Step>) -> Vec<ccx_cfd::CfdBc> {
    let frames = cfd_node_frames(model);
    let n = model.nodes.len();
    let mut velocity = vec![[None; 3]; n];
    let mut local_velocity = vec![[None; 3]; n];
    let mut pressure = vec![None; n];
    let mut temperature = vec![None; n];
    let mut apply = |boundary: &Boundary| {
        for dof in boundary.first_dof..=boundary.last_dof {
            match dof {
                0..=2 => {
                    if frames.get(boundary.node).and_then(Option::as_ref).is_some() {
                        local_velocity[boundary.node][dof] = Some(boundary.value);
                    } else {
                        velocity[boundary.node][dof] = Some(boundary.value);
                    }
                }
                3 => pressure[boundary.node] = Some(boundary.value),
                10 => temperature[boundary.node] = Some(boundary.value),
                _ => {}
            }
        }
    };
    for boundary in &model.initial_boundary {
        apply(boundary);
    }
    if let Some(step) = step {
        for boundary in &step.boundary {
            apply(boundary);
        }
    }
    let mut bcs = Vec::new();
    // Group nodes by their prescribed velocity vector.
    let mut groups: Vec<([u64; 3], [f64; 3], Vec<usize>)> = Vec::new();
    let mut partial: [Vec<(u64, f64, Vec<usize>)>; 3] = std::array::from_fn(|_| Vec::new());
    for (node, values) in velocity.iter().enumerate() {
        let (Some(x), Some(y), Some(z)) = (values[0], values[1], values[2]) else {
            for (component, value) in values.iter().enumerate() {
                if let Some(value) = value {
                    let key = value.to_bits();
                    match partial[component].iter_mut().find(|group| group.0 == key) {
                        Some(group) => group.2.push(node),
                        None => partial[component].push((key, *value, vec![node])),
                    }
                }
            }
            continue;
        };
        let key = [x.to_bits(), y.to_bits(), z.to_bits()];
        let value = [x, y, z];
        if let Some(group) = groups.iter_mut().find(|group| group.0 == key) {
            group.2.push(node);
        } else {
            groups.push((key, value, vec![node]));
        }
    }
    for (_, value, nodes) in groups {
        if value == [0.0, 0.0, 0.0] {
            bcs.push(ccx_cfd::CfdBc::Wall { nodes });
        } else {
            bcs.push(ccx_cfd::CfdBc::Velocity { nodes, value });
        }
    }
    for (component, groups) in partial.into_iter().enumerate() {
        for (_, value, nodes) in groups {
            bcs.push(ccx_cfd::CfdBc::VelocityComponent {
                nodes,
                component,
                value,
            });
        }
    }
    // Transformed nodes: the prescribed components are local.
    let mut local_groups: Vec<(usize, ccx_cfd::CfdLocalFrame, usize, u64, f64, Vec<usize>)> =
        Vec::new();
    for (node, values) in local_velocity.iter().enumerate() {
        let Some((frame_id, frame)) = frames.get(node).and_then(Option::as_ref) else {
            continue;
        };
        for (component, value) in values.iter().enumerate() {
            let Some(value) = value else {
                continue;
            };
            let key = value.to_bits();
            if let Some(group) = local_groups
                .iter_mut()
                .find(|group| group.0 == *frame_id && group.2 == component && group.3 == key)
            {
                group.5.push(node);
            } else {
                local_groups.push((*frame_id, *frame, component, key, *value, vec![node]));
            }
        }
    }
    for (_, frame, component, _, value, nodes) in local_groups {
        bcs.push(ccx_cfd::CfdBc::LocalVelocityComponent {
            nodes,
            frame,
            component,
            value,
        });
    }
    // Group pressure nodes by value.
    let mut pressure_groups: Vec<(u64, f64, Vec<usize>)> = Vec::new();
    for (node, value) in pressure.iter().enumerate() {
        let Some(value) = value else {
            continue;
        };
        let key = value.to_bits();
        if let Some(group) = pressure_groups.iter_mut().find(|group| group.0 == key) {
            group.2.push(node);
        } else {
            pressure_groups.push((key, *value, vec![node]));
        }
    }
    if pressure_groups.is_empty() {
        bcs.push(ccx_cfd::CfdBc::Pressure {
            nodes: vec![0],
            value: 0.0,
        });
    } else {
        for (_, value, nodes) in pressure_groups {
            bcs.push(ccx_cfd::CfdBc::Pressure { nodes, value });
        }
    }
    // Group temperature nodes by value.
    let mut temperature_groups: Vec<(u64, f64, Vec<usize>)> = Vec::new();
    for (node, value) in temperature.iter().enumerate() {
        let Some(value) = value else {
            continue;
        };
        let key = value.to_bits();
        if let Some(group) = temperature_groups.iter_mut().find(|group| group.0 == key) {
            group.2.push(node);
        } else {
            temperature_groups.push((key, *value, vec![node]));
        }
    }
    for (_, value, nodes) in temperature_groups {
        bcs.push(ccx_cfd::CfdBc::Temperature { nodes, value });
    }
    bcs
}

/// `*DLOAD` body loads acting on the CFD domain (`CENTRIF`, `GRAV`).
fn cfd_body_force(model: &Model, step: Option<&Step>, time: f64) -> ccx_cfd::CfdBodyForce {
    let mut force = ccx_cfd::CfdBodyForce::none();
    let Some(step) = step else {
        return force;
    };
    for (index, load) in step.dload.iter().enumerate() {
        let amplitude = step
            .dload_amplitude
            .get(index)
            .and_then(|name| name.as_deref())
            .and_then(|name| model.amplitude(name))
            .map(|amplitude| amplitude.value(time))
            .unwrap_or(1.0);
        match load {
            ccx_model::Dload::Gravity {
                magnitude,
                direction,
                ..
            } => {
                for component in 0..3 {
                    force.acceleration[component] += magnitude * amplitude * direction[component];
                }
            }
            ccx_model::Dload::Centrifugal {
                omega2,
                point,
                axis,
                ..
            } => {
                if force.omega_squared == 0.0 {
                    force.axis_point = *point;
                    force.axis_direction = *axis;
                    force.omega_squared = omega2 * amplitude;
                } else {
                    force.omega_squared += omega2 * amplitude;
                }
            }
            _ => {}
        }
    }
    force
}

/// Turbulence model of the `*CFD` card (`src/cfds.f`).
fn turbulence_model(deck: &FluidDeck) -> ccx_cfd::CfdTurbulenceModel {
    match deck.turbulence_model.as_deref() {
        Some("KEPSILON") => ccx_cfd::CfdTurbulenceModel::KEpsilon,
        Some("KOMEGA") => ccx_cfd::CfdTurbulenceModel::KOmega,
        Some("BSL") => ccx_cfd::CfdTurbulenceModel::Bsl,
        Some("SST") => ccx_cfd::CfdTurbulenceModel::Sst,
        _ => ccx_cfd::CfdTurbulenceModel::None,
    }
}

/// Freestream data and the `SOLIDSURFACE`/`FREESTREAM SURFACE` node sets of
/// the turbulence model (`*VALUES AT INFINITY`, `src/applybounfem.f`).
fn turbulence_input<'a>(
    model: &'a Model,
    deck: &FluidDeck,
) -> Option<ccx_cfd::CfdTurbulenceInput<'a>> {
    let values = deck.values_at_infinity?;
    Some(ccx_cfd::CfdTurbulenceInput {
        freestream_velocity: values[1],
        reference_length: values[4],
        wall_nodes: model
            .node_set("SOLIDSURFACE")
            .map(Vec::as_slice)
            .unwrap_or(&[]),
        freestream_nodes: model
            .node_set("FREESTREAM SURFACE")
            .map(Vec::as_slice)
            .unwrap_or(&[]),
    })
}

/// Map and solve the incompressible CFD elements of a step.
fn cfd_step_result(
    model: &Model,
    deck: &FluidDeck,
    step_index: usize,
    time: f64,
    step: Option<&Step>,
) -> Result<(StepResult, ccx_cfd::CfdResult), SolveError> {
    if deck.cfd_compressible {
        return Err(SolveError::Fluid(
            "*CFD,COMPRESSIBLE: compressible CFD is not implemented (incompressible solver only)"
                .into(),
        ));
    }
    if deck.cfd_shallow_water {
        return Err(SolveError::Fluid(
            "*CFD,SHALLOW WATER: shallow-water CFD is not implemented".into(),
        ));
    }
    let elements: Vec<usize> = model
        .elements
        .iter()
        .enumerate()
        .filter(|(_, element)| is_cfd_element(element))
        .map(|(index, _)| index)
        .collect();
    if elements.is_empty() {
        return Err(SolveError::Fluid("no CFD element in the model".into()));
    }
    let mesh = ccx_cfd::CfdMesh {
        etypes: elements
            .iter()
            .map(|&index| model.elements[index].etype.clone())
            .collect(),
        connectivity: elements
            .iter()
            .map(|&index| model.elements[index].nodes.clone())
            .collect(),
        coords: model.nodes.iter().map(|node| node.x).collect(),
        thickness: Vec::new(),
    };
    // Fluid properties: density from *DENSITY, viscosity from *FLUID
    // CONSTANTS at the mean prescribed temperature.
    let material_index = model.material_of(elements[0]);
    let density = density_of(model, material_index);
    let mean_temperature = {
        let values: Vec<f64> = model.initial_temperature.iter().map(|(_, t)| *t).collect();
        if values.is_empty() {
            293.15
        } else {
            values.iter().sum::<f64>() / values.len() as f64
        }
    };
    let viscosity = fluid_material(model, deck, material_index)
        .and_then(|data| {
            interpolate_constant(&data.constants, mean_temperature, |row| row.viscosity)
        })
        .unwrap_or(1.0e-3);
    if density <= 0.0 || viscosity <= 0.0 {
        return Err(SolveError::Fluid(format!(
            "invalid CFD properties rho={density}, mu={viscosity}"
        )));
    }
    let properties = ccx_cfd::CfdProperties { density, viscosity };

    // Linear constraints (the periodic `*EQUATION` blocks) and the optional
    // energy equation.  CalculiX has no periodic approximation: the MPCs are
    // eliminated exactly (`src/mafillplhs.f`/`src/applybounfem.f`).
    let constraints = cfd_constraints(model, step)?;
    let bcs = cfd_bcs(model, step);
    let has_temperature_bc = bcs
        .iter()
        .any(|bc| matches!(bc, ccx_cfd::CfdBc::Temperature { .. }));
    let conductivity = material_index
        .and_then(|index| model.materials.get(index))
        .and_then(|material| material.conductivity);
    let initial_temperature = if model.initial_temperature.is_empty() {
        None
    } else {
        Some(mean_temperature)
    };
    let specific_heat = fluid_material(model, deck, material_index)
        .and_then(|data| {
            interpolate_constant(&data.constants, mean_temperature, |row| row.specific_heat)
        })
        .unwrap_or(1.0);
    let thermal = if has_temperature_bc {
        conductivity.map(|conductivity| ccx_cfd::CfdThermal {
            conductivity,
            specific_heat,
            reference_temperature: initial_temperature.unwrap_or(0.0),
        })
    } else {
        None
    };
    let setup = ccx_cfd::CfdSetup {
        constraints: &constraints,
        thermal,
        turbulence: turbulence_model(deck),
        turbulence_input: turbulence_input(model, deck),
    };
    let options = ccx_cfd::CfdOptions {
        steady: true,
        ..ccx_cfd::CfdOptions::default()
    };
    let body_force = cfd_body_force(model, step, time);
    let result = ccx_cfd::solve_steady_with_body_force(
        &mesh,
        &properties,
        &bcs,
        &options,
        &setup,
        &body_force,
    )
    .map_err(|error| SolveError::Fluid(error.to_string()))?;
    let temperatures = result.temperatures.clone();

    let reactions: Vec<[f64; 3]> = result
        .pressures
        .iter()
        .map(|&pressure| [pressure, 0.0, 0.0])
        .collect();
    // `ccx-io`'s `SVF` writer reads the integration-point stresses from
    // `StepResult::elements` (`printoutintfluidfem.f`).  `CfdResult` indexes
    // its stress points by position in the `CfdMesh`, not by model element
    // index, so map them back through `elements`.
    let mut stress_by_element: BTreeMap<usize, Vec<ccx_model::IntegrationPointResult>> =
        BTreeMap::new();
    for point in &result.stress_points {
        let Some(&element) = elements.get(point.element) else {
            continue;
        };
        stress_by_element
            .entry(element)
            .or_default()
            .push(ccx_model::IntegrationPointResult {
                point: [0.0; 3],
                strain: [0.0; 6],
                stress: point.stress,
                energy: 0.0,
            });
    }
    let element_results: Vec<ccx_model::ElementResult> = stress_by_element
        .into_iter()
        .map(|(element, integration_points)| ccx_model::ElementResult {
            element,
            integration_points,
        })
        .collect();
    let step_result = StepResult {
        step: step_index,
        increment: 1,
        time,
        load_factor: 1.0,
        nodal: NodalResults {
            displacements: result.velocities.clone(),
            reactions,
            velocities: result.velocities.clone(),
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures,
        },
        elements: element_results,
        total_force: [0.0; 3],
    };
    Ok((step_result, result))
}

// ---------------------------------------------------------------------------
// Public driver
// ---------------------------------------------------------------------------

/// `true` when the model also contains structural (continuum) elements.
fn has_structural_elements(model: &Model) -> bool {
    model.elements.iter().any(|element| {
        let name = element.etype.name().trim().to_ascii_uppercase();
        !is_network_element(element)
            && !is_cfd_element(element)
            && (name.starts_with("CAX")
                || name.starts_with("CPE")
                || name.starts_with("CPS")
                || name.starts_with("C3D")
                || name.starts_with("S")
                || name.starts_with("B"))
    })
}

/// Merge the network nodal values into a structural `StepResult` obtained by
/// the ordinary static driver (the `PxNP` pressure load of `artery1` /
/// `gaspres`).
fn merge_network_result(
    network: &NetworkModel,
    solution: &NetworkSolution,
    result: &mut StepResult,
    model: &Model,
    middle_pressure: bool,
) {
    let axial = axial_factor(model);
    for (compact, &node) in network.nodes.iter().enumerate() {
        let third = solution
            .critical_depth
            .get(compact)
            .copied()
            .or_else(|| solution.static_temperature.get(compact).copied())
            .unwrap_or(solution.temperature[compact]);
        result.nodal.displacements[node] = [
            solution.corner_flow[compact] / axial,
            solution.pressure[compact],
            third,
        ];
        result.nodal.temperatures[node] = solution.temperature[compact];
    }
    for (element_index, element) in network.elements.iter().enumerate() {
        let middle = element.middle;
        result.nodal.displacements[middle][0] = solution.element_flow[element_index] / axial;
        let corners: Vec<usize> = element
            .corners
            .iter()
            .flatten()
            .filter_map(|node| network.index(*node))
            .collect();
        if !corners.is_empty() {
            if middle_pressure {
                result.nodal.displacements[middle][1] = corners
                    .iter()
                    .map(|index| solution.pressure[*index])
                    .sum::<f64>()
                    / corners.len() as f64;
            }
            result.nodal.displacements[middle][2] = corners
                .iter()
                .map(|index| solution.temperature[*index])
                .sum::<f64>()
                / corners.len() as f64;
        }
        if let Some(value) = solution.middle_temperature.get(element_index) {
            result.nodal.temperatures[middle] = *value;
        }
    }
}

/// Recover the axisymmetric `(rr, zz, theta)` tensor from the Cartesian
/// wedge frame used by `ccx-elements2::axisym_results` and rotate it to
/// another wedge angle.  The transformation is the one documented in
/// `ccx-elements2/src/axisym.rs` (local `[rr, zz, tt, rz]` with `xy = rz`);
/// it is applied identically to stress and engineering strain like the source.
fn rotate_axisymmetric_from_frame(tensor: &[f64; 6], from: f64, to: f64) -> [f64; 6] {
    let (sc, cc) = (from.sin(), from.cos());
    let det = cc * cc - sc * sc;
    let (rr, tt, rz) = if det.abs() > 1.0e-12 {
        (
            (cc * cc * tensor[0] - sc * sc * tensor[2]) / det,
            (-sc * sc * tensor[0] + cc * cc * tensor[2]) / det,
            if cc.abs() > 1.0e-12 {
                tensor[3] / cc
            } else {
                tensor[5] / sc
            },
        )
    } else {
        (tensor[0], tensor[2], tensor[3])
    };
    let (st, ct) = (to.sin(), to.cos());
    [
        rr * ct * ct + tt * st * st,
        tensor[1],
        rr * st * st + tt * ct * ct,
        rz * ct,
        (rr - tt) * st * ct,
        rz * st,
    ]
}

/// Recompute the CAX8 integration-point stress/strain from the converged
/// nodal displacement at the 27 Gauss points of CalculiX's expanded 2-degree
/// wedge (`gauss3d3`: 3x3 in-plane points times three zeta layers).
///
/// The nonlinear driver uses its 2x2 axisymmetric rule without the Cartesian
/// wedge rotation and the linear element routine uses only the first layer
/// of the 2x2 rule; `printoutint.f` always prints `gauss3d3`.  This is a
/// total-Lagrangian elastic evaluation identical to `e_c3d.f`'s linear
/// elastic branch: Green-Lagrange strain, second Piola-Kirchhoff stress
/// `S = D g`, Cauchy push-forward `F S F^T / J`, then the rotation into the
/// Cartesian frame of each wedge layer.
fn expand_axisymmetric_results(
    model: &Model,
    results: &mut [StepResult],
) -> Result<(), SolveError> {
    use ccx_fem::quadrature::QuadPoint;
    use ccx_fem::shape::{self, ShapeKind};

    const WEDGE_HALF_ANGLE: f64 = std::f64::consts::PI / 180.0;
    const GAUSS3_LAYERS: [f64; 3] = [-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4];
    let det3 = |m: [[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let eval_point = |quad_point: &QuadPoint,
                      coords: &[[f64; 2]],
                      disp: &[[f64; 2]],
                      d: &[[f64; 6]; 6]|
     -> Option<([f64; 6], [f64; 6], f64)> {
        let sv = shape::evaluate(
            ShapeKind::Quad8,
            quad_point.point[0],
            quad_point.point[1],
            0.0,
        );
        let mut jac = [[0.0_f64; 2]; 2];
        for (a, x) in coords.iter().enumerate() {
            for i in 0..2 {
                for k in 0..2 {
                    jac[i][k] += x[i] * sv.d[a][k];
                }
            }
        }
        let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
        if !det.is_finite() || det.abs() <= f64::MIN_POSITIVE {
            return None;
        }
        let inv = [
            [jac[1][1] / det, -jac[0][1] / det],
            [-jac[1][0] / det, jac[0][0] / det],
        ];
        let mut dndx = [[0.0_f64; 2]; 8];
        for a in 0..8 {
            for r in 0..2 {
                dndx[a][r] = sv.d[a][0] * inv[0][r] + sv.d[a][1] * inv[1][r];
            }
        }
        let mut radius = 0.0;
        let mut axial_coord = 0.0;
        for a in 0..8 {
            radius += sv.n[a] * coords[a][0];
            axial_coord += sv.n[a] * coords[a][1];
        }
        if !radius.is_finite() || radius <= 0.0 {
            return None;
        }
        let mut f = [[0.0_f64; 3]; 3];
        f[0][0] = 1.0;
        f[1][1] = 1.0;
        f[2][2] = 1.0;
        let mut ur = 0.0;
        for a in 0..8 {
            let du = disp[a];
            ur += sv.n[a] * du[0];
            for i in 0..2 {
                for j in 0..2 {
                    f[i][j] += du[i] * dndx[a][j];
                }
            }
        }
        f[2][2] = 1.0 + ur / radius;
        let mut c = [[0.0_f64; 3]; 3];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                for fk in &f {
                    *value += fk[i] * fk[j];
                }
            }
        }
        let g = [
            0.5 * (c[0][0] - 1.0),
            0.5 * (c[1][1] - 1.0),
            0.5 * (c[2][2] - 1.0),
            c[0][1],
            c[0][2],
            c[1][2],
        ];
        let mut pk2 = [0.0_f64; 6];
        for (i, value) in pk2.iter_mut().enumerate() {
            *value = (0..6).map(|k| d[i][k] * g[k]).sum();
        }
        let jdet = det3(f);
        if !jdet.is_finite() || jdet.abs() <= f64::MIN_POSITIVE {
            return None;
        }
        let st = [
            [pk2[0], pk2[3], pk2[4]],
            [pk2[3], pk2[1], pk2[5]],
            [pk2[4], pk2[5], pk2[2]],
        ];
        let mut fs = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    fs[i][j] += f[i][k] * st[k][j];
                }
            }
        }
        let mut sigma = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    sigma[i][j] += fs[i][k] * f[j][k];
                }
            }
        }
        let inv_det = 1.0 / jdet;
        let cauchy = [
            sigma[0][0] * inv_det,
            sigma[1][1] * inv_det,
            sigma[2][2] * inv_det,
            sigma[0][1] * inv_det,
            sigma[0][2] * inv_det,
            sigma[1][2] * inv_det,
        ];
        let _ = axial_coord;
        let energy = 0.5 * (0..6).map(|i| pk2[i] * g[i]).sum::<f64>();
        Some((cauchy, g, energy))
    };

    let quad_points = ccx_fem::quadrature::quad(3);
    for result in results.iter_mut() {
        let existing: std::collections::HashMap<usize, ccx_model::ElementResult> = result
            .elements
            .iter()
            .map(|entry| (entry.element, entry.clone()))
            .collect();
        let mut rebuilt = Vec::with_capacity(model.elements.len());
        for index in 0..model.elements.len() {
            let Some(element) = model.elements.get(index) else {
                continue;
            };
            if element.etype != ccx_model::ElementType::CAX8 {
                if let Some(entry) = existing.get(&index) {
                    rebuilt.push(entry.clone());
                }
                continue;
            }
            let element_result = existing.get(&index);
            let Some(section) = model.section_of(index) else {
                if let Some(entry) = element_result {
                    rebuilt.push(entry.clone());
                }
                continue;
            };
            let Some(material) = model.materials.get(model.sections[section].material()) else {
                if let Some(entry) = element_result {
                    rebuilt.push(entry.clone());
                }
                continue;
            };
            let Ok(d) = ccx_fem::material::d6(material) else {
                if let Some(entry) = element_result {
                    rebuilt.push(entry.clone());
                }
                continue;
            };
            let mut coords = Vec::with_capacity(8);
            let mut displacements = Vec::with_capacity(8);
            for &node in &element.nodes {
                let x = model.nodes[node].x;
                coords.push([x[0], x[1]]);
                let u = result
                    .nodal
                    .displacements
                    .get(node)
                    .copied()
                    .unwrap_or([0.0; 3]);
                displacements.push([u[0], u[1]]);
            }
            let mut in_plane = Vec::with_capacity(9);
            let mut ok = true;
            for q in &quad_points {
                if let Some(values) = eval_point(q, &coords, &displacements, &d) {
                    in_plane.push(values);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok || in_plane.len() != 9 {
                if let Some(entry) = element_result {
                    rebuilt.push(entry.clone());
                }
                continue;
            }
            let mut expanded = Vec::with_capacity(27);
            for zeta in GAUSS3_LAYERS {
                let angle = zeta * WEDGE_HALF_ANGLE;
                for (local_stress, local_strain, energy) in &in_plane {
                    let stress = rotate_axisymmetric_from_frame(
                        &[
                            local_stress[0],
                            local_stress[1],
                            local_stress[2],
                            local_stress[3],
                            0.0,
                            0.0,
                        ],
                        0.0,
                        angle,
                    );
                    let strain = rotate_axisymmetric_from_frame(
                        &[
                            local_strain[0],
                            local_strain[1],
                            local_strain[2],
                            local_strain[3],
                            0.0,
                            0.0,
                        ],
                        0.0,
                        angle,
                    );
                    expanded.push(ccx_model::IntegrationPointResult {
                        point: [0.0, 0.0, 0.0],
                        strain,
                        stress,
                        energy: *energy,
                    });
                }
            }
            rebuilt.push(ccx_model::ElementResult {
                element: index,
                integration_points: expanded,
            });
        }
        result.elements = rebuilt;
    }
    Ok(())
}

/// Follower `PxNP` nodal loads on the current deformed axisymmetric face
/// (`dload.f` / `e_c3d.f` use `co+vold` for `NLGEOM` pressure).  The
/// nonlinear driver in this crate treats pressure as a dead load, so the
/// coupled driver iterates the equivalent nodal `*CLOAD`s with the current
/// displacement, reproducing the follower pressure equilibrium.
fn axisymmetric_follower_loads(
    structural_model: &Model,
    step: &Step,
    pressure_nodes: &[(usize, usize)],
    pressure: &[f64],
    displacement: &[[f64; 3]],
) -> Result<Vec<ccx_model::Cload>, SolveError> {
    let mut values: std::collections::HashMap<(usize, usize), f64> =
        std::collections::HashMap::new();
    for load in &step.dload {
        let ccx_model::Dload::NetworkPressure { faces, node } = load else {
            continue;
        };
        let Some((_, compact)) = pressure_nodes.iter().find(|(n, _)| n == node) else {
            continue;
        };
        let p = pressure[*compact];
        for &(element_index, face) in faces {
            let Some(element) = structural_model.elements.get(element_index) else {
                continue;
            };
            let ccx_model::FaceLabel::P(edge) = face else {
                return Err(SolveError::InvalidLoad(format!(
                    "follower pressure on element {} needs an edge label P1..P4, got {face}",
                    element.id
                )));
            };
            let Some(section) = structural_model.section_of(element_index) else {
                continue;
            };
            let material =
                &structural_model.materials[structural_model.sections[section].material()];
            let coords: Vec<[f64; 2]> = element
                .nodes
                .iter()
                .map(|&n| {
                    let x = structural_model.nodes[n].x;
                    let u = displacement.get(n).copied().unwrap_or([0.0; 3]);
                    [x[0] + u[0], x[1] + u[1]]
                })
                .collect();
            let ctx = ccx_elements2::AxisymContext {
                etype: element.etype.clone(),
                coords: &coords,
                material,
            };
            let local = ccx_elements2::axisym_edge_load(&ctx, edge, p)
                .map_err(|error| SolveError::Fem(error.to_string()))?;
            for (a, &node_index) in element.nodes.iter().enumerate() {
                *values.entry((node_index, 0)).or_insert(0.0) += local[2 * a];
                *values.entry((node_index, 1)).or_insert(0.0) += local[2 * a + 1];
            }
        }
    }
    let mut out: Vec<ccx_model::Cload> = values
        .into_iter()
        .map(|((node, dof), value)| ccx_model::Cload { node, dof, value })
        .collect();
    out.sort_by_key(|load| (load.node, load.dof));
    Ok(out)
}

/// `cp` of a liquid material from `*FLUID CONSTANTS` (used by the network
/// energy equation of `resultnet.f`/`mafillnet.f`).
fn liquid_specific_heat(
    model: &Model,
    deck: &FluidDeck,
    material: Option<usize>,
    temperature: f64,
) -> f64 {
    fluid_material(model, deck, material)
        .or_else(|| deck.materials.values().next())
        .and_then(|data| {
            interpolate_constant(&data.constants, temperature, |row| row.specific_heat)
        })
        .unwrap_or(0.0)
}

/// CAX8 in-plane edge nodes (`P1..P4` order of `ccx-thermal`/`faceinfo.f`):
/// endpoint 1, endpoint 2, midside.
fn cax8_edge_nodes(edge: u8) -> Option<[usize; 3]> {
    match edge {
        1 => Some([0, 1, 4]),
        2 => Some([1, 2, 5]),
        3 => Some([2, 3, 6]),
        4 => Some([3, 0, 7]),
        _ => None,
    }
}

/// Temperature of a middle node from its element's existing corner
/// temperatures (`resultnet.f` stores the same value at both ends; open
/// entry/exit elements copy the only existing corner).
fn network_middle_temperature(
    network: &NetworkModel,
    element_index: usize,
    corner_temperature: &[f64],
) -> f64 {
    let element = &network.elements[element_index];
    let corners: Vec<usize> = element
        .corners
        .iter()
        .flatten()
        .filter_map(|node| network.index(*node))
        .collect();
    if corners.is_empty() {
        0.0
    } else {
        corners
            .iter()
            .map(|index| corner_temperature.get(*index).copied().unwrap_or(0.0))
            .sum::<f64>()
            / corners.len() as f64
    }
}

/// Coupled steady network + structural heat-transfer step (`*FILM` with an
/// FC network sink node, `artery3`-`artery5`).
///
/// `resultnet.f` adds `(T_wall - T_sink) h dA` to the network energy equation
/// of the sink node and the structural thermal solve receives `T_sink` from
/// the network node (`flowbc.f`).  The two linear systems are iterated to a
/// common temperature field.
#[allow(clippy::too_many_arguments)]
fn coupled_thermal_network_step(
    model: &Model,
    deck: &FluidDeck,
    step_index: usize,
    start_time: f64,
    step: &Step,
    network: &NetworkModel,
    solution: &NetworkSolution,
) -> Result<Option<Vec<StepResult>>, SolveError> {
    let all_liquid = network
        .elements
        .iter()
        .any(|element| matches!(element.law, NetworkLaw::Liquid { .. }))
        && network
            .elements
            .iter()
            .all(|element| element.open || matches!(element.law, NetworkLaw::Liquid { .. }));
    if !has_structural_elements(model)
        || !all_liquid
        || network.elements.iter().any(|element| element.channel)
        || !step
            .film
            .iter()
            .any(|film| film.sink_node.is_some() && film.coefficient != 0.0)
    {
        return Ok(None);
    }
    if !matches!(
        step.procedure,
        Procedure::HeatTransfer | Procedure::CoupledTemperatureDisplacement
    ) {
        return Ok(None);
    }
    let n = network.node_count();
    let mut element_corner = vec![false; n];
    for element in &network.elements {
        for node in element.corners.iter().flatten() {
            if let Some(index) = network.index(*node) {
                element_corner[index] = true;
            }
        }
    }
    let mut film_sink = vec![false; n];
    for film in &step.film {
        if film.coefficient == 0.0 {
            continue;
        }
        if let Some(node) = film.sink_node
            && let Some(index) = network.index(node)
        {
            film_sink[index] = true;
        }
    }
    // Extra `*EQUATION` nodes without an element or FC film are not thermal
    // network nodes (`artery3` node 14 has T = 0 in the reference).
    let active: Vec<bool> = (0..n).map(|i| element_corner[i] || film_sink[i]).collect();
    let fixed_temperature: Vec<Option<f64>> = network
        .nodes
        .iter()
        .map(|&node| prescribed_temperature(model, Some(step), node))
        .collect();

    // Isolated network nodes must be prescribed in the structural heat solve
    // (otherwise they have zero conduction rows); their values are updated
    // with the network temperature every iteration.
    let mut prescribed_network_nodes: Vec<usize> = network.nodes.clone();
    prescribed_network_nodes.extend(network.middles.iter().copied());
    prescribed_network_nodes.sort_unstable();
    prescribed_network_nodes.dedup();

    let mut heat_model = model.clone();
    heat_model
        .elements
        .retain(|element| !is_network_element(element));

    let mut network_temperature = vec![0.0_f64; n];
    let mean_fixed = fixed_temperature
        .iter()
        .flatten()
        .copied()
        .fold(None::<f64>, |acc, value| {
            Some(acc.map_or(value, |old| 0.5 * (old + value)))
        })
        .unwrap_or(1000.0);
    for i in 0..n {
        network_temperature[i] =
            fixed_temperature[i].unwrap_or(if active[i] { mean_fixed } else { 0.0 });
    }
    let node_temperature = |network_temperature: &[f64], node: usize| -> f64 {
        if let Some(index) = network.index(node) {
            network_temperature[index]
        } else if let Some(element_index) = network
            .elements
            .iter()
            .position(|element| element.middle == node)
        {
            network_middle_temperature(network, element_index, network_temperature)
        } else {
            0.0
        }
    };

    let quad_line = ccx_fem::quadrature::line(3);
    let mut structural_result: Option<StepResult> = None;
    let mut converged = false;
    let max_iterations = 150usize;
    for _ in 0..max_iterations {
        // 1. Structural heat solve with the current network sink temperatures.
        if let Some(target) = heat_model.steps.get_mut(step_index) {
            target.boundary.retain(|boundary| {
                !(prescribed_network_nodes.contains(&boundary.node)
                    && boundary.first_dof <= 10
                    && boundary.last_dof >= 10)
            });
            for &node in &prescribed_network_nodes {
                target.boundary.push(Boundary {
                    node,
                    first_dof: 10,
                    last_dof: 10,
                    value: node_temperature(&network_temperature, node),
                    explicit_value: true,
                });
            }
        }
        heat_model
            .initial_temperature
            .retain(|(node, _)| !prescribed_network_nodes.contains(node));
        for &node in &prescribed_network_nodes {
            heat_model
                .initial_temperature
                .push((node, node_temperature(&network_temperature, node)));
        }
        let heat_results = crate::heat::solve_heat_step(&heat_model, step_index, start_time)?;
        let Some(result) = heat_results.last().cloned() else {
            return Err(SolveError::Heat(ccx_heat::HeatError::EmptyModel));
        };
        let wall_temperature = result.nodal.temperatures.clone();

        // 2. Network energy equations (`resultnet.f`):
        //    sum_in cp*q*(T_in - T_node) + h*A*(T_wall - T_node) = 0.
        let mut film_area = vec![0.0_f64; n];
        let mut film_wall = vec![0.0_f64; n];
        for film in &step.film {
            let Some(sink_node) = film.sink_node else {
                continue;
            };
            let Some(sink) = network.index(sink_node) else {
                continue;
            };
            if film.coefficient == 0.0 {
                continue;
            }
            let ccx_model::HeatLabel::Face { number, .. } = film.label else {
                continue;
            };
            for &element_index in &film.elements {
                let Some(element) = model.elements.get(element_index) else {
                    continue;
                };
                if element.etype != ccx_model::ElementType::CAX8 {
                    continue;
                }
                let Some(edge_nodes) = cax8_edge_nodes(number) else {
                    continue;
                };
                let coords: Vec<[f64; 2]> = edge_nodes
                    .iter()
                    .map(|&a| {
                        let node = element.nodes[a];
                        [model.nodes[node].x[0], model.nodes[node].x[1]]
                    })
                    .collect();
                let nodes: Vec<usize> = edge_nodes.iter().map(|&a| element.nodes[a]).collect();
                for q in &quad_line {
                    let (shape, deriv) = ccx_fem::shape::line_shape(3, q.point[0]);
                    let mut tangent = [0.0_f64; 2];
                    let mut radius = 0.0;
                    let mut temperature = 0.0;
                    for a in 0..3 {
                        tangent[0] += deriv[a] * coords[a][0];
                        tangent[1] += deriv[a] * coords[a][1];
                        radius += shape[a] * coords[a][0];
                        temperature +=
                            shape[a] * wall_temperature.get(nodes[a]).copied().unwrap_or(0.0);
                    }
                    let ds = (tangent[0] * tangent[0] + tangent[1] * tangent[1]).sqrt();
                    if !ds.is_finite() || ds <= 0.0 || radius < 0.0 {
                        continue;
                    }
                    let weight = std::f64::consts::TAU * radius * ds * q.weight;
                    film_area[sink] += film.coefficient * weight;
                    film_wall[sink] += film.coefficient * weight * temperature;
                }
            }
        }

        let free: Vec<usize> = (0..n)
            .filter(|&i| active[i] && fixed_temperature[i].is_none())
            .collect();
        let mut new_temperature = network_temperature.clone();
        if !free.is_empty() {
            let nf = free.len();
            let row_of = |compact: usize| free.iter().position(|&c| c == compact);
            let mut a = vec![0.0_f64; nf * nf];
            let mut b = vec![0.0_f64; nf];
            for (row, &i) in free.iter().enumerate() {
                a[row * nf + row] += film_area[i];
                b[row] += film_wall[i];
            }
            for (element_index, element) in network.elements.iter().enumerate() {
                if element.open {
                    continue;
                }
                let (Some(node1), Some(node3)) = (element.corners[0], element.corners[1]) else {
                    continue;
                };
                let (Some(c1), Some(c3)) = (network.index(node1), network.index(node3)) else {
                    continue;
                };
                let flow = solution
                    .element_flow
                    .get(element_index)
                    .copied()
                    .unwrap_or(0.0);
                if flow == 0.0 {
                    continue;
                }
                let material = network_law_material(&element.law);
                let cp = liquid_specific_heat(
                    model,
                    deck,
                    material,
                    0.5 * (network_temperature[c1] + network_temperature[c3]),
                );
                if cp <= 0.0 {
                    continue;
                }
                let (receiver, upstream, coefficient) = if flow > 0.0 {
                    (c3, c1, cp * flow)
                } else {
                    (c1, c3, cp * (-flow))
                };
                if let Some(row) = row_of(receiver) {
                    a[row * nf + row] += coefficient;
                    if let Some(column) = row_of(upstream) {
                        a[row * nf + column] -= coefficient;
                    } else {
                        b[row] += coefficient * network_temperature[upstream];
                    }
                }
            }
            let solved = solve_dense(&a, &b, nf)?;
            for (index, &compact) in free.iter().enumerate() {
                new_temperature[compact] = solved[index];
            }
        }
        let mut change = 0.0_f64;
        let mut scale = 0.0_f64;
        for (old, new) in network_temperature.iter().zip(&new_temperature) {
            change = change.max((new - old).abs());
            scale = scale.max(new.abs());
        }
        network_temperature = new_temperature;
        structural_result = Some(result);
        if change <= 1.0e-8 * scale.max(1.0) {
            converged = true;
            break;
        }
    }
    let _ = converged;
    let mut result = structural_result
        .ok_or_else(|| SolveError::Fluid("thermal network coupling produced no result".into()))?;
    let mut current_solution = solution.clone();
    if current_solution.temperature.len() >= n {
        current_solution.temperature[..n].copy_from_slice(&network_temperature[..n]);
    }
    let file_network = step_writes_network_file(Some(step));
    let axial = axial_factor(model);
    let flow_divisor = if axial != 1.0 && file_network {
        1.0
    } else {
        axial
    };
    for &node in &prescribed_network_nodes {
        result.nodal.temperatures[node] = node_temperature(&network_temperature, node);
    }
    for (compact, &node) in network.nodes.iter().enumerate() {
        result.nodal.displacements[node][0] = current_solution.corner_flow[compact] / flow_divisor;
        result.nodal.displacements[node][1] = current_solution.pressure[compact];
        result.nodal.displacements[node][2] = network_temperature[compact];
    }
    for (element_index, element) in network.elements.iter().enumerate() {
        let middle = element.middle;
        result.nodal.displacements[middle][0] =
            current_solution.element_flow[element_index] / flow_divisor;
        let corners: Vec<usize> = element
            .corners
            .iter()
            .flatten()
            .filter_map(|node| network.index(*node))
            .collect();
        if !corners.is_empty() {
            result.nodal.displacements[middle][1] = corners
                .iter()
                .map(|index| current_solution.pressure[*index])
                .sum::<f64>()
                / corners.len() as f64;
            result.nodal.displacements[middle][2] = corners
                .iter()
                .map(|index| network_temperature[*index])
                .sum::<f64>()
                / corners.len() as f64;
        }
        result.nodal.temperatures[middle] =
            network_middle_temperature(network, element_index, &network_temperature);
    }
    Ok(Some(vec![result]))
}

/// Internal force vector of the structural CAX8 elements in their reference
/// configuration using the full 3x3 `gauss3d3` rule and the total-Lagrangian
/// Green-Lagrange / 2nd Piola-Kirchhoff elastic law (`e_c3d.f`).  This is the
/// geometrically nonlinear counterpart of `ccx-elements2::axisym_stiffness`
/// with full integration (the crate's nonlinear driver uses a 2x2 rule and no
/// follower load).
fn cax8_internal_force(
    model: &Model,
    dofmap: &crate::DofMap,
    u: &[f64],
) -> Result<Vec<f64>, SolveError> {
    use ccx_fem::shape::{self, ShapeKind};
    let mut internal = vec![0.0_f64; dofmap.ndof];
    let quad_points = ccx_fem::quadrature::quad(3);
    for (element_index, element) in model.elements.iter().enumerate() {
        if element.etype != ccx_model::ElementType::CAX8 {
            continue;
        }
        let Some(section) = model.section_of(element_index) else {
            continue;
        };
        let Some(material) = model.materials.get(model.sections[section].material()) else {
            continue;
        };
        let d =
            ccx_fem::material::d6(material).map_err(|error| SolveError::Fem(error.to_string()))?;
        let Some(dofs) = dofmap.element_dofs(&element.nodes, 2) else {
            continue;
        };
        let mut ue = [0.0_f64; 16];
        for (a, &dof) in dofs.iter().enumerate() {
            ue[a] = u.get(dof).copied().unwrap_or(0.0);
        }
        let coords: Vec<[f64; 2]> = element
            .nodes
            .iter()
            .map(|&node| [model.nodes[node].x[0], model.nodes[node].x[1]])
            .collect();
        let mut fe = [0.0_f64; 16];
        for q in &quad_points {
            let sv = shape::evaluate(ShapeKind::Quad8, q.point[0], q.point[1], 0.0);
            let mut jac = [[0.0_f64; 2]; 2];
            for (a, x) in coords.iter().enumerate() {
                for i in 0..2 {
                    for k in 0..2 {
                        jac[i][k] += x[i] * sv.d[a][k];
                    }
                }
            }
            let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
            if !det.is_finite() || det <= 0.0 {
                return Err(SolveError::Fem(format!(
                    "CAX8 element {} has non-positive Jacobian {det}",
                    element.id
                )));
            }
            let inv = [
                [jac[1][1] / det, -jac[0][1] / det],
                [-jac[1][0] / det, jac[0][0] / det],
            ];
            let mut dndx = [[0.0_f64; 2]; 8];
            for a in 0..8 {
                for r in 0..2 {
                    dndx[a][r] = sv.d[a][0] * inv[0][r] + sv.d[a][1] * inv[1][r];
                }
            }
            let radius: f64 = coords.iter().enumerate().map(|(a, x)| sv.n[a] * x[0]).sum();
            if !radius.is_finite() || radius <= 0.0 {
                return Err(SolveError::Fem(format!(
                    "CAX8 element {} has non-positive integration radius {radius}",
                    element.id
                )));
            }
            let mut fdef = [[0.0_f64; 3]; 3];
            fdef[0][0] = 1.0;
            fdef[1][1] = 1.0;
            fdef[2][2] = 1.0;
            let mut ur = 0.0;
            for a in 0..8 {
                let ux = ue[2 * a];
                let uy = ue[2 * a + 1];
                ur += sv.n[a] * ux;
                fdef[0][0] += ux * dndx[a][0];
                fdef[0][1] += ux * dndx[a][1];
                fdef[1][0] += uy * dndx[a][0];
                fdef[1][1] += uy * dndx[a][1];
            }
            fdef[2][2] = 1.0 + ur / radius;
            let mut c = [[0.0_f64; 3]; 3];
            for (i, row) in c.iter_mut().enumerate() {
                for (j, value) in row.iter_mut().enumerate() {
                    for fk in &fdef {
                        *value += fk[i] * fk[j];
                    }
                }
            }
            let g = [
                0.5 * (c[0][0] - 1.0),
                0.5 * (c[1][1] - 1.0),
                0.5 * (c[2][2] - 1.0),
                c[0][1],
                c[0][2],
                c[1][2],
            ];
            let mut s = [0.0_f64; 6];
            for (i, value) in s.iter_mut().enumerate() {
                *value = (0..6).map(|k| d[i][k] * g[k]).sum();
            }
            let mut b = [[0.0_f64; 16]; 6];
            for a in 0..8 {
                let i = 2 * a;
                let gx = dndx[a][0];
                let gy = dndx[a][1];
                b[0][i] = fdef[0][0] * gx;
                b[0][i + 1] = fdef[1][0] * gx;
                b[1][i] = fdef[0][1] * gy;
                b[1][i + 1] = fdef[1][1] * gy;
                b[2][i] = fdef[2][2] * sv.n[a] / radius;
                b[3][i] = fdef[0][0] * gy + fdef[0][1] * gx;
                b[3][i + 1] = fdef[1][0] * gy + fdef[1][1] * gx;
            }
            let weight = std::f64::consts::TAU * radius * det * q.weight;
            for row in 0..6 {
                if s[row] == 0.0 {
                    continue;
                }
                let factor = s[row] * weight;
                for column in 0..16 {
                    fe[column] += b[row][column] * factor;
                }
            }
        }
        for (a, &dof) in dofs.iter().enumerate() {
            internal[dof] += fe[a];
        }
    }
    Ok(internal)
}

/// Solve one coupled structural CAX8 step with follower `PxNP` pressure and
/// full 3x3 total-Lagrangian integration.  The pressure is held fixed at the
/// network value passed in; the outer flexible-network loop updates it.
#[allow(clippy::too_many_arguments)]
fn solve_cax8_follower_step(
    model: &Model,
    structural_model: &Model,
    step_index: usize,
    start_time: f64,
    load_step: &Step,
    pressure_nodes: &[(usize, usize)],
    pressure: &[f64],
    base_cload: &[ccx_model::Cload],
) -> Result<StepResult, SolveError> {
    let structural_step = structural_model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    if structural_model
        .elements
        .iter()
        .any(|element| element.etype != ccx_model::ElementType::CAX8)
    {
        return Err(SolveError::Fluid(
            "follower CAX8 coupling only supports CAX8 structural elements".into(),
        ));
    }
    let dofmap = crate::DofMap::build(structural_model);
    let constraints = crate::constraints::build_constraints_scaled(
        structural_model,
        &dofmap,
        structural_step,
        1.0,
    )?;
    let reduced = crate::ReducedSystem::build(&dofmap, &constraints);
    let nind = reduced.len();
    if nind == 0 {
        return Err(SolveError::NoSolvableElements);
    }
    let expand_q = |q: &[f64]| -> Vec<f64> {
        let mut u = reduced.u0.clone();
        for (i, column) in reduced.columns.iter().enumerate() {
            let value = q.get(i).copied().unwrap_or(0.0);
            if value == 0.0 {
                continue;
            }
            for &(free_pos, coef) in column {
                let dof = reduced.free[free_pos];
                if dof < u.len() {
                    u[dof] += coef * value;
                }
            }
        }
        u
    };
    let residual_for = |q: &[f64], factor: f64| -> Result<Vec<f64>, SolveError> {
        let u = expand_q(q);
        let internal = cax8_internal_force(structural_model, &dofmap, &u)?;
        let mut displacement = vec![[0.0_f64; 3]; model.nodes.len()];
        for (node, values) in displacement.iter_mut().enumerate() {
            for (component, value) in values.iter_mut().take(2).enumerate() {
                if let Some(dof) = dofmap.dof(node, component) {
                    *value = u.get(dof).copied().unwrap_or(0.0);
                }
            }
        }
        let mut external = vec![0.0_f64; dofmap.ndof];
        for load in base_cload {
            if let Some(dof) = dofmap.dof(load.node, load.dof) {
                external[dof] += load.value;
            }
        }
        let scaled_pressure: Vec<f64> = pressure.iter().map(|value| value * factor).collect();
        let follower = axisymmetric_follower_loads(
            structural_model,
            load_step,
            pressure_nodes,
            &scaled_pressure,
            &displacement,
        )?;
        for load in follower {
            if let Some(dof) = dofmap.dof(load.node, load.dof) {
                external[dof] += load.value;
            }
        }
        let mut residual = vec![0.0_f64; nind];
        for (i, column) in reduced.columns.iter().enumerate() {
            let mut sum = 0.0;
            for &(free_pos, coef) in column {
                let dof = reduced.free[free_pos];
                sum += coef * (external[dof] - internal[dof]);
            }
            residual[i] = sum;
        }
        Ok(residual)
    };

    let mut q = vec![0.0_f64; nind];
    let stages = 4usize;
    for stage in 1..=stages {
        let factor = stage as f64 / stages as f64;
        let mut residual = residual_for(&q, factor)?;
        let mut norm = residual.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
        for _ in 0..30 {
            if norm <= 1.0e-9 {
                break;
            }
            let mut jac = vec![0.0_f64; nind * nind];
            for column in 0..nind {
                let h = 1.0e-7 * (1.0 + q[column].abs());
                let saved = q[column];
                q[column] = saved + h;
                let plus = residual_for(&q, factor)?;
                q[column] = saved - h;
                let minus = residual_for(&q, factor)?;
                q[column] = saved;
                for row in 0..nind {
                    jac[row * nind + column] = (plus[row] - minus[row]) / (2.0 * h);
                }
            }
            let rhs: Vec<f64> = residual.iter().map(|value| -value).collect();
            let Ok(delta) = solve_dense(&jac, &rhs, nind) else {
                break;
            };
            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..20 {
                let trial: Vec<f64> = q
                    .iter()
                    .zip(&delta)
                    .map(|(value, increment)| value + step * increment)
                    .collect();
                let values = residual_for(&trial, factor)?;
                let trial_norm = values.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
                if trial_norm < norm {
                    q = trial;
                    residual = values;
                    norm = trial_norm;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        if norm > 1.0e-7 {
            return Err(SolveError::Fluid(format!(
                "follower CAX8 Newton did not converge at load stage {stage}/{stages} \
                 (residual {norm:.3e})"
            )));
        }
    }
    let u = expand_q(&q);
    let mut displacements = vec![[0.0_f64; 3]; model.nodes.len()];
    for (node, values) in displacements.iter_mut().enumerate() {
        for (component, value) in values.iter_mut().take(2).enumerate() {
            if let Some(dof) = dofmap.dof(node, component) {
                *value = u.get(dof).copied().unwrap_or(0.0);
            }
        }
    }
    let mut temperatures = vec![0.0_f64; model.nodes.len()];
    for &(node, value) in &model.initial_temperature {
        if let Some(slot) = temperatures.get_mut(node) {
            *slot = value;
        }
    }
    let period = crate::step_period(structural_step);
    Ok(StepResult {
        step: step_index,
        increment: 1,
        time: start_time + period,
        load_factor: 1.0,
        nodal: ccx_model::NodalResults {
            displacements,
            reactions: vec![[0.0; 3]; model.nodes.len()],
            velocities: vec![[0.0; 3]; model.nodes.len()],
            accelerations: vec![[0.0; 3]; model.nodes.len()],
            temperatures,
        },
        elements: Vec::new(),
        total_force: [0.0; 3],
    })
}

/// Value of the extended `vold` array used by `calcgeomelemnet` /
/// `liquidpipe.f` for one node of a flexible radius.  Structural nodes carry
/// their displacement, network middle nodes the raw mass flow (`v(1)`) and
/// network corners their extrapolated flow/pressure/temperature.
fn network_geometry_value(
    node: usize,
    displacement: &[[f64; 3]],
    network: &NetworkModel,
    solution: &NetworkSolution,
    axial: f64,
) -> [f64; 3] {
    if let Some(compact) = network.index(node) {
        let third = solution
            .critical_depth
            .get(compact)
            .copied()
            .or_else(|| solution.static_temperature.get(compact).copied())
            .unwrap_or(solution.temperature[compact]);
        return [
            solution.corner_flow[compact] / axial,
            solution.pressure[compact],
            third,
        ];
    }
    if let Some(index) = network
        .elements
        .iter()
        .position(|element| element.middle == node)
    {
        return [solution.element_flow[index] / axial, 0.0, 0.0];
    }
    displacement.get(node).copied().unwrap_or([0.0; 3])
}

/// Solve a static structural step of a model that also contains a network,
/// using the pressure of the current network solution for `PxNP` loads.
fn coupled_static_network_step(
    model: &Model,
    deck: &FluidDeck,
    step_index: usize,
    start_time: f64,
    step: &Step,
    network: &NetworkModel,
    solution: &NetworkSolution,
) -> Result<Option<Vec<StepResult>>, SolveError> {
    if !has_structural_elements(model) {
        return Ok(None);
    }
    if !matches!(
        step.procedure,
        Procedure::Static | Procedure::CoupledTemperatureDisplacement
    ) {
        return Ok(None);
    }
    // `PxNP` loads read the current network pressure of the named node.
    let mut pressure_nodes: Vec<(usize, usize)> = Vec::new();
    for load in &step.dload {
        let ccx_model::Dload::NetworkPressure { node, .. } = load else {
            continue;
        };
        let Some(compact) = network.index(*node) else {
            continue;
        };
        if !pressure_nodes
            .iter()
            .any(|(existing, _)| *existing == *node)
        {
            pressure_nodes.push((*node, compact));
        }
    }
    if pressure_nodes.is_empty() {
        return Ok(None);
    }

    let has_flexible = network.elements.iter().any(|element| {
        matches!(
            &element.law,
            NetworkLaw::Liquid {
                flexible: Some(_),
                ..
            }
        )
    });
    let mut structural_model = model.clone();
    // The structural driver must not see the 1-D `D` elements: in CalculiX
    // the network is solved by `resultnet.f` and only its pressure is handed
    // to the solid (`PxNP`).  Drop them from the structural model copy; the
    // decks place the solid elements first, so the indices of the remaining
    // elements and the node numbering are unchanged.
    structural_model
        .elements
        .retain(|element| !is_network_element(element));
    let mut network_nodes: std::collections::HashSet<usize> =
        network.nodes.iter().copied().collect();
    network_nodes.extend(network.middles.iter().copied());
    let remove_network_boundary = |boundaries: &mut Vec<Boundary>| {
        boundaries.retain(|boundary| {
            !(network_nodes.contains(&boundary.node) && boundary.first_dof <= 2)
        });
    };
    remove_network_boundary(&mut structural_model.initial_boundary);
    for target_step in &mut structural_model.steps {
        remove_network_boundary(&mut target_step.boundary);
        if has_flexible {
            // The follower pressure is injected as equivalent nodal `*CLOAD`s.
            target_step.dload.clear();
        } else {
            target_step
                .dload
                .retain(|load| matches!(load, ccx_model::Dload::NetworkPressure { .. }));
        }
    }
    if let Some(target) = structural_model.steps.get_mut(step_index) {
        target.procedure = Procedure::Static;
        if !has_flexible {
            for &(node, compact) in &pressure_nodes {
                target.boundary.push(Boundary {
                    node,
                    first_dof: 1,
                    last_dof: 1,
                    value: solution.pressure[compact],
                    explicit_value: true,
                });
            }
        }
    }
    let follower_base_cload = structural_model
        .steps
        .get(step_index)
        .map(|step| step.cload.clone())
        .unwrap_or_default();
    // Gaseous network middle nodes keep `v(2)=0`; liquid networks fill them
    // with the mean end pressure (`artery1` step 2).
    let middle_pressure = !network
        .elements
        .iter()
        .any(|element| is_gas_law(&element.law));

    let mut results;
    if !has_flexible {
        results = crate::solve_static_step(
            &structural_model,
            step_index,
            start_time,
            &crate::SolveOptions::default(),
        )?;
        for result in &mut results {
            merge_network_result(network, solution, result, model, middle_pressure);
        }
        expand_axisymmetric_results(&structural_model, &mut results)?;
        return Ok(Some(results));
    }

    // `PIPE MANNING FLEXIBLE` (`LIPIMAF`): the cross section is a function
    // of the current structural displacement (`calcgeomelemnet` /
    // `liquidpipe.f`), while the structure is loaded by the network
    // pressure (`PxNP`).  Iterate the two solves until both the network
    // solution and the structural displacements stop changing.
    let axial = axial_factor(model);
    let mut current_solution = solution.clone();
    let mut displacement = vec![[0.0_f64; 3]; model.nodes.len()];
    let max_iterations = 80usize;
    let mut converged = false;
    for _ in 0..max_iterations {
        let solved = solve_cax8_follower_step(
            model,
            &structural_model,
            step_index,
            start_time,
            step,
            &pressure_nodes,
            &current_solution.pressure,
            &follower_base_cload,
        )?;
        let new_displacement = solved.nodal.displacements.clone();

        let mut geometry_model = model.clone();
        for element in &network.elements {
            if let NetworkLaw::Liquid {
                flexible: Some((a, b)),
                ..
            } = &element.law
            {
                let va = network_geometry_value(
                    *a,
                    &new_displacement,
                    network,
                    &current_solution,
                    axial,
                );
                let vb = network_geometry_value(
                    *b,
                    &new_displacement,
                    network,
                    &current_solution,
                    axial,
                );
                for component in 0..3 {
                    geometry_model.nodes[*a].x[component] =
                        model.nodes[*a].x[component] + va[component];
                    geometry_model.nodes[*b].x[component] =
                        model.nodes[*b].x[component] + vb[component];
                }
            }
        }
        let new_network = build_network(&geometry_model, Some(step), deck)?;
        let new_solution = solve_network(&geometry_model, deck, Some(step))?;

        let mut change = 0.0_f64;
        for &(_, compact) in &pressure_nodes {
            let old = current_solution.pressure[compact];
            let new = new_solution.pressure[compact];
            change = change.max((new - old).abs() / new.abs().max(1.0));
        }
        for (old, new) in current_solution
            .element_flow
            .iter()
            .zip(&new_solution.element_flow)
        {
            change = change.max((new - old).abs() / new.abs().max(1.0e-30));
        }
        for (old, new) in network.elements.iter().zip(&new_network.elements) {
            if let (
                NetworkLaw::Liquid {
                    area1: old_area, ..
                },
                NetworkLaw::Liquid {
                    area1: new_area, ..
                },
            ) = (&old.law, &new.law)
                && *old_area > 0.0
            {
                change = change.max((new_area - old_area).abs() / new_area.abs().max(1.0e-30));
            }
        }
        let mut delta = 0.0_f64;
        let mut scale = 0.0_f64;
        for (node, values) in new_displacement.iter().enumerate() {
            for component in 0..3 {
                let old = displacement.get(node).map_or(0.0, |v| v[component]);
                delta = delta.max((values[component] - old).abs());
                scale = scale.max(values[component].abs());
            }
        }
        change = change.max(delta / scale.max(1.0));
        displacement = new_displacement;
        current_solution = new_solution;
        if change <= 1.0e-9 {
            converged = true;
            break;
        }
    }
    let _ = converged;
    let final_result = solve_cax8_follower_step(
        model,
        &structural_model,
        step_index,
        start_time,
        step,
        &pressure_nodes,
        &current_solution.pressure,
        &follower_base_cload,
    )?;
    let mut results = vec![final_result];
    for result in &mut results {
        merge_network_result(network, &current_solution, result, model, middle_pressure);
    }
    expand_axisymmetric_results(&structural_model, &mut results)?;
    Ok(Some(results))
}

/// Solve one fluid step (`Network` or `Cfd`).
///
/// `deck` supplies the `*FLUID CONSTANTS`/`*SPECIFIC GAS CONSTANT` data that
/// `ccx-model` does not carry yet; pass [`FluidDeck::default()`] when the
/// caller has no deck text (gas networks then fail with a clear error).
pub fn solve_fluid_step(
    model: &Model,
    step_index: usize,
    start_time: f64,
    deck: &FluidDeck,
) -> Result<Vec<StepResult>, SolveError> {
    solve_fluid_step_detailed(model, step_index, start_time, deck).map(|(results, _)| results)
}

/// Solve one fluid step and return the full [`ccx_cfd::CfdResult`] of a CFD
/// step (stress/turbulence are needed by the FRD `VSTRES`/`TURB3DF` blocks).
pub fn solve_fluid_step_detailed(
    model: &Model,
    step_index: usize,
    start_time: f64,
    deck: &FluidDeck,
) -> Result<(Vec<StepResult>, Option<ccx_cfd::CfdResult>), SolveError> {
    let step = model.steps.get(step_index);
    let time = start_time + step.map_or(1.0, crate::step_period);
    match fluid_kind(model) {
        Some(FluidKind::Network) => {
            if let Some(step) = step {
                let network = build_network(model, Some(step), deck)?;
                let solution = solve_network(model, deck, Some(step))?;
                if let Some(results) = coupled_thermal_network_step(
                    model, deck, step_index, start_time, step, &network, &solution,
                )? {
                    return Ok((results, None));
                }
                if let Some(results) = coupled_static_network_step(
                    model, deck, step_index, start_time, step, &network, &solution,
                )? {
                    return Ok((results, None));
                }
            }
            Ok((
                vec![network_step_result(model, deck, step_index, time, step)?],
                None,
            ))
        }
        Some(FluidKind::Cfd) => {
            // `*CFD` carries its own `tinc, tper` data line (`cfds.f`); the
            // generic step period is 1 when no `*STATIC`/`*DYNAMIC` data line
            // exists.
            let cfd_time = deck
                .cfd_period
                .map(|period| start_time + period)
                .unwrap_or(time);
            let (result, cfd) = cfd_step_result(model, deck, step_index, cfd_time, step)?;
            Ok((vec![result], Some(cfd)))
        }
        None => Err(SolveError::UnsupportedProcedure(
            step.map_or(Procedure::Static, |step| step.procedure),
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn onedint_quadratic_interpolates_and_clamps() {
        // Sampling points must be reproduced; outside the table the routine
        // uses linear extrapolation (`IEXP=11`), not clamping.
        for (i, &x) in TWO_PHASE_X.iter().enumerate() {
            if i == 0 || i + 1 == TWO_PHASE_X.len() {
                continue;
            }
            let value = onedint_quadratic(&TWO_PHASE_X, &TWO_PHASE_F, x);
            assert!(
                (value - TWO_PHASE_F[i]).abs() <= 1.0e-9,
                "x={x}: {value} vs {}",
                TWO_PHASE_F[i]
            );
        }
        let mut previous = f64::NEG_INFINITY;
        for i in 0..=1000 {
            let x = 0.005 + 0.12 * i as f64;
            let value = onedint_quadratic(&TWO_PHASE_X, &TWO_PHASE_F, x);
            assert!(
                value.is_finite() && value >= previous,
                "x={x} value={value}"
            );
            previous = value;
        }
        assert!(onedint_quadratic(&TWO_PHASE_X, &TWO_PHASE_F, 1.0e4).is_finite());
    }

    #[test]
    fn ident_clamps_like_the_fortran_routine() {
        let x = [1.0, 2.0, 3.0];
        assert_eq!(ident(&x, 0.5), 0);
        assert_eq!(ident(&x, 1.0), 1);
        assert_eq!(ident(&x, 1.5), 1);
        assert_eq!(ident(&x, 3.0), 3);
        assert_eq!(table(&XBE, &YBE, 0.5), YBE[0]);
    }

    #[test]
    fn deck_scanner_reads_fluid_constants_and_gas_constant() {
        let deck = FluidDeck::from_text(
            "\
*MATERIAL,NAME=GAS
*FLUID CONSTANTS
1002.,1.7E-05,270
1010.,1.9E-05,300
*SPECIFIC GAS CONSTANT
287.
*INITIAL CONDITIONS,TYPE=TOTAL PRESSURE
4,0.06
",
        );
        let material = deck.material("GAS").unwrap();
        assert_eq!(material.constants.len(), 2);
        assert_eq!(material.gas_constant, Some(287.0));
        assert_eq!(deck.initial_total_pressure, vec![("4".into(), 0.06)]);
    }

    #[test]
    fn gas_pipe_flow_matches_gaspipe8_reference() {
        // gaspipe8: A = 706.8583e-6 m2, D = 30 mm, L = 50 mm, 54 <-> 5.443e5 Pa
        // at 819 K; the reference mass flow is 5.303717E-01 kg/s.
        let model = Model::new();
        let deck = FluidDeck {
            materials: [(
                "GAS".to_string(),
                FluidMaterial {
                    constants: vec![FluidConstantRow {
                        specific_heat: 1102.418,
                        viscosity: 3.679167e-5,
                        temperature: 300.0,
                    }],
                    gas_constant: Some(287.0),
                    density: Vec::new(),
                },
            )]
            .into_iter()
            .collect(),
            ..FluidDeck::default()
        };
        let element = NetElement {
            model_index: 0,
            corners: [Some(0), Some(1)],
            middle: 2,
            law: NetworkLaw::Gas {
                area: 706.8583e-6,
                diameter: 30e-3,
                length: 50e-3,
                roughness: 0.0,
                form_factor: 1.0,
                adiabatic: true,
                material: None,
                oil_flow: 0.0,
                oil_material: None,
            },
            channel: false,
            open: false,
            chamber: [false; 2],
        };
        let flow = element_flow(
            &model,
            &deck,
            &element,
            [54.0, 5.443e5],
            [819.0, 819.0],
            [0.0, 0.0],
        )
        .unwrap();
        assert!((flow + 0.5303717).abs() < 1.0e-6, "flow = {flow}");
    }

    #[test]
    fn cfd_compressible_and_shallow_water_are_flagged() {
        let compressible = FluidDeck::from_text("*CFD, STEADY STATE, COMPRESSIBLE\n1.\n");
        assert!(compressible.cfd && compressible.cfd_compressible);
        assert!(!compressible.cfd_shallow_water);
        let shallow = FluidDeck::from_text("*CFD, STEADY STATE, SHALLOW WATER\n1.\n");
        assert!(shallow.cfd && shallow.cfd_shallow_water);
        assert!(!shallow.cfd_compressible);
        let model = Model::new();
        let error = cfd_step_result(&model, &compressible, 0, 1.0, None).unwrap_err();
        assert!(error.to_string().contains("COMPRESSIBLE"), "{error}");
        let error = cfd_step_result(&model, &shallow, 0, 1.0, None).unwrap_err();
        assert!(error.to_string().contains("SHALLOW WATER"), "{error}");
    }

    #[test]
    fn cfd_bcs_use_local_components_on_transformed_nodes() {
        let mut model = Model::new();
        model.add_node(1, [1.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 1.0, 0.0]).unwrap();
        model.transforms.push(ccx_model::Transform {
            name: "NALL".into(),
            kind: ccx_model::TransformKind::Cylindrical,
            params: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            nodes: vec![0, 1],
        });
        model.initial_boundary.push(ccx_model::Boundary {
            node: 0,
            first_dof: 1,
            last_dof: 1,
            value: 2.0,
            explicit_value: true,
        });
        let bcs = cfd_bcs(&model, None);
        assert!(
            bcs.iter().any(|bc| matches!(
                bc,
                ccx_cfd::CfdBc::LocalVelocityComponent { nodes, component: 1, value, .. }
                    if nodes == &vec![0] && (*value - 2.0).abs() < 1e-12
            )),
            "expected a local tangential condition, got {bcs:?}"
        );
        assert!(
            !bcs.iter()
                .any(|bc| matches!(bc, ccx_cfd::CfdBc::VelocityComponent { .. }))
        );
    }

    #[test]
    fn cfd_constraints_rotate_local_periodic_equations() {
        use ccx_cfd::{CfdConstraint, CfdDof};
        let mut model = Model::new();
        model.add_node(1, [1.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 1.0, 0.0]).unwrap();
        model.transforms.push(ccx_model::Transform {
            name: "NALL".into(),
            kind: ccx_model::TransformKind::Cylindrical,
            params: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            nodes: vec![0, 1],
        });
        model.initial_equations.push(ccx_model::Equation {
            terms: vec![
                ccx_model::MpcTerm {
                    node: 0,
                    dof: 0,
                    coef: 1.0,
                },
                ccx_model::MpcTerm {
                    node: 1,
                    dof: 0,
                    coef: -1.0,
                },
            ],
        });
        let constraints: Vec<CfdConstraint> = cfd_constraints(&model, None).unwrap();
        assert_eq!(constraints.len(), 1);
        assert_eq!(
            constraints[0].dependent,
            CfdDof::Velocity {
                node: 0,
                component: 0
            }
        );
        assert_eq!(
            constraints[0].masters,
            vec![(
                CfdDof::Velocity {
                    node: 1,
                    component: 1
                },
                1.0
            )]
        );
    }

    #[test]
    fn cfd_body_force_scales_with_amplitude_and_time() {
        let mut model = Model::new();
        model.amplitudes.push(ccx_model::Amplitude {
            name: "A1".into(),
            points: vec![(0.0, 0.0), (0.1, 1.0)],
            total_time: false,
            user: false,
            shift: [0.0, 0.0],
        });
        let mut step = Step::default();
        step.dload.push(ccx_model::Dload::Centrifugal {
            elements: vec![0],
            omega2: 16.0,
            point: [0.0, 0.0, 0.0],
            axis: [0.0, 0.0, 1.0],
        });
        step.dload_amplitude.push(Some("A1".into()));
        let force = cfd_body_force(&model, Some(&step), 0.08);
        assert!((force.omega_squared - 12.8).abs() < 1e-9, "{:?}", force);
        let force = cfd_body_force(&model, Some(&step), 0.5);
        assert!((force.omega_squared - 16.0).abs() < 1e-9, "{:?}", force);
        step.dload = vec![ccx_model::Dload::Gravity {
            elements: vec![0],
            magnitude: 9.81,
            direction: [0.0, 0.0, -1.0],
        }];
        step.dload_amplitude = vec![None];
        let force = cfd_body_force(&model, Some(&step), 1.0);
        assert!((force.acceleration[2] + 9.81).abs() < 1e-12, "{:?}", force);
    }
}
