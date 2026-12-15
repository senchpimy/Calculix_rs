//! Channel-network `.net` output (`../src/flowoutput.f`).
//!
//! CalculiX writes one block per free-surface channel element to
//! `<job>.net` during the network solution.  The test suite keeps reference
//! files for `channel7`, `channel8`, `channel9`, `channel11` and `channel13`
//! (`../test/*.net.ref`).
//!
//! The format of those references predates the split of the `S0`/`Length`
//! header line of the current `flowoutput.f` (commit `e7e25c9` moved `Length`
//! to its own line and added the per-node `S0` lines).  The references still
//! contain the single combined line
//!
//! ```text
//!               S0 =  0.7070E+00, Length =  0.1414E+01
//! ```
//!
//! and no per-node `S0` line, so this writer follows the reference layout
//! (`flowoutput.f` before `e7e25c9`); the current source differs only in those
//! two header details.  Everything else — the element line, the `dvi`/`Re`/
//! `Manning` line, the inlet/outlet tables and the 78-star separator — is
//! unchanged between the two versions.
//!
//! The writer works on [`NetElementOutput`] structs, i.e. it never guesses a
//! value.  [`channel_net_output`] fills them from the parsed model, the
//! solved [`ccx_model::StepResult`] and the channel `*FLUID SECTION` data of
//! the deck (which `ccx-model` does not carry yet).
//!
//! Known data hook: a hydraulic-jump line (`channel13`) needs `jumpup`/
//! `jumpdo` and the `sfr`/`sba` station tables of `straightchannel.f`; the
//! solver does not expose them in [`ccx_model::StepResult`], so
//! [`NetElementOutput::jump`] is left `None` until that hook exists.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::Path;

use ccx_model::{Dload, Model, StepResult};

/// One channel end (upstream or downstream) of a `.net` block.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NetNodeOutput {
    /// Total temperature `v(0,node)`.
    pub temperature: f64,
    pub depth: f64,
    /// Bottom width `b`.
    pub width: f64,
    /// Side angle `theta` (radians).
    pub theta: f64,
    pub velocity: f64,
    pub froude: f64,
    pub critical_depth: f64,
    pub normal_depth: f64,
    pub total_head: f64,
    pub specific_energy: f64,
    /// Friction coefficient (`f`) of the White-Colebrook branch; `None` for
    /// the Manning branch.
    pub friction: Option<f64>,
}

/// One `.net` block (`flowoutput.f` lines 341-397).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NetElementOutput {
    /// Upstream corner node id (`node1`/`node2` after the flow-direction
    /// swap).
    pub upstream_node: i32,
    /// Downstream corner node id.
    pub downstream_node: i32,
    pub element_id: i32,
    /// Eight-character `lakon` label (`DLICHWE`, `DLICH  `, ...).
    pub label: String,
    pub mass_flow: f64,
    pub dvi: f64,
    pub reynolds_upstream: f64,
    /// Positive Manning coefficient, printed as `Manning = ...`.
    pub manning: Option<f64>,
    /// `S0` of the combined `S0`/`Length` line (the variable `s0` of
    /// `flowoutput.f`; zero for discontinuous-slope elements).
    pub slope: f64,
    pub length: f64,
    /// `(sfr, sba)` of a hydraulic jump.
    pub jump: Option<(f64, f64)>,
    pub inlet: NetNodeOutput,
    pub outlet: NetNodeOutput,
}

/// A complete `.net` file.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NetOutput {
    pub elements: Vec<NetElementOutput>,
}

impl NetOutput {
    /// Write the `.net` file.
    pub fn write<W: Write>(&self, out: &mut W) -> io::Result<()> {
        for element in &self.elements {
            element.write(out)?;
        }
        Ok(())
    }
}

impl NetElementOutput {
    fn write<W: Write>(&self, out: &mut W) -> io::Result<()> {
        // `write(1,*) ''`
        writeln!(out, " ")?;
        // format 55: (1X,a,i6,a,i6,a,e11.4,a,e11.4)
        writeln!(
            out,
            "  from node {:>6} to node {:>6}: massflow rate = {}",
            self.upstream_node,
            self.downstream_node,
            format_e11_4(self.mass_flow)
        )?;
        // list-directed `write(1,*)'             Element ',nelem,lakon(nelem)`
        writeln!(
            out,
            "              Element {:>12} {:<8}",
            self.element_id, self.label
        )?;
        // format 57
        write!(
            out,
            "              dvi = {}, Re = {}",
            format_e11_4(self.dvi),
            format_e11_4(self.reynolds_upstream)
        )?;
        if let Some(manning) = self.manning {
            write!(out, ", Manning = {}", format_e11_4(manning))?;
        }
        writeln!(out)?;
        writeln!(
            out,
            "              S0 = {}, Length = {}",
            format_e11_4(self.slope),
            format_e11_4(self.length)
        )?;
        if let Some((up, down)) = self.jump {
            writeln!(
                out,
                "              jump between {} and {} from upstream node ",
                format_e11_4(up),
                format_e11_4(down)
            )?;
        }

        writeln!(out, " ")?;
        // format 53
        writeln!(
            out,
            "  Inlet node {:>6}:  T = {}, fluid depth = {}",
            self.upstream_node,
            format_e11_4(self.inlet.temperature),
            format_e11_4(self.inlet.depth)
        )?;
        write_node(self, out, &self.inlet)?;
        writeln!(out, " ")?;
        writeln!(
            out,
            "  Outlet node {:>6}: T = {}, fluid depth  = {}",
            self.downstream_node,
            format_e11_4(self.outlet.temperature),
            format_e11_4(self.outlet.depth)
        )?;
        write_node(self, out, &self.outlet)?;
        writeln!(out, " {}", "*".repeat(78))?;
        Ok(())
    }
}

fn write_node<W: Write>(
    _element: &NetElementOutput,
    out: &mut W,
    node: &NetNodeOutput,
) -> io::Result<()> {
    // format 54: (1X,a,e11.4,a,e11.4) with the 21-space label prefix.
    writeln!(
        out,
        "                      b = {}, theta = {}",
        format_e11_4(node.width),
        format_e11_4(node.theta)
    )?;
    writeln!(
        out,
        "                      velocity = {}, Froude = {}",
        format_e11_4(node.velocity),
        format_e11_4(node.froude)
    )?;
    writeln!(
        out,
        "                      critical depth = {}, normal depth = {}",
        format_e11_4(node.critical_depth),
        format_e11_4(node.normal_depth)
    )?;
    write!(
        out,
        "                      total head = {}, specific energy = {}",
        format_e11_4(node.total_head),
        format_e11_4(node.specific_energy)
    )?;
    if let Some(friction) = node.friction {
        write!(out, ", f = {}", format_e11_4(friction))?;
    }
    writeln!(out)
}

/// Fortran `e11.4` with scale factor 1: `" 0.6000E+05"` / `"-0.1000E+01"`.
pub fn format_e11_4(value: f64) -> String {
    if !value.is_finite() {
        return format!("{value:>11}");
    }
    let sign = if value.is_sign_negative() { '-' } else { ' ' };
    if value == 0.0 {
        return format!("{sign}0.0000E+00");
    }
    let s = format!("{:.4e}", value.abs());
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return format!("{value:>11}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0) + 1;
    let mantissa: f64 = mantissa.parse().unwrap_or(0.0) / 10.0;
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    format!("{sign}{mantissa:.4}E{exp_sign}{:02}", exponent.abs())
}

// ---------------------------------------------------------------------------
// Extraction from a parsed deck and the solved network
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChannelKind {
    InOut,
    Straight,
    SluiceGate,
    Weir,
    Reservoir,
    Contraction,
    Enlargement,
    Step,
    DiscontinuousSlope,
}

impl ChannelKind {
    fn parse(kind: &str) -> Option<Self> {
        let kind = kind
            .trim()
            .strip_prefix("CHANNEL")
            .unwrap_or(kind)
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ");
        Some(match kind.as_str() {
            "" | "INOUT" | "INLET" | "OUTLET" => Self::InOut,
            "STRAIGHT" => Self::Straight,
            "SLUICE GATE" => Self::SluiceGate,
            "WEIR" => Self::Weir,
            "RESERVOIR" => Self::Reservoir,
            "CONTRACTION" => Self::Contraction,
            "ENLARGEMENT" => Self::Enlargement,
            "STEP" => Self::Step,
            "DISCONTINUOUS SLOPE" => Self::DiscontinuousSlope,
            _ => return None,
        })
    }

    fn label(self) -> &'static str {
        match self {
            Self::InOut => "DLICHIO ",
            Self::Straight => "DLICH   ",
            Self::SluiceGate => "DLICHSG ",
            Self::Weir => "DLICHWE ",
            Self::Reservoir => "DLICHRE ",
            Self::Contraction => "DLICHCO ",
            Self::Enlargement => "DLICHEL ",
            Self::Step => "DLICHST ",
            Self::DiscontinuousSlope => "DLICHDS ",
        }
    }

    /// `true` for the sections that take the single `b, theta, dl, s0, xks`
    /// property row of `flowoutput.f` lines 158-187.
    fn simple(self) -> bool {
        matches!(
            self,
            Self::Straight | Self::SluiceGate | Self::Weir | Self::Reservoir
        )
    }

    fn manning_marker(self) -> bool {
        matches!(
            self,
            Self::Straight
                | Self::SluiceGate
                | Self::Weir
                | Self::Reservoir
                | Self::DiscontinuousSlope
        )
    }
}

#[derive(Debug, Clone)]
struct SectionSpec {
    kind: ChannelKind,
    material: Option<String>,
    manning: bool,
    constants: Vec<f64>,
}

#[derive(Debug, Clone, Default)]
struct DeckData {
    sections: BTreeMap<usize, SectionSpec>,
    /// `*FLUID CONSTANTS` rows (`cp`, `mu`, `temperature`) per material name.
    fluid_constants: BTreeMap<String, Vec<Vec<f64>>>,
}

/// Build the `.net` blocks of the channel network of `model`.
///
/// `deck` is the text of `<job>.inp`; it supplies the `*FLUID SECTION`,
/// `*FLUID CONSTANTS` and material data that `ccx-model` does not carry yet.
/// The last entry of `results` is used (the steady channel solution has one).
/// Returns `None` when the model has no free-surface channel elements.
pub fn channel_net_output(model: &Model, results: &[StepResult], deck: &str) -> Option<NetOutput> {
    let parsed = parse_deck(model, deck);
    if parsed.sections.is_empty() {
        return None;
    }
    let result = results.last()?;
    let mut output = NetOutput::default();

    // Fortran carries `s0` and `friction*` across elements (they are locals
    // of `flowoutput`); the reference files show this for the contraction/
    // enlargement elements, whose property row has no Manning coefficient.
    let mut carried_slope = 0.0f64;
    let mut carried_xks = 0.0f64;
    let mut carried_friction_up = 0.0f64;
    let mut carried_friction_do = 0.0f64;

    for (index, element) in model.elements.iter().enumerate() {
        let Some(spec) = parsed.sections.get(&index) else {
            continue;
        };
        if spec.kind == ChannelKind::InOut {
            continue;
        }
        let (upstream, downstream) = corner_nodes(element.nodes.as_slice())?;
        let middle = element.nodes.get(1).copied().unwrap_or(upstream);

        let xflow = result
            .nodal
            .displacements
            .get(middle)
            .map_or(0.0, |values| values[0]);
        let (inv, nup, ndo) = if xflow >= 0.0 {
            (1.0, upstream, downstream)
        } else {
            (-1.0, downstream, upstream)
        };

        let material = spec.material.as_deref().unwrap_or("");
        let rho = model
            .materials
            .iter()
            .find(|entry| entry.name.eq_ignore_ascii_case(material))
            .and_then(|entry| entry.density)
            .unwrap_or(0.0);
        let viscosity = parsed
            .fluid_constants
            .get(&material.to_ascii_uppercase())
            .and_then(|rows| rows.first())
            .and_then(|row| row.get(1).copied())
            .unwrap_or(0.0);
        let dvi = viscosity;

        let gravity = gravity_of(model, index);
        let dg =
            (gravity[0] * gravity[0] + gravity[1] * gravity[1] + gravity[2] * gravity[2]).sqrt();
        let zup = if dg.abs() > 0.0 {
            (-gravity[0] * model.nodes[nup].x[0]
                - gravity[1] * model.nodes[nup].x[1]
                - gravity[2] * model.nodes[nup].x[2])
                / dg
        } else {
            0.0
        };
        let zdo = if dg.abs() > 0.0 {
            (-gravity[0] * model.nodes[ndo].x[0]
                - gravity[1] * model.nodes[ndo].x[1]
                - gravity[2] * model.nodes[ndo].x[2])
                / dg
        } else {
            0.0
        };

        let c = |i: usize| spec.constants.get(i).copied().unwrap_or(0.0);
        // `xks` is a local of `flowoutput.f` and is not reset by the
        // contraction/enlargement branch; the reference channel9 shows the
        // Manning coefficient of the preceding weir on those blocks.
        if spec.kind.simple() {
            let mut value = c(4);
            if spec.manning && spec.kind.manning_marker() {
                value = -value;
            }
            carried_xks = value;
        }
        let xks = carried_xks;

        let mut bup = 0.0f64;
        let mut bdo = 0.0f64;
        let mut thetaup = 0.0f64;
        let mut thetado = 0.0f64;
        let mut sqrts0up = 1.0f64;
        let mut sqrts0do = 1.0f64;
        let mut length = 0.0f64;
        let slope = match spec.kind {
            kind if kind.simple() => {
                bup = c(0);
                bdo = bup;
                thetaup = c(1);
                thetado = thetaup;
                length = c(2);
                let mut s0 = c(3);
                carried_slope = s0;
                if kind == ChannelKind::Straight {
                    if length <= 0.0 {
                        length = distance(model, nup, ndo);
                    }
                    if s0 < -1.0 {
                        s0 = (zup - zdo) / length;
                    }
                }
                s0
            }
            ChannelKind::Contraction | ChannelKind::Enlargement | ChannelKind::Step => {
                let (b1, theta1, b2, theta2) = (c(0), c(1), c(2), c(3));
                length = c(5);
                if length <= 0.0 {
                    length = distance(model, nup, ndo);
                }
                let s0 = c(6);
                carried_slope = s0;
                if inv > 0.0 {
                    bup = b1;
                    thetaup = theta1;
                    bdo = b2;
                    thetado = theta2;
                } else {
                    bup = b2;
                    thetaup = theta2;
                    bdo = b1;
                    thetado = theta1;
                }
                s0
            }
            ChannelKind::DiscontinuousSlope => {
                bup = c(0);
                bdo = bup;
                thetaup = c(1);
                thetado = thetaup;
                length = c(2);
                let s01 = c(3);
                let s02 = c(4);
                let sqrts01 = (1.0 - s01 * s01).max(0.0).sqrt();
                let sqrts02 = (1.0 - s02 * s02).max(0.0).sqrt();
                if inv > 0.0 {
                    sqrts0up = sqrts01;
                    sqrts0do = sqrts02;
                } else {
                    sqrts0up = sqrts02;
                    sqrts0do = sqrts01;
                }
                carried_slope
            }
            _ => 0.0,
        };
        if spec.kind != ChannelKind::DiscontinuousSlope {
            let s = (1.0 - slope * slope).max(0.0).sqrt();
            sqrts0up = s;
            sqrts0do = s;
        }

        let hup = result
            .nodal
            .displacements
            .get(nup)
            .map_or(0.0, |values| values[1]);
        let hdo = result
            .nodal
            .displacements
            .get(ndo)
            .map_or(0.0, |values| values[1]);

        let hkup = if matches!(spec.kind, ChannelKind::SluiceGate | ChannelKind::Weir) {
            0.0
        } else {
            hcrit(xflow, rho, bup, thetaup, dg, sqrts0up)
        };
        let hkdo = hcrit(xflow, rho, bdo, thetado, dg, sqrts0do);

        let reynolds_up = if bup.abs() > 0.0 {
            xflow / (bup * dvi)
        } else {
            0.0
        };
        let reynolds_do = if bdo.abs() > 0.0 {
            xflow / (bdo * dvi)
        } else {
            0.0
        };
        let frictionup = if xks > 0.0 {
            carried_friction_up = friction_coefficient(length, 4.0 * hup, xks, reynolds_up);
            carried_friction_up
        } else {
            carried_friction_up
        };
        let heup = hnorm(xflow, rho, bup, thetaup, dg, carried_slope, frictionup, xks);
        let (hedo, frictiondo) = if spec.kind == ChannelKind::Reservoir {
            (0.0, if xks > 0.0 { 0.0 } else { carried_friction_do })
        } else {
            let frictiondo = if xks > 0.0 {
                carried_friction_do = friction_coefficient(length, 4.0 * hdo, xks, reynolds_do);
                carried_friction_do
            } else {
                carried_friction_do
            };
            (
                hnorm(xflow, rho, bdo, thetado, dg, carried_slope, frictiondo, xks),
                frictiondo,
            )
        };

        let area = |b: f64, h: f64, theta: f64| (b + h * theta.tan()) * h;
        let uup = if matches!(spec.kind, ChannelKind::SluiceGate | ChannelKind::Weir) {
            0.0
        } else if area(bup, hup, thetaup).abs() > 0.0 {
            xflow / (rho * area(bup, hup, thetaup))
        } else {
            0.0
        };
        let udo = if spec.kind == ChannelKind::Reservoir {
            0.0
        } else if area(bdo, hdo, thetado).abs() > 0.0 {
            xflow / (rho * area(bdo, hdo, thetado))
        } else {
            0.0
        };
        let seup = if matches!(spec.kind, ChannelKind::SluiceGate | ChannelKind::Weir) {
            hup
        } else {
            hup * sqrts0up + uup * uup / (2.0 * dg)
        };
        let sedo = if spec.kind == ChannelKind::Reservoir {
            hdo
        } else {
            hdo * sqrts0do + udo * udo / (2.0 * dg)
        };
        let thup = seup + zup;
        let thdo = sedo + zdo;

        let manning = if xks < 0.0 { Some(-xks) } else { None };
        let friction_out = if xks > 0.0 {
            Some((frictionup, frictiondo))
        } else {
            None
        };
        output.elements.push(NetElementOutput {
            upstream_node: node_id(model, nup),
            downstream_node: node_id(model, ndo),
            element_id: element.id,
            label: spec.kind.label().to_string(),
            mass_flow: xflow,
            dvi,
            reynolds_upstream: reynolds_up,
            manning,
            slope: slope_of(spec.kind, slope, carried_slope),
            length,
            jump: None,
            inlet: NetNodeOutput {
                temperature: temperature_of(result, nup),
                depth: hup,
                width: bup,
                theta: thetaup,
                velocity: uup,
                froude: froude(uup, dg, hup, sqrts0up),
                critical_depth: hkup,
                normal_depth: heup,
                total_head: thup,
                specific_energy: seup,
                friction: friction_out.map(|(up, _)| up),
            },
            outlet: NetNodeOutput {
                temperature: temperature_of(result, ndo),
                depth: hdo,
                width: bdo,
                theta: thetado,
                velocity: udo,
                froude: froude(udo, dg, hdo, sqrts0do),
                critical_depth: hkdo,
                normal_depth: hedo,
                total_head: thdo,
                specific_energy: sedo,
                friction: friction_out.map(|(_, down)| down),
            },
        });
    }

    if output.elements.is_empty() {
        None
    } else {
        Some(output)
    }
}

/// Write `<job>.net` for a channel model, if the model has any.
///
/// Returns `Ok(false)` when the deck has no free-surface channel elements
/// (the file is not created); a missing `<job>.inp` is also `Ok(false)`.
pub fn write_channel_net(path: &Path, model: &Model, results: &[StepResult]) -> io::Result<bool> {
    let deck_path = path.with_extension("inp");
    let Ok(deck) = std::fs::read_to_string(&deck_path) else {
        return Ok(false);
    };
    let Some(net) = channel_net_output(model, results, &deck) else {
        return Ok(false);
    };
    let file = std::fs::File::create(path.with_extension("net"))?;
    let mut out = std::io::BufWriter::new(file);
    net.write(&mut out)?;
    out.flush()?;
    Ok(true)
}

fn slope_of(kind: ChannelKind, slope: f64, carried: f64) -> f64 {
    if kind == ChannelKind::DiscontinuousSlope {
        carried
    } else {
        slope
    }
}

fn temperature_of(result: &StepResult, node: usize) -> f64 {
    result.nodal.temperatures.get(node).copied().unwrap_or(0.0)
}

fn node_id(model: &Model, index: usize) -> i32 {
    model.nodes.get(index).map_or(0, |node| node.id)
}

fn distance(model: &Model, a: usize, b: usize) -> f64 {
    let (Some(a), Some(b)) = (model.nodes.get(a), model.nodes.get(b)) else {
        return 0.0;
    };
    ((a.x[0] - b.x[0]).powi(2) + (a.x[1] - b.x[1]).powi(2) + (a.x[2] - b.x[2]).powi(2)).sqrt()
}

fn corner_nodes(nodes: &[usize]) -> Option<(usize, usize)> {
    let first = nodes.first().copied()?;
    let last = nodes.get(2).copied()?;
    let missing = ccx_model::MISSING_NODE;
    if first == missing || last == missing {
        return None;
    }
    Some((first, last))
}

fn gravity_of(model: &Model, element: usize) -> [f64; 3] {
    let mut gravity = [0.0f64; 3];
    for step in &model.steps {
        for load in &step.dload {
            if let Dload::Gravity {
                elements,
                magnitude,
                direction,
            } = load
                && elements.contains(&element)
            {
                for (value, component) in gravity.iter_mut().zip(direction) {
                    *value += magnitude * component;
                }
            }
        }
    }
    gravity
}

fn froude(velocity: f64, dg: f64, depth: f64, sqrts0: f64) -> f64 {
    let denominator = (dg * depth * sqrts0).sqrt();
    if denominator.abs() > 0.0 {
        velocity / denominator
    } else {
        0.0
    }
}

/// Critical depth of `../src/hcrit.f`.
fn hcrit(xflow: f64, rho: f64, b: f64, theta: f64, dg: f64, sqrts0: f64) -> f64 {
    if xflow.abs() < 1.0e-20 {
        return 0.0;
    }
    let third = 1.0 / 3.0;
    let tth = theta.tan();
    if b.abs() < 1.0e-20 {
        return (2.0 * xflow * xflow / (dg * sqrts0 * tth * tth)).powf(1.0 / 5.0);
    }
    let mut hk = ((xflow / (rho * b)).powi(2) / (dg * sqrts0)).powf(third);
    if theta.abs() < 1.0e-10 {
        return hk;
    }
    let c1 = ((xflow / rho).powi(2) / (dg * sqrts0)).powf(third);
    loop {
        let hknew = c1 * (b + 2.0 * hk * tth).powf(third) / (b + hk * tth);
        if (hknew - hk).abs() < 1.0e-3 * hk {
            break;
        }
        hk = hknew;
    }
    hk
}

/// Normal depth of `../src/hnorm.f`.
#[allow(clippy::too_many_arguments)]
fn hnorm(
    xflow: f64,
    rho: f64,
    b: f64,
    theta: f64,
    dg: f64,
    s0: f64,
    friction: f64,
    xks: f64,
) -> f64 {
    if s0 <= 0.0 {
        return 1.0e30;
    }
    if xflow.abs() < 1.0e-20 {
        return 0.0;
    }
    let third = 1.0 / 3.0;
    let tth = theta.tan();
    let cthi = 1.0 / theta.cos();
    if xks > 0.0 {
        let c1 = friction * (xflow / rho).powi(2) / (8.0 * dg * s0);
        if b.abs() < 1.0e-20 {
            return (c1 * 2.0 * cthi / tth.powi(3)).powf(1.0 / 5.0);
        }
        let mut he = (c1 / (b * b)).powf(third);
        loop {
            let henew = (c1 * (b + 2.0 * he * cthi)).powf(third) / (b + he * tth);
            if (henew - he).abs() < 1.0e-3 * he {
                break;
            }
            he = henew;
        }
        he
    } else {
        let threetenth = 3.0 / 10.0;
        let fourtenth = 4.0 / 10.0;
        let c1 = ((xks * xflow / rho).powi(2) / s0).powf(threetenth);
        if b.abs() < 1.0e-20 {
            return (c1 * (2.0 * cthi).powf(fourtenth) / tth).powf(1.0 / 1.6);
        }
        let mut he = c1 * b.powf(fourtenth - 1.0);
        loop {
            let henew = c1 * (b + 2.0 * he * cthi).powf(fourtenth) / (b + he * tth);
            if (henew - he).abs() < 1.0e-3 * he {
                break;
            }
            he = henew;
        }
        he
    }
}

/// Darcy friction factor of `../src/friction_coefficient.f` for the
/// rectangular channel (`form_fact = 1`).
fn friction_coefficient(length: f64, diameter: f64, roughness: f64, reynolds: f64) -> f64 {
    let _ = length;
    if diameter.abs() <= 0.0 || reynolds.abs() <= 0.0 {
        return 0.0;
    }
    let lzd = 1.0;
    let _ = lzd;
    let ksd = roughness / diameter;
    let rey_turb_min = 4000.0;
    let rey_lam_max = 2000.0;
    if reynolds > rey_lam_max && reynolds < rey_turb_min {
        let lambda_kr = 64.0 / rey_lam_max;
        let mut friction = (-1.8 * (6.9 / 4000.0 + (ksd / 3.7).powf(1.11)).log10()).powi(-2);
        loop {
            let ds = friction.sqrt();
            let dd = 2.51 / (4000.0 * ds) + 0.27 * ksd;
            let dfriction =
                (1.0 / ds + 2.0 * dd.log10()) * 2.0 * friction * ds / (1.0 + 2.51 / (4000.0 * dd));
            if dfriction <= friction * 1.0e-3 {
                friction += dfriction;
                break;
            }
            friction += dfriction;
        }
        let lambda_turb = friction;
        lambda_kr
            * (lambda_turb / lambda_kr)
                .powf((reynolds / rey_lam_max).ln() / (rey_turb_min / rey_lam_max).ln())
    } else if reynolds < rey_lam_max {
        64.0 / reynolds
    } else {
        let mut friction = (-1.8 * (6.9 / reynolds + (ksd / 3.7).powf(1.11)).log10()).powi(-2);
        loop {
            let ds = friction.sqrt();
            let dd = 2.51 / (reynolds * ds) + 0.27 * ksd;
            let dfriction = (1.0 / ds + 2.0 * dd.log10()) * 2.0 * friction * ds
                / (1.0 + 2.51 / (reynolds * dd));
            if dfriction <= friction * 1.0e-3 {
                friction += dfriction;
                break;
            }
            friction += dfriction;
        }
        friction
    }
}

fn parse_deck(model: &Model, text: &str) -> DeckData {
    let mut data = DeckData::default();
    let mut current_material = String::new();
    let mut pending_section: Option<(String, SectionSpec)> = None;
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Block {
        None,
        FluidSection,
        FluidConstants,
    }
    let mut block = Block::None;

    let flush =
        |data: &mut DeckData, pending: &mut Option<(String, SectionSpec)>, model: &Model| {
            if let Some((elset, spec)) = pending.take()
                && let Some(elements) = model.element_set(&elset)
            {
                for &element in elements {
                    data.sections.insert(element, spec.clone());
                }
            }
        };

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with("**") {
            continue;
        }
        if let Some(rest) = line.strip_prefix('*') {
            flush(&mut data, &mut pending_section, model);
            block = Block::None;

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
            match key.as_str() {
                "MATERIAL" => {
                    current_material = parameter("NAME")
                        .or_else(|| parameter("MATERIAL"))
                        .unwrap_or_default()
                        .trim()
                        .to_ascii_uppercase();
                }
                "FLUIDCONSTANTS" => block = Block::FluidConstants,
                "FLUIDSECTION" => {
                    let type_name = parameter("TYPE").unwrap_or_default();
                    if let Some(kind) = ChannelKind::parse(&type_name)
                        && let Some(elset) = parameter("ELSET")
                    {
                        pending_section = Some((
                            elset,
                            SectionSpec {
                                kind,
                                material: parameter("MATERIAL"),
                                manning: params.iter().any(|(k, _)| k == "MANNING"),
                                constants: Vec::new(),
                            },
                        ));
                        block = Block::FluidSection;
                    }
                }
                _ => {}
            }
            continue;
        }

        let values: Vec<f64> = line
            .split(',')
            .filter_map(|token| parse_fortran_f64(token).ok())
            .collect();
        if values.is_empty() {
            continue;
        }
        match block {
            Block::FluidSection => {
                if let Some((_, section)) = pending_section.as_mut() {
                    section.constants.extend(values);
                }
            }
            Block::FluidConstants => {
                data.fluid_constants
                    .entry(current_material.clone())
                    .or_default()
                    .push(values);
            }
            Block::None => {}
        }
    }
    flush(&mut data, &mut pending_section, model);
    data
}

fn normalize(text: &str) -> String {
    text.chars()
        .filter(|c| !c.is_whitespace() && *c != '_' && *c != '-')
        .collect::<String>()
        .to_ascii_uppercase()
}

fn parse_fortran_f64(token: &str) -> Result<f64, std::num::ParseFloatError> {
    token.trim().replace(['D', 'd'], "E").parse::<f64>()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn e11_4_matches_fortran() {
        assert_eq!(format_e11_4(0.0), " 0.0000E+00");
        assert_eq!(format_e11_4(60000.0), " 0.6000E+05");
        assert_eq!(format_e11_4(-1.0), "-0.1000E+01");
        assert_eq!(format_e11_4(0.00175), " 0.1750E-02");
        assert_eq!(format_e11_4(1.0e30), " 0.1000E+31");
    }

    /// Byte-for-byte reproduction of the first block of
    /// `../test/channel7.net.ref` (weir).
    #[test]
    fn net_block_matches_reference_layout() {
        let node =
            |temperature, depth, velocity, froude, critical, normal, head, energy| NetNodeOutput {
                temperature,
                depth,
                width: 10.0,
                theta: 0.0,
                velocity,
                froude,
                critical_depth: critical,
                normal_depth: normal,
                total_head: head,
                specific_energy: energy,
                friction: None,
            };
        let element = NetElementOutput {
            upstream_node: 2,
            downstream_node: 4,
            element_id: 2,
            label: "DLICHWE ".to_string(),
            mass_flow: 60000.0,
            dvi: 0.00175,
            reynolds_upstream: 3.4285714e6,
            manning: Some(0.01),
            slope: 0.707,
            length: 1.414,
            jump: None,
            inlet: node(-1.0, 3.259, 0.0, 0.0, 0.0, 0.2085, 3.259, 3.259),
            outlet: node(-1.0, 1.731, 3.466, 1.0, 1.731, 0.2085, 1.837, 1.837),
        };
        let mut text = Vec::new();
        element.write(&mut text).unwrap();
        let text = String::from_utf8(text).unwrap();
        let expected = concat!(
            " \n",
            "  from node      2 to node      4: massflow rate =  0.6000E+05\n",
            "              Element            2 DLICHWE \n",
            "              dvi =  0.1750E-02, Re =  0.3429E+07, Manning =  0.1000E-01\n",
            "              S0 =  0.7070E+00, Length =  0.1414E+01\n",
            " \n",
            "  Inlet node      2:  T = -0.1000E+01, fluid depth =  0.3259E+01\n",
            "                      b =  0.1000E+02, theta =  0.0000E+00\n",
            "                      velocity =  0.0000E+00, Froude =  0.0000E+00\n",
            "                      critical depth =  0.0000E+00, normal depth =  0.2085E+00\n",
            "                      total head =  0.3259E+01, specific energy =  0.3259E+01\n",
            " \n",
            "  Outlet node      4: T = -0.1000E+01, fluid depth  =  0.1731E+01\n",
            "                      b =  0.1000E+02, theta =  0.0000E+00\n",
            "                      velocity =  0.3466E+01, Froude =  0.1000E+01\n",
            "                      critical depth =  0.1731E+01, normal depth =  0.2085E+00\n",
            "                      total head =  0.1837E+01, specific energy =  0.1837E+01\n",
            " ******************************************************************************\n",
        );
        assert_eq!(text, expected);
    }

    #[test]
    fn hcrit_matches_channel9_sluice_gate() {
        let critical = hcrit(
            60000.0,
            1000.0,
            10.0,
            0.0,
            9.81,
            (1.0f64 - 0.005f64.powi(2)).sqrt(),
        );
        assert!((critical - 1.5424).abs() < 1.0e-3, "{critical}");
    }

    #[test]
    fn hnorm_manning_matches_channel9_straight() {
        let normal = hnorm(60000.0, 1000.0, 10.0, 0.0, 9.81, 0.005, 0.0, -0.01);
        assert!((normal - 0.9727).abs() < 1.0e-3, "{normal}");
    }
}
