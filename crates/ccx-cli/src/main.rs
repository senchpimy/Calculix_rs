//! `ccx-rs` — command line driver of the CalculiX Rust port.
//!
//! Usage mirrors the original `ccx` binary:
//!
//! ```text
//! ccx-rs jobname            # reads jobname.inp, writes jobname.dat/.frd
//! ccx-rs path/to/job.inp    # same, explicit extension
//! ```
//!
//! Options:
//!   `-i, --input <file>`  input deck (alternative to the positional argument)
//!   `--procedure <name>`  override the procedure of every step
//!                         (`static`, `frequency`, `dynamic`, `heat`, `buckle`)
//!   `--no-dat`            do not write the `.dat` file
//!   `--no-frd`            do not write the `.frd` file
//!   `-q, --quiet`         suppress the banner
//!   `-h, --help`          print help
//!   `-V, --version`       print version
//!
//! The driver dispatches every step on its `Procedure`
//! (`ccx_solver::solve_procedures`): `*STATIC`, `*HEAT TRANSFER`,
//! `*FREQUENCY` and `*DYNAMIC` are solved, `*BUCKLE` reports a documented
//! `UnsupportedBuckling` error.  Times accumulate across steps.  For jobs with
//! a non-static procedure the `.sta` increment summary is written (like
//! `openfile.f`), and `.cvg` rows are written for the procedures that iterate
//! (heat transfer, dynamic).

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::{Context, Result, bail};

mod backlog;

const VERSION: &str = env!("CARGO_PKG_VERSION");

struct Args {
    input: PathBuf,
    write_dat: bool,
    write_frd: bool,
    quiet: bool,
    procedure: Option<String>,
    restart_read: Option<PathBuf>,
    restart_write: Option<PathBuf>,
    expand_1d2d: bool,
}

fn usage() -> String {
    format!(
        "ccx-rs {VERSION} — CalculiX Rust port (statics, heat transfer, frequency, dynamics)\n\
         \n\
         USAGE:\n    ccx-rs [OPTIONS] <jobname|deck.inp>\n\
         \n\
         OPTIONS:\n\
         \x20   -i, --input <file>   input deck (alternative to positional argument)\n\
         \x20       --procedure <p>  override every step's procedure\n\
         \x20                        (static|frequency|dynamic|heat|buckle)\n\
         \x20       --restart-read <file>  resume from a restart file\n\
         \x20       --restart-write <file> write the final state as a restart file\n\
         \x20       --no-dat         do not write the .dat file\n\
         \x20       --no-frd         do not write the .frd file\n\
         \x20       --no-expand      solve beams/shells/trusses/planes/membranes with the\n\
         \x20                        equivalent-element formulation instead of expanding\n\
         \x20                        them to volume elements (debug/regression escape hatch)\n\
         \x20   -q, --quiet          suppress the banner\n\
         \x20   -h, --help           print this help\n\
         \x20   -V, --version        print the version\n"
    )
}

fn parse_args() -> Result<Option<Args>> {
    let mut input: Option<PathBuf> = None;
    let mut write_dat = true;
    let mut write_frd = true;
    let mut quiet = false;
    let mut procedure = None;
    let mut restart_read = None;
    let mut restart_write = None;
    let mut expand_1d2d = true;

    let mut args = std::env::args_os().skip(1);
    while let Some(arg) = args.next() {
        let arg_str = arg.to_string_lossy().to_string();
        match arg_str.as_str() {
            "-h" | "--help" => {
                print!("{}", usage());
                return Ok(None);
            }
            "-V" | "--version" => {
                println!("ccx-rs {VERSION}");
                return Ok(None);
            }
            "-i" | "--input" => {
                let value = args
                    .next()
                    .with_context(|| format!("{arg_str} requires a file argument"))?;
                input = Some(PathBuf::from(value));
            }
            "--procedure" => {
                let value = args
                    .next()
                    .with_context(|| format!("{arg_str} requires a procedure name"))?;
                procedure = Some(value.to_string_lossy().to_string());
            }
            "--restart-read" => {
                let value = args
                    .next()
                    .with_context(|| format!("{arg_str} requires a file argument"))?;
                restart_read = Some(PathBuf::from(value));
            }
            "--restart-write" => {
                let value = args
                    .next()
                    .with_context(|| format!("{arg_str} requires a file argument"))?;
                restart_write = Some(PathBuf::from(value));
            }
            "--no-dat" => write_dat = false,
            "--no-frd" => write_frd = false,
            "--no-expand" => expand_1d2d = false,
            "-q" | "--quiet" => quiet = true,
            other if other.starts_with('-') => {
                bail!("unknown option '{other}'\n\n{}", usage());
            }
            other => {
                if let Some(existing) = &input {
                    bail!(
                        "more than one input deck given ('{}' and '{other}')",
                        existing.display()
                    );
                }
                input = Some(PathBuf::from(other));
            }
        }
    }

    let input = input.context("no input deck given\n\n".to_string() + &usage())?;
    Ok(Some(Args {
        input,
        write_dat,
        write_frd,
        quiet,
        procedure,
        restart_read,
        restart_write,
        expand_1d2d,
    }))
}

/// Resolve the deck path and the output basename.
///
/// Accepts `job` (adds `.inp` when it does not exist but `job.inp` does) and
/// `job.inp`.
fn resolve_paths(input: &Path) -> Result<(PathBuf, PathBuf)> {
    let deck = if input.extension().is_some() || input.exists() {
        input.to_path_buf()
    } else {
        let with_ext = input.with_extension("inp");
        if with_ext.exists() {
            with_ext
        } else {
            input.to_path_buf()
        }
    };
    if !deck.exists() {
        bail!("input deck '{}' does not exist", deck.display());
    }
    let base = deck.with_extension("");
    Ok((deck, base))
}

/// Load the restart file when the continuation deck needs its mesh to parse.
fn load_restart_for_mesh(
    deck: &Path,
    base: &Path,
    args: &Args,
) -> Result<Option<(PathBuf, ccx_restart::RestartFile)>> {
    let text = std::fs::read_to_string(deck)
        .with_context(|| format!("failed to read '{}'", deck.display()))?;
    let requests_read = text.lines().any(|line| {
        let Some(rest) = line.trim().strip_prefix('*') else {
            return false;
        };
        let upper = rest.to_ascii_uppercase();
        upper.starts_with("RESTART")
            && upper
                .split(',')
                .skip(1)
                .any(|parameter| parameter.trim() == "READ")
    });
    let path = args
        .restart_read
        .clone()
        .or_else(|| requests_read.then(|| ccx_solver::restart::read_path(base)));
    let Some(path) = path else {
        return Ok(None);
    };
    let stored = ccx_solver::restart::read_restart(&path, None)
        .with_context(|| format!("failed to read restart file '{}'", path.display()))?;
    Ok(Some((path, stored)))
}

/// Serialise the mesh/sets/amplitudes of a stored model as an INP prefix.
fn mesh_prefix(model: &ccx_model::Model) -> String {
    let mut out = String::from("*NODE\n");
    for node in &model.nodes {
        out.push_str(&format!(
            "{},{:.16e},{:.16e},{:.16e}\n",
            node.id, node.x[0], node.x[1], node.x[2]
        ));
    }
    let mut groups: std::collections::BTreeMap<String, Vec<&ccx_model::Element>> =
        std::collections::BTreeMap::new();
    for element in &model.elements {
        groups
            .entry(element.etype.name().to_string())
            .or_default()
            .push(element);
    }
    for (name, elements) in groups {
        out.push_str(&format!("*ELEMENT,TYPE={name}\n"));
        for element in elements {
            out.push_str(&format!("{}", element.id));
            for &node in &element.nodes {
                if node != ccx_model::MISSING_NODE {
                    out.push_str(&format!(",{}", model.nodes[node].id));
                }
            }
            out.push('\n');
        }
    }
    for (name, nodes) in &model.node_sets {
        out.push_str(&format!("*NSET,NSET={name}\n"));
        for (index, &node) in nodes.iter().enumerate() {
            if index > 0 {
                out.push(',');
            }
            out.push_str(&model.nodes[node].id.to_string());
        }
        out.push('\n');
    }
    for (name, elements) in &model.element_sets {
        out.push_str(&format!("*ELSET,ELSET={name}\n"));
        for (index, &element) in elements.iter().enumerate() {
            if index > 0 {
                out.push(',');
            }
            out.push_str(&model.elements[element].id.to_string());
        }
        out.push('\n');
    }
    for amplitude in &model.amplitudes {
        out.push_str(&format!("*AMPLITUDE,NAME={}\n", amplitude.name));
        for (index, (time, value)) in amplitude.points.iter().enumerate() {
            if index > 0 {
                out.push(',');
            }
            out.push_str(&format!("{time:.16e},{value:.16e}"));
        }
        out.push('\n');
    }
    out
}

fn procedure_from_name(name: &str) -> Result<ccx_model::Procedure> {
    use ccx_model::Procedure::*;
    Ok(
        match name.to_ascii_lowercase().replace(['-', ' '], "_").as_str() {
            "static" | "statics" => Static,
            "frequency" | "freq" => Frequency,
            "dynamic" | "dynamics" => Dynamic,
            "heat" | "heat_transfer" | "heattransfer" => HeatTransfer,
            "buckle" | "buckling" => Buckle,
            other => bail!(
                "unknown procedure '{other}' (expected static, frequency, dynamic, heat or buckle)"
            ),
        },
    )
}

/// Information that is present in the raw deck but not in `ccx-model`.
///
/// `ccx-input` intentionally owns the model representation; cards that it does
/// not store yet are recovered here so the solver can honour them without
/// editing the parser:
///
/// * `*BOUNDARY, FIXED` (hold the previous step's displacement,
///   `bounadd.f`);
/// * `*DASHPOT` (the damping coefficient of `DASHPOTA`, `dashpots.f`);
/// * `*HEAT TRANSFER, TIME RESET`;
/// * `*CYCLIC SYMMETRY MODEL` (with the matching `*TIE, CYCLIC SYMMETRY`);
/// * `*STEADY STATE DYNAMICS`.
fn deck_hints(path: &Path, model: &mut ccx_model::Model) -> Result<ccx_solver::DeckExtras> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read '{}'", path.display()))?;
    let mut hints = ccx_solver::DeckExtras::default();
    let mut step: i32 = -1;
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        let trimmed = line.trim();
        let Some(rest) = trimmed.strip_prefix('*') else {
            continue;
        };
        let upper = rest.to_ascii_uppercase();
        if upper.starts_with("STEP") {
            step += 1;
        } else if upper.starts_with("BOUNDARY") && has_fixed_parameter(&upper) {
            if step < 0 {
                continue;
            }
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                parse_fixed_line(data, step as usize, model, &mut hints.fixed);
            }
        } else if upper.starts_with("DASHPOT") && !upper.starts_with("DASHPOTA") {
            let elset = block_parameter(&upper, "ELSET");
            let mut value = None;
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                if value.is_none() {
                    value = data
                        .split(',')
                        .next()
                        .and_then(|field| field.trim().parse::<f64>().ok());
                }
            }
            if let (Some(elset), Some(value)) = (elset, value)
                && let Some(elements) = model.element_set(&elset).cloned()
            {
                model.sections.push(ccx_model::Section::Discrete {
                    elements,
                    material: 0,
                    kind: ccx_model::DiscreteKind::Mass,
                    value,
                    dof: None,
                    dof2: None,
                });
            }
        } else if upper.starts_with("DESIGNVARIABLES") || upper.starts_with("DESIGN VARIABLES") {
            let coordinate = block_parameter(&upper, "TYPE")
                .is_some_and(|kind| kind.eq_ignore_ascii_case("COORDINATE"));
            let mut nodes = Vec::new();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let name = data.split(',').next().unwrap_or("").trim();
                if name.is_empty() {
                    continue;
                }
                if let Some(set) = model.node_set(&name.to_ascii_uppercase()) {
                    nodes.extend_from_slice(set);
                }
            }
            nodes.sort_unstable();
            nodes.dedup();
            hints.design_variables = Some(ccx_solver::DesignVariables { coordinate, nodes });
        } else if upper.starts_with("SENSITIVITY") {
            if step < 0 {
                continue;
            }
            let index = step as usize;
            if hints.sensitivity.len() <= index {
                hints.sensitivity.resize(index + 1, None);
            }
            hints.sensitivity[index] = Some(Vec::new());
        } else if upper.starts_with("DESIGN RESPONSE") {
            if step < 0 {
                continue;
            }
            let index = step as usize;
            let name = block_parameter(&upper, "NAME").unwrap_or_default();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let fields: Vec<&str> = data.split(',').map(str::trim).collect();
                let kind = fields
                    .first()
                    .copied()
                    .unwrap_or("")
                    .to_ascii_uppercase()
                    .replace(' ', "");
                if kind.is_empty() {
                    continue;
                }
                let mut nodes = None;
                let mut elements = None;
                if let Some(set_name) = fields.get(1).filter(|value| !value.is_empty()) {
                    let set_name = set_name.to_ascii_uppercase();
                    if matches!(kind.as_str(), "MASS" | "STRAINENERGY") {
                        elements = Some(model.element_set(&set_name).cloned().unwrap_or_default());
                    } else {
                        nodes = Some(model.node_set(&set_name).cloned().unwrap_or_default());
                    }
                }
                let values = fields
                    .iter()
                    .skip(2)
                    .filter_map(|field| field.parse::<f64>().ok())
                    .collect();
                if hints.sensitivity.len() <= index {
                    hints.sensitivity.resize(index + 1, None);
                }
                hints.sensitivity[index].get_or_insert_with(Vec::new).push(
                    ccx_solver::DesignResponseRequest {
                        name: name.clone(),
                        kind,
                        nodes,
                        elements,
                        values,
                    },
                );
            }
        } else if upper.starts_with("STATIC") {
            if step < 0 {
                continue;
            }
            let direct = upper
                .split(',')
                .skip(1)
                .any(|part| part.trim().starts_with("DIRECT") && !part.trim().ends_with("NO"));
            let mut numbers: Vec<f64> = Vec::new();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                numbers.extend(
                    data.split(',')
                        .filter_map(|field| field.trim().parse::<f64>().ok()),
                );
            }
            if numbers.is_empty() {
                continue;
            }
            let period = numbers.get(1).copied().unwrap_or(1.0).max(0.0);
            let initial = numbers.first().copied().unwrap_or(period);
            if period <= 0.0 || initial <= 0.0 {
                continue;
            }
            let mut minimum = numbers.get(2).copied().unwrap_or(0.0);
            let mut maximum = numbers.get(3).copied().unwrap_or(0.0);
            if !direct {
                if minimum.abs() < 1.0e-6 * period {
                    minimum = initial.min(1.0e-6 * period);
                }
                if maximum.abs() < 1.0e-10 {
                    maximum = 1.0e30;
                }
            }
            let index = step as usize;
            if hints.static_schedule.len() <= index {
                hints.static_schedule.resize(index + 1, None);
            }
            hints.static_schedule[index] = Some(ccx_solver::StaticSchedule {
                initial,
                period,
                min_increment: minimum,
                max_increment: maximum,
                direct,
            });
        } else if upper.starts_with("TEMPERATURE") && upper.contains("LINTEMP") {
            if step < 0 {
                while let Some(next) = lines.peek() {
                    if next.trim_start().starts_with('*') {
                        break;
                    }
                    lines.next();
                }
                continue;
            }
            let index = step as usize;
            let mut loads = Vec::new();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                let values: Vec<f64> = data
                    .split(',')
                    .filter_map(|field| field.trim().parse::<f64>().ok())
                    .collect();
                if values.len() < 7 {
                    continue;
                }
                let (a, b, c, d1, t1, d2, t2) = (
                    values[0], values[1], values[2], values[3], values[4], values[5], values[6],
                );
                let norm = (a * a + b * b + c * c).sqrt();
                if !(norm.is_finite() && norm > 0.0) || (d2 - d1).abs() <= f64::MIN_POSITIVE {
                    continue;
                }
                let (a, b, c) = (a / norm, b / norm, c / norm);
                let mut entries = Vec::new();
                for (node, point) in model.nodes.iter().enumerate() {
                    let dd = a * point.x[0] + b * point.x[1] + c * point.x[2];
                    let low = d1.min(d2);
                    let high = d1.max(d2);
                    if dd < low - 1.0e-9 || dd > high + 1.0e-9 {
                        continue;
                    }
                    let temperature = t1 + (dd - d1) * (t2 - t1) / (d2 - d1);
                    entries.push((node, temperature));
                }
                if !entries.is_empty() {
                    loads.push(ccx_model::TemperatureLoad {
                        values: entries,
                        amplitude: None,
                    });
                }
            }
            if !loads.is_empty() {
                if model.steps.len() <= index {
                    continue;
                }
                model.steps[index].temperature.extend(loads);
            }
        } else if upper.starts_with("HEAT TRANSFER") {
            if step < 0 {
                continue;
            }
            // Do not consume the data line here: `ccx-input` already reads it.
            let index = step as usize;
            if hints.heat.len() <= index {
                hints
                    .heat
                    .resize(index + 1, ccx_solver::HeatStepOptions::default());
            }
            hints.heat[index].time_reset = upper
                .split(',')
                .skip(1)
                .any(|parameter| parameter.trim() == "TIMERESET");
            hints.heat[index].max_temperature_change = upper
                .split(',')
                .skip(1)
                .find_map(|parameter| parameter.trim().strip_prefix("DELTMX="))
                .and_then(|value| value.trim().parse::<f64>().ok());
        } else if upper.starts_with("STEADY STATE DYNAMICS") {
            if step < 0 {
                continue;
            }
            // `fmin, fmax, ndata, bias` on the following data line.
            let mut numbers: Vec<f64> = Vec::new();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                numbers.extend(
                    data.split(',')
                        .filter_map(|field| field.trim().parse::<f64>().ok()),
                );
            }
            let mut options = ccx_solver::SteadyStateOptions::default();
            options.f_min = numbers.first().copied().unwrap_or(0.0);
            options.f_max = numbers.get(1).copied().unwrap_or(options.f_min);
            options.points = numbers.get(2).copied().unwrap_or(20.0).max(2.0) as usize;
            options.bias = numbers.get(3).copied().unwrap_or(3.0);
            if options.bias < 1.0 {
                options.bias = 3.0;
            }
            let index = step as usize;
            if hints.steady_state.len() <= index {
                hints.steady_state.resize(index + 1, None);
            }
            hints.steady_state[index] = Some(options);
        } else if upper.starts_with("CYCLIC SYMMETRY MODEL") {
            let mut numbers: Vec<f64> = Vec::new();
            while let Some(next) = lines.peek() {
                if next.trim_start().starts_with('*') {
                    break;
                }
                let data = lines.next().unwrap_or_default();
                numbers.extend(
                    data.split(',')
                        .filter_map(|field| field.trim().parse::<f64>().ok()),
                );
            }
            let sectors = block_parameter(&upper, "N")
                .and_then(|value| value.parse::<usize>().ok())
                .or_else(|| numbers.first().map(|value| *value as usize))
                .unwrap_or(1);
            let ngraph = block_parameter(&upper, "NGRAPH")
                .and_then(|value| value.parse::<usize>().ok())
                .unwrap_or(sectors);
            if numbers.len() >= 6 {
                hints.cyclic.push(ccx_solver::CyclicSymmetryDefinition {
                    sectors,
                    ngraph,
                    axis_point: [numbers[0], numbers[1], numbers[2]],
                    axis_dir: [numbers[3], numbers[4], numbers[5]],
                    tie_name: block_parameter(&upper, "TIE"),
                    elset: block_parameter(&upper, "ELSET"),
                    contact: upper
                        .split(',')
                        .skip(1)
                        .any(|parameter| parameter.trim() == "CONTACT"),
                });
            }
        }
    }
    Ok(hints)
}

fn has_fixed_parameter(upper: &str) -> bool {
    upper
        .split(',')
        .skip(1)
        .any(|parameter| parameter.trim() == "FIXED")
}

fn block_parameter(upper: &str, name: &str) -> Option<String> {
    for parameter in upper.split(',').skip(1) {
        let parameter = parameter.trim();
        if let Some(value) = parameter.strip_prefix(&format!("{name}=")) {
            return Some(value.trim().to_ascii_uppercase());
        }
    }
    None
}

fn parse_fixed_line(
    line: &str,
    step: usize,
    model: &ccx_model::Model,
    fixed: &mut Vec<ccx_solver::FixedBoundary>,
) {
    let fields: Vec<&str> = line.split(',').map(str::trim).collect();
    let Some(target) = fields.first().filter(|value| !value.is_empty()) else {
        return;
    };
    let first = fields
        .get(1)
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(1)
        .saturating_sub(1);
    let last = fields
        .get(2)
        .filter(|value| !value.is_empty())
        .and_then(|value| value.parse::<usize>().ok())
        .map(|value| value.saturating_sub(1))
        .unwrap_or(first);
    let nodes: Vec<usize> = if let Ok(label) = target.parse::<i32>() {
        model
            .nodes
            .iter()
            .position(|node| node.id == label)
            .into_iter()
            .collect()
    } else {
        model
            .node_set(&target.to_ascii_uppercase())
            .cloned()
            .unwrap_or_default()
    };
    for node in nodes {
        fixed.push(ccx_solver::FixedBoundary {
            step,
            node,
            first_dof: first,
            last_dof: last,
        });
    }
}

fn run(args: &Args) -> Result<()> {
    let (deck, base) = resolve_paths(&args.input)?;

    if !args.quiet {
        println!("CalculiX Rust port {VERSION}");
        println!("Reading {}", deck.display());
    }

    // A continuation deck usually contains no `*NODE`/`*ELEMENT`: the mesh
    // comes from the restart file (`beamread.inp`).  If the direct parse
    // fails, retry on a temporary deck whose prefix carries the stored mesh so
    // that `*DLOAD`/`*NSET` references resolve; the stored model still wins
    // in `merge_continuation`.
    let mut preloaded = None;
    let mut model = match ccx_input::parse_file(&deck) {
        Ok(model) => model,
        Err(error) => {
            let Some((path, stored)) = load_restart_for_mesh(&deck, &base, args)? else {
                return Err(error)
                    .with_context(|| format!("failed to read input deck '{}'", deck.display()));
            };
            let text = std::fs::read_to_string(&deck)
                .with_context(|| format!("failed to read '{}'", deck.display()))?;
            let temp =
                std::env::temp_dir().join(format!("ccx-restart-parse-{}.inp", std::process::id()));
            std::fs::write(&temp, format!("{}{}", mesh_prefix(&stored.model), text))
                .with_context(|| format!("failed to write '{}'", temp.display()))?;
            let parsed = ccx_input::parse_file(&temp);
            let _ = std::fs::remove_file(&temp);
            let parsed = parsed.with_context(|| {
                format!(
                    "failed to read input deck '{}' with the mesh of '{}'",
                    deck.display(),
                    path.display()
                )
            })?;
            preloaded = Some((path, stored));
            parsed
        }
    };
    let mut hints = deck_hints(&deck, &mut model)?;
    // `ccx-model` now carries the complete `*STATIC` schedule (including the
    // no-data-line nonlinear defaults of `statics.f`); it is authoritative
    // over the raw-deck reconstruction above.
    if hints.static_schedule.len() < model.steps.len() {
        hints.static_schedule.resize(model.steps.len(), None);
    }
    for (index, step) in model.steps.iter().enumerate() {
        if let Some(schedule) = step.static_schedule {
            hints.static_schedule[index] = Some(ccx_solver::StaticSchedule {
                initial: schedule.initial,
                period: schedule.period,
                min_increment: schedule.min_increment,
                max_increment: schedule.max_increment,
                direct: schedule.direct,
            });
        }
    }
    let mut backlog = backlog::scan(&deck, &model)?;
    if !hints.cyclic.is_empty() {
        let diameter = model
            .steps
            .iter()
            .find_map(|step| step.cyclic_mode_selection.map(|selection| selection.nmin))
            .unwrap_or(1);
        ccx_solver::apply_cyclic_symmetry_with_diameter(&mut model, &hints.cyclic, diameter)
            .context("cyclic symmetry conversion failed")?;
    }
    if let Some(name) = &args.procedure {
        let procedure = procedure_from_name(name)?;
        for step in &mut model.steps {
            step.procedure = procedure;
        }
    }

    // --- restart continuation (`*RESTART, READ`) -------------------------
    let restart_read = args
        .restart_read
        .clone()
        .or_else(|| preloaded.as_ref().map(|(path, _)| path.clone()))
        .or_else(|| {
            model
                .restart_read
                .is_some()
                .then(|| ccx_solver::restart::read_path(&base))
        });
    let mut resume = None;
    if let Some(path) = restart_read {
        let requested = model.restart_read.and_then(|options| options.step);
        let stored = match preloaded.take() {
            Some((loaded_path, stored)) if loaded_path == path && requested.is_none() => stored,
            _ => ccx_solver::restart::read_restart(&path, requested)
                .with_context(|| format!("failed to read restart file '{}'", path.display()))?,
        };
        let merged = ccx_solver::restart::merge_continuation(&stored.model, &model);
        let state = ccx_solver::restart::resume_state(&stored, &merged);
        backlog.shift_steps(state.start_step);
        shift_extras(&mut hints, state.start_step);
        model = merged;
        resume = Some(state);
        if !args.quiet {
            println!(
                "Restart: continuing at step {} (time {:.6e}) from {}",
                resume.as_ref().map_or(1, |state| state.start_step + 1),
                resume.as_ref().map_or(0.0, |state| state.start_time),
                path.display()
            );
        }
    }

    // `*MATRIX ASSEMBLE` superelements and `*SUBSTRUCTURE GENERATE`.
    backlog::apply_matrix_assemble(&mut model, &backlog.matrix_assemble)?;
    let opts = ccx_solver::SolveOptions::default();
    let substructure_files =
        backlog::generate_substructures(&mut model, &backlog.substructure, &base, &opts)?;
    let _ = substructure_files;
    backlog::apply_submodel(&mut model, &backlog)?;
    model.validate().context("invalid model")?;

    if !args.quiet {
        println!(
            "Model: {} nodes, {} elements, {} step(s)",
            model.nodes.len(),
            model.elements.len(),
            model.steps.len()
        );
    }

    // `*FLUID CONSTANTS`, `*SPECIFIC GAS CONSTANT` and the initial network
    // pressures are not part of `ccx-model` yet; the fluid driver reads them
    // from the raw deck.
    let fluid_deck = ccx_solver::FluidDeck::from_path(&deck).ok();
    let (explicit_min, explicit_max) = explicit_increments(&deck);
    // `*ADJUST` / `*CONTACT PAIR, ADJUST=` shifts the reference geometry
    // (`adjustcontactnodes.f`), so the continuum elements use the adjusted
    // coordinates too. The runtime adjustment is idempotent afterwards.
    ccx_solver::contact::apply_adjust_to_model(&mut model)
        .context("applying *ADJUST to the reference geometry")?;
    let (initial_expanded, initial_raw) = solve_job(
        &model,
        &fluid_deck,
        &hints,
        resume.as_ref(),
        args.expand_1d2d,
        explicit_min,
        explicit_max,
    )?;
    let mut initial_raw = Some(initial_raw);
    let mut job = if let Some(expanded) = &initial_expanded {
        let raw = initial_raw.as_ref().expect("initial solution");
        let mut job = ccx_solver::expand_integration::recover_job(&model, expanded, raw);
        fill_membrane_source_stress(&mut job, &model, expanded, raw);
        job
    } else {
        initial_raw.take().expect("initial solution")
    };

    // --- adaptive remesh loop (`*REFINE MESH`) ---------------------------
    if resume.is_some() && backlog.refine.iter().any(Option::is_some) {
        bail!("*REFINE MESH cannot be used in a restart calculation (../src/restarts.f)");
    }
    let rfn = base.with_extension("rfn.inp");
    let mut rounds = 0;
    loop {
        let mut refined = false;
        for (step, request) in backlog.refine.iter().enumerate() {
            let Some(request) = request else {
                continue;
            };
            let Some(result) = job
                .steps
                .iter()
                .rfind(|result| result.step == step)
                .cloned()
            else {
                continue;
            };
            let outcome = ccx_solver::remesh::evaluate(&model, &[result], request, Some(&rfn))
                .context("mesh refinement failed")?;
            if let Some(next) = outcome.refined {
                model = next;
                refined = true;
            }
        }
        if !refined || rounds >= 8 {
            break;
        }
        rounds += 1;
        if !args.quiet {
            println!("Remesh iteration {}: re-solving", rounds);
        }
        // Boundary values of a submodel are tied to node coordinates and stay
        // valid through refinement (original nodes keep their indices).
        backlog::apply_submodel(&mut model, &backlog)?;
        let (next_expanded, next_raw) = solve_job(
            &model,
            &fluid_deck,
            &hints,
            None,
            args.expand_1d2d,
            explicit_min,
            explicit_max,
        )?;
        job = match &next_expanded {
            Some(expanded) => {
                ccx_solver::expand_integration::recover_job(&model, expanded, &next_raw)
            }
            None => next_raw,
        };
    }

    // --- restart output ---------------------------------------------------
    let write_restart = args.restart_write.clone().or_else(|| {
        model
            .steps
            .iter()
            .any(|step| step.restart.is_some_and(|options| options.write))
            .then(|| ccx_solver::restart::write_path(&base))
    });
    if let Some(path) = write_restart {
        let time = job.steps.last().map(|result| result.time).unwrap_or(0.0);
        let state = ccx_restart::RestartFile {
            version: ccx_restart::FORMAT_VERSION,
            model: model.clone(),
            results: job.steps.clone(),
            next_step: model.steps.len(),
            time,
        };
        ccx_restart::write_restart(&path, &state)
            .with_context(|| format!("failed to write restart file '{}'", path.display()))?;
        if !args.quiet {
            println!("Wrote {}", path.display());
        }
    }

    // On a restart only the continuation increments are written (the
    // reference `beamread*.dat.ref` starts at the continuation step).  In the
    // common non-restart case move the solution instead of cloning every
    // increment result.
    let harmonic_sets = if let Some(state) = &resume {
        let mut sets = harmonic_output(&model, &job, &job.harmonic);
        sets.retain(|set| set.step >= state.start_step);
        Some(sets)
    } else {
        None
    };
    let output = if let Some(state) = &resume {
        let mut output = job.clone();
        output
            .steps
            .retain(|result| result.step >= state.start_step);
        output.modes.retain(|set| set.step >= state.start_step);
        output.harmonic.retain(|set| set.step >= state.start_step);
        output
            .sensitivity
            .retain(|set| set.step >= state.start_step);
        output.contact.retain(|set| set.step >= state.start_step);
        output.cfd.retain(|set| set.step >= state.start_step);
        output
    } else {
        job
    };

    if !args.quiet {
        for r in &output.steps {
            println!(
                "Step {} increment {} converged (time {:.6e})",
                r.step + 1,
                r.increment,
                r.time
            );
        }
        for set in &output.modes {
            println!("Step {}: {} eigenvalue(s)", set.step + 1, set.modes.len());
        }
    }

    // Expanded 3-D FRD (`EXPAND_INTEGRATION.md` §9.4): when the solve used
    // the expanded mesh and the deck does not ask for `OUTPUT=2D`, hand the
    // expanded model/results to the writer instead of the owner-copied source
    // values.  Remeshing/restart keep the recovered source path.
    let model_index = model.index();
    let composite_shell_frd = model_index.has_composite_shell();
    let expanded_frd = if rounds == 0 {
        initial_expanded.as_ref().and_then(|expanded| {
            // `*NODE FILE,OUTPUT=3D` membranes already carry the exact 3-D
            // layer mesh and results; the owner-copy mesh mapping of
            // `expanded_frd_output` truncates the C3D20 layer values
            // (`membrane3`).  The 2-D (`OUTPUT=2D`) decks go through the
            // normal source-mesh recovery below.
            let membrane_3d =
                ccx_io::three_dimensional_output(&model)
                    && expanded.model.expansion_origins.values().any(|origin| {
                        origin.provenance == ccx_model::ExpansionProvenance::Membrane
                    });
            if membrane_3d {
                return Some((
                    expanded.model.clone(),
                    initial_raw.as_ref().expect("initial solution").clone(),
                ));
            }
            let mut pair = ccx_solver::expand_integration::expanded_frd_output(
                &model,
                expanded,
                initial_raw.as_ref().expect("initial solution"),
            )?;
            if composite_shell_frd {
                // `expanded_frd_output` takes the layer connectivity from
                // the FRD mesh (`reorder_solid` order).  The expanded FRD
                // writer runs `build_output_mesh`/`reorder_solid` again and
                // extrapolates with the solver-order weight rows, so restore
                // the solver node order for C3D20 bricks before the hand-off.
                for element in &mut pair.0.elements {
                    if matches!(
                        element.etype,
                        ccx_model::ElementType::C3D20R | ccx_model::ElementType::C3D20
                    ) && element.nodes.len() >= 20
                    {
                        for k in 0..4 {
                            element.nodes.swap(12 + k, 16 + k);
                        }
                    }
                }
            }
            Some(pair)
        })
    } else {
        None
    };
    let modal_sets = modal_output(&model, &output.modes);
    let harmonic_sets = harmonic_sets
        .unwrap_or_else(|| harmonic_output(&model, &output, &output.harmonic));
    // `*PRE-TENSION SECTION` appends nodes to the mesh inside the solver;
    // the writers must see the same expanded model so their node/element
    // numbering matches the results.
    let output_model = ccx_solver::pretension::expand_model(&model).ok().flatten();
    let writer_source = output_model.as_ref().unwrap_or(&model);
    // CalculiX keeps the `*NODE PRINT`/`*EL PRINT`/`*NODE FILE`/`*EL FILE`
    // requests across steps: a step without a new request keeps printing what
    // the previous step asked for (`elprints.f` stores `prlab` globally).
    // `ccx-input` keeps the requests per step, so the writer model gets the
    // missing ones copied forward here.
    let writer_owned = inherit_output_requests(writer_source);
    let writer_model = writer_owned.as_ref();

    let (contact_sets, contact_frd, contact_requests) = contact_outputs(writer_model, &output);
    let deactivated_frd = if expanded_frd.is_none() {
        filter_deactivated_for_frd(writer_model, &output)
    } else {
        None
    };

    if args.write_dat {
        let dat = base.with_extension("dat");
        let sections = ccx_io::section_prints_from_model(writer_model);
        ccx_io::write_dat_with_all(
            &dat,
            writer_model,
            &output.steps,
            &modal_sets,
            &harmonic_sets,
            &sections,
            &contact_sets,
            &contact_requests,
            &ccx_io::DatOptions::default(),
        )
        .with_context(|| format!("failed to write '{}'", dat.display()))?;
        local_transform_dat_blocks(&dat, writer_model)
            .with_context(|| format!("failed to rotate local output in '{}'", dat.display()))?;
        append_energy_dat(&dat, writer_model, &output)
            .with_context(|| format!("failed to append energies to '{}'", dat.display()))?;
        append_state_variables_dat(&dat, writer_model, &output)
            .with_context(|| format!("failed to append state variables to '{}'", dat.display()))?;
        expand_user_element_displacements_dat(&dat, writer_model, &output).with_context(|| {
            format!(
                "failed to write user-element displacements to '{}'",
                dat.display()
            )
        })?;
        append_sensitivity_dat(&dat, &output)
            .with_context(|| format!("failed to append sensitivities to '{}'", dat.display()))?;
        rewrite_totals_only(&dat, &deck)
            .with_context(|| format!("failed to rewrite totals in '{}'", dat.display()))?;
        if !args.quiet {
            println!("Wrote {}", dat.display());
        }
    }
    if args.write_frd {
        let frd = base.with_extension("frd");
        if let Some((expanded_model, expanded_job)) = &expanded_frd
            && expanded_job.modes.is_empty()
            && expanded_job.harmonic.is_empty()
        {
            let (_, expanded_contact, _) = contact_outputs(expanded_model, expanded_job);
            let mut expanded_cfd = cfd_outputs(expanded_job);
            merge_state_extra(&mut expanded_cfd, expanded_model, expanded_job);
            ccx_io::write_frd_expanded_with_outputs(
                &frd,
                expanded_model,
                &expanded_job.steps,
                &ccx_io::FrdOptions::default(),
                &expanded_contact,
                &expanded_cfd,
            )
        } else {
            let (frd_model, frd_job) = match &deactivated_frd {
                Some((filtered_model, filtered_job)) => (filtered_model, filtered_job),
                None => (writer_model, &output),
            };
            let mut cfd_extra = cfd_outputs(frd_job);
            merge_state_extra(&mut cfd_extra, frd_model, frd_job);
            if let Some(expanded) = &initial_expanded {
                merge_expanded_error_extra(
                    &mut cfd_extra,
                    model.nodes.len(),
                    expanded,
                    initial_raw.as_ref().expect("initial solution"),
                );
            }
            ccx_io::write_frd_with_harmonics(
                &frd,
                frd_model,
                &frd_job.steps,
                &modal_sets,
                &harmonic_sets,
                &ccx_io::FrdOptions::default(),
                &contact_frd,
                &cfd_extra,
            )
        }
        .with_context(|| format!("failed to write '{}'", frd.display()))?;
        if expanded_frd.is_none() {
            append_sensitivity_frd(&frd, writer_model, &output).with_context(|| {
                format!("failed to append sensitivities to '{}'", frd.display())
            })?;
        }
        if !args.quiet {
            println!("Wrote {}", frd.display());
        }
    }

    // `.sta`/`.cvg`: CalculiX creates both in `openfile.f` and fills `.sta`
    // from `writesta.f` for every converged increment.  The port writes them
    // for procedures that advance in time and for nonlinear static steps
    // (NLGEOM, plasticity, thermal expansion, initial stress), whose Newton
    // history goes to `.cvg`.
    let nonlinear_static = model
        .steps
        .iter()
        .any(|step| ccx_solver::requires_nonlinear(&model, step));
    if nonlinear_static
        || model
            .steps
            .iter()
            .any(|step| step.procedure != ccx_model::Procedure::Static)
    {
        write_secondary_files(&base, &model, &output, args.quiet)?;
    }
    if !args.quiet {
        println!("Job finished");
    }
    Ok(())
}

fn solve_job(
    model: &ccx_model::Model,
    fluid_deck: &Option<ccx_solver::FluidDeck>,
    hints: &ccx_solver::DeckExtras,
    resume: Option<&ccx_solver::restart::ResumeState>,
    expand_1d2d: bool,
    explicit_min: Option<f64>,
    explicit_max: Option<f64>,
) -> Result<(Option<ccx_expand::ExpandedModel>, ccx_solver::JobResults)> {
    let opts = ccx_solver::SolveOptions {
        expand_1d2d,
        explicit_min_increment: explicit_min,
        explicit_max_increment: explicit_max,
        ..ccx_solver::SolveOptions::default()
    };
    match resume {
        Some(state) => Ok((
            None,
            ccx_solver::solve_procedures_from_restart(
                model,
                &opts,
                fluid_deck.as_ref(),
                hints,
                state,
            )
            .context("solution failed")?,
        )),
        None => ccx_solver::solve_procedures_with_extras_expanded(
            model,
            &opts,
            fluid_deck.as_ref(),
            hints,
        )
        .context("solution failed"),
    }
}

/// Offset the step-indexed controls of `deck_hints` by stored restart steps.
fn shift_extras(extras: &mut ccx_solver::DeckExtras, offset: usize) {
    if offset == 0 {
        return;
    }
    for entry in &mut extras.fixed {
        entry.step += offset;
    }
    let mut schedules = vec![None; offset];
    schedules.append(&mut extras.static_schedule);
    extras.static_schedule = schedules;
    let mut heat = vec![ccx_solver::HeatStepOptions::default(); offset];
    heat.append(&mut extras.heat);
    extras.heat = heat;
    let mut steady = vec![None; offset];
    steady.append(&mut extras.steady_state);
    extras.steady_state = steady;
    let mut sensitivity = vec![None; offset];
    sensitivity.append(&mut extras.sensitivity);
    extras.sensitivity = sensitivity;
}

/// Fortran `e14.7`/`e16.7` in normalized `0.dddddddE±ee` form.
fn fortran_e(value: f64, width: usize) -> String {
    let text = if value == 0.0 || !value.is_finite() {
        "0.0000000E+00".to_string()
    } else {
        let formatted = format!("{value:.7E}");
        let (mantissa, exponent) = formatted.split_once('E').unwrap_or(("0.0000000", "0"));
        let exponent: i32 = exponent.parse().unwrap_or(0);
        let negative = mantissa.starts_with('-');
        let digits: String = mantissa.chars().filter(|ch| ch.is_ascii_digit()).collect();
        let fraction: String = digits.chars().take(7).collect();
        let sign = if negative { "-" } else { "" };
        let exp_sign = if exponent + 1 < 0 { '-' } else { '+' };
        format!("{sign}0.{fraction}E{exp_sign}{:02}", (exponent + 1).abs())
    };
    format!("{text:>width$}")
}

/// `0.dddddddE±ee` of a Fortran `e14.7` time field.
fn dat_time(value: f64) -> String {
    fortran_e(value, 14)
}

/// Rotate nodal vector output to the local `*TRANSFORM` frames.
///
/// `printoutnode.f` prints displacements, velocities and forces in the local
/// frame of a transformed node unless the request carries `GLOBAL=YES`.
/// `StepResult` stores global vectors, so the `.dat` blocks of a step whose
/// `*NODE PRINT` request is local are rotated here.
fn local_transform_dat_blocks(
    path: &std::path::Path,
    model: &ccx_model::Model,
) -> std::io::Result<()> {
    if model.transforms.is_empty() {
        return Ok(());
    }
    let transforms = ccx_solver::transform::node_transforms(model);
    let mut node_index = std::collections::BTreeMap::new();
    for (index, node) in model.nodes.iter().enumerate() {
        node_index.insert(node.id, index);
    }
    let text = std::fs::read_to_string(path)?;
    let lines: Vec<String> = text.lines().map(ToString::to_string).collect();
    let mut out = Vec::with_capacity(lines.len());
    let mut step = 0usize;
    let mut local_vectors = false;
    let mut changed = false;
    for line in lines {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("S T E P") {
            step = rest.trim().parse::<usize>().unwrap_or(step + 1);
        }
        if trimmed.starts_with("displacements (vx,vy,vz) for set ")
            || trimmed.starts_with("velocities (vx,vy,vz) for set ")
            || trimmed.starts_with("forces (fx,fy,fz) for set ")
        {
            local_vectors = model
                .steps
                .get(step.saturating_sub(1))
                .is_some_and(|step| step.output.node_print.iter().any(|request| !request.global));
            out.push(line);
            continue;
        }
        if local_vectors {
            let mut fields = trimmed.split_whitespace();
            let id = fields.next().and_then(|value| value.parse::<i32>().ok());
            let values: Vec<f64> = fields
                .take(3)
                .filter_map(|value| value.parse::<f64>().ok())
                .collect();
            if let (Some(id), 3) = (id, values.len())
                && let Some(&index) = node_index.get(&id)
                && let Some(transform_index) = transforms.get(index).copied().flatten()
                && let Some(axes) =
                    ccx_solver::transform::axes_at(model, &model.transforms[transform_index], index)
            {
                let mut local = [0.0; 3];
                for (component, value) in local.iter_mut().enumerate() {
                    *value = axes[0][component] * values[0]
                        + axes[1][component] * values[1]
                        + axes[2][component] * values[2];
                }
                let mut rewritten = format!("{id:>10}");
                for value in local {
                    rewritten.push(' ');
                    rewritten.push_str(&ccx_io::format_e12(value));
                }
                out.push(rewritten);
                changed = true;
                continue;
            }
        }
        out.push(line);
    }
    if !changed {
        return Ok(());
    }
    let mut output = out.join("\n");
    output.push('\n');
    std::fs::write(path, output)
}

/// Contact spring energy of a contact snapshot (`CELS` of
/// `../src/printoutelem.f`, `../src/springforc_n2f.f`).
fn contact_spring_energies(
    model: &ccx_model::Model,
    snapshot: &ccx_solver::ContactSnapshot,
) -> Vec<(usize, f64)> {
    use std::collections::BTreeMap;
    let pi = std::f64::consts::PI;
    let explicit = model
        .steps
        .get(snapshot.step)
        .and_then(|step| step.dynamic.as_ref())
        .is_some_and(|dynamic| dynamic.explicit);
    let mut values: BTreeMap<usize, f64> = BTreeMap::new();
    for pair_snapshot in &snapshot.pairs {
        let Some(pair) = model.contact_pairs.iter().find(|pair| {
            pair.slave_surface
                .eq_ignore_ascii_case(&pair_snapshot.slave)
                && pair
                    .master_surface
                    .eq_ignore_ascii_case(&pair_snapshot.master)
        }) else {
            continue;
        };
        let Some(interaction) = model.interaction(&pair.interaction) else {
            continue;
        };
        let Some(behavior) = interaction.surface_behavior.as_ref() else {
            continue;
        };
        let tables = model.index();
        let young = model
            .elements
            .iter()
            .enumerate()
            .find_map(|(index, _)| {
                let material = model.materials.get(tables.material_of(index)?)?;
                material.elastic.as_ref().map(|elastic| elastic.young)
            })
            .unwrap_or(1.0);
        let k = behavior
            .k
            .filter(|value| *value > 0.0)
            .unwrap_or(50.0 * young);
        let tension = behavior.tension.filter(|value| *value > 0.0).unwrap_or(0.0);
        let eps = if k > 0.0 && tension > 0.0 {
            tension * pi / k
        } else {
            0.0
        };
        let stick = interaction
            .friction
            .as_ref()
            .map(|friction| friction.stick_slope.unwrap_or(0.5 * young))
            .unwrap_or(k);
        for node in &pair_snapshot.output.nodes {
            let area = node.area;
            if !(area.is_finite() && area > 0.0) {
                continue;
            }
            let clear = node.open;
            let normal_energy = if eps > 0.0 {
                if explicit {
                    if clear <= 0.0 {
                        let theta = (-clear / eps).atan();
                        k * area
                            * (clear * clear / 4.0
                                + (0.5 * theta * clear * clear
                                    + 0.5 * (eps * clear + theta * eps * eps))
                                    / pi)
                    } else {
                        0.0
                    }
                } else {
                    let factor = 0.5 + (-clear / eps).atan() / pi;
                    area * k * clear * clear * factor / 2.0
                }
            } else {
                0.5 * node.pressure * area * clear.abs()
            };
            let shear =
                area * (node.shear[0] * node.shear[0] + node.shear[1] * node.shear[1]).sqrt();
            let kt = stick * area;
            let shear_energy = if kt > 0.0 {
                0.5 * shear * shear / kt
            } else {
                0.0
            };
            if let Some(record) = model.nodes.get(node.node) {
                *values.entry(record.id as usize).or_insert(0.0) += normal_energy + shear_energy;
            }
        }
    }
    values.into_iter().collect()
}

/// Insert the `.dat` element energy totals (`ELSE`, `ELKE`) and the contact
/// spring energy block (`CELS`) that `ccx-io` does not write yet.  The
/// existing `ENER` integration-point block gives the step, increment and time
/// of each printed result.
fn append_energy_dat(
    path: &std::path::Path,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> std::io::Result<()> {
    let text = std::fs::read_to_string(path)?;
    if text.is_empty() {
        return Ok(());
    }
    let lines: Vec<String> = text.lines().map(ToString::to_string).collect();
    let mut out: Vec<String> = Vec::with_capacity(lines.len());
    let mut changed = false;
    let mut step = 0usize;
    let mut increment = 0usize;
    for line in lines {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("S T E P") {
            step = rest.trim().parse::<usize>().unwrap_or(step + 1);
        }
        if let Some(rest) = trimmed.strip_prefix("INCREMENT") {
            increment = rest.trim().parse::<usize>().unwrap_or(increment);
        }
        if let Some(rest) =
            line.strip_prefix(" internal energy density (elem, integ.pnt.,energy) for set ")
            && let Some((set_name, time_text)) = rest.split_once(" and time ")
        {
            let set_name = set_name.trim().to_string();
            let result = job.steps.iter().find(|result| {
                result.step + 1 == step
                    && result.increment == increment
                    && (dat_time(result.time).trim() == time_text.trim()
                        || (result.time - parse_fortran_time(time_text)).abs()
                            <= 1.0e-12 * result.time.abs().max(1.0))
            });
            let step_requests = model
                .steps
                .get(step.saturating_sub(1))
                .map(|step| step.output.el_print.as_slice())
                .unwrap_or(&[]);
            let has_else = step_requests.iter().any(|request| {
                request.frequency != 0
                    && request.has("ELSE")
                    && request
                        .element_set_name
                        .as_deref()
                        .is_none_or(|name| name.eq_ignore_ascii_case(&set_name))
            });
            let has_elke = step_requests.iter().any(|request| {
                request.frequency != 0
                    && request.has("ELKE")
                    && request
                        .element_set_name
                        .as_deref()
                        .is_none_or(|name| name.eq_ignore_ascii_case(&set_name))
            });
            if let Some(result) = result
                && (has_else || has_elke)
            {
                let energies = ccx_solver::element_energy_output(model, result);
                let time = dat_time(result.time);
                changed |= has_else || has_elke;
                if has_else {
                    out.push(format!(
                        " internal energy (element, energy) for set {set_name} and time {time}"
                    ));
                    out.push(String::new());
                    for (index, internal, _) in &energies {
                        if let Some(element) = model.elements.get(*index) {
                            out.push(format!(
                                "{:>10}  {}",
                                element.id,
                                ccx_io::format_e12(*internal)
                            ));
                        }
                    }
                    out.push(String::new());
                }
                if has_elke {
                    out.push(format!(
                        " kinetic energy (elem, energy) for set {set_name} and time {time}"
                    ));
                    out.push(String::new());
                    for (index, _, kinetic) in &energies {
                        if let Some(element) = model.elements.get(*index) {
                            out.push(format!(
                                "{:>10}  {}",
                                element.id,
                                ccx_io::format_e12(*kinetic)
                            ));
                        }
                    }
                    out.push(String::new());
                }
            }
            // Copy the existing ENER header and its data lines, then append
            // the CELS block of the same increment.
            out.push(line);
            continue;
        }
        // After an ENER data block, insert CELS: detect the next banner or
        // end-of-file below via a second pass is simpler; handle it when the
        // last data line of the block has been copied.
        out.push(line);
    }
    // Append CELS after the last ENER block of each printed increment.
    // Locate the end of the final data block by scanning the produced lines.
    let has_cels = model.steps.iter().any(|step| {
        step.contact_print
            .iter()
            .any(|request| request.has("CELS") && request.frequency != 0)
    });
    if has_cels {
        // Find each ENER block and insert CELS after its data rows.
        let mut insertions: Vec<(usize, Vec<String>)> = Vec::new();
        let mut i = 0usize;
        let mut step = 0usize;
        let mut increment = 0usize;
        while i < out.len() {
            let trimmed = out[i].trim();
            if let Some(rest) = trimmed.strip_prefix("S T E P") {
                step = rest.trim().parse::<usize>().unwrap_or(step + 1);
            }
            if let Some(rest) = trimmed.strip_prefix("INCREMENT") {
                increment = rest.trim().parse::<usize>().unwrap_or(increment);
            }
            if out[i].starts_with(" internal energy density (elem, integ.pnt.,energy) for set ") {
                let mut end = i + 1;
                while end < out.len() {
                    let current = out[end].trim();
                    if current.is_empty()
                        || current
                            .chars()
                            .next()
                            .is_some_and(|c| c.is_ascii_digit() || c == '-')
                    {
                        end += 1;
                    } else {
                        break;
                    }
                }
                // consume trailing blank lines, then put one blank before CELS
                let data_end = end;
                if let Some(snapshot) = job
                    .contact
                    .iter()
                    .find(|snapshot| snapshot.step + 1 == step && snapshot.increment == increment)
                {
                    let energies = contact_spring_energies(model, snapshot);
                    if !energies.is_empty() {
                        changed = true;
                        let mut block = vec![String::new()];
                        block.push(format!(
                            " contact spring energy (slave node,energy) for all contact elements and time {}",
                            dat_time(snapshot.time)
                        ));
                        block.push(String::new());
                        for (node, energy) in energies {
                            block.push(format!("{:>10}  {}", node, ccx_io::format_e12(energy)));
                        }
                        block.push(String::new());
                        insertions.push((data_end, block));
                    }
                }
                i = data_end;
                continue;
            }
            i += 1;
        }
        for (position, block) in insertions.into_iter().rev() {
            let mut index = position;
            while index > 0 && out[index - 1].trim().is_empty() {
                index -= 1;
            }
            // Keep the existing blank line before the next banner/end: insert
            // after the data lines but before that blank line.
            let mut block = block;
            block.pop(); // trailing blank handled by existing file newline
            out.splice(index..index, block);
        }
    }
    if !changed {
        return Ok(());
    }
    let mut output = out.join("\n");
    output.push('\n');
    std::fs::write(path, output)
}

fn parse_fortran_time(text: &str) -> f64 {
    text.trim()
        .replace('D', "E")
        .replace('d', "e")
        .parse()
        .unwrap_or(f64::NAN)
}

/// Copy the previous step's output requests into steps that define none.
///
/// Returns the original model when every step already carries its requests.
fn inherit_output_requests(model: &ccx_model::Model) -> std::borrow::Cow<'_, ccx_model::Model> {
    let mut needed = false;
    for index in 1..model.steps.len() {
        let step = &model.steps[index];
        let previous = &model.steps[index - 1];
        needed |= (step.output.node_print.is_empty() && !previous.output.node_print.is_empty())
            || (step.output.el_print.is_empty() && !previous.output.el_print.is_empty())
            || (step.output.node_file.is_empty() && !previous.output.node_file.is_empty())
            || (step.output.el_file.is_empty() && !previous.output.el_file.is_empty());
    }
    if !needed {
        return std::borrow::Cow::Borrowed(model);
    }
    let mut model = model.clone();
    for index in 1..model.steps.len() {
        let (before, rest) = model.steps.split_at_mut(index);
        let previous = &before[index - 1].output;
        let step = &mut rest[0];
        for (target, source) in [
            (&mut step.output.node_print, &previous.node_print),
            (&mut step.output.el_print, &previous.el_print),
            (&mut step.output.node_file, &previous.node_file),
            (&mut step.output.el_file, &previous.el_file),
        ] {
            if target.is_empty() {
                *target = source.clone();
            }
        }
    }
    std::borrow::Cow::Owned(model)
}

/// Rewrite the `*NODE PRINT, U` blocks of a model made only of native user
/// elements (`US3`/`U1`) to the source's six-dof layout.
///
/// `printoutnode.f` writes `mi(2)` components per node, which is 6 when the
/// mesh has rotational dofs; `ccx-io` has no rotation field in
/// `NodalResults`, so [`ccx_solver`] carries them in `velocities` for these
/// static user-element models (see `solve_step_with_beam`).
fn expand_user_element_displacements_dat(
    path: &std::path::Path,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> std::io::Result<()> {
    let all_user = !model.elements.is_empty()
        && model
            .elements
            .iter()
            .all(|element| ccx_fem::is_us3(&element.etype) || ccx_fem::is_u1(&element.etype));
    if !all_user {
        return Ok(());
    }
    let mut node_index = std::collections::BTreeMap::new();
    for (index, node) in model.nodes.iter().enumerate() {
        node_index.insert(node.id, index);
    }
    let text = std::fs::read_to_string(path)?;
    if text.is_empty() {
        return Ok(());
    }
    let lines: Vec<String> = text.lines().map(ToString::to_string).collect();
    let mut out = Vec::with_capacity(lines.len());
    let mut step = 0usize;
    let mut increment = 0usize;
    let mut current: Option<&ccx_model::StepResult> = None;
    for line in lines {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("S T E P") {
            step = rest.trim().parse::<usize>().unwrap_or(step + 1);
        }
        if let Some(rest) = trimmed.strip_prefix("INCREMENT") {
            increment = rest.trim().parse::<usize>().unwrap_or(increment);
        }
        if let Some(rest) = line.strip_prefix(" displacements (vx,vy,vz) for set ") {
            out.push(format!(" displacements (v(i),i=1..ndof) for set {rest}"));
            current = job
                .steps
                .iter()
                .find(|result| result.step + 1 == step && result.increment == increment);
            continue;
        }
        if let Some(result) = current {
            if trimmed.is_empty() {
                out.push(line);
                continue;
            }
            if let Ok(id) = trimmed
                .split_whitespace()
                .next()
                .unwrap_or_default()
                .parse::<i32>()
            {
                let index = node_index.get(&id).copied();
                let translation = index
                    .and_then(|index| result.nodal.displacements.get(index))
                    .copied()
                    .unwrap_or([0.0; 3]);
                let rotation = index
                    .and_then(|index| result.nodal.velocities.get(index))
                    .copied()
                    .unwrap_or([0.0; 3]);
                let mut rewritten = format!("{id:>10}");
                for value in translation.iter().chain(rotation.iter()) {
                    rewritten.push(' ');
                    rewritten.push_str(&ccx_io::format_e12(*value));
                }
                out.push(rewritten);
                continue;
            }
            current = None;
        }
        out.push(line);
    }
    let mut output = out.join("\n");
    output.push('\n');
    std::fs::write(path, output)
}

/// Insert the `CEEQ`/`DUCT` integration-point blocks that `ccx-io` does not
/// write in this wave (`../src/printoutelem.f`: `equivalent plastic strain`
/// and `ductile damage initiation`).
///
/// The blocks belong to the increment in which the element request was
/// printed, so they are inserted before the next `INCREMENT`/`STEP` banner
/// rather than appended at the end of the file.
fn append_state_variables_dat(
    path: &std::path::Path,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> std::io::Result<()> {
    if job.state_variables.is_empty() {
        return Ok(());
    }
    let text = std::fs::read_to_string(path)?;
    let mut lines: Vec<String> = text.lines().map(ToString::to_string).collect();
    // Increment ranges: (step, increment, start, end) with 0-based step.
    let mut ranges = Vec::new();
    let mut step = None;
    let mut current: Option<(usize, usize, usize)> = None;
    for (index, line) in lines.iter().enumerate() {
        if let Some(position) = line.find("S T E P") {
            let number = line[position + "S T E P".len()..]
                .trim()
                .parse::<usize>()
                .ok()
                .map(|value| value.saturating_sub(1));
            if let Some((s, inc, start)) = current.take() {
                ranges.push((s, inc, start, index));
            }
            step = number;
            continue;
        }
        if let Some(position) = line.find("INCREMENT") {
            let number = line[position + "INCREMENT".len()..]
                .trim()
                .parse::<usize>()
                .ok();
            if let (Some(s), Some(inc)) = (step, number) {
                if let Some((old_s, old_inc, start)) = current.take() {
                    ranges.push((old_s, old_inc, start, index));
                }
                current = Some((s, inc, index));
            }
        }
    }
    if let Some((s, inc, start)) = current {
        ranges.push((s, inc, start, lines.len()));
    }

    // Build the insertion for every increment that requests CEEQ/DUCT.
    let mut insertions: Vec<(usize, usize, Vec<String>)> = Vec::new();
    for &(s, inc, start, end) in &ranges {
        let Some(result) = job
            .steps
            .iter()
            .find(|result| result.step == s && result.increment == inc)
        else {
            continue;
        };
        let Some(step) = model.steps.get(s) else {
            continue;
        };
        let mut blocks = Vec::new();
        for request in &step.output.el_print {
            let set_name = request
                .element_set_name
                .clone()
                .unwrap_or_else(|| "EALL".to_string());
            let has_ceeq = request
                .keys
                .iter()
                .any(|key| key.eq_ignore_ascii_case("CEEQ") || key.eq_ignore_ascii_case("PE"));
            let has_duct = request
                .keys
                .iter()
                .any(|key| key.eq_ignore_ascii_case("DUCT"));
            let rows: Vec<&ccx_solver::StateVariableSnapshot> = job
                .state_variables
                .iter()
                .filter(|row| row.step == s && row.increment == result.increment)
                .filter(|row| {
                    request
                        .element_set
                        .as_ref()
                        .is_none_or(|set| set.contains(&row.element))
                })
                .collect();
            if has_ceeq {
                blocks.push(format!(
                    " equivalent plastic strain (elem, integ.pnt.,pe)for set {} and time {}",
                    set_name,
                    dat_time(result.time)
                ));
                blocks.push(String::new());
                for row in &rows {
                    blocks.push(format!(
                        "{:>10}{:>4}  {}",
                        row.element + 1,
                        row.integration_point + 1,
                        ccx_io::format_e12(row.equivalent_plastic_strain).trim_start()
                    ));
                }
                blocks.push(String::new());
            }
            if has_duct {
                blocks.push(format!(
                    " ductile damage initiation (elem, integ.pnt.,x,y,z) for set {} and time {}",
                    set_name,
                    dat_time(result.time)
                ));
                blocks.push(String::new());
                for row in &rows {
                    blocks.push(format!(
                        "{:>10}{:>4}  {}",
                        row.element + 1,
                        row.integration_point + 1,
                        ccx_io::format_e12(row.damage).trim_start()
                    ));
                }
                blocks.push(String::new());
            }
        }
        if !blocks.is_empty() {
            // The reference `dat` leaves two blank lines between the
            // `INCREMENT` banner and the first `DUCT`/`CEEQ` block.
            blocks.insert(0, String::new());
            blocks.insert(0, String::new());
            insertions.push((start, end, blocks));
        }
    }
    if insertions.is_empty() {
        return Ok(());
    }
    for (_, end, blocks) in insertions.into_iter().rev() {
        let mut content_end = end;
        while content_end > 0 && lines[content_end - 1].trim().is_empty() {
            content_end -= 1;
        }
        if content_end < end {
            lines.drain(content_end..end);
        }
        lines.splice(content_end..content_end, blocks);
    }
    let mut output = lines.join("\n");
    // `printoutint.f` ends the last `DUCT` block with the final data line;
    // the reference `.dat` has no trailing blank line.
    while output.ends_with('\n') {
        output.pop();
    }
    output.push('\n');
    std::fs::write(path, output)
}

/// Append the `writeobj.f` response table of every `*SENSITIVITY` step.
fn append_sensitivity_dat(
    path: &std::path::Path,
    job: &ccx_solver::JobResults,
) -> std::io::Result<()> {
    use std::io::Write;
    if job.sensitivity.is_empty() {
        return Ok(());
    }
    let mut file = std::fs::OpenOptions::new().append(true).open(path)?;
    for result in &job.sensitivity {
        write!(
            file,
            "\n                        S T E P {:>7}\n\n\n",
            result.step + 1
        )?;
        if result.orientation {
            writeln!(file, "     D E S I G N   V A R I A B L E S")?;
            writeln!(file)?;
            writeln!(
                file,
                "VARIABLE ORIENTATION                                                              ROTATION VECTOR"
            )?;
            writeln!(file)?;
            for (index, variable) in result.orientation_variables.iter().enumerate() {
                writeln!(
                    file,
                    "{:>5}    {:<81}{:<5}",
                    index + 1,
                    variable.orientation,
                    variable.label
                )?;
            }
            continue;
        }
        let banner = "#".repeat(110);
        writeln!(file, "   {banner}")?;
        writeln!(
            file,
            "   D E S I G N   R E S P O N S E   I N F O R M A T I O N"
        )?;
        writeln!(file)?;
        writeln!(
            file,
            "   {:<16}{:>14}   {:>16}   {:<60}",
            "FUNCTION", "FUNCTION VALUE", "LENGTH GRADIENT", "NAME"
        )?;
        writeln!(file, "   {banner}")?;
        writeln!(file)?;
        for response in &result.responses {
            writeln!(
                file,
                "   {:<16}{}   {}   {:<80}",
                response.kind,
                fortran_e(response.value, 14),
                fortran_e(response.gradient_length, 16),
                response.name
            )?;
        }
    }
    Ok(())
}

/// `%12.5E` of a single precision value (the FRD writer's format).
fn frd_value(value: f64) -> String {
    let value = f64::from(value as f32);
    if !value.is_finite() {
        return format!("{value:>12}");
    }
    let s = format!("{:.5e}", value.abs());
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return format!("{value:>12}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let sign = if value.is_sign_negative() { "-" } else { "" };
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let body = format!("{sign}{mantissa}E{exp_sign}{:02}", exponent.abs());
    if body.len() >= 12 {
        body
    } else {
        format!("{body:>12}")
    }
}

/// Insert the `frd_sen.c` `SEN*` blocks before the closing ` 9999` line.
fn append_sensitivity_frd(
    path: &std::path::Path,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> std::io::Result<()> {
    if job.sensitivity.is_empty() {
        return Ok(());
    }
    let mut text = std::fs::read_to_string(path)?;
    let mut blocks = String::new();
    for result in &job.sensitivity {
        if result.orientation {
            let need_disp = result.responses.iter().any(|response| {
                matches!(
                    response.kind.as_str(),
                    "ALL-DISP" | "X-DISP" | "Y-DISP" | "Z-DISP" | "GREEN" | "EIGENFREQUENCY"
                )
            });
            let need_stress = result.responses.iter().any(|response| {
                matches!(
                    response.kind.as_str(),
                    "MISESSTRESS" | "PS1STRESS" | "PS3STRESS"
                )
            });
            let mut counter = 0usize;
            let istep = result.step + 1;
            let mut push_block = |code: String,
                                  label: &str,
                                  fields: usize,
                                  values: &[Vec<f64>],
                                  blocks: &mut String| {
                counter += 1;
                let pstep = counter;
                blocks.push_str(&format!(
                    "    1PSTEP              {:>12}{:>12}{:>12}          \n",
                    pstep, 1, istep
                ));
                blocks.push_str(&format!(
                    "  100CL{:>5} 0.00000E+00{:>12}            {:>10}  {:>3}       {:>5}\n",
                    101 + pstep,
                    model.nodes.len(),
                    3,
                    pstep + 1,
                    1
                ));
                blocks.push_str(&format!(" -4  {:<6}{:<2}    4    1\n", code, label));
                if fields == 3 {
                    blocks.push_str(&format!(" -5  dD1d{}      1    2    1    0\n", label));
                    blocks.push_str(&format!(" -5  dD2d{}      1    2    1    0\n", label));
                    blocks.push_str(&format!(" -5  dD3d{}      1    2    1    0\n", label));
                    blocks.push_str(" -5  ALL         1    2    0    0    1ALL\n");
                } else {
                    let components = [
                        ("SXX", 1, 1),
                        ("SYY", 2, 2),
                        ("SZZ", 3, 3),
                        ("SXY", 1, 2),
                        ("SYZ", 2, 3),
                        ("SZX", 3, 1),
                    ];
                    for (name, i, j) in components {
                        blocks.push_str(&format!(
                            " -5  d{}d{}     1    4    {}    {}\n",
                            name, label, i, j
                        ));
                    }
                }
                for (node, record) in model.nodes.iter().enumerate() {
                    blocks.push_str(&format!(" -1{:>10}", record.id));
                    for component in 0..fields {
                        blocks.push_str(&frd_value(
                            values
                                .get(node)
                                .and_then(|row| row.get(component))
                                .copied()
                                .unwrap_or(0.0),
                        ));
                    }
                    blocks.push('\n');
                }
                blocks.push_str(" -3\n");
            };
            if need_disp {
                for variable in &result.orientation_variables {
                    let code = format!(
                        "D{}",
                        variable.orientation.chars().take(5).collect::<String>()
                    );
                    let values: Vec<Vec<f64>> = variable
                        .displacement
                        .iter()
                        .map(|values| values.to_vec())
                        .collect();
                    push_block(code, &variable.label, 3, &values, &mut blocks);
                }
            }
            if need_stress {
                for variable in &result.orientation_variables {
                    let code = format!(
                        "S{}",
                        variable.orientation.chars().take(5).collect::<String>()
                    );
                    let values: Vec<Vec<f64>> = variable
                        .stress
                        .iter()
                        .map(|values| values.to_vec())
                        .collect();
                    push_block(code, &variable.label, 6, &values, &mut blocks);
                }
            }
            continue;
        }
        // `frd_sen.c` writes the design normals before the sensitivities
        // (`normalsonsurface_se.f`) when `*NODE FILE` requests `SEN`.
        blocks.push_str("    1PSTEP                         0           1           0          \n");
        blocks.push_str(
            "  100CL  100 0.00000E+00           0                     0    1           1\n",
        );
        blocks.push_str(" -4  NORM        4    1\n");
        blocks.push_str(" -5  NORMX       1    2    1    0\n");
        blocks.push_str(" -5  NORMY       1    2    2    0\n");
        blocks.push_str(" -5  NORMZ       1    2    3    0\n");
        blocks.push_str(" -5  ALL         1    2    0    0    1ALL\n");
        for (node, record) in model.nodes.iter().enumerate() {
            let normal = result.normals.get(node).copied().unwrap_or([0.0; 3]);
            blocks.push_str(&format!(
                " -1{:>10}{}{}{}\n",
                record.id,
                frd_value(normal[0]),
                frd_value(normal[1]),
                frd_value(normal[2])
            ));
        }
        blocks.push_str(" -3\n");
        for response in &result.responses {
            let block = match response.kind.as_str() {
                "STRAINENERGY" => "SENENER",
                "MASS" => "SENMASS",
                "ALL-DISP" => "SENDISA",
                "X-DISP" => "SENDISX",
                "Y-DISP" => "SENDISY",
                "Z-DISP" => "SENDISZ",
                "MISESSTRESS" => "SENMISE",
                "PS1STRESS" => "SENPS1",
                "PS3STRESS" => "SENPS3",
                "EIGENFREQUENCY" => "SENFREQ",
                _ => continue,
            };
            blocks.push_str(
                "    1PSTEP                         0           1           0          \n",
            );
            blocks.push_str(
                "  100CL  100 0.00000E+00           0                     0    1           1\n",
            );
            blocks.push_str(&format!(" -4  {block:<10}2    1\n"));
            blocks.push_str(" -5  DFDN        1    1    1    0\n");
            blocks.push_str(" -5  DFDNFIL     1    1    2    0\n");
            for (node, record) in model.nodes.iter().enumerate() {
                let raw = response.raw.get(node).copied().unwrap_or(0.0);
                let normalized = response.normalized.get(node).copied().unwrap_or(0.0);
                blocks.push_str(&format!(
                    " -1{:>10}{}{}\n",
                    record.id,
                    frd_value(raw),
                    frd_value(normalized)
                ));
            }
            blocks.push_str(" -3\n");
        }
    }
    if let Some(position) = text.rfind(" 9999") {
        text.insert_str(position, &blocks);
    } else {
        text.push_str(&blocks);
    }
    std::fs::write(path, text)
}

/// Node sets requested with `TOTALS=ONLY` in the raw deck.
fn totals_only_sets(path: &std::path::Path) -> Vec<String> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let mut sets = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        let Some(rest) = trimmed.strip_prefix('*') else {
            continue;
        };
        let upper = rest.to_ascii_uppercase();
        if !upper.starts_with("NODE PRINT") {
            continue;
        }
        let totals_only = upper
            .split(',')
            .skip(1)
            .any(|parameter| parameter.trim() == "TOTALS=ONLY");
        if totals_only && let Some(name) = block_parameter(&upper, "NSET") {
            sets.push(name);
        }
    }
    sets
}

/// Replace `TOTALS=ONLY` per-node force blocks with the integrated block.
///
/// `ccx-io` represents only `TOTALS=YES` (per-node rows *plus* the sum);
/// `TOTALS=ONLY` (`../src/nodeprints.f`) must suppress the rows.  The
/// replacement is a pure text rewrite of the already written `.dat` block.
fn rewrite_totals_only(path: &std::path::Path, deck: &std::path::Path) -> std::io::Result<()> {
    let sets = totals_only_sets(deck);
    if sets.is_empty() {
        return Ok(());
    }
    let text = std::fs::read_to_string(path)?;
    let lines: Vec<&str> = text.lines().collect();
    let mut out = String::with_capacity(text.len());
    let mut index = 0;
    while index < lines.len() {
        let line = lines[index];
        let mut replaced = false;
        for set in &sets {
            let marker = format!(" forces (fx,fy,fz) for set {set} and time ");
            if let Some(position) = line.find(&marker) {
                let time = line[position + marker.len()..].trim();
                index += 1;
                while index < lines.len() && lines[index].trim().is_empty() {
                    index += 1;
                }
                let mut total = [0.0f64; 3];
                while index < lines.len() && !lines[index].trim().is_empty() {
                    let fields: Vec<&str> = lines[index].split_whitespace().collect();
                    if fields.len() >= 4 {
                        for (sum, field) in total.iter_mut().zip(&fields[1..4]) {
                            *sum += field.parse::<f64>().unwrap_or(0.0);
                        }
                    }
                    index += 1;
                }
                while index < lines.len() && lines[index].trim().is_empty() {
                    index += 1;
                }
                out.push_str(&format!(
                    " total force (fx,fy,fz) for set {set} and time {time}\n\n      "
                ));
                for value in total {
                    out.push(' ');
                    out.push_str(&ccx_io::format_e12(value));
                }
                out.push('\n');
                out.push('\n');
                if lines
                    .get(index)
                    .is_some_and(|next| next.trim_start().starts_with("statistics"))
                {
                    out.push('\n');
                }
                replaced = true;
                break;
            }
        }
        if !replaced {
            out.push_str(line);
            out.push('\n');
            index += 1;
        }
    }
    std::fs::write(path, out)
}

/// Convert the solver contact snapshots into the `ccx-io` writer structures.
///
/// `*CONTACT PRINT`/`CF`/`CFN`/`CFS` become [`ccx_io::ContactPrintSet`]s and
/// `*CONTACT FILE` becomes one [`ccx_io::ContactFrdBlock`] per selected
/// increment (`printoutcontact.f`, `frd.c`).
fn contact_outputs(
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> (
    Vec<ccx_io::ContactPrintSet>,
    Vec<ccx_io::ContactFrdBlock>,
    Vec<ccx_io::ContactPrintRequest>,
) {
    use ccx_io::{ContactFrdBlock, ContactFrdNode, ContactPrintKind, ContactPrintRequest};

    let last_increment = |step: usize| {
        job.steps
            .iter()
            .filter(|result| result.step == step)
            .map(|result| result.increment)
            .max()
            .unwrap_or(1)
    };

    // Requests of the parsed model (`*CONTACT PRINT`) in the crate-neutral
    // form of the writer.  A request without SLAVE=/MASTER= applies to every
    // pair, so its names are filled from the solved pair.
    let mut requests = Vec::new();
    for (step_index, step) in model.steps.iter().enumerate() {
        for request in &step.contact_print {
            for key in &request.keys {
                let Some(kind) = ContactPrintKind::parse(key) else {
                    continue;
                };
                requests.push(ContactPrintRequest {
                    step: step_index,
                    slave: request.slave_surface.clone().unwrap_or_default(),
                    master: request.master_surface.clone().unwrap_or_default(),
                    kind,
                    frequency: request.frequency,
                    totals: !matches!(request.totals, ccx_model::ContactTotals::None),
                });
            }
        }
    }

    let mut print_sets = Vec::new();
    let mut frd_blocks = Vec::new();
    for snapshot in &job.contact {
        let last = last_increment(snapshot.step);
        let is_last = snapshot.increment == last;
        let mut forces = Vec::new();
        for pair in &snapshot.pairs {
            for request in &requests {
                if request.step != snapshot.step {
                    continue;
                }
                if !(request.slave.is_empty() || request.slave.eq_ignore_ascii_case(&pair.slave)) {
                    continue;
                }
                if !(request.master.is_empty() || request.master.eq_ignore_ascii_case(&pair.master))
                {
                    continue;
                }
                if request.frequency == 0
                    || !(is_last || snapshot.increment.is_multiple_of(request.frequency))
                {
                    continue;
                }
                let statistics = &pair.output;
                // `printoutcontact.f` flips the master normal before it
                // accumulates the statistics (`xn = -pmastsurf`), so the
                // writer's `normal` is the negative of the raw mean normal.
                let normal = [
                    -statistics.mean_normal[0],
                    -statistics.mean_normal[1],
                    -statistics.mean_normal[2],
                ];
                let normal_force = statistics.force[0] * normal[0]
                    + statistics.force[1] * normal[1]
                    + statistics.force[2] * normal[2];
                let force = match request.kind {
                    ContactPrintKind::All => statistics.force,
                    ContactPrintKind::Normal => [
                        normal_force * normal[0],
                        normal_force * normal[1],
                        normal_force * normal[2],
                    ],
                    ContactPrintKind::Shear => [
                        statistics.force[0] - normal_force * normal[0],
                        statistics.force[1] - normal_force * normal[1],
                        statistics.force[2] - normal_force * normal[2],
                    ],
                };
                forces.push(ccx_io::ContactForces {
                    slave_set: pair.slave.clone(),
                    master_set: pair.master.clone(),
                    time: snapshot.time,
                    kind: request.kind,
                    force,
                    moment: statistics.moment,
                    area: statistics.area,
                    center: statistics.center_of_gravity,
                    normal,
                });
            }
        }
        if !forces.is_empty() {
            print_sets.push(ccx_io::ContactPrintSet {
                step: snapshot.step,
                increment: snapshot.increment,
                forces,
            });
        }

        // `*CONTACT FILE` (`CSTRESS`/`CDIS`/...) writes the `CONTACT` FRD
        // block of the increment (`frd.c` lines 1657-1706).
        // `*CONTACT FILE` is inherited between steps until a later card
        // overrides it (`calinput.f` keeps the active output requests); use
        // the nearest step at or before this increment.
        let files = model
            .steps
            .iter()
            .take(snapshot.step + 1)
            .rev()
            .find(|step| !step.contact_file.is_empty())
            .map(|step| step.contact_file.iter().collect::<Vec<_>>())
            .unwrap_or_default();
        if files.is_empty() {
            continue;
        }
        let frequency_ok = files.iter().any(|request| {
            let frequency = request.frequency.max(1);
            let requests_contact = request.has("CSTRESS")
                || request.has("CDIS")
                || request.has("CNUM")
                || request.has("CELS")
                || request.keys.is_empty();
            requests_contact && (is_last || snapshot.increment.is_multiple_of(frequency))
        });
        if !frequency_ok {
            continue;
        }
        let mut nodes = Vec::new();
        for pair in &snapshot.pairs {
            for node in &pair.output.nodes {
                nodes.push(ContactFrdNode {
                    node: node.node,
                    values: [
                        node.open,
                        node.slip[0],
                        node.slip[1],
                        node.pressure,
                        node.shear[0],
                        node.shear[1],
                    ],
                });
            }
        }
        // `frd.c` writes the contact nodes from the reverse-ordered linked
        // list, i.e. descending node index (contact18: 14,13,10,9).
        nodes.sort_by_key(|node| std::cmp::Reverse(node.node));
        nodes.dedup_by_key(|node| node.node);
        if !nodes.is_empty() {
            frd_blocks.push(ContactFrdBlock {
                step: snapshot.step,
                increment: snapshot.increment,
                time: snapshot.time,
                nodes,
            });
        }
    }
    (print_sets, frd_blocks, requests)
}

/// Convert the solver's global-dof modes into the writer's nodal form.
fn modal_output(
    model: &ccx_model::Model,
    modes: &[ccx_solver::ModeSetResult],
) -> Vec<ccx_io::ModalSet> {
    let dofmap = ccx_solver::DofMap::build(model);
    let mut out = Vec::with_capacity(modes.len());
    for set in modes {
        let mut converted = Vec::with_capacity(set.modes.len());
        for (index, mode) in set.modes.iter().enumerate() {
            let mut displacements = vec![[0.0; 3]; model.nodes.len()];
            for (node, values) in displacements.iter_mut().enumerate() {
                for (component, value) in values.iter_mut().enumerate().take(3) {
                    if let Some(dof) = dofmap.dof(node, component) {
                        *value = mode.vector.get(dof).copied().unwrap_or(0.0);
                    }
                }
            }
            converted.push(ccx_io::ModalMode {
                eigenvalue: mode.eigenvalue,
                radians: mode.eigenvalue.max(0.0).sqrt(),
                frequency: mode.frequency_hz,
                displacements,
                participation: set.participation.get(index).copied().unwrap_or([0.0; 6]),
                effective_mass: set.effective_mass.get(index).copied().unwrap_or([0.0; 6]),
            });
        }
        out.push(ccx_io::ModalSet {
            step: set.step,
            time: set.time,
            modes: converted,
            total_effective_mass: set.total_effective_mass,
        });
    }
    out
}

/// Convert the solver's `*STEADY STATE DYNAMICS` results into the writer form.
///
/// The modal frequencies of the participation table come from the most recent
/// preceding `*FREQUENCY` step, exactly the modes used by
/// `ccx_solver::frequency::solve_steady_state_step`.
fn harmonic_output(
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
    harmonic: &[ccx_solver::frequency::SteadyStateResult],
) -> Vec<ccx_io::HarmonicSet> {
    let mut out = Vec::with_capacity(harmonic.len());
    for result in harmonic {
        let mode_frequencies: Vec<f64> = job
            .modes
            .iter()
            .rev()
            .find(|set| set.step < result.step)
            .map(|set| set.modes.iter().map(|mode| mode.frequency_hz).collect())
            .unwrap_or_default();
        let frequencies = result
            .frequencies
            .iter()
            .map(|frequency| {
                ccx_io::HarmonicFrequency::from_dofs(
                    frequency.frequency,
                    mode_frequencies.clone(),
                    frequency.participation.clone(),
                    &frequency.displacement,
                    model.nodes.len(),
                )
            })
            .collect();
        out.push(ccx_io::HarmonicSet {
            step: result.step,
            frequencies,
        });
    }
    out
}

/// Nodal `PE`/`DAM` values from the integration-point state snapshots.
///
/// The FRD `PE`/`DAM` blocks are per-node scalars.  Average the element
/// integration-point values onto the element nodes; the `DUCT` block of
/// `damage1` is the only consumer today.
fn state_variable_extra(
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> Vec<ccx_io::FrdExtraResult> {
    use std::collections::BTreeMap;

    type StateGroups = BTreeMap<(usize, usize), BTreeMap<usize, Vec<(usize, f64, f64)>>>;
    let mut groups: StateGroups = BTreeMap::new();
    for row in &job.state_variables {
        if model.elements.get(row.element).is_none() {
            continue;
        }
        groups
            .entry((row.step, row.increment))
            .or_default()
            .entry(row.element)
            .or_default()
            .push((
                row.integration_point,
                row.equivalent_plastic_strain,
                row.damage,
            ));
    }
    groups
        .into_iter()
        .map(|((step, increment), elements)| {
            // `src/resultsprint.f` extrapolates `epn`/`damn` with
            // `src/extrapolate.f`: per-element `a8` for `C3D20R` and the
            // arithmetic mean over contributing elements.  Reuse the
            // calculator's `nodal_stress` on a synthetic scalar field.
            let mut synthetic = ccx_model::StepResult {
                step,
                increment,
                ..ccx_model::StepResult::default()
            };
            let mut fallback = vec![[0.0_f64; 2]; model.nodes.len()];
            let mut fallback_count = vec![0usize; model.nodes.len()];
            for (&element_index, rows) in &elements {
                let Some(element) = model.elements.get(element_index) else {
                    continue;
                };
                let mut sorted = rows.clone();
                sorted.sort_by_key(|row| row.0);
                let integration_points = sorted
                    .iter()
                    .map(|&(_, peeq, damage)| ccx_model::IntegrationPointResult {
                        point: [0.0; 3],
                        strain: [0.0; 6],
                        stress: [peeq, damage, 0.0, 0.0, 0.0, 0.0],
                        energy: 0.0,
                    })
                    .collect();
                synthetic.elements.push(ccx_model::ElementResult {
                    element: element_index,
                    integration_points,
                });
                for &(_, peeq, damage) in rows {
                    for &node in &element.nodes {
                        fallback[node][0] += peeq;
                        fallback[node][1] += damage;
                        fallback_count[node] += 1;
                    }
                }
            }
            let extent =
                ccx_io::nodal_stress(model, &synthetic, ccx_io::Extrapolation::NodalAverage);
            let (peeq, damage): (Vec<f64>, Vec<f64>) = match extent {
                Ok(values) => (
                    values.iter().map(|value| value[0]).collect(),
                    values.iter().map(|value| value[1]).collect(),
                ),
                Err(_) => (
                    fallback
                        .iter()
                        .enumerate()
                        .map(|(node, value)| {
                            if fallback_count[node] == 0 {
                                0.0
                            } else {
                                value[0] / fallback_count[node] as f64
                            }
                        })
                        .collect(),
                    fallback
                        .iter()
                        .enumerate()
                        .map(|(node, value)| {
                            if fallback_count[node] == 0 {
                                0.0
                            } else {
                                value[1] / fallback_count[node] as f64
                            }
                        })
                        .collect(),
                ),
            };
            ccx_io::FrdExtraResult {
                step,
                increment,
                peeq: Some(peeq),
                damage: Some(damage),
                ..ccx_io::FrdExtraResult::default()
            }
        })
        .collect()
}

/// Remove damage-deactivated elements from the `.frd` mesh and results.
///
/// `../src/calcdamage.f` marks an element as inactive with
/// `ipkon(i) = -ipkon(i) - 2` when any integration point exceeds the
/// `*DAMAGE INITIATION` limit; `src/frd.c` then omits the element and its
/// unique nodes from the output mesh.  Nodes themselves are kept in the
/// filtered model so the writer's `OutNode::owner` indices still address the
/// nodal result arrays.
fn filter_deactivated_for_frd(
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) -> Option<(ccx_model::Model, ccx_solver::JobResults)> {
    use std::collections::BTreeSet;

    let failed: BTreeSet<usize> = job
        .state_variables
        .iter()
        .filter(|row| row.failed)
        .map(|row| row.element)
        .collect();
    if failed.is_empty() {
        return None;
    }
    let mut remap: Vec<Option<usize>> = vec![None; model.elements.len()];
    let mut elements = Vec::new();
    for (old, element) in model.elements.iter().enumerate() {
        if failed.contains(&old) {
            continue;
        }
        remap[old] = Some(elements.len());
        elements.push(element.clone());
    }
    let mut filtered_model = model.clone();
    filtered_model.elements = elements;
    filtered_model.element_map = filtered_model
        .elements
        .iter()
        .enumerate()
        .map(|(index, element)| (element.id, index))
        .collect();
    for section in &mut filtered_model.sections {
        let old = match section {
            ccx_model::Section::Solid { elements, .. }
            | ccx_model::Section::Shell { elements, .. }
            | ccx_model::Section::Membrane { elements, .. }
            | ccx_model::Section::Beam { elements, .. }
            | ccx_model::Section::Fluid { elements, .. }
            | ccx_model::Section::User { elements, .. }
            | ccx_model::Section::Discrete { elements, .. } => elements,
        };
        *old = old
            .iter()
            .filter_map(|&index| remap.get(index).copied().flatten())
            .collect();
    }
    for set in filtered_model.element_sets.values_mut() {
        *set = set
            .iter()
            .filter_map(|&index| remap.get(index).copied().flatten())
            .collect();
    }
    let origins: Vec<_> = filtered_model
        .expansion_origins
        .iter()
        .filter_map(|(&old, origin)| remap.get(old).copied().flatten().map(|new| (new, *origin)))
        .collect();
    filtered_model.expansion_origins = origins.into_iter().collect();

    let mut filtered_job = job.clone();
    for result in &mut filtered_job.steps {
        result
            .elements
            .retain(|element| remap.get(element.element).copied().flatten().is_some());
        for element in &mut result.elements {
            element.element = remap[element.element].expect("retained element is mapped");
        }
    }
    filtered_job
        .state_variables
        .retain(|row| remap.get(row.element).copied().flatten().is_some());
    for row in &mut filtered_job.state_variables {
        row.element = remap[row.element].expect("retained row is mapped");
    }
    Some((filtered_model, filtered_job))
}

/// Merge per-node state values into the CFD `extra` entries (one entry per
/// step/increment; the writer reads the first matching entry).
fn merge_state_extra(
    extra: &mut Vec<ccx_io::FrdExtraResult>,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
) {
    for entry in state_variable_extra(model, job) {
        if let Some(existing) = extra.iter_mut().find(|candidate| {
            candidate.step == entry.step && candidate.increment == entry.increment
        }) {
            existing.peeq = entry.peeq;
            existing.damage = entry.damage;
        } else {
            extra.push(entry);
        }
    }
}

/// `ERROR` block on a compact `OUTPUT=2D` mesh: compute the gradient
/// estimator on the expanded solid and average it over each source node's
/// section nodes (`map3dto1d2d.f`, [`ccx_io::error_estimator`]).
fn merge_expanded_error_extra(
    extra: &mut Vec<ccx_io::FrdExtraResult>,
    source_node_count: usize,
    expanded: &ccx_expand::ExpandedModel,
    raw: &ccx_solver::JobResults,
) {
    for result in &raw.steps {
        let values = ccx_io::error_estimator::expanded_error_on_source(
            source_node_count,
            &expanded.model,
            result,
            &expanded.parent,
        );
        if let Some(existing) = extra.iter_mut().find(|candidate| {
            candidate.step == result.step && candidate.increment == result.increment
        }) {
            existing.error = Some(values);
        } else {
            extra.push(ccx_io::FrdExtraResult {
                step: result.step,
                increment: result.increment,
                error: Some(values),
                ..ccx_io::FrdExtraResult::default()
            });
        }
    }
}

/// CFD stress/turbulence of the solved increments (`VSTRES`/`TURB3DF`).
fn cfd_outputs(job: &ccx_solver::JobResults) -> Vec<ccx_io::FrdExtraResult> {
    job.cfd
        .iter()
        .map(|snapshot| ccx_io::FrdExtraResult {
            step: snapshot.step,
            increment: snapshot.increment,
            cfd_stress: (!snapshot.stress.is_empty()).then(|| snapshot.stress.clone()),
            cfd_turbulence: snapshot.turbulence.as_ref().map(|turbulence| {
                (0..snapshot.stress.len())
                    .map(|node| {
                        [
                            turbulence.kinetic_energy.get(node).copied().unwrap_or(0.0),
                            turbulence
                                .specific_dissipation
                                .get(node)
                                .copied()
                                .unwrap_or(0.0),
                            turbulence.eddy_viscosity.get(node).copied().unwrap_or(0.0),
                            turbulence.y_plus.get(node).copied().unwrap_or(0.0),
                            turbulence.u_plus.get(node).copied().unwrap_or(0.0),
                        ]
                    })
                    .collect()
            }),
            ..ccx_io::FrdExtraResult::default()
        })
        .collect()
}

fn write_secondary_files(
    base: &Path,
    model: &ccx_model::Model,
    job: &ccx_solver::JobResults,
    quiet: bool,
) -> Result<()> {
    let mut sta = Vec::with_capacity(job.steps.len());
    let mut cvg = Vec::new();
    for step in &job.steps {
        let procedure = model
            .steps
            .get(step.step)
            .map(|s| s.procedure)
            .unwrap_or(ccx_model::Procedure::Static);
        let record = job
            .convergence
            .iter()
            .find(|record| record.step == step.step && record.increment == step.increment);
        let (iterations, residual, dt) = match record {
            Some(record) => (record.iterations, record.residual, record.time_increment),
            None => (1, 0.0, previous_time(job, step.step, step.increment)),
        };
        sta.push(ccx_io::StaRow {
            step: step.step + 1,
            increment: step.increment,
            time: step.time,
            dt,
            iterations,
        });
        if iterations > 1
            || matches!(
                procedure,
                ccx_model::Procedure::HeatTransfer | ccx_model::Procedure::Dynamic
            )
        {
            cvg.push(ccx_io::ConvergenceRow {
                step: step.step + 1,
                increment: step.increment,
                iterations,
                residual,
            });
        }
    }
    if !sta.is_empty() {
        let path = base.with_extension("sta");
        ccx_io::write_sta(&path, &sta)
            .with_context(|| format!("failed to write '{}'", path.display()))?;
        if !quiet {
            println!("Wrote {}", path.display());
        }
    }
    if !cvg.is_empty() {
        let path = base.with_extension("cvg");
        ccx_io::write_cvg(&path, &cvg)
            .with_context(|| format!("failed to write '{}'", path.display()))?;
        if !quiet {
            println!("Wrote {}", path.display());
        }
    }
    Ok(())
}

fn previous_time(job: &ccx_solver::JobResults, step: usize, increment: usize) -> f64 {
    job.steps
        .iter()
        .rev()
        .find(|r| r.step == step && r.increment + 1 == increment)
        .map(|r| r.time)
        .unwrap_or(0.0)
}

/// Recover the `.dat`/2-D `.frd` membrane stress from the expanded solid.
///
/// `recover_element_results` deliberately keeps the source element's own
/// integration-point block, but the equivalent `M3D3`/`M3D4` recovery in the
/// port does not evaluate the membrane stress.  The expanded `C3D6`/`C3D8`
/// stress at the layer points is the reference field (`membrane2` Sxx=Syy=
/// 0.158222); average the through-thickness points so the extrapolated source
/// block carries the membrane stress (the bending shear cancels).
fn fill_membrane_source_stress(
    job: &mut ccx_solver::JobResults,
    original: &ccx_model::Model,
    expanded: &ccx_expand::ExpandedModel,
    raw: &ccx_solver::JobResults,
) {
    for step in &mut job.steps {
        let Some(raw_step) = raw
            .steps
            .iter()
            .find(|candidate| candidate.step == step.step && candidate.increment == step.increment)
        else {
            continue;
        };
        for (index, element) in original.elements.iter().enumerate() {
            if !matches!(element.etype.family(), ccx_model::ElementFamily::Membrane) {
                continue;
            }
            let Some(mapping) = expanded.mapping.element.get(index) else {
                continue;
            };
            let mut stress = [0.0; 6];
            let mut strain = [0.0; 6];
            let mut count = 0.0;
            for &slot in &mapping.expanded {
                for result in raw_step
                    .elements
                    .iter()
                    .filter(|entry| entry.element == slot)
                {
                    for point in &result.integration_points {
                        for component in 0..6 {
                            stress[component] += point.stress[component];
                            strain[component] += point.strain[component];
                        }
                        count += 1.0;
                    }
                }
            }
            if count == 0.0 {
                continue;
            }
            for component in 0..6 {
                stress[component] /= count;
                strain[component] /= count;
            }
            let Some(result) = step
                .elements
                .iter_mut()
                .find(|entry| entry.element == index)
            else {
                continue;
            };
            for point in &mut result.integration_points {
                point.stress = stress;
                point.strain = strain;
            }
        }
    }
}

/// Fourth value of the first `*DYNAMIC,EXPLICIT` data line (`MAX`).
///
/// `ccx-input` keeps only the initial increment and the period; the explicit
/// driver needs the maximum increment to reproduce the reference schedule
/// (`contact19`: 200 increments of `2.5e-8`, not 202 of the stable `2.4787e-8`).
fn explicit_increments(path: &Path) -> (Option<f64>, Option<f64>) {
    let Ok(text) = std::fs::read_to_string(path) else {
        return (None, None);
    };
    let mut lines = text.lines();
    while let Some(line) = lines.next() {
        let upper = line.trim().to_ascii_uppercase();
        if upper.starts_with("*DYNAMIC") && upper.contains("EXPLICIT") {
            let Some(data) = lines.next() else {
                return (None, None);
            };
            let fields: Vec<&str> = data.split(',').map(str::trim).collect();
            let minimum = fields.get(2).and_then(|value| value.parse::<f64>().ok());
            let maximum = fields.get(3).and_then(|value| value.parse::<f64>().ok());
            return (minimum, maximum);
        }
    }
    (None, None)
}

fn main() -> ExitCode {
    match parse_args() {
        Ok(None) => ExitCode::SUCCESS,
        Ok(Some(args)) => match run(&args) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("ccx-rs: error: {err:#}");
                ExitCode::FAILURE
            }
        },
        Err(err) => {
            eprintln!("ccx-rs: error: {err:#}");
            ExitCode::FAILURE
        }
    }
}
