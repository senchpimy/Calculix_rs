//! Writer for the CalculiX `.dat` ASCII result file.
//!
//! The layout mirrors what CalculiX writes from `src/resultsprint.f`,
//! `src/printout.f`, `src/printoutnode.f` and `src/printoutint.f`:
//!
//! ```text
//! <blank>
//!                         S T E P       1
//! <blank>
//! <blank>
//!                                 INCREMENT     1
//! <blank>
//! <blank>
//!  displacements (vx,vy,vz) for set NALL and time  0.1000000E+01
//! <blank>
//!          1  1.000000E+00  0.000000E+00  0.000000E+00
//! ```
//!
//! Only `*NODE PRINT`, `*EL PRINT` and `*SECTION PRINT` requests are honoured
//! (never `*NODE FILE` / `*EL FILE`). Element stresses are printed per
//! integration point exactly like `(i10,1x,i3,1p,6(1x,e13.6))` in
//! `printoutint.f`.
//!
//! # Component counts
//!
//! Every mechanical analysis has at least three degrees of freedom per node:
//! `allocation.f` sets `mi(2)=3` as soon as any step is not a pure heat
//! transfer (`if(ithermal(2).ne.2) mi(2)=3`), and one/two dimensional
//! elements are expanded to three dimensions (`gen3delem.f`) before the
//! results are stored. Consequently `printoutnode.f` always writes three
//! displacement and three force components (`(i10,1p,3(1x,e13.6))`) and
//! `printoutint.f` always writes six stress and six strain components
//! (`printout.f` formats 106/107 are fixed). Plane stress, plane strain and
//! axisymmetric models are therefore written with `(vx,vy,vz)` and
//! `sxx,syy,szz,sxy,sxz,syz`; `../test/planestrain.dat.ref`,
//! `planestress2.dat.ref` and `axial.dat.ref` show this. There is no reduced
//! component mode in CalculiX.
//!
//! `*STEADY STATE DYNAMICS` appends, per excitation frequency, the
//! `writepf.f` participation table and the real and imaginary displacement
//! responses ([`write_dat_with_harmonics`]).  A `*CFD` increment writes its
//! three-line `INCREMENT` banner *after* the data (`printoutfluidfem.f`), and
//! `SVF` selects the viscous-stress integration-point block.  Both formats are
//! checked against `beamfsh1.dat.ref` and `couette5.dat.ref`.
//!
//! Deviations from the reference implementation:
//!
//! * CalculiX warns when a `*NODE PRINT` / `*EL PRINT` has no `NSET`/`ELSET`.
//!   This writer falls back to all nodes (elements) instead. The reference
//!   writes the set name *as requested* (`elprints.f` stores the `ELSET=`
//!   token in `prset`), but `ccx_model::OutputRequest` only keeps the resolved
//!   index list. The name is therefore recovered by matching that list against
//!   the model's sets; a set named `NALL`/`EALL` wins when several sets have
//!   identical members (the usual "all nodes/elements" convention, which is
//!   what fixes `beamd2` and `beammrlin`), otherwise the first match in name
//!   order is used. Supplying the true name needs an additive `OutputRequest`
//!   field in `ccx-model` (reported to the integrator).
//! * `DatOptions::print_step_header = false` suppresses the `S T E P` block
//!   (the increment header is still written, since it is part of the output of
//!   the increment itself).
//! * `TOTALS=YES` on `*NODE PRINT` writes the `total force` (RF) and
//!   `total heat generation` (RFL) blocks of `printout.f` lines 219-243.
//!   `TOTALS=ONLY` and the `*EL PRINT` element totals are not represented by
//!   [`ccx_model::OutputRequest`] yet.
//! * `V`/`A` on `*NODE PRINT` write the `velocities (vx,vy,vz)` and
//!   `accelerations (ax,ay,az)` blocks (`printout.f` formats 119/142,
//!   `printoutnode.f` lines 58-93).
//! * `FREQUENCY` follows `nonlingeo.c`: the last increment of every step is
//!   always written even when it is not a multiple of the requested
//!   frequency, and `FREQUENCY=0` suppresses the request entirely.
//! * `*SECTION PRINT` is driven by [`SectionPrint`] because the parser does
//!   not store the request yet (`resultsprint.f` / `printoutface.f`); the
//!   blocks themselves match the reference (`beamp`, `capacitor`). The
//!   convenience entry points ([`write_dat`], [`write_dat_with_options`],
//!   [`write_dat_with_modes`]) read the requests from `<job>.inp` next to the
//!   `.dat` file ([`crate::section_prints_from_deck`]) until `ccx-model` can
//!   carry them.
//! * `*CONTACT PRINT` (`CF`, `CFN`, `CFS`) is written by
//!   [`write_dat_with_contact`] from the neutral
//!   [`crate::contact::ContactForces`] structs and the scanned
//!   [`crate::contact::contact_print_requests_from_deck`] requests.  The
//!   solver does not copy its contact state into `StepResult` yet, so the
//!   default entry points write no contact block.  The block layout follows
//!   `printoutcontact.f` exactly (golden test against `contact5.dat.ref`).

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use ccx_model::{ElementResult, Model, OutputRequest, StepResult};

use crate::contact::{ContactForces, ContactPrintRequest};
use crate::section::{IpField, write_section_print};

/// Options controlling the `.dat` writer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DatOptions {
    /// Emit the `S T E P` header before the first increment of every step.
    /// Defaults to `true`.
    pub print_step_header: bool,
}

impl Default for DatOptions {
    fn default() -> Self {
        Self {
            print_step_header: true,
        }
    }
}

/// One `*SECTION PRINT` request (`../src/sectionprints.f`).
///
/// The parser does not store `*SECTION PRINT` yet, so the request is handed
/// to the writer directly. [`write_dat_with_sections`] is the entry point;
/// [`write_dat`] and [`write_dat_with_modes`] write no section statistics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SectionPrint {
    /// 0-based index into [`Model::steps`].
    pub step: usize,
    /// `SURFACE=` name as written in the deck (case insensitive).
    pub surface: String,
    /// `true` for the `FLUX` label of `*SECTION PRINT`, `false` for
    /// `SOF`/`SOM`/`SOAREA` (all of which produce the same statistics,
    /// `sectionprints.f` lines 197-200).
    pub flux: bool,
    /// `FREQUENCY=` (`0` suppresses the request, default `1`).
    pub frequency: usize,
}

impl SectionPrint {
    /// A `SOF`/`SOM`/`SOAREA` request for `surface` in step `step`.
    pub fn statistics(step: usize, surface: impl Into<String>) -> Self {
        Self {
            step,
            surface: surface.into(),
            flux: false,
            frequency: 1,
        }
    }

    /// A `FLUX` request for `surface` in step `step`.
    pub fn flux(step: usize, surface: impl Into<String>) -> Self {
        Self {
            step,
            surface: surface.into(),
            flux: true,
            frequency: 1,
        }
    }
}

/// Collect the `*SECTION PRINT` requests stored in the parsed model.
///
/// `Model::steps[i].section_print` is the `ccx-input` form
/// (`../src/sectionprints.f`).  A request without labels produces no output
/// (`printoutface.f` only reacts to `SOF`/`SOM`/`SOAREA`/`FLUX`), matching
/// the deck fallback of [`crate::section_prints_from_deck`].
pub fn section_prints_from_model(model: &Model) -> Vec<SectionPrint> {
    let mut requests = Vec::new();
    for (step, data) in model.steps.iter().enumerate() {
        for request in &data.section_print {
            if request.labels.is_empty() {
                continue;
            }
            let flux = request
                .labels
                .iter()
                .any(|label| label.eq_ignore_ascii_case("FLUX"));
            requests.push(SectionPrint {
                step,
                surface: request.surface.clone(),
                flux,
                frequency: request.frequency.unwrap_or(1),
            });
        }
    }
    requests
}

/// One eigenmode of a `*FREQUENCY` step, ready for the `.dat`/`.frd` writers.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ModalMode {
    /// Eigenvalue `lambda = omega^2`.
    pub eigenvalue: f64,
    /// `sqrt(lambda)`, the frequency in rad/time.
    pub radians: f64,
    /// `sqrt(lambda)/2pi`, the frequency in cycles/time.
    pub frequency: f64,
    /// Mass-normalised mode shape, indexed by node (translations only).
    pub displacements: Vec<[f64; 3]>,
    /// Participation factor for x, y, z and the rotations about x, y, z.
    pub participation: [f64; 6],
    /// `participation^2`, the effective modal mass.
    pub effective_mass: [f64; 6],
}

/// Eigenmodes of one `*FREQUENCY` step (the `writeev.f` block).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ModalSet {
    /// Index into [`Model::steps`].
    pub step: usize,
    /// Total time at the end of the step (`ttime + time`).
    pub time: f64,
    /// Modes sorted by ascending eigenvalue.
    pub modes: Vec<ModalMode>,
    /// `r^T M r` of the six rigid-body motions.
    pub total_effective_mass: [f64; 6],
}

/// Complex response at one excitation frequency of a
/// `*STEADY STATE DYNAMICS` step.
///
/// Reproduces the data `src/steadystate.c` passes to `writepf.f` and
/// `results()`:
///
/// * `participation` is `(bjr(j), bji(j))` per mode;
/// * `mode_frequencies` is `sqrt(d(j))/(2 pi)` (cycles/time) per mode, the
///   frequency column of `writepf.f`;
/// * `real_displacement`/`imaginary_displacement` are the real and imaginary
///   parts of the nodal displacement response (`br`/`bi` of
///   `src/steadystate.c`), indexed by model node.
///
/// The solver's `ccx_solver::frequency::SteadyStateResult` stores the
/// displacement per dof as `[real, imaginary]`; the CLI maps it to the two
/// vectors of this type (there is no dependency from `ccx-io` on
/// `ccx-solver`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct HarmonicFrequency {
    /// Excitation frequency in cycles/time (`time` of `writepf.f`).
    pub frequency: f64,
    /// Modal frequencies in cycles/time, one per participating mode.
    pub mode_frequencies: Vec<f64>,
    /// Modal participation factors `[real, imaginary]` per mode.
    pub participation: Vec<[f64; 2]>,
    /// Real part of the nodal displacement response.
    pub real_displacement: Vec<[f64; 3]>,
    /// Imaginary part of the nodal displacement response.
    pub imaginary_displacement: Vec<[f64; 3]>,
}

impl HarmonicFrequency {
    /// Split a per-dof complex displacement vector (`ccx-solver`'s
    /// `SteadyStateFrequency::displacement`, dof `3*node + component`) into
    /// the two nodal vectors used by the writers.
    pub fn from_dofs(
        frequency: f64,
        mode_frequencies: Vec<f64>,
        participation: Vec<[f64; 2]>,
        displacement: &[[f64; 2]],
        node_count: usize,
    ) -> Self {
        let mut real = vec![[0.0; 3]; node_count];
        let mut imaginary = vec![[0.0; 3]; node_count];
        for node in 0..node_count {
            for component in 0..3 {
                if let Some(value) = displacement.get(3 * node + component) {
                    real[node][component] = value[0];
                    imaginary[node][component] = value[1];
                }
            }
        }
        Self {
            frequency,
            mode_frequencies,
            participation,
            real_displacement: real,
            imaginary_displacement: imaginary,
        }
    }
}

/// One `*STEADY STATE DYNAMICS` step of the `.dat`/`.frd` writers.
///
/// This is the neutral form of
/// [`ccx_solver::frequency::SteadyStateResult`].  Both writers emit, per
/// excitation frequency, the participation table of `writepf.f`, then the
/// real and the imaginary response in that order (the two `results()` calls
/// of `src/steadystate.c`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct HarmonicSet {
    /// 0-based index into [`Model::steps`].
    pub step: usize,
    /// Excitation frequencies in deck order.
    pub frequencies: Vec<HarmonicFrequency>,
}

/// One `*CONTACT PRINT` result set of one increment.
///
/// The `*CONTACT PRINT` request itself is scanned from the deck
/// ([`crate::contact::contact_print_requests_from_deck`]); this struct carries
/// the solved forces.  The solver does not copy the contact state into
/// [`ccx_model::StepResult`] yet, so a caller has to build the sets from its
/// `ccx-contact` state (see [`crate::contact`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ContactPrintSet {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// One entry per contact pair (`CF`/`CFN`/`CFS`).
    pub forces: Vec<ContactForces>,
}

/// Write a CalculiX `.dat` file using the default options.
pub fn write_dat(path: &Path, model: &Model, results: &[StepResult]) -> io::Result<()> {
    write_dat_with_options(path, model, results, &DatOptions::default())
}

/// Write a CalculiX `.dat` file.
pub fn write_dat_with_options(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    opts: &DatOptions,
) -> io::Result<()> {
    write_dat_with_modes(path, model, results, &[], opts)
}

/// Write a CalculiX `.dat` file including the `*FREQUENCY` blocks.
///
/// The `*SECTION PRINT` requests are taken from
/// [`ccx_model::Step::section_print`] when the model carries them
/// ([`section_prints_from_model`]).  Decks parsed before that field existed
/// (or models built by hand without the requests) fall back to
/// [`section_prints_from_deck`] on `<job>.inp`.
pub fn write_dat_with_modes(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    opts: &DatOptions,
) -> io::Result<()> {
    let sections = if model
        .steps
        .iter()
        .any(|step| !step.section_print.is_empty())
    {
        section_prints_from_model(model)
    } else {
        crate::section::section_prints_from_deck(&path.with_extension("inp")).unwrap_or_default()
    };
    write_dat_with_sections(path, model, results, modes, &sections, opts)
}

/// Write a CalculiX `.dat` file including `*FREQUENCY` blocks and the
/// `*SECTION PRINT` statistics.
pub fn write_dat_with_sections(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    sections: &[SectionPrint],
    opts: &DatOptions,
) -> io::Result<()> {
    write_dat_with_contact(path, model, results, modes, sections, &[], &[], opts)
}

/// Write a CalculiX `.dat` file including the `*CONTACT PRINT` force blocks.
///
/// `contacts` carries the solved contact forces; `requests` is the scanned
/// `*CONTACT PRINT` list.  A block is written only when a request matches its
/// step, increment frequency, pair names and `CF`/`CFN`/`CFS` label
/// (`../src/printoutcontact.f`).  Passing empty slices reproduces
/// [`write_dat_with_sections`].
#[allow(clippy::too_many_arguments)]
pub fn write_dat_with_contact(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    sections: &[SectionPrint],
    contacts: &[ContactPrintSet],
    requests: &[ContactPrintRequest],
    opts: &DatOptions,
) -> io::Result<()> {
    write_dat_with_all(
        path,
        model,
        results,
        modes,
        &[],
        sections,
        contacts,
        requests,
        opts,
    )
}

/// Write a CalculiX `.dat` file including the `*STEADY STATE DYNAMICS`
/// blocks.
///
/// `harmonic` carries one [`HarmonicSet`] per solved SSSD step; the blocks
/// are written at the position of that step, after the preceding `*FREQUENCY`
/// output (`src/steadystate.c` writes the participation factors and the real
/// and imaginary responses for every excitation frequency).  The `*SECTION
/// PRINT` requests are read exactly like [`write_dat_with_modes`].
pub fn write_dat_with_harmonics(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    harmonic: &[HarmonicSet],
    opts: &DatOptions,
) -> io::Result<()> {
    let sections = if model
        .steps
        .iter()
        .any(|step| !step.section_print.is_empty())
    {
        section_prints_from_model(model)
    } else {
        crate::section::section_prints_from_deck(&path.with_extension("inp")).unwrap_or_default()
    };
    write_dat_with_all(
        path,
        model,
        results,
        modes,
        harmonic,
        &sections,
        &[],
        &[],
        opts,
    )
}

/// Complete `.dat` entry point: modes, SSSD harmonics, section statistics and
/// contact forces in one call.
#[allow(clippy::too_many_arguments)]
pub fn write_dat_with_all(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    harmonic: &[HarmonicSet],
    sections: &[SectionPrint],
    contacts: &[ContactPrintSet],
    requests: &[ContactPrintRequest],
    opts: &DatOptions,
) -> io::Result<()> {
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    write_dat_to(
        &mut out, model, results, modes, harmonic, sections, contacts, requests, opts,
    )?;
    out.flush()?;
    // CalculiX writes `<job>.net` during the network solution
    // (`flowoutput.f`).  The CLI only calls this writer, so the channel file
    // is produced here as a side effect; non-channel models are ignored and
    // a missing deck or channel data is not an error.
    let _ = crate::net::write_channel_net(path, model, results);
    Ok(())
}

/// Whole-element internal (`ELSE`) and kinetic (`ELKE`) energies of one
/// element at one increment (`printout.f` lines 363-405).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElementEnergy {
    /// 0-based element index.
    pub element: usize,
    pub internal: f64,
    pub kinetic: f64,
}

/// Contact spring energy at one slave node (`CELS`, `printout.f` format 124).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactSpringEnergy {
    /// Node id written in the first column.
    pub node: i32,
    pub energy: f64,
}

/// Energy blocks of one solved increment.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct IncrementEnergy {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    pub time: f64,
    pub elements: Vec<ElementEnergy>,
    pub contact_springs: Vec<ContactSpringEnergy>,
}

/// [`write_dat_with_all`] plus the whole-element energy blocks (`ELSE`,
/// `ELKE`) and the contact spring energy block (`CELS`).
///
/// The base `.dat` output is generated first and these blocks are inserted at
/// their `printout.f` position: `ELSE`/`ELKE` before the `ENER` density block
/// of the same increment and `CELS` after it.  The caller supplies the energy
/// data (the solver's `element_energy_output` and contact spring energies),
/// because [`StepResult`] carries neither kinetic energy nor contact energy.
#[allow(clippy::too_many_arguments)]
pub fn write_dat_with_all_and_energies(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    harmonic: &[HarmonicSet],
    sections: &[SectionPrint],
    contacts: &[ContactPrintSet],
    requests: &[ContactPrintRequest],
    energies: &[IncrementEnergy],
    opts: &DatOptions,
) -> io::Result<()> {
    write_dat_with_all(
        path, model, results, modes, harmonic, sections, contacts, requests, opts,
    )?;
    insert_energy_blocks(path, model, energies)
}

fn insert_energy_blocks(
    path: &Path,
    model: &Model,
    energies: &[IncrementEnergy],
) -> io::Result<()> {
    if energies.is_empty() {
        return Ok(());
    }
    let text = std::fs::read_to_string(path)?;
    let lines: Vec<String> = text.lines().map(ToString::to_string).collect();
    let mut out: Vec<String> = Vec::with_capacity(lines.len() + 64);
    let mut step = 0usize;
    let mut increment = 0usize;
    let mut index = 0usize;
    while index < lines.len() {
        let line = &lines[index];
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("S T E P") {
            step = rest.trim().parse::<usize>().unwrap_or(step + 1);
        } else if let Some(rest) = trimmed.strip_prefix("INCREMENT") {
            increment = rest.trim().parse::<usize>().unwrap_or(increment);
        }
        if let Some(rest) =
            line.strip_prefix(" internal energy density (elem, integ.pnt.,energy) for set ")
            && let Some((set_name, _)) = rest.split_once(" and time ")
        {
            let set_name = set_name.trim();
            let step_requests = model
                .steps
                .get(step.saturating_sub(1))
                .map(|step| step.output.el_print.as_slice())
                .unwrap_or(&[]);
            let has = |label: &str| {
                step_requests.iter().any(|request| {
                    request.frequency != 0
                        && request.has(label)
                        && request
                            .element_set_name
                            .as_deref()
                            .is_none_or(|name| name.eq_ignore_ascii_case(set_name))
                })
            };
            if let Some(entry) = energies
                .iter()
                .find(|entry| entry.step + 1 == step && entry.increment == increment)
            {
                let time = format_time(entry.time);
                if has("ELSE") {
                    out.push(format!(
                        " internal energy (element, energy) for set {set_name} and time {time}"
                    ));
                    out.push(String::new());
                    for energy in &entry.elements {
                        if let Some(element) = model.elements.get(energy.element) {
                            out.push(format!(
                                "{:>10}  {}",
                                element.id,
                                format_e12(energy.internal).trim_start()
                            ));
                        }
                    }
                    out.push(String::new());
                }
                if has("ELKE") {
                    out.push(format!(
                        " kinetic energy (elem, energy) for set {set_name} and time {time}"
                    ));
                    out.push(String::new());
                    for energy in &entry.elements {
                        if let Some(element) = model.elements.get(energy.element) {
                            out.push(format!(
                                "{:>10}  {}",
                                element.id,
                                format_e12(energy.kinetic).trim_start()
                            ));
                        }
                    }
                    out.push(String::new());
                }
            }
            // Copy the ENER block (header, blank, data rows).
            out.push(line.clone());
            let mut end = index + 1;
            while end < lines.len() {
                let current = lines[end].trim();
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
            // Copy up to the last data line, then insert CELS followed by the
            // original trailing blank lines.
            let mut data_end = end;
            while data_end > index + 1 && lines[data_end - 1].trim().is_empty() {
                data_end -= 1;
            }
            out.extend(lines[index + 1..data_end].iter().cloned());
            let has_cels = model.steps.get(step.saturating_sub(1)).is_some_and(|step| {
                step.contact_print
                    .iter()
                    .any(|request| request.has("CELS") && request.frequency != 0)
            });
            if has_cels
                && let Some(entry) = energies
                    .iter()
                    .find(|entry| entry.step + 1 == step && entry.increment == increment)
                && !entry.contact_springs.is_empty()
            {
                out.push(String::new());
                out.push(format!(
                    " contact spring energy (slave node,energy) for all contact elements and time{}",
                    format_time(entry.time)
                ));
                out.push(String::new());
                for spring in &entry.contact_springs {
                    out.push(format!(
                        "{:>10}  {}",
                        spring.node,
                        format_e12(spring.energy).trim_start()
                    ));
                }
            }
            index = data_end;
            continue;
        }
        out.push(line.clone());
        index += 1;
    }
    let mut output = out.join("\n");
    output.push('\n');
    std::fs::write(path, output)
}

#[allow(clippy::too_many_arguments)]
fn write_dat_to<W: Write>(
    out: &mut W,
    model: &Model,
    results: &[StepResult],
    modes: &[ModalSet],
    harmonic: &[HarmonicSet],
    sections: &[SectionPrint],
    contacts: &[ContactPrintSet],
    contact_requests: &[ContactPrintRequest],
    opts: &DatOptions,
) -> io::Result<()> {
    let mut last_step: Option<usize> = None;
    // `printoutfluidfem.f` is called for a `*CFD` increment without the
    // generic `INCREMENT` banner of `printout.f` (the reference
    // `couette1.dat.ref` goes straight from `S T E P` to the velocities).
    let cfd_model = model.elements.iter().any(|element| {
        matches!(
            element.etype.name().trim().to_ascii_uppercase().as_str(),
            "F3D8" | "F3D8R" | "F3D8I" | "F3D4" | "F3D6"
        )
    });

    // CalculiX prints the results of the last increment of a step even when
    // it is not a multiple of FREQUENCY (`nonlingeo.c`: `jprint` is reset
    // whenever output is written, and after the increment loop the remaining
    // `jprint != 0` is flushed unconditionally).
    let last_increment: Vec<bool> = results
        .iter()
        .enumerate()
        .map(|(i, r)| results.get(i + 1).is_none_or(|next| next.step != r.step))
        .collect();

    for (step_index, step) in model.steps.iter().enumerate() {
        for (position, result) in results.iter().enumerate() {
            if result.step != step_index {
                continue;
            }

            let is_last = last_increment.get(position).copied().unwrap_or(true);
            let node_requests: Vec<&OutputRequest> = step
                .output
                .node_print
                .iter()
                .filter(|request| applies(request, result.increment, is_last))
                .collect();
            let element_requests: Vec<&OutputRequest> = step
                .output
                .el_print
                .iter()
                .filter(|request| applies(request, result.increment, is_last))
                .collect();
            let section_requests: Vec<&SectionPrint> = sections
                .iter()
                .filter(|request| request.step == step_index)
                .filter(|request| applies_frequency(request.frequency, result.increment, is_last))
                .collect();
            let contact_sets: Vec<&ContactPrintSet> = contacts
                .iter()
                .filter(|set| set.step == step_index && set.increment == result.increment)
                .collect();
            if node_requests.is_empty()
                && element_requests.is_empty()
                && section_requests.is_empty()
                && contact_sets.is_empty()
            {
                // No output for this increment: CalculiX writes neither the
                // `S T E P` nor the `INCREMENT` banner.
                continue;
            }

            if opts.print_step_header && last_step != Some(result.step) {
                write!(
                    out,
                    "\n                        S T E P {:>7}\n\n",
                    result.step + 1
                )?;
            }
            last_step = Some(result.step);

            if !cfd_model {
                write!(out, "\n{:32}INCREMENT {:>5}\n\n", "", result.increment)?;
            }

            for request in node_requests {
                write_node_request(out, model, result, request)?;
            }
            for request in element_requests {
                write_element_request(out, model, result, request)?;
            }
            // `resultsprint.f` calls `printoutface` after `printout`, i.e. the
            // section statistics come after every `*NODE PRINT` / `*EL PRINT`
            // block of the increment.
            for request in section_requests {
                write_section_print(out, model, result, request)?;
            }
            // `resultsprint.f` calls `printoutcontact` after `printoutface`.
            for set in contact_sets {
                for forces in &set.forces {
                    if contact_request_applies(
                        contact_requests,
                        set.step,
                        result.increment,
                        is_last,
                        forces,
                    ) {
                        forces.write(out)?;
                    }
                }
            }

            // `printoutfluidfem.f` writes the three-line `INCREMENT` banner
            // *after* the data of a `*CFD` increment (the reference
            // `couette1.dat.ref` ends with it).  Structural procedures write
            // it before the data (see above).
            if cfd_model {
                write!(out, "\n{:32}INCREMENT {:>5}\n\n", "", result.increment)?;
            }
        }

        // `*NO ANALYSIS` (`../src/noanalysiss.f`): no increment is solved,
        // but CalculiX still writes the `S T E P` banner of the step.  The
        // reference `beamnoan.dat.ref` contains exactly that banner.
        if step.no_analysis && opts.print_step_header && last_step != Some(step_index) {
            write!(
                out,
                "\n                        S T E P {:>7}\n\n",
                step_index + 1
            )?;
            last_step = Some(step_index);
        }

        if let Some(set) = modes.iter().find(|set| set.step == step_index) {
            if opts.print_step_header && last_step != Some(step_index) {
                write!(
                    out,
                    "\n                        S T E P {:>7}\n\n",
                    step_index + 1
                )?;
            }
            write_modal_set(out, model, set)?;
            last_step = Some(step_index);
        }

        if let Some(set) = harmonic.iter().find(|set| set.step == step_index) {
            if opts.print_step_header && last_step != Some(step_index) {
                write!(
                    out,
                    "\n                        S T E P {:>7}\n\n",
                    step_index + 1
                )?;
            }
            write_harmonic_set(out, model, step, set)?;
            last_step = Some(step_index);
        }
    }
    Ok(())
}

/// One `*STEADY STATE DYNAMICS` step of `src/steadystate.c`.
///
/// For every excitation frequency the writer emits
///
/// 1. the `writepf.f` participation table,
/// 2. the real displacement block of `printout.f`,
/// 3. the imaginary displacement block.
///
/// `I`/`R` (amplitude/phase requests of `src/steadystate.c`) are not part of
/// the port's result set; only `U` is written here.  A request without `U`
/// therefore produces no displacement block (the participation table is
/// always written, exactly like `writepf`).
fn write_harmonic_set<W: Write>(
    out: &mut W,
    model: &Model,
    step: &ccx_model::Step,
    set: &HarmonicSet,
) -> io::Result<()> {
    // `*NODE PRINT` requests that contain `U` (empty keys default to U/RF,
    // but the harmonic result set only carries displacements).
    let requests: Vec<&OutputRequest> = step
        .output
        .node_print
        .iter()
        .filter(|request| {
            request.frequency != 0
                && (request.keys.is_empty()
                    || request
                        .keys
                        .iter()
                        .any(|key| key.trim().eq_ignore_ascii_case("U")))
        })
        .collect();

    for response in &set.frequencies {
        writeln!(out)?;
        writeln!(
            out,
            "P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y   {} (CYCLES/TIME)",
            format_e20_13(response.frequency)
        )?;
        writeln!(out)?;
        // `write(5,*)` adds one leading blank to list-directed records.
        writeln!(out, " MODE NO    FREQUENCY               FACTOR")?;
        writeln!(out, "           (CYCLES/TIME)      REAL        IMAGINARY")?;
        writeln!(out)?;
        for (index, (mode, factor)) in response
            .mode_frequencies
            .iter()
            .zip(&response.participation)
            .enumerate()
        {
            write!(out, "{:>7}", index + 1)?;
            write!(out, "  {}", format_e14_7(*mode))?;
            write!(out, "  {}", format_e14_7(factor[0]))?;
            write!(out, "  {}", format_e14_7(factor[1]))?;
            writeln!(out)?;
        }

        let real = StepResult {
            step: set.step,
            increment: 1,
            time: response.frequency,
            nodal: ccx_model::NodalResults {
                displacements: response.real_displacement.clone(),
                ..ccx_model::NodalResults::default()
            },
            ..StepResult::default()
        };
        let imaginary = StepResult {
            step: set.step,
            increment: 1,
            time: response.frequency,
            nodal: ccx_model::NodalResults {
                displacements: response.imaginary_displacement.clone(),
                ..ccx_model::NodalResults::default()
            },
            ..StepResult::default()
        };
        for request in &requests {
            let mut displacement_request = (*request).clone();
            displacement_request.keys = vec!["U".to_string()];
            write_node_request(out, model, &real, &displacement_request)?;
        }
        for request in &requests {
            let mut displacement_request = (*request).clone();
            displacement_request.keys = vec!["U".to_string()];
            write_node_request(out, model, &imaginary, &displacement_request)?;
        }
    }
    Ok(())
}

/// `TRUE` when a request fires for the given (1-based) increment.
///
/// `FREQUENCY=0` suppresses the request entirely (CalculiX skips the whole
/// `*NODE PRINT` / `*EL PRINT` block in `nodeprints.f` / `elprints.f`).
/// Otherwise the output is written when the increment is a multiple of the
/// frequency *and* unconditionally for the last increment of the step.
fn applies(request: &OutputRequest, increment: usize, is_last_increment: bool) -> bool {
    applies_frequency(request.frequency, increment, is_last_increment)
}

fn applies_frequency(frequency: usize, increment: usize, is_last_increment: bool) -> bool {
    if frequency == 0 {
        return false;
    }
    is_last_increment || increment.is_multiple_of(frequency)
}

/// `true` when a scanned `*CONTACT PRINT` request selects this solved block.
///
/// A pair is selected by `SLAVE=`/`MASTER=` (case insensitive) and the
/// `CF`/`CFN`/`CFS` label.  When the deck has no matching request the block is
/// not written, keeping the writer request driven.
fn contact_request_applies(
    requests: &[ContactPrintRequest],
    step: usize,
    increment: usize,
    is_last_increment: bool,
    forces: &ContactForces,
) -> bool {
    requests.iter().any(|request| {
        request.step == step
            && request.kind == forces.kind
            && request.slave.eq_ignore_ascii_case(&forces.slave_set)
            && request.master.eq_ignore_ascii_case(&forces.master_set)
            && applies_frequency(request.frequency, increment, is_last_increment)
    })
}

/// Node indices iterated for a request: the selected set, or all nodes.
fn nodes_for_request(request: &OutputRequest, model: &Model) -> Vec<usize> {
    match request.node_set.as_deref() {
        Some(set) => set.to_vec(),
        None => (0..model.nodes.len()).collect(),
    }
}

/// Set name written in the header.
///
/// Output requests only store the resolved indices, so the name is recovered
/// by comparing them with the model's sets.  When several sets have the same
/// members (a frequent case: the `ELSET=` of `*ELEMENT` covers the whole
/// mesh), the conventional all-nodes/all-elements set wins, because that is
/// what a deck normally requests (`beamd2`: `*EL PRINT,ELSET=EALL` while
/// `*ELEMENT,ELSET=B1` has the same 32 elements; the reference header is
/// `EALL`).
fn node_set_name(model: &Model, selection: &Option<Vec<usize>>) -> String {
    set_name(&model.node_sets, selection, "NALL")
}

fn element_set_name(model: &Model, selection: &Option<Vec<usize>>) -> String {
    set_name(&model.element_sets, selection, "EALL")
}

fn set_name(
    sets: &BTreeMap<String, Vec<usize>>,
    selection: &Option<Vec<usize>>,
    all: &str,
) -> String {
    let Some(indices) = selection else {
        return all.to_string();
    };
    let mut first: Option<&String> = None;
    for (name, members) in sets {
        if members != indices {
            continue;
        }
        if name == all {
            return name.clone();
        }
        first.get_or_insert(name);
    }
    first.cloned().unwrap_or_else(|| all.to_string())
}

/// Write the `*FREQUENCY` blocks of one step.
///
/// Reproduces `src/writeev.f` (eigenvalue table), the mode-shape headers of
/// `src/writehe.f` and the participation/effective-mass tables of
/// `src/effectivemodalmass.f`.  The mode shapes are printed when the deck
/// contains a `*NODE PRINT` request (CalculiX gates them on `nprint > 0`).
fn write_modal_set<W: Write>(out: &mut W, model: &Model, set: &ModalSet) -> io::Result<()> {
    writeln!(out)?;
    writeln!(out, "     E I G E N V A L U E   O U T P U T")?;
    writeln!(out)?;
    writeln!(
        out,
        " MODE NO    EIGENVALUE                       FREQUENCY   "
    )?;
    writeln!(
        out,
        "                                     REAL PART            IMAGINARY PART"
    )?;
    writeln!(
        out,
        "                           (RAD/TIME)      (CYCLES/TIME     (RAD/TIME)"
    )?;
    writeln!(out)?;
    for (index, mode) in set.modes.iter().enumerate() {
        write!(out, "{:>7}", index + 1)?;
        for value in [mode.eigenvalue, mode.radians, mode.frequency, 0.0] {
            write!(out, "  {}", format_e14_7(value))?;
        }
        writeln!(out)?;
    }

    writeln!(out)?;
    writeln!(out, "     P A R T I C I P A T I O N   F A C T O R S")?;
    writeln!(out)?;
    writeln!(
        out,
        "MODE NO.   X-COMPONENT     Y-COMPONENT     Z-COMPONENT     X-ROTATION      Y-ROTATION      Z-ROTATION"
    )?;
    writeln!(out)?;
    for (index, mode) in set.modes.iter().enumerate() {
        write!(out, "{:>7}", index + 1)?;
        for (j, value) in mode.participation.iter().enumerate() {
            let scale = set.total_effective_mass[j].max(0.0).sqrt();
            let value = if value.abs() < 1e-10 * scale {
                0.0
            } else {
                *value
            };
            write!(out, "  {}", format_e14_7(value))?;
        }
        writeln!(out)?;
    }

    writeln!(out)?;
    writeln!(out, "     E F F E C T I V E   M O D A L   M A S S")?;
    writeln!(out)?;
    writeln!(
        out,
        "MODE NO.   X-COMPONENT     Y-COMPONENT     Z-COMPONENT     X-ROTATION      Y-ROTATION      Z-ROTATION"
    )?;
    writeln!(out)?;
    let mut totals = [0.0; 6];
    for (index, mode) in set.modes.iter().enumerate() {
        write!(out, "{:>7}", index + 1)?;
        for (j, value) in mode.effective_mass.iter().enumerate() {
            let scale = set.total_effective_mass[j].max(0.0);
            let value = if value.abs() < 1e-20 * scale {
                0.0
            } else {
                *value
            };
            totals[j] += value;
            write!(out, "  {}", format_e14_7(value))?;
        }
        writeln!(out)?;
    }
    write!(out, "TOTAL  ")?;
    for value in totals {
        write!(out, "  {}", format_e14_7(value))?;
    }
    writeln!(out)?;

    writeln!(out)?;
    writeln!(out, "     T O T A L   E F F E C T I V E   M A S S")?;
    writeln!(out)?;
    writeln!(
        out,
        "           X-COMPONENT     Y-COMPONENT     Z-COMPONENT     X-ROTATION      Y-ROTATION      Z-ROTATION"
    )?;
    writeln!(out)?;
    write!(out, "       ")?;
    for value in set.total_effective_mass {
        write!(out, "  {}", format_e14_7(value))?;
    }
    writeln!(out)?;
    writeln!(out)?;

    let mut fraction = [1.0; 6];
    for j in 0..6 {
        if set.total_effective_mass[j] > 0.0 {
            fraction[j] = totals[j] / set.total_effective_mass[j];
        }
    }
    writeln!(out)?;
    writeln!(out, "     F R A C T I O N   O F   T O T A L S")?;
    writeln!(out)?;
    writeln!(
        out,
        "           X-COMPONENT     Y-COMPONENT     Z-COMPONENT     X-ROTATION      Y-ROTATION      Z-ROTATION"
    )?;
    writeln!(out)?;
    write!(out, "       ")?;
    for value in fraction {
        write!(out, "  {}", format_e14_7(value))?;
    }
    writeln!(out)?;
    writeln!(out)?;

    // Mode shapes: `writehe.f` header followed by the regular displacement
    // block.  They are gated on `nprint > 0` (`arpack.c`) at the time of the
    // frequency step, and `nprint` persists across steps (`calinput.f` only
    // resets the flags of cards seen in the current step).  A *NODE PRINT in
    // a later step must not retroactively print the modes (`beamdy8`).
    if !model
        .steps
        .iter()
        .take(set.step + 1)
        .any(|step| !step.output.node_print.is_empty())
    {
        return Ok(());
    }
    let set_name = model
        .steps
        .iter()
        .take(set.step + 1)
        .flat_map(|step| step.output.node_print.iter())
        .next()
        .map(|request| node_set_name(model, &request.node_set))
        .unwrap_or_else(|| "NALL".to_string());
    let time = format_time(set.time);
    for (index, mode) in set.modes.iter().enumerate() {
        writeln!(out)?;
        writeln!(
            out,
            "                    E I G E N V A L U E    N U M B E R {:>5}",
            index + 1
        )?;
        writeln!(out)?;
        write!(
            out,
            "\n displacements (vx,vy,vz) for set {set_name} and time {time}\n\n"
        )?;
        // `printoutnode.f` writes `mi(2) >= 3` components for every mechanical
        // analysis (see the module documentation).
        for (node_index, node) in model.nodes.iter().enumerate() {
            let zero = [0.0; 3];
            let displacement = mode.displacements.get(node_index).copied().unwrap_or(zero);
            write!(out, "{:>10}", node.id)?;
            for value in displacement.iter() {
                write!(out, " {}", format_e12(*value))?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

/// `TRUE` when the step carries a temperature field (`ithermal` in
/// `printout.f`): a heat-transfer/coupled step, or a mechanical step with
/// `*TEMPERATURE` / initial temperatures.
fn step_has_temperature(model: &Model, step: usize) -> bool {
    if !model.initial_temperature.is_empty() {
        return true;
    }
    let Some(step) = model.steps.get(step) else {
        return false;
    };
    matches!(
        step.procedure,
        ccx_model::Procedure::HeatTransfer | ccx_model::Procedure::CoupledTemperatureDisplacement
    ) || !step.temperature.is_empty()
}

fn write_node_request<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
) -> io::Result<()> {
    let name = node_set_name(model, &request.node_set);
    let time = format_time(result.time);

    // An empty key list asks for the CalculiX defaults: U and RF.
    let keys: Vec<&str> = if request.keys.is_empty() {
        vec!["U", "RF"]
    } else {
        request.keys.iter().map(String::as_str).collect()
    };

    for key in keys {
        match key.to_ascii_uppercase().as_str() {
            "U" => {
                write!(
                    out,
                    "\n displacements (vx,vy,vz) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let zero = [0.0; 3];
                    let disp = result
                        .nodal
                        .displacements
                        .get(index)
                        .copied()
                        .unwrap_or(zero);
                    write!(out, "{:>10}", node.id)?;
                    for value in disp.iter() {
                        write!(out, " {}", format_e12(*value))?;
                    }
                    writeln!(out)?;
                }
            }
            "RF" => {
                write!(
                    out,
                    "\n forces (fx,fy,fz) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let zero = [0.0; 3];
                    let reaction = result.nodal.reactions.get(index).copied().unwrap_or(zero);
                    write!(out, "{:>10}", node.id)?;
                    for value in reaction.iter() {
                        write!(out, " {}", format_e12(*value))?;
                    }
                    writeln!(out)?;
                }
            }
            // `printout.f` formats 119/142 and `printoutnode.f` lines 58-93:
            // exactly three components with `(i10,1p,3(1x,e13.6))`, the same
            // as the displacement block.
            "V" => {
                write!(
                    out,
                    "\n velocities (vx,vy,vz) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let zero = [0.0; 3];
                    let velocity = result.nodal.velocities.get(index).copied().unwrap_or(zero);
                    write!(out, "{:>10}", node.id)?;
                    for value in velocity.iter() {
                        write!(out, " {}", format_e12(*value))?;
                    }
                    writeln!(out)?;
                }
            }
            "A" => {
                write!(
                    out,
                    "\n accelerations (ax,ay,az) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let zero = [0.0; 3];
                    let acceleration = result
                        .nodal
                        .accelerations
                        .get(index)
                        .copied()
                        .unwrap_or(zero);
                    write!(out, "{:>10}", node.id)?;
                    for value in acceleration.iter() {
                        write!(out, " {}", format_e12(*value))?;
                    }
                    writeln!(out)?;
                }
            }
            "NT" => {
                // `printoutnode.f` only has a temperature field when the step
                // carries one (`ithermal`); a mechanical deck that asks for
                // `NT` without any temperature writes no block (`rot4`).
                if !step_has_temperature(model, result.step) {
                    continue;
                }
                write!(out, "\n temperatures for set {name} and time {time}\n\n")?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let temperature = result.nodal.temperatures.get(index).copied().unwrap_or(0.0);
                    write!(out, "{:>10} {}", node.id, format_e12(temperature))?;
                    writeln!(out)?;
                }
            }
            "TS" => {
                write!(out, "\n temperatures for set {name} and time {time}\n\n")?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let temperature = result.nodal.temperatures.get(index).copied().unwrap_or(0.0);
                    write!(out, "{:>10} {}", node.id, format_e12(temperature))?;
                    writeln!(out)?;
                }
            }
            // --- fluid network blocks (`printout.f` / `printoutnodefluid.f`)
            "VF" => {
                write!(
                    out,
                    "\n velocities (vx,vy,vz) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let velocity = result
                        .nodal
                        .displacements
                        .get(index)
                        .copied()
                        .unwrap_or([0.0; 3]);
                    write!(out, "{:>10}", node.id)?;
                    for value in velocity.iter() {
                        write!(out, " {}", format_e12(*value))?;
                    }
                    writeln!(out)?;
                }
            }
            "TSF" => {
                write!(
                    out,
                    "\n static temperatures for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result.nodal.temperatures.get(index).copied().unwrap_or(0.0);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            "MF" => {
                write!(out, "\n mass flows for set {name} and time {time}\n\n")?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result
                        .nodal
                        .displacements
                        .get(index)
                        .map_or(0.0, |values| values[0]);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            "PN" => {
                write!(
                    out,
                    "\n network pressures (total pressure for gases, static pressure for liquids \
                     and fluid depth for channels) for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result
                        .nodal
                        .displacements
                        .get(index)
                        .map_or(0.0, |values| values[1]);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            // The CFD pressure is carried in the first reaction slot by
            // `ccx-solver::fluid` (there are no structural reactions in a
            // CFD step).
            "PSF" | "PS" => {
                write!(
                    out,
                    "\n static pressures for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result
                        .nodal
                        .reactions
                        .get(index)
                        .map_or(0.0, |values| values[0]);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            "PTF" => {
                write!(out, "\n total pressures for set {name} and time {time}\n\n")?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result
                        .nodal
                        .displacements
                        .get(index)
                        .map_or(0.0, |values| values[1]);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            "TTF" => {
                write!(
                    out,
                    "\n total temperatures for set {name} and time {time}\n\n"
                )?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let value = result.nodal.temperatures.get(index).copied().unwrap_or(0.0);
                    write!(out, "{:>10} {}", node.id, format_e12(value))?;
                    writeln!(out)?;
                }
            }
            "RFL" => {
                // `printoutnode.f` writes `(i10,1p,3(1x,e13.6))` but supplies
                // a single value, so Fortran prints one `e13.6` field.
                write!(out, "\n heat generation for set {name} and time {time}\n\n")?;
                for index in nodes_for_request(request, model) {
                    let Some(node) = model.nodes.get(index) else {
                        continue;
                    };
                    let flux = result
                        .nodal
                        .reactions
                        .get(index)
                        .map(|values| values[0])
                        .unwrap_or(0.0);
                    write!(out, "{:>10} {}", node.id, format_e12(flux))?;
                    writeln!(out)?;
                }
            }
            _ => {}
        }

        // `TOTALS=YES` (nodeprints.f lines 144-145 sets `prlab(5)='T'`):
        // `printout.f` lines 219-243 writes the sum of the selected nodes
        // after the per-node rows.  `TOTALS=ONLY` and the element totals are
        // not represented by [`OutputRequest`] yet.
        if request.totals {
            match key.to_ascii_uppercase().as_str() {
                "RF" => {
                    let mut total = [0.0f64; 3];
                    for index in nodes_for_request(request, model) {
                        if let Some(reaction) = result.nodal.reactions.get(index) {
                            for (sum, value) in total.iter_mut().zip(reaction) {
                                *sum += value;
                            }
                        }
                    }
                    write!(
                        out,
                        "\n total force (fx,fy,fz) for set {name} and time {time}\n\n      "
                    )?;
                    for value in total {
                        write!(out, " {}", format_e12(value))?;
                    }
                    writeln!(out)?;
                }
                "RFL" => {
                    let total: f64 = nodes_for_request(request, model)
                        .into_iter()
                        .filter_map(|index| result.nodal.reactions.get(index))
                        .map(|reaction| reaction[0])
                        .sum();
                    write!(
                        out,
                        "\n total heat generation for set {name} and time {time}\n\n      "
                    )?;
                    writeln!(out, " {}", format_e12(total))?;
                }
                _ => {}
            }
        }
    }
    Ok(())
}

fn write_element_request<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
) -> io::Result<()> {
    let keys: Vec<&str> = if request.keys.is_empty() {
        vec!["S"]
    } else {
        request.keys.iter().map(String::as_str).collect()
    };
    for key in keys {
        match key.to_ascii_uppercase().as_str() {
            // `printout.f` format 106 / 107 / 109 and `printoutint.f` 402 /
            // 458 / 555: the three blocks share the integration point layout.
            "S" => write_integration_points(out, model, result, request, IpField::Stress)?,
            "SVF" => write_viscous_stress_request(out, model, result, request)?,
            "E" => write_integration_points(out, model, result, request, IpField::Strain)?,
            "ENER" => write_integration_points(out, model, result, request, IpField::Energy)?,
            "HFL" => write_heat_flux_request(out, model, result, request)?,
            "CENT" => write_centrifugal_request(out, model, result, request)?,
            _ => {}
        }
    }
    Ok(())
}

/// `S` (stresses), `E` (strains) or `ENER` (internal energy density) block.
///
/// All three are written per integration point with
/// `(i10,1x,i3,1p,6(1x,e13.6))` in `printoutint.f`; the energy block only
/// supplies one value, so Fortran stops after the first field.
///
/// A plane/axisymmetric element is expanded to a solid by `gen3delem.f`
/// (`CPE4` → `C3D8`, `CPE8` → `C3D20`, `CPE8R` → `C3D20R`, ...), so
/// `printoutint.f` sees the integration points of the *expanded* element and
/// prints two or three through-thickness layers of the two dimensional
/// values (`../test/planestrain.dat.ref`, `planestrain2.dat.ref`). The layers
/// are emitted here by repeating the in-plane integration points, layer by
/// layer, matching the `gauss3d2`/`gauss3d3`/`gauss3d8` ordering (zeta
/// outermost). The out-of-plane shear components of the mirrored layer are
/// not sign-flipped: the two dimensional formulation does not produce them
/// (they are zero), whereas CalculiX's expanded solution only has round-off
/// there.
fn write_integration_points<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
    field: IpField,
) -> io::Result<()> {
    let name = element_set_name(model, &request.element_set);
    let time = format_time(result.time);
    write!(
        out,
        "\n {} for set {name} and time {time}\n\n",
        field.header()
    )?;

    let by_element: HashMap<usize, &ElementResult> = result
        .elements
        .iter()
        .map(|entry| (entry.element, entry))
        .collect();

    for index in element_indices(model, request) {
        let Some(element) = model.elements.get(index) else {
            continue;
        };
        let Some(element_result) = by_element.get(&index) else {
            continue;
        };
        let per_layer = element_result.integration_points.len();
        let layers = expansion_layers(&element.etype, per_layer);
        for layer in 0..layers {
            for (ip, point) in element_result.integration_points.iter().enumerate() {
                write!(out, "{:>10} {:>3}", element.id, layer * per_layer + ip + 1)?;
                for value in field.values(point) {
                    write!(out, " {}", format_e12(*value))?;
                }
                writeln!(out)?;
            }
        }
    }
    Ok(())
}

/// Number of through-thickness layers that `printoutint.f` sees for a two
/// dimensional element after `gen3delem.f` (`mint3d` of the expanded
/// element divided by the in-plane integration points).
fn expansion_layers(etype: &ccx_model::ElementType, per_layer: usize) -> usize {
    use ccx_model::ElementType::*;
    let expanded = match etype {
        CPS3 | CPE3 | CAX3 => 2,
        CPS4 | CPE4 | CAX4 => 8,
        CPS4R | CPE4R | CAX4R => 1,
        CPS6 | CPE6 | CAX6 => 9,
        CPS8 | CPE8 | CAX8 => 27,
        CPS8R | CPE8R | CAX8R => 8,
        _ => return 1,
    };
    if per_layer == 0 || expanded <= per_layer || !expanded.is_multiple_of(per_layer) {
        return 1;
    }
    expanded / per_layer
}

/// `CENT` block: `centrifugal force(element,omega square)`.
///
/// `printout.f` format 140 and `printoutelem.f` lines 135-154: one line per
/// element of the requested set with the element number and the `omega^2`
/// of the centrifugal body load acting on it (`xbody(1,.)` of the first
/// `*DLOAD, CENTRIF` that covers the element, `0` when there is none).
fn write_centrifugal_request<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
) -> io::Result<()> {
    let name = element_set_name(model, &request.element_set);
    let time = format_time(result.time);
    write!(
        out,
        "\n centrifugal force(element,omega square) for set {name} and time {time}\n\n"
    )?;

    let dloads = model
        .steps
        .get(result.step)
        .map(|step| step.dload.as_slice())
        .unwrap_or(&[]);

    for index in element_indices(model, request) {
        let Some(element) = model.elements.get(index) else {
            continue;
        };
        let omega2 = dloads
            .iter()
            .find_map(|load| match load {
                ccx_model::Dload::Centrifugal {
                    elements, omega2, ..
                } if elements.contains(&index) => Some(*omega2),
                _ => None,
            })
            .unwrap_or(0.0);
        write!(out, "{:>10} {}", element.id, format_e12(omega2))?;
        writeln!(out)?;
    }
    Ok(())
}

/// Element indices iterated for an `*EL PRINT`: the selected set, or all
/// elements (`printout.f` falls back to `nset+1`, i.e. no output, but the
/// port keeps the historical "all elements" fallback documented in the
/// module header).
fn element_indices(model: &Model, request: &OutputRequest) -> Vec<usize> {
    match request.element_set.as_deref() {
        Some(set) => set.to_vec(),
        None => (0..model.elements.len()).collect(),
    }
}

/// `HFL` block: the heat flux at the integration points.
///
/// `SVF` viscous-stress block of `printoutfluidfem.f` format 106.
///
/// The header reproduces the fixed-form continuation artefact of the
/// reference (`sz    z`, four blanks between the two `z` characters), and
/// every integration point is written with `(i10,1x,i3,1p,6(1x,e13.6))`.
///
/// The data come from [`StepResult::elements`] like the structural `S`
/// block.  `ccx-cfd` currently exposes nodal stresses only
/// (`CfdResult::stress`), so the solver must copy its integration-point
/// values into the result set before this block can be emitted; the
/// `VSTRES` FRD block uses the nodal array through
/// [`crate::FrdExtraResult::cfd_stress`].
fn write_viscous_stress_request<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
) -> io::Result<()> {
    let name = element_set_name(model, &request.element_set);
    let time = format_time(result.time);
    write!(
        out,
        "\n viscous stresses (elem, integ.pnt.,sxx,syy,sz    z,sxy,sxz,syz) for set {name} and time {time}\n\n"
    )?;
    let by_element: HashMap<usize, &ElementResult> = result
        .elements
        .iter()
        .map(|entry| (entry.element, entry))
        .collect();
    for index in element_indices(model, request) {
        let Some(element) = model.elements.get(index) else {
            continue;
        };
        let Some(element_result) = by_element.get(&index) else {
            continue;
        };
        for (ip, point) in element_result.integration_points.iter().enumerate() {
            write!(out, "{:>10} {:>3}", element.id, ip + 1)?;
            for value in point.stress {
                write!(out, " {}", format_e12(value))?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

/// `printoutint.f` writes `(i10,1x,i3,1p,3(1x,e13.6))` with `qfx(1..3)`,
/// i.e. `q = -k grad(T)`.  The values are stored in
/// [`ccx_model::IntegrationPointResult::stress`]`[0..3]` by the heat driver
/// (documented there).
fn write_heat_flux_request<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
    request: &OutputRequest,
) -> io::Result<()> {
    let name = element_set_name(model, &request.element_set);
    let time = format_time(result.time);
    write!(
        out,
        "\n heat flux (elem, integ.pnt.,qx,qy,qz) for set {name} and time {time}\n\n"
    )?;
    let by_element: HashMap<usize, &ElementResult> = result
        .elements
        .iter()
        .map(|entry| (entry.element, entry))
        .collect();
    for index in element_indices(model, request) {
        let Some(element) = model.elements.get(index) else {
            continue;
        };
        let Some(element_result) = by_element.get(&index) else {
            continue;
        };
        for (ip, point) in element_result.integration_points.iter().enumerate() {
            write!(out, "{:>10} {:>3}", element.id, ip + 1)?;
            for value in point.stress.iter().take(3) {
                write!(out, " {}", format_e12(*value))?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

/// CalculiX/`printf` scientific format `% .6E`: `" 1.234567E+00"`.
pub fn format_e12(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v:>12}");
    }
    let s = format!("{:.6e}", v.abs());
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return s;
    };
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let sign = if v.is_sign_negative() { '-' } else { ' ' };
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    format!("{sign}{mantissa}E{exp_sign}{:02}", exponent.abs())
}

/// Fortran `e14.7` (scale factor 1): `" 0.1602493E+12"`.
///
/// Used by `writeev.f`/`effectivemodalmass.f`
/// (`write(5,'(i7,4(2x,e14.7))')`).
pub fn format_e14_7(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v:>14}");
    }
    let sign = if v.is_sign_negative() { '-' } else { ' ' };
    let a = v.abs();
    if a == 0.0 {
        return format!("{sign}0.0000000E+00");
    }
    let s = format!("{a:.7e}");
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return format!("{v:>14}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0) + 1;
    let mantissa: f64 = mantissa.parse().unwrap_or(0.0) / 10.0;
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let body = format!("{sign}{mantissa:.7}E{exp_sign}{:02}", exponent.abs());
    if body.len() >= 14 {
        body
    } else {
        format!("{body:>14}")
    }
}

/// Fortran `e20.13` (scale factor 1): `" 0.1300000000000E+05"`.
///
/// Used by the `writepf.f` participation-factor header
/// (`' ... F R E Q U E N C Y   ',e20.13,' (CYCLES/TIME)'`).
pub fn format_e20_13(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v:>20}");
    }
    let sign = if v.is_sign_negative() { '-' } else { ' ' };
    let a = v.abs();
    if a == 0.0 {
        return format!("{sign}0.0000000000000E+00");
    }
    let s = format!("{a:.13e}");
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return format!("{v:>20}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0) + 1;
    let mantissa: f64 = mantissa.parse().unwrap_or(0.0) / 10.0;
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let body = format!("{sign}{mantissa:.13}E{exp_sign}{:02}", exponent.abs());
    if body.len() >= 20 {
        body
    } else {
        format!("{body:>20}")
    }
}

/// CalculiX/`printf` fixed format `% .6F`: `" 1.234567"`.
pub fn format_f6(v: f64) -> String {
    let body = format!("{v:.6}");
    if v.is_sign_negative() {
        body
    } else {
        format!(" {body}")
    }
}

/// Fortran `E14.7` with scale factor 0: `" 0.1000000E+01"`.
pub(crate) fn format_time(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v:>14}");
    }
    let sign = if v.is_sign_negative() { '-' } else { ' ' };
    let a = v.abs();
    if a == 0.0 {
        return format!("{sign}0.0000000E+00");
    }
    let s = format!("{a:.7e}");
    let Some((mantissa, exponent)) = s.split_once('e') else {
        return format!("{v:>14}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0) + 1;
    let mantissa: f64 = mantissa.parse().unwrap_or(0.0) / 10.0;
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let body = format!("{sign}{mantissa:.7}E{exp_sign}{:02}", exponent.abs());
    if body.len() >= 14 {
        body
    } else {
        format!("{body:>14}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scientific_format_matches_c() {
        assert_eq!(format_e12(0.0), " 0.000000E+00");
        assert_eq!(format_e12(1.0), " 1.000000E+00");
        assert_eq!(format_e12(-1.5), "-1.500000E+00");
        assert_eq!(format_e12(-0.0), "-0.000000E+00");
        assert_eq!(format_e12(1.724138e-6), " 1.724138E-06");
        assert_eq!(format_e12(-1.0e-120), "-1.000000E-120");
    }

    #[test]
    fn eigenvalue_format_matches_fortran() {
        assert_eq!(format_e14_7(0.0), " 0.0000000E+00");
        assert_eq!(format_e14_7(0.1602493e12), " 0.1602493E+12");
        assert_eq!(format_e14_7(0.6371156e5), " 0.6371156E+05");
        assert_eq!(format_e14_7(-0.2316106e-21), "-0.2316106E-21");
    }

    #[test]
    fn time_format_matches_fortran() {
        assert_eq!(format_time(0.0), " 0.0000000E+00");
        assert_eq!(format_time(1.0), " 0.1000000E+01");
        assert_eq!(format_time(0.1), " 0.1000000E+00");
        assert_eq!(format_time(1.0e-3), " 0.1000000E-02");
    }

    #[test]
    fn model_section_prints_are_converted() {
        let mut model = Model::default();
        let mut step = ccx_model::Step::default();
        step.section_print.push(ccx_model::SectionPrintRequest {
            name: "S1".to_string(),
            surface: "SURF".to_string(),
            labels: vec!["SOF".to_string(), "SOM".to_string()],
            frequency: Some(2),
        });
        step.section_print.push(ccx_model::SectionPrintRequest {
            name: "S2".to_string(),
            surface: "HOT".to_string(),
            labels: vec!["FLUX".to_string()],
            frequency: None,
        });
        model.steps.push(step);
        let requests = section_prints_from_model(&model);
        assert_eq!(requests.len(), 2);
        assert_eq!(requests[0].surface, "SURF");
        assert!(!requests[0].flux);
        assert_eq!(requests[0].frequency, 2);
        assert!(requests[1].flux);
        assert_eq!(requests[1].frequency, 1);
    }

    /// In-plane element types are expanded to the solid element of
    /// `gen3delem.f`; the layer count is `mint3d` divided by the in-plane
    /// integration points.
    #[test]
    fn plane_elements_expand_to_the_expected_layer_count() {
        use ccx_model::ElementType::*;
        for (etype, per_layer, layers) in [
            (CPE4, 4, 2),
            (CPS8R, 4, 2),
            (CPE8, 9, 3),
            (CAX8R, 4, 2),
            (CPE3, 1, 2),
            (CPS4R, 1, 1),
        ] {
            assert_eq!(expansion_layers(&etype, per_layer), layers, "{etype:?}");
        }
        // Three dimensional elements are never expanded.
        assert_eq!(expansion_layers(&C3D20, 8), 1);
        assert_eq!(expansion_layers(&C3D8, 8), 1);
    }

    #[test]
    fn harmonic_frequency_splits_dof_displacements() {
        let dofs = [
            [1.0, -1.0],
            [2.0, -2.0],
            [3.0, -3.0],
            [4.0, -4.0],
            [5.0, -5.0],
            [6.0, -6.0],
        ];
        let response = HarmonicFrequency::from_dofs(10.0, vec![5.0], vec![[1.0, 0.0]], &dofs, 2);
        assert_eq!(
            response.real_displacement,
            vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
        );
        assert_eq!(
            response.imaginary_displacement,
            vec![[-1.0, -2.0, -3.0], [-4.0, -5.0, -6.0]]
        );
    }
}
