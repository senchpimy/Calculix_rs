//! Writer for the CalculiX `.frd` ASCII result file.
//!
//! The file follows the structure produced by `src/frd.c`, `src/frdheader.c`,
//! `src/frdvector.c` and `src/frdselect.c`:
//!
//! ```text
//!     1C
//!     1UUSER ...
//!     2C                            40                                     1
//!  -1         1 1.00000E+00 1.00000E+00 0.00000E+00
//!  -3
//!     3C                             2                                     1
//!  -1         1    1    0    1
//!  -2         1         2         3         4         5         6         7         8
//!  -3
//!     1PSTEP                         1           1           1
//!   100CL  101 1.00000E-04          40                     0    1           1
//!  -4  DISP        4    1
//!  -5  D1          1    2    1    0
//! ...
//! ```
//!
//! Element type codes follow `src/frd.c` (the classic FRD/CGX numbering):
//!
//! | code | element |
//! |-----:|---------|
//! | 1 | 8-node brick (`C3D8`, `C3D8R`, `C3D8I`) |
//! | 2 | 6-node wedge (`C3D6`) |
//! | 3 | 4-node tetra (`C3D4`) |
//! | 4 | 20-node brick (`C3D20`, `C3D20R`) |
//! | 5 | 15-node wedge (`C3D15`) |
//! | 6 | 10-node tetra (`C3D10`) |
//! | 7 | 3-node triangle (`CPS3`, `CPE3`, `S3`) |
//! | 8 | 6-node triangle (`CPS6`, `CPE6`, `S6`) |
//! | 9 | 4-node quadrilateral (`CPS4*`, `CPE4*`, `S4*`) |
//! | 10 | 8-node quadrilateral (`CPS8*`, `CPE8*`, `S8*`) |
//! | 11 | 2-node beam/truss (`T2D2`, `T3D2`, `B21`, `B31*`) |
//! | 12 | 3-node beam (`B22`, `B32*`) |
//!
//! # 1-D/2-D elements
//!
//! Like `src/frd.c`, the mesh is written after `src/gen3delem.f` expanded the
//! 1-D/2-D elements to volume elements (see [`crate::expand`]).  `OUTPUT=2D`
//! on the `*NODE FILE`/`*EL FILE` card switches back to the compact
//! connectivity; [`crate::expand::three_dimensional_output`] decides which one
//! applies.
//!
//! # Result blocks
//!
//! Blocks are request driven, exactly like the `filab` tests of `src/frd.c`:
//! `DISP` for `U`, `FORC` for `RF`, `NDTEMP` for `NT`, `VELO` for `V`, `ACCE`
//! for `A`, `STRESS` for `S`, `TOSTRAIN` for `E`, `ENER` for `ENER`, `FLUX`
//! for `HFL`, and `ERROR` for `ERR`.  A stress request also enables the error
//! estimator unless the same card carries `NOE` (`src/noelfiles.f`, "stress
//! request automatically induces stress error request").
//!
//! Network/channel decks also get the scalar blocks of `src/frd.c`:
//! `TOTEMP`/`TT`, `MAFLOW`/`MF`, `TOPRES`/`PT`, `STPRES`/`PS`,
//! `DEPTH`/`DEPT`, `HCRIT`/`HCRI` and `STTEMP`/`TS`.  Three-dimensional CFD
//! (`F3D*`) uses the blocks of `src/frdfluidfem.f`: `V3DF` for `VF`, `PS3DF`
//! for `PSF`, `TS3DF` for `TSF`, `VSTRES` for `SVF` and `TURB3DF` for `TURB`
//! (the latter two read [`FrdExtraResult::cfd_stress`] /
//! [`FrdExtraResult::cfd_turbulence`], the `CfdResult` arrays); the CFD mesh
//! has the blank `2C`/`3C` entity count of that file.
//!
//! Point elements (`SPRING2`/`SPRINGA`, `DASHPOTA`, `GAPUNI`) are written as
//! two-node FRD type 11 records like `src/frd.c`; `SPRING1`, `MASS` and
//! `DCOUP3D` are not stored as elements (their nodes are kept in the mesh).
//! The implicit `SPRING`/`MASS`/`DASHPOT` materials of `springs.f` /
//! `dashpots.f` / `masss.f` are added to the `1UMAT` header after the
//! `*MATERIAL` entries.
//!
//! `NSET=`/`ELSET=` and `FREQUENCY=` are honoured per block.  For expanded
//! 1-D/2-D meshes an `NSET=` selects every generated node whose owner belongs
//! to the set, and an `ELSET=` restricts the element-derived nodal blocks to
//! the nodes of the selected source elements.
//!
//! `nonlingeo.c` gates all of this output on one global `jprint`/`jout[0]`
//! counter: the last explicit `FREQUENCY=` of a step wins, and a later output
//! card without the parameter keeps it (`src/noelfiles.f` does not reset
//! `jout`).  A request stored with the parser default `1` therefore inherits
//! the largest explicit frequency of its step; this reproduces the
//! `dashpot5`/`dashpot6` energy blocks every ten increments and the single
//! final `beamexpdy1` block.
//!
//! The values are written per node (extrapolated with
//! [`crate::extrapolate`]), because that is what `src/extrapolate.f` and
//! `src/frdselect.c` produce.  [`FrdOptions::stress_per_integration_point`]
//! restores the old per-integration-point layout of [`write_frd`] for callers
//! that need it.
//!
//! Deviations, kept deliberately small and documented:
//!
//! * The descriptive `1U*` header lines use fixed, deterministic date/time and
//!   host strings (CalculiX fills in the current wall clock).
//! * `NodalResults` carries no rotational DOFs.  Reactions of expanded nodes
//!   therefore use the owner-node translation; the circumferential
//!   distribution and the moment part of a beam/shell reaction cannot be
//!   recovered.  The sum over a beam/shell expansion group equals the
//!   source-node reaction.
//! * Expanded displacements also use the owner-node translation.  The
//!   through-thickness/beam-section stress *is* recovered from the solver's
//!   section-point results (see [`crate::extrapolate`]).
//! * `HCRIT` is written as zero when requested: the network solution does not
//!   carry the critical depth yet.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use ccx_model::{ElementFamily, ElementType, Model, ModelIndex, OutputRequest, StepResult};

use crate::contact::ContactFrdBlock;
use crate::expand::{
    OutNode, OutputMesh, build_output_mesh, output_material_names, three_dimensional_output,
};
use crate::extrapolate::{
    Extrapolation, nodal_energy_on_mesh, nodal_strain_on_mesh, nodal_stress_on_mesh,
};

/// Options for the `.frd` writer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FrdOptions {
    /// Extrapolation method used for the nodal result blocks.
    pub method: Extrapolation,
    /// Write a `DISP` block per result (default `true`).
    pub write_displacements: bool,
    /// Write a `STRESS`/`TOSTRAIN`/`ERROR` block per result (default `true`).
    pub write_stress: bool,
    /// Write one stress record per element integration point instead of
    /// extrapolating to the nodes (legacy layout of [`write_frd`]).
    pub stress_per_integration_point: bool,
    /// Force the 3-D expansion on (`Some(true)`) or off (`Some(false)`);
    /// `None` follows the `*NODE FILE`/`*EL FILE` requests.
    pub expand: Option<bool>,
}

impl Default for FrdOptions {
    fn default() -> Self {
        Self {
            method: Extrapolation::NodalAverage,
            write_displacements: true,
            write_stress: true,
            stress_per_integration_point: false,
            expand: None,
        }
    }
}

/// Fixed descriptive header date (deterministic output).
const FRD_DATE: &str = "01.january.2024";
/// Fixed descriptive header time (deterministic output).
const FRD_TIME: &str = "00:00:00";
/// Fixed compile-time description (deterministic output).
const FRD_COMPILETIME: &str = "Rust port of CalculiX";

/// Extra nodal result blocks that are not part of
/// [`ccx_model::StepResult`] yet.
///
/// `PEEQ` and `SDV` are requested through `*EL FILE`/`*NODE FILE` (and
/// `*CONTACT FILE`), but the port's result set carries neither the equivalent
/// plastic strain nor the internal state variables.  A caller that has them
/// (for example a material module) supplies one [`FrdExtraResult`] per
/// increment; the writer then emits the `PE` and `SDV` blocks with the exact
/// `src/frd.c` layout.  A request without data writes nothing (the block is
/// not fabricated).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FrdExtraResult {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Equivalent plastic strain per model node (`epn` of `src/frd.c`).
    pub peeq: Option<Vec<f64>>,
    /// Accumulated ductile damage per model node (`damn` of `src/frd.c`,
    /// written as the `DAM` block for `DUCT`).
    pub damage: Option<Vec<f64>>,
    /// Precomputed `ERROR` values per model node, e.g.
    /// [`crate::error_estimator::expanded_error_on_source`] for a compact
    /// `OUTPUT=2D` deck solved on the expanded mesh.
    pub error: Option<Vec<f64>>,
    /// Internal state variables per model node (`xstaten`, `nstate` values
    /// each, in the order written by the `SDV` block).
    pub sdv: Option<Vec<Vec<f64>>>,
    /// CFD nodal viscous stress `[sxx, syy, szz, sxy, syz, szx]` per model
    /// node (`ccx_cfd::CfdResult::stress`), the data of the `VSTRES` block
    /// requested with `SVF` (`src/frdfluidfem.f`).
    pub cfd_stress: Option<Vec<[f64; 6]>>,
    /// CFD turbulence fields per model node: `[K, OM, NUT, Y+, U+]`
    /// (`ccx_cfd::CfdTurbulence`), the data of `TURB3DF`.
    pub cfd_turbulence: Option<Vec<[f64; 5]>>,
    /// Network static temperature per model node (`STTEMP` / `TS`),
    /// e.g. from `ccx_solver::fluid::NetworkSolution::static_temperature`.
    ///
    /// `StepResult` currently packs only one temperature in
    /// `nodal.displacements[2]` (total for `*NODE FILE,TT` decks, static
    /// otherwise) and always stores total temperature in
    /// `nodal.temperatures`, so the solver/CLI can supply the static field
    /// for `STTEMP` here.  When absent, `STTEMP` falls back to
    /// `nodal.displacements[2]`.
    pub network_static_temperature: Option<Vec<f64>>,
}

/// Write a CalculiX `.frd` ASCII file using the default options.
pub fn write_frd(path: &Path, model: &Model, results: &[StepResult]) -> io::Result<()> {
    write_frd_with_modes(path, model, results, &[], &FrdOptions::default())
}

/// Write a `.frd` file that also contains the `*FREQUENCY` mode shapes.
pub fn write_frd_with_modes(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[crate::dat::ModalSet],
    opts: &FrdOptions,
) -> io::Result<()> {
    write_frd_with_outputs(path, model, results, modes, opts, &[], &[])
}

/// Write a `.frd` file with contact (`CONTACT`) and extra nodal (`PE`, `SDV`)
/// blocks.
///
/// `contact` holds one [`ContactFrdBlock`] per increment with solved contact
/// data; `extra` holds the equivalent plastic strain, internal state
/// variables and the CFD `VSTRES`/`TURB3DF` arrays.  All are optional and
/// request driven: a contact block is written only for an increment of a step
/// whose `*CONTACT FILE` requests `CSTRESS`/`CDIS`, and a
/// `PE`/`SDV`/`VSTRES`/`TURB3DF` block only when the step contains the
/// corresponding `*EL FILE`/`*NODE FILE` key.
#[allow(clippy::too_many_arguments)]
pub fn write_frd_with_outputs(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[crate::dat::ModalSet],
    opts: &FrdOptions,
    contact: &[ContactFrdBlock],
    extra: &[FrdExtraResult],
) -> io::Result<()> {
    write_frd_with_harmonics(path, model, results, modes, &[], opts, contact, extra)
}

/// Write a `.frd` file from an already expanded model and result set.
///
/// `model` must be the `ccx-expand::ExpandedModel::model` (all elements are
/// solids/pass-through) and `results` are indexed by that model.  The writer
/// then does **not** run its own 1-D/2-D expansion; the expanded mesh and the
/// expanded-indexed stresses/displacements are written directly.  This is the
/// hand-off the CLI can use once it asks the solver for the expanded job
/// (`solve_procedures_with_extras_expanded`).
pub fn write_frd_expanded(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    opts: &FrdOptions,
) -> io::Result<()> {
    write_frd_expanded_with_outputs(path, model, results, opts, &[], &[])
}

/// [`write_frd_expanded`] with contact and extra nodal blocks.
pub fn write_frd_expanded_with_outputs(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    opts: &FrdOptions,
    contact: &[ContactFrdBlock],
    extra: &[FrdExtraResult],
) -> io::Result<()> {
    // No source 1-D/2-D element remains in the expanded model, so the
    // ordinary writer is already a pass-through.  A composite shell expands
    // to one brick per layer; if the hand-off collapsed the layer
    // connectivities (all layer bricks pointing at the same block), repair
    // them from the still-present generated nodes before writing.  Compute
    // the repairs first so the common case does not clone the whole model.
    let repairs = collapsed_layer_repairs(model);
    let repaired = if repairs.is_empty() {
        None
    } else {
        let mut clone = model.clone();
        for (element, nodes) in repairs {
            clone.elements[element].nodes = nodes;
        }
        Some(clone)
    };
    let model_ref = repaired.as_ref().unwrap_or(model);
    write_frd_with_outputs(path, model_ref, results, &[], opts, contact, extra)
}

/// Restore the per-layer connectivity of a composite shell whose layer bricks
/// were collapsed onto the last layer block.
///
/// `ExpandedModel` allocates `base, base+3, ..., base+3·(layers+1)` node
/// blocks per source node.  When the expanded-FRD hand-off uses one
/// `element_slot` for all layers, the layer bricks share the last block's
/// connectivity.  The preceding blocks are still in `model.nodes`; only the
/// connectivity needs the `-3·(layers-1-i)` shift.
fn collapsed_layer_repairs(model: &Model) -> Vec<(usize, Vec<usize>)> {
    use std::collections::HashMap;
    let ids = |element: &ccx_model::Element| -> Vec<i32> {
        element
            .nodes
            .iter()
            .map(|&node| model.nodes.get(node).map(|n| n.id).unwrap_or(-1))
            .collect()
    };
    let mut groups: HashMap<Vec<i32>, Vec<usize>> = HashMap::new();
    for (index, element) in model.elements.iter().enumerate() {
        if element.nodes.is_empty() {
            continue;
        }
        groups.entry(ids(element)).or_default().push(index);
    }
    let mut repairs = Vec::new();
    for group in groups.values().filter(|group| group.len() > 1) {
        let layers = group.len();
        let last = *group.last().expect("non-empty");
        let base_ids = ids(&model.elements[last]);
        for (position, &element_index) in group.iter().enumerate().take(layers - 1) {
            let offset = -3 * (layers - 1 - position) as i32;
            let shifted: Option<Vec<usize>> = base_ids
                .iter()
                .map(|id| model.node_map.get(&(id + offset)).copied())
                .collect();
            if let Some(shifted) = shifted {
                repairs.push((element_index, shifted));
            }
        }
    }
    repairs
}

/// Write a `.frd` file including the `*STEADY STATE DYNAMICS` response.
///
/// For every excitation frequency the real response is written first with
/// the regular block labels (`DISP`, ...) and then the imaginary response
/// with the `I` suffix (`DISPI`, ...), exactly the two `frd` calls of
/// `src/steadystate.c` (`mode=-1` then `mode=0`).  The port's harmonic
/// result set carries displacements only, so the imaginary stress blocks
/// are not fabricated.
#[allow(clippy::too_many_arguments)]
pub fn write_frd_with_harmonics(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    modes: &[crate::dat::ModalSet],
    harmonic: &[crate::dat::HarmonicSet],
    opts: &FrdOptions,
    contact: &[ContactFrdBlock],
    extra: &[FrdExtraResult],
) -> io::Result<()> {
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    write_frd_to(
        &mut out, model, results, modes, harmonic, opts, contact, extra,
    )?;
    out.flush()
}

/// Write a CalculiX `.frd` ASCII file with results extrapolated to the nodes.
///
/// Kept for backwards compatibility; identical to [`write_frd`] (the nodal
/// layout is now the default).
pub fn write_frd_nodal(
    path: &Path,
    model: &Model,
    results: &[StepResult],
    opts: &FrdOptions,
) -> io::Result<()> {
    write_frd_with_modes(path, model, results, &[], opts)
}

/// Node/element selection of one output request.
///
/// CalculiX stores the set name in the `filab` string and `src/frdset.c`
/// filters the result block to the nodes of that set.  Element sets are kept
/// as well: for the element-derived nodal blocks (`S`, `E`, `ENER`, `ERR`,
/// `HFL`) a node is written when it belongs to an element of the selected set.
#[derive(Debug, Clone, Default)]
struct Selection {
    node_set: Option<Vec<usize>>,
    element_set: Option<Vec<usize>>,
}

impl Selection {
    fn from_request(request: &OutputRequest) -> Self {
        Self {
            node_set: request.node_set.clone(),
            element_set: request.element_set.clone(),
        }
    }
}

/// What a step asks the `.frd` writer to store (`src/noelfiles.f`).
///
/// Each entry stores the selection of the request that activated it, so
/// `NSET=`/`ELSET=` are honoured per block.  `None` means "not requested".
#[derive(Debug, Clone, Default)]
struct Requests {
    disp: Option<Selection>,
    force: Option<Selection>,
    velocity: Option<Selection>,
    acceleration: Option<Selection>,
    temperature: Option<Selection>,
    stress: Option<Selection>,
    strain: Option<Selection>,
    mechanical_strain: Option<Selection>,
    thermal_strain: Option<Selection>,
    energy: Option<Selection>,
    flux: Option<Selection>,
    error: Option<Selection>,
    /// Net flow through network/channel elements (`MF`).
    network_flow: Option<Selection>,
    /// Total pressure (`PT`) and static pressure/depth (`PS`/`DEPT`).
    network_pressure: Option<Selection>,
    network_total_pressure: Option<Selection>,
    network_depth: Option<Selection>,
    network_critical_depth: Option<Selection>,
    /// Total temperature (`TT` -> `TOTEMP`).
    network_total_temperature: Option<Selection>,
    /// Static temperature (`TS` -> `STTEMP`).
    network_static_temperature: Option<Selection>,
    /// CFD velocity (`VF` -> `V3DF`).
    cfd_velocity: Option<Selection>,
    /// CFD static pressure (`PSF` -> `PS3DF`).
    cfd_pressure: Option<Selection>,
    /// CFD static temperature (`TSF` -> `TS3DF`).
    cfd_temperature: Option<Selection>,
    /// CFD viscous stress (`SVF` -> `VSTRES`).
    cfd_stress: Option<Selection>,
    /// CFD turbulence fields (`TURB` -> `TURB3DF`).
    cfd_turbulence: Option<Selection>,
    /// `*CONTACT FILE` with `CSTRESS`/`CDIS` (`CONT` -> `CONTACT`).
    contact: Option<Selection>,
    /// Equivalent plastic strain (`PEEQ` -> `PE`).
    peeq: Option<Selection>,
    /// Ductile damage (`DUCT` -> `DAM`).
    ductile_damage: Option<Selection>,
    /// Internal state variables (`SDV`).
    sdv: Option<Selection>,
}

impl Requests {
    fn from_step(model: &Model, step: usize, increment: usize, is_last: bool) -> Self {
        // A model without any step has no output requests; keep the historic
        // behaviour of writing displacements and stresses for such synthetic
        // models (not reachable from a valid CalculiX deck).
        if model.steps.is_empty() {
            return Requests {
                disp: Some(Selection::default()),
                stress: Some(Selection::default()),
                ..Requests::default()
            };
        }
        let mut requests = Requests::default();
        let current_step = step;
        let Some(step) = model.steps.get(step) else {
            return requests;
        };
        // `nonlingeo.c` gates all FRD/DAT output on one global `jprint` /
        // `jout[0]` counter: the last `FREQUENCY=` read from any output card
        // of the step wins, and a later card without `FREQUENCY=` keeps that
        // value (`..src/noelfiles.f` does not reset `jout`).  `ccx-model`
        // stores the default `1` for a card without the parameter, so a
        // request at frequency 1 inherits the largest explicit frequency of
        // the step.  This is what makes `dashpot5`/`dashpot6` write the FRD
        // energy at increments 10, 20, ... (their `*EL FILE` has no
        // `FREQUENCY=`) and `beamexpdy1` only at its final increment.
        let step_frequency = step
            .output
            .node_print
            .iter()
            .chain(step.output.el_print.iter())
            .chain(step.output.node_file.iter())
            .chain(step.output.el_file.iter())
            .map(|request| request.frequency)
            .max()
            .unwrap_or(1);
        let effective = |frequency: usize| {
            if frequency == 1 && step_frequency > 1 {
                step_frequency
            } else {
                frequency
            }
        };
        // `filab` is persistent across steps: a step without a *NODE FILE /
        // *EL FILE card keeps the previous step's file requests.  CalculiX
        // flushes these inherited requests only at the final increment of the
        // step (the explicit-dynamic `contact18` continuation), unlike a card
        // in the current step which follows its `FREQUENCY=`.
        let node_file_step = (0..=current_step)
            .rev()
            .find(|&index| !model.steps[index].output.node_file.is_empty());
        let el_file_step = (0..=current_step)
            .rev()
            .find(|&index| !model.steps[index].output.el_file.is_empty());
        let inherited_node = node_file_step != Some(current_step);
        let inherited_el = el_file_step != Some(current_step);
        let node_requests = node_file_step
            .map(|index| model.steps[index].output.node_file.as_slice())
            .unwrap_or(&[]);
        let el_requests = el_file_step
            .map(|index| model.steps[index].output.el_file.as_slice())
            .unwrap_or(&[]);
        for request in node_requests.iter().filter(|request| {
            applies(effective(request.frequency), increment, is_last)
                && (!inherited_node || is_last)
        }) {
            let selection = Selection::from_request(request);
            for key in keys(request) {
                match key {
                    "U" => requests.disp = Some(selection.clone()),
                    "RF" => requests.force = Some(selection.clone()),
                    "V" => requests.velocity = Some(selection.clone()),
                    "A" => requests.acceleration = Some(selection.clone()),
                    "NT" => requests.temperature = Some(selection.clone()),
                    // Network/channel blocks (`src/frd.c`).
                    "MF" => requests.network_flow = Some(selection.clone()),
                    "PT" => requests.network_total_pressure = Some(selection.clone()),
                    "PS" => requests.network_pressure = Some(selection.clone()),
                    "DEPT" => requests.network_depth = Some(selection.clone()),
                    "HCRI" => requests.network_critical_depth = Some(selection.clone()),
                    "TT" => requests.network_total_temperature = Some(selection.clone()),
                    "TS" => requests.network_static_temperature = Some(selection.clone()),
                    // Three-dimensional CFD blocks (`src/frdfluidfem.f`).
                    "VF" => requests.cfd_velocity = Some(selection.clone()),
                    "PSF" => requests.cfd_pressure = Some(selection.clone()),
                    "TSF" => requests.cfd_temperature = Some(selection.clone()),
                    // `SVF` (viscous stress) and `TURB` also live on
                    // `*NODE FILE`/`*EL FILE`; `noelfiles.f` sets the same
                    // `filab` slots regardless of the card.
                    "SVF" => requests.cfd_stress = Some(selection.clone()),
                    "TURB" => requests.cfd_turbulence = Some(selection.clone()),
                    // Nodal scalar blocks (`src/frd.c`): PEEQ and SDV.
                    "PEEQ" | "CEEQ" | "CE" | "PE" => requests.peeq = Some(selection.clone()),
                    "DUCT" | "DAM" => requests.ductile_damage = Some(selection.clone()),
                    "SDV" => requests.sdv = Some(selection.clone()),
                    _ => {}
                }
            }
        }
        for request in el_requests.iter().filter(|request| {
            applies(effective(request.frequency), increment, is_last) && (!inherited_el || is_last)
        }) {
            let selection = Selection::from_request(request);
            for key in keys(request) {
                match key {
                    "S" => {
                        requests.stress = Some(selection.clone());
                        // `src/noelfiles.f`: a stress request automatically
                        // requests the error estimator ...
                        requests.error = Some(selection.clone());
                    }
                    // ... unless the card also carries `NOE`.
                    "NOE" => requests.error = None,
                    "E" => requests.strain = Some(selection.clone()),
                    "ME" => requests.mechanical_strain = Some(selection.clone()),
                    // `noelfiles.f`: THE activates total, mechanical and
                    // thermal strain output together.
                    "THE" => {
                        requests.strain = Some(selection.clone());
                        requests.mechanical_strain = Some(selection.clone());
                        requests.thermal_strain = Some(selection.clone());
                    }
                    "ENER" => requests.energy = Some(selection.clone()),
                    "HFL" => requests.flux = Some(selection.clone()),
                    "ERR" => requests.error = Some(selection.clone()),
                    "PEEQ" | "CEEQ" | "CE" | "PE" => requests.peeq = Some(selection.clone()),
                    "DUCT" | "DAM" => requests.ductile_damage = Some(selection.clone()),
                    "SDV" => requests.sdv = Some(selection.clone()),
                    "SVF" => requests.cfd_stress = Some(selection.clone()),
                    "TURB" => requests.cfd_turbulence = Some(selection.clone()),
                    _ => {}
                }
            }
        }
        // `*CONTACT FILE` sets the persistent `filab(26)` slot in
        // `src/noelfiles.f`; a later step without the card therefore keeps
        // the request.  `contact18` relies on this: the explicit dynamic step
        // has no `*CONTACT FILE` but `contact18.frd.ref` still contains the
        // `CONTACT` block inherited from the static step.
        if let Some(request) = crate::contact::contact_file_requests(model)
            .into_iter()
            .find(|request| request.step == current_step)
        {
            requests.contact = Some(Selection {
                node_set: request.node_set,
                element_set: None,
            });
        }
        requests
    }
}

/// Nodal thermal strain `[xx,yy,zz,xy,xz,yz]` on the output mesh.
///
/// `frd.c` computes the thermal strain as total minus mechanical strain; for
/// the isotropic `*EXPANSION` of the port's decks this is
/// `alpha * (T - T_zero)` on the three normal components.  The temperature is
/// the step's `*TEMPERATURE` value on top of the initial temperature; the
/// material comes from the first element of the node.
fn thermal_strain_on_mesh(
    model: &Model,
    tables: &ModelIndex,
    result: &StepResult,
    mesh: &crate::expand::OutputMesh,
) -> Vec<[f64; 6]> {
    let mut temperatures = vec![None; model.nodes.len()];
    for &(node, value) in &model.initial_temperature {
        if let Some(slot) = temperatures.get_mut(node) {
            *slot = Some(value);
        }
    }
    if let Some(step) = model.steps.get(result.step) {
        for load in &step.temperature {
            for &(node, value) in &load.values {
                if let Some(slot) = temperatures.get_mut(node) {
                    *slot = Some(value);
                }
            }
        }
    }
    let mut node_material: Vec<Option<usize>> = vec![None; model.nodes.len()];
    for (element_index, element) in model.elements.iter().enumerate() {
        let material = tables.material_of(element_index);
        for &node in &element.nodes {
            if let Some(slot) = node_material.get_mut(node)
                && slot.is_none()
            {
                *slot = material;
            }
        }
    }
    let mut out = vec![[0.0; 6]; mesh.nodes.len()];
    for (slot, node) in mesh.nodes.iter().enumerate() {
        let Some(material_index) = node_material.get(node.owner).and_then(|value| *value) else {
            continue;
        };
        let Some(material) = model.materials.get(material_index) else {
            continue;
        };
        let alpha = material
            .expansion
            .or_else(|| material.expansion_table.first().map(|entry| entry.0))
            .unwrap_or(0.0);
        let zero = material.expansion_zero.unwrap_or(0.0);
        let temperature = temperatures
            .get(node.owner)
            .and_then(|value| *value)
            .unwrap_or(0.0);
        let strain = alpha * (temperature - zero);
        out[slot] = [strain, strain, strain, 0.0, 0.0, 0.0];
    }
    out
}

/// `TRUE` when the step has a temperature field (`ithermal` in `frd.c`).
///
/// A heat-transfer step always has one.  In a mechanical step it exists only
/// when the model or step defines temperatures (`*INITIAL CONDITIONS,
/// TYPE=TEMPERATURE`, `*TEMPERATURE`, coupled thermo-mechanics).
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

/// `TRUE` when an output request fires for the given (1-based) increment.
///
/// `FREQUENCY=0` suppresses the request; the last increment of a step is
/// always written (`nonlingeo.c` flushes the remaining `jprint`), matching
/// the `.dat` writer.
fn applies(frequency: usize, increment: usize, is_last_increment: bool) -> bool {
    if frequency == 0 {
        return false;
    }
    is_last_increment || increment.is_multiple_of(frequency)
}

fn keys(request: &OutputRequest) -> impl Iterator<Item = &str> {
    request
        .keys
        .iter()
        .map(|key| key.trim())
        .filter(|key| !key.is_empty())
}

#[allow(clippy::too_many_arguments)]
fn write_frd_to<W: Write>(
    out: &mut W,
    model: &Model,
    results: &[StepResult],
    modes: &[crate::dat::ModalSet],
    harmonic: &[crate::dat::HarmonicSet],
    opts: &FrdOptions,
    contact: &[ContactFrdBlock],
    extra: &[FrdExtraResult],
) -> io::Result<()> {
    let three_d = opts
        .expand
        .unwrap_or_else(|| three_dimensional_output(model));
    let mesh = build_output_mesh(model, three_d);
    let tables = ModelIndex::build(model);
    let network_mask = {
        let mut mask = vec![false; model.nodes.len()];
        for node in network_nodes(model) {
            if let Some(slot) = mask.get_mut(node) {
                *slot = true;
            }
        }
        mask
    };
    let mut selector = SelectionScratch::new(model.nodes.len(), model.elements.len(), mesh.nodes.len());
    let mut selected: Vec<&OutNode> = Vec::with_capacity(mesh.nodes.len());
    // `src/frdfluidfem.f` writes the CFD mesh with a blank entity count in
    // the `2C`/`3C` records (unlike `src/frd.c`).
    let cfd = is_cfd_model(model);
    write_header(out, model, cfd)?;
    write_nodes(out, &mesh, cfd)?;
    write_elements(out, &mesh, cfd)?;

    let mut loadcase = 0usize;
    let last_increment: Vec<bool> = results
        .iter()
        .enumerate()
        .map(|(i, r)| results.get(i + 1).is_none_or(|next| next.step != r.step))
        .collect();
    for (position, result) in results.iter().enumerate() {
        let requests = Requests::from_step(
            model,
            result.step,
            result.increment,
            last_increment.get(position).copied().unwrap_or(true),
        );

        let mut stress = None;
        let mut strain = None;
        let mut energy = None;

        if let Some(selection) = &requests.disp
            && opts.write_displacements
        {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_nodal_vector_selected(out, nodes, &result.nodal.displacements, "DISP", "D")?;
        }

        // `NT` is a nodal output request like any other, but `src/frd.c`
        // writes `NDTEMP` only when the step actually carries a temperature
        // field (`ithermal`).  A mechanical membrane deck that asks for `NT`
        // without any `*TEMPERATURE`/initial temperature writes no block.
        if let Some(selection) = &requests.temperature
            && step_has_temperature(model, result.step)
        {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "NDTEMP", "T", "T", 1, 1, |node| {
                result
                    .nodal
                    .temperatures
                    .get(node.owner)
                    .copied()
                    .unwrap_or(0.0)
            })?;
        }

        if let Some(selection) = &requests.velocity {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_nodal_vector_selected(out, nodes, &result.nodal.velocities, "VELO", "V")?;
        }

        if let Some(selection) = &requests.acceleration {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_nodal_vector_selected(out, nodes, &result.nodal.accelerations, "ACCE", "A")?;
        }

        // Three-dimensional CFD blocks of `src/frdfluidfem.f`.
        if let Some(selection) = &requests.cfd_velocity {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_nodal_vector_selected(out, nodes, &result.nodal.displacements, "V3DF", "V")?;
        }

        if let Some(selection) = &requests.cfd_pressure {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "PS3DF", "PS", "PS", 1, 1, |node| {
                // `ccx-solver::fluid` stores the CFD pressure in the first
                // reaction slot (the `.dat` writer reads it the same way).
                result
                    .nodal
                    .reactions
                    .get(node.owner)
                    .map_or(0.0, |values| values[0])
            })?;
        }

        if let Some(selection) = &requests.cfd_temperature {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "TS3DF", "TS", "TS", 1, 1, |node| {
                result
                    .nodal
                    .temperatures
                    .get(node.owner)
                    .copied()
                    .unwrap_or(0.0)
            })?;
        }

        // `SVF` -> `VSTRES`: nodal viscous stress (`src/frdfluidfem.f`).
        if let Some(selection) = &requests.cfd_stress
            && let Some(values) = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.cfd_stress.as_ref())
        {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_cfd_stress_block(out, nodes, values)?;
        }

        // `TURB` -> `TURB3DF`: K, OM, NUT, Y+, U+ (`src/frdfluidfem.f`).
        if let Some(selection) = &requests.cfd_turbulence
            && let Some(values) = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.cfd_turbulence.as_ref())
        {
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_cfd_turbulence_block(out, nodes, values)?;
        }

        if let Some(selection) = &requests.stress
            && opts.write_stress
        {
            if opts.stress_per_integration_point {
                let entries: usize = result
                    .elements
                    .iter()
                    .map(|element| element.integration_points.len())
                    .sum();
                begin_block(out, &mut loadcase, result, entries)?;
                write_integration_point_stress(out, model, result)?;
            } else {
                // `*EL FILE, SECTION FORCES` + `OUTPUT=2D` writes the beam
                // section resultants on the compact 1-D mesh (`map3dto1d2d.f`)
                // instead of the extrapolated stress tensor.
                let section = !three_d
                    && result.elements.iter().any(|element| {
                        model
                            .elements
                            .get(element.element)
                            .is_some_and(|data| data.etype.family() == ElementFamily::Beam)
                    });
                let values = stress.get_or_insert_with(|| {
                    if section {
                        Ok(crate::section_forces::nodal_section_forces(model, result))
                    } else {
                        nodal_stress_on_mesh(model, result, &mesh, opts.method)
                            .map_err(invalid_data)
                    }
                });
                let values = values.as_ref().map_err(clone_error)?;
                select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
                let nodes = &selected;
                begin_block(out, &mut loadcase, result, nodes.len())?;
                write_tensor_block_selected(out, nodes, &mesh, values, "STRESS", "S", false)?;
            }
        }

        if let Some(selection) = &requests.strain
            && opts.write_stress
        {
            let values = strain.get_or_insert_with(|| {
                nodal_strain_on_mesh(model, result, &mesh, opts.method).map_err(invalid_data)
            });
            let values = values.as_ref().map_err(clone_error)?;
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_tensor_block_selected(out, nodes, &mesh, values, "TOSTRAIN", "E", true)?;
        }

        if let Some(selection) = &requests.mechanical_strain
            && opts.write_stress
        {
            let thermal = thermal_strain_on_mesh(model, &tables, result, &mesh);
            let total = strain.get_or_insert_with(|| {
                nodal_strain_on_mesh(model, result, &mesh, opts.method).map_err(invalid_data)
            });
            let total = total.as_ref().map_err(clone_error)?;
            let values: Vec<[f64; 6]> = total
                .iter()
                .zip(&thermal)
                .map(|(total, thermal)| {
                    let mut mechanical = *total;
                    for c in 0..6 {
                        mechanical[c] -= thermal[c];
                    }
                    mechanical
                })
                .collect();
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_tensor_block_selected(out, nodes, &mesh, &values, "MESTRAIN", "ME", true)?;
        }

        if let Some(selection) = &requests.thermal_strain
            && opts.write_stress
        {
            let values = thermal_strain_on_mesh(model, &tables, result, &mesh);
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_tensor_block_selected(out, nodes, &mesh, &values, "THSTRAIN", "TH", true)?;
        }

        if let Some(selection) = &requests.force {
            // Expanded nodes have no independent reaction in the port's
            // solver: the reaction of the source node is written for every
            // node of its expansion group.  CalculiX computes the reaction on
            // the expanded solid, so the circumferential distribution (and
            // the moment part of the rotational DOFs, which the port's
            // `NodalResults` does not carry) cannot be recovered here.  The
            // sum over a group still equals the source-node reaction.
            select_nodes_into(&mesh, selection, false, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_nodal_vector_selected(out, nodes, &result.nodal.reactions, "FORC", "F")?;
        }

        // `PEEQ` block of `src/frd.c` lines 1592-1611 (` -4  PE`), before
        // `ENER`.
        if let Some(selection) = &requests.peeq
            && let Some(values) = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.peeq.as_ref())
        {
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "PE", "PE", "PE", 1, 1, |node| {
                values.get(node.owner).copied().unwrap_or(0.0)
            })?;
        }

        // `DUCT` request: the FRD reference labels the ductile damage block
        // `DAM` (`../test/damage1.frd.ref`), with the same scalar layout as
        // `PE`.
        if let Some(selection) = &requests.ductile_damage
            && let Some(values) = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.damage.as_ref())
        {
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            writeln!(out, " -4  DAM         1    1")?;
            writeln!(out, " -5  DAM         1    1    0    0")?;
            // `frdselect` omits zero scalar entries for this block.
            for node in nodes {
                let value = values.get(node.owner).copied().unwrap_or(0.0);
                if value != 0.0 {
                    writeln!(out, " -1{:>10}{}", node.id, FrdValueFloat(value))?;
                }
            }
            writeln!(out, " -3")?;
        }

        if let Some(selection) = &requests.energy {
            let values = energy.get_or_insert_with(|| {
                nodal_energy_on_mesh(model, result, &mesh, opts.method).map_err(invalid_data)
            });
            let values = values.as_ref().map_err(clone_error)?;
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            writeln!(out, " -4  ENER        1    1")?;
            writeln!(out, " -5  ENER        1    1    0    0")?;
            for node in nodes {
                let slot = mesh.slot_of(node.id).unwrap_or(usize::MAX);
                let value = values.get(slot).copied().unwrap_or(0.0);
                writeln!(out, " -1{:>10}{}", node.id, FrdValueFloat(value))?;
            }
            writeln!(out, " -3")?;
        }

        // `CONTACT` block of `src/frd.c` lines 1657-1706, after `ENER`.
        // `src/noelfiles.f` sets `filab(26)` only for `*CONTACT FILE` with
        // `CSTRESS`/`CDIS`; the request is inherited across steps like the
        // other output slots.
        let inherited_contact = model
            .steps
            .get(result.step)
            .is_none_or(|step| step.contact_file.is_empty());
        if requests.contact.is_some()
            && (!inherited_contact || last_increment.get(position).copied().unwrap_or(true))
            && let Some(block) = contact
                .iter()
                .find(|block| block.step == result.step && block.increment == result.increment)
        {
            block.write(out, model, &mut loadcase)?;
        }

        // `SDV` block of `src/frd.c` lines 1797-1823, after `CELS` and before
        // `FLUX`.
        if let Some(selection) = &requests.sdv
            && let Some(values) = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.sdv.as_ref())
        {
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_sdv_block(out, nodes, values)?;
        }

        if let Some(selection) = &requests.flux {
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_flux_block(out, nodes, model, result)?;
        }

        if let Some(selection) = &requests.error
            && opts.write_stress
        {
            let values = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.error.clone())
                .unwrap_or_else(|| crate::error_estimator::error_estimator(model, result));
            select_nodes_into(&mesh, selection, true, None, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            writeln!(out, " -4  ERROR       1    1")?;
            writeln!(out, " -5  STR(%)      1    1    0    0")?;
            for node in nodes {
                let value = values.get(node.owner).copied().unwrap_or(0.0);
                writeln!(out, " -1{:>10}{}", node.id, FrdValueFloat(value))?;
            }
            writeln!(out, " -3")?;
        }

        // Network/channel scalar blocks, in the order of `src/frd.c`:
        // TOTEMP, MAFLOW, TOPRES, STPRES, DEPTH, HCRIT, STTEMP.  Only nodes
        // with `inum < 0` (network `D` elements and their `*EQUATION`
        // partners) are written.
        if let Some(selection) = &requests.network_total_temperature {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "TOTEMP", "TT", "TT", 1, 1, |node| {
                network_component(result, node.owner, 2)
            })?;
        }

        if let Some(selection) = &requests.network_flow {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "MAFLOW", "MF", "MF", 1, 1, |node| {
                network_component(result, node.owner, 0)
            })?;
        }

        if let Some(selection) = &requests.network_total_pressure {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "TOPRES", "PT", "PT", 1, 1, |node| {
                network_component(result, node.owner, 1)
            })?;
        }

        if let Some(selection) = &requests.network_pressure {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "STPRES", "PS", "PS", 1, 1, |node| {
                network_component(result, node.owner, 1)
            })?;
        }

        if let Some(selection) = &requests.network_depth {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            write_scalar_block(out, nodes, "DEPTH", "DEPTH", "DEPTH", 1, 1, |node| {
                network_component(result, node.owner, 1)
            })?;
        }

        if let Some(selection) = &requests.network_critical_depth {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            // The port's network solution does not carry the critical depth
            // (`v(3)` of `initialchannel.f`); the block is still written with
            // zeros so that the requested layout exists.
            write_scalar_block(out, nodes, "HCRIT", "HCRIT", "HCRIT", 1, 1, |_| 0.0)?;
        }

        if let Some(selection) = &requests.network_static_temperature {
            select_network_nodes_into(&mesh, selection, &network_mask, &mut selected, &mut selector);
            let nodes = &selected;
            begin_block(out, &mut loadcase, result, nodes.len())?;
            let static_temperature = extra
                .iter()
                .find(|entry| entry.step == result.step && entry.increment == result.increment)
                .and_then(|entry| entry.network_static_temperature.as_deref());
            write_scalar_block(out, nodes, "STTEMP", "TS", "TS", 1, 1, |node| {
                static_temperature
                    .and_then(|values| values.get(node.owner).copied())
                    .unwrap_or_else(|| network_component(result, node.owner, 2))
            })?;
        }
    }

    // Mode shapes of `*FREQUENCY` steps (`frdheader.c` lines 38-84):
    // `1PGM`/`1PGK`/`1PHID`/`1PSUBC`/`1PMODE` before the `100CL` record,
    // which carries `nmethod=2`, the mode number and the `MODAL` tag.
    if opts.write_displacements {
        let mut kode = 1usize;
        for set in modes {
            for (index, mode) in set.modes.iter().enumerate() {
                kode += 1;
                writeln!(out, "{}", pstep_line(loadcase + 1, 1, set.step + 1))?;
                write_modal_header(out, mode.eigenvalue, index + 1)?;
                writeln!(
                    out,
                    "{}",
                    modal_cl_line(kode, mode.frequency, mesh.nodes.len(), index + 1)
                )?;
                write_displacement_values(out, &mesh, &mode.displacements)?;
                loadcase += 1;
            }
        }
    }

    // `*STEADY STATE DYNAMICS`: `src/steadystate.c` calls `frd` twice per
    // excitation frequency, first with the real response (`mode=-1`) and
    // then with the imaginary response (`mode=0`, `DISPI`/`...I`).
    if opts.write_displacements {
        for set in harmonic {
            for (frequency_index, response) in set.frequencies.iter().enumerate() {
                let step = model.steps.get(set.step);
                let requests: Vec<&OutputRequest> = step
                    .map(|step| {
                        step.output
                            .node_file
                            .iter()
                            .filter(|request| {
                                request.keys.is_empty()
                                    || request
                                        .keys
                                        .iter()
                                        .any(|key| key.trim().eq_ignore_ascii_case("U"))
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                let increment = frequency_index + 1;
                for request in &requests {
                    let selection = Selection::from_request(request);
                    select_nodes_into(&mesh, &selection, false, None, &mut selected, &mut selector);
                    let nodes = &selected;
                    writeln!(out, "{}", pstep_line(loadcase + 1, increment, set.step + 1))?;
                    writeln!(
                        out,
                        "{}",
                        cl_line(increment, response.frequency, nodes.len())
                    )?;
                    write_nodal_vector_selected(
                        out,
                        nodes,
                        &response.real_displacement,
                        "DISP",
                        "D",
                    )?;
                    loadcase += 1;
                }
                for request in &requests {
                    let selection = Selection::from_request(request);
                    select_nodes_into(&mesh, &selection, false, None, &mut selected, &mut selector);
                    let nodes = &selected;
                    writeln!(out, "{}", pstep_line(loadcase + 1, increment, set.step + 1))?;
                    writeln!(
                        out,
                        "{}",
                        cl_line(increment, response.frequency, nodes.len())
                    )?;
                    write_nodal_vector_selected(
                        out,
                        nodes,
                        &response.imaginary_displacement,
                        "DISPI",
                        "D",
                    )?;
                    loadcase += 1;
                }
            }
        }
    }

    writeln!(out, " 9999")
}

fn invalid_data(error: crate::IoError) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

/// Reuse the first error message; `io::Error` is not `Clone`.
fn clone_error(error: &io::Error) -> io::Error {
    io::Error::new(error.kind(), error.to_string())
}

fn begin_block<W: Write>(
    out: &mut W,
    loadcase: &mut usize,
    result: &StepResult,
    count: usize,
) -> io::Result<()> {
    writeln!(
        out,
        "{}",
        pstep_line(*loadcase + 1, result.increment, result.step + 1)
    )?;
    writeln!(
        out,
        "{}",
        cl_line(result.increment.max(1), result.time, count)
    )?;
    *loadcase += 1;
    Ok(())
}

/// Reusable selection buffers for the output blocks: epoch marks avoid both
/// `O(nodes · set)` linear membership tests and a fresh `BTreeSet`/`Vec`
/// allocation per block.
struct SelectionScratch {
    node_epoch: Vec<u32>,
    node_clock: u32,
    source_epoch: Vec<u32>,
    source_clock: u32,
    element_node_epoch: Vec<u32>,
    element_node_clock: u32,
}

impl SelectionScratch {
    fn new(nodes: usize, elements: usize, mesh_nodes: usize) -> Self {
        Self {
            node_epoch: vec![0; nodes],
            node_clock: 0,
            source_epoch: vec![0; elements],
            source_clock: 0,
            element_node_epoch: vec![0; mesh_nodes],
            element_node_clock: 0,
        }
    }

    fn next_node(&mut self) -> u32 {
        self.node_clock = self.node_clock.wrapping_add(1);
        if self.node_clock == 0 {
            self.node_epoch.fill(0);
            self.node_clock = 1;
        }
        self.node_clock
    }

    fn next_source(&mut self) -> u32 {
        self.source_clock = self.source_clock.wrapping_add(1);
        if self.source_clock == 0 {
            self.source_epoch.fill(0);
            self.source_clock = 1;
        }
        self.source_clock
    }

    fn next_element_node(&mut self) -> u32 {
        self.element_node_clock = self.element_node_clock.wrapping_add(1);
        if self.element_node_clock == 0 {
            self.element_node_epoch.fill(0);
            self.element_node_clock = 1;
        }
        self.element_node_clock
    }
}

/// Fill `out` with the nodes of one result block, honouring `NSET=` and
/// (for the element-derived blocks) `ELSET=`.  The output vector and mark
/// buffers are reused by the caller across blocks and increments.
#[allow(clippy::too_many_arguments)]
fn select_nodes_into<'a>(
    mesh: &'a OutputMesh,
    selection: &Selection,
    element_derived: bool,
    network: Option<&[bool]>,
    out: &mut Vec<&'a OutNode>,
    scratch: &mut SelectionScratch,
) {
    out.clear();
    let node_clock = selection.node_set.as_ref().map(|set| {
        let clock = scratch.next_node();
        for &owner in set {
            if let Some(slot) = scratch.node_epoch.get_mut(owner) {
                *slot = clock;
            }
        }
        clock
    });
    let element_clock = if element_derived {
        selection.element_set.as_ref().map(|set| {
            let source_clock = scratch.next_source();
            for &source in set {
                if let Some(slot) = scratch.source_epoch.get_mut(source) {
                    *slot = source_clock;
                }
            }
            let node_clock = scratch.next_element_node();
            for element in &mesh.elements {
                if scratch
                    .source_epoch
                    .get(element.source)
                    .copied()
                    == Some(source_clock)
                {
                    for &id in &element.nodes {
                        if let Ok(slot) = mesh.nodes.binary_search_by_key(&id, |node| node.id)
                            && let Some(mark) = scratch.element_node_epoch.get_mut(slot)
                        {
                            *mark = node_clock;
                        }
                    }
                }
            }
            node_clock
        })
    } else {
        None
    };
    for (slot, node) in mesh.nodes.iter().enumerate() {
        if let Some(clock) = node_clock
            && scratch.node_epoch.get(node.owner).copied() != Some(clock)
        {
            continue;
        }
        if let Some(clock) = element_clock
            && scratch.element_node_epoch.get(slot).copied() != Some(clock)
        {
            continue;
        }
        if let Some(mask) = network
            && !mask.get(node.owner).copied().unwrap_or(false)
        {
            continue;
        }
        out.push(node);
    }
}

/// Nodes that carry network/channel results (`inum < 0` in `frd.c`): the
/// nodes of every `D` element plus nodes pulled in only by an `*EQUATION`
/// connected to that network (`artery3/4` node 14, `artery5` node 12).
fn network_nodes(model: &Model) -> std::collections::BTreeSet<usize> {
    let mut nodes = std::collections::BTreeSet::new();
    for element in &model.elements {
        if element.etype == ElementType::D {
            nodes.extend(
                element
                    .nodes
                    .iter()
                    .copied()
                    .filter(|&node| node != ccx_model::MISSING_NODE && node < model.nodes.len()),
            );
        }
    }
    // Propagate through equations: a node tied to a network node belongs to
    // the network output set as well.
    loop {
        let mut changed = false;
        for equation in model
            .initial_equations
            .iter()
            .chain(model.steps.iter().flat_map(|step| step.equations.iter()))
        {
            if equation.terms.iter().any(|term| nodes.contains(&term.node)) {
                for term in &equation.terms {
                    changed |= nodes.insert(term.node);
                }
            }
        }
        if !changed {
            break;
        }
    }
    nodes
}

/// Selected network nodes only (`inum < 0`).
fn select_network_nodes_into<'a>(
    mesh: &'a OutputMesh,
    selection: &Selection,
    network: &[bool],
    out: &mut Vec<&'a OutNode>,
    scratch: &mut SelectionScratch,
) {
    select_nodes_into(mesh, selection, false, Some(network), out, scratch);
}

/// `DISP`/`FORC`/... vector block (`frdvector.c`) for all mesh nodes.
fn write_nodal_vector<W: Write>(
    out: &mut W,
    mesh: &OutputMesh,
    values: &[[f64; 3]],
    label: &str,
    prefix: &str,
) -> io::Result<()> {
    let nodes: Vec<&OutNode> = mesh.nodes.iter().collect();
    write_nodal_vector_selected(out, &nodes, values, label, prefix)
}

/// Vector block for an explicit node list (frdvector.c + frdselect.c).
fn write_nodal_vector_selected<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    values: &[[f64; 3]],
    label: &str,
    prefix: &str,
) -> io::Result<()> {
    writeln!(out, " -4  {label:<10}  4    1")?;
    for (k, name) in [(1, "1"), (2, "2"), (3, "3")] {
        writeln!(out, " -5  {prefix}{name}          1    2    {k}    0")?;
    }
    writeln!(out, " -5  ALL         1    2    0    0    1ALL")?;
    let zero = [0.0; 3];
    for node in nodes {
        let value = values.get(node.owner).copied().unwrap_or(zero);
        write!(out, " -1{:>10}", node.id)?;
        for component in value {
            write!(out, "{}", FrdValueFloat(component))?;
        }
        writeln!(out)?;
    }
    writeln!(out, " -3")
}

/// Scalar block (`-4  LABEL       1    1`, `-5  NAME ...`), one value per
/// node (`src/frd.c`/`frdselect.c`).
#[allow(clippy::too_many_arguments)]
fn write_scalar_block<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    label: &str,
    component: &str,
    prefix: &str,
    nfield: usize,
    ifield: usize,
    value: impl Fn(&OutNode) -> f64,
) -> io::Result<()> {
    let _ = component;
    writeln!(out, " -4  {label:<10}  1    1")?;
    writeln!(out, " -5  {prefix:<12}{nfield:>1}    {ifield:>1}    0    0")?;
    for node in nodes {
        writeln!(out, " -1{:>10}{}", node.id, FrdValueFloat(value(node)))?;
    }
    writeln!(out, " -3")
}

/// `VSTRES` block of `src/frdfluidfem.f`: nodal viscous stress.
///
/// The values are already in the `frdfluidfem.f` order
/// `[sxx, syy, szz, sxy, syz, szx]` (`stn(1..4), stn(6), stn(5)`).
fn write_cfd_stress_block<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    values: &[[f64; 6]],
) -> io::Result<()> {
    writeln!(out, " -4  VSTRES      6    1")?;
    for (name, i, j) in [
        ("SXX", 1, 1),
        ("SYY", 2, 2),
        ("SZZ", 3, 3),
        ("SXY", 1, 2),
        ("SYZ", 2, 3),
        ("SZX", 3, 1),
    ] {
        writeln!(out, " -5  {name:<10}  1    4    {i}    {j}")?;
    }
    for node in nodes {
        let value = values.get(node.owner).copied().unwrap_or([0.0; 6]);
        write!(out, " -1{:>10}", node.id)?;
        for component in value {
            write!(out, "{}", FrdValueFloat(component))?;
        }
        writeln!(out)?;
    }
    writeln!(out, " -3")
}

/// `TURB3DF` block of `src/frdfluidfem.f`: `K, OM, NUT, Y+, U+`.
fn write_cfd_turbulence_block<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    values: &[[f64; 5]],
) -> io::Result<()> {
    writeln!(out, " -4  TURB3DF     5    1")?;
    for (name, field) in [("K", 1), ("OM", 2), ("NUT", 3), ("Y+", 4), ("U+", 5)] {
        writeln!(out, " -5  {name:<12}1    {field:>1}    {field:>1}    0")?;
    }
    for node in nodes {
        let value = values.get(node.owner).copied().unwrap_or([0.0; 5]);
        write!(out, " -1{:>10}", node.id)?;
        for component in value {
            write!(out, "{}", FrdValueFloat(component))?;
        }
        writeln!(out)?;
    }
    writeln!(out, " -3")
}

fn write_sdv_block<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    values: &[Vec<f64>],
) -> io::Result<()> {
    let nstate = values.iter().map(Vec::len).max().unwrap_or(0);
    writeln!(out, " -4  SDV       {nstate:>3}    1")?;
    for j in 1..=nstate {
        writeln!(out, " -5  SDV{j:<3}      1    1    0    0")?;
    }
    for node in nodes {
        let empty = Vec::new();
        let components = values.get(node.owner).unwrap_or(&empty);
        for (chunk_index, chunk) in components.chunks(6).enumerate() {
            if chunk_index == 0 {
                write!(out, " -1{:>10}", node.id)?;
            } else {
                write!(out, " -2          ")?;
            }
            for value in chunk {
                write!(out, "{}", FrdValueFloat(*value))?;
            }
            writeln!(out)?;
        }
    }
    writeln!(out, " -3")
}

fn write_displacement_values<W: Write>(
    out: &mut W,
    mesh: &OutputMesh,
    displacements: &[[f64; 3]],
) -> io::Result<()> {
    write_nodal_vector(out, mesh, displacements, "DISP", "D")
}

/// Component of the network solution carried in the "displacement" slots.
fn network_component(result: &StepResult, owner: usize, component: usize) -> f64 {
    result
        .nodal
        .displacements
        .get(owner)
        .map_or(0.0, |values| values[component])
}

/// Tensor block for an explicit node list (frdselect.c).
fn write_tensor_block_selected<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    mesh: &OutputMesh,
    values: &[[f64; 6]],
    label: &str,
    prefix: &str,
    tensor_shear: bool,
) -> io::Result<()> {
    writeln!(out, " -4  {label:<10}  6    1")?;
    for (name, i, j) in [
        ("XX", 1, 1),
        ("YY", 2, 2),
        ("ZZ", 3, 3),
        ("XY", 1, 2),
        ("YZ", 2, 3),
        ("ZX", 3, 1),
    ] {
        writeln!(out, " -5  {prefix}{name}         1    4    {i}    {j}")?;
    }
    for node in nodes {
        let slot = mesh.slot_of(node.id).unwrap_or(usize::MAX);
        let mut s = values.get(slot).copied().unwrap_or([0.0; 6]);
        // `ccx_model` stores engineering shear strains; CalculiX writes the
        // tensor components (`strain` of `src/e_c3d*.f` is not doubled).
        if tensor_shear {
            for component in &mut s[3..] {
                *component *= 0.5;
            }
        }
        // FRD order: XX YY ZZ XY YZ ZX; the model stores
        // [xx, yy, zz, xy, xz, yz].
        write!(out, " -1{:>10}", node.id)?;
        for value in [s[0], s[1], s[2], s[3], s[5], s[4]] {
            write!(out, "{}", FrdValueFloat(value))?;
        }
        writeln!(out)?;
    }
    writeln!(out, " -3")
}

fn write_header<W: Write>(out: &mut W, model: &Model, cfd: bool) -> io::Result<()> {
    if cfd {
        // `src/frdfluidfem.f` uses the short header (no `UVERSION`,
        // `UCOMPILETIME` or `UMAT`) and an extra blank `1C` description line.
        writeln!(out, "    1C")?;
        writeln!(out, "    1C")?;
        writeln!(out, "    1UUSER")?;
        writeln!(out, "    1UDATE              {FRD_DATE:<20}")?;
        writeln!(out, "    1UTIME              {FRD_TIME:<8}")?;
        writeln!(out, "    1UHOST")?;
        writeln!(out, "    1UPGM               CalculiX")?;
        writeln!(out, "    1UDIR")?;
        writeln!(out, "    1UDBN")?;
        return Ok(());
    }
    writeln!(out, "    1C")?;
    if let Some(heading) = model.heading.as_deref() {
        // The heading may come from a multi-line `*HEADING`; the `.frd`
        // format has one line per record.
        let heading: String = heading
            .lines()
            .next()
            .unwrap_or("")
            .trim()
            .chars()
            .take(71)
            .collect();
        if !heading.is_empty() {
            header_line(out, &format!("U{heading}"), "")?;
        }
    }
    header_line(out, "UUSER", "")?;
    header_line(out, "UDATE", &format!("{FRD_DATE:<20}"))?;
    header_line(out, "UTIME", &format!("{FRD_TIME:<8}"))?;
    header_line(out, "UHOST", "")?;
    header_line(out, "UPGM", "CalculiX")?;
    header_line(out, "UVERSION", "Version DEVELOPMENT")?;
    header_line(out, "UCOMPILETIME", &format!("{FRD_COMPILETIME:<48}"))?;
    header_line(out, "UDIR", "")?;
    header_line(out, "UDBN", "")?;
    let materials = output_material_names(model);
    if materials.is_empty() {
        writeln!(out, "    1UMAT{:>5}{:<58}", 1, "")?;
    } else {
        for (index, material) in materials.iter().enumerate() {
            let name: String = material.to_ascii_uppercase().chars().take(58).collect();
            writeln!(out, "    1UMAT{:>5}{:<58}", index + 1, name)?;
        }
    }
    Ok(())
}

/// One `1U*` description line: values start at column 24 and the line is
/// padded to 72 characters, like the `fprintf` calls in `src/frd.c`.
fn header_line<W: Write>(out: &mut W, label: &str, value: &str) -> io::Result<()> {
    let mut line = format!("    1{label}");
    if !value.is_empty() {
        while line.len() < 24 {
            line.push(' ');
        }
        line.push_str(value);
    }
    while line.len() < 72 {
        line.push(' ');
    }
    writeln!(out, "{line}")
}

/// `true` for a deck driven by the three-dimensional CFD solver.
fn is_cfd_model(model: &Model) -> bool {
    model.elements.iter().any(|element| {
        matches!(
            element.etype.name().trim().to_ascii_uppercase().as_str(),
            "F3D8" | "F3D8R" | "F3D8I" | "F3D4" | "F3D6"
        )
    })
}

fn write_nodes<W: Write>(out: &mut W, mesh: &OutputMesh, cfd: bool) -> io::Result<()> {
    if cfd {
        writeln!(out, "    2C                  {:>12}{:>38}", "", 1)?;
    } else {
        writeln!(
            out,
            "    2C                  {:>12}{:>38}",
            mesh.nodes.len(),
            1
        )?;
    }
    for node in &mesh.nodes {
        writeln!(
            out,
            " -1{:>10}{}{}{}",
            node.id,
            FrdValue(node.x[0]),
            FrdValue(node.x[1]),
            FrdValue(node.x[2])
        )?;
    }
    writeln!(out, " -3")
}

fn write_elements<W: Write>(out: &mut W, mesh: &OutputMesh, cfd: bool) -> io::Result<()> {
    if cfd {
        writeln!(out, "    3C                  {:>12}{:>38}", "", 1)?;
    } else {
        writeln!(
            out,
            "    3C                  {:>12}{:>38}",
            mesh.elements.len(),
            1
        )?;
    }
    for element in &mesh.elements {
        writeln!(
            out,
            " -1{:>10}{:>5}{:>5}{:>5}",
            element.id, element.code, 0, element.material
        )?;
        for chunk in element.nodes.chunks(10) {
            write!(out, " -2")?;
            for id in chunk {
                write!(out, "{:>10}", id)?;
            }
            writeln!(out)?;
        }
    }
    writeln!(out, " -3")
}

/// `FLUX` block: nodal average of the integration point heat flux.
///
/// CalculiX extrapolates `qfn` from the integration points
/// (`src/extrapolate.f`); the port averages the `HFL` values of the incident
/// elements, which is exact for a uniform flux and documented as a
/// first-order approximation otherwise.
fn write_flux_block<W: Write>(
    out: &mut W,
    nodes: &[&OutNode],
    model: &Model,
    result: &StepResult,
) -> io::Result<()> {
    writeln!(out, " -4  FLUX        4    1")?;
    writeln!(out, " -5  F1          1    2    1    0")?;
    writeln!(out, " -5  F2          1    2    2    0")?;
    writeln!(out, " -5  F3          1    2    3    0")?;
    writeln!(out, " -5  ALL         1    2    0    0    1ALL")?;
    let mut sums = vec![[0.0; 3]; model.nodes.len()];
    let mut counts = vec![0usize; model.nodes.len()];
    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            continue;
        };
        let mut mean = [0.0; 3];
        let points = element_result.integration_points.len().max(1);
        for point in &element_result.integration_points {
            for c in 0..3 {
                mean[c] += point.stress[c];
            }
        }
        for value in &mut mean {
            *value /= points as f64;
        }
        for &node in &element.nodes {
            if let Some(slot) = sums.get_mut(node) {
                for c in 0..3 {
                    slot[c] += mean[c];
                }
            }
            if let Some(count) = counts.get_mut(node) {
                *count += 1;
            }
        }
    }
    let values: Vec<[f64; 3]> = (0..model.nodes.len())
        .map(|index| {
            let count = counts[index];
            if count == 0 {
                [0.0; 3]
            } else {
                [
                    sums[index][0] / count as f64,
                    sums[index][1] / count as f64,
                    sums[index][2] / count as f64,
                ]
            }
        })
        .collect();
    for node in nodes {
        let value = values.get(node.owner).copied().unwrap_or([0.0; 3]);
        write!(out, " -1{:>10}", node.id)?;
        for component in value {
            write!(out, "{}", FrdValueFloat(component))?;
        }
        writeln!(out)?;
    }
    writeln!(out, " -3")
}

/// Legacy per-integration-point stress block (`-1 element ip sxx ...`).
fn write_integration_point_stress<W: Write>(
    out: &mut W,
    model: &Model,
    result: &StepResult,
) -> io::Result<()> {
    writeln!(out, " -4  STRESS      6    1")?;
    writeln!(out, " -5  SXX         1    4    1    1")?;
    writeln!(out, " -5  SYY         1    4    2    2")?;
    writeln!(out, " -5  SZZ         1    4    3    3")?;
    writeln!(out, " -5  SXY         1    4    1    2")?;
    writeln!(out, " -5  SYZ         1    4    2    3")?;
    writeln!(out, " -5  SZX         1    4    3    1")?;
    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            continue;
        };
        for (ip, point) in element_result.integration_points.iter().enumerate() {
            let s = point.stress;
            let values = [s[0], s[1], s[2], s[3], s[5], s[4]];
            write!(out, " -1{:>10}{:>10}", element.id, ip + 1)?;
            for value in values {
                write!(out, "{}", frd_value(value))?;
            }
            writeln!(out)?;
        }
    }
    writeln!(out, " -3")
}

/// `1PSTEP` line: 70 characters, loadcase at column 24, increment at 36 and
/// step at 48 (zero based), exactly like `src/frdheader.c`.
pub(crate) fn pstep_line(loadcase: usize, increment: usize, step: usize) -> String {
    let mut text = vec![b' '; 70];
    put(&mut text, 0, "    1PSTEP");
    put(&mut text, 24, &format!("{loadcase:>12}"));
    put(&mut text, 36, &format!("{increment:>12}"));
    put(&mut text, 48, &format!("{step:>12}"));
    String::from_utf8(text).unwrap_or_default()
}

/// `100CL` line, built on the same 75 character template as `frdheader.c`.
pub(crate) fn cl_line(kode: usize, time: f64, count: usize) -> String {
    let base = "  100CL       .00000E+00                                 0    1";
    let mut text = vec![b' '; 75];
    put(&mut text, 0, base);
    put(&mut text, 7, &format!("{:>5}", 100 + kode));
    put(&mut text, 12, &frd_time(time));
    put(&mut text, 24, &format!("{count:>12}"));
    put(&mut text, 58, &format!("{:>5}", kode));
    text[74] = b'1';
    String::from_utf8(text).unwrap_or_default()
}

/// Mode-shape `100CL` record of `frdheader.c` (`nmethod=2`, `MODAL` tag).
fn modal_cl_line(kode: usize, time: f64, count: usize, mode: usize) -> String {
    let base = "  100CL       .00000E+00                                 0    1";
    let mut text = vec![b' '; 75];
    put(&mut text, 0, base);
    put(&mut text, 7, &format!("{:>5}", 100 + kode));
    put(&mut text, 12, &frd_time(time));
    put(&mut text, 24, &format!("{count:>12}"));
    text[57] = b'2';
    put(&mut text, 58, &format!("{:>5}", mode + 1));
    put(&mut text, 63, "MODAL");
    text[74] = b'1';
    String::from_utf8(text).unwrap_or_default()
}

/// Additional frequency headers of `frdheader.c` lines 38-84.
fn write_modal_header<W: Write>(out: &mut W, eigenvalue: f64, mode: usize) -> io::Result<()> {
    let header = |label: &str, value: String| {
        let mut text = vec![b' '; 70];
        put(&mut text, 0, label);
        put(&mut text, 24, &value);
        text[36] = b' ';
        String::from_utf8(text).unwrap_or_default()
    };
    let scientific = |value: f64| crate::dat::format_e12(value).trim_start().to_string();
    writeln!(out, "{}", header("    1PGM", scientific(1.0)))?;
    writeln!(out, "{}", header("    1PGK", scientific(eigenvalue)))?;
    writeln!(out, "{}", header("    1PHID", format!("{:>12}", -1)))?;
    writeln!(out, "{}", header("    1PSUBC", format!("{:>12}", 0)))?;
    writeln!(out, "{}", header("    1PMODE", format!("{mode:>12}")))?;
    Ok(())
}

fn put(text: &mut [u8], offset: usize, value: &str) {
    let bytes = value.as_bytes();
    let end = (offset + bytes.len()).min(text.len());
    text[offset..end].copy_from_slice(&bytes[..end - offset]);
}

/// Time field of the `100CL` line: `%12.5E` outside `[1,1e10)`, otherwise the
/// fixed-point variant selected by `frdheader.c`.
fn frd_time(time: f64) -> String {
    if time.is_finite() && time > 0.0 {
        let log = time.log10();
        if (0.0..10.0).contains(&log) {
            let decimals = 10 - (log.floor() as i64 + 1).max(0) as usize;
            return format!("{time:>12.precision$}", precision = decimals);
        }
    }
    frd_value(time)
}

/// Stack buffer for `%12.5E` formatting without a heap allocation per value.
struct FrdBuffer {
    bytes: [u8; 32],
    len: usize,
}

impl FrdBuffer {
    fn new() -> Self {
        Self {
            bytes: [0; 32],
            len: 0,
        }
    }
}

impl std::fmt::Write for FrdBuffer {
    fn write_str(&mut self, value: &str) -> std::fmt::Result {
        let bytes = value.as_bytes();
        let end = self.len + bytes.len();
        if end > self.bytes.len() {
            return Err(std::fmt::Error);
        }
        self.bytes[self.len..end].copy_from_slice(bytes);
        self.len = end;
        Ok(())
    }
}

fn fmt_frd_value(v: f64, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
    if !v.is_finite() {
        return write!(f, "{v:>12}");
    }
    let mut buffer = FrdBuffer::new();
    std::fmt::write(&mut buffer, format_args!("{:.5e}", v.abs())).map_err(|_| std::fmt::Error)?;
    let text = std::str::from_utf8(&buffer.bytes[..buffer.len]).map_err(|_| std::fmt::Error)?;
    let Some((mantissa, exponent)) = text.split_once('e') else {
        return write!(f, "{v:>12}");
    };
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let negative = v.is_sign_negative();
    let exp_negative = exponent < 0;
    let exp_abs = exponent.abs();
    let digits = if exp_abs < 100 { 2 } else { 3 };
    let body_len = usize::from(negative) + mantissa.len() + 2 + digits;
    for _ in body_len..12 {
        f.write_str(" ")?;
    }
    if negative {
        f.write_str("-")?;
    }
    f.write_str(mantissa)?;
    f.write_str(if exp_negative { "E-" } else { "E+" })?;
    write!(f, "{exp_abs:0width$}", width = digits)
}

/// `Display` wrapper for the `%12.5E` format, writing directly into the
/// output writer without allocating a `String`.
struct FrdValue(f64);

impl std::fmt::Display for FrdValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_frd_value(self.0, f)
    }
}

/// `Display` wrapper applying the single-precision cast first
/// (`frdselect.c` casts every result to `float` before printing).
struct FrdValueFloat(f64);

impl std::fmt::Display for FrdValueFloat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_frd_value(f64::from(self.0 as f32), f)
    }
}

/// `%12.5E`: 12-wide scientific notation with a two digit exponent.
fn frd_value(v: f64) -> String {
    format!("{}", FrdValue(v))
}

/// `%12.5E` of a single precision value: `frdselect.c` casts every result to
/// `float` before printing (`(float)field[...]`).
pub(crate) fn frd_value_float(v: f64) -> String {
    format!("{}", FrdValueFloat(v))
}

/// FRD/CGX element type code for a solid element (see the module docs).
#[allow(dead_code)]
fn frd_type_code(etype: &ElementType) -> Option<u8> {
    use ElementType::*;
    Some(match etype {
        C3D8 | C3D8R | C3D8I => 1,
        C3D6 => 2,
        C3D4 => 3,
        C3D20 | C3D20R => 4,
        C3D15 => 5,
        C3D10 => 6,
        CPS3 | CPE3 | S3 | CAX3 | M3D3 | M2D3 => 7,
        CPS6 | CPE6 | S6 | CAX6 | M3D6 => 8,
        CPS4 | CPS4R | CPE4 | CPE4R | S4 | S4R | CAX4 | CAX4R | M3D4 | M3D4R | M2D4 => 9,
        CPS8 | CPS8R | CPE8 | CPE8R | S8 | S8R | CAX8 | CAX8R | M3D8 | M3D8R => 10,
        T2D2 | T3D2 | B21 | B31 | B31R => 11,
        B22 | B32 | B32R | T3D3 => 12,
        SPRING1 | SPRING2 | SPRINGA | MASS | DASHPOTA | GAPUNI | D | DCOUP3D | F3D4 | F3D6
        | F3D8 | F3D8R | Unsupported(_) => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frd_value_matches_ccx_layout() {
        assert_eq!(frd_value(0.0), " 0.00000E+00");
        assert_eq!(frd_value(1.0), " 1.00000E+00");
        assert_eq!(frd_value(-1.5), "-1.50000E+00");
        assert_eq!(frd_value(5.0e-1), " 5.00000E-01");
    }

    #[test]
    fn cl_line_matches_reference() {
        assert_eq!(
            cl_line(1, 1.0, 8),
            "  100CL  101 1.000000000           8                     0    1           1"
        );
        assert_eq!(
            cl_line(1, 1.0e-4, 40),
            "  100CL  101 1.00000E-04          40                     0    1           1"
        );
    }

    #[test]
    fn requests_detect_the_error_estimator() {
        let model = Model::default();
        let mut step = ccx_model::Step::default();
        step.output.el_file.push(OutputRequest {
            keys: vec!["S".into()],
            node_set: None,
            element_set: None,
            node_set_name: None,
            element_set_name: None,
            frequency: 1,
            global: false,
            output: None,
            totals: false,
        });
        let mut model = model;
        model.steps.push(step);
        assert!(Requests::from_step(&model, 0, 1, true).error.is_some());

        model.steps[0].output.el_file[0].keys.push("NOE".into());
        assert!(Requests::from_step(&model, 0, 1, true).error.is_none());
    }
}
