# Backlog integration 2 — `ccx-solver` / `ccx-cli`

Scope: `*TRANSFORM`/`*TRANSFORMF`, cyclic symmetry, frequency/modal/SSSD,
heat transient/output schedules, and the deck-level wiring of cards that
`ccx-model` does not store.  Only `rust/crates/ccx-solver` and
`rust/crates/ccx-cli` were modified (plus the solver's own `Cargo.toml`, which
now links `ccx-cyclic`).  `ccx-model`, `ccx-input`, the element crates,
`ccx-io`, `ccx-regression`, `../src`, `../test`, `../doc` and the workspace
manifest were not touched.

## 1. Files

### Added

* `rust/crates/ccx-solver/src/transform.rs` — local frames and load/SPC
  rotation.
* `rust/crates/ccx-solver/tests` additions are unit tests inside
  `transform.rs`, `constraints.rs`, `mpc.rs`, `heat.rs` and `frequency.rs`.

### Modified

* `rust/crates/ccx-solver/Cargo.toml` — path link to `ccx-cyclic`.
* `rust/crates/ccx-solver/src/lib.rs`
  * new `DeckExtras` (fixed boundaries, heat controls, cyclic models,
    steady-state requests) and `solve_procedures_with_extras`;
  * `JobResults::harmonic` for `*STEADY STATE DYNAMICS`;
  * dispatcher honours heat controls / SSSD and re-exports the new API.
* `rust/crates/ccx-solver/src/transform.rs` (new) — `local_axes`,
  `node_transforms`, `axes_at`, `transform_loads`.
* `rust/crates/ccx-solver/src/constraints.rs` — transformed prescribed
  translations become inhomogeneous MPCs (`apply_transform_boundaries`).
* `rust/crates/ccx-solver/src/loads.rs` — transformed `*CLOAD` components are
  rotated into global dofs.
* `rust/crates/ccx-solver/src/mpc.rs`
  * `CyclicSymmetryDefinition`, `apply_cyclic_symmetry` (tie → equations),
    `expand_cyclic_displacements`;
  * the cyclic tie error message no longer triggers once the CLI converted
    the tie.
* `rust/crates/ccx-solver/src/heat.rs`
  * `HeatStepOptions`, `solve_heat_step_with`, `transient_schedule`;
  * `*HEAT TRANSFER, TIME RESET`, transient `Δt` growth, step-amplitude
    ramping of fluxes/film/radiation/prescribed temperatures, node-based
    film/radiation sinks, and surface-label recovery for `S` loads.
* `rust/crates/ccx-solver/src/frequency.rs` — `SteadyStateOptions`,
  `steady_state_frequencies`, `solve_steady_state_step` (modal superposition,
  Rayleigh/per-mode damping).
* `rust/crates/ccx-cli/src/main.rs` — raw-deck scan for
  `*HEAT TRANSFER, TIME RESET`, `*CYCLIC SYMMETRY MODEL`,
  `*STEADY STATE DYNAMICS`; applies cyclic conversion before solving and
  calls `solve_procedures_with_extras`.

## 2. New public API

```rust
// ccx-solver
pub struct DeckExtras {
    pub fixed: Vec<FixedBoundary>,
    pub heat: Vec<heat::HeatStepOptions>,
    pub cyclic: Vec<mpc::CyclicSymmetryDefinition>,
    pub steady_state: Vec<Option<frequency::SteadyStateOptions>>,
}
pub fn solve_procedures_with_extras(
    model: &Model, opts: &SolveOptions,
    deck: Option<&FluidDeck>, extras: &DeckExtras,
) -> Result<JobResults, SolveError>;

pub fn ccx_solver::transform::local_axes(
    kind: TransformKind, params: &[f64; 6], p: [f64; 3],
) -> Option<[[f64; 3]; 3]>;

pub struct CyclicSymmetryDefinition {
    pub sectors: usize, pub ngraph: usize,
    pub axis_point: [f64; 3], pub axis_dir: [f64; 3],
    pub tie_name: Option<String>, pub elset: Option<String>, pub contact: bool,
}
pub fn apply_cyclic_symmetry(
    model: &mut Model, definitions: &[CyclicSymmetryDefinition],
) -> Result<(), SolveError>;
pub fn expand_cyclic_displacements(
    model: &Model, definition: &CyclicSymmetryDefinition,
    displacements: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, Vec<[f64; 3]>), SolveError>;

pub struct HeatStepOptions { pub time_reset: bool }
pub fn solve_heat_step_with(
    model: &Model, step_index: usize, start_time: f64,
    controls: HeatStepOptions,
) -> Result<Vec<StepResult>, SolveError>;
pub fn transient_schedule(
    initial_dt: f64, period: f64, max_increments: usize,
) -> Vec<f64>;

pub struct SteadyStateOptions {
    pub f_min: f64, pub f_max: f64, pub points: usize, pub bias: f64,
}
pub struct SteadyStateFrequency {
    pub frequency: f64,
    pub participation: Vec<[f64; 2]>,
    pub displacement: Vec<[f64; 2]>,
}
pub struct SteadyStateResult { pub step: usize, pub frequencies: Vec<SteadyStateFrequency> }
pub fn steady_state_frequencies(
    options: &SteadyStateOptions, eigenfrequencies: &[f64],
) -> Vec<f64>;
pub fn solve_steady_state_step(
    model: &Model, step_index: usize,
    options: &SteadyStateOptions, modes: &ModeSetResult,
) -> Result<SteadyStateResult, SolveError>;
```

## 3. Source mapping

### `*TRANSFORM` / `*TRANSFORMF`

* `../src/transforms.f:91-131` — `TYPE=C` is the cylindrical branch, the six
  numbers are two points, and a later transform for a node wins.
* `../src/transformatrix.f` — Cartesian branch (`e1` from point 1, `e2`
  orthogonalised point 2, `e3=e1×e2`) and cylindrical branch (`e1` radial,
  `e3` axis, `e2=e3×e1`), including the arbitrary radial axis for a point on
  the axis.  `a[global][local]` is the returned matrix.
* `../src/bounadd.f:108-300` — a prescribed local translation is the global
  relation `Σ_k a(k,i) u_k = value` through an inhomogeneous MPC; rotations
  are *not* transformed.  The port solves the `k`-row system for the least
  singular set of global translations (size `k`), leaving the other `3-k` as
  masters.  This avoids the cyclic MPCs a per-row pivot would create when
  several local directions of one node are prescribed, and for `k=3`
  prescribes the global vector `A·l` directly.
* `../src/cload.f:101-123` — a local concentrated load `f_i` becomes the
  global vector `f_i a(:,i)`; `*CLOAD` on dofs 4..6 stays global.

`*TRANSFORMF` is not present in this CalculiX tree (`grep` finds no such
keyword); it is therefore not supported and no parser/model field is invented.

### Cyclic symmetry

* `../src/ties.f` / `../src/cyclicsymmetrymodels.f:156-210,454-470` — `N=`,
  `NGRAPH=`, `TIE=`, `ELSET=`, `CONTACT`, and the two-point axis line.
  Parsed in `ccx-cli` because `ccx-model` has no record.
* `../src/cyclicsymmetrymodels.f:610-643` — default tie tolerance from the
  mean nearest-neighbour distance; nodes on the axis are skipped.
* `../src/generatecycmpcs.f` — the coupling itself, delegated to
  `ccx_cyclic::{build_map, cyclic_equations}`: `u_right = R u_left` in
  cylindrical coordinates.
* `../src/arpackcs.c:1275-1300` — `NGRAPH` expansion, exposed as
  `expand_cyclic_displacements`.

Deviations documented in code:

* the tie `POSITION TOLERANCE` cannot be passed verbatim to `ccx-cyclic`
  because that crate also uses it as the on-axis radius (a deck value of
  `1.0` in a radius-1 model would mark every node axial).  The port caps it at
  `1e-3 ×` the mean seam node spacing, which accepts the rounded reference
  meshes (`greencyc1` seam error `4.6e-6`) and remains far below the spacing;
* independent seam nodes that receive no dependent node are unused rather than
  an error (CalculiX only pairs dependent → nearest independent);
* if the deck's sector runs the other way, the opposite rotation is tried
  before reporting an incomplete pairing.

### Frequency / modal / SSSD

* `../src/steadystate.c:145-205,880-965` — frequency schedule (`fmin`, `fmax`,
  `ndata`, `bias`, insertion of eigenfrequencies in the range).
* `../src/steadystate.c:1742-1747` — modal factors
  `b_j = φ_jᵀ f / ((ω_j²-ω²)+i 2ζ_jω_jω)`; real and imaginary parts are
  returned separately.
* `../src/dyna.c` — Rayleigh damping `ζ=(α+βω²)/(2ω)` and the per-mode
  `*MODAL DAMPING` table.

`*FREQUENCY, SOLVER=MATRIXSTORAGE` / `STORAGE=YES` need no different
numerics; the dense eigen core is unchanged.  Complex eigenfrequencies
(`complexfreq.c`), Coriolis terms and selective mass scaling are **not**
wired: the model exposes neither the rotation/gyroscopic data nor the
selective-mass-scaling parameter.

### Heat transient / nonlinear

* `../src/heattransfers.f:100-200,320-335` — `STEADYSTATE`, `TIMERESET`
  (`ttime = ttime - tper`, result at `start-period+dt`), `DELTMX` ignored.
* `../src/checkinclength.c` (shared with `*DYNAMIC`) — first two increments at
  the initial `Δt`, then `Δt *= 1.5`; reference `oneel20fi2` times
  `0.01, 0.02, 0.035, …`.
* `../src/tempload.f` — `reltime` ramps external heat loads **and** prescribed
  temperatures from the previous increment unless `AMPLITUDE=STEP`; the
  `oneel20fi2` first surface temperature is exactly `-12·0.01/1000`.
* `../src/films.f` / `radiates.f` — a node sink uses the current nodal
  temperature; `*DFLUX: SURFACE, S, q` means the faces of that surface, not
  all six element faces.

Remaining heat-element gaps belong to `ccx-thermal`: CAX/CAX8R, B32/S8
conduction and radiation cavity (`CAVITY=`) are rejected with a precise
`UnsupportedHeatElement` error; `*DFLUX, BF` and `DELTMX` adaptive cut-back are
not implemented.

### `*DLOAD, CENTRIF` (found while validating the transforms)

`../src/mafillsmforc.f:90` and `bodyforce.f` assemble a body force with the
material density.  The solver's centroid shortcut for solids/plane elements
passed `ω²r` (an acceleration) to `ccx_fem::body_force_vector`, which expects a
force per unit volume, so every continuum centrifugal load was `1/ρ` too
large.  The branch now uses the consistent `centrifugal_load` (`M·ω²r`) for
every element family.  This is what reduced `segment1`/`segment2` from a
meaningless field to 0.85 % / 2.4 %.

## 4. Deck results (before → after)

`before` is the pre-change binary on the same deck; `after` is
`target/debug/ccx-rs` with this change.  Comparison uses the unmodified
`../test/datcheck.pl` / `frdcheck.pl` (1e-3 relative to the block maximum).

| deck | before | after |
|---|---|---|
| `beamprot` | singular system | **passes** (`datcheck`, transform + rotated `*CLOAD`) |
| `segment1` | singular system | runs; worst 0.85 % (stress block; displacements within tolerance) |
| `segment2` | ran, no transform validation | runs; worst 2.4 % (stress block; centrifugal now density-correct) |
| `disk2` | singular system | still singular (C3D20R hourglass, transformed constraints applied) |
| `greencyc1` | unsupported cyclic tie | **passes dat+frd** |
| `greencyc2` | unsupported cyclic tie | **passes dat+frd** |
| `segmentbeam2` | unsupported cyclic tie | tie→equations succeeds; dense eigen run exceeds 200 s in this environment |
| `cycliccontact` | unsupported cyclic tie | tie→equations succeeds; contact run exceeds 200 s in this environment |
| `oneel20df2` | comparison failed (flux on all six faces) | **passes** |
| `oneel20fi2` | comparison failed (growth schedule missing) | first increments match; worst remaining 1.88 % (interior node 13 at `t=0.01`) |
| `oneel20fi3` | comparison failed | ramped sink fixed; later increments still deviate (worst ~116 % at a late block) |
| `oneel20rs` | failed | time `-0.5` and boundary values correct; steady film gives `-2.0` vs reference `-1.0909` |
| `beamhtcr2` | failed | schedule/output count correct; radiation field still differs |
| `ax6ht`, `axrad`, `wire` | unsupported/misclassified | clear `UnsupportedHeatElement` errors (CAX6/CAX8/B32) |
| `beamf` | 0.377 % eigenfrequency deviation | unchanged (dense eigen core + C3D20R mass rule) |
| `boxprofile`, `uprofile` | 36 % / 99 % | unchanged (B32R beam formulation, `ccx-beam`) |
| `beamfsh1`, `beamf4`, `beamfsms`, `beamdy20` | fail/timeout | SSSD schedule and modal response implemented; `.dat` output for SSSD and `STORAGE`/selective mass scaling still blocked by `ccx-io`/model fields |

`greencyc1/2` are the only cyclic decks that complete in the environment's
time budget; their `.dat` (eigenvalues, participation, effective mass) and
`.frd` both pass with the original checkers.

## 5. Tests added

* `transform::tests` — orthonormal rectangular/cylindrical frames, axis point
  fallback, local load rotation.
* `constraints::tests::transformed_boundary_becomes_an_inhomogeneous_mpc`,
  `a_fully_prescribed_transform_is_a_rigid_translation`.
* `mpc::cyclic_tests` — `greencyc1` deck is parsed, its cyclic tie is removed
  and equations are generated; `NGRAPH` expansion rotates coordinates and
  displacements.
* `heat::tests` — growth schedule for `oneel20fi2` (28 points, ending at 1000)
  and constant schedule for `beamhtcr2`.
* `frequency::steady_state_tests` — `[fmin,fmax]`, eigenfrequency insertion
  (`13095.868` between `13000` and `14000`), single-frequency range.

Validation run:

```text
cargo test -p ccx-solver -p ccx-cli          # all green
cargo clippy --all-targets -p ccx-solver -p ccx-cli
```

Clippy reports nothing from these crates; the only warnings are the
pre-existing workspace-manifest “unused dependency” warnings and a dead field
in `ccx-cfd`.

## 6. Remaining gaps / cross-crate needs

1. **C3D20R accuracy** (`ccx-fem`/element crates): `segment1`/`segment2` now
   run with the transformed constraints and density-correct centrifugal load;
   their remaining 0.85 %/2.4 % stress differences and `disk2`'s singular
   reduced system point at the reduced-integration C3D20R formulation
   (hourglass/mass rule), not at the transform algebra.
2. **`ccx-io` SSSD output**: `solve_steady_state_step` produces the
   participation and real/imaginary displacement blocks, but `JobResults`
   has no writer path and `ccx-io::dat` has no
   `PARTICIPATION FACTORS FOR FREQUENCY …` block.  Needed for `beamfsh1`,
   `beamdy20`.
3. **`ccx-model` fields**: `*STEADY STATE DYNAMICS`, `*CYCLIC SYMMETRY MODEL`
   and `*HEAT TRANSFER, TIME RESET` are recovered only from the raw deck in
   `ccx-cli`.  Moving them into the model would remove the text scan.
4. **Cyclic output expansion**: `expand_cyclic_displacements` exists and is
   tested, but the CLI cannot hand the expanded mesh/results to `ccx-io`;
   `NGRAPH>1` output and nodal-diameter phase selection remain open.
5. **Selective mass scaling** (`beamfsms`, fourth `*FREQUENCY` field) and
   **preload/geometric stiffness** (`beamf3`, `*STEP, PERTURBATION`) need model
   data and element stress stiffness, respectively.
6. **B32R beam eigenfrequencies** (`boxprofile`, `uprofile`) are a
   `ccx-beam` formulation issue; the solver passes the assembled matrices
   unchanged.
7. **Heat element accuracy**: the remaining `oneel20fi2/3/rs` and
   `beamhtcr2` differences come from `ccx-thermal` face quadrature/film
   handling and radiation; `DELTMX` adaptive cut-back is not implemented, so
   only the final time is comparable in `beamhtcr2`.
8. **CAX/B32/S8 heat**: rejected with a clear error because `ccx-thermal` has
   no axisymmetric, beam or shell conduction formulation.
9. **Explicit dynamic energy**: the explicit driver still reports no global
   kinetic/internal energy; adding it requires a writer contract in `ccx-io`.
