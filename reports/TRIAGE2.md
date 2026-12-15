# CalculiX Rust port — regression triage (wave 2)

Suite: 643 decks in `../test` (642 `*.inp`; `*.rfn.inp` generated files are
skipped exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs`, rebuilt from the current workspace with
`cargo build -p ccx-cli` for this run.

Harness: `rust/crates/ccx-regression`, per-case timeout 1200 s, 8 jobs:

```text
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite2 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md`, `rust/reports/suite.json`.

Comparison criteria are unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks). **No
tolerance was relaxed.** The report contains no wall-clock field; the
`runs_are_deterministic` harness test and the timestamp-free `report.rs`
renderer are unchanged.

## Totals and progress vs the previous triage

| status | previous (TRIAGE.md) | now | delta |
|--------|---------------------:|----:|------:|
| pass | 21 | **65** | **+44** |
| fail | 67 | 138 | +71 |
| unsupported | 490 | **352** | **−138** |
| error | 30 | 63 | +33 |
| missing reference | 34 | 24 | −10 |
| **total** | **642** | **642** | — |

The fail count rose because **138 previously unsupported/error decks are now
actually executed and compared**. The number of decks with a real numerical
comparison went from 88 (`21 pass + 67 fail`) to **203** (`65 pass + 138
fail`), plus 63 decks that reached the solver and failed with a clear error.
Unsupported decks fell by 138.

### Newly enabled feature families (classification changes)

This wave updates `ccx-regression` to follow the code that is now in
`ccx-solver`/`ccx-cli`:

* **contact** (`*CONTACT PAIR`, `*SURFACE INTERACTION`, `*FRICTION`,
  `*SURFACE BEHAVIOR` including TIED/EXPONENTIAL/TABULAR) is run instead of
  being classified unsupported;
* **plain `*TIE`** is now parsed and turned into MPCs by
  `ccx-solver::mpc::generate_equations`; only `CYCLIC SYMMETRY`/`MULTISTAGE`
  ties remain unsupported (24 decks);
* **NLGEOM**, plastic (isotropic/kinematic/combined), Neo-Hooke
  hyperelasticity, Norton creep, thermal expansion, initial stress and
  initial plastic strain run through the nonlinear driver;
* **fluid networks (`D`) and incompressible CFD (`F3D8`/`F3D8R`/`F3D4`/
  `F3D6`)** are dispatched to `ccx-solver::fluid`; unsupported
  `*FLUID SECTION` laws are classified precisely (free-surface channels,
  rotating gas pipes, branch/restrictor/labyrinth laws, ...);
* **surface-form `*PRE-TENSION SECTION`**, `*NO ANALYSIS`,
  `*CHANGE MATERIAL` and `*CHANGE SOLID SECTION` run;
* frequency, dynamics, heat transfer and `*SECTION PRINT` remain runnable.

Genuinely unimplemented variants are still `Unsupported` with a precise
reason instead of turning into false failures: cyclic/multistage ties,
beam-form pre-tension, non-plain `*MODEL CHANGE`, `*CHANGE FRICTION`,
`*CHANGE SURFACE BEHAVIOR`, `*CHANGE CONTACT TYPE`, modal heat transfer,
SSSD, body heat flux, Newton self-gravity, nonlinear springs, `*GAP`,
Johnson-Cook flow stress and damage criteria.

### New passes worth noting

Directly attributable to the newly enabled families:

* ties: `beamptied1`, `beamptied1noadjust`, `beamptied2`;
* fluid network/CFD: `branch1`, `branch2`, `gaspipe6`, `gaspipe8`,
  `gaspipe13`–`gaspipe15`, `pipe`, `pipempc2`, `pipempc3`;
* contact: `contact3`, `contact4`, `contact6`;
* dynamics output: `dyncube`, `dyncubeexp`, `zerovel`;
* multi-step/output: `beamd2`, `changesolidsection`;
* formerly failing/error decks now passing: `largerot1`, `capacitor`,
  `achtelp`, `oneel`, `oneel20df`, `oneel20fi`, `planestress`,
  `planestress2`, `beamequset`, `patch_c3d8i`, `resstress1`.

## FAIL groups (138 decks)

Every entry is classified from the produced files/`suite.json`, not from the
deck name. Owners follow the crate that has to change.

### F1 — Fluid network / CFD results and increments (24)

`artery1`, `artery3`–`artery5`, `beamhtfcnu`, `cou2d`, `couette1`,
`couette2`, `couette5`, `gaspipe-fanno10`, `gaspipe1`, `gaspipe1-oil`,
`gaspipe11`, `gaspipe12`, `gaspipe2`–`gaspipe5`, `gaspipe7`,
`gaspipe8-cfd-pressure`, `gaspipe8-oil`, `pipempc1`, `poi2dturb`, `slant`.

Causes: missing temperature/energy coupling in the isothermal network
driver, Fanno mass-flow differences, CFD velocity/pressure block
differences, and network output blocks (`.dat`/`.frd`). Owner:
**`ccx-solver` (`fluid.rs`) / `ccx-fluid` / `ccx-cfd`**.

### F2 — 1D/2D FRD mesh expansion still missing (7)

`truss`, `oneeltruss`, `planestress4`, `disconnect`, `zerocoeff`,
`simplebeampipe5`, `boxprofile2`.

The reference writes expanded C3D8I/C3D20 meshes (`gen3d*.f`); the port still
writes the original 1D/2D connectivity. Owner: **`ccx-io`** (FRD writer).

### F3 — Beam B31/B32 formulation and section-point output (11)

`b31`, `b31nodthi`, `beamlin`, `rot1`, `rot2`, `simplebeam`,
`simplebeampipe1`, `simplebeampipe2`, `simplebeampipe4`, `beammpc`,
`beammrlin`.

Still the old F4/F9: one stress row per section point instead of per
integration point × section point, B32 shear/rotation kinematics, general
sections and beam MPC/end-release differences. Owner: **`ccx-beam`**
(section stresses) and **`ccx-io`** (row layout).

### F4 — Beam/pipe eigenfrequencies (2)

`boxprofile`, `uprofile`: B32R eigenvalues differ by several percent.
Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam`**.

### F5 — Shell S8R numerics and output (8)

`edgeload`, `rot4`, `shell3`, `shell6`, `shell6rot2`, `shell7`,
`shell7rot`, `shell7rot2`.

S8R stiffness/rotation kinematics, extra/missing output blocks (`rot4`
writes an extra temperature block). Owner: **`ccx-shell` / `ccx-fem` /
`ccx-io`**.

### F6 — Frequency/modal solver (4)

`beamf`, `beamf3`, `beamfsms`, `beamf4`: complex eigenfrequencies, modal
damping and modal-dynamic output. Owner: **`ccx-solver` (`frequency.rs`)**.

### F7 — Dynamic integration and increment output (12)

`beamdynamic`, `beamexpdy1`, `beamimpdy1`, `beamimpdy1nodirect`,
`beamimpdy2`, `cube2`, `dashpot5`, `dashpot6`, `equrem1`, `equrem2`,
`equrem3`, `press_expl_c3d8i`.

Newmark/explicit increment schedules, velocities, dashpot integration and
equation removal in dynamic steps. Owner: **`ccx-solver` (`dynamic.rs`) /
`ccx-dynamics`**.

### F8 — Heat-transfer stepping and nonlinear heat (6)

`beamhtcr2`, `dam`, `oneel20df2`, `oneel20fi2`, `oneel20fi3`,
`oneel20rs`.

Transient stepping/output frequency, nonlinear boundary iterations,
initial steady state and heat + damage material. Owner: **`ccx-solver`
(`heat.rs`) / `ccx-thermal`**.

### F9 — Contact output and contact numerics (9)

`beamcontact`, `contact1`, `contact5`, `contactenergy`, `cubes`,
`cubef2f3`, `punch1`, `punch2`, `testmortar`.

Missing `CONTACT` FRD blocks / `*CONTACT FILE` increments, contact spring
energy, tied/exponential law numerics on quadratic faces, and friction
active-set convergence. Owner: **`ccx-solver` (`contact.rs`) /
`ccx-contact`, `ccx-io` (CONTACT block)**.

### F10 — `*SECTION PRINT` integrated surface forces (8)

`coupling3`, `coupling6`, `coupling7`, `coupling9`, `coupling10`,
`coupling11`, `coupling12`, `cyl`.

The `total surface force ... moment about the origin` block differs even
though the block is now written. Owner: **`ccx-io` (`section.rs`) with
integrated forces from `ccx-solver`**.

### F11 — NLGEOM / solid nonlinear numerics (18)

`ax6`, `axiplane`, `beamdelay`, `beammr`, `beammrco`, `beamnld`,
`beamnlptp`, `beamnlt`, `beamplane`, `beamrb`, `beamrb2`, `beamstraight`,
`beamuamp`, `beamwrite`, `beamwrite2`, `hinge`, `dist`, `scheibe`.

Large deviations are in displacements/stresses of the total-Lagrangian
driver and in increment/output counts (e.g. `dist`, `scheibe`). Owner:
**`ccx-solver` (`nonlinear.rs`) / `ccx-nonlinear`**.

### F12 — Material nonlinearity (6)

`beamnh`, `beampik`, `beampiso`, `beampkin`, `beampt`, `inistrain2`.

Plastic/hyperelastic return mapping and initial plastic strain. Owner:
**`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.

### F13 — Thermal expansion in structural steps (5)

`beam20t`, `beamt`, `beamt3`, `beamt4`, `thermomech2`.

Stress/displacement differences with `*EXPANSION` + `*TEMPERATURE` and
thermo-mechanical stepping. Owner: **`ccx-solver` (`nonlinear.rs`) /
`ccx-io`**.

### F14 — Step/load semantics, equations and rigid output (11)

`achtel2`, `achtel9`, `achtel29`, `achtelcas`, `achtelc`, `beamp2`,
`beampfix`, `beampic`, `dloadlinI`, `planestress3`, `beamprb`.

`*EQUATION` selection/output, centrifugal load (`achtelc`), multi-step
`OP=NEW`/boundary inheritance, ignored `SOLVER=` parameter, equation
removal, and rigid-body FRD output. Owner: **`ccx-input` / `ccx-solver`**.

### F15 — Surface-form pre-tension (2)

`pret1`, `pret4`: the pre-tension MPCs are generated, but the resulting
displacement/stress field differs. Owner: **`ccx-solver`
(`pretension.rs`)**.

### F16 — 2D/axisymmetric DAT components (3)

`axial`, `planestrain`, `planestrain2`: component count/`FORC` blocks for
CAX/CPE output. Owner: **`ccx-io` (`dat.rs`)**.

### F17 — Remaining FRD/DAT output blocks (2)

`beamperror` (`ERROR` block), `segmentunsmooth` (`ERROR` block + coordinate
round-off). Owner: **`ccx-io`**.

## Unsupported groups (352 decks)

Classification now follows the parsed model. Counts are exact; examples are
abbreviated.

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 36 | `*FLUID SECTION` law without a network implementation (rotating gas pipe, preswirl nozzle, branch/restrictor/labyrinth, characteristic, ...) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 27 | non-isotropic elasticity (`TYPE=ORTHO/ANISO/ENGINEERING CONSTANTS`) | `ccx-fem` / `ccx-material` |
| 24 | `*TIE, CYCLIC SYMMETRY` / `MULTISTAGE` (needs sector geometry) | `ccx-solver` / `ccx-cyclic` |
| 24 | free-surface channel section (`CHANNEL ...`) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 20 | user material `*USER MATERIAL` | `ccx-material` |
| 20 | sensitivity/optimisation (`*SENSITIVITY` etc.) | `ccx-opt` |
| 18 | steady-state dynamics (`*STEADY STATE DYNAMICS`) | `ccx-solver` (`frequency.rs`) |
| 15 | geometric nonlinearity in a `*DYNAMIC` step | `ccx-solver` (`dynamic.rs`) / `ccx-dynamics` |
| 14 | `*TRANSFORM` coordinate systems | `ccx-solver` |
| 11 | mesh refinement (`*REFINE MESH`) | `ccx-remesh` |
| 9 | submodelling (`*SUBMODEL`) | `ccx-submodel` |
| 9 | `DCOUP3D` / distributing coupling elements | `ccx-contact` / `ccx-solver` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 20 | nonlinear driver on beam/shell/truss/membrane (`B32`, `S8R`, `S8`, `B32R`, `T3D3`, `M3D3/4/8`) | `ccx-beam` / `ccx-shell` / `ccx-nonlinear` |
| 6 | user element `US3` | `ccx-fem` |
| 6 | contact in a `*DYNAMIC` step | `ccx-solver` |
| 5 | restart `*RESTART, READ` | `ccx-restart` |
| 5 | coupled temperature–displacement procedure | `ccx-solver` / `ccx-thermal` |
| 5 | non-isotropic thermal expansion | `ccx-solver` / `ccx-material` |
| 5 | contact `TYPE=MASSLESS` | `ccx-contact` |
| 4 | substructure / superelements | `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 4 | contact in a `*FREQUENCY` step | `ccx-solver` |
| 3 | procedure `Other` (`*SUBSTRUCTURE`) | `ccx-substructure` |
| 3 | buckling (`Procedure::Buckle`) | `ccx-solver` |
| 3 | modal heat transfer (`*HEAT TRANSFER, FREQUENCY/MODAL DYNAMIC`) | `ccx-solver` (`heat.rs`) |
| 3 | user element `U1` | `ccx-fem` |
| 3 | electromagnetics | `ccx-em` |
| 3 | contact heat transfer (`*GAP CONDUCTANCE`) | `ccx-thermal` / `ccx-contact` |
| 3 | heat driver without CAX support (`CAX6/8/8R`) | `ccx-solver` (`heat.rs`) |
| 2 | viscous procedure (`*VISCO`) | `ccx-material` |
| 2 | user-defined initial conditions | `ccx-material` |
| 2 | `*CHANGE FRICTION` | `ccx-input` / `ccx-solver` |
| 2 | `*CHANGE CONTACT TYPE` | `ccx-input` / `ccx-solver` |
| 2 | Mohr–Coulomb material | `ccx-material` |
| 2 | material nonlinearity in a `*DYNAMIC` step | `ccx-solver` |
| 2 | Johnson-Cook flow stress | `ccx-material` |
| 2 | gap element data (`*GAP`) | `ccx-elements3` / `ccx-input` |
| 2 | damage initiation | `ccx-material` |
| 2 | beam/shell heat transfer (`B32`, `B32R`) | `ccx-solver` (`heat.rs`) |
| 1 | thermal expansion in a `*FREQUENCY` step | `ccx-solver` |
| 1 | temperature field read from FRD (`*TEMPERATURE, FILE=`) | `ccx-solver` / `ccx-input` |
| 1 | `*CHANGE SURFACE BEHAVIOR` | `ccx-input` / `ccx-solver` |
| 1 | design variables | `ccx-opt` |
| 1 | random response (`*ROBUST DESIGN`) | `ccx-random` |
| 1 | nonlinear spring (`*SPRING, NONLINEAR`) | `ccx-elements3` |
| 1 | Newton self-gravity (`*PHYSICAL CONSTANTS`) | `ccx-solver` (`loads.rs`) |
| 1 | network MPCs | `ccx-solver` (`fluid.rs`) |
| 1 | `*USE REFINED MESH` | `ccx-remesh` |
| 1 | material nonlinearity in a `*FREQUENCY` step | `ccx-solver` |
| 1 | hyperelastic Ogden | `ccx-material` |
| 1 | liquid pipe section without implementation | `ccx-solver` (`fluid.rs`) |

## ERROR groups (63 decks)

These are not comparison failures: the solver aborted before producing a
comparable pair of files.

| count | cause | decks | owner |
|------:|-------|-------|-------|
| 3 | **stack overflow (new regression: `mass1/2/3` passed or failed normally before)** | `mass1`, `mass2`, `mass3` | `ccx-solver` |
| 11 | dense Newton limit (6000/2500 dofs) | `hueeber1`–`hueeber4` (+ `_mortar`), `cubef2f1/2`, `rotor` | `ccx-solver` (`nonlinear.rs`) |
| 6 | singular static/reduced system | `beamhtfc`, `contact4tet`, `furnace`, `interface1`, `networkmpc2`, `pipe2` | `ccx-solver` |
| 5 | singular tangent in nonlinear iteration | `cubespring`, `fricloop`, `friction1`, `friction3`, `inistrain` | `ccx-solver` / `ccx-contact` |
| 3 | MPC master dof missing | `equrem4`, `opt2`, `rotor2` | `ccx-solver` |
| 3 | MPC dependent dof missing | `beam8p_mpc`, `pret5`, `pret6` | `ccx-solver` |
| 3 | singular heat-transfer matrix | `beamhtbo`, `beamth`, `tempdiscon` | `ccx-solver` (`heat.rs`) / `ccx-thermal` |
| 3 | network element without `*FLUID SECTION` | `gaspipe-fanno9`, `massflow_percent_ccx`, `primaryair` | `ccx-solver` (`fluid.rs`) |
| 3 | mortar on quadratic slave faces not implemented | `contact4_mortar`, `cubesmortar`, `cubesmortar2` | `ccx-contact` |
| 3 | pre-tension geometry (normal/usable faces) | `pret2`, `pret7`, `thread` | `ccx-solver` (`pretension.rs`) |
| 3 | contact face label invalid for CAX elements | `bolt`, `ring1`, `ring2` | `ccx-solver` (`contact.rs`) |
| 6 | fluid network non-convergence | `gaspipe-fanno8-oil`, `gaspipe8-cfd-massflow`, `gaspipe8-cfd-pressure-split`, `gaspipe9`, `linearnet`, `small_pressure_gradient` | `ccx-solver` (`fluid.rs`) |
| 3 | CFD data problems (empty constants, rho/mu, general `*EQUATION`) | `beamp3`, `channelcbs`, `cousegcomp` | `ccx-solver` (`fluid.rs` / `ccx-cfd`) |
| 2 | nonlinear increment did not converge | `beamp2rotate`, `beampd` | `ccx-solver` (`nonlinear.rs`) |
| 2 | material has no `*ELASTIC` (hyperelastic-only) | `beamhf`, `beampl` | `ccx-solver` (`nonlinear.rs`) |
| 2 | heat loads not implemented | `beamhtbf` (`*DFLUX,BF`), `beamhtcr` (Newton) | `ccx-solver` (`heat.rs`) |
| 1 | degenerate master contact face | `plate` | `ccx-contact` |
| 1 | timeout >1200 s | `beamdy7` | `ccx-solver` (performance) |

## Missing reference (24 decks)

`beam8f`, `beamdy1`–`beamdy19` variants (`*bm`/`*dd`), `beamdynamic2`,
`beamf2`, `beamptied7`, `dashpot1`, `dloadlin20f`, `dloadlinIf`,
`simplebeampipe3`, `spring3`–`spring5`.

`../test` has no `.frd.ref` for them; the harness reports
`MissingReference` exactly like `../test/compare`. Reference-set maintenance,
not a solver defect.

## Re-prioritised backlog by impact

Impact = decks unblocked/moved from Unsupported or ERROR to a real comparison
(and, for existing FAIL groups, decks that can turn green).

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Sparse Newton / raise dense limit for nonlinear steps (11 ERROR + large NLGEOM decks) | `ccx-solver` (`nonlinear.rs`) | 11 blocked + many F11 |
| 2 | Fix `mass1/2/3` stack overflow (regression) | `ccx-solver` | 3 ERROR |
| 3 | Finish fluid network/CFD energy coupling, Fanno convergence and `*FLUID SECTION` laws | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 24 FAIL + 6 ERROR + 61 Unsupported |
| 4 | Contact: CONTACT FRD block, mortar on quadratic faces, friction active set, CAX face labels | `ccx-solver`/`ccx-contact`/`ccx-io` | 9 FAIL + 6 ERROR |
| 5 | Beam B31/B32 section-point stresses, general sections and FRD expansion | `ccx-beam`, `ccx-io` | 11 FAIL + 7 FAIL |
| 6 | Shell S8R kinematics/output | `ccx-shell`, `ccx-fem`, `ccx-io` | 8 FAIL |
| 7 | NLGEOM solid/material/thermal accuracy | `ccx-solver` (`nonlinear.rs`), `ccx-material` | 18 + 6 + 5 FAIL |
| 8 | Dynamic stepping/velocities/equation removal | `ccx-solver` (`dynamic.rs`), `ccx-dynamics` | 12 FAIL + 15 Unsupported |
| 9 | Frequency/modal + SSSD | `ccx-solver` (`frequency.rs`) | 4 FAIL + 18 Unsupported |
| 10 | Heat transient/nonlinear stepping + CAX/B32 heat elements | `ccx-solver` (`heat.rs`), `ccx-thermal` | 6 FAIL + 3 Unsupported |
| 11 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 8 FAIL |
| 12 | Non-isotropic elasticity/expansion | `ccx-fem`, `ccx-material` | 27 + 5 Unsupported |
| 13 | Plain/cyclic tie completion (PLAIN now passes; cyclic needs sector data) | `ccx-solver`, `ccx-cyclic` | 24 Unsupported |
| 14 | Step/load/equation semantics (`OP=NEW`, `*EQUATION`, centrifugal) | `ccx-input`, `ccx-solver` | 11 FAIL |
| 15 | Remaining user materials/elements, sensitivity, remesh, submodel, restart, substructure, transforms | `ccx-material`, `ccx-fem`, `ccx-opt`, `ccx-remesh`, `ccx-submodel`, `ccx-restart`, `ccx-substructure`, `ccx-solver` | ~110 Unsupported |

## Notes for the next wave

* The suite now exercises 203 decks numerically (was 88); regressions are
  therefore easier to see.  `mass1/2/3` appeared as stack overflows during
  this validation but were not caused by `ccx-regression`.
* Unsupported classification is model-driven where possible (tie flavour,
  pre-tension form, fluid section law, element family of the nonlinear
  driver) and text-driven only for cards `ccx-input` does not store.
* No generated artifacts were left under `rust/reports/tmp`; nothing was
  written into `../test`.
