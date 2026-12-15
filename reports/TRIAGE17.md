# CalculiX Rust port — regression triage (wave 17)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite18 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE16

| status | TRIAGE16 | TRIAGE17 | delta |
|--------|---------:|---------:|------:|
| pass | 185 | **189** | **+4** |
| fail | 203 | **202** | −1 |
| unsupported | 140 | **132** | **−8** |
| error (real solver/harness errors) | 65 | **69** | +4 |
| missing reference | 49 | **50** | +1 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 189`, `failed: 202`,
`unsupported: 132`, `errors: 119` (69 real errors + 50 missing references).

There are now **391** decks with a real numerical comparison (`189 + 202`).
Eight decks left Unsupported: four `*RESTART, READ` pairs and four
`*MATRIX ASSEMBLE` decks.

## 2. Harness changes

### 2.1 `*RESTART, READ` staging

`ccx-regression` now recognises the `../test` read/write pairs, runs the
write deck first inside the isolated case directory, and copies its restart
file to the names expected by the read deck (`<reader>.rstr` and
`<reader>.rin`).

| read deck | writer deck | result |
|---|---|---|
| `beamread` | `beamwrite` | executable → **fail** (1200 deviations; restart continuation state wrong) |
| `beamread2` | `beamwrite2` | executable → **fail** (1200 deviations) |
| `beamread4` | `beamwrite` | executable → **fail** (1581 deviations) |
| `beamread3` | `beamwrite3` | **Unsupported**, companion writer is itself unsupported (`geometric nonlinearity in a Dynamic step`) |
| `beamhtfc2` | `beamhtfc` | executable pair, writer exits `singular system` → **error** |

The harness checks the writer deck's classification before allowing the read
pair, so an unsupported writer keeps the read deck Unsupported with a precise
reason.  A restart read with no companion writer stays Unsupported.

### 2.2 `*MATRIX ASSEMBLE`

The four matrix-assembly decks reference `.stiff`/`.mass` files already
present in `../test`.  The classifier now accepts each deck when all
referenced files exist, and the harness copies the files into the isolated
case directory.

| deck | files | result |
|---|---|---|
| `beampsuper2` | `beampsuper2.stiff` | **pass** |
| `beamsuper` | — (no such deck) | — |
| `beamfsuper` | `beamfsuper.stiff`, `beamfsuper.mass` | **fail** (5 deviations, up to 0.376–1.48 %) |
| `beampsuper` | `beampsuper.stiff` | **fail** (1 deviation) |
| `segmentsuper` | `segmentsuper.stiff`, `segmentsuper.mass` | runs → **missing reference** (no `.dat.ref`) |

If a referenced file is absent the deck keeps an explicit Unsupported reason
(named files).  No generator deck was needed for these four because the
files ship with `../test`.

### 2.3 Classifier review

* `*RESTART, READ` no longer blocked when a staged companion is available;
  `Model::restart` was removed from the model-level "ignored" list.
* `*MATRIX ASSEMBLE` no longer blocked unconditionally; it is classified from
  the referenced files.
* Previously enabled and re-verified: rotating gas pipes, liquid branches,
  massless consistent contact, `LayeredShell`, damage `DUCT`/`DAM`,
  cyclic diameter, complex-frequency fallback, explicit schedule and
  membranes.
* `*DAMAGE EVOLUTION` remains blocked; implicit dynamic contact and pure
  dynamic NLGEOM remain blocked.

No tolerance was relaxed.

## 3. New passes, regressions and new comparables

**New passes (4):**

| deck | cause |
|---|---|
| `beampsuper2` | matrix-assemble staging |
| `pipempc1`, `pipempc2` | fluid network/MPC convergence |
| `shell3` | composite shell solve (concurrent solver work) |

**No pass→fail or pass→error regression.**

**New errors / robustness regressions:**

| deck | transition | note |
|---|---|---|
| `artery3`, `artery4`, `artery5`, `pipempc3` | Fail → Error | mixed network Newton did not converge |
| `beamhtfc2` | Unsupported → Error | restart writer `beamhtfc` fails with singular system |

**Error → Fail (improvement):** `networkmpc2` now compares (32 deviations).

**New real comparisons (Unsupported → Fail):** `beamfsuper`, `beampsuper`,
`beamread`, `beamread2`, `beamread4`.

**Unsupported → MissingReference:** `segmentsuper` (runs; no reference).

Watched decks:

| deck | status | note |
|---|---|---|
| `shell3` | **pass** | new |
| `membrane1/2` | **pass** | unchanged |
| `membrane3` | fail | 52 mid-thickness `FORC`/shear rows, worst 10.27 % |
| `contact3`, `gap`, `gap2` | **pass** | unchanged |
| `contact15`, `contact15lin` | **pass** | unchanged |
| `contact16/17/19` | fail | 0.10–0.19 % (friction/tangential update) |
| `contact12` | fail | ~1 % line counts |
| `contact18` | fail | 91 vs 42 lines, 2 % |
| `damage1/2` | fail | `DUCT` ~1.07 %, layout 18 vs 17 / 1446 vs 1389 |
| `segment` | fail | 65 vs 83 lines; cyclic cos/sin + seam |
| `rotor`, `rotor3` | missing reference | complex-frequency fallback |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |

## 4. Remaining FAIL groups (202)

### F1 — Fluid network / CFD (11)

`artery1`, `channeljoint1a`, `channeljoint3`, `coucyl`, `coucylcent`,
`coucylcent2`, `couseg`, `gaspres`, `networkmpc2`, `poi2dturb`, `slant`.

Cause: network-MPC coupling (`networkmpc2` now compares), channel-junction
output, CFD outlet/turbulence and the stale `slant` temperature reference;
the mixed network Newton regression moved `artery3`–`5`/`pipempc3` to ERROR.
Owner: **`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`,
`channeljoint*.f`, `compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (17)

`anipla`, `beamcr`, `beamcr3`, `beampik`, `beampiso`, `beampkin`, `beamnh`,
`beampic`, `beampo2`–`beampo6`, `concretebeam`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping, creep output,
initial plastic strain, anisotropic stress recovery, `concretebeam`.
Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.  Evidence:
`../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics, dynamic contact and output (28)

`contactenergy`, `contact12`, `contact16`, `contact17`, `contact18`,
`contact19`, `cubes`, `cubesmortar`, `cubesmortar2`, `cubespring`,
`fricloop`, `friction3`, `hueeber1`–`4` (+ `_mortar`), `plate`, `punch1`,
`punch2`, `ring1`, `ring2`, `scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: `contact16/17/19` within 0.10–0.19 % (friction/tangential update);
`contact12` line counts ~1 %; `contact18` energy/line count; friction output;
mortar `CONTACT`; punch 19.92 %; `hueeber*`; CAX contact.  Owner:
**`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.
Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (11)

`edgeload`, `shell1`, `shell2`, `shell4`, `shell5`, `shell7`, `shell7rot`,
`shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes and
layer stress output; `shell3` is now pass.  Owner: **`ccx-shell` /
`ccx-fem` / `ccx-io` / `ccx-expand`**.  Evidence: `../src/norshell*.f`,
`shellsections.f`, `gen3dboun.f`, `extrapolateshell.f`.

### F5 — Beam B31/B32, sections and stiffness (18)

`b31`, `b31nodthi`, `beamcom`, `beammix`, `beamnlt`, `beampt`, `beamtor`,
`beamptrans`, `beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`, `section`,
`simplebeam`, `simplebeampipe1`, `simplebeampipe5`.

Cause: C3D8I lateral stress, nodal thickness, expanded C3D20 beam stiffness
and section output.  Owner: **`ccx-beam`**, **`ccx-solver`
(`expand_integration.rs`)**, **`ccx-io`**.  Evidence:
`../src/gen3dfrom1d.f`, `gen3dforc.f`, `beamsections.f`,
`printoutelem.f`.

### F6 — Dynamics: increments, energies and velocities (13)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `beamp2rotate`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal,
explicit response.  Owner: **`ccx-solver` (`dynamic.rs`) / `ccx-dynamics` /
`ccx-io`**.  Evidence: `../src/dyna.c`, `nonlingeo.c`, `dashpot*.f`,
`checkinclength.c`.

### F7 — Sensitivity / optimisation output (11)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`.

Cause: `DFDNFIL`/filter and feasible-direction tables, principal-stress
convention, strain-energy derivatives.  Owner: **`ccx-solver`
(`sensitivity.rs`) / `ccx-opt`**.  Evidence: `../src/designvariabless.f`,
`designresponses.f`, `objective_*.f`, `frd_sen.c`,
`filterbackwardmain.c`, `feasibledirection.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment.  Owner: **`ccx-io` (`section.rs`) +
`ccx-solver`**.  Evidence: `../src/sectionprints.f`,
`printoutface.f`, `couplings.f`.

### F9 — Frequency / modal / cyclic (8)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`, `segment`.

Cause: C3D20R mass quadrature, complex modes/modal damping, expanded B32R
eigenfrequencies, and cyclic mode selection (`segment` still selects the
sector axial mode).  Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam` /
`ccx-cyclic` / `ccx-io`**.  Evidence: `../src/arpack.c`,
`complexfreq.c`, `steadystate.c`, `cyclicsymmetrymodels.f`.

### F10 — Heat transfer (11)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamhtfcnu`, `dam`, `oneel20fi2`, `oneel20fi3`, `oneel20rs`,
`thermomech2`.

Cause: radiation/transient stepping, film/NDTEMP fields, capacity quadrature.
Owner: **`ccx-solver` (`heat.rs`) / `ccx-thermal`**.  Evidence:
`../src/heattransfers.f`, `e_c3d_rhs_th.f`, `radiate.f`, `film.f`.

### F11 — Submodel interpolation (8)

`beamf3submodel`, `beamfsubmodel`, `submodel_2d3d`,
`submodel_2d3d_thermal`, `submodelbeamp`, `submodeltwobeam`,
`submodeltwobeamnlgeom`, `submodeltwobeamtemp`.

Cause: FRD boundary/temperature interpolation and NLGEOM submodel stepping.
Owner: **`ccx-solver` (`submodel.rs`) / `ccx-submodel`**.  Evidence:
`../src/init_submodel.f`, `interpolsubmodel.f`.

### F12 — Pre-tension / cyclic-transform coupling (5)

`pret1`, `pret4`, `coupling13`, `coupling14`, `segmentlintemp`.

Cause: surface pre-tension force/stress and cyclic/transform coupling output.
Owner: **`ccx-solver` (`pretension.rs`, `mpc.rs`) / `ccx-io`**.  Evidence:
`../src/pretensionsections.f`, `cyclicsymmetrymodels.f`,
`generatecycmpcs.f`.

### F13 — Substructure generation (2)

`substructure`, `substructure2`: `.mtx` has 3 lines instead of 551/8001.
Owner: **`ccx-cli` / `ccx-solver` (`substructure.rs`)**.  Evidence:
`../src/substructuregen.f`, `matrixassembles.f`.

### F14 — Step / load / equation semantics (11)

`achtel2`, `achtel9`, `achtel29`, `achtelcas`, `circ10dload`, `circ10p`,
`circ10pcent`, `circ10pnl`, `dloadlinI`, `disconnect`, `hinge`.

Cause: multi-step `OP=NEW`/boundary inheritance, centrifugal body loads,
equation removal, hinge MPC.  Owner: **`ccx-input` / `ccx-solver`**.
Evidence: `../src/modelchanges.f`, `equations.f`, `bounadd.f`, `cload.f`.

### F15 — NLGEOM solids / contact patches (8)

`beamcontact`, `beammr`, `beammrco`, `beammrlin`, `beamnlptp`,
`beamstraight`, `dist`, `scheibe`.

Cause: total-Lagrangian/contact convergence and output counts.  Owner:
**`ccx-solver` (`nonlinear.rs`) / `ccx-contact`**.  Evidence:
`../src/nonlingeo.c`, `calcresidual.c`, `results.c`, `gencontelem_*.f`.

### F16 — 1-D/2-D expansion and output layout (24)

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp_huge_expansion`,
`beamperror`, `beamplane`, `beamprb`, `beamrb`, `beamrb2`, `beamt`,
`beamuamp`, `mass3`, `oneeltruss`, `planestress4`, `rot4`, `segment1`,
`segment2`, `segmentsmooth`, `segmentsmooth2`, `segmentsmooth3`,
`segmentunsmooth`, `zerocoeff`, `shell1lin`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals.  Owner: **`ccx-io` / `ccx-expand`**.  Evidence: `../src/frd.c`,
`noelfiles.f`, `extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Membranes/truss, user material and damage output (6)

`damage1/2`: `DUCT` values within ~1.07 %, layout 18 vs 17 / 1446 vs 1389.
`membrane3`: 52 mid-thickness `FORC`/shear rows (worst 10.27 %).  `truss2`:
NLGEOM stress 96 % off.  `acou5`, `leifer2`: embedded user-material output.
Owners: **`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`),
`ccx-io`, `ccx-materials-advanced`**.

### F18 — Restart continuation and matrix assembly (5)

`beamread`, `beamread2`, `beamread4` (restart state continuation is zero/wrong
after the staged write) and `beamfsuper`, `beampsuper` (superelement
assembly output differs from the reference; `beampsuper2` passes).
Owner: **`ccx-solver` (`restart.rs`, `substructure.rs`) / `ccx-cli`**.
Evidence: `../src/restartread.f`, `restartwrite.f`, `matrixassembles.f`.

## 5. Remaining Unsupported groups (132)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 8 | fluid: `ABSOLUTE TO RELATIVE` (Moehring/vortex), U1/UP1, `PIPE MANNING FLEXIBLE` | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 4 | contact in an **implicit** Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 | `beamread3`: restart companion `beamwrite3` is itself unsupported (dynamic NLGEOM) | harness / `ccx-solver` |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

`*MATRIX ASSEMBLE` and the stageable `*RESTART, READ` pairs no longer appear
here; `beamhtfc2` became an ERROR because its writer fails.

## 6. ERROR decks (69 real + 50 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 10 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `pipe2`, `pret5`, `pret6` |
| 10 | fluid/CFD | `artery3`–`artery5`, `pipempc3`, `channelcbs`, `coucylcentcomp`, `coucylcomp`, `cousegcomp`, `gaspipe8-cfd-pressure-split`, `centheat1` |
| 7 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `friction1`, `anipla2`, `anipla3`, `anipla4` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 4 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `rotor2` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3`, `sens_freq_disp_cyc_explicit/implicit` |
| 3 | remaining timeouts | `chanson1`, `thread`, `metalforming` |
| 3 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `contact4badnl` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | embedded user material runtime | `acouquad`, `largerot7` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 | restart writer failure | `beamhtfc2` (`beamhtfc` singular system) |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

The new errors are `artery3/4/5` and `pipempc3` (mixed network Newton) plus
`beamhtfc2` (restart writer failure).  `networkmpc2` left ERROR for a real
comparison.

**Missing reference (50).**  TRIAGE16's 49 plus `segmentsuper` (now runs with
the copied `.stiff`/`.mass` files, but `../test` has no `segmentsuper.dat.ref`).
Reference-set maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 34 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* New tests cover restart write/read staging, unsupported companion
  detection and matrix-assemble external files.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite18` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: friction/tangential update (`contact16/17/19` ≤0.19 %), `contact12/18`, punch; `thread`/`metalforming` | `ccx-solver` (`dynamic.rs`, `contact.rs`), `ccx-contact`, `ccx-io` | 28 FAIL + 2 timeouts |
| 2 | Fluid: mixed network Newton (`artery3`–`5`, `pipempc3`), remaining network MPC/outlet | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 11 FAIL + 10 ERROR + 8 Unsupported |
| 3 | Material: `anipla2/3/4` non-convergence, return mapping/`*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 3 ERROR + 10 Unsupported |
| 4 | Restart continuation state and superelement assembly output | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 5 FAIL + 1 ERROR |
| 5 | Membrane3 FORC, damage `DUCT` layout, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 24 + 6 FAIL |
| 6 | Cyclic cos/sin + seam (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 7 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 11 FAIL + 2 Unsupported |
| 8 | Dynamics `zerovel`/`equrem2/3/4`, energies, explicit response | `ccx-solver` (`dynamic.rs`), `ccx-io` | 13 FAIL + 22 Unsupported |
| 9 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 10 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 11 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 12 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 13 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 14 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 15 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 16 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM | various | ~60 Unsupported |

## 9. Notes for the next wave

* Restart staging is functional (`beamread`, `beamread2`, `beamread4` run),
  but all three fail because the continuation state is wrong; `beamhtfc2`
  fails at its writer.  `beamread3` is blocked by its unsupported writer.
* Matrix assembly now runs from the `.stiff`/`.mass` files already present in
  `../test`: `beampsuper2` passes, `beamfsuper`/`beampsuper` compare, and
  `segmentsuper` hits the reference-set gap.
* `shell3` and `pipempc1/2` are the new passes; `artery3/4/5` and `pipempc3`
  are the notable robustness regressions (mixed network Newton).
* No tolerance was changed and no file was written into `../test`.
