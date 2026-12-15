# CalculiX Rust port — regression triage (wave 18)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite19 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE17

| status | TRIAGE17 | TRIAGE18 | delta |
|--------|---------:|---------:|------:|
| pass | 189 | **203** | **+14** |
| fail | 202 | **198** | −4 |
| unsupported | 132 | **125** | **−7** |
| error (real solver/harness errors) | 69 | **66** | −3 |
| missing reference | 50 | **50** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 203`, `failed: 198`,
`unsupported: 125`, `errors: 116` (66 real errors + 50 missing references).

There are now **401** decks with a real numerical comparison (`203 + 198`).
No pass regresses.

## 2. Classifier updates

`crates/ccx-regression/src/suite.rs` — fluid laws now mirror the mixed-fluid
solver (`absolute_relative.f`, `vortex.f`, `moehring.f`, user pressure
elements):

* **`ABSOLUTE TO RELATIVE` / `RELATIVE TO ABSOLUTE` (ATR/RTA)** runnable;
* **`VORTEX FREE` / `VORTEX FORCED`** runnable;
* **`MOEHRING CENTRIFUGAL` / `MOEHRING CENTRIPETAL`** runnable;
* **`U1` / `UP1`** user pressure laws runnable;
* **`PRESWIRL NOZZLE`** (spaced spelling) added;
* still Unsupported: `PIPE MANNING FLEXIBLE` (`artery2` only fluid deck left).

Contact, `shell3`, massless proximal, damage `DUCT`/`DAM`, LayeredShell,
cyclic diameter, complex-frequency fallback, explicit schedule and membrane
staging already required no additional rule.  `US3`/`U1` user elements and
Green/orientation sensitivity remain Unsupported because the solver still
does not dispatch them.  No tolerance changed.

## 3. New passes and regressions

**New passes (14):**

| cause | decks |
|---|---|
| mixed fluid laws | `moehring`, `vortex1`, `vortex2`, `vortex3`, `unet1`, `unetp1` |
| mixed network/CFD convergence | `pipempc3`, `centheat1`, `gaspipe8-cfd-pressure-split` |
| contact follower load | `contact16`, `contact17`, `contact19` |
| beam / explicit dynamics | `beamt`, `press_expl_c3d8i` |

**No pass→fail or pass→error regression.**

Other movements:
* `Unsupported → Fail`: `primaryair` (`VORTEX FORCED`, 115 vs 97 lines).
* `Error → Pass`: `pipempc3`, `centheat1`, `gaspipe8-cfd-pressure-split`.
* `Fail → Pass`: `beamt`, `contact16/17/19`, `press_expl_c3d8i`.
* No `Error → Fail` or `Fail → Error` transitions.

Watched decks:

| deck | status | note |
|---|---|---|
| `moehring`, `vortex1`–`3` | **pass** | new mixed fluid laws |
| `primaryair` | fail | 115 vs 97 lines (forced-vortex deck) |
| `pipempc1/2/3` | **pass** | all network-MPC decks |
| `gaspipe8-cfd-pressure-split`, `centheat1` | **pass** | new |
| `unet1`, `unetp1` | **pass** | user pressure elements |
| `contact16`, `contact17`, `contact19` | **pass** | follower-load fix |
| `contact12` | fail | 703/710, 663/669 lines (~1 %) |
| `contact18` | fail | 25 vs 42 lines, 2 % displacement |
| `shell3` | **pass** | unchanged |
| `damage1/2` | fail | `DUCT` values ~1.07 %, layout 18 vs 17 / 1446 vs 1389 |
| `segment` | fail | 65 vs 83 lines; cyclic cos/sin + seam |
| `rotor`, `rotor3` | missing reference | complex-frequency fallback |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |

## 4. Remaining FAIL groups (198)

### F1 — Fluid network / CFD (12)

`artery1`, `channeljoint1a`, `channeljoint3`, `coucyl`, `coucylcent`,
`coucylcent2`, `couseg`, `gaspres`, `networkmpc2`, `poi2dturb`,
`primaryair`, `slant`.

Cause: channel-junction output, CFD outlet/turbulence, forced-vortex line
layout (`primaryair`) and the stale `slant` temperature reference.  Owner:
**`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`,
`channeljoint*.f`, `compfluidfem.c`, `e_c3d_v1rhs.f`, `vortex.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (17)

`anipla`, `beamcr`, `beamcr3`, `beampik`, `beampiso`, `beampkin`, `beamnh`,
`beampic`, `beampo2`–`beampo6`, `concretebeam`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping, creep output,
initial plastic strain, anisotropic stress recovery.  Owner:
**`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.  Evidence:
`../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics and output (25)

`contactenergy`, `contact12`, `contact18`, `cubes`, `cubesmortar`,
`cubesmortar2`, `cubespring`, `fricloop`, `friction3`, `hueeber1`–`4`
(+ `_mortar`), `plate`, `punch1`, `punch2`, `ring1`, `ring2`,
`scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: `contact12` line counts/increment end, `contact18` ELKE/CELS/step,
friction output, mortar `CONTACT`, punch 19.92 %, `hueeber*`, CAX contact.
Owner: **`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`,
`ccx-io`**.  Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (11)

`edgeload`, `shell1`, `shell2`, `shell4`, `shell5`, `shell7`, `shell7rot`,
`shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes and
layer stress output (`shell3` passes).  Owner: **`ccx-shell` / `ccx-fem` /
`ccx-io` / `ccx-expand`**.  Evidence: `../src/norshell*.f`,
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

### F6 — Dynamics: increments, energies and velocities (12)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `beamp2rotate`, `equrem1`–`equrem4`,
`zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal,
explicit response (`press_expl_c3d8i` now passes).  Owner: **`ccx-solver`
(`dynamic.rs`) / `ccx-dynamics` / `ccx-io`**.  Evidence: `../src/dyna.c`,
`nonlingeo.c`, `dashpot*.f`, `checkinclength.c`.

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

### F16 — 1-D/2-D expansion and output layout (23)

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp_huge_expansion`,
`beamperror`, `beamplane`, `beamprb`, `beamrb`, `beamrb2`, `beamuamp`,
`mass3`, `oneeltruss`, `planestress4`, `rot4`, `segment1`, `segment2`,
`segmentsmooth`, `segmentsmooth2`, `segmentsmooth3`, `segmentunsmooth`,
`zerocoeff`, `shell1lin`.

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

`beamread`, `beamread2`, `beamread4` (restart continuation state) and
`beamfsuper`, `beampsuper` (superelement assembly output; `beampsuper2`
passes).  Owner: **`ccx-solver` (`restart.rs`, `substructure.rs`) /
`ccx-cli`**.  Evidence: `../src/restartread.f`, `restartwrite.f`,
`matrixassembles.f`.

## 5. Remaining Unsupported groups (125)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) — not dispatched by `ccx-solver` | `ccx-fem` / `ccx-solver` |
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
| 1 | fluid: `artery2` (`PIPE MANNING FLEXIBLE`) | `ccx-fluid` |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

Fluid unsupported is down to **a single deck** (`artery2`); mixed-fluid
ATR/RTA, vortex, Moehring, U1/UP1 and preswirl are no longer blocked.

## 6. ERROR decks (66 real + 50 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 10 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `pipe2`, `pret5`, `pret6` |
| 7 | fluid/CFD | `artery3`–`artery5`, `channelcbs`, `coucylcentcomp`, `coucylcomp`, `cousegcomp` |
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

`centheat1`, `gaspipe8-cfd-pressure-split` and `pipempc3` left ERROR for
passes; no new errors.

**Missing reference (50).**  `beam8f`, `beamdy*`, `dashpot*`, `dloadlin*`,
`mass2`, `shellf*`, `simplebeampipe3`, `spring3-5`, `segmentsuper`, and the
10 `beamdy7`/`rotor*`/`seg*` decks now running.  Reference-set maintenance,
not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 34 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite19` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: `contact12` increment/line counts, `contact18` ELKE/CELS, friction output, punch | `ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io` | 25 FAIL |
| 2 | Material: `anipla2/3/4` non-convergence, return mapping/`*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 3 ERROR + 10 Unsupported |
| 3 | Fluid: `artery3/4/5` mixed Newton, channel-junction/CFD outlet, `primaryair`, `artery2` | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 12 FAIL + 7 ERROR + 1 Unsupported |
| 4 | Restart continuation state and superelement assembly output; `thread`/`metalforming` | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 5 FAIL + 1 ERROR + 2 timeouts |
| 5 | Membrane3 FORC, damage `DUCT` layout, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 23 + 6 FAIL |
| 6 | Cyclic cos/sin + seam (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 7 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 11 FAIL + 2 Unsupported |
| 8 | Dynamics `zerovel`/`equrem2/3/4`, energies | `ccx-solver` (`dynamic.rs`), `ccx-io` | 12 FAIL + 22 Unsupported |
| 9 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 10 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 11 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 12 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 13 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 14 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 15 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 16 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM | various | ~65 Unsupported |

## 9. Notes for the next wave

* Mixed-fluid support is complete except `artery2` (`PIPE MANNING FLEXIBLE`):
  `moehring`, `vortex1`–`3`, `unet1`/`unetp1`, `pipempc1`–`3`,
  `centheat1` and `gaspipe8-cfd-pressure-split` are green.  `primaryair`
  compares and fails on line count.
* `contact16/17/19` pass with the follower-load work; `contact12`/`contact18`
  remain the contact blockers.
* `shell3` stays green; `damage1/2` are now a layout-only failure (values
  ~1.07 %).
* `thread`, `metalforming`, `chanson1` remain the only timeouts.
* No tolerance was changed and no file was written into `../test`.
