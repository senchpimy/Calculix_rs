# CalculiX Rust port — regression triage (wave 20)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite21 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE19 and TRIAGE18

| status | TRIAGE18 | TRIAGE19 | TRIAGE20 | vs 19 | vs 18 |
|--------|---------:|---------:|---------:|------:|------:|
| pass | 203 | 182 | **209** | **+27** | **+6** |
| fail | 198 | 219 | **198** | −21 | 0 |
| unsupported | 125 | 125 | **116** | **−9** | **−9** |
| error (real solver/harness errors) | 66 | 66 | **68** | +2 | +2 |
| missing reference | 50 | 50 | **51** | +1 | +1 |
| **total** | **642** | **642** | **642** | — | — |

`reports/suite.json` reports `passed: 209`, `failed: 198`,
`unsupported: 116`, `errors: 119` (68 real errors + 51 missing references).

All **23 `.dat` newline regressions from TRIAGE19 disappeared** (HOTFIX34),
`damage1/2` now pass, and the embedded `US3`/`U1` user elements move nine
decks out of Unsupported.

## 2. Classifier update

`crates/ccx-regression/src/{features,suite}.rs`:

* **`US3` / `U1` user elements are runnable** (SOLVER33): the text scanner
  accepts `*ELEMENT, TYPE=US3/U1` and `*USER ELEMENT, TYPE=US3/U1`; the
  model-based classifier accepts `ElementType::Unsupported("US3"/"U1")` and
  allows `user_elements` whose kinds are only `US3`/`U1`.
* Any other `*USER ELEMENT, TYPE=...` (e.g. `U2`) keeps a precise Unsupported
  reason.
* The hotfix `.dat` zero-byte fix and `sensitivity_I/VII` header fix need no
  classifier change.
* Contact explicit, `shell3`, damage `DUCT`/`DAM`, `segment*`, energies
  `ELSE`/`ELKE`/`CELS`, mixed fluids and restart/matrix staging remain
  enabled from earlier waves.

No tolerance was relaxed.

## 3. New passes, regressions and US3/U1 comparables

**New passes vs TRIAGE19 (27):**

* 23 restored by HOTFIX34: `beamp1rotate`, `beamp2`, `beamp_ciarlet`,
  `boxprofile2`, `changesolidsection`, `contact19`, `cubef2f3`, `dyncube`,
  `dyncubeexp`, `gap2`, `largerot1`–`5`, `membrane1`, `membrane2`, `oneel`,
  `patch_c3d8i`, `sensitivity_I`, `sensitivity_VII`, `shell6`,
  `shell6rot2`.
* `damage1`, `damage2` (DUCT values and layout now match).
* `userbeam`, `userbeam2` (embedded `U1`).

**New passes vs TRIAGE18 (6):** `contact18`, `damage1`, `damage2`,
`segment2`, `userbeam`, `userbeam2`.

**Regressions:** none (`pass → fail/error` = 0).  The 23 newline
regressions from TRIAGE19 are gone.

**US3/U1 group (9 decks moved out of Unsupported):**

| result | decks |
|---|---|
| pass | `userbeam`, `userbeam2` |
| fail | `freq_test`, `lin_stat_cooks_beam_128`, `lin_stat_pres_load`, `lin_stat_twisted_beam` |
| error | `lin_stat_initial_temp_condition`, `lin_stat_th_gradient` (`US3` thermal requires nonlinear driver) |
| missing reference | `userbeam3` (now produces FRD; no reference) |

Watched decks:

| deck | status | note |
|---|---|---|
| `contact15`, `contact15lin`, `contact16`, `contact17`, `contact18`, `contact19` | **pass** | `contact19` restored by zero-byte `.dat` fix |
| `contact12` | fail | 703/710, 663/669 lines |
| `shell3` | **pass** | confirmed |
| `damage1`, `damage2` | **pass** | new |
| `segment2`, `segmentf`, `segmentm` | **pass** | unchanged |
| `segment` | fail | cyclic modal treatment open |
| `rotor`, `rotor3` | missing reference | complex-frequency fallback |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |

## 4. Remaining FAIL groups (198)

### F1 — Fluid network / CFD (12)

`artery1`, `channeljoint1a`, `channeljoint3`, `coucyl`, `coucylcent`,
`coucylcent2`, `couseg`, `gaspres`, `networkmpc2`, `poi2dturb`,
`primaryair`, `slant`.

Cause: channel-junction output, CFD outlet/turbulence, forced-vortex layout,
stale `slant` temperature reference.  Owner: **`ccx-solver` (`fluid.rs`),
`ccx-fluid`, `ccx-cfd`**.  Evidence: `../src/initialnet.f`,
`networkforc.f`, `networkstiff.f`, `channeljoint*.f`, `compfluidfem.c`,
`e_c3d_v1rhs.f`, `vortex.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (17)

`anipla`, `beamcr`, `beamcr3`, `beampik`, `beampiso`, `beampkin`, `beamnh`,
`beampic`, `beampo2`–`beampo6`, `concretebeam`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping, creep output,
initial plastic strain, anisotropic stress recovery.  Owner:
**`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.  Evidence:
`../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics and output (24)

`contactenergy`, `contact12`, `cubes`, `cubesmortar`, `cubesmortar2`,
`cubespring`, `fricloop`, `friction3`, `hueeber1`–`4` (+ `_mortar`),
`plate`, `punch1`, `punch2`, `ring1`, `ring2`, `scheibe2f2f`, `scheibe2n2f`,
`testmortar`.

Cause: `contact12` line counts/increment end, friction output, mortar
`CONTACT`, punch 19.92 %, `hueeber*`, CAX contact.  Owner:
**`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.
Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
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

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal.
Owner: **`ccx-solver` (`dynamic.rs`) / `ccx-dynamics` / `ccx-io`**.
Evidence: `../src/dyna.c`, `nonlingeo.c`, `dashpot*.f`,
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

### F16 — 1-D/2-D expansion and output layout (22)

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp_huge_expansion`,
`beamperror`, `beamplane`, `beamprb`, `beamrb`, `beamrb2`, `beamuamp`,
`mass3`, `oneeltruss`, `planestress4`, `rot4`, `segment1`, `segmentsmooth`,
`segmentsmooth2`, `segmentsmooth3`, `segmentunsmooth`, `zerocoeff`,
`shell1lin`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals (`segment1` 157 vs 314 lines).  Owner: **`ccx-io` /
`ccx-expand`**.  Evidence: `../src/frd.c`, `noelfiles.f`,
`extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Membranes/truss and user-material output (4)

`membrane3`: 52 mid-thickness `FORC`/shear rows (worst 10.27 %).  `truss2`:
NLGEOM stress 96 % off.  `acou5`, `leifer2`: embedded user-material output.
Owners: **`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`),
`ccx-io`, `ccx-materials-advanced`**.

### F18 — Restart continuation and matrix assembly (5)

`beamread`, `beamread2`, `beamread4` (restart continuation state) and
`beamfsuper`, `beampsuper` (superelement assembly output).  Owner:
**`ccx-solver` (`restart.rs`, `substructure.rs`) / `ccx-cli`**.  Evidence:
`../src/restartread.f`, `restartwrite.f`, `matrixassembles.f`.

### F19 — User-element output (4)

`freq_test` (X participation fraction), `lin_stat_cooks_beam_128`,
`lin_stat_pres_load`, `lin_stat_twisted_beam` (line/output differences).
Owner: **`ccx-solver` (`elements.rs`) / `ccx-cli` (`user element DAT
rewrite`) / `ccx-fem`**.  Evidence: `../src/userelements.f`,
`us3_*.f`, `u1_*.f`.

## 5. Remaining Unsupported groups (116)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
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
| 1 | `beamread3`: restart companion `beamwrite3` unsupported (dynamic NLGEOM) | harness / `ccx-solver` |
| 1 | fluid: `artery2` (`PIPE MANNING FLEXIBLE`) | `ccx-fluid` |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

`US3`/`U1` no longer appear; unknown user-element kinds remain blocked.

## 6. ERROR decks (68 real + 51 missing references)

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
| 2 | `US3` thermal NLGEOM unsupported | `lin_stat_initial_temp_condition`, `lin_stat_th_gradient` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 | restart writer failure | `beamhtfc2` |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

**Missing reference (51).**  TRIAGE19's 50 plus `userbeam3` (U1 frequency
now runs; no `.frd.ref`).  Reference-set maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 34 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* New tests cover `US3`/`U1` element/`*USER ELEMENT` acceptance and rejection
  of other user-element kinds.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite21` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: `contact12` lines/increment, friction output, punch/mortar | `ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io` | 24 FAIL |
| 2 | Material: `anipla2/3/4` non-convergence, return mapping/`*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 3 ERROR + 10 Unsupported |
| 3 | Fluid: `artery3`–`5`, channel-junction/CFD outlet, `primaryair`, `artery2` | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 12 FAIL + 7 ERROR + 1 Unsupported |
| 4 | US3/U1 output and thermal (`lin_stat_*`, `freq_test`), `userbeam3` reference | `ccx-solver` (`elements.rs`), `ccx-cli`, `ccx-fem` | 4 FAIL + 2 ERROR |
| 5 | Restart continuation, superelement assembly, `segment1` | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 5+1 FAIL + 1 ERROR |
| 6 | Membrane3 FORC, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 22 + 4 FAIL |
| 7 | Cyclic cos/sin + seam (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 8 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 11 FAIL + 2 Unsupported |
| 9 | Dynamics `zerovel`/`equrem2/3/4`, energies | `ccx-solver` (`dynamic.rs`), `ccx-io` | 12 FAIL + 22 Unsupported |
| 10 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 11 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 12 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 13 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 14 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 15 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 16 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 17 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL |
| 18 | Remaining external/crystal user materials, `*MODEL CHANGE`, coupled, Green, EM, user-element types | various | ~60 Unsupported |

## 9. Notes for the next wave

* HOTFIX34 restored all 23 newline regressions (`beamp2`/`contact19` `.dat`
  byte-identical to zero-byte references; `sensitivity_I/VII` header 60
  columns).  No pass regression remains.
* `damage1/2` now pass; `contact18` and `segment2` also join the green set
  relative to TRIAGE18.
* Native `US3`/`U1` elements move 9 decks out of Unsupported: `userbeam`,
  `userbeam2` pass; `userbeam3` needs a reference; four output decks fail and
  the two thermal decks error in the nonlinear driver.
* `contact12`, `segment`, `rotor*`, `thread`, `metalforming` and `chanson1`
  remain the open solver items.
* No tolerance was changed and no file was written into `../test`.
