# CalculiX Rust port — regression triage (wave 19)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite20 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE18

| status | TRIAGE18 | TRIAGE19 | delta |
|--------|---------:|---------:|------:|
| pass | 203 | **182** | **−21** |
| fail | 198 | **219** | +21 |
| unsupported | 125 | **125** | 0 |
| error (real solver/harness errors) | 66 | **66** | 0 |
| missing reference | 50 | **50** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 182`, `failed: 219`,
`unsupported: 125`, `errors: 116` (66 real errors + 50 missing references).

Two decks newly pass (`contact18`, `segment2`), but **23 previously passing
decks regress to FAIL** because the current writer emits one extra trailing
line in `.dat` output.  This single writer regression accounts for essentially
the whole −21 net.

## 2. Classifier / harness

No classifier change was needed: explicit contact (`contact12/15/15lin/16/17/
18/19`), `shell3`, `damage1/2`, `segment*`, explicit energies (`ELSE`/`ELKE`/
`CELS`) and the mixed-fluid laws were already runnable.  The restart/matrix
staging from TRIAGE17 remains in place.  No tolerance was changed.

## 3. New passes, regressions and observed status

**New passes (2):**

| deck | cause |
|---|---|
| `contact18` | node-to-surface smoothing/friction/state and explicit energy output (`SOLVER32` §3) |
| `segment2` | centrifugal body loads integrated at solid Gauss points |

**Regressions (pass → fail): 23 — all line-count-only.**

| group | decks | symptom |
|---|---|---|
| empty `.dat` now 1 byte (`"\n"`) | `beamp1rotate`, `beamp2`, `beamp_ciarlet`, `boxprofile2`, `changesolidsection`, `contact19`, `cubef2f3`, `dyncube`, `dyncubeexp`, `gap2`, `largerot1`–`largerot5`, `membrane1`, `membrane2`, `oneel`, `patch_c3d8i`, `shell6`, `shell6rot2` | `size: ours = 1`, `reference = 0` |
| extra trailing `.dat` line | `sensitivity_I`, `sensitivity_VII` | `size: ours = 12`, `reference = 11` |

The reference `.dat` files for the first group are zero bytes; the current
output contains a single `\n`.  Verified directly on `beamp2`: actual
`beamp2.dat` is 1 byte (`0a`), reference is 0 bytes, FRD is byte-identical.
Owner: **`ccx-cli` / `ccx-io` `.dat` writer trailing newline**.  These are not
solver regressions.

**SOLVER32 claims not reproduced on this debug tree (status unchanged):**

| deck | TRIAGE18/19 status | note |
|---|---|---|
| `contact12` | fail | still 703/710 and 663/669 lines (not pass) |
| `damage1/2` | fail | `DUCT` values ~1.07 %, layout 18 vs 17 / 1446 vs 1389 |
| `segment1` | fail | 157 vs 314 lines |
| `contact19` | pass → fail | only the extra `\n` in the empty `.dat`; FRD/DISP still match |
| `shell3` | **pass** | confirmed |
| `contact15`, `contact15lin`, `contact16`, `contact17` | **pass** | confirmed |
| `segment2`, `segmentf`, `segmentm` | **pass** | confirmed |
| `segment` | fail | cyclic modal treatment still open |
| `rotor`, `rotor3` | missing reference | complex-frequency fallback |
| `rotor2` | error | preloaded static singular tangent |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |

## 4. Remaining FAIL groups (219)

### F1 — Fluid network / CFD (12)

`artery1`, `channeljoint1a`, `channeljoint3`, `coucyl`, `coucylcent`,
`coucylcent2`, `couseg`, `gaspres`, `networkmpc2`, `poi2dturb`,
`primaryair`, `slant`.

Cause: channel-junction output, CFD outlet/turbulence, forced-vortex layout
(`primaryair`) and the stale `slant` temperature reference.  Owner:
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

### F3 — Contact numerics and output (24)

`contactenergy`, `contact12`, `cubes`, `cubesmortar`, `cubesmortar2`,
`cubespring`, `fricloop`, `friction3`, `hueeber1`–`4` (+ `_mortar`),
`plate`, `punch1`, `punch2`, `ring1`, `ring2`, `scheibe2f2f`, `scheibe2n2f`,
`testmortar`.

Cause: `contact12` line counts/increment end, friction output, mortar
`CONTACT`, punch 19.92 %, `hueeber*`, CAX contact.  `contact18` and
`contact15/15lin/16/17/19` are green (19 only regressed by the `.dat`
newline).  Owner: **`ccx-solver` (`contact.rs`, `dynamic.rs`),
`ccx-contact`, `ccx-io`**.  Evidence: `../src/gencontelem_*.f`,
`springforc_f2f.f`, `printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (11)

`edgeload`, `shell1`, `shell2`, `shell4`, `shell5`, `shell7`, `shell7rot`,
`shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes and
layer stress output.  Owner: **`ccx-shell` / `ccx-fem` / `ccx-io` /
`ccx-expand`**.  Evidence: `../src/norshell*.f`, `shellsections.f`,
`gen3dboun.f`, `extrapolateshell.f`.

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
sector axial mode; cos/sin + seam missing).  Owner: **`ccx-solver`
(`frequency.rs`) / `ccx-beam` / `ccx-cyclic` / `ccx-io`**.  Evidence:
`../src/arpack.c`, `complexfreq.c`, `steadystate.c`,
`cyclicsymmetrymodels.f`.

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

### F17 — Membranes/truss, user material and damage output (6)

`damage1/2`: `DUCT` values within ~1.07 %, layout 18 vs 17 / 1446 vs 1389.
`membrane3`: 52 mid-thickness `FORC`/shear rows (worst 10.27 %).  `truss2`:
NLGEOM stress 96 % off.  `acou5`, `leifer2`: embedded user-material output.
Owners: **`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`),
`ccx-io`, `ccx-materials-advanced`**.

### F18 — Restart continuation and matrix assembly (5)

`beamread`, `beamread2`, `beamread4` (restart continuation state) and
`beamfsuper`, `beampsuper` (superelement assembly output).  Owner:
**`ccx-solver` (`restart.rs`, `substructure.rs`) / `ccx-cli`**.  Evidence:
`../src/restartread.f`, `restartwrite.f`, `matrixassembles.f`.

### F19 — `.dat` trailing-newline regressions (23)

`beamp1rotate`, `beamp2`, `beamp_ciarlet`, `boxprofile2`,
`changesolidsection`, `contact19`, `cubef2f3`, `dyncube`, `dyncubeexp`,
`gap2`, `largerot1`–`largerot5`, `membrane1`, `membrane2`, `oneel`,
`patch_c3d8i`, `shell6`, `shell6rot2` (empty reference `.dat` vs 1-byte
`"\n"` actual) and `sensitivity_I`, `sensitivity_VII` (12 vs 11 lines).
Owner: **`ccx-cli` / `ccx-io` `.dat` writer**.  Evidence:
`beamp2.dat` 1 byte `0a` vs 0-byte reference; solver output otherwise
unchanged.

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
| 1 | `beamread3`: restart companion `beamwrite3` unsupported (dynamic NLGEOM) | harness / `ccx-solver` |
| 1 | fluid: `artery2` (`PIPE MANNING FLEXIBLE`) | `ccx-fluid` |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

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
| 1 | restart writer failure | `beamhtfc2` |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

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
  `/tmp/opencode/ccx-suite20` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fix `.dat` trailing newline (empty files and `sensitivity_I/VII` line count) | `ccx-cli` / `ccx-io` | **23 regressions** |
| 2 | Contact: `contact12` lines/increment, friction output, punch/mortar | `ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io` | 24 FAIL |
| 3 | Material: `anipla2/3/4` non-convergence, return mapping/`*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 3 ERROR + 10 Unsupported |
| 4 | Fluid: `artery3`–`5`, channel-junction/CFD outlet, `primaryair`, `artery2` | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 12 FAIL + 7 ERROR + 1 Unsupported |
| 5 | Restart continuation state, superelement assembly, `segment1`, `thread`/`metalforming` | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 6 FAIL + 1 ERROR + 2 timeouts |
| 6 | Membrane3 FORC, damage `DUCT` layout, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 22 + 6 FAIL |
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
| 18 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM | various | ~65 Unsupported |

## 9. Notes for the next wave

* The dominant event is the **23-deck `.dat` trailing-newline regression**
  (`ccx-cli`/`ccx-io`): empty `.dat` outputs are one byte `\n` instead of
  zero bytes, and `sensitivity_I/VII` have one extra line.  Fixing this one
  writer bug restores 23 passes.
* `contact18` and `segment2` are the only new passes.
* `contact19` moved pass→fail solely because of the newline; its solver
  output matches.
* SOLVER32's claimed `contact12`, `damage1/2`, `segment1` passes are not
  reproduced on this debug tree (line/layout residuals remain).
* `shell3`, `contact15/15lin/16/17`, `segmentf/m` stay green.
* `thread`, `metalforming`, `chanson1` remain the only timeouts.
* No tolerance was changed and no file was written into `../test`.
