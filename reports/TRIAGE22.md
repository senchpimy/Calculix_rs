# CalculiX Rust port — regression triage (wave 22)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite23 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE21

| status | TRIAGE21 | TRIAGE22 | delta |
|--------|---------:|---------:|------:|
| pass | 217 | **222** | **+5** |
| fail | 192 | **202** | +10 |
| unsupported | 120 | **101** | **−19** |
| error (real solver/harness errors) | 62 | **66** | +4 |
| missing reference | 51 | **51** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 222`, `failed: 202`,
`unsupported: 101`, `errors: 117` (66 real errors + 51 missing references).

There are now **424** decks with a real numerical comparison (`222 + 202`).
Nineteen decks left Unsupported: 1 pass, 14 new real comparisons and 4
runtime errors.  No pass regresses.

## 2. Classifier updates

`crates/ccx-regression/src/{features,suite}.rs`:

* **`*GREEN`** removed from the keyword blocker (`green1`–`4`,
  `greencyc1`–`2` now run).
* **`*DESIGN VARIABLES, TYPE=ORIENTATION`** no longer blocked;
  `sens_disp_orien*`, `contact10`, `sens_freq_orien` run.
* **User materials**: allowed `SINGLE_CRYSTAL` / `SINGLE_CRYSTAL_CREEP`
  (SOLVER36 implements them); `Ogden` and `Option2/3(Ogden)` accepted in the
  hyperelastic check; `*MOHR COULOMB` / `*MOHR COULOMB HARDENING` removed
  from the text blocker (wired to `ccx_materials_advanced::MohrCoulomb`).
* **`*CHANGE PLASTIC`, `*CHANGE FRICTION`, `*CHANGE SURFACE BEHAVIOR`**
  removed from the blocker (`lib.rs::apply_change` applies them).
* Kept precise blockers: `*MODEL CHANGE`, `*CHANGE CONTACT TYPE`, coupled
  temperature–displacement, modal heat, `*GAP CONDUCTANCE`,
  `*CFD,COMPRESSIBLE`/`SHALLOW WATER`, external/unknown user materials,
  implicit dynamic contact, dynamic NLGEOM.
* CFD `*TRANSFORM`/body-force, `PIPE MANNING FLEXIBLE`, US3/U1 user elements,
  contact explicit, `shell3`, damage, `segment*`, energies and restart/matrix
  staging remain enabled.

No tolerance was relaxed.

## 3. New passes, regressions and newly executed decks

**New passes (5):**

| cause | decks |
|---|---|
| CFD annular pressure fix (`CFD_WAVE22`) | `coucyl`, `coucylcent`, `couseg` |
| Mohr–Coulomb material | `mohr1` |
| plastic return mapping | `beampo2` |

**Regressions:** none pass→fail or pass→error.

**Unsupported → Pass (1):** `mohr1`.

**Unsupported → Fail (14):**

| group | decks | first deviation |
|---|---|---|
| Green FRD header/line count | `green1`, `green3`, `green4` (643 vs 648), `green2` (1450 vs 1455), `greencyc1` (0 vs 9), `greencyc2` (11 vs 20) | `size` |
| orientation sensitivity | `sens_disp_orien`, `sens_disp_orien_nlgeom` (DOR1 0.126 %), `contact10` (225 vs 257 lines) | DOR/SOR, size |
| crystal / Ogden user materials | `sc123` (872 vs 1109), `sc123creep` (59 vs 89), `beamog` (displacement 0.996 %) | size / DISP |
| `*CHANGE` decks | `changesurfbeh` (99 vs 137 lines), `friction2` (0 vs 80 lines) | size |

**Unsupported → Error (4):**

| deck | cause |
|---|---|
| `beampiso2` | `*CHANGE PLASTIC` now runs → timeout >1200 s |
| `changefric` | `*CHANGE FRICTION` runs → nonlinear increment 3/3 did not converge |
| `mohr2` | Mohr–Coulomb runs → nonlinear increment 1/48 did not converge (residual ~1.0e-6) |
| `sens_freq_orien` | orientation sensitivity runs → no preceding static step for frequency sensitivity |

Watched decks:

| deck | status | note |
|---|---|---|
| `green1`–`green4`, `greencyc1`–`2` | fail | run; FRD header/line differences |
| `sens_disp_orien*` | fail | DAT matches; DOR/SOR stress derivative residual |
| `contact10` | fail | DOR emitted; CONTACT block 225 vs 257 lines |
| `mohr1` / `mohr2` | **pass** / error | nonlinear convergence residual |
| `sc123`, `sc123creep`, `beamog` | fail | crystal/Ogden output differences |
| `coucyl`, `coucylcent`, `couseg` | **pass** | CBS pressure fixed |
| `coucylcent2` | fail | transient `*CFD` dispatch, 1.96 % velocity |
| `poi2dturb` | fail | `V3DF` 0.112 % (improved from 0.193 %) |
| `primaryair` | **pass** | unchanged |
| `networkmpc2` | fail | `STTEMP` 9.7 % |
| `modelchel*` | **unsupported** | `*MODEL CHANGE` still not enabled |
| `shell3`, `damage1/2`, `contact15/15lin/16/17/18/19` | **pass** | unchanged |
| `contact12` | fail | 703 vs 710 lines (final output block) |
| `segment` | fail | cyclic mode selection |
| `thread`, `metalforming`, `chanson1`, `beampiso2` | error | timeouts |

## 4. Remaining FAIL groups (202)

### F1 — Fluid network / CFD (6)

`channeljoint1a`, `channeljoint3`, `coucylcent2`, `networkmpc2`,
`poi2dturb`, `slant`.

Cause: channel-junction output, transient `coucylcent2` dispatch, network
temperature (`networkmpc2` 9.7 %), `poi2dturb` `V3DF` 0.112 % and the stale
`slant` temperature reference.  Owner: **`ccx-solver` (`fluid.rs`),
`ccx-fluid`, `ccx-cfd`**.  Evidence: `../src/initialnet.f`,
`networkforc.f`, `channeljoint*.f`, `compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep / user materials (19)

`anipla`, `beamcr`, `beamcr3`, `beampik`, `beampiso`, `beampkin`, `beamnh`,
`beampic`, `beampo3`–`beampo6`, `beamog`, `concretebeam`, `inistrain2`,
`sc123`, `sc123creep`, `tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping, creep output,
initial plastic strain, anisotropic stress recovery, crystal/Ogden user
material output.  Owner: **`ccx-material`, `ccx-materials-advanced`,
`ccx-solver` (`nonlinear.rs`)**.  Evidence: `../src/incplas.f`,
`ortho_plas.f`, `elastoplastic.f`, `calcmechstrain.f`, `umat_main.f`,
`hyperelastics.f`.

### F3 — Contact numerics and output (24)

`contactenergy`, `contact12`, `cubes`, `cubesmortar`, `cubesmortar2`,
`cubespring`, `fricloop`, `friction3`, `hueeber1`–`4` (+ `_mortar`),
`plate`, `punch1`, `punch2`, `ring1`, `ring2`, `scheibe2f2f`, `scheibe2n2f`,
`testmortar`.

Cause: `contact12` final output block, friction output, mortar `CONTACT`,
punch 19.92 %, `hueeber*`, CAX contact.  Owner: **`ccx-solver`
(`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.  Evidence:
`../src/gencontelem_*.f`, `springforc_f2f.f`, `printoutcontact.f`,
`dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (11)

`edgeload`, `shell1`, `shell2`, `shell4`, `shell5`, `shell7`, `shell7rot`,
`shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes and
layer stress output.  Owner: **`ccx-shell` / `ccx-fem` / `ccx-io` /
`ccx-expand`**.  Evidence: `../src/norshell*.f`, `shellsections.f`,
`gen3dboun.f`, `extrapolateshell.f`.

### F5 — Beam B31/B32, sections and stiffness (17)

`b31`, `b31nodthi`, `beamcom`, `beammix`, `beamnlt`, `beampt`, `beamtor`,
`beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`, `section`, `simplebeam`,
`simplebeampipe1`, `simplebeampipe5`.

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

### F7 — Sensitivity / optimisation / Green output (20)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`, `green1`–`green4`, `greencyc1`,
`greencyc2`, `sens_disp_orien`, `sens_disp_orien_nlgeom`, `contact10`.

Cause: `DFDNFIL`/filter and feasible-direction tables, principal-stress
convention, strain-energy derivatives, Green FRD headers/line counts, and
orientation DOR/SOR stress derivatives (0.126 % for DOR, larger SOR).
Owner: **`ccx-solver` (`sensitivity.rs`) / `ccx-opt` / `ccx-io`**.
Evidence: `../src/designvariabless.f`, `designresponses.f`, `greens.f`,
`sensi_orien.c`, `frd_sen.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment.  Owner: **`ccx-io` (`section.rs`) +
`ccx-solver`**.  Evidence: `../src/sectionprints.f`,
`printoutface.f`, `couplings.f`.

### F9 — Frequency / modal / cyclic (8)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`, `segment`.

Cause: C3D20R mass quadrature, complex modes/modal damping, expanded B32R
eigenfrequencies, and cyclic mode selection.  Owner: **`ccx-solver`
(`frequency.rs`) / `ccx-beam` / `ccx-cyclic` / `ccx-io`**.  Evidence:
`../src/arpack.c`, `complexfreq.c`, `steadystate.c`,
`cyclicsymmetrymodels.f`.

### F10 — Heat transfer (9)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `dam`, `oneel20fi2`,
`oneel20fi3`, `oneel20rs`, `thermomech2`.

Cause: radiation/transient stepping, film fields, capacity quadrature
(`beamhtfcaerothne`/`beamhtfcnu` are now singular-system errors).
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

### F14 — Step / load / equation / change semantics (13)

`achtel2`, `achtel9`, `achtel29`, `achtelcas`, `circ10dload`, `circ10p`,
`circ10pcent`, `circ10pnl`, `dloadlinI`, `disconnect`, `hinge`,
`changesurfbeh`, `friction2`.

Cause: multi-step `OP=NEW`/boundary inheritance, centrifugal body loads,
equation removal, hinge MPC, `*CHANGE SURFACE BEHAVIOR` line count and
`*CHANGE FRICTION` output block.  Owner: **`ccx-input` / `ccx-solver`**.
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
`mass3`, `oneeltruss`, `planestress4`, `rot4`, `segment1`,
`segmentsmooth`, `segmentsmooth2`, `segmentsmooth3`, `segmentunsmooth`,
`zerocoeff`, `shell1lin`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals (`segment1` step-2 state carry).  Owner: **`ccx-io` /
`ccx-expand` / `ccx-solver`**.  Evidence: `../src/frd.c`, `noelfiles.f`,
`extrapolate*.f`, `gen3d*.f`, `printoutelem.f`, `nonlingeo.c`.

### F17 — Membranes/truss and user-material output (4)

`membrane3` (52 mid-thickness `FORC`/shear rows), `truss2` (NLGEOM stress
96 % off), `acou5`, `leifer2` (embedded user-material output).  Owners:
**`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`), `ccx-io`,
`ccx-materials-advanced`**.

### F18 — Restart continuation and matrix assembly (5)

`beamread`, `beamread2`, `beamread4` (restart continuation state) and
`beamfsuper`, `beampsuper` (superelement assembly output).  Owner:
**`ccx-solver` (`restart.rs`, `substructure.rs`) / `ccx-cli`**.

### F19 — User-element output (4)

`freq_test` (X participation fraction), `lin_stat_cooks_beam_128`,
`lin_stat_pres_load`, `lin_stat_twisted_beam`.  Owner: **`ccx-solver`
(`elements.rs`) / `ccx-cli` / `ccx-fem`**.

## 5. Remaining Unsupported groups (101)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 8 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`) | `ccx-material` / `ccx-solver` |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*CFD, COMPRESSIBLE` / `*CFD, SHALLOW WATER` | `ccx-cfd` |
| 4 | contact in an **implicit** Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | `*CREEP, LAW=USER` (only NORTON implemented) | `ccx-material` |
| 2 | `*CHANGE CONTACT TYPE` | `ccx-solver` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 | `*TIE MULTISTAGE` | `ccx-solver` (`mpc.rs`) |
| 2 | user-defined initial conditions | `ccx-input` / `ccx-solver` |
| 1 | `beamread3`: restart companion `beamwrite3` unsupported (dynamic NLGEOM) | harness / `ccx-solver` |
| 1 each | `*TEMPERATURE, FILE=`, random response, `*USE REFINED MESH`, Newton gravity, nonlinear spring, B32 heat (`wire`) | various |

`GREEN`, orientation design variables, `*MOHR COULOMB`, `SINGLE_CRYSTAL`,
`*CHANGE PLASTIC/FRICTION/SURFACE BEHAVIOR` and Ogden no longer appear.
Green, orientation sensitivity, crystal/Ogden and change cards moved to
FAIL/ERROR as they now execute.

## 6. ERROR decks (66 real + 51 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 12 | singular static/reduced system | `beamhtfc`, `beamhtfcaerothne`, `beamhtfcnu`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `pipe2`, `pret5`, `pret6` |
| 9 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `friction1`, `anipla2`–`anipla4`, `changefric`, `mohr2` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 6 | cyclic symmetry / MPC conversion | `couseg2`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 4 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `rotor2` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3`, `sens_freq_disp_cyc_explicit/implicit` |
| 4 | remaining timeouts | `chanson1`, `thread`, `metalforming`, `beampiso2` |
| 4 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition`, `sens_freq_orien` |
| 3 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `contact4badnl` |
| 2 | `US3` thermal NLGEOM unsupported | `lin_stat_initial_temp_condition`, `lin_stat_th_gradient` |
| 2 | embedded user material runtime | `acouquad`, `largerot7` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 each | restart writer (`beamhtfc2`), body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

New errors are `beampiso2` (timeout), `changefric`, `mohr2` and
`sens_freq_orien` from newly enabled features.

**Missing reference (51).**  `beam8f`, `beamdy*`, `dashpot*`, `dloadlin*`,
`mass2`, `shellf*`, `simplebeampipe3`, `spring3-5`, `segmentsuper`,
`userbeam3`, and the 10 `beamdy7`/`rotor*`/`seg*` decks now running.
Reference-set maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 34 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* New tests cover Green, orientation, Mohr–Coulomb and `*CHANGE` acceptance;
  the random-response/user-initial-conditions test drops the now-supported
  Mohr cards.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite23` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: `contact12` final output block, friction output, punch/mortar | `ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io` | 24 FAIL |
| 2 | Sensitivity/Green: FRD headers/line counts, orientation SOR derivative, `DFDNFIL` | `ccx-solver` (`sensitivity.rs`), `ccx-opt`, `ccx-io` | 20 FAIL |
| 3 | Material: `anipla2/3/4`/`changefric`/`mohr2` convergence, crystal/Ogden output | `ccx-material`, `ccx-materials-advanced`, `ccx-solver` (`nonlinear.rs`) | 19 FAIL + 3 ERROR + 8 Unsupported |
| 4 | Fluid: `networkmpc2`, `coucylcent2` transient, `poi2dturb`, channel-junction, `slant` | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 6 FAIL + 5 Unsupported |
| 5 | Heat-network singular (`beamhtfcaero*`, `beamhtfcnu`), heat transient | `ccx-solver` (`heat.rs`), `ccx-thermal` | 9+2 FAIL/ERROR + 4 ERROR |
| 6 | Restart continuation, superelement assembly, `segment1` step-2 carry | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 5+1 FAIL + 1 ERROR |
| 7 | US3/U1 output and thermal, `userbeam3` reference | `ccx-solver` (`elements.rs`), `ccx-cli`, `ccx-fem` | 4 FAIL + 2 ERROR |
| 8 | Membrane3 FORC, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 22 + 4 FAIL |
| 9 | Cyclic cos/sin + seam (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 10 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 17 + 11 FAIL + 2 Unsupported |
| 11 | Dynamics `zerovel`/`equrem2/3/4`, energies | `ccx-solver` (`dynamic.rs`), `ccx-io` | 12 FAIL + 22 Unsupported |
| 12 | Frequency/modal/SSSD, complex modes and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 13 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 14 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 15 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 16 | Step/load/equation/change semantics | `ccx-input`, `ccx-solver` | 13 FAIL |
| 17 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL |
| 18 | Remaining external user materials, `*MODEL CHANGE`, coupled, Green/EM, modal heat | various | ~50 Unsupported |

## 9. Notes for the next wave

* `coucyl`, `coucylcent` and `couseg` pass after the annular CBS pressure
  fix; `coucylcent2` remains a transient-`*CFD` failure and `poi2dturb`
  improves to 0.112 %.
* `mohr1` and `beampo2` are new passes.  Green and orientation decks now run
  but fail output blocks; crystal/Ogden and change cards compare/error.
* `*MODEL CHANGE`, coupled, modal heat, gap conductance and Green/EM retains
  precise Unsupported reasons; coupled/heat realize the `HFL`+`S` output
  blocker.
* `thread`, `metalforming`, `chanson1` and the newly enabled `beampiso2`
  are the four timeouts.
* No tolerance was changed and no file was written into `../test`.
