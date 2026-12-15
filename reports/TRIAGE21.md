# CalculiX Rust port — regression triage (wave 21)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite22 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals vs TRIAGE20

| status | TRIAGE20 | TRIAGE21 | delta |
|--------|---------:|---------:|------:|
| pass | 209 | **217** | **+8** |
| fail | 198 | **192** | −6 |
| unsupported | 116 | **120** | +4 |
| error (real solver/harness errors) | 68 | **62** | −6 |
| missing reference | 51 | **51** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 217`, `failed: 192`,
`unsupported: 120`, `errors: 113` (62 real errors + 51 missing references).

No pass regresses.

## 2. Classifier updates

`crates/ccx-regression/src/{features,suite}.rs`:

* **`PIPE MANNING FLEXIBLE`** is now runnable (`artery2` resolves).
* **`*CFD, COMPRESSIBLE`** and **`*CFD, SHALLOW WATER`** are classified
  `Unsupported` with precise reasons (`channelcbs`, `coucylcomp`,
  `coucylcentcomp`, `couseg3`, `cousegcomp`).
* **`*TRANSFORM`** for CFD/body-force decks was already accepted; no extra
  block is needed (`coucyl*`, `couseg` now execute).
* **`*MODEL CHANGE`**, coupled temperature–displacement and modal heat remain
  blocked: SOLVER34 confirmed they are not enabled (element state/load
  semantics, `HFL`+`S` representation and thermal-mode output blockers).
* `US3`/`U1`, contact explicit, `shell3`, damage, `segment*`, energies,
  restart/matrix staging and mixed fluids stay enabled from earlier waves.

No tolerance was relaxed.

## 3. New passes, regressions and watched decks

**New passes (8):**

| cause | decks |
|---|---|
| fluid-network / CFD fixes | `artery1`, `artery2`, `artery3`, `artery4`, `artery5`, `gaspres`, `primaryair` |
| beam transform output | `beamptrans` |

`artery2` moved `Unsupported → Pass`; `artery3`–`artery5` moved
`Error → Pass`; `artery1`, `gaspres`, `primaryair`, `beamptrans` moved
`Fail → Pass`.

**Regressions:** none pass→fail or pass→error.

**Error/Unsupported movements:**

* `Error → Unsupported` (precise CFD rejection): `channelcbs`
  (`SHALLOW WATER`), `coucylcomp`, `coucylcentcomp`, `couseg3`, `cousegcomp`
  (`COMPRESSIBLE`).
* `Fail → Error` (heat-network regression): `beamhtfcaerothne`, `beamhtfcnu`
  (singular system, zero pivot at dof 0).

Watched decks:

| deck | status | note |
|---|---|---|
| `artery1`–`artery5` | **pass** | all five artery decks |
| `gaspres`, `primaryair` | **pass** | new |
| `networkmpc2` | fail | `STTEMP` 819 vs 746 (9.7 %) |
| `poi2dturb` | fail | `V3DF` 0.193 % (unchanged) |
| `coucyl` | fail | velocity 0.18 %; pressure residual |
| `coucylcent`, `coucylcent2` | fail | velocity 0.13 % / 1.96 % |
| `couseg` | fail | velocity 0.21 % |
| `coucylcomp`, `coucylcentcomp`, `cousegcomp`, `couseg3` | **unsupported** | compressible CFD |
| `channelcbs` | **unsupported** | shallow-water CFD |
| `segment1` | fail | step-2 values 5.45 % (step-2 output now printed) |
| `modelchel*` | **unsupported** | `*MODEL CHANGE` not enabled |
| `shell3`, `damage1/2` | **pass** | unchanged |
| `contact12` | fail | 703/710 lines; final zero-length increment |
| `segment` | fail | cyclic modal treatment open |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |

## 4. Remaining FAIL groups (192)

### F1 — Fluid network / CFD (9)

`artery1` passes; the remaining failures are `channeljoint1a`,
`channeljoint3`, `coucyl`, `coucylcent`, `coucylcent2`, `couseg`,
`networkmpc2`, `poi2dturb`, `slant`.

Cause: channel-junction output, CBS pressure/velocity residuals
(`coucyl*`/`couseg`), network temperature (`networkmpc2` 9.7 %),
`V3DF` turbulence (`poi2dturb`) and the stale `slant` temperature reference.
Owner: **`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`,
`channeljoint*.f`, `compfluidfem.c`, `e_c3d_v1rhs.f`.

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

Cause: `contact12` final zero-length output increment (703 vs 710 lines),
friction output, mortar `CONTACT`, punch 19.92 %, `hueeber*`, CAX contact.
Owner: **`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`,
`ccx-io`**.  Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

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
and section output (`beamptrans` now passes).  Owner: **`ccx-beam`**,
**`ccx-solver` (`expand_integration.rs`)**, **`ccx-io`**.  Evidence:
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

### F10 — Heat transfer (9)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `dam`, `oneel20fi2`,
`oneel20fi3`, `oneel20rs`, `thermomech2`.

Cause: radiation/transient stepping, film fields, capacity quadrature
(`beamhtfcaerothne`/`beamhtfcnu` now error with a singular system rather
than comparing).  Owner: **`ccx-solver` (`heat.rs`) / `ccx-thermal`**.
Evidence: `../src/heattransfers.f`, `e_c3d_rhs_th.f`, `radiate.f`,
`film.f`.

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
`mass3`, `oneeltruss`, `planestress4`, `rot4`, `segment1`,
`segmentsmooth`, `segmentsmooth2`, `segmentsmooth3`, `segmentunsmooth`,
`zerocoeff`, `shell1lin`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals (`segment1` step-2 state carry, 5.45 %).  Owner: **`ccx-io` /
`ccx-expand` / `ccx-solver`**.  Evidence: `../src/frd.c`, `noelfiles.f`,
`extrapolate*.f`, `gen3d*.f`, `printoutelem.f`, `nonlingeo.c`.

### F17 — Membranes/truss and user-material output (4)

`membrane3`: 52 mid-thickness `FORC`/shear rows (worst 10.27 %).  `truss2`:
NLGEOM stress 96 % off.  `acou5`, `leifer2`: embedded user-material output.
Owners: **`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`),
`ccx-io`, `ccx-materials-advanced`**.

### F18 — Restart continuation and matrix assembly (5)

`beamread`, `beamread2`, `beamread4` (restart continuation state) and
`beamfsuper`, `beampsuper` (superelement assembly output).  Owner:
**`ccx-solver` (`restart.rs`, `substructure.rs`) / `ccx-cli`**.

### F19 — User-element output (4)

`freq_test` (X participation fraction), `lin_stat_cooks_beam_128`,
`lin_stat_pres_load`, `lin_stat_twisted_beam`.  Owner: **`ccx-solver`
(`elements.rs`) / `ccx-cli` / `ccx-fem`**.

## 5. Remaining Unsupported groups (120)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*CFD, COMPRESSIBLE` / `*CFD, SHALLOW WATER` | `ccx-cfd` |
| 4 | contact in an **implicit** Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 | `beamread3`: restart companion `beamwrite3` unsupported (dynamic NLGEOM) | harness / `ccx-solver` |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

`PIPE MANNING FLEXIBLE` and `artery2` no longer appear; fluid Unsupported is
only the five CFD extension decks (compressible/shallow).

## 6. ERROR decks (62 real + 51 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 12 | singular static/reduced system | `beamhtfc`, `beamhtfcaerothne`, `beamhtfcnu`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `pipe2`, `pret5`, `pret6` |
| 7 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `friction1`, `anipla2`, `anipla3`, `anipla4` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 6 | cyclic symmetry / MPC conversion | `couseg2`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 4 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `rotor2` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3`, `sens_freq_disp_cyc_explicit/implicit` |
| 3 | remaining timeouts | `chanson1`, `thread`, `metalforming` |
| 3 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `contact4badnl` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | `US3` thermal NLGEOM unsupported | `lin_stat_initial_temp_condition`, `lin_stat_th_gradient` |
| 2 | embedded user material runtime | `acouquad`, `largerot7` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 each | restart writer failure (`beamhtfc2`), body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

`artery3`–`artery5` left ERROR for passes; the five CFD extension decks moved
to precise Unsupported; `beamhtfcaerothne` and `beamhtfcnu` moved from FAIL to
ERROR (singular heat network).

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
* New tests cover `PIPE MANNING FLEXIBLE` acceptance and precise
  `*CFD,COMPRESSIBLE` / `*CFD,SHALLOW WATER` rejection.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite22` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: `contact12` final zero-length increment, friction output, punch/mortar | `ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io` | 24 FAIL |
| 2 | Material: `anipla2/3/4` non-convergence, return mapping/`*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 3 ERROR + 10 Unsupported |
| 3 | Fluid: `networkmpc2`, `coucyl*`/`couseg` pressure, `poi2dturb`, channel junction, `slant` | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 9 FAIL + 5 Unsupported (CFD extensions) |
| 4 | Heat-network singular (`beamhtfcaero*`, `beamhtfcnu`), heat transient | `ccx-solver` (`heat.rs`), `ccx-thermal` | 9+2 FAIL/ERROR + 4 ERROR |
| 5 | Restart continuation, superelement assembly, `segment1` step-2 carry | `ccx-solver` (`restart.rs`, `substructure.rs`), `ccx-cli` | 5+1 FAIL + 1 ERROR |
| 6 | US3/U1 output and thermal, `userbeam3` reference | `ccx-solver` (`elements.rs`), `ccx-cli`, `ccx-fem` | 4 FAIL + 2 ERROR |
| 7 | Membrane3 FORC, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io` | 22 + 4 FAIL |
| 8 | Cyclic cos/sin + seam (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 9 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 17 + 11 FAIL + 2 Unsupported |
| 10 | Dynamics `zerovel`/`equrem2/3/4`, energies | `ccx-solver` (`dynamic.rs`), `ccx-io` | 12 FAIL + 22 Unsupported |
| 11 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 12 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 13 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 14 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 15 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 16 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 17 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL |
| 18 | Remaining external/crystal user materials, `*MODEL CHANGE`, coupled, Green, EM | various | ~60 Unsupported |

## 9. Notes for the next wave

* All five artery decks and `gaspres`/`primaryair` pass; `beamptrans` passes.
* `PIPE MANNING FLEXIBLE` is supported; fluid Unsupported is now only the
  five `*CFD,COMPRESSIBLE`/`SHALLOW WATER` extension decks.
* `coucyl*`/`couseg` execute and match velocity to ~0.1–2 %, but pressure
  residuals remain (CBS pressure discretisation).
* `beamhtfcaerothne`/`beamhtfcnu` regress FAIL→ERROR with a singular heat
  network.
* `shell3`, `damage1/2`, `contact15/15lin/16/17/18/19`, `segment2/f/m` stay
  green; `contact12` needs the final zero-length output increment.
* `thread`, `metalforming`, `chanson1` remain the only timeouts.
* No tolerance was changed and no file was written into `../test`.
