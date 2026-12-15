# CalculiX Rust port — regression triage (wave 8)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite9 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE7

| status | TRIAGE7 | TRIAGE8 | delta |
|--------|--------:|--------:|------:|
| pass | 145 | **161** | **+16** |
| fail | 211 | **209** | −2 |
| unsupported | 167 | **150** | **−17** |
| error (real solver/harness errors) | 80 | **83** | +3 |
| missing reference | 39 | **39** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 161`, `failed: 209`,
`unsupported: 150`, `errors: 122` (83 real errors + 39 missing references).

The number of decks with a real numerical comparison is now **370**
(`161 + 209`).  Sixteen decks newly pass; no pass regresses.  Seven formerly
unsupported rotating-gas-pipe / pump decks now execute but fail to converge
(ERROR), and `friction1` moves from FAIL to ERROR.

## 2. Classifier updates

`crates/ccx-regression/src/suite.rs` — fluid-section laws now mirror the new
`ccx-solver::fluid::element_law` branches:

* **rotating gas pipe** (`ROTATING GAS PIPE`/`ROTATINGGASPIPE`) is runnable;
  the subcritical decks pass (`rotpipe1/2/6`), the remaining rotating-pipe
  decks reach the solver and report singular/Newton errors;
* **channel junctions** were already accepted (`CHANNEL ...`); the
  `ccx-fluid::channel` three-channel junction now runs, so `channeljoint1/2`
  pass and `channeljoint1a/3` compare;
* **carbon seal**, **characteristic curve**, **liquid pump**, **mass-flow
  percentage**, **preswirl nozzle**, **labyrinth** and the **liquid
  restrictor** are runnable;
* **branch joints/splits**, gas restrictors, Moehring/vortex and
  `PIPE MANNING FLEXIBLE` keep precise Unsupported reasons.

Other changes need no classifier edit but are reflected in the run:

* explicit dynamic contact (TRIAGE7) now uses `contact_stable_increment`
  (`SOLVER12`); the contact decks execute and get much closer;
* membrane SPC mapping (`gen3dboun.f`), `*NORMAL`, `*CONTACT DAMPING`,
  `Step::static_schedule` and shell normals are consumed by the solver; the
  corresponding decks either run or remain limited by physics/output;
* implicit dynamic contact is still blocked (the HHT driver has no contact
  force), so `ball`/`contdamp1/2/3` remain Unsupported despite the damping
  options being wired.

No tolerance was relaxed.  Tests cover the new fluid laws and retain the
branch/gas-restrictor rejection.

## 3. New passes and regressions

**New passes (16):**

| cause | decks |
|---|---|
| rotating gas pipe (subcritical) | `rotpipe1`, `rotpipe2`, `rotpipe6` |
| carbon seal / characteristic / liquid restrictor | `carbonseal`, `characteristic`, `piperestrictor` |
| labyrinth laws | `labyrinth1fin`, `labyrinthstepped`, `labyrinthstraight` |
| mass-flow percentage | `massflow_percent_ccx` |
| channel junction numerics | `channeljoint1`, `channeljoint2` |
| channel energy / reference fixes | `channel2`, `channel2a` |
| gap / GAPUNI | `gap`, `gap2` |

`gap` and `gap2` were the carried TRIAGE5/6/7 regressions; both are now
**pass**.  `contact3` remains **pass** (`golden_contact3_node_to_surface_linear`
is green).  `punch2` now reproduces **punch1** exactly (the spurious
`ADJUST` entry is gone): both still fail with the same 19.92 % worst
deviation, but punch2 improved from 41.04 %.

**Regressions:** no pass→fail or pass→error.

**Worsened but not a former pass:**

| transition | deck | symptom |
|---|---|---|
| Fail → Error | `friction1` | nonlinear increment did not converge; `friction3` still fails with the missing `.dat` block |
| Unsupported → Error | `rotpipe3`, `rotpipe3inv`, `rotpipe4`, `rotpipe5`, `rotpipe7`, `rotpipeu`, `centheat1` | singular system / network Newton failure in the remaining rotating-pipe and pump cases |
| Unsupported → Fail | — | none |
| Error → Fail (improvement) | `channeljoint1a`, `channeljoint3` | compare instead of aborting |

Persistent known failures: `damage1/2` (`DUCT`), `membrane1/2/3`
(source-mesh/through-thickness), `truss2`, `shell3`, `beamlin` is fixed but
`rot1/2/3` still fail on the C3D20 stiffness/output rows, and `contact12/15/
15lin/16/17/18/19` still miss tolerance.

## 4. Remaining FAIL groups (209)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channeljoint1a`, `channeljoint3`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling (`pipempc1` 7.46 %), remaining channel-junction
output (`channeljoint1a` 18.9 % lines, `channeljoint3` 9.1 % displacement),
CFD outlet/turbulence and the stale `slant` temperature reference.  Owner:
**`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`, `channeljoint*.f`,
`compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (19)

`anipla`, `anipla2`–`anipla4`, `beamcr`, `beamcr3`, `beampik`, `beampiso`,
`beampkin`, `beamnh`, `beampic`, `beampo2`–`beampo6`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping (`beampo2/3`
81.9 %), creep output, initial plastic strain and anisotropic stress
recovery.  Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.
Evidence: `../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics, dynamic contact and output (31)

`contactenergy`, `contact12`, `contact15`, `contact15lin`, `contact16`,
`contact17`, `contact18`, `contact19`, `cubef2f3`, `cubes`,
`cubesmortar`, `cubesmortar2`, `cubespring`, `fricloop`, `friction3`,
`hueeber1`–`4` (+ `_mortar`), `plate`, `punch1`, `punch2`, `ring1`,
`ring2`, `scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: explicit dynamic contact line counts/active set (`contact15/16/17`
~1 %, `contact19` 0.93 %, `contact12` 7.9 %, `contact18` still divergent),
friction output (`friction3` 0 vs 60 lines; `friction1` non-convergence),
mortar `CONTACT` block, punch (19.92 %, now identical p1/p2), `hueeber*`
2.9–49.6 %.  Owner: **`ccx-solver` (`contact.rs`, `dynamic.rs`),
`ccx-contact`, `ccx-io`**.  Evidence: `../src/gencontelem_*.f`,
`springforc_f2f.f`, `printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements, `*NORMAL` result axes and
composite-layer FRD stress (`shell3` 18.49 %).  Owner: **`ccx-shell` /
`ccx-fem` / `ccx-io`**.  Evidence: `../src/norshell*.f`,
`shellsections.f`, `extrapolateshell.f`, `gen3dfrom2d.f`.

### F5 — Beam B31/B32, sections and stiffness (18)

`b31`, `b31nodthi`, `beamcom`, `beammix`, `beamnlt`, `beampt`, `beamtor`,
`beamptrans`, `beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`, `section`,
`simplebeam`, `simplebeampipe1`, `simplebeampipe5`.

Cause: C3D8I lateral stress (`b31`/`b31nodthi` ~0.30 %, nodal thickness
3.97 %), expanded C3D20 beam stiffness (`rot1` 12.21 %, `rot2` 0.82 %,
`rot3` 9.59 %) and section output.  Owner: **`ccx-beam`**, **`ccx-solver`
(`expand_integration.rs`)**, **`ccx-io`**.  Evidence:
`../src/gen3dfrom1d.f`, `gen3dforc.f`, `beamsections.f`,
`printoutelem.f`.

### F6 — Dynamics: increments, energies and velocities (13)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `dyncubeexp`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal
and explicit response.  Owner: **`ccx-solver` (`dynamic.rs`) /
`ccx-dynamics` / `ccx-io`**.  Evidence: `../src/dyna.c`, `nonlingeo.c`,
`dashpot*.f`, `checkinclength.c`.

### F7 — Sensitivity / optimisation output (11)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`.

Cause: `DFDNFIL`/filter and feasible-direction tables (SOLVER8 §4 not
completed), principal-stress convention, strain-energy derivatives.  Owner:
**`ccx-solver` (`sensitivity.rs`) / `ccx-opt`**.  Evidence:
`../src/designvariabless.f`, `designresponses.f`, `objective_*.f`,
`frd_sen.c`, `filterbackwardmain.c`, `feasibledirection.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment (`coupling7` zero vs 3896, `cyl` 45 %,
`coupling10` 16.7 %).  Owner: **`ccx-io` (`section.rs`) + `ccx-solver`**.
Evidence: `../src/sectionprints.f`, `printoutface.f`, `couplings.f`.

### F9 — Frequency / modal / SSSD (7)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`.

Cause: C3D20R mass quadrature, complex modes/modal damping, expanded B32R
eigenfrequencies and missing SSSD tables.  Owner: **`ccx-solver`
(`frequency.rs`) / `ccx-beam` / `ccx-io`**.  Evidence: `../src/arpack.c`,
`complexfreq.c`, `steadystate.c`.

### F10 — Heat transfer (11)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamhtfcnu`, `dam`, `oneel20fi2`, `oneel20fi3`, `oneel20rs`,
`thermomech2`.

Cause: radiation/transient stepping, film/NDTEMP fields, capacity quadrature
(`oneel20fi2` 1.88 %).  Owner: **`ccx-solver` (`heat.rs`) /
`ccx-thermal`**.  Evidence: `../src/heattransfers.f`,
`e_c3d_rhs_th.f`, `radiate.f`, `film.f`.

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

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp2`,
`beamp_huge_expansion`, `beamperror`, `beamplane`, `beamprb`, `beamrb`,
`beamrb2`, `beamt`, `beamuamp`, `mass3`, `oneeltruss`, `planestress4`,
`rot4`, `segment1`, `segment2`, `segmentsmooth`, `segmentsmooth2`,
`segmentsmooth3`, `segmentunsmooth`, `zerocoeff`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals.  Owner: **`ccx-io` / `ccx-expand`**.  Evidence: `../src/frd.c`,
`noelfiles.f`, `extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Membranes/truss, user material and damage output (8)

`membrane1`, `membrane2`, `membrane3`: source-mesh `DISP`/through-thickness
bending; `truss2`: NLGEOM stress 96 % off; `acou5`, `leifer2`: embedded
user-material output; `damage1/2`: `DUCT` values.  Owners:
**`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`), `ccx-io`,
`ccx-materials-advanced`**.

## 5. Remaining Unsupported groups (150)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 18 | fluid laws still missing: branch joints/splits, gas restrictors, Moehring/vortex `ABSOLUTE TO RELATIVE`, `PIPE MANNING FLEXIBLE`, U1/UP1 | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*RESTART, READ` (needs the companion `.rsta`) | harness / `ccx-restart` |
| 4 | contact in an **implicit** Dynamic step (only explicit has contact force) | `ccx-solver` (`dynamic.rs`) |
| 4 | `*MATRIX ASSEMBLE` (needs external `.stiff/.mass`) | `ccx-cli` / `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

## 6. ERROR decks (83 real + 39 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 16 | per-case timeout > 1200 s | `beamdy7`, `chanson1`, `metalforming`, `rotor`, `rotor3`, `segdyn`, `segment`, `segmentbeam`, `segmentbeam2`, `segmentface`, `segmentmass`, `segmentnum`, `segststate`, `sens_freq_disp_cyc_explicit/implicit`, `thread` |
| 16 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6`, `rotpipe3`, `rotpipe3inv`, `rotpipe5`, `rotpipe7`, `rotpipeu` |
| 7 | fluid/CFD | `channelcbs`, `coucylcentcomp`, `coucylcomp`, `cousegcomp`, `gaspipe8-cfd-pressure-split`, `centheat1`, `rotpipe4` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 5 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `inistrain`, `rotor2` |
| 5 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `beamp2rotate`, `friction1` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `shell1lin`, `contact4badnl` |
| 3 | embedded user material runtime | `acouquad`, `concretebeam`, `largerot7` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

`friction1` moved FAIL→ERROR (`nonlinear increment did not converge`);
`gap`/`gap2` no longer appear.  New fluid errors are the rotating-pipe
singular/Newton cases and `centheat1` (liquid pump network).

**Missing reference (39).**  `beam8f`, `beamdy1`–`beamdy19` and `*bm`/`*dd`
variants, `beamdynamic2`, `beamf2`, `beamfsh1`, `beamfstrucdamp`,
`beamptied7`, `dashpot1`–`dashpot3`, `dloadlin20f`, `dloadlinIf`, `mass2`,
`shellf`, `shellf2`, `simplebeampipe3`, `spring3`–`spring5`.  Reference-set
maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 30 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — no warnings from this
  crate (only the pre-existing workspace-manifest and `ccx-fluid` warnings).
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite9` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid: branch joints/splits, gas restrictors, Moehring/vortex, remaining rotating-pipe convergence, network MPC | `ccx-solver` (`fluid.rs`), `ccx-fluid` | 16 FAIL + 7 ERROR + 18 Unsupported |
| 2 | Contact: explicit dynamic active-set/line counts, `contact18`, `friction1/3`, punch | `ccx-solver` (`dynamic.rs`, `contact.rs`), `ccx-contact`, `ccx-io` | 31 FAIL + 1 ERROR |
| 3 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 2 user-material FAIL + 10 Unsupported |
| 4 | 1-D/2-D expansion/output: membranes, truss2, shell3, output layout | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 24 + 8 FAIL |
| 5 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 12 FAIL + 2 Unsupported |
| 6 | Dynamics increments, energies, explicit velocities | `ccx-solver` (`dynamic.rs`), `ccx-io` | 13 FAIL + 22 Unsupported + timeouts |
| 7 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 8 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 7 FAIL + 10 Unsupported |
| 9 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 10 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 11 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 12 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 13 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 14 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL + 4 Unsupported |
| 15 | Performance: 16 decks hit 1200 s, `thread` still slow | `ccx-solver`, `ccx-cyclic` | 16 ERROR |
| 16 | Damage `DUCT`, `acou5`/`leifer2` output | `ccx-solver` (`nonlinear.rs`), `ccx-io` | 4 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM, restart staging | various | ~60 Unsupported |

## 9. Notes for the next wave

* `gap`, `gap2` and `contact3` are now green; `punch2` is identical to
  `punch1` again (both still 19.92 % over tolerance).
* Explicit dynamic contact is very close on line counts: `contact15/16/17`
  and `contact19` are ~1 %, `contact12` 7.9 %; `contact18` still diverges.
* The fluid wave moved 17 decks out of Unsupported; the remaining fluid work
  is branch/restrictor/Moehring/vortex plus the rotating-pipe convergence.
* `friction1` FAIL→ERROR is the one quality regression in this wave.
* No tolerance was changed and no file was written into `../test`.
