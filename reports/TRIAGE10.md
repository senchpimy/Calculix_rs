# CalculiX Rust port — regression triage (wave 10)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite11 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE9

| status | TRIAGE9 | TRIAGE10 | delta |
|--------|--------:|---------:|------:|
| pass | 169 | **171** | **+2** |
| fail | 208 | **206** | −2 |
| unsupported | 140 | **141** | +1 |
| error (real solver/harness errors) | 86 | **85** | −1 |
| missing reference | 39 | **39** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 171`, `failed: 206`,
`unsupported: 141`, `errors: 124` (85 real errors + 39 missing references).

There are **377** decks with a real numerical comparison (`171 + 206`).
Two decks newly pass (`branchjoint2`, `dyncubeexp`), none regresses from
pass, `membrane3` moves FAIL→ERROR, and `branchliquid` moves
ERROR→Unsupported after the classifier refinement.

## 2. Classifier updates

`crates/ccx-regression/src/suite.rs`:

* **Liquid branch joints/splits** are now classified `Unsupported`
  (`LIPIBR`/liquid branch is still rejected by `fluid.rs`).  Gas branch
  joints/splits remain runnable and `branchjoint2` now passes.
* **Gas restrictors** and branch coefficients remain enabled from TRIAGE9.
* **Membranes with the nonlinear API** (`SOLVER20_MEMBRANE_API`) need no
  classification change: expanded membranes are already routed through the
  Newton driver; `membrane1/2` now run (with wrong stress output) and
  `membrane3` reaches a non-convergence error.
* **`ExpansionProvenance`** (`EXPAND_INTEGRATION` §17) is solver/IO metadata;
  no deck changes classification.
* **`shell3` expanded** already runs; the composite rigid-link change reduces
  the residual but does not pass.
* **Explicit dynamic contact** remains runnable; implicit dynamic contact and
  pure dynamic NLGEOM remain blocked.  `contact19`/`contact3` remain pass.
* **`*NORMAL`/`ENVNODE`** are parsed and consumed; no blocking card remains.
* **`*RESTART, READ`** remains Unsupported: no companion `.rin/.rsta` file is
  available for the harness to stage.

No tolerance was relaxed.

## 3. New passes and regressions

**New passes (2):**

| deck | cause |
|---|---|
| `branchjoint2` | gas branch-joint Newton path converges (`Error → Pass`) |
| `dyncubeexp` | explicit velocity update (`v_{n+1}=v_n+dt(a_n+a_{n+1})/2`) makes the `VELO` block match (`Fail → Pass`) |

**Regressions:** none pass→fail or pass→error.

**Worsened:**

| transition | deck | symptom |
|---|---|---|
| Fail → Error | `membrane3` | `SOLVER20` membrane path: expanded-solid solve failed (nonlinear increment did not converge) |

**Improved:** `branchliquid` Error→Unsupported (classifier now reports the
unported liquid branch precisely).

Watched decks:

| deck | status | note |
|---|---|---|
| `contact3` | **pass** | golden remains green |
| `gap`, `gap2` | **pass** | fixed since TRIAGE9 |
| `punch2` | fail | identical to `punch1` (19.92 %), unchanged |
| `dyncubeexp` | **pass** | new |
| `zerovel` | fail | still 0.38 % `VELO`; SOLVER17's claim is not reproduced |
| `equrem2/3` | fail | 162 vs 276 lines |
| `equrem4` | fail | 1811 vs 1803 lines |
| `membrane1` | fail | 602 vs 178 lines (expanded membrane output) |
| `membrane2` | fail | 90 vs 70 lines; FRD stress still wrong |
| `membrane3` | **error** | expanded Newton non-convergence |
| `shell3` | fail | expanded path, first DISP 1.7–290 %; §17 reduced but did not close it |
| `contact12/15/16/17/19` | fail | line counts ~1 % (12: 7.9 %); 18 still divergent |

## 4. Remaining FAIL groups (206)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channeljoint1a`, `channeljoint3`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling, remaining channel-junction output, CFD
outlet/turbulence and the stale `slant` temperature reference.  Owner:
**`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`, `channeljoint*.f`,
`compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (19)

`anipla`, `anipla2`–`anipla4`, `beamcr`, `beamcr3`, `beampik`, `beampiso`,
`beampkin`, `beamnh`, `beampic`, `beampo2`–`beampo6`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping, creep output,
initial plastic strain and anisotropic stress recovery.  Owner:
**`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.  Evidence:
`../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics, dynamic contact and output (30)

`contactenergy`, `contact12`, `contact15`, `contact15lin`, `contact16`,
`contact17`, `contact18`, `contact19`, `cubes`, `cubesmortar`,
`cubesmortar2`, `cubespring`, `fricloop`, `friction3`, `hueeber1`–`4`
(+ `_mortar`), `plate`, `punch1`, `punch2`, `ring1`, `ring2`,
`scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: explicit dynamic contact line counts/active set, friction output
(`friction3` 0 vs 60 lines; `friction1` non-convergence), mortar `CONTACT`
block, punch (19.92 %), `hueeber*`, CAX contact.  Owner:
**`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.
Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes,
composite layer stress.  `shell3` uses the composite rigid link and reaches
~8 % displacement but the layer stress recovery/output is still wrong.
Owner: **`ccx-shell` / `ccx-fem` / `ccx-io` / `ccx-expand`**.  Evidence:
`../src/norshell*.f`, `shellsections.f`, `gen3dboun.f`,
`extrapolateshell.f`.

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
`beamimpdy1nodirect`, `beamimpdy2`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal
and explicit response.  `dyncubeexp` now passes; `zerovel`/`equrem2/3/4`
still fail their line-count/velocity checks.  Owner: **`ccx-solver`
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

### F9 — Frequency / modal / SSSD (7)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`.

Cause: C3D20R mass quadrature, complex modes/modal damping, expanded B32R
eigenfrequencies, missing SSSD tables.  Owner: **`ccx-solver`
(`frequency.rs`) / `ccx-beam` / `ccx-io`**.  Evidence: `../src/arpack.c`,
`complexfreq.c`, `steadystate.c`.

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

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp2`,
`beamp_huge_expansion`, `beamperror`, `beamplane`, `beamprb`, `beamrb`,
`beamrb2`, `beamt`, `beamuamp`, `mass3`, `oneeltruss`, `planestress4`,
`rot4`, `segment1`, `segment2`, `segmentsmooth`, `segmentsmooth2`,
`segmentsmooth3`, `segmentunsmooth`, `zerocoeff`.

Cause: `.dat`/`.frd` line counts/component layout and small numerical
residuals.  Owner: **`ccx-io` / `ccx-expand`**.  Evidence: `../src/frd.c`,
`noelfiles.f`, `extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Membranes/truss, user material and damage output (7)

`membrane1`, `membrane2`: expanded membrane output/stress; `truss2`:
NLGEOM stress 96 % off; `acou5`, `leifer2`: embedded user-material output;
`damage1/2`: `DUCT` values.  `membrane3` moved to ERROR.
Owners: **`ccx-solver` (`expand_integration.rs`, `nonlinear.rs`),
`ccx-io`, `ccx-materials-advanced`**.

## 5. Remaining Unsupported groups (141)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 22 | geometric nonlinearity / material nonlinearity in a Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 9 | fluid: `ABSOLUTE TO RELATIVE` (Moehring/vortex), U1/UP1, `PIPE MANNING FLEXIBLE`, liquid branch | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*RESTART, READ` (needs the companion `.rin/.rsta`) | harness / `ccx-restart` |
| 4 | contact in an **implicit** Dynamic step | `ccx-solver` (`dynamic.rs`) |
| 4 | `*MATRIX ASSEMBLE` (needs external `.stiff/.mass`) | `ccx-cli` / `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

## 6. ERROR decks (85 real + 39 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 16 | per-case timeout > 1200 s | `beamdy7`, `chanson1`, `metalforming`, `rotor`, `rotor3`, `segdyn`, `segment`, `segmentbeam`, `segmentbeam2`, `segmentface`, `segmentmass`, `segmentnum`, `segststate`, `sens_freq_disp_cyc_explicit/implicit`, `thread` |
| 16 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6`, `rotpipe3`, `rotpipe3inv`, `rotpipe5`, `rotpipe7`, `rotpipeu` |
| 8 | fluid/CFD | `channelcbs`, `coucylcentcomp`, `coucylcomp`, `cousegcomp`, `gaspipe8-cfd-pressure-split`, `centheat1`, `rotpipe4`, `branchjoint1` |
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
| 1 | expanded membrane non-convergence | `membrane3` |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

`branchjoint2` and `branchliquid` left ERROR (pass / Unsupported);
`membrane3` entered it.  `gap` remains absent.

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
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite11` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid: branch Newton (`branchjoint1`), `ABSOLUTE TO RELATIVE`/Moehring/vortex, U1/UP1, network MPC | `ccx-solver` (`fluid.rs`), `ccx-fluid` | 16 FAIL + 8 ERROR + 9 Unsupported |
| 2 | Contact: explicit dynamic active-set/line counts, `contact18`, `friction1/3`, punch | `ccx-solver` (`dynamic.rs`, `contact.rs`), `ccx-contact`, `ccx-io` | 30 FAIL + 1 ERROR |
| 3 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 2 user-material FAIL + 10 Unsupported |
| 4 | Expansion/output: membrane layer stress, `membrane3` convergence, shell3 layer output, 1-D/2-D layout | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 24 + 7 FAIL + 1 ERROR |
| 5 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 12 FAIL + 2 Unsupported |
| 6 | Dynamics: `zerovel`/`equrem2/3/4` output, energies, explicit response | `ccx-solver` (`dynamic.rs`), `ccx-io` | 12 FAIL + 22 Unsupported + timeouts |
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

* `branchjoint2` now passes; `branchjoint1` still fails network Newton.
  Liquid branch was moved back to Unsupported.
* `dyncubeexp` passes after the velocity fix, but `zerovel`, `equrem2/3/4`
  still fail their output comparisons despite the SOLVER17 claim.
* The membrane nonlinear API removes the out-of-bounds and makes
  `membrane1/2` compare, but the expanded layer stress/output is still wrong;
  `membrane3` now fails to converge.  `shell3` improved but remains FAIL.
* `contact3`, `gap`, `gap2`, `cubef2f3`, `contact19` DAT stay green;
  `contact18` and the massless active set are the contact blockers.
* No tolerance was changed and no file was written into `../test`.
