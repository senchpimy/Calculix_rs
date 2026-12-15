# CalculiX Rust port — regression triage (wave 13)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite14 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE12

| status | TRIAGE12 | TRIAGE13 | delta |
|--------|---------:|---------:|------:|
| pass | 174 | **174** | 0 |
| fail | 207 | **207** | 0 |
| unsupported | 141 | **141** | 0 |
| error (real solver/harness errors) | 71 | **71** | 0 |
| missing reference | 49 | **49** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 174`, `failed: 207`,
`unsupported: 141`, `errors: 120` (71 real errors + 49 missing references).

No status changed in this wave.  The progress is numerical: `shell3` and the
explicit contact decks improve substantially but stay outside the 1e-3
tolerance, and the timeout set stays at `chanson1`, `thread`, `metalforming`.

## 2. Classifier updates

`crates/ccx-regression/src/suite.rs`:

* **`Procedure::Other` now needs a driver**: only `*COMPLEX FREQUENCY`
  (real-symmetric fallback) and `*SUBSTRUCTURE GENERATE` are accepted without
  `*NO ANALYSIS`; other `Other` steps are reported precisely.
* **`LayeredShell`** (`SOLVER29` §1) is a solver element-kind selection from
  `ExpansionOrigin`; composite-shell decks were already runnable.
* **Cyclic nodal-diameter** (`SOLVER29` §3) and **complex-frequency
  fallback** (`§4`) are solver capabilities; the classifier already allows
  `*FREQUENCY`/`*COMPLEX FREQUENCY` decks.
* **Massless proximal** (`CONTACT_BACKLOG10`) is exposed in `ccx-contact`;
  `dynamic.rs` still dispatches the penalty path, so the contact decks remain
  runnable comparisons rather than Unsupported.
* **Explicit schedule min/max**, membranes, damage hand-off and partial
  `*RESTART, READ` staging remain as in TRIAGE11/12.

No tolerance was relaxed.

## 3. New passes and regressions

**New passes:** none.

**Regressions:** none pass→fail or pass→error.

**Numerical improvements (still FAIL):**

| deck | TRIAGE12 | TRIAGE13 | remaining |
|---|---:|---:|---|
| `shell3` | DAT 5911 %, FRD 439 % | DAT/FRD ~101 % (first DISP 0.19 %) | later rows ~32 %; layer pressure/slot and free-end mid-side output |
| `contact15/16/17` | first `u_z` 33 % low | **12.5 % high** (`-5.4087e-5` vs `-4.8077e-5`) | second step 39 %; mass/predictor/active set |
| `contact19` | first `DISP` 33 % | **12.5 %** | later rows 39 % |
| `contact12` | 2 size deviations | 703/710 and 663/669 lines | ~1 % line counts |

Watched decks:

| deck | status | note |
|---|---|---|
| `shell3` | fail | LayeredShell hourglass improved 60×; first DISP 0.19 %, later 32 % |
| `membrane1/2` | **pass** | unchanged |
| `membrane3` | fail | 52 mid-thickness `FORC`/shear rows, worst 10.27 % |
| `contact3` | **pass** | golden green |
| `contact15/16/17` | fail | first step 12.5 %, second 39 % |
| `contact19` | fail | first 12.5 %, later 39 % |
| `contact12` | fail | line counts ~1 % |
| `segment` | fail | 65 vs 83 lines; sector axial mode still selected |
| `rotor`, `rotor3` | missing reference | complex-frequency fallback runs |
| `thread`, `metalforming`, `chanson1` | error | still >1200 s |
| `damage1/2` | fail | `DUCT` still zero |

## 4. Remaining FAIL groups (207)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channeljoint1a`, `channeljoint3`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling, channel-junction output, CFD outlet/turbulence
and the stale `slant` temperature reference.  Owner: **`ccx-solver`
(`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence: `../src/initialnet.f`,
`networkforc.f`, `networkstiff.f`, `channeljoint*.f`, `compfluidfem.c`,
`e_c3d_v1rhs.f`.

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

Cause: explicit contact mass/predictor/active set (first step fixed to 12.5 %
but later steps 39 %), `contact18` energy, friction output, mortar
`CONTACT`, punch (19.92 %), `hueeber*`, CAX contact.  Owner:
**`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.
Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements/rotations, `*NORMAL` result axes and
composite layer stress (`shell3` LayeredShell is active but the composite
pressure slot/face and free-end mid-side output remain wrong).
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

### F6 — Dynamics: increments, energies and velocities (13)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `beamp2rotate`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal,
explicit response.  `dyncubeexp` passes; `beamp2rotate` compares but is
2.8× long.  Owner: **`ccx-solver` (`dynamic.rs`) / `ccx-dynamics` /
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
eigenfrequencies, and cyclic mode selection (`segment` now uses NMIN but the
sector axial mode is still the first mode; cos/sin pairs and axis seam are
missing).  Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam` /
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
residuals (`shell1lin` 11003 vs 113 lines).  Owner: **`ccx-io` /
`ccx-expand`**.  Evidence: `../src/frd.c`, `noelfiles.f`,
`extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Membranes/truss, user material and damage output (6)

`membrane3` (52 mid-thickness `FORC`/shear rows, worst 10.27 %), `truss2`
(NLGEOM stress 96 % off), `acou5`, `leifer2` (embedded user-material
output), `damage1/2` (`DUCT` still zero).  Owners: **`ccx-solver`
(`expand_integration.rs`, `nonlinear.rs`), `ccx-io`,
`ccx-materials-advanced`**.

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
| 5 | `*RESTART, READ` without a staged `.rsta`/`.rin` | harness / `ccx-restart` |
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

## 6. ERROR decks (71 real + 49 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 16 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6`, `rotpipe3`, `rotpipe3inv`, `rotpipe5`, `rotpipe7`, `rotpipeu` |
| 8 | fluid/CFD | `channelcbs`, `coucylcentcomp`, `coucylcomp`, `cousegcomp`, `gaspipe8-cfd-pressure-split`, `centheat1`, `rotpipe4`, `branchjoint1` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 5 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `inistrain`, `rotor2` |
| 4 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `friction1` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3`, `sens_freq_disp_cyc_explicit/implicit` |
| 3 | remaining timeouts | `chanson1`, `thread`, `metalforming` |
| 3 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `contact4badnl` |
| 3 | embedded user material runtime | `acouquad`, `concretebeam`, `largerot7` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

`chanson1`, `thread` and `metalforming` are the only remaining timeouts.
`rotor*` now finish and are missing references.

**Missing reference (49).**  The TRIAGE12 list (`beam8f`, `beamdy*`,
`dashpot*`, `dloadlin*`, `mass2`, `shellf*`, `simplebeampipe3`, `spring3-5`)
plus the 10 `beamdy7`/`rotor*`/`seg*` decks now running.  Reference-set
maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 32 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — clean.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite14` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Contact: explicit mass/predictor/active set (later steps), `contact18`, friction, punch; `thread`/`metalforming` | `ccx-solver` (`dynamic.rs`, `contact.rs`), `ccx-contact` | 30 FAIL + 2 timeouts |
| 2 | Fluid: branch Newton, `ABSOLUTE TO RELATIVE`/Moehring/vortex, U1/UP1, network MPC | `ccx-solver` (`fluid.rs`), `ccx-fluid` | 16 FAIL + 8 ERROR + 9 Unsupported |
| 3 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 2 user-material FAIL + 10 Unsupported |
| 4 | Shell3 composite pressure/layer slot, membrane3 FORC, 1-D/2-D output | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 12 + 24 + 6 FAIL |
| 5 | Cyclic cos/sin and seam/axis treatment (`segment*`), true complex eigen (`rotor*`) | `ccx-solver` (`frequency.rs`), `ccx-cyclic`, `ccx-dynamics` | 8 FAIL + 10 missing refs |
| 6 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 18 + 12 FAIL + 2 Unsupported |
| 7 | Dynamics `zerovel`/`equrem2/3/4`, energies, explicit response | `ccx-solver` (`dynamic.rs`), `ccx-io` | 13 FAIL + 22 Unsupported |
| 8 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 9 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 8 FAIL + 10 Unsupported |
| 10 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 11 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 12 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 13 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 14 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 15 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL + 4 Unsupported |
| 16 | Damage state solve (`DUCT` zero), `acou5`/`leifer2` output | `ccx-solver` (`nonlinear.rs`), `ccx-io` | 4 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM, restart staging | various | ~60 Unsupported |

## 9. Notes for the next wave

* `shell3` is now ~101 % (was 5911 % DAT / 439 % FRD); the remaining error is
  the composite pressure/layer slot and free-end mid-side output, not the
  LayeredShell stiffness.
* Explicit contact first step is 12.5 % high (was 33 % low); later steps are
  39 %, so the mass/predictor/active-set path is the next physics fix.
* `segment` still needs the cos/sin pair and axis/seam cyclic treatment;
  `rotor*` need the true complex eigenproblem/output.
* `thread`/`metalforming` and `chanson1` are the only remaining timeouts.
* No tolerance was changed and no file was written into `../test`.
