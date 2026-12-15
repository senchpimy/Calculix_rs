# CalculiX Rust port — regression triage (wave 7)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite8 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE6

| status | TRIAGE6 | TRIAGE7 | delta |
|--------|--------:|--------:|------:|
| pass | 144 | **145** | **+1** |
| fail | 205 | **211** | +6 |
| unsupported | 174 | **167** | **−7** |
| error (real solver/harness errors) | 80 | **80** | 0 |
| missing reference | 39 | **39** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 145`, `failed: 211`,
`unsupported: 167`, `errors: 119` (80 real errors + 39 missing references).

The number of decks with a real numerical comparison is now **356**
(`145 + 211`).  Seven previously unsupported explicit-dynamic-contact decks
now execute and compare, and `beamlin` now passes; there is no pass→fail or
pass→error regression in this wave.

## 2. Classifier updates

`crates/ccx-regression/src/suite.rs`:

* **Explicit dynamic contact** (`SOLVER8_DYNAMIC_CONTACT`).  A `*DYNAMIC`
  step with `EXPLICIT` and `*CONTACT PAIR` is now runnable: `dynamic.rs`
  builds the contact runtime, evaluates the contact force in the central-
  difference loop and emits `CONTACT PRINT/FILE` snapshots.  The NLGEOM flag
  is accepted for these decks because the contact force is evaluated on the
  deformed nodal state (`contact19` is validated that way).
* **Implicit dynamic contact remains unsupported**: the HHT driver has no
  contact force.  The reason explicitly says "only the explicit dynamic
  driver has a contact force".
* **Pure geometric nonlinearity in a dynamic step remains unsupported**:
  the explicit/implicit dynamic drivers still assemble the linear elastic
  stiffness and would silently ignore the geometric stiffness.
* **B32 expanded results** (`EXPAND_INTEGRATION` §11) need no classifier
  change: `beamlin`, `rot2`, `rot3` are normal static expanded decks and now
  use the B32/C3D20 solid results.  `beamlin` passes; `rot2`/`rot3` still
  carry other residuals.
* **Membrane/truss expansion**: already released in TRIAGE5; `membrane2`/
  `truss2` now compare (they remained FAIL in TRIAGE6 and still do).
* **Embedded `*USER MATERIAL`** stays name-dispatched (TRIAGE6); external and
  crystal routines remain `Unsupported`.
* `*GAP` remains runnable at classifier level; its current failure is a
  numerical Newton regression, not a missing feature.
* `*DAMAGE INITIATION` remains runnable; `*DAMAGE EVOLUTION` remains blocked.

Tests added: explicit-dynamic-contact acceptance with NLGEOM, and the
implicit/frequency rejection paths.  No tolerance was relaxed.

## 3. New passes and regressions

**New pass vs TRIAGE6 (1):**

| deck | cause |
|---|---|
| `beamlin` | B32 (`C3D20`) expanded solid results are now used for `.dat` (`EXPAND_INTEGRATION` §11.4), recovering the section-change junction shear (`sxy` 40.43) that the Timoshenko recovery discarded. |

**New real comparisons (Unsupported → Fail, 7):**

`contact12`, `contact15`, `contact15lin`, `contact16`, `contact17`,
`contact18`, `contact19`.

They now run with the explicit dynamic contact force and produce contact
output, but the suite still fails because it compares the FRD as well as the
DAT.  Examples:

| deck | first deviation | note |
|---|---|---|
| `contact19` | 918 vs 1837 FRD lines (50.0 %) | `SOLVER8` reports `datcheck` clean; the suite's FRD line-count comparison still fails |
| `contact12` | 416 vs 710 / 669 lines (37.8–41.4 %) | active-set/time integration after gap closure |
| `contact15`/`15lin`/`16` | 689 vs 1403 / 624 vs 1237 lines (~50 %) | same explicit contact update |
| `contact17` | 689 vs 1403 lines (50.9 %) | same |
| `contact18` | 25 vs 42 / 166 vs 297 lines (40–44 %) | energy block still wrong |

**Regressions:** none pass→fail/pass→error this wave.

**Carried regression (`gap`):** still **pass→error** from TRIAGE5:
`nonlinear iteration failed: non-finite value in the Newton step`.  It is
deterministic (`--filter gap` reproduces it) and belongs to the `GAPUNI`
tangent/solver path (`ccx-solver/src/nonlinear.rs`, `ccx-elements2::gap`).

**Persistent known failures:** `damage1/2` (`DUCT`), `membrane1/3`
(source-mesh `DISP` ~0), `membrane2`/`truss2` (now compare, still far out),
`gap2` (92 vs 93 lines) and `shell3` (composite FRD stress).

## 4. Remaining FAIL groups (211)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channel2`, `channel2a`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling (`pipempc1` 7.46 %), channel temperatures
(`channel2` 41.9 %), CFD outlet/turbulence and the stale `slant` temperature
reference.  Owner: **`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.
Evidence: `../src/initialnet.f`, `networkforc.f`, `networkstiff.f`,
`gaspipe.f`, `compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (19)

`anipla`, `anipla2`–`anipla4`, `beamcr`, `beamcr3`, `beampik`, `beampiso`,
`beampkin`, `beamnh`, `beampic`, `beampo2`–`beampo6`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line counts, orthotropic return mapping (`beampo2/3`
81.9 %), creep output, initial plastic strain and anisotropic stress
recovery.  Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.
Evidence: `../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics, dynamic contact and output (32)

`contactenergy`, `contact12`, `contact15`, `contact15lin`, `contact16`,
`contact17`, `contact18`, `contact19`, `cubef2f3`, `cubes`,
`cubesmortar`, `cubesmortar2`, `cubespring`, `fricloop`, `friction1`,
`friction3`, `hueeber1`–`4` (+ `_mortar`), `plate`, `punch1`, `punch2`,
`ring1`, `ring2`, `scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: explicit dynamic contact active-set/time integration and FRD line
counts (`contact12/15/16/17/18/19`), friction output (`friction1/3` still
0 vs 62/60 lines), mortar `CONTACT` block, punch displacements
(19.9 % / 41.0 %), `hueeber*` 2.9–49.6 %, CAX contact output.  Owner:
**`ccx-solver` (`contact.rs`, `dynamic.rs`), `ccx-contact`, `ccx-io`**.
Evidence: `../src/gencontelem_*.f`, `springforc_f2f.f`,
`printoutcontact.f`, `dyna.c`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements and composite-layer FRD stress
(`shell3` 18.49 %).  Owner: **`ccx-shell` / `ccx-fem` / `ccx-io`**.
Evidence: `../src/norshell*.f`, `shellsections.f`, `extrapolateshell.f`,
`gen3dfrom2d.f`.

### F5 — Beam B31/B32, sections and stiffness (18)

`b31`, `b31nodthi`, `beamcom`, `beammix`, `beamnlt`, `beampt`, `beamtor`,
`beamptrans`, `beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`, `section`,
`simplebeam`, `simplebeampipe1`, `simplebeampipe5`.

Cause: C3D8I lateral stress (`b31`/`b31nodthi` ~0.30 %, nodal thickness
3.97 %), expanded C3D20 beam stiffness (`rot1` 12.21 %, `rot2` 0.82 %,
`rot3` 9.59 % after the B32 result fix; `rot2/3` still have output/other
rows), and section output.  Owner: **`ccx-beam`**, **`ccx-solver`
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

Cause: `DFDNFIL`/filter tables (not wired yet, SOLVER8 §4), principal-stress
convention, feasible-direction tables and strain-energy derivatives.  Owner:
**`ccx-solver` (`sensitivity.rs`) / `ccx-opt`**.  Evidence:
`../src/designvariabless.f`, `designresponses.f`, `objective_*.f`,
`frd_sen.c`, `filterbackwardmain.c`, `feasibledirection.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment (`coupling7` zero vs 3896, `cyl` 45 %).
Owner: **`ccx-io` (`section.rs`) + `ccx-solver`**.  Evidence:
`../src/sectionprints.f`, `printoutface.f`, `couplings.f`.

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

### F17 — Membranes/truss, user material, damage and gap output (9)

`membrane1`, `membrane2`, `membrane3`: source-mesh `DISP` ~zero / expanded
recovery incomplete; `truss2`: NLGEOM stress 96 % off; `acou5`, `leifer2`:
embedded user-material output differences; `damage1/2`: `DUCT` values;
`gap2`: 92 vs 93 lines.  Owners: **`ccx-solver`
(`expand_integration.rs`, `nonlinear.rs`), `ccx-io`,
`ccx-materials-advanced`**.

## 5. Remaining Unsupported groups (167)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 35 | fluid-section law without implementation (rotating gas pipe, preswirl, branch/restrictor/labyrinth/characteristic/vortex/pump/U1/UP1/…, `PIPE MANNING FLEXIBLE`) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 22 | geometric nonlinearity in a Dynamic step (no geometric stiffness in the dynamic drivers) | `ccx-solver` (`dynamic.rs`) |
| 10 | external/unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*RESTART, READ` (needs the companion `.rsta`) | harness / `ccx-restart` |
| 4 | contact in an **implicit** Dynamic step (only the explicit driver has contact force) | `ccx-solver` (`dynamic.rs`) |
| 4 | `*MATRIX ASSEMBLE` (needs external `.stiff/.mass`) | `ccx-cli` / `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

Explicit dynamic contact no longer appears in Unsupported; only the four
implicit-contact decks (`ball`, `contdamp1`–`3`) remain.

## 6. ERROR decks (80 real + 39 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 16 | per-case timeout > 1200 s | `beamdy7`, `chanson1`, `metalforming`, `rotor`, `rotor3`, `segdyn`, `segment`, `segmentbeam`, `segmentbeam2`, `segmentface`, `segmentmass`, `segmentnum`, `segststate`, `sens_freq_disp_cyc_explicit/implicit`, `thread` |
| 11 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6` |
| 9 | fluid/CFD | `channelcbs`, `channeljoint1/1a/2/3`, `coucylcentcomp`, `coucylcomp`, `cousegcomp`, `gaspipe8-cfd-pressure-split` |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 5 | singular tangent | `anipla_nl_st`, `cubef2f1/2`, `inistrain`, `rotor2` |
| 4 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `beamp2rotate` |
| 4 | heat transfer | `axrad2`, `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | expansion fallback then nonlinear unsupported | `section4`, `swing`, `shell1lin`, `contact4badnl` |
| 3 | embedded user material runtime | `acouquad`, `concretebeam`, `largerot7` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 | `gap` non-finite Newton | `gap` (carried pass→error regression) |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

`thread` (large surface contact) still hits the 1200 s timeout; SOLVER8 added
the sparse contact path but reports it still does not finish a 120 s smoke
run.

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
  crate (only the pre-existing workspace-manifest unused-dependency list).
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite8` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid network/CFD: network-MPC coupling, channel energy, free outlet, remaining laws | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 16 FAIL + 9 ERROR + 35 Unsupported |
| 2 | Contact: explicit dynamic active-set/output (FRD line counts), `gap` Newton, friction output, mortar block | `ccx-solver` (`dynamic.rs`, `contact.rs`, `nonlinear.rs`), `ccx-contact`, `ccx-io` | 32 FAIL + 1 ERROR + 4 Unsupported |
| 3 | 1-D/2-D expansion/output: membranes, truss2, `shell3` FRD, output layout | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 24 + 9 FAIL |
| 4 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 2 user-material FAIL + 10 Unsupported |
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
| 16 | Damage `DUCT`, `gap2`, `acou5`/`leifer2` output | `ccx-solver` (`nonlinear.rs`), `ccx-io` | 5 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM, restart staging | various | ~60 Unsupported |

## 9. Notes for the next wave

* Explicit dynamic contact now executes for all seven decks; the remaining
  `contact12/15/16/17/18/19` failures are active-set/time-integration and FRD
  line-count issues, not missing plumbing.  `contact19` is DAT-clean
  according to SOLVER8 but still fails the harness FRD comparison.
* `gap` remains the only pass→error regression and is deterministic.
* `beamlin` is fixed by the B32 solid-result recovery; `rot2`/`rot3` still
  fail on stiffness/output rows, `rot1` on the expanded C3D20 cantilever
  stiffness.
* The four implicit dynamic contact decks and the 22 pure-NLGEOM dynamic
  decks remain deliberately unsupported because the dynamic drivers have no
  geometric stiffness.
* No tolerance was changed and no file was written into `../test`.
