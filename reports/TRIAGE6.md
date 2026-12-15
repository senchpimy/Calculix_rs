# CalculiX Rust port — regression triage (wave 6)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite6 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE5

| status | TRIAGE5 | TRIAGE6 | delta |
|--------|--------:|--------:|------:|
| pass | 140 | **144** | **+4** |
| fail | 201 | **205** | +4 |
| unsupported | 184 | **174** | **−10** |
| error (real solver/harness errors) | 78 | **80** | +2 |
| missing reference | 39 | **39** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` reports `passed: 144`, `failed: 205`,
`unsupported: 174`, `errors: 119` (80 real errors + 39 missing references).

The number of decks with a real numerical comparison is now **349**
(`144 + 205`).  Five previously unsupported decks pass, two compare and fail,
three become runtime errors; one existing pass (`gap`) regresses to an error.

## 2. Classifier updates

`crates/ccx-regression/src/{features,suite}.rs`:

* **Embedded `*USER MATERIAL`** (SOLVER7).  `nonlinear.rs::point_model` now
  dispatches `ccx_materials_advanced::UserMaterialModel` by material name.
  The text-level `*USER MATERIAL`/`*DEPVAR` blocks were removed; the
  model-based classifier accepts the embedded prefixes
  `LIN_ISO_EL`, `LIN_EL_COROT`, `UNDO_NLGEOM_LIN_EL[_ISO_EL]`,
  `CIARLET_EL`, `TENSION_ONLY`, `COMPRESSION_ONLY`, `ELASTIC_FIBER`,
  `IDEAL_GAS`.  `ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `USER`, `@...`,
  `SINGLE_CRYSTAL[_CREEP]`, `TYPE=THERMAL` and unknown names keep a precise
  `Unsupported` reason.
* **Contact mortar/exponential** were already accepted; no blocking card
  remains.  `CONTACT_BACKLOG7` made the force path exact, and `friction1/3`
  now reach the dense non-symmetric tangent.  Dynamic contact (`contact18`)
  is still blocked by the `Dynamic`-step contact rule.
* **`*GAP`** was already released in TRIAGE5 (`GAPUNI` runtime); it is now a
  runtime regression candidate, not a classifier issue.
* **Truss/membrane/mixed-axisym expansion** stays enabled, with the pure-CAX
  and pure-B31/B31R fallbacks of `EXPAND_INTEGRATION` §7–§10.
* **`shell3` expanded FRD hand-off** (SOLVER7 §4) needs no classifier change:
  the deck runs and now differs in the composite layer stress recovery.
* **`*DAMAGE INITIATION`** remains runnable; `*DAMAGE EVOLUTION` remains
  blocked (no reader in this CalculiX tree).

No tolerance was relaxed.  New classifier tests cover embedded vs external
user-material names and the truss/membrane/axisym expansion rules.

## 3. New passes and regressions

**New passes vs TRIAGE5 (5), all embedded `*USER MATERIAL`:**

```text
beamp_ciarlet, beamu, largerot2, largerot4, largerot5
```

**New real comparisons (not passes):**

| transition | decks | symptom |
|---|---|---|
| Unsupported → Fail | `acou5`, `leifer2` | `acou5` STRESS block zero vs reference; `leifer2` 6228 deviations, first DISP 0.37 % |
| Unsupported → Error | `acouquad`, `concretebeam`, `largerot7` | `acouquad` singular tangent; `concretebeam` S8R expanded Newton singular; `largerot7` non-convergence |
| Error → Fail | `membrane2`, `truss2` | they now compare instead of aborting: membrane2 `DISP` ~100 %, truss2 stress 96 % |

**Regression (pass → error): `gap`.**

| deck | TRIAGE5 | TRIAGE6 | cause / owner |
|---|---|---|---|
| `gap` | pass | **error**: `nonlinear iteration failed: non-finite value in the Newton step` | `GAPUNI`/`nonlinear` path (`ccx-solver/src/nonlinear.rs`, `ccx-elements2::gap`); reproduced in an isolated `--filter gap` run, so not suite flakiness. |

`gap2` remains a 92 vs 93 line output difference.

**Persistent known failures (not new this wave, listed for the backlog):**

* `beamlin`: the TRIAGE4 pass→fail regression is still present; B32 expanded
  stress `sxx` 0.178 %, `sxy` 0.296 % over the block maximum.
* `damage1`, `damage2`: `DUCT` values differ (onset row `0` vs `1`,
  `2` vs `1`); accumulation/output is wired but the underlying beam field
  differs.
* `membrane1`, `membrane3`: expanded source-mesh `DISP` ~zero vs reference.
* `membrane2`, `truss2`: now compare but remain far outside tolerance.
* `shell3`: expanded FRD hand-off landed (SOLVER7 §4), but the composite-layer
  stress recovery still leaves 18.49 % in the FRD stress block (plus 3.9 % in
  the displacement block).

## 4. Remaining FAIL groups (205)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channel2`, `channel2a`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling (`pipempc1` 7.46 %, `pipempc2/3` ~0.28 %),
channel temperatures (`channel2` 41.9 %), CFD outlet/turbulence blocks and
the stale `slant` temperature reference.  Owner: **`ccx-solver` (`fluid.rs`),
`ccx-fluid`, `ccx-cfd`**.  Evidence: `../src/initialnet.f`,
`networkforc.f`, `networkstiff.f`, `gaspipe.f`, `compfluidfem.c`,
`e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (19)

`anipla`, `anipla2`–`anipla4`, `beamcr`, `beamcr3`, `beampik`, `beampiso`,
`beampkin`, `beamnh`, `beampic`, `beampo2`–`beampo6`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` line count (`anipla` 658 vs 657; `anipla2`–`4` 98 vs 202),
orthotropic return mapping (`beampo2/3` 81.9 %, `beampo6` 39.1 %), creep
output (`beamcr` 1.98× lines), initial plastic strain and anisotropic stress
recovery.  Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**.
Evidence: `../src/incplas.f`, `ortho_plas.f`, `elastoplastic.f`,
`calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics and output (25)

`contactenergy`, `cubef2f3`, `cubes`, `cubesmortar`, `cubesmortar2`,
`cubespring`, `fricloop`, `friction1`, `friction3`, `hueeber1`–`4`
(+ `_mortar`), `plate`, `punch1`, `punch2`, `ring1`, `ring2`,
`scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: `friction1/3` produce no `.dat` block (0 vs 62/60 lines) despite the
dense tangent; `fricloop` size; mortar `CONTACT` FRD block; punch
displacements (19.9 % / 41.0 %); `hueeber*` 2.9–49.6 %; CAX contact output.
Owner: **`ccx-solver` (`contact.rs`), `ccx-contact`, `ccx-io`**.  Evidence:
`../src/gencontelem_*.f`, `springforc_f2f.f`, `printoutcontact.f`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacements (`shell2` 71.6 %, `shellbeam` 25.2 %,
`shell3` 3.9 %, `shell7rot*` ~0.12–9.8 %) and composite-layer FRD stress
(`shell3` 18.49 %).  Owner: **`ccx-shell` / `ccx-fem` / `ccx-io`**.
Evidence: `../src/norshell*.f`, `shellsections.f`, `extrapolateshell.f`,
`gen3dfrom2d.f`.

### F5 — Beam B31/B32, sections and moment mapping (19)

`b31`, `b31nodthi`, `beamcom`, `beamlin`, `beammix`, `beamnlt`, `beampt`,
`beamtor`, `beamptrans`, `beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`,
`section`, `simplebeam`, `simplebeampipe1`, `simplebeampipe5`.

Cause: B32/C3D20 stress recovery (`beamlin`), C3D8I lateral stress
(`b31`/`b31nodthi` 0.30 %, nodal thickness mean 3.97 %), expanded C3D20
beam stiffness (`rot1` 12.2 %, `rot2` 0.82 %, `rot3` 9.59 %), and section
output.  Owner: **`ccx-beam`**, **`ccx-solver` (`expand_integration.rs`)**,
**`ccx-io`**.  Evidence: `../src/gen3dfrom1d.f`, `gen3dforc.f`,
`beamsections.f`, `printoutelem.f`.

### F6 — Dynamics: increments, energies and velocities (13)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `dyncubeexp`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks, increment/output schedules, equation removal
and explicit response (`beamexpdy1` 1.60 %).  Owner: **`ccx-solver`
(`dynamic.rs`) / `ccx-dynamics` / `ccx-io`**.  Evidence: `../src/dyna.c`,
`nonlingeo.c`, `dashpot*.f`, `checkinclength.c`.

### F7 — Sensitivity / optimisation output (11)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`.

Cause: `DFDNFIL`/filter and response tables, principal-stress convention,
feasible-direction tables, strain-energy derivatives.  Owner:
**`ccx-solver` (`sensitivity.rs`) / `ccx-opt`**.  Evidence:
`../src/designvariabless.f`, `designresponses.f`, `objective_*.f`,
`frd_sen.c`, `filterbackwardmain.c`, `feasibledirection.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment (`coupling7` zero vs 3896, `cyl` 45 %,
`coupling10` 16.7 %, `coupling3` 3.5 %, `beamp3` 12.5 %).  Owner:
**`ccx-io` (`section.rs`) + `ccx-solver`**.  Evidence:
`../src/sectionprints.f`, `printoutface.f`, `couplings.f`.

### F9 — Frequency / modal / SSSD (7)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`.

Cause: C3D20R mass quadrature (0.378 %), complex modes/modal damping
(0.245–6.65 %), expanded B32R eigenfrequencies, missing SSSD tables.
Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam` / `ccx-io`**.
Evidence: `../src/arpack.c`, `complexfreq.c`, `steadystate.c`.

### F10 — Heat transfer (11)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamhtfcnu`, `dam`, `oneel20fi2`, `oneel20fi3`, `oneel20rs`,
`thermomech2`.

Cause: radiation/transient stepping, film/NDTEMP fields, capacity quadrature
(`oneel20fi2` 1.88 %), thermo-mechanical output.  Owner:
**`ccx-solver` (`heat.rs`) / `ccx-thermal`**.  Evidence:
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

Cause: surface pre-tension force/stress, cyclic/transform coupling output.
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
Evidence: `../src/modelchanges.f`, `equations.f`, `bounadd.f`, `cload.f`,
`bodyforce.f`.

### F15 — NLGEOM solids / contact patches (8)

`beamcontact`, `beammr`, `beammrco`, `beammrlin`, `beamnlptp`,
`beamstraight`, `dist`, `scheibe`.

Cause: total-Lagrangian/contact convergence and output counts
(`beammr*` 100 % zero displacement, `scheibe` 98.6 % line count).  Owner:
**`ccx-solver` (`nonlinear.rs`) / `ccx-contact`**.  Evidence:
`../src/nonlingeo.c`, `calcresidual.c`, `results.c`, `gencontelem_*.f`.

### F16 — 1-D/2-D expansion and output layout (24)

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp2`,
`beamp_huge_expansion`, `beamperror`, `beamplane`, `beamprb`, `beamrb`,
`beamrb2`, `beamt`, `beamuamp`, `mass3`, `oneeltruss`, `planestress4`,
`rot4`, `segment1`, `segment2`, `segmentsmooth`, `segmentsmooth2`,
`segmentsmooth3`, `segmentunsmooth`, `zerocoeff`.

Cause: `.dat`/`.frd` line counts/component layout (expanded connectivity,
section-point rows, `ERROR` estimates) and small numerical residuals.  Owner:
**`ccx-io` / `ccx-expand`**.  Evidence: `../src/frd.c`, `noelfiles.f`,
`extrapolate*.f`, `gen3d*.f`, `printoutelem.f`.

### F17 — Expanded membranes/truss, user material, damage and gap output (9)

* `membrane1`, `membrane2`, `membrane3`: source-mesh `DISP` ~zero and
  expanded result recovery/FRD hand-off incomplete.  Owner: `ccx-solver`
  (`expand_integration.rs`) / `ccx-io`.
* `truss2`: expanded truss runs but the NLGEOM stress block is 96 % off.
  Owner: `ccx-solver` (`nonlinear.rs`) / `ccx-expand`.
* `acou5`, `leifer2`: embedded user materials run; `acou5` STRESS block is
  zero vs reference, `leifer2` DISP is 0.37 % high.  Owner:
  `ccx-material`/`ccx-materials-advanced` + `ccx-solver`.
* `damage1`, `damage2`: `DUCT` values differ.  Owner: `ccx-solver`
  (`nonlinear.rs`) / `ccx-io`.
* `gap2`: 92 vs 93 lines.  Owner: `ccx-io`/`ccx-solver`.

## 5. Remaining Unsupported groups (174)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 35 | fluid-section law without implementation (rotating gas pipe, preswirl, branch/restrictor/labyrinth/characteristic/vortex/pump/U1/UP1/…, `PIPE MANNING FLEXIBLE`) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 33 | dynamics with geometric nonlinearity / contact / material nonlinearity | `ccx-solver` (`dynamic.rs`) |
| 10 | external or unported `*USER MATERIAL` (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`, `SINGLE_CRYSTAL[_CREEP]`) | `ccx-material` / `ccx-solver` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*RESTART, READ` (needs the companion `.rsta`) | harness / `ccx-restart` |
| 4 | `*MATRIX ASSEMBLE` (needs external `.stiff/.mass`) | `ccx-cli` / `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 | nonlinear element on the equivalent fallback (`contact11` B32R, `load1` S8) | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 2 each | `*CHANGE PLASTIC`, `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, `*TIE MULTISTAGE`, Mohr–Coulomb, user initial conditions | various |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

Embedded `*USER MATERIAL` no longer appears in Unsupported; the remaining 10
are external/unported names, with the `umat_main.f` wording in the reason.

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
| 3 | embedded user material runtime | `acouquad` (singular tangent), `concretebeam` (S8R expanded singularity), `largerot7` (non-convergence) |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 | `gap` non-finite Newton | `gap` (new pass→error regression) |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

Improvements: `membrane2` and `truss2` moved from `ERROR` to `FAIL` (they now
compare).  New errors are the three embedded user-material decks above plus
the `gap` regression.

**Missing reference (39).**  `beam8f`, `beamdy1`–`beamdy19` and `*bm`/`*dd`
variants, `beamdynamic2`, `beamf2`, `beamfsh1`, `beamfstrucdamp`,
`beamptied7`, `dashpot1`–`dashpot3`, `dloadlin20f`, `dloadlinIf`, `mass2`,
`shellf`, `shellf2`, `simplebeampipe3`, `spring3`–`spring5`.  Reference-set
maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 29 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — no warnings from this
  crate (only the pre-existing workspace-manifest unused-dependency list).
* `gap` was re-run alone (`--filter gap`) and reproduces the non-finite
  Newton error; it is deterministic, not a parallel-run artifact.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite6` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid network/CFD: network-MPC coupling, channel energy, free outlet, remaining laws | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 16 FAIL + 9 ERROR + 35 Unsupported |
| 2 | 1-D/2-D expansion: membrane/truss source recovery, B32 `beamlin`, composite `shell3` FRD | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 24 + 9 FAIL + regression |
| 3 | Contact: `gap` non-finite tangent, friction output, mortar `CONTACT`, punch | `ccx-solver` (`nonlinear.rs`, `contact.rs`), `ccx-contact`, `ccx-io` | 25 FAIL + 1 ERROR |
| 4 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 2 user-material FAIL + 10 Unsupported |
| 5 | Beam B31/B32/S8R and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 19 + 12 FAIL + 2 Unsupported |
| 6 | Dynamics increments, energies, explicit velocities | `ccx-solver` (`dynamic.rs`), `ccx-io` | 13 FAIL + 33 Unsupported + timeouts |
| 7 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 8 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 7 FAIL + 10 Unsupported |
| 9 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 10 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 11 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 12 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 13 | Step/load/equation semantics | `ccx-input`, `ccx-solver` | 11 FAIL |
| 14 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL + 4 Unsupported |
| 15 | Performance: 16 decks hit 1200 s | `ccx-solver`, `ccx-cyclic` | 16 ERROR |
| 16 | Damage `DUCT`, `gap2` and `acou5` output | `ccx-solver` (`nonlinear.rs`), `ccx-io` | 4 FAIL |
| 17 | Remaining external/crystal user materials, user elements, `*MODEL CHANGE`, coupled, Green, EM, restart staging | various | ~60 Unsupported |

## 9. Notes for the next wave

* Embedded `*USER MATERIAL` now follows the material name exactly; keep the
  prefix list in `ccx-regression/src/suite.rs` in sync with
  `ccx-materials-advanced/src/user_material.rs` if new `umat_*` models land.
* `gap` is the only new pass→error regression and is deterministic.  The
  next contact item should bisect the wave-6/7 gap tangent changes
  (`sparse factorisation + diagonal shift` vs non-finite Newton).
* `beamlin`, `damage1/2`, `membrane1/3` and `shell3` remain the visible
  expansion/output residuals; only `beamlin` was a pass at some point.
* No tolerance was changed and no file was written into `../test`.
