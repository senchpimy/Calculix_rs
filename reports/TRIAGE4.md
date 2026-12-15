# CalculiX Rust port — regression triage (wave 4)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the tree at the start of this
run.  Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite4 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE3

`suite.json` folds missing references into its top-level `errors` count.  The
table separates the two, as TRIAGE3 did.

| status | TRIAGE3 | TRIAGE4 | delta |
|--------|--------:|--------:|------:|
| pass | 96 | **128** | **+32** |
| fail | 210 | **203** | −7 |
| unsupported | 214 | **192** | **−22** |
| error (real solver/harness errors) | 84 | **80** | −4 |
| missing reference | 38 | **39** | +1 |
| **total** | **642** | **642** | — |

`reports/suite.json` therefore reports `passed: 128`, `failed: 203`,
`unsupported: 192`, `errors: 119` (80 real errors + 39 missing references).

The number of decks with a real numerical comparison rose from 306
(`96 + 210`) to **331** (`128 + 203`).  Of the 203 failures, 13 were
previously `Unsupported` and now execute and compare; there is no pass→fail
or pass→error regression (see §3).

## 2. Classifier updates

`crates/ccx-regression/src/{features,suite}.rs` now describe the code in
`ccx-solver`/`ccx-cli`:

* **Axisymmetric heat elements.**  `HEAT_ELEMENTS` now contains
  `CAX3/CAX4/CAX4R/CAX6/CAX8/CAX8R`, matching
  `ccx-solver::heat::is_thermal_element` after
  `BACKLOG_INTEGRATION_SOLVER5`.  `ax6ht` passes; `axrad` now compares and
  fails only on the HFL block; `axrad2` reaches the driver and reports the
  deck's negative film coefficient.
* **1-D/2-D expansion in nonlinear static steps.**  A new
  `expansion_applies` mirrors the eligibility rules of
  `ccx-solver::expand_integration`: static/frequency-only, at least one
  beam/shell/plane element, and no import `ccx-expand` cannot regenerate
  (axisymmetric/truss/membrane, `*TIE`, contact, `*TRANSFORM`, `*MPC`,
  `*COUPLING`, `*RIGID BODY`, `*EQUATION`, pretension, initial velocity).
  When it applies, the Newton driver receives solids, so a nonlinear beam or
  shell deck is no longer classified `Unsupported`.  Effect: 13 decks moved
  `Unsupported → Fail` (`anipla`, `beamcom`, `beammix`, `beamtor`, `rot3`,
  `section`, `shell1`, `shell2`, `shell5`, `shellbeam`, `shellnor`,
  `solidshell2`, `axrad`) and four now report runtime errors instead of being
  hidden as unsupported (`section4`, `swing`: circular beam section rejected
  by `ccx-expand`; `shell1lin`: expanded Newton did not converge;
  `contact4badnl`: expanded C3D10 Jacobian and S8 fallback).
* **Damage.**  `*DAMAGE INITIATION` is parsed by `ccx-input` but no
  `ccx-solver` driver evaluates the criterion or removes elements
  (`calcdamage.f` is not wired), so it stays `Unsupported` with an explicit
  reason.  `*DAMAGE EVOLUTION` has no reader in this CalculiX tree and also
  stays blocked.
* **Already runnable, now verified in the classifier:** `*NETWORK MPC,
  TYPE=QUADRATIC` (non-quadratic kinds stay unsupported), gas-pipe
  temperature/oil Fanno branches, orthotropic/anisotropic elasticity and
  plasticity, `*VISCO`/Norton creep, and
  `*PLASTIC, HARDENING=JOHNSON COOK`.  `*VISCO` itself is only a time-control
  card; `*CREEP, LAW=USER` and user hardening remain precise `Unsupported`.
* **GPU:** no `../test` deck depends on the optional GPU path; the CPU path is
  the reference and the classifier is unaffected.

New classifier tests: `cax_heat_elements_are_runnable`,
`expansion_makes_nonlinear_beams_runnable_unless_imported`; the discovery
thermal-element test now uses an `S8R` deck (CAX8R *is* a thermal element).

## 3. New passes and regressions

**New passes vs TRIAGE3 (32).**  No TRIAGE3 pass was lost.

| cause | decks |
|---|---|
| gas-pipe temperature/oil Fanno + network/CFD | `gaspipe-cfd-pressure`, `gaspipe-fanno10`, `gaspipe-fanno8-oil`, `gaspipe-fanno9`, `gaspipe1`, `gaspipe1-oil`, `gaspipe11`, `gaspipe12`, `gaspipe2`, `gaspipe3`, `gaspipe4`, `gaspipe5`, `gaspipe7`, `gaspipe8-cfd-massflow`, `gaspipe8-cfd-pressure`, `gaspipe8-oil`, `gaspipe9`, `small_pressure_gradient` |
| quadratic network MPC | `networkmpc` |
| plane-stress stiffness (TRIAGE3 regressions) | `planestress`, `planestress2`, `planestress3` |
| CAX heat + CFD `SVF`/incremental pressure | `ax6ht`, `couette5` |
| 1-D/2-D expansion / beam-shell integration | `beamlin`, `shell6`, `shell6rot2`, `simplebeampipe2` |
| section-print / coupling output | `coupling6`, `coupling9`, `coupling11`, `coupling12` |

**Regressions:** none (`pass → fail/error` count is 0).  `beamfsh1` moved
`Error → MissingReference`: it now runs and writes a `-5` FRD block but
`../test` has no `beamfsh1.frd.ref`.  That is a reference-set gap, not a
solver regression.

The 10 former errors that now compare numerically are
`anipla2`, `anipla3`, `anipla4`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamp3`, `shell4`, `submodel_2d3d`, `submodel_2d3d_thermal`,
`submodeltwobeamtemp`.

## 4. Remaining FAIL groups (203)

Every group is taken from the first deviating block in `suite.json` and the
produced files.

### F1 — Fluid network / CFD (17)

`artery1`, `artery3`–`artery5`, `channel2`, `channel2a`, `cou2d`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: remaining network-MPC coupling (`pipempc1` 7.46 % displacement;
`pipempc2/3` ~0.28 %), channel temperature fields (`channel2` 41.9 %),
CFD outlet mode (`cou2d` 0.18 %, `slant` 0.27 %, `coucylcent` 1.8 %), and
turbulence output (`poi2dturb` 0.19 %).  Owner: **`ccx-solver` (`fluid.rs`),
`ccx-fluid`, `ccx-cfd`**.  Evidence: `../src/initialnet.f`,
`networkforc.f`, `networkstiff.f`, `gaspipe.f`, `compfluidfem.c`,
`e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity (17)

`anipla`, `anipla2`–`anipla4`, `beampik`, `beampiso`, `beampkin`, `beamnh`,
`beampic`, `beampo2`–`beampo6`, `inistrain2`, `tensor_elastic_full`,
`tensor_elastic_rotated`.

Cause: increment/timing of `*VISCO` (`anipla2`–`4` have 98 instead of 202
output lines), orthotropic return-mapping displacements (`beampo2/3` 81.9 %,
`beampo6` 39.1 %), initial plastic strain (`inistrain2` 12.7 %), and
anisotropic stress recovery (`tensor_elastic_*` prints zero stress vs 2592).
Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**, with `ccx-input`
for the `*VISCO` time line.  Evidence: `../src/incplas.f`, `ortho_plas.f`,
`elastoplastic.f`, `calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics and output (26)

`contact1`, `contact4_mortar`, `contactenergy`, `cubef2f3`, `cubes`,
`cubesmortar`, `cubesmortar2`, `cubespring`, `fricloop`, `friction1`,
`friction3`, `hueeber1`–`hueeber4` (+ `_mortar`), `plate`, `punch1`,
`punch2`, `ring1`, `scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: friction active-set/output (`friction1/3` produce no block,
`fricloop` 100 vs 3001 lines), mortar quadrature (`contact4_mortar` 2.6 %),
normal contact displacements (`contact1` 77 %, `hueeber*` 2.9–49.6 %),
contact energy/line counts, and CAX contact output (`ring1`).  Owner:
**`ccx-solver` (`contact.rs`), `ccx-contact`, `ccx-io`**.  Evidence:
`../src/gencontelem_*.f`, `springforc_f2f.f`, `printoutcontact.f`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell/`S8R` displacement residuals (`shell2` 71.6 %,
`shellbeam` 25.2 %, `shell3` 3.9 %, `shell7rot` 9.8 %) and remaining
`.dat`/FRD block differences (`shell4` 30 vs 126 lines).  Owner:
**`ccx-shell` / `ccx-fem` / `ccx-io`**.  Evidence:
`../src/norshell*.f`, `shellsections.f`, `extrapolateshell.f`,
`gen3dfrom2d.f`.

### F5 — Beam B31/B32, sections and transform output (20)

`b31`, `b31nodthi`, `beamcom`, `beammix`, `beamnlt`, `beampt`, `beamtor`,
`beamptrans`, `beamt3`, `beamt4`, `beammpc`, `boxprofile2`, `rot1`–`rot3`,
`section`, `simplebeam`, `simplebeampipe1`, `simplebeampipe4`,
`simplebeampipe5`.

Cause: through-section 3-D stress/shear modes of the expanded brick
(`b31` 0.30 %, `simplebeampipe4` 9.0 %, `simplebeampipe5` 10.0 %),
B32/B32R versus expanded C3D20 stiffness (`rot1`–`rot3` 0.54–0.83 %),
brace/MPC geometric coupling (`beammpc` 0.12 %), and beam section output
rows (`boxprofile2`, `beamptrans`).  Owner: **`ccx-beam`**, **`ccx-io`**.
Evidence: `../src/gen3dfrom1d.f`, `beammpc.f`, `beamsections.f`,
`beamgeneralsections.f`, `printoutelem.f`, `extrapolate*.f`.

### F6 — Dynamics: increments, energies and velocities (15)

`beamdynamic`, `beamwrite`, `beamwrite2`, `beamdelay`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `beamexpdy1`, `dyncubeexp`, `zerovel`,
`equrem1`–`equrem4`, `press_expl_c3d8i`.

Cause: missing/extra `ENER` and `VELO` blocks (`dyncubeexp` velocity all
zero, `zerovel` 0.38 %, energies 14.6–21.7 %), increment schedules/output
line counts (`beamdynamic`, `beamwrite*`, 98 % extra lines), equation removal
(`equrem*`), and explicit response (`beamexpdy1` 1.60 %).  Owner:
**`ccx-solver` (`dynamic.rs`) / `ccx-dynamics` / `ccx-io`**.  Evidence:
`../src/dyna.c`, `nonlingeo.c`, `dashpot*.f`, `checkinclength.c`.

### F7 — Sensitivity / optimisation output (11)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`.

Cause: `DFDNFIL`/filter and response tables (stress-sensitivity decks 964 vs
604 lines), principal-stress convention (`beam_sens_ps13` 2.25 %),
feasible-direction tables (`opt1/3` 12 vs 36 lines), and strain-energy
derivatives (0.33–50 %).  Owner: **`ccx-solver` (`sensitivity.rs`) /
`ccx-opt`**.  Evidence: `../src/designvariabless.f`, `designresponses.f`,
`objective_*.f`, `frd_sen.c`, `filterbackwardmain.c`,
`feasibledirection.c`.

### F8 — Section print integrated forces (5)

`beamp3`, `coupling3`, `coupling7`, `coupling10`, `cyl`.

Cause: total surface force/moment (`coupling7` zero vs 3896, `cyl` 45 %,
`coupling10` 16.7 %, `coupling3` 3.5 %, `beamp3` 12.5 %).  Owner:
**`ccx-io` (`section.rs`) + `ccx-solver`**.  Evidence:
`../src/sectionprints.f`, `printoutface.f`, `couplings.f`.

### F9 — Frequency / modal / SSSD (7)

`beamf`, `beamf3`, `beamf4`, `beamfsms`, `beamdy20`, `boxprofile`,
`uprofile`.

Cause: C3D20R mass quadrature (0.378 % on `beamf`/`beamdy20`), complex
modes/modal damping (0.245–6.65 %), B32R eigenfrequencies (`boxprofile`
0.17 %, `uprofile` 0.24 %), and missing SSSD tables (`beamf4` 65 vs 3
lines).  Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam` /
`ccx-io`**.  Evidence: `../src/arpack.c`, `complexfreq.c`,
`steadystate.c`.

### F10 — Heat transfer (11)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamhtfcnu`, `dam`, `oneel20fi2`, `oneel20fi3`, `oneel20rs`,
`thermomech2`.

Cause: radiation HFL and transient stepping (`axrad` 0.115 % but 1029
points; `beamhtcr/2` 50–100 % line-count offset), film/NDTEMP fields
(`beamhtfcnu` 0/20), capacity quadrature (`oneel20fi2` 1.88 %), and
thermo-mechanical output counts.  Owner: **`ccx-solver` (`heat.rs`) /
`ccx-thermal`**.  Evidence: `../src/heattransfers.f`, `e_c3d_rhs_th.f`,
`radiate.f`, `film.f`.

### F11 — Submodel interpolation (8)

`beamf3submodel`, `beamfsubmodel`, `submodel_2d3d`,
`submodel_2d3d_thermal`, `submodelbeamp`, `submodeltwobeam`,
`submodeltwobeamnlgeom`, `submodeltwobeamtemp`.

Cause: FRD boundary/temperature interpolation (`submodel_2d3d_thermal`
92.9 % temperature, `submodeltwobeamtemp` 80 %) and NLGEOM submodel
stepping (0.62–3.8 %).  Owner: **`ccx-solver` (`submodel.rs`) /
`ccx-submodel`**.  Evidence: `../src/init_submodel.f`,
`interpolsubmodel.f`.

### F12 — Pre-tension / cyclic-transform coupling (5)

`pret1`, `pret4`, `coupling13`, `coupling14`, `segmentlintemp`.

Cause: surface pre-tension stress/force (`pret4` zero force vs −10),
cyclic/transform coupling DISP (`coupling13/14` ~2 %,
`segmentlintemp` 17 %).  Owner: **`ccx-solver` (`pretension.rs`,
`mpc.rs`) / `ccx-io`**.  Evidence: `../src/pretensionsections.f`,
`cyclicsymmetrymodels.f`, `generatecycmpcs.f`.

### F13 — Substructure generation (2)

`substructure`, `substructure2`: the `.mtx` output has 3 lines instead of
551/8001.  Owner: **`ccx-cli` / `ccx-solver` (`substructure.rs`)**.
Evidence: `../src/substructuregen.f`, `matrixassembles.f`.

### F14 — Step / load / equation semantics (11)

`achtel2`, `achtel9`, `achtel29`, `achtelcas`, `circ10dload`, `circ10p`,
`circ10pcent`, `circ10pnl`, `dloadlinI`, `disconnect`, `hinge`.

Cause: multi-step `OP=NEW`/boundary inheritance and output counts
(`achtel*` 174 vs 256 lines), centrifugal body loads (`circ10*`),
`dloadlinI` 1.26 M vs 140 lines, equation removal, and hinge MPC.  Owner:
**`ccx-input` / `ccx-solver`**.  Evidence: `../src/modelchanges.f`,
`equations.f`, `bounadd.f`, `cload.f`, `bodyforce.f`.

### F15 — NLGEOM solids / contact patches (9)

`beamcontact`, `beammr`, `beammrco`, `beammrlin`, `beamnld`, `beamnlptp`,
`beamstraight`, `dist`, `scheibe`.

Cause: total-Lagrangian/contact convergence and stress fields
(`beammr*` 100 % zero displacement, `scheibe` 98.6 % line-count,
`beamnld` 48.7× lines), and increment/output counts.  Owner:
**`ccx-solver` (`nonlinear.rs`) / `ccx-contact`**.  Evidence:
`../src/nonlingeo.c`, `calcresidual.c`, `results.c`,
`gencontelem_*.f`.

### F16 — 1-D/2-D expansion and output layout (27)

`ax6`, `axial`, `axiplane`, `beam10psmooth`, `beam20t`, `beamp2`,
`beamperror`, `beamplane`, `beamprb`, `beamrb`, `beamrb2`, `beamt`,
`beamuamp`, `mass3`, `oneeltruss`, `planestrain`, `planestrain2`,
`planestress4`, `rot4`, `segment1`, `segment2`, `segmentsmooth`,
`segmentsmooth2`, `segmentsmooth3`, `segmentunsmooth`, `truss`,
`zerocoeff`.

Cause: `.dat`/`.frd` block line counts and component layout (expanded
C3D8I/C3D20 connectivity, section-point rows, `ERROR` estimates, beam
integration-point × section-point order), plus small numerical residuals
(`segmentunsmooth` 32 %, `truss` 1.14 %, `planestress4` 0.24 %,
`zerocoeff` 0.34 %).  Owner: **`ccx-io` / `ccx-expand`**.  Evidence:
`../src/frd.c`, `noelfiles.f`, `extrapolate*.f`, `gen3d*.f`,
`beamgeneralsections.f`, `printoutelem.f`.

## 5. Remaining Unsupported groups (192)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 33 | dynamics with geometric nonlinearity / contact / material nonlinearity | `ccx-solver` (`dynamic.rs`) |
| 35 | fluid-section law without implementation (rotating gas pipe 9, preswirl 4, branch/restrictor/labyrinth/characteristic/vortex/pump/U1/UP1/…, `PIPE MANNING FLEXIBLE` in `artery2`) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 20 | user material `*USER MATERIAL` | `ccx-material` |
| 10 | frequency step with contact / thermal expansion / material nonlinearity | `ccx-solver` (`frequency.rs`) |
| 9 | `DCOUP3D` distributing-coupling elements | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` element/contact birth-death | `ccx-solver` |
| 9 | user elements `US3` (6) and `U1` (3) | `ccx-fem` |
| 6 | sensitivity for `TYPE=ORIENTATION` design variables | `ccx-solver` (`sensitivity.rs`) |
| 6 | beam/shell/truss/membrane in a nonlinear step that must stay on the equivalent path | `ccx-beam` / `ccx-shell` / `ccx-expand` |
| 5 | coupled temperature–displacement | `ccx-solver` / `ccx-thermal` |
| 5 | `*RESTART, READ` (needs the companion `.rsta`) | harness / `ccx-restart` |
| 4 | `*MATRIX ASSEMBLE` (needs external `.stiff/.mass`) | `ccx-cli` / `ccx-substructure` |
| 4 | Green-function analysis | `ccx-opt` |
| 3 | modal heat transfer | `ccx-solver` (`heat.rs`) |
| 3 | buckling | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` thermal contact | `ccx-thermal` / `ccx-contact` |
| 3 | electromagnetics | `ccx-em` |
| 2 each | `*CHANGE PLASTIC` (`anipla5`, `beampiso2`), `*CHANGE CONTACT TYPE`, `*CHANGE FRICTION`, damage initiation, `*GAP`, Mohr–Coulomb, `*TIE MULTISTAGE`, user initial conditions | various |
| 1 each | `*CHANGE SURFACE BEHAVIOR`, `*USE REFINED MESH`, Newton gravity, nonlinear spring, Ogden, random response, `*TEMPERATURE, FILE=`, `*CREEP, LAW=USER`, B32 heat (`wire`) | various |

The six "nonlinear equivalent path" decks are `contact11` (B32R),
`membrane1/2/3` (`M3D4/M3D3/M3D8`), `load1` (S8) and `truss2` (T3D3);
they carry an import/family that `ccx-expand` does not integrate, so the
classifier keeps the precise `Unsupported` reason instead of counting them
as solver failures.

## 6. ERROR decks (80 real + 39 missing references)

Real errors in `suite.json` (`status: error`):

| count | cause | decks / owner |
|------:|-------|----------------|
| 18 | per-case timeout > 1200 s | `beamcr`, `beamdy7`, `beamp_huge_expansion`, `chanson1`, `metalforming`, `rotor`, `rotor3`, `segdyn`, `segment`, `segmentbeam`, `segmentbeam2`, `segmentface`, `segmentmass`, `segmentnum`, `segststate`, `sens_freq_disp_cyc_explicit/implicit`, `thread` (`ccx-solver`/`ccx-cyclic` performance) |
| 11 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6` |
| 9 | fluid/CFD | `channelcbs` (mu=0), `channeljoint1/1a/2/3`, `coucylcentcomp`, `coucylcomp`, `cousegcomp` (temperature system singular), `gaspipe8-cfd-pressure-split` (network Newton) |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated` (`HY`/`RO`), `acou3`, `acou4` (zero orthotropic shear stiffness) |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 6 | singular tangent | `anipla_nl_st` (C3D8R hourglass), `cubef2f1/2`, `inistrain`, `ring2`, `rotor2` |
| 4 | nonlinear increment did not converge | `beamcr3`, `beampd`, `beamp2rotate`, `cycliccontact` |
| 4 | heat transfer | `axrad2` (negative film coefficient), `beamhtbo`, `beamth`, `tempdiscon` (singular heat matrix) |
| 4 | expansion fallback then nonlinear unsupported | `section4`, `swing` (circular beam section thickness), `shell1lin` (expanded Newton), `contact4badnl` (C3D10 Jacobian/S8 fallback) |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 1 each | degenerate contact master face (`bolt`), body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

Relative to TRIAGE3, 10 former errors now compare (`anipla2/3/4`,
`beamhtfcaero/thne`, `beamp3`, `shell4`, `submodel_2d3d`,
`submodel_2d3d_thermal`, `submodeltwobeamtemp`).  Seven decks that were
`Unsupported` became real errors because their feature is now wired:
`axrad2`, `beamcr`, `beamcr3`, `contact4badnl`, `section4`, `shell1lin`,
`swing`.  None was a pass before.

**Missing reference (39).**  `beam8f`, `beamdy1`–`beamdy19` and `*bm`/`*dd`
variants, `beamdynamic2`, `beamf2`, `beamfsh1` (new), `beamfstrucdamp`,
`beamptied7`, `dashpot1`–`dashpot3`, `dloadlin20f`, `dloadlinIf`, `mass2`,
`shellf`, `shellf2`, `simplebeampipe3`, `spring3`–`spring5`.  `../test`
has no `.frd.ref`; this is reference-set maintenance.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work dirs and
  reports) produced **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).  The harness has no wall-clock field.
* `cargo test -p ccx-regression` — **all green**: 26 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — no warnings from
  `ccx-regression`; only the pre-existing workspace-manifest unused
  dependency list and one `ccx-solver` `private_interfaces` warning owned by
  another crate.
* No generated artifact remains under `rust/reports/tmp`, and the harness
  only reads `../test` (all cases run in `/tmp/opencode/ccx-suite4`).

## 8. Re-prioritised backlog by impact

Impact = decks that can leave `Unsupported`/`ERROR` into a real comparison,
plus existing `FAIL` decks that can turn green.

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid network/CFD: network-MPC coupling, channel energy/temperature, free-outlet pressure, remaining laws | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 17 FAIL + 9 ERROR + 35 Unsupported |
| 2 | 1-D/2-D expansion and output layout: expanded connectivity, section-point rows, `ERROR` blocks, SSSD/increment footers | `ccx-io`, `ccx-expand` | 27 + 20 + 12 FAIL |
| 3 | Contact accuracy/active set and contact output | `ccx-solver` (`contact.rs`), `ccx-contact`, `ccx-io` | 26 FAIL + 2 ERROR + 11 dynamic Unsupported |
| 4 | Material return mapping / orthotropic plasticity / `*VISCO` timing | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 17 FAIL + 20 user + 2 damage Unsupported |
| 5 | Beam/shell B31/B32/S8R formulations and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 20 + 12 FAIL + 6 nonlinear Unsupported |
| 6 | Dynamics increments, energies, explicit velocities | `ccx-solver` (`dynamic.rs`), `ccx-io` | 15 FAIL + 33 Unsupported + timeouts |
| 7 | Sensitivity FRD/filter output, feasible-direction tables, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 8 | Frequency/modal/SSSD output, C3D20R/B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 7 FAIL + 10 Unsupported |
| 9 | Heat transient/radiation/film and CAX heat | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 4 Unsupported |
| 10 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 11 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 12 | Cyclic/pretension coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 13 | Step/load/equation semantics (`OP=NEW`, centrifugal, equation removal) | `ccx-input`, `ccx-solver` | 11 FAIL |
| 14 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL + 4 Unsupported |
| 15 | Performance: cyclic/segment/submodel/frequency decks hitting 1200 s | `ccx-solver`, `ccx-cyclic` | 18 ERROR |
| 16 | Expansion of circular beam sections (`section4`, `swing`) | `ccx-expand` | 2 ERROR |
| 17 | Remaining user materials/elements, `*MODEL CHANGE`, coupled, Green, EM, restart staging, `USE REFINED MESH` | various | ~62 Unsupported |

## 9. Notes for the next wave

* The classifier is model-driven for element families, materials, ties,
  network MPCs and fluid sections, and text-driven only for cards
  `ccx-cli` recovers from the raw deck (`*CYCLIC SYMMETRY MODEL`,
  `*STEADY STATE DYNAMICS`, `*SUBMODEL`, `*REFINE MESH`,
  `*SUBSTRUCTURE`).
* The new `expansion_applies` must be kept in sync with
  `ccx-solver::expand_integration`.  If that crate gains truss/membrane/
  axisymmetric expansion or regenerates ties/contact/MPC, the classifier can
  release the corresponding nonlinear decks.
* `section4`/`swing` expose a real `ccx-expand` limitation (circular beam
  section rejected with "section thickness is not positive"); this is the
  first item if the expansion path is extended to nonlinear beams.
* No tolerance was changed and no pass regressed.
