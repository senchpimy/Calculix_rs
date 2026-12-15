# CalculiX Rust port — regression triage (wave 5)

Suite: 642 decks in `../test` (643 `*.inp` minus the generated `*.rfn.inp`,
exactly like `../test/compare`).

Binary: `rust/target/debug/ccx-rs` built from the current tree.
Harness: `rust/crates/ccx-regression`, 8 jobs, 1200 s per case:

```text
cargo build -p ccx-cli
cargo run -p ccx-regression -- --test-dir ../test \
  --binary target/debug/ccx-rs --work-dir /tmp/opencode/ccx-suite5 \
  --jobs 8 --timeout 1200 --report reports/suite.md --json reports/suite.json
```

Reports: `rust/reports/suite.md` and `rust/reports/suite.json`.
Comparison criteria are the unchanged `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks).
**No tolerance was relaxed.**

## 1. Totals and progress vs TRIAGE4

`suite.json` folds missing references into its top-level `errors` count.  The
table separates the two, as TRIAGE4 did.

| status | TRIAGE4 | TRIAGE5 | delta |
|--------|--------:|--------:|------:|
| pass | 128 | **140** | **+12** |
| fail | 203 | **201** | −2 |
| unsupported | 192 | **184** | **−8** |
| error (real solver/harness errors) | 80 | **78** | −2 |
| missing reference | 39 | **39** | 0 |
| **total** | **642** | **642** | — |

`reports/suite.json` therefore reports `passed: 140`, `failed: 201`,
`unsupported: 184`, `errors: 117` (78 real errors + 39 missing references).

The number of decks with a real numerical comparison rose from 331
(`128 + 203`) to **341** (`140 + 201`).  Thirteen decks newly pass and one
pass regresses (`beamlin`), hence the net +12.  Five decks moved from
`Unsupported` to a real comparison (all fail), one from `Unsupported` to
`pass` (`gap`), and four former errors now compare (`beamcr`, `beamcr3`,
`beamp_huge_expansion`, `ring2`).  Two former `Unsupported` decks now report
runtime errors (`membrane2`, `truss2`).

## 2. Classifier updates

`crates/ccx-regression/src/{features,suite}.rs` now follow the code that
actually runs:

* **1-D/2-D expansion of trusses, membranes and mixed axisymmetric models**
  (`EXPAND_INTEGRATION` §7–§9).  `expansion_applies` no longer rejects
  `Truss`/`Membrane`/`Axisymmetric`; it reproduces the two deliberate
  fallbacks of `ccx-solver::expand_integration`:
  * a **pure CAX** model keeps the exact axisymmetric element,
  * a **pure B31/B31R** model keeps the equivalent beam (no `C3D8IB`).
* **`*DAMAGE INITIATION` is now runnable.**  `ccx-solver::nonlinear`
  evaluates Rice-Tracey / Johnson-Cook accumulation (`calcdamage.f`), writes
  `DUCT` and switches elements off.  `*DAMAGE EVOLUTION` still has no reader
  and stays `Unsupported`.
* **`*GAP` is now runnable.**  The `GAPUNI` runtime of
  `ccx-solver::nonlinear` is active (`SOLVER6_VISCO_DAMAGE_GAP`); `gap`
  passes and `gap2` compares.
* **Mortar / exponential contact** are already accepted: no text/模型 block
  remains.  `CONTACT_BACKLOG7` makes `contact1` and `contact4_mortar` pass.
* **Channels / gas-pipe** branches remain runnable exactly as
  `ccx-solver::fluid::element_law` accepts them; the unsupported laws keep
  precise reasons (rotating gas pipe, preswirl, branch/restrictor/labyrinth/
  pump/characteristic/vortex, etc.).
* **`*USER MATERIAL` stays `Unsupported`.**  `ccx-materials-advanced` has
  embedded `umat_*` models, but `ccx-solver::nonlinear::point_model` still
  rejects every `*USER MATERIAL` and requires an external subroutine; the
  classifier reason now states that distinction explicitly.
* GPU is irrelevant to this suite (CPU is the reference path).

New/updated classifier tests: truss/membrane/mixed-axisym expansion, pure
CAX/B31 fallbacks, damage-initiation acceptance, and `*DAMAGE EVOLUTION`
still blocked.

## 3. New passes and regressions

**New passes vs TRIAGE4 (13).**

| cause | decks |
|---|---|
| mortar / `*ADJUST` contact (`CONTACT_BACKLOG7`) | `contact1`, `contact4_mortar` |
| CFD temperature/outlet stabilisation (`CFD_WAVE11`) | `cou2d` |
| `GAPUNI` runtime (`SOLVER6`) | `gap` |
| expansion / expanded results (`EXPAND_INTEGRATION` §7–§9) | `axiplane`, `truss`, `simplebeampipe4`, `boxprofile2`, `beamnld`, `beamwrite`, `beamwrite2`, `planestrain`, `planestrain2` |

`planestrain`/`planestrain2` are the FRD `FORC`/output path on the expanded
plane models; `beamnld`/`beamwrite*` are beam output/increment line counts
that now match the reference.

**Regressions (pass → fail): 1.**

| deck | symptom | likely owner |
|---|---|---|
| `beamlin` | B32 expanded stress block: line 26 `sxx 49.25984` vs `48.88758` (0.178 %); `sxy` zero vs `−0.6204262` (0.296 % over block max) | `ccx-solver` (`expand_integration.rs`, B32/C3D20 result recovery) / `ccx-beam` |

`beamlin` passed in TRIAGE4 and now misses by a small margin after the recent
B32 expanded result work.  No other pass was lost.

**`golden_beampiso_plastic_nlgeom`:** the current tree is **green**: the full
`cargo test -p ccx-cli --test golden` run passes **28/28** (51.2 s), including
`golden_beampiso_plastic_nlgeom`.  Recent reports had recorded this golden as
failing while `ccx-material`/`nonlinear` were being edited; that is no longer
reproducible here, so it is **not** counted as a regression.  The suite deck
`beampiso` still fails its 1.3 % displacement comparison, which is unrelated
to the golden exit-status check.

New `Unsupported → Fail`: `damage1`, `damage2` (DUCT values/displacements),
`gap2` (92 vs 93 output lines), `membrane1`, `membrane3` (source-mesh
displacements zero vs reference after expansion).  New `Unsupported → Error`:
`membrane2` (M3D3 singular after expansion) and `truss2` (NLGEOM singular
tangent after expansion).  Neither was a pass before.

## 4. Remaining FAIL groups (201)

### F1 — Fluid network / CFD (16)

`artery1`, `artery3`–`artery5`, `channel2`, `channel2a`, `coucyl`,
`coucylcent`, `coucylcent2`, `couseg`, `gaspres`, `pipempc1`–`pipempc3`,
`poi2dturb`, `slant`.

Cause: network-MPC coupling (`pipempc1` 7.46 %, `pipempc2/3` ~0.28 %),
channel temperatures (`channel2` 41.9 %), CFD outlet/turbulence blocks
(`coucylcent` 1.8 %, `poi2dturb` 0.19 %), and the stale `slant` temperature
reference (`CFD_WAVE11` §4; velocity already matches).  Owner:
**`ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd`**.  Evidence:
`../src/initialnet.f`, `networkforc.f`, `networkstiff.f`, `gaspipe.f`,
`compfluidfem.c`, `e_c3d_v1rhs.f`.

### F2 — Material return mapping / orthotropic plasticity / creep (19)

`anipla`, `anipla2`–`anipla4`, `beamcr`, `beamcr3`, `beampik`, `beampiso`,
`beampkin`, `beamnh`, `beampic`, `beampo2`–`beampo6`, `inistrain2`,
`tensor_elastic_full`, `tensor_elastic_rotated`.

Cause: `*VISCO` output/increment counts (`anipla2`–`4`: 98 vs 202 lines,
`anipla` now 658 vs 657), orthotropic return mapping (`beampo2/3` 81.9 %,
`beampo6` 39.1 %), creep output (`beamcr` 1.98× lines, `beamcr3` 16.9 %),
initial plastic strain and anisotropic stress recovery (`tensor_elastic_*`
zero vs 2592).  Owner: **`ccx-material` + `ccx-solver` (`nonlinear.rs`)**,
with `ccx-input` for the `*VISCO` time line.  Evidence: `../src/incplas.f`,
`ortho_plas.f`, `elastoplastic.f`, `calcmechstrain.f`, `incplas_lin.f`.

### F3 — Contact numerics and output (25)

`contactenergy`, `cubef2f3`, `cubes`, `cubesmortar`, `cubesmortar2`,
`cubespring`, `fricloop`, `friction1`, `friction3`, `hueeber1`–`4`
(+ `_mortar`), `plate`, `punch1`, `punch2`, `ring1`, `ring2`,
`scheibe2f2f`, `scheibe2n2f`, `testmortar`.

Cause: friction active-set/output (`friction1/3` empty block, `fricloop`
size), mortar `CONTACT` FRD block (19/1 lines, `cubesmortar*`), punch
displacement (`punch1` 19.9 %, `punch2` 41.0 %; see `CONTACT_BACKLOG7` §3),
`hueeber*` 2.9–49.6 %, and CAX contact output (`ring1`, `ring2`).  Owner:
**`ccx-solver` (`contact.rs`), `ccx-contact`, `ccx-io`**.  Evidence:
`../src/gencontelem_*.f`, `springforc_f2f.f`, `printoutcontact.f`, `frd.c`.

### F4 — Shell S8R/S8 kinematics and output (12)

`edgeload`, `shell1`, `shell2`, `shell3`, `shell4`, `shell5`, `shell7`,
`shell7rot`, `shell7rot2`, `shellnor`, `shellbeam`, `solidshell2`.

Cause: expanded shell displacement residuals (`shell2` 71.6 %,
`shellbeam` 25.2 %, `shell3` 3.9 %, `shell7rot*` ~0.12–9.8 %), layer/FRD
output (`shell3` composite patch, `shell4` line count).  Owner:
**`ccx-shell` / `ccx-fem` / `ccx-io`**.  Evidence:
`../src/norshell*.f`, `shellsections.f`, `extrapolateshell.f`,
`gen3dfrom2d.f`.

### F5 — Beam B31/B32, sections and transform output (19)

`b31`, `b31nodthi`, `beamcom`, `beamlin`, `beammix`, `beamnlt`, `beampt`,
`beamtor`, `beamptrans`, `beamt3`, `beamt4`, `beammpc`, `rot1`–`rot3`,
`section`, `simplebeam`, `simplebeampipe1`, `simplebeampipe5`.

Cause: through-section 3-D stress/shear modes (`b31` 0.30 %,
`simplebeampipe5` 10.0 %), B32/C3D20 result recovery (`beamlin` regression
0.18–0.30 %), B32/B32R stiffness (`rot1`–`rot3` 0.54–0.83 %), and beam
section/output rows.  Owner: **`ccx-beam`**, **`ccx-solver`
(`expand_integration.rs`)**, **`ccx-io`**.  Evidence:
`../src/gen3dfrom1d.f`, `beammpc.f`, `beamsections.f`,
`beamgeneralsections.f`, `printoutelem.f`, `extrapolate*.f`.

### F6 — Dynamics: increments, energies and velocities (13)

`beamdynamic`, `beamdelay`, `beamexpdy1`, `beamimpdy1`,
`beamimpdy1nodirect`, `beamimpdy2`, `dyncubeexp`, `equrem1`–`equrem4`,
`press_expl_c3d8i`, `zerovel`.

Cause: `ENER`/`VELO` blocks (`dyncubeexp` all-zero velocity, `zerovel`
0.38 %, energies 14.6–21.7 %), increment/output schedules
(`beamdynamic` 36 % line count), equation removal (`equrem*`), and explicit
response (`beamexpdy1` 1.60 %).  Owner: **`ccx-solver` (`dynamic.rs`) /
`ccx-dynamics` / `ccx-io`**.  Evidence: `../src/dyna.c`,
`nonlingeo.c`, `dashpot*.f`, `checkinclength.c`.

### F7 — Sensitivity / optimisation output (11)

`beam_sens_ps13`, `beam_sens_stress_coord1` (+`_explicit`/`_implicit`),
`beam_sens_stress_coord2`, `opt1`, `opt3`, `planestress3dsens`, `sens3d`,
`sensitivity_V`, `sensitivity_VI`.

Cause: `DFDNFIL`/filter and response tables (964 vs 604 lines),
principal-stress convention (2.25 %), feasible-direction tables (12 vs 36
lines), and strain-energy derivatives (0.33–50 %).  Owner:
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
(0.245–6.65 %), expanded B32R eigenfrequencies (`boxprofile` 0.17–0.83 %,
`uprofile` 0.23–0.25 %), missing SSSD tables (`beamf4` 65 vs 3 lines).
Owner: **`ccx-solver` (`frequency.rs`) / `ccx-beam` / `ccx-io`**.
Evidence: `../src/arpack.c`, `complexfreq.c`, `steadystate.c`.

### F10 — Heat transfer (11)

`axrad`, `beamhtcr`, `beamhtcr2`, `beamhtfcaero`, `beamhtfcaerothne`,
`beamhtfcnu`, `dam`, `oneel20fi2`, `oneel20fi3`, `oneel20rs`,
`thermomech2`.

Cause: radiation HFL and transient stepping (`axrad` 0.115 % over 1029
points; `beamhtcr/2` 50–100 % line-count offset), film/NDTEMP fields
(0/20), capacity quadrature (`oneel20fi2` 1.88 %), thermo-mechanical output.
Owner: **`ccx-solver` (`heat.rs`) / `ccx-thermal`**.  Evidence:
`../src/heattransfers.f`, `e_c3d_rhs_th.f`, `radiate.f`, `film.f`.

### F11 — Submodel interpolation (8)

`beamf3submodel`, `beamfsubmodel`, `submodel_2d3d`,
`submodel_2d3d_thermal`, `submodelbeamp`, `submodeltwobeam`,
`submodeltwobeamnlgeom`, `submodeltwobeamtemp`.

Cause: FRD boundary/temperature interpolation (92.9 % temperature,
80 % NDTEMP) and NLGEOM submodel stepping (0.62–3.8 %).  Owner:
**`ccx-solver` (`submodel.rs`) / `ccx-submodel`**.  Evidence:
`../src/init_submodel.f`, `interpolsubmodel.f`.

### F12 — Pre-tension / cyclic-transform coupling (5)

`pret1`, `pret4`, `coupling13`, `coupling14`, `segmentlintemp`.

Cause: surface pre-tension stress/force (`pret4` zero force vs −10),
cyclic/transform coupling (`coupling13/14` ~2 %, `segmentlintemp` 17 %).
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

Cause: multi-step `OP=NEW`/boundary inheritance and output counts,
centrifugal body loads, `dloadlinI` 1.26 M vs 140 lines, equation removal,
hinge MPC.  Owner: **`ccx-input` / `ccx-solver`**.  Evidence:
`../src/modelchanges.f`, `equations.f`, `bounadd.f`, `cload.f`,
`bodyforce.f`.

### F15 — NLGEOM solids / contact patches (8)

`beamcontact`, `beammr`, `beammrco`, `beammrlin`, `beamnlptp`,
`beamstraight`, `dist`, `scheibe`.

Cause: total-Lagrangian/contact convergence (`beammr*` 100 % zero
displacement, `scheibe` 98.6 % line count, `beamnlptp` 75 % line count),
increment/output counts.  Owner: **`ccx-solver` (`nonlinear.rs`) /
`ccx-contact`**.  Evidence: `../src/nonlingeo.c`, `calcresidual.c`,
`results.c`, `gencontelem_*.f`.

### F16 — 1-D/2-D expansion and output layout (24)

`ax6`, `axial`, `beam10psmooth`, `beam20t`, `beamp2`,
`beamp_huge_expansion`, `beamperror`, `beamplane`, `beamprb`, `beamrb`,
`beamrb2`, `beamt`, `beamuamp`, `mass3`, `oneeltruss`, `planestress4`,
`rot4`, `segment1`, `segment2`, `segmentsmooth`, `segmentsmooth2`,
`segmentsmooth3`, `segmentunsmooth`, `zerocoeff`.

Cause: `.dat`/`.frd` block line counts and component layout (expanded
connectivity, section-point rows, `ERROR` estimates, beam print points) and
small numerical residuals (`segmentunsmooth` 32 %, `zerocoeff` 0.34 %,
`planestress4` 0.24 %).  Owner: **`ccx-io` / `ccx-expand`**.  Evidence:
`../src/frd.c`, `noelfiles.f`, `extrapolate*.f`, `gen3d*.f`,
`printoutelem.f`.

### F17 — Expanded membranes (2) and damage output (2) / gap output (1)

* `membrane1`, `membrane3`: expanded membrane runs but the source-mesh
  `DISP` block is zero/short (`0` vs `2.66e-5` and `−5.3e-3`, ~100 %);
  the expanded result recovery/FRD hand-off is incomplete.  Owner:
  **`ccx-solver` (`expand_integration.rs`) / `ccx-io`**.
* `damage1`, `damage2`: `DUCT` block values differ (ours `0` vs reference
  `1`, and `2` vs `1` on the onset row); accumulation/output is wired but
  the underlying beam displacement field differs.  Owner:
  **`ccx-solver` (`nonlinear.rs`) / `ccx-io`**.
* `gap2`: 92 vs 93 lines.  Owner: `ccx-io` (`GAP` output) /
  `ccx-solver` (`nonlinear.rs`).

## 5. Remaining Unsupported groups (184)

| count | feature classified unsupported | owner |
|------:|--------------------------------|-------|
| 35 | fluid-section law without implementation (rotating gas pipe 9, preswirl 4, branch/restrictor/labyrinth/characteristic/vortex/pump/U1/UP1/…, `PIPE MANNING FLEXIBLE`) | `ccx-solver` (`fluid.rs`) / `ccx-fluid` |
| 33 | dynamics with geometric nonlinearity / contact / material nonlinearity | `ccx-solver` (`dynamic.rs`) |
| 20 | `*USER MATERIAL` (embedded models exist in `ccx-materials-advanced` but the solver still requires an external subroutine) | `ccx-material` / `ccx-solver` |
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

`*DAMAGE INITIATION` and `*GAP` no longer appear here; `*DAMAGE EVOLUTION`
is the only damage card still blocked (no reader in this CalculiX tree).

## 6. ERROR decks (78 real + 39 missing references)

| count | cause | decks / owner |
|------:|-------|----------------|
| 16 | per-case timeout > 1200 s | `beamdy7`, `chanson1`, `metalforming`, `rotor`, `rotor3`, `segdyn`, `segment`, `segmentbeam`, `segmentbeam2`, `segmentface`, `segmentmass`, `segmentnum`, `segststate`, `sens_freq_disp_cyc_explicit/implicit`, `thread` (`ccx-solver`/`ccx-cyclic` performance) |
| 11 | singular static/reduced system | `beamhtfc`, `contact4bad`, `contact4tet(refine)`, `disk2`, `furnace`, `interface1`, `networkmpc2`, `pipe2`, `pret5`, `pret6` |
| 9 | fluid/CFD | `channelcbs` (`mu=0`), `channeljoint1/1a/2/3`, `coucylcentcomp`, `coucylcomp`, `cousegcomp` (temperature singular), `gaspipe8-cfd-pressure-split` (network Newton) |
| 7 | no `*ELASTIC` / invalid elastic tensor | `beamhf`, `beampl`, `opt1dp`, `tensor_ro_dry`, `tensor_ro_rotated`, `acou3`, `acou4` |
| 7 | cyclic symmetry / MPC conversion | `couseg2/3`, `fullseg`, `segmenttet`, `segmenttetsms`, `ringfcontact5`, `opt2` |
| 5 | singular tangent | `anipla_nl_st` (C3D8R hourglass), `cubef2f1/2`, `inistrain`, `rotor2` |
| 4 | nonlinear increment did not converge | `beampd`, `cycliccontact`, `bolt`, `beamp2rotate` |
| 4 | heat transfer | `axrad2` (negative film coefficient), `beamhtbo`, `beamth`, `tempdiscon` |
| 4 | expansion fallback then nonlinear unsupported | `section4`, `swing` (circular beam section thickness), `shell1lin`, `contact4badnl` |
| 3 | sensitivity without a preceding static step | `beam_sens_freq_coord1`, `sens_modalstress`, `transition` |
| 2 | frequency sensitivity not implemented | `beam_sens_freq_coord2/3` |
| 2 | pre-tension MPC surface normal | `pret2`, `pret7` |
| 2 | expanded membrane/truss numerical failure | `membrane2` (M3D3 singular), `truss2` (NLGEOM singular) |
| 1 each | body heat flux (`beamhtbf`), submodel FRD read (`submodelbeampdouble`) | — |

Improvements: `beamcr`, `beamcr3`, `beamp_huge_expansion` and `ring2` moved
from `ERROR` to `FAIL` (they now run and compare).  The 16 timeouts are two
fewer than TRIAGE4 (`beamcr`/`beamp_huge_expansion` now finish).

**Missing reference (39).**  `beam8f`, `beamdy1`–`beamdy19` and `*bm`/`*dd`
variants, `beamdynamic2`, `beamf2`, `beamfsh1`, `beamfstrucdamp`,
`beamptied7`, `dashpot1`–`dashpot3`, `dloadlin20f`, `dloadlinIf`, `mass2`,
`shellf`, `shellf2`, `simplebeampipe3`, `spring3`–`spring5`.  `../test`
has no `.frd.ref`; reference-set maintenance, not a solver defect.

## 7. Determinism and quality

* Two filtered runs (`--filter channel1`, same binary, separate work and
  report paths) produce **byte-identical** `suite.md` and `suite.json`
  (`cmp` clean).
* `cargo test -p ccx-regression` — **all green**: 28 lib, 10 discovery,
  6 report, 13 suite, 4 + 7 integration, 1 doctest.
* `cargo clippy --all-targets -p ccx-regression` — no warnings from this
  crate (only the pre-existing workspace-manifest unused-dependency list and
  one `ccx-solver` warning owned elsewhere).
* `cargo test -p ccx-cli --test golden` — **28/28 pass**, including
  `golden_beampiso_plastic_nlgeom`.
* No generated artifact remains under `rust/reports/tmp`; all cases ran in
  `/tmp/opencode/ccx-suite5` and `../test` was only read.

## 8. Re-prioritised backlog by impact

| # | action | crate | impact |
|---|--------|-------|-------:|
| 1 | Fluid network/CFD: network-MPC coupling, channel energy, free outlet, remaining laws | `ccx-solver` (`fluid.rs`), `ccx-fluid`, `ccx-cfd` | 16 FAIL + 9 ERROR + 35 Unsupported |
| 2 | 1-D/2-D expansion: source-mesh membrane/truss recovery, B32 `beamlin` stress, expanded FRD hand-off | `ccx-solver` (`expand_integration.rs`), `ccx-io`, `ccx-expand` | 24 FAIL + 2 FAIL + 2 ERROR + regression |
| 3 | Contact active set and output: friction, mortar `CONTACT`, punch | `ccx-solver` (`contact.rs`), `ccx-contact`, `ccx-io` | 25 FAIL + contact errors |
| 4 | Material return mapping / orthotropic plasticity / `*VISCO` output | `ccx-material`, `ccx-solver` (`nonlinear.rs`), `ccx-input` | 19 FAIL + 20 Unsupported |
| 5 | Beam B31/B32/S8R formulations and section output | `ccx-beam`, `ccx-shell`, `ccx-io` | 19 + 12 FAIL + 2 Unsupported |
| 6 | Dynamics increments, energies, explicit velocities | `ccx-solver` (`dynamic.rs`), `ccx-io` | 13 FAIL + 33 Unsupported + timeouts |
| 7 | Sensitivity FRD/filter, feasible directions, eigenfrequency sensitivity | `ccx-solver` (`sensitivity.rs`), `ccx-opt` | 11 FAIL + 6 Unsupported + 5 ERROR |
| 8 | Frequency/modal/SSSD and B32R mass | `ccx-solver` (`frequency.rs`), `ccx-beam` | 7 FAIL + 10 Unsupported |
| 9 | Heat transient/radiation/film | `ccx-solver` (`heat.rs`), `ccx-thermal` | 11 FAIL + 4 ERROR + 3 Unsupported |
| 10 | Section-print integrated forces | `ccx-io` (`section.rs`), `ccx-solver` | 5 FAIL |
| 11 | Submodel FRD interpolation | `ccx-solver` (`submodel.rs`), `ccx-submodel` | 8 FAIL + 1 ERROR |
| 12 | Pre-tension/cyclic coupling and MPC surface normals | `ccx-solver` (`mpc.rs`, `pretension.rs`) | 5 FAIL + 9 ERROR |
| 13 | Step/load/equation semantics (`OP=NEW`, centrifugal, equation removal) | `ccx-input`, `ccx-solver` | 11 FAIL |
| 14 | Substructure `.mtx` output | `ccx-cli`, `ccx-solver` (`substructure.rs`) | 2 FAIL + 4 Unsupported |
| 15 | Performance: 16 decks hit 1200 s | `ccx-solver`, `ccx-cyclic` | 16 ERROR |
| 16 | Damage `DUCT` output and `gap2` line count | `ccx-solver` (`nonlinear.rs`), `ccx-io` | 3 FAIL |
| 17 | Remaining user material/element, `*MODEL CHANGE`, coupled, Green, EM, restart staging, `USE REFINED MESH` | various | ~70 Unsupported |

## 9. Notes for the next wave

* The classifier now mirrors `expand_integration::unsupported_reason` for
  trusses/membranes/mixed axisym; keep the pure-CAX/pure-B31 fallbacks in
  sync if those integrations land.
* `beamlin` is the only pass regression and is a small B32 expanded-stress
  recovery difference; it is the first candidate for a quick bisect.
* The `golden_beampiso_plastic_nlgeom` failure recorded in the recent
  concurrent reports is not reproducible on the final tree: the full golden
  suite is green.
* No tolerance was changed and no generated file was written into `../test`.
