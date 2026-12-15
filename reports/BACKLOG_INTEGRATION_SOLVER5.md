# Backlog integration 5 — dynamics, heat, CAX, `SVF` (`ccx-solver`, `ccx-cli`)

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
`ccx-model`, `ccx-input`, the element/IO/regression crates, `../src`,
`../test`, `../doc` and the workspace manifest were not modified.

Items addressed from `TRIAGE3.md` #6 (dynamics), #10 (heat), #11 (frequency,
partially) and the `CFD_WAVE8_SVF.md` plumbing request.  #9 (section print)
was investigated but not completed — see §5.

## 1. Files

* `ccx-solver/src/dynamic.rs`
  * `stable_explicit_increment_model` — element characteristic increment of
    `calcstabletimeincvol.f` (per-family `elemfac`, `hmin`, dilatational wave
    speed, `critom`, `safefac`), used for `*DYNAMIC,EXPLICIT` without `DIRECT`.
  * `stable_explicit_increment` now returns `Option`; a rigid reduced system
    keeps the one-increment fallback (`dyncubeexp`).
  * unit tests for both paths.
* `ccx-solver/src/heat.rs`
  * `HeatStepOptions::max_temperature_change` (`DELTMX`).
  * adaptive transient loop reproducing the reject/retry rule of
    `checkconvergence.c` (`dtheta *= deltmx/change * 0.85`, then `dd = 1.5`
    growth).
  * CAX3/4/4R/6/8/8R wired into `is_thermal_element`, `integration_rule` and
    edge labels (`P1..P4` instead of `S1..S6`).
  * axisymmetric `HFL` output expanded into the three circumferential Gauss
    stations of the ±1° wedge (`gen3dfrom2d.f`), in layer-major order, with the
    global `qx/qz` rotation of `ax6ht.dat.ref`.
  * `*PHYSICAL CONSTANTS` (`ABSOLUTE ZERO`, `STEFAN BOLTZMANN`) applied to the
    `ccx-heat` model: temperatures are shifted by `AZ_heat - AZ_deck` (exact
    for conduction/film) and emissivities are scaled by `sigma_deck/sigma_heat`.
  * tests for CAX element acceptance and the 3-layer flux ordering.
* `ccx-solver/src/fluid.rs`
  * `CfdResult::stress_points` mapped back to `StepResult::elements`
    (`IntegrationPointResult.stress`, source order `sxx,syy,szz,sxy,sxz,syz`),
    so `ccx-io` writes the `SVF` block.
* `ccx-solver/src/lib.rs`
  * `CfdSnapshot::stress_points`.
* `ccx-cli/src/main.rs`
  * raw-deck `DELTMX=` recovery into `HeatStepOptions`.
* this report.

## 2. Source mapping

* Explicit schedule: `../src/calcstabletimeincvol.f` lines 104-127, 160-215,
  340-475 (`elemfac`, `safefac=0.8/1.3`, `critom=0.98 sqrt(-aa cc)/aa`,
  `dt = critom hmin elemfac/(2c) safefac`).
* Explicit/hht integration: unchanged `nonlingeo.c`/`calcresidual.c` bodies.
* Heat adaptive stepping: `../src/checkconvergence.c:545-690`
  (`deltmx`, `da=0.85`, `dd=1.5`) and `checkinclength.c`.
* CAX thermal: `../src/e_c3d_th.f`, `gen3dfrom2d.f`, `resultstherm.f`.
* Physical constants: `../src/readphysicalconstants.f`, `physcon(1..2)`.
* `SVF`: `../src/printoutintfluidfem.f`, `calcstressheatfluxfem.f`.

## 3. Deck results (original `datcheck.pl`, 1e-3 of block max)

| deck | before | after |
|---|---|---|
| `cube2`, `dashpot5`, `dashpot6`, `zerovel`, `beamimpdy1`, `beamf4`, `beamp`, `capacitor` | pass | **pass** |
| `press_expl_c3d8i` | 0.98 % | 0.958 % (schedule/time now exactly the reference: inc 100 @ 8.739028e-8) |
| `beamexpdy1` | 1.67 % | 1.60 % (inc 681 and final time now match) |
| `couette5` | `SVF` block 100 % missing | **`SVF` 160 rows, first/last `sxy` match**; only the temperature block remains at 0.110 % |
| `ax6ht` | unsupported (`CAX6` rejected) | **pass** |
| `axrad` | unsupported (`CAX8` rejected) | runs; HFL block now structured like the reference, worst block 26.8 % (radiation transient, see §5) |
| `oneel20fi2` | 1.88 % | 1.88 % (unchanged capacity-rule difference) |
| `beamhtcr2` | 185 % (wrong increment count) | 31.3 % (adaptive DELTMX stepping; 32 vs 20 increments, see §5) |
| `beamf`, `beamdy20` | 0.378 % | 0.378 % (C3D20R mass quadrature, not this crate) |
| `beamf3` | 2.17 % | 2.17 % |
| `beamfsms` | 141 % | 141 % (selective mass scaling unsupported) |
| `boxprofile`, `uprofile` | 36 % / 99 % | unchanged (B32R equivalent element, §5) |

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli` — all green (88 solver lib tests
  including the two new modules, 28 CLI golden tests, all integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli` — no warnings from
  these crates (only the pre-existing workspace-manifest dependency warnings).
* No tolerance was relaxed.

## 5. Remaining gaps / findings

1. **Section print integrated forces (#9) not completed.**  `coupling6` shows
   the axial force but a zero torque because the `*DISTRIBUTING` coupling in
   `mpc.rs` only generates weighted *translational* equations; the reference
   force-constraint distribution of `couplings.f:840-960` (which turns the
   reference moment into self-equilibrated surface tractions) is not
   implemented.  `cyl`/`coupling3` keep their previous percentage errors.
   This is the next action for the section-print group.
2. **B32R/B31 eigenfrequencies.**  `boxprofile`/`uprofile` still use the
   equivalent `ccx-beam` B32R element.  Routing frequency steps through
   `ccx-expand` was tried: it produces the expanded model, but the generated
   knot boundary conditions and the mode-vector recovery to the source
   rotational dofs are not available, so it falls back with a singular system.
   Fixing this needs `ccx-solver`-side mode recovery or corrected beam mass.
3. **Complex eigenfrequencies and modal damping.**  `*MODAL DAMPING` was
   already consumed by `solve_steady_state_step`; the real eigensolver still
   reports zero imaginary parts.  A complex eigensolver / `.dat` imaginary
   column requires an `ccx-dynamics`/`ccx-io` change (not owned here).
4. **C3D20R frequency mass.**  `beamf`/`beamdy20` miss the 10th eigenvalue by
   0.378 %.  The mass matrix comes from `ccx-fem` (full rule); CalculiX uses
   the element stiffness rule.  This is outside the owned crates.
5. **Heat capacity quadrature / radiation lumping.**  `oneel20fi2`
   (1.88 %) comes from `ccx-thermal`'s full capacity rule and `axrad` from the
   lumped nodal radiation tangent in `ccx-heat`; both are crate-internal.
6. **DELTMX schedule.**  `beamhtcr2` now adapts but reaches the period in 32
   increments instead of 20: the exact `cam[2]`/`istab` bookkeeping of
   `checkconvergence.c` around rejection differs.  The first three increments
   and the DELTMX cap match.
7. **Explicit response.**  `press_expl_c3d8i`/`beamexpdy1` now use exactly the
   reference stable increment and increment count; the remaining ~1 % is the
   explicit velocity/damping update and initial acceleration, not the schedule.
8. **`SVF` point coordinates.**  `IntegrationPointResult.point` is zero for
   CFD stress points (the writer only prints the stresses).
