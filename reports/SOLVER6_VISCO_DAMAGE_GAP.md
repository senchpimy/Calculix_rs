# Solver wave 6 — `*VISCO`, damage initiation, distributing couplings

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
`ccx-model`, `ccx-input`, element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc` and the workspace manifest were not modified.

## 1. Files

### `ccx-solver`

* `src/nonlinear.rs`
  * `*VISCO` automatic increment schedule (`viscos.f` + `checkconvergence.c`):
    initial `tinc`, `tmin`/`tmax`, `DIRECT`, `CETOL` rejection and the
    `istab`/`dd=1.5`/`db=0.75` growth rule.
  * `NonlinearOptions::static_schedule` and the same automatic stepping for
    nonlinear `*STATIC` data lines (raw-deck recovery, see CLI).
  * `IpState::damage` / `IpState::failed`, `IpSetup::damage` and
    `IpSetup::temperature`.
  * `damage_failure_strain` — Rice-Tracey and Johnson-Cook damage accumulation
    of `../src/calcdamage.f`, including the linear/log rate branch and the
    clamped temperature factor.
  * Element switch-off on `damage > limit` (`ipkon(i)=-ipkon(i)-2`), with a
    small residual stiffness for fully detached loaded nodes.
  * `StateVariableSnapshot` collection for `CEEQ`/`DUCT` output.
* `src/loads.rs`
  * `*COUPLING, *DISTRIBUTING` force distribution
    (`../src/couplings.f:760-960`, `../src/cloaddistributing.f`): centroid,
    principal surface axes, `sum1/2/3`, `pcl`, `coeffc(1..6)` and the
    center-of-gravity correction.  A reference `*CLOAD` is spread to the
    surface and is no longer applied at the reference node.
  * `symmetric_eigen` (cyclic Jacobi) for the surface inertia tensor.
* `src/mpc.rs`
  * Distributing couplings no longer generate displacement MPCs (they are
    load-distribution couplings, not weighted-average kinematic constraints).
* `src/dofmap.rs`
  * A distributing reference node has no active dof; a kinematic reference
    node still carries 4..6.
* `src/lib.rs`
  * `StaticSchedule`, `DeckExtras::static_schedule`,
    `StateVariableSnapshot`, `JobResults::state_variables`.

### `ccx-cli`

* `src/main.rs`
  * Raw-deck `*STATIC` data-line recovery (`tinc, tper, tmin, tmax, DIRECT`).
  * `append_state_variables_dat`: inserts the `equivalent plastic strain`
    (`CEEQ`/`PE`) and `ductile damage initiation` (`DUCT`) blocks at the
    correct increment of the `.dat` file, because `ccx-io` has no writer for
    these blocks in this wave.

## 2. Public API added

```rust
pub struct StaticSchedule {
    pub initial: f64,
    pub period: f64,
    pub min_increment: f64,
    pub max_increment: f64,
    pub direct: bool,
}
pub struct StateVariableSnapshot {
    pub step: usize,
    pub increment: usize,
    pub time: f64,
    pub element: usize,
    pub integration_point: usize,
    pub equivalent_plastic_strain: f64,
    pub damage: f64,
}
// DeckExtras:
pub static_schedule: Vec<Option<StaticSchedule>>,
// JobResults:
pub state_variables: Vec<StateVariableSnapshot>,
// NonlinearOptions:
pub static_schedule: Option<crate::StaticSchedule>,
```

## 3. Deck results (direct `ccx-rs`, `../test`)

| deck | before | after |
|---|---|---|
| `anipla` | 100 fixed increments; `CEEQ` block missing; final `SZZ` correct only at the end | **6 increments exactly matching the reference times** (`0.1, 0.2, 0.35, 0.575, 0.9125, 1.0`), final `SZZ = 19.99267` vs `19.99956` (0.03 %); `CEEQ` block added. Worst block is one intermediate `CEEQ` value at 12.4 % (see §5). |
| `coupling6` | zero torque in `*SECTION PRINT` (distributing coupling had only a weighted-average MPC) | **`datcheck.pl` clean**: force and torque match the reference (`fz=7.910545e3`, `Mz=1.314435e2`). |
| `damage1` | exit non-zero (nonlinear non-convergence) | runs to 17 increments (same increment number as the reference) and writes the `DUCT` block; values still differ because the axial displacement field of the existing nonlinear driver is not the reference one. |
| `damage2` | exit non-zero | runs and writes the `DUCT` block; values still differ (same underlying displacement issue). |
| `coupling3` | 3.49 % worst block | unchanged 3.49 % (now on the exact force/moment distribution path; remaining difference is outside this item). |
| `cyl` | 44.95 % worst block | unchanged. |
| `gap` | no runnable `*GAP` runtime in the classifier | the `Model::gaps` `GAPUNI` runtime is active and the raw-deck `DIRECT` schedule now produces the reference 20×0.05 increments, but the 704-node patch is too slow in a debug build and still hits the validation timeout. |

`boxprofile`/`uprofile` frequency were not changed: the expanded B32R path and
mode recovery already exist, but the eigenfrequencies remain the existing
equivalent-element values (36 % / 99 % worst block).  Complex eigenfrequencies
remain unsupported because `ccx-dynamics::Mode` and `ccx-io` expose no
imaginary column; changing that needs an owned-crate change outside
`ccx-solver`/`ccx-cli`.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli` — all green (90 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, plus the remaining integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli` — no warnings from
  these crates; only the pre-existing workspace-manifest unused-dependency
  warnings.
* New tests:
  * Rice-Tracey / Johnson-Cook failure-strain formulas and the zero-increment
    case (`damage_initiation_failure_strain_matches_calcdamage`);
  * the reference `anipla` visco schedule sequence
    (`visco_schedule_starts_with_two_equal_increments_then_grows`);
  * distributing coupling creates no reference dofs/MPCs, and a reference
    force reproduces the total force and moment about the origin
    (`distributing_coupling_spreads_force_and_moment`).
* The existing `distributing_coupling_is_a_weighted_average` test was updated:
  it asserted the old weighted-average MPC, which is not the original
  `couplings.f`/`cloaddistributing.f` behaviour.

## 5. Remaining gaps

1. `anipla` intermediate `CEEQ`: the final value matches, but one intermediate
   increment (time `0.9125`) accumulates 12.4 % more/less creep strain than
   the reference.  The schedule and the final stress/value are correct; the
   difference is in the Norton return-mapping time integration inside
   `ccx-material`, not in the schedule.
2. `damage1`/`damage2`: the damage accumulation and `.dat` block are wired and
   the deck reaches 17 increments, but the existing nonlinear displacement
   response of the beam is not the reference one, so the per-point `DUCT`
   values are zero at the sampled element.  This is a pre-existing
   nonlinear/thermal response issue, not the damage formula (the formula is
   covered by the new unit test).
3. `*GAP`: the `Model::gaps` runtime is used, but the debug-build patch is
   too slow (timeout).  The next step is a sparse/contact-spring performance
   pass or a smaller validation deck; no gap-law change was made in this wave.
4. Frequency B32R/B31 and complex eigenfrequencies: not completed.  The
   expanded frequency path and mode recovery already existed; the remaining
   work needs a consistent B32R mass/knot correction and a complex
   eigenvalue/imaginary output column in `ccx-dynamics`/`ccx-io`.
5. `*DISTRIBUTING COUPLING` (`DCOUP3D`, `Model::distributing_couplings`) is
   still not wired; `coupling6` uses `*COUPLING, *DISTRIBUTING`, which is now
   exact.
