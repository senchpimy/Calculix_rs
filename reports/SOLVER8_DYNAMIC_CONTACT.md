# Solver wave 8 — explicit dynamic contact and performance hooks

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Contact in the explicit dynamic driver

`dynamic.rs` now builds `ContactRuntime` once per dynamic step and evaluates
the contact force in the explicit central-difference loop:

* `begin_increment` once per internal increment;
* nodal contact forces are reduced with the step constraints and added to the
  dynamic RHS;
* at every output increment the runtime output is converted to
  `ccx_solver::ContactSnapshot` (pair names + per-node data) and returned in
  `DynamicState::contact`;
* the dispatcher appends those snapshots to `JobResults::contact`, so the
  existing CLI `contact_outputs` path writes `*CONTACT PRINT` / `*CONTACT FILE`.

Result:

| deck | before | after |
|---|---|---|
| `contact19` | dynamic contact absent | **passes `datcheck`** |
| `contact12`, `contact15`, `contact18` | dynamic contact absent | contact output is now produced, but the response still diverges from the reference (deviations remain >tolerance) |

`contact12` matches the first four increments and departs when the gap closes;
`contact18` now has contact output but its energy block is still wrong. The
remaining difference is the explicit active-set/time-integration treatment,
not the output plumbing.

## 2. Timeout/performance hooks

* The nonlinear dense/sparse crossover now uses the sparse reduced tangent for
  large **contact** models without friction (the dense path remains for
  friction, where the non-symmetric tangent needs the dense solve). This is
  the `thread`/large surface-contact case.
* The reusable sparse `Factorization` API (from wave 6) remains available;
  `gap` and the shifted gap factor keep using it.
* `friction1`/`friction3` continue to pass through the dense path (625 dofs).
* `thread` still does not finish in a 120 s smoke run; the 1200 s harness
  result was not re-run because the debug solve is very long. The sparse
  contact path is in place, but further work is needed (adaptive active-set
  reuse/modified Newton).

## 3. Dynamics FAILs

The explicit driver still uses the existing schedule/energy/velocity formulas.
No new change was made for `beamdynamic`, `beamimpdy*`, `press_expl_c3d8i`,
`zerovel` or `equrem*` in this wave; the contact force addition does not change
non-contact dynamic decks.

## 4. Sensitivity / feasible directions

Not completed in this wave. `ccx-opt` already contains the feasible-direction
and filter algorithms, but `ccx-solver::sensitivity` still emits only the
response/gradient arrays; the `DFDNFIL`/`*FEASIBLE DIRECTION` tables are not
wired into the step driver.

## 5. Frequency B32R/B31 and complex eigenfrequencies

Not completed in this wave. The expanded frequency path and source-mode
recovery remain as in `EXPAND_INTEGRATION.md`; a complex eigen column still
needs a `ccx-dynamics`/`ccx-io` representation.

## 6. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (91 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and the integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the pre-existing workspace-manifest warnings).
* `contact19` validated with `datcheck.pl`.

## 7. Remaining

1. Dynamic contact active-set iteration: `contact12/15/18` need the correct
   explicit contact update (the output path is done).
2. Large contact models (`thread`) still need a faster active-set/modified
   Newton path.
3. Dynamics energies/velocity/output schedules (`dyncubeexp`,
   `press_expl_c3d8i`, `equrem*`).
4. Feasible-direction/`DFDNFIL` tables and filtered sensitivities.
5. B32R/B31 frequency and complex modes.
