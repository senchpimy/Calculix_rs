# Solver wave 13 — explicit contact step and membrane diagnosis

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit contact step

`dynamic.rs` now calls `ContactRuntime::contact_stable_increment` (after
`set_deformed_pairing(true)` and `diagonal_stiffness`) instead of the previous
manual `dt` loop.  The step choice is:

* massless / node-to-surface: nodal mass sum, 0.6 safety factor;
* surface-to-surface / mortar: largest translational mass component, 0.3;
* friction coefficient `> 1`: additional 0.1 factor (contact18).

Measured first increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `9.25e-9` |
| `contact15/16/17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact18` | — | non-finite | **runs without non-finite** |
| `contact19` | — | pass | pass |

The remaining residuals are the massless static-penalty fallback / active-set
update: `contact12` 15 495 % → 8 919 %; `contact16/17` 9 944 %; `contact15`
still 2.1e6 % at the reference step.  The step and the damping/velocity hooks
are now the source-requested ones.

## 2. Membranes (`membrane1/2`)

The expanded membrane solve already runs **NLGEOM total Lagrangian**: the
expanded model has `nlgeom = true`, C3D8 layers, and `requires_nonlinear` is
true.  Forcing 1/5/20/100 increments gives the same centre deflection
(`-1.856e-6`), i.e. the nonlinear driver is active but the expanded linear
brick is far too stiff in bending.

Diagnosis is unchanged from `EXPAND_INTEGRATION` §13–§14: the reference
membrane response (`-5.327e-3`, `-1.027e-3`) requires the `e_c3d.f` `C3D? L`
membrane-specific brick (bending-compatible formulation); a solver-only
increment/tangent change cannot create it.  The boundary/MPC mapping is
already correct (reference nodes only + hinge).

## 3. `shell3`

Still the documented equivalent fallback (44.14 % DAT / 18.49 % FRD).  The
layered expanded solve has a zero drilling/interface mode; the safe diagonal
floor changes the solution, and an exact knot/drilling constraint was not
implemented in this wave.

## 4. Other priorities

Not completed: explicit energies/velocities (`dyncubeexp`,
`press_expl_c3d8i`, `equrem*`), `segment*`/`rotor*` timeouts, `thread`
performance, sensitivity `*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency
and complex modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the pre-existing workspace-manifest and external
  `ccx-fluid` lints).

## 6. Remaining

1. Massless explicit contact fallback / active-set (`contact12/15/15lin/16/17/18`).
2. Membrane-specific `C3D? L` solid formulation (`membrane1/2`).
3. Layered shell exact constraint (`shell3`).
4. Dynamics energies/schedules, timeouts, sensitivity, frequency.
