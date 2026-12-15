# Solver wave 14 — explicit contact stable API and membrane instrumentation

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit contact

`dynamic.rs` now uses `ContactRuntime::contact_stable_increment` (with
`set_deformed_pairing(true)` + `diagonal_stiffness`) instead of the local
`dt` loop:

* massless / node-to-surface: nodal mass sum, 0.6 safety;
* surface-to-surface / mortar: largest translational mass, 0.3;
* friction coefficient `> 1`: extra 0.1 (contact18).

Measured first increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `9.25e-9` |
| `contact15/16/17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact18` | — | non-finite | **runs without non-finite** |
| `contact19` | — | pass | pass |

Residuals improve (`contact12` 15 495 % → 8 919 %; contact16/17 9 944 %)
but the massless static-penalty fallback / active set still misses tolerance.
`contact18` no longer aborts but its energy block remains wrong.

## 2. Membranes — instrumentation and evidence

The expanded membrane is already on the total-Lagrangian path:

* expanded model: `nlgeom = true`, C3D8 elements, `requires_nonlinear = true`;
* forcing 1, 5, 20 and 100 increments gives the same centre deflection
  `-1.8562555e-6` to 15 digits.  The load ramp therefore is not the cause:
  the equilibrium branch is the nearly-linear one.
* Reference is `-5.327e-3`.

Conclusion: the linear C3D8 layer's bending stiffness is ~1e4 too large for
the flat membrane; exceeding it requires the `e_c3d.f` `C3D? L`
membrane-specific brick (bending-compatible formulation), not a solver-side
ramp/increment change.  There is no artificial spring/layer added.

## 3. `shell3`

Still the documented equivalent fallback (44.14 % DAT / 18.49 % FRD).  The
layered expanded solve has a zero drilling/interface mode; a diagonal floor
changes the physical response and an exact knot/drilling constraint was not
implemented in this wave.

## 4. Other priorities

Not completed: explicit energies/velocities (`dyncubeexp`,
`press_expl_c3d8i`, `equrem*`), `segment*`/`rotor*`/`thread` timeouts,
sensitivity `*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency and complex
modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest and external
  `ccx-fluid` lints).

## 6. Remaining

1. Membrane `C3D? L` solid formulation (membrane1/2).
2. Massless dynamic contact / active set (contact12/15/15lin/16/17/18).
3. Layered shell exact constraint (shell3).
4. Dynamics energies/schedules, timeouts, sensitivity, frequency.
