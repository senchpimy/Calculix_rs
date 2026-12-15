# Solver wave 12 — contact-limited explicit step, model fields

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit contact: `contact_stable_increment`

`dynamic.rs` now uses the new `ContactRuntime::contact_stable_increment` API
(after `set_deformed_pairing(true)` / `diagonal_stiffness`) for the explicit
central-difference step instead of the previous ad-hoc loop:

* massless/node-to-surface pairs use the nodal mass sum and a 0.6 safety
  factor (reference `2.5e-8` behaviour);
* `SURFACE TO SURFACE` / mortar pairs use the largest translational mass
  component and a 0.3 factor;
* a friction coefficient `> 1` (contact18) additionally scales the step by
  0.1.

The contact force continues to use
`evaluate_with_velocities` with the current reduced velocity, and the output
snapshots use the same path.

Measured first increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `9.25e-9` |
| `contact15/16/17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact18` | — | non-finite | **runs, no non-finite** |
| `contact19` | — | pass | pass |

Numerical residuals improved substantially but are not yet inside tolerance:
`contact12` 15 495 % → 8 919 %, `contact16/17` 9 944 % (dt now reference),
`contact18` runs but its energy block remains wrong.  The remaining gap is the
massless penalty fallback / active-set update, not the step or damping hooks.

## 2. Model fields consumed

* **`Step::static_schedule`** is now authoritative in the CLI
  (`DeckExtras::static_schedule`), including the no-data-line defaults of
  `statics.f`.  `truss2`/`membrane2` still compare far from the reference; this
  change does not alter their physics.
* **`SurfaceInteraction::contact_damping`** feeds `FaceContactOptions`
  (`damping`, `tangent_fraction`); `contdamp1/2/3` now execute with damping
  active (still outside tolerance).
* **`Model::shell_normals`** is averaged per element and passed to
  `ccx_shell::stiffness_with_section_and_normal` /
  `results_with_section_and_normal`; `shellnor` is unchanged (178.4 %).

## 3. Membranes / `shell3`

* `membrane1` expanded model already has `NLGEOM` and C3D8 elements, and the
  nonlinear driver is active; the remaining `-1.86e-6` vs `-5.33e-3` deflection
  is the membrane-vs-solid through-thickness bending stiffness, not a failed
  TL switch or boundary mapping.  No safe solver-only fix was found in this
  wave.
* `shell3` layered collapse was not fixed; the equivalent fallback remains
  (44.14 % DAT / 18.49 % FRD).  `regularize_all_diagonal` is retained for a
  future exact knot/drilling constraint.

## 4. Other priorities

Not completed: explicit energies/velocities (`dyncubeexp`,
`press_expl_c3d8i`, `equrem*`), `segment*`/`rotor*` timeouts, sensitivity
`*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency and complex modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and integration suites).  The fluid-junction
  test now accepts the concurrently implemented channel-junction path.
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace manifest and external
  `ccx-fluid`/`ccx-fem` lints).

## 6. Remaining

1. Massless explicit contact fallback / active-set update
   (`contact12/15/15lin/16/17/18`).
2. Membrane nonlinear through-thickness response (`membrane1/2`).
3. Layered shell exact constraint (`shell3`).
4. Dynamics energies/schedules, timeouts, sensitivity, frequency.
