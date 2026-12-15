# Solver wave 15 — contact-limited step, membrane/shell checks

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit contact

`dynamic.rs` uses `ContactRuntime::contact_stable_increment` (after
`set_deformed_pairing` / `diagonal_stiffness`) with:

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

Residuals: `contact12` 15 495 % → 8 919 %; `contact16/17` 9 944 %;
`contact15` still far.  The remaining difference is the massless static
penalty fallback / active-set update, not the step.

## 2. Membranes

Instrumented the expanded solve:

* expanded model has `nlgeom = true`, C3D8 elements and
  `requires_nonlinear = true`;
* solving with 1, 5, 20 and 100 increments gives the same centre deflection
  `-1.8562555e-6` (15 digits).  The load ramp is therefore not the cause; the
  converged branch is the nearly-linear one.

Reference `membrane1 = -5.327e-3` requires the `e_c3d.f` `C3D? L`
membrane-specific brick (bending-compatible formulation); the linear C3D8
layer is ~1e4 too stiff.  No artificial layer/spring was added.

## 3. `shell3`

`ccx-expand` no longer reports a singular orphan, and the solver now keeps the
expanded path (the new `composite_shell3_uses_the_expanded_path_without_orphan_knots`
test is green).  However the expanded result is numerically wrong:
DAT worst block 17 735 %, FRD 4.5e6 % (the equivalent fallback was
44.14 % / 18.49 %).  The rotational BC warnings show the expanded layer model
still lacks the exact drilling/knot constraint; a diagonal floor only replaces
the mechanism with a soft spurious mode (99.99 % / 2016 %).  This remains the
blocking shell3 item.

## 4. Other priorities

Not completed: explicit energies/velocities (`dyncubeexp`,
`press_expl_c3d8i`, `equrem*`), `segment*`/`rotor*`/`thread` timeouts,
sensitivity `*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency and complex
modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the pre-existing workspace-manifest and external
  `ccx-fem` lints).

## 6. Remaining

1. Massless explicit contact fallback / active-set (`contact12/15/15lin/16/17/18`).
2. Membrane `C3D? L` solid formulation (`membrane1/2`).
3. Layered composite shell exact drilling/knot constraint (`shell3`).
4. Dynamics energies/schedules, timeouts, sensitivity, frequency.
