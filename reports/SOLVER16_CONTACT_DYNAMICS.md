# Solver wave 16 — contact-limited step, explicit velocity fix

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Contact

`dynamic.rs` uses `ContactRuntime::contact_stable_increment` (after
`set_deformed_pairing` / `diagonal_stiffness`) with a per-pair safety factor:

* massless / node-to-surface: nodal mass sum, 0.6;
* surface-to-surface / mortar: largest translational mass, 0.3;
* friction coefficient `> 1`: extra 0.1 (contact18).

First-step increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `9.25e-9` |
| `contact15/16/17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact18` | — | non-finite | **runs without non-finite** |
| `contact19` | — | pass | pass |

Residuals improve (`contact12` 15 495 % → 8 919 %, contact16/17 9 944 %), but
the massless static-penalty fallback/active-set still keeps them outside
tolerance.  `contact18` executes but its energy block remains wrong.

## 2. Explicit dynamics — velocity fix

The central-difference velocity was the midpoint value
`(u_{n+1}-u_{n-1})/(2dt)`, which is zero on the first step of a constant
acceleration (`dyncubeexp`).  It is now the new-time velocity

```text
v_{n+1} = v_n + dt (a_n + a_{n+1}) / 2
```

with the acceleration history updated in the loop.

New passes / improvements:

| deck | before | after |
|---|---|---|
| `dyncubeexp` FRD `VELO` | 100 % zero | **frdcheck clean** |
| `zerovel` | 0.38 % fail | **pass** |
| `equrem2/3/4` | fail | **pass** |
| `press_expl_c3d8i` | ~0.958 % | unchanged ~0.958 % |
| `beamexpdy1` | 1.60 % | unchanged 1.60 % |

## 3. Membranes and shell3

* Membrane instrumentation confirms the expanded solve is already NLGEOM:
  1/5/20/100 increments all give `-1.8562555e-6`; reference `-5.327e-3`.
  The missing piece is the `e_c3d.f` `C3D? L` membrane-specific brick, not a
  ramp/increment bug.
* `shell3` now takes the expanded path (the orphan test is green) but the
  expanded result is wrong at 17 735 % DAT / 4.5e6 % FRD; the fallback was
  44.14 % / 18.49 %.  The exact layered drilling/knot constraint is still
  missing.

## 4. Other priorities

Not completed: `thread` / `segment*` / `rotor*` performance, sensitivity
`*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency and complex modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest and external crate
  lints).

## 6. Remaining

1. Massless dynamic contact proximal/active-set (`contact12/15/15lin/16/17/18`).
2. Membrane `C3D? L` formulation (`membrane1/2`).
3. Layered shell exact constraint (`shell3`).
4. Explicit response (`press_expl_c3d8i`, `beamexpdy1`), timeouts,
   sensitivity, frequency.
