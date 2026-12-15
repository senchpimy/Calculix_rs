# Solver wave 17 — explicit velocity fix, provenance probe

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit dynamics — velocity

The central-difference velocity was the midpoint value
`(u_new-u_prev)/(2dt)`, which gives zero on the first step of a constant
acceleration (`dyncubeexp`).  It is now

```text
v_{n+1} = v_n + dt (a_n + a_{n+1}) / 2
```

and the acceleration history is carried between increments.

Result:

| deck | before | after |
|---|---|---|
| `dyncubeexp` (`VELO`) | 0, 100 % | **frdcheck clean** |
| `zerovel` | 0.38 % fail | **pass** |
| `equrem2/3/4` | fail | **pass** |
| `press_expl_c3d8i` | 0.958 % | unchanged 0.958 % |
| `beamexpdy1` | 1.60 % | unchanged 1.60 % |

## 2. Contact

The explicit step continues to use
`ContactRuntime::contact_stable_increment` with deformed pairing/velocities
and the pair/friction factors:

* `contact12` first step `9.25e-9` (ref `1e-8`);
* `contact15/16/17` `2.48e-8` (ref `2.5e-8`);
* `contact18` runs without non-finite;
* `contact19` passes.

Remaining residuals are the massless static-penalty fallback / active set
(`contact12` 8 919 %, `contact16/17` 9 944 %).  No proximal-point massless
implementation was added.

## 3. Provenance / membranes / shell3

A provenance probe was implemented and tested:

* `elements.rs` routed expanded `Membrane` to
  `ccx_fem::membrane_stiffness`/`membrane_results` and `Shell` to
  `l_stiffness`/`l_results`;
* `nonlinear.rs` sent expanded membranes to the linear membrane path.

The linear condensed membrane stiffness is **singular for a flat membrane**
(no transverse stiffness without the geometric tangent), so the expanded
solve fell back and the existing expansion integration tests failed.  The
routing was therefore reverted to keep the tree green.  The exact hook remains
`ExpandedContext` + a geometric membrane tangent; the current expansion tests
(`membranes_and_mixed_axisymmetric_models_use_the_expansion`,
`membrane2_and_truss2_reach_a_numerical_comparison`,
`composite_shell3_uses_the_expanded_path_without_orphan_knots`) pass again.

`shell3` keeps the expanded path but the generic solid result is still wrong
(17 735 % DAT / 4.5e6 % FRD); the exact composite knot/drilling constraint is
missing.

## 4. Other priorities

Not completed: `thread`/`segment*`/`rotor*` performance, sensitivity
`*FEASIBLE DIRECTION`/`DFDNFIL`, B32R/B31 frequency and complex modes.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest/external lints).

## 6. Remaining

1. Membrane `ExpandedContext` + geometric tangent (membrane1/2).
2. Massless dynamic contact proximal/active set.
3. Layered shell exact constraint (shell3).
4. Remaining explicit response, timeouts, sensitivity, frequency.
