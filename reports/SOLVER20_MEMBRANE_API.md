# Solver wave 20 — membrane nonlinear API integration

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Urgent `membrane1` out-of-bounds — fixed

The previous experimental determinant used the mid-surface `3n` force/tangent
against the expanded `6n` element.  The solver now builds the full `6n` vector
from the layer nodes (the `gen3dmembrane.f` hinge `u_bottom+u_top=2u_ref` is
already in the model MPCs); the abort is gone.

## 2. Nonlinear membrane API

`MembraneSetup` now stores the full expanded `C3D?` coordinates/material and
calls the source-faithful `ccx-fem` API:

* `membrane_internal_force(ctx, expanded, u)` for the residual,
* `membrane_tangent(ctx, expanded, u)` for `K_mat + K_geo`,
* `membrane_nonlinear_results` for the membrane stress,
* `element_results` for the expanded C3D? layer stress layout.

A small first-step diagonal floor (`1e-6` of the in-plane diagonal) and a
0.05 load ramp are used because a flat membrane has no transverse stiffness at
zero tension.  `MEMBRANE_TL_PATH` now selects this path unconditionally for
`ExpansionProvenance::Membrane`.

Observed:

* raw expanded membrane centre displacement is now ≈ `-7.08e-3`
  (reference `-5.327e-3`) instead of the previous `-1.86e-6`;
* `membrane1/2/3` runs without aborting; `.dat` is empty on both sides;
* the `.frd` stress block still differs (~32× at the first non-zero row),
  because the expanded C3D? stress recovery/through-thickness mapping does not
  yet reproduce the reference layer field.

`membrane3` remains clean; native solids/shells are unaffected.

## 3. Other priorities

* `shell3`: unchanged (expanded generic path; layer stress recovery pending).
* Contact: unchanged explicit implementation (`contact12` 9.25e-9,
  `contact15/16/17` 2.48e-8, `contact18` no non-finite, `contact19` pass);
  massless proximal/active-set still pending.
* Dynamics velocity update from SOLVER17 remains (`dyncubeexp`, `zerovel`,
  `equrem2/3/4` pass).
* Timeouts/sensitivity/frequency remain pending.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest/external lints).

## 5. Remaining

1. Membrane expanded stress/layer mapping (`membrane1/2` FRD).
2. Composite shell layer stress recovery (`shell3`).
3. Massless dynamic contact proximal/active set.
4. Timeouts, sensitivity, frequency.
