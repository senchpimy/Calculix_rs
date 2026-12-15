# Solver wave 21 — membrane nonlinear API integration (follow-up)

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Urgent `membrane1` out-of-bounds — fixed

The experimental `3n` mid-surface vector was replaced by the full expanded
`6n` layer vector.  The previous index panic no longer occurs; the
`gen3dmembrane.f` hinge (`u_bottom+u_top=2u_ref`) comes from expand's MPCs.

## 2. Nonlinear membrane API

`MembraneSetup` now stores the full expanded `C3D?` coordinates/material and
uses the `ccx-fem` API directly:

* `membrane_internal_force(ctx, expanded, u)`,
* `membrane_tangent(ctx, expanded, u)`,
* `membrane_nonlinear_results(ctx, expanded, u)`,
* `element_results` for the expanded C3D? point layout.

A small first-step diagonal floor (`1e-6` of the in-plane diagonal) and a
0.05 load ramp are used to avoid the zero-tension singular tangent.

Observed:

* raw expanded centre displacement `-7.08e-3` vs reference `-5.327e-3`
  (33 % high; previously `-1.86e-6`);
* `membrane1/2/3` run and converge; `.dat` is empty on both sides;
* the FRD reaction/stress blocks still differ (~32× on the first non-zero
  row); the expanded C3D? stress/reaction output mapping is still wrong.

The solver-level expansion tests remain green (membranes use the expansion,
membrane2/truss2 reach a comparison, shell3 orphan test passes).

## 3. Other priorities

* `shell3`: unchanged (expanded generic path; layer stress recovery pending).
* Contact: unchanged explicit implementation (`contact12` 9.25e-9,
  `contact15/16/17` 2.48e-8, `contact18` no non-finite, `contact19` pass);
  massless proximal/active-set still pending.
* Dynamics velocity update remains (`dyncubeexp`, `zerovel`,
  `equrem2/3/4` pass).
* Timeouts/sensitivity/frequency remain pending.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest/external lints).

## 5. Remaining

1. Membrane expanded reaction/stress mapping (membrane1/2).
2. Composite shell layer stress recovery (shell3).
3. Massless dynamic contact proximal/active set.
4. Timeouts, sensitivity, frequency.
