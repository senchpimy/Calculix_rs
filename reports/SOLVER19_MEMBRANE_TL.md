# Solver wave 19 — membrane TL follow-up

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Urgent `membrane1` index-out-of-bounds

The out-of-bounds came from the experimental membrane tangent using the
mid-surface vector length `3n` while the expanded element has `6n` dofs.  The
consistency map `u_mid = 0.5(u_bottom+u_top)` now expands both force and
tangent to the full `6n × 6n` layer system before assembly.

With the experiment disabled (`MEMBRANE_TL_PATH = false`) `membrane1` runs and
produces its previous value again; the abort is gone.

## 2. Membrane TL experiment

Improvements made while investigating:

* correct `Tᵀ f` / `Tᵀ K T` mapping to the bottom/top layers;
* numerical consistent tangent from the internal-force residual (analytical
  material/geometric split kept as reference);
* small initial transverse stiffness (`1e-4` of the in-plane diagonal) so the
  flat membrane tangent is not singular at zero tension;
* line search, 300 Newton iterations and 0.05 load ramp for membranes.

Still non-convergent: `membrane1` stops with residual ~1.6e1 (full load) or
2.3e1 (first 0.05 increment).  The force/tangent formulation needs a source
review against `e_c3d.f`/`gen3dmembrane.f`; the experiment is therefore left
disabled and the generic expanded solid remains active.  `membrane1/2` keep
the known small deflection (`-1.86e-6` vs `-5.327e-3`).

## 3. Other priorities

* `shell3`: no new layer-stress hand-off; still on the expanded generic solid
  (17 735 % DAT / 4.5e6 % FRD).
* Contact: unchanged explicit implementation (`contact12` 9.25e-9,
  `contact15/16/17` 2.48e-8, `contact18` no non-finite, `contact19` pass);
  massless proximal active-set still pending.
* Explicit velocity update from SOLVER17 remains (`dyncubeexp`, `zerovel`,
  `equrem2/3/4` pass).
* Timeouts/sensitivity/frequency remain pending.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest/external lints).

## 5. Remaining

1. Correct membrane TL force/tangent against the source (membrane1/2).
2. Composite shell layer stress recovery (shell3).
3. Massless dynamic contact proximal/active set.
4. Timeouts, sensitivity, frequency.
