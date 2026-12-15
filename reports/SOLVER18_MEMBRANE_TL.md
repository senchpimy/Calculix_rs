# Solver wave 18 — membrane TL experiment, explicit contact/velocity

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Membrane total-Lagrangian experiment

Implemented a dedicated mid-surface membrane element for
`ExpansionProvenance::Membrane`:

* source-node local 2-D frame, `Tri3/Tri6/Quad4/Quad8` shape functions,
* Green-Lagrange strain from the deformed mid-surface,
* plane-stress material force/tangent,
* geometric stiffness `∫ ∇N σ ∇N`,
* consistency map `u_mid = 0.5(u_bottom+u_top)` (`Tᵀ f`, `Tᵀ K T`),
* tiny first-step diagonal floor for the zero-tension membrane.

While probing it, the linear condensed `membrane_stiffness` alone is singular
(no transverse stiffness); with the geometric part the Newton iteration still
did not converge on `membrane1` (residual ~1e2–1e5 after 50 iterations, worse
with line search).  The experiment is therefore **disabled** behind
`MEMBRANE_TL_PATH = false` to keep the tree green; the generic expanded solid
remains the working path.  `membrane1/2` still report the known small
deflection (`-1.86e-6` vs `-5.327e-3`).

## 2. Contact

The explicit contact step remains the SOLVER16/17 implementation:

* `contact_stable_increment` + deformed pairing/velocities;
* `contact12` first step `9.25e-9` (ref `1e-8`);
* `contact15/16/17` `2.48e-8` (ref `2.5e-8`);
* `contact18` runs without non-finite;
* `contact19` passes.

The massless static-penalty fallback/active set is still the blocker
(`contact12` 8 919 %, `contact16/17` 9 944 %).

## 3. Explicit dynamics

The new-time velocity update from SOLVER17 remains:

```text
v_{n+1} = v_n + dt (a_n + a_{n+1}) / 2
```

`dyncubeexp`, `zerovel`, `equrem2/3/4` pass; `press_expl_c3d8i` (0.958 %)
and `beamexpdy1` (1.60 %) remain close.

## 4. `shell3`

Still on the expanded path with the generic C3D20R result: 17 735 % DAT /
4.5e6 % FRD.  The composite knot/drilling constraint and per-layer stress
recovery are still missing; `l_stiffness` hourglass routing was also tried and
gave 101 % (not a pass) while breaking `shell7rot`, so it was reverted.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI, integration suites and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest/external lints).

## 6. Remaining

1. Converge/tune the membrane TL force/tangent (`membrane1/2`).
2. Massless dynamic contact proximal/active-set.
3. Composite shell knot/drilling and layer stress recovery.
4. Timeouts, sensitivity, frequency.
