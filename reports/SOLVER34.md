# Solver wave 34 — multi-step output inheritance; coupled/model-change investigation

Scope: `rust/crates/ccx-solver` + `rust/crates/ccx-cli`.  No edits to
`ccx-model`, `ccx-input`, the element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc`, the manifest, or
`ccx-solver/src/expand_integration.rs`.

## 1. Implemented: output requests persist across steps

CalculiX stores the `*NODE PRINT`/`*EL PRINT`/`*NODE FILE`/`*EL FILE` request
labels globally (`elprints.f`), so a step without a new request keeps printing
what the previous step asked for.  `ccx-input` stores the requests per step,
which left later steps with no output.

`ccx-cli/src/main.rs`: new `inherit_output_requests` copies the previous
step's request list into any step whose corresponding list is empty; the writer
model goes through it before the DAT/FRD writers.

| deck | before | after |
|---|---:|---:|
| `segment1` `.dat` lines | 157 / 314 | **314 / 314** (both steps) |
| `modelchel2` `.dat` lines | 17 / 43 | **51 / 43** (step 2 now printed; still fails) |
| `beamd2`, `beamp2`, `damage1/2`, `contact15/16/18`, `segment2/f/m`, `shell3`, `userbeam*`, `sensitivity_I` | pass | **pass** (spot-checked, no regression) |

Note: `segment1` now prints step 2, but its values still differ because the
linear static driver solves each step from zero displacement instead of
carrying the previous step's state (`nonlingeo.c` starts from `vold`).  The
first deviation is step 2 node 1 (`1.83e-6` reference vs `9.25e-6`), not a
missing block.  `modelchel2` prints step 2 although the reference has an empty
block there (the removed elements), so `*MODEL CHANGE` still fails.

New golden test `output_requests_are_inherited_by_later_steps` runs
`segment1` and asserts two `S T E P` markers and two stress blocks.

## 2. `*MODEL CHANGE` (priority 3): investigated, not enabled

Element birth/death was implemented in `model_for_step`:

* replay `ModelChangeKind::Element` in deck order;
* filter deactivated elements out of the section lists (assembly/results skip
  a section-less element; the dof numbering stays stable so the inter-step
  carry is aligned);
* constrain nodes that belong only to deactivated elements;
* drop contact pairs whose surfaces reference a deactivated element;
* skip section-less elements in `*DLOAD` and `first_element_error`.

`modelchel2` then emitted all three steps (43 lines), but step 3 was
physically wrong: with the reactivated element the reference has ~`1.8e-11`
stress while the port reproduced the step-1 stress (`4.35`).  Root cause:
`*MODEL CHANGE,TYPE=ELEMENT,ADD`/`ADD=WITH STRAIN` needs the element state of
the inactive period, while `ccx-input` also copies the previous step's
`*CLOAD`/`*DLOAD` (CalculiX removes loads not redefined), and the nonlinear
`StateStore` is indexed by the active-element context.  Fixing this requires
the load/state semantics owned by `ccx-input`/the state store, so the
birth/death replay was reverted to avoid shipping wrong stresses.  The
defensive `*DLOAD`/`first_element_error` section-less skips remain (no effect
on models where every element has a section).

## 3. Blockers found for priorities 1–2

* **Coupled temperature–displacement:** a coupled increment must print both
  `HFL` (heat flux) and `S` (stress) for the same integration points, but
  `ccx_model::IntegrationPointResult` has a single `stress` array; `ccx-io`
  writes both blocks from it.  A staggered thermal+mechanical driver would
  produce correct `NT`/`U`/`S` but `HFL` cannot be represented without a
  `ccx-model`/`ccx-io` change.  `beamheatplas` (only `NT`) is the exception and
  would additionally need `*COUPLED,...,DIRECT` increment semantics.
* **Modal heat (`aircolumn`, `acou1/2`):** the thermal eigenproblem
  `K φ = λ C φ` can be assembled from `ccx_thermal::{conductivity_matrix,
  capacity_matrix}`, but the reference writes `EIGENVALUE NUMBER n` blocks
  with nodal temperatures.  `ccx-io` has no thermal-mode block and the
  mechanical `ModalSet` writer would print displacements; blocked without an
  `ccx-io` extension.
* **`*GAP CONDUCTANCE`:** `ccx_contact::evaluate_thermal` only covers
  face-to-face pairs; `contact7` is node-to-surface, so its gap interface needs
  a node-to-surface thermal assembly.  `contact8/9` are coupled and share the
  `HFL`+`S` blocker.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (30 CLI golden,
  98 solver lib, 13 API, 5 tie, 10 elements, 16 expansion, 60 fluid,
  4 procedures, 15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: **no warnings from
  these crates** (only the nine pre-existing manifest warnings).  A stray
  unused parameter introduced by concurrent work in `ccx-solver/src/fluid.rs`
  was renamed `_deck` so the crate is warning-free.
* `rustfmt --edition 2024` applied to touched files.

## 5. Files changed

* `crates/ccx-cli/src/main.rs` — `inherit_output_requests` before the writers.
* `crates/ccx-cli/tests/golden.rs` — new inheritance golden test.
* `crates/ccx-solver/src/loads.rs` — skip `*DLOAD` entries of elements without
  a section (defensive, pairs with future birth/death).
* `crates/ccx-solver/src/elements.rs` — skip section-less elements in
  `first_element_error`.
* `crates/ccx-solver/src/fluid.rs` — `_deck` rename (warning only).

## 6. Remaining priorities

Unchanged from TRIAGE20 §5: coupled (5), gap conductance/modal heat (6),
model change (9), Green/orientation (10), user materials, NL dynamics /
frequency, cyclic modal, complex frequency, `thread`/`metalforming`,
`*FEASIBLE DIRECTION`, `DCOUP3D`, buckling, US3 thermal, `contact12` final
increment, `freq_test` X fraction.

`contact12`: the source emits a 101st output block at the final time
(`dyna.c:1754`, `if((*jout==jprint)||(1.-theta<=1.e-6)) iout=2`) with a
zero-length final increment.  `dynamic.rs::uniform_times` intentionally
suppresses that increment when `period/step` is an integer, so the port writes
100 blocks (703 lines) instead of 101 (710).  The values of increment 100
already match; adding the extra block requires reproducing the source loop's
floating `theta` behaviour without disturbing `contact15/16/17` (which have
exactly 200 increments and no extra block).
