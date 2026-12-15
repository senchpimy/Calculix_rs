# Solver wave 11 — new model fields, explicit contact step

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. New model fields consumed

* **`Step::static_schedule`**: the CLI now copies the model schedule into
  `DeckExtras::static_schedule` after parsing (including the no-data-line
  nonlinear defaults of `statics.f`), so the raw-deck reconstruction is no
  longer authoritative.  `*CONTROLS, PARAMETERS=TIME INCREMENTATION` is not
  the increment schedule, so it does not silently override it.
* **`SurfaceInteraction::contact_damping`**: `ContactRuntime` now passes
  `damping = contact_damping.normal` and
  `tangent_fraction = contact_damping.tangent_fraction` to
  `FaceContactOptions`, activating the `CONTACT_BACKLOG8` damping hooks.
  `contdamp1/2/3` now run (previously unsupported) but remain outside
  tolerance; the card is consumed and the damping terms are active.
* **`Model::shell_normals`**: the equivalent shell stiffness/result paths now
  average the per-element `*NORMAL` and call
  `ccx_shell::stiffness_with_section_and_normal` /
  `results_with_section_and_normal`.  The expanded path stays with
  `ccx-expand` (not edited).  `shellnor` remains 178.4 % (unchanged).

## 2. Explicit contact step (carried from SOLVER10)

`dynamic.rs` keeps the contact diagonal stiffness in the stability estimate
(`0.6 · 2√(m/k_contact)`), uses `set_deformed_pairing(true)` and
`evaluate_with_velocities`, and retains every snapshot through
`job.contact.extend(...)`.

Measured first increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `1.7e-8` |
| `contact15/15lin/16/17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact19` | — | — | `datcheck` clean |
| `contact18` | — | — | still `contact: non-finite displacement at index 8` |

The response of `contact12/15/15lin/16/17` still fails; the time step is now
correct, so the remaining difference is the active-set/contact update, not the
schedule.

## 3. Membranes

Diagnosis: the expanded membrane model already puts `*BOUNDARY` on the
reference nodes (`membrane1`: nodes 2..9) and the hinge MPC is
`u_bottom + u_top = 2 u_ref`.  The remaining problem is physical: the expanded
solid carries through-thickness bending/shear stiffness, while the reference
M3D4 membrane has only the geometric stiffness.  `membrane1` center deflection
is `-1.86e-6` vs `-5.33e-3` (FRD 100 %), so this needs a true nonlinear
membrane/geometric tangent in the expanded driver, not a boundary remap.

`membrane2`/`truss2` still compare at ~100 %; `static_schedule` consumption
does not change their result.

## 4. Other priorities

Not completed in this wave:

* `contact18` non-finite mixed static/explicit step;
* `thread` <1200 s;
* dynamics energies/velocities (`dyncubeexp`, `press_expl_c3d8i`, `equrem*`);
* `segment*`/`rotor*` timeouts;
* sensitivity `*FEASIBLE DIRECTION`/`DFDNFIL`;
* frequency B32R/B31 and complex eigenfrequencies.

`gap` remains fixed from SOLVER9 (full run ~7m18s, `datcheck` clean).

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the pre-existing workspace-manifest unused deps).

## 6. Remaining

1. Nonlinear membrane/geometric tangent for expanded M3D4 (membrane1/2).
2. Explicit contact active set (`contact12/15/15lin/16/17/18`).
3. `thread` timeout.
4. Dynamics schedules/energies, sensitivity tables, frequency/complex modes.
