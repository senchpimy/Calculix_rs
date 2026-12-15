# Solver wave 33 — native user elements (US3/U1) and DAT hooks

Scope: `rust/crates/ccx-solver` + `rust/crates/ccx-cli`.  No edits to
`ccx-model`, `ccx-input`, the element crates (`ccx-fem`, `ccx-expand`,
`ccx-contact`, …), `ccx-io`, `ccx-regression`, `../src`, `../test`, `../doc`,
the workspace manifest, or `ccx-solver/src/expand_integration.rs`.

This wave implements priority 1 of the TRIAGE18 list (native `US3`/`U1` user
elements) and one of the CLI output hooks (the trailing blank line of `DUCT`).
Priorities 2–8 remain open and are listed in section 5.

## 1. US3 / U1 user elements (P1)

`ccx-fem` already exposes the source transcriptions
(`us3_stiffness/mass/results/body_force/pressure_vector`,
`u1_stiffness/mass/results/body_force`, `U1Props::from_section`).  The solver
only routed `ElementType::Unsupported("US3"/"U1")` through the generic
`ccx-elements3` matrix/spring path, which rejected them.

Changes in `crates/ccx-solver/src/elements.rs`:

* `dofs_per_node` returns **6** for `US3`/`U1` (unknown user kinds still
  return 0 and need `*USER ELEMENT, MAXDOF=`);
* `element_dofs_per_node` falls back to those 6 dofs without a
  `*USER ELEMENT` record;
* new dispatch helpers `builtin_user_context/stiffness/mass/results`:
  * `US3` thickness from the first `*USER SECTION, CONSTANTS=` value
    (`us3_thickness`), stiffness/mass 18×18, three thickness-point results;
  * `U1` properties from `*BEAM SECTION, SECTION=GENERAL`
    (`U1Props::from_section`), stiffness/mass 12×12, two section results;
* body force routes to `us3_body_force_vector`/`u1_body_force_vector`;
* pressure on a `US3` face routes to `us3_pressure_vector`, with the source
  `SPOS` sign (`SPOS` acts along `-e3`, hence the pressure is negated).

`crates/ccx-solver/src/lib.rs`: native user elements print six dofs per node
in the reference DAT (`displacements (v(i),i=1..ndof)`), but
`ccx_model::NodalResults` has no rotation field.  For linear static models
whose elements are `US3`/`U1`, `solve_step_with_beam` now stores the
rotational dofs in `NodalResults::velocities` (static steps have no velocity
output).  The CLI completes the DAT block from that slot.

`crates/ccx-cli/src/main.rs`: new
`expand_user_element_displacements_dat` rewrites the
`displacements (vx,vy,vz)` header/data lines to the source six-dof layout for
models made only of `US3`/`U1` elements.

| deck | before | now | time |
|---|---|---|---:|
| `userbeam` | error: `US3`/`U1` spring constants | **PASS dat** | 0.00 s |
| `userbeam2` | same | **PASS dat** | 0.00 s |
| `userbeam3` (frequency) | `M` not positive definite | **PASS dat** | 0.35 s |
| `lin_stat_cooks_beam_128` | invalid section (171-value triangle) | **PASS dat + frd** | 0.01 s |
| `lin_stat_pres_load` | invalid section | **PASS dat + frd** | 0.04 s |
| `lin_stat_twisted_beam` | invalid section | **PASS dat + frd** | 0.03 s |
| `freq_test` | singular system / zero pivot | runs; only the near-zero X participation fraction differs (**0.62 %** of block max) | 0.02 s |
| `lin_stat_initial_temp_condition` | unsupported nonlinear model | still fails | — |
| `lin_stat_th_gradient` | unsupported nonlinear model | still fails | — |

`freq_test` eigenvalues match to the printed digits (`0.1110674E+04` mode 4);
the remaining deviation is the X participation fraction of a mode whose
reference value is `4.0e-8` (below the `1e-3` block tolerance).

## 2. US3 thermal decks (open)

`lin_stat_initial_temp_condition` and `lin_stat_th_gradient` are static
`*STEP, NLGEOM=NO` steps that carry `*TEMPERATURE`/`*INITIAL CONDITIONS`.
`requires_nonlinear` sends them through the total-Lagrangian driver, which has
no `US3` formulation.  Supporting them needs the `US3` membrane/bending
thermal-expansion load (`∫ Bᵀ D ε_th dV`); `ccx-fem::us3_*` does not expose
the `B` operators for that integral.  `freq_test` is the only other non-pass
in the US3/U1 group.

## 3. CLI output hook

`append_state_variables_dat` (DUCT/CEEQ) now trims the final blank line, so
the `.dat` ends on the last integration-point row like the reference
(`damage2`: `... 32 8 1.175186E-01` newline, no trailing blank).

`expanded_frd_output` for membranes was already wired in the CLI
(`membrane3` `OUTPUT=3D` branch).  `membrane3.frd` still deviates at line 303
(6.5e-10 vs 1.01e-2); this is the owner-copy/layer-value mapping, not a
missing hook.

## 4. Tests / quality

* New unit tests in `crates/ccx-solver/src/elements.rs`:
  `builtin_u1_user_element_routes_to_ccx_fem`,
  `builtin_us3_user_element_routes_to_ccx_fem` (stiffness/mass/result sizes,
  six dofs without `*USER ELEMENT`).
* Updated `crates/ccx-solver/tests/elements.rs`:
  `unsupported_user_element_reports_a_clear_error` now uses an unknown `U2`
  kind and asserts the `US3`/`U1` six-dof contract.
* `cargo test -p ccx-solver -p ccx-cli`: **all green** (28 CLI golden,
  98 solver lib, 13 API, 5 tie, 10 elements, 16 expansion, 58 fluid,
  4 procedures, 15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: **no warnings from
  these crates**.  The only non-manifest warnings shown are two pre-existing
  ones in the workspace dependency `ccx-cfd` (`manual_slice_fill`, too many
  arguments), which is outside this wave's scope.
* `rustfmt --edition 2024` applied to every touched file.

## 5. Remaining TRIAGE18 priorities

| priority | status | blocker / next step |
|---|---|---|
| 2. Coupled temperature–displacement (5) | **open** | no solver driver; `ccx-thermal` exposes only `thermal_expansion_vector`/`thermal_expansion_coupling`, not a stagger. `contact8/9` also need gap conductance. |
| 3. `*GAP CONDUCTANCE` + modal heat (6) | **open** | `heat.rs` has no contact interface matrix; `ccx_thermal::gap_conductance_interface` + contact state are available. `aircolumn/acou1/2` also stop on a singular acoustic heat matrix (node 261). |
| 4. `*MODEL CHANGE` (9) | **open** | needs birth/death replay of elements/contact (`ModelChangeKind`). |
| 5. Green/orientation sensitivity (10) | **open** | `ccx_opt` hooks are not wired into `sensitivity.rs`; `opt1/opt3` still print zero response blocks. |
| 6. User materials / `*CHANGE` | **open** | `MohrCoulomb::from_material`, `Ogden::from_material`, `SingleCrystal`, `ELASTIC_FIBER`, `*CHANGE PLASTIC/FRICTION/SURFACE BEHAVIOR` still unconnected in `nonlinear.rs`. |
| 7. Nonlinear dynamics/frequency (32) | **open** | geometric/material stiffness in `dynamic.rs`/`frequency.rs`. |
| 8. Cyclic modal, complex frequency, `thread`/`metalforming`, `*FEASIBLE DIRECTION`, `DCOUP3D`, buckling | **open** | unchanged from SOLVER32 §6; `thread` solver-side convergence remains the blocker. |

## 6. Files changed

* `crates/ccx-solver/src/elements.rs` — US3/U1 dof/context/stiffness/mass/
  results/body-force/pressure dispatch; two new unit tests.
* `crates/ccx-solver/src/lib.rs` — six-dof rotation transport for native user
  elements via `NodalResults::velocities`.
* `crates/ccx-solver/tests/elements.rs` — updated unsupported-kind contract.
* `crates/ccx-cli/src/main.rs` — six-dof DAT rewrite for `US3`/`U1`;
  trailing blank removed from the `DUCT` block.
