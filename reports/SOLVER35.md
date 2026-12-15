# Solver wave 35 — CFD transforms, body forces and local output

Scope: `rust/crates/ccx-solver` (`fluid.rs`) + `rust/crates/ccx-cli`
(`main.rs`).  No edits to `ccx-model`, `ccx-input`, the element crates,
`ccx-io`, `ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`expand_integration.rs`.

## 1. Wired hooks from `ccx-cfd` wave 21

* **`*TRANSFORM` → `CfdLocalFrame`** (`fluid.rs::cfd_node_frames`):
  `Rectangular` uses `(e1, e2)` from the six values; `Cylindrical` uses point 1
  as origin and `point2 - point1` as axis (same as `transformatrix.f`).
* **Local boundary conditions** (`cfd_bcs`): prescribed velocity components on
  transformed nodes become `CfdBc::LocalVelocityComponent`, grouped by
  transform frame, local component and value.  Pressure/temperature stay
  scalar; untransformed nodes keep the existing global `Velocity`/`Wall`
  groups.
* **Local `*EQUATION`** (`cfd_constraints`): velocity terms on transformed
  nodes are expanded to the three global components with the local axes
  (`local_i = e_i · u_global`).  The global rows are reduced by Gaussian
  substitution so every dependent global dof is defined once (needed by the
  periodic `couseg` equations).  The first term of each `*EQUATION` row stays
  the dependent dof unless already eliminated, preserving the source MPC
  convention (`couette5` unchanged).
* **Body forces** (`cfd_body_force`): `*DLOAD` `CENTRIF` maps to
  `CfdBodyForce { omega_squared = omega2 * amplitude(time), axis_point,
  axis_direction }`; `GRAV` maps to `acceleration = magnitude * amplitude *
  direction`.  The amplitude is evaluated at the `*CFD` step time
  (`model.amplitude(name).value(time)`).  The solver calls
  `ccx_cfd::solve_steady_with_body_force`.
* **`*CFD` period**: `FluidDeck` scans the `tinc, tper` data line
  (`cfd_period`); the CFD step time is `start + tper` (needed for
  `coucylcent2`'s `A1` amplitude).
* **Local `.dat` output** (`ccx-cli::local_transform_dat_blocks`):
  `printoutnode.f` prints displacements/velocities/forces in the local
  `*TRANSFORM` frame unless the `*NODE PRINT` request has `GLOBAL=YES`.
  The `.dat` blocks are rotated back to local coordinates for those steps.
* **Unsupported CFD models**: `*CFD,COMPRESSIBLE` and `*CFD,SHALLOW WATER` are
  detected while scanning the deck and rejected before the incompressible
  solve with precise errors.

## 2. Results

| deck | before | after | time |
|---|---|---|---:|
| `coucyl` | pressure outer 0.897 (ref 2.439); velocities global instead of local printer | pressure 2.169 (ref 2.439); velocity max diff 5.3e-3; temperature diff 1.1e-2 | 0.22 s |
| `couseg` | pressure −8.19 (ref 2.442); velocities in global axes | pressure 1.297 (ref 1.652); velocity max diff 4.3e-3; temperature diff 2.7e-5; DAT lines 786/786 | 0.01 s |
| `coucylcent` | pressure 4.983 (ref 1.651) | pressure 1.312 (ref 1.651); velocity diff 3.8e-3; temperature diff 4.5e-5 | 0.21 s |
| `coucylcent2` | pressure 4.983 (ref 1.512) | time 0.08 + 0.8 amplitude applied; pressure 1.221 (ref 1.512) | 0.19 s |
| `coucylcomp` | temperature system singular (NaN) | error: `*CFD,COMPRESSIBLE: compressible CFD is not implemented ...` | 0.00 s |
| `cousegcomp` | temperature system singular (NaN) | same precise COMPRESSIBLE error | 0.00 s |
| `channelcbs` | error `invalid CFD properties rho=1000, mu=0` | error: `*CFD,SHALLOW WATER: shallow-water CFD is not implemented` | 0.00 s |
| `couette5`, `cou2d`, `poi2dturb` | pass | **pass** (no regression) | ≤0.2 s |

Remaining differences on the four running decks are the pressure block
(`0.29–0.35` absolute against block max `1.65–2.44`, and noisy node-to-node
pressure in `coucyl.frd`): the velocity and temperature fields match, but the
CBS pressure discretisation inside `ccx-cfd` (outside this wave's editable
crates) underestimates/flattens the centrifugal pressure rise (the `ccx-cfd`
`coucyl_deck` test already documented the same 0.34 difference).  No solver
hook remains that can close it.

`coucylcent2` is a transient `*CFD` step (`*CFD .08,.08`, initial velocity
zero); the solver still runs the steady operator with the amplitude evaluated
at `t=0.08` (a transient dispatch through `solve_cfd_with_body_force` produced
an unstable one-step temperature field, so it was not enabled).

The compressible/shallow decks now fail with a precise message; classifying
them as `Status::Unsupported` in the regression report additionally needs the
keyword list in `ccx-regression/src/features.rs`
(`COMPRESSIBLE`, `SHALLOW WATER`), which this wave cannot edit.

## 3. Tests / quality

* Four new unit tests in `fluid.rs::tests`:
  `cfd_compressible_and_shallow_water_are_flagged`,
  `cfd_bcs_use_local_components_on_transformed_nodes`,
  `cfd_constraints_rotate_local_periodic_equations`,
  `cfd_body_force_scales_with_amplitude_and_time`.
* `cargo test -p ccx-solver -p ccx-cli`: all green (30 CLI golden, 102 solver
  lib, 13 API, 5 tie, 10 elements, 16 expansion, 65 fluid, 4 procedures,
  15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the nine manifest warnings).
* `cargo fmt --all --check`: clean.

## 4. Files changed

* `crates/ccx-solver/src/fluid.rs` — transform frames, local BCs/constraints,
  body force + amplitude, `*CFD` period, compressible/shallow rejection,
  four unit tests.
* `crates/ccx-cli/src/main.rs` — local `*TRANSFORM` DAT output rotation.

## 5. Remaining priorities (unchanged)

`*MODEL CHANGE` completion (state/load semantics), coupled
temperature–displacement (HFL+S representation blocker), gap conductance +
modal heat, Green/orientation sensitivity, user materials, NL
dynamics/frequency, cyclic modal, complex frequency, `thread`/`metalforming`,
`*FEASIBLE DIRECTION`, `DCOUP3D`, buckling, `contact12` final increment,
`segment1` step-2 values, US3 thermal.
