# Solver wave 28 — explicit mass/first step, cyclic diameter, complex fallback

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli`, plus the nodal-diameter
helpers in `rust/crates/ccx-cyclic`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Contact first step: load, mass, predictor

### Load vector — correct

For `contact15` element 2, `*DLOAD 2,P5,100` on the 0.5 × 0.5 top face:

```text
nodes 23/24/27/28, z: -6.25 each
total                -25.0
```

The four consistent corner loads are exact; the 33 % first-output deficit is
not the load.

### Mass — diagonal (HRZ) explicit mass

The first output is one increment (`dt = 2.5e-8`).  With the consistent mass
the port gives `-3.2051e-5`; the row-sum lumped mass `-1.6026e-5`; the
**diagonal** of the consistent mass `-5.4087e-5`; reference `-4.8077e-5`.

The explicit driver now uses the **diagonal** mass (HRZ), which cuts the
first-step error from 33.3 % to **12.5 %**.  This is also the closest to
CalculiX's explicit `xmass` for this mesh (the row-sum is 3× too large at the
loaded face).

### Proximal path

`dynamic.rs` still dispatches `evaluate_massless_proximal` for pure
`TYPE=MASSLESS` jobs and writes the corrected `U_b` back into the state
(SOLVER27).  The first step is unchanged by penalty vs proximal, confirming
the mass/predictor diagnosis.

### Final contact status

With the diagonal mass the first displacement is within 12.5 %, but the
overall contact decks still fail:

| deck | FRD | DAT |
|---|---:|---:|
| `contact15` | 2.23e6 % | 2.21e4 % |
| `contact16` | 4.48e5 % | 7.18e3 % |
| `contact17` | 4.48e5 % | — |
| `contact19` | 7.18e3 % | — |

`contact3` golden and `dyncubeexp` remain green.

## 2. Cyclic nodal-diameter plumbing

The parser now exposes `Step::cyclic_mode_selection` (`NMIN/NMAX`).  Added:

* `ccx_cyclic::cyclic_equations_with_diameter(map, dofs, tol, k)`, using
  `R^k` (boxed matrix power) instead of the sector rotation `R`;
* `mpc::apply_cyclic_symmetry_with_diameter(model, definitions, k)`;
* `ccx-cli` now reads the step's `NMIN` and calls the diameter-aware version
  (the previous call always used `k = 1`).

`segment` runs in **58.3 s** (no timeout).  The diameter-2 coupling replaces
the in-phase one and moves the physical modes (e.g. mode 4 is
`5.19e14` vs reference `5.04e14`), but the first mode is still the sector's
axial rigid/translation mode (`1.43e3`) and the mode spacing/order does not
match (`2.91e13` vs reference `6.70e11`).  The reference also lists each
elastic eigenvalue twice (the cos/sin pair), so the full
`cyclicsymmetrymodels.f` seam/axis treatment or a complex-sector solve is
still required.

## 3. `*COMPLEX FREQUENCY`

The parser now stores `*COMPLEX FREQUENCY` in `Step::complex_frequency` and
sets `Procedure::Other`.  Previously the solver returned
`unsupported procedure Other` for `rotor`/`rotor3`.

Added `frequency::solve_complex_frequency_fallback`: the step runs the real
symmetric `K`/`M` eigenproblem (same modes as the preceding `*FREQUENCY`)
instead of erroring.  `rotor` now finishes in **96.9 s** with step 3 modes.
The true gyroscopic quadratic pencil (`ccx_dynamics::complex_eigen`,
`rotating_frame`) and its complex `.dat`/`.frd` output remain a follow-up.

## 4. Other priority items

* `thread`/`metalforming`: still >700 s (first-increment non-convergence).
* `shell3` layer hourglass, `membrane3` middle-node FORC, sensitivity
  `*FEASIBLE DIRECTION`/`DFDNFIL`: unchanged.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI golden, 16 expansion, 39 integration, 4 + 15 and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand -p ccx-cyclic`:
  no warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.
