# Solver wave 29 — LayeredShell stiffness/results, explicit first step, cyclic/complex

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli`, plus the
nodal-diameter helpers in `rust/crates/ccx-cyclic`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. `shell3` — `ExpandedKind::LayeredShell`

`elements.rs` now detects an expanded **composite** shell: an expanded
`C3D20R` whose `ExpansionOrigin::source_element` has more than one layer
brick in `Model::expansion_origins`.  For those elements:

* stiffness → `ccx_fem::l_stiffness_into` with
  `ExpandedContext { kind: LayeredShell, thickness: layer thickness,
  normals: [origin.normal; expanded_source_nodes] }` (rank-54 hourglass);
* results → `ccx_fem::l_results` (hourglass projected out before stress
  recovery).

Monolithic shells keep `ExpandedKind::Shell` (the generic solid path), so
`shell7`/`shell7rot` are untouched.

| deck | before | after |
|---|---:|---:|
| `shell3` DAT | **5911 %** | **101.15 %** |
| `shell3` FRD | **439 %** | **101.82 %** |
| `shell7rot` FRD | 0.613 % | **0.613 %** |
| `shell7` FRD | 0.613 % | **0.613 %** |

The LayeredShell hourglass is active and improves `shell3` by ~60×.  The
remaining first deviation is a layer stress (`5.04` vs `-437.9`), and the
free-end mid-side nodes still recover zero displacement (`3.99e-6` in the
reference).  The composite pressure mapping is the next suspect: swapping
the outer-layer slot (`slots.first()` → `slots.last()`) made the DAT error
717 % instead of 101 %, so the current slot/face combination was kept.
`ccx-expand`'s `remap_dloads` applies the composite `ShellFace(1)` pressure
to `slots.first()` on face `S2` with a sign flip; matching the source outer
surface needs the correct layer slot/face orientation.

## 2. Explicit contact first step

The explicit driver now uses the **diagonal (HRZ)** mass of the consistent
matrix; the first output was:

| mass | first `u_z` |
|---|---:|
| reference | `-4.8077e-5` |
| consistent | `-3.2051e-5` (33 % low) |
| row-sum lumped | `-1.6026e-5` |
| **diagonal (current)** | **`-5.4087e-5`** (12.5 % high) |

The `*DLOAD 2,P5,100` vector is exact (`-6.25` on the four top nodes, total
`-25`).  The proximal path (`evaluate_massless_proximal`, `U_b`, `lambda`)
remains integrated; the first step is identical with penalty/proximal, so
the residual 12.5 % is the **first-step mass/predictor/contact** response.
The contact decks still fail overall (`contact15` FRD `2.23e6 %`,
`contact16` `4.48e5 %`, `contact19` `7.18e3 %`); `contact3` golden and
`dyncubeexp` remain green.

## 3. Cyclic nodal diameter

Added `ccx_cyclic::cyclic_equations_with_diameter` (`R^k`) and
`mpc::apply_cyclic_symmetry_with_diameter`; the CLI now applies the step's
`NMIN` instead of always `k=1`.  `segment` runs in **58.3 s** and the
physical modes move (e.g. mode 4 `5.19e14` vs reference `5.04e14`), but the
first mode is still the sector's axial rigid/translation mode (`1.43e3`) and
the reference's cos/sin pairs/axis seam treatment are missing.  The full
`cyclicsymmetrymodels.f` (or complex-sector) treatment is still required.

## 4. `*COMPLEX FREQUENCY`

The parser now marks the step as `Procedure::Other` with
`Step::complex_frequency`.  Added `solve_complex_frequency_fallback` (real
symmetric `K`/`M` modes) so `rotor`/`rotor3` no longer error; `rotor` runs
in **96.9 s**.  The true gyroscopic quadratic pencil
(`ccx_dynamics::complex_eigen`/`rotating_frame`) and complex output remain
the follow-up.

## 5. Remaining

* `shell3` composite pressure/layer slot and the free-end mid-side output.
* `contact15/16/17/19` mass/predictor/contact response.
* `segment*` cos/sin and seam/axis cyclic treatment.
* `rotor*` true complex eigen + output.
* `thread`/`metalforming`, sensitivity, `membrane3`.

## 6. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI golden, 16 expansion, 39 integration, 4 + 15 and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand -p ccx-cyclic`:
  no warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.
