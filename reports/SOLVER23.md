# Solver wave 23 — membrane FRD, explicit schedule and CLI hand-offs

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli` and the membrane
group/tie formation of `rust/crates/ccx-expand`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Membranes in `.frd`

The current regression harness shows:

| deck | status | FRD |
|---|---|---|
| `membrane1` | **pass** | 178/178 lines, 32-node expanded mesh, 1 step/increment |
| `membrane2` | **pass** | 70/70 lines, 5-node `OUTPUT=2D` source mesh |
| `membrane3` | fail (52 small deviations) | 374/374 lines |

The old `602/178`, 7-increment, 18-node report is the **`expanded_frd_output`
owner-copy path**, which collapses the per-element membrane groups.  The CLI
keeps the corrected hand-off:

* `*NODE FILE,OUTPUT=3D` membranes write the raw expanded layer mesh/results
  (`membrane1`, `membrane3`); this is the only path that preserves the 32
  layer nodes and the per-element hinges.
* `OUTPUT=2D` membranes (`membrane2`) write the source mesh; the source
  `M3D3` stress block is filled in `ccx-cli` from the averaged expanded
  `C3D6` through-thickness points (Sxx/Syy/Sxy), so the Cauchy/Green values
  are no longer zero.

The remaining `membrane3` deviations are not line-count/mesh problems: the
displacement and main stress blocks match, but the `M3D8 -> C3D20`
middle-thickness `FORC` (the `gen3dboun` `u(n_2)=u(n)` reaction) and a few
small shear components at the mid-thickness nodes differ (52 lines, worst
10.27 % of the block maximum).  Adding the middle-node tie changes the
boundary bending stress toward the reference but over-constrains the C3D20R
reaction; it was reverted until the element/reaction hand-off is understood.

## 2. `shell3`

`shell_layer_blocks` already extracts the per-layer C3D20R blocks, but the
expanded `C3D20R` solver results are dominated by the reduced-integration
hourglass mode (layer stresses ~`-1.1e3` vs the reference `~-11`), and the
source shell DAT recovery still reports the equivalent-shell field.  Wiring
the blocks into the writer does not fix the numerical field; the C3D20R
hourglass/`l_stiffness` trade-off remains (`l_stiffness` reached ~101 % while
breaking `shell7rot`).  `shell3` is therefore unchanged (DAT/FRD fail).

## 3. Contact and explicit schedule

`ccx-input` keeps only the initial increment and the period of
`*DYNAMIC,EXPLICIT`; it discards the third (minimum) and fourth (maximum)
data-line values.  The CLI now recovers both from the raw deck and passes them
through `SolveOptions`:

* `explicit_min_increment`, `explicit_max_increment` in `ccx-solver`.
* `calcstabletimeincvol.f` behaviour: when a maximum is given, selective mass
  scaling lifts `dtvol` to it and the step uses exactly that maximum; a
  minimum below the stable estimate is used instead.
* `uniform_times` no longer adds a spurious last increment when
  `period/step` is an integer up to round-off.

Results:

| deck | before | after |
|---|---|---|
| `contact19` | 202 increments (one truncated/zero-time increment) | **200 increments**, 1837/1837 lines |
| `contact12` | first step `9.25e-9`, 703 lines | first step `1.0e-8`, 703 lines (2 size deviations) |
| `contact15/16/17` | first step `2.48e-8` | first step `2.5e-8` |
| `dyncubeexp` | pass | **pass** |

The explicit contact **displacements** still differ (20–33 % on
`contact15/16/17/19`): the massless proximal/active-set step is still the
missing physics, not the schedule.

## 4. CLI hand-offs

* `state_variables -> FRD`: `ccx-cli` now builds per-node `PE`/`DAM` vectors
  from the integration-point snapshots and merges them into the
  `FrdExtraResult` entries.  `damage1.frd` now contains the `PE` and `DAM`
  blocks.  The underlying damage solve still produces zero damage in the
  port (the DAT `DUCT` block is zero), so the numerical damage field remains
  wrong; the hand-off itself is in place.
* `expanded_error_on_source` with `OUTPUT=2D`: `simplebeampipe5` now takes
  its `ERROR` block from the expanded solid via
  `ccx_io::error_estimator::expanded_error_on_source`.  The block is present
  and finite; the residual is 1–28 % at some source nodes (the source
  fallback was a flat 58.1, max 4.19 %).  `ccx-io`'s layout test only pins the
  block structure, so this is a numerical estimator limitation outside the
  editable crates.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI, 16 expansion, 39 integration, 4 + 15 and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.

## 6. Remaining

1. `membrane3`: middle-thickness `FORC` reaction and the small mid-thickness
   shear components.
2. `shell3`: C3D20R hourglass/`l_results` layer stress hand-off.
3. Massless explicit contact active-set (`contact12/15/16/17/18/19`).
4. Damage state-variable solve (the FRD/DAT hand-off is wired, the data is
   zero), `thread`/`segment*`/`rotor*` runtime, sensitivity/frequency.
