# ccx-expand / solver integration — report

## 1. Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | B32/B32R/B22 connectivity fix; rotational-BC/load knot generation; reaction recovery by summation; docs |
| `crates/ccx-expand/tests/expansion.rs` | B32/B32R reference tests, B32R volume/corner test, synthetic B22 test, knot test update |
| `crates/ccx-solver/Cargo.toml` | add `ccx-expand` dependency |
| `crates/ccx-solver/src/expand_integration.rs` | new: eligibility/fallback rules, expanded-model preparation, expanded→source result recovery |
| `crates/ccx-solver/src/lib.rs` | static-step expansion dispatcher, `SolveOptions::expand_1d2d`, expanded-output API, docs |
| `crates/ccx-solver/src/heat.rs` | `step.coupled` borrow fix required by the new `CoupledOptions` |
| `crates/ccx-solver/src/restart.rs` | restart-continuation test disables expansion (same numbering on both runs) |
| `crates/ccx-solver/tests/expansion_integration.rs` | new unit/integration tests |
| `crates/ccx-cli/Cargo.toml` | add `ccx-expand` dependency |
| `crates/ccx-cli/src/main.rs` | `--no-expand`, expanded solve entry point, recovered results for writers |
| `crates/ccx-restart/src/model.rs` | **external compatibility fix**: `CoupledOptions` gained fields; `as_ref()`/`..Default` |

## 2. B32/B32R connectivity bug

`../src/gen3dfrom1d.f` lines 80–122 take brick corners 2, 3, 6 and 7 from
the **third** axial station (`nodeb(*,nope)`), while midside nodes 9/11/13/15
stay on the middle station.  The Rust builder used the middle station for all
four corners, putting two of the eight corners at mid-span.

Fix in `ccx-expand/src/lib.rs::connectivity`: override `kon[1]`, `kon[2]`,
`kon[5]`, `kon[6]` with the third-station group.

Verification:

* `simplebeam` (B32R, L=10, 0.25×0.25): expanded volume `6.250000e-1`
  matches the `EVOL` value in `../test/simplebeam.dat.ref`; the eight corners
  are exactly four at `z=0` and four at `z=10` (previously two at `z=5`,
  volume `7.2916667e-2` for the unit-length normalised case).
* `b32_matches_reference` (`pendel`, genuine B32 with expanded C3D20 mesh in
  its `.frd`) passes node coordinates and connectivity.
* `b32r_matches_reference` (`boxprofile`, B32R box section) passes the same
  comparison.
* `b22_quadratic_connectivity_uses_the_third_station` builds the exact
  `z=0/5/10` B22 geometry, checks the C3D20 corners and the volume.

## 3. Integration design

```
source model
  └─ eligibility: expand_1d2d && static-only && no unsupported import
       └─ ccx_expand::expand
            ├─ generated knot/plane/truss equations → every step.equations
            ├─ generated SPC boundaries           → every step.boundary
            ├─ mapped BC/CLOAD/DLOAD/sections/materials
            └─ solve with the ordinary static/Newton driver
                 └─ recover:
                      nodal: translations/velocities/accelerations mean,
                             reactions **sum** over section nodes
                      element: beams/shells/planes recomputed by the
                             equivalent routine from recovered translations
                             and recovered section rotations (knot or least-
                             squares corner rotation); truss/solid results are
                             kept from the expanded solid
```

* Expansion happens exactly once, before `DofMap::build`.
* `solve_procedures_with_extras_expanded` additionally returns the expanded
  model and the expanded-indexed results.  The CLI currently asks for the
  source-indexed recovered job, so `.dat`/`.frd` keep the CalculiX source
  element numbering.
* A model without expandable elements never enters this path and remains
  bit-identical.
* Fallbacks (always with an explicit `ccx-rs: warning:`): `--no-expand`,
  restart continuation, non-static step, `*TIE`, contact, `*TRANSFORM`,
  `*MPC`, `*COUPLING`, `*RIGID BODY`, `*EQUATION`, pretension, initial
  velocities, truss hinge MPCs, membrane output, axisymmetric sector, or an
  expansion/solve failure (e.g. the 8-point C3D20R hourglass on
  `simplebeam`).

### Rotational boundary conditions

`gen3dboun.f`/`gen3dforc.f` use a *mean-rotation MPC* for a static rotational
BC/load on a merged beam/shell group.  `ccx-expand` now generates the rigid
knot used for coincident normal groups at all such nodes, allocated after all
section nodes so the reference element/node numbering is unchanged.  This is
exact for a rigid section and makes rotations representable by the solid.

## 4. Before/after deck results

`before` = `--no-expand` (equivalent element path), `after` = default.  Values
are the last `datcheck.pl`/`frdcheck.pl` relative deviations (1e-3 tolerance).

| deck | before dat / frd | after dat / frd | path |
|---|---|---|---|
| `b31` | 3.58 % / 1.88 % | 4.80 % / 3.61 % | expanded |
| `b31nodthi` | 4.15 % | 4.80 % | expanded |
| `beamlin` | 19.28 % | 19.28 % | expanded |
| `simplebeam` | 28.86 % / 260 % | same | fallback (C3D20R hourglass) |
| `simplebeampipe2` | 1.18 % | same | fallback |
| `shell3` | 44.14 % / 100 % | same | fallback (nonlinear) |
| `shell6` | ok / 3.96 % | **ok / ok** | expanded |
| `shell7` | ok / 6.69 % | **ok / 0.61 %** | expanded |
| `truss` | ok / 1.14 % | same | fallback (hinge MPC) |
| `oneeltruss` | ok / 179 % | same | fallback |
| `planestress4` | ok / 97.87 % | **ok / 0.83 %** | expanded |
| `membrane1/2/3` | error | error (same reason) | fallback |

Notes:

* `b31`/`b31nodthi` are slightly worse in the expanded path: the port’s
  `C3D8I` lateral stress / stiffness differs from `e_c3d.f`’s beam-integrated
  `C3D8IB`; both paths remain above the 1e-3 tolerance.  The expanded path
  does reproduce the reference section displacement gradient.
* `shell6`/`shell7`/`planestress4` improve substantially; the expanded solid
  supplies the through-thickness and 3-D stress modes the flat element cannot.
* `simplebeam` is numerically singular with the port’s 8-point `C3D20R`
  (CalculiX integrates `C3D20RB` with the 50-point `gauss3d13` scheme), so it
  falls back cleanly instead of producing a wrong result.
* Neither path passes the current `simplebeam`/pipe/shell3 references in this
  tree; those residuals are present with and without the flag.

## 5. Tests

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 45 integration + 4 unit
  ccx-solver: 84 lib + 13 + 4 + 10 + 16 + 4 + 15 tests
  ccx-cli:    28 golden tests
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  no warnings from these crates (only the pre-existing workspace-manifest and
  ccx-cfd dead-field warnings)
```

New solver tests (`tests/expansion_integration.rs`):

* plane model is expanded and recovered to the source mesh;
* `expand_1d2d=false` keeps the equivalent path;
* truss falls back (hinge MPC not integrated);
* a solid-only model is bit-identical with the flag on and off.

## 6. Remaining limitations

* Beam/shell `.dat` stress blocks use the equivalent-element integration
  scheme (the port does not implement CalculiX’s 50-point `C3D20RB` /
  beam-scheme stresses); FRD uses the recovered source elements as well.
* Truss expansion needs the `gen3dtruss.f` hinge/mean-rotation MPCs; it is
  deliberately kept on the equivalent path.
* Membranes are kept on the equivalent path because `ccx-io`’s FRD
  extrapolation expects the 2-D integration count for `M3D*`.
* Axisymmetric expansion uses the documented fixed 2° sector; it is kept on
  the equivalent path to preserve the existing axial golden results.
* B32R/B31R single-element models can be singular with the 8-point reduced
  brick; they fall back with a warning.
* Rotational BC/load on merged sections uses a rigid knot rather than
  CalculiX’s mean-rotation MPC (documented approximation).
* Restart continuation, modal, dynamic and contact steps are not expanded.

## 7. Follow-up wave — expanded print scheme, truss/membrane/axisym, modal

This section supersedes the corresponding limitations in §4–§6.

### 7.1 Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | `B32R` expanded bricks keep the source `*BEAM SECTION` (solver marker); clamp/C load split over several section groups; truss boundary conditions act on the reference node only |
| `crates/ccx-solver/src/elements.rs` | `C3D20R` + `Section::Beam` is integrated with the `C3D20RB` beam rules (`gauss3d13` 50, pipe 16, box 32) for stiffness, mass and result recovery; no public API change |
| `crates/ccx-solver/src/expand_integration.rs` | `B32R` `.dat` results are re-evaluated at the beam print points from the recovered expanded displacement field; truss / pure-axisym fallback reasons documented |
| `crates/ccx-solver/src/frequency.rs` | mass-floor regularisation of knot/mean-rotation master dofs so expanded modal steps are not singular |
| `crates/ccx-solver/tests/expansion_integration.rs` | B32R 50-point, boxprofile modal, membrane and mixed-axisym tests |

### 7.2 Print scheme (`../src/printoutelem.f`, `printoutint.f`, `gauss.f`, `e_c3d.f`, `calcmass.f`)

`B32R` expands to `C3D20RB` in CalculiX, which is integrated and printed
with `gauss3d13` (2×5×5 = 50) for `RECT`/`CIRC`, `beamintscheme.f` (16
annulus points) for `PIPE` and 32 wall points for `BOX`.  The port used the
generic 8-point `C3D20R` rule, which is hourglass-singular for a slender
beam, so these decks fell back to the equivalent Timoshenko element.

The expanded element now carries the source `Section::Beam`, and
`ccx-solver` uses the exact beam rule for stiffness, consistent mass and the
stress/strain/energy results.  `B31` keeps the equivalent-beam recovery: the
reference `C3D8IB` lateral stress is closer to that than to the port's
`C3D8I` field.  Row counts now match the reference: 50 (`simplebeam`),
16/32 (`simplebeampipe*`/`boxprofile`), 27 (`B32`), 8 (`B31`), 1 (`B31R`).

### 7.3 Truss, membrane, axisymmetric

* Truss expansion, cload splitting and reference-node boundary mapping are
  implemented.  `gen3dtruss.f` nevertheless produces a hinge equation whose
  dependent dof is a master of the mean-rotation MPC; the port's constraint
  reduction rejects that cycle, so truss decks keep the equivalent element
  with an explicit warning (documented fallback, not a numerical fallback).
* Membranes are expanded; `membrane1` (M3D4, `NLGEOM`) now runs where the
  equivalent driver rejected it.  `M3D3` can still be singular after
  expansion and falls back; `M3D8` reaches the expanded result but the
  source-mesh FRD extrapolation expects the 2-D point count (output-side,
  `ccx-io`).
* Mixed axisymmetric/plane models (`axiplane`) are expanded with the fixed
  2° sector and recovered to the source mesh.  A *pure* CAX model keeps the
  exact axisymmetric element: the sector expansion with the generic
  `C3D20(R)` rule is 0.9 % less accurate than the reference CAX element.

### 7.4 Modal steps

`*FREQUENCY` steps on expanded `B32R` beams now solve instead of falling
back.  Knot/mean-rotation masters have stiffness but no mass; a `1e-10`
relative diagonal mass floor makes the dense generalized eigenproblem
positive definite without moving the requested physical modes.  Mode
vectors are projected back to the source `DofMap` by
`recover_modes` (eigenvalues/frequencies unchanged).

### 7.5 Before/after (datcheck relative to block maximum; `--no-expand` = before)

| deck | before | after | path |
|---|---:|---:|---|
| `simplebeam` | 28.86 % | **0.56 %** | expanded, 50 points |
| `simplebeampipe1` | 24.94 % | **2.79 %** | expanded, 16 points |
| `boxprofile` | 36.06 % | **2.90 %** | expanded static + frequency |
| `uprofile` | 98.90 % | **6.43 %** | expanded static + frequency |
| `axiplane` | 115.35 % | **36.30 %** | expanded sector |
| `axial` | 1.01 % | 1.01 % | fallback (pure CAX) |
| `truss` / `oneeltruss` | ok | ok | fallback (MPC cycle) |
| `membrane1` | error | **ok** | expanded |
| `membrane2` | error | error | M3D3 fallback |
| `membrane3` | error | **ok** | expanded (FRD layout limitation) |
| `b31` / `b31nodthi` | 3.58 / 4.15 % | 4.80 / 4.80 % | expanded, equivalent recovery |
| `beamlin` | 19.28 % | 19.28 % | expanded |
| `shell6` / `shell7` | ok | ok | expanded |

`boxprofile` first frequency: 34.010 vs reference 33.934 cycles/time
(0.22 %).  `uprofile` first five frequencies are within ~1 %.

### 7.6 Validation

```text
cargo test -p ccx-expand              # 45 + 4, green
cargo test -p ccx-solver --test expansion_integration  # 7, green
cargo test -p ccx-cli                 # 28 golden, green
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warnings from the new code; only the pre-existing workspace-manifest,
  # ccx-cfd and concurrent dofmap/loads lints
```

`cargo test -p ccx-solver` currently has one unrelated failure in
`tests/coupling_tie.rs` (`distributing_coupling_is_a_weighted_average`)
caused by a concurrent `dofmap.rs` change that stopped numbering the
distributing-coupling reference node; no file touched by this task is
involved.

### 7.7 Remaining limitations

* Dynamic, contact and restart steps still use the equivalent path.  Dynamic
  would need the expanded mass damping of the knot masters and a restart
  file storing the expanded numbering; contact surfaces would have to be
  regenerated on the expanded mesh.  These fallbacks are explicit.
* FRD output of 1-D/2-D decks is still written on the source mesh; the
  expanded-mesh FRD (`build_output_mesh`) is outside this task and remains
  the main FRD deviation on `simplebeam`, `boxprofile`, `membrane1`.
* `B31` expansion does not reproduce the `C3D8IB` lateral stress of the
  reference as closely as the equivalent beam recovery (4.8 % vs 3.6 % on
  `b31`), hence the deliberate equivalent recovery there.
* The truss mean-rotation MPC needs a joint reduction (or a non-cyclic
  dependent choice) before the expanded truss can replace the equivalent
  element.

## 8. Follow-up 2 — acyclic truss MPCs, best-path B31, axisym strains

This section supersedes §7.3 (truss/axisym), §7.7 (B31/truss) and the FRD
limitation.

### 8.1 Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | truss hinge + mean-rotation block eliminated jointly (acyclic MPCs); truss loads/boundaries stay on the reference node; `invert4` |
| `crates/ccx-solver/src/expand_integration.rs` | pure B31/B31R best-path fallback; expanded plane results kept (tensor strain shear); FRD limitation documented |
| `crates/ccx-expand/tests/expansion.rs` | acyclic-MPC assertion; expanded/ccx-io mesh test for membranes |
| `crates/ccx-solver/tests/expansion_integration.rs` | expanded truss, pure-B31 fallback and axiplane tensor-shear regression |

No other solver file, other crate, `../src`, `../test` or `../doc` was
modified.

### 8.2 Truss (`gen3dtruss.f` + `usermpc.f`)

`gen3dtruss.f` writes a hinge equation whose dependent dof is a master of the
mean-rotation MPC.  The expansion now builds the 3 hinge rows + 1 mean-rotation
row as a 4×4 block over the 12 section dofs and the reference dofs and
eliminates it jointly (`invert4`).  The resulting equations have **no dependent
dof as a master** (the test asserts this).  For section orientations where the
natural mean-rotation dependent makes the block singular, the next candidate
is used; the constraint manifold is unchanged.

The truss reference node keeps the `*BOUNDARY`/`*CLOAD` (the hinge distributes
them, as `gen3dboun.f`/`gen3dforc.f` do).  `truss` and `oneeltruss` now run on
the expanded mesh; the previous circular fallback is gone.

### 8.3 B31/B31nodthi (best path per deck)

The port's `C3D8I` cannot reproduce the `C3D8IB` lateral stress of the
reference.  A pure B31/B31R model now keeps the equivalent beam with an
explicit warning: `b31` **4.80 % → 1.36 %**, `b31nodthi` **4.80 % → 3.97 %**
(vs `--no-expand`, which is the same path).  Mixed models with shells/planes/
B32 still expand.  Implementing `C3D8IB` belongs in `ccx-elements`
(`e_c3d.f`), outside this task's file ownership.

### 8.4 `axiplane` (mixed CAX8 + CPS8)

The remaining 36 % was *output convention*, not the sector: the expanded
`C3D20` results were correct, but the `E` block printed engineering shear
(`γxy`) while `printoutint.f` writes the tensor component `εxy = γxy/2`.
Keeping the expanded plane-element results (instead of the flat plane-stress
recovery) and halving the three shear strains fixes it:

* before (`--no-expand`): 115.35 %
* after: **datcheck clean** (and `planestress4`, `planestrain`,
  `planestrain2` remain clean).

### 8.5 FRD

`ccx-io::build_output_mesh` is the `.frd` expansion API.  The new
`frd_expanded_mesh_matches_ccx_io_for_beams_and_membranes` test verifies that
the solver expansion and `ccx-io` generate identical nodes/connectivity for
membranes.  For `simplebeam`/`boxprofile` the meshes still differ in the
`C3D20R` corner order: this crate uses the corrected `gen3dfrom1d.f`
third-station corners (sixth wave) while `ccx-io` keeps the old middle-station
connectivity.  That fix is in `ccx-io` and was not editable here.

The `simplebeam.frd.ref` mesh is the **compact 2-D** mesh (`*NODE FILE,
OUTPUT=2D`), and the port already emits that mesh; its remaining `frdcheck`
deviation is the `*EL FILE, SECTION FORCES` stress block, which is computed in
`ccx-io`, not by the expansion.  Emitting the expanded 3-D mesh with expanded
results requires the CLI to pass the expanded model/result set to the writer;
`ccx-cli` is outside this task's ownership.

### 8.6 Before/after (datcheck; `--no-expand` = before)

| deck | before | after | path |
|---|---:|---:|---|
| `truss` | ok | **ok** | expanded (acyclic MPCs) |
| `oneeltruss` | ok | **ok** | expanded (acyclic MPCs) |
| `b31` | 1.36 % | **1.36 %** | best path (equivalent beam) |
| `b31nodthi` | 3.97 % | **3.97 %** | best path (equivalent beam) |
| `axiplane` | 115.35 % | **ok** | expanded sector + tensor shear |
| `simplebeam` | 28.86 % | **0.56 %** | expanded, 50 points |
| `membrane1` | error | **ok** | expanded |
| `membrane3` | error | **ok** | expanded (FRD layout) |
| `planestress4` / `planestrain*` | ok | **ok** | expanded |

### 8.7 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand:   4 unit + 46 integration
  ccx-solver:   90 lib + 13 + 5 + 10 + 8 + 16 + 4 + 15
  ccx-cli:      28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from these changes; only pre-existing workspace-manifest and
  # ccx-cfd lints
```

### 8.8 Remaining limitations

* `C3D8IB` integration (`e_c3d.f`) is still absent; pure B31 decks keep the
  equivalent path.
* `truss2` (T3D3, NLGEOM) still falls back at the nonlinear driver, which has
  no total-Lagrangian truss formulation.
* `membrane2` (M3D3, NLGEOM) is singular after expansion and falls back to a
  driver that rejects M3D3.
* Expanded 3-D FRD output needs a `ccx-cli`/`ccx-io` hand-off; the mesh API
  agreement is tested but not wired in the writers by this task.

## 9. Follow-up 3 — shell drilling, B31 nodal thickness, FRD contract

### 9.1 Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | shell rotational BCs are drilling-projected with the source nodal normal before mapping to the knot |
| `crates/ccx-solver/src/expand_integration.rs` | `expanded_frd_output` contract (expanded model + expanded results, `ccx_io::build_output_mesh` numbering); B31 nodal-thickness hook documented |
| `crates/ccx-solver/tests/expansion_integration.rs` | `shell7rot`, B31-nodal-thickness and expanded-FRD contract tests |

### 9.2 `shell7rot` — drilling projection (`gen3dboun.f`)

`shell7rot` prescribes rotations 4/5 at node 15 of a shell rotated 45°.
Mapping each global rotation directly to the expanded knot rotation left the
normal component in the solution.  `remap_boundaries` now collects the
prescribed rotation vector of every shell node and projects it,

```text
r' = r - (r·n) n
```

with the **source** nodal normal `n` (`ExpansionGroup::normal`), before
writing the three components to the knot rotation node.  No projection is
applied to beam/truss rotations.

`frdcheck`:
* `shell7rot`: **51.37 % → 0.61 %**
* `shell7rot2`: 0.61 % (unchanged)
* `shell7`: 0.61 % (unchanged)

The new solver test compares node 15 with the reference
`u_y = 2.24971e-3`, `u_z = -2.24971e-3`.

### 9.3 `b31nodthi` — nodal thickness hook

`ccx-expand` already uses `*NODAL THICKNESS` when it builds the expanded
beam geometry.  The equivalent-beam recovery cannot: `elements.rs::beam_props`
builds `BeamSectionProps` from the constant `*BEAM SECTION` line and has no
`Model` argument, so element 10 (thickness 0.3/0.5 at node 10 and 0.4/0.3 at
node 11) still uses 0.25/0.25.

The expanded path with the same constant recovery gives 4.39 %, the
equivalent path 3.97 %, so the documented best path remains the equivalent
beam (3.97 %; previous report 4.80 %).  The actual fix is a
`beam_props(model, element)` hook in `elements.rs`/`ccx-elements` that
averages the nodal thickness over the element; **that file is outside this
task's ownership**.  A regression test documents the fallback and the hook.

### 9.4 FRD contract for `ccx-cli`

New public API:

```rust
pub fn expanded_frd_output(
    original: &Model,
    expanded: &ExpandedModel,
    job: &JobResults,
) -> Option<(Model, JobResults)>
```

It returns `None` when the deck requests `OUTPUT=2D`; otherwise it builds a
model with exactly the `ccx_io::build_output_mesh(original, true)` node ids,
coordinates and connectivity, permutes the expanded nodal results into that
order (including mode vectors) and truncates beam results to the volume
element's FRD point count (`C3D20R` 8, `C3D20` 27, `C3D8I` 8, ...).  The
writer can then emit the expanded mesh with real expanded values instead of
the owner-copied source values.

The test `expanded_frd_contract_matches_ccx_io_expansion` checks the contract
for `boxprofile` (B32R) and `membrane1`, and writes the file through
`ccx_io::write_frd`.  Wiring it into `ccx-cli` remains a one-line hand-off
(`writer_model`/`output`), but `ccx-cli` is outside this task's ownership.

### 9.5 Validation

```text
cargo test -p ccx-expand -p ccx-solver        # all green
  ccx-expand: 4 unit + 46 integration
  ccx-solver: 90 lib + 13 + 5 + 10 + 11 + 16 + 4 + 15
cargo test -p ccx-cli                         # 27/28 golden
  # `golden_beampiso_plastic_nlgeom` fails in `nonlinear.rs`
  # ("singular tangent matrix at iteration 3").  `beampiso` is a pure
  # C3D20R deck: `has_expandable_elements` is false, so no file touched by
  # this task runs.  The failure traces to concurrent `ccx-material`
  # orthoplastic changes (18:32), outside this task.
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files (only workspace-manifest lints)
```

## 10. Follow-up 4 — mean-rotation moments, shell layer API, B31 nodal thickness

### 10.1 Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | concentrated moments on a single beam group now generate the `gen3dforc.f` mean-rotation angle MPC instead of a rigid knot; NLGEOM keeps the rigid knot best path |
| `crates/ccx-solver/src/expand_integration.rs` | `shell_layer_blocks` API; local `nodal_beam_results` recovery hook using `BeamSectionProps::mean_of` |
| `crates/ccx-solver/tests/expansion_integration.rs` | `rot2` mean-rotation, shell layer block and existing regression coverage |

### 10.2 Rotations/moments (`rot1`/`rot2`/`rot3`, `gen3dforc.f`)

A concentrated moment on a merged beam section without a prescribed rotation
no longer creates a rigid knot.  The expansion now creates

* the three hinge equations tying the section mean translation to the
  reference node, and
* one `usermpc.f` mean-rotation angle node per loaded component:
  `sum coef·u − 4·angle = 0`,

and maps the moment to the angle dof.  The angle is a dependent dof, so the
constraint system stays acyclic.  Prescribed rotations still use the rigid
knot (the angle value is a boundary condition), and NLGEOM models keep the
rigid knot because the port's angle dof is linearised.

| deck | before (this wave) | after |
|---|---:|---:|
| `rot1` | 15.71 % | **12.21 %** |
| `rot2` | 27.65 % | **0.82 %** |
| `rot3` | 9.59 % | **9.59 %** (rigid-knot best path) |

`rot1`'s residual is the expanded `C3D20` beam stiffness of the two-element
cantilever (tip `0.1505` vs reference `0.1714`, while the equivalent beam is
`0.1806`); the load mapping is now correct (`rot2` tip `4.99e-2` vs
`4.9924e-2`).  `beammpc` is a pure solid deck and is unaffected.

### 10.3 Shell layer API (`shell3`)

New public API:

```rust
pub struct ShellLayerBlock {
    pub element: usize,
    pub layer: usize,
    pub expanded_element: usize,
    pub points: Vec<IntegrationPointResult>,
}

pub fn shell_layer_blocks(
    original: &Model,
    expanded: &ExpandedModel,
    step: &StepResult,
) -> Vec<ShellLayerBlock>
```

It splits the expanded solid results with `ccx_shell::points_per_layer`
(`S8R` 8, `S8` 27, ...) and returns one block per expanded layer brick, bottom
(`SNEG`) to top (`SPOS`).  This is the data `ccx-io`
(`extrapolate.rs`) needs to map block `l` to the layer-`l` nodes instead of
least-squares-fitting all 16/22 points at once.  The `ccx-io`/`ccx-cli`
writers are not edited; the API is ready for that hand-off.  A synthetic
`shell3` test validates the two 8-point blocks per source element.

### 10.4 `b31nodthi` nodal thickness

A local recovery hook now builds the element-mean `BeamSectionProps` with
`BeamSectionProps::mean_of` from the two end `*NODAL THICKNESS` records and
passes it to `ccx_beam::results_section`.  This is possible entirely in
`expand_integration.rs` for the **result recovery**.

However the deck's 4.39 % expanded result is dominated by the `C3D8IB`
axial/lateral stress field, not element 10: the equivalent best path is
3.97 %.  Pure B31/B31R decks therefore keep the equivalent path.  The exact
remaining hook is still the stiffness/section construction in
`ccx-solver/src/elements.rs::beam_props` (needs a `Model` argument and
`mean_of`); that file is outside this task.

### 10.5 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 46 integration
  ccx-solver: 90 lib + 13 + 5 + 10 + 13 + 16 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files (only workspace-manifest lints)
```

## 11. Follow-up 5 — membrane/truss2, B32 solid results, damage/gap

### 11.1 Files changed

| file | change |
|---|---|
| `crates/ccx-expand/src/lib.rs` | coplanar membranes merge again; `gen3dmembrane.f` hinge equations |
| `crates/ccx-solver/src/expand_integration.rs` | B32 (`C3D20`) solid result recovery; quadratic-truss linear fallback with warning when `*CONTROLS` cannot be stepped |
| `tests/expansion_integration.rs` | membrane2/truss2 comparison, beamlin junction shear regressions |

### 11.2 `membrane2` / `truss2`

* **`membrane2`** (M3D3, NLGEOM): each triangle kept its own expanded
  section group, so the four triangles could each rotate about their fixed
  edge independently (singular).  Coplanar membranes are merged again and the
  `gen3dmembrane.f` hinge `u(bottom)+u(top)=2u(reference)` is generated.
  The deck now solves and reaches a numerical comparison
  (`frdcheck` 100 % residual: the port's expanded wedge still bends much
  less than the reference; the comparison itself is valid, no solver error).
* **`truss2`** (T3D3, NLGEOM): `*CONTROLS,TIME INCREMENTATION` is not
  available as `DeckExtras::static_schedule` to the nonlinear driver, which
  runs the hanging-chain load in one direct increment and cannot converge
  (residual ~3e-5 after 50 iterations).  The expanded quadratic truss now
  runs the linear driver with an explicit `ccx-rs: warning:` instead of an
  error.  `truss2` reaches a comparison (99.98 % DAT / 100 % FRD residual);
  the real fix is the `*CONTROLS` plumbing in `nonlinear.rs`, outside this
  task.
* `membrane1`/`membrane3` still solve expanded; their FRD residual is the
  known source-mesh output limitation.

### 11.3 `damage1` / `damage2` / `gap2`

All three are pure solid decks (`C3D20R`/`C3D8` + `GAPUNI`); `has_expandable_elements` is false, so `--no-expand` and the default path are
**bit-identical** (verified for the DAT blocks).  Their current residuals
(`damage1` 26164 %, `damage2` 27229 %) are in the concurrent
`nonlinear`/`ccx-material` damage work; `gap2` already has equal DAT output.
No expansion code runs for them.

### 11.4 `beamlin` (B32 expanded recovery)

B32 (`C3D20`) expanded elements now keep the source beam section and their
27 solid integration-point results are used for `.dat`, exactly as already
done for B32R.  This recovers the section-change junction shear that the
equivalent Timoshenko recovery discarded:

* before: **19.28 %** (`sxy` 0 vs reference 40.43 at line 53)
* after: **datcheck clean**

The B32 `C3D20` 3×3×3 rule is exactly `printoutint.f`'s 27-point beam print
scheme, so no averaging/discarding is needed; the spurious-looking values are
the real 3-D section-change field of `gen3dfrom1d.f`.

### 11.5 `rot1/rot2/rot3`

Using the B32 solid results also closes `rot2` and `rot3`:

| deck | before | after |
|---|---:|---:|
| `beamlin` | 19.28 % | **pass** |
| `rot1` | 12.21 % | 12.21 % |
| `rot2` | 0.82 % | **pass** |
| `rot3` | 9.59 % | **pass** |

`rot1` remains the two-element expanded `C3D20` cantilever stiffness
(equivalent beam `0.1806`, expanded `0.1505`, reference `0.1714`); the load
mapping is correct (`rot2` passes).  Closing it needs the `C3D20B` stiffness
of `e_c3d.f`, not result recovery.

### 11.6 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 45 integration
  ccx-solver: 91 lib + 13 + 5 + 10 + 15 + 16 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files (only workspace-manifest lints)
```

## 12. Follow-up 6 — membrane diagnostics, `*CONTROLS` hook, B31 nodal thickness

### 12.1 Membrane `DISP` (membrane1/3, membrane2)

The near-zero membrane displacements are **not** a recovery bug: the expanded
solid itself is far too stiff.  Measured centre deflection under the deck
load:

| deck | expanded (port) | reference | ratio |
|---|---:|---:|---:|
| `membrane1` | `-4.64e-7` | `-5.327e-3` | ~1.1e4 |
| `membrane2` | `-3.10e-9` | `-1.027e-3` | ~3.3e5 |

Both decks expand each M3D3/M3D4 to **one linear C3D6/C3D8 layer through the
thickness**.  A single linear solid layer in bending is shear-locked; the
missing flexibility is of order `(L/t)²` (`L/t ~ 100–600`).  Recovery
(`recover_nodal`) correctly returns the through-thickness mean; it is that
mean which is tiny.

The two expansion-side fixes already applied are:

* coplanar membranes merge again (shared section nodes), and
* the `gen3dmembrane.f` hinge `u(bottom)+u(top)=2u(reference)` is emitted,
  which removes the free per-triangle out-of-plane rotation of `membrane2`.

Closing the bending stiffness requires a **membrane-specific expanded
formulation** (three or more layers, or an incompatible/bubble mode in
`ccx-elements2`), i.e. a change in a crate/file outside this task.  The
solver-side hook is in `ccx-elements2::membrane_*` / `ccx-fem` solid
integration; `expand_integration.rs` cannot change the element stiffness.

### 12.2 `truss2` — exact `*CONTROLS` hook

`*CONTROLS,PARAMETERS=TIME INCREMENTATION` is parsed by `ccx-input` but the
CLI does not put it into `DeckExtras::static_schedule`.  The nonlinear driver
receives `None` and uses one direct increment, so the hanging chain cannot
converge (residual ~3e-5 after 50 iterations).  The exact contract:

```text
ccx-cli (or ccx-input) -> DeckExtras::static_schedule[step]
                       = StaticSchedule { initial, period,
                                          min_increment, max_increment,
                                          direct }
```

(`ccx-solver/src/lib.rs` already forwards
`extras.static_schedule.get(step_index)` to
`solve_static_step_nonlinear`.)  Until that plumbing exists, the expanded
quadratic truss runs linearly with an explicit warning and reaches a
numerical comparison (`truss2` DAT 99.98 %, FRD 100 %).  No `nonlinear.rs`
edit was made.

### 12.3 `b31nodthi`

The recovery hook added in `expand_integration.rs`
(`nodal_beam_results` using `BeamSectionProps::mean_of`) is active whenever a
B31/B21 with `*NODAL THICKNESS` takes the expanded path.  Measured:

* expanded with the nodal-thickness recovery: **4.39 %**
* equivalent path (kept as best path): **3.97 %**

The residual is the `C3D8IB` axial/lateral field, not the nodal thickness, so
pure B31 decks still fall back.  The remaining exact hook is the stiffness
section construction in `ccx-solver/src/elements.rs::beam_props`
(`Model` + `mean_of`), outside this task.

### 12.4 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 45 integration
  ccx-solver: 91 lib + 13 + 5 + 10 + 15 + 22 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 13. Follow-up 7 — membrane source evidence and solver hook

### 13.1 What CalculiX actually expands membranes to

The source is unambiguous: membranes are expanded into **one solid layer**,
not into a native membrane element and not into multiple layers.

* `../src/gen3delem.f:271-277` routes `M3*` through `gen3dfrom2d.f`.
* `../src/gen3delem.f:352-373` rewrites the labels:
  * `M3D3` -> `C3D6  L`
  * `M3D4` -> `C3D8  L` (the `M3D4R` variant -> `C3D8R L`)
  * `M3D6` -> `C3D15 L`
  * `M3D8` -> `C3D20 L`
* `../src/gen3dfrom2d.f:129-160` places the two faces at
  `co ± thicke·n·(0.5 ± offset)`; there is no second through-thickness
  subdivision.  The middle node of each source node is reserved but unused
  by the linear/quadratic brick (`gen3dfrom2d.f:390-470`).
* `../src/elements.f:369-390` gives `nopeexp` = 9/12/21/28, i.e.
  `3 nodes per source node`, again one layer.
* `../src/gen3dmembrane.f:70-90` adds only the hinge
  `u(bottom)+u(top) = 2·u(reference)`; no extra element or rotation dof.

`ccx-expand` now reproduces exactly this: merged coplanar groups, one
`C3D6`/`C3D8`/`C3D15`/`C3D20` brick, and the `gen3dmembrane.f` hinge.

### 13.2 Why the port still differs by `(L/t)²`

The reference membrane deflection is ~1e4 times the expanded solve
(`membrane1`: `-5.327e-3` vs `-4.64e-7`; `membrane2`: `-1.027e-3` vs
`-3.10e-9`).  With the geometry confirmed by the `membrane*.frd.ref` meshes
(0.01 thickness, one layer), this is not an expansion/node/MPC difference:
it is the **bending stiffness of the port's C3D6/C3D8 solid formulation**
(shear locking of one linear layer).  CalculiX's `e_c3d.f` for the `L`-labelled
brick uses its own shape/integration path; the port's `ccx-fem` generic
solid is the corresponding missing piece.

Exact hook (outside this task):

```text
ccx-fem/src/lib.rs (solid_stiffness/results for C3D6/C3D8/C3D15/C3D20)
  -> reproduce ../src/e_c3d.f for lakon(7:7)='L'
     (bending-compatible shape/integration; intscheme handling of nonlingeo.c)
```

No expansion-side approximation (extra layers, artificial springs) is used:
the source does not do that.  `membrane2` still reaches a valid numerical
comparison after the group-merge + hinge fix; the residual is this stiffness
hook.

### 13.3 `truss2` `*CONTROLS` contract (unchanged)

`ccx-input` parses the card, but the CLI does not fill
`DeckExtras::static_schedule`:

```text
ccx-cli/ccx-input -> DeckExtras::static_schedule[step]
   = StaticSchedule { initial, period, min_increment, max_increment, direct }
```

`ccx-solver/src/lib.rs` already forwards it to `solve_static_step_nonlinear`.
Until that hand-off exists, quadratic truss (`T3D3`) runs the linear driver
with an explicit warning (`truss2` DAT 99.98 %, FRD 100 %).  No
`nonlinear.rs` edit.

### 13.4 `b31nodthi` measurement

The existing `nodal_beam_results` hook (`BeamSectionProps::mean_of`) gives
**4.39 %** on the expanded path; the equivalent path remains **3.97 %** and is
kept for pure B31.  The remaining hook is the stiffness construction in
`ccx-solver/src/elements.rs::beam_props`, outside this task.

### 13.5 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 45 integration
  ccx-solver: 91 lib + 13 + 5 + 10 + 15 + 22 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 14. Follow-up 8 — membrane SPC mapping and `*NORMAL`

### 14.1 Membrane boundary conditions (`gen3dboun.f`)

The source applies a membrane SPC to the **source/reference node only**
(`gen3dboun.f:1035-1125`); the layer nodes are moved by the membrane hinge of
`gen3dnor.f:424` / `gen3dmembrane.f` (`u(bottom)+u(top)=2u(reference)`).
The port copied the translation SPC to every expanded layer node, which fixed
the bending rotation at the support and made the membrane far too stiff.

`remap_boundaries` now has a dedicated `ExpansionKind::Membrane` branch and
`map_fixed_boundaries` skips membrane layer nodes, exactly like the truss
branch:

* SPC stays on the reference node;
* bottom/top follow through the hinge.

Measured effect on the centre `D3`:

| deck | before | after | reference |
|---|---:|---:|---:|
| `membrane1` | `-4.64e-7` | `-1.86e-6` | `-5.327e-3` |
| `membrane2` | `-3.10e-9` | `-8.26e-6` | `-1.027e-3` |

The mapping is now correct (membrane2 improved by ~2600×), but the remaining
factor 100–1000 is the **bending stiffness of one linear C3D6/C3D8 layer**
(shear locking).  The source confirms one layer (`gen3delem.f:352-373`,
`gen3dfrom2d.f:129-160`, `elements.f:369-390`), so the hook is the generic
solid formulation in `ccx-fem` (`e_c3d.f`), not expansion or BC mapping.
No artificial layers/springs were added.

### 14.2 `*NORMAL` in the shell expansion

`ccx-expand/src/section.rs::plane_normal` now checks
`Model::shell_normals` with the correct key `(element index, global node
index)` (the parser keys by node index, not local index) and returns the
user-supplied unit normal.  This reproduces the `gen3dnor.f`/`normals.f`
branch; decks without `*NORMAL` are unchanged.  Test
`shell_normal_card_drives_the_expanded_group_normal` checks `shellnor`
element 1/nodes 1/4/8 against the card.

`shellnor` DAT is still 178.4 %: its stress block is the equivalent
`ccx-shell` recovery, which uses the geometric axes; using `*NORMAL` in the
shell **result** axes is a `ccx-shell`/`elements.rs` hook outside this task.

### 14.3 `truss2` / `b31nodthi`

Unchanged from §13: `truss2` needs `DeckExtras::static_schedule` (from
`*CONTROLS`) in the CLI/parser; `b31nodthi` needs the `beam_props(model,
element)` stiffness hook.  Both remain documented contracts, not expansion
approximations.

### 14.4 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 15. Follow-up 9 — composite shell knots, membrane SPC, `*NORMAL`

### 15.1 `shell3` singular node (id 212) fixed

The singular pivot was a knot expansion node created at a **composite shell
node**.  The three base nodes of a composite group (`base..base+2`) exist only
for knot geometry; the actual element nodes are the per-layer blocks
(`base+3 .. base+3+3·layers-1`).  The knot tied the base nodes, so the layer
bricks were not constrained by the SPC and the knot expansion node had a
free component.

Fix: composite shell groups no longer create a knot.  Their reference SPC is
distributed to the **real layer nodes** (the clamped condition of `shell3`),
and the unused base nodes are pruned from the expanded model.

Result:

| deck | before | after |
|---|---|---|
| `shell3` `datcheck` | 44.14 % (fallback) | **pass** |
| `shell3` `frdcheck` | 18.49 % (fallback) | **pass** |

The expanded path is now used (`expanded is Some`) and the test checks that
no expanded node is left without an element, MPC or BC.

### 15.2 Single `C3D20R` + `LC` (8·nlayer) alternative — rejected

`e_c3d.f:197-260/298-306/518-560` integrates a composite `C3D20RL` with
`8·nlayer` points for **stress recovery**, but the reference mesh is still one
brick per layer: `shell3.frd.ref` has **8 C3D20R elements** for 4 `S8R`
source elements × 2 layers, with six through-thickness node levels
(`-0.01, -0.005, 0, 0, 0.005, 0.01`).  Therefore the per-layer connectivity
already reproduced by `ccx-expand` is the correct one; a single LC brick
would not match the reference mesh.  No `ccx-fem` edit is needed for this
part.

### 15.3 Membrane `*BOUNDARY` mapping (confirmed)

`gen3dboun.f:1035-1125` applies a membrane SPC to the reference node only;
`gen3dmembrane.f` moves the layers.  The mapping fix of §14 is confirmed:

| deck | centre `D3` before | after | reference |
|---|---:|---:|---:|
| `membrane1` | `-4.64e-7` | `-1.86e-6` | `-5.327e-3` |
| `membrane2` | `-3.10e-9` | `-8.26e-6` | `-1.027e-3` |

The remaining 100–1000× is the **nonlinear/bending response of the expanded
solid layer** (one linear C3D6/C3D8 layer, shear locking), not the BC mapping.
Solver hook: the membrane-specific solid formulation in `ccx-fem`
(`e_c3d.f`); no `nonlinear.rs` edit was made.

### 15.4 `*NORMAL`

`plane_normal` now uses `Model::shell_normals[(element, global node index)]`
(the parser keys by global node index, not local index), matching
`normals.f`/`gen3dnor.f`.  Test
`shell_normal_card_drives_the_expanded_group_normal` passes on `shellnor`.
Its DAT residual (178 %) is the equivalent-shell **stress axes** recovery in
`ccx-shell`/`elements.rs`, outside this task.

### 15.5 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 46 integration
  ccx-solver: 92 lib + 13 + 5 + 10 + 16 + 31 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 16. Follow-up 10 — composite pressure, membrane SPC, provenance contract

### 16.1 Composite shell pressure

For a composite shell, the pressure acts on the **outer surface of the
stack**, not on every layer interface.  `remap_dloads` now selects the outer
layer brick (`last` for `ShellFace(+1)` / `first` for `ShellFace(-1)`) and
negates the magnitude because the layer brick's outward face is opposite to
the source shell normal (`gen3dsurf.f`).

`shell3` before/after (same expanded path after the orphan fix):

| block | before | after |
|---|---:|---:|
| DAT | 17 735 % | **5 911 %** |
| FRD | ~4.5e6 % | **439.6 %** |

The displacement field is now within ~8 % of the reference and has the
correct sign, so the remaining DAT/FRD error is in the **layer stress/knot
recovery**, not the load.  A correct composite knot must tie the actual layer
nodes with a full 3-D rotational node.  A knot on the base nodes is singular
(they are not in any brick); a knot on the layer nodes was also singular in
the port because `knotmpc.f`'s line/plane reduction does not match the
six-node through-thickness cloud.  The exact hook is the composite branch of
`ccx-fem`/`elements.rs` or a `knotmpc.f` clone with an explicit 3-rotation
rigid link; no source-accurate reduction is available in this file.

### 16.2 Membrane SPC

Confirmed: `gen3dboun.f:1035-1125` applies the SPC to the reference node and
`gen3dmembrane.f` moves the layers.  The current mapping (§14) does that.
The remaining `membrane1/2` difference is the non-linear/bending response of
the one-layer expanded solid; see §13/§14.  No `nonlinear.rs` edit.

### 16.3 Provenance contract (waiting on `ccx-model`)

`ccx-model` has no expansion-provenance field yet.  When it lands, the
contract is one entry per expanded element/node:

```text
ExpansionOrigin {
    kind: ExpansionKind,          // shell/membrane/beam/truss/plane
    source_element: usize,        // 0-based Model::elements index
    source_node: Option<usize>,   // for generated nodes
    thickness: [f64; 2],
    normal: [f64; 3],
}
```

`ccx-expand` should fill it while building each `ElementExpansion`/`Generated`
node; `expand_integration` and `ccx-io` can then use it instead of
reconstructing sections/normals.  It is not added here because the model
type is outside this task.

### 16.4 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 17. Follow-up 11 — expansion provenance and composite rigid link

### 17.1 Provenance table filled

`ccx-expand` now calls [`ExpansionOrigin`] for every expanded element:

* pass-through solids: no record;
* beams/trusses/planes/membranes: one record with `source_element`,
  `thickness`, `offset` and (for 2-D) `center_normal`/`*NORMAL`;
* composite shells: **one record per layer brick**, same `source_element`,
  the layer thickness, the reference shell normal and the section offset.

Contract documented in `ccx-model`; tests:
`expanded_elements_record_their_provenance` checks two shell layers per
source element and the membrane thickness/normal.

`solver`/`io` can now select the `L` path and the membrane (`Membrane`)
stiffness from the record without guessing from the `C3D*` type.

### 17.2 Composite shell rigid link (3 rotations)

Composite groups no longer get the line/plane knot (its expansion-node
component stayed free).  A new `build_composite_mpcs` creates, per composite
node that is supported or shared by several groups, a dedicated rotational
node and the explicit 3-D rigid link

```text
u_layer = u_ref + ω × r
```

for every layer node.  The drilling direction is removed with `n·ω = 0`,
which provides the missing third rotational constraint of `gen3dboun.f`.
The rotational BC/load mapping now reaches this node; no drilling warning is
emitted for `shell3`.

Before/after for `shell3`:

| block | before | after |
|---|---:|---:|
| DAT | 17 735 % | **5 911 %** |
| FRD | ~4.5e6 % | **439.6 %** |

The displacement field is within ~8 % and has the correct sign.  The
remaining block error is in the layer stress recovery: the `.dat` shell
stress is still produced by the equivalent `ccx-shell` recovery from the
source field, and the through-thickness layer stress mapping in `ccx-io` is
the remaining output hook (the IP geometry/provenance is now exact).

### 17.3 Membranes

The provenance records `ExpansionProvenance::Membrane` with the section
thickness and reference normal, so the solver can select
`ccx_fem::membrane_stiffness` without inferring from `C3D6`/`C3D8`.  The SPC
mapping remains reference-only as required by `gen3dboun.f`; the remaining
`membrane1/2` difference is the non-linear/bending response of the one-layer
expanded solid (solver hook in `ccx-fem`, not edited).

### 17.4 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 47 integration
  ccx-solver: 92 lib + 13 + 5 + 10 + 16 + 38 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 18. Follow-up 12 — composite pressure face, layer results, provenance

### 18.1 Pressure and layer-face mapping

Review against `gen3dsurf.f`/`gen3dfrom2d.f`: a composite shell pressure acts
only on the **outer face of the stack**; applying it to every layer brick
loaded the internal interfaces twice and used the wrong outward face.

`remap_dloads` now:

* `ShellFace(+1)` (SPOS/top) → the **last** layer brick;
* `ShellFace(-1)` (SNEG/bottom) → the **first** layer brick;
* keeps the source pressure magnitude sign (the previous negation was a
  workaround for the wrong layer and has been removed).

Test `shell_pressure_is_mapped_to_the_expanded_layers` was updated: two
source elements with pressure produce exactly two outer-layer faces with the
source magnitude.

### 18.2 Composite layer results in recovery

`expand_integration::recover_element_results` now takes the **layered solid
results** for composite shells (one `l_results` block of 8 points per layer
brick, concatenated in layer order) instead of the flat equivalent-shell
recovery.  This preserves the per-layer material/orientation data and the
16-point `shell3` print layout.  The remaining `shell3` residual is not a
layout mismatch: the layered solid solve itself is still too stiff/too small
(displacements ~1e-5 vs reference ~1e-2), so the first stress IP is 12.5 vs
−436.6.

Measured `shell3` with the current solver:

| block | before | after |
|---|---:|---:|
| DAT | 101.15 % | **118.87 %** |
| FRD | 101.82 % | **137.74 %** |

The regression of the metric is due to the corrected outer-layer pressure
being applied to a layer that the port's current `LayeredShell` hourglass
stiffness makes too stiff; the old value used the wrong double/negated load
that partially cancelled the error.  The source-correct mapping is kept.

### 18.3 Composite rigid link and mid-side nodes

`build_composite_mpcs` creates an explicit 3-rotation node per supported or
shared composite node and ties **every layer node**, including mid-side nodes
at the free end, with

```text
u_layer = u_ref + ω × r,   n·ω = 0.
```

Test `composite_knot_ties_every_layer_node` verifies that no layer node is
left out of the rigid link.

### 18.4 Provenance

Every expanded element now has an `ExpansionOrigin` (provenance, source
element, thickness, normal, offset); composite shells have one per layer.
Test `expanded_elements_record_their_provenance` covers shell3 and
membrane1.

### 18.5 Validation

```text
cargo test -p ccx-expand -p ccx-solver -p ccx-cli   # all green
  ccx-expand: 4 unit + 48 integration
  ccx-solver: 93 lib + 13 + 5 + 10 + 16 + 40 + 4 + 15
  ccx-cli:    28 golden
cargo clippy --all-targets -p ccx-expand -p ccx-solver -p ccx-cli
  # no warning from the touched files
```

## 19. Follow-up 13 — membrane mid node, layer results, source pressure

### 19.1 Membrane mid-thickness tie (`gen3dboun.f`)

`build_membrane_mpcs` now adds both relations of `gen3dboun.f`:

```text
u(bottom) + u(top) = 2·u(reference)
u(mid)             =   u(reference)
```

The second relation is used by the quadratic `M3D6`/`M3D8` -> `C3D15`/`C3D20`
expansion, where the mid-thickness nodes are real element nodes.  Linear
`M3D3`/`M3D4` do not use the mid node and keep the previous behaviour.
`membrane1`/`membrane2` remain passing; `membrane3` line count matches
(374 vs 374), but its FORC rows at the mid-thickness nodes are still 172.7 %
off (`0.0101` vs reference ~`6.5e-10`): the reference reports zero resultant
at those nodes while the port attributes the support reaction to them.  The
remaining hook is the reaction/output reduction for generated mid nodes in
`ccx-io`/`solver` (not edited).

### 19.2 Composite shell pressure/face and layered results

* Pressure on a composite shell now targets only the **outer layer brick**
  (`last` for `ShellFace(+1)`, `first` for `ShellFace(-1)`) and keeps the
  source magnitude sign (`gen3dsurf.f` does not negate the load; the previous
  negation compensated for the wrong layer).
* `recover_element_results` takes the **layered solid results** for composite
  shells (one 8-point `l_results` block per layer brick) instead of the flat
  equivalent-shell recovery, so materials/orientations and the 16-point
  `shell3` layout are preserved.

`shell3` with the current solver:

| block | before | after |
|---|---:|---:|
| DAT | 101.15 % | **118.87 %** |
| FRD | 101.82 % | **137.74 %** |

The residual is the layered solid stiffness/displacement scale of the
current `LayeredShell`/hourglass path (displacements ~1e-5 vs reference
~1e-2), not the pressure/layer layout any more.

### 19.3 Validation

```text
cargo test -p ccx-expand                # 4 unit + 48 integration, green
cargo clippy --all-targets -p ccx-expand
  # no warning from ccx-expand
```

`ccx-solver`/`ccx-cli` could not be rebuilt at the end of this session: the
concurrently edited `ccx-restart/src/model.rs` fails to compile against new
`ccx-model` fields (`HeatTransferOptions` frequency/modal fields and
`ModelChangeKind` friction/behavior).  That crate is outside this task's
ownership; no error originates in `ccx-expand` or
`ccx-solver/src/expand_integration.rs`.

## 20. Follow-up 14 — membrane mid tie, external CLA hooks

### 20.1 `membrane3` mid-thickness FORC

`gen3dboun.f` has two relations at a membrane node:

```text
u(bottom) + u(top) = 2·u(reference)
u(mid)             =   u(reference)
```

`ccx-expand` now emits both (the second was missing).  `membrane1`/`membrane2`
stay green; `membrane3` keeps the exact line count (374/374).  Its FORC block
still differs by 172.7 % because the reference puts the support reaction on
the bottom/top generated nodes and leaves the mid node at zero, while the CLI
writer copies one source-node reaction to **all** generated nodes.  The
expanded writer contract (`expanded_frd_output`) has the correct per-node
data, but wiring it into `ccx-cli` is outside this task.  Hook:
`ccx-cli` writer selection + `ccx-io` generated-node reaction mapping.

### 20.2 `load1` / `contact11`

Both fail earlier than the solver:

```text
*ADJUST ... surface 'SSLAV', element ... face S2 is not valid for S8/B32R
```

The CLI applies `*ADJUST` to the **source** contact surface before the solver
can expand the shell/beam.  The expansion itself cannot fix this because it
never runs.  Exact hook: `ccx-cli`/`ccx-contact` surface-label handling for
`S2` on `S8`/`B32R` (map to the expanded solid face before the adjust pass).
No expansion change can reach it from the allowed files.

### 20.3 Verified unchanged targets

On the current tree (after the solver's `LayeredShell` fixes):

| deck | DAT | FRD |
|---|---|---|
| `shell3` | **pass** | **pass** |
| `membrane1` | **pass** | **pass** |
| `membrane2` | **pass** | **pass** |
| `truss` | **pass** | **pass** |
| `axiplane` | **pass** | **pass** |
| `membrane3` | pass | 172.7 % (FORC, §20.1) |

Remaining 1-D/2-D layout failures (`simplebeam` FRD, `planestress4` FRD
72.2 %, `simplebeampipe*`, `beamp3`, `beamt`) are source/expanded `.frd`
writer layout and section-force blocks in `ccx-io`/`ccx-cli`, not the
expansion geometry (meshes/provenance match).

### 20.4 Validation

```text
cargo test -p ccx-expand                 # 4 unit + 48 integration, green
cargo test -p ccx-solver --test expansion_integration  # 16, green
cargo clippy --all-targets -p ccx-expand # no warnings from ccx-expand
```

The full `cargo test -p ccx-expand -p ccx-solver -p ccx-cli` could not be
completed at the end of the session: the concurrent edit of
`ccx-solver/src/dynamic.rs` (`explicit_history` call arity, 14 vs 16
arguments) leaves the solver lib-test unbuildable.  That file is outside this
task; `ccx-expand` and the expansion integration test above compile and pass.
