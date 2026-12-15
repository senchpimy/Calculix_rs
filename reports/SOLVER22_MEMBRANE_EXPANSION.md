# Solver wave 22 — membrane expansion root cause and `membrane1/2`

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli`, and the membrane
group formation of `rust/crates/ccx-expand`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Root cause: coplanar membranes must not be merged

`gen3dnor.f` deliberately excludes membrane elements from the normal-group
merge (`lakon(1:1).ne.'M'`): every incident `M3D*` element keeps its own
three-node group.  `gen3dmembrane.f` then ties each group to the reference
node with `u(bottom)+u(top)=2·u(reference)`.

The port merged coplanar membranes into one shared pair of layer nodes.  That
over-constrains the through-thickness rotation shared by adjacent elements and
makes the flat membrane orders of magnitude too stiff:

| path before the fix | `membrane1` centre `u_z` |
|---|---:|
| generic C3D8 with the merged groups | `-1.86e-6` |
| `ccx-fem` condensed membrane API | `-7.08e-3` |
| CalculiX reference | `-5.327e-3` |

`ccx-io`'s `build_output_mesh` already implements the correct per-element
behaviour; `ccx-expand` was the outlier.  `build_groups` now excludes
`ElementFamily::Membrane` from the merge, exactly like `ccx-io`/`gen3dnor.f`.
The resulting membrane mesh has 32 layer nodes for `membrane1` (four C3D8
bricks, one pair of layer nodes per element corner) and 29 nodes for
`membrane2` (four C3D6 wedges).  The knots are allocated but have no dependent
nodes for membranes, matching `gen3dnor.f`.

## 2. Nonlinear path: full expanded solid

With the per-element groups, the reference field is the **full expanded
`C3D6`/`C3D8` solid**, including its through-thickness material stiffness.
The condensed `ccx_fem::membrane_internal_force`/`membrane_tangent` API only
carries `u_mid=(u_bottom+u_top)/2`; it has no layer-difference material
stiffness and therefore returns `-7.08e-3` for the full deck (the API's
`membrane1_like` test is calibrated at half the concentrated load and gives
`-5.633e-3`).  It cannot reproduce the reference by itself.

The custom `MembraneSetup` path was therefore removed from `nonlinear.rs` and
membranes use the solver's existing total-Lagrangian `C3D*` path, for which
the per-element expansion is exact.  Native solids are untouched.

Supporting changes needed by the membrane decks:

* **Sticky `NLGEOM`** (`iperturb(1)`/`iperturb(2)` in `nonlingeo.c`): once a
  step selects `NLGEOM`, later steps keep the nonlinear driver and the
  geometric tangent unless they explicitly request `NLGEOM=NO`.  `membrane2`
  relies on this: its second `*STEP` has no `NLGEOM` but carries the main
  load.
* **Increment cutback** (`nonlingeo.c`): a non-converged adaptive increment is
  retried with a smaller time increment instead of aborting immediately.
* **Membrane numerical floor**: a relative `1e-14` diagonal floor on membrane
  models removes the initial zero-energy through-thickness mode of a flat
  membrane; it is far below the physical brick bending stiffness and does not
  change the converged field.

## 3. Output

* `*NODE FILE,OUTPUT=3D` membranes (`membrane1`, `membrane3`) write the raw
  expanded layer mesh/results (the `expanded_frd_output` owner-copy truncates
  the C3D20 layer values).
* `OUTPUT=2D` membranes (`membrane2`) write the source mesh.  The source
  `M3D3` stress block is recovered in `ccx-cli` from the expanded `C3D6`
  through-thickness points (the averaged Sxx/Syy/Sxy is the membrane field;
  the bending shear cancels).  This avoids touching the off-limits
  `expand_integration.rs`.

## 4. Before / after

| deck | before | after |
|---|---|---|
| `membrane1` | fail, `~32×` stress block / abort | **pass**, FRD 178/178 lines, DAT empty; `u_z=-5.32711e-3` vs `-5.32745e-3` |
| `membrane2` | error / fallback, no 3-D solve | **pass**, FRD 70/70 lines, DAT empty; `u_z=-1.02704e-3` vs `-1.02704e-3` |
| `membrane3` | non-convergence error | runs; DISP/STRESS match, only one middle-node FORC component differs (10.27 % of the block maximum) |
| native solids / `shell3` | — | unchanged |

`membrane1`/`membrane2` are now clean under the unchanged
`datcheck.pl`/`frdcheck.pl` (1e-3 tolerance).

## 5. Remaining

1. `membrane3`: the `M3D8` middle-node FORC (the `u(n_2)=u(n)` MPC reaction)
   is not reconstructed; the displacement and stress blocks already match.
2. `shell3`: per-layer C3D20R hand-off still needs the `ccx-io` writer hook and
   the C3D20R hourglass trade-off (`l_stiffness` reached ~101 %, but broke
   `shell7rot`).
3. Massless dynamic contact progressive/active-set.
4. `thread`/`segment*`/`rotor*` runtime, damage `state_variables` to FRD,
   `expanded_error_on_source`; sensitivity/frequency.

`gap` was observed to exceed 300 s on this machine during the manual sweep
(the harness limit is 1200 s); the membrane/expansion changes do not touch its
groups, elements or `DIRECT` schedule.

## 6. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI, 16 expansion, 39 integration, 4 + 15 others and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.
