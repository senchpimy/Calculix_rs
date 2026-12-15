# Contact backlog 4 — zero gap, quadratic mortar, friction history, CAX labels, output

Owner: `rust/crates/ccx-contact`. Minimal call-site changes in
`ccx-solver` (`contact.rs`, `nonlinear.rs`) and no change to `../src`,
`../test`, `../doc` or the workspace manifest.

## 1. Files

* `crates/ccx-contact/src/lib.rs`
  * zero-gap normal law (`pressure_law`: `gap >= 0`, right-hand derivative);
  * `PointContactState`, per-integration-point slip history in
    `ContactState::points`;
  * `ContactState::begin_increment`/`end_increment` and the face-based active
    set snapshot (`locked_points`, `locked_nodes`);
  * `ContactBlock::{pair, position, area, normal, slip, point_force}`;
  * `ContactOutput`, `PairContactOutput`, `NodeContactOutput`,
    `PointContactOutput` (`printoutcontact.f`/FRD CONTACT data);
  * CAX face-label resolution and precise unsupported-formulation messages;
  * docs: zero-gap, per-point friction, quadratic mortar, reference decks.
* `crates/ccx-contact/src/facecontact.rs`
  * corrected slave basis for dual mortar (`face::tilde_values`, `alpha=1/5`);
  * dual mass/`W`, dual gap and `D_pa` built with `N~`, geometry with the
    standard derivatives (`gendualcoeffs.f`, `createbd.f`);
  * quadratic slave faces no longer rejected; exact-zero gap generates the
    spring (`gap >= 0`), exact-zero gap conductance;
  * per-point radial return (`radial_return`), face active-set snapshot;
  * output metadata on every block.
* `crates/ccx-contact/src/face.rs`
  * `FaceKind::tilde_values` (`shape8qtilde.f`/`shape6tritilde.f`);
  * `CAX3/CAX4/CAX4R/CAX6/CAX8/CAX8R` plane-edge labels (`P1..P4`).
* tests: `tests/contact.rs`, `tests/face_contact.rs`.
* `crates/ccx-solver/src/contact.rs`: removed `seed_touching_slaves` (the
  `1e-7` workaround) and added `ContactRuntime::begin_increment`.
* `crates/ccx-solver/src/nonlinear.rs`: calls `begin_increment` at the start
  of every increment (once per increment, like `gencontelem_f2f`).

## 2. Formulations

### Zero-gap contact

`gencontelem_n2f.f`/`gencontelem_f2f.f` create the spring for `clear <= 0`:
at `clear = 0` the force is zero but the stiffness is `K a_p` (n2f) or
`K A` (f2f). Implemented by

```text
pressure_law(0) = (0, K)                 (n2f, right-hand derivative)
face-to-face: skip only gap < 0          (gap = 0 keeps the tangent)
mortar:      active for g_p >= 0         (z_p > 0)
conductance: active for gap >= 0
```

This removes the `1e-7` artificial penetration seed. An `*ADJUST`-touching
node now has exactly zero clearance and full stiffness.

### Quadratic-slave dual mortar

For Quad8/Tri6 the plain serendipity basis has `W_corner = -1/3` (Quad8) or
`0` (Tri6). `shape8qtilde.f`/`shape6tritilde.f` use

```text
alpha = 1/5
N~_corner = N_corner + alpha (N_edge1 + N_edge2)
N~_edge   = (1 - 2 alpha) N_edge
```

giving `W_corner = 1/5`, `W_edge = 4/5` for a reference Quad8 (physical
values scaled by the face Jacobian) and `W_corner = 2/15`,
`W_edge = 1/5` for a Tri6. The exact patch tests assert these values.
The derivatives/Jacobian stay standard, as in the Fortran. `D_pa` uses
`N~_a` (as `createbd.f` calls `shape8qtilde` for `shp2s2`), `B_pb` uses the
standard master basis, and the dual gap uses the *standard* slave point for
the physical overclosure. `W_corner` redistribution of `nogap`/`noLM` nodes
(`gendualcoeffs.f` lines 270-430) is not implemented: the public API has no
`islavact`/MPC information to identify those nodes.

### Friction active set / history

The sliding history is now per slave Gauss point
(`ContactState::points[pair][face][gauss]`), as `xstate` is indexed by
`igauss` in `springforc_f2f.f`. Previously all points of a quadratic face
shared (and overwrote) the dominant node's history, which made results
order-dependent and corrupted the radial return during large sliding. The
per-node `slave.slip` remains a diagnostic view of the dominant point.
`begin_increment` freezes the face-based active set once per increment
(contact elements are regenerated only at the increment start in CalculiX);
without it the active set is recomputed per evaluation, preserving the old
API behaviour.

## 3. Output API

`ContactOutput::from_blocks(&[ContactBlock])` returns, per pair:

* `points`: position, normal, area (`Option`), gap, normal force/pressure,
  shear force vector and total force of every contact point;
* `nodes`: `NodeContactOutput { node, open, slip: [f64;2], pressure,
  shear: [f64;2], area, force }` mapping to the FRD `CONTACT` components
  `COPEN, CSLIP1, CSLIP2, CPRESS, CSHEAR1, CSHEAR2`
  (`frd.c`, `extrapolatecontact.f`);
* `area, force, moment, center_of_gravity, mean_normal, moment_about_cg,
  normal_force, shear_force`, exactly the `printoutcontact.f` statistics.

`ContactBlock` now also carries `point_force` (traction of the point, before
distribution by the slave shape functions) and `area` so the io/solver can
write both the nodal FRD block and the integrated `.dat` block.

## 4. Tests

`cargo test -p ccx-contact`: 64 tests, all green. New/updated:

* `exactly_touching_slave_gets_stiffness_without_force` (n2f zero gap);
* `exactly_touching_face_to_face_point_has_stiffness_without_force` (f2f);
* `quadratic_mortar_patch_has_positive_dual_weights` (exact `W_corner=1/20`,
  `W_edge=1/5` on a unit Quad8);
* `quadratic_mortar_tri6_patch_has_positive_dual_weights`
  (`W_corner=1/15`, `W_edge=1/10` on a unit triangle);
* `contact4_mortar_reference_quadratic_patch_force` (converged
  displacements of `contact4_mortar.dat.ref`, Quad8/Quad8, mortar agrees with
  the face-to-face penalty of the same gap field within 1 %; every slave node
  positive);
* `contact5_reference_statistics_of_a_flat_penalty_patch` (exact
  `*CONTACT PRINT` statistics: area, normal/shear, CG, mean normal, moments);
* `node_to_surface_output_matches_the_print_statistics`;
* `face_to_face_slip_history_is_per_integration_point` (nine distinct
  histories on a Quad8 face);
* `begin_increment_freezes_the_face_active_set`;
* `friction_loop_keeps_the_active_branch_history` (`fricloop` pattern, force
  never outside the Coulomb cone, history persists);
* `surface_face_nodes_matches_the_calculix_tables` extended with CAX labels;
* existing contact3 reference, gap-conductance, `*ADJUST`, tangent
  finite-difference and error tests still pass.

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

## 5. Deck results (targeted regression, `ccx-rs` debug)

| deck | before | after |
|------|--------|-------|
| `cubesmortar`, `cubesmortar2` | ERROR: mortar on quadratic slave faces not implemented | FAIL: FRD size 160 vs 179 lines (missing `CONTACT` block, `ccx-io`) |
| `contact4_mortar` | ERROR: quadratic mortar not implemented | FAIL: converged, ~5 % displacement deviations (72 lines) |
| `contact4` | PASS | PASS |
| `fricloop` | ERROR: singular tangent | FAIL: `dat` size 86 vs 3001 lines (output/increment block) |
| `friction1`, `friction3` | ERROR: singular tangent | FAIL: `dat` size 0 vs 62/60 lines (output) |
| `contact5` | FAIL: FRD size 28 vs 33 | unchanged (missing `CONTACT` block) |
| `contact15..17,19` | unsupported MASSLESS | unsupported with precise message |
| `contact13/14` | unsupported `*MODEL CHANGE` | unchanged |

`cargo test -p ccx-solver -p ccx-cli`: all contact-related suites green.
The unrelated `fluid_decks::channel_sections_report_unsupported` test fails
because `channel1` is now accepted by the concurrently edited fluid solver
(not caused by this work; `ccx-fluid`/`ccx-solver` are owned by other
agents).

## 6. Remaining limitations

* `TYPE=MASSLESS` (`mortar == -1`, `premortar.c` master-slave elimination) is
  still not implemented; the error now names the missing routine and
  suggests the penalty formulation.
* CAX/CPE/CPS labels resolve, but a 2-node edge is not a contact face; the
  solver still needs the 3D expansion of `gen3d*.f` for axisymmetric contact
  (`bolt`, `ring1`, `ring2`). The error is now the precise
  `UnsupportedFace` instead of `InvalidFace`.
* `nogap`/`noLM` dual-basis redistribution, the transformed saddle-point
  matrices and the mortar MPC cascade are not assembled.
* FRD `CONTACT`/`CONTACTI` blocks and the `*CONTACT FILE` increments remain
  `ccx-io` work; the crate now supplies all required data.
* The `.dat`/`.frd` size differences of `fricloop`, `friction1/3` and
  `contact5` are output-block issues, not contact numerics.
