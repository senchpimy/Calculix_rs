# Integration phase F — ties, surface behavior, section print, dynamics output (`ccx-solver`, `ccx-cli`, `ccx-io`)

Scope: the `*TIE`, `*SURFACE BEHAVIOR`, `*ADJUST`, `*SECTION PRINT`,
velocity/acceleration output, network/non-uniform pressure, `*NO ANALYSIS`,
`*CHANGE SOLID SECTION`, `*PRE-TENSION SECTION` integration and the remaining
wave-5 model features from `rust/reports/TRIAGE.md`.  Only
`rust/crates/ccx-solver`, `rust/crates/ccx-cli` and `rust/crates/ccx-io` were
modified; `ccx-model`, `ccx-input`, the element crates, `ccx-regression`,
`../src`, `../test`, `../doc` and the workspace manifest were not touched.

## 1. Files

### Added

* `rust/crates/ccx-solver/src/pretension.rs` — `*PRE-TENSION SECTION`
  preprocessing (node duplication, reconnection, MPCs, temperature copy,
  model expansion for the writers).
* `rust/crates/ccx-solver/tests` — new unit tests inside
  `mpc.rs`/`contact.rs`/`loads.rs`/`pretension.rs`.
* this report.

### Modified

* `rust/crates/ccx-solver/src/lib.rs`
  * per-step model view with `*CHANGE SOLID SECTION` replay
    (`model_for_step`, `apply_change`);
  * `*NO ANALYSIS` steps return no result and advance the time;
  * `*PRE-TENSION SECTION` expansion applied once per job and by
    `solve_static_step`;
  * prescribed values of nodes without dofs are written for output
    (`beamd2` node 262);
  * `solve_with_options` reassembles the stiffness when a step changes a
    section.
* `rust/crates/ccx-solver/src/mpc.rs` — `*TIE` equations are generated from
  `Model::ties` inside `generate_equations`, so static **and** nonlinear
  steps honour them; cyclic/multistage ties return a clear error.
* `rust/crates/ccx-solver/src/contact.rs` — `*SURFACE BEHAVIOR` mapping
  (`K`, `p0`, `c0`, `c0coef`, `TIED`), `*ADJUST` requests, tied formulation.
* `rust/crates/ccx-solver/src/loads.rs` — `PxNP` (boundary value of dof 2)
  and `PxNUy` (first data value, documented user-subroutine simplification).
* `rust/crates/ccx-solver/src/dynamic.rs` — nodal velocities/accelerations
  from the displacement history; `VELO`/`ACCE` data in `NodalResults`.
* `rust/crates/ccx-solver/src/constraints.rs` — unreferenced dofs of a
  pre-tension reference node are prescribed to zero (avoids a spurious
  mechanism, like the existing coupling reference nodes).
* `rust/crates/ccx-solver/src/dofmap.rs` — pre-tension reference nodes carry
  their three translations.
* `rust/crates/ccx-solver/src/sparse.rs` — `regularize_diagonal` for the
  pre-tension interface (see §9).
* `rust/crates/ccx-solver/src/nonlinear.rs` — pre-tension iteration budget
  and tangent regularization; a failed sub-step is no longer silently
  replaced by an earlier successful one.
* `rust/crates/ccx-io/src/frd.rs` — `VELO`/`ACCE` blocks; `*NODE FILE`/`*EL
  FILE` output frequency is honoured (last increment always written).
* `rust/crates/ccx-io/src/dat.rs` — `*SECTION PRINT` from
  `Step::section_print` (deck scan kept as fallback); `S T E P` banner for
  `*NO ANALYSIS`.
* `rust/crates/ccx-io/src/lib.rs` — export `section_prints_from_model`.
* `rust/crates/ccx-cli/src/main.rs` — writers receive the pre-tension-expanded
  model.

## 2. Mapping / algorithms

### `*TIE` (`../src/ties.f`, `gentiedmpc.f`, `attach_2d.f`)

* Every `Model::ties` entry is converted to `TieDefinition` and passed to the
  existing `generate_tied_mpcs` (closest master face, Newton projection,
  shape weights, default tolerance `0.025 × mean master-face size`,
  `POSITION TOLERANCE=` verbatim).
* The equations are appended in `generate_equations`, which is called by
  `build_constraints_scaled`; both the linear and the nonlinear driver use
  that path.
* `ADJUST` is accepted: the projection weights are independent of the shift,
  and the solver does not mutate the reference geometry (documented since the
  helper was written).
* `CYCLIC SYMMETRY` / `MULTISTAGE` return
  `InvalidMpc("*TIE ... needs *CYCLIC SYMMETRY MODEL ...")` instead of
  generating a non-rotated (wrong) relation.

### `*SURFACE BEHAVIOR` (`../src/surfacebehaviors.f`, `getcontactparams.f`)

| card | runtime |
|---|---|
| `LINEAR` / `HARD` | `K = k` (else `50·E_master`), `max_gap = c0coef·sqrt(a_p)` |
| `TIED` | `ContactFormulation::Tied`; nodal slave without faces is rejected |
| `EXPONENTIAL` | `K = 0.01·p0/c0` (secant at `c0`), `max_gap = c0`, arctan smoothing |
| `TABULAR` | first non-zero `(pressure, overclosure)` slope, largest overclosure |

Default `c0coef` is `1e-3`, exactly the old hard-coded value, so decks without
the card are bit-identical.  Deviation: `ccx-contact` has no `p0`/`beta` law
and no tabular table; the exponential/tabular branches are represented by
their secant stiffness and the arctan smoothing.  This still replaces the old
hard-coded `50·E` whenever the card is present.

### `*ADJUST` (`../src/adjustcontactnodes.f`)

Standalone `Model::adjust` requests are applied at runtime construction (i.e.
before the first step) to the slave nodes they name (or list), projecting them
onto the master of the matching `*CONTACT PAIR`.  `ADJUST=INFINITY`/absent
value means "always".  The pair's own `ADJUST=` keeps working as before.

### `*SECTION PRINT` (`../src/sectionprints.f`, `printoutface.f`)

`ccx_io::section_prints_from_model` translates `Step::section_print`
(`SURFACE`, `SOF`/`SOM`/`SOAREA`/`FLUX`, `FREQUENCY`) into the writer type.
`write_dat_with_modes` uses it whenever the model carries requests and only
falls back to `section_prints_from_deck` for old/hand-built models.

### Velocities/accelerations (`../src/dynresults.f`)

The displacement history is post-processed at each increment:

```text
a_n = M^-1 (f_n - K u_n - C v_{n-1})
v_n = (u_n - u_{n-1})/dt + dt a_n / 2
```

This reproduces the reference `VELO` blocks (`dyncube`: `v=1` at `t=1`;
`zerovel`: `v=0.1` at `t=0.1`) including the free-free beam case.  `*NODE
FILE, V` writes `VELO`, `*NODE FILE, A` writes `ACCE`, both with the
requested output frequency.

### `PxNP` / `PxNUy` (`../src/tempload.f`, `../doc/CalculiX.tex`)

* `PxNP`: pressure = `*BOUNDARY` value of dof 2 of the named node
  (`xloadact(1,i)=xbounact(...)`), scaled by the increment factor.
* `PxNUy`: no user subroutine `dload.f` is linked, so the first numerical
  value of the data line is used as the uniform pressure; a card without a
  value errors instead of silently unloading.  Documented simplification.

### `*NO ANALYSIS` (`../src/noanalysiss.f`)

The step produces no `StepResult`, advances the time by its period (`1.0`)
and the `.dat` writer prints only the `S T E P` banner, matching
`beamnoan.dat.ref`.

### `*CHANGE SOLID SECTION` (`../src/changesolidsections.f`)

`model_for_step` clones the model when a change applies at or before the
step and reassigns the section material (and orientation/thickness when
given) of every section containing an element of the `ELSET`.  The stiffness
is reassembled for such a step.  `*CHANGE MATERIAL` is recorded by the parser,
but its `*ELASTIC`/… data lines are already applied in deck order to the
single stored material; the pre-change values are not retained by
`ccx-model`, so no runtime replay is possible (documented).

### `*PRE-TENSION SECTION` (`../src/pretensionsections.f`)

Only the `SURFACE=` form is implemented.  The preprocessing:

1. computes the normal from the data line or the mean surface normal;
2. appends one duplicate node per distinct surface-face node and reconnects
   the listed element faces (`nk = nk + 1` in the Fortran);
3. for each pair adds `u_dup·t - u_orig·t = 0` for two tangents,
   `-u_dup·n + u_orig·n + u_ref,1 = 0` for the first pair and
   `-u_dup·n + u_orig·n + u_dup0·n - u_orig0·n = 0` for the others;
4. copies temperatures/initial velocities to the duplicates; the writer is
   given the expanded model, so the `.frd` node count matches the reference.

The area weights of the Fortran cancel from the normal equation and are not
evaluated.  The `ELEMENT=` (beam) form returns a clear error.  Thermal
pre-tension (`THERMALPRET`) is not generated; copied temperatures are
equivalent for the structural solve.

## 3. Golden results

Compared with the unmodified `../test/datcheck.pl` / `frdcheck.pl`
(tolerance 1e-3 relative to the block maximum):

| deck | dat | frd |
|---|---|---|
| `beamptied1` | pass | no reference |
| `beamptied1noadjust` | pass | no reference |
| `beamd2` | pass | no reference |
| `beamnoan` | pass (3 lines) | no reference |
| `dyncube` | empty ref | pass, `DISP`+`VELO`+`ENER`, 161 lines |
| `dyncubeexp` | empty ref | pass, 71 lines |
| `zerovel` | empty ref | pass, `DISP`+`VELO`, 40 lines |
| `changesolidsection` | empty ref | pass, 913 lines |
| `beamp` | pass, 46/46 lines | — |
| `capacitor` | pass, 33/33 lines | — |
| `pret1` | **0.125 %** worst deviation (tolerance 0.1 %), line 35 `4.6998e1` vs `4.6840e1` | pass, 399/399 lines |

`coupling13` stops with the documented cyclic-symmetry error (see §5).

`ccx-regression` confirms `beamd2`, `dyncube`, `dyncubeexp`, `zerovel` and
`changesolidsection` as **passed** (`cargo run -p ccx-regression -- --filter
<deck>`).  `beamptied1`, `beamptied1noadjust`, `beamnoan` and `pret1` are
still text-classified `Unsupported` by `ccx-regression` (its keyword list in
`features.rs` predates this wave and could not be edited here), so they were
validated with the original `test/datcheck.pl`/`frdcheck.pl` scripts.

## 4. Tests

* `cargo test -p ccx-solver -p ccx-cli -p ccx-io` — all green
  (47 solver unit tests, 28 golden/procedure tests, 17+17 statics/elements,
  26 io unit, etc.).
* New unit tests:
  * `mpc::model_ties_are_generated_and_cyclic_ties_are_rejected`;
  * `contact::surface_behavior_stiffness_overrides_the_default`,
    `tied_surface_behavior_selects_the_tied_formulation`,
    `adjust_request_moves_the_nodes_onto_the_master`;
  * `loads::network_pressure_uses_the_boundary_value`,
    `nonuniform_pressure_uses_its_first_value`;
  * `pretension::duplicates_the_section_nodes_and_adds_equations`,
    `beam_form_is_rejected`;
  * `dat::model_section_prints_are_converted`.
* `cargo clippy --all-targets -p ccx-solver -p ccx-io -p ccx-cli` — no
  warnings from these crates (only the pre-existing workspace-manifest
  “unused dependency” warnings).

## 5. Not reached / known limitations

1. **Cyclic symmetry tie** (`coupling13`, `segment*`): `ccx-model` has no
   `*CYCLIC SYMMETRY MODEL` data (axis, `N`, sector angle), so the tie cannot
   be rotated.  A clear error is reported.  Cross-crate need: add the model
   record, then call `ccx_cyclic::{build_map, cyclic_equations}` from
   `mpc.rs`.
2. **`*TRANSFORM` / `*TRANSFORMF`**: not implemented.  `bounadd.f` turns a
   local SPC into an inhomogeneous MPC; `RawRelation`/`MpcEquation` would
   need a constant term (and `*TRANSFORMF` has no model field).  Loads could
   be rotated immediately, but a half-supported transform would be wrong.
3. **`*RESTART, READ`**: no `ccx-restart` link or CLI flag; model fields
   (`Model::restart_read`) exist but no driver resumes from them.
4. **Submodelling** (`ccx-submodel` + CLI flag) and **substructure
   generation/use** (`ccx-substructure`): not implemented.
5. **`*CHANGE MATERIAL`**: the parser has already applied the following
   material data lines to the single stored material; the pre-change values
   are not available, so only `*CHANGE SOLID SECTION` changes can be replayed
   per step.
6. **Pre-tension**: only the surface form; beam form errors.  `pret1` misses
   the datcheck tolerance by 0.125 % (FRD matches).  The remaining difference
   is in the neighbourhood of the cut (element 4) and is attributed to the
   hourglass-free reduced-integration formulation.
7. **Reduced-integration hourglass control**: the `*PRE-TENSION SECTION` cut
   releases a zero-energy interface mode (C3D8R/C3D20R have no hourglass
   stiffness in `ccx-fem`).  The driver adds a relative diagonal
   regularization of `1e-6` for pre-tension models; the mode is orthogonal to
   the applied load, so the loaded solution is unchanged, and it lets
   `pret1` converge.  This is a workaround, not a substitute for hourglass
   control; cross-crate need: implement `hgstiffness` in the element crates.
8. **`*SURFACE BEHAVIOR` exponential/tabular**: represented by secant
   stiffness + arctan smoothing, because `ccx-contact` has no `p0`/`beta`
   law or tabular table.
9. **`PxNUy`**: needs the user subroutine `dload.f`; the first data value is
   used as a uniform pressure (documented).
10. **`*NO ANALYSIS`** FRD: no reference exists (`beamnoan` has only a
    `.dat.ref`); the writer still emits the mesh.
