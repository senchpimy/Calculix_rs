# Backlog integration 3 — MPC BEAM, contact output, sensitivity (`ccx-solver`, `ccx-cli`)

Scope: the backlog items assigned to `rust/crates/ccx-solver` and
`rust/crates/ccx-cli`.  `ccx-model`, `ccx-input`, the element crates,
`ccx-io`, `ccx-regression`, `../src`, `../test`, `../doc` and the workspace
manifest were **not** modified.  `ccx-solver/Cargo.toml` now links the
existing `ccx-io` and `ccx-opt` crates (path/workspace deps of this crate
only).

## 1. Files

### Added

* `rust/crates/ccx-solver/src/sensitivity.rs` — `*DESIGN VARIABLES`
  (`TYPE=COORDINATE`), `*DESIGN RESPONSE` (`MASS`, `STRAINENERGY`,
  `*-DISP`, `MISESSTRESS`, `PS1STRESS`, `PS3STRESS`), external design
  normals, finite-difference response gradients, `.dat`/`.frd` payloads.
* unit tests in `mpc.rs` (`beam_mpc_tests`) and `contact.rs`.
* this report.

### Modified

* `ccx-solver/src/mpc.rs`
  * `MpcEquation` gained the additive `constant` field (affine MPC);
  * `*MPC, BEAM` generation from `Model::mpcs` (`beammpc.f`,
    `nonlinmpc.f` 731-826), including the Newton constant `|u_a-u_b|²/c_j`;
  * `generate_equations_at` accepts the current displacement field.
* `ccx-solver/src/constraints.rs` — forwards the MPC constant into the
  affine transformation and exposes `build_constraints_with_displacements`.
* `ccx-solver/src/contact.rs` — `ContactRuntime` keeps the last
  `ccx-contact` blocks and pair names and exposes `output()` /
  `pair_names()`.
* `ccx-solver/src/nonlinear.rs` — one `ContactSnapshot` per converged
  increment (`NonlinearState::contact`).
* `ccx-solver/src/lib.rs`
  * `ContactSnapshot`/`ContactPairSnapshot` and `JobResults::contact`;
  * `JobResults::sensitivity`;
  * `DeckExtras::{design_variables, sensitivity}`;
  * fixed-point driver for `*MPC, BEAM` (`solve_step_iterating_beam`);
  * sensitivity-step dispatch (no equation is solved).
* `ccx-cli/src/main.rs`
  * raw-deck scan of `*DESIGNVARIABLES`/`*DESIGN VARIABLES`,
    `*SENSITIVITY`, `*DESIGN RESPONSE`;
  * contact output conversion to `ccx_io::ContactPrintSet` /
    `ContactFrdBlock` and the new writer calls;
  * `.dat` `writeobj.f` table and `.frd NORM`/`SEN*` blocks;
  * `TOTALS=ONLY` post-processing for `*NODE PRINT` (a writer gap of
    `ccx-io`).

## 2. Source mapping

### `*MPC, BEAM` (`../src/beammpc.f`, `nonlinmpc.f` 731-826)

For the two end nodes the dependent direction is the largest initial
coordinate difference; the other two relative translations are released and
the auxiliary node of `beammpc.f` is folded into the affine constant:

```text
u_a,j = c_j^-1 [ -c_k u_a,k - c_l u_a,l + c_j u_b,j + c_k u_b,k + c_l u_b,l - R ]
c = 2 (x_a + u_a - x_b - u_b),  R = |d|² - |d0|²
```

With total displacements as unknowns the Newton right-hand side reduces to
`|u_a-u_b|²`, which is the constant used by the driver.  The linear driver
repeats the solve until the displacement is stationary (the original updates
the coefficients inside each Newton iteration).

### Contact output (`printoutcontact.f`, `frd.c` 1657-1706)

`ContactRuntime::evaluate` now retains the `ccx-contact` blocks.  The CLI
integrates them with `PairContactOutput` (force, moment, area, centre of
gravity, mean normal, nodal `COPEN/CSLIP/CPRESS/CSHEAR`) into
`ccx_io::ContactForces` / `ContactPrintSet` and
`ccx_io::ContactFrdBlock`; the master normal is negated exactly like
`printoutcontact.f` lines 169-173.  `*CONTACT FILE` selects FRD blocks.

### Sensitivity (`designvariabless.f`, `designresponses.f`, `sensi_coor.c`,
`normalsonsurface_se.f`, `calcstress.f`, `objective_shapeener_*`,
`objective_mass_dx.f`, `objective_stress.f`, `objective_disp*.f`,
`writeobj.f`, `frd_sen.c`)

* design direction = sum of unit normals of external faces, fixed dof
  components removed, then normalised (`normalsonsurface_se.f` 508-522);
* response values: total element energy, mass, displacement norm, KS
  von Mises, and `calcstress.f` principal stresses with its exact sorting
  branches;
* gradients by central finite differences of the same discrete response
  (the original is analytic; documented deviation);
* `writeobj.f` prints function value and `sqrt(sum dF/ds²)`;
* `frd_sen.c` blocks: `NORM` (design normals), `SENENER`, `SENMASS`,
  `SENDIS*`, `SENMISE`, `SENPS1`, `SENPS3`, with `DFDN` = raw derivative
  and `DFDNFIL` = unit-length normalised derivative.

## 3. Deck results (original `datcheck.pl`/`frdcheck.pl`, 1e-3)

| deck | before | after |
|---|---|---|
| `beammpc` | `*MPC BEAM` ignored; z tip `7.65e-3` | MPC applied; z `2.45e-3`; **dat 3.49 %**, frd pass |
| `beam8p_mpc` | pass | **pass** dat+frd |
| `contact5` | no `*CONTACT PRINT`, no totals | **pass dat** (statistics + `TOTALS=ONLY`) |
| `contact18` | no `CONTACT` FRD block | **CONTACT FRD pass**; dat still fails (explicit dynamic energy/contact spring blocks) |
| `sens3d` | empty dat, no `SEN` block | response value exact, NORM exact; dat 0.50 %, frd derivative 150 % (see gaps) |
| `opt1` | empty dat | step 2 table exact within 2.8 %; feasible-direction step missing |
| `beam_sens_stress_coord1` (+`_implicit`, `_explicit`) | empty dat | **dat pass**; frd raw `DFDN` matches, `DFDNFIL` needs the `*FILTER` pass (170 %) |
| `beam_sens_ps13` | empty dat | MISES exact; PS1/PS3 value 2.5 % / sorting/convention gap |

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli` — **all green**
  (28 golden/procedure, 71 solver unit, 13 coupling/tie, 12 procedures,
  15 statics, 10 elements, 4 fluid, CLI).
* New tests: `beam_mpc_releases_the_longest_direction`,
  `beam_mpc_updates_its_newton_constant`,
  `contact_output_is_retained_after_evaluation`.
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli` — no warnings from
  these crates (only the pre-existing workspace-manifest unused-dependency
  warnings).

## 5. Remaining gaps

1. **`*MPC, BEAM` geometric nonlinearity**: the fixed point handles the
   constraint, but the solid part is still solved with linear geometry.
   `beammpc` misses 3.5 % because CalculiX also switches the whole model to
   the total-Lagrangian driver (`mpcs.f` sets `iperturb(2)=1`).  The
   nonlinear driver would need to rebuild the BEAM coefficients every Newton
   iteration.
2. **Sensitivity gradients**:
   * `STRAINENERGY` derivative is 2.5× the reference for `sens3d` although
     the value is exact (the analytic `objective_shapeener_dx.f` result is
     not reproduced by the coordinate finite difference, probably because
     it holds the design-independent part of the load/energy fixed);
   * `PS1STRESS`/`PS3STRESS` still differ from `calcstress.f` (2.5 %), and
     `beam_sens_ps13` inherits it;
   * `DFDNFIL` needs `filterbackwardmain.c` (`*FILTER`), not implemented.
3. **`*FEASIBLE DIRECTION`/`*OBJECTIVE`/`*CONSTRAINT`** output
   (`feasibledirection.c`, active set, Lagrange multipliers,
   `fminsirefine`) is not written; `opt1` step 3 is missing.
4. **`contact18` `.dat`**: explicit dynamic contact-spring energy and the
   `*EL PRINT` energy totals are not produced by the dynamic driver.
5. **`*USER MATERIAL`** and **`*MODEL CHANGE`** (item 4) were not reached;
   the existing parser/nonlinear errors remain.
6. Cross-crate needs: `*CONTACT PRINT TOTALS=ONLY` belongs in `ccx-io`
   (`OutputRequest` only stores `totals: bool`); the `SEN*`/`NORM` writer
   blocks should move to `ccx-io` once its API is extended.
