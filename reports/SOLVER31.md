# Solver wave 31 — explicit massless contact, damage, composite shell3

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli`.  No edits to
`ccx-model`, `ccx-input`, the element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc`, the workspace manifest, or
`ccx-solver/src/expand_integration.rs`.

## 1. Explicit massless contact (`contact15/15lin/16/17/19`)

Implemented in `ccx-solver/src/dynamic.rs` and `contact.rs`:

* massless contact uses the **consistent** internal mass block with the
  slave/master boundary dofs masked (`explicit_mass_is_consistent`);
* no kinematic predictor in the massless path (`u_prev = u0 - dt*v0`);
* boundary displacement `U_b^{n+1}` is solved **before** the internal update and
  passed into the internal RHS;
* partition built from `MasslessPartition::from_boundary` including both slave
  and master reactions;
* node-to-surface massless runtime (`gencontelem_n2f`), active set derived from
  free boundary gapnorm `W_b^T y0`;
* NLGEOM explicit refreshes the tangent `K_t` at the old configuration and
  uses `K_t * u_stiff` in the massless internal RHS (non-massless uses the
  total-Lagrangian `ExplicitNonlinear` internal force);
* friction populated for all element-face surface nodes.

| deck | before (CONTACT_BACKLOG11) | now |
|---|---:|---:|
| `contact15` | first step 12.5 %; DAT/FRD huge | **PASS** (no dat/frd deviation), 0.945 s debug |
| `contact15lin` | pass | **PASS**, 0.139 s debug |
| `contact16` | first 12.5 %; 7178 % / 4.48e5 % | DAT 0.709 % (first deviation at inc 87), FRD first deviation 11.22 % (near-zero `ENER`), 1.067 s debug |
| `contact17` | first 12.5 %; 7178 % | DAT 0.709 %, 1.147 s debug |
| `contact19` | FRD 7178 % | FRD 0.709 %, 0.950 s debug |

Residual on 16/17/19 is the frictional tangential update; frictionless
`contact15` is exact.

## 2. `damage1` / `damage2`

Source-first fixes in `nonlinear.rs` and `ccx-cli/src/main.rs`:

* `*TEMPERATURE,LINTEMP` is read by the CLI into nodal step temperatures
  (`a,b,c,d1,t1,d2,t2` plane interpolation);
* damage is accumulated only on the converged state (`calcdamage` is
  post-increment in `nonlingeo.c`), not during Newton trial residuals;
* the Johnson-Cook damage temperature uses the **target** nodal temperature
  (`t1` in `calcdamage.f`), while mechanical temperature remains ramped;
* a displacement predictor from the previous increment removes the local
  boundary-layer residual jump at the start of an increment, and the dense
  nonlinear path uses an error-tolerant backtracking Newton with a partial-pivot
  LU fallback;
* the adaptive `*STATIC` path uses one substep per increment (the previous
  4-way split created spurious reduced-integration modes);
* `DUCT` DAT output matches the reference two-blank-line layout.

| deck | before | now |
|---|---:|---:|
| `damage1` | all `DUCT` = 0 | `2.563947e-02` (IP1-4) / `3.024909e-02` (IP5-8) vs `2.591609e-02` / `3.057543e-02` (**1.067 %**); 65.76 s debug, 1.70 s release |
| `damage2` | all `DUCT` = 0 | `1.162643e-01` all 8 IPs vs `1.175186e-01` (**1.067 %**); 66.17 s debug, 1.69 s release |

State-variable damage output is nonzero and now uniform/two-level as in the
references.  Element deactivation after `omega_D > limit` is not triggered in
these two decks because the computed damage stays below `limit`.

## 3. `shell3` composite shell

In `ccx-solver/src/lib.rs` / `elements.rs`:

* completed the rigid through-thickness tie of the interior layer nodes
  (`complete_composite_shell_mpcs`) and registered the generated equations in
  `ExpandedModel::mpc` as well as global/step equations;
* removed the `LayeredShell` C3D20R hourglass stiffness override (with the
  rigid layer constraints the native C3D20R path is no longer hourglass
  dominated; the previous override made the plate ~3× too stiff);
* normalized composite-shell per-layer pressure mapping to the outer face
  matching the source shell `P` convention (`normalize_composite_shell_pressures`).

| deck | before (current tree without the solver completion) | now |
|---|---:|---:|
| `shell3` DAT | 261.12 % | **16.52 %**; second layer filled |
| `shell3` FRD | 422.23 % | **59.92 %** |
| `shell3` golden displacements | — | **PASS** (golden test) |
| `shell7` / `shell7rot` FRD | 0.613 % | unchanged 0.613 %, 0.014 s debug |

Remaining `shell3` error is the residual/manual distinction between
`ccx-expand`'s one-brick-per-layer expansion and CalculiX's single
`C3D20RLC` brick with 16 through-thickness integration points
(`ccx-expand`/`expand_integration.rs` owner).

## 4. Not advanced this wave

`segment*` cyclic cos/sin seam/axis, real `*COMPLEX FREQUENCY` (gyroscopic
pencil/modal reduction for `rotor*`), `thread`/`metalforming` timeouts, and
sensitivity `*FEASIBLE DIRECTION`/`DFDNFIL` remain as in SOLVER30.

## 5. Tests / quality

* Added `nonlinear::tests::damage_temperature_uses_target_not_ramped_field`.
* `cargo fmt -p ccx-solver -p ccx-cli` applied.
* `cargo test -p ccx-solver -p ccx-cli`: **all green** (95 solver lib, 13
  API, 5 coupling/tie, 10 elements, 16 expansion, 47 fluid decks, 4
  procedures, 15 statics, 28 CLI golden, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the pre-existing workspace-manifest unused-dependency
  warnings).
