# Contact backlog 7 — transformed mortar force, full `*ADJUST`, dynamic state, friction analysis

Owner: `rust/crates/ccx-contact`. Minimal call-site changes in
`ccx-solver` (`contact.rs`) and one line in `ccx-cli/src/main.rs`; no change to
`../src`, `../test`, `../doc` or the workspace manifest.

## 1. Files

* `crates/ccx-contact/src/facecontact.rs`
  * mortar physical force uses the **standard-basis** coupling
    `D_pa = int Phi~_p N_a` (`stressmortar.c` transformation) while the
    tangent keeps the dual `D~_pa = int Phi~_p N~_a`; `MortarCoupling` gains
    `d_dual`;
  * docs updated (the dual force statement removed).
* `crates/ccx-contact/src/lib.rs`
  * `ContactState::snapshot` / `restore` and `ContactStateSnapshot` (per
    increment mechanical history for dynamic/restart/output);
  * docs.
* `crates/ccx-solver/src/contact.rs`
  * `apply_adjust_to_model` (shifts the **reference node coordinates** like
    `adjustcontactnodes.f`);
  * `ADJUST=<node set>` handling: a named set adjusts all its nodes
    (`adjustcontactnodes.f` `iset != 0` has no tolerance test).
* `crates/ccx-cli/src/main.rs`
  * call `apply_adjust_to_model(&mut model)` before solving, so the continuum
    elements, contact projection and output use the adjusted geometry.
* tests: `crates/ccx-contact/tests/face_contact.rs`,
  `crates/ccx-contact/tests/contact.rs`.
* `rust/reports/CONTACT_BACKLOG7.md`.

## 2. Mortar: standard-basis force (the remaining ~6 %)

`createbd.f` builds `Ddtil = int Phi~_p N~_a` (diagonal by biorthogonality)
and `Dd = Ddtil * autinv`; `stressmortar.c` transforms the dual system back
to the **standard** basis. The physical nodal forces are therefore

```text
f_a^slave  = sum_p D_pa lambda_p n_p,      D_pa = int Phi~_p N_a
f_b^master = -sum_p B_pb lambda_p n_p,     B_pb = int Phi~_p Psi_b
```

with `N_a` the standard slave basis, not the tilde/dual basis. The previous
port used the diagonal `D~` for both force and tangent, distributing the
multiplier as `W_p lambda_p`; that gave a different nodal force pattern and
left `contact4_mortar` at 5.97 %.

The crate now stores both matrices:

* `MortarCoupling::d` — `int Phi~_p N_a`, used for the force rows (row sums
  are still `Z_p`);
* `MortarCoupling::d_dual` — `int Phi~_p N~_a` (`Ddtil`), used for
  `d lambda_p / d u_c = K D~_pc / Z_p` in the tangent and for the dual
  relative displacement of friction.

Verification against the CalculiX reference state (same geometry/displacements
as `contact4_mortar.dat.ref`): the reaction forces printed by CalculiX
(`*NODE PRINT RF`) are

```text
slave corners  -1.808354 N     slave mid-sides  +8.058354 N
master corners +5.139414 N     master mid-sides -11.38941 N
```

The crate produces `-1.808519` / `+8.057399` and `+5.1394` / `-11.3877`
(within 2e-3 N). The corner nodes are in **tension** in the physical
standard-consistent distribution; the pressure field is positive.

Result: `contact4_mortar` now **passes `datcheck`** (max deviation below the
1e-3 block tolerance), `cubesmortar`, `cubesmortar2` and `testmortar` pass
`frdcheck`. The `CONTACT` FRD block is still missing (19/1 lines), which is
`ccx-io`, not the contact numerics.

## 3. `*ADJUST` on the reference geometry

`adjustcontactnodes.f` moves `co`, not only the pairing: the element
stiffness, the output coordinates and the contact projection all use the
shifted geometry. The port only shifted `ContactRuntime::coords`, leaving the
continuum elements at the original positions.

`ccx_solver::contact::apply_adjust_to_model(&mut Model)` performs the shift
once before the solve using the existing projection/master logic; the CLI
calls it after parsing. The runtime adjustment is idempotent afterwards
(clearance is zero after the first shift). `ADJUST=<node set>` now uses the
node set and `adjustcontactnodes.f`'s "adjust every node of the set" semantics
(the parser stored `CONTACT` as a node set, not a keyword).

Measured:

| deck | before | after |
|------|-------:|------:|
| `punch1` (`ADJUST=0.005`) | 20.39 % | 19.92 % |
| `punch2` (`ADJUST=CONTACT`, node set) | 40.99 % | 41.04 % |

The element shift is applied (max shift `3.8e-2` on `punch2`), but it only
changes the displacements by up to `8.9e-5`; the remaining punch difference is
not the geometry shift. Note that `punch1.dat.ref` and `punch2.dat.ref` are
byte-identical in this checkout, and treating `ADJUST=CONTACT` as the numeric
`ADJUST=0.005` reproduces `punch1` exactly (19.92 %). The reference semantics of
`ADJUST=CONTACT` therefore cannot be the "infinitely far node set" that the
parser currently resolves; that decision belongs to `ccx-input`/`ccx-solver`
and is reported, not patched here.

## 4. `friction1` sparse tangent and temperature-dependent friction

`friction1` uses a 625-dof reduced system, above the nonlinear dense limit
(`max(max_dense_dofs=256, 512)`), so it takes the sparse `solve_ldlt` path.
The contact/friction tangent is non-symmetric in slip; the sparse path
symmetrises the reduced triplets and then Cholesky fails at iteration 2.
Evidence:

* with the Coulomb coefficient set to zero (`friction1` copy) the singular
  tangent disappears (the run then stops at the 50-iteration limit with
  `4.3e-4` residual);
* a copy using `ADJUST=0.005`/no friction also does not hit the sparse pivot.

A proper fix needs a general sparse LU (or a dense path for this size) in
`ccx-solver`/`ccx-nonlinear`; changing the contact tangent to a symmetric
approximation would change the friction physics. Reported, not changed.

Temperature-dependent friction: `ccx_model::Friction` only has
`coefficient: f64` and `stick_slope: Option<f64>`; there is no
temperature table, so a temperature-dependent `mu(T)` cannot be represented
without a parser/model change. The crate's `friction_heating_flux_with`
already supports the thermal side of friction (`*GAP HEAT GENERATION`), and
the gap-conductance table uses the point pressure and mean temperature.

## 5. Dynamic contact state

`ContactStateSnapshot` (public) + `ContactState::snapshot()` /
`ContactState::restore()` expose exactly the per-increment mechanics the
dynamic driver needs next to `ContactSnapshot`: per-node active flag,
pressure, gap, traction, normal, slip, normal/tangential velocity, and the
per-integration-point pressure, slip, area. The increment-local active-set
bookkeeping (`locked_*`, `last_nodes`, `freeze_*`) is intentionally excluded;
`begin_increment` regenerates it. The dynamic solver does not yet build a
contact runtime (separate task); the data hook is ready and tested.

## 6. Tests

`cargo test -p ccx-contact`: **81 tests, all green**
(15 lib + 22 contact + 29 face_contact + 7 large_sliding + 8 thermal).

New/updated:

* `quadratic_mortar_patch_has_positive_dual_weights` and the Tri6 variant:
  check the positive dual weights through `MortarCoupling::z` and the
  **standard-consistent** nodal forces (`-K gap/12`, `+K gap/3`;
  `0`, `+K gap A/3` for the triangle);
* `contact4_mortar_reference_quadratic_patch_force`: asserts the CalculiX
  reaction forces `-1.808354/+8.058354` (slave) and
  `+5.139414/-11.38941` (master) at the reference state, total 25 N;
* `contact_state_snapshot_roundtrips_the_per_increment_history`;
* existing tests unchanged.

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver`: all green (90 + 13 + 5 + 10 + 11 + 16 + 4 + 15).

`cargo test -p ccx-cli`: 27/28 golden; the failure
`golden_beampiso_plastic_nlgeom` is a no-contact plastic NLGEOM beam
(singular tangent, external regression, unchanged).

## 7. Deck results

| deck | before | after |
|------|-------:|------:|
| `contact4_mortar` | 5.97 % | **passes `datcheck`** |
| `cubesmortar`, `cubesmortar2` | ran | `frdcheck` passes (missing `CONTACT` block) |
| `testmortar` | ran | `frdcheck` passes |
| `contact1` | pass | pass |
| `contact3/4/5/6` | pass | pass |
| `ring2` | converges | converges; displacements match, dat diff is CAX `szz` output |
| `punch1` | 20.39 % | 19.92 % |
| `punch2` | 40.99 % | 41.04 % |
| `friction1` | sparse singular | sparse singular (analysis above) |
| `contact10/12/13/15/18/19` | external | unchanged |

## 8. Remaining

* `stressmortar.c` recovery is not reproduced: the crate applies the
  transformed-back **force**, which is what changes the solution; the
  nodal pressure output (`CPRESS`) still comes from the perturbed-Lagrange
  multiplier, not from a post-processing recovery.
* `slavintmortar` clipping is still the face Gauss rule; the experiment with
  the 7-point triangular fan produced identical pressures (the integrand is
  polynomial and both rules are exact), so it is not the remaining source.
* `*ADJUST=CONTACT`: the parser resolves `CONTACT` as a node set; the
  reference semantics of that 2.22 keyword (identical `punch1`/`punch2`
  references) need a parser decision.
* `friction1`: sparse non-symmetric Jacobian requires a sparse LU or a
  larger dense path (solver).
* Dynamic solver still has no contact runtime; `ContactStateSnapshot` is the
  exposed hook.
* Temperature-dependent `mu(T)` is absent from `ccx_model::Friction`.
* `ContactOutput` data is complete; copying it into `StepResult` remains the
  io/solver integration step.
