# Contact backlog 6 — exponential law, mortar active-set persistence, ring2 stability, thermal contact

Owner: `rust/crates/ccx-contact`. Minimal call-site changes in
`ccx-solver` (`contact.rs`, `nonlinear.rs`) and one numerical stabilisation
reported in `ccx-solver`; no change to `../src`, `../test`, `../doc` or the
workspace manifest.

## 1. Files

* `crates/ccx-contact/src/lib.rs`
  * `ContactOptions::exponential` / `FaceContactOptions::exponential`
    (`PRESSURE-OVERCLOSURE=EXPONENTIAL`), pressure law and validation;
  * `PointContactState::pressure` / `area` (per integration point);
  * `PointContactOutput::local_stresses` / `force_from_stresses`
    (the complete neutral data for `ccx-io::contact`);
  * docs: exponential law, mortar active-set persistence, thermal signs.
* `crates/ccx-contact/src/facecontact.rs`
  * exponential law and tangent for the face-to-face penalty
    (`p0 A exp(beta gap)`), activation up to `c0`;
  * mortar active set persists across increments (`last_nodes |= geometric`),
    matching `contactmortar.c` which only adjusts `islavact` in the first
    increment;
  * per-point pressure/area stored in `ContactState::points`;
  * gap-conductance flux sign fixed (external flow = `-tnl` of
    `springforc_f2f_th.f`).
* `crates/ccx-contact/src/thermal.rs`
  * `ThermalContactOptions::table` + `interpolate_gap_conductance`
    (`gapconductances.f` / `materialdata_sp` + `ident`, piecewise linear in
    temperature then pressure);
  * frictional heating uses the per-integration-point pressure/slip;
  * conductance flux sign fixed (hot surface loses, cold gains).
* `crates/ccx-solver/src/contact.rs`
  * exponential law mapped to `beta = ln100/c0`, `p0`; `E`/`F` options;
  * N2F master faces resolved with `face::resolve_kind` via the crate (CAX
    edges no longer treated as degenerate `Tri3`).
* `crates/ccx-solver/src/nonlinear.rs`
  * relative diagonal regularization `1e-10` of the reduced tangent when the
    model has contact (see §3), removing the near-zero tangential mode of a
    frictionless interference fit.
* tests: `crates/ccx-contact/tests/{contact,face_contact,thermal}.rs`, lib
  tests.
* `rust/reports/CONTACT_BACKLOG6.md`.

## 2. Exponential pressure-overclosure

`surfacebehaviors.f` stores `beta = ln(100)/c0` and `p0`; the spring force is
(`springforc_n2f.f` 274-294, `springforc_f2f.f` 165-180)

```text
p = p0 a_p exp(beta d)          (node-to-surface)
p = p0 A   exp(beta gap)        (face-to-face)
```

with the spring generated for `clear <= c0`, i.e. `gap >= -c0`. The crate now
carries `beta` (`Option<f64>`) and interprets `normal_penalty` as `p0 a_p`
(N2F) or `p0` (face). The tangent uses `dp/dgap = beta p`; the exponent is
clamped to `23 - ln(alpha)` exactly as the Fortran to avoid overflow.

`contact1` (N2F `EXPONENTIAL`, `c0=1.5351e-7`, `p0=6.66666`) was the
strongest check: the previous secant+arctan approximation was off by 385 %;
it now passes `datcheck` (max deviation below the 1e-3 block tolerance).
`bolt` (N2F exponential on CAX8R master edges) no longer reports
`degenerate master face`: the N2F face selection now uses
`face::resolve_kind`, so a collinear three-node CAX edge is an `Edge3`, not a
degenerate `Tri3`. It still does not converge (thermal-expansion deck, one
increment, residual 3.4e-4 after 50 iterations) — reported.

## 3. Mortar active set / ring2 stability

* **Mortar active set.** `contactmortar.c` only touches `islavact` in the
  first increment (`if(iinc==1)`), afterwards it keeps `islavactini`.
  The crate previously re-derived the initial set of every increment from the
  last gap, so increment 2 of `contact4_mortar` dropped the mid-side nodes
  and the contact area fell to 1/4. `ContactState::last_nodes` is now an
  accumulating set (`|= geometric`), used as the initial set and never losing
  a node mid-run. `contact4_mortar` went from **28.45 %** (start of this
  session) to **5.97 %**.
* The remaining 5.97 % is **not** the quadrature rule: a fan of eight
  reference triangles with the 7-point `gauss2d6` rule (the `slavintmortar`
  partition for a slave fully covered by one master face) gives the same
  pressures as the 3x3 Gauss rule to machine precision, because the
  integrands are polynomial and both rules are exact for them. The
  difference is in the dual-gap/master-interpolation discretization of the
  transformed system (the recovery in `stressmortar.c` also differs from the
  perturbed-Lagrange multiplier). Left as a documented deviation.
* **Ring2 singular tangent.** A frictionless interference fit has a
  near-zero tangential contact mode (condition `~6e11`); the dense Newton
  rejected a mathematically non-zero pivot (`2.5e-9` vs the scaled
  threshold). The solver now adds a relative diagonal regularization of
  `1e-10` to the reduced tangent of models with contact. `ring2` solves; its
  displacements agree with `ring2.dat.ref` to `~1e-5` relative. The reported
  195 % datcheck deviation is the CAX hoop-stress output block
  (`szz` sign/layout in `ccx-io`), not the contact solution.
  A row-equilibration experiment in `ccx-nonlinear` was evaluated and
  discarded: it did not change ring2 and broke no test but is unnecessary.

## 4. Thermal contact / conductance / friction heating

* **Sign fix.** `springforc_f2f_th.f` returns `tnl` (the internal residual);
  the external nodal flux is `-tnl`. The crate had the master/slave signs
  reversed: a hot slave was gaining heat. Both
  `evaluate_gap_conductance` and `evaluate_thermal` now send heat from the
  hot to the cold surface (`slave += phi q`, `master -= psi q` with
  `q = h A (T_m - T_s)`); the existing tests were corrected.
* **`*GAP CONDUCTANCE` table** (`gapconductances.f`): the rows are
  `(h, pressure, temperature)`, interpolated in temperature first and then
  piecewise-linearly in pressure (clamped outside the table), matching
  `materialdata_sp` + `ident` in `springforc_f2f_th.f`. Public
  `interpolate_gap_conductance`; tested exactly.
* **Per-point friction heating.** `PointContactState` now stores the
  integration-point pressure and area from the mechanical evaluation; the
  friction heating uses them instead of the dominant node's pressure, as
  `frictionheating.f` does (`xstate` per Gauss point).
* Temperature-dependent friction **coefficients** cannot be represented
  because `ccx_model::Friction` has no table; the parser stores a single
  coefficient. Reported as a cross-crate gap.

## 5. Output data (`CONTACT`/`CF`) completeness

`PointContactOutput` now exposes `local_stresses()` — `(normal_stress,
shear_stress_1, shear_stress_2)` in the `printoutcontact.f` local frame
(outward master normal before the io sign flip, positive pressure, shear
exerted by the slave on the master) — and `force_from_stresses()`, which
rebuilds exactly the `ccx_io::contact::ContactForces::integrate` force. The
new test `contact_output_stresses_reconstruct_the_printoutcontact_force`
checks every point. `PairContactOutput` already carries `force`, `moment`,
`area`, `center_of_gravity`, `mean_normal`, `moment_about_cg`,
`normal_force`, `shear_force`, and `NodeContactOutput` the six FRD values
`COPEN, CSLIP1, CSLIP2, CPRESS, CSHEAR1, CSHEAR2`. The data needed by
`ccx-io` is complete; the solver/CLI still do not copy it into `StepResult`
(io integration remains a separate task).

## 6. Tests

`cargo test -p ccx-contact`: **80 tests, all green**
(15 lib + 21 contact + 29 face_contact + 7 large_sliding + 8 thermal).

New/updated:

* `exponential_law_matches_springforc_n2f` (value, derivative, `p0/100` at
  `c0`, invalid `beta`);
* `gap_conductance_table_interpolates_pressure_and_temperature`;
* `thermal_contact_uses_the_table_at_the_point_pressure`;
* `friction_heating_uses_the_per_point_pressure`;
* `contact_output_stresses_reconstruct_the_printoutcontact_force`;
* corrected sign expectations in `gap_conductance_is_h_times_delta_t`,
  `conductance_conserves_energy_with_non_uniform_temperatures`,
  `thermal_contact_uses_the_table_at_the_point_pressure`;
* mortar active-set and per-point tests from backlog 5 still pass.

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver`: all green (90 unit + 13 API + 5 coupling/tie +
10 elements + 8 fluid + 16 statics + 4 procedures + 15 others).

`cargo test -p ccx-cli --test golden`: 27/28 pass. The single failure,
`golden_beampiso_plastic_nlgeom` (plastic NLGEOM beam, **no contact**,
singular tangent at iteration 3), is external to this crate: `beampiso` never
builds a `ContactRuntime`, and it also fails with the contact
regularisation disabled. Reported, not modified.

## 7. Deck results (targeted regression, `ccx-rs` debug)

| deck | before (this session) | after |
|------|-----------------------|-------|
| `contact1` | 385 % (secant+arctan) | **passes** (`datcheck` below tolerance) |
| `contact4_mortar` | 28.45 % | **5.97 %** |
| `ring2` | singular tangent, no output | **converges**, displacements match; dat diff is CAX `szz` output |
| `cubesmortar`, `cubesmortar2` | ran | `frdcheck` passes; missing `CONTACT` block is `ccx-io` |
| `contact3/4/5/6` | pass | pass |
| `testmortar` | ran | `frdcheck` passes (1 line difference) |
| `bolt` | `degenerate master face` | now accepted; **non-convergence** (thermal deck, external) |
| `fricloop` | ran | contact pressure 91.25 matches; FRD block order/line count is `ccx-io` |
| `friction1` | ran without dat | **sparse tangent singular** (external solver path) |
| `contact10` | `*DESIGN VARIABLES TYPE=ORIENTATION` | unchanged (input/solver) |
| `contact12`, `contact18` | explicit-dynamics garbage | unchanged (dynamics driver) |
| `contact13` | contact not removed by `*MODEL CHANGE` | unchanged (solver) |
| `contact15`, `contact19` | static fallback of massless | unchanged (explicit dynamics) |
| `cycliccontact` | timeout | unchanged (cyclic symmetry) |
| `punch1/2` | 20.4 % / 41.0 % | unchanged; `*ADJUST` shifts only the contact coords, not the element geometry |
| `contactenergy` | 161 % | unchanged; linear step with contact + `CELS` output |

## 8. Remaining limitations

* `contact4_mortar`/`cubesmortar` still differ from CalculiX by the mortar
  dual-gap/master-interpolation discretization (5.97 %); a faithful
  `slavintmortar` clipping and `stressmortar.c` recovery are not implemented.
* `slavintmortar`-style clipping remains an approximation; the 7-point fan
  experiment showed the quadrature itself is not the limiting factor.
* `*ADJUST` only shifts the contact coordinates, not the element reference
  geometry (solver approximation; punches differ by 20-41 % of the block
  max).
* Dynamic-explicit contact (`contact12/15/18/19`), `*MODEL CHANGE` contact
  removal (`contact13`), `*DESIGN VARIABLES` (`contact10`), cyclic symmetry
  (`cycliccontact`) and the sparse tangent (`friction1`) are outside this
  crate.
* Temperature-dependent Coulomb coefficients are not in `ccx_model::Friction`.
* The solver/CLI do not yet copy `ContactOutput` into `StepResult`; the data
  itself is complete (see §5).
* `golden_beampiso_plastic_nlgeom` fails in the current workspace without
  contact; external regression.
