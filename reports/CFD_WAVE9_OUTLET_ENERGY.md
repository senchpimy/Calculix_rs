# CFD wave 9 — pressure-outlet mode and energy regression (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/`, `tests/`)
and this report were edited.  No `../src`, `../test`, `../doc`, workspace
manifest or other crate was modified.

## 1. Files changed

* `rust/crates/ccx-cfd/src/solver.rs`
  * consistent pressure-outlet treatment of the velocity-correction step:
    tangential velocity on a pressure-Dirichlet face with free velocity is
    taken from the adjacent interior nodes (zero tangential gradient);
  * new internal `Solver::pressure_nodes` / `neighbours` data;
  * module documentation of the outlet condition.
* `rust/crates/ccx-cfd/src/lib.rs`
  * crate documentation updated: outlet limitation removed, energy equation
    written in the total-enthalpy form and turbulence boundary data clarified.
* `rust/crates/ccx-cfd/src/types.rs`
  * `CfdThermal` documentation now states the enthalpy/pressure-work form.
* `rust/crates/ccx-cfd/tests/reference_decks.rs`
  * whole-domain velocity and outlet cross-flow checks for `cou2d`/`slant`.
* `rust/crates/ccx-cfd/tests/stress.rs`
  * parser extended to periodic temperature `*EQUATION`s;
  * `couette5` energy regression against `couette5.dat.ref`.
* `rust/crates/ccx-cfd/tests/turbulence.rs`
  * outlet `FREESTREAM SURFACE` values of `poi2dturb`.
* `rust/crates/ccx-cfd/tests/thermal.rs`
  * insulated uniform-temperature energy-conservation test.

## 2. Source references and conventions

* `src/e_c3d_prhs.f`, `src/applybounp.f`, `src/e_c3d_v2rhs.f`,
  `src/compfluidfem.c`: pressure increment `dp = p^{n+1}-p^n`; step 1 uses no
  pressure, step 3 applies `-dt/rho grad p^{n+1}`.  A pressure-Dirichlet
  node fixes the pressure scalar only; the tangential velocity is a free
  outflow quantity.
* `src/e_c3d_v1rhs.f` energy block:
  `enthalpy = sum shpv*(vcon(0)+p)` with
  `vcon(0)=rho(cp(T-Tref)+|u|^2/2)`, and
  `ff(0) -= shps*enthalpy + xsjmod*gradN.(t.u + k gradT)`.
  `solver.rs` already had the `u.grad p` and `rho u.grad(|u|^2/2)` parts of
  this term plus the `t.u` stress work; it was validated here (see §4) and is
  now documented and covered by a reference test.  No formula was changed.
* `src/initialcfdfem.f` / `src/applybounfem.f`: wall
  `k=0`, `omega=800 mu/(rho y_wall^2)`; freestream
  `omega_inf=10 U_inf/L`, `k_inf=10^-3.5 omega_inf`, applied to every node of
  the `FREESTREAM SURFACE` set (inlet and outlet in `poi2dturb`).

## 3. The outlet mode

`cou2d`/`slant` prescribe the linear inlet velocity and fix the pressure on
the whole outlet plane while leaving its velocity free.  In the correction
step the nodal pressure gradient supplies the normal (mass) correction, but
the tangential velocity produced by step 1 was left untouched because the
outlet pressure rows are Dirichlet and not part of the pressure Poisson
system.  That feedback grew into an odd–even cross-flow in the last element
(parabolic `v` up to 0.19 on `cou2d`, 0.15 on `slant`).

The fix is the natural outflow condition of the correction step: on a
pressure-Dirichlet face with free velocity the **tangential** part of the
corrected velocity is extrapolated from the neighbouring interior nodes
(zero tangential gradient); the normal component and every velocity-Dirichlet
component are unchanged.  `project_velocity` re-imposes the prescribed
components afterwards.  This is a documented approximation (a true
wall-normal distance is not available on a general unstructured face); it is
the finite-element equivalent of the usual `du_t/dn = 0` pressure-outlet
condition.

Before/after (full decks, tests reading the real `../test` decks):

| deck | quantity | before | after |
|---|---|---:|---:|
| `cou2d` | whole velocity max diff | 1.932e-1 | **~1.5e-3** |
| `cou2d` | outlet `max abs(v)` | 1.932e-1 | **1.50e-3** |
| `cou2d` | pressure range (ref 1) | 0.5654…1.3677 | **0.9556…1.0458** |
| `slant` | whole velocity max diff | 1.517e-1 | **~2.7e-3** |
| `slant` | outlet `max abs(v)` | 1.517e-1 | **1.05e-3** |
| `slant` | pressure range (ref 1) | −3.697…2.236 | **0.691…1.039** |

`cavity`, the Couette and Poiseuille decks and the transient/theta mass
tests are unchanged and green.

## 4. Energy equation

The `couette5` temperature block (reference maximum `1.371236`) is reproduced
to `3.61e-4` without changing the source.  Removing the pressure/enthalpy work
term `u.grad p` raises the deviation to `1.11e-1`; removing the stress-work
term `t.u` raises it to `3.58e-1`.  The source term was therefore already
present in the work tree and is now regression-guarded; the expected
`~1.5e-3` deviation is eliminated by it.

## 5. Tests added

* `tests/reference_decks.rs`
  * `cou2d_…`: interior + whole-domain velocity, outlet cross-flow `<5e-3`,
    pressure in `0.9…1.1`, net outflow `<1e-3`.
  * `slant_…`: same with pressure `0.5…1.1`.
* `tests/stress.rs`
  * `couette5_energy_matches_the_reference_temperature_profile`: periodic
    temperature `*EQUATION`s + fixed walls, `max diff < 1e-3`, peak matches
    the reference block maximum.
* `tests/turbulence.rs`
  * all non-wall outlet nodes have exactly `k_inf`, `omega_inf`.
* `tests/thermal.rs`
  * `an_insulated_uniform_temperature_is_conserved`.

Commands run:

```text
cargo test -p ccx-cfd                          # all green
cargo clippy --all-targets -p ccx-cfd          # clean (only workspace-manifest warnings)
cargo test -p ccx-solver -p ccx-cli --no-fail-fast  # all green
```

## 6. Remaining limitations / other crates

* **Pressure blocks.**  `cou2d`/`slant` velocity and outlet cross-flow now
  match the reference, but the pressure still deviates (up to 4.6 % on
  `cou2d`, up to 31 % on `slant`) from the uniform `p = 1` reference.  The
  pressure checkerboard is a property of the equal-order Q1/Q1 pressure
  operator and is not addressed here; it is no longer amplified by the
  outlet velocity.
* **Turbulence periodic MPCs** (`k`/`omega` `*EQUATION`) are not added to the
  public API because **no deck in `../test` uses them**: `poi2dturb` is the
  only turbulent deck and has no `*EQUATION`.  Wall, freestream and outlet
  values are tested.
* **Foreign test edits.**  During the first `ccx-solver` run another agent's
  edit produced a transient failure in
  `crates/ccx-solver/tests/coupling_tie.rs`
  (`distributing_coupling_is_a_weighted_average`).  That test no longer
  exists in the current tree and the final `--no-fail-fast` run of
  `ccx-solver` + `ccx-cli` is fully green.  Nothing in `ccx-solver` was
  touched by this task.
