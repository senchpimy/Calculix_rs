# CFD wave 19 — TRIAGE18 CFD decks and turbulence output (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/`, `tests/`)
and this report were edited.  No `../src`, `../test`, `../doc`, workspace
manifest or other crate was modified.

## 1. TRIAGE18 CFD decks: ownership

| deck(s) | TRIAGE18 | classification |
|---|---|---|
| `cou2d` | pass | already fixed (pressure/velocity/temperature) |
| `slant` | fail | energy is near the analytic Couette profile; the `.dat.ref` temperature block is inconsistent with its own velocity (`CFD_WAVE11`, §4); documented, not changed |
| `poi2dturb` | fail | **ccx-cfd**: `VSTRES`/`Y+`/`U+` improved here (§3); `V3DF` flow discretization and `K`/`OM` remain documented limitations; `size` is `ccx-io`/`ccx-cli` |
| `coucyl`, `couseg` | fail | **`ccx-solver`**: `cfd_bcs` ignores `*TRANSFORM,TYPE=C` and `cfd_constraints` does not rotate local-frame equations (§4) |
| `coucylcent`, `coucylcent2` | fail | **`ccx-solver` + `ccx-cfd` API**: same `*TRANSFORM` gap plus no centrifugal/Coriolis body force in the CFD API |
| `coucylcomp`, `coucylcentcomp`, `cousegcomp` | error | **`ccx-solver`/classifier**: `*CFD,COMPRESSIBLE` is routed to the incompressible solver; compressible flow is out of scope of `ccx-cfd` (§4) |
| `channelcbs` | error | **`ccx-solver`/classifier**: `*CFD,SHALLOW WATER` is out of scope of `ccx-cfd` (incompressible); `mu=0` comes from the solver property extraction |
| `artery*`, `channeljoint*`, `gaspres`, `networkmpc2`, `primaryair` | fail/error | network / channel-junction / forced-vortex `ccx-solver`/`ccx-fluid` |

## 2. Changes in `ccx-cfd`

* `src/solver.rs`
  * **Nodal stress extrapolation** following `src/extrapolatefem.f`: the
    integration-point stresses are extrapolated to the element vertices with
    the source matrices (`a8` for 8-point `F3D8`, `a2` for `F3D6`, constant
    for reduced/first-order rules) and averaged over the elements sharing each
    node.  Replaces the former shape-function-weighted average, which biased
    a linear stress toward the element centre.  A 2-D bilinear analogue is
    used for the `CPS4`/`CPE4` convenience elements.
  * Unit tests checking that the `a8`/`a4` matrices reproduce linear fields.
* `src/types.rs`, `src/solver.rs`, `src/turbulence.rs`, `src/lib.rs`
  * new `CfdDof::TurbulentKineticEnergy` and `CfdDof::SpecificDissipation`
    constraints;
  * cyclic fluid pressure MPCs are reused for `k` and `omega` as in
    `src/applybounfem.f` (explicit `k`/`omega` constraints take precedence);
  * documented the reuse and the new Dof variants.
* `tests/turbulence.rs`
  * `explicit_periodic_turbulence_constraints_are_applied`;
  * `cyclic_pressure_mpcs_are_reused_for_turbulence`.

## 3. Before/after on `poi2dturb`

Using the rebuilt `ccx-rs` and the unchanged `datcheck` criteria:

| quantity | before | after |
|---|---|---|
| `VSTRES` deviating lines | 306 | **198** |
| `TURB3DF` `Y+` mean / max relative error | 2.28 % / 10.9 % | **0.08 % / 0.25 %** |
| `TURB3DF` `U+` mean / max relative error | 2.43 % / 11.9 % | **0.10 % / 0.53 %** |
| `V3DF` max relative deviation | 1.93e-3 | 1.93e-3 (unchanged) |
| `PS3DF` / `TS3DF` | 96 / 78 deviations | unchanged |
| `TURB3DF` `K`/`OM` | wave-7 range | unchanged |

`couette1`, `couette2`, `couette5` and `cou2d` still pass; `slant` is
unchanged (stale temperature reference).

### Why `V3DF`/`K`/`OM` are unchanged

* **`V3DF`.**  A laminar run of the same deck gives the same velocity field as
  the turbulent one (the turbulent viscosity is `~3e-4` against `mu = 1`), so
  the `0.5 %` entrance-profile difference is the CBS flow discretization:
  the port uses the lumped mass and a conservative `h^2 rho/(4 mu)` step
  (the source `compdt.f` uses `h^2 rho/(2 mu)`), which changes the `dt/2`
  characteristic term.  A consistent-mass solve (the source `solveeq.c`
  formulation) was re-tested and destabilises the temperature field on this
  deck; using the source time step with the lumped update also diverges
  (`|u|` ~ 67 near the inlet), confirming the documented stability margin.
  This is the same limitation already recorded in `CFD_WAVE8_SVF.md` §6 and
  `CFD_WAVE7.md`.
  A source-faithful **boundary traction** term
  `+dt integral N (t . n) dA` (face loop of `src/e_c3d_v1rhs.f`) was also
  tried: it reduced the `poi2dturb` deviations further (VSTRES 198 → 150,
  V3DF 100 → 84, PS3DF 96 → 66, TS3DF 78 → 42) and kept `cou2d`/`couette1/2/5`
  green, but made the synthetic open-end Couette tests (`tests/couette.rs`)
  stop converging within `max_iter = 20000`.  It was therefore reverted; the
  omission of the boundary traction remains a documented deviation.
* **`K`/`OM`.**  The reference field stays close to `k_inf/omega_inf`
  (`K <= 3.25e-3`); the port's steady SST balance gives `K ~ 5.3e-3` in the
  bulk (production `rho nu_t P` against the controlled-decay/dissipation
  balance, with the wall distance model of `calcshapef.c`).  `TURB3DF` is
  not in the `datcheck` deviations, and the wall/freestream values match
  exactly; the transport discretization difference is documented.

## 4. Items outside `ccx-cfd` (evidence / proposed patches)

1. **`coucyl`, `couseg`, `coucylcent`, `coucylcent2` — `*TRANSFORM` in
   `ccx-solver/src/fluid.rs`.**
   The decks contain `*TRANSFORM,TYPE=C,NSET=Nall` and prescribe local dofs
   (`Nwallin,2,2,2.`, `Nwallout,2,2,1.`).  `cfd_bcs` (`fluid.rs`) copies
   `boundary.value` straight into the global velocity array and never calls
   `ccx_solver::transform::axes_at`; `cfd_constraints` likewise passes local
   `*EQUATION` coefficients as global dofs.  The result is a non-axisymmetric
   field (`coucyl` outlet `v_y = 0.64` instead of `1.6`).  Proposed patch:
   in `cfd_bcs`, map every transformed boundary node through
   `transform::axes_at` (local → global); in `cfd_constraints`, build the
   local-frame velocity relations and rotate them per node.
2. **`coucylcent`, `coucylcent2` — rotation body force.**
   These decks also need the centrifugal/Coriolis term of
   `src/e_c3d_v1rhs.f` (`omx`, `bodyfx`); `ccx-solver` does not pass the
   `*DLOAD`/rotation data and `ccx-cfd` has no body-force API.  Either add
   the field to `CfdSetup` or classify the decks unsupported.
3. **`coucylcomp`, `coucylcentcomp`, `cousegcomp`, `channelcbs` —
   compressible / shallow-water routing.**
   `*CFD,COMPRESSIBLE` and `*CFD,SHALLOW WATER` are out of scope of the
   incompressible `ccx-cfd` solver (`lib.rs` documents this).  `ccx-solver`
   routes them through `solve_steady_advanced` with no compressibility
   flag, so they fail in the temperature solve (`NaN`) or with `mu = 0`.
   Proposed patch: detect `COMPRESSIBLE`/`SHALLOW WATER` in the fluid step
   dispatch and return a precise `Unsupported` error, or implement the
   compressible branch in `ccx-solver`/`ccx-cfd`.
4. **`poi2dturb` `size` deviation.**
   `poi2dturb.dat.ref` is empty (the deck has only `*NODE FILE`, no
   `*NODE PRINT`), but `ccx-rs` writes a 1-line `.dat`.  `ccx-io`/`ccx-cli`
   should not emit a `.dat` body/header when there are no node/element print
   requests.
5. **`slant` temperature reference.**
   The `.dat.ref` temperature block is inconsistent with its own velocity
   (`u = y` → analytic `T = y(1-y)/2`, peak `0.125`; reference peak
   `0.1487`).  The port's peak `0.1295` is close to analytic; see
   `CFD_WAVE11_TEMP_VELOCITY.md` §4.  No change was made to `../test`.

## 5. Tests / validation

```text
cargo test -p ccx-cfd                              # all green
cargo clippy --all-targets -p ccx-cfd              # clean
cargo test -p ccx-solver -p ccx-cli --no-fail-fast # all green
```

New tests: 2 turbulence-constraint integration tests and 2 extrapolation unit
tests.  No existing test was relaxed.
