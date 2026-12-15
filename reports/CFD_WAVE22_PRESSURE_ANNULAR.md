# CFD wave 22 — annular/cylindrical CBS pressure (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only files under
`rust/crates/ccx-cfd/src`, `rust/crates/ccx-cfd/tests` and this report were
modified.  No other crate, `../src`, `../test`, `../doc` or manifest was
edited; in particular the real decks under `test/` were only read.

## 1. Diagnosis

The baseline annular/cylindrical decks executed with velocity/temperature
close to the references (0.1–2 %), but the `PSF` pressure block was flat:

* `coucyl` Nrad pressure `1, 1.310, 1.784, 2.056, 2.149` against reference
  `1, 1.651, 2.050, 2.281, 2.439` (max error 0.341);
* the same behaviour appeared in `couseg` and `coucylcent*`;
* in the radial momentum balance the missing pressure gradient was of the
  same order as the centrifugal term `rho v_theta^2 / r`, while the computed
  radial velocity drifted (`3.9e-3` in `coucyl` against `1.2e-4` in the
  reference).

The equal-order Q1/Q1 outlet stabilisation (adaptive Brezzi–Pitkäranta
`L + alpha S` for a nearly constant uniform-pressure outlet) was already
present for `cou2d`/`slant` and is unrelated to this mode: on the annulus the
pressure field itself is smooth in the angular direction, the error is a
**consistent momentum/pressure coupling error near curved walls**.

Three related causes were identified against `doc/CalculiX.tex` equation
(97) and `src/e_c3d_v1rhs.f`:

1. **Clamped pressure predictor.**  The port assembled the pressure
   right-hand side from `u*` *after* the velocity Dirichlet/MPC values had
   already been imposed.  Equation (97) and `src/e_c3d_prhs.f` instead use
   the unconstrained momentum predictor `V^n + theta1 Delta V*` at every
   node (`ustar = u^n + M^{-1} R`).  With the clamped predictor, wall
   momentum balances (the radial centrifugal term at the cylindrical
   walls) never entered the pressure Poisson equation; the pressure
   gradient was consequently flattened near both walls and the radial
   velocity had to absorb the imbalance.
2. **Missing boundary viscous traction.**  The momentum step omitted the
   boundary area term `dt integral_Gamma N (t . n) dA` of
   `src/e_c3d_v1rhs.f`.  It matters for the pressure predictor at velocity
   Dirichlet faces (and for the synthetic channel profile); on periodic cut
   planes / free pressure outlets the term must *not* be added because those
   faces are not physical velocity boundaries of the body.
3. **Constraint reduction with a fixed dependent.**  When a caller's MPC
   reduction selected a Dirichlet-fixed dof as the dependent side (e.g.
   `coucyl`'s transformed `*EQUATION` rows at the 45 degree tie in
   `ccx-solver::fluid::cfd_constraints`), `Elimination::new` dropped the
   constraint entirely ("boundary wins"), losing one of the two local
   radial/tangential periodic relations.  Reducing the relation onto a free
   master instead honours both the Dirichlet value and the linear equation.

The Q1/Q1 odd-even stabilisation is not replaced: the existing
Brezzi–Pitkäranta outlet switch remains unchanged and continues to protect
the uniform-pressure outlet decks (`cou2d`, `slant`).

## 2. Formulation implemented

Per pseudo-time step (`theta = 1` in the steady runs):

```text
(1) Momentum predictor (lumped mass M, CBS/SUPG weights shps):
    M du* = dt [ -(rho u . grad) u + div(2 mu eps(u)) + rho g ]
            + dt integral_Gamma N (t . n) dA

    t = mu (grad u + grad u^T)  (plus the turbulence closure when active)

    The traction integral is assembled on exterior faces whose nodes have
    all velocity components effectively fixed by a Dirichlet value or by a
    constraint resolving to Dirichlet values (physical walls/inlets).  It is
    omitted on periodic cut faces and free pressure outlets.

(2) Incremental pressure equation (equation (97) of doc/CalculiX.tex,
    e_c3d_plhs.f / e_c3d_prhs.f):
    (grad N, grad dp) = (rho/dt)[ (grad N, u^n + du*) - integral_Gamma N u^n . n dA ]
                        - (grad N, grad p^n)

    dp = 0 on pressure-Dirichlet nodes; p^{n+1} = p^n + dp.
    The predictor u_p = u^n + M^{-1} R is used at every node before the
    velocity Dirichlet/MPC values are imposed.  The predictor is the raw
    lumped momentum increment; pressure MPCs and Dirichlet data are
    eliminated from the reduced pressure system as before.

(3) Velocity correction (e_c3d_v2rhs.f):
    u^{n+1} = u* - (dt/rho) M^{-1} integral N grad p^{n+1}

    The final velocity then receives the Dirichlet values, linear
    constraints and the natural pressure-outlet tangential extrapolation;
    the weighted divergence vanishes for every free pressure dof.
```

The pressure step remains the PSPG/Galerkin projection operator
`(grad N, grad p)`.  For a uniform-pressure outlet with near-constant
pressure (`pressure_oscillation() < 2e-2`) the steady driver continues with
the adaptive Brezzi–Pitkäranta fluctuation operator `L + alpha S`
(`S_ab = integral (N_a - 1/n)(N_b - 1/n)`, `alpha = 1e3/h^2`), which
annihilates constant/linear fields; developing flows and non-uniform
pressure-driven channels keep the source operator.

Constraint handling:

* `Elimination` now stores whether a velocity dof is *effectively fixed*
  (`fixed[dof].is_some()` or dependent with no free masters).
* A constraint whose dependent dof is Dirichlet is reduced to
  `x_m = (value - offset)/c_m - sum_{j != m} c_j/c_m x_j` on a free master
  `m` (instead of dropping it).  If all masters are fixed the redundant row
  is dropped.  This keeps both the boundary value and the MPC relation and
  also makes the pressure traction mask identify physical Dirichlet faces
  correctly.
* The multi-field constraint errors, cyclic detection, duplicate/range
  checks and all previous periodic coupling paths are unchanged.

Other source changes: `element.rs` exposes `FaceGauss`/`Elem::face_gauss`
(surface quadrature for face shape functions, volume gradients and outward
`n dA` for all supported element families); `solver.rs` assembles the
boundary traction on `traction_faces` and uses the raw predictor in
`pressure_rhs`; round-off relative changes below `1e-12` in the convergence
history are reported as zero so a field converged to working precision does
not produce a noisy non-monotone residual entry.

## 3. Before / after pressure results

Reference values are from `test/coucyl.dat.ref`, `test/couseg.dat.ref` and
`test/coucylcent.dat.ref` (`Nrad` nodes).

| deck / test | before (ccx-cfd / addressed deck) | after (this wave) |
|---|---|---|
| `coucyl` Nrad pressure | outer `2.149` vs `2.439`; max diff `0.341`; first interior `1.310` vs `1.651` | matches reference to `< 1e-6` (`1.0, 1.650760, 2.050313, 2.280815, 2.439122`); test tolerance tightened to `5e-4` |
| `coucyl` Nrad velocity | max diff `3.8e-3` (radial drift) | max diff `< 1e-5` (test guard `5e-3` unchanged) |
| `couseg` Nrad pressure | pre-wave deck outer `1.297` vs target `1.652` (`SOLVER35`); internal rotated-constraint test `0.151` error before coupling/constraint fixes | matches reference within `9.4e-5` (test tolerance `5e-4`); pressure rise outward `1.44` |
| `coucylcent` Nrad pressure | pre-wave deck `1.312` vs `1.651` (`SOLVER35`) | matches reference to `< 1e-6` (test tolerance `5e-4`); rotating-frame pressure rise `1.44` |
| `coucyl` / `couseg` / `coucylcent` deck regression | fail (pressure residual) | **pass** (`coucyl` 0 deviations, `coucylcent` 0 deviations, `couseg` 0 deviations) |

The `coucyl` transformed `*EQUATION` rows that had exposed the fixed-dependent
constraint path are covered explicitly by `tests/mpc.rs`:

`dirichlet_dependent_constraint_is_reduced_to_free_master` checks that with
`u_wall = u_interior` and `u_wall = 0` the interior master also becomes zero.

## 4. Tests added / updated

* `crates/ccx-cfd/tests/coucyl_deck.rs` — now drives the real
  `test/coucyl.inp`, `test/couseg.inp` and `test/coucylcent.inp` through the
  public API:
  * parses `*NODE`, `*ELEMENT`, `*NSET` (including `*NODE,NSET=Nall`),
    `*EQUATION`, `*TRANSFORM,TYPE=C`, `*DLOAD,CENTRIF` and `*BOUNDARY`;
  * rotates local velocity `*EQUATION` terms with `CfdLocalFrame::axes_at`,
    performs the same sequential substitution as the solver, keeps pressure
    equations scalar and ignores temperature equations for the isothermal
    pressure comparisons;
  * uses `solve_steady_advanced` for `coucyl`/`couseg` and
    `solve_steady_with_body_force` with the `CENTRIF` `CfdBodyForce` for
    `coucylcent`;
  * `coucyl_deck_pressure_matches_reference`,
    `couseg_deck_pressure_matches_reference` and
    `coucylcent_deck_pressure_matches_reference` assert Nrad pressure
    against the `.dat.ref` to `5e-4` plus the outward pressure rise (`> 1.4`);
    the `coucyl` test retains the velocity comparison (`< 5e-3` every
    component).
* `crates/ccx-cfd/tests/mpc.rs` — new
  `dirichlet_dependent_constraint_is_reduced_to_free_master` regression test.
* Existing `tests/rotating_frame.rs`, `tests/poiseuille.rs`,
  `tests/reference_decks.rs`, `tests/cavity.rs`, `tests/couette.rs`,
  `tests/conservation.rs`, `tests/turbulence.rs`, `tests/thermal.rs`,
  `tests/mpc.rs` and `tests/convergence.rs` remain unchanged in tolerance
  and all pass.  No test tolerance was relaxed.

## 5. Validation

Commands run from `rust/`:

```text
cargo fmt -p ccx-cfd --check                                   # clean
cargo clippy --all-targets -p ccx-cfd                          # clean (only the 9 pre-existing workspace manifest warnings)
cargo test -p ccx-cfd --no-fail-fast                           # all test binaries green (including new coucyl_deck and mpc test)
cargo test -p ccx-solver -p ccx-cli --no-fail-fast             # all green (30 CLI, 102 solver lib, 13 API, 5 tie, 10 elements, 16 expansion, 65 fluid, 4 procedures, 15 statics)
```

Directed regression decks rebuilt with `cargo build -p ccx-cli`
(`ccx-regression --work-dir /tmp/opencode/ccx-wave24`):

| directed deck(s) | result |
|---|---|
| `cou2d` | pass (1/1) |
| `couette1`, `couette2`, `couette5` | pass (1/1 each) |
| `coucyl`, `coucylcent` | **pass** (0 deviations); `coucylcent2` remains fail (10 deviations, transient `*CFD` step dispatch limitation documented in `SOLVER35`) |
| `couseg` | **pass** (0 deviations); `couseg2` still errors in `ccx-solver` cyclic symmetry conversion (`*TIE`), unrelated; compressible variants unsupported |
| `slant` | unchanged fail (56 deviations, stale temperature reference block from `CFD_WAVE11`) |
| `poi2dturb` | unchanged known deck limitation but improved: 472 -> 200 deviations; first `V3DF` relative residual `1.93e-3` -> `1.12e-3`; synthetic `poi2dturb_velocity_profile_and_peak` passes |

No failures were observed in `cargo test -p ccx-solver -p ccx-cli`; the
remaining deck-level non-passes listed above are outside the pressure fix
(`coucylcent2` transient dispatch, `couseg2` cyclic symmetry tie conversion,
`slant` stale reference, `poi2dturb` flow discretization residual).
`coucylcent2`, `slant` and `poi2dturb` tolerances were not relaxed.
