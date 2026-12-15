# CFD turbulence + pressure projection (wave 7, `ccx-cfd`)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` and the minimal
CFD call-site in `ccx-solver/src/fluid.rs` were edited.  No `../src`,
`../test`, `../doc` or workspace-manifest changes.

## 1. Files created / modified

* `rust/crates/ccx-cfd/src/turbulence.rs` — **new**: k-epsilon, k-omega, BSL
  and SST closures, transport equations, wall/freestream conditions and the
  `TURB3DF` (`K`, `OM`, `NUT`, `Y+`, `U+`) recovery.
* `rust/crates/ccx-cfd/src/types.rs` — `CfdTurbulenceInput`, new
  `CfdSetup::turbulence_input`, filled `CfdTurbulence` documentation.
* `rust/crates/ccx-cfd/src/solver.rs` — turbulent stress in the momentum
  step, turbulent conductivity + dissipation in the energy step, turbulent
  nodal stress, turbulence transport coupling, convergence history, `y+`
  output, pressure boundary flux `V^n` on all exterior faces, mixed
  moving-lid/no-slip 2D corner skip, pressure initialization.
* `rust/crates/ccx-cfd/src/error.rs` — `SingularTurbulenceSystem`,
  `InvalidTurbulenceInput`; `UnsupportedTurbulence` kept for API compatibility.
* `rust/crates/ccx-cfd/src/lib.rs` — module/export/documentation updates.
* `rust/crates/ccx-cfd/tests/turbulence.rs` — **new** reference/benchmark
  tests.
* `rust/crates/ccx-cfd/tests/long_channel.rs` — **new** fully developed
  inlet/mass-conservation test.
* `rust/crates/ccx-cfd/tests/thermal.rs` — the old
  “unsupported turbulence” test is replaced by an invalid-input test.
* `rust/crates/ccx-solver/src/fluid.rs` — reads
  `*CFD, TURBULENCE MODEL=...` and `*VALUES AT INFINITY`, passes the
  `SOLIDSURFACE` / `FREESTREAM SURFACE` node sets to `CfdSetup`.

## 2. New public API

```rust
pub struct CfdTurbulenceInput<'a> {
    pub freestream_velocity: f64,   // U_inf (*VALUES AT INFINITY, 2nd value)
    pub reference_length: f64,      // L     (*VALUES AT INFINITY, 5th value)
    pub wall_nodes: &'a [usize],    // SOLIDSURFACE
    pub freestream_nodes: &'a [usize], // FREESTREAM SURFACE
}

pub struct CfdSetup<'a> {
    pub constraints: &'a [CfdConstraint],
    pub thermal: Option<CfdThermal>,
    pub turbulence: CfdTurbulenceModel,
    pub turbulence_input: Option<CfdTurbulenceInput<'a>>,   // new
}
```

`CfdTurbulence` is now filled for turbulent runs; its `NUT` field is
`k/omega` exactly as `src/frdfluidfem.f` writes it (not the SST-limited
viscosity used in the momentum equation).  New errors:

```rust
CfdError::SingularTurbulenceSystem { residual: f64 }
CfdError::InvalidTurbulenceInput { what: &'static str, value: f64 }
```

`solve_steady`, `solve_steady_advanced`, `solve_cfd` and the history variants
keep their signatures.

## 3. Source references and reproduced formulas

### Selector and constants

`src/cfds.f` maps `TURBULENCE MODEL` to `iturbulent = 1,2,3,4`
(k-epsilon, k-omega, BSL, SST).  `src/e_c3d_v1rhs.f` lines 92–115 define

```text
a1 = 0.31
sigma_k1 = 0.85 (SST) or 0.5 (others),  sigma_k2 = 1.0
sigma_w1 = 0.5, sigma_w2 = 0.856
beta1 = 0.075, beta2 = 0.0828, beta* = 0.09, kappa = 0.41
gamma_i = beta_i/beta* - sigma_wi kappa^2/sqrt(beta*)
```

and the eddy viscosity

```text
k-epsilon / k-omega / BSL:  nu_t = k/omega
SST:                        nu_t = a1 k / max(a1 omega, |curl u| F2)
F2 = tanh(max(2 sqrt(k)/(0.09 omega y), 500 mu/(rho omega y^2))^2)
F1 = tanh(arg1^4), arg1 = min(max(c1,c2), 4 rho sigma_w2 k/(max(c4,1e-20) y^2))
c4 = 2 rho sigma_w2 (grad k . grad omega)/omega
```

`y` is the interpolated **nodal distance to the nearest SOLIDSURFACE node**
(`calcshapef.c`), not a true wall-normal distance.

### Transport equations

The implemented steady equations are the ones of `src/e_c3d_v1rhs.f`:

```text
rho u.grad k     = div[(mu + sigma_k rho nu_t) grad k]
                   + rho nu_t P - beta* rho omega k + c3 mu
rho u.grad omega = div[(mu + sigma_w rho nu_t) grad omega]
                   + rho gamma P - beta rho omega^2
                   + (1-F1) c4 + beta rho omega_inf^2
P = 2 eps(u):eps(u)
c3 = beta* omega_inf^2 10^-3.5
```

The `+ c3 mu` and `+ beta rho omega_inf^2` terms are the controlled-decay
terms of Spalart & Rumsey quoted in the source.  Production uses the
**laminar** strain (`tu` in the Fortran).  The momentum stress and energy
flux are the source’s turbulent additions:

```text
t_ij = (mu + rho nu_t)(u_i,j + u_j,i) - 2/3 rho k delta_ij
q    = (k_cond + c_p rho nu_t / Pr_t) grad T,  Pr_t = 0.9
```

### Wall and freestream conditions

`src/initialcfdfem.f` / `src/applybounfem.f`:

```text
omega_inf = 10 U_inf / L,   k_inf = 10^-3.5 omega_inf
wall:      k = 0, omega = 800 mu/(rho y_wall^2)
```

`y_wall` is the distance from the wall node to the nearest non-wall node
(`xsolidsurf`).  Freestream nodes get `k_inf, omega_inf`; wall wins over
freestream at shared nodes.  `poi2dturb` reproduces `omega_wall = 8e4`,
`k_inf = 3.16228e-3`, `omega_inf = 10`, `nut = 3.16228e-4`.

### `TURB3DF`

`src/frdfluidfem.f`:

```text
K = k, OM = omega, NUT = k/omega
tau = |t_wall . t_hat| at the nearest wall node, t_hat = u/|u|
u_tau = sqrt(tau/rho), Y+ = rho u_tau y / mu, U+ = |u|/u_tau
wall nodes: Y+ = U+ = 0
```

## 4. Pressure-projection accuracy change

The pressure equation now uses equation (97) of `doc/CalculiX.tex` with
`theta1 = theta2 = 1` in its `V^n` form:

```text
(grad N, grad p^{n+1}) = (1/dt)[ (grad N, rho u*) - integral(N rho u^n . n) ]
```

i.e. the boundary flux is taken from the **velocity at the start of the
step on every exterior face**, not only from the prescribed Dirichlet faces
(the wave-6 code used the prescribed flux only).  Faces that mix a moving lid
with a no-slip wall on a 2D edge are skipped, exactly as the old
`face_velocity` did; without the skip the lid corner injects a spurious
`0.5 * area` flux and the cavity solution degrades.  The pressure field is
initialized with a constant for a uniform pressure boundary and with a
harmonic extension for a pressure-driven one.

Result on a long plane channel with a **fully developed prescribed inlet**
(`tests/long_channel.rs`, `40 x 12`, Couette with a linear inlet): the exact
`u = y`, `v = 0` profile is maintained, `max|v| < 2e-2`,
`max|u - y| < 2e-2`, net outflow `< 1e-3`.  The wave-6 total-pressure
projection produced a cross-flow of about `0.19` on the same problem
(`cou2d`).

The 3D deck `cou2d` (and `slant`) still shows the remaining artifact because
the **whole outlet plane is pressure-Dirichlet** and its velocity is free;
the current result is unchanged from wave 6:

| deck | block | wave 6 | wave 7 |
|---|---|---|---|
| `cou2d` | velocity max diff | 0.193 | 0.193 |
| `cou2d` | pressure range (ref 1) | 0.565…1.368 | 0.565…1.368 |
| `cou2d` | temperature max diff | 0.046 | 0.046 |
| `slant` | velocity max diff | 0.152 | 0.152 |
| `slant` | pressure range (ref 1) | −3.70…2.24 | −3.70…2.24 |

This is documented as a remaining limitation (see §7).

## 5. Deck results: `poi2dturb`

Before this wave a non-laminar selector returned `UnsupportedTurbulence`;
`CfdResult::turbulence` was `None`, so no `TURB3DF` block could be written.
After wiring the selector and the turbulence fields:

* the deck runs to convergence with SST and writes the `TURB3DF` block;
* freestream / wall nodes match the source exactly:

```text
node 1:  K 3.16228e-3  OM 10       NUT 3.16228e-4  (reference identical)
node 2:  K 3.16228e-3  OM 10       NUT 3.16228e-4  (reference identical)
node 4:  K 0           OM 8.0e4    NUT 0           (reference identical)
```

* over all `TURB3DF` nodes: mean relative differences are `K 39 %`,
  `OM 16 %`, `NUT 16 %`, `Y+ 2.5 %`, `U+ 2.8 %`; the larger `K`/`OM`
  differences are confined to the first wall-adjacent layer, which the
  coarse reference mesh under-resolves.  The velocity peak remains `1.5`
  and the flow rate `1.0` (the deck is Re = 1, so the reference is
  effectively laminar).

## 6. Tests

`cargo test -p ccx-cfd`: **all green** (54 tests including the new ones).

* `tests/turbulence.rs`
  * `poi2dturb_sst_matches_the_source_freestream_and_wall_values` — freestream
    `k/omega/nut`, wall `k = 0`/`omega = 800 mu/(rho y^2)`, `Y+`/`U+`,
    analytic peak `1.5`, mean `1`, net outflow, convergence.
  * `every_turbulence_model_runs_and_stays_positive` — k-epsilon, k-omega,
    BSL and SST; finite non-negative `k`, positive `omega`, finite `nut`.
  * `invalid_freestream_data_are_rejected`.
* `tests/long_channel.rs` — fully developed inlet profile and mass
  conservation (the `cou2d`/`slant` plane model).
* Existing `convergence`, `conservation`, `cavity`, `couette`, `poiseuille`,
  `mpc`, `thermal`, `errors` and `stokes_limit` tests unchanged and green.

`cargo test -p ccx-solver -p ccx-cli`: **all green** (83 solver, 28 CLI
integration and the smaller support suites; no changes needed beyond the
`fluid.rs` call-site).

`cargo clippy --all-targets -p ccx-cfd` and
`cargo clippy --all-targets -p ccx-solver -p ccx-cli`: **clean** (the only
warnings are the workspace-manifest “unused workspace dependency” warnings,
which are not in these crates).

## 7. Deviations, limitations and call-site notes

* **Implicit turbulence transport.**  The steady k/omega equations are
  solved with Galerkin diffusion and a linearised positive sink (damped
  Picard, `relax = 0.25`) instead of the explicit CBS update.  The fixed
  point is the same and it converges robustly on the coarse reference mesh.
* **One-sided wall gradient.**  The singular wall values (`k = 0`,
  `omega = 800 mu/(rho y^2)`) are kept for the `TURB3DF` output but are not
  used as a jump in the diffusion operator: the transport gradients use the
  adjacent interior value.  Without this, a coarse mesh diffuses the wall
  `omega` into the whole channel and the reference `k`/`omega` profiles are
  lost.
* **Periodic turbulence MPCs** (`*EQUATION` on `k`/`omega`) are not applied
  by `ccx-cfd`; the reference turbulent deck has none.
* **`cou2d`/`slant`** retain the pressure-outlet artifact described in §4.
  A one-node pressure reference was tried and rejected: the Q1 pressure
  Laplacian then has a large checkerboard/corner mode (outlet pressure
  errors of order 5).  Extrapolating the outlet velocity was also tried and
  made the velocity error worse.  Keeping the whole pressure plane
  Dirichlet is the least-bad choice and matches the deck.
* The pressure boundary flux uses the `V^n` form; the per-step `pflux` is
  recomputed from the current velocity on every exterior face.
* `ccx-solver/src/fluid.rs` now parses `*VALUES AT INFINITY` and
  `*CFD, TURBULENCE MODEL=` from the raw deck (the model does not carry
  them) and passes the `SOLIDSURFACE`/`FREESTREAM SURFACE` sets.  When
  `*VALUES AT INFINITY` is absent `ccx-cfd` falls back to the maximum
  prescribed speed and the bounding-box diagonal.
* No compressible flow, buoyancy/body forces, shallow water or free surface.
* `NUT` in `CfdTurbulence` is `k/omega` (source output convention), while
  the momentum/energy equations use the SST-limited `nu_t`.
