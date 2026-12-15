# CFD backlog integration (wave 6, `ccx-cfd`)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` was edited, plus the
minimal CFD call-site in `ccx-solver/src/fluid.rs` (reported below).
No `../src`, `../test`, `../doc` or workspace manifest changes.

## 1. Files created / modified

* `rust/crates/ccx-cfd/src/types.rs` — new thermal, constraint, turbulence,
  `CfdSetup` types and new `CfdBc`/`CfdResult` fields.
* `rust/crates/ccx-cfd/src/constraint.rs` — **new** linear-constraint
  elimination (`T^T A T`, `T^T f`, diagonal/lumped and sparse variants).
* `rust/crates/ccx-cfd/src/solver.rs` — constraints in the momentum,
  pressure and energy solves, energy equation, film/heat-flux boundary
  data, pressure Neumann term on prescribed-velocity faces, nodal stress.
* `rust/crates/ccx-cfd/src/element.rs` — exposes boundary faces/areas and
  thickness of every element.
* `rust/crates/ccx-cfd/src/error.rs` — constraint, thermal and turbulence
  errors.
* `rust/crates/ccx-cfd/src/lib.rs` — re-exports and updated documentation.
* `rust/crates/ccx-cfd/tests/{couette,poiseuille,mpc,thermal}.rs` — new
  reference/analytic tests.
* `rust/crates/ccx-solver/src/fluid.rs` — CFD call-site now passes
  `*EQUATION` constraints, `CfdBc::Temperature` and `CfdThermal` to
  `solve_steady_advanced`; removed the old periodic fixed-point hack and
  added partial velocity-component BCs (`Nin,1,1,1.` with a separate y
  component).  The initial equations copied into the first step by
  `ccx-input` are de-duplicated.

## 2. New public API (exact signatures)

```rust
pub fn solve_steady_advanced(
    mesh: &CfdMesh,
    props: &CfdProperties,
    bcs: &[CfdBc],
    opts: &CfdOptions,
    setup: &CfdSetup,
) -> Result<CfdResult, CfdError>;

pub fn solve_steady_history_advanced(/* same */) -> Result<(CfdResult, Vec<[f64; 2]>), CfdError>;
pub fn solve_cfd_advanced(/* same */) -> Result<Vec<CfdResult>, CfdError>;
```

Existing `solve_steady`, `solve_steady_history` and `solve_cfd` keep their
signatures and call the advanced entry points with `CfdSetup::default()`.

```rust
pub struct CfdThermal {
    pub conductivity: f64,
    pub specific_heat: f64,
    pub reference_temperature: f64,
}

pub enum CfdDof {
    Velocity { node: usize, component: usize },
    Pressure { node: usize },
    Temperature { node: usize },
}

pub struct CfdConstraint {
    pub dependent: CfdDof,
    pub masters: Vec<(CfdDof, f64)>,
    pub offset: f64,
}

pub struct CfdSetup<'a> {
    pub constraints: &'a [CfdConstraint],
    pub thermal: Option<CfdThermal>,
    pub turbulence: CfdTurbulenceModel,
}

pub enum CfdBc {
    // existing Velocity / Pressure / Wall ...
    VelocityComponent { nodes: Vec<usize>, component: usize, value: f64 },
    Temperature { nodes: Vec<usize>, value: f64 },
    HeatFlux { nodes: Vec<usize>, value: f64 },
    Film { nodes: Vec<usize>, coefficient: f64, sink_temperature: f64 },
}

pub struct CfdResult {
    // existing velocities / pressures / iterations / converged / time ...
    pub temperatures: Vec<f64>,
    pub stress: Vec<[f64; 6]>,          // SXX,SYY,SZZ,SXY,SYZ,SZX
    pub turbulence: Option<CfdTurbulence>,
}

pub struct CfdTurbulence {
    pub kinetic_energy: Vec<f64>,
    pub specific_dissipation: Vec<f64>,
    pub eddy_viscosity: Vec<f64>,
    pub y_plus: Vec<f64>,
    pub u_plus: Vec<f64>,
}
```

New errors: `ConstraintDofOutOfRange`, `DuplicateConstraint`,
`CyclicConstraint`, `MixedConstraintField`, `SingularConstraintSystem`,
`UnsupportedTurbulence`, `ThermalDataMissing`,
`MissingTemperatureReference`, `BoundaryFaceNotFound`,
`InvalidThermalProperty`, `SingularTemperatureSystem`.

## 3. Source references and reproduced conventions

* `src/compfluidfem.c` — CBS fractional-step structure, `theta1 = theta2 = 1`
  for incompressible flow, energy switch `ithermal > 1`.
* `src/e_c3d_v1rhs.f` — momentum residual, `shps = xsj*(N + dt/2 u.grad N)`,
  viscous stress `t = mu (grad u + grad u^T)`, energy flux
  `E+p`, `t.u + k grad T`, viscous dissipation.
* `src/e_c3d_plhs.f`, `src/e_c3d_prhs.f`, `src/e_c3d_v2rhs.f` — pressure
  operator `(grad N, grad p)`, velocity correction `-dt grad p`.
* `src/mafillplhs.f`, `src/mafillprhs.f`, `src/mastructffem.c` — pressure MPC
  condensation `T^T A T`, `T^T f`, dependent pressure rows removed.
* `src/applybounfem.f`, `src/applybounp.f`, `src/equations.f` — velocity and
  temperature MPC convention `x_dep = -sum(c_k x_k)/c_dep`; the velocity
  treatment is a projection, implemented here variationally as the same
  `T^T M T`/`T^T f` condensation.
* `src/film.f` — Robin flux `h (T_sink - T)` (implemented as
  `K += h (N,N)`, `f += h T_sink (N,1)`).
* `src/dflux.f` — surface heat flux into the body.
* `src/cfs.f` / `src/cfdconv.f` — dof 8 = pressure, dof 11 = temperature
  (`ccx-input` already maps them to internal dofs 3 and 10).

### Energy formulation

For incompressible flow (`div u = 0`, constant `rho`, `cp`):

```text
rho cp (u . grad T) = div(k grad T) + Phi,
Phi = t : grad u = 2 mu eps(u) : eps(u).
```

This is the incompressible reduction of the total-energy equation of
`src/e_c3d_v1rhs.f`.  The steady solve is a Picard iteration with the
conduction operator implicit and the convective term lagged (CBS/SUPG weight
`N + dt/2 u.grad N`); transient runs add the lumped `rho cp` mass term.
Dirichlet, constant `*DFLUX` and lumped `*FILM` boundary data are supported.
For `test/couette1` (`mu = k = 1`, `u = y`, both plates at `T = 1`) this gives
the analytic `T = 1 + y(1-y)/2`, maximum **1.125**, matching
`couette1.dat.ref`.

### Constraint formulation

`T` maps reduced unknowns to full dofs (`x = T x_f + g`).  The reduced system
is `T^T A T x_f = T^T (f - A g)`; `g` holds Dirichlet values and constraints
whose masters are all fixed.  Velocity depends on the lumped mass (diagonal,
with small dense clusters only when one constraint has several masters);
pressure and temperature use the sparse `Csr` operator.  Cycles, duplicate
dependents, out-of-range dofs and mixed-field constraints are rejected with
specific errors.

### Pressure Neumann term

For a velocity-Dirichlet inlet the projection pressure equation needs the
prescribed normal flux:

```text
(grad N, grad p) = (rho/dt) [ (grad N, u*) - integral(N u . n) ]
```

on the Dirichlet faces.  It is integrated consistently with the face shape
functions (2D edges use a uniform boundary set; 3D faces use the bilinear
face integral).  Without it the velocity-inlet Poiseuille channel settles in
a plug/recirculating state with peak `1.0` instead of `1.5`.

## 4. Deck results (before → after)

Manual block comparisons against `../test/*.dat.ref` (the regression harness
stops at the block-count difference below, so these are the numeric values):

| deck | quantity | before | after |
|---|---|---|---|
| `couette1` | velocity | matches | max diff `5.2e-6` |
| `couette1` | TSF | block present, values ≈1 | max **1.125**, exact `1+0.5y(1-y)` |
| `couette2` | velocity / TSF | — | `3.2e-6` / `1.6e-5` |
| `couette5` | velocity / TSF | — | `4e-7` / `1.5e-3` |
| `poi2dturb` | mid-channel peak / mean | plug-like `1.0` | `1.5007` / `0.9895` (analytic 1.5 / 1) |
| `cou2d` | velocity / pressure / T | `1.303` / `88.0` / `0.746` | `0.193` / `0.43` / `0.046` |
| `slant` | velocity / pressure / T | ~`1.9` / `207` / `1.48` | improved similarly, still > tolerance |

`couette1` and `couette2` now differ from the reference only by the three-line
`INCREMENT` footer that `ccx-io/dat.rs` deliberately skips for CFD models
(`ours 177, reference 180`).  `couette5` additionally needs the `SVF`
stress block; `poi2dturb` needs `VSTRES`/`TURB3DF`.  Both are `ccx-io`
writer gaps; `CfdResult::stress` and `CfdResult::turbulence` expose the data.

## 5. Tests added and results

`cargo test -p ccx-cfd`: **all green** (`convergence`, `cavity`, `couette`,
`conservation`, `errors`, `mpc`, `poiseuille`, `stokes_limit`, `thermal`).

* `couette_temperature_matches_the_deck_maximum` — `TSF` max `1.125`, profile
  `1+0.5y(1-y)`, `sxy = 1` (VSTRES data).
* `periodic_couette_velocity_and_temperature` — `*EQUATION` periodic
  constraints on `u_x`, `u_y`, `T`; linear profile and `T = 1.125`.
* `multi_master_constraint_is_satisfied`, `pressure_constraint...`,
  cyclic/duplicate/out-of-range/mixed-field error tests.
* `poi2dturb_velocity_profile_and_peak` — `6 x 1 x 0.1` `F3D8` channel,
  uniform inlet, pressure outlet; peak `1.5`, mean `1`, fully developed.
* `poi2dturb` profile, Poiseuille flow rate, cavity Ghia profile and mass
  conservation retained.
* `heat_flux_gives_the_linear_conduction_profile`,
  `strong_film_reduces_to_the_sink_temperature`,
  `thermal_data_without_a_boundary_condition_is_rejected`,
  `film_without_thermal_data_is_rejected`,
  `turbulence_models_report_a_precise_unsupported_error`.

`cargo test -p ccx-solver -p ccx-cli`: **all green** (68 + 13 + 12 + 15 + 28
tests; `couette1_velocity_profile_matches_reference` included).

`cargo clippy --all-targets -p ccx-cfd`: **clean** (the only warnings come
from the workspace manifest, which this crate does not own; no `ccx-cfd`
warning or error).

## 6. Deviations and remaining limitations

* **Turbulence is not implemented.**  K-epsilon/k-omega/BSL/SST live inline
  in `src/e_c3d_v1rhs.f`; a non-`None` model returns
  `CfdError::UnsupportedTurbulence` with a precise message.  `CfdResult`
  already carries the `TURB3DF`/`VSTRES` fields.  `poi2dturb` is run laminar
  (the reference is Re = 1, where SST adds only a tiny freestream eddy
  viscosity); its full FRD field differs by up to `0.178` in velocity,
  mostly at the free outlet.
* **`ccx-io` gaps** (not this crate): CFD `.dat` files miss the
  `INCREMENT` footer (3 lines) and the `SVF`/`VSTRES`/`TURB3DF` blocks are
  not written.  This is why `couette1/2`, `couette5`, `poi2dturb`, `cou2d`
  and `slant` still report a `size` deviation in the regression harness.
* **Long-channel free outlet.**  For a fully developed prescribed inlet
  profile (`cou2d`, `slant`) the total-pressure projection retains a small
  spurious pressure gradient; velocity/temperature are much closer than
  before but not within `datcheck` tolerance.  The consistent pressure
  Neumann face integral is required (already included) but the remaining
  drift is a property of the total-pressure formulation at a free outlet.
  The incremental-pressure formulation of `src/compfluidfem.c` was tried and
  is documented here as too slowly convergent in this implementation.
* `CfdResult::stress` uses nodal averaging of the integration-point stress,
  not the exact `src/extrapolatefem.f` recovery.
* `ccx-solver/src/fluid.rs` still reports the deck's requested turbulence
  model as laminar (`CfdTurbulenceModel::None`) instead of surfacing the
  unsupported error, so `poi2dturb` keeps producing a velocity field.
* No body forces, compressible flow or shallow water.
