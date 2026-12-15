# Material return mapping / orthotropic plasticity / `*VISCO` / Johnson-Cook

Backlog items #5 and #16 (`rust/reports/TRIAGE3.md`).  Owned crates:
`ccx-material` and `ccx-materials-advanced`; the only changes outside them are
the minimal call sites in `ccx-solver/src/nonlinear.rs` listed below.

## Files

### `ccx-material`

* `src/orthoplastic.rs` (new)
  * `NortonParameters::{new, time_factor}` — `A,n,m` of `*CREEP`.
  * `OrthotropicVonMises::{new, d_matrix, viscous}`
    plus the `Constitutive` implementation.
  * `Constitutive::stress_increment` (new default method in `src/lib.rs`) so
    rate-dependent models receive the substep `dt` and total time; existing
    rate-independent models keep `stress` unchanged.
  * `State::time` (additive field, default `0`).
* `src/lib.rs` — exports and trait extension.
* `src/plastic.rs` — keeps `State::time` when returning the updated state.
* `tests/orthoplastic.rs` (new).

### `ccx-materials-advanced`

* `src/johnson_cook.rs` (new)
  * `JohnsonCook::{new, at_temperature, with_rate, from_material,
    thermal_factor, flow_stress}` and `AdvancedMaterial` implementation.
* `src/damage_initiation.rs` (new)
  * `DamageInitiation::{RiceTracey, JohnsonCook, failure_strain, limit,
    accumulate}`.
* `src/lib.rs` — exports.
* `tests/johnson_cook.rs` (new).

### `ccx-solver` (minimal call sites)

* `src/nonlinear.rs`
  * `PointModel::{OrthoPlastic, JohnsonCook}`.
  * `point_model` selects `ortho_plas.f` for anisotropic/orthotropic
    `*ELASTIC` with `*PLASTIC`/`*CREEP`, for isotropic plastic+creep
    (`incplas.f`), and Johnson-Cook for `*PLASTIC,HARDENING=JOHNSON COOK`.
  * `norton_parameters` reports `*CREEP,LAW=USER` (a genuine external
    subroutine) precisely.
  * `evaluate` receives the substep `dt` and total time; `NonlinearProblem`
    carries them from the increment loop.  This fixes the previous hardcoded
    `model.update(..., 1.0)` in the creep path.
  * Residual line search is enabled for the orthotropic/Johnson-Cook cases
    only (the `anipla2/4` patches need it).
  * `requires_nonlinear` recognises `johnson_cook`.

## Formulas / sources

### Orthotropic elasticity + isotropic von Mises plasticity

`../src/ortho_plas.f` (Dhondt §5.5), selected by `kode = -54`:

```text
f = sqrt(3/2) ||dev(sigma) - alpha|| - R(epsilon_peq)
d eps_p = d lambda (3/2) (dev(sigma)-alpha)/q
d eps_peq = d lambda
alpha = alpha0 + [H_kin(eps_peq)-H_kin(eps0)] sqrt(2/3) n
```

The *yield surface is isotropic*; only the elastic tensor `C` is anisotropic,
exactly as in the Fortran comments.  The return mapping is solved by a dense
Newton iteration over the plastic strain increment and the equivalent plastic
strain increment.  Hardening tables use the same `ident` lookup, constant
extrapolation and `fiso/dfiso` slopes as `ortho_plas.f`.
An empty hardening curve represents the zero-yield surface inserted by
`../src/creeps.f` for `*CREEP` without `*PLASTIC`.

The algorithmic tangent is obtained by implicit differentiation of the
converged residual with analytic Jacobians (`C - C d(dp)/d eps`).  Tests compare
it against Richardson-extrapolated central differences (block-max relative
error `< 1e-6`).

### `*VISCO` / Norton viscoplasticity

`../src/ortho_plas.f` lines 238-239 and 693-711, and `../src/incplas_lin.f`
for the floor of `A T^m`:

```text
q - R(eps_peq) = (d eps_peq/dt / (A T^m))^(1/n)
ca = sqrt(2/3)/(A T^m dt),  cn = n
htri = ||xi|| + sqrt(2/3) q1 - sqrt(2/3) (ca dg)^(1/n)
```

with `T = ttime + time` at the end of the increment.  This is the Perzyna /
Norton overstress law of the Fortran.  `NortonParameters::time_factor` clamps
`A T^m` to `1e-20` like `incplas_lin.f`.  The Newton return mapping adds the
overstress to the consistency equation; unloading remains elastic.

### Johnson-Cook

`../src/umat_johnson_cook.f` (called by `umat_abaqusnl_total.f` for material
names starting with `JOHNSONCOOK`):

```text
sigma_y = (A + B eps_p^n) (1 + C ln(epsdot_p/epsdot_0)) Theta(T)
Theta = 1                                   T <= T_transition
       = 1 - ((T-T_transition)/(T_melt-T_transition))^m
       = 0                                   T >= T_melt
```

Both rate branches (`ln` above `epsdot_0`, linear continuation below), the
`delta = 1e-4` regularisation of `B eps_p^(n-1)`, the radial return and the
Fortran `ddsdde` tangent are reproduced.  The tangent is verified against
central differences (`< 1e-6`).

### Damage initiation

`../src/calcdamage.f` / `../src/damageinitiations.f`:

```text
Rice-Tracey:    eps_f = 1.65 eps0 exp(-3 eta/2)
Johnson-Cook:   eps_f = (d1 + d2 exp(-d3 eta))
                         (1 + d4 ln(epsdot/epsdot0)) (1 + d5 That)
damage += d eps_peq / eps_f;   failed when damage > limit
```

The logarithmic/linear rate branch and the temperature normalisation of
`calcdamage.f` are reproduced.

## Deck results (direct `ccx-rs`, `../test`)

| deck | before | after |
|---|---|---|
| `anipla` | unsupported (no `*VISCO` integration; stress at wrong time) | exit 0; final `SZZ = 19.99703` vs reference `19.99956` (0.013 %) |
| `anipla2` | ERROR: return mapping did not converge | exit 0; final `SZZ ≈ 117.86` vs reference `120` (1.8 %), same hardening branch |
| `anipla3` | ERROR: return mapping did not converge | exit 0 |
| `anipla4` | ERROR: return mapping did not converge | exit 0 |
| `anipla5` | unsupported (`*CREEP,LAW=USER`) | precise error: external user creep subroutine needed |
| `anipla_nl_st` | singular tangent | still singular: C3D8R has no hourglass control (pre-existing, `ORTHOTROPIC_NLGEOM.md` gap 6) |

The remaining `anipla2/4` percentage difference is the increment/timing
schedule: `ccx-input` still ignores the `*VISCO` keyword, so its `0.1,1.`
time line does not set the step period and the driver uses the default
schedule.  The constitutive values are consistent with the source law.

## Tests

`cargo test -p ccx-material -p ccx-materials-advanced` — all green:

* orthotropic model reproduces the isotropic `VonMises` result for an
  isotropic tensor;
* anisotropic and viscoplastic tangents against Richardson central
  differences (`< 1e-6` block-max), including mixed normal/shear strain;
* path dependence: isotropic and kinematic hardening, elastic unloading,
  reloading past the shifted yield surface;
* large-strain return-mapping consistency `q = R(eps_peq)`;
* Norton overstress relation and stress relaxation over successive increments;
* Johnson-Cook flow stress/hardening formula, thermal softening, tangent,
  uniaxial return and unloading;
* Rice-Tracey and Johnson-Cook damage failure strains and accumulation;
* error cases (zero tensor, invalid Norton constants).

`cargo test -p ccx-cli` — 28 passed.

`cargo test -p ccx-solver` currently fails to **compile its test target** due to
unrelated, concurrently edited `crates/ccx-solver/src/fluid.rs` test
initializers (`FluidMaterial { density }`, `NetworkLaw::{oil_flow,
oil_material}`, `NetElement { chamber }`).  The solver library itself builds;
`cargo test -p ccx-solver --lib` cannot run until that external breakage is
fixed.  No edit was made to `fluid.rs` (not owned here).

Clippy: `cargo clippy --all-targets -p ccx-material -p ccx-materials-advanced
-- -D warnings` is clean.  `ccx-solver` has one pre-existing `fluid.rs`
`too_many_arguments` clippy failure from the same external change.

## Known gaps / deviations

1. `ccx-input` still ignores the `*VISCO` card (time line).  The material is
   time-dependent, but the deck's automatic increment schedule is not
   reproduced; this is the main remaining `anipla2/4` difference.
2. `ccx-model` stores only the four `*PLASTIC,HARDENING=JOHNSON COOK`
   constants; `*RATE DEPENDENT (C, epsdot_0)` is not parsed, so the solver
   uses the quasi-static `C = 0` limit.  The full law is implemented and
   tested in `ccx-materials-advanced`.
3. `*DAMAGE INITIATION` is not stored in `ccx-model`, so the damage criteria
   are library-level only until the parser/model adds the card.
4. `anipla_nl_st` still hits a singular tangent from the C3D8R reduced
   integration element (hourglass control missing in `ccx-fem`), not from the
   material model.
5. Only the isothermal mechanical branch of Johnson-Cook is wired; thermal
   softening uses a prescribed point temperature (`at_temperature`).
