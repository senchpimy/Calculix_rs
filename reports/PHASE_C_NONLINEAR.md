# Integration phase C — nonlinear static solver (`ccx-solver`, `ccx-cli`)

Scope: geometric nonlinearity (`NLGEOM`), material nonlinearity (plasticity,
hyperelasticity, creep), thermal expansion, initial stress/strain, nonlinear
outputs (`.cvg`/`.sta`) and golden tests.  Only `rust/crates/ccx-solver` and
`rust/crates/ccx-cli` were modified; `ccx-model`, `ccx-input`, the element
crates, `ccx-nonlinear`, `ccx-material`, `ccx-materials-advanced`, `ccx-io`,
`ccx-regression`, `../src`, `../test` and the workspace manifest were not
touched.

## 1. Files

### Added

* `rust/crates/ccx-solver/src/nonlinear.rs` (~2400 lines)
  total-Lagrangian element kinematics, constitutive dispatch, thermal strain,
  initial conditions, Newton adapter, sub-stepping and the public step driver.
* `rust/crates/ccx-solver/tests/…` — the unit tests live in the module's
  `#[cfg(test)] mod tests` (rigid translation, restrained thermal expansion,
  neo-Hooke, cross-step plastic state).
* `rust/crates/ccx-cli/tests/golden.rs` — three new goldens plus a documented
  exclusion list (appended section).
* this report.

### Modified

* `rust/crates/ccx-solver/Cargo.toml` — added path dependencies on
  `ccx-material`, `ccx-materials-advanced` and the workspace `ccx-nonlinear`.
* `rust/crates/ccx-solver/src/lib.rs`
  * `pub mod nonlinear` + re-exports;
  * `SolveError::{UnsupportedNonlinear, NonlinearNotConverged,
    NonlinearTooLarge}`;
  * `JobResults::convergence: Vec<IncrementConvergence>` and
    `IncrementConvergence`;
  * static-step dispatch (linear driver unchanged when no nonlinear feature
    is present), cross-step temperature/load/displacement/state carry.
* `rust/crates/ccx-solver/src/constraints.rs` — `ReducedSystem::reduce_vector`
  (`Tᵀ g`, needed to project the assembled residual).
* `rust/crates/ccx-solver/src/loads.rs` — `*CLOAD` now follows the CalculiX
  “last value for a node/dof wins” rule (`cloads.f`); the parser clones the
  previous step’s list, so summing would cancel `OP=MOD` load reversals.
* `rust/crates/ccx-cli/src/main.rs` — writes `.sta`/`.cvg` for nonlinear
  static steps and uses the real iteration count / residual / increment time.
* `rust/crates/ccx-cli/tests/golden.rs` — new goldens (see §5).

## 2. Nonlinear algorithm

The driver of `nonlingeo.c` is reproduced with `ccx_nonlinear::solve` (dense
Newton, residual `r = f_int − f_ext`, tangent `J = K_mat + K_geo`, convergence
`‖r‖∞ ≤ tol` and `‖Δu‖∞ ≤ 1e-8‖u−u₀‖∞` or `‖Δu‖∞ < 1e-8`; line search off by
default because CalculiX only uses it for contact).

Element formulation (`e_c3d.f`, `wcoef.f`, `calctotstrain.f`):

```text
F      = I + Σ_a u_a ⊗ dN_a/dX
E      = (FᵀF − I)/2            g = [E11,E22,E33,2E12,2E13,2E23]
f_int  = ∫ B_Lᵀ S dV0
K_mat  = ∫ B_Lᵀ (dS/dg) B_L dV0
K_geo  = ∫ (dN_a/dX · S · dN_b/dX) I₃ dV0
```

`B_L` contains exactly the `F`-weighted products of `e_c3d.f`; for isotropic
elasticity `B_LᵀCB_L` is algebraically identical to the `wcoef.f`
push-forward.  Families: `C3D4/6/8/8R/8I/10/15/20/20R`, `CPS*`, `CPE*`,
`CAX*` (plane strain `E33=0`; plane stress `E33 = −λ/(λ+2μ)(E11+E22)`; CAX
includes the hoop stretch `Fθθ = 1+u_r/r` and the `2πr` weight).  The
quadrature rules and their point order are the `ccx-fem` rules, i.e. the
CalculiX `gauss3d*`/`gauss2d*` order (integration-point numbering matches the
references).  Point elements keep their linear stiffness inside a nonlinear
step; beams, shells, trusses and membranes return a clear
`UnsupportedNonlinear`.

Incrementation: one output increment per `effective_increments` with
`load_factor = i/N`; a single-increment step is internally divided into 4
equal sub-steps (state and displacement carried) to make large first
increments converge; output is still one block per deck increment, so the
`.dat`/`.frd` block count is unchanged.  Loads and prescribed values are
ramped from the previous step’s target (`xloadold`/`xbounold` of
`tempload.f`), and the total displacement is the Newton initial guess, so a
load reversal continues from the current configuration.

## 3. Material mapping

| `ccx-model` data | wired model | source | notes |
|---|---|---|---|
| `elastic` ISO | isotropic `D6`, temperature table interpolation | `materialdata_me.f`/`linel.f` | exact |
| `elastic` ORTHO/ANISO/ENGINEERING | **error** | `anisotropic.f` | `ccx-input` stores `TYPE=ORTHO` as isotropic (`poisson=157200`), see §7 |
| `plastic` isotropic | `ccx_material::VonMises` | `incplas_lin.f` | small-strain return mapping |
| `plastic` kinematic | `Hardening::Kinematic` | `incplas_lin.f` | uses the `*PLASTIC` slope; `*CYCLIC HARDENING` data is not exposed separately |
| `plastic` combined | `Hardening::Combined{beta:0.5}` | `incplas_lin.f` | β split is an API-level approximation |
| `plastic` JOHNSON COOK / user | **error** | `plastics.f` | clear `UnsupportedNonlinear` |
| `hyperelastic` NEO HOOKE | `ccx_material::NeoHookean` (`C10`,`D1`) | `rubber.f` (`kode=-7`) | Cauchy → PK2 (`S = J C^-½ σ C^-½`), numerical consistent tangent |
| other `*HYPERELASTIC` | **error** | `rubber.f` | Mooney-Rivlin/Ogden/… not in `ccx-material` |
| `creep` Norton | `ccx_materials_advanced::NortonCreep` | `creeps.f`, `incplas_lin.f` | static driver uses it only for pure-creep materials; `*VISCO` is not parsed |
| plastic **and** creep | plastic wins in `*STATIC` | — | `*VISCO` time integration is unavailable |
| `user_material` | **error** | `usermaterials.f` | clear error |

Plasticity in `NLGEOM` uses the **Hencky/log-strain** extension of the
small-strain model: `H = ½ ln C`, radial return on `H`, then
`S = J C^-½ σ C^-½` and a symmetrised central-difference consistent tangent.
For the reference cantilever this reproduces the Kirchhoff/true-stress
response of `incplas.f` (`σ ≈ 989.96` vs `989.86` MPa).  This is documented
as an approximation of Simo’s finite-strain update (`incplas.f`), which is
not exposed by `ccx-material`; the strictly small-strain response is kept when
`NLGEOM=NO`.

## 4. Thermal strain, initial stress/strain

* `eth = α(T1)(T1−Tref) − α(T0)(T0−Tref)` for the three normal components
  (`materialdata_me.f` 244–321), with `T0` the fixed
  `*INITIAL CONDITIONS,TYPE=TEMPERATURE` field and `T1` the ramped
  `*TEMPERATURE`/heat-transfer field.  `*EXPANSION` tables are interpolated
  linearly in temperature (`ident2`).  `NLGEOM` uses the multiplicative split
  `F_mech = F·F_th⁻¹` (`calcmechstrain.f`), `NLGEOM=NO` the additive one.
  `*EXPANSION, ZERO=` is not stored by `ccx-model`; `Tref=0` is used, which
  is exact for a constant coefficient (all reference thermal decks used here).
* Temperature at the integration point: shape functions, arithmetic mean for
  `C3D8*`, and the `lintemp.f` 20×27 trilinear matrix `A20L` for `C3D20`
  (transcribed from the Fortran).
* `*INITIAL CONDITIONS,TYPE=STRESS` is added to the constitutive stress
  (eigenstress, `resultsmech.f` `iprestr=1`).
  `TYPE=PLASTIC STRAIN` seeds the plastic state (or is subtracted as an
  eigenstrain for non-plastic materials, `iprestr=2`).
* `*PRE-TENSION SECTION` is **not parsed by `ccx-input`** (no field in
  `ccx_model::Model`), so it cannot be honoured; this is a documented
  cross-crate need.  A deck using it currently behaves as an ordinary
  unsectioned model instead of erroring, because the keyword is dropped
  before the solver sees it.

## 5. Golden results (tolerance unchanged, `datcheck` 1e-3 relative to the
reference block maximum)

| deck | blocks compared | worst deviation | reference values |
|---|---|---|---|
| `beamt` | displacements + stresses | disp `3.4e-11`, stress `1.3e-4` | node 102 z: `−1.508359e-4`; stress `−36.439` MPa |
| `beampiso` step 1 | displacements + stresses | disp `1.1e-5`, stress `1.2e-4` | node 5 z `0.2279841`; σzz `989.8645` |
| `beampiso` step 2 | displacements + stresses | disp `1.1e-5`, stress `2.4e-4` | node 5 z `0.1510519`; σzz `−984.1521` |
| `beamp1rotate` | FRD `DISP` | `9.5e-13` relative | reference `.dat` empty |

Additional unit references:

* restrained thermal expansion: `σ = −EαΔT/(1−2ν)` to 1e-6 relative;
* rigid translation: zero stress to 1e-8;
* plastic state carried between identical steps: stress unchanged to 1e-6;
* neo-Hooke uniaxial: positive finite axial Cauchy stress in the expected
  range (the full homogeneous check is in `ccx-material`’s own tests).

### Excluded blocks/decks (documented in `ccx-cli/tests/golden.rs`)

* `beampiso2` — adds `*VISCO`, `*CHANGE MATERIAL`, `*CHANGE PLASTIC` and
  adaptive automatic increments (15 reference increments from
  `*STATIC 0.01,1.,,0.1`, which the parser reduces to a single period).  The
  viscous procedure and the plastic+creep combination are out of scope; the
  first step currently fails to converge in this driver.
* `anipla_nl_st` — despite the task description it is `*ELASTIC,TYPE=ORTHO`
  + `*PLASTIC`, not hyperelastic; `ccx-input` stores `TYPE=ORTHO` as
  isotropic so the model has `poisson=157200` and is rejected.  Orthotropic
  elasticity is a parser/element need.
* `beamnh` — the only true hyperelastic reference deck; it uses `*DLOAD`
  pressure as a **follower** load.  This wave applies dead loads (documented
  deviation), giving a ~19 % difference in tip stretch; the constitutive law
  itself is unit-tested.
* `beam20t` — `.dat.ref` contains `ENER`/`ELSE` blocks that `ccx-io` does not
  write; `beamt` covers the same thermal path.
* `anipla_nl_dy_*`, `beamcr*` — dynamics/`*VISCO`.
* Beam/shell/truss/membrane `NLGEOM` decks — clear `UnsupportedNonlinear`.

## 6. Outputs

* `StepResult.load_factor`, `StepResult.time` and one result per increment are
  correct (verified by block times in the goldens).
* `JobResults::convergence` carries `(step, increment, iterations, residual,
  dt)`; `ccx-cli` writes `.sta` for every nonlinear static increment and
  `.cvg` rows for increments with `iterations > 1` (plus the existing
  heat/dynamic rows).  Verified on `beampiso` (2 rows, 5 iterations each).
* `.dat`/`.frd` are written per increment by the existing writers; DAT stress
  of a `NLGEOM` step is the **Cauchy** stress (PK2 pushed forward,
  `doc/CalculiX.tex` §NLGEOM), and the solver’s internal reactions use `f_int`
  (nominal/PK2 work-conjugate) as CalculiX does.

## 7. Cross-crate needs / limitations found

1. **`ccx-input`**
   * `*ELASTIC, TYPE=ORTHO` is stored as isotropic (`TYPE=ORTHOTROPIC` is the
     only recognised spelling); orthotropic decks (`anipla*`, `beamo*`) cannot
     reach any solver.  Proposed: map `ORTHO`/`ANISO`/`ENGINEERING CONSTANTS`
     and store the 9/21 constants (already available in `Elastic::table`).
   * `*EXPANSION, ZERO=` is dropped; needed for temperature-dependent α.
   * `*PRE-TENSION SECTION` is not parsed (and silently ignored).
   * `*VISCO` is not mapped to a procedure; the deck is treated as `*STATIC`
     with `*CREEP` ignored.
   * `OP=MOD` inheritance for `*CLOAD` appends instead of replacing; worked
     around in `assemble_loads_scaled` (last value wins).  `*DLOAD`/`*TEMPERATURE`
     have the same pattern and may need the same rule.
2. **`ccx-regression`** (`suite.rs`/`features.rs`, not modified): still
   classifies `NLGEOM`, thermal expansion, initial stress/strain and
   `TYPE=ORTHO` as `Unsupported`, so `cargo run -p ccx-regression -- --filter
   beampiso` reports “unsupported” even though the decks now solve.  Drop
   those checks (or gate them on a solver capability query) to measure the
   integration.
3. **`ccx-io`**: no `PE`/`E`/`ENER`/`ELSE`/`THE` `.dat` blocks, no `PE`
   FRD block, and the FRD element expansion is still missing; these affect
   `beampiso2`, `anipla_nl_st` (PE) and `beam20t` (energy).  `ccx-io` was
   being edited concurrently during this work (it briefly failed to compile);
   two pre-existing golden tests are red for unrelated reasons:
   `golden_b31_beam` (FRD missing node 11, `ccx-io`/`ccx-beam`) and
   `spring7_dof_and_stiffness_data_lines` (3-column DAT row vs 4 expected).
4. **`ccx-material`** only exposes neo-Hooke; Mooney-Rivlin and the other
   `*HYPERELASTIC` models need to be added there before the solver can wire
   them.  There is no combined plastic+creep model.
5. **Dense limit**: `ccx_nonlinear::solve` is dense, so a reduced nonlinear
   system above `SolveOptions::max_dense_dofs` (default 6000) returns
   `NonlinearTooLarge` instead of using the sparse factorisation.

## 8. Known deviations (documented in `nonlinear.rs`)

* Dead loads (pressure/body) instead of CalculiX follower loads; no load
  stiffness of pressure.
* Hencky/log-strain plasticity instead of Simo’s finite-strain Kirchhoff
  update (exact in the small-strain limit; matches the uniaxial reference to
  ~1e-4).
* Creep only as a pure-creep constitutive law in a static step; no `*VISCO`
  time integration.
* Plane-stress `E33` uses the elastic condensation factor also in the
  elastoplastic range (approximation).
* `C3D8R` has no hourglass control (`ccx-fem` does not implement `hgstiffness`).
* 4 internal sub-steps for single-increment nonlinear steps (output unchanged).
