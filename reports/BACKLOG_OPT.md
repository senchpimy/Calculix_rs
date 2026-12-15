# Backlog integration — feasible direction, responses and filters (`ccx-opt`)

Scope: `rust/crates/ccx-opt`.  No other crate, `../src`, `../test`, `../doc`
or workspace manifest was modified.  `cargo test -p ccx-solver -p ccx-cli`
was run as required (green; see §5).

## 1. Files

Added:

* `src/feasible.rs` — gradient-projection active set, gradient-descent
  direction, and a feasible-direction optimiser with move limits and line
  search.
* `src/filter.rs` — `scalesen.f` normalisation, explicit/implicit forward
  filters, `DFDN`/`DFDNFIL` output pair.
* `src/responses.rs` — KS value/gradient, stress-measure derivatives,
  eigenvalue/eigenfrequency and modal-stress sensitivities.
* `tests/feasible.rs` — analytic two-variable projection/optimisation tests.
* `tests/reference.rs` — `opt1`, `opt2`, `opt3`, `beam_sens_ps13`, `sens2d`/
  `sens3d`, `sens_modalstress` reference tests.
* this report.

Modified:

* `src/lib.rs` — re-exports and source map.
* `src/design.rs` — additive `ResponseKind::is_stress_response`,
  `ResponseKind::ks_parameters` and `ResponseKind::validate_coordinate` (the
  `rho >= 1` rule of `designresponses.f`).

## 2. Public API

```rust
// feasible.rs
pub enum ConstraintSense { LessEqual, GreaterEqual }
pub fn normalized_constraint_value(value: f64, bound: f64, sense: ConstraintSense)
    -> Result<f64, OptError>;
pub struct ConstraintGradient { value, gradient: Vec<f64>, sense, linear_variable: Option<usize> }
impl ConstraintGradient {
    pub fn nonlinear(value, gradient, sense) -> Result<Self, OptError>;
    pub fn linear(value, index, size, sense) -> Result<Self, OptError>;
    pub fn is_active(&self, tolerance: f64) -> bool;
}
pub struct FeasibleDirection { direction, projected, correction, active, multipliers, iterations }
pub fn gradient_projection_direction(
    objective_descent: &[f64],
    constraints: &[ConstraintGradient],
    tolerance: f64,
) -> Result<FeasibleDirection, OptError>;
pub fn gradient_descent_direction(
    objective_gradient: &[f64], constraint_gradient: &[f64], xi: f64,
) -> Result<Vec<f64>, OptError>;

pub struct FeasibleOptions { max_iterations, move_limit, move_limit_fraction,
    tolerance, constraint_tolerance, active_tolerance, fd_step, max_backtracks }
pub struct FeasibleConstraint<'a> { function: &'a dyn Fn(&[f64]) -> Result<f64, OptError>,
    sense, bound, linear_variable }
pub struct FeasibleIteration { iteration, x, objective, constraints, step, active, multipliers }
pub struct FeasibleResult { x, objective, constraints, iterations, converged, history, active, multipliers }
pub fn optimize_feasible_direction(
    objective: &dyn Fn(&[f64]) -> Result<f64, OptError>,
    constraints: &[FeasibleConstraint<'_>],
    x0: &[f64], lower: &[f64], upper: &[f64], opts: &FeasibleOptions,
) -> Result<FeasibleResult, OptError>;

// filter.rs
pub struct SymmetricMatrix { diagonal: Vec<f64>, upper: Vec<(usize, usize, f64)> }
pub fn normalize_unit_length(&[f64]) -> Result<Vec<f64>, OptError>;
pub fn normalize_max_absolute(&[f64]) -> Result<Vec<f64>, OptError>;
pub fn flip_for_minimization(values: &mut [f64], minimize: bool);
pub struct ExplicitFilter { weights: SymmetricMatrix, weighting: Vec<f64> }
impl ExplicitFilter {
    pub fn from_design_nodes(coordinates, design_nodes, normals, radius,
        direction_weighting, areas) -> Result<Self, OptError>;
    pub fn apply(&self, mass: &SymmetricMatrix, raw: &[f64]) -> Result<Vec<f64>, OptError>;
}
pub fn forward_filter_implicit(raw, mass, mass_derivative, radius)
    -> Result<Vec<f64>, OptError>;
pub struct SensitivityFrd { dfdn: Vec<f64>, dfdnfil: Vec<f64> }
impl SensitivityFrd {
    pub fn from_raw(raw: &[f64]) -> Result<Self, OptError>;
    pub fn from_filtered(raw: &[f64], filtered_raw: &[f64]) -> Result<Self, OptError>;
    pub fn from_feasible_direction(raw_direction: &[f64], filtered: &[f64]) -> Result<Self, OptError>;
}

// responses.rs
pub struct KsResponse { value: f64, weights: Vec<f64>, gradient: Vec<f64> }
pub fn ks_response_and_gradient(measures, derivatives, rho, reference)
    -> Result<KsResponse, OptError>;
pub fn equivalent_plastic_strain_response(values, rho, reference) -> Result<f64, OptError>;
pub fn stress_measure_sensitivity(kind: &ResponseKind, stress, d_stress) -> Result<f64, OptError>;
pub fn ks_stress_response(kind, stresses, stress_derivatives, rho, reference)
    -> Result<KsResponse, OptError>;
pub fn eigenvalue_sensitivity(lambda, modal_mass, d_stiffness_term, d_mass_term)
    -> Result<f64, OptError>;
pub fn eigenfrequency_sensitivity(lambda, modal_mass, d_stiffness_term, d_mass_term)
    -> Result<f64, OptError>;
pub struct ModalStressSensitivity<'a> { target_mode, eigenvalues, eigenvectors, dgduz,
    daldx, mass_times_target, force, mass_derivative_times_target, design_dofs }
pub fn modal_stress_sensitivity(&ModalStressSensitivity<'_>) -> Result<f64, OptError>;
```

## 3. Algorithm and source mapping

### 3.1 Feasible direction

`gradient_projection_direction` translates the active-set loop of
`gradientprojection.c` for a given linearisation:

1. `scalesen.f` flag 1: the objective sensitivity is scaled to unit
   Euclidean length.  The caller passes the *descent* vector, i.e. `-∇f`
   for a minimisation (`scalesen.f` flag 3 does this in the Fortran).
2. `checkconstraint.f`: a constraint is active when its normalised value is
   non-negative.  `LE` uses `g/bound - 1`, `GE` uses `1 - g/bound`.
3. `nmatrix.f`: `NᵀN` and `Nᵀb`.  Nonlinear constraints use the unit-length
   response gradient; geometric/linear constraints use the unit basis vector
   of the design variable (`linear_variable`).
4. `projectgrad.f`: `λ = -(NᵀN)⁻¹Nᵀb`, `p = N(NᵀN)⁻¹Nᵀb`.
5. `checkprojectgrad.f`: an `LE` constraint stays active only for `λ < 0`,
   a `GE` constraint only for `λ > 0`; the others are removed and the system
   is re-solved.
6. `calcfeasibledirection_gp.f`: the final direction is `c = b - p`, scaled
   to `max|c| = 1`.  The separate correction term
   `N(NᵀN)⁻¹ max(0, g)` of `projectgrad.f` is returned in
   `FeasibleDirection::correction` (the `DFDSCORR` output).

`optimize_feasible_direction` adds the outer loop that the CalculiX scripts
perform by re-meshing and re-solving:

* bounds are treated as active unit gradients (a descent component pointing
  out of the box is zeroed, matching the geometric fixation constraints);
* the step is limited by `move_limit` (the `*FEASIBLE DIRECTION` second
  line), an optional fraction of the bound range, and the distance to the
  box bounds;
* a backtracking line search accepts only feasible, decreasing steps;
* the design update is `x += step * direction`, exactly the
  `feasdir(2,node) * tinc` update of `writeinputdeck2.f`.

Finite-difference gradients are used because the crate does not assemble the
FE system; the solver can pass adjoint gradients to
`gradient_projection_direction` directly.

### 3.2 Responses

* **KS value/gradient** (`objective_stress.f`,
  `objective_stress_dx_dy.f`):
  `G = ln(Σ exp(ρx_i/x_ref))/ρ`,
  `dG/ds = (1/x_ref) Σ exp(ρx_i/x_ref) dx_i/ds / Σ exp(ρx_i/x_ref)`.
  The 600-argument overflow check is reproduced.
* **PS1/PS3** (`calcstress.f`): largest/smallest principal stress.  The
  sensitivity of `objective_stress_se.f` is reproduced by evaluating the
  measure on `σ + dσ` and subtracting the unperturbed measure; this is exact
  for the perturbed state (not a finite-difference approximation).  The FRD
  writer prints shear components in the order `[sxy, szx, syz]`
  (`icomptensoro = {0,1,2,3,5,4}`); the reference test parser restores
  `[sxy, syz, szx]`.
* **MODALSTRESS** (`objective_modalstress.f`, `calcstress.f`): same von Mises
  measure as MISESSTRESS; the response value is the KS function of the modal
  von Mises stresses, and the derivative is the modal superposition
  `-Σ(U_targetᵀ dM U_target) g_target/2 +
  Σ_{i≠target} (U_iᵀ(dλ M U_target + dF)) g_i/(λ_target-λ_i)`.
* **EQUIVALENT PLASTIC STRAIN** (`objective_peeq.f`): KS over the scalar
  `epn` field (no stress tensor, no eigenvalue decomposition).
* **EIGENFREQUENCY** (`objective_freq.f`): CalculiX stores the eigenvalue
  derivative `dλ/ds = Uᵀ(∂K/∂s - λ∂M/∂s)U/(UᵀMU)`; an angular-frequency
  helper divides by `2√λ`.

### 3.3 Filters and FRD output

* `scalesen.f` flags 1/2/4 are `normalize_unit_length`,
  `normalize_max_absolute` and the explicit directions of
  `SensitivityFrd`.
* Explicit filter `A = V⁻¹WM` (`filterforward_exp.f`): `SymmetricMatrix`
  carries `M`/`W`; `ExplicitFilter::from_design_nodes` builds the linear cone
  `max(0,(r-d)/r)`, the `direction_weighting` dot product (normalised by
  `distmin²` like `mafillfilter.f`) and `V = Σ area_j w_ij`.
* Implicit filter `(r²K+M)y=Mb` (`filterforward_imp.f`) is
  `forward_filter_implicit` (dense solve; the solver may substitute a sparse
  solver).
* `SensitivityFrd::from_raw` reproduces a `*SENSITIVITY` step without a
  filter: `DFDN = raw`, `DFDNFIL = raw/‖raw‖₂`.  With a filter
  (`filterbackwardmain.c`) use `from_filtered`.
  `from_feasible_direction` reproduces a `*FEASIBLE DIRECTION` step: both
  components are max-normalised (`scalesen.f` flag 4).

## 4. Reference values (before → after)

Before this wave `ccx-opt` had only the SLP driver and finite-difference
sensitivities: there was no `*FEASIBLE DIRECTION` API, no analytic KS
gradient, no filter API, and no MD/PS/eigenfrequency response kernel.  The
solver's local `principal_stresses_calcstress` reproduced the overwrite bug of
`calcstress.f` (see §6).  After:

| deck | quantity | reference | port |
|---|---|---:|---:|
| `opt1` | `MISESSTRESS` KS | `1.454719` | `1.4547187` |
| `opt1` | `MASS` | `0.6240000E-07` | `6.24E-08` |
| `opt1` | `MASS` gradient length | `0.2818583E-07` | `0.2818583E-07` |
| `opt1` | Lagrange multiplier | `-0.7683792` | `-0.7683786` |
| `opt1` | `FEASDIR` `DFDN` | FRD block | max abs diff `5.8E-06` |
| `opt2` | `.dat` | empty (mesh-update step) | documented; update `max=0.1` = move limit |
| `opt3` | `MISESSTRESS` KS | `1.173452` | `1.1734518` |
| `opt3` | `MASS` | `0.6210670E-07` | (geometry test) |
| `opt3` | Lagrange multiplier | `-0.8502297` | `-0.8502295` |
| `opt3` | `FEASDIR` `DFDN` | FRD block | max abs diff `8.0E-06` |
| `beam_sens_ps13` | `MISESSTRESS` | `1.429322` | `1.429321` |
| `beam_sens_ps13` | `PS1STRESS` | `1.295559` | `1.295559` |
| `beam_sens_ps13` | `PS3STRESS` | `1.295559` | `1.295559` |
| `sens3d` | `DFDN` | `1.20714E+05` | `1.20714E+05` |
| `sens3d` | `DFDNFIL` | `0.5` | `0.5` |
| `sens3d` | gradient length | `0.2414286E+06` | `0.2414280E+06` |
| `sens_modalstress` | 10 `MODALSTRESS` values | `0.9269602 … 13.10625` | all within `2E-06` |

The PS1/PS3 discrepancy recorded in `BACKLOG_SOLVER3.md` is resolved by the
component order: using the FRD order `[sxy, szx, syz]` as the CalculiX
`[sxy, syz, szx]` gives `1.3277406` (2.5 % high); restoring the order gives
`1.295559` for both PS1 and PS3, matching `calcstress.f` and the reference.

## 5. Tests

```
cargo test -p ccx-opt
  41 unit + 7 design + 6 fatigue + 8 feasible + 12 reference + 7 sensitivity + 7 slp = 88
  all green

cargo test -p ccx-solver -p ccx-cli
  all green (28 + 83 + 13 + 4 + 10 + 12 + 4 + 15)

cargo clippy --all-targets -p ccx-opt -- -D warnings
  clean (only the pre-existing workspace-manifest unused-dependency warnings)
```

New reference tests: `opt1_mises_response_matches_the_reference`,
`opt3_mises_response_matches_the_reference`,
`opt2_mesh_update_respects_the_feasible_direction_move_limit`,
`beam_sens_ps13_principal_stresses_match_the_reference`,
`sens3d_dfdn_and_dfdnfil_follow_scalesen_flag_one`,
`sens2d_and_sens3d_report_the_same_strain_energy_reference`,
`sens_modalstress_modal_responses_match_the_reference`,
`opt1_sensitivity_pairs_follow_the_frd_convention`,
`opt1_opt3_feasible_direction_matches_gradient_projection`,
`stress_measure_kinds_use_the_same_principal_convention`.
New analytic tests: six gradient-projection unit tests and eight
feasible-direction integration tests (linear `LE`, linear `GE`, geometric
unit-normal, unconstrained, bound, infeasible start, bad input, two-constraint
active set).

## 6. Remaining gaps / cross-crate findings

1. **`ccx-solver` PS1/PS3 helper is still wrong.**  The new kernel is not
   wired into `crates/ccx-solver/src/sensitivity.rs`
   (`principal_stresses_calcstress`, lines ≈170-230).  Its sorting branches
   overwrite `p[0]`/`p[1]` before using them (`p[1] = p[0]; p[2] = p[1]`),
   so `PS3STRESS` evaluates to `0.512948` instead of the reference `1.295559`
   on `beam_sens_ps13`.  Proposed minimal patch (not applied, crate ownership):

   ```rust
   fn principal_stresses_calcstress(stress: &[f64; 6]) -> [f64; 3] {
       ccx_opt::principal_stresses(stress).unwrap_or([0.0; 3])
   }
   ```

   `ccx-opt::principal_stresses` is a Jacobi eigensolver that returns the
   eigenvalues sorted descending, which is what `calcstress.f`'s sorting
   intends and what the reference files contain.

2. **Optimisation loop wiring.**  `ccx-solver` still has no
   `*OPTIMIZATION`/`*FEASIBLE DIRECTION` driver; the additive API above is
   ready, but the integration (response evaluation, backward/forward filter,
   mesh update) belongs to the solver/CLI waves.  `opt1`/`opt3` therefore
   still do not emit the `FEASDIR`/active-set tables from the Rust binary;
   the reference projection is verified directly against the FRD data.

3. **`MODALSTRESS` and `EQUIVALENT PLASTIC STRAIN` parser mapping.**  The
   kernels exist (`ks_stress_response`, `equivalent_plastic_strain_response`,
   `modal_stress_sensitivity`), but
   `crates/ccx-solver/src/sensitivity.rs::response_kind` still rejects these
   two keywords and `EIGENFREQUENCY` sensitivity as "not implemented".  The
   solver needs a modal/plastic driver to supply the eigenvectors/stress
   fields; this is outside `ccx-opt`.

4. **Feasible start / correction.**  The Fortran gradient-projection step can
   start outside the feasible domain and writes a separate `DFDSCORR`
   correction field; `gradient_projection_direction` exposes that correction,
   but `optimize_feasible_direction` still requires a feasible start (like
   the SLP driver) so that the backtracking line search can enforce
   feasibility.

5. **Implicit filter solve.**  `forward_filter_implicit` uses a dense
   Gaussian elimination.  It is exact for the reference-sized problems but
   the solver should substitute its sparse factorisation for production
   meshes; the matrix assembly (`r²K+M`) is exposed through
   `SymmetricMatrix`.

6. **Strain-energy gradient.**  The `sens3d` response value is not
   reproduced by a mesh-independent kernel: it requires the element
   stiffness/load derivatives of `objective_shapeener_dx.f`.  The reference
   `DFDN`/`DFDNFIL`/gradient-length conventions are verified, but the 2.5×
   derivative discrepancy noted in `BACKLOG_SOLVER3.md` remains in the
   solver's finite-difference path.
