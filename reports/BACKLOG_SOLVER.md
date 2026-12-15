# Backlog integration — `ccx-solver` / `ccx-cli`

Scope: sparse Newton (TRIAGE2 #1), `mass1/2/3` (#2), dynamic
accuracy/schedule (#8), step/load semantics (#14).  Only
`rust/crates/ccx-solver` and `rust/crates/ccx-cli` were modified.

## 1. Sparse Newton above 6000 dofs

`ccx_nonlinear::solve` still owns the dense Newton iteration, but the driver
now chooses the linear solve from the reduced size:

* `<= max(max_dense_dofs, NONLINEAR_DENSE_LIMIT)` (6000 by default): the
  existing dense path, bit-identical to before;
* above: the same residual/line-search/convergence loop in `nonlinear.rs`
  with the sparse reduced tangent `Tᵀ(K_mat+K_geo)T`
  (`ReducedSystem::reduced_sparse`) and `solve_ldlt`; above
  `SolveOptions::max_direct_dofs` it falls back to Jacobi CG on the same
  matrix.  No `NonlinearTooLarge` rejection remains on this path.

Tests: `nonlinear::tests::sparse_newton_above_dense_limit` solves a 62×62
`CPS4` patch (7688 dofs, 7502 reduced) through the sparse path and checks the
prescribed axial displacement and a finite tensile stress.

`hueeber1`/`hueeber1_mortar` now run (previously memory-limit errors); their
remaining deviations are the known NLGEOM/contact accuracy work, not a solver
failure.

## 2. `mass1/2/3`

Root causes found:

* `DofMap` created active dofs from `MASS`.  CalculiX (`mastruct.c`) does not:
  the mass follows the dofs of the surrounding elements.  On the `CAX8R`
  node of `mass3` this produced a spurious third free dof with inertia but no
  stiffness → singular system.  `MASS` is now skipped when numbering dofs.
* `assemble_stiffness`/`assemble_mass`/load assembly now use the node's active
  dof count for `MASS` and slice the nominal 3×3 mass matrix (axisymmetric
  mass has two dofs).
* `mass2` was not a stack overflow in the current tree; it is a dense
  frequency solve (~90 s debug) and `../test` has no reference for it.

`mass1` passes; `mass3` now runs and its displacements match the reference
(stress differences are the CAX8R element-output issue owned by
`ccx-elements2`/`ccx-io`).  Regression test:
`tests/procedures.rs::mass_decks_solve_without_spurious_mass_dofs`.

## 3. Dynamics

* **Schedule**: implicit `*DYNAMIC` without `DIRECT` now reproduces
  `checkconvergence.c`/`checkinclength.c`: first two increments at the initial
  `Δt`, then `Δt *= 1.5` until the period.  `cube2` passes (times
  0.1, 0.2, 0.35, 0.575, … ms, 11 outputs).
* **HHT-α**: implicit dynamics now uses the source formulation
  (`nonlingeo.c`/`calcresidual.c`): `β=(1-α)²/4`, `γ=½-α`, effective
  `M + (1+α)βΔt²K + (1+α)γΔtC`, residual
  `(1+α)f_{n+1}-αf_n` with damping.  `beamimpdy1` matches the reference
  displacement to ~5e-6 relative.
* **Explicit**: central difference with a stable increment from power
  iteration on `M⁻¹K`; the previous-displacement update was fixed (the old
  recomputation from `u,v,a` was inconsistent and caused the `beamexpdy1`
  blow-up).  Output is emitted every `*NODE PRINT` frequency and at the last
  internal step, matching CalculiX's explicit output cadence.
* **Amplitudes**: `*AMPLITUDE` curves are evaluated at the increment time,
  with `TIME=TOTAL TIME` handled separately.
* **Dashpots**: `DASHPOTA` contributes its damping matrix; `*DASHPOT` and
  `*BOUNDARY, FIXED` are not stored by `ccx-input`, so `ccx-cli` scans the raw
  deck and passes `FixedBoundary` / a discrete section to the solver.
  `dashpot5` now matches the reference displacements; `beampfix` passes.

Remaining dynamic limitations: the FRD/DAT writers still omit `V` blocks and
write explicit `ENER` on every internal step (dashpot5/6 and beamimpdy1/2
therefore fail on block *size* only; `ccx-io` is outside this assignment).
`beamimpdy2` differs by ~1.9 % (β·K damping discretisation remains an
approximation), `zerovel` by ~0.4 %, `press_expl_c3d8i` by ~1 % and
`beamexpdy1` by ~1.7 % plus a different energy block.  `equrem1` now carries
u/v across consecutive dynamic steps and is within ~5 % but not yet the
1e-3 golden tolerance.

## 4. Step/load semantics

* `*CLOAD` last-wins (already present) is kept; amplitudes of the winning
  entry are kept too.
* `*EQUATION` nodes that are not attached to elements are now numbered
  (`equrem4`), and nodes whose equations are removed in a later step are
  prescribed to zero so the reduced system stays solvable.  `equrem4` no
  longer errors; its remaining 8-line FRD difference is node-count/increment
  numbering in `ccx-io`.
* `*BOUNDARY, FIXED` uses the previous step displacement per dof
  (`bounadd.f`); `beampfix` passes.
* `*MPC, BEAM` is not parsed by `ccx-input`, so `beammpc` now runs as an
  unconstrained model (13 % deviation); this needs parser support outside this
  assignment.

## Validation

`cargo test -p ccx-solver -p ccx-cli`: all pass (54 solver unit, 28 CLI golden,
54 integration).  `cargo clippy --all-targets -p ccx-solver -p ccx-cli`:
clean apart from the workspace-manifest unused-dependency warnings, which are
outside these crates.
