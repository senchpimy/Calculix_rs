# `ccx-substructure`: LU back-substitution fix and numerical validation

Scope: `rust/crates/ccx-substructure` only.  `../src`, `../test`, `../doc`,
the workspace manifest and the other crates were not modified.

## 1. Root cause of the reported 720-dof bug

`src/dense.rs` factorised `K_ii` with partial pivoting but stored the pivot
permutation incorrectly:

```rust
// old code, lu_factor
piv.swap(k, pivot);          // piv[k] becomes the *original* row at position k
// old code, lu_solve
for (k, &pivot) in piv.iter().enumerate() {
    if pivot != k { b.swap(k, pivot); }   // replays those values as swaps
}
```

`piv.swap(k, pivot)` leaves `piv` holding the accumulated permutation "source
row currently at position `k`".  Replaying that permutation as a sequence of
position swaps is not the same operation: a swap moves values that were
already placed, so the composition is wrong whenever two pivot swaps interact.
For a single transposition the two swaps cancel exactly, which is why the 2x2
and the small diagonally-dominant unit tests (where `K_ii` never needs a swap)
passed.  The C3D20R `substructure` deck has 720 dofs and **does** require row
swaps; the result was a wrong transformation `Ψ` and therefore a wrong Schur
complement (`1.9573732486e6` instead of `1.3763377519e5` in the integration
report).

Reproduction with a forced 3x3 pivot case: `K_ii = [[1,2],[2,5]]`,
`K_ib = [0,1]`, `K_ii Ψ = -K_ib` has the exact solution `Ψ = [2,-1]`; the old
code returned `[-5,2]`.

## 2. Fix

* `lu_factor` now records the row position swapped into `k`
  (`piv[k] = pivot`, the LAPACK/`ipiv` convention already used by
  `ccx-solver`'s local implementation).  `lu_solve` replays those swaps in
  order, which is the correct `P b`.
* Pivoting was also hardened to **scaled partial pivoting**: the pivot is the
  largest `|a_ik| / max_j |a_ij|`.  This removes the dependence on the row's
  physical unit and replaces the old global-scale singularity threshold with a
  dimensionless `1e-14` ratio, so a badly scaled superelement (translational
  vs rotational rows) cannot be misclassified as singular.

With the fixed back-substitution the crate reproduces the solver's local
Schur complement and the reference value for the reported case; the summary in
`reports/BACKLOG_SOLVER4.md` §3 and §5.3 is now obsolete (the solver still
keeps its local implementation, see §6).

## 3. Other kernels and hot loops

* **Eigen reduction** (`src/eigen.rs`): `L⁻¹ K L⁻ᵀ` was formed by explicitly
  inverting `L` (`O(n³)`) and doing two dense products (`2n³`).  It is now two
  row-major triangular solves (`n³/2 + n³/2`), eliminating the inverse
  temporary and roughly a third of the work.
* **Projection** (`project = Tᵀ A T`) already uses zero-skipping row-major
  products; its cost is `O(n²·r + n·r²)`, negligible next to the LU for the
  few retained dofs of `*SUBSTRUCTURE GENERATE`.
* Complexity is now documented in the crate docs (`src/lib.rs`,
  `src/eigen.rs`): Guyan `O(ni³ + ni²·nb + n²·nb)`, Craig-Bampton adds the
  fixed-interface eigensolver `O(sweeps·ni³)` (all `ni` eigenpairs are formed
  by cyclic Jacobi even if only `modes` are requested), recovery `O(n·r)`.
* Measured (release, including the independent dense reference used by the
  tests): 720-dof condensation ≈ 0.13 s, 1000-dof ≈ 0.20 s, Craig-Bampton with
  300 internal dofs (302-node bar) ≈ 0.8 s; the full large-scale test binary
  runs in 0.76 s release / ~13 s debug.
* The 1200 s `segmentsuper` timeout is **not** caused by this crate: the
  solver's frequency/cyclic path does not call `guyan`/`craig_bampton`, and
  `*MATRIX ASSEMBLE` parsing lives in `ccx-solver`.  What this crate can
  contribute is the documented scaling limit: the dense cyclic Jacobi is only
  suitable for a few hundred internal dofs, and a subspace/shift-invert
  iteration would be the next step if Craig-Bampton is used at plant scale.

## 4. Tests added

`tests/large_scale.rs` (new) plus helpers in `tests/common/mod.rs`:

| test | size | check |
|---|---|---|
| `lu_pivoting_small_forced_swap` | 3 | minimal case that requires a swap |
| `guyan_720_dof_matches_independent_schur_complement` | 720 | `K_r` and `Ψ` vs independent dense Schur complement, `1e-10` |
| `recover_720_dof_matches_independent_full_solve` | 720 | `u = T q` vs full dense solve, `1e-10`, plus equilibrium residual |
| `guyan_1000_dof_schur_and_conditioning` | 1000 | independent Schur complement, `1e-10`, reduced condition < 1e8 |
| `guyan_200_dof_check_orthogonality_and_recovery` | 200 | orthogonality, condition, recovery vs dense solve, `1e-10` |
| `craig_bampton_300_internal_dofs_analytic_and_conditioned` | 302 nodes | exact consistent-mass bar eigenvalues, `1e-9`; `TᵀKT`, `TᵀMT`; orthogonality; grounded condition < 1e9 |

The synthetic matrices are SPD, have the same 720-dof size / 3D band as
`../test/substructure.inp` (240 nodes × 3 dofs, two retained dofs), and are
symmetric-scaled to force the pivot swaps that the reference mesh triggers.
The 720-dof tests fail on the old code (all three) and pass after the fix.
`check_orthogonality` is exercised at 200, 720 and 1000 dofs, including a
corrupted-symmetry rejection.

## 5. Validation

* `cargo test -p ccx-substructure` — **green**: 2 unit + 7 Craig-Bampton +
  9 Guyan + 6 large-scale = 24 tests.
* `cargo test -p ccx-solver -p ccx-cli` — **all green**, no unrelated
  failures.
* `cargo clippy --all-targets -p ccx-substructure` — no warnings from this
  crate.  The only output is the pre-existing workspace-manifest
  "unused dependency" list (including `ccx-substructure` itself), which is not
  owned here.
* `cargo fmt --check -p ccx-substructure` — clean.

## 6. Remaining limitations / notes for the integrator

1. Dense storage remains `O(n²)` and the eigensolver is `O(n³)` with a cyclic
   Jacobi constant; this is adequate for superelements of a few hundred dofs,
   not for the 660-node `segmentsuper` cyclic model solved as one internal
   partition.
2. `ccx-solver/src/substructure.rs` still contains its local
   `schur_complement`/`lu_factor` and the stale comment claiming the crate's
   LU is wrong.  That crate was not modified (ownership rule).  The local
   implementation is correct; the proposed follow-up is to delete it and call
   `ccx_substructure::guyan` on the assembled dense submatrix (or at least
   update the comment).  No numerical change is required.
3. `check_orthogonality` cannot verify `Tᵀ K T = K_r` from `ReducedModel`
   alone (the original matrices are not retained); it checks symmetry,
   interface/modal structure and the modal `diag(Λ)`/`I` blocks.  The new
   tests verify the full identity with the original matrices.
4. MPC condensation is still rejected by `ccx-solver`; unchanged here.
