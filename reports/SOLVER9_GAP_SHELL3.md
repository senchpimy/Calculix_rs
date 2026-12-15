# Solver wave 9 — gap regression, expanded shell attempt

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. `gap` regression — fixed

Cause: the gap path was using the **modified-Newton factor cache**.  A gap
state change makes the frozen factor unusable; the retry could still inject a
non-finite RHS, producing TRIAGE6's
`non-finite value in the Newton step`.

Fix: the gap/contact sparse path now keeps the full Newton iteration
(`modified: false`).  It still uses the reusable sparse factorisation and the
regularised diagonal shift, but rebuilds the factor every iteration.

Measured:

| run | before | after |
|---|---|---|
| `gap` full (`dat` + `frd`) | error, non-finite Newton step (~38 s) | **exit 0, 7m18s**, `datcheck` clean |
| `gap2` | 92 vs 93 lines | unchanged (output line count is `ccx-io`) |

## 2. `shell3` expanded singular

Reported pivot 0 at reduced dof 44 (later 306 after a first probe).  I added
a `SparseMatrix::regularize_all_diagonal` that inserts a missing diagonal
entry (the existing `regularize_diagonal` only shifts entries that already
exist) and a unit test for it.

The expanded solve then stops failing, but the added soft drilling/interface
mode is load-dependent and gives non-physical composite stresses
(`dat` 2162 %, then 100 % with a larger floor).  A larger floor makes the
spurious mode stiffer without reproducing CalculiX's exact drilling/knot
constraint, so I reverted the activation for layered shells:
`shell3` keeps the documented equivalent fallback instead of a wrong expanded
result.

Added and retained: `SparseMatrix::regularize_all_diagonal` + its test (safe,
useful for a future exact constraint/regularisation).  `shell3` remains
44.14 % `dat` / 18.49 % `frd` as in SOLVER7.

## 3. Contact dynamic / `thread`

No additional active-set change in this wave.  The SOLVER8 explicit contact
hook remains: `contact19` passes, `contact12/15/18` still differ in the
response.  `thread` still needs a faster active-set solve; the non-friction
contact path uses the sparse tangent but the 120 s smoke run did not finish.

## 4. Dynamics / sensitivity / frequency

Not completed in this wave:
* explicit energies/velocities (`dyncubeexp`, `press_expl_c3d8i`, `equrem*`);
* `segment*`/`rotor*` timeouts;
* `*FEASIBLE DIRECTION` / `DFDNFIL` tables;
* B32R/B31 frequency and complex eigenfrequencies.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green**
  (92 solver lib tests, 13 API, 5 coupling/tie, 28 CLI, integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates.
* New test: `regularize_all_diagonal` inserts missing diagonal entries while
  preserving CSR order/symmetry.

## 6. Remaining

1. Exact drilling/interface constraint for layered expanded shells (the
   diagonal floor is not a substitute).
2. Dynamic contact active-set (`contact12/15/18`).
3. Large contact performance (`thread`).
4. Dynamics schedules/energies, sensitivity tables, frequency/complex modes.
