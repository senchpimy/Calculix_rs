# Solver wave 24 — explicit contact, timeouts, membrane3 status

Scope: `rust/crates/ccx-solver`, `rust/crates/ccx-cli` and the membrane
group/tie formation of `rust/crates/ccx-expand`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Massless explicit contact — status and blocker

The explicit schedule is now correct (`SOLVER23`): `contact19` has the
reference 200 increments, `contact12` starts at `1.0e-8`, `contact15/16/17`
at `2.5e-8`, and `dyncubeexp` stays green.  The remaining 20–33 %
displacement error is the **contact law**, not the step.

Two experiments were run and reverted:

* Evaluating the penalty force at the central-difference predictor
  `2u_n-u_{n-1}` instead of `u_n` reduces the force lag in principle, but the
  penalty is unstable at the reference step (`contact15`/`16`/`19` contact
  forces blow up: `5.97`, `0.62`, `7.0e-2` versus `8e-6`, `7e-7`, `-1.3e-4`).
* A residual middle-node tie for `membrane3` is unrelated to contact and was
  also reverted.

The real massless method (`../src/massless.c`) is a staggered explicit
scheme: the contact boundary nodes are massless, `K_bb` is factorised, and the
multipliers are found with the proximal-point iteration
`lambda = prox_C(lambda - r(G lambda + c))`; the boundary displacement follows
from `K_bb U_b = F_b - K_bi U_i + W_b lambda`.  `ccx-contact::evaluate_massless`
is explicitly documented as a **penalty fallback** and does not apply the
massless elimination.  Reproducing the reference needs either:

* a new `ccx-contact` massless solver (global `K_bb` partition + proximal
  iteration), or
* the same partition/iteration assembled in `ccx-solver/src/dynamic.rs` from
  the contact tangent (`ContactForces::tangent`) and the reduced mass matrix.

Both are larger than a call-site change; the current penalty fallback at
`dt = 2.5e-8` is beyond the central-difference stability limit for the
massless penalty stiffness (`k A / m`), which is why the late-time contact
forces diverge even though the increment times match.

## 2. Timeouts

Measured with the current debug binary and `--no-frd --no-dat` (the solve is
the bottleneck, not the writers):

| deck | model | observed |
|---|---|---|
| `thread` | 2389 nodes, 718 elements, contact + pretension | >600 s, still running at the 1200 s cap |
| `segment` | 661 nodes, 96 elements | >120 s (regression timeout 1200 s) |
| `segment1/segment2` | small | 0.06 s / 0.02 s, pass |
| `rotor` | 2656 nodes, 368 elements, 3 steps | >120 s (regression timeout 1200 s) |
| `rotor2` | 2658 nodes | 12.3 s, then a solver error |
| `rotor3` | 2658 nodes | >120 s (regression timeout 1200 s) |

The large `thread`/`segment`/`rotor` solves spend their time in the contact
active-set/factorisation; no reuse of the factorisation or subspace/Lanczos
eigensolver was added in this wave.

## 3. `membrane3`

Unchanged: 52 small deviations, worst 10.27 % of the block maximum.

* The displacement is exact (`-5.30612e-3` vs `-5.30639e-3`) and the main
  stress/shear blocks match.
* The `M3D8 -> C3D20` middle-thickness nodes (`44/45/46`) are free in the
  port, so their internal `FORC` is zero; the reference ties them to the
  reference node (`gen3dboun.f` `u(n_2)=u(n)`) and reports `-6.00983e-4`.
  Adding the tie moves the boundary stress toward the reference but produces
  a 16x too large middle-node reaction (`-9.77e-3`), so it was reverted.
* The mid-surface `membrane_nonlinear_results` stress is `3.4/2.8/2.5`, not
  the extrapolated C3D20 nodal small components (`~1.2e-3`); replacing the
  output with it is not correct.

## 4. Sensitivity / frequency / shell3

No code change this wave.

* `opt1`/`opt3` (`*SENSITIVITY` + `*FEASIBLE DIRECTION`) exceed 120 s in the
  solve; `opt1dp` stops earlier with `material 'HY' has no *ELASTIC`.
* `shell3`: the expanded `C3D20R` layer stresses are dominated by the
  reduced-integration hourglass (layer IP ~`-1.1e3` vs reference `~-11`);
  wiring the layer blocks does not fix the field.  `shell7rot` still guards
  the `l_stiffness` alternative.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI, 16 expansion, 39 integration, 4 + 15 and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.

## 6. Next concrete step for contact

Implement the `massless.c` partition in `ccx-solver`:

1. Mark the slave boundary dofs as massless and partition the reduced
   `K`/`M` into `(i, b)`.
2. Assemble the gap operator `G` from `ContactBlock` (`normal`,
   `master_nodes`, slave weights) and factorise `K_bb`.
3. Run `lambda = prox_C(lambda - r (G K_bb^-1 (F_b - K_bi U_i + W_b lambda) + c))`
   per explicit step, then advance the internal dofs with the dynamic
   equation.

That removes the penalty stiffness from the explicit stability limit and is
the only route to the reference `contact15/16/17/19` displacements.
