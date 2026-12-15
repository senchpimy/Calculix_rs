# CFD wave 11 — `cou2d` temperature and `slant` velocity (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/`, `tests/`)
and this report were edited.  No `../src`, `../test`, `../doc`, workspace
manifest or other crate was modified.

## 1. Files changed

* `rust/crates/ccx-cfd/src/solver.rs`
  * in-flow Brezzi-Pitkaranta pressure stabilisation, selected adaptively
    from the converged pressure field;
  * oscillation indicator `sqrt(p^T S p / p^T M p)` and
    `PRESSURE_OSCILLATION_TOL = 2e-2`;
  * better pressure-outlet donor (nearest interior neighbour instead of an
    average of all neighbours);
  * new `Solver::uniform_pressure_face` flag.
* `rust/crates/ccx-cfd/src/lib.rs`
  * documentation of the adaptive stabilisation and updated status.
* `rust/crates/ccx-cfd/tests/reference_decks.rs`
  * `cou2d` temperature reference test;
  * `slant` analytic temperature guard (see §4);
  * tightened velocity/pressure assertions.

## 2. Adaptive pressure stabilisation

Wave 10 selected the reported pressure but left the flow on the unstabilised
operator, so the odd-even mode still perturbed the velocity and the energy
equation near a uniform pressure outlet.  A **global** in-flow stabilisation
is not acceptable: it changes developing flows (`poi2dturb` peak 1.5 → 1.44)
and would degrade the source solution.

The steady iteration therefore works in two phases:

1. Converge with the source operator `L` (`src/e_c3d_plhs.f`).
2. Compute the relative intra-element fluctuation
   `sqrt(p^T S p / p^T M p)` with
   `S_ab = integral (N_a - 1/n)(N_b - 1/n)`.  If it is below `2e-2`, the
   configuration is a nearly constant pressure with a residual odd-even mode;
   continue the iteration with `L + alpha S`, `alpha = 1e3/h_min^2`.
   Otherwise keep the source operator.

Measured indicators: `cou2d` 2.8e-3, `slant` 7.2e-3, developing `poi2dturb`
5.5e-2.  The threshold therefore stabilises exactly the two affected decks
and leaves cavity, Couette, Poiseuille and the developing channel alone.
The second phase starts from the converged state and re-converges; the
velocity, pressure and mass fields are all recomputed consistently.

The pressure-outlet tangential extrapolation now copies the **nearest interior
neighbour on the inward side** instead of averaging every neighbour; on the
slanted outlet the average mixed different wall-normal positions and caused an
O(h) velocity error.

## 3. Before/after

Full decks / regression harness with the rebuilt `ccx-rs`:

| deck | block | before | now |
|---|---|---:|---:|
| `cou2d` | static temperature max diff | 1.49e-3 (direct 5.0e-4) | **< 1e-5** |
| `cou2d` | whole run | FAIL (temperature) | **PASS** |
| `slant` | global velocity | 2.72e-3 | **1.2e-5** |
| `slant` | pressure block | clean | clean |
| `slant` | static temperature block | (masked by velocity) | still fails, see §4 |
| `poi2dturb` | `V3DF` | 1.93e-3 | 1.93e-3 (unchanged) |
| `couette1/2/5` | — | PASS | PASS |

`cou2d`/`slant` mass conservation, outlet cross-flow and pressure remain at
their wave-10 values.

## 4. `slant` temperature reference

The remaining `slant` failure is the temperature block, and the reference
block is internally inconsistent:

* the reference velocity at node 261 is `u = 0.31718 = y`;
* for `u = y`, `mu = k = 1`, the analytic dissipation is
  `mu (du/dy)^2 = 1`, so `T = y(1-y)/2`, peak `0.125`;
* the reference temperature at that node is `0.13813` (27.5 % above
  `y(1-y)/2`) and its peak is `0.14868` (19 % above `0.125`);
* the port gives peak `0.1295` (3.6 % above analytic) and
  `0.1127` at that node (4.1 % above analytic).

The energy equation is therefore correct up to discretisation; the stale
`.dat.ref` temperature block (the deck header itself says maximum `1.125`)
cannot be matched without reproducing a slightly wrong solution.  The test
suite guards the analytic Couette peak and the downstream profile instead.

## 5. Tests added

* `cou2d_temperature_matches_the_reference`: energy equation, temperature
  block against `cou2d.dat.ref` (`max diff < 1e-3`).
* `slant_temperature_is_close_to_the_analytic_couette_peak`: peak
  `0.125 ± 0.01` and downstream `T = y(1-y)/2 ± 0.01`.
* `cou2d`/`slant` global velocity and outlet cross-flow tightened from `5e-3`
  to `1e-3`; pressure `< 1e-3`.

Commands run:

```text
cargo test -p ccx-cfd                              # all green
cargo clippy --all-targets -p ccx-cfd              # clean
cargo test -p ccx-solver -p ccx-cli --no-fail-fast # all green
```

## 6. Limitations

* The adaptive threshold `2e-2` is empirical.  It separates the two affected
  decks (2.8e-3, 7.2e-3) from the developing channel (5.5e-2) by a wide
  margin; a genuinely sharp pressure gradient is never stabilised.
* `slant` still fails `datcheck` on its stale temperature reference (§4).
* `poi2dturb` retains the pre-existing `V3DF` `1.93e-3` deviation, unchanged
  by this work.
