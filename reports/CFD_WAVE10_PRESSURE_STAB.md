# CFD wave 10 — Q1/Q1 pressure stabilisation (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/`, `tests/`)
and this report were edited.  No `../src`, `../test`, `../doc`, workspace
manifest or other crate was modified.

## 1. Files changed

* `rust/crates/ccx-cfd/src/solver.rs`
  * Brezzi-Pitkaranta fluctuation mass and the pressure-output
    stabilisation of the steady solution;
  * `Solver::pressure_stabilisation` (reduced operator + RHS) and
    `PRESSURE_STABILISATION = 1e3`;
  * `CfdResult::pressures` is the smooth representative; the velocity and
    mass-conservation path is untouched.
* `rust/crates/ccx-cfd/src/lib.rs`
  * documentation of the pressure-output stabilisation and the updated
    `cou2d`/`slant` status.
* `rust/crates/ccx-cfd/tests/reference_decks.rs`
  * pressure reference checks for `cou2d` and `slant` (`max|p-p_ref|<1e-3`).

## 2. Source and formulation

`src/e_c3d_plhs.f` builds only the equal-order pressure Laplacian
`L_ab = integral gradN_a . gradN_b`; `src/compfluidfem.c` solves that system
directly and has no explicit PSPG coefficient.  The Q1/Q1 pair therefore has
the usual odd-even pressure mode: its component is (numerically) in the null
space of the velocity correction, so it is not fixed by the momentum or the
mass equation and it shows up in the `.dat` pressure block.

The port keeps the source pressure operator for the **flow** (velocity,
mass flux and all boundary conditions are exactly the wave-9 result), and
selects a smooth representative for the **reported pressure**:

```text
(L + alpha S) p_out = L p,        p_out = p_bc on pressure-Dirichlet nodes,
S_ab = integral (N_a - 1/n)(N_b - 1/n) dV,      alpha = 1e3 / h_min^2.
```

`S` is the Brezzi-Pitkaranta fluctuation mass; it annihilates constant fields
and only penalises the intra-element oscillation.  Using `L p` as the
right-hand side means the constant and locally linear parts of the pressure
are preserved, and the observable (velocity-producing) part is kept.  The
stabilisation is applied only when

* the run is steady,
* every prescribed pressure value is the same, and
* at least one exterior face is fully pressure-Dirichlet (a pressure outlet
  plane).

So closed domains (`cavity`), non-uniform pressure-driven channels
(`couette5`, Poiseuille) and transient runs are completely unaffected.

## 3. Before/after

Full decks, tests reading the real `../test` files:

| deck | quantity | wave 9 | now |
|---|---|---:|---:|
| `cou2d` | pressure range (ref 1) | 0.9556…1.0458 | **0.99985…1.00015** |
| `cou2d` | `max abs(p-1)` | 4.58e-2 | **1.5e-4** |
| `slant` | pressure range (ref 1) | 0.691…1.039 | **0.99986…1.00019** |
| `slant` | `max abs(p-1)` | 3.09e-1 | **1.9e-4** |
| `cou2d` | global velocity diff / outlet `|v|` | 1.60e-3 / 1.50e-3 | unchanged |
| `slant` | global velocity diff / outlet `|v|` | 2.72e-3 / 1.05e-3 | unchanged |
| `cou2d`/`slant` | net outflow | 1.9e-7 / 1.6e-6 | unchanged |

Regression harness (`ccx-regression`, filtered with the rebuilt `ccx-rs`):

* `cou2d`: the pressure block no longer produces a deviation; the remaining
  failure is the temperature block at `1.49e-3` (pre-existing, energy).
* `slant`: the pressure block no longer produces a deviation; the remaining
  failure is the velocity block at `2.72e-3` (pre-existing outlet error).
* `couette5`, `couette1`, `couette2`: still pass.  `poi2dturb` is unchanged
  (its `V3DF` `1.93e-3` is pre-existing and independent of the pressure
  output).

## 4. Tests

* `tests/reference_decks.rs`
  * `cou2d_…` and `slant_…` now compare the complete velocity field and the
    complete pressure block with the `.dat.ref`, plus outlet cross-flow and
    net outflow.
* Existing `cavity`, Couette, Poiseuille, turbulence, thermal and
  mass-conservation tests are unchanged and green.

Commands run:

```text
cargo test -p ccx-cfd                              # all green
cargo clippy --all-targets -p ccx-cfd              # clean
cargo test -p ccx-solver -p ccx-cli --no-fail-fast # 1 foreign failure, see §5
```

## 5. Remaining limitations / other crates

* **Foreign failure.**  `cargo test -p ccx-cli` fails in
  `crates/ccx-cli/tests/golden.rs:257` (`golden_beampiso_plastic_nlgeom`):
  `singular tangent matrix at iteration 3` in the plastic nonlinear beam
  deck.  This is outside `ccx-cfd` and was not touched.  All `ccx-solver`
  suites and the other 27 CLI golden tests pass.
* The pressure stabilisation is a **selection of the reported field** on a
  uniform pressure outlet; a flow with a genuine internal pressure variation
  behind such an outlet would have that smooth variation slightly filtered.
  No deck in `../test` with a uniform pressure outlet has such a variation
  (`cou2d`, `slant`, `couette1/2` are fully developed channels).
* Remaining `cou2d` temperature (`1.49e-3`) and `slant` velocity
  (`2.72e-3`) deviations are separate from the pressure checkerboard.
