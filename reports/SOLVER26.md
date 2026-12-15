# Solver wave 26 — massless proximal contact in the explicit driver

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Proximal path wired into `dynamic.rs`

`ccx-contact` now exposes the massless/proximal API.  The explicit dynamic
driver builds the `MasslessPartition` from the `ContactBlock`s and calls
`evaluate_massless_proximal` for a job whose contact pairs are all
`TYPE=MASSLESS`:

* the boundary dofs are all dofs of the block slave nodes;
* `K`/`M` are the assembled global matrices (the dense extraction is guarded
  to `ndof <= 5000`, which covers `contact15/16/17/18/19`);
* `node_dofs`, `external`, `friction` per slave node and the previous
  displacement are supplied;
* the proximal iteration returns `lambda`, the active set and the corrected
  boundary displacement `U_b`;
* the project callback overwrites `U_b` in the central-difference state and
  sets the boundary velocity from `(U_b - U_b^{prev})/dt`;
* for a pure massless job the penalty contact force is **not** added (the
  boundary is driven by the proximal `U_b`, the internal dofs by the
  structural `K U` coupling).

The central-difference history gained a `ContactProjectFn` callback
(`q, v, dtime, index`), invoked after the predictor and before the
acceleration/velocity are stored.  `contact_stable_increment` and
`evaluate_with_velocities` remain in use.

## 2. Before / after (same `datcheck.pl`/`frdcheck.pl`)

| deck | before | after |
|---|---|---|
| `contact15` | FRD `2.6e6 %`, DAT `5.6e4 %` | FRD **`1.1e6 %`**, DAT **`2.1e4 %`** |
| `contact16` | FRD `4.1e6 %`, DAT `6.1e3 %` | FRD **`1.7e6 %`**, DAT **`3.9e3 %`** |
| `contact17` | FRD `4.1e6 %` | FRD **`1.7e6 %`** |
| `contact19` | FRD `3.9e3 %` | FRD **`2.1e3 %`** |
| `contact12` | FRD `6.6e2 %` | unchanged (surface-to-surface, not massless) |
| `contact18` | FRD `99.6 %` | unchanged (node-to-surface, not massless) |
| `contact3` golden | PASS | **PASS** |
| `dyncubeexp` | PASS | **PASS** |

The proximal path is active (debug output showed `proximal ok`, 50–70
iterations, `lambda` finite) and it halves the FRD error, but the decks still
fail.  The residual is **not** the active set: the first output
(`t = 0.25e-7`) is already 33 % low:
`-3.205128e-5` vs reference `-4.807692e-5`, and both the penalty and proximal
paths give the same first response.  The pressure load `*DLOAD 2,P5,100`
and the explicit mass distribution are the next suspects; the contact
multiplier changes the later contact forces but not that free/elastic first
response.

## 3. Other priority items

* **Cyclic nodal diameter**: not implemented.  The `segment*` timeouts are
  fixed (`SOLVER25`: 56–59 s), but `*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX`
  is not parsed and `ccx_cyclic::cyclic_equations` still uses the sector
  rotation for the in-phase constraint.  `segment` therefore finishes but
  finds the sector's low modes, not the reference diameter-2 eigenvalues.
* **Complex frequency**: `*COMPLEX FREQUENCY,CORIOLIS` is still mapped to a
  static step; no complex eigen route was added.
* **`thread`/`metalforming`**: still >700 s, non-convergent first increment
  (contact + pretension / forming), not eigensolver-bound.
* **`shell3`, `membrane3`, sensitivity**: unchanged.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI golden, 16 expansion, 39 integration, 4 + 15 and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.

## 5. Next concrete step

Investigate the first explicit response independently of contact:

1. print the assembled `*DLOAD,P5` total force and its nodal distribution for
   `contact15` element 2;
2. compare the consistent mass diagonal with CalculiX's lumped `xmass` at the
   loaded node;
3. only after the free/elastic first 10 increments match, revisit the
   massless active set (`detectactivecont.f` activation allowance,
   `gap_rate0`, master reaction).
