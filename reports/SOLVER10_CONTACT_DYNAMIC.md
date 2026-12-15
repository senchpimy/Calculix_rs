# Solver wave 10 — explicit contact step, snapshot retention

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
No change to `ccx-model`, `ccx-input`, element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`src/expand_integration.rs`.

## 1. Explicit contact stable increment

`dynamic.rs` now builds a contact runtime **before** the explicit schedule and
adds the contact diagonal stiffness to the stability estimate:

```text
dt_contact = 0.6 * 2 sqrt(m_node / k_contact)
dt         = min(element/global estimate, dt_contact)
```

using `ContactRuntime::diagonal_stiffness` (new solver wrapper around
`ccx_contact::contact_diagonal_stiffness`).

Measured first-step increments:

| deck | reference | before | after |
|---|---:|---:|---:|
| `contact12` | `1.0e-8` | `1.7e-7` | `1.7e-8` |
| `contact15` / `15lin` / `16` / `17` | `2.5e-8` | `5.1e-7` | `2.48e-8` |
| `contact18` | — | — | runtime error persists |

The contact limit is therefore effective for the massless decks (within 1 % of
the reference step); `contact12` is 1.7x, limited by the element/global
estimate rather than the contact spring.  The displacement responses still
diverge later, so the active-set/time-integration problem remains.

## 2. Deformed pairing and velocities

The explicit contact closure now calls
`ContactRuntime::set_deformed_pairing(true)` and
`ContactRuntime::evaluate_with_velocities`, using the current reduced velocity
expanded to nodal values.  The output snapshots use the same path.  This
exercises the `CONTACT_BACKLOG8` hooks; with no `*CONTACT DAMPING` parsed the
damping terms remain zero.

`contact19` still passes `datcheck`; `contact12/15/15lin/16/17` still fail
(active set / FRD line count), and `contact18` now stops with
`contact: non-finite displacement at index 8` in its mixed static+explicit
job.

## 3. Snapshot retention

`lib.rs` previously assigned `job.contact = integration_state.contact` at the
end of the dispatcher, discarding the dynamic snapshots appended during the
step loop.  It now appends them:

```rust
job.contact.extend(std::mem::take(&mut integration_state.contact));
```

so `contact18`/`contact19` keep every static and dynamic `ContactSnapshot`
for the CLI/FRD path.

## 4. Carried items

* `gap`: the modified-Newton regression fix from SOLVER9 remains; full run
  completes in ~7m18s and `datcheck` is clean.
* `shell3`: expanded layered solve still uses the documented equivalent
  fallback; no safe exact drilling constraint was found.  `regularize_all_diagonal`
  remains available/tested.
* `thread` timeout, dynamics energies/velocities, sensitivity tables and
  frequency/complex modes were not completed in this wave.

## 5. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green** (92 solver lib tests,
  13 API, 5 coupling/tie, 28 CLI and integration suites).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only pre-existing workspace-manifest and external
  `ccx-fluid` lints).

## 6. Remaining

1. `contact12/15/15lin/16/17/18`: active-set/deformed contact response and
   `contact18` mixed-step non-finite displacement.
2. `thread` <1200 s.
3. Dynamics schedules/energies/velocities.
4. `*FEASIBLE DIRECTION`/`DFDNFIL`.
5. B32R/B31 frequency and complex eigenfrequencies.
