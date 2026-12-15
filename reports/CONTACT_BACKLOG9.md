# Contact backlog 9 — contact3 regression, dynamic damping/stick slope, punch2

Owner: `rust/crates/ccx-contact`; minimal call-site changes in
`ccx-solver` (`contact.rs`). No change to `dynamic.rs`, `nonlinear.rs`,
`../src`, `../test`, `../doc` or the workspace manifest.

## 1. `contact3` golden regression — cause and fix

`ccx-input` now records **every** `*CONTACT PAIR` in `Model::adjust` in a
canonical form. A pair *without* `ADJUST=` produces

```text
Adjust { nset: None, surface: Some(slave), value: None, nodes: [slave...] }
```

The solver's `adjust_requests` treated `value = None` as `f64::INFINITY`, so
that entry moved **all slave nodes** onto the master even though the deck asked
for no adjustment. In `contact3` the slave node starts 0.02 inside the master
(the test is about the initial overclosure); the spurious adjustment removed
the overclosure, so the small upper cube stayed at `z = 0.98` instead of being
pushed out by the contact spring. The reference has `dz = +1.997e-2` there; the
port produced `-2.79e-5`.

Fix (solver, minimal): `adjust_requests` skips entries with
`value.is_none() && nset.is_none()`. A numeric `ADJUST=n` (`value = Some`) and
a node-set `ADJUST=<set>` (`nset = Some`) are still applied; the canonical
"no ADJUST" entry is not a request.

* `golden_contact3_node_to_surface_linear`: **PASS** (was 47 deviations).
* `contact1`, `contact4`, `contact5`, `contact6`, `contact4_mortar`: PASS.
* `punch1`: 19.918600 % (unchanged).
* `punch2`: 41.044464 % → **19.918600 %**, now identical to `punch1` and to
  `punch1.dat.ref == punch2.dat.ref` (the spurious surface entry had also
  double-adjusted punch2 in addition to its `ADJUST=CONTACT` set).

## 2. Explicit dynamic contact — damping and friction

Implemented in `ccx-contact`:

* `FaceContactOptions::tangent_fraction` (`TANGENT FRACTION`, `elcon(8)`):
  `c_t = f c`, force `-c A v_n n - c_t A v_t`, tangent
  `+cA n(x)n + c_t A (I-n(x)n)` (`springdamp_f2f.f`);
* `evaluate_face_to_face_with_velocities`,
  `evaluate_formulation_with_velocities`: per-integration-point relative
  velocity;
* `evaluate_massless` on the deformed configuration;
* `evaluate_formulation_deformed` + `ContactRuntime::set_deformed_pairing`
  (automatically on for a pure explicit-dynamic job);
* `contact_diagonal_stiffness` and
  `ContactRuntime::contact_stable_increment(&mass)` for
  `dt <= 2 sqrt(m/k)` / mass scaling.

**Stick-slope fix (N2F).** `springforc_n2f.f` uses
`xk = stickslope*springarea(1)`, and `frictions.f` defaults `elcon(7)` to
`E/2`. The solver used `normal_penalty` as the node-to-surface tangential
penalty even when `*FRICTION` supplied a stick slope. It now uses
`stick_slope * area` (default `0.5 E area`). This is the main improvement in
the massless explicit decks:

| deck | before | after |
|------|-------:|------:|
| `contact16` | `1.3e72 %`, DAT 689/1403 | `9944 %`, DAT **1417/1403**, FRD 1248/1237 |
| `contact17` | `1.3e72 %`, DAT 689/1403 | `9944 %`, DAT **1417/1403** |
| `contact15` | `5.9e70 %`, DAT 689/1403 | `2.1e6 %`, DAT 1417/1403 |
| `contact15lin` | `6.2e70 %` | `3.1e6 %` |

The increment times now match the references (`2.48e-7`, ..., `5.0e-6`); the
remaining late-time divergence is the **massless penalty fallback** (the
static penalty is not the proximal-point hard contact) and, above all, the
explicit stable increment: with `K=1e7`, `area~0.25`, `m~4.9e-11`, the normal
contact limit is `dt≈2.8e-9`, while the driver takes `2.5e-8` (and
`contact12` takes `1.7e-7` vs a contact-limited `~5.6e-9`).

`contact_diagonal_stiffness`/`contact_stable_increment` expose exactly the
value the driver needs; without editing `dynamic.rs` the driver can use it for
the step or selective mass scaling.

## 3. `contact18` and `contact12`

* `contact18` is the mixed deck (static step then explicit, N2F,
  `mu=1e10`, stick slope `1e5`). Before: DAT `25/42` with `NaN`/`inf`
  energies. After the stick-slope fix the static step is consistent, but the
  explicit step still diverges and the crate now rejects it with
  `contact: non-finite displacement at index 8` (instead of propagating
  `NaN`). Diagnosis: the explicit step `dt=1e-8` with the contact/friction
  stiffness and `mu=1e10` is beyond the central-difference limit; the same
  `contact_stable_increment` hook applies.
* `contact12` (`SURFACE TO SURFACE`, no friction) is unchanged at 15 495 %,
  DAT `416/710`: its step is `1.7e-7` versus the contact-limited `~5.6e-9`;
  with the deformed pairing now active for explicit jobs. This is again the
  driver's step, not the contact law.

## 4. Tests

`cargo test -p ccx-contact`: **83 tests, all green**
(15 lib + 22 contact + 31 face_contact + 7 large_sliding + 8 thermal).

New in this wave:

* `tangential_contact_damping_uses_the_point_relative_velocity` (normal +
  `TANGENT FRACTION`, master/slave equilibrium, zero-velocity limit);
* `contact_diagonal_stiffness_exposes_the_explicit_limit`;
* `contact_state_snapshot_roundtrips_the_per_increment_history` (carried).

`cargo clippy --all-targets -p ccx-contact -p ccx-solver`: clean (only the
workspace manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver`: all green (92 + 13 + 5 + 10 + 15 + 26 + 4 + 15).

`cargo test -p ccx-cli --test golden`: **28/28 pass**, including
`golden_contact3_node_to_surface_linear`.

## 5. Deck summary

| deck | before | after |
|------|-------:|------:|
| `contact3` | golden FAIL (47 deviations) | **PASS** |
| `contact1`, `contact4`, `contact5`, `contact6`, `contact4_mortar` | pass | pass |
| `contact16`, `contact17` | ~1e72 %, 689/1403 | **9944 %**, 1417/1403 |
| `contact15`, `contact15lin` | ~6e70 % | 2–3e6 %, 1417/1403 |
| `contact12` | 15 495 % | unchanged (step limit; deformed pairing active) |
| `contact18` | NaN/inf DAT | clean non-finite rejection (step limit) |
| `contact19` | DAT clean | DAT clean |
| `punch1` | 19.92 % | 19.92 % |
| `punch2` | 41.04 % | **19.92 %** (same as punch1; reference equality restored) |

## 6. Remaining

* `dynamic.rs` must use `contact_stable_increment` / `contact_diagonal_stiffness`
  in the explicit step (or mass scaling) and
  `evaluate_with_velocities` + `set_deformed_pairing` for damping/friction.
  This is the remaining blocker for `contact12/15/16/17/18/19`.
* The massless fallback remains a static penalty equivalent (documented); the
  full proximal-point hard-contact method is not implemented.
* `contact18` needs the smaller/mass-scaled step; its huge friction
  coefficient amplifies the limit.
* `punch1/2` still 19.92 % (mesh/contact/element residual, not the
  adjustment).
* `ContactOutput` into `StepResult` remains the io/solver integration step.
