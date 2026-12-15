# Contact backlog 8 — explicit-dynamic damping hooks, contact-limited step, gap diagnosis

Owner: `rust/crates/ccx-contact`; minimal call-site changes in
`ccx-solver` (`contact.rs`). `dynamic.rs`, `nonlinear.rs` and
`expand_integration.rs` were **not** edited (owned by another agent). No change
to `../src`, `../test`, `../doc` or the workspace manifest.

## 1. Files

* `crates/ccx-contact/src/lib.rs`
  * `FaceContactOptions::tangent_fraction` (`*CONTACT DAMPING, TANGENT
    FRACTION`, `elcon(8)`);
  * `contact_diagonal_stiffness(blocks, n_nodes)` for the explicit
    stability limit / mass scaling;
  * exports.
* `crates/ccx-contact/src/facecontact.rs`
  * normal **and tangential** damping with the integration-point relative
    velocity (`springdamp_f2f.f` lines 186-260);
  * `evaluate_face_to_face_with_velocities`,
    `evaluate_formulation_with_velocities`;
  * `evaluate_massless` evaluates on the deformed configuration;
  * `evaluate_formulation_deformed` (large-sliding dispatch);
  * `adjust_initial_gap_and_normals` (clearance + contact normal for
    `*ADJUST`).
* `crates/ccx-solver/src/contact.rs`
  * `ContactRuntime::evaluate_with_velocities`;
  * `ContactRuntime::set_deformed_pairing`;
  * `build_contact` enables deformed pairing automatically for a pure
    explicit-dynamic job;
  * `shift_nodes_onto_master` uses the contact projection
    (`adjust_initial_gap_and_normals`) instead of the MPC projection.
* `crates/ccx-cli/src/main.rs`: unchanged this wave.
* tests: `crates/ccx-contact/tests/face_contact.rs` (damping, diagonal
  stiffness), lib tests.
* `rust/reports/CONTACT_BACKLOG8.md`.

## 2. Explicit dynamic contact — law review and driver hooks

`springdamp_f2f.f` computes the damping matrix from the **relative
velocity** of the contact point:

```text
f = -c A v_n n - c_t A v_t,        c_t = TANGENT FRACTION * c
```

with `stiff(2) = -springarea(1)*elcon(5)` and
`stickslope = elcon(8)*elcon(5)`. The crate previously implemented only the
normal term (`-c A v_n n`, using the dominant node's `normal_velocity`) and
ignored `TANGENT FRACTION` (`elcon(8)`).

Now:

* `FaceContactOptions::tangent_fraction` implements `c_t = f*c` and the
  tangent `+c A n(x)n + c_t A (I - n(x)n)` (`springdamp_f2f.f` lines
  186-260, 276-330);
* `evaluate_face_to_face_with_velocities` computes
  `v_rel = sum φ v_slave - sum ψ v_master`, `v_n`, `v_t` at every
  integration point; without velocities the per-node state velocities are
  used (previous behaviour);
* `evaluate_formulation_with_velocities` dispatches the dynamic pairs
  (`SurfaceToSurface`/`Massless`) to the velocity-aware form;
* `evaluate_massless` now evaluates on the **deformed** configuration
  (`gencontelem_f2f.f` regenerates the contact at every explicit step), not
  the frozen reference pairing;
* `evaluate_formulation_deformed` + `ContactRuntime::set_deformed_pairing`
  expose the same large-sliding pairing for ordinary `SURFACE TO SURFACE`
  explicit steps; `build_contact` enables it automatically when every step
  of the model is explicit dynamic.

The dynamic driver (`dynamic.rs`, not edited) currently calls the
velocity-free `evaluate`; it can switch to `evaluate_with_velocities` and
`set_deformed_pairing` when its owner integrates the new hooks.

### Why the dynamic decks still fail: the time step, not the contact law

Measured against the reference `.dat`:

| deck | reference first step | ours | factor |
|------|---------------------:|-----:|-------:|
| `contact12` | `1.0e-8` | `1.7e-7` | 17x |
| `contact15/16/17` | `2.5e-8` | `5.1e-7` | 20x |

`dynamic.rs` computes its stable increment from `K`/`M` of the model but not
from the contact stiffness (`stable_explicit_increment_model`). The central
difference is unstable once the contact spring is active; the observed
`contact12` slave node is launched out of the master after two steps. A
contact-limited estimate for `contact12` (`K=1e7`, `K A/4 ≈ 6e5 N/m`,
`m ≈ 4.9e-11 kg`) is
`dt <= 2 sqrt(m/k) ≈ 1.8e-8`, i.e. the reference `1e-8` is stable and the
driver's `1.7e-7` is not.

`ContactRuntime` now exposes `contact_diagonal_stiffness` (largest assembled
contact diagonal per node), so the explicit driver can add the contact
stiffness to `calcstabletimeincvol.f`/mass scaling with a one-line change:
`dt <= 2 sqrt(m_node / diagonal[node])`.

## 3. `gap` / `gap2`

`gap` is a `GAPUNI` deck: it has no `*CONTACT PAIR`, so it never enters
`ccx-contact`. `ccx-elements2::gap` reproduces `springforc_n2f.f`:

```text
eps   = pi * force_at_infinity / stiffness
a     = atan(overclosure/eps)/pi
f     = -K overclosure (0.5 + a)
d f/d overclosure = -K [(0.5+a) + overclosure/(pi eps (1+(overclosure/eps)^2))]
```

and `gap_tangent` assembles `+tangent n n` on the diagonal and `-tangent n n`
off-diagonal, which is the correct `d(internal force)/du`. The law (open
branch, smooth closure at `overclosure=0`, zero force/finite tangent at
closure) and the tangent sign were checked; the remaining `gap`
`non-finite Newton`/timeout is in the solver's gap path
(`ccx-solver/src/nonlinear.rs`, owned by another agent; not edited here). The
`gap2` deck now passes: FRD `93/93` lines and `frdcheck` clean (DAT empty on
both sides).

## 4. `contact16/17`

Both are `TYPE=MASSLESS`, explicit, friction `0.2`, with an amplitude ramp;
`contact17` is `contact16` without the energy output. Their reference
displacements are identical. The first block already differs because of the
20x time step (§2); the massless fallback itself is the documented static
penalty equivalent (no boundary-inertia elimination), so a quantitative match
is not expected until the driver uses the contact-limited step and the
velocity-aware massless path.

## 5. `*ADJUST` residual (`punch1/2`)

`shift_nodes_onto_master` now uses `ccx_contact::adjust_initial_gap_and_normals`
(the `attach_2d`/contact projection and normal) instead of the MPC
projection. `punch1`/`punch2` are unchanged within the reported digits
(19.92 % / 41.04 %), so the residual is not the projection of the adjustment.
The element geometry is shifted (backlog 7); the reference `punch1`/`punch2`
are identical while the parser resolves `ADJUST=CONTACT` as a node set, which
is a parser/solver semantics issue reported previously.

## 6. Tests

`cargo test -p ccx-contact`: **83 tests, all green**
(15 lib + 22 contact + 31 face_contact + 7 large_sliding + 8 thermal).

New:

* `tangential_contact_damping_uses_the_point_relative_velocity` — normal and
  `TANGENT FRACTION` damping from the point relative velocity, master/slave
  equilibrium, zero-velocity limit;
* `contact_diagonal_stiffness_exposes_the_explicit_limit`;
* existing mortar/dynamic/snapshot tests unchanged.

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver`: all green (92 + 13 + 5 + 10 + 15 + 23 + 4 + 15).

`cargo test -p ccx-cli`: **28/28 golden** (the former `beampiso` external
failure is gone in the current workspace).

## 7. Deck results

| deck | before | after |
|------|-------:|------:|
| `contact1` | pass | pass |
| `contact4_mortar` | pass | pass |
| `contact12` | 15 495 % | unchanged (time step 17x; contact now deformed-paired) |
| `contact15`, `contact15lin` | huge | unchanged (time step 20x) |
| `contact16`, `contact17` | huge | unchanged; diagnosed (time step + massless fallback) |
| `contact18` | 40–44 % | unchanged (energy block / step) |
| `contact19` | DAT clean | DAT clean, FRD line count is `ccx-io` |
| `gap2` | 92/93 lines | **passes** (93/93, `frdcheck` clean) |
| `gap` | timeout/non-finite | out of crate (`GAPUNI`/solver) |
| `punch1` | 19.92 % | 19.92 % |
| `punch2` | 41.04 % | 41.04 % |

## 8. Remaining

* Explicit dynamic driver must include `contact_diagonal_stiffness` in its
  stable increment / mass scaling (owner `dynamic.rs`), and call
  `evaluate_with_velocities` + `set_deformed_pairing`.
* `*CONTACT DAMPING` is not parsed by `ccx-input`/`ccx-model`; the crate
  option is ready but the solver always passes `damping: None` and
  `tangent_fraction: None`. This is the remaining parser gap for contact
  damping.
* `gap`/`GAPUNI` solver path and `nonlinear.rs` are owned elsewhere.
* `contact16/17` massless explicit: only the documented static penalty
  fallback; the full proximal-point massless method is not implemented.
* `*ADJUST=CONTACT` parser semantics and the punch mesh/contact residual.
* `ContactOutput` integration into `StepResult` is still an io/solver task.
