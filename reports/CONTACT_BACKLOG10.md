# Contact backlog 10 — massless proximal API, contact3 regression, dynamic damping

Owner: `rust/crates/ccx-contact`; minimal call-site changes in
`ccx-solver/src/contact.rs`. No change to `dynamic.rs`, `nonlinear.rs`,
`expand_integration.rs`, `../src`, `../test`, `../doc` or the workspace
manifest.

## 1. `contact3` golden regression — cause and restoration

`ccx-input` records every `*CONTACT PAIR` in `Model::adjust` in canonical
form. A pair **without** `ADJUST=` produces

```text
Adjust { nset: None, surface: Some(slave), value: None, nodes: [...] }
```

`adjust_requests` treated `value = None` as `f64::INFINITY` and moved every
slave node onto the master. `contact3` is the initial-overlap test: its slave
starts 0.02 inside the master, and that spurious adjustment removed the
overclosure (upper small cube at `z=0.98` instead of `+1.997e-2`).

Fix (solver, one predicate): skip canonical entries with
`value.is_none() && nset.is_none()`. Numeric `ADJUST=n` and
`ADJUST=<set>` are still applied.

Result:

* `golden_contact3_node_to_surface_linear`: **PASS** (was 47 deviations).
* `contact1`, `contact4`, `contact5`, `contact6`, `contact4_mortar`: PASS.
* `punch2`: 41.04 % → **19.92 %** (same as `punch1`; the spurious surface
  entry had also double-adjusted it, and the two references are identical).

## 2. Real massless/proximal API (`massless.c`, `inclusion.f`, `detectactivecont.f`)

New module `crates/ccx-contact/src/massless.rs` (re-exported from the crate
root):

```rust
pub struct MasslessOptions {
    pub dtime: f64, pub omega: f64, pub atol: f64, pub rtol: f64,
    pub max_iter: usize, pub activation: f64,
    pub initial_lambda: Vec<f64>, pub relaxation: Vec<f64>,
}
pub struct MasslessPartition { pub boundary: Vec<usize>, pub internal: Vec<usize> }
pub struct MasslessOperator {
    pub slave_nodes: Vec<usize>,
    pub columns: Vec<Vec<(usize, f64)>>,   // W_b: 3 local columns per slave
    pub normals: Vec<[f64;3]>, pub tangents: Vec<([f64;3],[f64;3])>,
    pub friction: Vec<f64>, pub gaps: Vec<f64>, pub active: Vec<bool>,
}
pub trait BoundarySolve { fn solve(&mut self, rhs: &mut [f64]) -> Result<(), MasslessError>; }
pub struct DenseBoundarySolve { /* Cholesky of K_bb */ }
pub fn massless_operator(blocks, partition, node_dofs, friction, activation)
    -> Result<MasslessOperator, MasslessError>;
pub fn massless_matrix_g(operator, solver, n_boundary, dtime)
    -> Result<(Vec<f64>, Vec<usize>), MasslessError>;   // G and active map
pub fn massless_multipliers(operator, g, c, lambda, opts)
    -> Result<MasslessMultiplierResult, MasslessError>;
pub fn evaluate_massless_proximal(blocks, stiffness, mass, partition, node_dofs,
    external, displacement, previous, gap_rate0, friction, opts)
    -> Result<MasslessResult, MasslessError>;
```

Formulas implemented (source lines):

```text
G      = W_b^T K_bb^{-1} W_b / dt                     (massless.c 190-410)
c      = W_b^T (K_bb^{-1}(F_b - K_bi U_i) - U_b^{k-1})/dt + g0dot
lambda = prox_{C}(lambda - r (G lambda + c))           (inclusion.f)
C      = {lambda_n >= 0, |lambda_t| <= mu lambda_n}
r      = omega / max_i G_ii or omega / sum_j |G_ij|   (relaxval_alfull.f)
U_b    = K_bb^{-1}(F_b - K_bi U_i + W_b lambda)        (eqg4)
```

`W_b` is built from every `ContactBlock`:

* the frame is `(n, t1, t2)` from `ContactBlock::normal` and
  `tangent_basis` (`printoutcontact.f`);
* the scalar weights are the new `ContactBlock::node_weights` (`+phi_a` for
  slave nodes, `-psi_b` for master nodes; N2F: slave `1`, master `-N_b`),
  so `W_b` is independent of the penalty pressure;
* only dofs in `MasslessPartition::boundary` are kept (`expand_auw.f`).

The active set follows `detectactivecont.f`: a slave node is active when
`gap >= -activation` (activation is the initial-clearance allowance). The
proximal iteration initialises from `initial_lambda` (previous increment),
projects the normal component to `R+` and the tangential pair to the Coulomb
disk, and stops at `||delta lambda|| <= ||lambda|| rtol + atol` (5000
iterations default).

The `mass` argument of `evaluate_massless_proximal` is validated and reserved
for the driver's internal velocity update (`eqg6`); `G`/`c` depend only on
`K_bb`, as in `massless.c`. Large models can drive
`massless_matrix_g`/`massless_multipliers` with the solver's own
`BoundarySolve` callback instead of the dense extraction.

## 3. Explicit dynamic contact — laws and solver hooks

* `facecontact` normal + `TANGENT FRACTION` damping from the
  integration-point relative velocity (`springdamp_f2f.f`):
  `-cA v_n n - c_t A v_t`, `c_t = tangent_fraction c`; tangent
  `+cA n(x)n + c_t A(I-n(x)n)`.
* `evaluate_face_to_face_with_velocities` and
  `evaluate_formulation_with_velocities`.
* `evaluate_massless` (penalty path) on the deformed configuration;
  `evaluate_formulation_deformed` + `ContactRuntime::set_deformed_pairing`
  (automatic for pure explicit jobs).
* `contact_diagonal_stiffness` and
  `ContactRuntime::contact_stable_increment(mass)` expose the contact-limited
  step `dt <= 2 sqrt(m/k)`.
* **Stick slope N2F:** the solver now uses `stick_slope*area` (default
  `E/2` of `frictions.f`) instead of the normal penalty.

## 4. Deck results

| deck | before | after |
|------|-------:|------:|
| `contact3` | golden FAIL (47 dev.) | **PASS** |
| `contact16`, `contact17` | ~1.3e72 %, DAT 689/1403 | **9944 %**, DAT **1417/1403** |
| `contact15`, `contact15lin` | ~6e70 % | 2–3e6 %, DAT 1417/1403 |
| `contact12` | 15 495 % | unchanged (step limit; deformed pairing active) |
| `contact18` | NaN/inf DAT | clean `non-finite displacement` rejection (step limit) |
| `contact19` | DAT clean | DAT clean; FRD line count is `ccx-io` |
| `punch1` | 19.92 % | 19.92 % |
| `punch2` | 41.04 % | **19.92 %** |
| `contact1/4/5/6/4_mortar` | pass | pass |

The remaining dynamic failures are the **explicit step**: `contact12` uses
`dt≈1.7e-7` vs a contact-limited `~5.6e-9`, and the massless decks
`2.5e-8` vs `~2.8e-9`. The proximal `G` is now available, but `dynamic.rs`
must consume `contact_stable_increment` / mass scaling and the velocity-aware
evaluation.

## 5. Tests

`cargo test -p ccx-contact`: **88 tests, all green**
(15 lib + 22 contact + 31 face_contact + 7 large_sliding + 5 massless +
8 thermal).

New `tests/massless.rs`:

* `massless_one_face_one_slave_complementarity` — analytical `lambda=0.8`,
  `gamma=0`, `U_b = K_bb^{-1}(F+W lambda)`, `W lambda` distribution;
* `massless_active_set_keeps_separated_node_inactive` — two slave nodes,
  only the penetrating one active;
* `massless_proximal_projects_to_the_coulomb_disk` — `lambda_n=1`,
  `|t|=mu lambda_n`, normal inclusion satisfied;
* `massless_proximal_does_not_produce_tension` — `c>0 -> lambda=0`;
* `massless_partition_and_errors` — b/i complement, empty operator,
  duplicate partition, singular `K_bb`.

Also `tangential_contact_damping_uses_the_point_relative_velocity` and
`contact_diagonal_stiffness_exposes_the_explicit_limit`.

`cargo clippy --all-targets -p ccx-contact -p ccx-solver`: clean (only the
workspace manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver`: all green (92 + 13 + 5 + 10 + 16 + 39 + 4 + 15).

`cargo test -p ccx-cli --test golden`: **28/28**.

## 6. Interface for the solver and remaining gaps

The dynamic driver can now:

1. build `MasslessPartition` from its `ktot`/boundary dofs;
2. call `massless_operator` on the blocks returned by
   `evaluate_face_to_face_deformed` (or N2F `evaluate`);
3. solve `K_bb` with its own `BoundarySolve` and call
   `massless_matrix_g`/`massless_multipliers` (or the complete
   `evaluate_massless_proximal`);
4. use `contact_stable_increment` for the step/mass scaling and
   `evaluate_with_velocities` for damping/friction.

Remaining: `dynamic.rs` still uses the penalty `evaluate`; `*CONTACT DAMPING`
is parsed (by another agent) and now consumed by `FaceContactOptions`; the
massless proximal path is not yet dispatched from `evaluate_formulation`
(it needs the global K/M/partition, which the surface-level dispatch does not
have). `contact18`'s huge friction coefficient and `contact12/15/16/17`'s
step remain driver-side.
