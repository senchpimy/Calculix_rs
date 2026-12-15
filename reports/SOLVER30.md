# Solver wave 30 — explicit massless contact (consistent mass, N2F W_b, proximal active set)

Scope: `rust/crates/ccx-solver/src/dynamic.rs` and
`rust/crates/ccx-solver/src/contact.rs`, plus a new solver test and an
updated contact unit-test expectation.  No change to `ccx-model`,
`ccx-input`, element crates (`ccx-fem`, `ccx-expand`, …), `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Root causes found in CalculiX explicit massless

The previous explicit path diagonally lumped **every** mass matrix and always
applied the `u_{-1} = u_0 - dt v_0 + ½ dt² a_0` predictor.  Reading
`../src/e_c3d.f`, `../src/nonlingeo.c`, `../src/massless.c`,
`../src/gencontelem_n2f.f`, `../src/create_contactdofs.f`,
`../src/detectactivecont.f` and `../src/iniparll.c` showed four independent
differences:

1. **Mass.** `e_c3d.f` only lumps the mass for explicit dynamics when
   `mortar != -1`.  `TYPE=MASSLESS` (`mortar == -1`) keeps the **consistent**
   mass, factorises `M/dt` with the contact boundary rows/columns removed
   (`reducematrix.f`), and integrates internal dofs on `M_ii`.
2. **Predictor.** Massless contact skips `prediction()` and the initial
   acceleration; the first increment is `u_1 = dt² M_ii^{-1} F` (no `½`).
   This reproduces the `contact15` analytic reference `-4.807692e-5`
   exactly (`M_ii` top row sum `ρV/12 = 8.125e-11`, `F = 6.25` per node,
   `dt = 2.5e-8`).
3. **Contact operator.** `gencontelem_n2f.f` builds **node-to-surface**
   contact for `mortar == -1` even when the slave surface is given as element
   faces; the massless `W_b` is one column pair per slave node (slave weight
   `1`, master shape weights `-N_b`), not face-to-face Gauss points.  The
   solver now builds `ContactType::Massless` pairs on the node-to-surface
   runtime path (`contact.rs`), and friction is populated from all nodes of
   element-face surfaces (previously empty `surface.nodes` → zero friction).
4. **Active set and staggered coupling.** `detectactivecont.f` activates a
   slave from the *free* boundary displacement
   `y0 = K_bb^{-1}(F_b - K_bi U_i)` (`gapnorm = W_b^T y0 <= 0`), not from the
   previous geometric gap.  `massless.c` solves `U_b^{n+1}` **before** the
   internal update and feeds `K_ib U_b^{n+1}` into the internal residual;
   boundary velocity is `(U_b^{n+1} - U_b^n)/dt`.  When no contact point is
   active the solver falls back to the elastic boundary solve `λ = 0`.
   `dynamic.rs` now implements that staggered order, masks the massless
   boundary rows/columns of `M`/`K`, overrides the active set from `y0`, and
   uses the backward-difference velocity of `iniparllmt_massless`.

## 2. Results (before → after)

All timings are wall-clock from `rust/target/debug/ccx-rs` on the cited deck.

| deck | before | after | time |
|---|---:|---:|---:|
| `contact15lin` DAT | fail (non-massless path) | **PASS** | 0.145 s |
| `contact15lin` FRD | fail | **PASS** | 0.145 s |
| `contact15` first `u_z` | `-5.4087e-5` (HRZ) | **`-4.807692e-5` exact** | 0.143 s |
| `contact15` DAT | 2.21e4 % | **80.73 %** | 0.143 s |
| `contact15` FRD | 2.23e6 % | **148.45 %** | 0.143 s |
| `contact16` DAT | 4.48e5 % | **20.34 %** | 0.148 s |
| `contact16` FRD (ENER) | 4.48e5 % | 1797.65 % | 0.148 s |
| `contact17` DAT | 4.48e5 % | **20.34 %** | 0.153 s |
| `contact19` FRD (U) | 7.18e3 % | **20.34 %** | 0.142 s |
| `contact3` | PASS | **PASS** | 0.037 s |
| `dyncubeexp` | PASS | **PASS** | 0.004 s |
| `shell7`/`shell7rot` | 0.613 % | **0.613 %** | 0.014 s |

* `contact15lin` is fully green: it validates the complete massless linear
  path (consistent internal mass, `W_b`, friction/active set, staggered
  coupling, output).
* `contact15`/`contact16`/`contact17`/`contact19` agree to `<0.02 %`
  relative to the peak over the first increments, then accumulate a small
  phase/amplitude drift.  They all use `*STEP,NLGEOM` while the explicit
  driver still integrates the constant linear `K`/internal force; the
  reference NLGEOM solve updates the element tangent/geometric stiffness each
  increment.  (`contact15` vs `contact15lin` references themselves differ by
  up to `3e-5` near zero crossings over the 5 µs window, confirming the
  residual is the geometric nonlinearity/phase shift, not the mass/contact
  formulation.)  Wiring the total-Lagrangian `NonlinearProblem` assembly into
  the explicit loop is the remaining step for those four decks.
* `contact12`/`contact18` are non-massless explicit contact (`SURFACE TO
  SURFACE` / `NODE TO SURFACE`) and remain at their previous errors
  (`contact12` DAT 351.9 %, FRD 2029 %; `contact18` DAT clean/step limit,
  FRD 106.7 %).  Their lumped-mass/step-size handling is untouched.

## 3. Other priorities

* `shell3`: no solver changes this wave.  A fresh run in the current shared
  tree reports DAT 118.9 %, FRD 137.7 % with the first 8 IPs of every layer
  zero — the concurrent `ccx-expand` change (`slots.last()` pressure slot and
  expansion layering) is still in flux.  `elements.rs` LayeredShell routing
  from SOLVER29 is unchanged; coordinate with the `ccx-expand` owner.
* Cyclic (`segment*`): unchanged.  `segment` time **59.4 s**, but the real
  `R^k` constraints still leave the axial mode (`1.43e3`) and do not produce
  the degenerate cos/sin pairs (`6.70e11` etc.); complex phase
  `u_right = e^{i k α} R u_left` and the doubled real system are still
  required.
* `*COMPLEX FREQUENCY`: unchanged real fallback.
* `thread`/`metalforming`, sensitivity, membranes: unchanged.

## 4. Tests / quality

* New solver test:
  `dynamic::explicit_tests::massless_first_step_solves_internal_consistent_mass_without_predictor`
  (checks `M_ii u_1 = dt² f_1` with the masked boundary and no predictor).
* Updated `contact::tests::massless_contact_uses_node_to_surface_blocks`
  (the massless pair now uses the `gencontelem_n2f` node path).
* `cargo test -p ccx-solver -p ccx-cli`: **all green** (94 solver lib, 13
  API, 5 coupling/tie, 28 CLI golden, 16 expansion, 47 integration, 4 + 15 and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: **no warnings from
  these crates** (only the pre-existing workspace-manifest unused-dependency
  warnings).
* `cargo fmt -p ccx-solver -p ccx-cli` applied.
