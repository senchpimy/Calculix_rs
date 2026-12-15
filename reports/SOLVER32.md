# Solver wave 32 — contact12/18, damage, shell3, cyclic statics

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.  No edits to
`ccx-model`, `ccx-input`, the element crates (`ccx-fem`, `ccx-expand`,
`ccx-contact`, …), `ccx-io`, `ccx-regression`, `../src`, `../test`, `../doc`,
the workspace manifest, or `ccx-solver/src/expand_integration.rs`.

This wave finishes the node-to-surface and face-to-face explicit contact
targets, the damage decks, `shell3`, and the static cyclic-symmetry decks.
The cyclic **modal** (`segment*` with `*FREQUENCY`) and `rotor*`
(`*COMPLEX FREQUENCY`), `thread`/`metalforming`, and the sensitivity
`*FEASIBLE DIRECTION` remain open (section 6).

## 1. Deck results (release binary, sequential runs)

Command: `rust/target/release/ccx-rs test/<deck>.inp` followed by
`test/datcheck.pl` / `test/frdcheck.pl`.  Times are wall clock for that single
deck, measured on this machine; ±0.02 s noise on the small decks.

| deck | before (SOLVER31) | now | time |
|---|---|---|---:|
| `shell3` | DAT 16.52 %, FRD 59.92 % | **PASS dat + frd** | 0.00 s |
| `contact12` | DAT/FRD deviations (~1.3e-4 / 3.9e-2) | **PASS dat + frd** | 0.05 s |
| `contact15` | explicit massless mismatch | **PASS dat + frd** | 0.05 s |
| `contact15lin` | — | **PASS dat + frd** | 0.01 s |
| `contact16` | DAT 0.709 % | **PASS dat + frd** | 0.05 s |
| `contact17` | DAT 0.709 % | **PASS dat** (no FRD reference) | 0.05 s |
| `contact18` | FRD 3.6 % on `FORC`; DAT energies missing | **PASS dat + frd** | 0.02 s |
| `contact19` | FRD 0.709 % | **PASS dat + frd** | 0.05 s |
| `damage1` | all `DUCT` = 0 | **PASS dat + frd** | 1.60 s |
| `damage2` | all `DUCT` = 0 | **PASS dat** (no FRD reference) | 1.58 s |
| `segment1` | centrifugal body load mismatch | **PASS dat** | 0.01 s |
| `segment2` | centrifugal body load mismatch | **PASS dat** | 0.00 s |
| `segmentf` | centrifugal body load mismatch | **PASS dat** | 0.00 s |
| `segmentm` | centrifugal body load mismatch | **PASS dat** | 0.00 s |

Regression spot checks on the same binary: `contact5` and `contact13` still
pass; `contactenergy` runs without a solver error but keeps its pre-existing
DAT deviation at line 18 (−2.90e-5 vs −2.30e-4); `contact2` improves from
~13 s to **5.68 s** but keeps its pre-existing DAT deviation at line 1323
(6.7e-6 vs −6.9e-2); `contact11` still stops on its pre-existing
`B32R` surface-face limitation.  None of these are regressions from this wave.

## 2. Explicit face-to-face contact — `contact12`

New `rust/crates/ccx-solver/src/source_face.rs` reproduces the source spring
generation instead of re-using the generic face integrator:

* `slavintpoints.f` clipping: 8-node master split into four corner triangles
  plus the centre quad, slave polygon projected on the slave mean-normal plane
  and clipped with the source Sutherland–Hodgman loop order `(v_last, v_first)`;
* `attachline`/`attach_2d` arithmetic and the seven-point triangle rule, so the
  56 candidate points and their source weights match the reference exactly;
* the source active criterion at generation (explicit dynamics keeps only
  negative clearance), including rejection of the coincident-face centroid
  rounding cases, giving the same 40 active springs as the source in the first
  increment;
* persistent `smscale`: recomputed only when the number of generated springs
  increases, per-spring `xk · (raw/dtset)²` selective scaling otherwise;
* `springforc_n2f`-style force assembly with the slave/master shape weights.

`contact12` DAT/FRD now match at the reference tolerance.  The runtime is
0.05 s release.

## 3. Node-to-surface contact — `contact18`

`contact.rs` now applies the source laws on top of the `ccx-contact` block:

* arctan smoothing `0.5 + atan(gap/eps)/pi`, `eps = tension·pi/K`, in both the
  implicit and the explicit node-to-surface law;
* Coulomb friction even when the smoothed normal pressure is negligible, with
  the source radial-return update of `xstate(1:3)`;
* slave spring areas refreshed from the **previous converged** configuration at
  increment start (`gencontelem_n2f.f` uses `vold`), not from the predictor;
* contact state snapshot/restore so the predictor sees start-of-increment
  `xstateini`;
* explicit contact scaling uses the already refreshed
  `pair.options.normal_penalty` (the earlier code scaled the area a second
  time, which gave the wrong stable increment and the 3.6 % `FORC` error).

DAT output adds `ELSE`, `ELKE`, `ENER` and `CELS`; contact FRD nodes are
written in the source descending order (14,13,10,9) and the contact stresses use
the area-scaled pressure with the source shear sign.  `contact18` is now exact.

## 4. Damage and shell

* `damage1/2`: Simo plastic consistent tangent (`1 + 2·g[0..2]` diagonal),
  source-faithful `IpState.failed` deactivation, CLI filtering of failed
  elements/nodes and `PE`/`DAM` extrapolation.  `damage1` passes DAT **and**
  FRD; `damage2` passes DAT (the reference has no FRD).
* `shell3`: composite shell pressure mapping normalized to the outer/first
  layer, full-thickness `C3D20R` layer bricks kept, `ccx-expand` raw
  last-layer `S2` sign flip compensated.  Both DAT and FRD pass.

## 5. Cyclic statics and centrifugal body loads

`elements.rs` integrates the centrifugal load at the solid Gauss points
(`e_c3d.f` lines 1261-1301) instead of projecting the nodal acceleration
through the consistent mass.  On the rounded cyclic meshes this fixed the
static cyclic decks `segment1`, `segment2`, `segmentf`, `segmentm`.

## 6. Remaining failures

### 6.1 Cyclic modal decks (`segment`, `segmentface`, `segmentbeam`, …)

The real rotation-by-diameter constraints are geometrically inconsistent at
the seam for a selected nodal diameter, so the reduced model is far too stiff:

| deck | reference first eigenvalue | ours |
|---|---:|---:|
| `segment` (NMIN=NMAX=2) | 0.6695522e12 | 5.199185e14 |
| `segmentface` | 0.2797486e03 | 4.857099e14 |
| `segmentbeam` | — | 4.851759e14 |
| `segmentmass` | — | 3.129793e14 |

`segmenttet`/`segmenttetsms` additionally fail pairing (276 dependent nodes
unmatched) because the tet-side seam coordinate tolerance is not handled.
Fixing these needs the complex phase `u_R = exp(i·2π·d/N)·R·u_L` (doubled real
cos/sin system or complex eigensolver) and a tet-aware pairing tolerance.  The
static cyclic decks that do not build the diameter constraint
(`segment1/2/f/m`) pass.

`segmentlintemp`, `segmentsmooth*`, `segmentunsmooth` are static but still
deviate in FRD (e.g. `segmentsmooth` 481.50 vs 588.73, `segmentsmooth2`
8.26e-4 vs 8.78e-4); `segmenttemp` still exceeds the 90 s harness timeout.
These are the next cyclic-statics items.

### 6.2 `rotor` / `rotor2` / `rotor3` (`*COMPLEX FREQUENCY`, Coriolis)

`rotor` runs but omits the step-1 `*EL PRINT,TOTALS=ONLY` `EVOL`/`EMAS`
mass-property blocks (`total mass moment of inertia` etc.), so the first
comparison is already the line-shifted frequency table; the complex modes
themselves are still the real fallback.  `rotor2` stops on a singular tangent
in the preloaded static step.  `rotor3` produces `-1.74e14` where the
reference has `-4.72e-2`.  `ccx_dynamics::rotating_frame` /
`complex_eigen` exist but are not wired into `frequency.rs`; this needs the
gyroscopic pencil, the modal reduction, and the mass-property DAT blocks.

### 6.3 `thread` / `metalforming`

Both decks are implicit static + contact and previously exceeded 300 s.  The
main cost was diagnosed as the dense Newton factorisation of a ~4800-dof
frictional contact system (`thread`: 4784 unknowns, O(n³) per iteration).  The
contact branch now switches to the sparse direct Newton above 4000 unknowns
(`nonlinear.rs`), which reduces one iteration from tens of seconds to
~0.06 s.  The deck then exposes the real blocker: the bolt pre-tension /
contact Newton stalls at a residual of 5.16 (reference 3996) and displacement
drift without convergence, so it still exceeds the 1200 s target on cutbacks.
`metalforming` (node-to-surface + plasticity, 2032 nodes / 848 elements) was
already on the sparse path and still times out; both need a source-faithful
pre-tension/contact convergence treatment rather than more speed.

### 6.4 Sensitivity

`opt1`/`opt3` run but their DAT design-response blocks are zero
(`1.819641e0` vs `0.0`, `1.173452e0` vs `0.0`) and the FRD sensitivity fields
deviate; `opt1dp` stops on the `HY` material (`no *ELASTIC`).
`*FEASIBLE DIRECTION` / `DFDNFIL` are still unimplemented.

## 7. Tests and quality

* `cargo test -p ccx-solver -p ccx-cli`: **all green**
  (28 CLI golden, 96 solver lib, 13 API, 5 tie/coupling, 10 elements,
  16 expansion, 58 fluid, 4 procedures, 15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: **no warnings from
  these crates**; only the nine pre-existing workspace-manifest
  unused-dependency warnings.
* `rustfmt --edition 2024` applied to every touched file.
* Temporary `CCX_*` debug hooks from the contact investigation were removed;
  the remaining environment switches are the pre-existing
  `CCX_NO_*`/`CCX_FREEZE_*` developer toggles.

## 8. Files changed in this wave

* `crates/ccx-solver/src/source_face.rs` (new) — source clipped f2f springs and
  selective scaling.
* `crates/ccx-solver/src/contact.rs` — node-to-surface smoothing/friction/area
  refresh/state, source-face runtime, contact output scaling/order.
* `crates/ccx-solver/src/dynamic.rs` — explicit generalized-α, lumped mass,
  converged-area refresh, source-face preparation, contact `FORC`/energy output.
* `crates/ccx-solver/src/nonlinear.rs` — damage/material fixes, source explicit
  element energies, sparse Newton for large frictional contact.
* `crates/ccx-solver/src/elements.rs` — Gauss-point centrifugal solid load.
* `crates/ccx-solver/src/lib.rs` — failed-state snapshot, energy output helper,
  shell-expansion cleanups.
* `crates/ccx-cli/src/main.rs` — failed-element FRD filtering, DAT energy and
  `CELS` blocks, contact output order/scaling, `ELSE`/`ELKE`.
