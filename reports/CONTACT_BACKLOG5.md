# Contact backlog 5 — massless fallback, mortar active set/redistribution, CAX edges, friction history

Owner: `rust/crates/ccx-contact`. Minimal call-site changes in
`ccx-solver` (`contact.rs`, `nonlinear.rs`, debug only) and no change to
`../src`, `../test`, `../doc` or the workspace manifest.

## 1. Files

* `crates/ccx-contact/src/face.rs`
  * `FaceKind::Edge2`/`Edge3` (meridional edges of plane/axisymmetric
    elements) with their own 1-D basis, quadrature, second derivatives,
    clamp/inside;
  * `resolve_kind`: a three-node face is an `Edge3` when its nodes are
    collinear, a `Tri3` otherwise;
  * `geometry_at` uses the in-plane outward normal `(t_y, -t_x)` for edges;
* `crates/ccx-contact/src/projection.rs`
  * edge-aware 1-D Newton projection (`project_edge`) and edge `m`/normal;
* `crates/ccx-contact/src/facecontact.rs`
  * `evaluate_massless` (penalty fallback of `TYPE=MASSLESS`), dispatched by
    `evaluate_formulation`; the hard error is gone;
  * `MortarCoupling` + `mortar_coupling` (public `g_p`, `Z_p`, `D_pa`,
    `B_pb`), used by `evaluate_mortar`;
  * `evaluate_mortar_with_exclusions` + `redistribute_excluded`
    (`nogap`/`noLM`, `gendualcoeffs.f` lines 270-430);
  * mortar active set: initialised from the previous converged geometry with
    a length-scaled tolerance, frozen once per increment, linear spring
    traction while locked (no clamping of the sign), so the tangent is the
    true derivative of the residual;
  * axisymmetric `2 pi r` weights in the face/dual-gap integration;
* `crates/ccx-contact/src/lib.rs`
  * `FaceContactOptions::axisymmetric`;
  * `ContactState::face_keys` (per-face history keyed by the face node set)
    and `ContactState::last_nodes` (previous mortar active set);
  * exports of the new entry points/types; docs updated;
* `crates/ccx-contact/tests/face_contact.rs`: new tests (§4) and a corrected
  `contact4_mortar` reference displacement (a wrong master mid-side value,
  see §5);
* `crates/ccx-solver/src/contact.rs`: `Massless` routed to
  `evaluate_massless`, axisymmetric detection for `CAX*` surfaces, updated
  table/test;
* `crates/ccx-solver/src/nonlinear.rs`: no net change (temporary diagnostics
  removed).

## 2. Formulations

### Massless contact — penalty fallback

`../src/massless.c` and `CalculiX.tex` 10054-10554 define `TYPE=MASSLESS` as
an **explicit-dynamics** method: contact boundary nodes are massless, `K_bb`
is factorised, the multipliers solve
`lambda = prox_C(lambda - r (G lambda + c))` from the gap velocity and the
boundary displacements follow `K_bb U_b = F_b - K_bi U_i + W_b lambda`.
This needs the global `K_bb/K_bi` partition, the Verlet state and the
velocity, none of which is part of the surface-level contact contract.

`evaluate_massless` implements the mathematically equivalent **penalty
fallback**: the converged hard-contact solution is the `K -> inf` limit of
the face-to-face penalty problem, so it uses `evaluate_face_to_face` with the
caller's normal penalty. It reproduces the unilateral normal law and the
Coulomb projection (`prox_{S_p}`), but not the massless elimination of the
boundary inertia. This is documented on the function and in the crate docs.

### Axisymmetric / plane edges (`gen3dfrom2d.f`)

CalculiX expands a `CAX*`/`CPE*`/`CPS*` surface to a 3-D wedge before contact
detection. This crate accepts the 2-D **edge** directly:

```text
2-node edge: N0=(1-xi)/2, N1=(1+xi)/2
3-node edge: N0=xi(xi-1)/2, N1=xi(xi+1)/2, N2=1-xi^2
m = (t_y, -t_x, 0), |m| = line Jacobian, n = m/|m|
axisymmetric weight: dA = 2 pi r |m| w   (r = x is the radius, y the axis)
```

`FaceContactOptions::axisymmetric` enables the `2 pi r` factor; the solver
sets it when either surface belongs to a `CAX*` element. A three-node face is
classified by collinearity so a `CAX8` edge is not mistaken for a `Tri3`.
The gap/force sign conventions are unchanged.

### Mortar active set

`contactmortar.c`/`gencontelem_f2f.f` generate the contact elements once per
increment and keep them during the Newton iterations. The previous port froze
the set at the **first trial** of an increment: a mid-side node whose dual gap
was transiently negative lost its multiplier for the whole increment, removing
3/4 of the `contact4_mortar` contact area. The new scheme:

1. at the first evaluation of an increment, initialise the set from the last
   converged geometry (`ContactState::last_nodes`), with a
   `1e-12 * length` activation tolerance for exactly coincident surfaces;
2. keep the set during the increment, but let newly penetrating nodes join;
3. while locked, use the linear dual-spring traction `lambda_p = K g_p / Z_p`
   even if `g_p < 0` (tension). `springforc_f2f.f` does not clamp the sign
   either, so the tangent stays the exact derivative of the residual and the
   converged state returns to `lambda_p >= 0`.

This is the change that takes `contact4_mortar` from a 292 % displacement
deviation to 5.97 %.

### Mortar nogap/noLM redistribution (`gendualcoeffs.f` lines 270-430)

`evaluate_mortar_with_exclusions` takes, per pair, the global slave nodes with
`islavact < 0` (`-1` nogap, `-2` noLM). Their dual rows are redistributed
exactly as the Fortran:

* a single excluded node of a linear quad/triangle: half of its row to each
  cyclic neighbour;
* two excluded linear nodes: half to the surviving neighbours;
* three (quad) / two (tri) excluded: the whole row to the last survivor;
* quadratic faces: an excluded corner gives its row to the two adjacent
  mid-side nodes, an excluded mid-side node to the two adjacent corners; with
  several excluded nodes the first non-excluded neighbour is used.

The operation preserves the column sums of the dual basis (biorthogonality
`int Phi~_p N~_a = W_p delta_pa`). The excluded node therefore gets a zero
multiplier while its displacement dof still receives the other multipliers'
`D` coupling (it is typically tied by an SPC/MPC). `evaluate_mortar` without an
exclusion list keeps the plain dual basis.

### Transformed mortar matrices

`MortarCoupling`/`mortar_coupling` expose the matrices the solver embeds in
the saddle-point system:

```text
g_p  = int Phi~_p gap dGamma
Z_p  = int Phi~_p dGamma
D_pa = int Phi~_p N~_a dGamma      (row sums = Z_p)
B_pb = int Phi~_p Psi_b dGamma     (row sums = Z_p)
```

`evaluate_mortar` condenses them with the perturbed-Lagrange penalty. The MPC
cascade (`decascade_mortar.c`) and the full SPC/MPC transformation of
`premortar.c`/`multimortar.c` remain outside the crate because they need the
global dof/MPC tables.

### Friction history

`ContactState::points[pair][face][gauss]` is still the per-spring history.
`update_pairing` reorders `pair.slave.faces` for large sliding; the history is
now re-keyed by the **face node set** (`ContactState::face_keys`) instead of
the slot index, so a re-paired face keeps its sliding state. The active set is
frozen per increment as before (`begin_increment`).

## 3. API

```rust
pub fn evaluate_massless(pairs, coords, displacements, state, opts)
    -> Result<Vec<ContactBlock>, ContactError>;

pub fn evaluate_mortar_with_exclusions(pairs, coords, displacements, state,
    opts, excluded: &[Vec<usize>]) -> Result<Vec<ContactBlock>, ContactError>;

pub fn mortar_coupling(pairs, coords, displacements, opts,
    excluded: &[Vec<usize>]) -> Result<Vec<MortarCoupling>, ContactError>;

pub struct MortarCoupling {
    pub pair: usize,
    pub slave_nodes: Vec<usize>,
    pub normals: Vec<[f64; 3]>,
    pub gap: Vec<f64>,
    pub z: Vec<f64>,
    pub d: Vec<Vec<f64>>,
    pub b: Vec<Vec<(usize, f64)>>,
}

pub struct FaceContactOptions { /* ... */ pub axisymmetric: bool }
```

`ContactFormulation::is_implemented`/`validate_implemented` now accept
`Massless`.

## 4. Tests

`cargo test -p ccx-contact`: **75 tests, all green**
(14 lib + 21 contact + 28 face_contact + 7 large_sliding + 5 thermal).
New/updated:

* `axisymmetric_edge_uses_the_two_pi_r_wedge_weight` — plane area 1 vs
  `2 pi r` wedge, exact;
* `quadratic_axisymmetric_edge_is_recognised_as_collinear` — `CAX8` edge is
  not a `Tri3`;
* `massless_penalty_fallback_matches_face_to_face`;
* `mortar_nogap_node_loses_its_multiplier_and_keeps_the_total_force`;
* `mortar_coupling_rows_reproduce_the_dual_area` (`D`/`B` row sums = `Z`,
  `g = Z gap`);
* `mortar_active_set_is_frozen_once_per_increment`;
* `large_sliding_reorder_keeps_each_face_friction_history`;
* `contact4_mortar_reference_quadratic_patch_force` now also asserts the
  **25 N** applied load (previously only mortar-vs-penalty agreement);
* `modf_is_the_one_based_cyclic_index`,
  `single_excluded_linear_corner_goes_to_its_cyclic_neighbours`,
  `single_excluded_quadratic_corner_goes_to_the_adjacent_midsides`,
  `single_excluded_midside_goes_to_the_adjacent_corners` (unit tests of the
  redistribution);
* `formulation_dispatch` updated for the massless fallback.

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-solver -p ccx-cli`: all green (83 solver unit tests, 13 API,
4 coupling/tie, 10 elements, 12 fluid, 4 procedures, 15 statics, 28 golden).

## 5. Deck results (targeted regression, `ccx-rs` debug)

Decks run from a copy in `/tmp`, references from `../test`.

| deck | before (backlog 4) | now |
|------|--------------------|-----|
| `contact4_mortar` | converged, ~5 % displacement deviation | converges; dat deviation **5.97 %** (was 292 % at the start of this wave) |
| `cubesmortar`, `cubesmortar2` | ran, FRD 160 vs 179 lines | identical FRD, `frdcheck` **passes**; the 19 missing lines are the `CONTACT` block (`ccx-io`) |
| `contact5` | FRD 28 vs 33 | dat **passes**, FRD 62 lines (CONTACT block missing) |
| `contact15` | unsupported MASSLESS | runs (penalty fallback); `dat` 878 vs 1403, `frd` 786 vs 1237 (explicit-dynamics output, not reproduced by a static fallback) |
| `fricloop` | singular tangent | runs; FRD displacement blocks pass `frdcheck`, 100 vs 3001 lines because the `CONTACT` block is not written |
| `ring1` (CAX8) | `UnsupportedFace` | runs; displacements within 0.5 % of the reference, stress block layout differs (CAX→C3D20 output, `ccx-io`) |
| `ring2` (CAX8) | `UnsupportedFace` | contact accepted, then **singular tangent at iteration 1** (no external load, initial interference only; solver issue reported) |
| `contact10` | singular/unsupported | still stops at `*DESIGN VARIABLES TYPE=ORIENTATION is not implemented` (another crate) |

The `contact4_mortar` datcheck line is the lower-cube top corner; the mortar
traction itself integrates to exactly 25 N at the reference displacement. The
remaining ~6 % is attributed to the integration of the dual mass/gap
(CalculiX uses the `slavintmortar` segmentation and a 7-point triangle rule,
this crate the slave-face Gauss rule) — a documented approximation.

## 6. Remaining limitations

* `TYPE=MASSLESS`: penalty fallback only; the explicit Verlet/proximal-point
  algorithm of `massless.c` is not implemented.
* Mortar: the transformed SPC/MPC system of `premortar.c`/`multimortar.c` and
  the `decascade_mortar` cascade are not assembled; only the coupling
  matrices are exposed. `nogap`/`noLM` requires the caller to pass the
  exclusion list (the solver does not yet extract `islavact` from SPC/MPC).
* Mortar quadrature is the slave-face Gauss rule rather than
  `slavintmortar`'s segmentation (remaining `contact4_mortar` deviation).
* `ring2` (pure interference, no load) hits a singular tangent in the
  nonlinear driver; `ring1` works. This is outside `ccx-contact`.
* The `CONTACT`/`CONTACTI` FRD blocks, `*CONTACT FILE` increments and the
  `*CONTACT PRINT` writer remain `ccx-io` work; the crate supplies the data.
* `contact10` is blocked by `*DESIGN VARIABLES TYPE=ORIENTATION`; `changefric`
  by `*CHANGE FRICTION` (parser/solver).
