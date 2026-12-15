# Contact backlog 12 — explicit friction analysis, N2F tributary area, exact gap conductance

Owner: `rust/crates/ccx-contact`; one minimal call-site/solver fix in
`ccx-solver/src/contact.rs` (`mean_slave_area`, reported below). No edits to
`dynamic.rs`, `nonlinear.rs`, `loads.rs`, `../src`, `../test`, `../doc` or the
workspace manifest. The concurrent solver agent added the NLGEOM follower
pressure load (`loads::assemble_loads_at_displaced`, `dynamic.rs` at 22:02)
while this wave was running; that is recorded in section 1 because it is the
actual remaining term of `contact16/17/19`.

## 1. Explicit tangential friction — `contact16/17/19`

### Source rule

* `frictions.f` lines 86–100 default the stick slope `elcon(7)=E/2` only for
  `mortar >= 0 && mortar <= 1` (penalty/F2F formulations). For
  `TYPE=MASSLESS` (`mortar == -1`) no stick-slope penalty spring is created.
* `gencontelem_n2f.f` builds only the kinematics matrix `W_b` for
  `mortar == -1`; `springforc_n2f.f` / `springstiff_n2f.f` (including the
  `xk = elcon(7)*springarea(1)` stick spring) are not used in the massless
  path.
* The massless tangential law is the Coulomb cone of `inclusion.f` lines
  84–115: normal projected to `R+`, tangential pair clipped to
  `|t| <= fric(i)*lambda_n`. `ccx_contact::massless_multipliers` already
  implements this exactly (`next_n.max(0)`, radial return to `mu*next_n`).
  `contact16/17/19` are in the **stick** branch (`2 N` lateral load <
  `mu*N = 0.2*25 N`), so the tangential multiplier is the equality
  constrained reaction; the friction coefficient only selects the cone.

A new regression test `massless_proximal_stick_keeps_the_tangential_inclusion_equality`
(`tests/massless.rs`, 6 massless tests now) checks that inside the cone all
three local components satisfy `G lambda + c = 0` without clipping and that
the tangential force stays below `mu lambda_n`.

### Measured residual before the concurrent follower-load fix

With the tree before 22:02, all normal/frictionless results matched:

| deck | DAT | FRD |
|---|---:|---:|
| `contact15` (no friction) | **PASS** | **PASS** |
| `contact16` | `0.709226 %` (line 612, inc 87) | `11.221723 %` (near-zero `ENER`, line 1055) |
| `contact17` | `0.709226 %` | line count `1403/1403` |
| `contact19` | DAT empty (`0/0`) | `0.709298 %` |

`CCX_MS_TIGHT=1` changed the `contact16` DAT error only from `0.709226 %` to
`0.636200 %`: the iterative tolerance band contributes ~0.07 %, not the main
term.

### Cause of the remaining term: NLGEOM follower pressure

`e_c3d.f` evaluates the distributed pressure load on the deformed geometry
when `iperturb(1)==1` or `iperturb(2)==1` (`NLGEOM`):

* lines 1338–1410: `xl2 = co + vold` for the loaded face;
* lines 1680–1810: the pressure vector uses the current face deformation
  gradient/Jacobian (`xkl`, `xsj2`), i.e. a follower normal and current area.

Before 22:02, `ccx-solver/src/loads.rs::assemble_loads_at` used the reference
geometry and fixed normal, and `dynamic.rs` precomputed the external vector
once per time schedule. Measuring the top cube face rotation on `contact16`
from a full-node run gives, for example, `theta = 1.57e-4` at inc 87; the
follower lateral component is `p A theta = 100 * 0.25 * 1.57e-4 = 3.9e-3 N`
against an applied lateral load of `0.87 N` (~0.45 %), the same order as the
0.709 % `vx` residual. `contact15` has no rotation (symmetric vertical load),
which is why it was always exact.

The concurrent solver agent added `loads::assemble_loads_at_displaced` and
the `follower_pressure` path in `dynamic.rs` during this wave. After the
current rebuild:

| deck | after |
|---|---:|
| `contact16` | **PASS** DAT and FRD (`max` relative `vx` error 7.9e-7; inc 87 `vx=0.0001364728` identical to reference) |
| `contact17` | **PASS** DAT (`1403/1403`), no FRD deviation |
| `contact19` | **PASS** FRD (`1837/1837`, `0/0` DAT) |

No further `ccx-contact` friction change is needed; `contact16/17/19` pass
with the normal `inclusion.f` law.

## 2. Active set and initial contact — `contact18` / `contact12`

### `contact18`: node-to-face tributary area bug (fixed)

`ccx-solver/src/contact.rs::mean_slave_area` summed **every element face
adjacent to a slave node**. On a single-face slave `*SURFACE` a corner
belongs to three cube faces, so each node received `3 * A_face/4` instead of
`A_face/4`: the N2F penalty was three times too stiff. That produced the
static displacement/stress discrepancy in `contact18`'s first step (it was
not an active-set problem; `gap >= 0` activation and the static contact
state were correct).

Fixed following `tiefaccont.f` lines 469–499 / `gencontelem_n2f.f` lines
380–420:

* only the faces listed in the slave `*SURFACE` contribute;
* per-node face weights are exactly `xnoels`: `1/3` (tri3), `1/4` (quad4),
  `1/999` corners / `332/999` midside (tri6), `1/100` corners / `24/100`
  midside (quad8);
* `TYPE=NODE` surfaces without faces keep the adjacent-face fallback;
* the pair still uses the mean nodal area because `ContactOptions` has one
  `normal_penalty` per pair.

Static step (`step 1`, FRD `DISP`/`STRESS`) before → after vs reference:

| quantity | before | after | reference |
|---|---:|---:|---:|
| node 9 `uy` | `2.32523e-5` | **`2.51836e-5`** | `2.51832e-5` |
| node 9 `uz` | `-3.33333e-6` | **`-1.00000e-5`** | `-1.00064e-5` |
| node 11 `uz` | `-8.82240e-5` | **`-9.60623e-5`** | `-9.60685e-5` |

Static displacements now agree within ~0.006 % (from 2–8 %); the static
`STRESS` block is likewise within the reference tolerance (element 2
energies/stresses follow the corrected contact pressure distribution). A new solver
unit test `facial_node_to_surface_uses_only_the_listed_slave_faces` asserts
`SSLAV` area `0.25` vs fallback `SNODE` area `0.75` on the two-cube fixture.

Remaining `contact18` failure is **not** contact geometry/active set:

* DAT is `69` vs `42` lines: the output writer emits the `ENER` density
  blocks but not the reference `*EL PRINT ELSE`/`ELKE`
  (`internal energy (element, energy)`, `kinetic energy (elem, energy)`) and
  `*CONTACT PRINT CELS` (`contact spring energy`) blocks — `ccx-io` output
  work.
* FRD static step matches; the dynamic step differs (`FORC` block line 236,
  106.8 %) because the explicit N2F step-size/active-set path runs ~2002
  increments (`dt ≈ 1e-9`) instead of the reference 296 increments
  (`dt ≈ 6.76e-9`); this is the explicit `contact_stable_increment`/N2F
  scaling path in `dynamic.rs`, not the contact law.

### `contact12`: selective spring scaling and final increment (reported hook)

`contact12` is still `703/710` DAT and `663/669` FRD (351.2 % / 1982.9 %;
first deviation inc 5 near a zero crossing). Two source behaviours are
missing outside `ccx-contact`:

1. **Automatic reduction of contact spring constants** (declared in the deck
   header). `calcstabletimeinccont.f`:
   * N2F `springfac = 1`, F2F `springfac = 0.1`;
   * `smscale(nelem) = springfac * critom * sqrt(m_m*m_s / ((m_m+m_s) K A))`;
   * if `dtcont < dtset/0.80`: `dtset /= 0.80`,
     `smscale = (smscale/dtset)^2`, `dtset *= 0.80`;
   * `springforc_f2f.f` lines 191–196 and 274–279 multiply both the normal
     stiffness and the stick slope by `smscale` when
     `mscalmethod == 2 || 3` (`springstiff_f2f.f` gets the same via `kscale`).
   The current explicit driver uses `contact_stable_increment` only to choose
   `dt` and never scales the contact springs, so the `1e-8` user minimum is
   met with a much stiffer contact than the reference.
2. **Final schedule increment**: the reference has increments 100 and 101,
   both printed at `t=1.0e-5` (the second is the tiny final rounding
   increment), i.e. the 7 extra DAT/FRD lines. `uniform_times` drops the
   zero/tiny final increment.

No active-set defect was found in `ccx-contact` here; the face-contact
active set (`gap >= 0` / `clear <= 0`, deformed pairing per increment)
matches `gencontelem_f2f.f`. The remaining changes belong to the explicit
solver (`dynamic.rs` / spring scaling) and are reported as the exact hook.

## 3. Exact `*GAP CONDUCTANCE` table (`plmix` / `ident2`)

`ccx-contact` cannot depend on `ccx-thermal` without touching the workspace
manifest, so the exact algorithm of `ccx-thermal/src/gap.rs`
(`GapConductanceTable::evaluate`, itself ported from
`materialdata_sp.f`/`plcopy.f`/`plmix.f`/`ident`/`ident2`) is now ported into
`ccx-contact/src/thermal.rs`:

* `gap_temperature_sets`: consecutive equal-temperature grouping (as
  `gapconductances.f`; a temperature change starts a new set), sorted by
  temperature, each pressure curve sorted by pressure;
* `curve_at_pressure`: piecewise linear `ident` with endpoint clamping;
* `merge_gap_curves`: `plmix` merge on the **intersection** of the two
  pressure domains with the union of both abscissae, linear blend with
  `ratio = (T - T0)/(T1 - T0)`, disjoint domains reported as an error;
* `try_interpolate_gap_conductance` (`Result<Option<f64>, &'static str>`):
  exposes non-finite table/input/result, negative conductance and disjoint
  pressure domains;
* `interpolate_gap_conductance` keeps the existing `Option<f64>` API and now
  uses the exact algorithm (`None` for empty or invalid/disjoint).

`ThermalContactOptions::table` docs updated to describe `plmix`/`ident2`.
New tests in `tests/thermal.rs`:

* `gap_conductance_table_merges_pressure_grids_like_plmix` — the exact
  `ccx-thermal` distinct-grid case (`[0,100]` vs `[50,150]`, intersection
  clamping, `ratio=0` at table temperatures);
* `gap_conductance_table_disjoint_pressure_domains` — single-temperature
  evaluation works, blending returns `None` / `Err`;
* `gap_conductance_table_sorts_pressure_within_each_temperature_set` —
  out-of-order pressure rows, temperature blend, endpoint clamping,
  non-finite rejection.

Existing `thermal_contact_uses_the_table_at_the_point_pressure` (the
`contact7/8/9` single-row `1.` table pattern plus pressure/temperature
dependence) remains green.

Deck status for the `*GAP CONDUCTANCE` decks is still solver-side: the
regression classifier marks `contact7`, `contact8`, `contact9` unsupported
(`contact heat transfer (*GAP CONDUCTANCE)`); `contact7` produces `25/223`
DAT lines (heat contact interface is not assembled in the heat driver),
`contact8/9` fail with `unsupported procedure CoupledTemperatureDisplacement`.
The crate-level table/element APIs are covered by the tests above.

## 4. Validation and regression

`cargo test -p ccx-contact`: **92 passed, 0 failed**
(15 lib + 22 `contact` + 31 `face_contact` + 7 `large_sliding` +
6 `massless` + 11 `thermal`).

`cargo clippy --all-targets -p ccx-contact`: clean (only the workspace
manifest's pre-existing unused-dependency warnings).

`cargo test -p ccx-cli`: **28 golden passed**, all CLI tests green.

`cargo test -p ccx-solver --test api`: 13 passed. `cargo build -p ccx-cli`:
green. `cargo test -p ccx-solver --lib` is currently blocked by a foreign
compile error in `dynamic.rs` (test helper `explicit_history` call at
line ~1858 passes 13 arguments to a 15-argument function after the
concurrent follower-load change; not edited here). The new contact solver
unit test compiles with the library; it will run once that foreign test
helper is updated.

Deck regression with the current binary:

| deck | before | now |
|---|---|---|
| `contact3`, `contact4`, `contact5`, `contact6`, `contact15`, `contact15lin`, `contact4_mortar` | pass | **pass** |
| `contact16`, `contact17`, `contact19` | fail (0.709 % / 11.22 % FRD) | **pass** (follower pressure fix from concurrent solver update; exact `vx`) |
| `contact18` | FAIL, 91/42 DAT, FRD 106.3 % | static step now matches (~0.006 %); **69/42 DAT**, FRD dynamic step still 106.8 % (`ccx-io` ELSE/ELKE/CELS + explicit step size) |
| `contact12` | fail 703/710, 351 % / 1983 % | unchanged (spring scaling / final increment hook) |
| `punch1`, `punch2` | 19.92 % | unchanged |
| `contact7/8/9` | unsupported | unsupported (solver heat contact interface) |

No tolerance was relaxed; no changes to `../src`, `../test`, `../doc` or the
manifest.
