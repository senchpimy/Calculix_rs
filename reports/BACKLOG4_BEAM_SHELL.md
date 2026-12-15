# Backlog #4 — beam and shell formulations

Scope: `ccx-beam`, `ccx-shell`.  No other crate was modified; the workspace
manifest, `../src`, `../test` and `../doc` are untouched.  `ccx-expand` was
used as the reference truth (and not modified).

Read for this task: `rust/AGENT_GUIDE.md`, `rust/AUTONOMY.md`,
`rust/reports/TRIAGE3.md`, `TRIAGE2.md`, `TRIAGE.md`, `ccx-expand`
(`lib.rs`, `section.rs`), `../src/gen3dfrom1d.f`, `gen3dfrom2d.f`,
`knotmpc.f`, `beamsections.f`, `shellsections.f`, `printoutelem.f`, `frd.c`
and `../doc/CalculiX.tex`.

## 1. Files changed

| file | change |
|---|---|
| `crates/ccx-beam/src/lib.rs` | beam stress/strain rotated from the local `[n1,n2,t]` frame to global `[xx,yy,zz,xy,xz,yz]`; documentation of end releases and of the B32/B32R residual |
| `crates/ccx-beam/Cargo.toml` | dev-dependencies `ccx-expand`, `ccx-fem` (cross-check tests) |
| `crates/ccx-beam/tests/beam.rs` | 3 cross-check tests + `beamlin` global-frame test |
| `crates/ccx-shell/src/lib.rs` | first-order `σzz` recovery for layered (`COMPOSITE`) sections with a zero-resultant section average; documentation; private `RawShellPoint` alias |
| `crates/ccx-shell/Cargo.toml` | dev-dependency `ccx-expand` |
| `crates/ccx-shell/tests/shell.rs` | S8R/C3D20R section-point and membrane cross-checks; `shell3` composite layer + `σzz` assertions; homogeneous plane-stress `σzz` assertion |

No public signature changed.  The only API-visible behaviour change is that
`IntegrationPointResult::stress`/`strain` from a beam is now in the global
frame (it was the beam-local frame, which happened to coincide with global
only when the beam axis was global z).

## 2. Source justification

* **Global stress frame.**  `printoutelem.f`/`frd.c` write the six tensor
  components in the global system.  The equivalent-beam state lives in
  `[n1,n2,t]` (`gen3dnor.f`), so it must be rotated with the same `axes`
  used for `K_g = E K_l Eᵀ`.  Before this change `test/beamlin.inp` (beam
  along x) printed the axial stress in `szz` and the whole `.dat` stress
  block was ~100 % wrong.
* **Section kinematics.**  `gen3dfrom1d.f` fixes the expanded section to the
  parent rectangle/ellipse/pipe/box and `knotmpc.f` makes each cross-section
  rigid.  The beam column already transcribed `beamintscheme.f`; this wave
  verified the *physical* locations of the print points against the expanded
  solid (tests below).
* **`σzz` for shells.**  A flat shell is plane stress (`σzz = 0`), matching
  the expanded solid away from boundaries (`test/edgeload.dat.ref` prints
  `σzz ≈ 1e-4`).  For bonded layers of different stiffness the expanded
  `C3D20R` carries a non-zero interior `σzz` (`test/shell3.dat.ref`).  The
  recovery used is the 3D isotropic law with a section-compatible `εzz`,
  `σzz = ν_l(σxx+σyy) - <ν_l(σxx+σyy)>`, which enforces the free-surface
  condition `∫σzz dz = 0`.  It is deliberately **not** applied to a
  homogeneous section, where it would contradict `edgeload`.
* **Layer order.**  `shellsections.f` numbers layers in deck order and
  `gen3dfrom2d.f` places layer 1 at `SNEG`; the tests verify bottom→top order
  against `test/shell3.dat.ref`.
* **No end releases.**  `gen3dfrom1d.f` always bonds the expanded section to
  the knot; CalculiX has no beam end-release card (`hinge.inp` is a solver
  `*MPC`).  This belongs in `ccx-solver`, not in the element.

## 3. Quantified effect per deck

Comparison criteria are the unchanged `datcheck`/`frdcheck` semantics
(block maximum, 1e-3 relative).  "dat" = `.dat` blocks only, so the FRD
outputs that another agent was editing during this run do not distort the
comparison.  Before = the baseline run in this session; after = the final
binary of this session.

| deck | before dat dev / max rel | after dat dev / max rel | note |
|---|---|---|---|
| `beamlin` | 217 / **1.0037** | 217 / **0.1928** | axial stress moved from `szz` to global `sxx`; the remaining 19 % is the spurious 3D `sxy`=40.4 (ours 0) |
| `b31`, `b31nodthi` | 320 / 0.0358, 296 / 0.0415 | identical | beam along z (frame already aligned). Residual = C3D8I lateral `σxx,σyy` and the root-moment distribution |
| `rot1`, `rot2` | 8 / 0.0656, 8 / 0.0956 | identical | B32 bending stiffness vs C3D20 (inherent) |
| `simplebeam` | dat 0 | dat 0 | B32R `.dat` already within tolerance; the FRD `size`/`DISP`/`STRESS` fail is output/expanded-mesh work, not the element |
| `simplebeampipe1/2/4` | 185/0.249, 19/0.0118, 80/0.180 | identical | torsion shear itself is 0.4 %; the 18 % is the through-section shear flow and `sxx` of the expanded brick |
| `shell3` | 327 / 0.4414*, σ stress max 0.334 | 333 / 0.4414*, σ stress max **0.165** | `σzz` row 1 now −157.1 vs reference −146.0 (7.6 %); six free-interior rows become non-zero and are overestimated (see §5) |
| `shell6`, `shell6rot2` | FRD 10 / 0.0396, 30 / 0.0396 | identical | 0.1–4.0 % |
| `shell7`, `shell7rot`, `shell7rot2` | 16 / 0.0669, 32 / 0.0669, 48 / 0.0669 | identical | 0.4–6.7 % |
| `edgeload` | 17203 / 1.462 | 17203 / 1.462 | homogeneous `σzz` stays 0, so no regression |
| `rot4`, `beamptrans` | only `size` (226/178, 10/55) | identical | `.dat`/expanded-output block counts (`ccx-io`), not the element |

\* the 0.4414 is a reaction (`RF`) recovery difference, not a stress residual.

`beammpc` (2 dev, 0.12 %/3.5 %) and `beampic` (0.18 %) are not element
problems: `beammpc` is the solver knot/MPC geometric coupling, `beampic` is a
solid C3D20 deck.

## 4. Cross-check against `ccx-expand`

New tests (all passing):

* `b31_section_points_match_expanded_solid` — the 8 `gauss3d2` points of the
  C3D8I expansion and the 8 print points of `B31` coincide to `1e-12`.
* `b31_axial_stress_matches_expanded_solid` — with the exact uniaxial field
  `u = (-ν ε x, -ν ε y, ε z)` the C3D8I and the beam both give
  `σzz = Eε`, `σxx = σyy = 0` to `1e-6`.
* `s8r_section_points_match_expanded_solid` — the 8 `C3D20R` points and the
  8 `S8R` result points coincide to `1e-12`.
* `membrane_stress_matches_expanded_solid` — an exact plane-stress field with
  `εzz = -ν/(1-ν)(εxx+εyy)` gives the same `σxx, σyy, σxy` from the flat
  shell and the `C3D20R`, and `σzz ≈ 0` from both.

These establish that the *section geometry and plane-stress kinematics* are
exact; the residuals below are the genuinely 3-D modes.

### 4.1 Blocking finding: `ccx-expand` B32/B32R connectivity

`ccx-expand` cannot be used for the B32/B32R cross-check yet.  For
`test/simplebeam.inp` (one B32R, section 0.25×0.25, L=10) it emits the C3D20R
connectivity

```text
[0, 8, 9, 1, 3, 11, 10, 2, 8, 12, 9, 4, 11, 14, 10, 6, 7, 15, 13, 5]
```

with coordinates `index 0..7 = z 0,5,5,0, 0,5,5,0` and `8..15 = z 5,10,5,0,…`.
The eight brick corners are therefore *not* the eight physical corners (four
at z=0, four at z=10): two of them sit at mid-thickness z=5.  The C3D20R
volume comes out `7.2916667e-2` instead of `6.25e-2` (+16.7 %).

`../src/gen3dfrom1d.f` lines 80–122 define the quadratic-beam connectivity as
`kon(2)=nodeb(1,nope)` (section node 1 at the **third** axial station) and
`kon(3)=nodeb(2,nope)`; the generated list uses the *middle* station
(`nodeb(*,2)`) for corners 2 and 3.  Fix location: the B32 branch of the
connectivity builder in `crates/ccx-expand/src/lib.rs` (the group index used
for the second/third corner).  B31 (C3D8I) is correct and was used for the
tests above.  This bug also makes any B32/B32R deck that relies on
`ccx-expand` unusable and should be fixed before the integrator enables
`ccx-expand` in `ccx-solver`.

## 5. Remaining limitations and ownership

Inherent to a 6-dof equivalent element (only `ccx-expand` removes them):

* **Beam lateral stresses.**  The expanded C3D8/C3D20 prints non-zero
  `σxx, σyy` (e.g. `b31` point 1: `sxx=-6.28`, `syy=-3.62`; `simplebeam`
  `sxx` up to 809) and a through-section shear flow (`simplebeampipe1/4`,
  `beamlin sxy=40.4`).  A Timoshenko state has `σxx=σyy=0` and uniform
  `V/A`; matching them requires the solid stress field.
* **B32/B32R stiffness.**  The exact Timoshenko element gives
  `FL³/3EI + FL/(kGA)`; the expanded `C3D20(R)` is 5–11 % stiffer on the same
  mesh (`simplebeam`, `rot1`, `rot2`).  This is the eight-node section's
  independent in-plane deformation, not a shear/rotation interpolation bug;
  the print-point interpolation matches the solid exactly.
* **Shell `σzz`.**  The composite recovery has the right sign/order and is
  within 8 % at the constrained `shell3` points, but it overestimates the
  free-interior points (e.g. row 2: ours −71 vs reference −1.4) because the
  clamped-edge 3-D boundary layer cannot be detected from element kinematics.
  Homogeneous sections report 0 (correct for `edgeload`, wrong only in the
  unsupported `shell1` thermal/edge cases).
* **Shell6/7 stiffness.**  0.1–6.7 % remains.  The exact `C3D20R` has three
  nodes through the thickness and the knot expansion dof; the flat shell has
  a linear through-thickness field.  Using the reduced 2×2 in-plane rule was
  tried and rejected: it makes `shell6` worse (node 1 −1.2468e-3 vs the full
  rule −1.2524e-3 and the reference −1.2574e-3) and introduces an hourglass
  zero mode.  Closing this needs either a 7th internal thickness mode or
  `ccx-expand`.
* **`shell3` membrane/bending.**  Displacements are ~7.9 % too large and
  `σyy` is ~23 % low at the clamped section; both are the same
  quadratic-through-thickness/3-D edge effect.

Not element work:

* `beamptrans` (10 vs 55 lines), `rot4` (226 vs 178), `shell3` `size`
  (missing `RF` block) are `.dat`/FRD output layout in `ccx-io`.
* `boxprofile2`'s `STRESS` block expects `*EL FILE, SECTION FORCES`, and
  `simplebeampipe5` expects `ERROR`/section blocks; both are output-side.
* `beammpc` is the solver knot/MPC geometric coupling (`beammpc.f`).
* Beam end releases/hinges: CalculiX has none; implement as solver MPCs.

## 6. Validation

```text
cargo test -p ccx-beam -p ccx-shell      # OK
  ccx-beam:  2 unit + 29 integration tests
  ccx-shell: 3 unit + 28 integration tests
cargo clippy --all-targets -p ccx-beam -p ccx-shell   # no warnings from either crate
```

`cargo test -p ccx-solver -p ccx-cli` could not be completed: concurrent
agents were editing `ccx-solver`/`ccx-fluid`/`ccx-io` and the tree did not
compile at the time of writing (`ccx-solver/src/fluid.rs`: missing
`density`, `oil_flow`, `oil_material`, `chamber` fields in
`FluidMaterial`/`NetworkLaw`/`NetElement` initializers; earlier
`ccx-io`: missing `composite_shell_layers`/`layer_material_number`).  Those
files are outside this crate's ownership; the `ccx-rs` binary of this session
built before the breakage and was used for the deck table above.  No
call-site fix was needed in `ccx-solver`/`ccx-cli` for the new element
behaviour (the public signatures are unchanged).

## 7. Tests added

* `beamlin_axial_stress_is_global_sxx` — global-frame regression.
* `b31_section_points_match_expanded_solid`.
* `b31_axial_stress_matches_expanded_solid`.
* `s8r_section_points_match_expanded_solid`.
* `membrane_stress_matches_expanded_solid`.
* `shell3_reference_composite_first_stress` extended with the two layer
  fibres and the recovered `σzz` (documented 40 % tolerance).
* `bending_patch_constant_curvature` extended with the homogeneous
  plane-stress `σzz = 0` assertion.

---

# Retake (wave 4 follow-up): `C3D8IB` beam recovery and expanded cross-checks

## 8. Changes in this retake

| file | change |
|---|---|
| `crates/ccx-beam/src/lib.rs` | 2-node (`B31`/`B21`) result recovery now uses the **element-mean bending moment** (`ξ = 0`), matching the trilinear C3D8I (`C3D8IB`) print field; docs |
| `crates/ccx-beam/tests/beam.rs` | four section-scheme cross-checks against the expanded `C3D20`/`C3D20RB` (RECT/CIRC 2×5×5, PIPE 16, BOX 32, B32 27), a `B32`/`C3D20` uniaxial stress cross-check, and the updated `b31` reference expectation |
| `crates/ccx-beam/Cargo.toml` | dev-deps unchanged (`ccx-expand`, `ccx-fem`) |
| `crates/ccx-shell/*` | no source change this round; the `σzz`/layer cross-checks from the previous round remain |

### 8.1 Why the `B31` moment is constant

`../src/gen3dfrom1d.f` expands `B31` to a **trilinear** `C3D8I`: along the beam
axis the axial displacement is linear, so the printed axial/bending strain is
constant over the element (the "C3D8IB" label of `doc/CalculiX.tex` §38665).
`test/b31.dat.ref` confirms it: the two `gauss3d2` axial stations of element 1
print `szz = 2.099897e3` and `2.112450e3` (0.6 % apart), while the exact beam
moment would differ by 6 % across the element.  The previous recovery used the
linear moment, giving `2.170e3` / `2.042e3` (±3.3 %).  `station_two_node` now
evaluates the moment at `ξ = 0`; the reported point stays at the requested
station.  The quadratic `B32`/`C3D20` is unchanged (its axial interpolation is
quadratic, so the strain really is linear).

## 9. Before/after (`.dat` blocks, unchanged `datcheck` criteria)

| deck | before dat dev / max | after dat dev / max | note |
|---|---|---|---|
| `b31` | 400 / **4.80 %** | 320 / **1.36 %** | axial rows now match; residual = C3D8I incompatible-mode lateral `sxx/syy/sxy` |
| `b31nodthi` | 368 / **4.80 %** | 296 / **3.97 %** | elements 1–9 now ≈1.4 %; element 10 (`*NODAL THICKNESS`) is the remaining 3.97 % |
| `beamlin` | 214 / 19.28 % | 214 / 19.28 % | axial already correct; residual is the C3D20 spurious `sxy = 40.4` (ours 0) |
| `rot1` / `rot2` / `rot3` | 15.7 / 27.7 / 9.6 % | unchanged | **expanded** path: B32→C3D20 + knot rotation/load; not the equivalent element |
| `simplebeam` | dat 0 | dat 0 | element output within tolerance; FRD `size`/`STRESS` remain (`ccx-io`) |
| `simplebeampipe1` | 320 / 2.79 % | unchanged | worst is the free-end hoop `syy` (elem 10); 3-D end effect |
| `simplebeampipe4` | 80 / 17.98 % | unchanged | torsion of the **faceted** pipe: the C3D20RB prints `sxx=-syy`, `sxy` discretisation modes; an ideal beam has pure shear |
| `boxprofile` | 6 / 8.65 % (size/frequency) | unchanged | frequency/mass and FRD output |
| `shell3` | 333 / 0.4414* | unchanged | the 0.4414 is a reaction (`RF`) recovery difference; σ-stress max stayed 0.165 |
| `shell5` | 2 / 26.97 % (`size`) | unchanged | output line counts |
| `shell6` / `shell6rot2` | pass | pass | expanded path |
| `shell7` / `shell7rot2` | 0.61 % | unchanged | FRD nodal recovery (`ccx-expand`), not the element |
| `shell7rot` | 51.4 % | unchanged | **regression of the expanded path** (see §11) |
| `edgeload` | 17203 / 1.462 | unchanged | homogeneous `σzz = 0` unchanged |

\* reaction recovery difference (expansion sums the section nodes), `ccx-expand`/`ccx-io`.

## 10. Cross-checks added against `ccx-expand`

With the B32/B32R connectivity fix from `EXPAND_INTEGRATION.md` the beam
cross-checks now cover the quadratic paths:

* `b32_c3d20_scheme_matches_expanded_solid` — 27 `gauss3d3` points.
* `b32r_rect_scheme_matches_expanded_solid` — 50 `gauss3d13` (2×5×5) points.
* `b32r_pipe_scheme_matches_expanded_solid` — 16 `beamintscheme.f` annulus points.
* `b32r_box_scheme_matches_expanded_solid` — 32 `beamintscheme.f` wall points.

Each test expands the real section through `ccx-expand`, evaluates the
`C3D20` shape functions at the natural coordinates implied by
`ccx_beam::section_scheme`, and checks the physical point against the beam's
own line/section mapping to `1e-10`.  This is the exact verification that the
print scheme is complete and correctly ordered.

* `b32_axial_stress_matches_expanded_solid` — exact uniaxial field
  (`u=(-νεx,-νεy,εz)`): the C3D20 and the beam both give `σzz=Eε`,
  `σxx=σyy=0` at all 27 points (`1e-6`).
* The previous `b31` cross-checks (8 `gauss3d2` points; uniaxial stress) and
  the `S8R`/`C3D20R` section-point and membrane tests remain green.

## 11. Residuals that are *not* in these crates

* **`shell7rot`** (51 %): the applied global rotation `(θx,θy)` must be
  projected onto the shell tangent plane (`gen3dboun.f`).  The equivalent path
  does it (`ccx_shell::project_rotation`; `--no-expand` gives the expected
  ~6 %), but the expanded path builds constraints on the expanded model, where
  `ccx_shell::nodal_normals` finds no shell element, so the raw rotation is
  applied to the knot.  Fix belongs to `ccx-solver`/`ccx-expand`: build the
  source constraints (or apply `ccx_shell::project_rotation` with the source
  nodal normal) before mapping the knot BC.
* **`shellnor`** (1.78): `*NORMAL` has no reader in `ccx-input`/`ccx-model`
  (`grep NORMAL crates/ccx-input/src/parser.rs` is empty); `ccx-shell` already
  exposes `ShellContext::axis1` for it.
* **`shell3` FRD `STRESS`** (ours ≈0 vs −686), **`shell5`/`rot4`/`beamptrans`
  line counts**, **`simplebeam`/`simplebeampipe5` `STRESS`/`ERROR`**:
  `.dat`/FRD output and expanded recovery (`ccx-io`/`ccx-expand`).
* **`rot1`–`rot3`** (15–28 %): expanded `B32`→C3D20 with knot
  rotation/load mapping; the equivalent path was 6–10 %.  Solver/expand.
* **`b31nodthi` element 10**: `*NODAL THICKNESS` is not passed to
  `BeamSectionProps` by `ccx-solver::beam_props` (it reads the uniform
  `Section::Beam.thickness`), while the expanded solid uses the nodal values.
* **`boxprofile2`** expects `*EL FILE, SECTION FORCES`, still output-side.

## 12. Validation (retake)

```text
cargo test -p ccx-beam -p ccx-shell      # green
  ccx-beam: 2 unit + 34 integration
  ccx-shell: 3 unit + 28 integration
cargo clippy --all-targets -p ccx-beam -p ccx-shell   # no warnings from either crate
```

`cargo test -p ccx-solver -p ccx-cli` is also **green** in the final tree
(90 solver lib tests, 28 CLI golden tests, and the integration suites), and the
`ccx-rs` binary used for the deck table above is the final rebuild.  During the
session the tree was transiently unbuildable from concurrent edits in
`ccx-contact`/`ccx-io`; those cleared before the final validation.

---

# Retake 2: layer API, nodal-thickness API and the `beamlin` decision

## 13. Changes

| file | change |
|---|---|
| `crates/ccx-beam/src/lib.rs` | `BeamSectionProps::mean_of(start, end)` for `*NODAL THICKNESS`; documentation of the pure-bending zero-shear result and of the `beamlin` section-change effect |
| `crates/ccx-beam/tests/beam.rs` | `pure_bending_has_no_transverse_shear`; `mean_of` unit test |
| `crates/ccx-shell/src/lib.rs` | `points_per_layer(etype)` and `results_layers(...)`; layer bottom/top and `σzz` documentation |
| `crates/ccx-shell/tests/shell.rs` | `points_per_layer_and_layer_blocks`; `shell3` now also checks the layer split and the top-layer `σzz` |

No public signature changed.  The new API is additive.

### 13.1 Shell through-thickness / layer output

* Layers are documented and returned **bottom (`SNEG`, first card line) → top
  (`SPOS`, last line)**, matching `shellsections.f` + `gen3dfrom2d.f`.
* `points_per_layer` returns the block size of the flat result vector:
  `S8R 8` (2 ζ × 4), `S8 27` (3 × 9), `S6 14` (2 × 7), `S3 6`, `S4 8`.
  `results_layers` returns the same `IntegrationPointResult`s split into one
  block per layer.  This is the data a layer-aware writer needs to map each
  block to its own expanded brick (`gen3dfrom2d.f` creates one `C3D20R` per
  layer for a `COMPOSITE` `S8R`/`S6`).
* `σzz` is recovered per layer (`ν_l(σxx+σyy)` minus the thickness-weighted
  mean); the bottom-layer point 1 of `shell3` is `−157.1` vs `−146.0`
  reference (7.6 %) and the top layer point 13 is positive and within 40 %,
  as documented by the test.
* The `.frd` `STRESS` block of `shell3` is still ~0 because
  `ccx-io/src/extrapolate.rs` currently builds **one** least-squares patch
  from all 16 points to the 48 generated layer nodes.  The needed hook is to
  split the 16 points with `ccx_shell::points_per_layer` and map block `l` to
  the layer-`l` brick nodes (base + 3·l per source node).  Reactions are summed
  over the section nodes (`ccx-expand`) and still differ; both are outside
  this crate.

### 13.2 `beamlin`: should the element report `sxy`?

**No.**  Pure axial/bending has zero global shear in a Timoshenko state; the
new `pure_bending_has_no_transverse_shear` test locks that in.  The reference
`beamlin` lateral stresses are a **section-change effect**: element 1 (uniform
10×10) reaches `|syy| = 4.96` (2.4 % of the 209.69 block maximum) and
`|sxy| = 0.23`, while element 2 (10×10 → 5×5 junction) reaches
`|syy| = 40.43` (19.3 %).  The junction knot restrains lateral contraction in
the expanded C3D20; a six-dof element has no such mode.  The exact fix is to
re-evaluate the **B32** (`C3D20`) results from the expanded solid, exactly as
the solver already does for B32R.

### 13.3 `b31nodthi` nodal thickness

`BeamSectionProps::mean_of(&start, &end)` builds the element-midpoint section
of a linear thickness variation (same family only; `None` otherwise), which is
the section `gen3dfrom1d.f` uses at `ξ = 0`.  Tests cover RECT, PIPE, BOX,
`GENERAL` and rejected mixed families.

**Solver hook (not edited):** `ccx-solver/src/elements.rs::beam_props`
(`Section::Beam { nodal_thickness, .. }`) has `data.element` and the model;
when `nodal_thickness` is true it should build a `BeamSectionProps` from
`model.nodal_thickness_of(node)` at both element ends and pass
`BeamSectionProps::mean_of(&start, &end)` into the `BeamContext`.  Today it
returns the uniform data-line section, so the equivalent recovery of
`b31nodthi` element 10 uses 0.25×0.25 while the expanded solid uses the nodal
0.3/0.5 and 0.4/0.3.

## 14. Before/after (this round)

The element-level numbers are unchanged for decks whose path is settled:

| deck | before | after | note |
|---|---:|---:|---|
| `b31` | 4.80 % (start of wave) / 1.36 % (retake 1) | **1.36 %** | axial now matches; lateral C3D8I incompatible mode remains |
| `b31nodthi` | 3.97 % | 3.97 % | element 10 needs the solver hook in §13.3 |
| `beamlin` | 19.28 % | 19.28 % | decided: no beam `sxy`; hook in §13.2 |
| `rot1` / `rot2` | 15.7 / 27.7 % (`--no-expand`: 5.4 %) | unchanged | expanded knot rotation mapping; equivalent path is better |
| `rot3` | 9.6 % | unchanged | same |
| `shell3` DAT | σ-stress 0.165, 333 dev | unchanged | `σzz`/layers documented; FRD patch is in `ccx-io` |
| `shell6`, `shell6rot2` | pass | pass | expanded |
| `shell7`, `shell7rot2` | 0.61 % | unchanged | nodal recovery, `ccx-expand` |
| `shell7rot` | 51.4 % | unchanged | missing drilling projection in the expanded BC path |
| `simplebeampipe1/4`, `simplebeam` | see retake 1 | unchanged | 3-D end/torsion artifacts and FRD output |

## 15. Remaining cross-crate hooks (exact locations)

1. **B32 solid results** — `ccx-solver/src/expand_integration.rs`, in
   `recover_element_results`, the guard
   `if element.etype != ccx_model::ElementType::C3D20R { continue; }`
   should also accept `C3D20` (B32).  The generic C3D20 3×3×3 rule is already
   the 27-point print scheme, so no new beam rule is needed.  This closes
   `beamlin` (and any B32 stress deck) with the exact C3D20 field.
2. **Nodal beam thickness** — `ccx-solver/src/elements.rs::beam_props`, as in
   §13.3.
3. **Composite-shell FRD stress** — `ccx-io/src/extrapolate.rs`, composite
   branch: split with `ccx_shell::points_per_layer` and map per-layer bricks.
4. **`shellnor`** — `*NORMAL` is not parsed (`ccx-input`/`ccx-model`);
   `ccx-shell` already accepts the direction through `ShellContext::axis1`.
5. **`shell7rot`** — project the source rotation with
   `ccx_shell::project_rotation`/`nodal_normals` before generating the knot
   BC in the expanded path (`ccx-solver`/`ccx-expand`).

## 16. Validation (this round)

```text
cargo test -p ccx-beam -p ccx-shell      # green
  ccx-beam: 3 unit + 35 integration
  ccx-shell: 3 unit + 29 integration
cargo clippy --all-targets -p ccx-beam -p ccx-shell   # no warnings from these crates
cargo test -p ccx-solver                 # green (90 lib + all integration suites)
cargo test -p ccx-cli                    # 27/28 golden; see note
```

`ccx-cli`'s `golden_beampiso_plastic_nlgeom` fails with
`nonlinear iteration failed: singular tangent matrix at iteration 3` for
`beampiso`.  This is a solve failure in the concurrent nonlinear/expand work,
not a result-recovery difference: the beam result functions changed here are
only called after a converged step and do not touch stiffness or assembly.
The other 27 CLI golden tests pass.

During the session the root `Cargo.toml` briefly lacked `ccx-beam`/`ccx-shell`
in `[workspace.dependencies]`; it was restored by the concurrent integrator.
The final green run above is on the real tree (no temporary manifest).

---

# Retake 3: `*NORMAL` API and the residual beam/shell diagnostics

## 17. Changes

| file | change |
|---|---|
| `crates/ccx-shell/src/lib.rs` | `*NORMAL` API: `normalize_user_normal`, `axes_from_normal`, `local_axes_with_normal`, `stiffness_with_section_and_normal`, `results_with_section_and_normal`; docs |
| `crates/ccx-shell/tests/shell.rs` | `user_normal_api_matches_geometric_and_is_validated`, `shellnor_user_normals_match_the_geometric_frame`, `shear_free_bending_field_has_zero_shear` |

All additions are additive; no existing signature changed.  The geometric
normal remains the default, so every existing test/deck is bit-identical
unless the new `*_and_normal` entry points are used.

### 17.1 API

```rust
pub fn normalize_user_normal(normal: [f64; 3]) -> Result<[f64; 3], ShellError>;
pub fn axes_from_normal(axis1: Option<[f64; 3]>, normal: [f64; 3])
    -> Result<[[f64; 3]; 3], ShellError>;
pub fn local_axes_with_normal(ctx: &ShellContext<'_>, normal: [f64; 3])
    -> Result<[[f64; 3]; 3], ShellError>;
pub fn stiffness_with_section_and_normal(
    ctx: &ShellContext<'_>, section: &ShellSection<'_>, normal: Option<[f64; 3]>)
    -> Result<Vec<f64>, ShellError>;
pub fn results_with_section_and_normal(
    ctx: &ShellContext<'_>, u_local: &[f64], section: &ShellSection<'_>,
    normal: Option<[f64; 3]>) -> Result<Vec<IntegrationPointResult>, ShellError>;
```

`normal` is the `*NORMAL` through-thickness direction (local 3), normalized
like `normals.f`.  The tests verify that the card normals of
`test/shellnor.inp` (elements 1 and 2) reproduce the `norshell*.f`
geometric frame, that a non-unit card normal is normalized, and that passing
the geometric normal to the new entry points reproduces the default results.

### 17.2 Exact parser/model/expand hook (not edited)

1. `ccx-input/src/lexer.rs` + `parser.rs`: add the `*NORMAL` keyword.  Data
   lines are `element, node, x, y, z` (`../src/normals.f`: missing y/z are 0,
   the vector is normalized).  Store
   `Model::shell_normals: BTreeMap<(usize, usize), [f64; 3]>`
   (`(element index, node index) -> normal`) in `ccx-model`.
2. `ccx-expand/src/section.rs::plane_normal` (used by `gen3dfrom2d.f`/
   `gen3dnor.f`): after the geometric normal, look up the user normal for
   `(element, local)` and use it; this is the `gen3dnor.f` line-550 branch
   (`iponor`/`xnor` from `*NORMAL`).  The per-node normals are then exact for
   the expanded shell.
3. `ccx-shell` for the equivalent path: pass the element mean of the user
   normals to `stiffness/results_with_section_and_normal`.  A single flat
   element cannot carry a per-node normal variation; that is the documented
   `ccx-expand` case.

## 18. Diagnostics for the current FAIL decks

### 18.1 `b31` / `b31nodthi`: lateral C3D8I mode, not the point scheme

`b31` now matches the axial field to 0.297 % (the element-mean C3D8IB
recovery), and the remaining DAT maximum is 1.36 %: `sxx = 0` vs `-28.8` at
the 3rd element.  These lateral components alternate sign between the two
axial Gauss stations of an element, the signature of the C3D8I incompatible
mode (`shape8hu.f`); a six-dof state has no such mode.  The point scheme is
verified against the expanded solid (8/27/50/16/32 points, §10).
`b31nodthi` (3.97 % at element 9) is the *solve* reacting to element 10's
nodal thickness, not the section recovery; the `mean_of` hook of §13.3 only
affects the result of the taper element itself.
`simplebeampipe1` (2.80 %) is the loaded free-end element (`syy` 3138 vs
2350); the section scheme is exact, the residual is the C3D20RB end field of
the solver.

### 18.2 `shell5`: element-level recovery is sane; the CLI result is not

`shell5` (`S8R`, `*NODAL THICKNESS`, a pure moment `CLOAD 3,5,0.01`) prints
`sxz = -2051` in the CLI while the reference is `4.85`.  Solving the same
mesh/BC/load with the element stiffness in a unit assembly gives
`w(node2) = -1.59e-2` (reference `-1.79e-2`), `sxx(point1) = -146.6`
(reference `-179.9`) and `sxz = 3.38` (reference `4.85`) — the same sign and
order, ~20–30 % residual from the missing NLGEOM/per-node effects.  The
`--no-expand` CLI run is equally wrong, and removing the deck's (projected)
drilling `CLOAD 3,6` does not change it.  The discrepancy is therefore in the
solver's shell-result call (the `u_local` rotations passed by
`element_results_for`/`element_results`, `ccx-solver/src/lib.rs:1635` and
`elements.rs:1578+`), not in the element results.  A first check is to dump
the rotational dofs entering `results_with_section` and compare them with the
solve; `shell6`/`shell7` (prescribed rotations) pass, which isolates the
`*CLOAD`-moment path.

### 18.3 `shell3`

The expanded composite shell solve is currently unstable in the concurrent
tree (a transient build gave a sign-flipped tip and 21.6 % stress; the
equivalent path is 7.88 %).  The element-side `σzz`/layer work is as in
Retake 2: DAT stress max 0.165 (`σzz` free-interior rows), 16 points split
8+8 per layer, constrained-section `σzz` −157 vs −146.  `points_per_layer`/
`results_layers` are the API for the `ccx-io` per-layer patch (§13.1).

### 18.4 `shell7*` 0.61 %

Only FRD `DISP` remains.  `ccx-expand::recover_group` averages the bottom and
top face nodes for a single-layer shell
(`0.5·u_bottom + 0.5·u_top`); the source-node value written by CalculiX is
the **middle node** of the quadratic C3D20R through-thickness field
(`group.nodes[1]`), which differs by `O(κ²t²)`.  Hook:
`ccx-expand/src/lib.rs::recover_group`, `ExpansionKind::Shell` branch — use
the middle node when the group is not composite.  This is also the expected
gain on `shell7rot`/`shell7rot2`.

### 18.5 `boxprofile` / `shellnor` / `shellbeam`

* `boxprofile` now fails only on the FRD mode-shape **sign** (`27.378` vs
  `-27.363`); the frequency itself is within 0.22 %.  Mode normalization is
  `ccx-solver::frequency`.
* `shellnor`: `*NORMAL` is not parsed (no field in `Model`, no keyword), so
  the solver never uses the user normals; its displacements are 5.9 % but the
  stresses are 178 % (the local frame used for recovery is the geometric
  one).  Use §17.2; the new `*_and_normal` entry points accept the card data.
* `shellbeam`: 156 % displacement residual on the mixed beam+shell connection
  (`gen3dconnect.f`), not the element results.

## 19. Before/after (this round)

| deck | before (TRIAGE7/t7) | after | note |
|---|---:|---:|---|
| `b31` | 0.30 % first / 1.36 % max | **unchanged** | lateral C3D8I mode |
| `b31nodthi` | 3.97 % | unchanged | nodal-thickness solve |
| `simplebeampipe1` | 2.80 % | unchanged | free-end C3D20RB field |
| `simplebeampipe4`, `boxprofile2` | pass | pass | — |
| `boxprofile` | mode sign flip | unchanged | frequency normalization |
| `shell3` | 0.44 % (stable run) | unchanged | composite FRD patch |
| `shell5` | 100 % STRESS | unchanged | solver result path |
| `shell6`, `shell6rot2` | pass | pass | — |
| `shell7`, `shell7rot`, `shell7rot2` | 0.61 % | unchanged | `recover_group` mid-node |
| `shellnor` | 178 % stress | unchanged | `*NORMAL` parser |

No deck number changed: this round adds the `*NORMAL` element API and the
exact hooks; the remaining numeric gains are in the solver/expand/io call
sites listed above.

## 20. Validation (this round)

```text
cargo test -p ccx-beam -p ccx-shell      # green
  ccx-beam: 3 unit + 35 integration
  ccx-shell: 3 unit + 32 integration
cargo clippy --all-targets -p ccx-beam -p ccx-shell   # no warnings from these crates
```

`cargo test -p ccx-solver -p ccx-cli` was green earlier in this session
(90 solver + 28 CLI golden).  The final attempt was blocked by a concurrent
edit outside these crates: `ccx-contact` failed to compile with
`missing field tangent_fraction in initializer of FaceContactOptions`.  The
concurrent tree was also transiently unbuildable at other points (a
`ccx-solver` sparse slice panic that a rebuild cleared); none of those files
are touched here.  Deck numbers above come from the rebuilt `ccx-rs`.

---

# Retake 4: expanded-shell rotation recovery, reference verification and beam diagnosis

## 21. Changes

| file | change |
|---|---|
| `crates/ccx-shell/src/lib.rs` | new `section_rotation_from_shell_faces(normal, u_bottom, u_top, thickness)` — the rigid-section rotation `ω = n × (u_top − u_bottom)/t` (`knotmpc.f`/`gen3dboun.f` kinematics) for recovering source rotations of expanded shells from their through-thickness faces; docs |
| `crates/ccx-shell/tests/shell.rs` | `section_rotation_from_shell_faces_recovers_rigid_rotation`, `rotation_recovery_matches_expanded_geometry` (cross-check with `ccx-expand`, offset 0 and 0.25), `shellnor_reference_linear_equivalent` (reference stress rows with the card `*NORMAL`), `shell5_linear_equivalent_reference` (reference stress with `*NODAL THICKNESS` and the pure moment) |
| `crates/ccx-beam/tests/beam.rs` | `b31_lateral_stress_is_the_c3d8i_cross_section_residual` (C3D8I exact field vs rigid-section plane-strain field, compared with the beam) |

Additive only; no existing signature or default behaviour changed.

### 21.1 Root cause of the expanded `shellnor`/`shell5` stresses

Both decks are expanded shells whose nodes belong to a **single normal group
(no knot)**: `shellnor` has two elements on a flat roof with card normals, and
`shell5` four coplanar elements with nodal thickness.  In the expanded path,
`ccx-solver/src/expand_integration.rs::recover_rotations` recovers the rotation
of a node only from a knot (`knot.rotational_node`) or from the four corners
of a *beam* group (`ExpansionKind::Beam`); every other group is skipped, so
**the recovered source rotation is zero** for all shell nodes.  The solver then
calls `ccx_shell::results_with_section_and_normal` (it already uses the
`*NORMAL` API and the element-averaged normal).  With zero rotations the
flat-shell shear is `γ = w,x + θy` with `θy = 0`, giving |sxz| ~ 2000 in
`shell5` (reference 4.85) and sxy/syz ~ 25/22 in `shellnor` (reference ~1).

Evidence: solving the *same* mesh/BC/load with the element stiffness and
`results_with_section(_and_normal)` reproduces the reference at element level:

| deck | element-level linear | reference |
|---|---:|---:|
| `shell5` point 1 `sxx` / `sxz` | −146.6 / 3.38 | −179.9 / 4.85 |
| `shellnor` point 1 `sxx`/`syy`/`sxz` | −2.81 / −0.07 / −1.33 | −1.01 / 3.49 / −0.96 |
| `shellnor` point 2 `sxx` | −11.61 | −12.07 |

The new tests lock these baselines (`shell5` block max 184.08, 10 % shear
bound; `shellnor` 40 % of block max 13.878; reference rows hardcoded from
`../test/*.dat.ref`).

**Exact solver hook (not edited):** in
`ccx-solver/src/expand_integration.rs::recover_rotations`, replace the
`if group.kind != ExpansionKind::Beam { continue; }` guard so that a
`Shell`/`Plane`/`Membrane` group without a knot also computes the LSQ rigid
rotation; for a shell the two through-thickness faces give it directly:
`ω = ccx_shell::section_rotation_from_shell_faces(normal,
u_bottom, u_top, thickness)` (nodes `group.nodes[0]`/`group.nodes[2]`, or the
first/last layer faces for a composite; the offset cancels).  The
`rotation_recovery_matches_expanded_geometry` test proves the helper against
the real `ccx-expand` geometry for offset 0 and 0.25.

### 21.2 `shell3` now passes

With the solver/expand composite-shell fixes `shell3` is **pass** (0
deviations) in the current tree; the layer split (`points_per_layer`/
`results_layers`), bottom `SNEG` → top `SPOS` order and the `σzz` test
(`−157` vs `−146`, top layer positive) from Retake 2/3 remain green.  The
element-side composite `σzz` free-interior overestimate in the *equivalent*
path (max 0.165) is unchanged; the expanded path now gives the reference.

### 21.3 Beams: what is inherent

* **`b31`** (0.297 % first rows, 1.36 % max): the axial C3D8IB field matches
  via the element-mean moment.  The residual is the lateral `sxx/syy` of the
  *expanded* C3D8I: an interior element prints `syy ≈ ±25.9`, `sxx ≈ ±11.1`,
  `sxy ≈ ±7.4`, `syz ≈ ±1.85` independent of the bending moment (the shear is
  constant).  This is the C3D8I residual Poisson stress from **one element
  through the cross-section** (the convergent beam limit has zero lateral
  stress).  Verified against the port's C3D8I: on the exact bending field
  with free Poisson contraction the C3D8I gives zero lateral stress and the
  exact `σzz`; rebuilding the 8-node brick from the beam's rigid-section dofs
  gives the plane-strain `syy = νσzz ≈ 694`, proving the residual needs the
  free cross-section deformation that a 6-dof rigid section cannot carry.
  `b31nodthi` (3.97 % at element 9, `syy = 83.96` vs the uniform 28.8) is the
  same mode amplified by the tapered last element; `mean_of` is wired by the
  solver now and the axial still matches.
* **`simplebeampipe1`** (2.80 %): the deviation grows monotonically from
  element 1 (0.18 %) to the loaded free-end element 10 (2.8 %, hoop `syy`
  3138 vs 2350).  The cross-section scheme is exact (16 points against
  `beamintscheme.f`/`ccx-expand`, weights sum to `A`); the residual is the
  C3D20RB load-introduction field of the solver, not the point scheme.
* **`boxprofile`** (FAIL in frequency): the eigenfrequencies are within
  0.17–0.83 %, the mode shapes differ 1–3 % and one mode has the opposite sign
  (`27.378` vs `−27.363`); `boxprofile2` passes.  This is the expanded
  `B32R` mass/frequency and mode normalization (`ccx-solver::frequency`).
* **`rot1`** 12.2 % / **`rot2`** 0.82 % / **`rot3`** 24.1 %: expanded
  `C3D20` beam stiffness/load path (`rot2`/`rot3` were pass in
  `EXPAND_INTEGRATION` §11 with the solid results; the current residuals are
  the output/other rows), not the equivalent element.
* **`e2`/orientation**: `local_axes` uses `n2 = t × n1`, matching
  `../src/gen3dnor.f` line 574 (`normal (=n2) = xta x xn1`); the B31/B32
  cross-check tests confirm the section frames.  No orientation bug.
* **`beamlin`** and **`rot2`/`rot3` at §11** pass; `simplebeampipe4` and
  `boxprofile2` pass.

### 21.4 `shell7`/`shell7rot`/`shell7rot2` (0.61 %)

Unchanged: only FRD `DISP` remains.  `ccx-expand::recover_group` still
averages the two faces for a single-layer shell; the source-node value is the
middle node (`group.nodes[1]`) of the quadratic C3D20R through-thickness
field.  Hook as in §18.4 (not edited).

## 22. Before/after (this round, current tree)

| deck | before (t16) | after | note |
|---|---:|---:|---|
| `shell3` | 0.11–0.17 % / 18.5 % FRD | **pass** | solver/expand composite fix; layer/σzz API retained |
| `beamlin` | pass | pass | — |
| `shell6`, `shell6rot2` | pass | pass | — |
| `simplebeampipe4`, `boxprofile2` | pass | pass | — |
| `b31` | 0.297 % / 1.36 % | unchanged | C3D8I lateral residual |
| `b31nodthi` | 3.97 % | unchanged | same, tapered junction |
| `simplebeampipe1` | 2.80 % | unchanged | free-end C3D20RB field |
| `boxprofile` | 0.17–0.83 % freq, mode sign | unchanged | expanded mass/frequency |
| `rot1`/`rot2`/`rot3` | 12.2 / 0.82 / 24.1 % | unchanged | expanded C3D20 path |
| `simplebeam` | FRD only (11.9 %) | unchanged | output |
| `shell5` | FRD STRESS 100 % | unchanged | zero recovered rotations (§21.1) |
| `shell7`, `shell7rot`, `shell7rot2` | 0.61 % | unchanged | `recover_group` face/middle |
| `shellnor` | 178 % stress | unchanged | zero recovered rotations (§21.1) |
| `shellbeam` | 178 % stress / 156 % disp | unchanged | mixed connection |

No deck number changed in this round; the `*_and_normal` API was already wired
by the solver and `shell3`/`beamlin`/`simplebeampipe4`/`boxprofile2` pass from
the concurrent solver work.  The remaining measurable failure of `shellnor`
and `shell5` is the missing shell rotation recovery in `recover_rotations`
(the new helper gives the exact formula).

## 23. Validation (this round)

```text
cargo test -p ccx-beam -p ccx-shell      # green
  ccx-beam: 3 unit + 36 integration
  ccx-shell: 3 unit + 36 integration
cargo clippy --all-targets -p ccx-beam -p ccx-shell   # no warnings from these crates
```

`cargo test -p ccx-solver -p ccx-cli` is **green** in the final tree
(95 solver lib + 28 CLI golden + integration suites).  An intermediate run
failed because a concurrent edit in `ccx-solver` was mid-flight (`theta`,
`k_phi`, `MixedLayout` initializers); it cleared before the final run and is
unrelated to these crates.
