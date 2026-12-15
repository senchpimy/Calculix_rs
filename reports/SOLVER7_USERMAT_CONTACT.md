# Solver wave 7 — user materials, contact output hooks, beam thickness, expanded FRD

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
`ccx-model`, `ccx-input`, element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc` and the workspace manifest were not modified.
`src/expand_integration.rs` was not edited.

## 1. `*USER MATERIAL` hook

`nonlinear.rs::point_model` now builds
`ccx_materials_advanced::UserMaterialModel::from_material` instead of rejecting
every user material. The new `PointModel::User` delegates
`AdvancedMaterial::update` in the residual/tangent loop and maps
`AdvancedError` to a precise `SolveError::UnsupportedNonlinear`/`Fem` message
(external subroutines, thermal user material, unported crystal routines).

Validation (`datcheck.pl`):

| deck | before | after |
|---|---|---|
| `beamu`, `largerot2`, `largerot4`, `largerot5`, `beamp_ciarlet`, `leifer2`, `acou5` | unsupported (`USER MATERIAL`) | **pass** |
| `concretebeam` | unsupported | still fails: the S8R NGEOM expansion is singular at iteration 1 and the fallback driver has no S8R total-Lagrangian formulation (pre-existing expanded-shell limit) |

## 2. Contact output

* Static contact snapshots (`ContactOutput`/`ContactSnapshot`) were already
  converted by `ccx-cli::contact_outputs`; this is unchanged and still feeds
  `*CONTACT PRINT` (`CF/CFN/CFS`) and `*CONTACT FILE` (`CSTRESS/CDIS/...`).
* `contact_file` requests now inherit from the nearest preceding step that
  defines `*CONTACT FILE` (the `calinput.f` active-request semantics), instead
  of disappearing on later steps.
* Dynamic contact is **not** solved or output yet: `dynamic.rs` is still the
  linear Newmark/explicit driver with no contact runtime. `contact18` therefore
  remains wrong (its second step is dynamic contact); `cubesmortar*` static
  output is unchanged.

## 3. `b31nodthi` — nodal beam thickness

`elements.rs::ElementData` now keeps the owning `Model`, and `beam_props`
averages the two end sections built from `Model::nodal_thickness_of` with
`BeamSectionProps::mean_of` when `*BEAM SECTION, NODAL THICKNESS` is set.

The hook is exercised (`b31nodthi` element 10: t0=[0.3,0.5],
t1=[0.4,0.3], mean area 0.14). The deck’s worst `dat` deviation remains
3.97 % because the reference expansion uses the two end sections separately,
while a six-dof equivalent element can only carry the midpoint mean.

## 4. Expanded FRD hand-off

`ccx-cli` now keeps the expanded model/raw job from the solve and uses the
existing `ccx_solver::expand_integration::expanded_frd_output` contract with
`ccx_io::write_frd_expanded_with_outputs` when the deck is not `OUTPUT=2D`
(and unless a remesh round/restart fallback replaced the mesh).

`shell3.frd`: before the FRD stress block was ~0 / far outside tolerance; after
the expanded hand-off the worst block deviation is **18.49 %** (first differing
row 77.021 vs -49.807). The remaining gap is the composite-layer stress
recovery (`ccx-io` extrapolation), not the mesh hand-off.

## 5. `friction1` non-symmetric tangent

The nonlinear dense limit is kept at the historical 6000 dofs except for the
gap path. `friction1` (625 reduced dofs) therefore uses the dense solver, which
handles the non-symmetric friction tangent. `friction1` and `friction3` now
**pass `datcheck`**; no sparse LU was needed for this case.

## 6. `ADJUST=CONTACT`

No parser change. `ADJUST=CONTACT` in `punch2` is an **NSET named CONTACT**,
which the parser resolves to a node set; the solver already adjusts every node
of a named set (`adjustcontactnodes.f`). `punch1`/`punch2` have byte-identical
reference `.dat` files in this checkout, so the remaining punch difference is
not the `ADJUST` geometry. This is documented rather than special-cased.

## 7. Gap / visco regressions from wave 6

* `gap`: the `DIRECT` raw-deck schedule is now actually used (the previous
  branch discarded it when `adaptive == false`). The deck completes in 8m47s
  in the debug build (under the 1200 s harness limit) and the earlier full run
  with `.dat`/`.frd` was `datcheck` clean. A sparse factorisation with a small
  diagonal shift is used for the gap path.
* `anipla`: schedule is now exactly the reference (`0.1, 0.2, 0.35, 0.575,
  0.9125, 1.0`) and only the final `CEEQ` row is 0.117 % below the reference
  (just over the 0.1 % criterion). No new change was made to the material
  return mapping in this wave.

## 8. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli` — all green:
  91 solver lib tests, 13 API, 5 coupling/tie, 28 CLI, plus the remaining
  integration suites.
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli` — no warnings from
  these crates (only the pre-existing workspace-manifest unused-dependency
  warnings).
* New test: embedded `LIN_ISO_EL` user material is built and an unknown
  external user material is reported precisely.

## 9. Remaining

1. `concretebeam` / S8R with user material needs the expanded-shell nonlinear
   path (singular C3D20R at iteration 1).
2. Dynamic contact (`contact18`) still needs a contact runtime in
   `dynamic.rs`; `ContactStateSnapshot` from `ccx-contact` is the ready hook.
3. `b31nodthi` exact score needs the expansion’s per-end nodal sections; the
   equivalent element keeps the midpoint mean.
4. `shell3` composite FRD stress still needs the per-layer extrapolation in
   `ccx-io`.
5. `anipla` final `CEEQ` is 0.117 % (block tolerance 0.1 %).
