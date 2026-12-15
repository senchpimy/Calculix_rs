# Solver wave 36 — Green/orientation sensitivities and user materials

Scope: `rust/crates/ccx-solver` (`sensitivity.rs`, `elements.rs`,
`nonlinear.rs`, `lib.rs`) + `rust/crates/ccx-cli` (`main.rs`).  No edits to
`ccx-model`, `ccx-input`, element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc`, manifest or `expand_integration.rs`.

## 1. Green functions and orientation design variables

### Green steps
`green1`, `green3`, `green4` and `greencyc1` already match the references
numerically (dat empty; frdcheck clean: `green1` 0.03 s, `green3` 0.05 s,
`green4` 1.15 s, `greencyc1` 0.12 s).  `*GREEN` is still classified
`Unsupported` by the keyword scanner in `ccx-regression/src/features.rs`
(`("GREEN", "Green function analysis")`), which is outside this wave's editable
crates; it also keeps `green2`/`greencyc2` in the Unsupported bucket.

### Orientation support wired
* `elements.rs`: linear solid/plane stiffness and results now pass the
  section's `*ORIENTATION` to `ccx_fem` (`material_orientation`), which the
  linear path previously dropped (`orientation: None`).
* `sensitivity.rs`: new `OrientationVariable`/`SensitivityResult` fields and
  `solve_orientation_sensitivity_step`.  Every `*ORIENTATION` gives three
  design variables `Rx`, `Ry`, `Rz`; perturbing via
  `ccx_opt::orientation::perturb_orientation` (`h = 1e-3`), re-solving the
  previous static step with `solve_perturbed_static_step` (exact linear solve
  when possible, tight-tolerance NL/contact driver otherwise) and forming the
  displacement/stress derivative fields.
* `ccx-cli`: orientation `DESIGN VARIABLES` table in `.dat`; `DORn`/`SORn`
  blocks in `.frd` with the `frd_sen.c` headers, component names and node rows.

| deck | before | after | time |
|---|---|---|---:|
| `sens_disp_orien` | error `TYPE=ORIENTATION not implemented` | runs; DAT 11/11 bytes/lines identical to ref; FRD 158/158 lines; **DOR blocks match**, first residual is SOR stress derivative (`0.0479` vs `0.0420`, ~14 % of block max) | 0.00 s |
| `sens_disp_orien_nlgeom` | error | runs; DAT 11/11; FRD 158/158; DOR matches, SOR residual `-0.214` vs `-0.274` | 0.00 s |
| `contact10` | error | runs; DAT 11/11; FRD 225/257 lines — the step-1 `CONTACT` block from `ccx-io` has fewer node rows than the reference (18 vs 50), shifting the DOR comparison; DOR blocks themselves are emitted | 1.48 s |
| `green2` | error | runs; DAT 11/11; FRD 1450/1455 — step-1 `*GREEN` block is missing the five `1PGM/1PGK/1PHID/1PSUBC/1PMODE` header lines that `frdheader.c` writes for `nmethod=13`; DOR differences ~1e-5 | 0.09 s |
| `greencyc2` | error | runs (`Job finished`) | — |
| `sens_freq_orien` | error no previous static step | still error: frequency step is not a `StepResult`, eigenfrequency orientation sensitivity not wired | — |

The `SOR` residual is a finite-difference truncation issue: displacement
derivatives agree to `~1e-5`, and because stresses are obtained from
`D(R)·B·u`, that small `O(h)` difference is amplified by the elastic modulus
in the rotated stress derivative.  Forward difference gives smaller residuals
than central, but reaching `frdcheck`'s `1e-3` on the stress blocks needs an
analytic `dD/dRx` sensitivity (`ccx_opt::orientation::
elastic_tensor_orientation_derivative` + `B`-matrix assembly), not yet wired.

## 2. User materials and `*CHANGE` cards

* `nonlinear.rs`: `UserMaterialModel::from_material_with_orientation(material,
  orientation)` is now used (previously orientation was dropped).
* New `PointModel::Ogden` backed by `ccx_materials_advanced::Ogden::from_material`
  (`*HYPERELASTIC, OGDEN, N=1/2/3`).
* New `PointModel::MohrCoulomb` backed by
  `ccx_materials_advanced::MohrCoulomb::from_material`; `requires_nonlinear`
  and `needs_line_search` now include `material.mohr_coulomb`.
* `lib.rs::apply_change` now applies `*CHANGE PLASTIC`,
  `*CHANGE FRICTION`, `*CHANGE SURFACE BEHAVIOR` (in addition to the existing
  `*CHANGE SOLID SECTION`) using the data already stored by `ccx-model`.

| deck | before | after | time |
|---|---|---|---:|
| `mohr1` | FRD displacement mismatch (linear solve ignored Mohr-Coulomb) | **PASS** dat + frd | 0.00 s |
| `mohr2` | fail | error: nonlinear increment did not converge in 50 iters (residual 1.003e-6, just above the 1e-6 tolerance; Mohr tangent is numerical FD) | — |
| `sc123creep` | wrong DAT/FRD | **PASS** dat + frd | 1.22 s |
| `beamog` | error `Ogden not wired` | runs; DAT deviation 0.847 vs 0.855 (1.0 %) | 0.03 s |
| `sc123` | DAT 505 vs 1100 | still fails (2732 vs 505; orientation + crystal model needs further work) | 0.6 s |
| `leifer2`, `concretebeam` | FRD deviations | unchanged (composite shell user material path) | — |
| `changefric` | non-convergence | unchanged (friction change step Newton non-convergence) | — |

## 3–5. Coupled, gap/modal heat, model change

Not implemented this wave; the blockers found in SOLVER34 remain:

* **Coupled temperature–displacement:** a coupled increment prints both `HFL`
  and `S` from the same `IntegrationPointResult.stress`; `ccx-io` writes both
  blocks from it, so an `HFL`+`S` step needs a `ccx-model`/`ccx-io` hook
  (extra result field or documented convention) before the staggered driver
  can produce matching output.
* **`*GAP CONDUCTANCE` / modal heat:** `heat.rs` still has no contact
  interface matrix; `evaluate_thermal` covers face-to-face only, and thermal
  eigenmode output (`EIGENVALUE NUMBER` + nodal temperatures) has no
  `ccx-io` writer.  The hook for io is a new thermal-mode block parallel to
  `ccx_io::ModalSet`.
* **`*MODEL CHANGE`:** element birth/death replay needs the load inheritance
  (`ccx-input` copies `*CLOAD`/`*DLOAD` across steps) and per-element state
  carry across inactive steps (`StateStore` is indexed by the active context).

## Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (30 CLI golden, 102 solver
  lib, 13 API, 5 tie, 10 elements, 16 expansion, 65 fluid, 4 procedures,
  15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the nine manifest warnings).
* `cargo fmt` applied to touched files.
* Spot-checked passes after the changes: `green1`, `green3`, `green4`,
  `greencyc1`, `sc123creep`, `mohr1`, `contact18`, `damage1`, `beampo2`.
