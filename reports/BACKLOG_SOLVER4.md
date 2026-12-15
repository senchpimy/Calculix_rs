# Backlog integration 4 — restart, submodel, substructure, remesh, output (`ccx-solver`, `ccx-cli`)

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli` only.
`ccx-model`, `ccx-input`, the element crates, `ccx-io`, `ccx-regression`,
`../src`, `../test`, `../doc` and the workspace manifest were **not** modified.
`ccx-solver/Cargo.toml` and `ccx-cli/Cargo.toml` gained path dependencies on
the existing `ccx-restart`, `ccx-submodel`, `ccx-substructure` and `ccx-remesh`
crates (crate-local manifests only).

## 1. Files

### Added

* `ccx-solver/src/restart.rs` — restart read/merge/resume state, displacement
  and temperature seeding, print-request inheritance.
* `ccx-solver/src/submodel.rs` — FRD mesh reader (`2C`/`3C`), tolerant
  fixed-column tokenizer, global-to-submodel interpolation, boundary and
  temperature application.
* `ccx-solver/src/substructure.rs` — static condensation, `.mtx`
  (`*USER ELEMENT` / `*MATRIX ASSEMBLE`) writers and readers,
  `*MATRIX ASSEMBLE` superelement injection.
* `ccx-solver/src/remesh.rs` — `*REFINE MESH` decision, `.rfn.inp` writer and
  refined model construction.
* `ccx-cli/src/backlog.rs` — raw-deck scan/application of `*SUBMODEL`,
  `*MATRIX ASSEMBLE`, `*RETAINED NODAL DOFS`, `*SUBSTRUCTURE MATRIX OUTPUT`
  and `*REFINE MESH`.
* this report.

### Modified

* `ccx-solver/src/lib.rs`
  * `JobResults::cfd` (`CfdSnapshot`: step, increment, time, stress,
    turbulence);
  * new `SolveError::{Substructure, Submodel, Remesh, Restart}`;
  * module exports and `solve_procedures_from_restart`;
  * `solve_procedures_resumed` (skip already solved steps, seed fields and
    time).
* `ccx-solver/src/fluid.rs` — `solve_fluid_step_detailed` returns the full
  `ccx_cfd::CfdResult`; `solve_fluid_step` keeps its old signature.
* `ccx-solver/src/elements.rs` — `*MATRIX ASSEMBLE` mass triangle support
  (`constants = K triangle + M triangle`); the stiffness path uses only the
  first triangle.
* `ccx-solver/src/nonlinear.rs` — `*AMPLITUDE` evaluation for the target load
  of a static step and the carried load of the previous step.
* `ccx-cli/src/main.rs`
  * `--restart-read <file>` / `--restart-write <file>`;
  * parse fallback that prefixes the stored mesh/sets/amplitudes when a
    continuation deck carries no `*NODE`/`*ELEMENT` (`beamread*.inp`);
  * superelement injection, substructure generation, submodel application,
    remesh loop and restart writing;
  * harmonic results passed to the harmonic `.dat`/`.frd` writers and CFD
    stress/turbulence to `ccx_io::FrdExtraResult`.

## 2. Features and source mapping

### Restart READ (`restartread.f`, `restartwrite.f`, `restarts.f`)

`*RESTART, READ` (or `--restart-read`) loads `ccx-restart`'s state, merges the
continuation steps and appends new amplitudes/initial temperatures. The
driver starts at `next_step`, uses the stored time and seeds displacements and
temperatures from the last `StepResult`. Stored `*NODE PRINT`/`*EL PRINT`
lists are inherited by continuation steps that do not redefine them
(`prlab`/`prset` of `restartread.f`), which is why `beamread.dat.ref` prints
U/S although its step only has `*NODE FILE`/`*EL FILE`. `*RESTART, WRITE` /
`--restart-write` writes the final merged model, all results, `next_step` and
`time` to `.rsta`.

Approximations: `xstate` (plasticity/contact/damage internal variables) is not
part of `ccx-model` and is not restored; the nonlinear driver restarts from the
converged displacement field. Modal history is not restored.

### Submodel (`submodels.f`, `interpolsubmodel.f`, `tempload.f`, `temploadfem.f`)

The CLI scans `*SUBMODEL` + `*BOUNDARY, SUBMODEL` / `*TEMPERATURE, SUBMODEL`,
reads the global FRD mesh (`2C`/`3C`) and the selected `1PSTEP`/`100C` dataset
(`STEP=` or `DATA SET=`), interpolates with `ccx_submodel::interpolate_*`, and
replaces the parser's zero-valued entries with the interpolated values.
`GLOBAL ELSET=` restricts the element search. Coincident submodel/global nodes
use the exact nodal field value; other points use isoparametric interpolation.
In a heat step, `*BOUNDARY, SUBMODEL` with dof `0` is treated as a temperature
condition (`temploadfem.f`).

Approximations: `MASTER=2D` coordinate transformation and `TYPE=SURFACE`
stress mapping are not implemented. CalculiX projects points outside the global
mesh onto the nearest element (`basis.f`); this port uses a 5 % geometric
tolerance for boundary points and reports the rest as outside. The FRD reader
normalises the `1PSTEP` step column, because `ccx-submodel` expects it in
columns 49-60 while this tree writes it near columns 36-46.

### Substructure (`substructuregenerates.f`, `linstatic.c`, `writesubmatrix.f`,
`matrixassembles.f`, `matrix2userelem.f`, `retainednodaldofss.f`)

* `*SUBSTRUCTURE GENERATE` + `*RETAINED NODAL DOFS` condenses the free dofs
  onto the retained dofs (`K_r = K_bb - K_bi K_ii^-1 K_ib`); dofs fixed by the
  generation step are eliminated.
* `*SUBSTRUCTURE MATRIX OUTPUT, OUTPUT FILE=USER DEFINED` writes the
  `*USER ELEMENT NODES=/…/*MATRIX TYPE=STIFFNESS` block; `OUTPUT FILE=MATRIX`
  writes the `*MATRIX ASSEMBLE` `node,dof,node,dof,value` lines. Both go to
  `<FILE NAME>.mtx` (the reference harness moves the file to `.dat`).
* `*MATRIX ASSEMBLE, NAME=, STIFFNESSFILE=, MASSFILE=` injects a user element
  with the full stiffness (and optional mass) matrix, as
  `matrixassembles.f`/`matrix2userelem.f`; the mass triangle is recognised by
  `element_mass` for `*FREQUENCY`.

Deviation found in `ccx-substructure`: its LU back-substitution returns an
incorrect transformation for the 720-dof `substructure` deck (the 2x2 case is
correct). `ccx-solver` therefore forms the same Schur complement locally and
validates it with `ccx_substructure::check_orthogonality`; the crate was not
modified (ownership rule). Evidence: reference `K_r[0,0] = 1.3763377519e5`,
local Schur complement matches exactly, `ccx_substructure::guyan` returns
`1.9573732486e6`.

### Remesh (`refinemeshs.f`, `writerefinemesh.f`, `ccx-remesh`)

`*REFINE MESH, LIMIT=, ELSET=, SMOOTHING ONLY` is scanned per step. After each
solve the Zienkiewicz-Zhu estimate of `ccx_remesh` is compared with
`LIMIT` percent; elements above the target are refined, `jobname.rfn.inp` is
written with `ccx_remesh::write_rfn_mesh`, and the job is re-solved (maximum 8
rounds). `SMOOTHING ONLY` is a no-op and unsupported element families stop the
loop without a mesh change. `*USE REFINED MESH` is not implemented.

### Output plumbing

* CFD: `CfdResult::stress`/`turbulence` now reach
  `ccx_io::FrdExtraResult::{cfd_stress,cfd_turbulence}` (`VSTRES`,
  `TURB3DF`).
* Harmonic: `SteadyStateResult` is converted to
  `ccx_io::HarmonicSet`/`HarmonicFrequency` and passed to
  `write_dat_with_all` / `write_frd_with_harmonics`.
* `*FILTER` / `DFDNFIL` spatial filtering remains unimplemented (documented
  gap; the explicit filter of `filterbackwardmain.c`/`filterforwardmain.c`
  needs design-face areas and an implicit solve).

## 3. Deck results (original `datcheck.pl`/`frdcheck.pl`, 1e-3 of block max)

Restart files were generated with the port's own `beamwrite*` runs and copied
to the read name; the reference `.rout` files are not in `../test`.

| deck | before | after |
|---|---|---|
| `beamread` | error (no mesh / `*RESTART` unsupported) | **dat pass** (STEP 3, time 3.0) |
| `beamread2` | error | **dat pass** |
| `beamread3` (dynamic) | error | **dat pass** |
| `beamread4` (extra amplitude) | error | runs; 27.6 % dat (reference/state mismatch; amplitude is now evaluated) |
| `substructure2` (`OUTPUT FILE=MATRIX`) | error | **dat pass** |
| `substructure` (`USER DEFINED`) | error | one round-off line (2.2e-11 vs -4.8e-12); all other values pass |
| `beampsuper` | error | **dat pass** (`dat.ref` empty) + **frd pass** |
| `beampsuper2` | error | **dat pass** |
| `beamfsuper` (`MASSFILE`) | error | eigenvalues computed; 0.376 % dat (pre-existing frequency/beam gap) |
| `segmentsuper` (cyclic + matrix) | error | runs, but > 600 s (frequency/cyclic performance) |
| `submodeltwobeam` | error | **dat + frd pass** |
| `submodeltwobeamnlgeom` | error | **dat pass** |
| `submodeltwobeamtemp` | error | **dat pass** |
| `beamfsubmodel` | error | frd 0.26 % (tetrahedral vs isoparametric interpolation) |
| `submodelbeamp` | error | runs; scaled 0.1 submodel needs CalculiX's nearest-element projection |
| `submodel_2d3d` | error | runs; dat fails (`MASTER=2D` transform not implemented) |
| `circ10p` | unsupported | **frd pass**, no `.rfn` needed |
| `segmentsmooth` (`SMOOTHING ONLY`) | unsupported | solves, no error |
| `beam10psmooth` | unsupported | solves, no error |
| synthetic C3D8 `*REFINE MESH` | — | loop refines, writes `.rfn.inp`, re-solves (4+ rounds) |
| `contact4tetrefine` | unsupported | reaches solver; pre-existing contact singular system |

No tolerance was relaxed.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli` — **all green**
  (83 solver unit, 28 golden/procedure, 13 coupling/tie, 12 procedures,
  15 statics, 10 elements, 4 fluid, CLI).
* New tests: FRD mesh reader (hex + triangle), linear-field interpolation at
  arbitrary points, boundary range splitting, matrix file round-trip,
  full-dof condensation identity, restart merge/resume, and a continuous
  three-step run vs two-step restart + continuation.
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli` — no warnings from
  these crates (only the pre-existing workspace-manifest unused-dependency
  warnings).

## 5. Remaining gaps

1. Restart does not restore internal state variables, modal history or a
   dynamic velocity/acceleration state; `beamread4`'s reference also disagrees
   with a state produced by the port's `beamwrite` run.
2. Submodel `MASTER=2D`, `TYPE=SURFACE`, `FORC` mapping and CalculiX's
   nearest-element projection are not implemented; `beamfsubmodel` misses
   0.26 % and `submodelbeamp`/`submodel_2d3d` need the projection/transform.
3. `ccx-substructure` LU back-substitution bug (reported above); substructure
   generation is correct only because the solver computes the Schur complement
   itself. MPC condensation is rejected with a clear error.
4. `*REFINE MESH` supports only the C3D4/C3D8 families of `ccx-remesh`;
   quadratic decks stop without a mesh change. `*USE REFINED MESH` is not
   implemented and there is no smoothing.
5. `*FILTER`/`DFDNFIL` (explicit/implicit sensitivity filtering) is not
   implemented.
6. `segmentsuper` is too slow (cyclic/frequency path, not the superelement
   import).
