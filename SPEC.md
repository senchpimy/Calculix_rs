# CalculiX Rust port — crate contracts

Workspace: `rust/` (Cargo workspace, **edition 2024**).

Toolchain note: the `stable` toolchain may be mid-update on this machine. Build
and test with `cargo +1.95.0 ...` (Rust 1.95, edition 2024). Never edit
`rust-toolchain*`, `../src`, `../test`, or another crate's files.

Use modern Rust (edition 2024 / 1.95) idiomatic features where they help:
let-chains (`if let Some(x) = opt && cond { }`), `Option::is_none_or`,
`std::sync::LazyLock`/`OnceLock`, `#[expect(lint)]`, `impl Trait + use<..>`
precise capturing where relevant, `slice::as_chunks`, `Vec::extract_if`,
`array::from_fn`, `iter().sum::<f64>()`, `#[derive(Default)]`, etc.
No `unsafe` unless unavoidable (and then document why).

## Shared model: `ccx-model` (already written, DO NOT EDIT)

Public API highlights (see `crates/ccx-model/src/lib.rs` for the full
definitions):

* `Model { nodes: Vec<Node>, node_map: HashMap<i32,usize>, elements: Vec<Element>,
  element_map, node_sets/element_sets: BTreeMap<String, Vec<usize>>,
  materials: Vec<Material>, sections: Vec<Section>, orientations,
  surfaces: BTreeMap<String, Surface>, initial_boundary, initial_equations,
  steps: Vec<Step>, physical_constants, initial_temperature }`
* `Node { id: i32, x: [f64;3] }`
* `Element { id, etype: ElementType, nodes: Vec<usize> /*0-based*/, elset }`
* `ElementType::{C3D4,C3D6,C3D8,C3D8R,C3D8I,C3D10,C3D15,C3D20,C3D20R,
  CPS3,CPS4,CPS4R,CPS6,CPS8,CPS8R,CPE3,CPE4,CPE4R,CPE6,CPE8,CPE8R,
  T2D2,T3D2,B21,B22,B31,B32,...,Unsupported(String)}` with
  `.family() -> ElementFamily`, `.nodes() -> usize`, `.name()`.
* `ElementFamily::{Solid3D,PlaneStress,PlaneStrain,Truss,Beam,Shell,Point}`
* `Section::{Solid{elements,material,orientation},Shell{...,thickness},
  Membrane{...,thickness},Beam{...,thickness:[f64;2]},
  Discrete{elements,material,kind:DiscreteKind,value,dof}}`
* `Material { name, elastic: Option<Elastic{kind,young,poisson,table}>,
  density, expansion, conductivity, specific_heat, damping }`
* `Step { name, procedure: Procedure, increments, time_increment,
  boundary: Vec<Boundary>, cload: Vec<Cload>, dload: Vec<Dload>,
  equations: Vec<Equation>, output: StepOutput }`
* `Boundary { node, first_dof, last_dof, value, explicit_value }` (0-based dofs)
* `Cload { node, dof, value }`
* `Dload::{Pressure{faces:Vec<(usize,FaceLabel)>,magnitude},
  Gravity{elements,magnitude,direction}, BodyForce{elements,direction,magnitude},
  Centrifugal{...}}`
* `Equation { terms: Vec<MpcTerm{node,dof,coef}> }` — **first term is the
  dependent (slave) dof**, `sum(coef_i * u_i) = 0`.
* `OutputRequest { keys, node_set: Option<Vec<usize>>,
  element_set: Option<Vec<usize>>, frequency, global, output, totals }`
  with `has(key)` (empty keys = default set).
* Results: `StepResult{step,increment,time,load_factor,nodal:NodalResults,
  elements:Vec<ElementResult>,total_force:[f64;3]}`,
  `NodalResults{displacements,reactions,temperatures}`,
  `ElementResult{element,integration_points:Vec<IntegrationPointResult>}`,
  `IntegrationPointResult{point:[f64;3],strain:[f64;6],stress:[f64;6],energy}`.
  Stress/strain order: `[xx, yy, zz, xy, xz, yz]`, engineering shear.
* Helpers: `det3`, `inv3`, `Model::{validate,node_index,element_index,
  node_set,element_set,material,orientation,section_of,material_of}`.

Conventions: 0-based indices everywhere; sets/materials/surfaces upper-cased;
dof order in `StepResult` is `[x,y,z]` per node; element local dof ordering is
**node-major, dof-minor** (`u1x,u1y,u1z,u2x,...`); units are the deck's units.

## `ccx-input` — INP parser

```rust
pub struct ParseError { /* thiserror */ }  // Display must include file:line
pub fn parse_file(path: &Path) -> Result<ccx_model::Model, ParseError>;
pub fn parse_str(src: &str, base_dir: Option<&Path>) -> Result<ccx_model::Model, ParseError>;
pub fn parse_deck(src: &str) -> Result<ccx_model::Model, ParseError>; // no includes
```

Requirements:

* Case-insensitive keywords/parameters; `**` comments; blank lines; inline
  comments are not used in INP.
* Keywords (at minimum): `*HEADING`, `*NODE`, `*NSET`, `*ELEMENT`, `*ELSET`
  (with `GENERATE`), `*MATERIAL`, `*ELASTIC`, `*DENSITY`, `*EXPANSION`,
  `*CONDUCTIVITY`, `*SPECIFIC HEAT`, `*SOLID SECTION`, `*SHELL SECTION`,
  `*MEMBRANE`, `*BEAM SECTION`, `*SPRING`, `*MASS`, `*ORIENTATION`,
  `*SURFACE` (`TYPE=ELEMENT`), `*BOUNDARY` (`OP=NEW`, value optional),
  `*CLOAD`, `*DLOAD` (`P1..P6`, `GRAV`, `BX/BY/BZ`, `CENTRIF`),
  `*DSLOAD` (surface + `P`), `*EQUATION`, `*INITIAL CONDITIONS`,
  `*PHYSICAL CONSTANTS`, `*STEP`, `*STATIC`, `*DYNAMIC`, `*FREQUENCY`,
  `*BUCKLE`, `*HEAT TRANSFER`, `*COUPLED TEMPERATURE-DISPLACEMENT`,
  `*NODE PRINT`, `*EL PRINT`, `*NODE FILE`, `*EL FILE`, `*END STEP`, `*INCLUDE`.
* Multi-line data: `*ELEMENT` connectivity may wrap; an element record starts
  with the element id and continues with node ids on following lines until
  `etype.nodes()` are read. `*EQUATION` data is a count line (`nterms`), then
  `nterms` triples `(node, dof, coef)` possibly split over several lines —
  collect tokens and chunk into triples. Convert ids to 0-based indices via
  `Model::node_index` / `element_index`; convert dofs to 0-based.
* `*BOUNDARY` with only a node/set fixes dofs 1–3 (1–2 for meshes without
  three-dimensional elements); with `node, dof` fixes that dof; with
  `node, first, last[, value]` fixes the range. `explicit_value` is false when
  the value is omitted. `OP=NEW` on `*BOUNDARY`/`*CLOAD`/`*DLOAD`
  clears inherited entries for the step; otherwise they accumulate from the
  previous step (`initial_*` before the first step).
* Sets: node/element sets may be extended by later `*NSET`/`*ELSET`
  definitions, including on `*NODE`/`*ELEMENT`/`*BOUNDARY`/`*CLOAD` keywords
  that reference a set name; `GENERATE` is inclusive start..end step inc.
  For `*ELEMENT, ELSET=X`, add the element indices to `element_sets["X"]`.
  For `*NODE, NSET=X`, add node indices to `node_sets["X"]`.
* `*ELSET` may also be created implicitly by `*EL PRINT, ELSET=Y`? No: only
  actual set definitions. But references to unknown sets must be an error.
* Sections resolve `ELSET` to element indices (via element_sets) and
  `MATERIAL` to the material index (`Model::materials`). `*MEMBRANE` produces
  `Section::Membrane`; `*SHELL SECTION` reads thickness from the data line
  (default 1.0); `*SOLID SECTION` optional data line thickness is ignored.
* `*ELASTIC` data line(s): `E, nu [, temp]`. For `TYPE=ORTHOTROPIC` /
  `ENGINEERING CONSTANTS`, keep the first two numeric values as `young` and
  `poisson` and store the raw line in `table` (MVP uses isotropic only).
* `*ORIENTATION`: 6 numbers (point a, point b) plus optional 7th = rotation deg.
* Output requests: `*NODE PRINT`/`*EL PRINT`/`*NODE FILE`/`*EL FILE` collect
  keys from the following data lines (comma separated, upper-cased); missing
  keys => `keys: vec![]` (meaning "defaults"). `NSET=`/`ELSET=` resolve to
  indices. `*EL FILE` header may carry `NSET=` too — store it in `node_set`.
  `FREQUENCY=`/`GLOBAL=`/`TOTALS=`/`OUTPUT=` parsed. Multiple requests per
  keyword must all be preserved.
* `*STEP` starts a step; `*END STEP` closes it. Boundary/cload/dload/equation
  data appearing inside the step belong to that step. `*STATIC` optional data
  line `initial_increment, period, min, max`; `increments` from `INC=`
  (default 1). Unknown keywords: ignore their data but do not fail (warn via a
  `warnings: Vec<String>` field on the returned parse (extra API:
  `parse_file_with_warnings` optional). Unknown *required* constructs (e.g.
  unknown element type) may be reported as errors.
* `*INCLUDE`: read relative to the including file's directory; guard against
  infinite recursion (max depth 32).
* `*HEADING`: join following non-keyword lines with newline, trimmed.
* `*SURFACE, TYPE=ELEMENT, NAME=S`: entries `elset_or_element, S3` -> push
  `(element_index, FaceLabel)` into `Model::surfaces["S"]`.
* No panics on malformed input: return `ParseError` with a helpful message and
  the 1-based line number.

Unit tests in `crates/ccx-input/tests/` (or `#[cfg(test)]`): include-file
resolution, generate sets, wrapping connectivity (C3D20), equation parsing,
OP=NEW inheritance, DSLOAD->pressure, output requests. Use real decks from
`../../test/*.inp` (relative to the crate root) via `parse_file`.

## `ccx-fem` — element formulations

```rust
pub struct ElementContext<'a> {
    pub etype: ccx_model::ElementType,
    pub coords: &'a [[f64; 3]],       // node coordinates, in element order
    pub material: &'a ccx_model::Material,
    pub thickness: f64,               // plane sections / membrane
    pub orientation: Option<&'a ccx_model::Orientation>,
}
#[derive(Debug, thiserror::Error)] pub enum FemError { ... }
pub fn dofs_per_node(etype: &ElementType) -> usize; // 3 solid/truss3d, 2 plane/truss2d, 6 beam/shell
pub fn element_stiffness(ctx: &ElementContext<'_>) -> Result<Vec<f64>, FemError>; // n x n row-major
pub fn element_results(ctx: &ElementContext<'_>, u_local: &[f64])
    -> Result<Vec<ccx_model::IntegrationPointResult>, FemError>;
pub fn element_volume(ctx: &ElementContext<'_>) -> Result<f64, FemError>;
pub fn body_force_vector(ctx: &ElementContext<'_>, b: [f64;3]) -> Result<Vec<f64>, FemError>;
pub fn pressure_vector(ctx: &ElementContext<'_>, face: ccx_model::FaceLabel, p: f64)
    -> Result<Vec<f64>, FemError>; // consistent nodal loads, tractions
pub fn element_mass(ctx: &ElementContext<'_>) -> Result<Vec<f64>, FemError>; // consistent mass (density)
```

* Implement: `C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10, C3D15, C3D20, C3D20R`
  (C3D8I = C3D8 + enhanced/incompatible modes is desirable; a documented
  C3D8-equivalent fallback is acceptable for the MVP but must be noted),
  `CPS3/4/4R/6/8/8R`, `CPE3/4/4R/6/8/8R`, `T2D2`, `T3D2`.
  Beams/shells/springs return `FemError::Unsupported` (solver skips or errors).
* Isotropic 3D elasticity matrix; plane stress / plane strain reduced D;
  deviation from 2D plane: use `[sxx,syy,szz,sxy]` with `szz=0` (plane stress)
  or `szz = nu*(sxx+syy)` (plane strain) in the output.
* Use full Gaussian quadrature: hex8 -> 2x2x2, hex20/hex15/hex10 -> 3x3x3 /
  appropriate triangle/tet rules (tet4 -> 1 pt, tet10 -> 4 pts, wedge6 -> 2 or
  3 pts, wedge15 -> 9 pts). Reduced elements (C3D8R, C3D20R, C*4R, C*8R) use
  the reduced rule (1 point for 8R/4R; 2x2x2 for 20R; 2x2 for 8R plane).
* Shape functions and derivatives in `src/shape.rs`; quadrature rules in
  `src/quadrature.rs`; material matrices in `src/material.rs`; element
  dispatch in `src/lib.rs`.
* `pressure_vector` supports solid faces `S1..S6` (CCX numbering for hex,
  wedge, tet) and plane edge labels `P1..P4` (CCX numbering: P1 = edge 1-2,
  P2 = 2-3, P3 = 3-4, P4 = 4-1; for triangles P1..P3), pressure acts along the
  inward normal, magnitude p (positive pressure pushes on the face). Shell
  faces SPOS/SNEG unsupported.
* `element_results` returns one entry per integration point with global
  coordinates, engineering strain and Cauchy stress (small strain).
* Guard against zero/negative Jacobians -> `FemError::BadJacobian{element?}`
  (no element id available: message includes the value).
* Tests: patch test (constant strain) for every continuum element family,
  rigid-body modes produce zero energy (`u^T K u ≈ 0`), symmetry of K,
  `sum(element_stiffness rows) ≈ 0`, volume of a unit cube, pressure vector
  resultant equals p*area and points inward, truss axial stiffness `EA/L`.

## `ccx-solver` — assembly, constraints, linear statics

```rust
#[derive(Debug, thiserror::Error)] pub enum SolveError { Model(#[from] ccx_model::ModelError), ... }
pub struct SolveOptions { pub max_dense_dofs: usize /* default 6000 */, pub tolerance: f64 /* 1e-12 */ }
impl Default for SolveOptions { ... }
pub fn solve(model: &ccx_model::Model) -> Result<Vec<ccx_model::StepResult>, SolveError>;
pub fn solve_with_options(model: &ccx_model::Model, opts: &SolveOptions)
    -> Result<Vec<ccx_model::StepResult>, SolveError>;
```

* Build the global dof map: `node_dofs[i]` = max `dofs_per_node` over elements
  touching node i; `dof_index[i][d]`. Skip nodes with no elements (no dofs).
* Assemble `K` (symmetric) in a simple sparse triplet/CSR structure you own
  (`src/sparse.rs`), and `f` from `*CLOAD`, `*DLOAD` (pressure/gravity/body
  force/centrifugal) and `*DSLOAD`-derived pressures.
* Boundary conditions: all `model.initial_boundary` + step boundary entries;
  dof ranges; value default 0.0. Apply by elimination (zero row/col, unit
  diagonal, RHS=value) on the reduced system, or by dof reduction — your
  choice, but the result must satisfy prescribed values exactly.
* MPCs: `initial_equations` + step equations. First term = slave dof.
  Eliminate slaves via a linear transformation `u = T q`; if a slave is also
  prescribed by `*BOUNDARY`, the boundary wins (skip the MPC). Detect
  singular/conflicting MPCs and return an error (no panic).
* Solve symmetric positive definite system: use a dense Cholesky/LDL^T when
  free dofs <= `max_dense_dofs`, otherwise a Jacobi-preconditioned conjugate
  gradient with residual check. Return `SolveError::Singular` with the dof.
  Tiny pivots must be reported, not silently ignored.
* Reactions: `RF = K_full * u - f_ext` evaluated for prescribed dofs (and
  MPC slaves, whose reaction should be distributed to masters: acceptable to
  report the residual at the slave dof in the canonical slot).
* Element results: local `u` from global displacements, call
  `ccx_fem::element_results`. Elements whose type is unsupported by `ccx-fem`
  are skipped (no results) unless they are the only elements, in which case
  return `SolveError::Unsupported`.
* Steps: one linear increment per step. `time` = cumulative period
  (`*STATIC` period or 1.0). Support `Procedure::Static` (the only one really
  solved); for others, solve as static with a warning? No: return
  `SolveError::UnsupportedProcedure` (tests only use statics).
* Trusses (`T3D2`/`T2D2`) are assembled by `ccx-fem` like any other element.
* Springs/discrete sections: support `SPRINGA`/`SPRING1`/`SPRING2` and
  `*SPRING` sections if cheap; otherwise return a clear `Unsupported` error.
* Tests: 1-element uniaxial tension (stress = F/A, elongation = FL/EA) for
  C3D8/C3D4/C3D20/CPE4/CPS4/truss; MPC `u_slave = u_master`; prescribed
  non-zero boundary; gravity load total force = rho*g*V; pressure load total
  force = p*A; symmetry of assembled K; singular free-floating model is
  reported as an error (not a panic). Use decks from `../../test/` when handy.

## `ccx-io` — result writers

```rust
pub fn write_dat(path: &Path, model: &ccx_model::Model, results: &[ccx_model::StepResult]) -> std::io::Result<()>;
pub fn write_frd(path: &Path, model: &ccx_model::Model, results: &[ccx_model::StepResult]) -> std::io::Result<()>;
pub fn format_e12(v: f64) -> String;   // CalculiX style `% .6E` -> " 1.234567E+00"
pub fn format_f6(v: f64) -> String;    // `% .6F`
pub struct DatOptions { pub print_step_header: bool } // default true
pub fn write_dat_with_options(..., opts: &DatOptions) -> std::io::Result<()>;
```

* `.dat` format must match CalculiX. Inspect the reference files under
  `../../test/*.dat.ref` and the Fortran sources `../../src/nodeprints.f`,
  `../../src/elprints.f` for exact headers, spacing and number formats.
  Examples of required blocks:
  - `\n\n                        S T E P       1\n\n\n                                INCREMENT     1\n\n\n displacements (vx,vy,vz) for set NALL and time  0.1000000E-03\n\n` then
    `%10d % .6E % .6E % .6E` per node.
  - ` forces (fx,fy,fz) ...`, ` stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) ...`.
  - 2D meshes print 2 displacement/force components and 4 stress components
    (`sxx,syy,szz,sxy`) as CalculiX does.
  - Only nodes from the request's `node_set` (or all) and only elements from
    `element_set` (or all); requests with `keys: []` print the defaults
    (node print -> U and RF; el print -> S).
  - Honor `*NODE PRINT`/`*EL PRINT` only (not FILE) for `.dat`.
* `.frd` writer: emit the CalculiX FRD ASCII format:
  header (`    1C`), node block (`    2C` + ` -1`/` -2` lines), element block
  (`    3C`), and result blocks (`    1PSTEP`, `  100CL`, ` -4` DISP / ` -5`
  STRESS). Match the layout of `../../test/*.frd.ref` closely (numbers in
  `% .5E` / fixed width, ` -4  DISP        4    1` style). Keep it deterministic.
  If full byte-compatibility is unrealistic, produce a valid FRD file that
  contains all nodes/elements and the DISP/STRESS blocks with correct values;
  document any deviation in `rust/README.md` (do not edit README if not asked —
  instead put notes in doc comments).
* Tests: golden-format tests using small hand-built models; round-trip parsing
  of our own numbers; determinism; empty results; 2D vs 3D component count;
  compare a small writer output against the corresponding `test/*.dat.ref`
  block-by-block numerically (tolerance 1e-6 relative) using decks that the
  solver already supports.
