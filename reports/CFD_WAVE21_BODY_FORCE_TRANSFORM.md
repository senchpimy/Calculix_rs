# CFD wave 21 — body forces and local-frame BCs (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/`, `tests/`)
and this report were edited.  No `../src`, `../test`, `../doc`, workspace
manifest or other crate was modified.

## 1. New public API

### Body forces (`types.rs`, `solver.rs`)

```rust
pub struct CfdBodyForce {
    pub acceleration: [f64; 3],     // constant acceleration (gravity/bodyfx)
    pub axis_point: [f64; 3],       // p1 of e_c3d_v1rhs.f
    pub axis_direction: [f64; 3],   // p2 (normalized internally)
    pub omega_squared: f64,         // omx = |Omega|^2; 0 disables rotation
}

impl CfdBodyForce {
    pub fn none() -> Self;
    pub fn gravity(acceleration: [f64; 3]) -> Self;
    pub fn rotation(
        axis_point: [f64; 3],
        axis_direction: [f64; 3],
        angular_velocity: f64,
    ) -> Self;
    pub fn is_zero(&self) -> bool;
}

pub fn solve_steady_with_body_force(
    mesh: &CfdMesh, props: &CfdProperties, bcs: &[CfdBc],
    opts: &CfdOptions, setup: &CfdSetup, body_force: &CfdBodyForce,
) -> Result<CfdResult, CfdError>;

pub fn solve_steady_history_with_body_force(/* same + -> (CfdResult, Vec<[f64; 2]>) */);
pub fn solve_cfd_with_body_force(/* same + -> Result<Vec<CfdResult>, CfdError> */);
```

The existing solve functions pass `CfdBodyForce::none()`; their signatures and
behaviour are unchanged.  `CfdSetup` was deliberately not extended (an
external `CfdSetup { ... }` literal without `..Default::default()` would have
broken `ccx-solver`); the body force is an explicit argument to the new entry
points.

The force density is the one of `src/e_c3d_v1rhs.f` (`om = omx rho`,
`omcor = 2 rho sqrt(omx)`):

```text
bf = rho * acceleration
   + rho * omega_squared * (q - (q . e3) e3)      (centrifugal)
   + 2 * rho * sqrt(omega_squared) * (u x e3)     (Coriolis)
q  = x - axis_point,   e3 = axis_direction / |axis_direction|
```

It is added to the momentum RHS as `+ bf * shps` (the `shps` of
`e_c3d_v1rhs.f`) and the work `+ (bf . u)` is added to the energy RHS when
thermal data are present.  A deck `*DLOAD,CENTRIF,mag,...` maps directly to
`omega_squared = mag` (source `xbody(1)` is `omega^2`, see `bodyadd.f`); a
negative `angular_velocity` in `CfdBodyForce::rotation` reverses the stored
axis so the rotation vector is always `|omega|` times the unit axis.

### Local frames (`types.rs`, `solver.rs`)

```rust
pub enum CfdLocalFrame {
    Rectangular { e1: [f64; 3], e2: [f64; 3] }, // Gram-Schmidt, e3 = e1 x e2
    Cylindrical { origin: [f64; 3], axis: [f64; 3] },
}

impl CfdLocalFrame {
    pub fn axes_at(&self, point: [f64; 3]) -> Result<[[f64; 3]; 3], CfdError>;
    pub fn to_global(&self, point: [f64; 3], local: [f64; 3]) -> Result<[f64; 3], CfdError>;
    pub fn to_local(&self, point: [f64; 3], global: [f64; 3]) -> Result<[f64; 3], CfdError>;
}

pub enum CfdBc {
    // ...
    LocalVelocity { nodes: Vec<usize>, frame: CfdLocalFrame, value: [f64; 3] },
    LocalVelocityComponent {
        nodes: Vec<usize>, frame: CfdLocalFrame, component: usize, value: f64,
    },
    // Pressure/Temperature are scalars and are invariant under *TRANSFORM.
}
```

`axes_at` follows `src/transformatrix.f`: `Rectangular` matches `TYPE=R`
(normalise `e1`, orthogonalise `e2`, `e3 = e1 x e2`), `Cylindrical` matches
`TYPE=C` (origin + axis; local axes `(radial, tangential = e3 x e1, axial)`,
including the source fallback for points on the axis).  `LocalVelocity`
rotates a full vector node by node and applies it as global Dirichlet data.
`LocalVelocityComponent` produces `row . u = value` per node; the conditions at
each node are reduced with Gauss-Jordan elimination:

* if the local conditions determine all remaining global components they are
  installed as global Dirichlet values;
* otherwise the reduced rows become global linear velocity constraints
  (`RawConstraint`), with non-pivot components as masters, so rotated
  conditions cannot form a constraint cycle;
* inconsistent conditions return `CfdError::ConflictingLocalConstraint` and
  degenerate frames return `CfdError::InvalidLocalFrame`.

`CfdConstraint` continues to act on **global** dofs.  For a local MPC (e.g.
the periodic segment of `couseg`) the caller rotates the equation with
`CfdLocalFrame::axes_at` / `to_local` and passes the resulting global
constraints; this is the "recibe los dofs ya rotados" option.

## 2. Tests added

`tests/rotating_frame.rs` (new):

* `cylindrical_frame_axes_and_rotations` — radial/tangential/axial axes and
  round-trip local/global rotation, plus rectangular Gram-Schmidt;
* `local_frame_annulus_matches_analytic_inertial_couette` — 6x24 CPS4
  annulus, `LocalVelocityComponent` walls (`v_theta = 2` inner, `1` outer),
  pressure inner = 1; matches `v_theta = 1/r`, radial velocity ~0, mass
  conservation and the outward pressure rise;
* `rotating_annulus_body_force_matches_inertial_couette` — same annulus in a
  frame rotating at `omega = 4 rad/s`, walls `0` and `-3`, body force
  `CfdBodyForce::rotation(..., 4.0)`; matches `v_rel = 1/r - omega r` of the
  inertial solution (verifies both centrifugal and Coriolis terms);
* `uniform_body_acceleration_drives_plane_poiseuille_flow` — plane channel
  with `CfdBodyForce::gravity([1,0,0])` and zero end pressures; matches the
  analytic `u(y) = 0.5 y (1-y)` (peak `0.125`);
* `local_velocity_vector_is_rotated_node_by_node` — full `LocalVelocity` in a
  rectangular frame;
* `invalid_local_frames_are_reported` — zero cylindrical axis and negative
  `omega_squared`;
* `body_force_constructors_store_omega_and_direction`.

`tests/coucyl_deck.rs` (new):

* parses the real `test/coucyl.inp` (`*NODE`, `*ELEMENT`, `*NSET`,
  `*EQUATION`, `*TRANSFORM,TYPE=C`, `*BOUNDARY`), drives it through
  `CfdLocalFrame` + `LocalVelocityComponent` and compares the `Nrad` nodes with
  `test/coucyl.dat.ref`: velocity max difference **3.8e-3** (tangential
  relative ~2e-4, radial ~4e-3), pressure inner/outer `1.0 / 2.15` vs
  reference `1.0 / 2.44` (difference 0.34, the documented coarse-mesh
  pressure accuracy; the pressure rise is monotone and outward).  The radial
  `*EQUATION` pairs of `coucyl` connect the two z layers at the same (x,y),
  so their local frames coincide and the global component constraints passed
  to `CfdConstraint` are exact.

All tests in the crate are green (`cargo test -p ccx-cfd`), including the
previous pressure/energy/turbulence/extrapolation tests; `cargo clippy
--all-targets -p ccx-cfd` is clean and `cargo test -p ccx-solver -p ccx-cli
--no-fail-fast` is fully green.

## 3. Hooks for `ccx-solver`

1. **`*TRANSFORM` boundary conditions** in `fluid.rs::cfd_bcs`: for a
   transformed node, emit `CfdBc::LocalVelocityComponent` (one per local
   translational dof) with `CfdLocalFrame::Rectangular`/`Cylindrical` built
   from the transform (`*TRANSFORM` has the same `transformatrix.f` axes).
   Pressure dof 8 and temperature dof 11 are scalars: keep `CfdBc::Pressure`
   and `CfdBc::Temperature`.
2. **Local `*EQUATION`** in `fluid.rs::cfd_constraints` (needed for `couseg`,
   whose periodic equations connect different angles): for each term `(node,
   local dof, coef)` use `frame.axes_at(coords[node])[dof]` to obtain the
   global row; build the global `CfdConstraint`s (the caller may use the same
   pivot/row-reduction rule as `resolve_local_velocity`).  For `coucyl` the
   paired nodes have identical axes, so the existing same-component
   constraints already work.
3. **`*DLOAD` body loads**: in `fluid.rs`, convert element/set `CENTRIF` with
   `mx = xbody(1)` to `CfdBodyForce { omega_squared: mx, axis_point:
   xbody(2..4), axis_direction: xbody(5..7) }` (axis normalized in the
   solver); gravity/GRAV to `acceleration = bodyf` (magnitude-normalized
   direction times magnitude as `bodyfx`).  Call
   `solve_steady_with_body_force` / `solve_cfd_with_body_force`.  For an
   amplitude-dependent transient load evaluate the effective `omega_squared`
   per step.
4. **`*CFD,COMPRESSIBLE` / `SHALLOW WATER`** remain outside the incompressible
   solver and should be rejected as `Unsupported` before calling
   `solve_steady_advanced` (currently they reach the temperature solver).
5. **`poi2dturb` `.dat` size**: `ccx-io`/`ccx-cli` writes a one-line `.dat`
   for a deck with only `*NODE FILE`; the reference is empty.  Suppress the
   `.dat` body when there are no `*NODE PRINT`/`*EL PRINT` requests.

## 4. `poi2dturb` V3DF and `slant` (review, unchanged)

Confirmed with the rebuilt binary after this wave:

* `cou2d` and `couette5` still **pass**;
* `slant` still fails only the stale temperature reference block (wave 11
  §4: reference peak 0.1487 vs analytic 0.125; port peak 0.1295);
* `poi2dturb` `V3DF` remains `1.93e-3` (472 deviations total, including the
  pre-existing `VSTRES`/`PS3DF`/`TS3DF` deviations); the reasons are the
  lumped-mass/conservative-dt CBS discretization documented in
  `CFD_WAVE19_DECKS_AND_TURB.md` §3 (consistent mass and the source dt both
  destabilise the deck; the boundary-traction experiment improved the
  deviations but broke the open-end Couette tests);
* `coucyl`/`couseg` still fail through `ccx-rs` because `ccx-solver` has not
  yet been wired to the hooks above; the `coucyl_deck` test shows that the
  `ccx-cfd` side reproduces the deck once the translation is done.
