# CFD wave 8 — integration-point `SVF` and incremental pressure (ccx-cfd)

Owner: subagent for `rust/crates/ccx-cfd`.  Only `ccx-cfd` (`src/` and
`tests/`) and this report were edited.  No `../src`, `../test`, `../doc`,
workspace manifest or other crate was modified.

## 1. Files changed

* `rust/crates/ccx-cfd/src/types.rs`
  * new `CfdStressPoint` (`element`, `point`, `stress[6]`),
  * new `CfdResult::stress_points`.
* `rust/crates/ccx-cfd/src/solver.rs`
  * pressure step rewritten to the **increment** form of equation (97) of
    `doc/CalculiX.tex`,
  * `stress_at_point` / `integration_point_stress` helpers,
  * new public `integration_point_stress(mesh, props, velocities)`,
  * theta-weighted velocity correction.
* `rust/crates/ccx-cfd/src/lib.rs`
  * re-export `CfdStressPoint` and `integration_point_stress`,
  * module documentation (SVF, incremental pressure, remaining outlet mode).
* `rust/crates/ccx-cfd/tests/stress.rs` — **new**.
* `rust/crates/ccx-cfd/tests/reference_decks.rs` — **new**.

## 2. New public API

```rust
/// Viscous stress at one element integration point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdStressPoint {
    pub element: usize,      // 0-based index in CfdMesh::etypes
    pub point: usize,        // 0-based integration-point index
    pub stress: [f64; 6],    // [sxx, syy, szz, sxy, sxz, syz]
}

pub struct CfdResult {
    // ... existing fields ...
    pub stress_points: Vec<CfdStressPoint>,
}

pub fn integration_point_stress(
    mesh: &CfdMesh,
    props: &CfdProperties,
    velocities: &[[f64; 3]],
) -> Result<Vec<CfdStressPoint>, CfdError>;
```

The component order is the one of `src/calcstressheatfluxfem.f` and the
`SVF` header of `src/printoutintfluidfem.f`
(`sxx syy szz sxy sxz syz`).  It differs deliberately from the existing nodal
`CfdResult::stress`, which keeps the `VSTRES` FRD order
`[sxx, syy, szz, sxy, syz, szx]`; both orders are documented in the types.
The standalone function computes the laminar field; `CfdResult::stress_points`
includes the turbulence stress/`-2/3 rho k` term of a turbulent run.

`ccx-solver` was not changed (ownership).  `CfdResult::stress_points` is the
data the integrator must copy into the `.dat` `SVF` writer; the existing nodal
`stress` path is unchanged.

## 3. Source references and conventions

* `src/calcstressheatfluxfem.f`: `sti(1..6)` = `sxx,syy,szz,sxy,sxz,syz`,
  `t = mu (grad u + grad u^T)`, plus the turbulent `mu_t` stress and
  `-2/3 rho k delta_ij`.
* `src/printoutintfluidfem.f`: `SVF` rows are
  `(elem, integ.pnt., stx(1..6))`; `couette5.dat.ref` has 20 x 8 = 160 rows.
* `src/e_c3d_prhs.f` + `src/applybounp.f`: the pressure unknown is the
  **increment** `dp = p^{n+1} - p^n`, with `dp = p_bc - p^n` at a pressure
  SPC and `dp = 0` after convergence.
* `src/e_c3d_v1rhs.f` / `src/e_c3d_v2rhs.f`: the pressure gradient is split
  between the step-1 `bb` term (`p^n`) and step 3 (`dp`).
* `src/solveeq.c`: the velocity sub-systems use the **consistent** mass matrix
  iterated with a lumped preconditioner.  The port keeps its documented
  lumped-mass approximation (see §6).
* `doc/CalculiX.tex` equation (97) with `theta1 = theta2 = 1`.

## 4. Before/after values (full decks, `ccx-rs`)

| deck | block | before | after |
|---|---|---:|---:|
| `couette5` | velocity max diff | 3.1698e-3 | **4.0e-7** |
| `couette5` | `SVF` rows | **0 (missing)** | **160** |
| `couette5` | first element `sxy` (ref 3.849998) | — | 3.849998 ± 0.02 |
| `couette5` | last element `sxy` (ref −1.849998) | — | −1.849998 ± 0.02 |
| `cou2d` | velocity max diff (whole domain) | 0.1932 | 0.1932 |
| `cou2d` | interior velocity (excl. last 1.2) | — | < 2e-2 |
| `slant` | velocity max diff (whole domain) | 0.1517 | 0.1517 |
| `slant` | interior velocity (excl. last 1.2) | — | < 2e-2 |
| `poi2dturb` | freestream/wall `TURB3DF` | matches source | unchanged |

`couette5` (pressure-driven, non-uniform pressure boundaries `Nin=1`,
`Nout=1.6`) is now reproduced to print precision.  This is the direct effect of
solving the pressure **increment** with `dp = 0` on the pressure-Dirichlet
nodes instead of solving the absolute pressure with absolute Dirichlet values
and correcting with it.

`cou2d`/`slant` still carry the odd-even outlet mode discussed in §6; their
interior nodes match `test/*.dat.ref` within 2 %.

## 5. Tests added

`tests/stress.rs`

* `couette5_svf_matches_the_reference_integration_point_values` — reads the
  real `../test/couette5.inp` (nodes, elements, `*NSET`, `*EQUATION`),
  solves the deck, checks the node-2 velocity (`0.8075001`) and the first/last
  element `SVF` values of `couette5.dat.ref`, and cross-checks the additive
  `integration_point_stress` against `CfdResult::stress_points`.
* `linear_shear_has_the_reference_component_order` — unit cube, `u=(y,0,0)`,
  `mu=3`; every integration point must be `[0,0,0,3,0,0]` in the source order.

`tests/reference_decks.rs`

* `cou2d_interior_matches_the_reference_and_conserves_mass` — builds the real
  deck, compares the interior velocity block with `cou2d.dat.ref`, checks
  `net_outflow < 1e-3`, the per-integration-point `SVF` count and the interior
  shear `sxy ≈ 1`.
* `slant_interior_matches_the_reference_and_conserves_mass` — same for the
  slanted mesh and `slant.dat.ref`.
* `couette5_velocity_now_matches_the_reference_to_print_precision` — regression
  guard for the incremental pressure change (`max diff < 1e-5`).

Existing convergence, mass-conservation (`theta = 0.5` included), Couette,
Poiseuille, cavity, thermal, turbulence and error tests remain green.

Commands run:

```text
cargo test -p ccx-cfd                             # all green
cargo clippy --all-targets -p ccx-cfd             # clean
cargo test -p ccx-solver -p ccx-cli               # all green
```

(`cargo` prints only the pre-existing workspace-manifest “unused workspace
dependency” warnings, which are outside this crate.)

## 6. Remaining limitations / rejected experiments

* **`cou2d`/`slant` outlet mode.**  A whole pressure-Dirichlet outlet plane
  with free velocity leaves an odd-even normal-velocity correction in the last
  element (up to ~0.19 on `cou2d`, ~0.15 on `slant`).  The interior is correct
  and globally mass-conserving.  Experiments that were tried and rejected:
  * consistent mass in step 1 and/or step 3 (`src/solveeq.c`): step 1 becomes
    unstable with the lumped-stability auto time step; step 3 alone leaves the
    outlet mode and adds cost.
  * a single pressure-reference node: reduces the normal velocity to ~0.027
    but produces a large spurious pressure range (`-0.6 … 2.6`, reference 1).
  * zeroing the tangential or the whole velocity correction on pressure nodes:
    worse (`|v|` up to 0.25).
  * using only the momentum velocity at the outlet (`theta` extrapolation):
    worse, as already noted in `CFD_WAVE7.md`.
* **Lumped velocity mass.**  The port still uses the lumped mass for steps 1
  and 3 (`src/e_c3d_vlhs.f`/`src/solveeq.c` use a consistent matrix).  This is
  the documented deviation; it is what keeps the explicit CBS update stable
  with the conservative automatic step of `src/compdt.f`.
* **Energy equation.**  The steady energy equation is the incompressible
  reduction `rho cp u.grad T = div(k grad T) + Phi`; the enthalpy/pressure-work
  term of `src/e_c3d_v1rhs.f` (`enthalpy = ... (vcon(0)+p)`) is not included.
  This leaves `couette5` temperature at `max diff 1.5e-3` (ref block max
  1.371), just around the `datcheck` 1e-3 relative threshold.
* **Turbulence periodic MPCs.**  `k`/`omega` `*EQUATION`s are still not
  applied (the reference turbulent deck has none); wall nodes get
  `k = 0`, `omega = 800 mu/(rho y_wall^2)` and freestream nodes get
  `k_inf`, `omega_inf` from `*VALUES AT INFINITY`.  Outlet nodes listed in
  `FREESTREAM SURFACE` are handled by the same path.
* **`poi2dturb`.**  No `.dat.ref` exists (empty file); the `TURB3DF` FRD values
  remain within the wave-7 bounds (freestream/wall exact, first near-wall
  layer 16–39 % on `K`/`OM`).  The SST run still converges and conserves mass.
