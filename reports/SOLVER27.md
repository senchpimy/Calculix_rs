# Solver wave 27 — explicit contact first-step diagnosis and proximal path

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. Load vector `*DLOAD 2,P5,100` — correct

For `contact15` element 2 (`P5` on the 0.5 × 0.5 top face, area 0.25):

```text
node 23 z -6.25
node 24 z -6.25
node 27 z -6.25
node 28 z -6.25
total     -25.0
```

The pressure is on the top face, directed down, and the four consistent
corner loads are exact.  The first-output deficit is **not** the load.

## 2. Consistent vs lumped mass

The explicit driver uses the consistent reduced mass.  Replacing it by the
row-sum lumped mass made the first output **smaller**:

| mass | first `u_z` |
|---|---:|
| reference | `-4.8077e-5` |
| consistent (current) | `-3.2051e-5` |
| row-sum lumped | `-1.6026e-5` |

So the current consistent mass is the closer choice; CalculiX's explicit
`xmass` is not the row-sum of the port's consistent mass for this mesh.

## 3. Initial predictor

The first output is the first increment (`dt = 2.5e-8`).  The central
difference predictor is

```text
u_{-1} = u_0 - dt v_0 + 0.5 dt² a_0
a_0    = M^{-1}(F_0 - C v_0 - K u_0)
```

The reference first step is 1.5× the port's.  This is a first-step /
effective-mass factor, not the contact active set: the penalty and proximal
paths give exactly the same first output.  The next step is to compare the
port's first-step equation with `dyna.c`'s `a_0`/`u_{-1}` and the explicit
`xmass` distribution at the loaded face.

## 4. Proximal path (integrated)

`dynamic.rs` now dispatches `ccx_contact::evaluate_massless_proximal` for
pure `TYPE=MASSLESS` jobs:

* `MasslessPartition` from the contact slave blocks;
* dense global `K`/`M` (guarded to `ndof <= 5000`);
* `U_b` correction written back into the central-difference state, with the
  boundary velocity from `(U_b - U_b^{prev})/dt`;
* no penalty force for a pure massless job.

Before/after:

| deck | before | after |
|---|---|---|
| `contact15` | FRD `2.6e6 %`, DAT `5.6e4 %` | FRD **`1.1e6 %`**, DAT **`2.1e4 %`** |
| `contact16` | FRD `4.1e6 %`, DAT `6.1e3 %` | FRD **`1.7e6 %`**, DAT **`3.9e3 %`** |
| `contact17` | FRD `4.1e6 %` | FRD **`1.7e6 %`** |
| `contact19` | FRD `3.9e3 %` | FRD **`2.1e3 %`** |
| `contact3` golden | PASS | **PASS** |
| `dyncubeexp` | PASS | **PASS** |

The proximal path halves the contact FRD error but the displacement sequence
still fails (21–33 %).  The first increment is the same with penalty and
proximal, so the remaining error is in the explicit first-step
mass/predictor, not the contact law.

## 5. Other priorities

* **Cyclic**: `*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX` is not exposed by the
  parser; the phase (`e^{i 2π k/N}`) equations were not implemented.
  `segment*` no longer times out (`SOLVER25`) but its modes remain the sector
  in-phase ones.
* **Complex frequency**: `*COMPLEX FREQUENCY,CORIOLIS` still maps to a static
  step.
* **`thread`/`metalforming`**: still >700 s, first-increment non-convergence.
* **`shell3`/`membrane3`/sensitivity**: unchanged.

## 6. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI golden, 16 expansion, 39 integration, 4 + 15 and
  doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.
