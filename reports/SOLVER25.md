# Solver wave 25 — modal eigensolver and large-NLGEOM performance

Scope: `rust/crates/ccx-solver` and `rust/crates/ccx-cli`.
No change to `ccx-model`, `ccx-input`, the element crates, `ccx-io`,
`ccx-regression`, `../src`, `../test`, `../doc`, the manifest or
`ccx-solver/src/expand_integration.rs`.

## 1. What changed

### Sparse block subspace eigensolver (`frequency.rs`)

Above 400 independent dofs the frequency driver no longer builds the dense
`free × independent` transformation and calls the dense O(n³)
`generalized_eigen`.  It builds the sparse reduced `K_r = Tᵀ K T` and
`M_r = Tᵀ M T` (triple loop over the stored nonzeros and the MPC columns),
factorises `K_r` **once**, and runs a block subspace iteration:

```text
Z = (K_r)^-1 M_r Q            (same factor, every column/iteration)
M-orthonormalise Z
small dense Rayleigh–Ritz:  Zᵀ K Z, Zᵀ M Z
Q = Z S
```

The small system keeps the dense Jacobi core of `ccx-dynamics`; only the
`block × block` problem is dense.  `K_r` is factored with a progressive
shift (`0`, then `1e-8 … 1`) so singular cyclic/free-free sectors still
factor; the shift does not change the Ritz values because the Rayleigh–Ritz
projection uses the original `K`.  `M_r` gets the same `1e-10` massless
diagonal floor as the dense path.

### Modified Newton for large elastic NLGEOM

For a purely elastic `NLGEOM` step with more than 3000 dofs (and no contact,
gap or line search) the nonlinear driver now reuses the sparse factorisation
across Newton iterations instead of re-factoring the 3-D mesh at every
iteration.  Small models and all contact/plastic/hyperelastic steps keep full
Newton, so the `spring3` golden sign convention is unchanged.

### First fixes found while profiling

* The reduced sparse `K`/`M` must add each unordered `(i,j)` contribution
  once; the first version double-counted off-diagonals (2×), which was
  detected against the dense congruence.
* The initial block is deterministic (LCG) and M-orthonormalised; convergence
  is on the first `nev` Ritz values (`1e-6` relative).

## 2. Timeout decks — before / after

Measured with the debug binary, `--no-frd --no-dat` (the solve is the
bottleneck; full output adds <1 s on `segment`/`rotor`):

| deck | before | after |
|---|---:|---:|
| `segment` | **>1200 s** | **56.6 s** (full 57.0 s) |
| `segmentbeam` | >1200 s | 57.9 s |
| `segmentbeam2` | >1200 s | 57.9 s |
| `segmentface` | >1200 s | 59.1 s |
| `segmentmass` | >1200 s | 59.3 s |
| `segmentnum` | >1200 s | 59.2 s |
| `segdyn` | >1200 s | 6.8 s |
| `segststate` | >1200 s | 5.7 s |
| `beamdy7` | >1200 s | 3.2 s |
| `chanson1` | >1200 s | 0.004 s |
| `rotor` | >1200 s | **122.3 s** (full 122.6 s) |
| `rotor3` | >1200 s | 116.3 s |
| `sens_freq_disp_cyc_explicit` | >1200 s | 5.7 s, solver error |
| `sens_freq_disp_cyc_implicit` | >1200 s | 5.7 s, solver error |
| `thread` | >1200 s | still **>700 s** |
| `metalforming` | >1200 s | still **>700 s** |

So 14 of the 16 timeout decks now finish inside the 1200 s budget; 10 of them
finish in under two minutes.

`thread`/`metalforming` are not eigensolver-bound: they spend the whole time
in the **first nonlinear increment** (contact + pretension for `thread`,
forming contact for `metalforming`) and do not converge inside 700 s.  They
need the contact active-set/proximal work, not more factorisation reuse.

## 3. Numerical caveats

* `segment*` now finish, but `*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX`
  (nodal-diameter selection) is still not applied: the port's
  `ccx_cyclic::cyclic_equations` builds the in-phase (`k=0`) sector
  constraints, so the subspace finds the sector's spurious low modes instead
  of the reference nodal-diameter modes.  The decks move from timeout/error
  to a numeric fail; the cyclic mode selection is the next step.
* `rotor`'s third step is `*COMPLEX FREQUENCY,CORIOLIS`, which the parser
  currently maps to a static solve; its 122 s includes that static step, not
  a complex eigenproblem.
* `sens_freq_disp_cyc_*` no longer time out but exit with a solver error.

## 4. Tests / quality

* `cargo test -p ccx-solver -p ccx-cli`: all green (92 solver lib, 13 API,
  5 coupling/tie, 28 CLI incl. `spring3` golden, 16 expansion, 39
  integration, 4 + 15 and doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli -p ccx-expand`: no
  warnings from these crates (only the pre-existing workspace-manifest
  lints).
* `cargo fmt` applied.

## 5. Remaining

1. `thread`/`metalforming`: contact active-set/proximal convergence.
2. Cyclic nodal-diameter selection for `segment*` (complex/Fourier sector).
3. Complex frequency (`*COMPLEX FREQUENCY,CORIOLIS`) for `rotor*`.
4. `shell3` layer hourglass, `membrane3` middle-node FORC, sensitivity
   `*FEASIBLE DIRECTION`/`DFDNFIL`.
