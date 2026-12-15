# Orthotropic elasticity / thermal expansion / NLGEOM integration

## Files

### `ccx-material`

* `src/orthotropic.rs` (new)
  * `OrthotropicElastic::{from_orthotropic, from_engineering_constants,
    from_anisotropic, from_d6, isotropic, d_matrix, rotated,
    equivalent_lame}`.
  * Symmetry and Cholesky positive-definiteness validation.
  * `Constitutive` implementation for the general 6x6 tensor.
* `src/voigt.rs`
  * `stress_transform`, `strain_transform`, `rotate_stress`, `rotate_strain`.
* `src/error.rs`
  * `MaterialError::InvalidElastic`.
* `src/lib.rs` — exports.

### `ccx-fem`

* `src/material.rs` (rewritten/extended)
  * `ElasticModelKind::{Isotropic, Orthotropic, EngineeringConstants,
    Anisotropic}`, `elastic_model_kind`.
  * `d6_at`, `d6_oriented`, `d6_at_oriented`.
  * oriented plane-stress/strain matrices, plane-stress condensation from the
    full 3D tensor.
  * `thermal_expansion` / `thermal_strain` with iso/ortho/aniso tables and
    `*ORIENTATION`.
  * Backward compatibility: `elastic_params` remains isotropic-only;
    `d6`/`plane_*` keep their old signatures.
* `src/lib.rs` — error variant `InvalidElasticData`, exports, element routines
  pass `ElementContext::orientation` to the material matrices.
* `tests/anisotropic.rs` (new) — analytic orthotropic tests.
* `Cargo.toml` — path dependency on `ccx-material`.

### `ccx-solver` (minimal call sites, reported)

* `src/nonlinear.rs`
  * uses `ccx_fem::material::d6_at_oriented` for every elastic point,
  * uses `ccx_fem::material::thermal_strain` (anisotropic/oriented),
  * general `F_th` (symmetric with off-diagonal thermal shear) in NLGEOM,
  * general plane-stress `e33` coefficients,
  * isotropic equivalent for the von Mises/Norton fallbacks when the elastic
    tensor is non-isotropic,
  * sparse Newton linear-solve errors mapped to `NlError`, plus the new
    orthotropic thermal regression test.

## Source conventions reproduced

* `../src/elastics.f`: `TYPE=ORTHO` is nine `D` constants, engineering
  constants use the `un21/un31/un32/gam` expressions (including
  `gam = 1/(...)`).
* `../src/anisotropic.f`: 21 constants in tensor-index order; normal/shear
  coupling entries are **not** doubled in engineering Voigt (`C1112 gamma`).
* `../src/linel.f`: stiffness/stress assembly with `fxy = 2 e12`.
* `../src/transformatrix.f`: columns of `R` are the local axes;
  `C' = R C R^T`, implemented as `S D S^T` with the engineering-stress Voigt
  transform and `T` (engineering strain) for thermal strain.
* `../src/materialdata_me.f`: temperature interpolation with first/last clamp;
  thermal tensor rotation (lines 433–465).
* `../src/calcmechstrain.f`: NLGEOM split `F_mech = F F_th^-1`, full symmetric
  `F_th` for anisotropic expansion.
* `../src/incplas.f` remains approximated by the Hencky/log-strain J2 model;
  pure orthotropic elasticity is exact.

## Tests

* `cargo test -p ccx-fem -p ccx-material` — all green (21 + 7 + 6 + 3 + 8 + 3
  + 9 + 4 + 5 + 7 + 9 tests).
* `cargo test -p ccx-solver --lib` — 53 green, including
  `restrained_orthotropic_thermal_expansion_nlgeom`.
* `cargo test -p ccx-cli` — green.
* `cargo clippy -p ccx-fem -p ccx-material --all-targets -- -D warnings` —
  clean.
* Analytic coverage: uniaxial orthotropic constants, 90°/30° rotated axes,
  rigid-rotation invariance of stress/energy, engineering-constants
  equivalence (compliance), plane-stress `szz = 0`, anisotropic thermal tensor
  rotation/shear doubling, temperature-table interpolation, positive-definite
  validation, `aniso` deck constants.

## Deck results (direct `ccx-rs`, datcheck semantics)

| deck | before | after |
|---|---|---|
| `aniso` | Unsupported | exit 0; `.dat` identical to reference |
| `tensor_elastic_full` | Unsupported (non-isotropic expansion) | exit 0; displacements/forces match, stresses ~1 % |
| `tensor_elastic_rotated` | Unsupported | exit 0; same as above |
| `anipla` | Unsupported | exit 0; magnitude differs because `*VISCO` time integration is still absent (our time 1.0 vs reference 0.1) |
| `anipla2`–`anipla4` | Unsupported | run, but the isotropic-equivalent orthotropic plasticity does not converge at the first increment |
| `anipla5`, `anipla_nl_*` | Unsupported | run, still blocked by `*VISCO`/approximate orthotropic plasticity |
| `planestress3dsens` | Unsupported | still classified for `*SENSITIVITY` (outside these crates) |

`ccx-regression` still labels `aniso`/`anipla*` as Unsupported because its
`features.rs` scans the deck text; that classification must be dropped by the
integrator. The solver itself now accepts these decks.

## Remaining gaps

1. `ccx-input` still maps `TYPE=ORTHO` and `TYPE=ANISOTROPIC` to
   `ElasticType::Isotropic`; `ccx-fem` classifies by constant count as a
   workaround. A parser fix (recognise `ORTHO`/`ANISOTROPIC`) is still
   desirable.
2. `*EXPANSION, ZERO=` is not stored, so `Tref = 0` is assumed.
3. Exact `ortho_plas.f` (anisotropic yield/return) and anisotropic creep are
   not implemented; the nonlinear driver uses a volume-averaged isotropic
   equivalent for von Mises/Norton. This is why `anipla2`–`anipla5` still do
   not converge.
4. `*VISCO` time integration is missing, so `anipla` runs as a single static
   increment.
5. `ccx-regression` feature classification and DAT block ordering
   (`tensor_elastic_*` writes displacements before stresses) are outside this
   crate's ownership.
6. `C3D8R` still has no hourglass control, which can produce the singular
   tangent seen in `anipla_nl_st`.
