# Oleada 7 — contratos (XFEM, remallado, campos aleatorios)

Reglas: `AGENT_GUIDE.md` + `AUTONOMY.md`. rustc/cargo 1.100, edition 2024,
cubecl solo GPU opcional, no adivinar (fuente primaria `../src`, `../test`,
`../doc`), cero warnings, sin `unsafe`, sin `panic!` por datos de usuario. Un
crate, un agente. No tocar crates ajenos ni `ccx-model`/`ccx-input`.

---

## 1. `ccx-xfem` — grietas y campos enriquecidos

Referencias: `src/xfem*.f` (`ls ../src | grep -i xfem`), `src/crack*.f`,
`src/*cracklength*.f`, `src/stressintensity*.f`, `src/jintegral*.f`,
`src/attach_1d_cracklength.f`, `doc/CalculiX.tex` (XFEM); decks `crackII*`,
`sensitivity_*`, `beamcr*`.

```rust
pub struct CrackSegment { pub start: [f64;3], pub end: [f64;3], pub normal: [f64;3] }
pub struct Crack { pub segments: Vec<CrackSegment> }
pub struct LevelSet { pub phi: Vec<f64>, pub psi: Vec<f64>, pub tip_nodes: Vec<usize> }
pub struct XfemOptions { pub enrichment_radius: f64, pub heaviside: bool, pub tip_enrichment: bool }
pub enum XfemError { /* thiserror */ }

pub fn signed_distance(coords: &[[f64;3]], crack: &Crack) -> Result<Vec<f64>, XfemError>;
pub fn level_sets(coords: &[[f64;3]], crack: &Crack, opts: &XfemOptions)
    -> Result<LevelSet, XfemError>;
pub fn enriched_nodes(coords: &[[f64;3]], level: &LevelSet, opts: &XfemOptions) -> Vec<usize>;
pub fn heaviside(d: f64) -> f64;                       // H(d) = 1 si d>0, 0 si d<0
pub fn tip_functions(d: &[f64;2]) -> [f64;4];          // sqrt(r)[sin,cos,sin,cos] (theta/2)
pub fn stress_intensity(stress: &[[f64;6]], coords: &[[f64;3]], crack: &Crack,
                        young: f64, poisson: f64, plane: PlaneKind)
    -> Result<[f64;2], XfemError>;                    // K_I, K_II (integral de interacción)
pub fn j_integral(stress: &[[f64;6]], strain: &[[f64;6]], coords: &[[f64;3]],
                  crack: &Crack, young: f64, poisson: f64) -> Result<f64, XfemError>;
pub fn propagate(crack: &Crack, k: [f64;2], angle_rule: CrackAngle, increment: f64)
    -> Result<Crack, XfemError>;
pub enum PlaneKind { Stress, Strain }
pub enum CrackAngle { MaximumHoop, MaximumEnergyRelease }
```

Requisitos: distancias con signo robustas, enriquecimiento Heaviside + punta,
integral J/interacción con dominio anular (peso `q`), factores de intensidad a
partir de `K_I = sqrt(J E')`, criterio de propagación (ángulo de máxima tensión
circunferencial), actualización de la grieta. Tests: grieta lateral en modo I
vs `K_I = sigma sqrt(pi a) F(a/W)` (2 %), J-independencia del camino (1 %),
nivel de conjunto de signos, funciones de punta, propagación con ángulo
conocido, errores. Documenta las simplificaciones (sin enriquecimiento de
contacto ni grietas múltiples si no las cubres).

---

## 2. `ccx-remesh` — estimadores de error y remallado

Referencias: `src/errorestimator.f`, `src/*refine*.f`, `src/writerefinemesh.f`,
`src/calinput_rfn.f`, `doc/CalculiX.tex` (error estimation/refinement); decks
`*rfn*`, `refine*`.

```rust
pub struct ElementError { pub element: usize, pub absolute: f64, pub relative: f64 }
pub struct ErrorEstimate { pub elements: Vec<ElementError>, pub global: f64,
                           pub relative_global: f64 }
pub enum ErrorNorm { Energy, VonMises }
pub fn zienkiewicz_zhu(model: &Model, results: &[StepResult], norm: ErrorNorm)
    -> Result<ErrorEstimate, RemeshError>;
pub fn refine(model: &Model, estimate: &ErrorEstimate, target: f64)
    -> Result<Model, RemeshError>;
pub fn refine_uniform(model: &Model, levels: usize) -> Result<Model, RemeshError>;
pub fn write_rfn_mesh(path: &Path, model: &Model, estimate: &ErrorEstimate, target: f64)
    -> std::io::Result<()>;
```

Requisitos: recuperación de tensiones por parches (ZZ) por elemento/nodo,
norma de energía `||e||^2 = sum int (s* - s)^T D^-1 (s* - s)`, refinamiento de
tetraedros (split rojo 1→8) y hexaedros (1→8), conformidad en la interfaz
(documenta si se usa transición o se refina en bloque), conservación de
regiones/materiales. Tests: campo lineal → error cero, tasa de convergencia
`||e|| ∝ h^p` en un problema con singularidad (L-shape, orden ≈0.5 con
tolerancia), refinamiento de un tet/hex (volumen conservado, conectividad
válida, ids nuevos), `.rfn` conforme al formato de CalculiX, errores.

---

## 3. `ccx-random` — campos aleatorios

Referencias: `src/randomfield*.f`, `src/condrandomfield.f`,
`src/writerandomfield.f`, `src/precondrandomfield.f`, `doc/CalculiX.tex`
(random fields); decks con `*RANDOM FIELD` si existen.

```rust
pub enum Covariance {
    Exponential { variance: f64, correlation_length: f64 },
    Gaussian { variance: f64, correlation_length: f64 },
    Spherical { variance: f64, correlation_length: f64 },
    Nugget { variance: f64, nugget: f64 },
}
pub struct KlExpansion { pub eigenvalues: Vec<f64>, pub modes: Vec<Vec<f64>>, pub mean: Vec<f64> }
pub enum RandomError { /* thiserror */ }
pub fn covariance_matrix(coords: &[[f64;3]], cov: &Covariance) -> Vec<f64>;
pub fn kl_expansion(cov: &[f64], n: usize, n_modes: usize, tol: f64)
    -> Result<KlExpansion, RandomError>;
pub fn sample(kl: &KlExpansion, std_normal: &[f64]) -> Vec<f64>;
pub fn sample_seeded(kl: &KlExpansion, seed: u64, n_realisations: usize) -> Vec<Vec<f64>>;
pub fn conditional(kl: &KlExpansion, coords: &[[f64;3]], measured: &[(usize, f64)])
    -> Result<Vec<f64>, RandomError>;      // kriging simple
pub fn write_field(path: &Path, model: &Model, values: &[f64]) -> std::io::Result<()>;
```

Requisitos: matriz de covarianza simétrica definida no negativa (añade jitter
controlado), descomposición espectral (Jacobi) ordenada, truncamiento por
energía, generador normal determinista (Box-Muller con LCG/xoshiro propio),
media/varianza muestral correctas, condicionamiento por kriging. Tests:
covarianza PSD y simétrica, reconstrucción KL (error de traza < 1 %), media y
desviación de 10.000 muestras (2 %), reproducibilidad por semilla,
condicional que respeta los valores medidos, independencia de la rotación,
errores (n_modes > n, covarianza no PSD sin jitter, dimensión).

---

## 4. Integración de procedimientos (agente integrador, no crate nuevo)

Dueño temporal de `ccx-solver`, `ccx-cli`, `ccx-io` y `ccx-regression`.
Objetivo: que el binario resuelva `*HEAT TRANSFER`, `*FREQUENCY` y
`*DYNAMIC` además de `*STATIC`, y escriba sus salidas.

* Mapear `Model` → `ccx_heat::HeatModel` (conductividad/ρ/cp/espesor, BCs de
  temperatura `*BOUNDARY` dof 11/0, `*CFLUX`, `*DFLUX`, `*FILM`,
  `*RADIATE`, temperatura inicial) y llamar `ccx_heat::solve_steady|transient`.
  Guardar `NodalResults::temperatures` y los flujos en
  `IntegrationPointResult.stress[0..3]` (documentado), y escribir los bloques
  NT/HFL en `.dat` con el formato de `../test/oneel20*.dat.ref`.
* `*FREQUENCY`: usar `solve_frequency`, escribir el bloque de autovalores/
  frecuencias de CalculiX (ver `freq_test.dat.ref`, `spring3.dat.ref`) y, si
  el deck lo pide, los modos en `.frd`.
* `*DYNAMIC`: ensamblar masa con `assemble_mass`, amortiguamiento Rayleigh de
  `*DAMPING`/material, condiciones iniciales de velocidad, integrar con
  `ccx_dynamics::newmark` (implícito) o `central_difference` (explícito), y
  emitir un `StepResult` por incremento con `time` correcto.
* `*BUCKLE`: si es viable, autovalores del problema `(K + λ K_geo)`; si no,
  error claro documentado.
* CLI: dispatch por `step.procedure`, tiempos acumulados, `.sta`/`.cvg` si el
  deck los pide, y `--procedure` override.
* Golden tests nuevos: `oneel20df`, `oneel20cf`, `oneel20fi`, `oneel8ra`
  (térmicos), `spring3` (frecuencia), `dyncube`/`beamdynamic` si es viable
  (si no, documentar y usar un caso de 1 GDL).
