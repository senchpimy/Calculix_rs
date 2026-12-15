# Oleada 2 — contratos de crates

Reglas generales: leer `AGENT_GUIDE.md` (versión Rust 1.100 / edition 2024,
cubecl solo para GPU opcional, no adivinar, usar `../src` y `../test` como
referencia, no tocar crates ajenos). Cada crate es nuevo y se implementa en
`rust/crates/<nombre>/`. Compila y prueba con `cargo test -p <nombre>` (cargo
1.100 por defecto; `cargo +1.95.0` como reserva).

Estilo/API de referencia: `ccx-fem` (`ElementContext`, `FemError`,
`element_stiffness`, `element_results`, `pressure_vector`, `dofs_per_node`) y
`ccx-model` (tipos compartidos). Los errores se devuelven con `thiserror`;
nada de `panic!` por datos de usuario. `#![forbid(unsafe_code)]`.

---

## 1. `ccx-beam` — vigas B21/B22/B31/B32

Referencias originales: `../src/beamgeneralsections.f` (propiedades de
sección), `../src/beamextscheme.f`, `../src/beammpc.f`, `../src/beamintscheme.f`,
teoría en `../doc/CalculiX.tex`. Referencias de resultados:
`../test/b31*.dat.ref`, `../test/beampl.dat.ref`, `../test/beam8p*.dat.ref`,
`../test/beamd*.dat.ref`, `../test/beamt*.dat.ref`.

```rust
pub struct BeamSectionProps {
    pub area: f64,
    pub i11: f64,  // bending about local axis 1
    pub i22: f64,  // bending about local axis 2
    pub i12: f64,  // product of inertia
    pub j: f64,    // torsion constant
    pub shear_k1: f64,
    pub shear_k2: f64,
}
impl BeamSectionProps {
    pub fn rectangular(width: f64, height: f64) -> Self;
    pub fn circular(radius: f64) -> Self;
    pub fn pipe(outer_radius: f64, inner_radius: f64) -> Self;
    pub fn from_thickness(t: [f64; 2]) -> Self; // compatibilidad *BEAM SECTION
}
pub struct BeamContext<'a> {
    pub etype: ElementType,         // B21/B22/B31/B32/B31R/B32R
    pub coords: &'a [[f64; 3]],     // 2 nodos (B31/B21, B3*R) o 3 (B32/B22)
    pub props: &'a BeamSectionProps,
    pub material: &'a Material,     // E y nu isotrópicos
    pub axis1: Option<[f64; 3]>,    // dirección local 1 (n1); None => automática
    pub axis2: Option<[f64; 3]>,    // dirección local 2 (n2) opcional
}
pub enum BeamError { /* thiserror: nodos, material, orientación, degenerado */ }
pub fn dofs_per_node(etype: &ElementType) -> usize;   // 6
pub fn local_axes(ctx: &BeamContext<'_>) -> Result<[[f64; 3]; 3], BeamError>; // R: columnas = ejes locales
pub fn stiffness(ctx: &BeamContext<'_>) -> Result<Vec<f64>, BeamError>;  // 12x12 (B31) / 18x18 (B32)
pub fn results(ctx: &BeamContext<'_>, u_local: &[f64]) -> Result<Vec<ccx_model::IntegrationPointResult>, BeamError>;
pub fn mass(ctx: &BeamContext<'_>) -> Result<Vec<f64>, BeamError>;
pub fn body_force(ctx: &BeamContext<'_>, b: [f64; 3], density: f64) -> Result<Vec<f64>, BeamError>;
```

Requisitos:

* Orden de gdl por nodo: `[u1,u2,u3,θ1,θ2,θ3]` (traslaciones globales,
  rotaciones globales), nodo mayor / gdl menor.
* B31/B21: viga de 2 nodos con cortante (Timoshenko), integración 1 o 2 puntos;
  usa los factores de corrección `shear_k1/k2` de CalculiX (por defecto 5/6 en
  rectangular; documenta el valor si CCX usa otro). B32/B22: 3 nodos
  (cuadrática, 18x18) consistente con `../src/beamgeneralsections.f`.
* Para cada tipo, la matriz debe tener exactamente 6 modos de cuerpo rígido
  nulos (3 traslaciones + 3 rotaciones) y ser simétrica.
* `results` devuelve puntos de integración con coordenadas globales,
  deformación y tensión axial/flexión/torsión en el orden de 6 componentes de
  `ccx_model::IntegrationPointResult` (usa la fibra de la sección si CCX
  imprime varios puntos por sección; documenta la convención).
* `body_force`: carga consistente `ρ·A·L` en traslaciones (incluye el término
  de rotación si la formulación lo requiere; documenta).
* Tests: viga en voladizo con carga puntual (flecha `FL³/3EI` + corrección por
  cortante), torsión pura `TL/(GJ)`, tracción `FL/(EA)`, modos rígidos,
  simetría, suma de filas ≈ 0, masa total `ρAL`, y comparación de la flecha de
  un caso de `../test/b31.inp`/`beampl.inp` con su `.dat.ref` si es posible
  (puedes construir el modelo a mano; no necesitas el solver).

---

## 2. `ccx-shell` — láminas S3/S4/S4R/S6/S8/(S8R)

Referencias: `../src/shellsections.f`, `../src/norshell3.f`, `../src/norshell4.f`,
`../src/norshell6.f`, `../src/norshell8.f`, teoría en `../doc/CalculiX.tex`.
Referencias de resultados: `../test/shell1*.dat.ref`, `shell5*.dat.ref`,
`shell7*.dat.ref`, `plate.dat.ref`.

```rust
pub struct ShellContext<'a> {
    pub etype: ElementType,        // S3/S4/S4R/S6/S8/S8R
    pub coords: &'a [[f64; 3]],
    pub thickness: f64,
    pub material: &'a Material,    // E, nu isotrópicos
    pub axis1: Option<[f64; 3]>,   // primera dirección local en el plano
}
pub enum ShellError { /* thiserror */ }
pub fn dofs_per_node(etype: &ElementType) -> usize; // 6
pub fn local_axes(ctx: &ShellContext<'_>) -> Result<[[f64; 3]; 3], ShellError>;
pub fn stiffness(ctx: &ShellContext<'_>) -> Result<Vec<f64>, ShellError>;  // S3 18x18, S4 24x24, S6 36x36, S8 48x48
pub fn results(ctx: &ShellContext<'_>, u_local: &[f64]) -> Result<Vec<ccx_model::IntegrationPointResult>, ShellError>;
pub fn mass(ctx: &ShellContext<'_>) -> Result<Vec<f64>, ShellError>;
pub fn pressure(ctx: &ShellContext<'_>, face: FaceLabel, p: f64) -> Result<Vec<f64>, ShellError>; // SPOS/SNEG
```

Requisitos:

* Gdl por nodo `[u1,u2,u3,θ1,θ2,θ3]`; formulación plana (membrana + flexión +
  cortante transversal) coherente con CalculiX (`norshell*`): S4/MITC4 con
  integración reducida donde CCX la use; S3/DKT+CSR; S6/S8 cuadráticos.
* Matriz simétrica, 6 modos rígidos nulos, sin bloqueo de cortante en el
  límite delgado (test con `t/L = 1e-3`).
* `pressure` soporta `SPOS`/`SNEG` y las etiquetas P1..P4/P1..P3 como cargas de
  borde; resultante = `p·A` en la normal.
* `results` con tensiones de membrana/flexión (usa `[xx,yy,zz,xy,xz,yz]`;
  documenta cómo se reparten las componentes superior/inferior).
* Tests: parche de membrana y de flexión (campo lineal → tensión constante),
  modos rígidos, simetría, masa `ρ t A`, presión total `pA`, placa simplemente
  apoyada vs solución de Navier (tolerancia 2 %), y voladizo de placa
  (`shell1`) contra su `.dat.ref` si la comparación es viable.

---

## 3. `ccx-thermal` — transferencia de calor

Referencias: `../src/heattransfers.f`, `../src/film.f`, `../src/films.f`,
`../src/radiate.f`, `../src/radiats.f`, `../src/dflux.f`, `../src/cflux.f`,
`../src/calcstressheatfluxfem.f`; decks `../test/oneel20cf.inp`,
`oneel20df.inp`, `oneel20fi.inp`, `oneel8ra.inp`, `centheat1.inp`,
`thermomech.inp`. Depende de `ccx-fem` para funciones de forma/cuadratura.

```rust
pub struct ThermalContext<'a> {
    pub etype: ElementType,
    pub coords: &'a [[f64; 3]],
    pub conductivity: f64,          // k
    pub thickness: f64,             // 2D
}
pub enum ThermalError { /* thiserror */ }
pub fn dofs_per_node() -> usize;  // 1 (temperatura)
pub fn conductivity_matrix(ctx: &ThermalContext<'_>) -> Result<Vec<f64>, ThermalError>;
pub fn capacity_matrix(ctx: &ThermalContext<'_>, density: f64, specific_heat: f64) -> Result<Vec<f64>, ThermalError>;
pub fn flux_vector(ctx: &ThermalContext<'_>, face: FaceLabel, q: f64) -> Result<Vec<f64>, ThermalError>;     // *DFLUX / *CFLUX (q positivo hacia dentro, documenta)
pub fn film_matrix(ctx: &ThermalContext<'_>, face: FaceLabel, h: f64) -> Result<Vec<f64>, ThermalError>;      // *FILM
pub fn film_vector(ctx: &ThermalContext<'_>, face: FaceLabel, h: f64, t_ref: f64) -> Result<Vec<f64>, ThermalError>;
pub fn radiation_matrix(ctx: &ThermalContext<'_>, face: FaceLabel, emissivity: f64, sigma: f64, t_abs_zero: f64) -> Result<Vec<f64>, ThermalError>; // linealización
pub fn radiation_vector(ctx: &ThermalContext<'_>, face: FaceLabel, emissivity: f64, sigma: f64, t_abs_zero: f64, t_surface: f64, t_env: f64) -> Result<Vec<f64>, ThermalError>;
pub struct ThermalPointResult { pub point: [f64; 3], pub temperature: f64, pub flux: [f64; 3] }
pub fn results(ctx: &ThermalContext<'_>, temperatures: &[f64]) -> Result<Vec<ThermalPointResult>, ThermalError>;
```

Requisitos:

* Elementos: los mismos continuos que `ccx-fem` (C3D4/6/8/8R/8I/10/15/20/20R,
  CPS*, CPE*), con sus reglas de integración completas.
* Caras: reutiliza la numeración de caras/bordes de CalculiX (S1..S6, P1..P4);
  documenta signos. `film_matrix` es `∫ h NᵀN dA`, `film_vector` `∫ h T_ref N dA`.
* Tests: barra 1D con extremos a temperaturas fijas (perfil lineal exacto),
  cubo con flujo impuesto (gradiente constante), `sum(film_matrix rows) =
  ∫h dA`, `sum(flux_vector) = q·A`, capacidad total `ρ c V`, radiación
  linealizada con `h_r = 4εσT³`, y matriz de conductividad simétrica con
  vectores constantes en el núcleo (modo constante → energía 0).

---

## 4. `ccx-dynamics` — autovalores y Newmark

Referencias: `../src/dyn*.f`, `../src/arpack*.f`, `../src/*boun*.f`, teoría de
Newmark/dinámica en `../doc/CalculiX.tex`. Este crate es **numérico puro**
(matrices densas `Vec<f64>` n×n) y se integrará después con el ensamblaje
disperso del solver; documenta esa limitación.

```rust
pub struct EigenOptions { pub max_iter: usize, pub tol: f64 }   // Default 1000, 1e-10
pub struct Mode { pub eigenvalue: f64, pub frequency_hz: f64, pub vector: Vec<f64> }
pub fn generalized_eigen(k: &[f64], m: &[f64], n: usize, nev: usize, opts: &EigenOptions) -> Result<Vec<Mode>, DynError>;
pub struct NewmarkOptions { pub dt: f64, pub steps: usize, pub beta: f64, pub gamma: f64 } // Default 0.25/0.5
pub fn newmark(k: &[f64], m: &[f64], c: Option<&[f64]>, f: &[f64] /*n x steps*/, u0: &[f64], v0: &[f64], opts: &NewmarkOptions) -> Result<Vec<Vec<f64>>, DynError>;
pub fn rayleigh_damping(k: &[f64], m: &[f64], n: usize, alpha: f64, beta: f64) -> Vec<f64>;
pub fn mass_matrix_from_density(model: &Model) -> Result<Vec<f64>, DynError>; // usa ccx-fem? ver nota
```

* `generalized_eigen`: resuelve `K φ = λ M φ` para matrices simétricas
  definidas no negativas, ordenando λ ascendente; usa Cholesky de `M` +
  Jacobi/Lanczos con deflación (no hace falta ARPACK). Devuelve `nev` modos
  (o todos si `nev >= n`). Error si `M` no es definida positiva.
* `newmark`: integración temporal lineal con amortiguamiento; devuelve
  desplazamientos por paso. Debe reproducir el oscilador armónico simple
  (error de periodo O(dt²) con β=1/4).
* Tests: SDOF `ω=√(k/m)` (frecuencia exacta 1e-10), 2-GDL acoplado con
  solución analítica de autovalores, viga biempotrada 1 elemento (frecuencia
  analítica), conservación de energía con `c=0`, Newmark vs solución exacta,
  `rayleigh_damping` reproduce el amortiguamiento modal esperado, error con M
  singular/no definida positiva.

Nota: `mass_matrix_from_density` puede omitirse si depende de un ensamblaje
que no existe todavía; en ese caso documenta que la integración se hará en el
solver y no lo inventes.

---

## 5. `ccx-material` — constitutivos + Newton-Raphson

Referencias: `../src/umat_*.f`, `../src/plastic*.f`, `../src/nonlinear*.f`,
`../src/*hyperelastic*.f`, `../src/creep*.f`, teoría en `../doc/CalculiX.tex`.
Crate numérico puro, sin dependencia de ensamblaje; se integrará después.

```rust
pub type Stress6 = [f64; 6];
pub type Strain6 = [f64; 6];
pub struct LinearElastic { pub young: f64, pub poisson: f64 }
pub struct VonMises { pub young: f64, pub poisson: f64, pub yield_stress: Vec<(f64, f64)>, pub hardening: Hardening }
pub enum Hardening { Isotropic, Kinematic, Combined { beta: f64 } }
pub struct NeoHookean { pub c10: f64, pub d1: f64 } // o (mu, kappa)
pub struct State { /* variables internas: plastic strain, eq. plastic strain, back stress */ }
pub trait Constitutive {
    fn stress(&self, strain: &Strain6, state: &State) -> (Stress6, [[f64; 6]; 6], State);
    fn is_finite_strain(&self) -> bool { false }
}
pub struct NewtonOptions { pub max_iter: usize, pub tol: f64 }
pub struct NewtonResult { pub x: Vec<f64>, pub iterations: usize, pub residual: f64 }
pub fn newton_raphson<F>(x0: &[f64], opts: &NewtonOptions, eval: F) -> Result<NewtonResult, MaterialError>
where F: FnMut(&[f64]) -> Result<(Vec<f64>, Vec<f64>), MaterialError>; // residuo y Jacobiano n x n fila-mayor
```

Requisitos:

* `VonMises`: integración radial-return (implícita) en pequeñas deformaciones,
  con endurecimiento isótropo tabulado `(εp, σy)`; tangente consistente
  (verifícala por diferencias finitas); estado interno serializable/clonable.
  Referencias: `../src/umat_plastic*.f` / `../src/plastic*.f` y
  `../test/beamplastic*.dat.ref` (si el deck existe).
* `NeoHookean`: formulación compressible (`μ`, `κ` o `C10`,`D1`), tensión de
  Cauchy y tangente; prueba de tracción uniaxial incompresible aproximada y
  retorno al régimen lineal para deformaciones pequeñas.
* `newton_raphson`: resolución densa (eliminación gaussiana con pivoteo),
  criterio de convergencia relativo, error por no convergencia/singularidad.
* Tests: elasticidad lineal uniaxial (`σ=Eε`), plástica perfecta (límite
  elástico exacto, sin endurecimiento), endurecimiento isótropo (curva `σ-ε`
  analítica bilineal), descarga elástica con deformación plástica permanente,
  consistencia de la tangente (≤1e-6 relativo), neo-Hooke en el límite
  pequeño, Newton sobre un sistema no lineal conocido (cuadrático),
  no convergencia reportada como error.
