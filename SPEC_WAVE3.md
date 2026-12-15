# Oleada 3 — contratos de crates

Reglas: `AGENT_GUIDE.md` (rustc/cargo 1.100, edition 2024, cubecl solo GPU
opcional, no adivinar: `../src` + `../test` + `../doc/CalculiX.tex` son la
fuente primaria; usa los crates existentes como guía de estilo/API; no toques
crates ajenos salvo lo indicado; cero warnings; sin `unsafe`; sin `panic!` por
datos de usuario). Prueba con `cargo test -p <crate>`.

Dependencias entre agentes: **solo `ccx-parser2` puede modificar
`ccx-model` y `ccx-input`** (de forma aditiva). Si añadir campos rompe algún
literal de otro crate, puedes arreglarlo con `..Default::default()` y
reportarlo; no cambies semántica ajena. Los demás crates diseñan APIs que
reciben datos explícitos (sin depender de tipos nuevos del modelo).

---

## 1. `ccx-contact` (crate nuevo)

Referencias: `../src/contact.c`, `contactpairs.f`, `contactmortar.c`,
`contactdampings.f`, `precontact.c`, `tiedcontact.c`, `frictions.f`,
`friction_coefficient.f`, `adjustcontactnodes.f`, `mortar.h`; decks
`../test/contact*.inp`, `../test/ringfcontact*.inp`, `../test/cubesmortar*.inp`.

```rust
pub struct ContactOptions {
    pub normal_penalty: f64,
    pub tangential_penalty: f64,
    pub friction: Option<f64>,        // Coulomb mu
    pub max_gap: f64,                 // búsqueda/activación
    pub smoothing: bool,
}
pub struct MasterSurface { pub nodes: Vec<usize>, pub faces: Vec<(Vec<usize>, ccx_model::FaceLabel)> }
pub struct ContactPairDefinition { pub slave_nodes: Vec<usize>, pub master: MasterSurface, pub friction: Option<f64> }
pub struct ContactState { /* activos, multiplicadores, deslizamiento acumulado */ }
pub struct ContactBlock {
    pub slave: usize,
    pub master_nodes: Vec<usize>,
    pub residual: [f64; 3],                        // fuerza de contacto sobre el esclavo
    pub tangent: Vec<(usize, [[f64; 3]; 3])>,      // bloques dR/dU
    pub gap: f64,
    pub pressure: f64,
    pub traction: [f64; 3],
}
pub enum ContactError { /* thiserror */ }
pub fn evaluate(
    pairs: &[ContactPairDefinition],
    coords: &[[f64; 3]],
    displacements: &[[f64; 3]],
    state: &mut ContactState,
    opts: &ContactOptions,
) -> Result<Vec<ContactBlock>, ContactError>;
pub fn newton_solve_contact(/* sistema pequeño de prueba con K constante */) -> Result<Vec<f64>, ContactError>;
```

Requisitos: proyección nodo-superficie sobre caras lineales/cuadráticas,
gap normal con signo según el convenio de CalculiX, penalización normal,
fricción de Coulomb con retorno radial stick/slip y tangente consistente
(simétrica solo en stick), estado de contacto actualizable, detección de caras
de maestros desde `*SURFACE` (S1..S6/P1..P4). No implementes mortar completo:
declara `Unsupported` lo que no cubras y documenta la desviación.

Tests: penetración plana `F = k·gap`, tracción tangencial stick, deslizamiento
con `|t| = μp`, tangente vs diferencias finitas en stick y slip, gap grande →
sin fuerza, múltiples esclavos en una cara, convergencia del mini-Newton,
errores (superficie vacía, cara inválida, penalización ≤ 0).

---

## 2. `ccx-elements2` (crate nuevo) — axisimétricos, membranas, T3D3, GAPUNI

Referencias: `../src/e_c3d.f` (variantes), `membranesections.f`,
`gen3dmembrane.f`, `gaps.f`, `gapcon.f`; teoría `../doc/CalculiX.tex`
(axisimétricos y membranas). Decks: `ax6.inp`, `ax6ht.inp`, `axrad*.inp`,
`axiplane.inp`, `axial.inp`, `membrane*.inp`, `gap*.inp`.

```rust
pub struct AxisymContext<'a> {
    pub etype: ElementType,          // CAX3/4/6/8/8R
    pub coords: &'a [[f64; 2]],      // (r, z), r > 0
    pub material: &'a Material,
}
pub fn axisym_dofs_per_node() -> usize;                   // 2
pub fn axisym_stiffness(ctx) -> Result<Vec<f64>, ElemError>;
pub fn axisym_results(ctx, u: &[f64]) -> Result<Vec<IntegrationPointResult>, ElemError>; // hoop strain/stress
pub fn axisym_mass(ctx) -> Result<Vec<f64>, ElemError>;
pub fn axisym_edge_load(ctx, edge: u8, p: f64) -> Result<Vec<f64>, ElemError>; // 2πr

pub struct MembraneContext<'a> {
    pub etype: ElementType,          // M3D3/M3D4/M3D8 (y M2D* si existen)
    pub coords: &'a [[f64; 3]],
    pub material: &'a Material,
    pub thickness: f64,
}
pub fn membrane_stiffness(ctx) -> ...;   // 3 gdl/nodo, sin flexión
pub fn membrane_results(ctx, u) -> ...;
pub fn membrane_mass(ctx) -> ...;

pub fn truss3_stiffness(coords3: &[[f64;3]], area: f64, e: f64) -> Result<Vec<f64>, ElemError>; // T3D3 cuadrático (3 nodos)
pub fn gap_stiffness(coords2: &[[f64;3]], stiffness: f64, direction: [f64;3]) -> Result<Vec<f64>, ElemError>; // GAPUNI
```

Requisitos: integración axisimétrica `2π ∫ r (...) dr dz`; tensión
circunferencial `sθθ` correcta; detección de `r<=0` → error; membranas sin
flexión (6 modos rígidos 3D), presión sobre caras/aristas con normales
correctas. Tests: cilindro grueso con solución de Lamé (1 %), parche
axisimétrico de deformación constante, `Σ masa = ρ·2πr̄·A`, membrana con
tracción biaxial, T3D3 frente a la solución analítica de barra con carga
distribuida, GAPUNI: rigidez y apertura/cierre, errores.

---

## 3. `ccx-io2` (extiende `ccx-io`)

Referencias: `../src/frd.c`, `frdcyc.c`, `printout*.f`, `results*.c`,
`mortar_postfrd.c`, `networkextrapolate.f`. Formatos: `fs`/`.12d`, `.cvg`,
`.sta`, `.mtx`, `.rfn`; busca ejemplos con `ls ../test | grep -E '12d|cvg|sta|rfn|mtx'`.

```rust
pub enum Extrapolation { IntegrationPoints, NodalAverage, NodalPatch }
pub fn nodal_stress(model: &Model, result: &StepResult, method: Extrapolation)
    -> Result<Vec<[f64; 6]>, IoError>;      // por nodo, promediando elementos
pub fn nodal_field(model: &Model, result: &StepResult, keys: &[&str]) -> Result<Vec<Vec<f64>>, IoError>;
pub fn write_frd_nodal(path: &Path, model: &Model, results: &[StepResult], opts: &FrdOptions)
    -> std::io::Result<()>;                 // DISP + STRESS extrapolada a nodos
pub struct ConvergenceRow { pub step: usize, pub increment: usize, pub iterations: usize, pub residual: f64 }
pub fn write_cvg(path: &Path, rows: &[ConvergenceRow]) -> std::io::Result<()>;
pub struct StaRow { pub step: usize, pub increment: usize, pub time: f64, pub dt: f64, pub iterations: usize }
pub fn write_sta(path: &Path, rows: &[StaRow]) -> std::io::Result<()>;
pub fn write_12d(path: &Path, model: &Model, results: &[StepResult]) -> std::io::Result<()>;
pub fn write_mtx(path: &Path, matrix: &[f64], n: usize) -> std::io::Result<()>;
pub fn write_rfn(path: &Path, model: &Model, error: &[f64], target: f64) -> std::io::Result<()>;
```

Requisitos: extrapolación correcta para hex/tet/wedge (usa los puntos de Gauss
de `ccx-fem`), promediado nodal como CalculiX (tolerancia de salto de
material), formatos exactos verificados contra `../test/*.12d|cvg|sta|rfn`
existentes. Tests: campo lineal extrapolado exacto, promediado en nodo
compartido, 2D/3D, formatos (golden strings), determinismo, errores.

---

## 4. `ccx-solver2` (extiende `ccx-solver`; dueño único de ese crate)

Referencias: `../src/spooles.c`, `pardiso.c`, `pastix.c`, `preconditioning.f`,
`arpack*.f`, `dyn*.f`, `nonlingeo.c`, `printout.f`.

Objetivos:
1. **Solver directo disperso** para sistemas SPD (`K q = f`): LDLᵀ con
   ordenación por mínimo grado o reverse Cuthill–McKee; sin pivoteo (SPD),
   detección de pivote no positivo → `Singular`. Mantén el denso y el CG como
   alternativas y conserva `SolveOptions`.
2. **API de ensamblaje reutilizable y pública** (la usarán dinámica, térmica y
   no lineal): `pub mod assembly` con `DofMap` público, `assemble_stiffness`,
   `assemble_mass` (usa `ccx_fem::element_mass`), `assemble_internal_force`,
   `assemble_external_loads`, y `pub struct AssembledSystem`.
3. **Frecuencias**: `solve_frequency(model, opts) -> Vec<ModeSetResult>` con
   `SolveOptions::eigen_modes` (por defecto 10), ensamblando `K` y `M`,
   aplicando `*BOUNDARY`, y usando `ccx-dynamics::generalized_eigen`.
   `ModeSetResult { step, modes: Vec<Mode>, ... }`. Si el modelo pide
   `Procedure::Frequency`, `solve()` no debe fallar: documenta que el driver
   debe llamar a `solve_frequency`.
4. **Incrementos**: `SolveOptions::increments` (default 1) para dividir las
   cargas de un `*STATIC` en N incrementos con `load_factor` y salida por
   incremento; respeta `*NODE PRINT/EL PRINT, FREQUENCY` (el escritor ya
   imprime el último incremento).
5. No implementes aún contacto ni no lineal (otra oleada), pero deja las
   funciones de ensamblaje y el tipo de sistema listos para ello.

Tests: solver disperso vs denso (mismo resultado 1e-10) en cubo 20×20×20,
ordenación correcta, matriz singular detectada; `assemble_mass` total = ρV;
frequency de una viga biempotrada (1 elemento) vs analítico; múltiples
incrementos (fuerza total creciente, último incremento = carga completa).
Mantén TODOS los tests existentes de `ccx-solver` verdes.

---

## 5. `ccx-parser2` (extiende `ccx-input`; dueño de `ccx-model` y `ccx-input`)

Amplía el modelo de forma **aditiva** y parsea lo que falta para el resto del
port. Referencias: `../src/readinput.c`, `readfrd.f`, `materialdata*.f`,
`beamgeneralsections.f`, `shellsections.f`, `fluidsections.f`,
`membranesections.f`.

Modelo (nombres orientativos; documenta la API final):

```rust
// Material
pub struct PlasticTable { pub yield_stress: Vec<(f64, f64)>, pub hardening: HardeningKind }
pub struct Hyperelastic { pub model: HyperelasticKind, pub constants: Vec<(f64, f64)> }
pub struct CreepLaw { pub law: CreepKind, pub constants: Vec<f64> }
// Material { ..., plastic: Option<PlasticTable>, hyperelastic, creep, ... }

// Section::Beam { shape: Option<BeamShape> } con
pub enum BeamShape {
    Rectangular { width: f64, height: f64 },
    Circular { radius: f64 },
    Pipe { outer: f64, inner: f64 },
    Box { width: f64, height: f64, t: [f64; 4] },
    General { area: f64, i11: f64, i12: f64, i22: f64, j: f64 },
}

// Step
pub struct Amplitude { pub name: String, pub points: Vec<(f64, f64)> }
pub struct FrequencyOptions { pub nev: Option<usize>, pub lower: f64, pub upper: f64 }
pub struct DynamicOptions { pub alpha: f64, pub dt: Option<f64>, pub period: f64 }
pub struct HeatTransferOptions { pub steady: bool, pub dt: Option<f64>, pub period: f64 }
// Step { ..., amplitude refs en Boundary/Cload/Dload, frequency, dynamic, heat }

// Contacto / acoplamientos / transformaciones
pub struct ContactPair { pub slave_surface: String, pub master_surface: String, pub interaction: String }
pub struct SurfaceInteraction { pub name: String, pub friction: Option<f64>, pub gap_conductance: Option<f64> }
pub struct Coupling { pub name: String, pub kind: CouplingKind, pub nodes: Vec<usize>, pub ref_node: usize, pub dofs: Vec<usize> }
pub struct Transform { pub name: String, pub kind: TransformKind, pub params: [f64; 6], pub nodes: Vec<usize> }
// Model { ..., amplitudes, contact_pairs, interactions, couplings, transforms, ... }
```

Keywords obligatorios: `*AMPLITUDE`, `*TRANSFORM`, `*COUPLING`, `*DISTRIBUTING`,
`*KINEMATIC`, `*RIGID BODY`, `*CONTACT PAIR`, `*SURFACE INTERACTION`,
`*FRICTION`, `*GAP CONDUCTANCE`, `*PLASTIC`, `*HYPERELASTIC`, `*CREEP`,
`*DAMPING`, `*CYCLIC HARDENING`, `*USER MATERIAL`, `*OUTPUT`,
`*SECTION CONTROLS`, `*INITIAL CONDITIONS` (VELOCITY, STRESS, PLASTIC STRAIN,
TEMPERATURE), `*TEMPERATURE`, `*FIELD`, `*DFLUX`, `*CFLUX`, `*FILM`,
`*RADIATE`, `*BEAM SECTION` (RECT/CIRC/PIPE/BOX/GENERAL), `*SHELL SECTION`,
`*FLUID SECTION`, `*NETWORK MPC`, `*RESTART`, `*SUBSTRUCTURE`.

Requisitos: parchear el modelo sin romper nada (mantén los campos actuales y
su semántica), todas las keywords de la oleada 1/2 siguen funcionando, las
nuevas guardan datos aunque el solver aún no los use, data lines del modelo
original respetadas (p. ej. `*BEAM SECTION` con `SECTION=RECT` y dimensiones,
`*PLASTIC` con tabla y dependencia de temperatura). Tests: parsear al menos 20
decks reales que usen estas keywords (`grep -li '^\*PLASTIC' ../test/*.inp`,
`contact*`, `beam*`, `shell*`, `heat*`, `cyclic*`) comprobando los valores
contra el deck; `cargo test -p ccx-input -p ccx-model` verde; `cargo check
--workspace` sin errores (arregla solo literales con `..Default::default()` si
es imprescindible y repórtalo).
