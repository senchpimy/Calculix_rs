# Oleada 4 — contratos

Reglas: `AGENT_GUIDE.md` (rustc/cargo 1.100, edition 2024, cubecl solo GPU
opcional, no adivinar, `../src` + `../test` + `../doc` como fuente primaria,
cero warnings, sin `unsafe`, sin `panic!` por datos de usuario). Usa los crates
existentes como guía de API/estilo. Un agente por crate; no toques crates
ajenos. Prueba con `cargo test -p <crate>`.

Dependencias: `ccx-parser2` es el único dueño de `ccx-model` y `ccx-input`.
Los demás definen sus propios tipos de entrada/salida y NO dependen de campos
nuevos del modelo; la integración la hará un agente posterior.

---

## A. `ccx-parser2` (extiende `ccx-model` + `ccx-input`)

Contrato completo: `SPEC_WAVE3.md` §5 (léelo). Además:

* Añade variantes reales a `ElementType`: `CAX3/CAX4/CAX4R/CAX6/CAX8/CAX8R`,
  `M3D3/M3D4/M3D4R/M3D6/M3D8/M3D8R`, `M2D3/M2D4`, `T3D3`, `GAPUNI`, y sus
  `family()`/`nodes()`/`name()`.
* `BeamShape` (RECT/CIRC/PIPE/BOX/GENERAL) + `Section::Beam { shape }`,
  `*SHELL SECTION` (espesor, `*NODAL THICKNESS`), `*MEMBRANE SECTION`,
  `*FLUID SECTION`, `*NETWORK MPC`, `*USER ELEMENT`, `*USER SECTION`.
* Materiales: `*PLASTIC` (tabla y dependencia de temperatura), `*HYPERELASTIC`
  (NEO HOOKE, MOONEY-RIVLIN, etc.), `*CREEP`, `*DAMPING`, `*CYCLIC HARDENING`,
  `*USER MATERIAL`, `*EXPANSION`/`*CONDUCTIVITY`/`*SPECIFIC HEAT` con tablas.
* `*AMPLITUDE`, `*TRANSFORM`, `*COUPLING` (`*KINEMATIC`, `*DISTRIBUTING`),
  `*RIGID BODY`, `*CONTACT PAIR`, `*SURFACE INTERACTION`, `*FRICTION`,
  `*GAP CONDUCTANCE`, `*INITIAL CONDITIONS` (VELOCITY/STRESS/PLASTIC
  STRAIN/TEMPERATURE), `*TEMPERATURE`, `*FIELD`, `*DFLUX`, `*CFLUX`, `*FILM`,
  `*RADIATE`, `*SECTION CONTROLS`, `*OUTPUT`, `*RESTART`, `*SUBSTRUCTURE`.
* Opciones de paso: `FrequencyOptions{nev,lower,upper}`,
  `DynamicOptions{alpha,dt,period}`, `HeatTransferOptions{steady,dt,period}`,
  `CoupledOptions`, `BucklingOptions`; referencias de amplitud en boundaries y
  loads; `*STEP, NLGEOM=YES`, `INC=`, `PERTURBATION`.
* Todo aditivo. Mantén verdes `ccx-input`/`ccx-model` y `cargo check
  --workspace` (arregla literales con `..Default::default()` si es inevitable y
  repórtalo). Tests con ≥25 decks reales (`contact*`, `beam*`, `shell*`,
  `heat*`, `cyclic*`, `gaspipe*`, `ax*`, `membrane*`, `beamplastic*`).

---

## B. `ccx-nonlinear` (crate nuevo) — driver Newton

Referencias: `src/nonlinears.f`, `src/nonlingeo.c`, `src/gennewt.f`,
`src/isotropicremeshing.f`, criterios en `../doc/CalculiX.tex`.

```rust
pub struct NewtonOptions { pub max_iter: usize, pub tol_abs: f64, pub tol_rel: f64,
                           pub line_search: bool, pub modified: bool }
impl Default for NewtonOptions; // 50, 1e-10, 1e-8, true, false
pub struct ConvergenceEntry { pub iteration: usize, pub residual_norm: f64,
                              pub correction_norm: f64, pub step_length: f64 }
pub struct NewtonResult { pub u: Vec<f64>, pub iterations: usize,
                          pub residual: f64, pub converged: bool,
                          pub history: Vec<ConvergenceEntry> }
pub trait NonlinearSystem {
    fn len(&self) -> usize;
    fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError>;
    fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError>; // n x n fila-mayor
}
pub enum NlError { /* thiserror: dimensiones, singular, no convergencia, no finito */ }
pub fn solve(system: &mut dyn NonlinearSystem, u0: &[f64], opts: &NewtonOptions)
    -> Result<NewtonResult, NlError>;
pub fn solve_modified(system: &mut dyn NonlinearSystem, u0: &[f64], opts: &NewtonOptions)
    -> Result<NewtonResult, NlError>;      // tangente congelada
pub fn solve_arc_length(...) -> Result<NewtonResult, NlError>; // opcional, documentado
```

Además, un adaptador listo para integrar:

```rust
pub struct StructuralProblem<'a> {
    pub n: usize,
    pub stiffness: &'a [f64],                 // tangente elástica/consistente inicial
    pub external: &'a [f64],
    pub material: Option<&'a dyn MaterialPoint>, // actualización constitutiva
    pub contact: Option<&'a dyn ContactContribution>,
}
pub trait MaterialPoint { fn update(&self, strain: &[f64; 6], state: &mut [f64]) -> ([f64; 6], [[f64; 6]; 6]); }
pub trait ContactContribution { fn residual_tangent(&self, u: &[f64]) -> (Vec<f64>, Vec<(usize, usize, f64)>); }
```

Tests: Newton sobre sistema cuadrático y Rosenbrock (iteraciones esperadas),
viga/barra geométricamente no lineal con carga axial (solución analítica
`P = EA/2 (λ²−1)/λ` aprox. y convergencia cuadrática), line search que rescata
un paso divergente, tangente congelada vs completa, historial de convergencia,
detección de Jacobiano singular, no convergencia con error claro, contacto
elástico simple. Sin dependencias fuera de `thiserror` (`ccx-model` opcional).

---

## C. `ccx-heat` (crate nuevo) — solver térmico

Depende de `ccx-thermal` (matrices) y `ccx-model` (tipos). Referencias:
`src/heattransfers.f`, `src/nonlingeo_th.f`, `src/frdthermal*.f`,
`src/printout*.f`, decks `oneel20cf/df/fi`, `oneel8ra`, `centheat1`.

```rust
pub struct HeatNode { pub temperature: Option<f64> }        // BC
pub struct HeatLoads {
    pub nodal_flux: Vec<(usize, f64)>,                       // *CFLUX
    pub face_flux: Vec<(usize, FaceLabel, f64)>,             // *DFLUX
    pub film: Vec<(usize, FaceLabel, f64 /*h*/, f64 /*Tref*/)>,
    pub radiation: Vec<(usize, FaceLabel, f64 /*eps*/, f64 /*Tenv*/)>,
}
pub struct HeatModel {
    pub etypes: Vec<ElementType>, pub connectivity: Vec<Vec<usize>>, pub coords: Vec<[f64;3]>,
    pub conductivity: Vec<f64>, pub density: Vec<f64>, pub specific_heat: Vec<f64>,
    pub thickness: Vec<f64>, pub bcs: Vec<(usize, f64)>, pub loads: HeatLoads,
    pub initial_temperature: Vec<f64>,
}
pub struct HeatOptions { pub steady: bool, pub dt: f64, pub steps: usize,
                         pub theta: f64, pub tol: f64, pub max_iter: usize }
pub struct HeatResult { pub temperatures: Vec<f64>, pub fluxes: Vec<[f64;3]>,
                        pub reactions: Vec<f64>, pub iterations: usize,
                        pub time: f64, pub converged: bool }
pub enum HeatError { /* thiserror */ }
pub fn solve_steady(model: &HeatModel, opts: &HeatOptions) -> Result<HeatResult, HeatError>;
pub fn solve_transient(model: &HeatModel, opts: &HeatOptions) -> Result<Vec<HeatResult>, HeatError>;
pub fn solve_nonlinear(model: &HeatModel, opts: &HeatOptions) -> Result<HeatResult, HeatError>; // radiación
```

Tests: barra con extremos fijos (perfil lineal exacto), cubo con flujo
impuesto, film (balance `h(Tref−T) = q`), radiación `oneel8ra` contra
`../test/oneel8ra.dat.ref` (T=−0.9507386, HFL=47.5369), transitoria 1D vs
solución de Fourier (serie, 1 %), θ=1/2 vs exacta, capacity, errores (BC
incompatible, matriz singular, no convergencia).

---

## D. `ccx-contact2` (extiende `ccx-contact`; dueño único)

Referencias: `src/contactmortar.c`, `src/mortar_prefrd.c`, `src/tiedcontact.c`,
`src/contactdampings.f`, `src/gapconductances.f`, `src/printoutcontact.f`,
decks `cubesmortar*`, `ringfcontact*`, `contact4_mortar`, `tied*`.

```rust
pub enum ContactFormulation { NodeToSurface, SurfaceToSurface, Mortar, Tied }
pub struct FaceContactOptions { pub normal_penalty, tangential_penalty, friction: Option<f64>,
                                pub damping: Option<f64>, pub thermal_conductance: Option<f64> }
pub fn evaluate_face_to_face(pairs, coords, u, state, opts) -> Result<Vec<ContactBlock>, ContactError>;
pub fn evaluate_mortar(pairs, coords, u, state, opts) -> Result<Vec<ContactBlock>, ContactError>;
pub fn evaluate_tied(pairs, coords, u, state, opts) -> Result<Vec<ContactBlock>, ContactError>;
pub fn adjust_initial_gap(pairs, coords, u, opts) -> Result<Vec<f64>, ContactError>; // *ADJUST
```

Requisitos: integración en puntos de Gauss de la cara maestra, mortar
segmento-segmento con multiplicadores/funciones duales, contacto atado
(tied), amortiguamiento normal/tangencial, conductancia térmica de gap,
reducción del gap inicial (`*ADJUST`), fricción dependiente de temperatura.
Mantén la API y tests actuales; no borres lo existente. Tests: parche de dos
bloques planos (presión constante reproducida, 1 %), mortar vs N2F en superficie
plana, tied con fuerza de tracción, damping disipando energía, conductancia =
`h_gap ΔT`, adjust exacto, tangente vs diferencias finitas, errores.

---

## E. `ccx-dynamics2` (extiende `ccx-dynamics`; dueño único)

Referencias: `src/dyna.c`, `src/dyn*.f`, `src/*boun*.f`, `src/complexfreq.c`,
`src/steadystate.c`, decks `beamdynamic*`, `dyncube*`, `freq_test`, `rotor*`.

```rust
pub struct ModalOptions { pub steps: usize, pub dt: f64, pub damping_ratio: Option<Vec<f64>> }
pub fn modal_superposition(k: &[f64], m: &[f64], f: &[f64], n: usize,
    modes: &[Mode], opts: &ModalOptions) -> Result<Vec<Vec<f64>>, DynError>;
pub struct HarmonicResponse { pub omega: f64, pub displacement: Vec<[f64;2]> } // real/imag
pub fn steady_state(k, m, c, f_amp: &[f64], omegas: &[f64], n: usize) -> Result<Vec<HarmonicResponse>, DynError>;
pub struct ComplexMode { pub eigenvalue: [f64;2], pub vector: Vec<[f64;2]> }
pub fn complex_eigen(k, m, c, gyro: Option<&[f64]>, n: usize, nev: usize, opts: &EigenOptions)
    -> Result<Vec<ComplexMode>, DynError>;
pub fn central_difference(k, m, c, f: &[f64], u0, v0, opts: &NewmarkOptions) -> Result<Vec<Vec<f64>>, DynError>; // explícito
pub fn rotating_frame(...) -> ...; // Coriolis/centrífugo, documentado
```

Tests: superposición modal reproduce Newmark directo (1e-8) para pocos modos,
respuesta armónica SDOF/2GDL vs solución exacta, resonancia (amplitud y fase),
eigencomplejo de SDOF amortiguado, central difference estabilidad (`dt <
2/ωmax`) y conservación de energía, Coriolis (frecuencia dividida) si se
implementa, errores.

---

## F. `ccx-fluid` (crate nuevo) — fluidos y redes

Referencias: `src/fluidsections.f`, `src/compfluidfem.c`, `src/cfd*.f`,
`src/e_c3d.f` (parte fluida), `src/network*.f`, `src/gaspipe*.f`,
`src/friction_coefficient.f`, decks `channel*`, `gaspipe*`, `couette*`,
`labyrinth*`, `restrictor*`.

```rust
pub struct FluidContext<'a> { pub etype: ElementType, pub coords: &'a [[f64;3]] } // F3D8/F3D8R
pub fn fluid_dofs_per_node() -> usize;                       // 4 (vx,vy,vz,p) documentado
pub fn stokes_stiffness(ctx, viscosity: f64) -> Result<Vec<f64>, FluidError>;
pub fn mass_matrix(ctx, density: f64) -> Result<Vec<f64>, FluidError>;

pub struct NetworkElement { pub kind: NetworkKind, pub nodes: [usize;2],
                             pub length: f64, pub diameter: f64, pub area: f64,
                             pub friction_law: FrictionLaw, pub roughness: f64 }
pub struct GasState { pub pressure: f64, pub temperature: f64, pub mass_flow: f64 }
pub enum FrictionLaw { Laminar, Colebrook, Moody, Constant(f64) }
pub fn friction_factor(re: f64, roughness_rel: f64, law: FrictionLaw) -> f64;
pub fn network_residual(network: &[NetworkElement], state: &[GasState], ...) -> Result<(Vec<f64>, Vec<f64>), FluidError>;
pub fn solve_network(...) -> Result<Vec<GasState>, FluidError>;
pub fn fanno_mass_flow(...) -> Result<f64, FluidError>;      // gaspipe_fanno.f
```

Tests: Poiseuille (perfil parabólico y caudal `πD⁴Δp/(128μL)`), Couette,
conservación de masa en una red en T, factor de fricción laminar `64/Re` y
Colebrook vs referencia, Fanno vs `../test/gaspipe-fanno*.dat.ref`, errores.

---

## G. `ccx-elements3` (crate nuevo) — elementos restantes

Referencias: `src/userelements.f`, `src/e_c3d_us3.f`, `src/e_c3d_u1.f`,
`src/spring*.f`, `src/mass*.f`, `src/gap*.f`, `src/gasket*.f`, decks
`spring*`, `mass*`, `dashpot*`, `userbeam*`, `beam8p_mpc`.

```rust
pub fn spring_stiffness(kind: SpringKind, coords: &[[f64;3]], k: f64,
    dof: Option<usize>) -> Result<Vec<f64>, Elem3Error>;      // SPRING1/2/A
pub fn mass_matrix(node_count: usize, mass: f64, inertia: Option<[f64;3]>) -> Result<Vec<f64>, Elem3Error>;
pub fn dashpot_matrix(kind: DashpotKind, coords: &[[f64;3]], c: f64) -> Result<Vec<f64>, Elem3Error>;
pub struct UserElementSpec { pub nodes: usize, pub dofs: usize, pub integration_points: usize,
                             pub constants: Vec<f64>, pub kind: UserKind }
pub fn user_element_stiffness(spec: &UserElementSpec, coords: &[[f64;3]], u: &[f64])
    -> Result<Vec<f64>, Elem3Error>;                          // US3/U1
pub struct GasketProperties { pub loading_stiffness: f64, pub unloading_stiffness: f64,
                              pub closed_gap: f64, pub thickness: f64 }
pub fn gasket_stiffness(props: &GasketProperties, coords: &[[f64;3]]) -> Result<Vec<f64>, Elem3Error>;
```

Tests analíticos de cada uno (muelles en 2D/3D, masa/inercia, dashpot,
elemento de usuario con rigidez conocida, gasket carga/descarga), y referencia
contra `../test/spring*.dat.ref`, `mass*.dat.ref`, `dashpot*.dat.ref` cuando
sea viable sin solver global. Documenta todo lo que no cubras.

---

## H. `ccx-opt` (crate nuevo) — sensibilidad, optimización y fatiga

Referencias: `src/objective*.f`, `src/feasibledirection.c`,
`src/*sensitivity*.f`, `src/*stress_sen*.f`, `src/hcf*.f`, decks `sens*`,
`beam_sens*`, `opt*`, `planestress*sens*`, `beam_sens_freq*`.

```rust
pub struct DesignVariable { pub name: String, pub kind: DesignKind, pub value: f64, pub lower: f64, pub upper: f64 }
pub struct DesignResponse { pub kind: ResponseKind, pub value: f64, pub target: Option<f64> }
pub fn finite_difference_sensitivity<F>(x: &[f64], eval: F, step: f64) -> Result<Vec<f64>, OptError>
where F: FnMut(&[f64]) -> Result<f64, OptError>;
pub fn stress_sensitivity(strain: &[f64;6], d_stress_d_x: &[[f64;6]], ...) -> Result<[f64;6], OptError>;
pub fn optimize_slp(objective: &dyn Fn(&[f64]) -> Result<f64, OptError>,
    constraints: &[Box<dyn Fn(&[f64]) -> Result<f64, OptError>>],
    x0: &[f64], lower: &[f64], upper: &[f64], opts: &OptOptions) -> Result<OptResult, OptError>;
pub fn fatigue_life(stress_amplitude: f64, sn: &[(f64, f64)], method: FatigueMethod) -> Result<f64, OptError>; // Basquin/Minor
pub fn rainflow(stress_history: &[f64]) -> Vec<(f64, f64)>; // amplitud, media
```

Tests: sensibilidad por diferencias finitas de una función conocida (1e-6),
SLP en un problema 2D con restricción (solución KKT), fatiga Basquin y Miner
contra curva del deck `opt*`/`beam_sens*`, rainflow con secuencia conocida,
errores.
