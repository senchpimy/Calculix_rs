# Oleada 6 — contratos (CFD, EM, materiales avanzados, radiación, contacto 3)

Reglas: `AGENT_GUIDE.md` + `AUTONOMY.md`. rustc/cargo 1.100, edition 2024,
cubecl solo GPU opcional, no adivinar (fuente primaria `../src`, `../test`,
`../doc`), cero warnings, sin `unsafe`, sin `panic!` por datos de usuario. Un
crate, un agente. No tocar `ccx-model`/`ccx-input` (los posee el integrador de
esta fase solo si lo indica el encargo).

---

## 1. `ccx-cfd` — Navier-Stokes incompresible

Referencias: `src/cfd*.f` (lista con `ls ../src | grep -i cfd`),
`src/compfluidfem.c`, `src/fluid*.f`, `src/turbulence*.f` si existe,
`doc/CalculiX.tex` (CFD chapters); decks `channel*.inp`, `couette*`,
`labyrinth*`, `restrictor*`, `naca*`, `poi2dturb*`, `vortex*`.

```rust
pub struct CfdProperties { pub density: f64, pub viscosity: f64 }
pub struct CfdMesh {
    pub etypes: Vec<ElementType>, pub connectivity: Vec<Vec<usize>>,
    pub coords: Vec<[f64;3]>, pub thickness: Vec<f64>,
}
pub enum CfdBc {
    Velocity { nodes: Vec<usize>, value: [f64;3] },
    Pressure { nodes: Vec<usize>, value: f64 },
    Wall { nodes: Vec<usize> },
}
pub struct CfdOptions { pub steady: bool, pub dt: f64, pub steps: usize,
                        pub theta: f64, pub max_iter: usize, pub tol: f64,
                        pub stabilization: Stabilization }
pub enum Stabilization { None, SupgPspg { tau_scale: f64 } }
pub struct CfdResult { pub velocities: Vec<[f64;3]>, pub pressures: Vec<f64>,
                       pub iterations: usize, pub converged: bool, pub time: f64 }
pub enum CfdError { /* thiserror */ }
pub fn solve_cfd(mesh: &CfdMesh, props: &CfdProperties, bcs: &[CfdBc],
                 opts: &CfdOptions) -> Result<Vec<CfdResult>, CfdError>;
pub fn solve_steady(mesh, props, bcs, opts) -> Result<CfdResult, CfdError>;
```

Requisitos: formulación CBS o proyección de presión con convección (upwind/
SUPG) y estabilización PSPG; masa conservada; gradiente de presión constante
como modo nulo correcto (sin checkerboard con estabilización). Tests: cavidad
lid-driven Re=100 vs Ghia (perfil vertical u en el centro, 5 %), Poiseuille
2D/3D (perfil parabólico), Couette, conservación de masa global, límite
Stokes (Re→0) contra `ccx-fluid::stokes_stiffness`, errores (sin salida de
presión, BCs incompatibles, no convergencia).

---

## 2. `ccx-em` — electromagnetismo

Referencias: `src/electromagnetics.c`, `src/induction*.f`, `src/magnetic*.f`
(busca `grep -ril magnetic ../src`), `doc/CalculiX.tex` (electromagnetics);
decks `induction*.inp`, `capacitor.inp`.

```rust
pub struct EmProperties { pub conductivity: f64, pub permeability: f64, pub permittivity: f64 }
pub struct EmMesh { pub etypes: Vec<ElementType>, pub connectivity: Vec<Vec<usize>>,
                    pub coords: Vec<[f64;3]> }
pub struct EmOptions { pub frequency: Option<f64>, pub steady: bool, pub dt: f64,
                       pub steps: usize, pub tol: f64 }
pub struct EmResult { pub potential: Vec<f64>, pub flux_density: Vec<[f64;3]>,
                      pub electric_field: Vec<[f64;3]>, pub time: f64 }
pub enum EmError { /* thiserror */ }
pub fn assemble_em(mesh: &EmMesh, props: &EmProperties, omega: f64)
    -> Result<([f64;3], Vec<f64>), EmError>;   // (A compleja, B real/imag)
pub fn solve_em(mesh: &EmMesh, props: &EmProperties, bcs: &[(usize, f64)],
                opts: &EmOptions) -> Result<Vec<EmResult>, EmError>;
```

Requisitos: formulación de potencial vectorial `curl(1/mu curl A) + sigma dA/dt = J`
y/o escalar eléctrico según `electromagnetics.c`; armónico complejo y
transitorio implícito; cálculo de `B = curl A` y corrientes inducidas. Tests:
profundidad de piel 1D (`δ=sqrt(2/(ωμσ))`) contra solución analítica, solenoide
(inductancia `L=μN²A/l`), capacitor (campo uniforme), reciprocidad/simetría,
errores.

---

## 3. `ccx-materials-advanced` — materiales no lineales restantes

Referencias: `src/umat_*.f`, `src/creep*.f`, `src/*damage*.f`,
`src/mohrcoulomb.f`, `src/druckerprager*.f`, `src/concrete*.f`,
`src/*visco*.f`, `doc/CalculiX.tex`; decks con `*CREEP`, `*DAMAGE`,
`*CONCRETE`, `mohr*`, `aniso*`, `tensor_*`.

```rust
pub type Stress6 = [f64;6];
pub type Strain6 = [f64;6];
pub trait AdvancedMaterial {
    fn update(&self, strain: &Strain6, state: &mut MaterialState, dt: f64)
        -> (Stress6, [[f64;6];6], bool);            // (tensión, tangente, convergió)
    fn is_finite_strain(&self) -> bool { false }
}
pub struct MaterialState { pub plastic_strain: Strain6, pub eq_plastic: f64,
                           pub creep_strain: Strain6, pub damage: f64, pub internal: Vec<f64> }
pub struct NortonCreep { pub a: f64, pub n: f64, pub m: f64, pub young: f64, pub poisson: f64 }
pub struct GarofaloCreep { pub a: f64, pub b: f64, pub young: f64, pub poisson: f64 }
pub struct LemaitreDamage { pub young: f64, pub poisson: f64, pub yield_stress: f64,
                            pub s: f64, pub damage_threshold: f64, pub critical_damage: f64 }
pub struct DruckerPrager { pub young: f64, pub poisson: f64, pub cohesion: f64,
                           pub friction_angle: f64, pub dilation_angle: f64 }
pub struct MohrCoulomb { pub young: f64, pub poisson: f64, pub cohesion: f64,
                         pub friction_angle: f64, pub dilation_angle: f64 }
pub struct ConcreteDamagedPlasticity { /* parámetros de concrete*.f */ }
pub struct AnisotropicElastic { pub d_matrix: [[f64;6];6] }
pub enum AdvancedError { /* thiserror */ }
```

Requisitos: integración implícita de creep (Norton/Garofalo), daño isótropo
acoplado, superficies de fluencia DP/MC con retorno al cono y tangente
consistente, concreto (daño + plasticidad) simplificado y documentado,
elasticidad anisótropa con rotación de ejes. Tests: creep uniaxial
`ε(t)=A σ^n t^m` (1 %), relajación, DP/MC frente a la solución analítica de
compresión triaxial, daño monótono y localización, concreto tracción/compresión,
anisótropo rotado, consistencia de tangentes.

---

## 4. `ccx-radiation` — radiación de cavidad

Referencias: `src/radiate.f`, `src/radiats.f`, `src/radflowload.c`,
`src/*view*.f` (busca `grep -ril "view factor\|viewfac" ../src`),
`doc/CalculiX.tex` (cavity radiation); decks `furnace.inp`, `oneel8ra`,
`induction*` (no), `capacitor` (no).

```rust
pub struct SurfacePatch { pub nodes: Vec<usize>, pub coords: Vec<[f64;3]>,
                          pub emissivity: f64, pub temperature: f64 }
pub struct ViewFactorOptions { pub samples: usize, pub seed: u64,
                               pub min_factor: f64 }
pub fn view_factors(patches: &[SurfacePatch], opts: &ViewFactorOptions)
    -> Result<Vec<Vec<f64>>, RadiationError>;    // F_ij, suma por fila = 1
pub fn check_reciprocity(f: &[Vec<f64>], areas: &[f64], tol: f64) -> bool;
pub fn radiosity(emissivity: &[f64], temperatures: &[f64], f: &[Vec<f64>],
                 areas: &[f64], sigma: f64) -> Result<(Vec<f64>, Vec<f64>), RadiationError>;
pub fn solve_enclosure(patches: &[SurfacePatch], sigma: f64, opts: &ViewFactorOptions)
    -> Result<(Vec<f64>, Vec<f64>), RadiationError>;
```

Requisitos: factores de vista por Monte Carlo determinista (semilla) o
integración determinista para geometrías simples; cierre `ΣF_ij=1`;
reciprocidad `A_iF_ij=A_jF_ji`; sistema de radiosidad `(I−(1−ε)F)J=εσT⁴`;
flujos netos. Tests: placas paralelas infinitas `F12=1` y placas finitas
contra fórmula analítica, cavidad de 3 caras (cierre y reciprocidad),
equilibrio térmico de una cavidad cerrada (flujo neto 0), sensibilidad a
muestras, errores (geometría degenerada, emisividad fuera de (0,1]).

---

## 5. `ccx-contact3` (extiende `ccx-contact`) — gran deslizamiento y térmico

Referencias: `src/contact*.f`, `src/spring*_f2f*.f`, `src/nortanslav.f`,
`src/adjustcontactnodes.f`, `src/gapconductances.f`, `src/contactdampings.f`,
`doc/CalculiX.tex` (large sliding, self contact, thermal contact); decks
`contact10..19`, `contactdeleteelement`, `ringfcontact*`, `cycliccontact`.

```rust
pub struct LargeSlidingOptions { pub max_slip_increment: f64, pub update_normals: bool,
                                 pub self_contact: bool, pub bucket_size: f64 }
pub struct ThermalContactOptions { pub conductance: f64, pub gap_conductance: Option<f64>,
                                   pub friction_heating: bool }
pub fn update_pairing(pairs: &mut [FaceContactPair], coords: &[[f64;3]],
                      u: &[[f64;3]], opts: &LargeSlidingOptions) -> Result<(), ContactError>;
pub fn self_contact_pairs(surface: &MasterSurface, coords: &[[f64;3]],
                          opts: &LargeSlidingOptions) -> Result<Vec<FaceContactPair>, ContactError>;
pub fn evaluate_thermal(pairs, coords, u, temperatures, state, opts: &ThermalContactOptions)
    -> Result<Vec<GapConductanceBlock>, ContactError>;
pub fn friction_heating_flux(pairs, coords, u, state, opts) -> Result<Vec<(usize, f64)>, ContactError>;
```

Requisitos: actualización de normales/parejas cada incremento (proyección
sobre la superficie deformada), detección de autoconctacto con bucketing
espacial (sin pares duplicados), contacto térmico acoplado y calentamiento por
fricción, `*ADJUST` sobre geometría deformada. Tests: deslizamiento de un
bloque sobre otro (fuerza tangencial estable, sin drift de gap), autoconctacto
de una superficie plegada (pares correctos, simetría), conductancia con
temperaturas no uniformes, calentamiento por fricción = `μ p v`, errores.
