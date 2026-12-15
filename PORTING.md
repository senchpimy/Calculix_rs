# Porting notes

Correspondencia entre CalculiX original (`../src`, Fortran/C) y los crates
Rust del workspace, estado real de los hitos y plan de lo que queda. La matriz
detallada por crate (LOC, tests, limitaciones) está en
[`reports/STATUS.md`](reports/STATUS.md); el triaje vigente en
[`reports/TRIAGE17.md`](reports/TRIAGE17.md); la instantánea numérica en
`reports/suite.json`; el rendimiento en `reports/BENCHMARKS.md`.

Estado medido el 2026-12-14: **32 crates**, **209 420 líneas**, **1 844
`#[test]`**. Regresión vigente (TRIAGE17 / `suite.json`): **189 pass / 202
fail / 132 unsupported / 69 error real / 50 missing reference** sobre 642
decks. Frente a TRIAGE16: +4 pass, −1 fail, −8 unsupported, +4 errores reales
y +1 missing reference.

## Mapa original → Rust

| Original | Rust | Estado |
|---|---|---|
| `readinput.c`, `read*.f`, `attach_*.f` | `ccx-input` | Parser keyword-driven, `*INCLUDE`, sets, superficies, MPCs |
| Tipos de `read*.f`, secciones, materiales, pasos | `ccx-model` | Tipos compartidos del modelo |
| `shape*.f`, `gauss.f`, `mafillsm*.f`, `elastics.f`, `hgstiffness.f` | `ccx-fem` | Sólidos, plano, truss, hourglass, ortótropo, `US3`/`U1` |
| `gen3delem.f`, `gen3dnor.f`, `gen3dfrom1d/2d.f`, `knotmpc.f` | `ccx-expand` | Expansión exacta 1D/2D → sólidos y MPCs |
| `gen3dfrom2d.f`, `e_c3d.f` (CAX/membranas) | `ccx-elements2` | CAX, membranas, `T3D3`, `GAPUNI` |
| `spring*.f`, `masss.f`, `dashdamp.f`, `userelements.f` | `ccx-elements3` | Springs, mass, dashpot, user element |
| `gen3dfrom1d.f`, `gen3dnor.f`, `beam*.f` | `ccx-beam` | Vigas Timoshenko equivalentes |
| `gen3dfrom2d.f`, `norshell*.f`, `shell*.f` | `ccx-shell` | Láminas Mindlin/MITC, capas |
| `e_c3d_th.f`, `heat*.f`, `film.f`, `radiate.f`, `gapconductances.f` | `ccx-thermal` | Elemento térmico, membranas, CAX, gap/coupled/modal |
| `heattransfers.f`, `thermmodel.f` | `ccx-heat` | Driver térmico |
| `contact*.f`, `mortar*.f`, `tiedcontact.c`, `massless.c` | `ccx-contact` | Penalty, mortar, tied, gran deslizamiento, massless proximal |
| `linel.f`, `orthotropic.f`, `anisotropic.f`, `incplas_lin.f`, `rubber.f` | `ccx-material` | Elasticidad, ortótropo, J2, neo-Hooke |
| `creeps.f`, `mohrcoulomb.f`, `umat_johnson_cook.f`, `calcdamage.f` | `ccx-materials-advanced` | Creep, daño, DP, MC, Johnson–Cook |
| `checkconvergence.c`, `nonlingeo.c` | `ccx-nonlinear` | Driver Newton |
| `dyna.c`, `fsub.f`, `steadystate.c`, `arpack.c` | `ccx-dynamics` | Eigen, Newmark, modal, steady-state |
| `mastruct*.c`, `boundary*.f`, `spooles*.c`, `mpc*.f` | `ccx-solver` | Ensamblaje, constraints, procedimientos |
| `resultsini.c`, `frd.c`, `gen3delem.f`, `extrapolate.f` | `ccx-io` | `.dat`, `.frd`, expansión, extrapolación |
| `CalculiXstep.c`, `CalculiX.c` | `ccx-cli` | Binario `ccx-rs` |
| `cyclicsymmetrymodels.f`, `generatecycmpcs.f` | `ccx-cyclic` | Simetría cíclica |
| `reducematrix.f`, `writesubmatrix.f` | `ccx-substructure` | Guyan y Craig–Bampton |
| `submodels.f`, `interpolsubmodel.f`, `tempload*.f` | `ccx-submodel` | Submodeling desde FRD |
| `restartwrite.f`, `restartread.f` | `ccx-restart` | Restart en formato de texto propio v3 |
| `errorestimator.f`, `refinemesh.c`, `writerefinemesh.f` | `ccx-remesh` | Estimador ZZ y refinado |
| `xfem*.f`, `crack*.f`, `jintegral*.f` | `ccx-xfem` | Level sets, J/K, propagación |
| `radmatrix.f`, `radresult.f` | `ccx-radiation` | Factores de vista y radiosity |
| `network*.f`, `friction_coefficient.f`, `gaspipe_rot.f` | `ccx-fluid` | Redes `D`, canales, Fanno, rotativos, Stokes/Oseen |
| `cfd*.f`, `compfluidfem.c` | `ccx-cfd` | Navier–Stokes incompresible, energía, turbulencia |
| `electromagnetics.c`, `e_c3d_em.f` | `ccx-em` | Inducción A / A–V |
| `objectives.f`, `sensitivitys.f`, `hcfs.f`, `greens.f` | `ccx-opt` | Sensibilidad, optimización, fatiga, Green |
| `autocovmatrix.f`, `randomfieldmain.c` | `ccx-random` | Campos aleatorios |
| `../test/compare`, `datcheck.pl`, `frdcheck.pl` | `ccx-regression` | Harness de regresión |
| — | `ccx-bench` | Benchmarks del port (elementos, solver, I/O, GPU) |

## Hitos: DONE vs REMAINING

| Hito | Estado | Nota |
|---|---|---|
| Parser INP completo | DONE | Quedan defectos de semántica F14 y opciones de calor modal |
| Sólidos, plano y truss | DONE | `ccx-fem`; hourglass en reducidas |
| Expansión exacta 1D/2D → sólidos | DONE | `ccx-expand`; layout de salida y membranas/capas en F16/F17 |
| Vigas `B21/B22/B31/B32` | DONE | Equivalente + expansión; F5 pendiente |
| Láminas `S3/S4/S4R/S6/S8/S8R` | DONE | Capas, `*NORMAL`, offset; `shell3` pasa; F4 pendiente |
| CAX, membranas, `T3D3`, `GAPUNI` | DONE | Membranas expandidas; `membrane1/2` pasan; `membrane3` falla en FORC |
| Springs, mass, dashpot, user elements | DONE | Subrutinas externas no enlazadas |
| `US3`/`U1` embebidos | DONE (crate) | Implementados en `ccx-fem`; solver/classifier aún los bloquea |
| Contacto penalty/mortar/tied/gran deslizamiento/térmico | DONE | Integrado; F3 pendiente |
| Contacto `Massless` proximal | DONE | Algoritmo real en `ccx-contact`/`dynamic.rs`; `contact15/15lin` pasan |
| No lineal estático (`NLGEOM`, plástico, creep, daño) | DONE | F2/F15/F17; `anipla2/3/4` no convergen |
| Térmica estacionaria/transitoria | DONE | CAX y membranas; F10 pendiente |
| `*GAP CONDUCTANCE`, acoplamiento y calor modal | **REMAINING** | Rutinas elementales en `ccx-thermal`; falta integrarlas en el solver |
| Dinámica implícita/explícita/modal | DONE | HHT, explícito, massless; F6 y timeouts pendientes |
| Frecuencia y `*STEADY STATE DYNAMICS` | DONE | Subespacio disperso >400 gdl; F9; complejos/`rotor*` REMAINING |
| Fluidos: redes, canales, branches, Fanno, rotativos, CFD | DONE | F1; secciones `ABSOLUTE TO RELATIVE`/vortex/U1/UP1/PIPE MANNING REMAINING |
| EM | DONE (crate) | No integrado en `ccx-rs`; sin dominio `P`/Biot–Savart |
| Optimización/sensibilidad/fatiga | DONE (núcleo) | F7; Green y orientación en crate pero integración REMAINING |
| XFEM | DONE (crate) | No integrado; `*CRACK` unsupported |
| Remallado y estimador ZZ | DONE | Bucle `*REFINE MESH`; `*USE REFINED MESH` REMAINING |
| Submodeling | DONE (integrado) | F11: interpolación FRD/temperatura pendiente |
| Restart | DONE (formato propio v3, staging en harness) | F18: `beamread`/`beamread2`/`beamread4` fallan por estado de continuación; `beamread3` depende de writer unsupported |
| Simetría cíclica | DONE (integrado) | F9/F12: cos/sin y costura (`segment*`) pendientes |
| Subestructuras/superelementos | DONE (integrado, `*MATRIX ASSEMBLE` con `.stiff`/`.mass`) | F13: `.mtx` incompleto; F18: `beamsuper`/`beamfsuper` difieren (`beampsuper2` pasa) |
| GPU opcional CubeCL | DONE | Feature `gpu`, `f32`/wgpu, 1.504× en malla media |
| Benchmarks | DONE | `reports/BENCHMARKS.md` (2026-12-03) |
| `*BUCKLE` | **REMAINING** | Sin rigidez geométrica |
| Acoplamiento temperatura–desplazamiento | **REMAINING** | `*COUPLED TEMPERATURE-DISPLACEMENT` |
| Materiales de usuario externos | **REMAINING** | ABAQUS/ANISO_CREEP/SINGLE_CRYSTAL y subrutinas |
| Rendimiento y timeouts | **REMAINING** | `chanson1`, `thread` y `metalforming` >1200 s en TRIAGE17 |
| Validación final y cierre | **REMAINING** | 202 fail + 69 errores reales en TRIAGE17 |

## Plan de lo que queda

1. **Contacto**: `contact12` (escalado de muelles e incremento final),
   `contact18` (`ELKE`/`CELS` y paso explícito N2F), punch, mortar, salida de
   fricción y `thread`/`metalforming`; `contact16/17/19` están a 0.10–0.19 %
   en TRIAGE17 y `CONTACT_BACKLOG12` los reporta PASS tras el follower-load;
   después `contact7/8/9` con `*GAP CONDUCTANCE` acoplado al driver térmico.
2. **Materiales**: convergencia de `anipla2/3/4`, return mapping ortótropo,
   `*VISCO`/creep, `inistrain2`, `concretebeam` y tensión anisótropa.
3. **Fluidos/CFD**: `channeljoint*`, `coucyl*`, `poi2dturb`, `slant`, outlet y
   turbulencia; secciones `ABSOLUTE TO RELATIVE`/Moehring/vortex, U1/UP1 y
   `PIPE MANNING FLEXIBLE`.
4. **Restart/subestructura (F18)**: estado de continuación de
   `beamread`/`beamread2`/`beamread4`, `beamread3` (writer dynamic NLGEOM),
   `beamhtfc2`, y salida de `beamsuper`/`beamfsuper`; completar `.mtx` de
   `substructure`/`substructure2` (F13).
5. **Expansión/salida**: layout de `damage1/2`, `membrane3` FORC/cortante,
   `shell1lin`, componentes planos y `*SECTION PRINT` (F8/F16/F17).
6. **Vigas/láminas**: F4/F5 (tensión lateral C3D8I, espesor nodal, rigidez
   C3D20, output de sección) y recuperación de rotaciones de lámina sin knot.
7. **Cíclico/frecuencia**: pares cos/sin y costura de `segment*`, `*COMPLEX
   FREQUENCY` real, masa B32R y F9.
8. **Dinámica**: `zerovel`/`equrem*`, energías, respuesta explícita y timeouts.
9. **Sensibilidad/optimización**: `DFDNFIL`/filtros, feasible direction,
   sensibilidad de frecuencia; integrar Green y `TYPE=ORIENTATION` en el solver.
10. **Térmica**: radiación, transitorio, film/NDTEMP/capacity; integrar calor
    modal y `*COUPLED TEMPERATURE-DISPLACEMENT`.
11. **Submodel/cyclic/pre-tensión**: interpolación FRD/temperatura y MPC de
    superficie.
12. **Semántica de pasos**: `OP=NEW`, herencia de boundaries, cargas
    centrífugas y `*EQUATION, REMOVE`.
13. **Integraciones pendientes**: enlazar `US3`/`U1` de `ccx-fem`, y EM/XFEM/
    random en `ccx-rs`; materiales externos de usuario.
14. **Cierre**: `*BUCKLE`, re-regresión final y documentación definitiva.

## GPU

No hay camino GPU obligatorio ni necesario para la corrección. La única vía
permitida es **[cubecl](https://github.com/tracel-ai/cubecl)**, fijada a
**0.11.4**, detrás de una feature Cargo **no-default** `gpu` (wgpu/WGSL) o
`gpu-cpu` (runtime LLVM de CubeCL, requiere LLVM). El camino CPU `f64` es el
obligatorio, el que se prueba por defecto y la referencia numérica de todos los
tests. El dispositivo calcula en `f32` porque WGSL no tiene `f64`; el error
relativo frente al CPU es ~1e-6 y la tolerancia se limita a `1e-6`.

Medición de `reports/BENCHMARKS.md` (2026-12-03): `cube-15` con 11 520 gdl
reducidos, CPU 69.9 ms frente a GPU 46.5 ms = **1.504×**, con 28.6 ms de setup
y 121 iteraciones GPU frente a 167 CPU.

## Oleadas de agentes: estado real

| Oleada | Alcance | Estado |
|---|---|---|
| 1 | `ccx-model`, `ccx-input`, `ccx-fem`, `ccx-solver`, `ccx-io`, `ccx-cli` | DONE |
| 2 | `ccx-beam`, `ccx-shell`, `ccx-thermal`, parser2 | DONE |
| 3 | `ccx-dynamics`, `ccx-nonlinear`, extrapolación/bloques, contacto inicial | DONE |
| 4 | `ccx-nonlinear`, `ccx-heat`, `ccx-fluid`, `ccx-elements3`, `ccx-opt` | DONE |
| 5 | `ccx-cyclic`, `ccx-substructure`, `ccx-restart`, `ccx-submodel`, `ccx-regression` | DONE |
| 6 | `ccx-cfd`, `ccx-em`, `ccx-materials-advanced`, `ccx-radiation`, contacto 3 | DONE |
| 7 | `ccx-xfem`, `ccx-remesh`, `ccx-random` | DONE (crates); EM/XFEM/random aún no enlazados al CLI |
| 8 | Expansión exacta, solver sparse, GPU, benchmarks, regresión y cierre | DONE parcial: benchmarks/GPU/regresión hechos; timeouts, validación y cierre REMAINING |

## Reglas de diseño

* Un crate por subsistema; sin acceder a las tripas de otro subsistema.
* La API y los tipos de resultado se definen en `ccx-model` y se extienden de
  forma aditiva, nunca rompiendo firmas.
* Cada formulación incluye: patch test, modos de cuerpo rígido, simetría/suma
  de filas y al menos un test contra `../test/*.dat.ref` cuando hay referencia.
* Sin `panic!` por datos de usuario: enums `thiserror` con contexto.
* Cero warnings (`cargo clippy --workspace --all-targets`).
