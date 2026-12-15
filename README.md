# CalculiX — port a Rust

Workspace de Rust que reimplementa **CalculiX CrunchiX** (`ccx`), el solver de
elementos finitos del directorio padre. El código original en Fortran/C
(`../src`) no se modifica: todo el port vive en `rust/`. El objetivo es un port
fiel, validado contra la suite de referencia `../test`, no envolver otras
librerías.

Estado medido el **2026-12-14**: **32 crates**, **209 420 líneas** de Rust y
**1 844 `#[test]` registrados**. La regresión vigente
(`reports/TRIAGE17.md` / `reports/suite.json`, 2026-12-14) da **189 pass /
202 fail / 132 unsupported / 69 error real / 50 missing reference** sobre 642
decks. La matriz por crate está en
[`reports/STATUS.md`](reports/STATUS.md), el rendimiento en
[`reports/BENCHMARKS.md`](reports/BENCHMARKS.md).

## Build y ejecución

Requisitos: **cargo/rustc 1.100** (estable) y **edition 2024**. No hay
`rust-toolchain.toml` a propósito, para recoger versiones estables nuevas; si
el toolchain estable estuviera en actualización, `cargo +1.95.0` también
soporta edition 2024.

```bash
cd rust
cargo build --release

./target/release/ccx-rs ../test/c3d6.inp    # escribe c3d6.dat / c3d6.frd
./target/release/ccx-rs c3d6                # añade .inp, como el ccx original
```

Flujo de trabajo:

```
job.inp  ──ccx-rs──▶  job.dat   (*NODE PRINT / *EL PRINT / *SECTION PRINT / *CONTACT PRINT)
                     job.frd   (DISP, NDTEMP, STRESS, TOSTRAIN, FORC, ENER, FLUX,
                                ERROR, PE, SDV, CONTACT, VSTRES, TURB3DF, SSSD)
                     job.sta   (resumen de incrementos, análisis no estático)
                     job.cvg   (convergencia, procedimientos iterativos)
                     job.net   (redes de canales)
```

Opciones del binario:

```text
ccx-rs [OPTIONS] <jobname|deck.inp>
  -i, --input <file>          deck de entrada (alternativa al posicional)
      --procedure <p>         fuerza el procedimiento de todos los pasos
                              (static|frequency|dynamic|heat|buckle)
      --restart-read <file>   continúa desde un fichero de restart
      --restart-write <file>  guarda el estado final como restart
      --no-expand             usa el elemento equivalente para vigas/láminas/
                              trusses/planos/membranas en vez de expandirlos
      --no-dat                no escribe .dat
      --no-frd                no escribe .frd
  -q, --quiet                 sin banner
```

Por defecto los elementos 1D/2D se **expanden** a sólidos con `ccx-expand`
(`gen3delem.f`), que es la formulación exacta de CalculiX. `--no-expand` deja
el camino de elemento equivalente (vigas Timoshenko, láminas Mindlin/MITC,
membranas planas) para depuración y regresión.

## Matriz de compatibilidad

`✅` implementado y validado en la suite; `🟡` implementado con fallos o
cobertura parcial; `⛔` no soportado. El detalle deck a deck está en
[`reports/TRIAGE17.md`](reports/TRIAGE17.md) y la instantánea numérica en
`reports/suite.json` / `reports/suite.md`.

| Área | Estado | Crate(s) | Situación real |
|---|---|---|---|
| Sólidos | ✅/🟡 | `ccx-fem`, `ccx-solver` | `C3D4/6/8/8R/8I/10/15/20/20R`, hourglass, ortótropo/anisótropo; F15 deja 8 fallos NLGEOM/contacto y F2 los materiales |
| Vigas y láminas | 🟡 | `ccx-expand`, `ccx-beam`, `ccx-shell`, `ccx-io` | Expansión exacta por defecto; `shell3` composite ya pasa y `beamlin`/`simplebeampipe4` pasan; F4/F5/F16 mantienen fallos de cinemática, rigidez y layout |
| Contacto | 🟡 | `ccx-contact`, `ccx-solver`, `ccx-io` | Nodo-cara, cara-cara, mortar, tied, gran deslizamiento, autoconctacto, CAX/térmico y **massless proximal**; `contact15/15lin` pasan; `contact16/17/19` quedan a 0.10–0.19 % en TRIAGE17 y `CONTACT_BACKLOG12` los reporta PASS después; F3 mantiene `contact12/18`, punch, mortar y friction |
| No lineal | 🟡 | `ccx-solver`, `ccx-nonlinear`, `ccx-material`, `ccx-materials-advanced` | `NLGEOM`, plástico, ortótropo, neo-Hooke, creep, daño, tensión/deformación inicial; F2/F15/F17 y `anipla2/3/4` no convergen; dinámica no lineal sigue fuera |
| Térmica | 🟡 | `ccx-thermal`, `ccx-heat` | `*HEAT TRANSFER` estacionario/transitorio, CAX, membranas y rutinas de gap conductance, acoplamiento termoelástico y calor modal; la integración de estas últimas en el driver sigue pendiente; F10 |
| Dinámica | 🟡 | `ccx-dynamics`, `ccx-solver` | HHT implícito, diferencias centrales, modal, Rayleigh y contacto explícito/massless; F6 deja 13 fallos y `chanson1`/`thread`/`metalforming` agotan 1200 s en TRIAGE17 |
| Frecuencia | 🟡 | `ccx-dynamics`, `ccx-solver` | Eigen denso y subespacio de bloques disperso >400 gdl, participación modal y `*STEADY STATE DYNAMICS`; F9 deja 8 fallos; `*COMPLEX FREQUENCY` solo tiene fallback real |
| Fluidos | 🟡 | `ccx-fluid`, `ccx-solver` | Redes `D`, Fanno, canales, orificios, bombas, branches, gas pipes rotativos y rama líquida; F1 deja 11 fallos (channel-junction/CFD outlet/turbulencia/`artery1`/`couseg`); `ABSOLUTE TO RELATIVE`, vortex, U1/UP1 y `PIPE MANNING FLEXIBLE` siguen fuera; el Newton mixto tiene 10 errores (`artery3`–`5`, `pipempc3`, CFD) |
| CFD | 🟡 | `ccx-cfd`, `ccx-solver` | CBS incompresible, energía, turbulencia k-ε/k-ω/BSL/SST, `F3D4/F3D6` y constraints periódicas; compresible y cuerpo/Coriolis fuera; F1 y errores de outlet/turbulencia |
| Electromagnetismo | 🟡 | `ccx-em` | Formulación A y A–V implementada; sin dominio `P`/Biot–Savart y **no enlazada en `ccx-rs`** (3 unsupported) |
| Optimización | 🟡 | `ccx-opt`, `ccx-solver` | Sensibilidades, SLP, feasible direction, filtros forward/backward, Green/adjoint, orientación y fatiga; F7 deja 11 fallos; Green (4) y orientación (6) aún se clasifican unsupported en el solver |
| XFEM | 🟡 | `ccx-xfem` | Level sets, J/K y propagación 2D; `*CRACK` sigue unsupported y el crate no está enlazado |
| Remallado | 🟡 | `ccx-remesh`, `ccx-solver`, `ccx-cli` | Bucle `*REFINE MESH` con estimador ZZ y refinado rojo; F16 incluye decks de malla; `*USE REFINED MESH` no soportado |
| Submodel | 🟡 | `ccx-submodel`, `ccx-solver`, `ccx-cli` | Interpolación desde FRD ASCII e integración en el CLI; F11 deja 8 fallos y 1 error |
| Restart | 🟡 | `ccx-restart`, `ccx-cli` | Formato de texto v3 (lee v1/v2/v3) con CRC, `--restart-read/write`; el harness ya hace staging de `*RESTART, READ`, pero `beamread`/`beamread2`/`beamread4` fallan por estado de continuación (F18), `beamread3` depende de un writer unsupported y `beamhtfc2` falla en el writer |
| Cíclico | 🟡 | `ccx-cyclic`, `ccx-solver` | MPCs de sector, diámetros nodales y expansión; F9/F12: `segment` no genera pares cos/sin con costura y falta acoplamiento cyclic-transform/pre-tensión |
| Subestructura | 🟡 | `ccx-substructure`, `ccx-solver`, `ccx-cli` | Guyan/Craig–Bampton, LU con pivoteo y `*MATRIX ASSEMBLE` con `.stiff`/`.mass` existentes (`beampsuper2` pasa); F13 deja 2 fallos de `.mtx` y F18 `beamsuper`/`beamfsuper` |
| GPU | ✅ opcional | `ccx-solver`, `ccx-bench` | CubeCL 0.11.4 tras la feature no-default `gpu` (wgpu/WGSL, `f32`); **1.504×** en malla media; CPU `f64` como referencia |
| Buckling | ⛔ | — | `*BUCKLE` sin rigidez geométrica; error claro |

## Tests

```bash
cd rust

# Toda la workspace (unitarios + integración)
cargo test --workspace

# Un crate concreto
cargo test -p ccx-solver

# Golden tests contra ../test/*.dat.ref
cargo test -p ccx-cli
```

Los tests cubren patch test, modos de cuerpo rígido, simetría, sumas de fila,
volúmenes, resultantes de presión, vigas, láminas, membranas, contacto,
materiales, frecuencia, dinámica, calor, fluidos, sensibilidad y no
linealidad.

### Regresión completa

`ccx-regression` reproduce `../test/compare`, `datcheck.pl` y `frdcheck.pl`
(bloques separados por línea vacía, error relativo al máximo del bloque,
tolerancia `1e-3`, NaN detectado):

```bash
cargo build -p ccx-cli
cargo run -p ccx-regression -- \
    --test-dir ../test \
    --binary target/debug/ccx-rs \
    --jobs 8 --timeout 1200 \
    --report reports/suite.md --json reports/suite.json
```

Opciones: `--filter <texto>`, `--keep-output`, `--work-dir <dir>`,
`--jobs <n>`, `--timeout <s>`, `--report <md>`, `--json <json>`. Regresión
vigente (`TRIAGE17` / `suite.json`, 2026-12-14): **189 pass, 202 fail,
132 unsupported, 69 errores reales, 50 referencias ausentes**; 642 decks y
391 comparaciones numéricas reales. Respecto a TRIAGE16: +4 pass
(`beampsuper2`, `pipempc1`, `pipempc2`, `shell3`), −8 unsupported y +4
errores reales.

### Benchmarks

```bash
cargo build --release -p ccx-cli -p ccx-bench
target/release/ccx-bench --skip-e2e
target/release/ccx-bench --skip-e2e --gpu     # requiere --features gpu
```

El informe `reports/BENCHMARKS.md` (2026-12-03, Ryzen 7 7700X, single-thread)
mide elementos (C3D8 ≈12.55 µs por rigidez+resultados), ensamblaje
(≈20.4 µs/elemento en cubos C3D8), solver sparse (cube-20: 24.6 s para 26 460
gdl reducidos), I/O y el crossover denso/sparse (`max_dense_dofs = 256`).

## GPU (CubeCL)

El camino GPU es **opcional** y no es la referencia numérica. Está detrás de la
feature Cargo **no-default** `gpu`, fijado a **CubeCL 0.11.4** con runtime
**wgpu/WGSL**. WGSL no tiene `f64`, así que el dispositivo calcula en `f32` y
convierte la matriz y los vectores desde `f64`; el solver CPU `f64` sigue
siendo el obligatorio y el que se prueba por defecto. La feature `gpu-cpu`
selecciona el runtime LLVM de CubeCL y requiere LLVM en build.

En el benchmark de malla media (`cube-15`, 11 520 gdl reducidos) el CG Jacobi
GPU tarda 46.5 ms frente a 69.9 ms del CPU: **1.504×**, con 28.6 ms de setup,
error relativo 4.74e-7 y 121 iteraciones GPU frente a 167 CPU. La tolerancia se
limita a `1e-6` porque un objetivo más fino queda por debajo del residual
`f32` representable.

```bash
cargo test -p ccx-solver --features gpu
cargo run --release -p ccx-bench --features gpu -- --quick --gpu --skip-e2e
```

## Arquitectura

| Capa | Crates | Responsabilidad |
|---|---|---|
| Datos | `ccx-model` | Tipos compartidos: malla, materiales, secciones, pasos, resultados |
| Entrada | `ccx-input` | Parser INP, `*INCLUDE`, sets, superficies, MPCs |
| Formulaciones | `ccx-fem` | Shape functions, Gauss, sólidos, plano, truss, hourglass, ortótropo, `US3`/`U1` |
| | `ccx-expand` | Expansión exacta 1D/2D → sólidos, knot MPCs, capas |
| | `ccx-elements2` | CAX, membranas, `T3D3`, `GAPUNI` |
| | `ccx-elements3` | Springs, mass, dashpot, user elements, gasket |
| | `ccx-beam` | Vigas Timoshenko `B21/B22/B31/B32` |
| | `ccx-shell` | Láminas Mindlin/MITC `S3/S4/S6/S8`, capas |
| | `ccx-thermal` | Conducción, capacidad, flujo, film, radiación, membranas, CAX |
| | `ccx-contact` | Contacto penalty, mortar, tied, gran deslizamiento, massless proximal |
| Constitutivo | `ccx-material` | Elasticidad isótropa/ortótropa, J2, neo-Hooke |
| | `ccx-materials-advanced` | Creep, daño, Drucker–Prager, Mohr–Coulomb, Johnson–Cook |
| Núcleo numérico | `ccx-dynamics` | Eigen, Newmark, modal, steady-state |
| | `ccx-nonlinear` | Driver Newton y convergencia |
| | `ccx-opt` | Sensibilidades, optimización, fatiga, Green |
| | `ccx-random` | Campos aleatorios y KL |
| | `ccx-substructure` | Condensación de superelementos |
| | `ccx-xfem` | Level sets, J/K, propagación de grieta |
| | `ccx-radiation` | Factores de vista y radiosity |
| | `ccx-fluid` | Fluidos 1D, canales, Fanno, Stokes/Oseen |
| | `ccx-cfd` | Navier–Stokes incompresible, energía, turbulencia |
| | `ccx-em` | Inducción electromagnética |
| Procedimientos | `ccx-solver` | Ensamblaje, constraints, static/heat/frequency/dynamic/fluid/sensitivity |
| | `ccx-heat` | Driver térmico |
| | `ccx-cyclic` | Simetría cíclica |
| | `ccx-submodel` | Interpolación de submodelos |
| | `ccx-restart` | Serialización de estado |
| | `ccx-remesh` | Estimación de error y refinado |
| Salida | `ccx-io` | `.dat`, `.frd`, `.sta`, `.cvg`, `.net`, expansión y extrapolación |
| Driver | `ccx-cli` | Binario `ccx-rs` |
| Validación | `ccx-regression` | Harness de los decks de `../test` |
| Rendimiento | `ccx-bench` | Benchmarks de elementos, solver, I/O y GPU |

## Limitaciones conocidas

* **Vigas/láminas**: la vía por defecto es la expansión exacta, pero quedan
  diferencias de rigidez, tensión lateral y layout de salida (F4/F5/F16). El
  equivalente Timoshenko B32/B32R es 5–11 % más flexible que el sólido
  expandido; el shell plano nativo aproxima la expansión y carece de dof de
  estiramiento. `shell3` composite pasa; `shell1/2/4/5/7` y `shellnor/shellbeam`
  siguen en F4.
* **Membranas**: `M3D4` nativo es plano y sin rigidez de flexión; la vía
  expandida usa membranas sopladas y `membrane1/2` pasan; `membrane3` falla en
  filas `FORC`/cortante a espesor medio.
* **Contacto**: el algoritmo massless proximal ya está implementado y
  `contact15/15lin` pasan; `contact16/17/19` están a 0.10–0.19 % en TRIAGE17
  (PASS en `CONTACT_BACKLOG12` tras el follower-load). Quedan `contact12`
  (escalado de muelles/incremento final), `contact18` (bloques
  `ELKE`/`CELS` y paso explícito), punch, mortar y salida de fricción (F3).
* **No lineal**: `anipla2/3/4` no convergen tras los cambios de daño; el
  return mapping ortótropo, `*VISCO`/creep y la tensión anisótropa siguen en
  F2. La dinámica con `NLGEOM`, material no lineal o contacto implícito está
  bloqueada (22+ unsupported).
* **Térmica**: F10 (radiación, transitorio, capacity, film/NDTEMP); las
  rutinas de `*GAP CONDUCTANCE`, acoplamiento y calor modal existen en
  `ccx-thermal` pero el solver aún no las integra.
* **Frecuencia**: eigen denso/subespacio; contacto, expansión térmica y
  material no lineal no están soportados; `*COMPLEX FREQUENCY` usa un fallback
  real y los modos complejos/`rotor*` no están completos. `segment*` no genera
  pares cos/sin cíclicos.
* **Fluidos/CFD**: `ABSOLUTE TO RELATIVE`, Moehring/vortex, U1/UP1 y
  `PIPE MANNING FLEXIBLE` no están portados; `channeljoint*`, `coucyl*`,
  `poi2dturb`, `slant` y errores de outlet/turbulencia siguen en F1.
* **Otras integraciones**: EM, XFEM y random están implementados como crates
  pero **no enlazados en `ccx-rs`**. Green y sensibilidad de orientación
  existen en `ccx-opt` pero el solver los clasifica unsupported. `US3`/`U1`
  existen en `ccx-fem` pero el classifier/solver aún los bloquea.
* **Restart/subestructura**: formato propio, no `.rout/.rin`; el staging de
  `*RESTART, READ` ya funciona, pero `beamread`/`beamread2`/`beamread4` fallan
  por estado de continuación, `beamread3` depende de un writer unsupported y
  `beamhtfc2` falla en el writer. `beamsuper`/`beamfsuper` difieren en F18 y
  `substructure`/`substructure2` siguen con `.mtx` incompleto (F13).
* **User materials/elements externos**: ABAQUS, ABAQUSNL, ANISO_CREEP,
  SINGLE_CRYSTAL[_CREEP], `umat_*` no embebidos y subrutinas externas no están
  disponibles.
* **Timeouts**: `chanson1`, `thread` y `metalforming` agotan 1200 s en
  `TRIAGE17`; la tabla de errores de `TRIAGE17` y `suite.json` discrepan en la
  clasificación de `acouquad`, `cycliccontact` y
  `gaspipe8-cfd-pressure-split` (runtime vs timeout).
* **Buckling** (`*BUCKLE`) no está soportado.

## No soportado (ver `TRIAGE17.md` / `suite.json`)

Lista de bloques que hoy se clasifican `Unsupported` o devuelven error claro:

* `*BUCKLE`; `*COUPLED TEMPERATURE-DISPLACEMENT`; `*MODAL HEAT TRANSFER`.
* Dinámica con `NLGEOM`, material no lineal o contacto implícito; frecuencia
  con contacto, expansión térmica o material no lineal.
* `DCOUP3D`; `*MODEL CHANGE`; `*RESTART, READ` sin companion o con writer
  unsupported (`beamread3`).
* `*GAP CONDUCTANCE` térmico; `*CHANGE PLASTIC/FRICTION/SURFACE BEHAVIOR/CONTACT TYPE`.
* Sensibilidad `TYPE=ORIENTATION`; Green function; `*ROBUST DESIGN`; response
  aleatoria; `*TIE MULTISTAGE`.
* `*CRACK`/XFEM; `*ELECTROMAGNETICS`; `*USE REFINED MESH`.
* Materiales externos `ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`,
  `SINGLE_CRYSTAL[_CREEP]`; elementos `US3`/`U1`; Mohr–Coulomb; Ogden; muelle
  no lineal; gravedad NEWTON; condiciones iniciales de usuario.
* Fluidos: `ABSOLUTE TO RELATIVE`, `VORTEX FORCED`, U1/UP1,
  `PIPE MANNING FLEXIBLE`; elementos `B32R`/`S8` en pasos no lineales/
  térmicos/contacto; `B32` en calor.
* Campo de temperatura desde FRD; evolución de daño (`*DAMAGE EVOLUTION`);
  material `CRACK`/user materials externos.

El desglose por deck, causa y crate responsable está en
[`reports/TRIAGE17.md`](reports/TRIAGE17.md), F1–F18, y la instantánea
numérica en [`reports/suite.json`](reports/suite.json); la tabla por crate en
[`reports/STATUS.md`](reports/STATUS.md).
