# Estado del port a Rust — matriz por crate

Medido el **2026-12-14** sobre el árbol actual de `rust/`:

* **32 crates** en el workspace (`rust/Cargo.toml`).
* **209 420 líneas** de Rust (`find rust/crates -name '*.rs' -print0 | xargs -0 wc -l`).
* **1 844 tests** (`grep -rh '#\[test\]' rust/crates --include='*.rs' | wc -l`).
  Es el número de tests *registrados*, no el resultado de una ejecución.

Referencias de regresión: `reports/TRIAGE17.md` y `reports/suite.json` /
`reports/suite.md` (2026-12-14). Informes recientes de apoyo:
`SOLVER23`–`SOLVER31`, `CONTACT_BACKLOG10`–`12`, `EXPAND_INTEGRATION` y
`BACKLOG4_BEAM_SHELL`.

## Matriz por crate

| Crate | Propósito | Alcance implementado | Limitaciones conocidas | Tests | LOC | `../src` de referencia |
|---|---|---|---:|---:|---|
| `ccx-model` | Tipos compartidos del modelo y resultados | `Model`, `Step`, `StepResult`, materiales, secciones, sets, superficies, contacto, fluidos, sensibilidad, restart, cyclic, pretensión, `*CHANGE`, opciones de paso | Sin lógica de cálculo; tipos no soportados quedan como `ElementType::Unsupported` | 14 | 3 453 | `elements.f`, `materials*.f`, `*sections*.f`, `step.f`, `fluidsections.f`, `*s.f` |
| `ccx-input` | Parser de decks INP | Keywords, `*INCLUDE`, sets, superficies, MPCs, materiales, secciones, cargas, amplitudes, pasos, `*OUTPUT`, fluidos, sensibilidad, restart, thermal contact, `*COMPLEX FREQUENCY` | Quedan defectos de semántica de pasos/cargas (F14), `*DAMAGE EVOLUTION` sin lector y algunas opciones de `*HEAT TRANSFER` modal no llegan al solver | 162 | 12 217 | `readinput.c`, `read*.f`, `attach_*.f` |
| `ccx-fem` | Formulaciones y matrices de elemento | Sólidos `C3D4/6/8/8R/8I/10/15/20/20R`, plano `CPS*/CPE*`, truss; hourglass; elasticidad ortótropa/anisótropa con `*ORIENTATION`; elementos de usuario embebidos `US3`/`U1`; descriptores de expansión | `CPS8R`/`CPE8R` sin hourglass (como CalculiX); vigas/láminas nativas viven en otros crates; `US3`/`U1` aún no están enlazados en el solver/classifier | 100 | 12 804 | `shape*.f`, `gauss.f`, `mafillsm*.f`, `elastics.f`, `e_c3d*.f`, `shape8hr.f`, `hgstiffness.f`, `transformatrix.f` |
| `ccx-expand` | Expansión exacta 1D/2D → sólidos | `gen3delem.f`: numeración, grupos, secciones, capas composite, knot MPCs, truss hinges, conexiones, mapeo de cargas/BCs, provenance y recuperación nodal | Membranas composite de una sola capa; presión axisimétrica/no lineal no escalada; BC/cargas rotacionales sin knot aproximadas; `*TIE`/contacto/transform/user MPC sobre 1D/2D no regenerados; truss hinges caen al camino equivalente | 52 | 5 614 | `gen3delem.f`, `gen3dnor.f`, `gen3dfrom1d.f`, `gen3dfrom2d.f`, `gen3dtruss.f`, `knotmpc.f`, `fillknotmpc.f`, `gen3dconnect.f`, `changekon.f` |
| `ccx-solver` | Ensamblaje, constraints, procedimientos | DOF map, ensamblaje, BCs/MPC/tie/coupling, contacto (penalty, mortar, tied, massless proximal), expansión 1D/2D, static lineal y Newton, heat, dynamic HHT/explícito, frequency/SSSD con subespacio disperso, fluidos/CFD, sensitivity, pretensión, cyclic, transform, submodel, substructure, remesh, restart, GPU opcional | `*BUCKLE` sin rigidez geométrica; dinámica con `NLGEOM`/material no lineal o contacto implícito fuera; frecuencia con contacto/expansión/nonlinear fuera; Newton denso; 3 timeouts en TRIAGE17 (`chanson1`, `thread`, `metalforming`) | 216 | 36 735 | `mastruct*.c`, `boundary*.f`, `removeeq.f`, `equation*.f`, `mpc*.f`, `spooles*.c`, `pardiso*.c`, `nonlingeo.c`, `statics.f`, `step.f`, `dyna.c`, `heat*.f`, `massless.c`, `sensitivitys.f` |
| `ccx-io` | Escritores `.dat`/`.frd` y formatos auxiliares | `.dat` (`NODE/EL/SECTION/CONTACT PRINT`), `.frd` (`DISP`, `NDTEMP`, `STRESS`, `TOSTRAIN`, `FORC`, `ENER`, `FLUX`, `ERROR`, `PE`, `SDV`, `CONTACT`, `VSTRES`, `TURB3DF`, SSSD), expansión, extrapolación, section forces, `.cvg/.sta/.12d/.mtx/.rfn/.net` | Persisten diferencias de layout/expansión (F16), fuerzas integradas de `*SECTION PRINT` (F8), bloques `ELKE`/`CELS` de contacto/energía y layout `DUCT` | 182 | 17 947 | `resultsini.c`, `nodeprints.f`, `elprints.f`, `printoutelem.f`, `printoutnode.f`, `printoutface.f`, `frd.c`, `gen3delem.f`, `extrapolate.f`, `errorestimator.f`, `flowoutput.f` |
| `ccx-cli` | Binario `ccx-rs` | Args, dispatch, `.dat/.frd/.sta/.cvg`, `--procedure`, `--restart-read/write`, `--no-expand`, bucle de remallado, submodel, substructures, fluidos, sensibilidad | No enlaza EM, XFEM ni random; el staging de `*RESTART, READ` es del harness y la continuación tiene F18; cabecera de ayuda desactualizada | 28 | 4 188 | `CalculiXstep.c`, `CalculiX.c`, `openfile.f`, `restart*.f`, `submodels.f`, `resultsprint.f` |
| `ccx-beam` | Vigas `B21/B22/B31/B31R/B32/B32R` | Timoshenko equivalente, secciones rect/circ/pipe/box/general, 6 gdl/nodo, masa, cargas, resultados por estación × punto de sección; también se resuelven expandidas | F5: tensión lateral C3D8I, espesor nodal, rigidez C3D20 y output de sección; el equivalente B32/B32R es 5–11 % más flexible que el sólido expandido; sin end releases | 39 | 4 732 | `gen3dfrom1d.f`, `gen3dnor.f`, `beamgeneralsections.f`, `beamsections.f`, `beamextscheme.f`, `beamintscheme.f`, `beammpc.f` |
| `ccx-shell` | Láminas `S3/S4/S4R/S6/S8/S8R` | Lámina Mindlin/MITC, `*NORMAL`, offset, espesor nodal, capas `COMPOSITE`, recuperación por capa/superficie; `shell3` pasa por la vía expandida | F4: `shell1/2/4/5/7/etc.` siguen fallando; la lámina plana nativa aproxima la expansión (S8R usa regla completa 3×3, ≈5–7 % en `shell7`); falta recuperar rotaciones de lámina sin knot | 39 | 4 297 | `gen3dfrom2d.f`, `norshell3/4/6/8.f`, `shellsections.f`, `extrapolateshell.f`, `normals.f`, `nodalthicknesss.f` |
| `ccx-thermal` | Elemento térmico | Conducción, capacidad, `*DFLUX`, `*FILM`, `*RADIATE`, flujo; sólidos, plano, **CAX** y membranas; rutinas de acoplamiento termoelástico, `*GAP CONDUCTANCE` y calor modal | No vigas/láminas/truss/redes; la integración en el solver de `*COUPLED TEMPERATURE-DISPLACEMENT`, gap conductance y calor modal sigue pendiente; regla completa en vez de la de rigidez; F10 | 52 | 5 511 | `e_c3d_th.f`, `materialdata_th.f`, `film.f`, `radiate.f`, `gapconductances.f`, `gen3dmembrane.f`, `dflux.f` |
| `ccx-dynamics` | Núcleo numérico dinámico | Eigen denso, Newmark, Rayleigh, modal, steady-state, eigen complejo, diferencias centrales, marco rotante | Todo denso; no ensambla masas; F6/F9 y timeouts de dinámica; `*COMPLEX FREQUENCY` del solver es un fallback real | 48 | 4 085 | `dyna.c`, `fsub.f`, `fcrit.f`, `fsuper.f`, `steadystate.c`, `complexfreq.c`, `coriolissolve.f`, `arpack.c`, `prediction.c` |
| `ccx-material` | Materiales constitutivos | Elasticidad lineal, ortótropa/anisótropa con `*ORIENTATION`, Von Mises J2, `OrthotropicVonMises`, neo-Hooke, Newton denso | F2: return mapping ortótropo/`*VISCO`/creep y output de tensión anisótropa; Johnson–Cook y user materials van en `ccx-materials-advanced` | 46 | 3 817 | `linel.f`, `orthotropic.f`, `anisotropic.f`, `elastics.f`, `incplas_lin.f`, `rubber.f`, `plastic*.f` |
| `ccx-contact` | Contacto mecánico | Nodo-cara/cara-cara penalty, mortar dual, tied, damping (incl. `TANGENT FRACTION` F2F), gap conductance, `*ADJUST`, gran deslizamiento, autoconctacto, contacto térmico, superficies CAX/CPE/CPS, salida; algoritmo **proximal massless** real | Fricción constante por par; `contact16/17/19` están a 0.10–0.19 % en TRIAGE17 y `CONTACT_BACKLOG12` los reporta PASS tras el follower-load; quedan `contact12` (spring scaling/incremento final), `contact18` (ELKE/CELS/step explícito), punch/mortar/friction outputs en F3 | 98 | 14 382 | `contact*.f`, `gencontelem_n2f/f2f.f`, `spring*_n2f/f2f*.f`, `contactmortar.c`, `mortar.h`, `tiedcontact.c`, `massless.c`, `adjustcontactnodes.f` |
| `ccx-elements2` | Elementos 2D/especiales | `CAX3/4/4R/6/8/8R`, `M3D3/4/4R/6/8/8R`, `T3D3`, `GAPUNI`; `r=0` con límite analítico; hourglass en reducidas | Membranas planas sin rigidez de flexión (M3D4 bending pendiente); wedge de 2° equivalente; menos puntos de resultado que el sólido expandido | 37 | 4 028 | `gen3dfrom2d.f`, `shape*.f`, `e_c3d.f`, `dloads.f` |
| `ccx-nonlinear` | Driver Newton–Raphson | Convergencia, line search, adaptadores, historial, arc-length opcional | Solo driver; denso; sin el criterio de corrección estimada | 24 | 1 898 | `checkconvergence.c`, `nonlingeo.c`, `nonlinears.f`, `gennewt.f` |
| `ccx-heat` | Driver de transferencia de calor | Estacionario/transitorio theta, `*CFLUX`, `*DFLUX`, `*FILM`, `*RADIATE`, schedule, flujo nodal | LDL densa; F10 (radiación, transitorio, capacity, film); calor modal y acoplamiento fuera del driver | 19 | 1 930 | `heattransfers.f`, `thermmodel.f`, `cflux.f`, `e_c3d_rhs_th.f`, `resultstherm.f` |
| `ccx-fluid` | Fluidos 1D y bricks | `F3D8/F3D8R` Stokes/Oseen, redes `D`, Fanno, canales Bresse, orificios, boquillas, sellos, laberintos, bombas, branches, gas pipe rotativo | F1: channel-junction/CFD outlet/turbulencia/arterias; `ABSOLUTE TO RELATIVE`, Moehring/vortex, U1/UP1 y `PIPE MANNING FLEXIBLE` fuera; la documentación del crate aún declara los gas pipes rotativos fuera de alcance | 48 | 8 051 | `elements.f`, `network*.f`, `friction_coefficient.f`, `cd_*.f`, `gaspipe_rot.f`, `initialchannel.f`, `compfluidfem.c` |
| `ccx-elements3` | Elementos especiales | `SPRING1/2/A`, `MASS`, `DASHPOTA`, `*USER ELEMENT`, gasket | Subrutinas externas no enlazadas; gasket es extensión del port; spring linealizado por defecto; `US3`/`U1` no se resuelven aquí (los implementa `ccx-fem`) | 44 | 2 143 | `spring*.f`, `masss.f`, `dashdamp.f`, `e_damp.f`, `userelements.f`, `matrix2userelem.f` |
| `ccx-opt` | Sensibilidad, optimización, fatiga | Variables/respuestas, KS, sensibilidades, SLP, feasible direction, filtros forward/backward, Green functions/adjoint, sensibilidad de orientación, fatiga | F7: tablas `DFDNFIL`/feasible y convención de tensión principal; el solver aún clasifica Green (4) y orientación (6) como unsupported | 112 | 8 135 | `objectives.f`, `constraint.f`, `feasibledirection.c`, `objective_*.f`, `sensitivitys.f`, `stress_sen_*.c`, `hcfs.f`, `greens.f`, `sensi_orien.c` |
| `ccx-cyclic` | Simetría cíclica | Mapa de lados, MPCs con rotación, diámetros nodales y expansión; integrado en `ccx-solver` | F9/F12: `segment` todavía elige el modo axial del sector y no genera pares cos/sin con costura; acoplamiento cyclic-transform/pre-tensión incompleto | 19 | 1 725 | `cyclicsymmetrymodels.f`, `generatecycmpcs.f`, `transformatrix.f`, `near2d.f` |
| `ccx-substructure` | Condensación/superelementos | Guyan, Craig–Bampton, recuperación, IO de matrices, LU con pivoteo; `*MATRIX ASSEMBLE` con `.stiff`/`.mass` existentes | F13: `.mtx` de `substructure`/`substructure2` incompleto (3 líneas vs 551/8001); F18: `beamsuper`/`beamfsuper` difieren (`beampsuper2` pasa, `segmentsuper` sin referencia) | 24 | 2 488 | `reducematrix.f`, `writesubmatrix.f`, `readsubmatrix.f`, `substructuregenerates.f`, `matrix2userelem.f` |
| `ccx-restart` | Reinicio | Formato de texto v3 con CRC, lectura de v1/v2/v3, escritura/lectura determinista, integrado en el CLI | No es `.rout/.rin` de CalculiX; NaN no preserva payload; el staging de `*RESTART, READ` ya existe, pero `beamread`/`beamread2`/`beamread4` fallan por estado de continuación (F18) y `beamread3` depende de un writer unsupported | 32 | 7 576 | `restartwrite.f`, `restartread.f`, `restartshort.f` |
| `ccx-submodel` | Submodeling desde FRD | Lectura FRD ASCII, interpolación isoparamétrica, `*BOUNDARY, SUBMODEL`; integrado en el CLI | F11: interpolación FRD/temperatura y stepping NLGEOM; solo `TYPE=NODE`; sin `FORC` ni datasets modales | 31 | 2 734 | `submodels.f`, `getglobalresults.c`, `interpolsubmodel.f`, `basis.f`, `tempload*.f`, `init_submodel.f` |
| `ccx-regression` | Harness de regresión | Réplica `datcheck`/`frdcheck`, clasificación fina, MD/JSON, paralelo, timeout, staging de `*RESTART, READ` y copia de `.stiff`/`.mass` | Quedan 132 decks unsupported; un restart sin companion sigue unsupported | 74 | 4 819 | `../test/compare`, `datcheck.pl`, `frdcheck.pl` |
| `ccx-cfd` | Navier–Stokes incompresible | CBS/proyección, SUPG/PSPG, energía, k-ε/k-ω/BSL/SST, `VSTRES`/`TURB3DF`, `F3D4`/`F3D6`, constraints periódicas | Compresible, shallow water y cuerpo/Coriolis fuera; presión con PCG; turbulencia implícita; F1 (outlet/turbulencia) | 62 | 8 502 | `cfd*.f`, `compfluidfem.c`, `fluid*.f`, `e_c3d_v1rhs.f`, `compdt.f`, `frdfluidfem.f`, `e_c3d_prhs.f` |
| `ccx-em` | Electromagnetismo | Formulación A y A–V, 3/4 gdl/nodo, fuentes de corriente | Sin dominio 1 (`P`), Biot–Savart ni MPCs de interfaz; un solo material; sin bobinas shell; no integrado en `ccx-rs` (3 unsupported) | 29 | 3 951 | `electromagnetics.c`, `e_c3d_em.f`, `mafillem.f`, `mafillfreq_em.f`, `resultsem.f`, `magneticenergy.f` |
| `ccx-materials-advanced` | Materiales avanzados | Norton/Garofalo creep, Lemaitre, Drucker–Prager, Mohr–Coulomb, hormigón dañado, anisótropo, Johnson–Cook, damage initiation/evolution, user material model | Materiales externos ABAQUS/ANISO_CREEP/SINGLE_CRYSTAL sin portar; no todos los modelos están cableados; plasticidad+creep combinados pendientes | 76 | 9 037 | `incplas_lin.f`, `creeps.f`, `mohrcoulomb.f`, `anisotropic.f`, `umat_johnson_cook.f`, `calcdamage.f`, `umat_main.f` |
| `ccx-radiation` | Radiación de cavidad | Factores de vista (MC + analítico), radiosity, flujos netos, constantes físicas | MC en vez de malla 1280²; cavidades abiertas a 0 K; lista plana de parches | 40 | 2 406 | `radmatrix.f`, `radresult.f`, `calcview.f`, `physicalconstantss.f` |
| `ccx-xfem` | XFEM/grietas | Level sets, enriquecimiento, J/K, propagación | Una grieta; J 2D; sin contacto; no integrado en `ccx-rs` (`*CRACK` unsupported) | 13 | 2 062 | `xfem*.f`, `crack*.f`, `crackprop.f`, `stressintensity*.f`, `jintegral*.f` |
| `ccx-remesh` | Error y remallado | ZZ/SPR, refinado rojo tet/hex, `.rfn.inp`; bucle `*REFINE MESH` en el CLI | Interfaz no conforme; solo `C3D4/C3D8*`; geometría de esquinas en cuadráticos; `*USE REFINED MESH` no soportado | 38 | 3 011 | `errorestimator.f`, `writerefinemesh.f`, `calinput_rfn.f`, `refinemesh.c`, `generatetet_refine.f` |
| `ccx-random` | Campos aleatorios | Covarianzas, KL, RNG Box–Muller, salida de modos | Denso; no integrado en `ccx-rs`; `*ROBUST DESIGN` sigue unsupported | 17 | 1 186 | `autocovmatrix.f`, `randomfieldmain.c`, `mastructrand.c`, `randomval.f`, `writerandomfield.f` |
| `ccx-bench` | Benchmarks de rendimiento | Elementos, ensamblaje, solver, crossover denso/sparse, I/O, e2e, GPU opcional, informe MD/JSON | Sin `unsafe`; e2e vacío en el informe actual (`--skip-e2e`); timings single-thread | 29 | 3 956 | — (mide el port; no traduce una rutina original) |

## Totales

| Métrica | Valor |
|---|---:|
| Crates | 32 |
| Líneas de Rust | 209 420 |
| `#[test]` registrados | 1 844 |
| Decks del harness | 642 (643 `*.inp` menos el `*.rfn.inp` generado) |

## Regresión vigente (TRIAGE17, 2026-12-14)

`reports/TRIAGE17.md` / `reports/suite.json` / `reports/suite.md`:

| Estado | Casos |
|---|---:|
| pass | **189** |
| fail | **202** |
| unsupported | **132** |
| error real | **69** |
| missing reference | **50** |
| **total** | **642** |

`suite.json` agrupa `errors: 119` = 69 errores reales + 50 referencias
ausentes. Hay **391 decks con comparación numérica real** (189 pass + 202
fail). Frente a TRIAGE16: +4 pass (`beampsuper2`, `pipempc1`, `pipempc2`,
`shell3`), −1 fail, −8 unsupported, +4 errores reales y +1 missing reference.
El staging de `*RESTART, READ` y los `.stiff`/`.mass` de `*MATRIX ASSEMBLE`
redujeron los unsupported; `artery3/4/5` y `pipempc3` son regresiones de
convergencia del Newton de red.

`CONTACT_BACKLOG12` (posterior a la instantánea de TRIAGE17) reporta
`contact16/17/19` como PASS con el árbol actual, todavía no reflejado en
`suite.json`. La tabla de errores de `TRIAGE17` describe `acouquad`,
`cycliccontact` y `gaspipe8-cfd-pressure-split` como fallos de runtime,
mientras `suite.json` los detalla como timeout >1200 s; `TRIAGE17` solo cuenta
`chanson1`, `thread` y `metalforming` como timeouts.

Referencias: `reports/TRIAGE17.md`, `reports/suite.md`,
`reports/BENCHMARKS.md` (rendimiento, 2026-12-03).
