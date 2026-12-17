# Lo que falta por hacer — CalculiX Rust port

Actualizado: 2026-12-17 · Fuente: `reports/TRIAGE22.md` / `reports/suite.json`.

## Estado de partida

| Estado | Decks | % |
|---|---:|---:|
| Pasan | 222 | 34,6 % |
| Fallan (comparan mal) | 202 | 31,5 % |
| No soportados | 101 | 15,7 % |
| Error (no llegan a comparar) | 66 | 10,3 % |
| Sin referencia (`.frd.ref`) | 51 | 7,9 % |
| **Total** | **642** | |

32 crates, ~217.700 líneas Rust, ~1.880 tests, golden CLI 30/30, `cargo test --workspace` verde.

---

## 1. No soportados (101 decks)

| Decks | Qué falta | Crate |
|---:|---|---|
| 22 | No linealidad geométrica/material en `*DYNAMIC` (rigidez geométrica, plasticidad, etc. en dinámica) | `ccx-solver` (`dynamic.rs`) |
| 10 | Frecuencia con contacto / expansión térmica / material no lineal | `ccx-solver` (`frequency.rs`) |
| 9 | Elementos `DCOUP3D` (acoplamiento distribuyente) | `ccx-solver` / `ccx-contact` |
| 9 | `*MODEL CHANGE` (nacimiento/muerte de elementos y contacto, con cargas y estado) | `ccx-solver` |
| 8 | `*USER MATERIAL` externos/no portados (`ABAQUS`, `ABAQUSNL`, `ANISO_CREEP`, `CT3D_BENCHMARK`) | `ccx-material` / `ccx-solver` |
| 5 | `*COUPLED TEMPERATURE-DISPLACEMENT` (driver escalonado; bloqueo `HFL`+`S` en `IntegrationPointResult`) | `ccx-solver` / `ccx-thermal` / `ccx-io` |
| 5 | `*CFD, COMPRESSIBLE` / `*CFD, SHALLOW WATER` | `ccx-cfd` |
| 4 | Contacto en `*DYNAMIC` implícito (HHT sin fuerza de contacto) | `ccx-solver` (`dynamic.rs`) |
| 3 | Calor modal (`*HEAT TRANSFER, FREQUENCY/MODAL DYNAMIC`) | `ccx-solver` (`heat.rs`) + escritor de eigenvalores térmicos |
| 3 | Buckling (`(K + λ K_geo)φ = 0`) | `ccx-solver` |
| 3 | `*GAP CONDUCTANCE` en contacto térmico (interfaz N2F/F2F) | `ccx-solver` (`heat.rs`) / `ccx-contact` |
| 3 | Electromagnetismo (`ccx-em` existe, sin conectar a solver/CLI) | `ccx-solver` / `ccx-cli` |
| 2 | `*CREEP, LAW=USER` | `ccx-material` (externo) |
| 2 | `*CHANGE CONTACT TYPE` | `ccx-solver` |
| 2 | Elemento no lineal sobre fallback equivalente (`contact11` B32R, `load1` S8) | `ccx-expand` / solver |
| 2 | `*TIE MULTISTAGE` | `ccx-solver` (`mpc.rs`) |
| 2 | Condiciones iniciales de usuario | `ccx-input` / `ccx-solver` |
| 1 | `beamread3` (el write companion `beamwrite3` usa dinámica NLGEOM) | `ccx-solver` / harness |
| 1 c/u | `*TEMPERATURE, FILE=`, random response, `*USE REFINED MESH`, Newton gravity, muelle no lineal, calor B32 (`wire`) | varios |

---

## 2. Fallan la comparación (202 decks)

| Grupo | Decks | Qué falta | Crate |
|---|---:|---|---|
| F1 Fluido/CFD | 6 | `networkmpc2` (`STTEMP` estática), `coucylcent2` transitorio `*CFD`, `poi2dturb` `V3DF`, canal/junction, `slant` (referencia de temperatura obsoleta) | `ccx-solver`/`ccx-fluid`/`ccx-cfd` |
| F2 Materiales | 19 | Return mapping/plasticidad ortotrópica/creep (`anipla2/3/4`, `changefric`, `mohr2` convergencia), salida de cristal/Ogden | `ccx-material`, `ccx-materials-advanced`, solver |
| F3 Contacto | 24 | `contact12` (bloque final/incremento de longitud cero), fricción, `punch*`, mortar, `*ADJUST` | `ccx-solver`/`ccx-contact` |
| F4 Láminas S8R/S8 | 11 | Cinemática/rotaciones y salida (capas, `σzz`, `shellnor`) | `ccx-shell`/solver |
| F5 Vigas B31/B32 | 17 | Tensiones laterales/cortante, secciones variables, masas/frecuencias B32R | `ccx-beam`/solver |
| F6 Dinámica | 12 | `zerovel`, `equrem*`, energías/velocidades explícitas, schedules | `ccx-solver` (`dynamic.rs`) |
| F7 Sensibilidad/Green | 20 | Cabeceras/recuento FRD de Green, derivada `SOR` analítica, `DFDNFIL` | `ccx-solver`/`ccx-opt`/`ccx-io` |
| F8 `*SECTION PRINT` | 5 | Fuerzas integradas (tensiones del solver) | `ccx-io`/solver |
| F9 Frecuencia/modal/cíclico | 8 | Pares cos/sin y seam cíclico, eigencomplejo real, masa B32R | `ccx-solver`/`ccx-cyclic`/`ccx-dynamics` |
| F10 Térmica | 9 | Transitorios, radiación, redes con calor | `ccx-solver` (`heat.rs`) |
| F11 Submodelos | 8 | Interpolación/FRD de submodelos (proyección, `MASTER=2D`) | `ccx-solver`/`ccx-submodel` |
| F12 Pretensión/cíclico | 5 | Normales de superficie MPC, acoplamientos | `ccx-solver` |
| F13 Subestructuras | 2 | Ensamblaje/salida `.mtx` | `ccx-solver`/`ccx-cli` |
| F14 Pasos/cargas/ecuaciones | 13 | Semántica `*BOUNDARY`/`*CLOAD`/`*EQUATION`, cambios entre pasos | `ccx-input`/solver |
| F15 Sólidos NLGEOM/contacto | 8 | Convergencia/parches no lineales | `ccx-solver` |
| F16 Expansión/salida 1D-2D | 22 | Mapeo capa/propietario y bloques `.frd`/`.dat` | `ccx-solver`/`ccx-io` |
| F17 Membranas/truss/user material | 4 | `membrane3` FORC de nodos intermedios, salida | solver/`ccx-io` |
| F18 Restart/matrices | 5 | Continuación de estado y ensamblaje de superelementos | `ccx-solver` (`restart.rs`) |
| F19 Elementos de usuario | 4 | Salida de `US3`/`U1` (`freq_test`, `lin_stat_*`) y US3 térmico | `ccx-solver`/`ccx-fem` |

---

## 3. Error (no llegan a comparar, 66 decks)

| Decks | Causa | Crate |
|---:|---|---|
| 12 | Sistema estático/reducido singular (`beamhtfc*`, `disk2`, `furnace`, `pipe2`, `interface1`, `pret5/6`, `contact4bad/tet`…) | solver |
| 9 | Incremento no lineal no converge (`anipla2`–`4`, `changefric`, `mohr2`, `bolt`, `friction1`, `cycliccontact`, `beampd`) | solver/material |
| 7 | Sin `*ELASTIC` / tensor elástico inválido (`beamhf`, `beampl`, `opt1dp`, `tensor_ro_*`, `acou3/4`) | parser/solver |
| 6 | Conversión cíclica/MPC (`couseg2`, `fullseg`, `segmenttet*`, `ringfcontact5`, `opt2`) | solver/`ccx-cyclic` |
| 4 | Tangente singular (`anipla_nl_st`, `cubef2f1/2`, `rotor2`) | solver |
| 4 | Transferencia de calor (`axrad2`, `beamhtbo`, `beamth`, `tempdiscon`) | solver/`ccx-thermal` |
| 4 | Sensibilidad de frecuencia no implementada (`beam_sens_freq_coord2/3`, `sens_freq_disp_cyc_*`) | solver |
| 4 | Timeouts >1200 s (`chanson1`, `thread`, `metalforming`, `beampiso2`) | rendimiento/contacto |
| 4 | Sensibilidad sin paso estático previo (`beam_sens_freq_coord1`, `sens_modalstress`, `transition`, `sens_freq_orien`) | solver |
| 3 | Fallback de expansión + no lineal no soportado (`section4`, `swing`, `contact4badnl`) | solver/expand |
| 2 | US3 térmico NLGEOM (`lin_stat_initial_temp_condition`, `lin_stat_th_gradient`) | solver |
| 2 | Material de usuario embebido en runtime (`acouquad`, `largerot7`) | material/solver |
| 2 | Normal de superficie en pretensión (`pret2`, `pret7`) | solver |
| 1 c/u | `beamhtfc2` (writer de restart), `beamhtbf` (`*DFLUX,BF`), `submodelbeampdouble` (FRD submodel) | solver/io |

---

## 4. Sin referencia (51 decks — mantenimiento del test set)

Decks que ya ejecutan pero no tienen `.frd.ref` en `../test`:
`beam8f`, `beamdy1`–`beamdy19` (incl. `bm`/`dd`), `beamdynamic2`, `beamf2`, `beamfsh1`,
`beamfstrucdamp`, `beamptied7`, `dashpot1`–`dashpot3`, `dloadlin20f`, `dloadlinIf`,
`mass2`, `shellf`, `shellf2`, `simplebeampipe3`, `spring3`–`spring5`, `segdyn`,
`segmentbeam*`, `segmentface`, `segmentmass`, `segmentnum`, `segmentsuper`,
`segststate`, `rotor`, `rotor3`, `userbeam3`.

No es un defecto del solver: hay que generar esos `.frd.ref` con el CalculiX original.

---

## 5. Trabajo transversal

- **Documentación**: refrescar `README.md`, `PORTING.md` y `reports/STATUS.md` con las cifras de TRIAGE22 (están a TRIAGE17).
- **Benchmarks**: regenerar `reports/BENCHMARKS.md` con la sección end-to-end completa y el grafo GPU; medir de nuevo tras los cambios de solver.
- **Cobertura de tests**: añadir golden para cada deck que salga de `Unsupported`.
- **Rendimiento**: `thread`/`metalforming` (contacto+pretensión), `beampiso2`, `chanson1`; eigensolver disperso; perfilado del contacto.
- **Paquete/entrega**: CI (`cargo test --workspace` + `ccx-regression --quick`), `cargo fmt --check`, clippy, documentación de usuario y ejemplos.
- **GPU opcional**: mantener el backend `cubecl` (feature `gpu`/`gpu-cpu`) actualizado y con tests de regresión (hoy f32/wgpu, ~1,5× en malla media).
- **Paridad de errores/mensajes**: revisar mensajes de error y warnings frente a CalculiX.

---

## 6. Orden recomendado (impacto = decks desbloqueados)

1. **Contacto**: `contact12` (incremento final), fricción/punch/mortar y salida (`ccx-solver` + `ccx-contact`) — 24 FAIL.
2. **Sensibilidad/Green**: cabeceras/líneas FRD, derivada analítica `SOR`, `DFDNFIL` — 20 FAIL.
3. **Materiales**: convergencia `anipla2/3/4`, `changefric`, `mohr2`; salida cristal/Ogden — 19 FAIL + 3 ERROR + 8 Unsupported.
4. **Fluidos ponderados**: `networkmpc2` (hook `static_temperature` en CLI), `coucylcent2`, `poi2dturb`, `slant` — 6 FAIL + 5 Unsupported.
5. **Calor**: sistema singular red–sólido (`beamhtfcaero*`, `beamhtfcnu`), transitorios — 9 FAIL + 6 ERROR.
6. **Restart/subestructura/`segment1`** — 5+2 FAIL + 1 ERROR.
7. **US3/U1** salida y térmico, `userbeam3` — 4 FAIL + 2 ERROR.
8. **Membranas y salida 1D/2D**: `membrane3` FORC, layout — 22+4 FAIL.
9. **Cíclico cos/sin**, eigencomplejo real, masa B32R — 8 FAIL + 10 sin referencia.
10. **Vigas/láminas**: B31/B32/S8R y salida de secciones — 17+11 FAIL.
11. **Dinámica**: `zerovel`/`equrem*`, energías; **frecuencia/modal/SSSD**.
12. **`*SECTION PRINT`**, **submodelos**, **pretensión/cíclico**, **pasos/cargas/ecuaciones**.
13. **No soportados grandes**: `*MODEL CHANGE`, `*COUPLED`, `*GAP CONDUCTANCE`/calor modal, DCOUP3D, dinámica NL, frecuencia NL, Green/EM, `*CFD` compresible.
