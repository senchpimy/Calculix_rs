# Protocolo de trabajo autónomo

El usuario deja el proyecto en ejecución durante horas. A partir de aquí el
agente integrador debe **continuar solo**, sin pedir confirmación, siguiendo
este protocolo.

## Reglas

1. **No dejar el pipeline parado.** Cuando un agente termina: revisar su
   informe, ejecutar sus tests, y lanzar inmediatamente el siguiente encargo de
   la cola (`SPEC_WAVE*.md`) en un crate libre.
2. **Un crate, un agente.** Nunca dos agentes escribiendo el mismo crate.
   `ccx-model` y `ccx-input` solo los toca el agente `parser`.
3. **Integración continua.** Tras cada oleada, un agente integrador conecta los
   crates nuevos al flujo `inp → solver → dat/frd`, añade golden tests contra
   `../test/*.dat.ref` y deja `cargo test --workspace` verde (los fallos
   transitorios de otros agentes no cuentan como excusa para no integrar).
4. **Fuente de verdad**: `../src/*.f`, `../src/*.c`, `../test/*`, `doc/CalculiX.tex`.
   No adivinar fórmulas ni formatos; si el original y la web discrepan, manda el
   original.
5. **Calidad**: sin `unsafe`, sin `panic!` por datos de usuario, cero warnings,
   `cargo clippy --all-targets` limpio, tests analíticos + referencia.
6. **GPU**: solo con [cubecl](https://github.com/tracel-ai/cubecl), detrás de
   una feature no-default `gpu`; el camino CPU es obligatorio y es la
   referencia numérica.
7. **Registro**: cada oleada actualiza `PORTING.md` (qué se hizo, qué falta,
   referencias) y `README.md` (estado y limitaciones).

## Cola de trabajo (en orden)

- **Oleada 4 (en curso)**: parser2, nonlinear, heat, contact2, dynamics2,
  fluid, elements3, opt, solver2.
- **Oleada 5**: `ccx-cyclic`, `ccx-substructure`, `ccx-restart`,
  `ccx-submodel`, `ccx-regression` + **integración total** de las oleadas 2–4
  (elementos, procedimientos, materiales, salidas) + golden tests.
- **Oleada 6**: `ccx-cfd`, `ccx-em`, `ccx-materials-advanced`, `ccx-contact3`,
  `ccx-radiation`.
- **Oleada 7**: `ccx-xfem`, `ccx-remesh`, `ccx-random`, `ccx-substructure`
  (uso en solver), sensibilidad/optimización acoplada al solver.
- **Oleada 8**: rendimiento (paralelismo, GPU cubecl opcional), regresión de
  los 643 decks, documentación y cierre.

## Criterio de "terminado"

* Todos los decks de `../test` cuyo conjunto de features esté implementado
  pasan la comparación numérica con tolerancia `datcheck` (1e-3 relativo al
  máximo del bloque).
* `cargo test --workspace` verde y sin warnings.
* `README.md` con la matriz de compatibilidad real (no aspiracional).
* `PORTING.md` sin secciones "pendiente" que ya estén hechas.
