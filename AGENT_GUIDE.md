# Guía obligatoria para agentes del port a Rust

Estas reglas aplican a **todas** las oleadas de agentes que trabajen en
`rust/`. Léelas completas antes de tocar código.

## Versión y toolchain

* **Rust estable más reciente instalado (rustc/cargo 1.100, noviembre 2026).**
  Usa `cargo`/`rustc` sin sufijo. Si el toolchain estable estuviera en
  actualización y fallara, usa `cargo +1.95.0` (también soporta edition 2024)
  y avísalo en el informe final.
* **Edition 2024** (la última publicada; `--edition 2027` todavía no existe).
  No cambies la edición ni añadas `rust-toolchain.toml`.
* Usa características modernas cuando aporten claridad: let-chains
  (`if let Some(x) = opt && cond { ... }`), `Option::is_none_or`,
  `LazyLock`/`OnceLock`, `impl Trait + use<..>`, `#[expect(lint)]`,
  `slice::as_chunks`, `Vec::extract_if`, `array::from_fn`, `let ... else`.

## Librerías

* **GPU: solo [cubecl](https://github.com/tracel-ai/cubecl)**, y siempre detrás
  de una feature no-default `gpu` (`cubecl = { version = "*", optional = true }`
  fijada a una versión concreta, no `*`). El camino CPU es el obligatorio, el
  que se prueba por defecto y la referencia numérica.
* Dependencias mínimas y justificadas. Las actuales son `thiserror` y `anyhow`
  (CLI). No añadas crates de álgebra lineal, parsers, serialización o CLI sin
  aprobación explícita en el encargo: el objetivo es un port fiel, no envolver
  otras librerías.
* Nada de `unsafe` salvo necesidad demostrable (documentada). `#![forbid(unsafe_code)]`
  por defecto en cada crate.

## No adivinar

* **No inventes fórmulas, formatos ni convenios.** Antes de implementar:
  1. Lee el código original en `../src/*.f` y `../src/*.c` del subsistema que
     toca (`shape*, gauss, beam*, shell*, heat*, dyn*, contact*, frd.c`…).
     Usa `grep -rn "<nombre de rutina o símbolo>" ../src` para encontrar la
     implementación exacta.
  2. Lee los resultados de referencia en `../test/*.dat.ref` y `.frd.ref`.
  3. Lee la documentación teórica en `../doc/CalculiX.tex` (búscala por
     sección) y el manual de usuario si está disponible.
* Buscar una fórmula en internet **no es la fuente primaria y no sustituye al
  código original**. Solo se permite como material de contraste/teoría estándar
  (p. ej. Timoshenko, MITC4, radial return). Si el original y una referencia
  web discrepan, **manda el original**; documenta en el informe qué consultaste
  y por qué tu implementación reproduce a CalculiX.
* Si el original tiene una limitación, un convenio raro (orden de nodos,
  numeración de caras, signo de presiones, extrapolación de tensiones),
  **reprodúcelo** y documéntalo en comentarios y en el informe.
* Usa la implementación Rust existente como guía de estilo y de API:
  `ccx-model` (tipos), `ccx-input` (parser), `ccx-fem` (formulaciones),
  `ccx-solver` (ensamblaje/constraints), `ccx-io` (escritores). Extiende los
  tipos de forma **aditiva**; no rompas firmas existentes.
* Si encuentras un **error** en código ya portado (fórmula, convenio, API):
  - si está en tu crate, corrígelo y explica el fallo en el informe;
  - si está en otro crate, **no lo edites**: repórtalo con archivo/línea,
    evidencia (referencia en `../src` o test que falla) y el parche propuesto.

## Calidad obligatoria

* Sin `panic!` para errores de entrada de usuario: enums `thiserror` con
  contexto (archivo, línea, id de nodo/elemento).
* Sin warnings: `cargo clippy --all-targets -p <crate>` limpio.
* Tests obligatorios en cada entrega:
  * unitarios de las funciones nuevas;
  * patch test / rigidez / simetría / modos de cuerpo rígido en elementos;
  * al menos un test contra `../test/*.dat.ref` cuando el subsistema tenga
    referencia;
  * casos de error (modelo singular, Jacobiano nulo, MPC cíclico, deck
    malformado).
* Ejecuta `cargo test -p <crate>` hasta que pase todo. No ejecutes la suite
  completa del workspace si otros agentes están escribiendo; el integrador la
  ejecutará al final.
* No modifiques `../src`, `../test`, `../doc`, `rust/Cargo.toml` (salvo que el
  encargo lo autorice), ni crates ajenos.

## Informe final esperado

1. Archivos creados/modificados.
2. API pública nueva (firmas exactas).
3. Qué código original (`../src/...`) se usó como referencia y qué convenios
   se reprodujeron.
4. Tests añadidos y su resultado.
5. Desviaciones, limitaciones conocidas y errores encontrados en otros crates.
