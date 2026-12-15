# Oleada 5 — contratos (arrancable en paralelo con la oleada 4)

Reglas: `AGENT_GUIDE.md` + `AUTONOMY.md`. rustc/cargo 1.100, edition 2024,
cubecl solo GPU opcional, no adivinar (fuente primaria `../src`, `../test`,
`../doc`), cero warnings, sin `unsafe`, sin `panic!` por datos de usuario. Un
crate, un agente. No tocar `ccx-model`/`ccx-input` (los posee el agente parser)
salvo que el encargo lo diga.

---

## 1. `ccx-cyclic` — simetría cíclica

Referencias: `src/cyclic*.f` (busca `ls ../src | grep -i cyclic`),
`src/orientation*.f`, `src/mpc*.f`, `doc/CalculiX.tex` (cyclic symmetry);
decks `greencyc*`, `cycliccontact`, `sens_freq_disp_cyc_*`.

```rust
pub struct CyclicOptions {
    pub sectors: usize,            // número de sectores de 360°
    pub angle_deg: f64,            // ángulo del sector (default 360/sectors)
    pub axis_point: [f64; 3],
    pub axis_dir: [f64; 3],        // normalizado internamente
    pub tolerance: f64,            // emparejamiento de nodos
}
pub struct CyclicSides { pub left: Vec<usize>, pub right: Vec<usize> } // índices 0-based
pub struct CyclicMap {
    pub pairs: Vec<(usize, usize)>,          // (nodo izquierdo, nodo derecho)
    pub rotation: [[f64; 3]; 3],             // rotación izquierda->derecha
    pub unmatched_left: Vec<usize>,
    pub unmatched_right: Vec<usize>,
}
pub enum CyclicError { /* thiserror */ }
pub fn build_map(coords: &[[f64; 3]], sides: &CyclicSides, opts: &CyclicOptions)
    -> Result<CyclicMap, CyclicError>;
pub fn cyclic_equations(map: &CyclicMap, dofs_per_node: usize, tolerance: f64)
    -> Result<Vec<ccx_model::Equation>, CyclicError>;   // u_right = R u_left
pub fn expand_displacements(coords: &[[f64; 3]], sector: &[[f64; 3]],
    map: &CyclicMap, opts: &CyclicOptions) -> Result<Vec<([f64;3],[f64;3])>, CyclicError>; // todas las copias
pub fn expand_to_full(coords: &[[f64;3]], sector_u: &[[f64;3]], opts: &CyclicOptions)
    -> Result<(Vec<[f64;3]>, Vec<[f64;3]>), CyclicError>;
```

Requisitos: emparejamiento por proyección sobre el eje + rotación (no por
distancia bruta), tolerancia relativa al tamaño del sector; ecuaciones de
acoplamiento con la rotación completa (traslaciones y rotaciones si
`dofs_per_node > 3`); detección de nodos sin pareja → error salvo que estén
sobre el eje; expansión de resultados al modelo completo con nodos duplicados
en las costuras coherentes. NO implementes contacto cíclico no lineal.

Tests: sector de 90° con 2 pares de nodos (ecuaciones exactas `cos/sin`),
mapa con nodos sobre el eje (se descartan), sectores=1 (identidad), error de
tolerancia, expansión de un campo lineal y continuidad en las costuras,
coordenadas rotadas correctamente, determinismo.

---

## 2. `ccx-substructure` — condensación y superelementos

Referencias: `src/reducematrix.f`, `src/writesubmatrix.f`, `src/readsubmatrix.f`,
`src/*super*.f`, `doc/CalculiX.tex` (substructuring); decks `substructure*`,
`beamfsuper`, `segmentsuper`.

```rust
pub struct SubstructOptions { pub method: ReductionMethod, pub modes: usize,
                              pub interface: Vec<usize> }   // dofs de interfaz
pub enum ReductionMethod { Guyan, CraigBampton, Static }
pub struct ReducedModel {
    pub n_full: usize,
    pub k: Vec<f64>,                     // reducida, fila-mayor
    pub m: Option<Vec<f64>>,
    pub transform: Vec<f64>,             // n_full x n_reduced, fila-mayor
    pub retained: Vec<usize>,
    pub eigenvalues: Option<Vec<f64>>,   // Craig-Bampton
}
pub enum SubstructureError { /* thiserror */ }
pub fn guyan(k: &[f64], m: Option<&[f64]>, interface: &[usize]) -> Result<ReducedModel, SubstructureError>;
pub fn craig_bampton(k: &[f64], m: &[f64], interface: &[usize], modes: usize)
    -> Result<ReducedModel, SubstructureError>;
pub fn recover(reduced: &ReducedModel, u_reduced: &[f64]) -> Result<Vec<f64>, SubstructureError>;
pub fn check_orthogonality(reduced: &ReducedModel, tolerance: f64) -> bool;
```

Requisitos: condensación estática exacta (Guyan), Craig-Bampton con modos
internos normalizados a masa unidad y ortogonales a la interfaz, recuperación
`u_full = T q`, eigenvalores internos devueltos, detección de interfaz vacía /
matriz singular / modos > internos. Tests: sistema 3-GDL analítico (Guyan),
viga 1D 20 GDL: frecuencias Craig-Bampton vs completas (2 % con 5 modos),
ortogonalidad `Tᵀ K T`, recuperación exacta de la solución estática, errores.

---

## 3. `ccx-submodel` — submodeling desde FRD

Referencias: `src/frd*.c`, `src/*submodel*.f` (busca `grep -rli submodel ../src`),
`doc/CalculiX.tex` (submodeling); decks `submodel*`, `beamf3submodel`,
`beamfsubmodel`, `submodelbeamp`.

```rust
pub struct FrdField {
    pub step: usize,
    pub time: f64,
    pub displacements: std::collections::HashMap<i32, [f64; 3]>,
    pub temperatures: std::collections::HashMap<i32, f64>,
}
pub enum SubmodelError { /* thiserror */ }
pub fn read_frd_field(path: &Path, step: usize) -> Result<FrdField, SubmodelError>;
pub fn interpolate_displacements(model: &ccx_model::Model, field: &FrdField, tolerance: f64)
    -> Result<Vec<[f64; 3]>, SubmodelError>;   // por nodo, -1 = fuera de la malla
pub fn interpolate_temperatures(model: &ccx_model::Model, field: &FrdField, tolerance: f64)
    -> Result<Vec<Option<f64>>, SubmodelError>;
pub fn boundary_from_field(model: &Model, field: &FrdField, tolerance: f64)
    -> Result<Vec<ccx_model::Boundary>, SubmodelError>;
```

Requisitos: parser FRD propio (bloques `2C`, `-4 DISP`, `-4 NDTEMP`; tolera
nodos no ordenados), localización del elemento contenedor (usa coordenadas y
la conectividad del modelo, con tolerancia), interpolación isoparamétrica de
desplazamientos y temperatura, extrapolación controlada en el borde, errores
claros si no se cubre un nodo. NO dependas de `ccx-io` para leer.

Tests: leer `../test/oneel.frd.ref` (nodos/desplazamientos exactos), campo
lineal interpolado exacto en un C3D8, nodo fuera de la malla → `None`/error,
temperaturas, `boundary_from_field` genera dofs 1..3 con valores correctos,
determinismo y errores de formato.

---

## 4. `ccx-regression` — suite de los 643 decks

Referencias: `../test/compare`, `../test/datcheck.pl`, `../test/frdcheck.pl`,
`../test/compare_par*`, `README` de `../test`.

```rust
pub enum Status { Pass, Fail, Unsupported(String), MissingReference, Error(String) }
pub struct Deviation { pub block: String, pub line: usize, pub ours: f64,
                       pub reference: f64, pub relative: f64 }
pub struct CaseReport { pub name: String, pub status: Status,
                        pub deviations: Vec<Deviation>, pub duration_ms: u128 }
pub struct SuiteReport { pub cases: Vec<CaseReport>, pub passed: usize, pub failed: usize,
                         pub unsupported: usize, pub errors: usize }
pub struct SuiteOptions { pub test_dir: PathBuf, pub binary: PathBuf,
                          pub work_dir: PathBuf, pub filter: Option<String>,
                          pub jobs: usize, pub keep_output: bool }
pub enum RegressionError { /* thiserror */ }
pub fn compare_dat(actual: &str, reference: &str) -> Result<(), Vec<Deviation>>; // datcheck
pub fn compare_frd(actual: &str, reference: &str) -> Result<(), Vec<Deviation>>;
pub fn run_suite(opts: &SuiteOptions) -> Result<SuiteReport, RegressionError>;
pub fn write_report(report: &SuiteReport, path: &Path) -> std::io::Result<()>; // markdown
pub fn write_json(report: &SuiteReport, path: &Path) -> std::io::Result<()>;
```

Requisitos: réplica exacta del criterio de `datcheck.pl` (bloques separados por
líneas vacías, error relativo al máximo del bloque, tolerancia 1e-3, NaN
detectado) y de `frdcheck.pl`; clasificación de decks no soportados por
features (elementos/procedimientos no implementados) SIN contarlos como fallo;
ejecución en paralelo con `jobs`; directorios temporales aislados; no escribir
nunca en `../test`; informes deterministas. Debe poder ejecutarse como
`cargo run -p ccx-regression -- --test-dir ../test --binary target/debug/ccx-rs`.

Tests: `compare_dat` con bloques sintéticos (pasa, falla por valor, por tamaño,
NaN), `compare_frd`, descubrimiento y filtrado de decks, suite con 3 decks
conocidos (`oneel`, `truss`, `c3d6`) usando el binario compilado, reporte
markdown/JSON determinista, timeout/errores de ejecución.
