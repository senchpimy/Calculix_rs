//! Shared data model for the CalculiX Rust port.
//!
//! The model is produced by `ccx-input` (INP deck parser), consumed by
//! `ccx-solver` (assembly + solution) and `ccx-io` (result writers).
//!
//! Conventions
//! -----------
//! * All indices (`Node` entries of `Element`, entries of the sets, ...) are
//!   **0-based** positions into [`Model::nodes`] / [`Model::elements`].
//! * Set names, material names and surface names are stored **upper-cased**.
//! * Degrees of freedom are 0-based in this crate: dof 0 = x, 1 = y, 2 = z.
//!   The INP format uses 1-based dofs; the parser converts them.
//! * Lengths are in the units of the input deck (no unit conversion).

use std::collections::{BTreeMap, HashMap};
use std::fmt;

/// Errors produced while building or validating a model.
#[derive(Debug, thiserror::Error)]
pub enum ModelError {
    #[error("unknown node id {0}")]
    UnknownNode(i32),
    #[error("unknown element id {0}")]
    UnknownElement(i32),
    #[error("unknown set '{0}'")]
    UnknownSet(String),
    #[error("unknown material '{0}'")]
    UnknownMaterial(String),
    #[error("element {element} has type {etype:?} but {given} nodes were given")]
    NodeCount {
        element: i32,
        etype: ElementType,
        given: usize,
    },
    #[error("duplicate node id {0}")]
    DuplicateNode(i32),
    #[error("duplicate element id {0}")]
    DuplicateElement(i32),
    #[error("unsupported element type '{0}'")]
    UnsupportedElement(String),
    #[error("model is empty (no nodes or no elements)")]
    Empty,
}

// ---------------------------------------------------------------------------
// Elements
// ---------------------------------------------------------------------------

/// Element types understood by the port.
///
/// The list mirrors the subset of CalculiX element types the Rust port
/// implements. Unsupported (but valid) CalculiX types are kept as
/// `Unsupported` so that a deck can still be parsed and a useful error is
/// reported when such an element is actually used.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum ElementType {
    // --- 3D continuum -----------------------------------------------------
    C3D4,
    C3D6,
    C3D8,
    C3D8R,
    C3D8I,
    C3D10,
    C3D15,
    C3D20,
    C3D20R,
    // --- plane stress -----------------------------------------------------
    CPS3,
    CPS4,
    CPS4R,
    CPS6,
    CPS8,
    CPS8R,
    // --- plane strain -----------------------------------------------------
    CPE3,
    CPE4,
    CPE4R,
    CPE6,
    CPE8,
    CPE8R,
    // --- axisymmetric (CAX*) ----------------------------------------------
    //
    // Reference: `../src/elements.f` (nope/nopeexp) and
    // `../doc/CalculiX.tex` §"Axisymmetric elements".  The node order is the
    // same as the corresponding plane element.
    CAX3,
    CAX4,
    CAX4R,
    CAX6,
    CAX8,
    CAX8R,
    // --- membranes (M3D*/M2D*) --------------------------------------------
    //
    // `M3D*` are the CalculiX membrane elements (`../src/elements.f`), with
    // three translational dofs per node and no rotational dofs.  `M2D3`/
    // `M2D4` are accepted for compatibility with older Abaqus-style decks;
    // this CalculiX tree has no M2D element (`grep -rn M2D src` is empty),
    // so they are parsed with the connectivity of a 3/4-node membrane and
    // reported as [`ElementFamily::Membrane`].
    M3D3,
    M3D4,
    M3D4R,
    M3D6,
    M3D8,
    M3D8R,
    M2D3,
    M2D4,
    // --- trusses ----------------------------------------------------------
    T2D2,
    T3D2,
    /// Three-node quadratic truss (`nope=3` in `../src/elements.f`).
    T3D3,
    // --- fluid elements ---------------------------------------------------
    //
    // Reference: `../src/elements.f` (`nope`/`nopeexp`) and
    // `../src/network*.f`, `../src/fluidsections.f`.
    /// One-dimensional fluid network element.  Despite the INP label it has
    /// three connectivity entries: entry corner, middle node and exit corner.
    /// `../src/elements.f` accepts node id `0` for the entry/exit corner
    /// (`j=2` and `j=4`), which the parser stores as [`MISSING_NODE`].
    D,
    /// Three-dimensional incompressible CFD elements.
    ///
    /// `F3D8` uses eight integration points, `F3D8R`/`F3D4` one and `F3D6`
    /// two (`../src/e_c3d_u.f`; `ccx-cfd`).  `F3D8I` is deliberately not a
    /// variant: it is not a CalculiX element type (`../src/elements.f`).
    F3D4,
    F3D6,
    F3D8,
    F3D8R,
    /// One-node distributing coupling element (`DCOUP3D`).
    DCOUP3D,
    // --- beams (recognised, not solved by the linear MVP) ------------------
    B21,
    B22,
    B31,
    B32,
    B31R,
    B32R,
    // --- shells (recognised, not solved by the linear MVP) ----------------
    S3,
    S4,
    S4R,
    S6,
    S8,
    S8R,
    // --- point/connection elements ---------------------------------------
    SPRING1,
    SPRING2,
    SPRINGA,
    MASS,
    DASHPOTA,
    /// Two-node uni-directional gap element (`GAPUNI`, expanded to
    /// `ESPGAPA1` in `../src/elements.f`).  Modelled as a point/connection
    /// element here, like the springs.
    GAPUNI,
    /// Any other CalculiX element type, e.g. `C3D8T`.
    Unsupported(String),
}

impl ElementType {
    /// Parse the value of `*ELEMENT, TYPE=...` (case insensitive).
    pub fn parse(s: &str) -> ElementType {
        use ElementType::*;
        let u = s.trim().to_ascii_uppercase();
        match u.as_str() {
            "C3D4" => C3D4,
            "C3D6" => C3D6,
            "C3D8" => C3D8,
            "C3D8R" => C3D8R,
            "C3D8I" => C3D8I,
            "C3D10" => C3D10,
            "C3D15" => C3D15,
            "C3D20" => C3D20,
            "C3D20R" => C3D20R,
            "CPS3" => CPS3,
            "CPS4" => CPS4,
            "CPS4R" => CPS4R,
            "CPS6" => CPS6,
            "CPS8" => CPS8,
            "CPS8R" => CPS8R,
            "CPE3" => CPE3,
            "CPE4" => CPE4,
            "CPE4R" => CPE4R,
            "CPE6" => CPE6,
            "CPE8" => CPE8,
            "CPE8R" => CPE8R,
            "CAX3" => CAX3,
            "CAX4" => CAX4,
            "CAX4R" => CAX4R,
            "CAX6" => CAX6,
            "CAX8" => CAX8,
            "CAX8R" => CAX8R,
            "M3D3" => M3D3,
            "M3D4" => M3D4,
            "M3D4R" => M3D4R,
            "M3D6" => M3D6,
            "M3D8" => M3D8,
            "M3D8R" => M3D8R,
            "M2D3" => M2D3,
            "M2D4" => M2D4,
            "T2D2" => T2D2,
            "T3D2" => T3D2,
            "T3D3" => T3D3,
            "D" => D,
            "F3D4" => F3D4,
            "F3D6" => F3D6,
            "F3D8" => F3D8,
            "F3D8R" => F3D8R,
            "DCOUP3D" => DCOUP3D,
            "B21" => B21,
            "B22" => B22,
            "B31" => B31,
            "B32" => B32,
            "B31R" => B31R,
            "B32R" => B32R,
            "S3" => S3,
            "S4" => S4,
            "S4R" => S4R,
            "S6" => S6,
            "S8" => S8,
            "S8R" => S8R,
            "SPRING1" => SPRING1,
            "SPRING2" => SPRING2,
            "SPRINGA" => SPRINGA,
            "MASS" => MASS,
            "DASHPOTA" => DASHPOTA,
            "GAPUNI" => GAPUNI,
            _ => Unsupported(u),
        }
    }

    /// Name as written in an INP deck.
    pub fn name(&self) -> &str {
        use ElementType::*;
        match self {
            C3D4 => "C3D4",
            C3D6 => "C3D6",
            C3D8 => "C3D8",
            C3D8R => "C3D8R",
            C3D8I => "C3D8I",
            C3D10 => "C3D10",
            C3D15 => "C3D15",
            C3D20 => "C3D20",
            C3D20R => "C3D20R",
            CPS3 => "CPS3",
            CPS4 => "CPS4",
            CPS4R => "CPS4R",
            CPS6 => "CPS6",
            CPS8 => "CPS8",
            CPS8R => "CPS8R",
            CPE3 => "CPE3",
            CPE4 => "CPE4",
            CPE4R => "CPE4R",
            CPE6 => "CPE6",
            CPE8 => "CPE8",
            CPE8R => "CPE8R",
            CAX3 => "CAX3",
            CAX4 => "CAX4",
            CAX4R => "CAX4R",
            CAX6 => "CAX6",
            CAX8 => "CAX8",
            CAX8R => "CAX8R",
            M3D3 => "M3D3",
            M3D4 => "M3D4",
            M3D4R => "M3D4R",
            M3D6 => "M3D6",
            M3D8 => "M3D8",
            M3D8R => "M3D8R",
            M2D3 => "M2D3",
            M2D4 => "M2D4",
            T2D2 => "T2D2",
            T3D2 => "T3D2",
            T3D3 => "T3D3",
            D => "D",
            F3D4 => "F3D4",
            F3D6 => "F3D6",
            F3D8 => "F3D8",
            F3D8R => "F3D8R",
            DCOUP3D => "DCOUP3D",
            B21 => "B21",
            B22 => "B22",
            B31 => "B31",
            B32 => "B32",
            B31R => "B31R",
            B32R => "B32R",
            S3 => "S3",
            S4 => "S4",
            S4R => "S4R",
            S6 => "S6",
            S8 => "S8",
            S8R => "S8R",
            SPRING1 => "SPRING1",
            SPRING2 => "SPRING2",
            SPRINGA => "SPRINGA",
            MASS => "MASS",
            DASHPOTA => "DASHPOTA",
            GAPUNI => "GAPUNI",
            Unsupported(s) => s,
        }
    }

    /// Expected number of nodes in the connectivity (0 when unknown).
    pub fn node_count(&self) -> usize {
        self.nodes()
    }
}

/// Coarse classification used by element routines and result writers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElementFamily {
    /// Three-dimensional continuum (C3D*).
    Solid3D,
    /// Plane stress (CPS*).
    PlaneStress,
    /// Plane strain (CPE*).
    PlaneStrain,
    /// Axisymmetric continuum (CAX*).  `r` is x, `z` is y.
    Axisymmetric,
    /// Membrane (M3D*/M2D*): three translational dofs, no rotations.
    Membrane,
    /// Truss (T2D2/T3D2/T3D3).
    Truss,
    /// Fluid element: one-dimensional network (`D`) or 3D CFD (`F3D*`).
    ///
    /// Kept separate from [`ElementFamily::Solid3D`] because the structural
    /// continuum driver, the FRD 3D expansion and the error estimator must not
    /// treat fluid elements as structural solids; `ccx-solver::fluid`
    /// dispatches on the element name and `ccx-cfd` on this family.
    Fluid,
    /// Beam (B*).
    Beam,
    /// Shell (S*).
    Shell,
    /// Spring / point element.
    Point,
}

impl ElementFamily {
    /// True for the structural continuum families assembled by `ccx-fem`.
    ///
    /// Fluid elements ([`ElementFamily::Fluid`]) are intentionally excluded:
    /// they have their own drivers (`ccx-solver::fluid`/`ccx-cfd`) and a
    /// network `D` element is one dimensional even though its nodes carry
    /// three coordinates.
    pub fn is_continuum(&self) -> bool {
        matches!(
            self,
            ElementFamily::Solid3D
                | ElementFamily::PlaneStress
                | ElementFamily::PlaneStrain
                | ElementFamily::Axisymmetric
        )
    }
}

impl ElementType {
    /// True for a fluid element (`D` network or `F3D*` CFD).
    pub fn is_fluid(&self) -> bool {
        self.family() == ElementFamily::Fluid
    }

    /// Family of the element.
    pub fn family(&self) -> ElementFamily {
        use ElementFamily::*;
        use ElementType::*;
        match self {
            C3D4 | C3D6 | C3D8 | C3D8R | C3D8I | C3D10 | C3D15 | C3D20 | C3D20R => Solid3D,
            CPS3 | CPS4 | CPS4R | CPS6 | CPS8 | CPS8R => PlaneStress,
            CPE3 | CPE4 | CPE4R | CPE6 | CPE8 | CPE8R => PlaneStrain,
            CAX3 | CAX4 | CAX4R | CAX6 | CAX8 | CAX8R => Axisymmetric,
            M3D3 | M3D4 | M3D4R | M3D6 | M3D8 | M3D8R | M2D3 | M2D4 => Membrane,
            T2D2 | T3D2 | T3D3 => Truss,
            D | F3D4 | F3D6 | F3D8 | F3D8R => Fluid,
            B21 | B22 | B31 | B32 | B31R | B32R => Beam,
            S3 | S4 | S4R | S6 | S8 | S8R => Shell,
            SPRING1 | SPRING2 | SPRINGA | MASS | DASHPOTA | GAPUNI | DCOUP3D => Point,
            Unsupported(_) => Solid3D,
        }
    }

    /// Number of nodes in the connectivity (0 for unsupported types).
    pub fn nodes(&self) -> usize {
        use ElementType::*;
        match self {
            C3D4 | CPS4 | CPS4R | CPE4 | CPE4R | S4 | S4R => 4,
            CPS3 | CPE3 | S3 => 3,
            CAX3 | M3D3 | M2D3 => 3,
            CAX4 | CAX4R | M3D4 | M3D4R | M2D4 => 4,
            CAX6 | M3D6 => 6,
            CAX8 | CAX8R | M3D8 | M3D8R => 8,
            C3D6 | CPS6 | CPE6 | S6 => 6,
            C3D8 | C3D8R | C3D8I => 8,
            F3D8 | F3D8R => 8,
            C3D10 => 10,
            C3D15 => 15,
            C3D20 | C3D20R => 20,
            CPS8 | CPS8R | CPE8 | CPE8R | S8 | S8R => 8,
            T3D2 | T2D2 | B21 | B31 | B31R | SPRING2 | SPRINGA | DASHPOTA | GAPUNI => 2,
            B22 | B32 | B32R | T3D3 | D => 3,
            F3D4 => 4,
            F3D6 => 6,
            SPRING1 | MASS | DCOUP3D => 1,
            Unsupported(_) => 0,
        }
    }
}

// ---------------------------------------------------------------------------
// Nodes / elements / sets
// ---------------------------------------------------------------------------

/// A mesh node. `id` is the id used in the INP deck.
#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub id: i32,
    pub x: [f64; 3],
}

impl Node {
    pub fn new(id: i32, x: [f64; 3]) -> Self {
        Self { id, x }
    }
}

/// Placeholder for a connectivity entry that CalculiX stores as node `0`.
///
/// Network elements (`*ELEMENT, TYPE=D`) are allowed to use node id `0` for
/// their entry and exit corner (`../src/elements.f`: node `0` is accepted for
/// `j=2` and `j=4`, i.e. the first and third connectivity entry).  Node `0`
/// does not exist in `*NODE`; [`Element::nodes`] stores this sentinel instead
/// so the three-entry layout is preserved.  Consumers must test
/// `node == MISSING_NODE` (and must not use it as an index).
pub const MISSING_NODE: usize = usize::MAX;

/// A finite element. `nodes` are 0-based indices into [`Model::nodes`].
#[derive(Debug, Clone, PartialEq)]
pub struct Element {
    pub id: i32,
    pub etype: ElementType,
    /// 0-based node indices (or [`MISSING_NODE`] for a network element's
    /// `0` placeholder entry).
    pub nodes: Vec<usize>,
    /// Name of the element set this element was first defined in, if any.
    pub elset: Option<String>,
}

/// Source family of a volume element produced by the 1-D/2-D expansion
/// (`../src/gen3delem.f`, `gen3dfrom1d.f`, `gen3dfrom2d.f`).
///
/// A `C3D6`/`C3D8`/`C3D15`/`C3D20` type alone cannot tell whether the element
/// is native or expanded, nor whether it came from a membrane or a shell.
/// [`ExpansionOrigin`] is the additive side table that records this without
/// changing the element layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExpansionProvenance {
    /// `B21`/`B22`/`B31`/`B32`/`B31R`/`B32R` (`gen3dfrom1d.f`).
    Beam,
    /// `S3`/`S4`/`S4R`/`S6`/`S8`/`S8R` (`gen3dfrom2d.f`).
    Shell,
    /// `T2D2`/`T3D2`/`T3D3` (`gen3dtruss.f`).
    Truss,
    /// `CPS*`/`CPE*`/`CAX*` 2-D continuum (`gen3dfrom2d.f`).
    Plane,
    /// `M3D*`/`M2D*` membrane (`gen3dfrom2d.f`, `gen3dmembrane.f`).
    Membrane,
}

impl ExpansionProvenance {
    /// Upper-case name used by the restart format.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Beam => "beam",
            Self::Shell => "shell",
            Self::Truss => "truss",
            Self::Plane => "plane",
            Self::Membrane => "membrane",
        }
    }

    /// Inverse of [`ExpansionProvenance::as_str`].
    pub fn parse(value: &str) -> Option<Self> {
        match value {
            "beam" => Some(Self::Beam),
            "shell" => Some(Self::Shell),
            "truss" => Some(Self::Truss),
            "plane" => Some(Self::Plane),
            "membrane" => Some(Self::Membrane),
            _ => None,
        }
    }
}

/// Origin of one expanded volume element.
///
/// `ccx-expand` must call [`Model::set_expansion_origin`] for every element it
/// pushes into the expanded model.  The record is **not** part of [`Element`]
/// (that would break every existing `Element { .. }` literal); it is the
/// additive side table [`Model::expansion_origins`], keyed by 0-based expanded
/// element index.
///
/// Contract for `ccx-expand`
/// -------------------------
/// * `source_element` is the 0-based index in the **unexpanded** model.
/// * `thickness` is the physical thickness/area used by the expansion:
///   membrane/shell section thickness (sum of layers for a composite), the
///   truss cross-section, or the `*SOLID SECTION` thickness for a plane.
/// * `normal` is the reference through-thickness unit vector
///   (`section::center_normal` / `*NORMAL`), when the source is 2-D.
/// * `offset` is the section offset fraction used by the expansion
///   (`*SHELL SECTION, OFFSET`/`*MEMBRANE SECTION, OFFSET`).
/// * A composite shell creates one expanded element per layer; every layer
///   gets its own record with that layer's `thickness` and the same
///   `source_element`.
///
/// Contract for `ccx-solver`
/// -------------------------
/// The provenance decides the `L`-element path (only when the record exists):
/// * `Membrane` → `ccx_fem::membrane_stiffness` /
///   `ExpandedContext { kind: ExpandedKind::Membrane, thickness, .. }`;
/// * `Shell`/`Beam` → `ccx_fem::l_stiffness` with
///   `ExpandedContext { kind: ExpandedKind::Shell, .. }` (beams additionally
///   keep their `Section::Beam` and the C3D20RB rule);
/// * `Truss`/`Plane` → generic solid path; the record only identifies the
///   origin for output/expansion bookkeeping.
///
/// Native `C3D6`/`C3D8`/`C3D20` elements have no record and must keep the
/// native solid path (the type alone is ambiguous with an `L` element).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExpansionOrigin {
    /// Source family.
    pub provenance: ExpansionProvenance,
    /// 0-based element index in the unexpanded model.
    pub source_element: usize,
    /// Physical thickness/area at expansion time.
    pub thickness: f64,
    /// Reference through-thickness unit normal, when the source is 2-D.
    pub normal: Option<[f64; 3]>,
    /// Section offset fraction (`*SHELL SECTION, OFFSET`).
    pub offset: f64,
}

impl ExpansionOrigin {
    /// A constant-thickness origin without normal/offset.
    pub fn new(provenance: ExpansionProvenance, source_element: usize, thickness: f64) -> Self {
        Self {
            provenance,
            source_element,
            thickness,
            normal: None,
            offset: 0.0,
        }
    }
}

/// A surface defined by element faces (`*SURFACE, TYPE=ELEMENT`) or by a
/// nodal surface (`*SURFACE, TYPE=NODE`).
#[derive(Debug, Clone, PartialEq)]
pub struct Surface {
    pub name: String,
    /// (0-based element index, face label such as `S1`..`S6`, `P1`..`P3`)
    pub faces: Vec<(usize, FaceLabel)>,
    /// Nodes of a `TYPE=NODE` surface (0-based node indices).
    pub nodes: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq, Copy)]
pub enum FaceLabel {
    /// Solid face S1..S6 (or negative for orientation reversal).
    S(u8),
    /// Shell/plane edge P1..P4 (in CCX also used for pressure on shells).
    P(u8),
    /// Shell face SNEG/SPOS (used by DLOAD) — kept as an index.
    ShellFace(i8),
}

impl FaceLabel {
    pub fn parse(s: &str) -> Option<FaceLabel> {
        let u = s.trim().to_ascii_uppercase();
        if let Some(rest) = u.strip_prefix('S') {
            if rest == "NEG" {
                return Some(FaceLabel::ShellFace(-1));
            }
            if rest == "POS" {
                return Some(FaceLabel::ShellFace(1));
            }
            return rest.parse::<u8>().ok().map(FaceLabel::S);
        }
        if let Some(rest) = u.strip_prefix('P') {
            return rest.parse::<u8>().ok().map(FaceLabel::P);
        }
        None
    }
}

impl fmt::Display for FaceLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FaceLabel::S(n) => write!(f, "S{n}"),
            FaceLabel::P(n) => write!(f, "P{n}"),
            FaceLabel::ShellFace(sign) => write!(f, "{}", if *sign < 0 { "SNEG" } else { "SPOS" }),
        }
    }
}

// ---------------------------------------------------------------------------
// Materials / sections
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElasticType {
    Isotropic,
    /// `*ELASTIC, TYPE=ORTHO` (nine `D` constants, `../src/orthotropic.f`).
    Orthotropic,
    /// `*ELASTIC, TYPE=ANISO` / `TYPE=ANISOTROPIC` (21 constants,
    /// `../src/anisotropic.f`, `ityp=21` in `../src/elastics.f`).
    Anisotropic,
    /// `*ELASTIC, TYPE=ENGINEERING CONSTANTS` (nine engineering constants,
    /// `../src/elastics.f`, `engineering=.true.`).
    EngineeringConstants,
}

impl ElasticType {
    /// Map the `TYPE=` value of `*ELASTIC`.
    ///
    /// `../src/elastics.f` compares prefixes: `ISO`, `ORTHO`, `ANISO` and
    /// `ENGINEERINGCONSTANTS` (with the whitespace removed).  `ANISOTROPIC`
    /// therefore selects `ityp=21` just like `ANISO`, and `ORTHOTROPIC`
    /// selects `ityp=9` just like `ORTHO`.
    pub fn parse(value: &str) -> ElasticType {
        let v = value
            .chars()
            .filter(|c| !c.is_whitespace())
            .collect::<String>()
            .to_ascii_uppercase();
        if v.starts_with("ORTHO") {
            ElasticType::Orthotropic
        } else if v.starts_with("ANISO") {
            ElasticType::Anisotropic
        } else if v.starts_with("ENGINEERINGCONSTANT") {
            ElasticType::EngineeringConstants
        } else {
            ElasticType::Isotropic
        }
    }
}

/// Linear elastic definition. Only isotropic data are used by the MVP.
#[derive(Debug, Clone, PartialEq)]
pub struct Elastic {
    pub kind: ElasticType,
    pub young: f64,
    pub poisson: f64,
    /// Temperature dependency table (ignored by the linear MVP).
    pub table: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Material {
    pub name: String,
    pub elastic: Option<Elastic>,
    pub density: Option<f64>,
    pub expansion: Option<f64>,
    pub conductivity: Option<f64>,
    pub specific_heat: Option<f64>,
    /// Rayleigh damping (alpha, beta), used by dynamics only.
    pub damping: Option<(f64, f64)>,
    /// `STRUCTURAL=` parameter of `*DAMPING` (`dacon(nmat)` in
    /// `../src/dampings.f`).
    pub damping_structural: Option<f64>,
    /// `*EXPANSION` type (`TYPE=ISO/ORTHO/ANISO`).
    pub expansion_kind: Option<DataTableKind>,
    /// `*EXPANSION, ZERO=` reference temperature (`alzero` of
    /// `../src/expansions.f`; `None` means the CalculiX default `0.0`).
    ///
    /// Hook for `ccx-fem`/solver: the thermal strain is
    /// `alpha(T) * (T - T_zero)` with `T_zero = expansion_zero.unwrap_or(0.0)`,
    /// not hard-coded zero.
    pub expansion_zero: Option<f64>,
    /// `*EXPANSION` temperature table.  For `TYPE=ISO` each entry is
    /// `(alpha, temperature)`; for the orthotropic/anisotropic types the raw
    /// rows (one coefficient per direction plus the temperature) are kept in
    /// [`Material::expansion_table_rows`].
    pub expansion_table: Vec<(f64, f64)>,
    /// Raw `*EXPANSION` data rows for `TYPE=ORTHO/ANISO`.
    pub expansion_table_rows: Vec<Vec<f64>>,
    /// `*CONDUCTIVITY` temperature table `(conductivity, temperature)`.
    pub conductivity_table: Vec<(f64, f64)>,
    /// Raw `*CONDUCTIVITY` rows for `TYPE=ORTHO/ANISO`.
    pub conductivity_table_rows: Vec<Vec<f64>>,
    /// `*SPECIFIC HEAT` temperature table `(specific heat, temperature)`.
    pub specific_heat_table: Vec<(f64, f64)>,
    pub plastic: Option<PlasticTable>,
    /// `*MOHR COULOMB` / `*MOHR COULOMB HARDENING` (`../src/mohrcoulombs.f`,
    /// `mohrcoulombhardenings.f`).
    pub mohr_coulomb: Option<MohrCoulomb>,
    pub hyperelastic: Option<Hyperelastic>,
    pub creep: Option<CreepLaw>,
    /// `*CYCLIC HARDENING` (yield stress/plastic strain, isotropic part).
    pub cyclic_hardening: Option<PlasticTable>,
    /// `*USER MATERIAL`.
    pub user_material: Option<UserMaterial>,
    /// `*PLASTIC,HARDENING=JOHNSON COOK` constants `A, B, n, m[, Tmelt,
    /// Ttransition]` (`../src/plastics.f`; stored in `elcon(4..11)` there).
    pub johnson_cook: Option<Vec<f64>>,
    /// `*RATE DEPENDENT,TYPE=JOHNSON COOK` (`../src/ratedependents.f`):
    /// `C` and the reference plastic strain rate (plus the optional
    /// temperature column of the data line).
    pub rate_dependent: Option<RateDependent>,
    /// `*DAMAGE INITIATION` (`../src/damageinitiations.f`,
    /// `../src/calcdamage.f`).
    pub damage_initiation: Option<DamageInitiation>,
    /// `*DAMAGE EVOLUTION`.  This CalculiX tree has no reader for the card
    /// (`grep -rn 'DAMAGE EVOLUTION' src` is empty); the parameters and data
    /// lines are kept verbatim so an Abaqus-compatible deck is not rejected.
    pub damage_evolution: Option<DamageEvolution>,
}

/// Rate dependence of a Johnson-Cook material (`../src/ratedependents.f`).
///
/// The original reads only `C` and `epsdot_0` from the first data line and
/// stores them in `elcon(7)`/`elcon(8)` of a single-temperature material
/// (`ntmat = 1`); it then skips any further lines.  The full temperature
/// table is retained here so a solver can interpolate the rate constants.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RateDependent {
    /// `TYPE=JOHNSON COOK` was given (the only law of this tree).
    pub johnson_cook: bool,
    /// Johnson-Cook rate coefficient `C` (first data row).
    pub c: f64,
    /// Reference plastic strain rate `epsdot_0` (first data row).
    pub reference_strain_rate: f64,
    /// Temperature of each [`RateDependent::table`] row.
    pub temperatures: Vec<f64>,
    /// Raw data rows `(C, epsdot_0[, temperature])`.
    pub table: Vec<Vec<f64>>,
}

/// Damage-initiation criterion (`CRITERION=` of `*DAMAGE INITIATION`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DamageCriterion {
    #[default]
    RiceTracey,
    JohnsonCook,
}

/// `*DAMAGE INITIATION` (`../src/damageinitiations.f`).
///
/// The Fortran stores the criterion type in `dmcon(1)`, the criterion
/// constants in `dmcon(2..nconstants)` and the criterion limit in
/// `dmcon(nconstants)`; `dmcon(0)` is the temperature of the row.  A row may
/// span several data lines (the Johnson-Cook constants span two), exactly as
/// the `(nconstants-1)/8+1` loop of the reader does.
///
/// [`DamageInitiation::constants`] therefore holds the criterion constants
/// without the limit; [`DamageInitiation::limit`] is `omega_D` at onset and
/// [`DamageInitiation::temperatures`] the temperature of each row.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DamageInitiation {
    pub criterion: DamageCriterion,
    /// Value of the damage criterion `omega_D` at the onset of damage.
    pub limit: f64,
    /// Rice-Tracey: `eps0_RT`.  Johnson-Cook: `d1, d2, d3, d4, d5,
    /// T_melt, T_transition, epsdot_0` (in this order).
    pub constants: Vec<f64>,
    /// Temperature of each constant row (deck order).
    pub temperatures: Vec<f64>,
    /// Constants of each temperature row (same layout as
    /// [`DamageInitiation::constants`]).
    pub table: Vec<Vec<f64>>,
}

impl DamageInitiation {
    /// Rice-Tracey parameters `(eps0_RT, limit)` if this is that criterion.
    pub fn rice_tracey(&self) -> Option<(f64, f64)> {
        if self.criterion != DamageCriterion::RiceTracey {
            return None;
        }
        Some((*self.constants.first()?, self.limit))
    }

    /// Johnson-Cook parameters if this is that criterion.
    pub fn johnson_cook(&self) -> Option<JohnsonCookDamage> {
        if self.criterion != DamageCriterion::JohnsonCook || self.constants.len() < 8 {
            return None;
        }
        Some(JohnsonCookDamage {
            d1: self.constants[0],
            d2: self.constants[1],
            d3: self.constants[2],
            d4: self.constants[3],
            d5: self.constants[4],
            melt_temperature: self.constants[5],
            transition_temperature: self.constants[6],
            reference_strain_rate: self.constants[7],
            limit: self.limit,
        })
    }
}

/// Johnson-Cook damage-initiation constants (`../src/calcdamage.f`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct JohnsonCookDamage {
    pub d1: f64,
    pub d2: f64,
    pub d3: f64,
    pub d4: f64,
    pub d5: f64,
    pub melt_temperature: f64,
    pub transition_temperature: f64,
    pub reference_strain_rate: f64,
    pub limit: f64,
}

/// `*DAMAGE EVOLUTION`: parameters and data rows kept verbatim.
///
/// The card is not read by this CalculiX tree; it is accepted so that an
/// Abaqus-compatible deck does not lose the definition.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DamageEvolution {
    /// `TYPE=` value, upper-cased and without whitespace.
    pub kind: Option<String>,
    /// Raw parameters `(KEY, VALUE)` in deck order.
    pub parameters: Vec<(String, String)>,
    /// Raw numeric data rows.
    pub table: Vec<Vec<f64>>,
}

/// `TYPE=` of the `*EXPANSION` / `*CONDUCTIVITY` tables
/// (`../src/expansions.f`, `../src/conductivitys.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DataTableKind {
    #[default]
    Isotropic,
    Orthotropic,
    Anisotropic,
}

/// Hardening of a `*PLASTIC` definition (`HARDENING=`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HardeningKind {
    #[default]
    Isotropic,
    Kinematic,
    Combined,
    User,
    /// `HARDENING=JOHNSON COOK`; constants go to
    /// [`Material::johnson_cook`].
    JohnsonCook,
}

/// A `*PLASTIC` (or `*CYCLIC HARDENING`) table.
///
/// Data lines are `yield stress, equivalent plastic strain[, temperature]`
/// (`../src/plastics.f`).  The temperature column separates the curves; all
/// data lines without a temperature column belong to the same curve at
/// `T = 0`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PlasticTable {
    /// Curve at the first temperature: `(plastic strain, yield stress)`.
    pub yield_stress: Vec<(f64, f64)>,
    pub hardening: HardeningKind,
    /// Temperature of each curve in [`PlasticTable::curves`].
    pub temperatures: Vec<f64>,
    /// All curves, one per temperature, as `(plastic strain, yield stress)`.
    pub curves: Vec<Vec<(f64, f64)>>,
}

impl PlasticTable {
    /// Curve defined at exactly `temperature` (linear interpolation is left to
    /// the material routine, as in `../src/plcopy.f`/`plmix.f`).
    pub fn curve_at(&self, temperature: f64) -> Option<&[(f64, f64)]> {
        let index = self
            .temperatures
            .iter()
            .position(|t| (*t - temperature).abs() <= f64::EPSILON)?;
        self.curves.get(index).map(Vec::as_slice)
    }
}

/// One temperature row of `*MOHR COULOMB` (`../src/mohrcoulombs.f`).
///
/// Data line: `phi, psi[, temperature]` with both angles in **degrees**; the
/// Fortran converts them to `k = (1+sin phi)/(1-sin phi)` and
/// `m = (1+sin psi)/(1-sin psi)` in `elcon(3..4)`.  The angles are kept here
/// (the inverse conversion is trivial and avoids loss of precision).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct MohrCoulombRow {
    /// Friction angle `phi` in degrees.
    pub friction_angle: f64,
    /// Dilation angle `psi` in degrees.
    pub dilation_angle: f64,
    /// Temperature of the row.
    pub temperature: f64,
}

/// One row of `*MOHR COULOMB HARDENING`
/// (`../src/mohrcoulombhardenings.f`): `cohesion, plastic_strain[,
/// temperature]`.  The hardening curve is `cohesion(eps_plastic)` at each
/// temperature; the Fortran stores `(eps, cohesion)` pairs in `plicon`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct MohrCoulombHardeningRow {
    /// Cohesion yield stress `c`.
    pub cohesion: f64,
    /// Equivalent plastic strain.
    pub plastic_strain: f64,
    /// Temperature of the row.
    pub temperature: f64,
}

/// `*MOHR COULOMB HARDENING` table.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MohrCoulombHardening {
    /// Rows in deck order.
    pub rows: Vec<MohrCoulombHardeningRow>,
}

impl MohrCoulombHardening {
    /// `(plastic strain, cohesion)` pairs at exactly `temperature`.
    pub fn curve_at(&self, temperature: f64) -> Option<Vec<(f64, f64)>> {
        let curve: Vec<_> = self
            .rows
            .iter()
            .filter(|row| (row.temperature - temperature).abs() <= f64::EPSILON)
            .map(|row| (row.plastic_strain, row.cohesion))
            .collect();
        (!curve.is_empty()).then_some(curve)
    }

    /// Cohesion at zero plastic strain of the first temperature curve.
    pub fn initial_cohesion(&self) -> Option<f64> {
        let first = self.rows.first()?;
        let value = self
            .rows
            .iter()
            .filter(|row| (row.temperature - first.temperature).abs() <= f64::EPSILON)
            .find(|row| row.plastic_strain.abs() <= f64::EPSILON)
            .map_or(first.cohesion, |row| row.cohesion);
        Some(value)
    }
}

/// Mohr-Coulomb material data (`../src/mohrcoulombs.f`,
/// `mohrcoulombhardenings.f`, `doc/CalculiX.tex` §"*MOHR COULOMB").
///
/// The `*MOHR COULOMB` card supplies the friction and dilation angles; the
/// cohesion lives in the mandatory `*MOHR COULOMB HARDENING` curve.  The
/// top-level `friction_angle`/`dilation_angle`/`cohesion` are the first-row
/// values and `table`/`hardening` retain the full temperature dependence.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MohrCoulomb {
    /// Friction angle `phi` in degrees (first table row).
    pub friction_angle: f64,
    /// Dilation angle `psi` in degrees (first table row).
    pub dilation_angle: f64,
    /// Cohesion `c` at zero plastic strain (from the hardening table).
    pub cohesion: f64,
    /// `*MOHR COULOMB` temperature rows.
    pub table: Vec<MohrCoulombRow>,
    /// `*MOHR COULOMB HARDENING` curves.
    pub hardening: Option<MohrCoulombHardening>,
}

impl MohrCoulomb {
    /// Yield/plastic-potential coefficients `(k, m)` of `../src/mohrcoulomb.f`.
    pub fn coefficients(&self) -> (f64, f64) {
        let phi = self.friction_angle.to_radians();
        let psi = self.dilation_angle.to_radians();
        (
            (1.0 + phi.sin()) / (1.0 - phi.sin()),
            (1.0 + psi.sin()) / (1.0 - psi.sin()),
        )
    }
}

/// Hyperelastic model of `*HYPERELASTIC` (`../src/hyperelastics.f`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum HyperelasticKind {
    ArrudaBoyce,
    MooneyRivlin,
    NeoHooke,
    Ogden,
    /// Default of `../src/hyperelastics.f` (`ityp = -7`).
    #[default]
    Polynomial,
    ReducedPolynomial,
    VanDerWaals,
    Yeoh,
    Option2(HyperelasticBase),
    Option3(HyperelasticBase),
    /// Any other model name given on the card (kept verbatim, upper-cased).
    Unknown(String),
}

/// Base model when `N=2`/`N=3` is used on `*HYPERELASTIC`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HyperelasticBase {
    Ogden,
    Polynomial,
    ReducedPolynomial,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Hyperelastic {
    pub model: HyperelasticKind,
    /// Every constant read, paired with the temperature of its data line.
    pub constants: Vec<(f64, f64)>,
    /// Raw data rows (constants only, without the trailing temperature).
    pub table: Vec<Vec<f64>>,
    /// Temperature of each row.
    pub temperatures: Vec<f64>,
}

/// Creep law of `*CREEP` (`../src/creeps.f`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum CreepKind {
    #[default]
    Norton,
    User,
    Unknown(String),
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct CreepLaw {
    pub law: CreepKind,
    /// First data row (`A, n, m`) as flat constants.
    pub constants: Vec<f64>,
    /// All data rows `(A, n, m, temperature)`.
    pub table: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum UserMaterialKind {
    #[default]
    Mechanical,
    Thermal,
}

/// `*USER MATERIAL` (`../src/usermaterials.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct UserMaterial {
    pub kind: UserMaterialKind,
    /// `CONSTANTS=` value.
    pub constants: usize,
    /// Raw data rows exactly as written (`usermaterials.f` stores
    /// `nconstants` values; there is no trailing temperature column).
    pub table: Vec<Vec<f64>>,
}

/// Shape of a `*BEAM SECTION` (`../src/beamsections.f`,
/// `../src/beamgeneralsections.f` and `../doc/CalculiX.tex`
/// §"Beam Section Types").
#[derive(Debug, Clone, PartialEq)]
pub enum BeamShape {
    /// `SECTION=RECT`: thickness in the 1- and 2-direction.
    Rectangular { width: f64, height: f64 },
    /// `SECTION=CIRC`: half the length of the first principal axis (radius
    /// for a circular section).  The second axis stays in
    /// [`Section::Beam::thickness`]`[1]` for elliptical sections.
    Circular { radius: f64 },
    /// `SECTION=PIPE`: outer radius and wall thickness.
    Pipe { outer: f64, inner: f64 },
    /// `SECTION=BOX`: `width = a`, `height = b` and the four wall
    /// thicknesses `t = [t1, t2, t3, t4]`.
    Box {
        width: f64,
        height: f64,
        t: [f64; 4],
    },
    /// `SECTION=GENERAL`: area, moments of inertia and Timoshenko shear
    /// coefficient (`k` is named `j` in the wave-4 contract).
    General {
        area: f64,
        i11: f64,
        i12: f64,
        i22: f64,
        j: f64,
    },
}

impl BeamShape {
    /// Name of the corresponding `SECTION=` value.
    pub fn name(&self) -> &'static str {
        match self {
            BeamShape::Rectangular { .. } => "RECT",
            BeamShape::Circular { .. } => "CIRC",
            BeamShape::Pipe { .. } => "PIPE",
            BeamShape::Box { .. } => "BOX",
            BeamShape::General { .. } => "GENERAL",
        }
    }
}

/// One layer of a composite `*SHELL SECTION` / `*MEMBRANE SECTION`.
#[derive(Debug, Clone, PartialEq)]
pub struct ShellLayer {
    pub thickness: f64,
    pub material: usize,
    pub orientation: Option<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Section {
    Solid {
        elements: Vec<usize>,
        material: usize,
        orientation: Option<usize>,
        /// Optional `*SOLID SECTION` data line. CalculiX uses it as the
        /// out-of-plane thickness for plane elements and as the
        /// cross-sectional area for trusses; it is ignored for true solids.
        /// `None` means the CalculiX default of 1.0.
        thickness: Option<f64>,
    },
    Shell {
        elements: Vec<usize>,
        material: usize,
        orientation: Option<usize>,
        thickness: f64,
        /// `OFFSET=` (fraction of the thickness).
        offset: f64,
        /// `NODAL THICKNESS` parameter: the thickness comes from
        /// `*NODAL THICKNESS` and `thickness` is `-1`.
        nodal_thickness: bool,
        /// Layers of a `COMPOSITE` shell section, in deck order.
        layers: Vec<ShellLayer>,
    },
    Membrane {
        elements: Vec<usize>,
        material: usize,
        thickness: f64,
        orientation: Option<usize>,
        offset: f64,
        nodal_thickness: bool,
        layers: Vec<ShellLayer>,
    },
    Beam {
        elements: Vec<usize>,
        material: usize,
        orientation: Option<usize>,
        /// Thickness in the 1- and 2-direction (CalculiX `thicke`).
        thickness: [f64; 2],
        /// Cross section, `None` when only the two thicknesses are known.
        shape: Option<BeamShape>,
        /// Global unit vector of the local 1-direction (third data line).
        normal: Option<[f64; 3]>,
        /// `OFFSET1`, `OFFSET2` (fractions of the thickness).
        offset: [f64; 2],
        nodal_thickness: bool,
        /// Raw `SECTION=GENERAL` properties (area, I11, I12, I22, k).
        general_props: Option<Vec<f64>>,
    },
    /// `*FLUID SECTION` (`../src/fluidsections.f`).
    Fluid {
        elements: Vec<usize>,
        material: usize,
        /// `TYPE=` value as written (upper-cased, spaces kept).
        kind: Option<String>,
        /// Element properties in deck order (8 values per data line).
        constants: Vec<f64>,
        liquid: bool,
        manning: bool,
    },
    /// `*USER SECTION` (`../src/usersections.f`).
    User {
        elements: Vec<usize>,
        material: usize,
        /// `CONSTANTS=` values in deck order.
        constants: Vec<f64>,
    },
    /// `*SPRING` / `*MASS` on an element set: stiffness/mass value.
    Discrete {
        elements: Vec<usize>,
        material: usize,
        kind: DiscreteKind,
        value: f64,
        /// First degree of freedom (0-based) of a `SPRING1`/`SPRING2`
        /// element.
        dof: Option<usize>,
        /// Second degree of freedom (0-based) of a `SPRING2` element
        /// (`../src/springs.f`: `elcon(3)` and `elcon(4)`).
        dof2: Option<usize>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiscreteKind {
    Spring,
    Mass,
}

impl Section {
    pub fn elements(&self) -> &[usize] {
        match self {
            Section::Solid { elements, .. }
            | Section::Shell { elements, .. }
            | Section::Membrane { elements, .. }
            | Section::Beam { elements, .. }
            | Section::Fluid { elements, .. }
            | Section::User { elements, .. }
            | Section::Discrete { elements, .. } => elements,
        }
    }
    pub fn material(&self) -> usize {
        match self {
            Section::Solid { material, .. }
            | Section::Shell { material, .. }
            | Section::Membrane { material, .. }
            | Section::Beam { material, .. }
            | Section::Fluid { material, .. }
            | Section::User { material, .. }
            | Section::Discrete { material, .. } => *material,
        }
    }
}

/// `*ORIENTATION`: local material axes.
#[derive(Debug, Clone, PartialEq)]
pub struct Orientation {
    pub name: String,
    /// First point on the local x-axis (or the local x direction).
    pub point_a: [f64; 3],
    /// Second point defining the local x-y plane (or the local y direction).
    pub point_b: [f64; 3],
    /// Additional rotation about a local axis (`*ORIENTATION` second data
    /// line `axis, angle`), already applied to `point_a`/`point_b` by the
    /// parser; kept for reference and serialisation.
    pub rotation_deg: f64,
    /// Name of the `*DISTRIBUTION` this orientation refers to, if the data
    /// line held a distribution name instead of six coordinates
    /// (`beampo4/5`).  Per-element orientations from `*DISTRIBUTION` are not
    /// consumed by the solver; `point_a`/`point_b` then hold the global axes.
    pub distribution: Option<String>,
}

/// One `*DISTRIBUTION` entry: six local axis components for an element or an
/// element set (`../src/distributions.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct DistributionRow {
    /// `None` for the default row (blank element field, applies to every
    /// element that is not named by another row).
    pub elset: Option<String>,
    /// The six values `orab(1..6)` of `../src/distributions.f`.
    pub values: [f64; 6],
}

/// `*DISTRIBUTION` (`../src/distributions.f`): per-element material axes.
#[derive(Debug, Clone, PartialEq)]
pub struct Distribution {
    /// Upper-cased name (`NAME=`).
    pub name: String,
    pub rows: Vec<DistributionRow>,
}

impl Orientation {
    /// Rotation matrix `R` whose columns are the local axes: local = R^T global.
    pub fn matrix(&self) -> [[f64; 3]; 3] {
        let a = self.point_a;
        let b = self.point_b;
        let cross = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let na = norm(a);
        let ncross = norm(cross);
        let mut x = [0.0; 3];
        let mut y = [0.0; 3];
        let mut z = [0.0; 3];
        if na > 0.0 {
            x = [a[0] / na, a[1] / na, a[2] / na];
        }
        if ncross > 0.0 {
            z = [cross[0] / ncross, cross[1] / ncross, cross[2] / ncross];
            // y = z x x
            y = [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ];
        }
        let c = (self.rotation_deg.to_radians()).cos();
        let s = (self.rotation_deg.to_radians()).sin();
        if s.abs() > 0.0 {
            let xr = [
                c * x[0] + s * y[0],
                c * x[1] + s * y[1],
                c * x[2] + s * y[2],
            ];
            let yr = [
                -s * x[0] + c * y[0],
                -s * x[1] + c * y[1],
                -s * x[2] + c * y[2],
            ];
            x = xr;
            y = yr;
        }
        [[x[0], y[0], z[0]], [x[1], y[1], z[1]], [x[2], y[2], z[2]]]
    }
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

// ---------------------------------------------------------------------------
// Loads, boundary conditions, MPCs, output requests
// ---------------------------------------------------------------------------

/// A single prescribed dof (`*BOUNDARY`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Boundary {
    /// 0-based node index.
    pub node: usize,
    /// 0-based first dof.
    pub first_dof: usize,
    /// 0-based last dof (inclusive, `>= first_dof`).
    pub last_dof: usize,
    pub value: f64,
    /// True when the value was explicitly given in the deck (`node, dof, value`).
    pub explicit_value: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cload {
    /// 0-based node index.
    pub node: usize,
    /// 0-based dof.
    pub dof: usize,
    pub value: f64,
}

/// Distributed load.
#[derive(Debug, Clone, PartialEq)]
pub enum Dload {
    /// Pressure on element faces (`*DLOAD: elemset, Pn, value`).
    Pressure {
        faces: Vec<(usize, FaceLabel)>,
        magnitude: f64,
    },
    /// Gravity / body force (`*DLOAD: elemset, GRAV, g, nx, ny, nz`).
    Gravity {
        elements: Vec<usize>,
        magnitude: f64,
        direction: [f64; 3],
    },
    /// Body force per unit volume (`*DLOAD: elemset, BX/BY/BZ, value`).
    BodyForce {
        elements: Vec<usize>,
        direction: [f64; 3],
        magnitude: f64,
    },
    /// Centrifugal load (`*DLOAD: ..., CENTRIF, omega2, x, y, z, nx, ny, nz`).
    Centrifugal {
        elements: Vec<usize>,
        omega2: f64,
        point: [f64; 3],
        axis: [f64; 3],
    },
    /// Self-gravity between all nodes (`*DLOAD: elemset, NEWTON[, value]`).
    ///
    /// `../src/dloads.f` reads the magnitude from field 3 like every body
    /// load; the deck usually leaves it blank (`cubenewt.inp`: `Eall,NEWTON`),
    /// in which case `../src/dloads.f` stores `0` and the force follows from
    /// `*PHYSICAL CONSTANTS, NEWTON GRAVITY=`.  `magnitude` is therefore
    /// normally `0`.
    Newton {
        elements: Vec<usize>,
        magnitude: f64,
    },
    /// Pressure taken from a fluid-network node (`*DLOAD: elemset, PxNP,
    /// node`).  `../src/dloads.f` reads field 3 as an **integer node id**
    /// (`loadaddp.f` stores it in `nelemload(2,*)`) and the pressure is the
    /// network pressure at that node (`../doc/CalculiX.tex` §"Distributed
    /// loads": "NP stands for network pressure").  `faces` carry the same
    /// `Px` labels as a uniform pressure.
    NetworkPressure {
        faces: Vec<(usize, FaceLabel)>,
        /// 0-based node index of the network node.
        node: usize,
    },
    /// Non-uniform pressure `PxNUy` (`../doc/CalculiX.tex`): the magnitude is
    /// supplied by the user subroutine `dload.f`; the label suffix selects the
    /// loading pattern.  Any numeric fields following the label are kept in
    /// `values` for that subroutine.
    NonUniformPressure {
        faces: Vec<(usize, FaceLabel)>,
        /// `PxNUy` label exactly as written (upper-cased).
        label: String,
        values: Vec<f64>,
    },
}

/// One term of an `*EQUATION`. `coef` multiplies the dof.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MpcTerm {
    /// 0-based node index.
    pub node: usize,
    /// 0-based dof.
    pub dof: usize,
    pub coef: f64,
}

/// A linear multi-point constraint.
///
/// The CalculiX convention is used: the **first term is the dependent
/// (slave) dof**, the remaining terms are the independent (master) dofs:
///
/// `sum_i coef_i * u_i = 0` with `u_0` eliminated.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Equation {
    pub terms: Vec<MpcTerm>,
}

impl Equation {
    pub fn dependent(&self) -> Option<MpcTerm> {
        self.terms.first().copied()
    }
    pub fn masters(&self) -> &[MpcTerm] {
        if self.terms.is_empty() {
            &[]
        } else {
            &self.terms[1..]
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Procedure {
    Static,
    Frequency,
    Dynamic,
    Buckle,
    HeatTransfer,
    CoupledTemperatureDisplacement,
    Other,
}

/// A request such as `*NODE PRINT` / `*EL FILE`.
#[derive(Debug, Clone, PartialEq)]
pub struct OutputRequest {
    /// Keys as written, upper-cased (`U`, `RF`, `S`, `NOE`, ...). Empty means
    /// "all defaults for this request type".
    pub keys: Vec<String>,
    /// 0-based node indices selected by NSET (None = all nodes).
    pub node_set: Option<Vec<usize>>,
    /// 0-based element indices selected by ELSET (None = all elements).
    pub element_set: Option<Vec<usize>>,
    /// Name of the node set exactly as written in the deck (`NSET=`), before
    /// upper-casing.  The DAT/FRD writers use it in the block header
    /// (`for set <name>`), reproducing `../src/noelfiles.f`/`printoutelem.f`
    /// which keep the set name as spelled by the user.
    pub node_set_name: Option<String>,
    /// Name of the element set exactly as written in the deck (`ELSET=`).
    pub element_set_name: Option<String>,
    pub frequency: usize,
    /// `GLOBAL=YES` on `*EL PRINT` (results in global coordinates).
    pub global: bool,
    /// `OUTPUT=2D/3D` on `*NODE FILE`.
    pub output: Option<String>,
    /// `TOTALS=YES`.
    pub totals: bool,
}

impl OutputRequest {
    pub fn has(&self, key: &str) -> bool {
        let k = key.to_ascii_uppercase();
        self.keys.is_empty() || self.keys.iter().any(|x| x.eq_ignore_ascii_case(&k))
    }
}

/// Output requests of one step, grouped by keyword.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepOutput {
    pub node_print: Vec<OutputRequest>,
    pub el_print: Vec<OutputRequest>,
    pub node_file: Vec<OutputRequest>,
    pub el_file: Vec<OutputRequest>,
}

/// One `*SECTION PRINT` request (`../src/sectionprints.f`).
///
/// The card requests integrated face statistics for an element surface:
/// `SOF` (total surface force), `SOM` (total surface moment), `SOAREA`
/// (surface area) and, for heat transfer, `FLUX`.  CalculiX combines
/// `SOM`/`SOAREA` into the same `SOF` print request internally but the
/// original labels are kept here.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SectionPrintRequest {
    /// `NAME=` of the request (used in the DAT header).
    pub name: String,
    /// `SURFACE=` name (upper-cased, like every surface name in the model).
    pub surface: String,
    /// Requested labels as written in the deck, upper-cased
    /// (`SOF`, `SOM`, `SOAREA`, `FLUX`, `DRAG`).
    pub labels: Vec<String>,
    /// `FREQUENCY=` (announced task contract) or `FREQUENCYF=` (the only
    /// spelling read by `../src/sectionprints.f`).  `None` means every
    /// increment.
    pub frequency: Option<usize>,
}

/// `TOTALS=` value of `*CONTACT PRINT` (`../src/contactprints.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ContactTotals {
    /// No `TOTALS=` parameter.
    #[default]
    None,
    /// `TOTALS=YES`.
    Yes,
    /// `TOTALS=ONLY`.
    Only,
}

/// One `*CONTACT PRINT` request (`../src/contactprints.f`).
///
/// The labels are the contact quantities of the original (`CDIS`, `CSTR`/
/// `CSTRESS`, `CNUM`, `CELS`, `CF`, `CFN`, `CFS`); `SLAVE=`/`MASTER=` select
/// the contact pair and `FREQUENCY=` the output frequency.  The record is
/// additive: existing decks without the card leave the step list empty.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ContactPrintRequest {
    /// Requested labels as written, upper-cased.
    pub keys: Vec<String>,
    /// `SLAVE=` surface name (upper-cased).
    pub slave_surface: Option<String>,
    /// `MASTER=` surface name (upper-cased).
    pub master_surface: Option<String>,
    /// `NSET=` selection (`../src/contactprints.f` warns about it but the
    /// decks of this tree use it, e.g. `friction2`).
    pub node_set_name: Option<String>,
    /// 0-based node indices selected by `NSET=`.
    pub node_set: Option<Vec<usize>>,
    /// `FREQUENCY=` (default 1).
    pub frequency: usize,
    /// `FREQUENCYF=`.
    pub frequency_f: Option<usize>,
    /// `TOTALS=`.
    pub totals: ContactTotals,
    /// `TIMEPOINTS=` name.
    pub time_points: Option<String>,
}

impl ContactPrintRequest {
    /// True when the request asks for `key` (case insensitive).
    pub fn has(&self, key: &str) -> bool {
        self.keys.iter().any(|k| k.eq_ignore_ascii_case(key))
    }
}

/// Modal damping definition of `*MODAL DAMPING` (`../src/modaldampings.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ModalDamping {
    /// `RAYLEIGH` parameter: the data line holds `alpha, beta` in fields 3
    /// and 4 (fields 1 and 2 are blank in the decks).
    pub rayleigh: bool,
    pub alpha: Option<f64>,
    pub beta: Option<f64>,
    /// Per-mode damping without `RAYLEIGH`: rows of
    /// `lowest mode, highest mode, damping ratio`.
    pub modes: Vec<ModeDamping>,
}

/// One row of a non-Rayleigh `*MODAL DAMPING` table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModeDamping {
    pub lowest: usize,
    pub highest: usize,
    pub ratio: f64,
}

// ---------------------------------------------------------------------------
// Model definition keywords added in wave 4
// ---------------------------------------------------------------------------

/// `*AMPLITUDE` (`../src/amplitudes.f`).
///
/// Data lines hold up to four `(time, value)` pairs each.  `total_time`
/// corresponds to `TIME=TOTAL TIME` and `user` to the `USER` parameter (no
/// data points are read then).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Amplitude {
    pub name: String,
    pub points: Vec<(f64, f64)>,
    pub total_time: bool,
    pub user: bool,
    /// `SHIFTX`/`SHIFTY`, already added to the stored data points.
    pub shift: [f64; 2],
}

impl Amplitude {
    /// Linear interpolation of the amplitude at `time`.
    ///
    /// Outside the tabulated range the first/last value is held constant,
    /// which is what CalculiX uses for non-total-time amplitudes.
    pub fn value(&self, time: f64) -> f64 {
        let Some(first) = self.points.first() else {
            return 0.0;
        };
        if time <= first.0 {
            return first.1;
        }
        for pair in self.points.windows(2) {
            let (t0, v0) = pair[0];
            let (t1, v1) = pair[1];
            if time <= t1 {
                if (t1 - t0).abs() <= f64::EPSILON {
                    return v1;
                }
                return v0 + (v1 - v0) * (time - t0) / (t1 - t0);
            }
        }
        self.points.last().map_or(0.0, |p| p.1)
    }
}

/// `*TRANSFORM` coordinate system (`../src/transforms.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TransformKind {
    #[default]
    Rectangular,
    Cylindrical,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Transform {
    /// Name of the node set (`*TRANSFORM` has no NAME parameter; the set
    /// name is stored here so the record can be identified).
    pub name: String,
    pub kind: TransformKind,
    /// Two points defining the local system.
    pub params: [f64; 6],
    pub nodes: Vec<usize>,
}

/// `*TRANSFORMF` load transformation (`../src/transformfs.f`).
///
/// `*TRANSFORMF, SURFACE=<surface>` rotates the distributed loads applied to
/// the faces of an element surface into the local system given by the six
/// data values (two points, like `*TRANSFORM`).  The Fortran stores the
/// system in `trab(1..7,ntrans)` and attaches the label `T<n>` to the affected
/// face loads; the port keeps the request in the model so the solver can
/// rotate the loads of the named surface.  The record is additive: decks
/// without the card leave [`Model::transform_f`] empty.
#[derive(Debug, Clone, PartialEq)]
pub struct TransformF {
    /// `SURFACE=` name, upper-cased, or `None` when the card was absent.
    pub surface: Option<String>,
    pub kind: TransformKind,
    /// Two points defining the local system (`trab(1..6)`).
    pub params: [f64; 6],
}

/// `*COUPLING` kind, selected by the dependent `*KINEMATIC` /
/// `*DISTRIBUTING` card (`../src/couplings.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CouplingKind {
    #[default]
    Kinematic,
    Distributing,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Coupling {
    /// `CONSTRAINT NAME=`.
    pub name: String,
    pub kind: CouplingKind,
    /// Nodes of the coupled surface (or node set).
    pub nodes: Vec<usize>,
    /// Reference node index.
    pub ref_node: usize,
    /// 0-based dofs.
    pub dofs: Vec<usize>,
    /// Surface name used on the `*COUPLING` card.
    pub surface: Option<String>,
    /// `ORIENTATION` index, if the named orientation exists.
    pub orientation: Option<usize>,
    /// `CYCLIC SYMMETRY` on `*DISTRIBUTING`.
    pub cyclic_symmetry: bool,
}

/// `*RIGID BODY` (`../src/rigidbodys.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RigidBody {
    pub nset: Option<String>,
    pub elset: Option<String>,
    pub ref_node: Option<usize>,
    pub rot_node: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ContactType {
    #[default]
    NodeToSurface,
    SurfaceToSurface,
    Mortar,
    Massless,
}

/// `*CONTACT PAIR` (`../src/contactpairs.f`).  Surfaces are kept by name: a
/// contact pair may refer to a surface defined later in the deck.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ContactPair {
    pub slave_surface: String,
    pub master_surface: String,
    pub interaction: String,
    pub kind: ContactType,
    pub small_sliding: bool,
    /// Numeric `ADJUST=<distance>`: every slave node with a clearance
    /// `<= value` is moved onto the master surface in the **first increment
    /// of the first step** (`contactpairs.f` stores `tietol(1)=±(2+value)`;
    /// `adjustcontactnodes.f` lines 242-256).
    ///
    /// Mutually exclusive with [`ContactPair::adjust_set`] (one `ADJUST=`
    /// field only).
    pub adjust: Option<f64>,
    /// `ADJUST=<node set>` (`../src/contactpairs.f`): only the nodes of the
    /// named set are moved, **without any distance check**
    /// (`adjustcontactnodes.f` `iset != 0` branch; `dist=0` after the shift).
    ///
    /// `ADJUST=CONTACT` in `test/punch2.inp` is the ordinary node set named
    /// `CONTACT` (`*NSET,NSET=CONTACT`), not a special keyword.  It must not
    /// be confused with numeric `ADJUST=n` of `test/punch1.inp`.
    pub adjust_set: Option<String>,
    /// `LINEAR` parameter.
    pub linear: bool,
}

/// `*FRICTION` data (`../src/frictions.f`): friction coefficient and stick
/// slope.  Only the last data line of the card is decisive in CalculiX.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Friction {
    pub coefficient: f64,
    pub stick_slope: Option<f64>,
}

/// `*GAP CONDUCTANCE` table (`../src/gapconductances.f`): conductance versus
/// contact pressure and temperature.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GapConductance {
    /// `(conductance, pressure, temperature)`.
    pub table: Vec<(f64, f64, f64)>,
    pub user: bool,
}

/// One data line of `*GAP` (`../src/gaps.f`).
///
/// The reader stores the initial clearance and normal in `elcon(1..4)` and
/// the spring constant / force at infinite clearance in `elcon(5)`/`elcon(6)`
/// (data fields 6 and 7).  Field 5 is not read by the original.  The
/// defaults are `1e12` and `1e-3`.
#[derive(Debug, Clone, PartialEq)]
pub struct GapEntry {
    pub clearance: f64,
    /// Normal direction `n = (nx, ny, nz)` of the gap.
    pub normal: [f64; 3],
    pub spring_constant: f64,
    pub infinite_clearance_force: f64,
    /// Raw numeric data line (blanks read as `0.0`).
    pub raw: Vec<f64>,
}

impl Default for GapEntry {
    fn default() -> Self {
        Self {
            clearance: 0.0,
            normal: [0.0; 3],
            spring_constant: 1.0e12,
            infinite_clearance_force: 1.0e-3,
            raw: Vec::new(),
        }
    }
}

/// `*GAP,ELSET=` (`../src/gaps.f`): gap data attached to a `GAPUNI` element
/// set.  The Fortran creates a material named `GAP` and assigns it to every
/// element of the set; the resolved element indices are stored here.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GapDefinition {
    /// `ELSET=` (upper-cased).
    pub elset: String,
    /// Resolved 0-based element indices of the set.
    pub elements: Vec<usize>,
    /// One entry per data line, in deck order.
    pub entries: Vec<GapEntry>,
}

/// `*GAP HEAT GENERATION` (`../src/gapheatgenerations.f`): frictional heat
/// data attached to a `*SURFACE INTERACTION`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GapHeatGeneration {
    /// Name of the owning `*SURFACE INTERACTION` (upper-cased).
    pub interaction: String,
    pub user: bool,
    /// Heat conversion factor `eta` (`0 < eta <= 1`).
    pub conversion_factor: f64,
    /// Surface weighting factor `f` (`0 <= f <= 1`).
    pub weighting_factor: f64,
    /// Differential tangential velocity (`< 0`: calculated internally, or
    /// `-0.01` for `USER` as in `gapheatgenerations.f`).
    pub differential_velocity: f64,
}

/// `*CONTACT DAMPING` data (`../src/contactdampings.f`).
///
/// The first data field is stored in `elcon(5,1,imat)` and is the normal
/// damping coefficient `c` used by `springdamp_f2f.f`; the
/// `TANGENTFRACTION=` parameter is `elcon(8,1,imat)` and gives the tangential
/// damping `c_t = TANGENT FRACTION * c`.  The Fortran default for the tangent
/// fraction is `0` (no tangential damping), and the last data line is
/// decisive.
///
/// Solver hook: `ccx-solver::contact` can now build
/// `ccx_contact::FaceContactOptions { damping: Some(damping.normal),
/// tangent_fraction: Some(damping.tangent_fraction), .. }` instead of always
/// passing `None`; the crate already multiplies the fraction by `c`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ContactDamping {
    /// Normal damping coefficient `elcon(5)`.
    pub normal: f64,
    /// `TANGENTFRACTION=` (`elcon(8)`, default `0`).
    pub tangent_fraction: f64,
}

impl ContactDamping {
    /// Tangential damping coefficient `c_t = TANGENT FRACTION * c`
    /// (`springdamp_f2f.f`: `stickslope = elcon(8)*elcon(5)`).
    pub fn tangential(&self) -> f64 {
        self.tangent_fraction * self.normal
    }
}

/// `*SURFACE INTERACTION` (`../src/surfaceinteractions.f`).  `*FRICTION`,
/// `*GAP CONDUCTANCE` and `*CONTACT DAMPING` sub-cards attach to the most
/// recently defined interaction.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SurfaceInteraction {
    pub name: String,
    pub friction: Option<Friction>,
    pub gap_conductance: Option<GapConductance>,
    /// `*SURFACE BEHAVIOR` sub-card.
    pub surface_behavior: Option<SurfaceBehavior>,
    /// `*CONTACT DAMPING` sub-card (`elcon(5)`/`elcon(8)`).
    pub contact_damping: Option<ContactDamping>,
}

/// Pressure-overclosure law of `*SURFACE BEHAVIOR`
/// (`../src/surfacebehaviors.f`).  CalculiX reduces `HARD` to `LINEAR`
/// internally; the original choice is kept here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PressureOverclosure {
    #[default]
    Linear,
    Exponential,
    Tied,
    Tabular,
    Hard,
}

impl PressureOverclosure {
    /// Map the `PRESSURE-OVERCLOSURE=` value (case insensitive).
    pub fn parse(value: &str) -> Option<Self> {
        match value.trim().to_ascii_uppercase().as_str() {
            "LINEAR" => Some(Self::Linear),
            "EXPONENTIAL" => Some(Self::Exponential),
            "TIED" => Some(Self::Tied),
            "TABULAR" => Some(Self::Tabular),
            "HARD" => Some(Self::Hard),
            _ => None,
        }
    }
}

/// `*SURFACE BEHAVIOR` data.  The Fortran routine stores everything in
/// `elcon(1..4,1,imat)`:
///
/// * exponential: `c0 = elcon(1)`, `p0 = elcon(2)` (fields 1 and 2 of the
///   data line);
/// * linear/tied: `k = elcon(2)` (field 1), tension at large clearances
///   `= elcon(1)` (field 2) and `c0coef = elcon(4)` (field 3);
/// * tabular rows are `(pressure, overclosure, temperature)`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SurfaceBehavior {
    pub pressure_overclosure: PressureOverclosure,
    /// Linear spring stiffness `K` (linear/tied).
    pub k: Option<f64>,
    /// Exponential reference pressure `p0`.
    pub p0: Option<f64>,
    /// Exponential characteristic overclosure `c0`.
    pub c0: Option<f64>,
    /// Tension at large clearances (linear/tied, field 2).
    pub tension: Option<f64>,
    /// `c0coef`: clearance factor for contact-spring generation (field 3).
    pub c0coef: Option<f64>,
    /// `PRESSURE-OVERCLOSURE=TABULAR` rows, raw values.
    pub table: Vec<Vec<f64>>,
}

/// `*INITIAL CONDITIONS, TYPE=STRESS` and `TYPE=PLASTIC STRAIN`: values at
/// one integration point of an element.
#[derive(Debug, Clone, PartialEq)]
pub struct InitialTensor {
    /// 0-based element index.
    pub element: usize,
    /// 1-based integration point number as written in the deck.
    pub integration_point: usize,
    /// 6 components in CalculiX order `[xx, yy, zz, xy, xz, yz]`.
    pub values: [f64; 6],
}

/// `*INITIAL CONDITIONS, TYPE=SOLUTION` (`../src/initialconditionss.f`).
///
/// The original only reads the card when `USER` is present (the internal state
/// variables then come from `sdvini.f`); without `USER` it is silently
/// ignored.  The flag is kept so the driver can require the user routine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct InitialSolution {
    pub user: bool,
}

/// `*FIELD` predefined field variable.  Note: this CalculiX tree has no
/// `*FIELD` implementation (`grep -rn '*FIELD' src` is empty); the Abaqus
/// layout `node/set, value` is accepted and documented as a deviation.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Field {
    pub variable: usize,
    pub values: Vec<(usize, f64)>,
}

/// `*SECTION CONTROLS`.  Not implemented by this CalculiX tree either; the
/// parameters are kept verbatim (`HOURGLASS=`, ...).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SectionControls {
    pub name: Option<String>,
    pub parameters: Vec<(String, String)>,
}

/// `*USER ELEMENT` (`../src/userelements.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct UserElementDef {
    /// `TYPE=` value (`U1`, `U2`, ...).
    pub kind: String,
    pub nodes: usize,
    pub integration_points: usize,
    pub max_dof: usize,
}

/// `*NETWORK MPC` (`../src/networkmpcs.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NetworkMpc {
    pub kind: String,
    pub terms: Vec<MpcTerm>,
}

/// One `*MPC` definition (`../src/mpcs.f`).
///
/// The first data field of the first line is the MPC **label** (`BEAM`,
/// `PLANE`, `STRAIGHT`, `MEANROT`, `DIST`, `CYCLIC`, a user label, ...); the
/// remaining fields are node ids or node-set names.  Node sets are expanded
/// here, in deck order, so the solver can generate the equations without
/// re-reading set names.  A repeated node id is kept (it is meaningful for
/// `MEANROT`, whose last entry is the rotation-vector node).
///
/// Solver contract (additive, documented for the solver owner):
/// * `references` holds the raw tokens as written (ids or set names) and
///   `nodes` the resolved 0-based node indices, one per reference, in the
///   same order; a set reference expands to all of its nodes in set order.
/// * For `BEAM` (`../src/beammpc.f`) the first two nodes are the end nodes
///   and the solver must add the constant-distance end-release equations
///   (plus the auxiliary node/dof of the original).  `PLANE`/`STRAIGHT`
///   (`planempc.f`/`straightmpc.f`) and the user labels (`usermpc.f`) consume
///   the list in groups of three/node-count respectively; the parser does not
///   interpret the geometry.
/// * `nonlinear` mirrors the `iperturb(2)=1` side effect of `mpcs.f`: every
///   label except `MEANROT` turns geometric nonlinearity on, and the original
///   also bumps `iperturb(1)` to 2 unless it was already nonlinear.  The
///   driver applies this flag; the parser only records it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MpcDefinition {
    /// MPC label as written, upper-cased (`BEAM`, `MEANROT`, ...).
    pub label: String,
    /// Resolved 0-based node indices, in deck order (sets expanded).
    pub nodes: Vec<usize>,
    /// Raw node/set tokens as written, in the same order as the source.
    pub references: Vec<String>,
    /// `mpcs.f` implies nonlinear geometry for every label but `MEANROT`.
    pub nonlinear: bool,
}

/// `*RESTART` (`../src/restarts.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RestartOptions {
    pub read: bool,
    pub write: bool,
    pub step: Option<usize>,
    pub frequency: Option<usize>,
    pub overlay: bool,
}

/// `*TIE` (`../src/ties.f`): a tied-contact constraint between a slave and a
/// master surface.  `ADJUST=NO` is stored as `adjust == false`; the default
/// (adjust the slave nodes onto the master surface) is `true`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tie {
    /// `NAME=` (upper-cased).
    pub name: String,
    /// `POSITION TOLERANCE=`; `None` when the parameter is absent (CalculiX
    /// then uses the default relative tolerance).
    pub position_tolerance: Option<f64>,
    /// `false` for `ADJUST=NO` (`tietol(2,ntie) = -1` in `ties.f`).
    pub adjust: bool,
    /// `CYCLIC SYMMETRY` parameter.
    pub cyclic_symmetry: bool,
    /// `MULTISTAGE` parameter.
    pub multistage: bool,
    /// Slave surface name (upper-cased, as written on data line 1).
    pub slave_surface: String,
    /// Master surface name (upper-cased, as written on data line 2).
    pub master_surface: String,
}

/// One contact-node adjustment request.
///
/// This CalculiX tree has no standalone `*ADJUST` keyword
/// (`grep -rni '\\*ADJUST' src test doc` is empty); the card is provided
/// additively for Abaqus-compatible decks.  The real source of adjustment is
/// `ADJUST=` on `*CONTACT PAIR` (`../src/contactpairs.f`) and
/// `../src/adjustcontactnodes.f`:
///
/// * [`Adjust::value`] is `Some(n)`: a **distance limit** — a node is moved
///   only when its clearance is `<= n`.
/// * [`Adjust::value`] is `None` with [`Adjust::nset`] `Some`: **every** node
///   of the set is moved, regardless of distance (`ADJUST=CONTACT` in
///   `punch2` is such a set).
/// * [`Adjust::surface`] `Some`: the slave surface of a contact pair; with a
///   numeric value it is the distance-limited form, without a value it is
///   the "all nodes of the surface" form.
///
/// The parser records a `*CONTACT PAIR, ADJUST=` in its **canonical** form:
/// numeric ADJUST → `surface = slave`, `value = n`, `nodes = all slave
/// nodes`; node-set ADJUST → `nset = name`, `value = None`, `nodes = set
/// nodes`, `surface = None`.  The solver must apply the shift once, before
/// the first increment, and must use the set-only nodes for the set form
/// (the current `ccx-solver::contact::adjust_requests` already does when the
/// record has no surface).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Adjust {
    /// `NSET=` name (upper-cased) or `None`.
    pub nset: Option<String>,
    /// `SURFACE=` name (upper-cased) or `None`.
    pub surface: Option<String>,
    /// Numeric adjustment distance (`ADJUST=`); `None` for a pure node-set
    /// adjustment, which has no distance limit.
    pub value: Option<f64>,
    /// Resolved node indices of the adjusted set/surface.
    pub nodes: Vec<usize>,
}

/// `*DISTRIBUTING COUPLING` (`../src/distributingcouplings.f`): one
/// `DCOUP3D` element (in `elset`) distributing a load to weighted nodes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DistributingCoupling {
    /// `ELSET=` name (upper-cased).
    pub elset: String,
    /// Resolved index of the single `DCOUP3D` element.
    pub element: Option<usize>,
    /// Reference node: first node of the `DCOUP3D` element
    /// (`kon(ipkon(ielem)+1)` in `distributingcouplings.f`).
    pub ref_node: Option<usize>,
    /// `(node index, weight)` pairs, expanded from node sets.
    pub weights: Vec<(usize, f64)>,
}

/// `*PRE-TENSION SECTION` (`../src/pretensionsections.f`): a section used to
/// apply a pre-tension force through a reference node.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PretensionSection {
    /// `SURFACE=` name (upper-cased) or `None` for the beam `ELEMENT=` form.
    pub surface: Option<String>,
    /// `ELEMENT=` resolved element index (beam form).
    pub element: Option<usize>,
    /// `NODE=` reference node.
    pub node: Option<usize>,
    /// Normal vector of the section (normalised by the parser like
    /// `pretensionsections.f`); defaults to zero when the data line is
    /// absent.
    pub normal: [f64; 3],
}

/// A model change inside a step (`*CHANGE MATERIAL`, `*CHANGE SOLID
/// SECTION`; `../src/changematerials.f`,
/// `../src/changesolidsections.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ModelChange {
    /// Index into [`Model::steps`] of the step whose definition contained the
    /// card.
    pub step: usize,
    pub kind: ModelChangeKind,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ModelChangeKind {
    /// `*CHANGE MATERIAL, NAME=`: subsequent material cards modify this
    /// material.
    Material { name: String },
    /// `*CHANGE SOLID SECTION`: assign a new material to an element set.
    SolidSection {
        elset: String,
        material: String,
        orientation: Option<String>,
        thickness: Option<f64>,
    },
    /// `*CHANGE PLASTIC` (`../src/changeplastics.f`): replace the plastic
    /// table of `material` (`HARDENING=KINEMATIC|ISO`, data rows
    /// `yield stress, plastic strain[, temperature]`).
    Plastic {
        material: String,
        table: PlasticTable,
    },
    /// `*CHANGE FRICTION, INTERACTION=` (`../src/changefrictions.f`): the
    /// following `*FRICTION` card supplies the new `friction` data for this
    /// interaction.
    Friction {
        interaction: String,
        friction: Friction,
    },
    /// `*CHANGE SURFACE BEHAVIOR, INTERACTION=`
    /// (`../src/changesurfacebehaviors.f`): the following
    /// `*SURFACE BEHAVIOR` card supplies the new `behavior` for this
    /// interaction.
    SurfaceBehavior {
        interaction: String,
        behavior: SurfaceBehavior,
    },
    /// `*CHANGE CONTACT TYPE` (`../src/changecontacttypes.f`): `TO NODE TO
    /// SURFACE` or `TO MASSLESS`.
    ContactType { kind: ContactType },
    /// `*MODEL CHANGE, TYPE=ELEMENT[, ADD|REMOVE][, ADD=STRAINFREE]`
    /// (`../src/modelchanges.f`): element birth/death.
    Element {
        /// Raw element ids / element-set names as written.
        references: Vec<String>,
        /// Resolved 0-based element indices (unknown ids are skipped).
        elements: Vec<usize>,
        /// `ADD` (`ipkon = -2 - ipkon`).
        add: bool,
        /// `ADD=STRAINFREE` / `MECHSTRAINTORESIDUAL` (`ielmat = -ielmat`).
        strain_free: bool,
    },
    /// `*MODEL CHANGE, TYPE=CONTACT PAIR[, ADD|REMOVE]`
    /// (`../src/modelchanges.f`): activates/deactivates a contact pair.
    ContactPair {
        slave_surface: String,
        master_surface: String,
        add: bool,
    },
    /// Any other `*CHANGE ...` card, kept verbatim (upper-cased keyword and
    /// parameter list).
    Other {
        keyword: String,
        parameters: Vec<(String, String)>,
    },
}

impl Default for ModelChangeKind {
    fn default() -> Self {
        Self::Material {
            name: String::new(),
        }
    }
}

/// `*OUTPUT` (`../src/outputs.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct OutputOptions {
    /// `FREQUENCY=` (also accepted as `FREQ=`), output frequency.
    pub frequency: Option<usize>,
    /// `FREQUENCYF=`.
    pub frequency_f: Option<usize>,
}

/// `*SUBSTRUCTURE GENERATE` (`../src/substructuregenerates.f`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SubstructureOptions {
    pub solver: Option<String>,
}

// ---------------------------------------------------------------------------
// Procedure options
// ---------------------------------------------------------------------------

/// `*FREQUENCY` data line (`../src/frequencys.f`): `nev, fmin, fmax`.
/// `lower`/`upper` default to `-1`, which means "no boundary" in CalculiX.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrequencyOptions {
    pub nev: Option<usize>,
    pub lower: f64,
    pub upper: f64,
}

impl Default for FrequencyOptions {
    fn default() -> Self {
        Self {
            nev: None,
            lower: -1.0,
            upper: -1.0,
        }
    }
}

/// `*SELECT CYCLIC SYMMETRY MODES, NMIN=, NMAX=`
/// (`../src/selectcyclicsymmetrymodess.f`).
///
/// The nodal diameters selected for the cyclic-symmetry frequency/green
/// calculation.  Both values are integers (`ns(2)`/`ns(3)` in the Fortran);
/// the original starts at `0, 0` when the parameters are omitted, clamps a
/// negative `NMIN` to zero and rejects `NMAX < NMIN`.  The record is per step
/// because the card is only valid inside a `*FREQUENCY`/`*GREEN` step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CyclicModeSelection {
    /// `NMIN=` minimum nodal diameter.
    pub nmin: usize,
    /// `NMAX=` maximum nodal diameter (inclusive).
    pub nmax: usize,
}

impl CyclicModeSelection {
    /// `true` when the selection covers `diameter`.
    pub fn contains(self, diameter: usize) -> bool {
        (self.nmin..=self.nmax).contains(&diameter)
    }
}

/// `*COMPLEX FREQUENCY` solver requested by the card
/// (`../src/complexfrequencys.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComplexFrequencyKind {
    /// `*COMPLEX FREQUENCY, CORIOLIS` (`nmethod=6`).
    Coriolis,
    /// `*COMPLEX FREQUENCY, FLUTTER` (`nmethod=7`).
    Flutter,
}

/// `*COMPLEX FREQUENCY` options (`../src/complexfrequencys.f`).
///
/// The card is a step procedure, not a static load: the parser stores it in
/// [`Step::complex_frequency`] and sets `Step::procedure =
/// Procedure::Other` so a driver can dispatch to the complex eigenproblem
/// instead of running a static step.
#[derive(Debug, Clone, PartialEq)]
pub struct ComplexFrequencyOptions {
    /// `CORIOLIS` or `FLUTTER` (exactly one is required by the original).
    pub kind: ComplexFrequencyKind,
    /// Number of complex eigenvalues requested (`nev`, first data field).
    pub nev: usize,
    /// Keyword parameters kept verbatim (`STORAGE=YES`, ...).
    pub parameters: Vec<(String, String)>,
}

/// `*DYNAMIC` (`../src/dynamics.f`): `ALPHA=`, initial increment `dt` and
/// step period.  Default `alpha` is `-0.05` (HHT).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DynamicOptions {
    pub alpha: f64,
    pub dt: Option<f64>,
    pub period: f64,
    pub explicit: bool,
    pub direct: Option<bool>,
}

impl Default for DynamicOptions {
    fn default() -> Self {
        Self {
            alpha: -0.05,
            dt: None,
            period: 0.0,
            explicit: false,
            direct: None,
        }
    }
}

/// `*HEAT TRANSFER` (`../src/heattransfers.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatTransferOptions {
    pub steady: bool,
    pub dt: Option<f64>,
    pub period: f64,
    /// `*HEAT TRANSFER, FREQUENCY` (thermal eigenmode analysis, `nmethod=2`,
    /// `../src/heattransfers.f`).  The first data field is the number of
    /// eigenmodes (`nev`), not a time increment.
    pub frequency: bool,
    /// `*HEAT TRANSFER, MODAL DYNAMIC` (`iperturb(1)=0` in
    /// `heattransfers.f`): modal response of the Helmholtz equation.
    pub modal_dynamic: bool,
    /// `STORAGE=YES` (eigenmodes stored for a later modal dynamic step).
    pub storage: bool,
    /// Number of thermal eigenmodes (`FREQUENCY` first data field).
    pub nev: Option<usize>,
}

impl Default for HeatTransferOptions {
    fn default() -> Self {
        Self {
            steady: false,
            dt: None,
            period: 0.0,
            frequency: false,
            modal_dynamic: false,
            storage: false,
            nev: None,
        }
    }
}

/// `*VISCO` (`../src/viscos.f`): the ABAQUS-compatibility viscous procedure.
///
/// `dt`/`period` are the first two data fields (`tinc`, `tper`); `tmin` and
/// `tmax` follow.  The defaults of the automatic schedule are applied exactly
/// like `viscos.f`: when `DIRECT` is absent and `tmin < 1e-6 tper`, `tmin`
/// becomes `min(tinc, 1e-6 tper)`, and a zero `tmax` becomes `1e30`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ViscoOptions {
    /// Initial increment `tinc`.
    pub dt: Option<f64>,
    /// Step period `tper` (second data field).
    pub period: f64,
    pub min_increment: f64,
    pub max_increment: f64,
    pub direct: bool,
    /// `SOLVER=` value (upper-cased), if given.
    pub solver: Option<String>,
    /// `CETOL=`; mandatory in `viscos.f` for isotropic linear-elastic creep.
    pub cetol: Option<f64>,
}

/// Static increment schedule of one `*STATIC` step, as read by
/// `../src/statics.f` (fields `tinc, tper, tmin, tmax`).
///
/// This is the model-side source for the CLI/solver
/// `ccx_solver::StaticSchedule` (`DeckExtras::static_schedule[step]`); the
/// parser fills it for every `*STATIC` step, including a step whose `*STATIC`
/// card has no data line (the nonlinear defaults `1, 1` of `statics.f`).
/// `direct` comes from the `DIRECT` parameter of `*STATIC`, not from
/// `*CONTROLS`.
///
/// Exact CLI hook (no CLI edit made here):
/// ```text
/// for (index, step) in model.steps.iter().enumerate() {
///     if let Some(s) = step.static_schedule {
///         hints.static_schedule[index] = Some(ccx_solver::StaticSchedule {
///             initial: s.initial, period: s.period,
///             min_increment: s.min_increment,
///             max_increment: s.max_increment, direct: s.direct,
///         });
///     }
/// }
/// ```
/// (`ccx-input` does not depend on `ccx-solver`; the CLI owns the mapping.)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StaticSchedule {
    /// Initial increment `tinc`.
    pub initial: f64,
    /// Step period `tper`.
    pub period: f64,
    /// Minimum increment `tmin` (automatic stepping).
    pub min_increment: f64,
    /// Maximum increment `tmax` (automatic stepping).
    pub max_increment: f64,
    /// `*STATIC, DIRECT`.
    pub direct: bool,
}

impl Default for StaticSchedule {
    fn default() -> Self {
        // `statics.f` defaults for a nonlinear step without a data line:
        // (tinc, tper) = (1, 1), tmin = 1e-6, tmax = 1e30.
        Self {
            initial: 1.0,
            period: 1.0,
            min_increment: 1.0e-6,
            max_increment: 1.0e30,
            direct: false,
        }
    }
}

/// `*CONTROLS, PARAMETERS=TIME INCREMENTATION`
/// (`../src/controlss.f`).
///
/// The two data lines are *not* the static increment schedule: they are the
/// iteration/convergence limits copied into `ctrl(1..8)` and `ctrl(11..18)`
/// by `controlss.f`.  Blank fields are kept as `None` (the Fortran skips a
/// blank field and leaves the default in place).
///
/// The static increment schedule remains [`StaticSchedule`], from `*STATIC`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TimeIncrementationControls {
    /// First data line `i0, ir, ip, ic, il, ig, is, ia` (iteration limits,
    /// stored as `int(ctrl(j))`; the original adds 0.5 to every value).
    pub iteration_limits: [Option<usize>; 8],
    /// Second data line `df, dc, db, da, ds, dh, dd, wg` (convergence
    /// factors `ctrl(11..18)`).
    pub convergence_factors: [Option<f64>; 8],
}

/// `*CONTROLS` (`../src/controlss.f`), per step.
///
/// The card can carry several parameter sets (`TIME INCREMENTATION`, `FIELD`,
/// `LINE SEARCH`, `NETWORK`, `CONTACT`); the numeric rows are kept verbatim
/// in [`Controls::rows`] (field-preserving, blank = `0.0`) so no data is
/// lost, and the time-incrementation set is additionally decoded into
/// [`Controls::time_incrementation`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Controls {
    /// `RESET` parameter.
    pub reset: bool,
    /// Normalised `PARAMETERS=` values, in deck order (e.g.
    /// `TIMEINCREMENTATION`, `FIELDS`, `LINESEARCH`).
    pub parameters: Vec<String>,
    /// Decoded `PARAMETERS=TIME INCREMENTATION` rows.
    pub time_incrementation: Option<TimeIncrementationControls>,
    /// All data rows of the card, blanks as `0.0` and positions preserved.
    pub rows: Vec<Vec<f64>>,
}

/// `*COUPLED TEMPERATURE-DISPLACEMENT` (`../src/couptempdisps.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledOptions {
    pub alpha: f64,
    pub dt: Option<f64>,
    pub period: f64,
    pub steady: bool,
    /// `COMPRESSIBLE` (compressible fluid).
    pub compressible: bool,
    /// `DIRECT`/`DIRECT=NO`.
    pub direct: Option<bool>,
    /// Initial temperature increment `tincf` (fifth data field).
    pub thermal_dt: Option<f64>,
    pub min_increment: f64,
    pub max_increment: f64,
    /// `DELTMX=`.
    pub max_temperature_change: Option<f64>,
    /// `TIME RESET`.
    pub time_reset: bool,
    /// `TOTALTIMEATSTART=`.
    pub total_time_at_start: Option<f64>,
    /// `SOLVER=` value (upper-cased), if given.
    pub solver: Option<String>,
}

impl Default for CoupledOptions {
    fn default() -> Self {
        Self {
            alpha: -0.05,
            dt: None,
            period: 0.0,
            steady: false,
            compressible: false,
            direct: None,
            thermal_dt: None,
            min_increment: 0.0,
            max_increment: 0.0,
            max_temperature_change: None,
            time_reset: false,
            total_time_at_start: None,
            solver: None,
        }
    }
}

/// `*BUCKLE` (`../src/buckles.f`): `nev, tol, ncv, mxiter`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BucklingOptions {
    pub nev: usize,
    pub tol: f64,
    pub ncv: usize,
    pub mxiter: usize,
}

impl Default for BucklingOptions {
    fn default() -> Self {
        Self {
            nev: 1,
            tol: 1.0e-2,
            ncv: 5,
            mxiter: 1000,
        }
    }
}

/// A face label of the heat-transfer keywords (`*DFLUX`, `*FILM`,
/// `*RADIATE`), e.g. `S1`..`S6`, `F1`..`F6`, `BF` (body flux) or `S`/`F`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HeatLabel {
    /// Element face (`S1`..`S6`, `F1`..`F6`; the letter is kept so the
    /// original spelling can be recovered).
    Face { letter: char, number: u8 },
    /// `BF`: body flux per unit volume.
    Body,
    /// `S` / `F` / `S0` / `F0`: all faces of the element.
    All,
}

impl HeatLabel {
    pub fn parse(s: &str) -> Option<HeatLabel> {
        let u = s.trim().to_ascii_uppercase();
        match u.as_str() {
            "BF" => return Some(HeatLabel::Body),
            "S" | "S0" | "F" | "F0" => return Some(HeatLabel::All),
            _ => {}
        }
        let mut chars = u.chars();
        let letter = chars.next()?;
        if !matches!(letter, 'S' | 'F' | 'R') {
            return None;
        }
        let number = chars.as_str().parse::<u8>().ok()?;
        if !(1..=6).contains(&number) {
            return None;
        }
        Some(HeatLabel::Face { letter, number })
    }
}

impl fmt::Display for HeatLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            HeatLabel::Face { letter, number } => write!(f, "{letter}{number}"),
            HeatLabel::Body => write!(f, "BF"),
            HeatLabel::All => write!(f, "S"),
        }
    }
}

/// `*DFLUX` (`../src/dfluxs.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct Dflux {
    /// Elements the flux is applied to.
    pub elements: Vec<usize>,
    /// Face label, [`HeatLabel::Body`] for `BF`, [`HeatLabel::All`] for `S`.
    pub label: HeatLabel,
    pub magnitude: f64,
    pub amplitude: Option<String>,
}

/// `*CFLUX` (`../src/cfluxs.f`): nodal flux.  `dof` is 0-based (the deck
/// writes 0 or 11; 11 becomes 10).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cflux {
    pub node: usize,
    pub dof: usize,
    pub magnitude: f64,
}

/// `*FILM` (`../src/films.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct Film {
    pub elements: Vec<usize>,
    pub label: HeatLabel,
    /// Sink (reference) temperature.
    pub sink_temperature: f64,
    /// Film coefficient.
    pub coefficient: f64,
    /// Forced convection: sink temperature given by a node instead.
    pub sink_node: Option<usize>,
    pub amplitude: Option<String>,
}

/// `*RADIATE` (`../src/radiates.f`).
#[derive(Debug, Clone, PartialEq)]
pub struct Radiate {
    pub elements: Vec<usize>,
    pub label: HeatLabel,
    /// Sink (environment) temperature (numeric field 3 without `ENVNODE`).
    pub sink_temperature: f64,
    pub emissivity: f64,
    /// `*RADIATE, ENVNODE`: field 3 of the data line is this node id and its
    /// temperature is the sink/environment temperature
    /// (`radiates.f` lines 217/264).  `sink_temperature` is then `0.0`.
    pub sink_node: Option<usize>,
    /// `CAVITY=` number.
    pub cavity: Option<usize>,
    pub amplitude: Option<String>,
}

/// `*TEMPERATURE` of one step: nodal prescribed temperatures.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TemperatureLoad {
    pub values: Vec<(usize, f64)>,
    pub amplitude: Option<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Step {
    pub name: Option<String>,
    pub procedure: Procedure,
    /// Requested increments (`*STEP, INC=`).
    pub increments: usize,
    /// Time increment / period for static steps (`*STATIC` data line).
    ///
    /// Kept for compatibility; the full schedule is
    /// [`Step::static_schedule`].
    pub time_increment: Option<f64>,
    /// Complete `*STATIC` increment schedule (`tinc, tper, tmin, tmax,
    /// DIRECT`), ready for `DeckExtras::static_schedule[step]`.  `Some` for
    /// every `*STATIC` step, including one whose card has no data line (the
    /// `statics.f` nonlinear defaults `1, 1`).
    pub static_schedule: Option<StaticSchedule>,
    /// `*CONTROLS` of this step (`../src/controlss.f`).  Time-incrementation
    /// parameters are iteration/convergence limits, **not** the increment
    /// schedule; see [`Controls`].
    pub controls: Option<Controls>,
    pub boundary: Vec<Boundary>,
    pub cload: Vec<Cload>,
    pub dload: Vec<Dload>,
    pub equations: Vec<Equation>,
    pub output: StepOutput,
    /// `*STEP, NLGEOM=YES/NO`; `None` when the parameter was absent.
    pub nlgeom: Option<bool>,
    /// `*STEP, PERTURBATION`.
    pub perturbation: bool,
    /// `*STEP, INCF=`.
    pub max_increment: Option<usize>,
    /// `*STEP, AMPLITUDE=STEP`.
    pub amplitude_step: bool,
    /// `*FREQUENCY` data.
    pub frequency: Option<FrequencyOptions>,
    /// `*DYNAMIC` data.
    pub dynamic: Option<DynamicOptions>,
    /// `*HEAT TRANSFER` data.
    pub heat_transfer: Option<HeatTransferOptions>,
    /// `*COUPLED TEMPERATURE-DISPLACEMENT` data.
    pub coupled: Option<CoupledOptions>,
    /// `*COMPLEX FREQUENCY` request.  When set, the step is **not** a static
    /// step: `procedure` becomes [`Procedure::Other`] and a complex-mode
    /// driver must consume this record.
    pub complex_frequency: Option<ComplexFrequencyOptions>,
    /// `*SELECT CYCLIC SYMMETRY MODES` range of this step.
    pub cyclic_mode_selection: Option<CyclicModeSelection>,
    /// `*VISCO` data (`../src/viscos.f`).
    pub visco: Option<ViscoOptions>,
    /// `*BUCKLE` data.
    pub buckling: Option<BucklingOptions>,
    /// Alias of [`Step::buckling`] named after the keyword; both are set by
    /// the parser.
    pub buckle: Option<BucklingOptions>,
    /// `*SECTION PRINT` requests of this step.
    pub section_print: Vec<SectionPrintRequest>,
    /// `*MODAL DAMPING` of this step.
    pub modal_damping: Option<ModalDamping>,
    /// `*NO ANALYSIS` was requested (CalculiX sets `nmethod=0`).
    pub no_analysis: bool,
    /// `*BOUNDARY, AMPLITUDE=`: `(node, first 0-based dof) -> name`.
    pub boundary_amplitude: BTreeMap<(usize, usize), String>,
    /// `*CLOAD, AMPLITUDE=`: `(node, 0-based dof) -> name`.
    pub cload_amplitude: BTreeMap<(usize, usize), String>,
    /// `*DLOAD, AMPLITUDE=` per entry of [`Step::dload`].
    pub dload_amplitude: Vec<Option<String>>,
    /// `*TEMPERATURE` nodal values.
    pub temperature: Vec<TemperatureLoad>,
    /// `*DFLUX`.
    pub dflux: Vec<Dflux>,
    /// `*CFLUX`.
    pub cflux: Vec<Cflux>,
    /// `*FILM`.
    pub film: Vec<Film>,
    /// `*RADIATE`.
    pub radiate: Vec<Radiate>,
    /// `*OUTPUT` of this step.
    pub output_options: Option<OutputOptions>,
    /// `*RESTART` inside the step (`WRITE`).
    pub restart: Option<RestartOptions>,
    /// `*SUBSTRUCTURE GENERATE`.
    pub substructure: Option<SubstructureOptions>,
    /// `*CONTACT FILE` requests (`../src/noelfiles.f`), FRD output.
    ///
    /// Kept on [`Step`] rather than [`StepOutput`] so the addition is
    /// representable without touching existing `StepOutput` literals in other
    /// crates.
    pub contact_file: Vec<OutputRequest>,
    /// `*CONTACT PRINT` requests (`../src/contactprints.f`), DAT output.
    pub contact_print: Vec<ContactPrintRequest>,
}

impl Default for Step {
    fn default() -> Self {
        Self {
            name: None,
            procedure: Procedure::Static,
            increments: 1,
            time_increment: None,
            static_schedule: None,
            controls: None,
            boundary: Vec::new(),
            cload: Vec::new(),
            dload: Vec::new(),
            equations: Vec::new(),
            output: StepOutput::default(),
            nlgeom: None,
            perturbation: false,
            max_increment: None,
            amplitude_step: false,
            frequency: None,
            dynamic: None,
            heat_transfer: None,
            coupled: None,
            complex_frequency: None,
            cyclic_mode_selection: None,
            visco: None,
            buckling: None,
            buckle: None,
            section_print: Vec::new(),
            modal_damping: None,
            no_analysis: false,
            boundary_amplitude: BTreeMap::new(),
            cload_amplitude: BTreeMap::new(),
            dload_amplitude: Vec::new(),
            temperature: Vec::new(),
            dflux: Vec::new(),
            cflux: Vec::new(),
            film: Vec::new(),
            radiate: Vec::new(),
            output_options: None,
            restart: None,
            substructure: None,
            contact_file: Vec::new(),
            contact_print: Vec::new(),
        }
    }
}

/// `*PHYSICAL CONSTANTS` (only what the linear solver needs is stored).
#[derive(Debug, Clone, PartialEq)]
pub struct PhysicalConstants {
    pub absolute_zero: Option<f64>,
    pub stefan_boltzmann: Option<f64>,
    pub newton_gravity: Option<f64>,
}

impl Default for PhysicalConstants {
    fn default() -> Self {
        Self {
            absolute_zero: None,
            stefan_boltzmann: Some(5.669e-8),
            newton_gravity: None,
        }
    }
}

// ---------------------------------------------------------------------------
// Model
// ---------------------------------------------------------------------------

/// The complete input deck.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Model {
    pub heading: Option<String>,
    pub nodes: Vec<Node>,
    /// id -> 0-based index.
    pub node_map: HashMap<i32, usize>,
    pub elements: Vec<Element>,
    /// id -> 0-based index.
    pub element_map: HashMap<i32, usize>,
    /// Provenance of expanded 1-D/2-D elements (`gen3delem.f`), keyed by
    /// 0-based **expanded** element index.  Native decks leave this empty; the
    /// record is the only reliable way to tell an expanded `C3D8 L` from a
    /// native `C3D8` (see [`ExpansionOrigin`] for the `ccx-expand`/solver
    /// contract).
    pub expansion_origins: BTreeMap<usize, ExpansionOrigin>,
    /// Upper-cased name -> 0-based node indices.
    pub node_sets: BTreeMap<String, Vec<usize>>,
    /// Upper-cased name -> 0-based element indices.
    pub element_sets: BTreeMap<String, Vec<usize>>,
    pub materials: Vec<Material>,
    pub sections: Vec<Section>,
    pub orientations: Vec<Orientation>,
    /// `*DISTRIBUTION`, in deck order.
    pub distributions: Vec<Distribution>,
    pub surfaces: BTreeMap<String, Surface>,
    /// Boundary conditions given before the first `*STEP` (always active).
    pub initial_boundary: Vec<Boundary>,
    /// `*BOUNDARY, AMPLITUDE=` given before the first step:
    /// `(node, first 0-based dof) -> amplitude name`.
    pub initial_boundary_amplitude: BTreeMap<(usize, usize), String>,
    pub initial_equations: Vec<Equation>,
    pub steps: Vec<Step>,
    pub physical_constants: PhysicalConstants,
    /// `*INITIAL CONDITIONS, TYPE=TEMPERATURE`: (node index, temperature).
    pub initial_temperature: Vec<(usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=TEMPERATURE`: temperature gradients
    /// `(node index, [gradient 1, gradient 2])` (`t0g(1:2,node)` of
    /// `../src/initialconditionss.f`, read from data fields 3 and 4).
    ///
    /// The Fortran stores them only for free/user elements
    /// (`inoelfree`/`nuel_`), but they are kept for every node here so a
    /// solver can decide.  Blank fields read as `0.0`.
    pub initial_temperature_gradient: Vec<(usize, [f64; 2])>,
    /// `*INITIAL CONDITIONS, TYPE=VELOCITY`: (node, 0-based dof, value).
    pub initial_velocity: Vec<(usize, usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=DISPLACEMENT` / `TYPE=FLUIDVELOCITY`:
    /// (node, 0-based dof, value) written into `vold` by
    /// `../src/initialconditionss.f`.
    pub initial_displacement: Vec<(usize, usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=PRESSURE`: (node, pressure).
    pub initial_pressure: Vec<(usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=TOTAL PRESSURE`: (node, total pressure).
    pub initial_total_pressure: Vec<(usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=MASSFLOW`: (node, mass flow).
    pub initial_mass_flow: Vec<(usize, f64)>,
    /// `*INITIAL CONDITIONS, TYPE=TURBULENCE`: (node, values starting at the
    /// first turbulence degree of freedom `m = 5` in the Fortran).
    pub initial_turbulence: Vec<(usize, Vec<f64>)>,
    /// `*INITIAL CONDITIONS, TYPE=SOLUTION`.
    pub initial_solution: Option<InitialSolution>,
    /// `*INITIAL CONDITIONS,TYPE=STRESS,USER` (`sigini.f`).
    pub initial_stress_user: bool,
    /// `*INITIAL CONDITIONS, TYPE=STRESS`.
    pub initial_stress: Vec<InitialTensor>,
    /// `*INITIAL CONDITIONS, TYPE=PLASTIC STRAIN`.
    pub initial_plastic_strain: Vec<InitialTensor>,
    /// `*AMPLITUDE`, in deck order (names are upper-cased, see
    /// [`Model::amplitude`]).
    pub amplitudes: Vec<Amplitude>,
    /// `*TRANSFORM`.
    pub transforms: Vec<Transform>,
    /// `*TRANSFORMF` load transformations (`../src/transformfs.f`).
    pub transform_f: Vec<TransformF>,
    /// `*MPC` definitions (`../src/mpcs.f`), in deck order.  Additive: the
    /// solver generates the equations from these records.
    pub mpcs: Vec<MpcDefinition>,
    /// `*COUPLING` (`*KINEMATIC` / `*DISTRIBUTING`).
    pub couplings: Vec<Coupling>,
    /// `*RIGID BODY`.
    pub rigid_bodies: Vec<RigidBody>,
    /// `*CONTACT PAIR`.
    pub contact_pairs: Vec<ContactPair>,
    /// `*TIE` constraints.
    pub ties: Vec<Tie>,
    /// `*ADJUST` requests and the canonical `ADJUST=` records of contact
    /// pairs (see [`Adjust`] for the distance-limit vs node-set semantics and
    /// `*CONTACT PAIR, ADJUST=CONTACT` in `punch2`).
    pub adjust: Vec<Adjust>,
    /// `*DISTRIBUTING COUPLING` definitions.
    pub distributing_couplings: Vec<DistributingCoupling>,
    /// `*PRE-TENSION SECTION` definitions.
    pub pretension_sections: Vec<PretensionSection>,
    /// `*CHANGE MATERIAL` / `*CHANGE SOLID SECTION` records, in deck order.
    pub changes: Vec<ModelChange>,
    /// `*SURFACE INTERACTION` (with the attached `*FRICTION` /
    /// `*GAP CONDUCTANCE` data).
    pub interactions: Vec<SurfaceInteraction>,
    /// `*GAP` definitions (`../src/gaps.f`), in deck order.
    pub gaps: Vec<GapDefinition>,
    /// `*GAP HEAT GENERATION` definitions (`../src/gapheatgenerations.f`).
    pub gap_heat_generation: Vec<GapHeatGeneration>,
    /// `*NODAL THICKNESS`: (node, `[thickness1, thickness2]`).
    pub nodal_thickness: Vec<(usize, [f64; 2])>,
    /// `*NORMAL` user shell/beam normals (`../src/normals.f`), keyed by
    /// `(0-based element index, 0-based node index)` and already normalised to
    /// unit length (the Fortran divides by `sqrt(x²+y²+z²)`).
    ///
    /// `normals.f` looks the node up in the first **eight** connectivity
    /// entries (`kon(indexe+j), j=1..8`) and discards the definition with a
    /// warning otherwise; for a 3-D brick (`lakon(1:2)='C3'`) it warns that
    /// the card makes no sense.  The parser reproduces both checks.
    ///
    /// Hook: `ccx-expand`/`ccx-shell` should use the entry for
    /// `(element, local node)` as the local 3-direction (`e3`) instead of the
    /// geometric `∂x/∂ξ × ∂x/∂η`
    /// (`ccx-shell::local_axes_with_normal` / `axes_from_normal`), and the
    /// beam expansion should use it for the beam 1-2 axes.  The field is
    /// additive: decks without `*NORMAL` leave it empty and the geometric
    /// normal is used.
    pub shell_normals: BTreeMap<(usize, usize), [f64; 3]>,
    /// `*NETWORK MPC`.
    pub network_mpcs: Vec<NetworkMpc>,
    /// `*USER ELEMENT`.
    pub user_elements: Vec<UserElementDef>,
    /// `*FIELD` predefined fields.
    pub fields: Vec<Field>,
    /// `*SECTION CONTROLS`.
    pub section_controls: Vec<SectionControls>,
    /// `*RESTART, READ` given before the first step.
    pub restart: Option<RestartOptions>,
    /// Explicit form of a `*RESTART, READ` given before the first step.  It is
    /// only `Some` when the card actually requested a read (a `*RESTART,
    /// WRITE` before a step stays in [`Model::restart`]).
    pub restart_read: Option<RestartOptions>,
}

/// Precomputed per-element lookup tables for repeated model queries.
///
/// [`Model::section_of`] and [`Model::material_of`] scan every section's
/// element list on each call (`O(sections · elements)` in the worst case).
/// Writers, the CLI and the solver need these lookups for every element, so
/// they build this table once instead.  The table is an independent snapshot:
/// rebuild it if the model's sections or elements are modified afterwards.
#[derive(Debug, Clone, Default)]
pub struct ModelIndex {
    section: Vec<Option<usize>>,
    material: Vec<Option<usize>>,
    nodal_thickness: Vec<Option<[f64; 2]>>,
    three_dimensional: bool,
    axisymmetric: bool,
    expandable_1d2d: bool,
    beamshell: bool,
    composite_shell: bool,
}

impl ModelIndex {
    /// Build the lookup tables of `model` in one pass over its elements.
    pub fn build(model: &Model) -> Self {
        let mut section = vec![None; model.elements.len()];
        for (section_index, value) in model.sections.iter().enumerate() {
            for &element in value.elements() {
                if let Some(slot) = section.get_mut(element)
                    && slot.is_none()
                {
                    *slot = Some(section_index);
                }
            }
        }
        let material = section
            .iter()
            .map(|slot| slot.map(|index| model.sections[index].material()))
            .collect();
        let mut nodal_thickness = vec![None; model.nodes.len()];
        for &(node, thickness) in &model.nodal_thickness {
            if let Some(slot) = nodal_thickness.get_mut(node)
                && slot.is_none()
            {
                *slot = Some(thickness);
            }
        }
        let mut three_dimensional = false;
        let mut axisymmetric = false;
        let mut expandable_1d2d = false;
        let mut beamshell = false;
        for element in &model.elements {
            let family = element.etype.family();
            three_dimensional |= match family {
                ElementFamily::Solid3D
                | ElementFamily::Shell
                | ElementFamily::Beam
                | ElementFamily::Membrane
                | ElementFamily::Fluid => true,
                ElementFamily::Truss => {
                    matches!(element.etype, ElementType::T3D2 | ElementType::T3D3)
                }
                ElementFamily::PlaneStress
                | ElementFamily::PlaneStrain
                | ElementFamily::Axisymmetric
                | ElementFamily::Point => false,
            };
            axisymmetric |= matches!(family, ElementFamily::Axisymmetric);
            expandable_1d2d |= matches!(
                family,
                ElementFamily::PlaneStress
                    | ElementFamily::PlaneStrain
                    | ElementFamily::Axisymmetric
                    | ElementFamily::Membrane
                    | ElementFamily::Truss
                    | ElementFamily::Beam
                    | ElementFamily::Shell
            );
            beamshell |= matches!(
                element.etype,
                ElementType::S3
                    | ElementType::S4
                    | ElementType::S4R
                    | ElementType::S6
                    | ElementType::S8
                    | ElementType::S8R
                    | ElementType::B21
                    | ElementType::B22
                    | ElementType::B31
                    | ElementType::B32
                    | ElementType::B31R
                    | ElementType::B32R
            );
        }
        let composite_shell = section.iter().any(|slot| {
            slot.is_some_and(|index| {
                matches!(&model.sections[index], Section::Shell { layers, .. } if layers.len() > 1)
            })
        });
        Self {
            section,
            material,
            nodal_thickness,
            three_dimensional,
            axisymmetric,
            expandable_1d2d,
            beamshell,
            composite_shell,
        }
    }

    /// Section assigned to `element` (first section wins, like
    /// [`Model::section_of`]).
    pub fn section_of(&self, element: usize) -> Option<usize> {
        self.section.get(element).copied().flatten()
    }

    /// Material index assigned to `element`.
    pub fn material_of(&self, element: usize) -> Option<usize> {
        self.material.get(element).copied().flatten()
    }

    /// Resolved section of `element`.
    pub fn section<'a>(&self, model: &'a Model, element: usize) -> Option<&'a Section> {
        self.section_of(element)
            .and_then(|index| model.sections.get(index))
    }

    /// Resolved material of `element`.
    pub fn material<'a>(&self, model: &'a Model, element: usize) -> Option<&'a Material> {
        self.material_of(element)
            .and_then(|index| model.materials.get(index))
    }

    /// `*NODAL THICKNESS` of `node` (`None` when absent).
    pub fn nodal_thickness_of(&self, node: usize) -> Option<[f64; 2]> {
        self.nodal_thickness.get(node).copied().flatten()
    }

    /// Same result as [`Model::is_three_dimensional`], precomputed.
    pub fn is_three_dimensional(&self) -> bool {
        self.three_dimensional
    }

    /// True when any element is axisymmetric (`iaxial = 180`).
    pub fn has_axisymmetric(&self) -> bool {
        self.axisymmetric
    }

    /// True when any element is a 1-D/2-D element expanded for FRD output.
    pub fn has_expandable_1d2d(&self) -> bool {
        self.expandable_1d2d
    }

    /// True when the model has shell or beam elements for the FRD default.
    pub fn has_beamshell(&self) -> bool {
        self.beamshell
    }

    /// True when any element uses a composite shell section.
    pub fn has_composite_shell(&self) -> bool {
        self.composite_shell
    }
}

impl Model {
    pub fn new() -> Self {
        Self::default()
    }

    /// Build the precomputed lookup tables for repeated queries.
    pub fn index(&self) -> ModelIndex {
        ModelIndex::build(self)
    }

    pub fn add_node(&mut self, id: i32, x: [f64; 3]) -> Result<usize, ModelError> {
        if self.node_map.contains_key(&id) {
            return Err(ModelError::DuplicateNode(id));
        }
        let idx = self.nodes.len();
        self.nodes.push(Node::new(id, x));
        self.node_map.insert(id, idx);
        Ok(idx)
    }

    pub fn node_index(&self, id: i32) -> Result<usize, ModelError> {
        self.node_map
            .get(&id)
            .copied()
            .ok_or(ModelError::UnknownNode(id))
    }

    pub fn element_index(&self, id: i32) -> Result<usize, ModelError> {
        self.element_map
            .get(&id)
            .copied()
            .ok_or(ModelError::UnknownElement(id))
    }

    pub fn add_element(
        &mut self,
        id: i32,
        etype: ElementType,
        nodes: Vec<usize>,
    ) -> Result<usize, ModelError> {
        if self.element_map.contains_key(&id) {
            return Err(ModelError::DuplicateElement(id));
        }
        let expected = etype.nodes();
        if expected != 0 && expected != nodes.len() {
            return Err(ModelError::NodeCount {
                element: id,
                etype,
                given: nodes.len(),
            });
        }
        let idx = self.elements.len();
        self.elements.push(Element {
            id,
            etype,
            nodes,
            elset: None,
        });
        self.element_map.insert(id, idx);
        Ok(idx)
    }

    /// Look up a node set; names are matched case insensitively.
    pub fn node_set(&self, name: &str) -> Option<&Vec<usize>> {
        self.node_sets.get(&name.to_ascii_uppercase())
    }

    /// Look up an element set; names are matched case insensitively.
    pub fn element_set(&self, name: &str) -> Option<&Vec<usize>> {
        self.element_sets.get(&name.to_ascii_uppercase())
    }

    pub fn material(&self, name: &str) -> Option<&Material> {
        let u = name.to_ascii_uppercase();
        self.materials
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(&u))
    }

    pub fn orientation(&self, name: &str) -> Option<&Orientation> {
        self.orientations
            .iter()
            .find(|o| o.name.eq_ignore_ascii_case(name))
    }

    /// Section assigned to an element (first match wins).
    pub fn section_of(&self, element: usize) -> Option<usize> {
        self.sections
            .iter()
            .position(|s| s.elements().contains(&element))
    }

    /// Material index assigned to an element.
    pub fn material_of(&self, element: usize) -> Option<usize> {
        self.section_of(element)
            .map(|s| self.sections[s].material())
    }

    /// Expansion record of an element, if it was produced by `ccx-expand`.
    pub fn expansion_origin(&self, element: usize) -> Option<&ExpansionOrigin> {
        self.expansion_origins.get(&element)
    }

    /// Source family of an expanded element, if known.
    pub fn expansion_provenance(&self, element: usize) -> Option<ExpansionProvenance> {
        self.expansion_origin(element)
            .map(|origin| origin.provenance)
    }

    /// Record the origin of an expanded element (`ccx-expand` hook).
    pub fn set_expansion_origin(&mut self, element: usize, origin: ExpansionOrigin) {
        self.expansion_origins.insert(element, origin);
    }

    /// True when the model lives in three dimensions (used to decide whether
    /// a `*NODE PRINT` writes 3 or 2 components).
    ///
    /// `T3D2` is a three dimensional truss even though its family is
    /// [`ElementFamily::Truss`]; `T2D2` stays two dimensional.  CalculiX
    /// prints the three stress/displacement components for `test/truss.inp`
    /// (a `T3D2` deck), which is why the two truss types must be told apart.
    pub fn is_three_dimensional(&self) -> bool {
        self.elements.iter().any(|e| match e.etype.family() {
            ElementFamily::Solid3D
            | ElementFamily::Shell
            | ElementFamily::Beam
            | ElementFamily::Membrane
            | ElementFamily::Fluid => true,
            ElementFamily::Truss => {
                matches!(e.etype, ElementType::T3D2 | ElementType::T3D3)
            }
            ElementFamily::PlaneStress
            | ElementFamily::PlaneStrain
            | ElementFamily::Axisymmetric
            | ElementFamily::Point => false,
        })
    }

    /// Amplitude by name (case insensitive).
    pub fn amplitude(&self, name: &str) -> Option<&Amplitude> {
        self.amplitudes
            .iter()
            .find(|a| a.name.eq_ignore_ascii_case(name.trim()))
    }

    /// `*NODAL THICKNESS` of one node; `None` when no card covers it.
    pub fn nodal_thickness_of(&self, node: usize) -> Option<[f64; 2]> {
        self.nodal_thickness
            .iter()
            .find(|(n, _)| *n == node)
            .map(|(_, t)| *t)
    }

    /// Surface interaction by name (case insensitive).
    pub fn interaction(&self, name: &str) -> Option<&SurfaceInteraction> {
        self.interactions
            .iter()
            .find(|i| i.name.eq_ignore_ascii_case(name.trim()))
    }

    /// Contact pairs whose slave or master surface is `surface`.
    pub fn contact_pairs_for(&self, surface: &str) -> Vec<&ContactPair> {
        self.contact_pairs
            .iter()
            .filter(|p| {
                p.slave_surface.eq_ignore_ascii_case(surface)
                    || p.master_surface.eq_ignore_ascii_case(surface)
            })
            .collect()
    }

    /// Validate basic consistency; used by the CLI and tests.
    pub fn validate(&self) -> Result<(), ModelError> {
        if self.nodes.is_empty() || self.elements.is_empty() {
            return Err(ModelError::Empty);
        }
        for (i, e) in self.elements.iter().enumerate() {
            // `ElementType::nodes` knows the fluid and structural types the
            // port consumes.  For the remaining (valid) CalculiX types
            // (`C3D8T`, user elements, ...) the parser keeps the connectivity
            // it read, so no count can be checked here.
            if !matches!(e.etype, ElementType::Unsupported(_)) && e.nodes.len() != e.etype.nodes() {
                return Err(ModelError::NodeCount {
                    element: e.id,
                    etype: e.etype.clone(),
                    given: e.nodes.len(),
                });
            }
            for &n in &e.nodes {
                if n != MISSING_NODE && n >= self.nodes.len() {
                    return Err(ModelError::UnknownNode(i as i32));
                }
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Results (produced by ccx-solver, consumed by ccx-io)
// ---------------------------------------------------------------------------

/// Nodal results of one solved increment. Values are indexed by node index.
/// Components beyond the model dimension stay zero.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NodalResults {
    pub displacements: Vec<[f64; 3]>,
    pub reactions: Vec<[f64; 3]>,
    /// Nodal velocities (dynamic steps; FRD `VELO` block / `*NODE FILE, V`).
    /// Zero for static steps.
    pub velocities: Vec<[f64; 3]>,
    /// Nodal accelerations (dynamic steps; FRD `ACCE` block / `*NODE FILE,
    /// A`).  Zero for static steps.
    pub accelerations: Vec<[f64; 3]>,
    /// Nodal temperatures (heat transfer only; zero for the mechanical MVP).
    pub temperatures: Vec<f64>,
}

/// Results at one integration point of an element.
///
/// Strain and stress use the CalculiX 6-component order
/// `[xx, yy, zz, xy, xz, yz]` with **engineering** shear strains.
#[derive(Debug, Clone, PartialEq)]
pub struct IntegrationPointResult {
    /// Global coordinates of the integration point.
    pub point: [f64; 3],
    pub strain: [f64; 6],
    pub stress: [f64; 6],
    /// Internal energy density at the point (unused by the MVP writers).
    pub energy: f64,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct ElementResult {
    /// 0-based element index.
    pub element: usize,
    pub integration_points: Vec<IntegrationPointResult>,
}

/// Result of one converged increment of one step.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepResult {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number (always 1 for the linear MVP).
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// Load factor applied to the step loads (1.0 for the linear MVP).
    pub load_factor: f64,
    pub nodal: NodalResults,
    pub elements: Vec<ElementResult>,
    /// Total external force vector (used by `*NODE PRINT, TOTALS=YES`).
    pub total_force: [f64; 3],
}

// ---------------------------------------------------------------------------
// Small helpers used by several crates
// ---------------------------------------------------------------------------

/// Determinant of a 3x3 matrix given row-major.
pub fn det3(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Inverse of a 3x3 matrix given row-major; `None` when singular.
pub fn inv3(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let d = det3(m);
    if d.abs() < 1e-300 {
        return None;
    }
    let inv = 1.0 / d;
    Some([
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv,
        ],
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_types_round_trip_through_their_names() {
        for name in [
            "CAX3", "CAX4", "CAX4R", "CAX6", "CAX8", "CAX8R", "M3D3", "M3D4", "M3D4R", "M3D6",
            "M3D8", "M3D8R", "M2D3", "M2D4", "T3D3", "GAPUNI", "D", "F3D4", "F3D6", "F3D8",
            "F3D8R", "DCOUP3D",
        ] {
            let etype = ElementType::parse(name);
            assert_eq!(etype.name(), name);
            assert_ne!(etype, ElementType::Unsupported(name.to_string()));
        }
    }

    #[test]
    fn new_families_are_classified() {
        assert_eq!(ElementType::CAX4.family(), ElementFamily::Axisymmetric);
        assert_eq!(ElementType::M3D8R.family(), ElementFamily::Membrane);
        assert_eq!(ElementType::T3D3.family(), ElementFamily::Truss);
        assert_eq!(ElementType::GAPUNI.family(), ElementFamily::Point);
        assert!(ElementFamily::Axisymmetric.is_continuum());
        assert!(!ElementFamily::Membrane.is_continuum());
        assert_eq!(ElementType::CAX4.nodes(), 4);
        assert_eq!(ElementType::T3D3.nodes(), 3);
        assert_eq!(ElementType::GAPUNI.nodes(), 2);
    }

    #[test]
    fn fluid_elements_are_classified() {
        for etype in [
            ElementType::D,
            ElementType::F3D4,
            ElementType::F3D6,
            ElementType::F3D8,
            ElementType::F3D8R,
        ] {
            assert_eq!(etype.family(), ElementFamily::Fluid, "{etype:?}");
            assert!(etype.is_fluid());
            assert!(!etype.family().is_continuum());
        }
        // `DCOUP3D` is a one-node distributing coupling, not a fluid.
        assert_eq!(ElementType::DCOUP3D.family(), ElementFamily::Point);
        assert!(!ElementType::DCOUP3D.is_fluid());
        assert_eq!(ElementType::D.nodes(), 3);
        assert_eq!(ElementType::F3D4.nodes(), 4);
        assert_eq!(ElementType::F3D6.nodes(), 6);
        assert_eq!(ElementType::F3D8.nodes(), 8);
        assert_eq!(ElementType::F3D8R.nodes(), 8);
        assert_eq!(ElementType::DCOUP3D.nodes(), 1);

        // Network and CFD nodes live in three dimensions.
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
        model
            .add_element(1, ElementType::D, vec![MISSING_NODE, 0, 1])
            .unwrap();
        assert!(model.is_three_dimensional());
    }

    #[test]
    fn amplitude_interpolates_and_clamps() {
        let amplitude = Amplitude {
            name: "A1".into(),
            points: vec![(0.0, 0.0), (1.0, 2.0), (2.0, 3.0)],
            ..Default::default()
        };
        assert_eq!(amplitude.value(-1.0), 0.0);
        assert_eq!(amplitude.value(0.5), 1.0);
        assert_eq!(amplitude.value(1.5), 2.5);
        assert_eq!(amplitude.value(10.0), 3.0);
        assert_eq!(Amplitude::default().value(1.0), 0.0);
    }

    #[test]
    fn plastic_table_exposes_curves_per_temperature() {
        let table = PlasticTable {
            yield_stress: vec![(0.0, 100.0)],
            hardening: HardeningKind::Isotropic,
            temperatures: vec![20.0, 300.0],
            curves: vec![vec![(0.0, 100.0)], vec![(0.0, 50.0)]],
        };
        assert_eq!(table.curve_at(20.0), Some(&[(0.0, 100.0)][..]));
        assert_eq!(table.curve_at(300.0), Some(&[(0.0, 50.0)][..]));
        assert_eq!(table.curve_at(100.0), None);
    }

    #[test]
    fn beam_shape_names() {
        let shapes = [
            BeamShape::Rectangular {
                width: 1.0,
                height: 2.0,
            },
            BeamShape::Circular { radius: 1.0 },
            BeamShape::Pipe {
                outer: 1.0,
                inner: 0.5,
            },
            BeamShape::Box {
                width: 1.0,
                height: 2.0,
                t: [0.1; 4],
            },
            BeamShape::General {
                area: 1.0,
                i11: 1.0,
                i12: 0.0,
                i22: 1.0,
                j: 1.0,
            },
        ];
        assert_eq!(
            shapes.iter().map(BeamShape::name).collect::<Vec<_>>(),
            ["RECT", "CIRC", "PIPE", "BOX", "GENERAL"]
        );
    }

    #[test]
    fn procedure_option_defaults_match_calculix() {
        assert_eq!(FrequencyOptions::default().lower, -1.0);
        assert_eq!(FrequencyOptions::default().upper, -1.0);
        assert_eq!(FrequencyOptions::default().nev, None);
        assert_eq!(DynamicOptions::default().alpha, -0.05);
        assert_eq!(BucklingOptions::default().tol, 1.0e-2);
        assert_eq!(BucklingOptions::default().mxiter, 1000);
        assert!(!HeatTransferOptions::default().steady);
    }

    #[test]
    fn validate_accepts_fluid_elements_with_their_own_node_count() {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
        // `*ELEMENT, TYPE=D` with the free entry node 0.
        model
            .add_element(1, ElementType::D, vec![MISSING_NODE, 0, 1])
            .unwrap();
        model.validate().unwrap();
        // A missing index that is not the sentinel is still an error.
        model.elements[0].nodes[1] = 7;
        assert!(matches!(model.validate(), Err(ModelError::UnknownNode(0))));
    }

    #[test]
    fn model_index_matches_section_material_and_flags() {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 0.0, 0.0]).unwrap();
        model.add_node(3, [1.0, 1.0, 0.0]).unwrap();
        model
            .add_element(1, ElementType::S3, vec![0, 1, 2])
            .unwrap();
        model
            .add_element(2, ElementType::S3, vec![0, 1, 2])
            .unwrap();
        model.materials.push(Material {
            name: "A".into(),
            ..Material::default()
        });
        model.materials.push(Material {
            name: "B".into(),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model.sections.push(Section::Shell {
            elements: vec![0, 1],
            material: 1,
            orientation: None,
            thickness: 1.0,
            offset: 0.0,
            nodal_thickness: false,
            layers: vec![
                ShellLayer {
                    thickness: 0.5,
                    material: 0,
                    orientation: None,
                },
                ShellLayer {
                    thickness: 0.5,
                    material: 1,
                    orientation: None,
                },
            ],
        });
        model.nodal_thickness.push((1, [0.25, 0.5]));
        let index = model.index();
        assert_eq!(index.section_of(0), Some(0));
        assert_eq!(index.section_of(1), Some(1));
        assert_eq!(index.material_of(0), Some(0));
        assert_eq!(index.material_of(1), Some(1));
        assert_eq!(index.material_of(2), None);
        assert_eq!(index.nodal_thickness_of(1), Some([0.25, 0.5]));
        assert!(index.is_three_dimensional());
        assert!(!index.has_axisymmetric());
        assert!(index.has_expandable_1d2d());
        assert!(index.has_beamshell());
        assert!(index.has_composite_shell());
        for element in 0..3 {
            assert_eq!(index.section_of(element), model.section_of(element));
            assert_eq!(index.material_of(element), model.material_of(element));
        }
    }

    #[test]
    fn expansion_origin_side_table_is_additive() {
        let mut model = Model::new();
        assert!(model.expansion_origin(0).is_none());
        model.set_expansion_origin(
            0,
            ExpansionOrigin {
                provenance: ExpansionProvenance::Membrane,
                source_element: 7,
                thickness: 0.01,
                normal: Some([0.0, 1.0, 0.0]),
                offset: 0.5,
            },
        );
        let origin = model.expansion_origin(0).expect("origin");
        assert_eq!(origin.provenance, ExpansionProvenance::Membrane);
        assert_eq!(origin.source_element, 7);
        assert_eq!(
            model.expansion_provenance(0),
            Some(ExpansionProvenance::Membrane)
        );
        assert_eq!(model.expansion_provenance(1), None);
        for (name, expected) in [
            ("beam", ExpansionProvenance::Beam),
            ("shell", ExpansionProvenance::Shell),
            ("truss", ExpansionProvenance::Truss),
            ("plane", ExpansionProvenance::Plane),
            ("membrane", ExpansionProvenance::Membrane),
        ] {
            assert_eq!(ExpansionProvenance::parse(name), Some(expected));
            assert_eq!(expected.as_str(), name);
        }
        assert_eq!(ExpansionProvenance::parse("brick"), None);
        assert_eq!(
            ExpansionOrigin::new(ExpansionProvenance::Truss, 2, 0.5).thickness,
            0.5
        );
    }

    #[test]
    fn contact_damping_and_static_schedule_defaults() {
        let damping = ContactDamping {
            normal: 2.0,
            tangent_fraction: 0.25,
        };
        assert_eq!(damping.tangential(), 0.5);
        let schedule = StaticSchedule::default();
        assert_eq!(schedule.initial, 1.0);
        assert_eq!(schedule.period, 1.0);
        assert_eq!(schedule.min_increment, 1.0e-6);
        assert_eq!(schedule.max_increment, 1.0e30);
        assert!(!schedule.direct);
    }

    #[test]
    fn elastic_type_parsing_matches_elastics_f() {
        assert_eq!(ElasticType::parse("ISO"), ElasticType::Isotropic);
        assert_eq!(ElasticType::parse("ORTHO"), ElasticType::Orthotropic);
        assert_eq!(ElasticType::parse("ORTHOTROPIC"), ElasticType::Orthotropic);
        assert_eq!(ElasticType::parse("ANISO"), ElasticType::Anisotropic);
        assert_eq!(ElasticType::parse("ANISOTROPIC"), ElasticType::Anisotropic);
        assert_eq!(
            ElasticType::parse("ENGINEERING CONSTANTS"),
            ElasticType::EngineeringConstants
        );
    }

    #[test]
    fn heat_labels_parse_the_calculix_spellings() {
        assert_eq!(
            HeatLabel::parse("S3"),
            Some(HeatLabel::Face {
                letter: 'S',
                number: 3
            })
        );
        assert_eq!(
            HeatLabel::parse("F2FC"),
            None,
            "the suffix is handled by the parser, not the label"
        );
        assert_eq!(HeatLabel::parse("BF"), Some(HeatLabel::Body));
        assert_eq!(HeatLabel::parse("S"), Some(HeatLabel::All));
        assert_eq!(HeatLabel::parse("X1"), None);
    }

    #[test]
    fn damage_initiation_exposes_typed_parameters() {
        let rice = DamageInitiation {
            criterion: DamageCriterion::RiceTracey,
            limit: 0.8,
            constants: vec![1.5],
            ..Default::default()
        };
        assert_eq!(rice.rice_tracey(), Some((1.5, 0.8)));
        assert!(rice.johnson_cook().is_none());

        let jc = DamageInitiation {
            criterion: DamageCriterion::JohnsonCook,
            limit: 0.045,
            constants: vec![1.0, 2.0, 3.0, 4.0, 5.0, 1000.0, 500.0, 1.0e-2],
            ..Default::default()
        };
        let params = jc.johnson_cook().unwrap();
        assert_eq!(params.d1, 1.0);
        assert_eq!(params.d5, 5.0);
        assert_eq!(params.melt_temperature, 1000.0);
        assert_eq!(params.transition_temperature, 500.0);
        assert_eq!(params.reference_strain_rate, 1.0e-2);
        assert_eq!(params.limit, 0.045);
        assert!(jc.rice_tracey().is_none());
    }

    #[test]
    fn gap_and_visco_defaults_match_the_fortran_readers() {
        let entry = GapEntry::default();
        assert_eq!(entry.spring_constant, 1.0e12);
        assert_eq!(entry.infinite_clearance_force, 1.0e-3);
        let visco = ViscoOptions::default();
        assert_eq!(visco.dt, None);
        assert_eq!(visco.period, 0.0);
        assert!(!visco.direct);
        let coupled = CoupledOptions::default();
        assert_eq!(coupled.alpha, -0.05);
        assert!(!coupled.compressible);
        assert!(!coupled.time_reset);
    }
}
