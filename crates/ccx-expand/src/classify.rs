//! Element classification for the 1-D/2-D to 3-D expansion.
//!
//! The mapping of source families to expanded `C3D*` types reproduces the
//! `lakon` rewrites of `../src/gen3delem.f` and the `nope`/`nedge`/`ishift`
//! tables of `../src/gen3dfrom1d.f`/`../src/gen3dfrom2d.f`.

use ccx_model::{ElementFamily, ElementType};

/// Shape family of the source element (also the `ExpansionKind` tag).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExpansionKind {
    Beam,
    Shell,
    Truss,
    Plane,
    Membrane,
}

impl ExpansionKind {
    /// True for the 1-D families (beams and trusses).
    pub fn is_beam(self) -> bool {
        matches!(self, ExpansionKind::Beam | ExpansionKind::Truss)
    }
}

/// Knot dimension determined from the dependent-node covariance
/// (`knotmpc.f`/`fillknotmpc.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KnotDimension {
    /// Knot nodes lie on a line (`idim = 1`, also used for a 3-D cloud).
    Line,
    /// Knot nodes lie in a plane (`idim = 2`).
    Plane,
    /// No rotational node (`rig(i) = -1`; plane-only knot).
    Point,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct ElementClass {
    pub kind: ExpansionKind,
    /// Expanded element type name (CalculiX connectivity order).
    pub expanded_type: &'static str,
    /// Number of corner nodes per face (3 for triangles, 4 for quads,
    /// 2 or 3 for beams).
    pub nedge: usize,
    /// Number of nodes of the expanded element (6/8/15/20).
    pub nodes: usize,
    pub quadratic: bool,
    pub composite: bool,
    pub layers: usize,
}

pub(crate) fn classify(etype: &ElementType) -> Option<ElementClass> {
    use ElementType::*;
    let family = etype.family();
    let kind = match family {
        ElementFamily::Beam => ExpansionKind::Beam,
        ElementFamily::Shell => ExpansionKind::Shell,
        ElementFamily::Truss => ExpansionKind::Truss,
        ElementFamily::Membrane => ExpansionKind::Membrane,
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain | ElementFamily::Axisymmetric => {
            ExpansionKind::Plane
        }
        _ => return None,
    };
    let (expanded_type, nedge, nodes, quadratic) = match *etype {
        CPS3 | CPE3 | CAX3 | S3 | M3D3 | M2D3 => ("C3D6", 3, 6, false),
        CPS4 | CPE4 | CAX4 | M3D4 | M2D4 => ("C3D8", 4, 8, false),
        CPS4R | CPE4R | CAX4R | S4R | M3D4R => ("C3D8R", 4, 8, false),
        S4 => ("C3D8I", 4, 8, false),
        CPS6 | CPE6 | CAX6 | S6 | M3D6 => ("C3D15", 3, 15, true),
        CPS8 | CPE8 | CAX8 | S8 | M3D8 => ("C3D20", 4, 20, true),
        CPS8R | CPE8R | CAX8R | S8R | M3D8R => ("C3D20R", 4, 20, true),
        B21 | B31 | T2D2 | T3D2 => ("C3D8I", 2, 8, false),
        B31R => ("C3D8R", 2, 8, false),
        B22 | B32 | T3D3 => ("C3D20", 3, 20, true),
        B32R => ("C3D20R", 3, 20, true),
        _ => return None,
    };
    Some(ElementClass {
        kind,
        expanded_type,
        nedge,
        nodes,
        quadratic,
        composite: false,
        layers: 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expansion_kinds_and_target_types() {
        let cases = [
            (ElementType::CPS4, ExpansionKind::Plane, "C3D8"),
            (ElementType::CPE4R, ExpansionKind::Plane, "C3D8R"),
            (ElementType::CAX8, ExpansionKind::Plane, "C3D20"),
            (ElementType::S4, ExpansionKind::Shell, "C3D8I"),
            (ElementType::S8R, ExpansionKind::Shell, "C3D20R"),
            (ElementType::M3D3, ExpansionKind::Membrane, "C3D6"),
            (ElementType::B31, ExpansionKind::Beam, "C3D8I"),
            (ElementType::B32R, ExpansionKind::Beam, "C3D20R"),
            (ElementType::T3D2, ExpansionKind::Truss, "C3D8I"),
            (ElementType::T3D3, ExpansionKind::Truss, "C3D20"),
        ];
        for (etype, kind, expanded) in cases {
            let class = classify(&etype).unwrap_or_else(|| panic!("{etype:?}"));
            assert_eq!(class.kind, kind, "{etype:?}");
            assert_eq!(class.expanded_type, expanded, "{etype:?}");
        }
        assert!(classify(&ElementType::C3D8).is_none());
        assert!(classify(&ElementType::SPRING2).is_none());
    }
}
