//! Mapping of CalculiX [`FaceLabel`]s to local element vertex indices.
//!
//! `*RADIATE` addresses a face of an element with the numbering of
//! `doc/CalculiX.tex` ("*RADIATE") and `../src/radmatrix.f` (`ifaceq`,
//! `ifacet`, `ifacew`).  The tables below reproduce those arrays: for
//! quadratic elements only the corner vertices are returned, because the
//! view factor geometry only needs the polygon vertices (the midside nodes lie
//! on the straight edges of the face triangle mesh used by `geomview.f`).
//!
//! | family | label | local vertices |
//! |---|---|---|
//! | hexahedron `C3D8/8R/8I/20/20R` | `S1..S6` | `ifaceq` corners |
//! | tetrahedron `C3D4/10` | `S1..S4` | `ifacet` corners |
//! | wedge `C3D6/15` | `S1..S5` | `ifacew` corners |
//! | plane `CPS*/CPE*/CAX*` | `S1..S4` or `P1..P4` | edge `1-2`, `2-3`, ... |
//! | shell `S3/S4/S6/S8` | `SNEG/SPOS` (or `S1/S2`) | all vertices |
//! | shell | `S3..S6` / `P1..P4` | edge `1-2`, `2-3`, ... |

use ccx_model::{ElementFamily, ElementType, FaceLabel};

const HEX_FACES: [[usize; 4]; 6] = [
    [3, 2, 1, 0], // face 1: 4-3-2-1
    [4, 5, 6, 7], // face 2: 5-6-7-8
    [0, 1, 5, 4], // face 3: 1-2-6-5
    [1, 2, 6, 5], // face 4: 2-3-7-6
    [2, 3, 7, 6], // face 5: 3-4-8-7
    [3, 0, 4, 7], // face 6: 4-1-5-8
];

const TET_FACES: [[usize; 3]; 4] = [
    [0, 2, 1], // face 1: 1-3-2
    [0, 1, 3], // face 2: 1-2-4
    [1, 2, 3], // face 3: 2-3-4
    [0, 3, 2], // face 4: 1-4-3
];

const WEDGE_FACES: [&[usize]; 5] = [
    &[0, 2, 1],    // face 1: 1-3-2
    &[3, 4, 5],    // face 2: 4-5-6
    &[0, 1, 4, 3], // face 3: 1-2-5-4
    &[1, 2, 5, 4], // face 4: 2-3-6-5
    &[3, 5, 2, 0], // face 5: 4-6-3-1
];

/// Returns the local (0-based) vertex indices of `face` on `element`.
///
/// Returns `None` when the label does not exist for that element family
/// (e.g. `S7` on a hexahedron, or any face of a beam/truss).
pub fn face_vertices(element: &ElementType, face: FaceLabel) -> Option<Vec<usize>> {
    let family = element.family();
    match (element, family) {
        (ElementType::C3D4 | ElementType::C3D10, ElementFamily::Solid3D) => match face {
            FaceLabel::S(n) if (1..=4).contains(&n) => Some(TET_FACES[n as usize - 1].to_vec()),
            _ => None,
        },
        (ElementType::C3D6 | ElementType::C3D15, ElementFamily::Solid3D) => match face {
            FaceLabel::S(n) if (1..=5).contains(&n) => Some(WEDGE_FACES[n as usize - 1].to_vec()),
            _ => None,
        },
        (
            ElementType::C3D8
            | ElementType::C3D8R
            | ElementType::C3D8I
            | ElementType::C3D20
            | ElementType::C3D20R,
            ElementFamily::Solid3D,
        ) => match face {
            FaceLabel::S(n) if (1..=6).contains(&n) => Some(HEX_FACES[n as usize - 1].to_vec()),
            _ => None,
        },
        (
            ElementType::S3
            | ElementType::S4
            | ElementType::S4R
            | ElementType::S6
            | ElementType::S8
            | ElementType::S8R,
            ElementFamily::Shell,
        ) => shell_face(element, face),
        (
            ElementType::CPS3
            | ElementType::CPS4
            | ElementType::CPS4R
            | ElementType::CPS6
            | ElementType::CPS8
            | ElementType::CPS8R
            | ElementType::CPE3
            | ElementType::CPE4
            | ElementType::CPE4R
            | ElementType::CPE6
            | ElementType::CPE8
            | ElementType::CPE8R
            | ElementType::CAX3
            | ElementType::CAX4
            | ElementType::CAX4R
            | ElementType::CAX6
            | ElementType::CAX8
            | ElementType::CAX8R,
            _,
        ) => plane_face(element, face),
        _ => None,
    }
}

/// Edge table of a triangle and a quadrilateral (local 0-based vertices).
fn edge(element: &ElementType, label: u8) -> Option<Vec<usize>> {
    let triangular = element.nodes() == 3;
    match label {
        1 => Some(vec![0, 1]),
        2 => Some(vec![1, 2]),
        3 if triangular => Some(vec![2, 0]),
        3 => Some(vec![2, 3]),
        4 if !triangular => Some(vec![3, 0]),
        _ => None,
    }
}

fn plane_face(element: &ElementType, face: FaceLabel) -> Option<Vec<usize>> {
    match face {
        // On plane elements the CalculiX face numbers 1..4 are the element
        // edges (doc/CalculiX.tex, "*RADIATE").
        FaceLabel::S(n) | FaceLabel::P(n) => edge(element, n),
        FaceLabel::ShellFace(_) => None,
    }
}

fn shell_face(element: &ElementType, face: FaceLabel) -> Option<Vec<usize>> {
    match face {
        // NEG/POS (and their legacy 1/2 aliases) are the whole shell surface.
        FaceLabel::ShellFace(_) => Some((0..element.nodes()).collect()),
        FaceLabel::S(1) | FaceLabel::S(2) => Some((0..element.nodes()).collect()),
        // Faces 3.. are the edges.
        FaceLabel::S(n) => edge(element, n.saturating_sub(2)),
        FaceLabel::P(n) => edge(element, n),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hex_faces_match_radmatrix_table() {
        let hex = ElementType::C3D8;
        assert_eq!(face_vertices(&hex, FaceLabel::S(1)), Some(vec![3, 2, 1, 0]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(2)), Some(vec![4, 5, 6, 7]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(3)), Some(vec![0, 1, 5, 4]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(4)), Some(vec![1, 2, 6, 5]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(5)), Some(vec![2, 3, 7, 6]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(6)), Some(vec![3, 0, 4, 7]));
        assert_eq!(face_vertices(&hex, FaceLabel::S(7)), None);
    }

    #[test]
    fn tet_faces_match_radmatrix_table() {
        let tet = ElementType::C3D4;
        assert_eq!(face_vertices(&tet, FaceLabel::S(1)), Some(vec![0, 2, 1]));
        assert_eq!(face_vertices(&tet, FaceLabel::S(2)), Some(vec![0, 1, 3]));
        assert_eq!(face_vertices(&tet, FaceLabel::S(3)), Some(vec![1, 2, 3]));
        assert_eq!(face_vertices(&tet, FaceLabel::S(4)), Some(vec![0, 3, 2]));
    }

    #[test]
    fn wedge_faces_match_radmatrix_table() {
        let wedge = ElementType::C3D15;
        assert_eq!(face_vertices(&wedge, FaceLabel::S(1)), Some(vec![0, 2, 1]));
        assert_eq!(face_vertices(&wedge, FaceLabel::S(2)), Some(vec![3, 4, 5]));
        assert_eq!(
            face_vertices(&wedge, FaceLabel::S(3)),
            Some(vec![0, 1, 4, 3])
        );
        assert_eq!(
            face_vertices(&wedge, FaceLabel::S(4)),
            Some(vec![1, 2, 5, 4])
        );
        assert_eq!(
            face_vertices(&wedge, FaceLabel::S(5)),
            Some(vec![3, 5, 2, 0])
        );
    }

    #[test]
    fn plane_and_shell_labels() {
        let quad = ElementType::CPS4;
        assert_eq!(face_vertices(&quad, FaceLabel::P(1)), Some(vec![0, 1]));
        assert_eq!(face_vertices(&quad, FaceLabel::S(4)), Some(vec![3, 0]));
        let shell = ElementType::S4;
        assert_eq!(
            face_vertices(&shell, FaceLabel::ShellFace(-1)),
            Some(vec![0, 1, 2, 3])
        );
        assert_eq!(face_vertices(&shell, FaceLabel::S(3)), Some(vec![0, 1]));
        let beam = ElementType::B31;
        assert_eq!(face_vertices(&beam, FaceLabel::S(1)), None);
    }
}
