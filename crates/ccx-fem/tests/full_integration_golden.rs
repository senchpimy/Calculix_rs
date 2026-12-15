//! Bit-for-bit regression guard for the fully integrated element families.
//!
//! The hourglass work must not change any non-reduced formulation.  These
//! hashes are FNV-1a over the little-endian `f64` bit patterns of the
//! assembled stiffness and mass matrices.  They were captured from the tree
//! before the reduced-integration stabilisation was added.
//!
//! `C3D20R` is included although it is a reduced family: CalculiX does not
//! stabilise it (`e_c3d.f` only calls `hgstiffness` for `C3D8R`), so its
//! matrix must remain unchanged.

mod common;

use ccx_fem::{element_mass, element_stiffness};
use ccx_model::ElementType;
use common::*;

fn fnv(bytes: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100_0000_01b3);
    }
    h
}

fn hash(k: &[f64]) -> u64 {
    let mut bytes = Vec::with_capacity(k.len() * 8);
    for v in k {
        bytes.extend_from_slice(&v.to_bits().to_le_bytes());
    }
    fnv(&bytes)
}

#[test]
fn full_integration_matrices_are_bit_identical() {
    let mat = material();
    let cases = [
        (
            "C3D4",
            ElementType::C3D4,
            tet4_unit(),
            0x02320fc63329ec46,
            0x30f692fc6bc8d725,
        ),
        (
            "C3D6",
            ElementType::C3D6,
            wedge6_unit(),
            0xbea7c8b53148fbed,
            0xa81d19c9e1c866a2,
        ),
        (
            "C3D8",
            ElementType::C3D8,
            hex8_cube(),
            0xe6fd00c4af27409e,
            0x920b88891900ea63,
        ),
        (
            "C3D8I",
            ElementType::C3D8I,
            hex8_cube(),
            0x9911349f395df4c9,
            0x920b88891900ea63,
        ),
        (
            "C3D10",
            ElementType::C3D10,
            tet10_unit(),
            0x09e407bdffcfcf40,
            0x91770ed5e0397888,
        ),
        (
            "C3D15",
            ElementType::C3D15,
            wedge15_unit(),
            0x65ac4eddddcc5926,
            0xaced3d97742c21df,
        ),
        (
            "C3D20",
            ElementType::C3D20,
            hex20_cube(),
            0x2561ce152da110da,
            0x8ed66cc5541af093,
        ),
        (
            "C3D20R",
            ElementType::C3D20R,
            hex20_cube(),
            0xbb9c25d6e093cb19,
            0x8ed66cc5541af093,
        ),
        (
            "CPS3",
            ElementType::CPS3,
            tri3_unit(),
            0x1d3a893c82c55fc1,
            0x0a2ebf4c7c303409,
        ),
        (
            "CPE3",
            ElementType::CPE3,
            tri3_unit(),
            0xde80b7e02dab29f9,
            0x0a2ebf4c7c303409,
        ),
        (
            "CPS4",
            ElementType::CPS4,
            quad4_unit(),
            0xeb1910d36adf95fe,
            0xb6f2f36a48ea76f1,
        ),
        (
            "CPE4",
            ElementType::CPE4,
            quad4_unit(),
            0x54126e00b944f03d,
            0xb6f2f36a48ea76f1,
        ),
        (
            "CPS6",
            ElementType::CPS6,
            tri6_unit(),
            0x744196fbd3e5570b,
            0x077465014c1a84e1,
        ),
        (
            "CPE6",
            ElementType::CPE6,
            tri6_unit(),
            0xffa345993e3cd8c0,
            0x077465014c1a84e1,
        ),
        (
            "CPS8",
            ElementType::CPS8,
            quad8_unit(),
            0x982b5c6b3e995130,
            0xc9cb5fd9af28f675,
        ),
        (
            "CPE8",
            ElementType::CPE8,
            quad8_unit(),
            0xa7a68401fcb9cb99,
            0xc9cb5fd9af28f675,
        ),
    ];
    for (name, etype, coords, k_hash, m_hash) in cases {
        let ctx = make_ctx(etype, &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        let m = element_mass(&ctx).unwrap();
        assert_eq!(hash(&k), k_hash, "{name}: stiffness changed");
        assert_eq!(hash(&m), m_hash, "{name}: mass changed");
    }
}
