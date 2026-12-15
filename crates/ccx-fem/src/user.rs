//! Embedded CalculiX user elements `US3` and `U1`.
//!
//! This module implements the two built-in user elements of the CalculiX tree,
//! transcribed from the Fortran sources rather than from the user manual:
//!
//! * `US3`, a three-node flat shell, from `../src/e_c3d_us3.f`,
//!   `../src/us3_sub.f` and `../src/resultsmech_us3.f`;
//! * `U1`, a two-node Timoshenko beam, from `../src/e_c3d_u1.f` and
//!   `../src/resultsmech_u1.f`.
//!
//! The `*USER ELEMENT` card only stores `TYPE`, `NODES`, `INTEGRATION POINTS`
//! and `MAXDOF`; the element constants come from `*USER SECTION` (`US3`) or
//! `*BEAM SECTION, SECTION=GENERAL` (`U1`).  Both elements use the standard
//! CalculiX local ordering: node-major and, within a node, the six dofs
//! `[u, v, w, rx, ry, rz]`.
//!
//! # `US3` contract
//!
//! * `MAXDOF=6`, `NODES=3`, `INTEGRATION POINTS=3`; local matrix size 18x18.
//! * `*USER SECTION, CONSTANTS=` stores the shell thickness as its first
//!   value (`prop(index+1)` in `e_c3d_us3.f`).  [`us3_thickness`] extracts it;
//!   when the caller has no constants it falls back to
//!   [`ElementContext::thickness`].
//! * Isotropic elasticity only.  The shell is plane stress through the
//!   thickness; the membrane is the ANDES formulation and the bending part
//!   is CS-DSG, both in the element frame `us3_csys`.
//! * Three thickness integration points (`gpthick`), exact from the source:
//!   natural coordinates `(+1, 0, -1)` and weights `(2/6, 8/6, 2/6)`.
//! * [`us3_pressure_vector`] is the source pressure load: `A*t/3` on the
//!   local `w` dof of each corner.  The source does **not** rotate this
//!   vector with `tmg`; the returned vector therefore follows the source
//!   convention (local `w`).  On a shell lying in the global xy plane this
//!   is the global z component.
//! * [`us3_results`] returns the source's local `[xx, yy, zz, xy, xz, yz]`
//!   strain/stress arrays at the three thickness points.  As in
//!   `resultsmech_us3.f`, the values are *not* rotated to global axes.
//!
//! # `U1` contract
//!
//! * `MAXDOF=6`, `NODES=2`, `INTEGRATION POINTS=2`; local matrix size 12x12.
//! * The section data are `[A, I11, I12, I22, k, e2(3), offset1, offset2]`
//!   in the order of `e_c3d_u1.f`.  [`U1Props`] also accepts the parser
//!   split (`Section::Beam.general_props`, `normal`, `offset`) through
//!   [`U1Props::from_beam_section`].
//! * The source rejects `I12 != 0`, non-zero section offsets, body forces,
//!   buckling, non-isotropic materials, orientations and `ithermal >= 2`.
//!   This module rejects the first three (`I12`, offsets) in
//!   [`U1Props::validate`] and the material/orientation constraints through
//!   the elasticity entry points.
//! * Two integration points at `xi = 0, 1` (the two nodes).
//! * [`u1_results`] returns the source section strains and section forces
//!   `[N, M2, M1, Q1, Q2, T]` in the local beam frame.  The rotation code in
//!   `resultsmech_u1.f` is commented out, so the values stay local.
//!
//! # Additive solver hook
//!
//! The generic [`crate::element_stiffness`] / [`crate::element_mass`] /
//! [`crate::element_results`] entry points recognize
//! `ElementType::Unsupported("US3")`; the only extra datum (`US3` thickness)
//! is already carried by [`ElementContext::thickness`].  `U1` needs the
//! generalized section constants, which are not part of `ElementContext`, so
//! callers use [`user_element_stiffness`], [`user_element_mass`],
//! [`user_element_results`], [`user_element_body_force`] and
//! [`user_element_internal_force`] with the constants slice.  This is
//! intentionally additive: no existing struct or solver call site has to
//! change.

use crate::material;
use crate::{ElementContext, FemError};
use ccx_model::{ElementType, IntegrationPointResult};

type M2 = [[f64; 2]; 2];
type M3 = [[f64; 3]; 3];
type M26 = [[f64; 6]; 2];
type M18 = [[f64; 18]; 18];
type M12 = [[f64; 12]; 12];
type M3x9 = [[f64; 9]; 3];

const US3_DOFS: usize = 18;
const U1_DOFS: usize = 12;
const US3_NAME: &str = "US3";
const U1_NAME: &str = "U1";

/// `true` for the built-in `US3` user element.
#[must_use]
pub fn is_us3(etype: &ElementType) -> bool {
    matches!(etype, ElementType::Unsupported(name) if name.eq_ignore_ascii_case(US3_NAME))
}

/// `true` for the built-in `U1` user element.
#[must_use]
pub fn is_u1(etype: &ElementType) -> bool {
    matches!(etype, ElementType::Unsupported(name) if name.eq_ignore_ascii_case(U1_NAME))
}

/// Thickness of a `US3` shell.
///
/// `*USER SECTION, CONSTANTS=` stores the thickness in `constants[0]`
/// (`prop(index+1)` in `e_c3d_us3.f`).  If the caller has no constants the
/// `fallback` is used; the stiffness/mass routines still validate that the
/// result is finite and positive.
#[must_use]
pub fn us3_thickness(constants: &[f64], fallback: f64) -> f64 {
    constants.first().copied().unwrap_or(fallback)
}

// ---------------------------------------------------------------------------
// Small geometry helpers
// ---------------------------------------------------------------------------

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add_scaled(a: [f64; 3], b: [f64; 3], factor: f64) -> [f64; 3] {
    [
        a[0] - factor * b[0],
        a[1] - factor * b[1],
        a[2] - factor * b[2],
    ]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: [f64; 3]) -> Result<[f64; 3], FemError> {
    let length = norm(a);
    if !length.is_finite() || length <= 1.0e-14 {
        return Err(FemError::Degenerate("zero-length user-element axis".into()));
    }
    Ok([a[0] / length, a[1] / length, a[2] / length])
}

fn mat_vec3(m: &M3, v: [f64; 3]) -> [f64; 3] {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

fn flatten<const N: usize>(m: &[[f64; N]; N]) -> Vec<f64> {
    let mut out = Vec::with_capacity(N * N);
    for row in m {
        out.extend_from_slice(row);
    }
    out
}

/// Block-diagonal transformation for a 6-dof/node element.
///
/// `axes` are the rows of the global-to-local matrix ` tm`.  The Fortran
/// routines repeat that 3x3 block for every translation/rotation triplet.
fn rotation_block(axes: &M3, ndof: usize) -> Vec<f64> {
    let mut t = vec![0.0; ndof * ndof];
    for group in 0..(ndof / 3) {
        for i in 0..3 {
            for j in 0..3 {
                t[(group * 3 + i) * ndof + group * 3 + j] = axes[i][j];
            }
        }
    }
    t
}

/// Apply `T^T K T` to a square matrix.
///
/// The CalculiX element routines build the global matrix as
/// `transpose(tmg) * K_local * tmg`, where `tmg` is the block-diagonal
/// global-to-local matrix.  This is subtly different from `T K T^T` and is
/// the convention used both by `e_c3d_us3.f` and `e_c3d_u1.f`.
fn transform_square(k: &[f64], n: usize, t: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = 0.0;
            for a in 0..n {
                let t_ai = t[a * n + i];
                if t_ai == 0.0 {
                    continue;
                }
                for b in 0..n {
                    sum += t_ai * k[a * n + b] * t[b * n + j];
                }
            }
            out[i * n + j] = sum;
        }
    }
    out
}

fn mat_vec(n: usize, m: &[f64], v: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; n];
    for (i, value) in out.iter_mut().enumerate() {
        *value = (0..n).map(|j| m[i * n + j] * v[j]).sum();
    }
    out
}

fn check_thickness(thickness: f64) -> Result<(), FemError> {
    if thickness.is_finite() && thickness > 0.0 {
        Ok(())
    } else {
        Err(FemError::InvalidThickness { thickness })
    }
}

fn check_density(density: Option<f64>) -> Result<f64, FemError> {
    match density {
        None => Ok(0.0),
        Some(value) if value.is_finite() && value >= 0.0 => Ok(value),
        Some(value) => Err(FemError::InvalidDensity { density: value }),
    }
}

fn check_isotropic(material: &ccx_model::Material) -> Result<(f64, f64), FemError> {
    // `elastic_params` already rejects non-isotropic models and invalid
    // E/nu values, and mirrors `materialdata_me`'s isotropic branch.
    material::elastic_params(material)
}

fn check_vector(value: &[f64], expected: usize) -> Result<(), FemError> {
    if value.len() == expected {
        Ok(())
    } else {
        Err(FemError::DisplacementLength {
            expected,
            got: value.len(),
        })
    }
}

// ---------------------------------------------------------------------------
// US3: local frame and local matrices
// ---------------------------------------------------------------------------

/// `us3_csys` in `../src/us3_sub.f`.
fn us3_axes(coords: &[[f64; 3]]) -> Result<M3, FemError> {
    if coords.len() != 3 {
        return Err(FemError::NodeCount {
            etype: ElementType::Unsupported(US3_NAME.into()),
            expected: 3,
            got: coords.len(),
        });
    }
    let a = sub3(coords[1], coords[0]);
    let b = sub3(coords[2], coords[0]);
    let normal = unit(cross(a, b))?;
    let reference = if normal[0].abs() > 0.999_999_999_536 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let projection = dot(reference, normal);
    let e1 = unit(add_scaled(reference, normal, projection))?;
    let e2 = cross(normal, e1);
    Ok([e1, e2, normal])
}

fn us3_local_coords(coords: &[[f64; 3]], tm: &M3) -> [[f64; 3]; 3] {
    let mut local = [[0.0; 3]; 3];
    for (n, x) in coords.iter().enumerate() {
        local[n] = mat_vec3(tm, *x);
    }
    local
}

/// `us3_ae` (`../src/us3_sub.f`), signed in the local frame.
fn us3_area_local(x: &[[f64; 3]; 3]) -> f64 {
    0.5 * ((x[1][0] - x[0][0]) * (x[2][1] - x[0][1]) - (x[2][0] - x[0][0]) * (-(x[0][1] - x[1][1])))
}

/// Area of a `US3` triangle in the local element frame.
///
/// # Errors
/// Returns [`FemError`] for a wrong node count or a degenerate triangle.
pub fn us3_area(coords: &[[f64; 3]]) -> Result<f64, FemError> {
    let tm = us3_axes(coords)?;
    let x = us3_local_coords(coords, &tm);
    let area = us3_area_local(&x);
    if !area.is_finite() || area <= 0.0 {
        return Err(FemError::Degenerate("US3 non-positive area".into()));
    }
    Ok(area)
}

/// `us3_linel_Qi`: plane-stress membrane and Mindlin shear matrices.
fn us3_linel_qi(e: f64, nu: f64) -> (M3, M2) {
    let q1 = e / (1.0 - nu * nu);
    let qin = [
        [q1, q1 * nu, 0.0],
        [q1 * nu, q1, 0.0],
        [0.0, 0.0, q1 * (1.0 - nu) / 2.0],
    ];
    let shear = e / (2.0 * (1.0 + nu)) * (5.0 / 6.0);
    (qin, [[shear, 0.0], [0.0, shear]])
}

/// `us3_CS`: one cell-smoothing triangle (2x6 blocks and its signed area).
fn us3_cs(x: [f64; 3], y: [f64; 3]) -> (M26, M26, M26, f64) {
    let x21 = x[1] - x[0];
    let x13 = x[0] - x[2];
    let y31 = y[2] - y[0];
    let y12 = y[0] - y[1];
    let x32 = x[2] - x[1];
    let y23 = y[1] - y[2];
    let area = 0.5 * (x21 * y31 - x13 * y12);
    let a1 = 0.5 * y12 * x13;
    let a2 = 0.5 * y31 * x21;
    let a3 = 0.5 * x21 * x13;
    let a4 = 0.5 * y12 * y31;

    let mut b1 = [[0.0; 6]; 2];
    let mut b2 = [[0.0; 6]; 2];
    let mut b3 = [[0.0; 6]; 2];

    b1[0][2] = 0.5 * x32 / area;
    b1[0][3] = -0.5;
    b1[1][2] = 0.5 * y23 / area;
    b1[1][4] = 0.5;

    b2[0][2] = 0.5 * x13 / area;
    b2[0][3] = 0.5 * a1 / area;
    b2[0][4] = 0.5 * a3 / area;
    b2[1][2] = 0.5 * y31 / area;
    b2[1][3] = 0.5 * a4 / area;
    b2[1][4] = 0.5 * a2 / area;

    b3[0][2] = 0.5 * x21 / area;
    b3[0][3] = -0.5 * a2 / area;
    b3[0][4] = -0.5 * a3 / area;
    b3[1][2] = 0.5 * y12 / area;
    b3[1][3] = -0.5 * a4 / area;
    b3[1][4] = -0.5 * a1 / area;

    (b1, b2, b3, area)
}

/// `us3_Bs`: smoothed transverse-shear operator, 2x18.
fn us3_bs(x: &[[f64; 3]; 3]) -> [[f64; 18]; 2] {
    let x1 = x[0][0];
    let x2 = x[1][0];
    let x3 = x[2][0];
    let y1 = x[0][1];
    let y2 = x[1][1];
    let y3 = x[2][1];
    let x31 = x3 - x1;
    let y31 = y3 - y1;
    let y12 = y1 - y2;
    let x21 = x2 - x1;
    let area = 0.5 * (x21 * y31 - x31 * (-y12));
    let x0 = (x1 + x2 + x3) / 3.0;
    let y0 = (y1 + y2 + y3) / 3.0;

    let triangles = [
        ([x0, x1, x2], [y0, y1, y2]),
        ([x0, x2, x3], [y0, y2, y3]),
        ([x0, x3, x1], [y0, y3, y1]),
    ];

    let mut total = [[0.0; 18]; 2];
    let a3 = 1.0 / 3.0;
    for (index, (xt, yt)) in triangles.into_iter().enumerate() {
        let (bs1, bs2, bs3, ai) = us3_cs(xt, yt);
        let mut b = [[0.0; 18]; 2];
        for row in 0..2 {
            for column in 0..6 {
                match index {
                    0 => {
                        b[row][column] = a3 * bs1[row][column] + bs2[row][column];
                        b[row][6 + column] = a3 * bs1[row][column] + bs3[row][column];
                        b[row][12 + column] = a3 * bs1[row][column];
                    }
                    1 => {
                        b[row][column] = a3 * bs1[row][column];
                        b[row][6 + column] = a3 * bs1[row][column] + bs2[row][column];
                        b[row][12 + column] = a3 * bs1[row][column] + bs3[row][column];
                    }
                    _ => {
                        b[row][column] = a3 * bs1[row][column] + bs3[row][column];
                        b[row][6 + column] = a3 * bs1[row][column];
                        b[row][12 + column] = a3 * bs1[row][column] + bs2[row][column];
                    }
                }
            }
        }
        for row in 0..2 {
            for column in 0..18 {
                total[row][column] += b[row][column] * ai;
            }
        }
    }
    for row in &mut total {
        for value in row {
            *value /= area;
        }
    }
    total
}

/// `us3_Bb`: curvature/rotation operator, 3x18.
fn us3_bb(x: &[[f64; 3]; 3]) -> [[f64; 18]; 3] {
    let x1 = x[0][0];
    let x2 = x[1][0];
    let x3 = x[2][0];
    let y1 = x[0][1];
    let y2 = x[1][1];
    let y3 = x[2][1];
    let x21 = x2 - x1;
    let x31 = x3 - x1;
    let x32 = x3 - x2;
    let y23 = y2 - y3;
    let y31 = y3 - y1;
    let y12 = y1 - y2;
    let area = 0.5 * (x21 * y31 - x31 * (-y12));

    let dndx = [y23 / (2.0 * area), y31 / (2.0 * area), y12 / (2.0 * area)];
    let dndy = [x32 / (2.0 * area), -x31 / (2.0 * area), x21 / (2.0 * area)];

    let mut bb = [[0.0; 18]; 3];
    for node in 0..3 {
        let base = node * 6;
        bb[0][base + 4] = dndx[node];
        bb[1][base + 3] = -dndy[node];
        bb[2][base + 3] = -dndx[node];
        bb[2][base + 4] = dndy[node];
    }
    bb
}

/// Shared ANDES ingredients of `us3_Km` and `bm_ANDES`.
struct AndesParts {
    l: [[f64; 3]; 9],
    t0: M3x9,
    te: M3,
    q1: M3,
    q2: M3,
    q3: M3,
    volume: f64,
    b0: f64,
}

fn us3_andes_parts(x: &[[f64; 3]; 3], h: f64) -> AndesParts {
    let x12 = x[0][0] - x[1][0];
    let x23 = x[1][0] - x[2][0];
    let x31 = x[2][0] - x[0][0];
    let y12 = x[0][1] - x[1][1];
    let y23 = x[1][1] - x[2][1];
    let y31 = x[2][1] - x[0][1];
    let x21 = -x12;
    let x32 = -x23;
    let x13 = -x31;
    let y21 = -y12;
    let y32 = -y23;
    let y13 = -y31;
    let area = 0.5 * (x21 * y31 - x31 * (-y12));
    let a2 = 2.0 * area;
    let a4 = 4.0 * area;
    let h2 = 0.5 * h;
    let volume = area * h;
    let ll21 = x21 * x21 + y21 * y21;
    let ll32 = x32 * x32 + y32 * y32;
    let ll13 = x13 * x13 + y13 * y13;

    let alpha = 1.0 / 8.0;
    let ab = alpha / 6.0;
    let b0 = alpha * alpha / 4.0;
    let b = [1.0, 2.0, 1.0, 0.0, 1.0, -1.0, -1.0, -1.0, -2.0];

    let mut l = [[0.0; 3]; 9];
    l[0][0] = h2 * y23;
    l[0][2] = h2 * x32;
    l[1][1] = h2 * x32;
    l[1][2] = h2 * y23;
    l[2][0] = h2 * y23 * (y13 - y21) * ab;
    l[2][1] = h2 * x32 * (x31 - x12) * ab;
    l[2][2] = h2 * (x31 * y13 - x12 * y21) * 2.0 * ab;
    l[3][0] = h2 * y31;
    l[3][2] = h2 * x13;
    l[4][1] = h2 * x13;
    l[4][2] = h2 * y31;
    l[5][0] = h2 * y31 * (y21 - y32) * ab;
    l[5][1] = h2 * x13 * (x12 - x23) * ab;
    l[5][2] = h2 * (x12 * y21 - x23 * y32) * 2.0 * ab;
    l[6][0] = h2 * y12;
    l[6][2] = h2 * x21;
    l[7][1] = h2 * x21;
    l[7][2] = h2 * y12;
    l[8][0] = h2 * y12 * (y32 - y13) * ab;
    l[8][1] = h2 * x21 * (x23 - x31) * ab;
    l[8][2] = h2 * (x23 * y32 - x31 * y13) * 2.0 * ab;

    let mut t0 = [[0.0; 9]; 3];
    t0[0][0] = x32 / a4;
    t0[0][1] = y32 / a4;
    t0[0][2] = 1.0;
    t0[0][3] = x13 / a4;
    t0[0][4] = y13 / a4;
    t0[0][6] = x21 / a4;
    t0[0][7] = y21 / a4;
    t0[1][0] = x32 / a4;
    t0[1][1] = y32 / a4;
    t0[1][3] = x13 / a4;
    t0[1][4] = y13 / a4;
    t0[1][5] = 1.0;
    t0[1][6] = x21 / a4;
    t0[1][7] = y21 / a4;
    t0[2][0] = x32 / a4;
    t0[2][1] = y32 / a4;
    t0[2][3] = x13 / a4;
    t0[2][4] = y13 / a4;
    t0[2][6] = x21 / a4;
    t0[2][7] = y21 / a4;
    t0[2][8] = 1.0;

    let a14 = 1.0 / (area * a4);
    let te = [
        [
            a14 * y23 * y13 * ll21,
            a14 * y31 * y21 * ll32,
            a14 * y12 * y32 * ll13,
        ],
        [
            a14 * x23 * x13 * ll21,
            a14 * x31 * x21 * ll32,
            a14 * x12 * x32 * ll13,
        ],
        [
            a14 * (y23 * x31 + x32 * y13) * ll21,
            a14 * (y31 * x12 + x13 * y21) * ll32,
            a14 * (y12 * x23 + x21 * y32) * ll13,
        ],
    ];

    let a14q = a2 / 3.0;
    let q1_indices = [[0, 1, 2], [3, 4, 5], [6, 7, 8]];
    let q2_indices = [[8, 6, 7], [2, 0, 1], [5, 3, 4]];
    let q3_indices = [[4, 5, 3], [7, 8, 6], [1, 2, 0]];
    let denominators = [ll21, ll32, ll13];
    let mut q1 = [[0.0; 3]; 3];
    let mut q2 = [[0.0; 3]; 3];
    let mut q3 = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            q1[row][column] = a14q * b[q1_indices[row][column]] / denominators[row];
            q2[row][column] = a14q * b[q2_indices[row][column]] / denominators[row];
            q3[row][column] = a14q * b[q3_indices[row][column]] / denominators[row];
        }
    }

    AndesParts {
        l,
        t0,
        te,
        q1,
        q2,
        q3,
        volume,
        b0,
    }
}

/// `us3_Km`: ANDES membrane + hierarchical drilling stiffness, mapped to
/// the 18 element dofs.
fn us3_km(x: &[[f64; 3]; 3], qin: &M3, h: f64) -> M18 {
    let parts = us3_andes_parts(x, h);
    let mut kb = [[0.0; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            let mut sum = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    sum += parts.l[i][p] * qin[p][q] * parts.l[j][q];
                }
            }
            kb[i][j] = sum / parts.volume;
        }
    }

    let q4 = average3(&parts.q1, &parts.q2);
    let q5 = average3(&parts.q2, &parts.q3);
    let q6 = average3(&parts.q3, &parts.q1);

    let mut enat = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    sum += parts.te[p][i] * qin[p][q] * parts.te[q][j];
                }
            }
            enat[i][j] = sum;
        }
    }

    let mut ko = [[0.0; 3]; 3];
    for qmat in [&q4, &q5, &q6] {
        for i in 0..3 {
            for j in 0..3 {
                let mut sum = 0.0;
                for p in 0..3 {
                    for q in 0..3 {
                        sum += qmat[p][i] * enat[p][q] * qmat[q][j];
                    }
                }
                ko[i][j] += sum;
            }
        }
    }
    let factor = 0.75 * parts.b0 * parts.volume;
    for row in &mut ko {
        for value in row {
            *value *= factor;
        }
    }

    let mut kh = [[0.0; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            let mut sum = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    sum += parts.t0[p][i] * ko[p][q] * parts.t0[q][j];
                }
            }
            kh[i][j] = sum;
        }
    }

    let map9 = [0usize, 1, 5, 6, 7, 11, 12, 13, 17];
    let mut k = [[0.0; 18]; 18];
    for i in 0..9 {
        for j in 0..9 {
            k[map9[i]][map9[j]] = kb[i][j] + kh[i][j];
        }
    }
    k
}

fn average3(a: &M3, b: &M3) -> M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = 0.5 * (a[i][j] + b[i][j]);
        }
    }
    out
}

fn mul3(a: &M3, b: &M3) -> M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    out
}

fn mul3x9(a: &M3, b: &M3x9) -> M3x9 {
    let mut out = [[0.0; 9]; 3];
    for i in 0..3 {
        for j in 0..9 {
            out[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    out
}

/// `bm_ANDES`: membrane strain-displacement matrix at `(r, s)`.
fn us3_bm(x: &[[f64; 3]; 3], h: f64, r: f64, s: f64) -> [[f64; 18]; 3] {
    let parts = us3_andes_parts(x, h);
    let mut matq = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            matq[i][j] = (1.0 - r - s) * parts.q1[i][j] + r * parts.q2[i][j] + s * parts.q3[i][j];
        }
    }
    let scaled = mul3(&parts.te, &matq);
    let mut bm2 = mul3x9(&scaled, &parts.t0);
    let factor = 1.5 * parts.b0.sqrt();
    for row in &mut bm2 {
        for value in row {
            *value *= factor;
        }
    }
    for i in 0..3 {
        for j in 0..9 {
            bm2[i][j] += parts.l[j][i] / parts.volume;
        }
    }

    let mut bm = [[0.0; 18]; 3];
    for node in 0..3 {
        for row in 0..3 {
            bm[row][node * 6] = bm2[row][node * 3];
            bm[row][node * 6 + 1] = bm2[row][node * 3 + 1];
            bm[row][node * 6 + 5] = bm2[row][node * 3 + 2];
        }
    }
    bm
}

/// `us3_Kp`: CS-DSG plate part.
fn us3_kp(x: &[[f64; 3]; 3], db: &M3, ds: &M2) -> M18 {
    let bs = us3_bs(x);
    let bb = us3_bb(x);
    let area = us3_area_local(x);
    let mut k = [[0.0; 18]; 18];
    for i in 0..18 {
        for j in 0..18 {
            let mut shear = 0.0;
            for p in 0..2 {
                for q in 0..2 {
                    shear += bs[p][i] * ds[p][q] * bs[q][j];
                }
            }
            let mut bending = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    bending += bb[p][i] * db[p][q] * bb[q][j];
                }
            }
            k[i][j] = (shear + bending) * area;
        }
    }
    k
}

/// `us3_M`: consistent mass in the local frame.
fn us3_m(x: &[[f64; 3]; 3], h: f64, rho: f64) -> M18 {
    let area = us3_area_local(x);
    // `us3_M` writes these as unsuffixed Fortran literals while the dummy
    // variables are REAL*8, so the source effectively uses the default
    // (single-precision) decimal constants promoted to double.  Reproduce
    // that rounding here; it is a real part of the CalculiX mass matrix.
    let points = [
        (f64::from(0.166_666_67_f32), f64::from(0.166_666_67_f32)),
        (f64::from(0.666_666_7_f32), f64::from(0.166_666_67_f32)),
        (f64::from(0.166_666_67_f32), f64::from(0.666_666_7_f32)),
    ];
    let w3 = f64::from(0.333_333_34_f32);
    let translation = rho * h;
    let rotation = rho * h * h * h / 12.0;
    let mut mass = [[0.0; 18]; 18];
    for (r, s) in points {
        let n = [1.0 - r - s, r, s];
        for a in 0..3 {
            for b in 0..3 {
                let weight = n[a] * n[b] * area * w3;
                for component in 0..3 {
                    mass[a * 6 + component][b * 6 + component] += weight * translation;
                }
                mass[a * 6 + 3][b * 6 + 3] += weight * rotation;
                mass[a * 6 + 4][b * 6 + 4] += weight * rotation;
                // `m_3t(6,6)` is left zero in us3_M: the drilling rotation
                // carries no rotational inertia.
            }
        }
    }
    mass
}

fn us3_stiffness_local(x: &[[f64; 3]; 3], e: f64, nu: f64, h: f64) -> M18 {
    let (qin, qs) = us3_linel_qi(e, nu);
    let zeta = [1.0, 0.0, -1.0];
    let weights = [2.0 / 6.0, 8.0 / 6.0, 2.0 / 6.0];
    let dett = 0.5 * h;
    let dettt = h * h * h / 8.0;
    let mut db = [[0.0; 3]; 3];
    let mut ds = [[0.0; 2]; 2];
    for (index, &weight) in weights.iter().enumerate() {
        for p in 0..3 {
            for q in 0..3 {
                db[p][q] += qin[p][q] * zeta[index] * zeta[index] * weight * dettt;
            }
        }
        for p in 0..2 {
            for q in 0..2 {
                ds[p][q] += qs[p][q] * weight * dett;
            }
        }
    }
    let kp = us3_kp(x, &db, &ds);
    let km = us3_km(x, &qin, h);
    let mut k = [[0.0; 18]; 18];
    for i in 0..18 {
        for j in 0..18 {
            k[i][j] = kp[i][j] + km[i][j];
        }
    }
    k
}

/// `US3` stiffness matrix (18x18, node-major, six dofs per node).
///
/// `thickness` is the first `*USER SECTION, CONSTANTS=` value.  The matrix is
/// returned in global axes after `T^T K_local T`, exactly as
/// `e_c3d_us3.f`.
///
/// # Errors
/// Wrong node count, non-positive thickness, missing/non-isotropic elasticity,
/// or a degenerate triangle.
pub fn us3_stiffness(ctx: &ElementContext<'_>, thickness: f64) -> Result<Vec<f64>, FemError> {
    check_thickness(thickness)?;
    let (e, nu) = check_isotropic(ctx.material)?;
    let tm = us3_axes(ctx.coords)?;
    let x = us3_local_coords(ctx.coords, &tm);
    let local = us3_stiffness_local(&x, e, nu, thickness);
    let transform = rotation_block(&tm, US3_DOFS);
    Ok(transform_square(&flatten(&local), US3_DOFS, &transform))
}

/// `US3` consistent mass matrix (18x18) using `us3_M`.
///
/// A missing density yields a zero matrix, matching the crate-wide
/// convention; a negative/non-finite density is an error.
pub fn us3_mass(ctx: &ElementContext<'_>, thickness: f64) -> Result<Vec<f64>, FemError> {
    check_thickness(thickness)?;
    let rho = check_density(ctx.material.density)?;
    let tm = us3_axes(ctx.coords)?;
    let x = us3_local_coords(ctx.coords, &tm);
    let local = us3_m(&x, thickness, rho);
    let transform = rotation_block(&tm, US3_DOFS);
    Ok(transform_square(&flatten(&local), US3_DOFS, &transform))
}

/// `US3` pressure load vector.
///
/// This is the load of `e_c3d_us3.f`: `pressure * A / 3` on the local `w`
/// dof of every corner.  The source does not rotate this vector with `tmg`;
/// callers that need a global pressure on a non-planar shell must apply the
/// rotation themselves.  For a planar triangle in the global xy plane the
/// vector is the global z load.
pub fn us3_pressure_vector(ctx: &ElementContext<'_>, pressure: f64) -> Result<Vec<f64>, FemError> {
    if !pressure.is_finite() {
        return Err(FemError::Degenerate("non-finite US3 pressure".into()));
    }
    let area = us3_area(ctx.coords)?;
    let mut load = vec![0.0; US3_DOFS];
    for node in 0..3 {
        load[node * 6 + 2] = pressure * area / 3.0;
    }
    Ok(load)
}

/// Consistent `US3` body-force vector for a force per unit volume `b`.
///
/// `e_c3d_us3.f` receives `bodyfx`/`nbody` but never uses them; this helper
/// is the natural consistent integral `∫ N_a b dV` with the source's
/// three-node triangle (`A*t/3` per corner and Cartesian component).  It is
/// additive and does not change the source stiffness/results.
pub fn us3_body_force_vector(
    ctx: &ElementContext<'_>,
    thickness: f64,
    b: [f64; 3],
) -> Result<Vec<f64>, FemError> {
    check_thickness(thickness)?;
    if b.iter().any(|value| !value.is_finite()) {
        return Err(FemError::Degenerate("non-finite US3 body force".into()));
    }
    let area = us3_area(ctx.coords)?;
    let weight = area * thickness / 3.0;
    let mut load = vec![0.0; US3_DOFS];
    for node in 0..3 {
        for component in 0..3 {
            load[node * 6 + component] = weight * b[component];
        }
    }
    Ok(load)
}

/// `US3` internal nodal force `K u`.
pub fn us3_internal_force(
    ctx: &ElementContext<'_>,
    thickness: f64,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    check_vector(u, US3_DOFS)?;
    let k = us3_stiffness(ctx, thickness)?;
    Ok(mat_vec(US3_DOFS, &k, u))
}

/// Results of `US3` at its three through-thickness integration points.
///
/// The ordering follows `resultsmech_us3.f`: `[xx, yy, zz, xy, xz, yz]`.
/// The source stores the (already local) element-frame values and never
/// rotates them back to global axes; the same convention is used here.
/// The strain/stress shear entries preserve the source's cross assignment
/// (`strain[4]=Ys[1]`, `strain[5]=Ys[0]`, `stress[4]=tau[0]`,
/// `stress[5]=tau[1]`) rather than silently "fixing" it.
pub fn us3_results(
    ctx: &ElementContext<'_>,
    thickness: f64,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    check_vector(u, US3_DOFS)?;
    check_thickness(thickness)?;
    let (e, nu) = check_isotropic(ctx.material)?;
    let tm = us3_axes(ctx.coords)?;
    let x = us3_local_coords(ctx.coords, &tm);
    let (qin, qs) = us3_linel_qi(e, nu);

    // `us3_xu`: global displacements/rotations transformed to the element
    // frame for every node.
    let mut local_u = [0.0; US3_DOFS];
    for node in 0..3 {
        let translation = mat_vec3(&tm, [u[node * 6], u[node * 6 + 1], u[node * 6 + 2]]);
        let rotation = mat_vec3(&tm, [u[node * 6 + 3], u[node * 6 + 4], u[node * 6 + 5]]);
        local_u[node * 6..node * 6 + 3].copy_from_slice(&translation);
        local_u[node * 6 + 3..node * 6 + 6].copy_from_slice(&rotation);
    }

    let bs = us3_bs(&x);
    let bb = us3_bb(&x);
    let bm = us3_bm(&x, thickness, 1.0 / 3.0, 1.0 / 3.0);

    let mut shear = [0.0; 2];
    for row in 0..2 {
        shear[row] = (0..US3_DOFS).map(|j| bs[row][j] * local_u[j]).sum();
    }

    let mut centroid = [0.0; 3];
    for node in ctx.coords {
        for component in 0..3 {
            centroid[component] += node[component] / 3.0;
        }
    }
    let normal = tm[2];

    let mut results = Vec::with_capacity(3);
    for zeta in [-1.0, 0.0, 1.0] {
        let offset = 0.5 * thickness * zeta;
        let mut membrane = [0.0; 3];
        for (row, value) in membrane.iter_mut().enumerate() {
            let base = (0..US3_DOFS).map(|j| bm[row][j] * local_u[j]).sum::<f64>();
            let bending = (0..US3_DOFS).map(|j| bb[row][j] * local_u[j]).sum::<f64>();
            *value = base + offset * bending;
        }
        let stress_membrane = material::mul_d3(&qin, &membrane);
        let tau = [qs[0][0] * shear[0], qs[1][1] * shear[1]];

        let strain = [
            membrane[0],
            membrane[1],
            0.0,
            membrane[2],
            shear[1],
            shear[0],
        ];
        let stress = [
            stress_membrane[0],
            stress_membrane[1],
            0.0,
            stress_membrane[2],
            tau[0],
            tau[1],
        ];
        let energy = 0.5
            * (stress_membrane[0] * membrane[0]
                + stress_membrane[1] * membrane[1]
                + stress_membrane[2] * membrane[2]
                + tau[0] * shear[0]
                + tau[1] * shear[1]);
        let point = [
            centroid[0] + offset * normal[0],
            centroid[1] + offset * normal[1],
            centroid[2] + offset * normal[2],
        ];
        results.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(results)
}

// ---------------------------------------------------------------------------
// U1: Timoshenko beam
// ---------------------------------------------------------------------------

/// Generalized `U1` section properties.
///
/// Field order and meaning follow `e_c3d_u1.f`:
/// `A, I11, I12, I22, k, e2, offset1, offset2`.  The source only supports
/// `I12 = 0` and zero offsets; [`Self::validate`] enforces that.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct U1Props {
    /// Cross-sectional area.
    pub area: f64,
    /// Second moment of area about the local 1-axis.
    pub i11: f64,
    /// Mixed moment of area; must be zero for `U1`.
    pub i12: f64,
    /// Second moment of area about the local 2-axis.
    pub i22: f64,
    /// Timoshenko shear correction factor.
    pub shear_factor: f64,
    /// Global direction of the local 2-axis (`e2`; normalized).
    pub e2: [f64; 3],
    /// Section offset in direction 1; must be zero for `U1`.
    pub offset1: f64,
    /// Section offset in direction 2; must be zero for `U1`.
    pub offset2: f64,
}

impl U1Props {
    /// Build from the ten `prop` values read by `e_c3d_u1.f`.
    ///
    /// `constants = [A, I11, I12, I22, k, e2(3), offset1, offset2]`.
    /// `e2` is normalized exactly like `beamgeneralsections.f` does before
    /// storing the property line.
    pub fn from_constants(constants: &[f64]) -> Result<Self, FemError> {
        if constants.len() < 8 {
            return Err(FemError::Degenerate(format!(
                "U1 needs at least 8 section constants, got {}",
                constants.len()
            )));
        }
        let e2 = normalize_e2([constants[5], constants[6], constants[7]])?;
        let props = Self {
            area: constants[0],
            i11: constants[1],
            i12: constants[2],
            i22: constants[3],
            shear_factor: constants[4],
            e2,
            offset1: constants.get(8).copied().unwrap_or(0.0),
            offset2: constants.get(9).copied().unwrap_or(0.0),
        };
        props.validate()?;
        Ok(props)
    }

    /// Build from the split representation used by `ccx-model`.
    ///
    /// `general_props` is `Section::Beam.general_props` (`A, I11, I12, I22,
    /// k`); `e2` is `Section::Beam.normal`; `offset` is
    /// `Section::Beam.offset`.
    pub fn from_beam_section(
        general_props: &[f64],
        e2: [f64; 3],
        offset: [f64; 2],
    ) -> Result<Self, FemError> {
        if general_props.len() < 5 {
            return Err(FemError::Degenerate(format!(
                "U1 general section needs 5 constants, got {}",
                general_props.len()
            )));
        }
        let props = Self {
            area: general_props[0],
            i11: general_props[1],
            i12: general_props[2],
            i22: general_props[3],
            shear_factor: general_props[4],
            e2: normalize_e2(e2)?,
            offset1: offset[0],
            offset2: offset[1],
        };
        props.validate()?;
        Ok(props)
    }

    /// Extract the `U1` properties from a `ccx_model::Section::Beam`
    /// (`*BEAM SECTION, SECTION=GENERAL`).
    ///
    /// The parser keeps the five generalized constants, the local 2-axis and
    /// the two offsets in separate fields; this constructor joins them in
    /// the `prop(index+1..10)` layout of `e_c3d_u1.f`.  When the deck omits
    /// the direction line, the `beamgeneralsections.f` default `(0, 0, -1)`
    /// is used.
    pub fn from_section(section: &ccx_model::Section) -> Result<Self, FemError> {
        let ccx_model::Section::Beam {
            general_props,
            normal,
            offset,
            ..
        } = section
        else {
            return Err(FemError::Degenerate(
                "U1 requires *BEAM SECTION, SECTION=GENERAL".into(),
            ));
        };
        let Some(props) = general_props else {
            return Err(FemError::Degenerate(
                "U1 requires *BEAM SECTION, SECTION=GENERAL".into(),
            ));
        };
        let e2 = normal.unwrap_or([0.0, 0.0, -1.0]);
        Self::from_beam_section(props, e2, *offset)
    }

    /// Reject the cases `e_c3d_u1.f` explicitly refuses.
    pub fn validate(&self) -> Result<(), FemError> {
        if !(self.area.is_finite()
            && self.area > 0.0
            && self.i11.is_finite()
            && self.i11 >= 0.0
            && self.i22.is_finite()
            && self.i22 >= 0.0
            && self.shear_factor.is_finite()
            && self.shear_factor > 0.0)
        {
            return Err(FemError::Degenerate("invalid U1 section properties".into()));
        }
        if self.i12 != 0.0 {
            return Err(FemError::Degenerate(
                "U1 does not support nonzero I12".into(),
            ));
        }
        if self.offset1 != 0.0 || self.offset2 != 0.0 {
            return Err(FemError::Degenerate(
                "U1 does not support section offsets".into(),
            ));
        }
        if !self.e2.iter().all(|value| value.is_finite()) {
            return Err(FemError::Degenerate("invalid U1 e2 direction".into()));
        }
        Ok(())
    }
}

fn normalize_e2(e2: [f64; 3]) -> Result<[f64; 3], FemError> {
    if !e2.iter().all(|value| value.is_finite()) {
        return Err(FemError::Degenerate("invalid U1 e2 direction".into()));
    }
    let length = norm(e2);
    if !length.is_finite() || length <= 1.0e-14 {
        return Err(FemError::Degenerate(
            "U1 e2 direction has zero length".into(),
        ));
    }
    Ok([e2[0] / length, e2[1] / length, e2[2] / length])
}

fn u1_axes(coords: &[[f64; 3]], props: &U1Props) -> Result<M3, FemError> {
    if coords.len() != 2 {
        return Err(FemError::NodeCount {
            etype: ElementType::Unsupported(U1_NAME.into()),
            expected: 2,
            got: coords.len(),
        });
    }
    let axis = sub3(coords[1], coords[0]);
    let e1 = unit(axis)?;
    let e2 = props.e2;
    let e3 = cross(e1, e2);
    Ok([e1, e2, e3])
}

fn u1_length(coords: &[[f64; 3]]) -> Result<f64, FemError> {
    if coords.len() != 2 {
        return Err(FemError::NodeCount {
            etype: ElementType::Unsupported(U1_NAME.into()),
            expected: 2,
            got: coords.len(),
        });
    }
    let length = norm(sub3(coords[1], coords[0]));
    if !length.is_finite() || length <= 0.0 {
        return Err(FemError::Degenerate("U1 zero length".into()));
    }
    Ok(length)
}

fn u1_local_stiffness(e: f64, nu: f64, length: f64, props: &U1Props) -> M12 {
    let um = e / (1.0 + nu) / 2.0;
    let a = props.area;
    let i11 = props.i11;
    let i22 = props.i22;
    let k = props.shear_factor;
    let dl = length;

    let y1 = k * um * a * e * i11 * (12.0 * e * i11 + k * um * a * dl * dl);
    let y2 = (12.0 * e * i11 - k * um * a * dl * dl).powi(2);
    let y3 = 4.0
        * e
        * i11
        * ((k * um * a).powi(2) * dl.powi(4)
            + 3.0 * k * um * a * dl * dl * e * i11
            + 36.0 * (e * i11).powi(2));
    let z1 = k * um * a * e * i22 * (12.0 * e * i22 + k * um * a * dl * dl);
    let z2 = (12.0 * e * i22 - k * um * a * dl * dl).powi(2);
    let z3 = 4.0
        * e
        * i22
        * ((k * um * a).powi(2) * dl.powi(4)
            + 3.0 * k * um * a * dl * dl * e * i22
            + 36.0 * (e * i22).powi(2));

    let mut s = [[0.0; 12]; 12];
    s[0][0] = e * a / dl;
    s[0][6] = -s[0][0];
    s[1][1] = 12.0 * y1 / (dl * y2);
    s[1][5] = 6.0 * y1 / y2;
    s[1][7] = -s[1][1];
    s[1][11] = s[1][5];
    s[2][2] = 12.0 * z1 / (dl * z2);
    s[2][4] = -6.0 * z1 / z2;
    s[2][8] = -s[2][2];
    s[2][10] = s[2][4];
    s[3][3] = um * (i11 + i22) / dl;
    s[3][9] = -s[3][3];
    s[4][4] = z3 / (dl * z2);
    s[4][8] = 6.0 * z1 / z2;
    s[4][10] = -2.0
        * e
        * i22
        * (72.0 * (e * i22).powi(2)
            - (k * um * a).powi(2) * dl.powi(4)
            - 30.0 * k * um * a * dl * dl * e * i22)
        / (dl * z2);
    s[5][5] = y3 / (dl * y2);
    s[5][7] = -6.0 * y1 / y2;
    s[5][11] = -2.0
        * e
        * i11
        * (-(k * um * a).powi(2) * dl.powi(4) - 30.0 * k * um * a * dl * dl * e * i11
            + 72.0 * (e * i11).powi(2))
        / (dl * y2);
    s[6][6] = s[0][0];
    s[7][7] = s[1][1];
    s[7][11] = -6.0 * y1 / y2;
    s[8][8] = s[2][2];
    s[8][10] = 6.0 * z1 / z2;
    s[9][9] = s[3][3];
    s[10][10] = s[4][4];
    s[11][11] = s[5][5];

    for i in 0..12 {
        for j in 0..i {
            s[i][j] = s[j][i];
        }
    }
    s
}

/// `U1` stiffness matrix (12x12, node-major, six dofs per node).
pub fn u1_stiffness(ctx: &ElementContext<'_>, props: &U1Props) -> Result<Vec<f64>, FemError> {
    props.validate()?;
    let (e, nu) = check_isotropic(ctx.material)?;
    let length = u1_length(ctx.coords)?;
    let tm = u1_axes(ctx.coords, props)?;
    let local = u1_local_stiffness(e, nu, length, props);
    let transform = rotation_block(&tm, U1_DOFS);
    Ok(transform_square(&flatten(&local), U1_DOFS, &transform))
}

/// `U1` consistent mass matrix (12x12).
pub fn u1_mass(ctx: &ElementContext<'_>, props: &U1Props) -> Result<Vec<f64>, FemError> {
    props.validate()?;
    let rho = check_density(ctx.material.density)?;
    let length = u1_length(ctx.coords)?;
    let tm = u1_axes(ctx.coords, props)?;
    let detj = 0.5 * length;
    let c1 = rho * detj / 3.0;
    let c2 = 2.0 * c1;
    let mut sm = [[0.0; 12]; 12];
    for node in 0..2 {
        let base = node * 6;
        sm[base][base] = props.area * c2;
        sm[base + 1][base + 1] = props.area * c2;
        sm[base + 2][base + 2] = props.area * c2;
        sm[base + 3][base + 3] = (props.i11 + props.i22) * c2;
        sm[base + 4][base + 4] = props.i22 * c2;
        sm[base + 5][base + 5] = props.i11 * c2;
    }
    sm[0][6] = props.area * c1;
    sm[1][7] = props.area * c1;
    sm[2][8] = props.area * c1;
    sm[3][9] = (props.i11 + props.i22) * c1;
    sm[4][10] = props.i22 * c1;
    sm[5][11] = props.i11 * c1;
    for i in 0..12 {
        for j in 0..i {
            sm[i][j] = sm[j][i];
        }
    }
    let transform = rotation_block(&tm, U1_DOFS);
    Ok(transform_square(&flatten(&sm), U1_DOFS, &transform))
}

/// `U1` body-force vector for a force per unit volume `b`.
///
/// `e_c3d_u1.f` rejects `nbody != 0` ("no body forces").  This helper is the
/// additive consistent integral `A*L/2 * b` per node and is provided for
/// callers that deliberately want body loading; the source stiffness and
/// result paths do not include it.
pub fn u1_body_force_vector(
    ctx: &ElementContext<'_>,
    props: &U1Props,
    b: [f64; 3],
) -> Result<Vec<f64>, FemError> {
    props.validate()?;
    if b.iter().any(|value| !value.is_finite()) {
        return Err(FemError::Degenerate("non-finite U1 body force".into()));
    }
    let length = u1_length(ctx.coords)?;
    let weight = props.area * length * 0.5;
    let mut load = vec![0.0; U1_DOFS];
    for node in 0..2 {
        for component in 0..3 {
            load[node * 6 + component] = weight * b[component];
        }
    }
    Ok(load)
}

/// `U1` internal nodal force `K u`.
pub fn u1_internal_force(
    ctx: &ElementContext<'_>,
    props: &U1Props,
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    check_vector(u, U1_DOFS)?;
    let k = u1_stiffness(ctx, props)?;
    Ok(mat_vec(U1_DOFS, &k, u))
}

/// `U1` section strains and section forces at `xi = 0, 1`.
///
/// The first entry is the axial strain/shear/curvature vector in the order of
/// `resultsmech_u1.f` and the second is `[N, M2, M1, Q1, Q2, T]`.  As in the
/// source, the values remain in the local beam frame (the global rotation
/// code in `resultsmech_u1.f` is commented out).
pub fn u1_results(
    ctx: &ElementContext<'_>,
    props: &U1Props,
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    props.validate()?;
    check_vector(u, U1_DOFS)?;
    let (e, nu) = check_isotropic(ctx.material)?;
    let length = u1_length(ctx.coords)?;
    let um = e / (1.0 + nu) / 2.0;
    let tm = u1_axes(ctx.coords, props)?;

    let mut local = [[0.0; 2]; 6];
    for node in 0..2 {
        let translation = mat_vec3(&tm, [u[node * 6], u[node * 6 + 1], u[node * 6 + 2]]);
        let rotation = mat_vec3(&tm, [u[node * 6 + 3], u[node * 6 + 4], u[node * 6 + 5]]);
        for component in 0..3 {
            local[component][node] = translation[component];
            local[component + 3][node] = rotation[component];
        }
    }
    let dl = length;
    let aly = 12.0 * e * props.i11 / (props.shear_factor * um * props.area * dl * dl);
    let alz = 12.0 * e * props.i22 / (props.shear_factor * um * props.area * dl * dl);
    let bey_den = 1.0 - aly;
    let bez_den = 1.0 - alz;
    if bey_den.abs() <= f64::MIN_POSITIVE || bez_den.abs() <= f64::MIN_POSITIVE {
        return Err(FemError::Degenerate(
            "U1 shear-correction denominator vanishes".into(),
        ));
    }
    let bey = 1.0 / bey_den;
    let bez = 1.0 / bez_den;

    let mut results = Vec::with_capacity(2);
    for (jj, xi) in [0.0_f64, 1.0].into_iter().enumerate() {
        let mut vlp = [0.0; 6];
        vlp[0] = (-local[0][0] + local[0][1]) / dl;
        vlp[1] = bey * (6.0 * xi * xi - 6.0 * xi + aly) / dl * local[1][0]
            + bey * (3.0 * xi * xi + (aly - 4.0) * xi + (1.0 - aly / 2.0)) * local[5][0]
            + bey * (-6.0 * xi * xi + 6.0 * xi - aly) / dl * local[1][1]
            + bey * (3.0 * xi * xi - (2.0 + aly) * xi + aly / 2.0) * local[5][1];
        vlp[2] = bez * (6.0 * xi * xi - 6.0 * xi + alz) / dl * local[2][0]
            - bez * (3.0 * xi * xi + (alz - 4.0) * xi + (1.0 - alz / 2.0)) * local[4][0]
            + bez * (-6.0 * xi * xi + 6.0 * xi - alz) / dl * local[2][1]
            - bez * (3.0 * xi * xi - (2.0 + alz) * xi + alz / 2.0) * local[4][1];
        vlp[3] = (local[3][1] - local[3][0]) / dl;
        vlp[4] = -6.0 * bez * (2.0 * xi - 1.0) / (dl * dl) * local[2][0]
            + bez * (6.0 * xi + (alz - 4.0)) / dl * local[4][0]
            - 6.0 * bez * (-2.0 * xi + 1.0) / (dl * dl) * local[2][1]
            + bez * (6.0 * xi - (alz + 2.0)) / dl * local[4][1];
        vlp[5] = 6.0 * bey * (2.0 * xi - 1.0) / (dl * dl) * local[1][0]
            + bey * (6.0 * xi + (aly - 4.0)) / dl * local[5][0]
            + 6.0 * bey * (-2.0 * xi + 1.0) / (dl * dl) * local[1][1]
            + bey * (6.0 * xi - (aly + 2.0)) / dl * local[5][1];

        let strain = [
            vlp[0],
            -vlp[5],
            vlp[4],
            vlp[1] - local[5][jj],
            vlp[2] + local[4][jj],
            vlp[3],
        ];
        let stress = [
            e * props.area * strain[0],
            e * props.i11 * strain[1],
            e * props.i22 * strain[2],
            props.shear_factor * um * props.area * strain[3],
            props.shear_factor * um * props.area * strain[4],
            props.shear_factor * um * (props.i11 + props.i22) * strain[5],
        ];
        // `resultsmech_u1.f` uses the one-half factor only for components
        // 1..3 of the generalized strain; components 4..6 enter without it.
        let energy = 0.5 * (strain[0] * stress[0] + strain[1] * stress[1] + strain[2] * stress[2])
            + strain[3] * stress[3]
            + strain[4] * stress[4]
            + strain[5] * stress[5];
        let delta = sub3(ctx.coords[1], ctx.coords[0]);
        let point = [
            ctx.coords[0][0] + xi * delta[0],
            ctx.coords[0][1] + xi * delta[1],
            ctx.coords[0][2] + xi * delta[2],
        ];
        results.push(IntegrationPointResult {
            point,
            strain,
            stress,
            energy,
        });
    }
    Ok(results)
}

// ---------------------------------------------------------------------------
// Additive dispatch
// ---------------------------------------------------------------------------

/// Stiffness of `US3`/`U1` from an `*USER ELEMENT`-shaped context.
///
/// `constants` is the `*USER SECTION` list for `US3` (thickness first) or the
/// ten generalized section values for `U1`.  Other unsupported types return
/// [`FemError::Unsupported`].
pub fn user_element_stiffness(
    ctx: &ElementContext<'_>,
    constants: &[f64],
) -> Result<Vec<f64>, FemError> {
    if is_us3(&ctx.etype) {
        us3_stiffness(ctx, us3_thickness(constants, ctx.thickness))
    } else if is_u1(&ctx.etype) {
        u1_stiffness(ctx, &U1Props::from_constants(constants)?)
    } else {
        Err(FemError::Unsupported(ctx.etype.clone()))
    }
}

/// Mass of `US3`/`U1`; see [`user_element_stiffness`] for `constants`.
pub fn user_element_mass(
    ctx: &ElementContext<'_>,
    constants: &[f64],
) -> Result<Vec<f64>, FemError> {
    if is_us3(&ctx.etype) {
        us3_mass(ctx, us3_thickness(constants, ctx.thickness))
    } else if is_u1(&ctx.etype) {
        u1_mass(ctx, &U1Props::from_constants(constants)?)
    } else {
        Err(FemError::Unsupported(ctx.etype.clone()))
    }
}

/// Results of `US3`/`U1`; see [`user_element_stiffness`] for `constants`.
pub fn user_element_results(
    ctx: &ElementContext<'_>,
    constants: &[f64],
    u: &[f64],
) -> Result<Vec<IntegrationPointResult>, FemError> {
    if is_us3(&ctx.etype) {
        us3_results(ctx, us3_thickness(constants, ctx.thickness), u)
    } else if is_u1(&ctx.etype) {
        u1_results(ctx, &U1Props::from_constants(constants)?, u)
    } else {
        Err(FemError::Unsupported(ctx.etype.clone()))
    }
}

/// Internal nodal force `K u` of `US3`/`U1`.
pub fn user_element_internal_force(
    ctx: &ElementContext<'_>,
    constants: &[f64],
    u: &[f64],
) -> Result<Vec<f64>, FemError> {
    if is_us3(&ctx.etype) {
        us3_internal_force(ctx, us3_thickness(constants, ctx.thickness), u)
    } else if is_u1(&ctx.etype) {
        u1_internal_force(ctx, &U1Props::from_constants(constants)?, u)
    } else {
        Err(FemError::Unsupported(ctx.etype.clone()))
    }
}

/// Consistent body-force vector of `US3`/`U1`.
pub fn user_element_body_force(
    ctx: &ElementContext<'_>,
    constants: &[f64],
    b: [f64; 3],
) -> Result<Vec<f64>, FemError> {
    if is_us3(&ctx.etype) {
        us3_body_force_vector(ctx, us3_thickness(constants, ctx.thickness), b)
    } else if is_u1(&ctx.etype) {
        u1_body_force_vector(ctx, &U1Props::from_constants(constants)?, b)
    } else {
        Err(FemError::Unsupported(ctx.etype.clone()))
    }
}

/// Pressure load vector of `US3` (the only user element with a distributed
/// load in the source).
pub fn user_element_pressure(
    ctx: &ElementContext<'_>,
    _constants: &[f64],
    pressure: f64,
) -> Result<Vec<f64>, FemError> {
    if is_us3(&ctx.etype) {
        us3_pressure_vector(ctx, pressure)
    } else {
        Err(FemError::UnsupportedLoad {
            etype: ctx.etype.clone(),
        })
    }
}
