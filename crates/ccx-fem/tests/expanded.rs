//! Tests for the `L`-marked expanded solids and the additive expansion API.
//!
//! The source (`../src/e_c3d.f`, upstream 2.23) has **no** `L` branch: the
//! expanded `C3D6/C3D8/...` element is the generic solid.  These tests pin
//! that down bit for bit and cross-check the expanded `membrane1` geometry
//! against CalculiX 2.23's native-solid result.

mod common;

use ccx_fem::{
    ExpandedContext, ExpandedKind, element_results, element_stiffness, l_results,
    l_results_in_user_axes, l_stiffness, local_axes_from_normal, tensor_to_local,
};
use ccx_model::{ElementType, IntegrationPointResult};
use common::*;

fn assert_bitwise(a: &[f64], b: &[f64], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: length");
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x.to_bits(), y.to_bits(), "{what}[{i}]: {x} vs {y}");
    }
}

/// Rank of a dense symmetric matrix (Gauss elimination with a relative
/// tolerance); used for the C3D20R null-space test.
fn rank(a: &[f64], n: usize) -> usize {
    let mut m = a.to_vec();
    let scale = m.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    let mut r = 0;
    for c in 0..n {
        let mut piv = r;
        let mut best = 0.0;
        for i in r..n {
            if m[i * n + c].abs() > best {
                best = m[i * n + c].abs();
                piv = i;
            }
        }
        if best <= 1e-10 * scale {
            continue;
        }
        if piv != r {
            for j in 0..n {
                m.swap(r * n + j, piv * n + j);
            }
        }
        let p = m[r * n + c];
        for i in (r + 1)..n {
            let f = m[i * n + c] / p;
            if f != 0.0 {
                for j in c..n {
                    m[i * n + j] -= f * m[r * n + j];
                }
            }
        }
        r += 1;
    }
    r
}

fn assert_results_bitwise(a: &[IntegrationPointResult], b: &[IntegrationPointResult], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: point count");
    for (p, (x, y)) in a.iter().zip(b).enumerate() {
        for c in 0..3 {
            assert_eq!(
                x.point[c].to_bits(),
                y.point[c].to_bits(),
                "{what} point {p} coordinate {c}"
            );
        }
        assert_bitwise(&x.strain, &y.strain, &format!("{what} point {p} strain"));
        assert_bitwise(&x.stress, &y.stress, &format!("{what} point {p} stress"));
        assert_eq!(
            x.energy.to_bits(),
            y.energy.to_bits(),
            "{what} point {p} energy"
        );
    }
}

fn affine_u(coords: &[[f64; 3]], a: [[f64; 3]; 3]) -> Vec<f64> {
    let mut u = vec![0.0; coords.len() * 3];
    for (n, x) in coords.iter().enumerate() {
        for i in 0..3 {
            u[n * 3 + i] = (0..3).map(|j| a[i][j] * x[j]).sum();
        }
    }
    u
}

#[test]
fn expanded_l_stiffness_and_results_are_native() {
    let mat = material();
    let cases: Vec<(ElementType, Vec<[f64; 3]>)> = vec![
        (ElementType::C3D6, wedge6_unit()),
        (ElementType::C3D8, hex8_cube()),
        (ElementType::C3D8R, hex8_cube()),
        (ElementType::C3D15, wedge15_unit()),
        (ElementType::C3D20, hex20_cube()),
        (ElementType::C3D20R, hex20_cube()),
    ];
    let a = [
        [1.0e-3, 0.2e-3, -0.1e-3],
        [0.3e-3, -0.5e-3, 0.15e-3],
        [-0.2e-3, 0.1e-3, 0.4e-3],
    ];
    for (etype, coords) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let expanded = ExpandedContext::new(ExpandedKind::Shell, 0.01);
        let native = element_stiffness(&ctx).unwrap();
        let l = l_stiffness(&ctx, &expanded).unwrap();
        assert_bitwise(&l, &native, &format!("{etype:?} shell stiffness"));

        let u = affine_u(&coords, a);
        let r_native = element_results(&ctx, &u).unwrap();
        let r_l = l_results(&ctx, &expanded, &u).unwrap();
        assert_results_bitwise(&r_l, &r_native, &format!("{etype:?} results"));
    }
}

#[test]
fn expanded_l_patch_test_is_preserved() {
    let mat = material();
    // Distorted quadratic hex, the worst case for a shell-like projection.
    let coords = hex20_cube();
    let ctx = make_ctx(ElementType::C3D20, &coords, &mat, 1.0);
    let expanded = ExpandedContext::new(ExpandedKind::Shell, 0.02);
    let a = [
        [1.0e-3, 0.2e-3, -0.1e-3],
        [0.3e-3, -0.5e-3, 0.15e-3],
        [-0.2e-3, 0.1e-3, 0.4e-3],
    ];
    let u = affine_u(&coords, a);
    let strain = strain_from_a(a);
    let r = l_results(&ctx, &expanded, &u).unwrap();
    assert!(!r.is_empty());
    for point in r {
        for c in 0..6 {
            assert!(
                (point.strain[c] - strain[c]).abs() < 1e-9,
                "strain[{c}]={} want {}",
                point.strain[c],
                strain[c]
            );
        }
    }
}

#[test]
fn expanded_l_accepts_normals_and_nodal_thickness() {
    let mat = material();
    let coords = hex8_cube();
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let normals = [[0.0, 0.0, 1.0]; 4];
    let thickness = [0.01; 4];
    let expanded = ExpandedContext {
        kind: ExpandedKind::Membrane,
        thickness: 0.01,
        normals: Some(&normals),
        nodal_thickness: Some(&thickness),
    };
    assert!(l_stiffness(&ctx, &expanded).is_ok());

    let bad_normals = [[0.0, 0.0, 0.0]; 4];
    let bad = ExpandedContext {
        kind: ExpandedKind::Membrane,
        thickness: 0.01,
        normals: Some(&bad_normals),
        nodal_thickness: None,
    };
    assert!(l_stiffness(&ctx, &bad).is_err());
}

// ---------------------------------------------------------------------------
// `membrane1` expanded geometry: reference native-solid stiffness
// ---------------------------------------------------------------------------

struct Solid4 {
    coords: Vec<[f64; 3]>,
    elems: Vec<[usize; 8]>,
}

/// The 4 `M3D4` elements of `../test/membrane1.inp` after
/// `gen3dfrom2d.f`, with the reference `.frd` node numbering condensed to
/// 0-based slots.
fn membrane1_solid() -> Solid4 {
    let source = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
    ];
    let connectivity = [[0usize, 1, 2, 3], [0, 3, 4, 5], [0, 5, 6, 7], [0, 7, 8, 1]];
    // Layer node ids from `test/membrane1.frd.ref`, bottom then top.
    let ids = [
        [10, 24, 32, 35, 12, 26, 34, 37],
        [13, 38, 43, 46, 15, 40, 45, 48],
        [16, 49, 54, 57, 18, 51, 56, 59],
        [19, 60, 65, 27, 21, 62, 67, 29],
    ];
    let mut all: Vec<i32> = ids.iter().flatten().copied().collect();
    all.sort_unstable();
    all.dedup();
    let index = |id: i32| all.iter().position(|&x| x == id).unwrap();
    let mut coords = vec![[0.0; 3]; all.len()];
    for (e, conn) in connectivity.iter().enumerate() {
        for local in 0..8 {
            let source_node = if local < 4 {
                conn[local]
            } else {
                conn[local - 4]
            };
            let p = source[source_node];
            coords[index(ids[e][local])] = [p[0], p[1], if local < 4 { -0.005 } else { 0.005 }];
        }
    }
    let elems = ids.map(|row| std::array::from_fn(|i| index(row[i])));
    Solid4 {
        coords,
        elems: elems.to_vec(),
    }
}

fn solve_dense(mut k: Vec<f64>, mut f: Vec<f64>, fixed: &[usize]) -> Vec<f64> {
    let n = f.len();
    for &d in fixed {
        for j in 0..n {
            k[d * n + j] = 0.0;
            k[j * n + d] = 0.0;
        }
        k[d * n + d] = 1.0;
        f[d] = 0.0;
    }
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if k[r * n + col].abs() > k[piv * n + col].abs() {
                piv = r;
            }
        }
        assert!(k[piv * n + col].abs() > 1e-12, "singular at {col}");
        if piv != col {
            for j in 0..n {
                k.swap(col * n + j, piv * n + j);
            }
            f.swap(col, piv);
        }
        let p = k[col * n + col];
        for j in col..n {
            k[col * n + j] /= p;
        }
        f[col] /= p;
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = k[r * n + col];
            if factor != 0.0 {
                for j in col..n {
                    k[r * n + j] -= factor * k[col * n + j];
                }
                f[r] -= factor * f[col];
            }
        }
    }
    f
}

fn membrane1_centre_deflection(with_expanded: bool) -> f64 {
    let mat = material();
    let solid = membrane1_solid();
    let ndof = 3 * solid.coords.len();
    let expanded = ExpandedContext::new(ExpandedKind::Shell, 0.01);
    let mut k = vec![0.0; ndof * ndof];
    for conn in &solid.elems {
        let local: Vec<[f64; 3]> = conn.iter().map(|&i| solid.coords[i]).collect();
        let ctx = make_ctx(ElementType::C3D8, &local, &mat, 1.0);
        let ke = if with_expanded {
            l_stiffness(&ctx, &expanded).unwrap()
        } else {
            element_stiffness(&ctx).unwrap()
        };
        for a in 0..8 {
            for i in 0..3 {
                for b in 0..8 {
                    for j in 0..3 {
                        k[(conn[a] * 3 + i) * ndof + conn[b] * 3 + j] +=
                            ke[(a * 3 + i) * 24 + b * 3 + j];
                    }
                }
            }
        }
    }
    // CalculiX native-solid equivalent of the `membrane1` deck: all layer
    // nodes are fixed except the two centre layer nodes (source node 1).
    let centre = solid.elems[0];
    let loaded = [centre[0], centre[4]];
    let mut f = vec![0.0; ndof];
    for &node in &loaded {
        f[node * 3 + 2] -= 0.5e-3;
    }
    let fixed: Vec<usize> = (0..solid.coords.len())
        .filter(|i| !loaded.contains(i))
        .flat_map(|i| [i * 3, i * 3 + 1, i * 3 + 2])
        .collect();
    let u = solve_dense(k, f, &fixed);
    0.5 * (u[loaded[0] * 3 + 2] + u[loaded[1] * 3 + 2])
}

#[test]
fn expanded_membrane1_geometry_matches_calculix_native_solid() {
    // CalculiX 2.23 native-solid deck with the same 32 nodes, 4 C3D8
    // elements, all outer layer nodes fixed and 0.5e-3 on each centre layer
    // node: -7.42502e-6 in the `.frd`.
    let reference = -7.425_02e-6;
    let native = membrane1_centre_deflection(false);
    let expanded = membrane1_centre_deflection(true);
    assert!(
        (native - reference).abs() < 1e-4 * reference.abs(),
        "C3D8 expanded membrane geometry: {native} vs CalculiX {reference}"
    );
    assert_eq!(native.to_bits(), expanded.to_bits());
}

#[test]
fn c3d20r_layer_hourglass_restores_rank() {
    let mat = material();
    let mut coords = hex20_cube();
    // A single composite-shell layer: 0.5 x 0.05 x 0.005 (the `shell3`
    // aspect ratio), not the unit cube.
    for x in &mut coords {
        x[0] *= 0.5;
        x[1] *= 0.05;
        x[2] *= 0.005;
    }
    let ctx = make_ctx(ElementType::C3D20R, &coords, &mat, 1.0);
    let native = element_stiffness(&ctx).unwrap();
    assert_eq!(rank(&native, 60), 48, "native C3D20R rank");
    let monolithic = ExpandedContext::new(ExpandedKind::Shell, 0.005);
    let l_shell = l_stiffness(&ctx, &monolithic).unwrap();
    assert_bitwise(
        &l_shell,
        &native,
        "monolithic Shell C3D20R must stay native",
    );
    assert_eq!(rank(&l_shell, 60), 48);
    let expanded = ExpandedContext::new(ExpandedKind::LayeredShell, 0.005);
    let l = l_stiffness(&ctx, &expanded).unwrap();
    assert_eq!(rank(&l, 60), 54, "stabilised C3D20R layer rank");
    // The added hourglass stiffness must stay a tiny fraction of the native
    // layer scale (the earlier FB parameter with the 1/t derivative produced a
    // ~1000x over-stiff layer).
    let kn = native.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let kd = native
        .iter()
        .zip(&l)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    assert!(
        kd <= 1.0e-5 * kn,
        "layered hourglass stiffness too large: diff/native = {}",
        kd / kn
    );
    // Symmetric and positive on non-rigid fields.
    let scale = l.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    for i in 0..60 {
        for j in 0..60 {
            assert!((l[i * 60 + j] - l[j * 60 + i]).abs() <= 1e-9 * scale);
        }
    }
    let u = affine_u(
        &coords,
        [[1e-3, 0.2e-3, 0.0], [0.3e-3, -0.5e-3, 0.0], [0.0, 0.0, 0.0]],
    );
    let energy: f64 = (0..60)
        .map(|i| (0..60).map(|j| u[i] * l[i * 60 + j] * u[j]).sum::<f64>())
        .sum();
    assert!(energy > 0.0, "constant-strain energy must be positive");
}

#[test]
fn user_normal_builds_shellnor_local_axes() {
    // `*NORMAL` rows of `../test/shellnor.inp`:
    //   1,1,-0.1,1.,0.   -> node 1 (global index 0)
    let axes = local_axes_from_normal([-0.1, 1.0, 0.0]).unwrap();
    let [e1, e2, e3] = axes;
    assert!((e3[0] + 0.1 / (1.0f64 + 0.01).sqrt()).abs() < 1e-12);
    assert!((e3[1] - 1.0 / (1.0f64 + 0.01).sqrt()).abs() < 1e-12);
    // Orthonormal right-handed frame.
    for (a, b) in [(e1, e2), (e1, e3), (e2, e3)] {
        assert!((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).abs() < 1e-12);
    }
    assert!((e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2] - 1.0).abs() < 1e-12);
    // `e3 x e1 = e2` (right-handed).
    let cross = [
        e3[1] * e1[2] - e3[2] * e1[1],
        e3[2] * e1[0] - e3[0] * e1[2],
        e3[0] * e1[1] - e3[1] * e1[0],
    ];
    assert!((cross[0] - e2[0]).abs() < 1e-12);
    // Trace and tensor energy are invariants of the rotation.
    let stress = [10.0, -4.0, 2.0, 3.0, 0.5, -1.0];
    let local = tensor_to_local(stress, &axes, false);
    assert!((local[0] + local[1] + local[2] - (stress[0] + stress[1] + stress[2])).abs() < 1e-10);
    let strain = [1e-3, -2e-3, 3e-4, 4e-4, 5e-5, -6e-5];
    let local_strain = tensor_to_local(strain, &axes, true);
    let e_global = 0.5
        * (stress[0] * strain[0]
            + stress[1] * strain[1]
            + stress[2] * strain[2]
            + stress[3] * strain[3]
            + stress[4] * strain[4]
            + stress[5] * strain[5]);
    let e_local = 0.5
        * (local[0] * local_strain[0]
            + local[1] * local_strain[1]
            + local[2] * local_strain[2]
            + local[3] * local_strain[3]
            + local[4] * local_strain[4]
            + local[5] * local_strain[5]);
    assert!((e_global - e_local).abs() < 1e-12);
}

#[test]
fn shellnor_normals_drive_l_results_axes() {
    let mat = material();
    let coords = hex20_cube();
    let ctx = make_ctx(ElementType::C3D20R, &coords, &mat, 1.0);
    // `*NORMAL` of `../test/shellnor.inp`, element 1 (nodes 1/4/8):
    //   `1,1,-0.1,1.,0.`; absent nodes inherit the geometric normal.
    let normals = [[-0.1, 1.0, 0.0]; 8];
    let expanded = ExpandedContext {
        kind: ExpandedKind::Shell,
        thickness: 0.05,
        normals: Some(&normals),
        nodal_thickness: None,
    };
    let u = affine_u(
        &coords,
        [[1e-3, 0.2e-3, 0.0], [0.3e-3, -0.5e-3, 0.0], [0.0, 0.0, 0.0]],
    );
    let global = l_results(&ctx, &expanded, &u).unwrap();
    let local = l_results_in_user_axes(&ctx, &expanded, &u).unwrap();
    let axes = local_axes_from_normal(expanded.mean_normal().unwrap()).unwrap();
    for (g, l) in global.iter().zip(&local) {
        let expected_stress = tensor_to_local(g.stress, &axes, false);
        let expected_strain = tensor_to_local(g.strain, &axes, true);
        for c in 0..6 {
            assert!(
                (l.stress[c] - expected_stress[c]).abs()
                    <= 1e-10 * expected_stress[c].abs().max(1.0)
            );
            assert!(
                (l.strain[c] - expected_strain[c]).abs()
                    <= 1e-10 * expected_strain[c].abs().max(1.0)
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Condensed expanded membranes (M3D3/M3D4/M3D4R)
// ---------------------------------------------------------------------------

fn membrane_layer_coords(source: &[[f64; 3]], thickness: f64) -> Vec<[f64; 3]> {
    let n = source.len();
    let mut coords = Vec::with_capacity(2 * n);
    for p in source {
        coords.push([p[0], p[1], -0.5 * thickness]);
    }
    for p in source {
        coords.push([p[0], p[1], 0.5 * thickness]);
    }
    coords
}

fn energy(k: &[f64], u: &[f64]) -> f64 {
    0.5 * (0..u.len())
        .map(|i| {
            (0..u.len())
                .map(|j| u[i] * k[i * u.len() + j] * u[j])
                .sum::<f64>()
        })
        .sum::<f64>()
}

#[test]
fn expanded_membrane_constant_strain_patch() {
    let mat = material();
    let t = 0.01;
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let coords = membrane_layer_coords(&source, t);
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let expanded = ExpandedContext::new(ExpandedKind::Membrane, t);
    let eps = 1.0e-3;
    let nu = 0.3;
    let mut u = vec![0.0; 24];
    for (a, src) in source.iter().enumerate() {
        let x = src[0];
        let y = src[1];
        for layer in 0..2 {
            let base = (layer * 4 + a) * 3;
            u[base] = eps * x;
            u[base + 1] = -nu * eps * y;
        }
    }
    let k = l_stiffness(&ctx, &expanded).unwrap();
    let results = l_results(&ctx, &expanded, &u).unwrap();
    let wants = 0.5 * 210_000.0 * eps * eps * t; // area 1
    assert!(
        (energy(&k, &u) - wants).abs() < 1e-10 * wants,
        "membrane energy {} want {wants}",
        energy(&k, &u)
    );
    assert_eq!(results.len(), 4);
    for p in &results {
        assert!((p.strain[0] - eps).abs() < 1e-12);
        assert!((p.strain[1] + nu * eps).abs() < 1e-12);
        assert!((p.stress[0] - 210_000.0 * eps).abs() < 1e-5);
        assert!(p.stress[1].abs() < 1e-5);
        assert!(p.stress[2].abs() < 1e-8);
        assert!(p.stress[3].abs() < 1e-8);
        assert!(p.stress[4].abs() < 1e-8);
        assert!(p.stress[5].abs() < 1e-8);
    }
}

#[test]
fn expanded_membrane_bending_and_transverse_modes_are_free() {
    let mat = material();
    let t = 0.01;
    let source = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let coords = membrane_layer_coords(&source, t);
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let expanded = ExpandedContext::new(ExpandedKind::Membrane, t);
    let k = l_stiffness(&ctx, &expanded).unwrap();
    let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    // Bending: bottom and top move opposite in x.
    let mut u = vec![0.0; 24];
    for a in 0..4 {
        u[a * 3] = 1.0e-4;
        u[(4 + a) * 3] = -1.0e-4;
    }
    assert!(energy(&k, &u).abs() <= 1e-10 * scale * u.iter().map(|x| x * x).sum::<f64>());
    // Transverse mid-surface translation.
    let mut u = vec![0.0; 24];
    for a in 0..8 {
        u[a * 3 + 2] = 1.0e-4;
    }
    assert!(energy(&k, &u).abs() <= 1e-10 * scale * u.iter().map(|x| x * x).sum::<f64>());
    // The relative layer modes are exactly condensed out: the stiffness is
    // symmetric.
    for i in 0..24 {
        for j in 0..24 {
            assert!((k[i * 24 + j] - k[j * 24 + i]).abs() <= 1e-10 * scale);
        }
    }
}

#[test]
fn expanded_membrane_ranks() {
    let mat = material();
    let t = 0.01;
    let quad = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let coords = membrane_layer_coords(&quad, t);
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let expanded = ExpandedContext::new(ExpandedKind::Membrane, t);
    let k = l_stiffness(&ctx, &expanded).unwrap();
    assert_eq!(rank(&k, 24), 5, "M3D4 membrane rank");
    let native = element_stiffness(&ctx).unwrap();
    assert_eq!(rank(&native, 24), 18, "native C3D8R/8 rank changed");

    let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let coords = membrane_layer_coords(&tri, t);
    let ctx = make_ctx(ElementType::C3D6, &coords, &mat, 1.0);
    let k = l_stiffness(&ctx, &expanded).unwrap();
    assert_eq!(rank(&k, 18), 3, "M3D3 membrane rank");
}

#[test]
fn expanded_membrane_does_not_change_native_c3d8() {
    let mat = material();
    let coords = hex8_cube();
    let ctx = make_ctx(ElementType::C3D8, &coords, &mat, 1.0);
    let native = element_stiffness(&ctx).unwrap();
    let expanded = ExpandedContext::new(ExpandedKind::Membrane, 0.01);
    let l = l_stiffness(&ctx, &expanded).unwrap();
    assert_ne!(native, l);
    assert_eq!(rank(&native, 24), 18);
}

#[test]
fn c3d20r_hourglass_projection_removes_spurious_layer_field() {
    let mat = material();
    let coords = hex20_cube();
    let ctx = make_ctx(ElementType::C3D20R, &coords, &mat, 1.0);
    let control = ccx_fem::c3d20r_hourglass_control(&ctx).unwrap();
    assert_eq!(
        control.nmodes, 6,
        "C3D20R cube should have six spurious modes"
    );
    let a = [
        [1.0e-3, 0.2e-3, -0.1e-3],
        [0.3e-3, -0.5e-3, 0.15e-3],
        [-0.2e-3, 0.1e-3, 0.4e-3],
    ];
    let clean = affine_u(&coords, a);
    let mut dirty = clean.clone();
    for (value, mode) in dirty.iter_mut().zip(control.mode(0)) {
        *value += 1.0e3 * mode;
    }
    let expanded = ExpandedContext::new(ExpandedKind::LayeredShell, 0.01);
    let r_clean = ccx_fem::element_results(&ctx, &clean).unwrap();
    let r_l = l_results(&ctx, &expanded, &dirty).unwrap();
    for (x, y) in r_l.iter().zip(&r_clean) {
        for c in 0..6 {
            assert!((x.strain[c] - y.strain[c]).abs() < 1e-10);
            assert!((x.stress[c] - y.stress[c]).abs() < 1e-6);
        }
    }
    // The projection itself removes the mode exactly.
    let mut projected = dirty.clone();
    ccx_fem::project_out_hourglass(&mut projected, &control);
    for m in 0..control.nmodes {
        let dot: f64 = projected
            .iter()
            .zip(control.mode(m))
            .map(|(a, b)| a * b)
            .sum();
        assert!(
            dot.abs() < 1e-8 * projected.iter().map(|v| v * v).sum::<f64>().sqrt(),
            "residual projection {dot}"
        );
    }
}

#[test]
fn c3d20r_user_axes_recovery_is_hourglass_filtered() {
    let mat = material();
    let coords = hex20_cube();
    let ctx = make_ctx(ElementType::C3D20R, &coords, &mat, 1.0);
    let control = ccx_fem::c3d20r_hourglass_control(&ctx).unwrap();
    let a = [
        [1.0e-3, 0.2e-3, -0.1e-3],
        [0.3e-3, -0.5e-3, 0.15e-3],
        [-0.2e-3, 0.1e-3, 0.4e-3],
    ];
    let clean = affine_u(&coords, a);
    let mut dirty = clean.clone();
    for (value, mode) in dirty.iter_mut().zip(control.mode(1)) {
        *value += 5.0e2 * mode;
    }
    let normals = [[0.1, 1.0, 0.0]; 8];
    let expanded = ExpandedContext {
        kind: ExpandedKind::LayeredShell,
        thickness: 0.02,
        normals: Some(&normals),
        nodal_thickness: None,
    };
    let r_clean = l_results_in_user_axes(&ctx, &expanded, &clean).unwrap();
    let r_dirty = l_results_in_user_axes(&ctx, &expanded, &dirty).unwrap();
    for (x, y) in r_clean.iter().zip(&r_dirty) {
        for c in 0..6 {
            assert!((x.stress[c] - y.stress[c]).abs() < 1e-6);
            assert!((x.strain[c] - y.strain[c]).abs() < 1e-10);
        }
    }
}

#[test]
fn layered_c3d20r_stresses_use_each_layer_material() {
    let coords = hex20_cube();
    let epsilon = 1.0e-3;
    let u = affine_u(
        &coords,
        [[epsilon, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
    );
    let mut stresses = Vec::new();
    for young in [210_000.0, 420_000.0] {
        let mut mat = material();
        if let Some(elastic) = &mut mat.elastic {
            elastic.young = young;
        }
        let ctx = make_ctx(ElementType::C3D20R, &coords, &mat, 1.0);
        let expanded = ExpandedContext::new(ExpandedKind::LayeredShell, 0.01);
        let points = l_results(&ctx, &expanded, &u).unwrap();
        assert_eq!(points.len(), 8, "C3D20R layer must expose 8 IPs");
        assert!(
            points
                .iter()
                .all(|p| p.stress.iter().all(|s| s.is_finite()))
        );
        stresses.push(points[0].stress[0]);
    }
    assert!(
        (stresses[1] / stresses[0] - 2.0).abs() < 1e-6,
        "layer stress ratio {} should follow E2/E1",
        stresses[1] / stresses[0]
    );
}
