//! Hourglass stabilisation acceptance tests.
//!
//! * rank of every reduced family (no spurious zero mode beyond rigid body);
//! * patch test already lives in `tests/patch.rs` (distorted reduced cases
//!   included);
//! * hourglass energy positive and bounded;
//! * bending cantilever convergence (no locking), reduced vs full
//!   integration and against Euler–Bernoulli.

mod common;

use ccx_fem::{element_results, element_stiffness, pressure_vector};
use ccx_model::{ElementType, FaceLabel};
use common::*;

// ---------------------------------------------------------------------------
// Dense assembly / solve helpers
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct Model2 {
    coords: Vec<[f64; 3]>,
    elems: Vec<Vec<usize>>,
    etype: ElementType,
}

impl Model2 {
    fn new(coords: Vec<[f64; 3]>, elems: Vec<Vec<usize>>, etype: ElementType) -> Self {
        Self {
            coords,
            elems,
            etype,
        }
    }

    fn ndof(&self) -> usize {
        2 * self.coords.len()
    }

    fn stiffness(&self, mat: &ccx_model::Material) -> Vec<f64> {
        let n = self.ndof();
        let mut k = vec![0.0; n * n];
        for conn in &self.elems {
            let local: Vec<[f64; 3]> = conn.iter().map(|&i| self.coords[i]).collect();
            let ctx = make_ctx(self.etype.clone(), &local, mat, 1.0);
            let ke = element_stiffness(&ctx).unwrap();
            let nd = conn.len() * 2;
            for a in 0..conn.len() {
                for i in 0..2 {
                    let gi = conn[a] * 2 + i;
                    for b in 0..conn.len() {
                        for j in 0..2 {
                            let gj = conn[b] * 2 + j;
                            k[gi * n + gj] += ke[(a * 2 + i) * nd + (b * 2 + j)];
                        }
                    }
                }
            }
        }
        k
    }
}

/// 2-D cantilever mesh.  `order` is 1 (quad4) or 2 (quad8).  Length `l`,
/// height `h`, `nx` elements along the length and `ny` through the height
/// (for `order == 2`, `ny` is ignored and one quadratic element is used).
fn mesh2_cantilever(order: usize, nx: usize, ny: usize, l: f64, h: f64) -> Model2 {
    let (etype, ncols, nrows) = if order == 1 {
        (ElementType::CPS4R, nx + 1, ny + 1)
    } else {
        (ElementType::CPS8R, 2 * nx + 1, 3)
    };
    let mut coords = Vec::with_capacity(ncols * nrows);
    for r in 0..nrows {
        for c in 0..ncols {
            let x = l * c as f64 / (ncols - 1) as f64;
            let y = h * r as f64 / (nrows - 1) as f64;
            coords.push([x, y, 0.0]);
        }
    }
    let idx = |r: usize, c: usize| r * ncols + c;
    let mut elems = Vec::with_capacity(nx);
    match order {
        1 => {
            // nrows == 3: two rows of quad4 elements, each element spans one
            // column and one row.
            for c in 0..nx {
                for r in 0..(nrows - 1) {
                    elems.push(vec![
                        idx(r, c),
                        idx(r, c + 1),
                        idx(r + 1, c + 1),
                        idx(r + 1, c),
                    ]);
                }
            }
        }
        _ => {
            // One Q8 element per column, with the midside row at y=h/2.
            for c in 0..nx {
                let c0 = 2 * c;
                let c1 = 2 * c + 2;
                elems.push(vec![
                    idx(0, c0),
                    idx(0, c1),
                    idx(2, c1),
                    idx(2, c0),
                    idx(0, c0 + 1),
                    idx(1, c1),
                    idx(2, c0 + 1),
                    idx(1, c0),
                ]);
            }
        }
    }

    // Drop grid nodes that no element references (the odd columns of the
    // midside row in the Q8 mesh) and renumber.
    let mut used = vec![false; coords.len()];
    for conn in &elems {
        for &n in conn {
            used[n] = true;
        }
    }
    let mut remap = vec![usize::MAX; coords.len()];
    let mut compact = Vec::new();
    for (old, &u) in used.iter().enumerate() {
        if u {
            remap[old] = compact.len();
            compact.push(coords[old]);
        }
    }
    for conn in &mut elems {
        for n in conn.iter_mut() {
            *n = remap[*n];
        }
    }
    Model2::new(compact, elems, etype)
}

fn solve(mut k: Vec<f64>, mut f: Vec<f64>, fixed: &[usize]) -> Vec<f64> {
    let n = f.len();
    // Zero the constrained rows/columns and put a unit diagonal.
    for &d in fixed {
        for j in 0..n {
            k[d * n + j] = 0.0;
            k[j * n + d] = 0.0;
        }
        k[d * n + d] = 1.0;
        f[d] = 0.0;
    }
    // Dense Gauss elimination with partial pivoting.
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if k[r * n + col].abs() > k[piv * n + col].abs() {
                piv = r;
            }
        }
        assert!(k[piv * n + col].abs() > 1e-12, "singular system at {col}");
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

fn tip_deflection(model: &Model2, mat: &ccx_model::Material, load: f64) -> f64 {
    let n = model.ndof();
    let k = model.stiffness(mat);
    let mut f = vec![0.0; n];
    // Tip nodes are those at x = max.
    let xmax = model.coords.iter().map(|c| c[0]).fold(0.0_f64, f64::max);
    let tip: Vec<usize> = (0..model.coords.len())
        .filter(|&i| (model.coords[i][0] - xmax).abs() < 1e-12)
        .collect();
    // Apply the total load at the mid-height tip node.
    let (ymin, ymax) = tip.iter().fold((f64::MAX, f64::MIN), |(lo, hi), &i| {
        (lo.min(model.coords[i][1]), hi.max(model.coords[i][1]))
    });
    let ymid = 0.5 * (ymin + ymax);
    let target = tip
        .iter()
        .copied()
        .min_by(|&a, &b| {
            (model.coords[a][1] - ymid)
                .abs()
                .total_cmp(&(model.coords[b][1] - ymid).abs())
        })
        .unwrap();
    f[target * 2 + 1] = load;

    let fixed: Vec<usize> = (0..model.coords.len())
        .filter(|&i| model.coords[i][0].abs() < 1e-12)
        .flat_map(|i| [i * 2, i * 2 + 1])
        .collect();
    let u = solve(k, f, &fixed);
    u[target * 2 + 1].abs()
}

// ---------------------------------------------------------------------------
// Rank and energy
// ---------------------------------------------------------------------------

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

fn assert_rank(etype: ElementType, coords: &[[f64; 3]], dofs: usize, want: usize) {
    let mat = material();
    let ctx = make_ctx(etype.clone(), coords, &mat, 1.0);
    let k = element_stiffness(&ctx).unwrap();
    let n = coords.len() * dofs;
    assert_eq!(rank(&k, n), want, "{etype:?}: rank");
}

#[test]
fn stabilized_reduced_families_have_no_spurious_zero_modes() {
    // CalculiX stabilises `C3D8R` directly and `CPS4R`/`CPE4R` through their
    // `C3D8R` expansion, so these recover the full rank.
    assert_rank(ElementType::C3D8R, &hex8_cube(), 3, 18);
    assert_rank(ElementType::C3D8R, &hex8_distorted(), 3, 18);
    assert_rank(ElementType::CPS4R, &quad4_unit(), 2, 5);
    assert_rank(ElementType::CPE4R, &quad4_unit(), 2, 5);
    assert_rank(ElementType::CPS4R, &quad4_distorted(), 2, 5);
}

/// `CPS8R`/`CPE8R` expand to `C3D20R` in CalculiX, which is *not* given an
/// hourglass term by `e_c3d.f`.  The 2x2-reduced eight-node quadrilateral
/// therefore keeps its single spurious zero-energy mode: rank `ndof - 4`
/// (three rigid-body modes plus one hourglass mode) instead of `ndof - 3`.
#[test]
fn unstabilized_quad8_reduced_keeps_one_spurious_mode() {
    assert_rank(ElementType::CPS8R, &quad8_unit(), 2, 12);
    assert_rank(ElementType::CPE8R, &quad8_unit(), 2, 12);
    assert_rank(ElementType::CPS8R, &quad8_distorted(), 2, 12);
    assert_rank(ElementType::CPE8R, &quad8_distorted(), 2, 12);
}

/// Random displacement fields with the rigid-body part removed must have
/// positive, bounded energy: no zero-energy hourglass combination survives.
#[test]
fn hourglass_energy_positive_and_bounded() {
    let mat = material();
    let cases = [
        (ElementType::C3D8R, hex8_cube(), 3usize),
        (ElementType::C3D8R, hex8_distorted(), 3),
        (ElementType::CPS4R, quad4_unit(), 2),
        (ElementType::CPS4R, quad4_distorted(), 2),
    ];
    let mut seed = 0x1234_5678_9abc_def0u64;
    for (etype, coords, dofs) in cases {
        let ctx = make_ctx(etype.clone(), &coords, &mat, 1.0);
        let k = element_stiffness(&ctx).unwrap();
        let n = coords.len() * dofs;
        let scale = k.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
        for _ in 0..8 {
            let mut u = vec![0.0; n];
            for v in &mut u {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                *v = (seed as f64 / u64::MAX as f64) - 0.5;
            }
            project_rigid(&mut u, &coords, dofs);
            let norm2: f64 = u.iter().map(|x| x * x).sum();
            let energy: f64 = (0..n)
                .map(|i| (0..n).map(|j| u[i] * k[i * n + j] * u[j]).sum::<f64>())
                .sum();
            assert!(
                energy > 1e-10 * scale * norm2,
                "{etype:?}: zero-energy field (energy {energy:.3e})"
            );
            assert!(
                energy < 10.0 * scale * norm2,
                "{etype:?}: unbounded hourglass energy {energy:.3e}"
            );
        }
        // Patch-test check on the reduced result: constant strain unchanged.
        let a = [[1e-3, 0.2e-3, 0.0], [0.3e-3, -0.5e-3, 0.0], [0.0, 0.0, 0.0]];
        let u = affine_u(&coords, a, dofs);
        let res = element_results(&ctx, &u).unwrap();
        let want = strain_from_a(a);
        for ip in &res {
            for c in 0..3 {
                let scale_s = want.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(1e-12);
                assert!(
                    (ip.strain[c] - want[c]).abs() < 1e-9 * scale_s,
                    "{etype:?}: patch strain[{c}]={} want {}",
                    ip.strain[c],
                    want[c]
                );
            }
        }
    }
}

fn project_rigid(u: &mut [f64], coords: &[[f64; 3]], dofs: usize) {
    let n = u.len();
    let mut modes: Vec<Vec<f64>> = Vec::new();
    for c in 0..dofs {
        let mut m = vec![0.0; n];
        for node in 0..coords.len() {
            m[node * dofs + c] = 1.0;
        }
        modes.push(m);
    }
    if dofs == 2 {
        let mut m = vec![0.0; n];
        for (node, x) in coords.iter().enumerate() {
            m[node * 2] = -x[1];
            m[node * 2 + 1] = x[0];
        }
        modes.push(m);
    } else {
        for axis in 0..3 {
            let mut m = vec![0.0; n];
            for (node, x) in coords.iter().enumerate() {
                let (i, j) = match axis {
                    0 => (1, 2),
                    1 => (2, 0),
                    _ => (0, 1),
                };
                m[node * 3 + i] = -x[j];
                m[node * 3 + j] = x[i];
            }
            modes.push(m);
        }
    }
    for mode in modes {
        let nn: f64 = mode.iter().map(|x| x * x).sum();
        let dot: f64 = u.iter().zip(&mode).map(|(a, b)| a * b).sum();
        for (a, b) in u.iter_mut().zip(&mode) {
            *a -= dot / nn * b;
        }
    }
}

// ---------------------------------------------------------------------------
// Reference regression: `test/planestress` (CPS8R)
// ---------------------------------------------------------------------------

/// The four-element CPS8R plate of `test/planestress.inp` under the deck's
/// boundary conditions and edge pressure.  CalculiX reports a uniform
/// `sxx = 100` at every integration point and `u_x(node 21) = 3.571429e-4`;
/// this is the regression the erroneous `CPS8R` hourglass term broke.
#[test]
fn planestress_cps8r_reports_uniform_stress() {
    // Node coordinates and connectivity exactly as in `test/planestress.inp`
    // (1-based deck indices converted to 0-based here).
    let coords: Vec<[f64; 3]> = [
        (-7.45058e-9, -7.45058e-9),
        (5.0e-1, -7.45058e-9),
        (5.0e-1, 5.0e-1),
        (-7.45058e-9, 5.0e-1),
        (2.5e-1, -7.45058e-9),
        (5.0e-1, 2.5e-1),
        (2.5e-1, 5.0e-1),
        (-7.45058e-9, 2.5e-1),
        (5.0e-1, 1.0),
        (-7.45058e-9, 1.0),
        (5.0e-1, 7.5e-1),
        (2.5e-1, 1.0),
        (-7.45058e-9, 7.5e-1),
        (1.0, -7.45058e-9),
        (1.0, 5.0e-1),
        (7.5e-1, -7.45058e-9),
        (1.0, 2.5e-1),
        (7.5e-1, 5.0e-1),
        (1.0, 1.0),
        (1.0, 7.5e-1),
        (7.5e-1, 1.0),
    ]
    .iter()
    .map(|&(x, y)| [x, y, 0.0])
    .collect();
    let elems: [[usize; 8]; 4] = [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [3, 2, 8, 9, 6, 10, 11, 12],
        [1, 13, 14, 2, 15, 16, 17, 5],
        [2, 14, 18, 8, 17, 19, 20, 10],
    ];

    let mat = material();
    let thickness = 0.01;
    let n = coords.len() * 2;
    let mut k = vec![0.0; n * n];
    let mut f = vec![0.0; n];
    for (e, conn) in elems.iter().enumerate() {
        let local: Vec<[f64; 3]> = conn.iter().map(|&i| coords[i]).collect();
        let ctx = make_ctx(ElementType::CPS8R, &local, &mat, thickness);
        let ke = element_stiffness(&ctx).unwrap();
        for a in 0..8 {
            for i in 0..2 {
                let gi = conn[a] * 2 + i;
                for b in 0..8 {
                    for j in 0..2 {
                        let gj = conn[b] * 2 + j;
                        k[gi * n + gj] += ke[(a * 2 + i) * 16 + (b * 2 + j)];
                    }
                }
            }
        }
        // `*DLOAD`: elements 3 and 4 carry `P2, -100` on their right edge.
        if e >= 2 {
            let load = pressure_vector(&ctx, FaceLabel::P(2), -100.0).unwrap();
            for a in 0..8 {
                for i in 0..2 {
                    f[conn[a] * 2 + i] += load[a * 2 + i];
                }
            }
        }
    }

    // `Nfixx,1,1` on nodes 1, 4, 8, 10, 13 and `4,2,2`.
    let mut fixed: Vec<usize> = [0usize, 3, 7, 9, 12].iter().map(|&i| i * 2).collect();
    fixed.push(3 * 2 + 1);
    let u = solve(k, f, &fixed);

    // `test/planestress.dat.ref`, node 21.
    assert_close(u[20 * 2], 3.571_429e-4, 1.0, 1.0e-5, "u_x(node 21)");
    assert_close(u[20 * 2 + 1], -7.142_857e-5, 1.0, 1.0e-5, "u_y(node 21)");

    for (e, conn) in elems.iter().enumerate() {
        let local: Vec<[f64; 3]> = conn.iter().map(|&i| coords[i]).collect();
        let ctx = make_ctx(ElementType::CPS8R, &local, &mat, thickness);
        let local_u: Vec<f64> = conn
            .iter()
            .flat_map(|&i| [u[i * 2], u[i * 2 + 1]])
            .collect();
        let results = element_results(&ctx, &local_u).unwrap();
        for (ip, result) in results.iter().enumerate() {
            assert_close(
                result.stress[0],
                100.0,
                100.0,
                1.0e-3,
                &format!("element {} ip {} sxx", e + 1, ip + 1),
            );
            assert_close(
                result.stress[1],
                0.0,
                100.0,
                1.0e-3,
                &format!("element {} ip {} syy", e + 1, ip + 1),
            );
            assert_close(
                result.stress[3],
                0.0,
                100.0,
                1.0e-3,
                &format!("element {} ip {} sxy", e + 1, ip + 1),
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Cantilever benchmarks
// ---------------------------------------------------------------------------

fn euler_bernoulli_deflection(load: f64, l: f64, h: f64, thickness: f64, young: f64) -> f64 {
    let inertia = thickness * h.powi(3) / 12.0;
    load * l.powi(3) / (3.0 * young * inertia)
}

#[test]
fn cantilever_quad4_reduced_does_not_lock() {
    let mat = material();
    let (l, h, load) = (10.0, 1.0, 1.0);
    let exact = euler_bernoulli_deflection(load, l, h, 1.0, 210_000.0);

    let reduced = mesh2_cantilever(1, 12, 4, l, h);
    let mut full = reduced.clone();
    full.etype = ElementType::CPS4;
    let d_red = tip_deflection(&reduced, &mat, load);
    let d_full = tip_deflection(&full, &mat, load);
    let d_coarse = tip_deflection(&mesh2_cantilever(1, 6, 2, l, h), &mat, load);
    let d_fine = tip_deflection(&mesh2_cantilever(1, 24, 8, l, h), &mat, load);

    println!(
        "quad4 exact={exact:.6e} coarse={d_coarse:.6e} medium={d_red:.6e} fine={d_fine:.6e} full={d_full:.6e}"
    );
    // h-refinement (both directions, fixed aspect ratio) converges towards
    // the beam solution.
    assert!(
        (d_red - exact).abs() < (d_coarse - exact).abs(),
        "Q4R medium is not closer than coarse: {d_coarse} -> {d_red}, exact {exact}"
    );
    assert!(
        (d_fine - exact).abs() < (d_red - exact).abs(),
        "Q4R fine is not closer than medium: {d_red} -> {d_fine}, exact {exact}"
    );
    // Reduced Q4 must not lock: it is more flexible than the fully
    // integrated element and remains within a coarse-mesh band around the
    // beam solution.
    assert!(
        d_red > 0.95 * exact && d_red < 1.35 * exact,
        "reduced Q4 deflection {d_red} not within 5/35% of {exact}"
    );
    assert!(
        d_red > d_full,
        "reduced Q4 ({d_red}) should be more flexible than full ({d_full})"
    );
    assert!(
        d_full < d_red,
        "full Q4 locks as expected: {d_full} vs reduced {d_red}"
    );
}

#[test]
fn cantilever_quad8_reduced_matches_full() {
    let mat = material();
    let (l, h, load) = (10.0, 1.0, 1.0);
    let exact = euler_bernoulli_deflection(load, l, h, 1.0, 210_000.0);

    let reduced = mesh2_cantilever(2, 8, 1, l, h);
    let mut full = reduced.clone();
    full.etype = ElementType::CPS8;
    let d_red = tip_deflection(&reduced, &mat, load);
    let d_full = tip_deflection(&full, &mat, load);

    println!("quad8 exact={exact:.6e} reduced={d_red:.6e} full={d_full:.6e}");
    assert!(
        (d_red - d_full).abs() < 0.03 * d_full,
        "Q8R and Q8 differ by more than 3%: {d_red} vs {d_full}"
    );
    assert!(
        d_red > 0.95 * exact && d_red < 1.10 * exact,
        "Q8R deflection {d_red} not within 5/10% of {exact}"
    );
}

// ---------------------------------------------------------------------------
// 3-D brick cantilever
// ---------------------------------------------------------------------------

struct Model3 {
    coords: Vec<[f64; 3]>,
    elems: Vec<Vec<usize>>,
    etype: ElementType,
}

impl Model3 {
    fn ndof(&self) -> usize {
        3 * self.coords.len()
    }

    fn stiffness(&self, mat: &ccx_model::Material) -> Vec<f64> {
        let n = self.ndof();
        let mut k = vec![0.0; n * n];
        for conn in &self.elems {
            let local: Vec<[f64; 3]> = conn.iter().map(|&i| self.coords[i]).collect();
            let ctx = make_ctx(self.etype.clone(), &local, mat, 1.0);
            let ke = element_stiffness(&ctx).unwrap();
            let nd = conn.len() * 3;
            for a in 0..conn.len() {
                for i in 0..3 {
                    let gi = conn[a] * 3 + i;
                    for b in 0..conn.len() {
                        for j in 0..3 {
                            let gj = conn[b] * 3 + j;
                            k[gi * n + gj] += ke[(a * 3 + i) * nd + (b * 3 + j)];
                        }
                    }
                }
            }
        }
        k
    }
}

fn mesh3_cantilever(nx: usize, ny: usize, nz: usize, l: f64, h: f64, t: f64) -> Model3 {
    let (ncols, nrows, nlayers) = (nx + 1, ny + 1, nz + 1);
    let node = |i: usize, j: usize, k: usize| (k * nrows + j) * ncols + i;
    let mut coords = Vec::with_capacity(ncols * nrows * nlayers);
    for k in 0..nlayers {
        for j in 0..nrows {
            for i in 0..ncols {
                coords.push([
                    l * i as f64 / nx as f64,
                    h * j as f64 / ny as f64,
                    t * k as f64 / nz as f64,
                ]);
            }
        }
    }
    let mut elems = Vec::with_capacity(nx * ny * nz);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                elems.push(vec![
                    node(i, j, k),
                    node(i + 1, j, k),
                    node(i + 1, j + 1, k),
                    node(i, j + 1, k),
                    node(i, j, k + 1),
                    node(i + 1, j, k + 1),
                    node(i + 1, j + 1, k + 1),
                    node(i, j + 1, k + 1),
                ]);
            }
        }
    }
    Model3 {
        coords,
        elems,
        etype: ElementType::C3D8R,
    }
}

fn tip_deflection3(model: &Model3, mat: &ccx_model::Material, load: f64) -> f64 {
    let n = model.ndof();
    let k = model.stiffness(mat);
    let mut f = vec![0.0; n];
    let xmax = model.coords.iter().map(|c| c[0]).fold(0.0_f64, f64::max);
    let (ymin, ymax) = model
        .coords
        .iter()
        .filter(|c| (c[0] - xmax).abs() < 1e-12)
        .fold((f64::MAX, f64::MIN), |(lo, hi), c| {
            (lo.min(c[1]), hi.max(c[1]))
        });
    let (zmin, zmax) = model
        .coords
        .iter()
        .filter(|c| (c[0] - xmax).abs() < 1e-12)
        .fold((f64::MAX, f64::MIN), |(lo, hi), c| {
            (lo.min(c[2]), hi.max(c[2]))
        });
    let ymid = 0.5 * (ymin + ymax);
    let zmid = 0.5 * (zmin + zmax);
    let target = (0..model.coords.len())
        .filter(|&i| (model.coords[i][0] - xmax).abs() < 1e-12)
        .min_by(|&a, &b| {
            let da = (model.coords[a][1] - ymid).abs() + (model.coords[a][2] - zmid).abs();
            let db = (model.coords[b][1] - ymid).abs() + (model.coords[b][2] - zmid).abs();
            da.total_cmp(&db)
        })
        .unwrap();
    f[target * 3 + 1] = load;

    let fixed: Vec<usize> = (0..model.coords.len())
        .filter(|&i| model.coords[i][0].abs() < 1e-12)
        .flat_map(|i| [i * 3, i * 3 + 1, i * 3 + 2])
        .collect();
    let u = solve(k, f, &fixed);
    u[target * 3 + 1].abs()
}

#[test]
fn cantilever_brick_reduced_does_not_lock() {
    let mat = material();
    let (l, h, t, load) = (10.0, 1.0, 1.0, 1.0);
    let exact = euler_bernoulli_deflection(load, l, h, t, 210_000.0);
    let reduced = mesh3_cantilever(8, 2, 2, l, h, t);
    let full = Model3 {
        coords: reduced.coords.clone(),
        elems: reduced.elems.clone(),
        etype: ElementType::C3D8,
    };
    let d_red = tip_deflection3(&reduced, &mat, load);
    let d_full = tip_deflection3(&full, &mat, load);
    let d_coarse = tip_deflection3(&mesh3_cantilever(4, 1, 1, l, h, t), &mat, load);
    let d_fine = tip_deflection3(&mesh3_cantilever(12, 3, 3, l, h, t), &mat, load);

    println!(
        "brick exact={exact:.6e} coarse={d_coarse:.6e} medium={d_red:.6e} fine={d_fine:.6e} full={d_full:.6e}"
    );
    assert!(
        (d_red - exact).abs() < (d_coarse - exact).abs(),
        "C3D8R medium is not closer than coarse: {d_coarse} -> {d_red}, exact {exact}"
    );
    assert!(
        (d_fine - exact).abs() < (d_red - exact).abs(),
        "C3D8R fine is not closer than medium: {d_red} -> {d_fine}, exact {exact}"
    );
    assert!(
        d_red > 0.85 * exact && d_red < 1.40 * exact,
        "C3D8R deflection {d_red} not within 15/40% of {exact}"
    );
    assert!(
        d_red > d_full,
        "C3D8R ({d_red}) should be more flexible than full C3D8 ({d_full})"
    );
}
