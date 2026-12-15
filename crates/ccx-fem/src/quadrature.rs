//! Gaussian quadrature rules in the natural coordinates of the element
//! families.
//!
//! The weights already include the Jacobian determinant of the mapping from
//! the reference element to the natural coordinate domain used by
//! [`crate::shape`] (for example `[0,1]^2` for triangles instead of the unit
//! simplex of measure 1/2).
//!
//! Rules follow CalculiX `src/gauss.f`:
//!
//! * [`hex`]: tensor product of 1D Gauss rules on `[-1,1]`;
//! * [`quad`]: tensor product of 1D Gauss rules on `[-1,1]`;
//! * [`tet`]: 1-point (centroid) and 4-point rules;
//! * [`wedge`]: triangle rule times a 1D Gauss rule in zeta;
//! * [`tri`]: 1-, 3- and 7-point triangle rules.

/// A quadrature point: natural coordinates and weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuadPoint {
    /// Natural coordinates `(xi, eta, zeta)`.
    pub point: [f64; 3],
    /// Quadrature weight including the reference-domain measure.
    pub weight: f64,
}

/// 1D Gauss points and weights on `[-1, 1]` for `n = 1, 2, 3`.
fn gauss_1d(n: usize) -> Vec<(f64, f64)> {
    match n {
        1 => vec![(0.0, 2.0)],
        2 => {
            let a = 0.577_350_269_189_625_7;
            vec![(-a, 1.0), (a, 1.0)]
        }
        3 => {
            let a = 0.774_596_669_241_483_4;
            vec![(-a, 5.0 / 9.0), (0.0, 8.0 / 9.0), (a, 5.0 / 9.0)]
        }
        _ => Vec::new(),
    }
}

/// One-dimensional Gauss rule on `[-1, 1]` (`n = 1..3`), exposed for plane
/// edges (the point coordinate is `[u, 0, 0]`).
pub fn line(n: usize) -> Vec<QuadPoint> {
    gauss_1d(n)
        .into_iter()
        .map(|(u, w)| QuadPoint {
            point: [u, 0.0, 0.0],
            weight: w,
        })
        .collect()
}

/// Tensor-product hexahedral rule with `n x n x n` points (`n = 1..3`).
pub fn hex(n: usize) -> Vec<QuadPoint> {
    let g = gauss_1d(n);
    let mut out = Vec::with_capacity(g.len() * g.len() * g.len());
    for &(z, wz) in &g {
        for &(y, wy) in &g {
            for &(x, wx) in &g {
                out.push(QuadPoint {
                    point: [x, y, z],
                    weight: wx * wy * wz,
                });
            }
        }
    }
    out
}

/// Tensor-product quadrilateral rule with `n x n` points (`n = 1..3`).
pub fn quad(n: usize) -> Vec<QuadPoint> {
    let g = gauss_1d(n);
    let mut out = Vec::with_capacity(g.len() * g.len());
    for &(y, wy) in &g {
        for &(x, wx) in &g {
            out.push(QuadPoint {
                point: [x, y, 0.0],
                weight: wx * wy,
            });
        }
    }
    out
}

/// Triangle rule: `n = 1` (centroid), `3` or `7` points. Weights sum to 1/2.
pub fn tri(n: usize) -> Vec<QuadPoint> {
    match n {
        1 => vec![QuadPoint {
            point: [1.0 / 3.0, 1.0 / 3.0, 0.0],
            weight: 0.5,
        }],
        3 => {
            let w = 1.0 / 6.0;
            vec![
                QuadPoint {
                    point: [1.0 / 6.0, 1.0 / 6.0, 0.0],
                    weight: w,
                },
                QuadPoint {
                    point: [2.0 / 3.0, 1.0 / 6.0, 0.0],
                    weight: w,
                },
                QuadPoint {
                    point: [1.0 / 6.0, 2.0 / 3.0, 0.0],
                    weight: w,
                },
            ]
        }
        7 => {
            let a = 0.797_426_985_353_087;
            let b = 0.101_286_507_323_456;
            let c = 0.470_142_064_105_115;
            let d = 0.059_715_871_789_770;
            let wc = 0.112_5;
            let wb = 0.062_969_590_272_413;
            let wd = 0.066_197_076_394_253;
            vec![
                QuadPoint {
                    point: [1.0 / 3.0, 1.0 / 3.0, 0.0],
                    weight: wc,
                },
                QuadPoint {
                    point: [a, b, 0.0],
                    weight: wb,
                },
                QuadPoint {
                    point: [b, a, 0.0],
                    weight: wb,
                },
                QuadPoint {
                    point: [b, b, 0.0],
                    weight: wb,
                },
                QuadPoint {
                    point: [c, d, 0.0],
                    weight: wd,
                },
                QuadPoint {
                    point: [d, c, 0.0],
                    weight: wd,
                },
                QuadPoint {
                    point: [c, c, 0.0],
                    weight: wd,
                },
            ]
        }
        _ => Vec::new(),
    }
}

/// Tetrahedron rule: `n = 1` (centroid) or `4` points. Weights sum to 1/6.
pub fn tet(n: usize) -> Vec<QuadPoint> {
    match n {
        1 => vec![QuadPoint {
            point: [0.25, 0.25, 0.25],
            weight: 1.0 / 6.0,
        }],
        4 => {
            let a = 0.138_196_601_125_011;
            let b = 0.585_410_196_624_968;
            let w = 1.0 / 24.0;
            vec![
                QuadPoint {
                    point: [a, a, a],
                    weight: w,
                },
                QuadPoint {
                    point: [b, a, a],
                    weight: w,
                },
                QuadPoint {
                    point: [a, b, a],
                    weight: w,
                },
                QuadPoint {
                    point: [a, a, b],
                    weight: w,
                },
            ]
        }
        _ => Vec::new(),
    }
}

/// Wedge rule: an `ntri`-point triangle rule in `(xi, eta)` times an
/// `nz`-point 1D Gauss rule in zeta (`zeta in [-1, 1]`).
///
/// Typical choices are `(1, 2)` (2 points, CalculiX `gauss3d7`) and
/// `(3, 3)` (9 points, CalculiX `gauss3d8`). Weights sum to 1.
pub fn wedge(ntri: usize, nz: usize) -> Vec<QuadPoint> {
    let tri_pts = tri(ntri);
    let line = gauss_1d(nz);
    let mut out = Vec::with_capacity(tri_pts.len() * line.len());
    for t in &tri_pts {
        for &(z, wz) in &line {
            out.push(QuadPoint {
                point: [t.point[0], t.point[1], z],
                weight: t.weight * wz,
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sum_w(rule: &[QuadPoint]) -> f64 {
        rule.iter().map(|q| q.weight).sum()
    }

    #[test]
    fn measures_and_degrees() {
        assert!((sum_w(&line(1)) - 2.0).abs() < 1e-14);
        assert!((sum_w(&line(3)) - 2.0).abs() < 1e-14);
        assert!((sum_w(&hex(1)) - 8.0).abs() < 1e-14);
        assert!((sum_w(&hex(2)) - 8.0).abs() < 1e-14);
        assert!((sum_w(&hex(3)) - 8.0).abs() < 1e-14);
        assert!((sum_w(&quad(1)) - 4.0).abs() < 1e-14);
        assert!((sum_w(&quad(2)) - 4.0).abs() < 1e-14);
        assert!((sum_w(&quad(3)) - 4.0).abs() < 1e-14);
        assert!((sum_w(&tri(1)) - 0.5).abs() < 1e-14);
        assert!((sum_w(&tri(3)) - 0.5).abs() < 1e-14);
        assert!((sum_w(&tri(7)) - 0.5).abs() < 1e-14);
        assert!((sum_w(&tet(1)) - 1.0 / 6.0).abs() < 1e-14);
        assert!((sum_w(&tet(4)) - 1.0 / 6.0).abs() < 1e-14);
        assert!((sum_w(&wedge(1, 2)) - 1.0).abs() < 1e-14);
        assert!((sum_w(&wedge(3, 3)) - 1.0).abs() < 1e-14);
    }

    #[test]
    fn integrates_polynomials() {
        // Volume of the unit tet is 1/6; the 1-point rule is exact for
        // linears, the 4-point rule for quadratics.
        let vol: f64 = tet(1).iter().map(|q| q.weight).sum();
        assert!((vol - 1.0 / 6.0).abs() < 1e-15);
        // Integral of xi over the triangle (reference measure 1/2) is 1/6.
        let xi: f64 = tri(3).iter().map(|q| q.weight * q.point[0]).sum();
        assert!((xi - 1.0 / 6.0).abs() < 1e-15);
        // Integral of xi^2 over the triangle is 1/12.
        let xi2: f64 = tri(7)
            .iter()
            .map(|q| q.weight * q.point[0] * q.point[0])
            .sum();
        assert!((xi2 - 1.0 / 12.0).abs() < 1e-14);
        // Integral of xi^2 over the tetrahedron is 1/60.
        let tx2: f64 = tet(4)
            .iter()
            .map(|q| q.weight * q.point[0] * q.point[0])
            .sum();
        assert!((tx2 - 1.0 / 60.0).abs() < 1e-14);
    }
}
