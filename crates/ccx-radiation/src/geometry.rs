//! Planar patch geometry: area, centroid, normal, triangulation, area-uniform
//! sampling and ray/triangle intersection.
//!
//! The conventions follow `../src/geomview.f`:
//!
//! * a patch is a planar polygon, triangulated as a fan from its first
//!   vertex;
//! * the normal is `(p2 - p1) x (p3 - p1)` for a triangle, i.e. the usual
//!   right-hand rule applied to the vertex order (CalculiX `e3` in
//!   `geomview.f`), so the **vertex order defines the emitting side**;
//! * degenerate triangles (area `< 1e-20`) are dropped, exactly like
//!   `geomview.f` does.

use crate::error::RadiationError;
use crate::rng::Rng;

/// Maximum out-of-plane deviation, relative to the patch size, accepted as
/// "planar".
const PLANARITY_TOLERANCE: f64 = 1e-6;
/// A patch whose area is below this fraction of its squared size is treated
/// as degenerate (sliver).
const RELATIVE_AREA_TOLERANCE: f64 = 1e-12;
/// Barycentric/edge tolerance of the ray-triangle test.
const INTERSECTION_TOLERANCE: f64 = 1e-12;

/// Dot product.
pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a - b`.
pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a + b`.
pub(crate) fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `s * a`.
pub(crate) fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// Cross product.
pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean norm.
pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Unit vector; `None` for the zero vector.
pub(crate) fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if n > 0.0 && n.is_finite() {
        Some(scale(a, 1.0 / n))
    } else {
        None
    }
}

/// One triangle of the fan triangulation.
#[derive(Debug, Clone)]
pub(crate) struct Triangle {
    /// Vertex positions.
    pub p: [[f64; 3]; 3],
    /// Triangle area.
    pub area: f64,
}

/// `(p0, p1, p2, area)` of a fan triangle.
type FanTriangle = ([f64; 3], [f64; 3], [f64; 3], f64);

/// Triangulated, validated planar patch.
#[derive(Debug, Clone)]
pub(crate) struct PatchGeometry {
    /// Original polygon vertices.
    pub coords: Vec<[f64; 3]>,
    /// Fan triangulation (all triangles share `coords[0]`).
    pub triangles: Vec<Triangle>,
    /// Total patch area.
    pub area: f64,
    /// Area centroid.
    pub centroid: [f64; 3],
    /// Unit normal defined by the vertex order.
    pub normal: [f64; 3],
    /// In-plane unit vector along the first edge.
    pub basis_u: [f64; 3],
    /// In-plane unit vector `normal x basis_u`.
    pub basis_v: [f64; 3],
    /// Characteristic patch size (largest vertex distance from the centroid).
    pub size: f64,
}

impl PatchGeometry {
    /// Validates a polygon and builds its triangulation.
    ///
    /// `patch` is only used for error messages.
    pub(crate) fn new(patch: usize, coords: &[[f64; 3]]) -> Result<Self, RadiationError> {
        if coords.len() < 3 {
            return Err(RadiationError::DegeneratePatch {
                patch,
                reason: "fewer than three vertices",
            });
        }
        for p in coords {
            if !p.iter().all(|c| c.is_finite()) {
                return Err(RadiationError::NonFiniteCoordinate { patch });
            }
        }

        // Area vector of the fan around the first vertex (Newell / cross
        // product form used by geomview.f).
        let origin = coords[0];
        let mut area_vector = [0.0; 3];
        let mut fan: Vec<FanTriangle> = Vec::new();
        for i in 1..coords.len() - 1 {
            let a = sub(coords[i], origin);
            let b = sub(coords[i + 1], origin);
            let c = cross(a, b);
            area_vector = add(area_vector, c);
            let tri_area = 0.5 * norm(c);
            if tri_area > 1e-20 && tri_area.is_finite() {
                fan.push((origin, coords[i], coords[i + 1], tri_area));
            }
        }

        let two_area = norm(area_vector);
        if two_area <= 0.0 || !two_area.is_finite() {
            return Err(RadiationError::ZeroArea { patch });
        }
        let area = 0.5 * two_area;

        // Characteristic size and centroid.  The centroid of the fan
        // triangles weighted by their area is exact for a planar polygon.
        let mut centroid = [0.0; 3];
        let mut size = 0.0f64;
        let mut weight = 0.0;
        for (p0, p1, p2, tri_area) in &fan {
            centroid = add(centroid, scale(add(add(*p0, *p1), *p2), *tri_area / 3.0));
            weight += *tri_area;
        }
        if weight > 0.0 {
            centroid = scale(centroid, 1.0 / weight);
        } else {
            centroid = scale(origin, 1.0);
        }
        for p in coords {
            size = size.max(norm(sub(*p, centroid)));
        }
        if size <= 0.0 || !size.is_finite() {
            return Err(RadiationError::ZeroArea { patch });
        }
        if area < RELATIVE_AREA_TOLERANCE * size * size {
            return Err(RadiationError::DegeneratePatch {
                patch,
                reason: "surface area is negligible",
            });
        }

        // Unit normal.
        let normal = normalize(area_vector).ok_or(RadiationError::ZeroArea { patch })?;

        // Planarity.
        let deviation = coords
            .iter()
            .map(|p| dot(sub(*p, centroid), normal).abs())
            .fold(0.0f64, f64::max);
        if deviation > PLANARITY_TOLERANCE * size {
            return Err(RadiationError::NonPlanarPatch { patch, deviation });
        }

        // In-plane basis: the first non-degenerate edge.
        let mut basis_u = None;
        for p in coords.iter().skip(1) {
            if let Some(u) = normalize(sub(*p, origin)) {
                basis_u = Some(u);
                break;
            }
        }
        let basis_u = basis_u.ok_or(RadiationError::ZeroArea { patch })?;
        let basis_v = cross(normal, basis_u);

        let triangles = fan
            .into_iter()
            .map(|(p0, p1, p2, tri_area)| Triangle {
                p: [p0, p1, p2],
                area: tri_area,
            })
            .collect();

        Ok(Self {
            coords: coords.to_vec(),
            triangles,
            area,
            centroid,
            normal,
            basis_u,
            basis_v,
            size,
        })
    }

    /// Draws a point uniformly by area on the patch.
    pub(crate) fn sample_point(&self, rng: &mut Rng) -> [f64; 3] {
        let target = rng.next_f64() * self.area;
        let mut acc = 0.0;
        let mut chosen = self.triangles.len() - 1;
        for (idx, tri) in self.triangles.iter().enumerate() {
            acc += tri.area;
            if target <= acc {
                chosen = idx;
                break;
            }
        }
        let tri = &self.triangles[chosen];
        let u1 = rng.next_f64();
        let u2 = rng.next_f64();
        let s = u1.sqrt();
        let wa = 1.0 - s;
        let wb = s * (1.0 - u2);
        let wc = s * u2;
        add(
            add(scale(tri.p[0], wa), scale(tri.p[1], wb)),
            scale(tri.p[2], wc),
        )
    }

    /// Samples a cosine-weighted direction in the hemisphere about the patch
    /// normal (Lambert's cosine law).
    pub(crate) fn sample_direction(&self, rng: &mut Rng) -> [f64; 3] {
        let u1 = rng.next_f64();
        let u2 = rng.next_f64();
        let r = u1.sqrt();
        let phi = std::f64::consts::TAU * u2;
        let local = [r * phi.cos(), r * phi.sin(), (1.0 - u1).max(0.0).sqrt()];
        normalize(add(
            add(scale(self.basis_u, local[0]), scale(self.basis_v, local[1])),
            scale(self.normal, local[2]),
        ))
        .unwrap_or(self.normal)
    }

    /// Returns the patch local coordinates `(u, v)` of a point.
    pub(crate) fn local_coords(&self, point: [f64; 3]) -> [f64; 2] {
        let d = sub(point, self.centroid);
        [dot(d, self.basis_u), dot(d, self.basis_v)]
    }

    /// Ray/segment intersection with one triangle.
    ///
    /// Returns the ray parameter `t > 0` of the intersection, or `None`.
    /// Implements the double sided Möller-Trumbore test; the caller decides
    /// whether the hit is on the emitting side of the target.
    pub(crate) fn ray_triangle(origin: [f64; 3], dir: [f64; 3], tri: &Triangle) -> Option<f64> {
        let [a, b, c] = tri.p;
        let e1 = sub(b, a);
        let e2 = sub(c, a);
        let pv = cross(dir, e2);
        let det = dot(e1, pv);
        if det.abs() <= f64::MIN_POSITIVE {
            return None;
        }
        let inv_det = 1.0 / det;
        let tv = sub(origin, a);
        let u = dot(tv, pv) * inv_det;
        if !(-INTERSECTION_TOLERANCE..=1.0 + INTERSECTION_TOLERANCE).contains(&u) {
            return None;
        }
        let qv = cross(tv, e1);
        let v = dot(dir, qv) * inv_det;
        if v < -INTERSECTION_TOLERANCE || u + v > 1.0 + INTERSECTION_TOLERANCE {
            return None;
        }
        let t = dot(e2, qv) * inv_det;
        (t > 0.0).then_some(t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> PatchGeometry {
        PatchGeometry::new(
            0,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
        )
        .unwrap()
    }

    #[test]
    fn square_area_centroid_normal() {
        let g = square();
        assert!((g.area - 1.0).abs() < 1e-15);
        assert!((g.centroid[0] - 0.5).abs() < 1e-15);
        assert!((g.centroid[1] - 0.5).abs() < 1e-15);
        assert_eq!(g.normal, [0.0, 0.0, 1.0]);
        assert_eq!(g.triangles.len(), 2);
    }

    #[test]
    fn collinear_is_zero_area() {
        let err = PatchGeometry::new(3, &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
            .unwrap_err();
        assert_eq!(err, RadiationError::ZeroArea { patch: 3 });
    }

    #[test]
    fn non_planar_is_rejected() {
        let err = PatchGeometry::new(
            0,
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.2],
                [0.0, 1.0, 0.0],
            ],
        )
        .unwrap_err();
        assert!(matches!(err, RadiationError::NonPlanarPatch { .. }));
    }

    #[test]
    fn sampled_points_lie_in_plane() {
        let g = square();
        let mut rng = Rng::from_seed(1, 2);
        for _ in 0..1000 {
            let p = g.sample_point(&mut rng);
            assert!(p[0] >= -1e-12 && p[0] <= 1.0 + 1e-12);
            assert!(p[1] >= -1e-12 && p[1] <= 1.0 + 1e-12);
            assert!(p[2].abs() < 1e-12);
            let d = g.sample_direction(&mut rng);
            assert!(dot(d, g.normal) >= 0.0);
            assert!((norm(d) - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn ray_hits_triangle_at_expected_distance() {
        let g = square();
        let hit = PatchGeometry::ray_triangle([0.25, 0.25, 1.0], [0.0, 0.0, -1.0], &g.triangles[0]);
        assert_eq!(hit, Some(1.0));
        let miss = PatchGeometry::ray_triangle([2.0, 2.0, 1.0], [0.0, 0.0, -1.0], &g.triangles[0]);
        assert_eq!(miss, None);
    }
}
