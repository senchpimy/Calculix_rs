//! Closest-point (orthogonal) projection onto a master face.
//!
//! CalculiX's `attach_2d.f` performs the projection by a shrinking 3x3 grid
//! search in the local face coordinates and `distattach_2d.f` evaluates the
//! distance; `springforc_n2f.f` then recomputes the surface Jacobian
//! (`shape4q`/`shape8q`/`shape3tri`/`shape6tri`) at the projection point.
//! This module solves the same problem directly: the projection `q` of a
//! point `p` onto the face is characterised by
//!
//! ```text
//! g1 = (p - q) . dX/dxi  = 0
//! g2 = (p - q) . dX/deta = 0
//! ```
//!
//! with `q = sum_j N_j(xi, eta) X_j`. The 2x2 Newton system uses the same
//! Jacobian as `springstiff_n2f.f` (lines 323-342):
//!
//! ```text
//! a11 = (p-q) . d2X/dxi2  - |dX/dxi|^2
//! a12 = (p-q) . d2X/dxideta - dX/dxi . dX/deta
//! a22 = (p-q) . d2X/deta2 - |dX/deta|^2
//! ```
//!
//! The iteration is clamped to the face reference domain (`Quad4`/`Quad8`:
//! `[-1,1]^2`; `Tri3`/`Tri6`: the unit triangle), which makes it a
//! *constrained* closest-point projection exactly like the domain-limited
//! search of `attach_2d.f`. The best iterate is returned if the iteration
//! does not converge (heavily distorted quadratic faces), so the routine is
//! total for non-degenerate geometry.
//!
//! Sign convention (see `../src/springforc_n2f.f` line 240-247 and
//! `../doc/CalculiX.tex` eq. (27) and following):
//!
//! ```text
//! al    = p - q                      (vector from the master face to the slave)
//! m     = dX/dxi x dX/deta           (surface Jacobian vector)
//! n     = m / |m|                    (outward master normal, CCX winding)
//! clear = al . n                     (clearance; < 0 means penetration)
//! gap   = -clear                     (overclosure, > 0 in contact)
//! ```

use crate::face::FaceKind;

/// Result of a closest-point projection.
#[derive(Debug, Clone)]
pub(crate) struct Projection {
    /// Shape-function values at `(xi, eta)`.
    pub(crate) n: Vec<f64>,
    /// `dN_a/dxi`.
    pub(crate) dxi: Vec<f64>,
    /// `dN_a/deta`.
    pub(crate) deta: Vec<f64>,
    /// `dX/dxi`.
    pub(crate) xxi: [f64; 3],
    /// `dX/deta`.
    pub(crate) xeta: [f64; 3],
    /// `[d2X/dxi2, d2X/dxideta, d2X/deta2]`.
    pub(crate) x2: [[f64; 3]; 3],
    /// `m = dX/dxi x dX/deta`.
    pub(crate) m: [f64; 3],
    /// `|m|`.
    pub(crate) dm: f64,
    /// `n = m/|m|`.
    pub(crate) normal: [f64; 3],
    /// `al = p - X`.
    pub(crate) al: [f64; 3],
    /// `clear = al . n`.
    pub(crate) clear: f64,
    /// Squared distance `|al|^2`.
    pub(crate) dist2: f64,
    /// `true` when `(xi, eta)` lies inside the reference domain.
    pub(crate) inside: bool,
}

/// Degenerate face geometry (zero or non-finite Jacobian).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Degenerate {
    /// Norm of the surface Jacobian vector at the closest point.
    pub(crate) dm: f64,
}

/// Characteristic face size used to scale the convergence tests.
fn face_scale(nodes: &[usize], coords: &[[f64; 3]]) -> f64 {
    let first = coords[nodes[0]];
    let mut h = 0.0_f64;
    for &n in &nodes[1..] {
        let d = [
            coords[n][0] - first[0],
            coords[n][1] - first[1],
            coords[n][2] - first[2],
        ];
        h = h.max((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt());
    }
    h
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Evaluate the face geometry at `(xi, eta)` for the *current* coordinates
/// `coords[node] + u[node]`.
fn geometry(
    kind: FaceKind,
    nodes: &[usize],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    xi: f64,
    eta: f64,
    p: [f64; 3],
) -> Projection {
    let sv = kind.values(xi, eta);
    let second = kind.second(xi, eta);
    let mut x = [0.0; 3];
    let mut xxi = [0.0; 3];
    let mut xeta = [0.0; 3];
    let mut x2 = [[0.0; 3]; 3];
    for (a, &node) in nodes.iter().enumerate() {
        let uu = u.get(node).copied().unwrap_or([0.0; 3]);
        let y = [
            coords[node][0] + uu[0],
            coords[node][1] + uu[1],
            coords[node][2] + uu[2],
        ];
        for i in 0..3 {
            x[i] += sv.n[a] * y[i];
            xxi[i] += sv.d[a][0] * y[i];
            xeta[i] += sv.d[a][1] * y[i];
            x2[0][i] += second[a][0] * y[i];
            x2[1][i] += second[a][1] * y[i];
            x2[2][i] += second[a][2] * y[i];
        }
    }
    let m = if kind.is_edge() {
        // `face::geometry_at` uses the same in-plane normal for the 1-D
        // edges of plane/axisymmetric elements.
        [xxi[1], -xxi[0], 0.0]
    } else {
        cross(xxi, xeta)
    };
    let dm = dot(m, m).sqrt();
    let normal = if dm > 0.0 {
        [m[0] / dm, m[1] / dm, m[2] / dm]
    } else {
        [0.0; 3]
    };
    let al = [p[0] - x[0], p[1] - x[1], p[2] - x[2]];
    let clear = dot(al, normal);
    let dist2 = dot(al, al);
    Projection {
        n: sv.n,
        dxi: sv.d.iter().map(|d| d[0]).collect(),
        deta: sv.d.iter().map(|d| d[1]).collect(),
        xxi,
        xeta,
        x2,
        m,
        dm,
        normal,
        al,
        clear,
        dist2,
        inside: kind.inside(xi, eta, 1e-9),
    }
}

/// Closest-point projection onto a line segment (`Edge2`/`Edge3`).
///
/// The 2-D Newton system of [`project`] degenerates for a line (`|dX/deta| =
/// 0`), so the scalar minimisation of `|p - X(xi)|^2` is solved directly:
///
/// ```text
/// f  = (p - X) . dX/dxi
/// f' = |dX/dxi|^2 - (p - X) . d2X/dxi2
/// xi <- clamp(xi + f / f')
/// ```
fn project_edge(
    kind: FaceKind,
    nodes: &[usize],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    p: [f64; 3],
    h2: f64,
) -> Result<Projection, Degenerate> {
    let mut xi = 0.0_f64;
    let tol = 1e-14 * h2.max(1e-300);
    let mut best = geometry(kind, nodes, coords, u, xi, 0.0, p);
    for _ in 0..60 {
        let g = geometry(kind, nodes, coords, u, xi, 0.0, p);
        if g.dm <= f64::MIN_POSITIVE || !g.dm.is_finite() {
            return Err(Degenerate { dm: g.dm });
        }
        if g.dist2 < best.dist2 {
            best = g.clone();
        }
        let f = dot(g.al, g.xxi);
        if f.abs() <= tol {
            break;
        }
        let a = dot(g.xxi, g.xxi) - dot(g.al, g.x2[0]);
        if a.abs() <= 1e-16 * h2 || !a.is_finite() {
            break;
        }
        let (next, _) = kind.clamp(xi + f / a, 0.0);
        if (next - xi).abs() <= 1e-15 {
            break;
        }
        xi = next;
    }
    let g = geometry(kind, nodes, coords, u, xi, 0.0, p);
    if g.dm <= f64::MIN_POSITIVE || !g.dm.is_finite() {
        return Err(Degenerate { dm: g.dm });
    }
    if g.dist2 < best.dist2 {
        best = g;
    }
    Ok(best)
}

/// Project the point `p` onto the face defined by `nodes`.
///
/// The face nodes are the (already validated) global node indices of one
/// master face; `coords` are the reference coordinates and `u` the current
/// displacements.
pub(crate) fn project(
    kind: FaceKind,
    nodes: &[usize],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    p: [f64; 3],
) -> Result<Projection, Degenerate> {
    let h = face_scale(nodes, coords);
    let h2 = h * h;
    if kind.is_edge() {
        return project_edge(kind, nodes, coords, u, p, h2);
    }
    let (mut xi, mut eta) = kind.center();
    let mut best = geometry(kind, nodes, coords, u, xi, eta, p);
    let tol = 1e-14 * h2.max(1e-300);

    for _ in 0..40 {
        let g = geometry(kind, nodes, coords, u, xi, eta, p);
        if g.dm <= f64::MIN_POSITIVE || !g.dm.is_finite() {
            return Err(Degenerate { dm: g.dm });
        }
        if g.dist2 < best.dist2 {
            best = g.clone();
        }
        let f1 = dot(g.al, g.xxi);
        let f2 = dot(g.al, g.xeta);
        if f1 * f1 + f2 * f2 <= tol * tol && g.inside {
            return Ok(g);
        }
        let a11 = dot(g.al, g.x2[0]) - dot(g.xxi, g.xxi);
        let a12 = dot(g.al, g.x2[1]) - dot(g.xxi, g.xeta);
        let a22 = dot(g.al, g.x2[2]) - dot(g.xeta, g.xeta);
        let det = a11 * a22 - a12 * a12;
        if det.abs() <= 1e-16 * h2 * h2 || !det.is_finite() {
            // The projection is at a singular point of the distance
            // function (edge/vertex of the constrained domain, or a
            // degenerate curvature). Keep the best iterate.
            break;
        }
        let dxi = (-f1 * a22 + f2 * a12) / det;
        let deta = (-f2 * a11 + f1 * a12) / det;
        if !dxi.is_finite() || !deta.is_finite() {
            break;
        }
        // Limit the step to half the reference domain for robustness.
        let scale = (dxi.abs().max(deta.abs()) / 0.5).max(1.0);
        let (nxi, neta) = kind.clamp(xi + dxi / scale, eta + deta / scale);
        if (nxi - xi).abs() <= 1e-15 && (neta - eta).abs() <= 1e-15 {
            break;
        }
        xi = nxi;
        eta = neta;
    }

    let g = geometry(kind, nodes, coords, u, xi, eta, p);
    if g.dm <= f64::MIN_POSITIVE || !g.dm.is_finite() {
        return Err(Degenerate { dm: g.dm });
    }
    if g.dist2 < best.dist2 {
        best = g;
    }
    Ok(best)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_quad() -> (Vec<usize>, Vec<[f64; 3]>) {
        // Original CalculiX winding of face S5: nodes 3,4,8,7 of a cube
        // whose top face is z=1, ordered counter-clockwise seen from +z.
        let coords = vec![
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0],
        ];
        (vec![0, 1, 2, 3], coords)
    }

    #[test]
    fn flat_projection_is_orthogonal_and_outward() {
        let (nodes, coords) = flat_quad();
        let p = [0.641421, 0.5, 0.98];
        let proj = project(FaceKind::Quad4, &nodes, &coords, &[[0.0; 3]; 4], p).unwrap();
        // Projection point X = p - al = (0.641421, 0.5, 1).
        assert!((proj.al[0]).abs() < 1e-12);
        assert!((proj.al[1]).abs() < 1e-12);
        assert!((proj.al[2] + 0.02).abs() < 1e-12);
        assert!((proj.normal[2] - 1.0).abs() < 1e-12);
        assert!((proj.clear + 0.02).abs() < 1e-12, "clear={}", proj.clear);
        assert!(proj.inside);
    }

    #[test]
    fn projection_of_a_point_outside_is_clamped_to_the_edge() {
        let (nodes, coords) = flat_quad();
        let p = [2.0, 0.5, 1.0];
        let proj = project(FaceKind::Quad4, &nodes, &coords, &[[0.0; 3]; 4], p).unwrap();
        // Clamped point X = (1, 0.5, 1): al = (1, 0, 0), clear = 0.
        assert!((proj.al[0] - 1.0).abs() < 1e-12);
        assert!((proj.al[1]).abs() < 1e-12);
        assert!(proj.clear.abs() < 1e-12);
        assert!((proj.dist2 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn quadratic_face_projection_matches_flat_limit() {
        // A curved Quad8 face (mid-side nodes lifted by 0.05 in z).
        let coords = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.0, 0.05],
            [1.0, 0.5, 0.05],
            [0.5, 1.0, 0.05],
            [0.0, 0.5, 0.05],
        ];
        let p = [0.5, 0.5, 2.0];
        let proj = project(
            FaceKind::Quad8,
            &[0, 1, 2, 3, 4, 5, 6, 7],
            &coords,
            &[[0.0; 3]; 8],
            p,
        )
        .unwrap();
        assert!(proj.inside);
        assert!(proj.normal[2] > 0.99);
        // At the centre the Quad8 face is z = 0.1 (four mid-side nodes at
        // z=0.05 with N=1/2, the corners have N=-1/4 and z=0).
        // X_z = p_z - al_z = 0.1.
        assert!((proj.al[2] - 1.9).abs() < 1e-10, "al_z={}", proj.al[2]);
        assert!(proj.dm > 0.0);
    }

    #[test]
    fn degenerate_face_is_reported() {
        let coords = vec![[0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]];
        let err = project(
            FaceKind::Quad4,
            &[0, 1, 2, 3],
            &coords,
            &[[0.0; 3]; 4],
            [0.0; 3],
        );
        assert!(err.is_err());
    }
}
