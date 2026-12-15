//! View factors: deterministic Monte Carlo estimator, analytic shortcuts and
//! reciprocity check.
//!
//! # Method
//!
//! The view factor from patch `i` to patch `j` is
//!
//! ```text
//! F_ij = 1/A_i  int_{A_i} int_{A_j} cos(theta_i) cos(theta_j) / (pi r^2) dA_j dA_i
//! ```
//!
//! (`doc/CalculiX.tex`, "Radiative heat flux").  It is estimated with the
//! classic area/cosine sampling estimator: a point is drawn uniformly by area
//! on `i`, a direction is drawn with the cosine-weighted distribution
//! `cos(theta)/pi` about the normal of `i`, and a ray is traced; the fraction
//! of rays whose first hit is `j` is an unbiased estimator of `F_ij`.  This is
//! the stochastic counterpart of the hemisphere projection used by
//! `calcview.f`/`postview.f` (which projects the triangles onto a
//! `ng x ng` grid and then divides by `pi * A_i`).
//!
//! The estimator is fully deterministic for a given
//! [`ViewFactorOptions::seed`](crate::ViewFactorOptions), uses one xoshiro256++
//! stream per emitting patch, and runs on a single thread (no floating point
//! reduction order depends on scheduling).
//!
//! # Visibility
//!
//! A ray is launched into the hemisphere on the **positive normal side** of
//! the emitting patch, as in `calcview.f` (`e3` of the base triangle).  A hit
//! on patch `j` only counts when `d . n_j < 0`, i.e. when the two surfaces
//! face each other; patches that do not face the emitter are not occluders
//! either, which reproduces the visibility test of `calcview.f` (triangles
//! close to the horizon or turned away are discarded).  Shadowing by the
//! patches that *do* face the emitter is exact for the triangulated geometry.
//!
//! # Reciprocity and closure
//!
//! The raw estimator does not satisfy `A_i F_ij = A_j F_ji` exactly.  The
//! area-weighted matrix `S_ij = A_i F_ij` is therefore symmetrised,
//! `S <- (S + S^T)/2`, which is the "symmetric scaling" of the contract.  This
//! conserves the total intercepted energy and makes reciprocity hold to
//! machine precision.
//!
//! [`view_factors`] additionally closes a **closed** enclosure exactly: if at
//! most 0.1 % of the rays escape the cavity, a symmetric Sinkhorn scaling
//! `S <- D S D` is applied until `sum_j F_ij = 1` for every patch.  For an
//! *open* geometry the row sum is smaller than one and has a physical meaning:
//! it is the fraction of the hemispherical emission that is intercepted by the
//! patches.  The remaining fraction escapes to the environment and is not
//! redistributed (CalculiX stores exactly this deficit as `fenv = 1 - sum` in
//! `postview.f`); a row that sampling noise pushes above one is scaled back
//! down as in `postview.f`, which can perturb reciprocity of that row at the
//! round-off level.  Use [`view_factors_monte_carlo`] to obtain the
//! un-normalised estimator for open geometries.

use crate::error::RadiationError;
use crate::geometry::{PatchGeometry, dot, norm, scale, sub};
use crate::rng::Rng;
use crate::{SurfacePatch, ViewFactorOptions};

/// Maximum fraction of escaping rays for which an enclosure is still treated
/// as closed and row sums are normalised to exactly one.
pub(crate) const CLOSED_LOSS_TOLERANCE: f64 = 1e-3;

/// Relative tolerance of the analytic "congruent parallel rectangles" test.
const ANALYTIC_TOLERANCE: f64 = 1e-9;

/// Validated patches together with their triangulation.
pub(crate) struct Prepared {
    pub(crate) geoms: Vec<PatchGeometry>,
    pub(crate) areas: Vec<f64>,
}

impl Prepared {
    /// Validates the options and the patches and computes the geometry.
    pub(crate) fn new(
        patches: &[SurfacePatch],
        opts: &ViewFactorOptions,
    ) -> Result<Self, RadiationError> {
        if opts.samples == 0 {
            return Err(RadiationError::NoSamples);
        }
        if !opts.min_factor.is_finite() || opts.min_factor < 0.0 {
            return Err(RadiationError::InvalidMinFactor(opts.min_factor));
        }
        let mut geoms = Vec::with_capacity(patches.len());
        let mut areas = Vec::with_capacity(patches.len());
        for (index, patch) in patches.iter().enumerate() {
            crate::validate_surface_patch(patch, index)?;
            let geometry = PatchGeometry::new(index, &patch.coords)?;
            areas.push(geometry.area);
            geoms.push(geometry);
        }
        Ok(Self { geoms, areas })
    }

    /// Area-weighted reciprocity symmetrisation of a raw factor matrix.
    fn symmetrize(&self, f: &mut [Vec<f64>]) {
        let n = f.len();
        let mut s = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in 0..n {
                s[i][j] = 0.5 * (self.areas[i] * f[i][j] + self.areas[j] * f[j][i]);
            }
        }
        for i in 0..n {
            for j in 0..n {
                f[i][j] = s[i][j] / self.areas[i];
            }
        }
    }

    /// Symmetric Sinkhorn scaling to unit row sums (closed enclosure only).
    ///
    /// The iteration is `d_i <- A_i / (S0 d)_i`, which leaves the uniform
    /// mode of `d` undetermined (the diagonal of the scaling is only fixed by
    /// the total energy).  That mode is removed by normalising the geometric
    /// mean of `d` to one; the remaining global factor is divided out at the
    /// end.  The result is symmetric (`A_i F_ij = A_j F_ji`) and has
    /// `sum_j F_ij = 1` to machine precision.
    fn enforce_closure(&self, f: &mut [Vec<f64>]) {
        let n = f.len();
        if n == 0 {
            return;
        }
        let mut s = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in 0..n {
                s[i][j] = self.areas[i] * f[i][j];
            }
        }
        let mut d = vec![1.0; n];
        for _ in 0..500 {
            let mut next = vec![0.0; n];
            let mut log_sum = 0.0;
            let mut count = 0usize;
            for i in 0..n {
                let row: f64 = (0..n).map(|j| s[i][j] * d[j]).sum();
                if row > 0.0 && self.areas[i] > 0.0 {
                    next[i] = self.areas[i] / row;
                    log_sum += next[i].ln();
                    count += 1;
                } else {
                    next[i] = 1.0;
                }
            }
            if count > 0 {
                let geometric_mean = (log_sum / count as f64).exp();
                if geometric_mean > 0.0 && geometric_mean.is_finite() {
                    for value in &mut next {
                        *value /= geometric_mean;
                    }
                }
            }
            let change = next
                .iter()
                .zip(&d)
                .map(|(a, b)| (a - b).abs() / a.abs().max(f64::MIN_POSITIVE))
                .fold(0.0f64, f64::max);
            d = next;
            if change < 1e-15 {
                break;
            }
        }

        // Global factor left over by the normalisation of `d`.
        let mut factor = 0.0;
        let mut count = 0usize;
        for i in 0..n {
            let row: f64 = (0..n).map(|j| d[i] * s[i][j] * d[j]).sum();
            if self.areas[i] > 0.0 {
                factor += row / self.areas[i];
                count += 1;
            }
        }
        if count > 0 {
            factor /= count as f64;
        }
        if factor <= 0.0 || !factor.is_finite() {
            return;
        }
        for i in 0..n {
            for j in 0..n {
                f[i][j] = d[i] * s[i][j] * d[j] / (factor * self.areas[i]);
            }
        }
    }

    /// Analytic shortcut for two congruent, aligned, parallel rectangles.
    ///
    /// Returns the complete 2x2 matrix when the geometry matches.  The closed
    /// form is the standard Lambert-integrated result (Incropera, *Fundamentals
    /// of Heat Transfer*, Table 13.2, identical parallel rectangles; also
    /// Ashdown, *Radiosity: a Programmer's Perspective*, which `calcview.f`
    /// cites for the triangle-to-triangle integration).
    fn analytic(&self) -> Option<Vec<Vec<f64>>> {
        if self.geoms.len() != 2 {
            return None;
        }
        let g0 = &self.geoms[0];
        let g1 = &self.geoms[1];
        if g0.coords.len() != 4 || g1.coords.len() != 4 {
            return None;
        }
        // Antiparallel normals (the rectangles face each other).
        if dot(g0.normal, g1.normal) > -1.0 + ANALYTIC_TOLERANCE {
            return None;
        }
        // Separation along the normal, no in-plane offset of the centroids.
        let dc = sub(g1.centroid, g0.centroid);
        let distance = dot(dc, g0.normal);
        if distance <= 0.0 || !distance.is_finite() {
            return None;
        }
        let size = g0.size.max(g1.size).max(distance);
        if norm(sub(dc, scale(g0.normal, distance))) > ANALYTIC_TOLERANCE * size {
            return None;
        }

        // Corners of both rectangles in the local frame of patch 0.  Identical
        // (aligned, congruent) corners are required.
        let local = |g: &PatchGeometry| {
            let mut c = [[0.0f64; 2]; 4];
            for (k, corner) in c.iter_mut().enumerate() {
                *corner = g.local_coords(g.coords[k]);
            }
            c.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            c
        };
        let c0 = local(g0);
        let c1 = local(g1);
        let tol = ANALYTIC_TOLERANCE * size;
        for k in 0..4 {
            if (c0[k][0] - c1[k][0]).abs() > tol || (c0[k][1] - c1[k][1]).abs() > tol {
                return None;
            }
        }

        // The four local corners must form an axis-aligned rectangle.
        let (umin, umax) = (c0[0][0], c0[3][0]);
        let (vmin, vmax) = (
            c0.iter().map(|c| c[1]).fold(f64::INFINITY, f64::min),
            c0.iter().map(|c| c[1]).fold(f64::NEG_INFINITY, f64::max),
        );
        let width = umax - umin;
        let height = vmax - vmin;
        if width <= 0.0 || height <= 0.0 || !width.is_finite() || !height.is_finite() {
            return None;
        }
        let expected = [[umin, vmin], [umin, vmax], [umax, vmin], [umax, vmax]];
        for (k, e) in expected.iter().enumerate() {
            if (c0[k][0] - e[0]).abs() > tol || (c0[k][1] - e[1]).abs() > tol {
                return None;
            }
        }

        let factor = parallel_rectangles(width / distance, height / distance);
        if !factor.is_finite() {
            return None;
        }
        let mut f = vec![vec![0.0; 2]; 2];
        f[0][1] = factor;
        f[1][0] = factor;
        Some(f)
    }
}

/// View factor between two identical parallel rectangles of size `a x b`
/// separated by `c`, aligned and coaxial.
///
/// `a` and `b` are the dimensions divided by the distance, as in the standard
/// formula.
fn parallel_rectangles(a: f64, b: f64) -> f64 {
    let term = ((1.0 + a * a) * (1.0 + b * b) / (1.0 + a * a + b * b)).sqrt();
    2.0 / (std::f64::consts::PI * a * b)
        * (term.ln()
            + a * (1.0 + b * b).sqrt() * (a / (1.0 + b * b).sqrt()).atan()
            + b * (1.0 + a * a).sqrt() * (b / (1.0 + a * a).sqrt()).atan()
            - a * a.atan()
            - b * b.atan())
}

/// Deterministic Monte Carlo estimate of the view factors.
///
/// The returned matrix is the symmetrised (reciprocal) raw estimator: the row
/// sums are the fractions of the emitted hemisphere intercepted by the other
/// patches.  They equal one for a closed enclosure (up to sampling noise) and
/// are smaller for an open one.  No closure normalisation is applied.
pub fn view_factors_monte_carlo(
    patches: &[SurfacePatch],
    opts: &ViewFactorOptions,
) -> Result<Vec<Vec<f64>>, RadiationError> {
    let prepared = Prepared::new(patches, opts)?;
    let (mut f, _) = monte_carlo(&prepared.geoms, opts);
    prepared.symmetrize(&mut f);
    Ok(f)
}

/// Computes the view factor matrix `F_ij`.
///
/// * rows sum to one for a closed enclosure (exactly, after the symmetric
///   Sinkhorn scaling);
/// * reciprocity `A_i F_ij = A_j F_ji` holds to machine precision (the
///   area-weighted estimate is symmetrised);
/// * `F_ii = 0` (the patches are convex planar polygons);
/// * for an open geometry the row sum is the intercepted fraction and the
///   remainder is lost to the environment (see the module documentation);
/// * entries below [`ViewFactorOptions::min_factor`](crate::ViewFactorOptions)
///   are set to zero before symmetrisation.
///
/// Two congruent, aligned, parallel rectangles (and only those, i.e. an input
/// list of exactly two patches) are handled by the analytic closed form instead
/// of sampling.
pub fn view_factors(
    patches: &[SurfacePatch],
    opts: &ViewFactorOptions,
) -> Result<Vec<Vec<f64>>, RadiationError> {
    let prepared = Prepared::new(patches, opts)?;
    if let Some(mut f) = prepared.analytic() {
        // Two parallel rectangles in the infinite-plate limit: their row sums
        // differ from one only by the `O(distance/size)` edge leakage, which is
        // negligible.  Close the rows exactly, as for a closed cavity.
        let nearly_closed = f
            .iter()
            .all(|row| row.iter().sum::<f64>() >= 1.0 - CLOSED_LOSS_TOLERANCE);
        if nearly_closed {
            for row in &mut f {
                let sum: f64 = row.iter().sum();
                if sum > 0.0 {
                    let k = 1.0 / sum;
                    for value in row.iter_mut() {
                        *value *= k;
                    }
                }
            }
        }
        return Ok(f);
    }
    let (mut f, hit_fraction) = monte_carlo(&prepared.geoms, opts);
    prepared.symmetrize(&mut f);
    let closed = hit_fraction
        .iter()
        .all(|&fraction| fraction >= 1.0 - CLOSED_LOSS_TOLERANCE);
    if closed {
        prepared.enforce_closure(&mut f);
    } else {
        // CalculiX scales a row down when its view factors exceed one
        // (`postview.f`); never scale a row up in an open geometry.
        for row in &mut f {
            let sum: f64 = row.iter().sum();
            if sum > 1.0 {
                let k = 1.0 / sum;
                for value in row.iter_mut() {
                    *value *= k;
                }
            }
        }
    }
    Ok(f)
}

/// Runs the raw estimator.  Returns `(F, hit_fraction)` where `hit_fraction`
/// is the fraction of rays that hit any patch.
fn monte_carlo(geoms: &[PatchGeometry], opts: &ViewFactorOptions) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = geoms.len();
    let mut factors = vec![vec![0.0; n]; n];
    let mut hit_fraction = vec![0.0; n];
    if n == 0 {
        return (factors, hit_fraction);
    }
    let scene_scale = geoms.iter().map(|g| g.size).fold(0.0f64, f64::max);
    let t_min = 1e-9 * scene_scale.max(f64::MIN_POSITIVE);

    for i in 0..n {
        let mut hits = vec![0usize; n];
        let mut rng = Rng::from_seed(opts.seed, i as u64 + 1);
        let mut total_hits = 0usize;
        for _ in 0..opts.samples {
            let origin = geoms[i].sample_point(&mut rng);
            let direction = geoms[i].sample_direction(&mut rng);
            if let Some(j) = trace(i, origin, direction, geoms, t_min) {
                hits[j] += 1;
                total_hits += 1;
            }
        }
        let inv = 1.0 / opts.samples as f64;
        for j in 0..n {
            let value = hits[j] as f64 * inv;
            factors[i][j] = if value < opts.min_factor { 0.0 } else { value };
        }
        hit_fraction[i] = total_hits as f64 * inv;
    }
    (factors, hit_fraction)
}

/// First opaque hit of the ray `origin + t * direction`, `t > t_min`.
fn trace(
    emitter: usize,
    origin: [f64; 3],
    direction: [f64; 3],
    geoms: &[PatchGeometry],
    t_min: f64,
) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (j, geometry) in geoms.iter().enumerate() {
        if j == emitter {
            continue;
        }
        // Only the front side of the target can receive radiation.
        if dot(direction, geometry.normal) >= -1e-12 {
            continue;
        }
        for triangle in &geometry.triangles {
            if let Some(t) = PatchGeometry::ray_triangle(origin, direction, triangle)
                && t > t_min
                && best.is_none_or(|(_, best_t)| t < best_t)
            {
                best = Some((j, t));
            }
        }
    }
    best.map(|(j, _)| j)
}

/// Checks reciprocity `A_i F_ij = A_j F_ji` with a global relative tolerance.
///
/// Returns `false` for a malformed matrix (non-square rows, length mismatch,
/// non-finite entries).  The comparison uses `tol * max |A_i F_ij|`, so a
/// zero matrix is reciprocal.
pub fn check_reciprocity(f: &[Vec<f64>], areas: &[f64], tol: f64) -> bool {
    let n = f.len();
    if areas.len() != n || f.iter().any(|row| row.len() != n) {
        return false;
    }
    if !tol.is_finite() || tol < 0.0 {
        return false;
    }
    if f.iter().flatten().any(|v| !v.is_finite()) || areas.iter().any(|a| !a.is_finite()) {
        return false;
    }
    let mut scale = 0.0f64;
    for (i, row) in f.iter().enumerate() {
        for &value in row {
            scale = scale.max((areas[i] * value).abs());
        }
    }
    let threshold = tol * scale;
    for i in 0..n {
        for j in 0..n {
            let lhs = areas[i] * f[i][j];
            let rhs = areas[j] * f[j][i];
            if (lhs - rhs).abs() > threshold {
                return false;
            }
        }
    }
    true
}
