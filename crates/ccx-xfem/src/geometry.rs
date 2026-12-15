//! Crack geometry, signed distance and level sets.
//!
//! The conventions follow the crack-propagation part of CalculiX
//! (`src/crackprop.f`, `src/crackpropagations.f`) and the manual
//! (`doc/CalculiX.tex`, section "Crack propagation"): a crack front is
//! described by a tangent `t` and a normal `n`; the propagation direction is
//! `a = t x n` and the crack advances in the plane spanned by `t` and `n`.
//! Here only the in-plane part is used, i.e. a crack segment is a straight
//! line from `start` to `end` with a normal defining the positive level-set
//! side.

use crate::error::XfemError;

/// One straight crack segment.
///
/// `normal` is the unit normal of the crack surface (the positive side of the
/// signed distance).  It is orthonormalised against the segment direction
/// before use, so it only has to be non-parallel to the segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrackSegment {
    /// Start point of the segment.
    pub start: [f64; 3],
    /// End point of the segment (the crack front for the last segment).
    pub end: [f64; 3],
    /// Normal of the crack surface.
    pub normal: [f64; 3],
}

/// A crack represented by a polyline of straight segments.
///
/// Only one connected crack is modelled.  The last segment defines the crack
/// front used by [`crate::stress_intensity`], [`crate::j_integral`] and
/// [`crate::propagate`]; all segments contribute to the signed distance.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Crack {
    /// The crack polyline, ordered from the crack mouth to the crack front.
    pub segments: Vec<CrackSegment>,
}

/// Nodal level sets and the tip-enriched node list.
#[derive(Debug, Clone, PartialEq)]
pub struct LevelSet {
    /// Signed distance to the crack surface (positive on the `normal` side).
    pub phi: Vec<f64>,
    /// Signed distance to the crack front measured along the tangent
    /// (positive ahead of the front).
    pub psi: Vec<f64>,
    /// Nodes within the enrichment radius of the crack front.
    pub tip_nodes: Vec<usize>,
}

/// Enrichment options.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XfemOptions {
    /// Radius (in model units) of the enriched band around the crack and the
    /// crack front.
    pub enrichment_radius: f64,
    /// Enrich the nodes near the crack surface with the Heaviside function.
    pub heaviside: bool,
    /// Enrich the nodes near the crack front with the near-tip functions.
    pub tip_enrichment: bool,
}

impl Default for XfemOptions {
    fn default() -> Self {
        Self {
            enrichment_radius: 1.0,
            heaviside: true,
            tip_enrichment: true,
        }
    }
}

/// Local orthonormal frame at the crack front.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TipFrame {
    /// Crack-front point.
    pub tip: [f64; 3],
    /// Unit tangent pointing in the propagation direction.
    pub tangent: [f64; 3],
    /// Unit normal of the crack plane (positive level-set side).
    pub normal: [f64; 3],
    /// Total length of the polyline.
    pub length: f64,
}

pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

pub(crate) fn normalize(a: [f64; 3], context: &'static str) -> Result<[f64; 3], XfemError> {
    let n = norm(a);
    if !n.is_finite() || n <= f64::EPSILON {
        return Err(XfemError::NonFinite { context });
    }
    Ok(scale(a, 1.0 / n))
}

fn finite_point(p: [f64; 3]) -> bool {
    p.iter().all(|v| v.is_finite())
}

/// Build the local frame at the end of the last crack segment.
pub(crate) fn tip_frame(crack: &Crack) -> Result<TipFrame, XfemError> {
    let Some(last) = crack.segments.last() else {
        return Err(XfemError::EmptyCrack);
    };
    if !finite_point(last.start) || !finite_point(last.end) || !finite_point(last.normal) {
        return Err(XfemError::NonFinite {
            context: "crack segment",
        });
    }
    let direction = sub(last.end, last.start);
    let length = norm(direction);
    if !length.is_finite() || length <= f64::EPSILON {
        return Err(XfemError::DegenerateSegment {
            index: crack.segments.len() - 1,
        });
    }
    let tangent = scale(direction, 1.0 / length);

    // Orthonormalise the supplied normal against the tangent.
    let raw_normal = last.normal;
    let projected = sub(raw_normal, scale(tangent, dot(raw_normal, tangent)));
    if !projected.iter().all(|v| v.is_finite()) || norm(projected) <= 1.0e-12 {
        return Err(XfemError::DegenerateNormal {
            index: crack.segments.len() - 1,
        });
    }
    let normal = normalize(projected, "crack normal")?;

    let mut total = 0.0;
    for (index, segment) in crack.segments.iter().enumerate() {
        if !finite_point(segment.start) || !finite_point(segment.end) {
            return Err(XfemError::NonFinite {
                context: "crack segment",
            });
        }
        let len = norm(sub(segment.end, segment.start));
        if !len.is_finite() || len <= f64::EPSILON {
            return Err(XfemError::DegenerateSegment { index });
        }
        total += len;
    }
    if !total.is_finite() || total <= 0.0 {
        return Err(XfemError::ZeroCrackLength);
    }

    Ok(TipFrame {
        tip: last.end,
        tangent,
        normal,
        length: total,
    })
}

/// Closest point on the segment `start -> end` to `p`.
fn closest_on_segment(p: [f64; 3], start: [f64; 3], end: [f64; 3]) -> ([f64; 3], f64) {
    let d = sub(end, start);
    let denom = dot(d, d);
    let t = if denom > 0.0 {
        (dot(sub(p, start), d) / denom).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (add(start, scale(d, t)), t)
}

/// Signed distance to the crack surface.
///
/// For every point the closest point on the whole polyline is searched.  The
/// distance is positive when the point lies on the `normal` side of the
/// segment that realises the minimum.  On the crack itself the value is `0`.
///
/// # Errors
///
/// Returns [`XfemError::EmptyCrack`] for a crack without segments,
/// [`XfemError::DegenerateSegment`] for zero-length segments and
/// [`XfemError::NonFinite`] for non-finite coordinates.
pub fn signed_distance(coords: &[[f64; 3]], crack: &Crack) -> Result<Vec<f64>, XfemError> {
    if crack.segments.is_empty() {
        return Err(XfemError::EmptyCrack);
    }
    for (index, segment) in crack.segments.iter().enumerate() {
        if !finite_point(segment.start) || !finite_point(segment.end) {
            return Err(XfemError::NonFinite {
                context: "crack segment",
            });
        }
        if norm(sub(segment.end, segment.start)) <= f64::EPSILON {
            return Err(XfemError::DegenerateSegment { index });
        }
    }
    let mut out = Vec::with_capacity(coords.len());
    for &p in coords {
        if !finite_point(p) {
            return Err(XfemError::NonFinite {
                context: "coordinates",
            });
        }
        let mut best = f64::INFINITY;
        let mut best_sign = 1.0;
        for segment in &crack.segments {
            let (q, _) = closest_on_segment(p, segment.start, segment.end);
            let delta = sub(p, q);
            let dist = norm(delta);
            if dist < best {
                best = dist;
                // A non-orthonormal normal is acceptable: only its sign is used.
                best_sign = if dot(delta, segment.normal) >= 0.0 {
                    1.0
                } else {
                    -1.0
                };
            }
        }
        out.push(best_sign * best);
    }
    Ok(out)
}

/// Build the nodal level sets `phi`/`psi` and the tip-enriched node list.
///
/// * `phi` is [`signed_distance`].
/// * `psi = (x - tip) . t` is the signed distance ahead of the crack front,
///   with `t` the tangent of the last segment.
/// * `tip_nodes` contains every node whose Euclidean distance to the crack
///   front is at most `opts.enrichment_radius`.
///
/// # Errors
///
/// In addition to the errors of [`signed_distance`], returns
/// [`XfemError::InvalidOptions`] when the enrichment radius is not finite and
/// positive.
pub fn level_sets(
    coords: &[[f64; 3]],
    crack: &Crack,
    opts: &XfemOptions,
) -> Result<LevelSet, XfemError> {
    let radius = opts.enrichment_radius;
    if !radius.is_finite() || radius <= 0.0 {
        return Err(XfemError::InvalidOptions {
            reason: "enrichment_radius must be finite and > 0",
        });
    }
    let frame = tip_frame(crack)?;
    let phi = signed_distance(coords, crack)?;
    let mut psi = Vec::with_capacity(coords.len());
    let mut tip_nodes = Vec::new();
    for (index, &p) in coords.iter().enumerate() {
        let delta = sub(p, frame.tip);
        psi.push(dot(delta, frame.tangent));
        if norm(delta) <= radius {
            tip_nodes.push(index);
        }
    }
    Ok(LevelSet {
        phi,
        psi,
        tip_nodes,
    })
}

/// Select the nodes that receive an enriched degree of freedom.
///
/// The selection is purely nodal because the contract does not provide element
/// connectivity:
///
/// * tip nodes (`level.tip_nodes`) are returned when
///   [`XfemOptions::tip_enrichment`] is set;
/// * nodes with `|phi| <= enrichment_radius` and `psi < 0` (behind the crack
///   front) are returned when [`XfemOptions::heaviside`] is set.  Tip nodes are
///   excluded from this set so that they only carry the singular tip
///   enrichment;
/// * the result is sorted and free of duplicates.
///
/// This is the nodal equivalent of the standard element-based XFEM selection
/// (nodes of elements cut by the crack / containing the tip).  Element
/// connectivity would give a tighter set; the radius band is the documented
/// simplification.
pub fn enriched_nodes(coords: &[[f64; 3]], level: &LevelSet, opts: &XfemOptions) -> Vec<usize> {
    let n = coords.len();
    if level.phi.len() != n || level.psi.len() != n {
        return Vec::new();
    }
    let radius = opts.enrichment_radius;
    if !radius.is_finite() || radius <= 0.0 {
        return Vec::new();
    }
    let mut is_tip = vec![false; n];
    for &index in &level.tip_nodes {
        if index < n {
            is_tip[index] = true;
        }
    }
    let mut out = Vec::new();
    if opts.tip_enrichment {
        out.extend(level.tip_nodes.iter().copied().filter(|&i| i < n));
    }
    if opts.heaviside {
        for i in 0..n {
            if !is_tip[i] && level.phi[i].abs() <= radius && level.psi[i] < 0.0 {
                out.push(i);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}
