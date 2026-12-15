//! Node pairing of the two cyclic symmetry sides.

use crate::geometry::{self, cylindrical, distance, rotate_point};
use crate::types::{CyclicError, CyclicMap, CyclicOptions, CyclicSides};

/// A right-side node in cylindrical coordinates (nodes on the axis are
/// filtered out before this is built).
#[derive(Debug, Clone, Copy)]
struct RightNode {
    index: usize,
    z: f64,
}

/// Pair the nodes of the left and right side of the datum sector.
///
/// # Method (and relation to CalculiX)
///
/// CalculiX pairs a *dependent* node with the closest *independent* node in
/// the `(r, z)` cylinder coordinates of the cyclic axis
/// (`src/cyclicsymmetrymodels.f:1279-1388` together with `near2d` and
/// `generatecycmpcs`), then determines the sector angle from the geometry and
/// checks it against `360/NPHYS` with a 1 % tolerance
/// (`src/cyclicsymmetrymodels.f:771-808`). Nodes that fall on the axis are
/// detected and skipped (`ics(node) = -nodei`,
/// `src/cyclicsymmetrymodels.f:743-747` and
/// `src/generatecycmpcs.f:75-79`).
///
/// This implementation pairs by **projection on the axis plus rotation**
/// instead of a raw point distance: a left node is rotated by the sector
/// angle about the axis and must land on a right node, i.e.
///
/// ```text
/// | R(angle) (x_left - o) + o - x_right | <= tolerance
/// ```
///
/// The test is done in three dimensions, so it combines the `(r, z)` match of
/// CalculiX with the angular check that CalculiX performs globally: a node at
/// radius `r` deviates by at most `tolerance/r` radians. Points whose radius
/// is `<= tolerance` are treated as lying on the axis and are ignored (they
/// need, and get, no partner). The nearest admissible right node wins; ties
/// are broken by the smaller node index, which makes the result deterministic.
///
/// # Errors
///
/// Structural problems only: empty sides, invalid tolerance/axis/sectors,
/// out-of-range or duplicated indices, a node on both sides. Nodes that simply
/// find no partner are *reported* in [`CyclicMap::unmatched_left`] /
/// [`CyclicMap::unmatched_right`] (the Fortran writes them to
/// `<job>_WarnNodeMissCyclicSymmetry_<tie>.nam`, see
/// `src/cyclicsymmetrymodels.f:1247-1256`); [`crate::cyclic_equations`] turns
/// a non-empty list into [`CyclicError::UnmatchedNodes`]. A node that belongs
/// to both sides is only accepted when it lies on the axis (see above).
///
/// CalculiX's fallback for non-matching meshes (triangulating the master
/// surface and interpolating, `linkdissimilar`) is *not* implemented: the port
/// requires one-to-one matching, as allowed by the wave 5 contract.
pub fn build_map(
    coords: &[[f64; 3]],
    sides: &CyclicSides,
    opts: &CyclicOptions,
) -> Result<CyclicMap, CyclicError> {
    if sides.left.is_empty() || sides.right.is_empty() {
        return Err(CyclicError::EmptySides);
    }
    let tol = opts.tolerance;
    if !tol.is_finite() || tol <= 0.0 {
        return Err(CyclicError::InvalidTolerance { tolerance: tol });
    }
    let axis = opts.unit_axis()?;
    let angle = opts.sector_angle_deg()?;
    let rotation = geometry::rotation_matrix(angle.to_radians(), axis);
    let origin = opts.axis_point;
    let n = coords.len();

    // --- validate the index lists -----------------------------------------
    let mut side_of = vec![0u8; n];
    for (side, slice, bit) in [("left", &sides.left, 1u8), ("right", &sides.right, 2u8)] {
        for &node in slice.iter() {
            if node >= n {
                return Err(CyclicError::NodeOutOfRange { node, nodes: n });
            }
            if side_of[node] & bit != 0 {
                return Err(CyclicError::DuplicateSideNode { node, side });
            }
            side_of[node] |= bit;
        }
    }
    // A node on the axis may belong to *both* sides (the axis is shared by the
    // two boundary surfaces); CalculiX detects that case and skips the node
    // (`if(nodei.eq.noded)` in `src/generatecycmpcs.f:77`). A sector of a full
    // turn (`N=1`) has no distinct sides either, every node pairs with itself.
    // Any other shared node makes the sides ambiguous.
    let full_turn = angle >= 360.0 - 1e-9;
    if !full_turn {
        for (node, &bits) in side_of.iter().enumerate() {
            if bits == 3 {
                let (r, _) = cylindrical(coords[node], origin, axis);
                if r > tol {
                    return Err(CyclicError::NodeOnBothSides { node });
                }
            }
        }
    }

    // --- right side in (r, z), sorted by z for windowed nearest search -----
    let mut candidates: Vec<RightNode> = sides
        .right
        .iter()
        .filter_map(|&index| {
            let (r, z) = cylindrical(coords[index], origin, axis);
            (r > tol).then_some(RightNode { index, z })
        })
        .collect();
    candidates.sort_by(|a, b| a.z.total_cmp(&b.z).then(a.index.cmp(&b.index)));

    let mut used = vec![false; n];
    let mut pairs = Vec::with_capacity(sides.left.len());
    let mut unmatched_left = Vec::new();
    for &left in &sides.left {
        let (r, z) = cylindrical(coords[left], origin, axis);
        if r <= tol {
            // Node on the axis: it maps onto itself, no constraint needed.
            continue;
        }
        let target = rotate_point(coords[left], origin, rotation);

        // Rotating about the axis keeps z, and only nodes with
        // |z_right - z_left| <= tol can be within tol.
        let mut best: Option<(f64, usize)> = None;
        let start = candidates.partition_point(|c| c.z < z - tol);
        for cand in &candidates[start..] {
            if cand.z > z + tol {
                break;
            }
            if used[cand.index] {
                continue;
            }
            let d = distance(target, coords[cand.index]);
            if d <= tol
                && best.is_none_or(|(best_d, best_i)| {
                    d < best_d || (d == best_d && cand.index < best_i)
                })
            {
                best = Some((d, cand.index));
            }
        }

        match best {
            Some((_, right)) => {
                used[right] = true;
                pairs.push((left, right));
            }
            None => unmatched_left.push(left),
        }
    }

    let mut unmatched_right: Vec<usize> = candidates
        .iter()
        .filter(|c| !used[c.index])
        .map(|c| c.index)
        .collect();
    unmatched_right.sort_unstable();

    Ok(CyclicMap {
        pairs,
        rotation,
        unmatched_left,
        unmatched_right,
    })
}
