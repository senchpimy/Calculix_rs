//! Expansion of the datum sector to the complete structure
//! (`NGRAPH` in CalculiX).

use crate::geometry;
use crate::types::{CyclicError, CyclicMap, CyclicOptions};

/// Complete revolution: all coordinates followed by all displacements, both
/// **copy-major** (node `i` of sector `k` at index `k*n + i`).
pub type ExpandedSector = (Vec<[f64; 3]>, Vec<[f64; 3]>);

/// One expanded node: `(coordinate, displacement)`.
pub type ExpandedNode = ([f64; 3], [f64; 3]);

/// Expand the datum sector into all `sectors` copies of the revolution.
///
/// Returns `(coordinates, displacements)`, **copy-major**: first all `n` nodes
/// of the datum sector (copy 0, copied verbatim so that it is bit-identical to
/// the input), then the `n` nodes of copy 1, and so on. Node `i` of copy `k`
/// therefore lives at index `k*n + i`.
///
/// Copy `k` is obtained by rotating about the cyclic axis by `k * angle`
/// (`angle = ` [`CyclicOptions::sector_angle_deg`]) in the direction of
/// [`CyclicOptions::axis_dir`]:
///
/// * position: `x_k = o + R_k (x - o)` with `o = axis_point`,
/// * displacement (a free vector): `u_k = R_k u`.
///
/// This is CalculiX's `NGRAPH` expansion: `src/arpackcs.c:1275-1300` copies the
/// datum sector `NGRAPH` times by adding `i*2*pi/NPHYS` to the cylindrical
/// angle of every node (and of every vector result), which is exactly the
/// rotation used here; `doc/CalculiX.tex:21620-21631` describes `NGRAPH`. The
/// port only performs the geometric expansion and leaves `.frd` writing to
/// `ccx-io`. In CalculiX terms [`CyclicOptions::sectors`] is `NPHYS`
/// (`cs(18,mcs)`) and the number of copies is `NGRAPH` (`cs(5,mcs)`); the port
/// uses `NPHYS` for both, i.e. it always expands to the complete revolution.
/// Nodes lying on the axis are duplicated once per sector (all copies
/// coincide), exactly as the rotation-based expansion does in CalculiX.
///
/// The displacements are *not* phase-shifted by a nodal diameter: this is the
/// real, nodal-diameter-0 static coupling, as in
/// `src/generatecycmpcs.f:208-211` ("the generated MPC's are for nodal
/// diameter 0").
///
/// # Errors
///
/// [`CyclicError::LengthMismatch`] when the displacement array does not have
/// one entry per coordinate, plus the axis/sector errors of
/// [`CyclicOptions::unit_axis`] and [`CyclicOptions::sector_angle_deg`].
pub fn expand_to_full(
    coords: &[[f64; 3]],
    sector_u: &[[f64; 3]],
    opts: &CyclicOptions,
) -> Result<ExpandedSector, CyclicError> {
    let n = coords.len();
    if sector_u.len() != n {
        return Err(CyclicError::LengthMismatch {
            nodes: n,
            values: sector_u.len(),
        });
    }
    let sectors = opts.sectors;
    if sectors == 0 {
        return Err(CyclicError::NoSectors);
    }
    let axis = opts.unit_axis()?;
    let angle = opts.sector_angle_deg()?;
    let total = n
        .checked_mul(sectors)
        .ok_or(CyclicError::TooManyNodes { nodes: n, sectors })?;

    let mut out_coords = Vec::with_capacity(total);
    let mut out_u = Vec::with_capacity(total);
    out_coords.extend_from_slice(coords);
    out_u.extend_from_slice(sector_u);

    for k in 1..sectors {
        let rotation = geometry::rotation_matrix((angle * k as f64).to_radians(), axis);
        for i in 0..n {
            out_coords.push(geometry::rotate_point(coords[i], opts.axis_point, rotation));
            out_u.push(geometry::apply(rotation, sector_u[i]));
        }
    }
    Ok((out_coords, out_u))
}

/// Expand the datum sector and return one `(coordinate, displacement)` pair
/// per node of the complete structure (copy-major, see [`expand_to_full`]).
///
/// On top of [`expand_to_full`] this checks the **seams** using the node pairs
/// of the map: the right node of copy `k` and the left node of copy `k+1` are
/// the same physical point, so their expanded coordinates *and* displacements
/// must agree within [`CyclicOptions::tolerance`]. A discontinuous input field
/// (a solution that does not satisfy `u_right = R u_left`) is reported as
/// [`CyclicError::SeamMismatch`] instead of silently producing a torn
/// revolution.
///
/// # Errors
///
/// [`CyclicError::SeamMismatch`] as described above,
/// [`CyclicError::NodeOutOfRange`] when the map refers to nodes that are not
/// in `coords`, and everything [`expand_to_full`] can return.
pub fn expand_displacements(
    coords: &[[f64; 3]],
    sector: &[[f64; 3]],
    map: &CyclicMap,
    opts: &CyclicOptions,
) -> Result<Vec<ExpandedNode>, CyclicError> {
    let n = coords.len();
    if let Some(node) = map
        .pairs
        .iter()
        .flat_map(|&(left, right)| [left, right])
        .find(|&node| node >= n)
    {
        return Err(CyclicError::NodeOutOfRange { node, nodes: n });
    }
    let (out_coords, out_u) = expand_to_full(coords, sector, opts)?;
    let sectors = opts.sectors;
    let tolerance = opts.tolerance;

    for k in 0..sectors {
        for &(left, right) in &map.pairs {
            if left == right {
                continue;
            }
            let a = k * n + right;
            let b = ((k + 1) % sectors) * n + left;
            let distance = geometry::distance(out_coords[a], out_coords[b]);
            if distance > tolerance {
                return Err(CyclicError::SeamMismatch {
                    left,
                    right,
                    sector: k,
                    distance,
                });
            }
            let distance = geometry::distance(out_u[a], out_u[b]);
            if distance > tolerance {
                return Err(CyclicError::SeamMismatch {
                    left,
                    right,
                    sector: k,
                    distance,
                });
            }
        }
    }

    Ok(out_coords.into_iter().zip(out_u).collect())
}
