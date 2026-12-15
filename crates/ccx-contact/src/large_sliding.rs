//! Large sliding and self contact.
//!
//! Large sliding
//! -------------
//! CalculiX distinguishes *small* and *large* sliding on the
//! `*CONTACT PAIR` card (`../doc/CalculiX.tex` lines 20740-20750): without
//! `SMALL SLIDING` "the pairing between the nodes belonging to the dependent
//! surface and faces of the independent surface is performed anew in every
//! iteration"; with `SMALL SLIDING` the pairing is done once at the start of
//! every increment. For face-to-face contact small sliding is the default
//! (`gencontelem_f2f.f` lines 160-360 re-pairs at the start of an increment
//! from the current positions `xl2 = co + clearini*reltime + vold`).
//!
//! This crate cannot store a pairing inside [`FaceContactPair`] (its only
//! fields are the two surfaces and the friction coefficient, kept unchanged
//! for backward compatibility). [`update_pairing`] therefore expresses the
//! result of the re-pairing through the **face order** of the two surfaces:
//! the slave and master faces that are paired on the deformed configuration
//! are moved to the front of their lists (in their original relative order),
//! the unpaired faces stay behind them. Nothing is discarded, so a face that
//! comes into range in a later increment is still available; the node sets
//! (and hence the [`ContactState`](crate::ContactState) layout) are
//! untouched. Evaluation
//! ([`evaluate_face_to_face_deformed`](crate::evaluate_face_to_face_deformed))
//! then re-derives the projection from `coords + u`, so the normals are those
//! of the deformed configuration and the gap is measured on that same
//! configuration (no drift).
//!
//! `LargeSlidingOptions::max_slip_increment` bounds the distance between a
//! slave integration point and its paired master face. This is a port-level
//! interpretation of the name: CalculiX has no such limit (it re-pairs with
//! the closest face), but discarding implausible jumps makes the incremental
//! pairing robust and is the documented behaviour of this crate. `+INFINITY`
//! disables the limit. `update_normals == false` freezes the pairing (the
//! face order is left untouched; small sliding); `update_normals == true`
//! performs the large-sliding re-pairing. Normals themselves are never stored
//! in this API: every evaluation derives them from the current coordinates,
//! which is exactly the normal re-computation of `nortanslav.f` (lines
//! 129-176 evaluate the slave normals on `co = co + vold` at every call).
//!
//! Self contact
//! ------------
//! [`self_contact_pairs`] implements the self-contact detection of a single
//! `*SURFACE`: every pair of non-adjacent faces whose deformed positions
//! penetrate (or lie within `max_slip_increment`) is returned as one
//! [`FaceContactPair`] with the slave face as slave surface and the other
//! face as master surface.
//!
//! Candidate pairs are generated with a uniform spatial hash (buckets of
//! `bucket_size`; `0.0` selects `2 * max_face_radius + band`, so neighbouring
//! faces always share a bucket or its immediate neighbours). The exact test
//! projects the Gauss points of one face onto the other with the
//! closest-point projection of `attach_2d.f`/`projection.rs`. Faces sharing
//! **any** node are skipped (they are adjacent and may not contact each
//! other), the candidates are stored in a `BTreeSet` (no duplicate and no
//! reversed duplicate: each unordered face pair is tested once and oriented
//! by the deeper penetration), and the output is sorted by the canonical
//! face-index pair. The result is therefore deterministic and independent of
//! the hash order.

use std::collections::{BTreeMap, BTreeSet};

use crate::face::{self, FaceKind};
use crate::facecontact::{face_kind, projection_inside, select_master_deformed};
use crate::projection;
use crate::{ContactError, FaceContactPair, MasterSurface, dot};

/// Options of the large-sliding re-pairing and of the self-contact
/// detection.
#[derive(Debug, Clone, PartialEq)]
pub struct LargeSlidingOptions {
    /// Maximum distance (length) between a slave integration point and its
    /// paired master face. `f64::INFINITY` disables the limit; `0.0` accepts
    /// only exact projections. Also used as the clearance band of
    /// [`self_contact_pairs`].
    pub max_slip_increment: f64,
    /// `true`: re-pair on the deformed configuration (large sliding);
    /// `false`: freeze the pairing (small sliding, pair left untouched).
    pub update_normals: bool,
    /// Enable self-contact detection in [`self_contact_pairs`].
    pub self_contact: bool,
    /// Spatial-bucket edge length for the self-contact search. `0.0`
    /// selects twice the largest face radius.
    pub bucket_size: f64,
}

impl Default for LargeSlidingOptions {
    fn default() -> Self {
        Self {
            max_slip_increment: f64::INFINITY,
            update_normals: true,
            self_contact: false,
            bucket_size: 0.0,
        }
    }
}

fn check_options(opts: &LargeSlidingOptions) -> Result<(), ContactError> {
    let slip = opts.max_slip_increment;
    if !((slip.is_finite() && slip >= 0.0) || slip == f64::INFINITY) {
        return Err(ContactError::InvalidMaxSlipIncrement(slip));
    }
    if !(opts.bucket_size.is_finite() && opts.bucket_size >= 0.0) {
        return Err(ContactError::InvalidBucketSize(opts.bucket_size));
    }
    Ok(())
}

fn check_nodes(coords: &[[f64; 3]], what: &'static str) -> Result<(), ContactError> {
    for (index, v) in coords.iter().enumerate() {
        if !(v[0].is_finite() && v[1].is_finite() && v[2].is_finite()) {
            return Err(ContactError::NonFinite { what, index });
        }
    }
    Ok(())
}

fn check_surface(
    pair: usize,
    surface: &MasterSurface,
    n_nodes: usize,
    slave: bool,
) -> Result<(), ContactError> {
    if surface.faces.is_empty() {
        return Err(if slave {
            ContactError::EmptySlaveSurface { pair }
        } else {
            ContactError::EmptySurface { pair }
        });
    }
    for (fi, (nodes, _)) in surface.faces.iter().enumerate() {
        if nodes.is_empty() || FaceKind::from_nodes(nodes.len()).is_none() {
            return Err(ContactError::UnsupportedFace {
                pair,
                face: fi,
                nodes: nodes.len(),
            });
        }
        for &node in nodes {
            if node >= n_nodes {
                return Err(ContactError::NodeOutOfRange {
                    pair,
                    face: fi,
                    node,
                    n_nodes,
                });
            }
        }
    }
    for &node in &surface.nodes {
        if node >= n_nodes {
            return Err(ContactError::SlaveOutOfRange {
                pair,
                node,
                n_nodes,
            });
        }
    }
    Ok(())
}

/// Re-pair every contact pair on the deformed configuration `coords + u`.
///
/// For each pair, every slave Gauss point is projected onto the deformed
/// master surface (`gencontelem_f2f.f` lines 300-360); the clause of
/// `max_slip_increment` is applied to the projection distance. The faces that
/// took part in at least one pairing are moved to the front of
/// `slave.faces` / `master.faces` (stable, i.e. in their original relative
/// order), the unpaired faces follow. Nothing is removed and the node sets are
/// unchanged, so the [`ContactState`](crate::ContactState) stays valid and a
/// face that comes into range in a later increment can still be paired. If no
/// point of a pair is paired, the face order is left untouched (the pair is
/// simply inactive). The friction coefficient is preserved.
///
/// With `opts.update_normals == false` the pairing is frozen and this
/// function only validates its input (small sliding). Normals are recomputed
/// from `coords + u` by every evaluation, so they do not need to be stored
/// (and cannot be, in this API).
pub fn update_pairing(
    pairs: &mut [FaceContactPair],
    coords: &[[f64; 3]],
    u: &[[f64; 3]],
    opts: &LargeSlidingOptions,
) -> Result<(), ContactError> {
    check_options(opts)?;
    check_nodes(coords, "coordinate")?;
    check_nodes(u, "displacement")?;
    if u.len() != coords.len() {
        return Err(ContactError::SizeMismatch {
            pair: 0,
            what: "displacements",
            expected: coords.len(),
            got: u.len(),
        });
    }
    for (pi, pair) in pairs.iter().enumerate() {
        check_surface(pi, &pair.slave, coords.len(), true)?;
        check_surface(pi, &pair.master, coords.len(), false)?;
    }
    if !opts.update_normals {
        return Ok(());
    }

    for (pi, pair) in pairs.iter_mut().enumerate() {
        let mut slave_faces = BTreeSet::new();
        let mut master_faces = BTreeSet::new();
        for (fi, (nodes, _)) in pair.slave.faces.iter().enumerate() {
            let kind = face_kind(pi, fi, nodes, coords)?;
            for (gp, _) in face::quadrature(kind) {
                let (sv, _, _) = face::geometry_at(kind, nodes, coords, Some(u), gp[0], gp[1]);
                let mut p = [0.0; 3];
                for (a, &node) in nodes.iter().enumerate() {
                    for i in 0..3 {
                        p[i] += sv.n[a] * (coords[node][i] + u[node][i]);
                    }
                }
                let (mf, proj) = select_master_deformed(pi, &pair.master, coords, u, p)?;
                if !projection_inside(&proj) {
                    continue;
                }
                let distance = dot(proj.al, proj.al).sqrt();
                if opts.max_slip_increment.is_finite() && distance > opts.max_slip_increment {
                    continue;
                }
                slave_faces.insert(fi);
                master_faces.insert(mf);
            }
        }
        if slave_faces.is_empty() || master_faces.is_empty() {
            continue;
        }

        // Paired faces first, stable within each group; nothing is dropped.
        let mut slave_head: Vec<(Vec<usize>, ccx_model::FaceLabel)> = Vec::new();
        let mut slave_tail: Vec<(Vec<usize>, ccx_model::FaceLabel)> = Vec::new();
        for (fi, face) in pair.slave.faces.iter().enumerate() {
            if slave_faces.contains(&fi) {
                slave_head.push(face.clone());
            } else {
                slave_tail.push(face.clone());
            }
        }
        slave_head.extend(slave_tail);
        pair.slave.faces = slave_head;

        let mut master_head: Vec<(Vec<usize>, ccx_model::FaceLabel)> = Vec::new();
        let mut master_tail: Vec<(Vec<usize>, ccx_model::FaceLabel)> = Vec::new();
        for (fi, face) in pair.master.faces.iter().enumerate() {
            if master_faces.contains(&fi) {
                master_head.push(face.clone());
            } else {
                master_tail.push(face.clone());
            }
        }
        master_head.extend(master_tail);
        pair.master.faces = master_head;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Self contact
// ---------------------------------------------------------------------------

/// Geometry of one face used by the self-contact search.
struct FaceInfo {
    nodes: Vec<usize>,
    label: ccx_model::FaceLabel,
    kind: FaceKind,
    center: [f64; 3],
    radius: f64,
    cell: (i64, i64, i64),
}

fn face_infos(
    pi: usize,
    surface: &MasterSurface,
    coords: &[[f64; 3]],
    bucket: f64,
) -> Result<Vec<FaceInfo>, ContactError> {
    let mut out = Vec::with_capacity(surface.faces.len());
    for (fi, (nodes, label)) in surface.faces.iter().enumerate() {
        let kind = face_kind(pi, fi, nodes, coords)?;
        let (cx, cy) = kind.center();
        let (_, center, _) = face::geometry_at(kind, nodes, coords, None, cx, cy);
        let mut radius = 0.0_f64;
        for &node in nodes {
            let d = [
                coords[node][0] - center[0],
                coords[node][1] - center[1],
                coords[node][2] - center[2],
            ];
            radius = radius.max(dot(d, d).sqrt());
        }
        let cell = (
            (center[0] / bucket).floor() as i64,
            (center[1] / bucket).floor() as i64,
            (center[2] / bucket).floor() as i64,
        );
        out.push(FaceInfo {
            nodes: nodes.clone(),
            label: *label,
            kind,
            center,
            radius,
            cell,
        });
    }
    Ok(out)
}

/// Clearance band used by [`self_contact_pairs`].
fn self_contact_band(opts: &LargeSlidingOptions) -> f64 {
    if opts.max_slip_increment.is_finite() {
        opts.max_slip_increment
    } else {
        0.0
    }
}

/// Largest overclosure of `slave` against `master` over its Gauss points
/// (negative = clearance).
///
/// `None` when no Gauss point projects inside the master face.
fn face_gap(
    slave: &FaceInfo,
    master: &FaceInfo,
    coords: &[[f64; 3]],
) -> Result<Option<f64>, ContactError> {
    let mut best: Option<f64> = None;
    for (gp, _) in face::quadrature(slave.kind) {
        let (sv, _, _) = face::geometry_at(slave.kind, &slave.nodes, coords, None, gp[0], gp[1]);
        let mut p = [0.0; 3];
        for (a, &node) in slave.nodes.iter().enumerate() {
            for i in 0..3 {
                p[i] += sv.n[a] * coords[node][i];
            }
        }
        if let Ok(proj) = projection::project(master.kind, &master.nodes, coords, &[], p)
            && projection_inside(&proj)
        {
            let gap = -proj.clear;
            best = Some(best.map_or(gap, |b: f64| b.max(gap)));
        }
    }
    Ok(best)
}

/// Detect the self contact of a single surface.
///
/// `coords` are the current node positions (pass `coords + u` to search the
/// deformed configuration); the function has no separate displacement
/// argument.
///
/// Returns one [`FaceContactPair`] per contacting, non-adjacent pair of
/// faces, ordered by the canonical (smallest index first) face pair. The
/// face with the larger overclosure is the slave; ties choose the smaller
/// face index as slave. See the module documentation for the bucketing,
/// the adjacency rule and the determinism guarantees.
///
/// The pair's surfaces contain only the two faces; `friction` is `None` (a
/// `*CONTACT PAIR` self-contact definition normally shares one interaction,
/// so the caller can set the coefficient afterwards). With
/// `opts.self_contact == false` the result is empty.
pub fn self_contact_pairs(
    surface: &MasterSurface,
    coords: &[[f64; 3]],
    opts: &LargeSlidingOptions,
) -> Result<Vec<FaceContactPair>, ContactError> {
    check_options(opts)?;
    check_nodes(coords, "coordinate")?;
    if surface.faces.is_empty() {
        return Err(ContactError::EmptySurface { pair: 0 });
    }
    for (fi, (nodes, _)) in surface.faces.iter().enumerate() {
        if nodes.is_empty() || FaceKind::from_nodes(nodes.len()).is_none() {
            return Err(ContactError::UnsupportedFace {
                pair: 0,
                face: fi,
                nodes: nodes.len(),
            });
        }
        for &node in nodes {
            if node >= coords.len() {
                return Err(ContactError::NodeOutOfRange {
                    pair: 0,
                    face: fi,
                    node,
                    n_nodes: coords.len(),
                });
            }
        }
    }
    if !opts.self_contact {
        return Ok(Vec::new());
    }

    let infos_probe = face_infos(0, surface, coords, 1.0)?;
    let max_radius = infos_probe
        .iter()
        .fold(0.0_f64, |r, info| r.max(info.radius));
    let band = self_contact_band(opts);
    let reach = 2.0 * max_radius + band;
    let bucket = if opts.bucket_size > 0.0 {
        opts.bucket_size
    } else if reach > 0.0 {
        reach
    } else {
        1.0
    };

    let infos = face_infos(0, surface, coords, bucket)?;

    // Spatial hash of the face centres.
    let mut buckets: BTreeMap<(i64, i64, i64), Vec<usize>> = BTreeMap::new();
    for (fi, info) in infos.iter().enumerate() {
        buckets.entry(info.cell).or_default().push(fi);
    }

    // Candidate unordered face pairs, generated once through the buckets.
    // `range` cells cover the largest possible face-to-face distance; if the
    // user chose a very small bucket, fall back to enumerating all pairs
    // (still deterministic).
    let range = (reach / bucket).ceil() as i64;
    let all_pairs = range > 32;
    let mut candidates: BTreeSet<(usize, usize)> = BTreeSet::new();
    if all_pairs {
        for fi in 0..infos.len() {
            for gj in (fi + 1)..infos.len() {
                candidates.insert((fi, gj));
            }
        }
    } else {
        for (fi, info) in infos.iter().enumerate() {
            for dx in -range..=range {
                for dy in -range..=range {
                    for dz in -range..=range {
                        let key = (info.cell.0 + dx, info.cell.1 + dy, info.cell.2 + dz);
                        let Some(list) = buckets.get(&key) else {
                            continue;
                        };
                        for &gj in list {
                            if gj <= fi {
                                continue;
                            }
                            candidates.insert((fi, gj));
                        }
                    }
                }
            }
        }
    }

    let mut out = Vec::new();
    for (fi, gj) in candidates {
        let a = &infos[fi];
        let b = &infos[gj];
        if a.nodes.iter().any(|n| b.nodes.contains(n)) {
            continue;
        }
        let d = [
            b.center[0] - a.center[0],
            b.center[1] - a.center[1],
            b.center[2] - a.center[2],
        ];
        if dot(d, d).sqrt() > a.radius + b.radius + band {
            continue;
        }
        let gap_ab = face_gap(a, b, coords)?;
        let gap_ba = face_gap(b, a, coords)?;
        let contact_ab = gap_ab.is_some_and(|g| g >= -band);
        let contact_ba = gap_ba.is_some_and(|g| g >= -band);
        let (slave, master) = match (contact_ab, contact_ba) {
            (false, false) => continue,
            (true, false) => (a, b),
            (false, true) => (b, a),
            (true, true) => {
                let ab = gap_ab.unwrap_or(f64::NEG_INFINITY);
                let ba = gap_ba.unwrap_or(f64::NEG_INFINITY);
                if ab >= ba { (a, b) } else { (b, a) }
            }
        };
        out.push(FaceContactPair {
            slave: MasterSurface {
                nodes: slave.nodes.clone(),
                faces: vec![(slave.nodes.clone(), slave.label)],
            },
            master: MasterSurface {
                nodes: master.nodes.clone(),
                faces: vec![(master.nodes.clone(), master.label)],
            },
            friction: None,
        });
    }
    Ok(out)
}
