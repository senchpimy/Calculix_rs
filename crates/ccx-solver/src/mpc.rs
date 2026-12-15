//! Multi-point constraints generated from surface kinematics.
//!
//! This module ports the *constraint generation* half of
//!
//! * `*TIE` — `../src/gentiedmpc.f`, `createtiedsurfs.f`, `attach_2d.f`;
//! * `*COUPLING` / `*KINEMATIC` — `../src/couplings.f`, `rigidmpc.f`;
//! * `*COUPLING` / `*DISTRIBUTING` — `../src/couplings.f`;
//! * `*RIGID BODY` — `../src/rigidbodys.f`, `rigidmpc.f`.
//!
//! The equations are returned as [`MpcEquation`]s: `u_slave` is expressed as
//! a linear combination of other global dofs,
//!
//! ```text
//! u_slave = sum_k coef_k u_master_k .
//! ```
//!
//! [`generate_equations`] collects the ties, couplings and rigid bodies of a
//! [`ccx_model::Model`] and is called by
//! [`crate::constraints::build_constraints_scaled`], so every static and
//! nonlinear step automatically honours `*TIE`, `*COUPLING` and
//! `*RIGID BODY`.  The tie generator itself is the public
//! [`generate_tied_mpcs`].
//!
//! Kinematic coupling (source)
//! ---------------------------
//! `couplings.f` builds, for every coupled node and every selected dof
//! `j in 1..3`,
//!
//! ```text
//! u_node,j - u_ref,j + sum_l c_jl theta_ref,l = 0 ,
//! c_jl = sum_k e(j,l,k) (x_ref - x_node)_k ,      e(j,l,k) = eps_{jlk}
//! ```
//!
//! (`rigidmpc.f` lines 95-124), with `theta_ref` the rotational dofs 4..6 of
//! the reference node.  CalculiX stores them in a generated rotational node
//! and the equations `theta_ref,l = u_rot,l`; this port uses the six dofs of
//! the reference node directly ([`crate::DofMap`] numbers them for reference
//! nodes), which is algebraically identical.
//!
//! Distributing coupling (source)
//! -------------------------------
//! `couplings.f` computes the tributary area of every node of the (facial)
//! surface with the surface Gauss rule and normalises by the total area,
//! then emits the weighted-average MPC
//!
//! ```text
//! sum_i w_i u_i - u_ref = 0 ,   sum_i w_i = 1 .
//! ```
//!
//! The port reproduces the area weighting with the same face quadrature as
//! the contact projection ([`crate::mpc::face_area_weights`]); the
//! rotational part of the original distributing element is not generated
//! (only translations are coupled, documented limitation).
//!
//! Tied surfaces (source)
//! ----------------------
//! `gentiedmpc.f` projects a slave node onto the closest master face
//! (`attach_2d.f`: `p` and the shape weights `ratio(k)`), adjusts the node
//! coordinates unless `ADJUST=NO`, and generates one MPC per translational
//! dof:
//!
//! ```text
//! u_slave,l = sum_k ratio_k u_master_node_k,l ,   l = 1..3.
//! ```
//!
//! [`generate_tied_mpcs`] does exactly this with a Newton projection on the
//! master faces.  A slave node whose distance to the closest master face
//! exceeds the tie tolerance (default `2.5 %` of the mean master face size,
//! `gentiedmpc.f` lines 109-116) is skipped, like the `*WARNING ... no tied
//! MPC generated` branch of the original.

use ccx_fem::shape::{self, ShapeKind};
use ccx_model::{ElementType, Model};

use crate::SolveError;
use crate::dofmap::DofMap;

/// One generated MPC: `u_slave = sum(terms)`.
#[derive(Debug, Clone, PartialEq)]
pub struct MpcEquation {
    /// Global dof of the dependent (slave) equation.
    pub slave: usize,
    /// Constant part: `u_slave = constant + sum(coef * u_master)`.
    ///
    /// Generated `*MPC` equations (`../src/nonlinmpc.f`) carry a
    /// non-homogeneous right-hand side; ties, couplings and rigid bodies have
    /// `constant == 0`.
    pub constant: f64,
    /// `(global dof, coefficient)` of the independent side.
    pub terms: Vec<(usize, f64)>,
}

/// A `*TIE` definition in the form the solver needs.
///
/// [`generate_equations`] builds these from `Model::ties`; the type remains
/// public so a driver can add programmatic ties.
#[derive(Debug, Clone, PartialEq)]
pub struct TieDefinition {
    /// `NAME=` of the tie (diagnostics only).
    pub name: String,
    /// Slave surface name (upper case, as stored in [`Model::surfaces`]).
    pub slave_surface: String,
    /// Master surface name (upper case).
    pub master_surface: String,
    /// `POSITION TOLERANCE=`; `None` uses the 2.5 % default of
    /// `gentiedmpc.f`.
    pub tolerance: Option<f64>,
    /// `ADJUST=NO` sets this to `false`.
    ///
    /// The equations are identical either way (the projection weights do not
    /// depend on the shift); CalculiX only uses the flag to decide whether to
    /// overwrite the slave coordinates with the projection.  The solver does
    /// not mutate the element reference geometry, so the flag is accepted but
    /// has no effect on the generated MPCs.
    pub adjust: bool,
}

/// A node of a master face and its shape weight.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceWeights {
    /// Global node indices of the face, in CalculiX winding.
    pub nodes: Vec<usize>,
    /// Shape weights at the projection point (sum = 1).
    pub weights: Vec<f64>,
    /// Projected point on the face.
    pub point: [f64; 3],
    /// Outward normal of the face.
    pub normal: [f64; 3],
    /// Signed distance along the normal (positive = slave outside).
    pub clearance: f64,
    /// Distance `|p - point|`.
    pub distance: f64,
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

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    let norm = dot(v, v).sqrt();
    if norm.is_finite() && norm > f64::MIN_POSITIVE {
        Some([v[0] / norm, v[1] / norm, v[2] / norm])
    } else {
        None
    }
}

/// Face shape family from its number of nodes (`ifaceq`/`ifacet`/`ifacew`).
fn face_kind(nodes: usize) -> Option<ShapeKind> {
    match nodes {
        3 => Some(ShapeKind::Tri3),
        4 => Some(ShapeKind::Quad4),
        6 => Some(ShapeKind::Tri6),
        8 => Some(ShapeKind::Quad8),
        _ => None,
    }
}

fn is_triangle(kind: ShapeKind) -> bool {
    matches!(kind, ShapeKind::Tri3 | ShapeKind::Tri6)
}

fn clamp_parametric(kind: ShapeKind, xi: &mut f64, eta: &mut f64) {
    if is_triangle(kind) {
        *xi = xi.clamp(0.0, 1.0);
        *eta = eta.clamp(0.0, 1.0);
        if *xi + *eta > 1.0 {
            let excess = *xi + *eta - 1.0;
            *xi -= 0.5 * excess;
            *eta -= 0.5 * excess;
            *xi = xi.max(0.0);
            *eta = eta.max(0.0);
        }
    } else {
        *xi = xi.clamp(-1.0, 1.0);
        *eta = eta.clamp(-1.0, 1.0);
    }
}

/// Project `p` onto the face with the Newton iteration of `attach_2d.f`
/// (distance-function stationarity with the shape-function Jacobian).
///
/// Returns the shape weights, the projected point and the outward normal.
pub fn project_on_face(
    face_nodes: &[usize],
    coords: &[[f64; 3]],
    p: [f64; 3],
) -> Option<FaceWeights> {
    let kind = face_kind(face_nodes.len())?;
    let triangle = is_triangle(kind);
    let mut xi = if triangle { 1.0 / 3.0 } else { 0.0 };
    let mut eta = if triangle { 1.0 / 3.0 } else { 0.0 };

    for _ in 0..40 {
        let values = shape::evaluate(kind, xi, eta, 0.0);
        if values.len() != face_nodes.len() {
            return None;
        }
        let mut x = [0.0; 3];
        let mut dxi = [0.0; 3];
        let mut deta = [0.0; 3];
        for (a, &node) in face_nodes.iter().enumerate() {
            let c = *coords.get(node)?;
            for i in 0..3 {
                x[i] += values.n[a] * c[i];
                dxi[i] += values.d[a][0] * c[i];
                deta[i] += values.d[a][1] * c[i];
            }
        }
        let r = [p[0] - x[0], p[1] - x[1], p[2] - x[2]];
        let g1 = dot(r, dxi);
        let g2 = dot(r, deta);
        let a11 = dot(dxi, dxi);
        let a12 = dot(dxi, deta);
        let a22 = dot(deta, deta);
        let det = a11 * a22 - a12 * a12;
        if !det.is_finite() || det.abs() <= 1e-20 * a11.max(a22).max(1.0) {
            break;
        }
        let mut d_xi = (a22 * g1 - a12 * g2) / det;
        let mut d_eta = (a11 * g2 - a12 * g1) / det;
        // Damping keeps the iteration stable on warped faces.
        let scale = d_xi.abs().max(d_eta.abs());
        if scale > 0.5 {
            d_xi *= 0.5 / scale;
            d_eta *= 0.5 / scale;
        }
        xi += d_xi;
        eta += d_eta;
        clamp_parametric(kind, &mut xi, &mut eta);
        if d_xi.abs() + d_eta.abs() < 1e-13 {
            break;
        }
    }

    let values = shape::evaluate(kind, xi, eta, 0.0);
    if values.len() != face_nodes.len() {
        return None;
    }
    let mut x = [0.0; 3];
    let mut dxi = [0.0; 3];
    let mut deta = [0.0; 3];
    for (a, &node) in face_nodes.iter().enumerate() {
        let c = *coords.get(node)?;
        for i in 0..3 {
            x[i] += values.n[a] * c[i];
            dxi[i] += values.d[a][0] * c[i];
            deta[i] += values.d[a][1] * c[i];
        }
    }
    let normal = normalize(cross(dxi, deta))?;
    let r = [p[0] - x[0], p[1] - x[1], p[2] - x[2]];
    Some(FaceWeights {
        nodes: face_nodes.to_vec(),
        weights: values.n,
        point: x,
        normal,
        clearance: dot(r, normal),
        distance: dot(r, r).sqrt(),
    })
}

/// Master faces of a named surface: `(global face nodes, owning element)`.
fn surface_faces(model: &Model, name: &str) -> Result<Vec<(Vec<usize>, usize)>, SolveError> {
    let surface = model
        .surfaces
        .get(&name.trim().to_ascii_uppercase())
        .ok_or_else(|| SolveError::InvalidMpc(format!("unknown surface '{name}'")))?;
    let mut faces = Vec::with_capacity(surface.faces.len());
    for &(element, label) in &surface.faces {
        let Some(elem) = model.elements.get(element) else {
            continue;
        };
        let local = ccx_contact::surface_face_nodes(&elem.etype, label).map_err(|error| {
            SolveError::InvalidMpc(format!(
                "surface '{name}', element {} face {label}: {error}",
                elem.id
            ))
        })?;
        let nodes: Vec<usize> = local
            .iter()
            .map(|&local| elem.nodes.get(local).copied().unwrap_or(usize::MAX))
            .collect();
        if nodes.iter().any(|&node| node >= model.nodes.len()) {
            continue;
        }
        faces.push((nodes, element));
    }
    if faces.is_empty() {
        return Err(SolveError::InvalidMpc(format!(
            "surface '{name}' has no usable element faces"
        )));
    }
    Ok(faces)
}

/// Nodes of a surface (element faces or `TYPE=NODE`).
fn surface_nodes(model: &Model, name: &str) -> Result<Vec<usize>, SolveError> {
    let surface = model
        .surfaces
        .get(&name.trim().to_ascii_uppercase())
        .ok_or_else(|| SolveError::InvalidMpc(format!("unknown surface '{name}'")))?;
    if !surface.nodes.is_empty() {
        let mut nodes = surface.nodes.clone();
        nodes.sort_unstable();
        nodes.dedup();
        return Ok(nodes);
    }
    let faces = surface_faces(model, name)?;
    let mut nodes: Vec<usize> = faces.into_iter().flat_map(|(nodes, _)| nodes).collect();
    nodes.sort_unstable();
    nodes.dedup();
    Ok(nodes)
}

/// Tributary-area weights of the nodes of a facial surface.
///
/// Mirrors `couplings.f` lines 630-690: every face is integrated with its
/// Gauss rule, `area_nodal(a) += weight * det(J) * N_a`, and the nodal areas
/// are normalised by the total surface area.
pub fn face_area_weights(model: &Model, name: &str) -> Result<Vec<(usize, f64)>, SolveError> {
    let faces = surface_faces(model, name)?;
    let mut weights: std::collections::BTreeMap<usize, f64> = std::collections::BTreeMap::new();
    for (nodes, _) in &faces {
        let Some(kind) = face_kind(nodes.len()) else {
            continue;
        };
        let rule: Vec<([f64; 2], f64)> = match kind {
            ShapeKind::Tri3 => vec![([1.0 / 3.0, 1.0 / 3.0], 0.5)],
            ShapeKind::Tri6 => ccx_fem::quadrature::tri(7)
                .into_iter()
                .map(|q| ([q.point[0], q.point[1]], q.weight))
                .collect(),
            ShapeKind::Quad4 => ccx_fem::quadrature::quad(2)
                .into_iter()
                .map(|q| ([q.point[0], q.point[1]], q.weight))
                .collect(),
            ShapeKind::Quad8 => ccx_fem::quadrature::quad(3)
                .into_iter()
                .map(|q| ([q.point[0], q.point[1]], q.weight))
                .collect(),
            _ => continue,
        };
        for (point, weight) in rule {
            let values = shape::evaluate(kind, point[0], point[1], 0.0);
            let mut dxi = [0.0; 3];
            let mut deta = [0.0; 3];
            for (a, &node) in nodes.iter().enumerate() {
                let c = model.nodes[node].x;
                for i in 0..3 {
                    dxi[i] += values.d[a][0] * c[i];
                    deta[i] += values.d[a][1] * c[i];
                }
            }
            let area = dot(cross(dxi, deta), cross(dxi, deta)).sqrt() * weight;
            if !area.is_finite() || area <= 0.0 {
                continue;
            }
            for (a, &node) in nodes.iter().enumerate() {
                *weights.entry(node).or_insert(0.0) += area * values.n[a];
            }
        }
    }
    let total: f64 = weights.values().sum();
    if !total.is_finite() || total <= 0.0 {
        return Err(SolveError::InvalidMpc(format!(
            "surface '{name}' has zero area"
        )));
    }
    Ok(weights
        .into_iter()
        .map(|(node, weight)| (node, weight / total))
        .collect())
}

/// Generate the `*TIE` MPCs of `ties`.
///
/// For every slave node the closest master face is selected and the node is
/// tied to the face nodes with the shape weights of the projection
/// (`gentiedmpc.f`).  Dofs 1..3 (translations) are tied; the master dofs
/// must exist in the [`DofMap`].
pub fn generate_tied_mpcs(
    model: &Model,
    dofmap: &DofMap,
    ties: &[TieDefinition],
) -> Result<Vec<MpcEquation>, SolveError> {
    let coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
    let mut equations = Vec::new();
    for tie in ties {
        let master_faces = surface_faces(model, &tie.master_surface)?;
        let slave_nodes = surface_nodes(model, &tie.slave_surface)?;
        let tolerance = tie.tolerance.unwrap_or_else(|| {
            let mean = master_faces
                .iter()
                .map(|(nodes, _)| {
                    let mut d = 0.0;
                    for pair in nodes.windows(2) {
                        let a = coords[pair[0]];
                        let b = coords[pair[1]];
                        d += dot(
                            [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
                            [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
                        )
                        .sqrt();
                    }
                    d
                })
                .sum::<f64>()
                / master_faces.len() as f64;
            0.025 * mean
        });
        for &node in &slave_nodes {
            let p = coords[node];
            let mut best: Option<FaceWeights> = None;
            for (face_nodes, _) in &master_faces {
                let Some(projection) = project_on_face(face_nodes, &coords, p) else {
                    continue;
                };
                if best
                    .as_ref()
                    .is_none_or(|current| projection.distance < current.distance)
                {
                    best = Some(projection);
                }
            }
            let Some(projection) = best else {
                continue;
            };
            if projection.distance > tolerance {
                continue;
            }
            for component in 0..3 {
                let Some(slave) = dofmap.dof(node, component) else {
                    continue;
                };
                let mut terms = Vec::with_capacity(projection.nodes.len());
                let mut sum = 0.0;
                for (a, &master) in projection.nodes.iter().enumerate() {
                    let weight = projection.weights[a];
                    if weight.abs() <= 1e-14 {
                        continue;
                    }
                    let Some(master_dof) = dofmap.dof(master, component) else {
                        continue;
                    };
                    terms.push((master_dof, weight));
                    sum += weight;
                }
                if terms.is_empty() || (sum - 1.0).abs() > 1e-6 {
                    continue;
                }
                equations.push(MpcEquation {
                    slave,
                    constant: 0.0,
                    terms,
                });
            }
        }
    }
    Ok(equations)
}

/// Levi-Civita symbol used by the rigid-body MPCs (`e` of `rigidmpc.f`).
fn levi_civita(i: usize, j: usize, k: usize) -> f64 {
    match (i, j, k) {
        (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
        (0, 2, 1) | (1, 0, 2) | (2, 1, 0) => -1.0,
        _ => 0.0,
    }
}

/// One `*CYCLIC SYMMETRY MODEL` definition recovered from the deck.
///
/// `ccx-model` does not store this card yet, so the CLI reads it from the raw
/// text (like `*BOUNDARY, FIXED`) and passes it to
/// [`apply_cyclic_symmetry`].  The fields mirror `cs`/`csab` in
/// `../src/cyclicsymmetrymodels.f`: `N`, `NGRAPH`, the axis point and direction
/// (`csab(1..6)`), and the optional `TIE=`/`ELSET=`/`CONTACT` selectors.
#[derive(Debug, Clone, PartialEq)]
pub struct CyclicSymmetryDefinition {
    /// `N=` number of physical sectors.
    pub sectors: usize,
    /// `NGRAPH=` number of sectors for output (`1` = no expansion).
    pub ngraph: usize,
    /// Point on the rotation axis (`csab(1..3)`).
    pub axis_point: [f64; 3],
    /// Direction of the axis (`csab(4..6)-csab(1..3)`).
    pub axis_dir: [f64; 3],
    /// `TIE=` name (upper-cased), if given.
    pub tie_name: Option<String>,
    /// `ELSET=` name (upper-cased), if given.
    pub elset: Option<String>,
    /// `CONTACT` parameter.
    pub contact: bool,
}

/// Turn the `*TIE, CYCLIC SYMMETRY` ties of a model into ordinary
/// `*EQUATION`s and remove them from [`Model::ties`].
///
/// The node pairing and the rotation are delegated to `ccx-cyclic`
/// (`build_map`/`cyclic_equations`), which reproduces
/// `../src/generatecycmpcs.f`: with the left/dependent (`*TIE` slave) and
/// right/independent (`*TIE` master) seam, `u_right = R u_left`.
///
/// `ccx-model` does not carry `*CYCLIC SYMMETRY MODEL`; the CLI parses it into
/// [`CyclicSymmetryDefinition`] values and calls this function before solving.
/// The generated equations are appended to `initial_equations` and to every
/// step's equation list, so the static, nonlinear and frequency drivers all
/// honour them.  A cyclic tie without a matching definition is a clear error
/// (solving it as a plain tie would silently ignore the rotation).
pub fn apply_cyclic_symmetry(
    model: &mut Model,
    definitions: &[CyclicSymmetryDefinition],
) -> Result<(), SolveError> {
    apply_cyclic_symmetry_with_diameter(model, definitions, 1)
}

/// Cyclic symmetry for a selected nodal diameter
/// (`*SELECT CYCLIC SYMMETRY MODES,NMIN/NMAX`).
pub fn apply_cyclic_symmetry_with_diameter(
    model: &mut Model,
    definitions: &[CyclicSymmetryDefinition],
    diameter: usize,
) -> Result<(), SolveError> {
    if definitions.is_empty() {
        return Ok(());
    }
    let dofmap = DofMap::build(model);
    let cyclic_ties = model.ties.iter().filter(|tie| tie.cyclic_symmetry).count();
    let mut generated: Vec<ccx_model::Equation> = Vec::new();
    let mut used_definitions = vec![false; definitions.len()];

    for tie in &model.ties {
        if !tie.cyclic_symmetry {
            continue;
        }
        let definition = definitions
            .iter()
            .enumerate()
            .find(|(index, definition)| {
                !used_definitions[*index]
                    && definition
                        .tie_name
                        .as_ref()
                        .is_none_or(|name| name.eq_ignore_ascii_case(&tie.name))
            })
            .map(|(index, definition)| {
                used_definitions[index] = true;
                definition
            })
            .ok_or_else(|| {
                SolveError::InvalidMpc(format!(
                    "*TIE '{}': CYCLIC SYMMETRY needs a *CYCLIC SYMMETRY MODEL card",
                    tie.name
                ))
            })?;
        let left = surface_nodes(model, &tie.slave_surface)?;
        let right = surface_nodes(model, &tie.master_surface)?;
        let tolerance = {
            let axis = {
                let n = (definition.axis_dir[0] * definition.axis_dir[0]
                    + definition.axis_dir[1] * definition.axis_dir[1]
                    + definition.axis_dir[2] * definition.axis_dir[2])
                    .sqrt();
                [
                    definition.axis_dir[0] / n,
                    definition.axis_dir[1] / n,
                    definition.axis_dir[2] / n,
                ]
            };
            let max_radius = left
                .iter()
                .chain(right.iter())
                .map(|&node| {
                    let p = model.nodes[node].x;
                    let r = [
                        p[0] - definition.axis_point[0],
                        p[1] - definition.axis_point[1],
                        p[2] - definition.axis_point[2],
                    ];
                    let axial = r[0] * axis[0] + r[1] * axis[1] + r[2] * axis[2];
                    ((r[0] - axial * axis[0]).powi(2)
                        + (r[1] - axial * axis[1]).powi(2)
                        + (r[2] - axial * axis[2]).powi(2))
                    .sqrt()
                })
                .fold(0.0_f64, f64::max);
            let coords: Vec<[f64; 3]> = right.iter().map(|&node| model.nodes[node].x).collect();
            let mut total = 0.0;
            for (index, &point) in coords.iter().enumerate() {
                let nearest = coords
                    .iter()
                    .enumerate()
                    .filter(|&(other, _)| other != index)
                    .map(|(_, &other)| {
                        let d = [
                            point[0] - other[0],
                            point[1] - other[1],
                            point[2] - other[2],
                        ];
                        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
                    })
                    .fold(f64::INFINITY, f64::min);
                if nearest.is_finite() {
                    total += nearest;
                }
            }
            let spacing = total / coords.len().max(1) as f64;
            // `cyclicsymmetrymodels.f:610-643` uses 1e-10 times this spacing.
            // `ccx-cyclic` also treats the tolerance as the "on-axis" radius,
            // so a *TIE `POSITION TOLERANCE` of 1.0 (as in the reference
            // decks) cannot be passed through unchanged.  A small fraction of
            // the node spacing accepts the rounded seam coordinates of the
            // decks while staying far below the actual spacing.
            let candidate = 1.0e-3 * spacing.max(1.0e-12 * max_radius.max(1.0));
            match tie.position_tolerance {
                Some(given) if given.is_finite() && given > 0.0 => given.min(candidate),
                _ => candidate,
            }
        };
        let options = ccx_cyclic::CyclicOptions {
            sectors: definition.sectors,
            angle_deg: 360.0 / definition.sectors.max(1) as f64,
            axis_point: definition.axis_point,
            axis_dir: definition.axis_dir,
            tolerance,
        };
        let sides = ccx_cyclic::CyclicSides::new(left, right);
        let coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
        let mut map = ccx_cyclic::build_map(&coords, &sides, &options).map_err(|error| {
            SolveError::InvalidMpc(format!("*TIE '{}': cyclic symmetry: {error}", tie.name))
        })?;
        if map.pairs.is_empty() {
            // The sector may be oriented the other way round.  CalculiX
            // derives the sign from the geometry (`csab` and
            // `cyclicsymmetrymodels.f:645-760`); try the opposite rotation
            // before reporting a failed pairing.
            let mut reversed = options;
            reversed.axis_dir = [
                -options.axis_dir[0],
                -options.axis_dir[1],
                -options.axis_dir[2],
            ];
            if let Ok(candidate) = ccx_cyclic::build_map(&coords, &sides, &reversed)
                && candidate.pairs.len() > map.pairs.len()
            {
                map = candidate;
            }
        }
        if !map.unmatched_left.is_empty() {
            return Err(SolveError::InvalidMpc(format!(
                "*TIE '{}': cyclic symmetry pairing incomplete: {} dependent node(s) have no \
                 counterpart (first: {:?})",
                tie.name,
                map.unmatched_left.len(),
                map.unmatched_left.first()
            )));
        }
        // CalculiX pairs every dependent node with the nearest independent
        // node; independent seam nodes that receive no dependent node are
        // simply unused.  `ccx_cyclic::cyclic_equations` refuses any
        // unmatched node, so clear the harmless independent leftovers.
        map.unmatched_right.clear();
        let has_rotations = sides
            .left
            .iter()
            .chain(sides.right.iter())
            .any(|&node| dofmap.dof(node, 3).is_some());
        let dofs_per_node = if has_rotations { 6 } else { 3 };
        let equations =
            ccx_cyclic::cyclic_equations_with_diameter(&map, dofs_per_node, 1.0e-12, diameter)
                .map_err(|error| {
                    SolveError::InvalidMpc(format!(
                        "*TIE '{}': cyclic symmetry coupling: {error}",
                        tie.name
                    ))
                })?;
        for equation in equations {
            let mut terms = Vec::with_capacity(equation.terms.len());
            for term in &equation.terms {
                if dofmap.dof(term.node, term.dof).is_some() {
                    terms.push(ccx_model::MpcTerm {
                        node: term.node,
                        dof: term.dof,
                        coef: term.coef,
                    });
                }
            }
            if terms.len() >= 2 {
                generated.push(ccx_model::Equation { terms });
            }
        }
    }

    if generated.is_empty() {
        if cyclic_ties > 0 {
            return Err(SolveError::InvalidMpc(
                "*TIE, CYCLIC SYMMETRY generated no coupling equations".to_string(),
            ));
        }
        return Ok(());
    }
    model.initial_equations.extend(generated.iter().cloned());
    for step in &mut model.steps {
        step.equations.extend(generated.iter().cloned());
    }
    model.ties.retain(|tie| !tie.cyclic_symmetry);
    Ok(())
}

/// Expand the datum-sector displacements of a cyclic model to `NGRAPH`
/// sectors (`src/arpackcs.c:1275-1300`, `doc/CalculiX.tex:21620-21631`).
///
/// Returns `(coordinates, displacements)` copy-major: node `i` of copy `k` is
/// at index `k*n + i`.  `NGRAPH=1` returns the sector unchanged.  The result is
/// geometric only: the `.frd` writer still uses the original model, so this is
/// the hook for a future `*CYCLIC SYMMETRY MODEL, NGRAPH>1` output path.
/// Copy-major `(coordinates, displacements)` of a revolution expansion.
pub type ExpandedCyclic = (Vec<[f64; 3]>, Vec<[f64; 3]>);

pub fn expand_cyclic_displacements(
    model: &Model,
    definition: &CyclicSymmetryDefinition,
    displacements: &[[f64; 3]],
) -> Result<ExpandedCyclic, SolveError> {
    if displacements.len() != model.nodes.len() {
        return Err(SolveError::InvalidOption {
            name: "cyclic expansion",
            detail: format!(
                "expected one displacement per node ({}), got {}",
                model.nodes.len(),
                displacements.len()
            ),
        });
    }
    let copies = definition.ngraph.max(1);
    let options = ccx_cyclic::CyclicOptions {
        sectors: copies,
        angle_deg: 360.0 / definition.sectors.max(1) as f64,
        axis_point: definition.axis_point,
        axis_dir: definition.axis_dir,
        tolerance: 1.0e-6,
    };
    let coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
    ccx_cyclic::expand_to_full(&coords, displacements, &options).map_err(|error| {
        SolveError::InvalidOption {
            name: "cyclic expansion",
            detail: error.to_string(),
        }
    })
}

/// Collect the `*COUPLING` and `*RIGID BODY` equations of a model.
///
/// The order follows the deck: couplings first, then rigid bodies.  An
/// equation is skipped when its slave dof is prescribed (a `*BOUNDARY`
/// always wins, like `gentiedmpc.f`/`rigidmpc.f`).
pub fn generate_equations(
    model: &Model,
    dofmap: &DofMap,
    prescribed: &[Option<f64>],
) -> Result<Vec<MpcEquation>, SolveError> {
    generate_equations_at(model, dofmap, prescribed, None)
}

/// [`generate_equations`] with the current displacement field for geometric
/// MPC labels.  `*MPC, BEAM` updates its Newton coefficients from
/// `x + u` (`../src/nonlinmpc.f` lines 731-826); passing `None` evaluates
/// them at the reference geometry.
pub(crate) fn generate_equations_at(
    model: &Model,
    dofmap: &DofMap,
    prescribed: &[Option<f64>],
    displacements: Option<&[f64]>,
) -> Result<Vec<MpcEquation>, SolveError> {
    let mut equations = Vec::new();

    // `*TIE` (`../src/ties.f`, `gentiedmpc.f`).  The parser stores every data
    // line as one tie.  Cyclic-symmetry and multistage ties need the sector
    // geometry (`*CYCLIC SYMMETRY MODEL`), which `ccx-model` does not carry,
    // so they are rejected explicitly instead of silently producing a
    // wrong (non-rotated) relation.
    let mut tie_definitions = Vec::new();
    for tie in &model.ties {
        if tie.cyclic_symmetry || tie.multistage {
            let parameter = if tie.multistage {
                "MULTISTAGE"
            } else {
                "CYCLIC SYMMETRY"
            };
            return Err(SolveError::InvalidMpc(format!(
                "*TIE '{}': {parameter} needs the cyclic-symmetry sector data \
                 (*CYCLIC SYMMETRY MODEL), which is not stored in ccx-model; \
                 only plain *TIE constraints are supported",
                tie.name
            )));
        }
        tie_definitions.push(TieDefinition {
            name: tie.name.clone(),
            slave_surface: tie.slave_surface.clone(),
            master_surface: tie.master_surface.clone(),
            tolerance: tie.position_tolerance,
            adjust: tie.adjust,
        });
    }
    if !tie_definitions.is_empty() {
        equations.extend(generate_tied_mpcs(model, dofmap, &tie_definitions)?);
    }

    // `*MPC, BEAM` (`../src/beammpc.f`, `nonlinmpc.f` lines 731-826).
    //
    // For two end nodes `a`, `b` the original enforces the constant-distance
    // condition `|x_a+u_a - x_b-u_b| = |x_a-x_b|`.  Its Newton linearisation
    // uses the direction `j` of the largest initial coordinate difference,
    // releases that direction (`ua_j = ub_j` at the initial geometry) and
    // keeps the other two relative translations: exactly the end release
    // used to connect two beam ends.  The auxiliary node of `beammpc.f`
    // only carries the Newton residual, so it collapses into the constant
    // part of the affine MPC.
    for definition in &model.mpcs {
        if !definition.label.eq_ignore_ascii_case("BEAM") {
            continue;
        }
        let Some(&nodea) = definition.nodes.first() else {
            return Err(SolveError::InvalidMpc(
                "*MPC BEAM needs two end nodes".to_string(),
            ));
        };
        let Some(&nodeb) = definition.nodes.get(1) else {
            return Err(SolveError::InvalidMpc(
                "*MPC BEAM needs two end nodes".to_string(),
            ));
        };
        if nodea >= model.nodes.len() || nodeb >= model.nodes.len() {
            return Err(SolveError::InvalidMpc(
                "*MPC BEAM references an unknown node".to_string(),
            ));
        }
        let xa = model.nodes[nodea].x;
        let xb = model.nodes[nodeb].x;
        let d0 = [xa[0] - xb[0], xa[1] - xb[1], xa[2] - xb[2]];
        let j = (0..3)
            .max_by(|&a, &b| d0[a].abs().total_cmp(&d0[b].abs()))
            .unwrap_or(0);
        let displacement = |node: usize, component: usize| {
            displacements
                .and_then(|u| {
                    dofmap
                        .dof(node, component)
                        .and_then(|dof| u.get(dof).copied())
                })
                .unwrap_or(0.0)
        };
        // Current geometry `x + u` (`nonlinmpc.f`).
        let d = [
            xa[0] + displacement(nodea, 0) - xb[0] - displacement(nodeb, 0),
            xa[1] + displacement(nodea, 1) - xb[1] - displacement(nodeb, 1),
            xa[2] + displacement(nodea, 2) - xb[2] - displacement(nodeb, 2),
        ];
        let k = (j + 1) % 3;
        let l = (k + 1) % 3;
        let cj = 2.0 * d[j];
        if !cj.is_finite() || cj.abs() < f64::MIN_POSITIVE {
            return Err(SolveError::InvalidMpc(format!(
                "*MPC BEAM nodes {} and {} coincide in direction {}",
                model.nodes[nodea].id,
                model.nodes[nodeb].id,
                j + 1
            )));
        }
        let ck = 2.0 * d[k];
        let cl = 2.0 * d[l];
        // Newton right-hand side for the total-displacement unknown:
        // `2d·(u_a-u_b) = |u_a0-u_b0|²`.  `nonlinmpc.f` stores this residual
        // in the auxiliary node; for the affine MPC it is the constant term
        // `|rel0|² / cj` (derived from `|d|²-|d0|²` plus the current
        // displacement shift of the Newton step).
        let rel = [
            displacement(nodea, 0) - displacement(nodeb, 0),
            displacement(nodea, 1) - displacement(nodeb, 1),
            displacement(nodea, 2) - displacement(nodeb, 2),
        ];
        let rhs = rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2];
        let Some(slave) = dofmap.dof(nodea, j) else {
            return Err(SolveError::InvalidMpc(format!(
                "*MPC BEAM end node {} has no dof {}",
                model.nodes[nodea].id,
                j + 1
            )));
        };
        let mut terms = Vec::new();
        // `u_a,j = (-ck u_a,k - cl u_a,l + cj u_b,j + ck u_b,k
        //           + cl u_b,l - rhs) / cj`.
        for (component, coefficient) in [(k, -ck / cj), (l, -cl / cj)] {
            if coefficient == 0.0 {
                continue;
            }
            if let Some(dof) = dofmap.dof(nodea, component) {
                terms.push((dof, coefficient));
            }
        }
        for (component, coefficient) in [(j, 1.0), (k, ck / cj), (l, cl / cj)] {
            if coefficient == 0.0 {
                continue;
            }
            if let Some(dof) = dofmap.dof(nodeb, component) {
                terms.push((dof, coefficient));
            }
        }
        // At the reference geometry the Newton residual vanishes; with the
        // current displacements it is carried by the constant term.
        equations.push(MpcEquation {
            slave,
            constant: rhs / cj,
            terms,
        });
    }

    for coupling in &model.couplings {
        if coupling.nodes.is_empty() {
            continue;
        }
        let reference = coupling.ref_node;
        if reference >= model.nodes.len() {
            continue;
        }
        let ref_x = model.nodes[reference].x;
        match coupling.kind {
            ccx_model::CouplingKind::Kinematic => {
                for &node in &coupling.nodes {
                    if node >= model.nodes.len() || node == reference {
                        continue;
                    }
                    let x = model.nodes[node].x;
                    let r = [ref_x[0] - x[0], ref_x[1] - x[1], ref_x[2] - x[2]];
                    let selected: Vec<usize> = if coupling.dofs.is_empty() {
                        vec![0, 1, 2]
                    } else {
                        coupling
                            .dofs
                            .iter()
                            .copied()
                            .filter(|dof| *dof < 3)
                            .collect()
                    };
                    for &component in &selected {
                        let Some(slave) = dofmap.dof(node, component) else {
                            continue;
                        };
                        if prescribed.get(slave).is_some_and(Option::is_some) {
                            continue;
                        }
                        let mut terms = Vec::new();
                        if let Some(dof) = dofmap.dof(reference, component) {
                            terms.push((dof, 1.0));
                        }
                        // u_node = u_ref - sum_l c_jl theta_l, with
                        // c_jl = sum_k eps(j,l,k) (x_ref - x_node)_k
                        // (`rigidmpc.f` lines 95-124).
                        for axis in 0..3 {
                            let Some(dof) = dofmap.dof(reference, 3 + axis) else {
                                continue;
                            };
                            let coefficient: f64 =
                                (0..3).map(|k| levi_civita(component, axis, k) * r[k]).sum();
                            if coefficient != 0.0 {
                                terms.push((dof, -coefficient));
                            }
                        }
                        if terms.is_empty() {
                            continue;
                        }
                        equations.push(MpcEquation {
                            slave,
                            constant: 0.0,
                            terms,
                        });
                    }
                }
            }
            ccx_model::CouplingKind::Distributing => {
                // `*DISTRIBUTING` creates no displacement MPC: the reference
                // load is distributed over the surface by
                // `cloaddistributing.f` (see `crate::loads`).  The reference
                // node carries no active dof.
            }
        }
    }

    for body in &model.rigid_bodies {
        let Some(reference) = body.ref_node.filter(|&n| n < model.nodes.len()) else {
            continue;
        };
        let mut nodes = Vec::new();
        if let Some(elset) = &body.elset
            && let Some(elements) = model.element_set(elset)
        {
            for &element in elements {
                if let Some(elem) = model.elements.get(element) {
                    nodes.extend_from_slice(&elem.nodes);
                }
            }
        }
        if let Some(nset) = &body.nset
            && let Some(set) = model.node_set(nset)
        {
            nodes.extend_from_slice(set);
        }
        nodes.sort_unstable();
        nodes.dedup();
        nodes.retain(|&node| node < model.nodes.len() && node != reference);
        if nodes.is_empty() {
            continue;
        }
        let ref_x = model.nodes[reference].x;
        for &node in &nodes {
            let x = model.nodes[node].x;
            let r = [ref_x[0] - x[0], ref_x[1] - x[1], ref_x[2] - x[2]];
            for component in 0..3 {
                let Some(slave) = dofmap.dof(node, component) else {
                    continue;
                };
                if prescribed.get(slave).is_some_and(Option::is_some) {
                    continue;
                }
                let mut terms = Vec::new();
                if let Some(dof) = dofmap.dof(reference, component) {
                    terms.push((dof, 1.0));
                }
                for axis in 0..3 {
                    let Some(dof) = dofmap.dof(reference, 3 + axis) else {
                        continue;
                    };
                    let coefficient: f64 =
                        (0..3).map(|k| levi_civita(component, axis, k) * r[k]).sum();
                    if coefficient != 0.0 {
                        terms.push((dof, -coefficient));
                    }
                }
                if terms.is_empty() {
                    continue;
                }
                equations.push(MpcEquation {
                    slave,
                    constant: 0.0,
                    terms,
                });
            }
        }
    }

    Ok(equations)
}

/// Node count helper used by the tests and by callers building tie meshes.
pub fn element_face_nodes(etype: &ElementType, face: ccx_model::FaceLabel) -> Option<Vec<usize>> {
    ccx_contact::surface_face_nodes(etype, face).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Elastic, ElasticType, Element, ElementType, Material, Section};

    /// Two stacked unit cubes sharing the z=1 interface.
    fn two_cubes() -> Model {
        let mut coords = Vec::new();
        for z in [0.0, 1.0, 2.0] {
            for &(x, y) in &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                coords.push([x, y, z]);
            }
        }
        let mut model = Model::new();
        for (i, c) in coords.iter().enumerate() {
            model.add_node((i + 1) as i32, *c).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: vec![0, 1, 2, 3, 4, 5, 6, 7],
            elset: None,
        });
        model.elements.push(Element {
            id: 2,
            etype: ElementType::C3D8,
            nodes: vec![4, 5, 6, 7, 8, 9, 10, 11],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.element_map.insert(2, 1);
        model.materials.push(Material {
            name: "M".to_string(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 1000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0, 1],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
    }

    #[test]
    fn projection_of_a_flat_quad_reproduces_the_point() {
        let model = two_cubes();
        let coords: Vec<[f64; 3]> = model.nodes.iter().map(|n| n.x).collect();
        // Top face of the lower cube (S2 of element 1, nodes 4,5,6,7).
        let projection =
            project_on_face(&[4, 5, 6, 7], &coords, [0.3, 0.7, 1.2]).expect("projection");
        assert!((projection.point[0] - 0.3).abs() < 1e-12);
        assert!((projection.point[1] - 0.7).abs() < 1e-12);
        assert!((projection.point[2] - 1.0).abs() < 1e-12);
        assert!((projection.normal[2] - 1.0).abs() < 1e-12);
        let sum: f64 = projection.weights.iter().sum();
        assert!((sum - 1.0).abs() < 1e-12);
    }

    #[test]
    fn tie_generates_three_mpcs_per_slave_node() {
        let mut model = two_cubes();
        model.surfaces.insert(
            "SMAST".to_string(),
            ccx_model::Surface {
                name: "SMAST".to_string(),
                faces: vec![(0, ccx_model::FaceLabel::S(2))],
                nodes: Vec::new(),
            },
        );
        model.surfaces.insert(
            "SSLAV".to_string(),
            ccx_model::Surface {
                name: "SSLAV".to_string(),
                faces: vec![(1, ccx_model::FaceLabel::S(1))],
                nodes: Vec::new(),
            },
        );
        let dofmap = DofMap::build(&model);
        let ties = vec![TieDefinition {
            name: "T1".to_string(),
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            tolerance: None,
            adjust: true,
        }];
        let equations = generate_tied_mpcs(&model, &dofmap, &ties).unwrap();
        // Four slave nodes x three translations.
        assert_eq!(equations.len(), 12);
        for equation in &equations {
            let sum: f64 = equation.terms.iter().map(|(_, c)| c).sum();
            assert!((sum - 1.0).abs() < 1e-9, "weights sum to one");
        }
    }

    #[test]
    fn area_weights_are_normalised() {
        let mut model = two_cubes();
        model.surfaces.insert(
            "TOP".to_string(),
            ccx_model::Surface {
                name: "TOP".to_string(),
                faces: vec![(0, ccx_model::FaceLabel::S(2))],
                nodes: Vec::new(),
            },
        );
        let weights = face_area_weights(&model, "TOP").unwrap();
        let sum: f64 = weights.iter().map(|(_, w)| w).sum();
        assert!((sum - 1.0).abs() < 1e-12);
        assert_eq!(weights.len(), 4);
        for (_, weight) in weights {
            assert!((weight - 0.25).abs() < 1e-12);
        }
    }

    #[test]
    fn kinematic_coupling_uses_the_reference_rotations() {
        let mut model = two_cubes();
        model.couplings.push(ccx_model::Coupling {
            name: "C1".to_string(),
            kind: ccx_model::CouplingKind::Kinematic,
            nodes: vec![4, 5, 6, 7],
            ref_node: 8,
            dofs: vec![0, 1, 2],
            surface: None,
            orientation: None,
            cyclic_symmetry: false,
        });
        let dofmap = DofMap::build(&model);
        // The reference node is in the mesh, so it already has 3 dofs; the
        // rotations do not exist unless `DofMap` adds them.  The generator
        // must still emit the translation equations.
        let equations = generate_equations(&model, &dofmap, &vec![None; dofmap.ndof]).unwrap();
        assert_eq!(equations.len(), 12);
        let reference_dofs: Vec<usize> = (0..3)
            .filter_map(|component| dofmap.dof(8, component))
            .collect();
        for equation in &equations {
            let masters: Vec<usize> = equation.terms.iter().map(|(d, _)| *d).collect();
            assert!(masters.iter().any(|dof| reference_dofs.contains(dof)));
        }
    }

    #[test]
    fn model_ties_are_generated_and_cyclic_ties_are_rejected() {
        let mut model = two_cubes();
        model.surfaces.insert(
            "SMAST".to_string(),
            ccx_model::Surface {
                name: "SMAST".to_string(),
                faces: vec![(0, ccx_model::FaceLabel::S(2))],
                nodes: Vec::new(),
            },
        );
        model.surfaces.insert(
            "SSLAV".to_string(),
            ccx_model::Surface {
                name: "SSLAV".to_string(),
                faces: vec![(1, ccx_model::FaceLabel::S(1))],
                nodes: Vec::new(),
            },
        );
        model.ties.push(ccx_model::Tie {
            name: "T1".to_string(),
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            ..Default::default()
        });
        let dofmap = DofMap::build(&model);
        let equations = generate_equations(&model, &dofmap, &vec![None; dofmap.ndof]).unwrap();
        assert_eq!(equations.len(), 12);
        model.ties[0].cyclic_symmetry = true;
        assert!(matches!(
            generate_equations(&model, &dofmap, &vec![None; dofmap.ndof]),
            Err(SolveError::InvalidMpc(_))
        ));
    }

    #[test]
    fn rigid_body_ties_the_whole_set() {
        let mut model = two_cubes();
        model
            .node_sets
            .insert("RIGID".to_string(), vec![0, 1, 2, 3]);
        model.rigid_bodies.push(ccx_model::RigidBody {
            nset: Some("RIGID".to_string()),
            elset: None,
            ref_node: Some(8),
            rot_node: None,
        });
        let dofmap = DofMap::build(&model);
        let equations = generate_equations(&model, &dofmap, &vec![None; dofmap.ndof]).unwrap();
        assert_eq!(equations.len(), 12);
    }
}

#[cfg(test)]
mod beam_mpc_tests {
    use super::*;
    use ccx_model::{Element, ElementType, MpcDefinition};

    #[test]
    fn beam_mpc_releases_the_longest_direction() {
        let mut model = Model::new();
        model.add_node(1, [0.5, 0.0, 1.0]).unwrap();
        model.add_node(2, [0.5, 0.0, 6.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: vec![0, 1],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.mpcs.push(MpcDefinition {
            label: "BEAM".to_string(),
            nodes: vec![0, 1],
            references: vec!["1".into(), "2".into()],
            nonlinear: true,
        });
        let dofmap = DofMap::build(&model);
        let prescribed = vec![None; dofmap.ndof];
        let equations = generate_equations(&model, &dofmap, &prescribed).unwrap();
        assert_eq!(equations.len(), 1);
        // z is the largest difference (5), so node 1's z dof is dependent.
        assert_eq!(equations[0].slave, dofmap.dof(0, 2).unwrap());
        assert_eq!(equations[0].constant, 0.0);
        // The dependent z is released to the other node's z.
        assert!(
            equations[0]
                .terms
                .iter()
                .any(|&(dof, coef)| dof == dofmap.dof(1, 2).unwrap() && (coef - 1.0).abs() < 1e-12)
        );
    }

    #[test]
    fn beam_mpc_updates_its_newton_constant() {
        let mut model = Model::new();
        model.add_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [0.0, 0.0, 5.0]).unwrap();
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: vec![0, 1],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.mpcs.push(MpcDefinition {
            label: "BEAM".to_string(),
            nodes: vec![0, 1],
            references: vec!["1".into(), "2".into()],
            nonlinear: true,
        });
        let dofmap = DofMap::build(&model);
        let prescribed = vec![None; dofmap.ndof];
        let mut u = vec![0.0; dofmap.ndof];
        u[dofmap.dof(1, 1).unwrap()] = 0.1; // node 2 moves in y
        let equations = generate_equations_at(&model, &dofmap, &prescribed, Some(&u)).unwrap();
        // |rel0|² = 0.01; cj = 2*dz = -10.
        assert!((equations[0].constant + 0.001).abs() < 1e-12);
    }
}

#[cfg(test)]
mod cyclic_tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn greencyc1_tie_is_converted_to_equations() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../test/greencyc1.inp");
        if !path.exists() {
            return;
        }
        let mut model = ccx_input::parse_file(&path).expect("parse");
        assert!(model.ties.iter().any(|tie| tie.cyclic_symmetry));
        let def = CyclicSymmetryDefinition {
            sectors: 12,
            ngraph: 12,
            axis_point: [0.0; 3],
            axis_dir: [1.0, 0.0, 0.0],
            tie_name: Some("T1".to_string()),
            elset: None,
            contact: false,
        };
        apply_cyclic_symmetry(&mut model, &[def]).expect("cyclic conversion");
        assert!(
            !model.initial_equations.is_empty(),
            "initial {} step {:?} ties {}",
            model.initial_equations.len(),
            model
                .steps
                .iter()
                .map(|s| s.equations.len())
                .collect::<Vec<_>>(),
            model.ties.len()
        );
        assert!(model.ties.iter().all(|tie| !tie.cyclic_symmetry));
    }

    #[test]
    fn sector_displacements_expand_to_ngraph_copies() {
        let mut model = Model::new();
        model.add_node(1, [1.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [2.0, 0.0, 0.0]).unwrap();
        let definition = CyclicSymmetryDefinition {
            sectors: 4,
            ngraph: 4,
            axis_point: [0.0; 3],
            axis_dir: [0.0, 0.0, 1.0],
            tie_name: None,
            elset: None,
            contact: false,
        };
        let displacements = [[0.1, 0.0, 0.0], [0.2, 0.0, 0.0]];
        let (coords, u) = expand_cyclic_displacements(&model, &definition, &displacements).unwrap();
        assert_eq!(coords.len(), 8);
        assert!((coords[2][0]).abs() < 1e-12);
        assert!((coords[2][1] - 1.0).abs() < 1e-12);
        assert!((u[2][1] - 0.1).abs() < 1e-12);
    }
}
