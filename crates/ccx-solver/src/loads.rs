//! Assembly of the external load vector.
//!
//! Handles `*CLOAD`, `*DLOAD` (pressure on element faces, gravity, body force
//! and centrifugal loading) and `*DSLOAD` (already converted to
//! [`ccx_model::Dload::Pressure`] by the parser).  Consistent nodal loads are
//! obtained from the element dispatch of [`crate::elements`], so the result
//! does not depend on the element family:
//!
//! * `*CLOAD` on dofs 4..6 (rotations of beams/shells) is assembled like any
//!   other dof.
//! * Pressure is supported on solid faces (`S*`/`P*`), plane/axisymmetric/
//!   membrane edges (`P1..P4`), shell faces (`SPOS`/`SNEG`) and shell edges,
//!   and beam faces (`P1`/`P2`).
//! * Gravity and body force act on every element with inertia: continuum and
//!   truss elements use the `ccx-fem` body-force vector, beams the
//!   `ccx-beam` routine, and axisymmetric/membrane/shell elements the
//!   consistent mass matrix (see [`crate::elements::consistent_body_force`]).
//!   A one-node `MASS` element contributes `m · g`.
//! * Centrifugal loading is exact (consistent) for every element that
//!   provides a mass matrix.  For plain solids and plane elements the radial
//!   body force is still evaluated at the element centroid (the historical
//!   behaviour of this solver, kept bit-identical); those elements are small
//!   compared with the radius of rotation, which is documented as an
//!   approximation.

use ccx_model::{Dload, ElementFamily, Model, Step};

use crate::{
    SolveError, consistent_body_force, dofmap::DofMap, element_pressure_displaced, point_mass,
};

/// Assemble the external load vector of one step.
///
/// The returned vector is indexed by global dof.  Loads on nodes without dofs
/// are ignored; a missing material/section or density is an error for loads
/// that need them.
pub fn assemble_loads(model: &Model, dofmap: &DofMap, step: &Step) -> Result<Vec<f64>, SolveError> {
    assemble_loads_scaled(model, dofmap, step, 1.0)
}

/// Assemble the external load vector scaled by `load_factor`.
///
/// CalculiX ramps the loads of a `*STATIC` step linearly in the increments
/// (`src/tempload.f`: `xloadact=xloadold+(xload-xloadold)*reltime` with
/// `reltime = theta + dtheta`, i.e. `i/N` at the end of increment `i`).
/// Scaling the magnitude of every `*CLOAD`/`*DLOAD` entry is exactly that
/// ramp.  A factor of 1.0 reproduces [`assemble_loads`] bit for bit.
pub fn assemble_loads_scaled(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
) -> Result<Vec<f64>, SolveError> {
    assemble_loads_with_amplitudes(model, dofmap, step, load_factor, None, 1.0, None)
}

/// Load vector with the `*AMPLITUDE` curves evaluated at a given time.
///
/// `time` is the time inside the current step and `total_time` the cumulative
/// analysis time.  An amplitude declared with `TIME=TOTAL TIME` uses the
/// latter, every other amplitude the former (the `amta`/`namta` convention of
/// `../src/amplitudes.f`).  `*CLOAD` keeps the last-wins rule; the amplitude
/// of the last entry for a node/dof wins with it.
pub fn assemble_loads_at(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    time: f64,
    total_time: f64,
) -> Result<Vec<f64>, SolveError> {
    assemble_loads_with_amplitudes(
        model,
        dofmap,
        step,
        load_factor,
        Some((time, total_time)),
        1.0,
        None,
    )
}

/// Like [`assemble_loads_at`] with pressure loads evaluated on the deformed
/// geometry `coords + displacement` (`NLGEOM` follower pressure).
pub fn assemble_loads_at_displaced(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    time: f64,
    total_time: f64,
    displacement: Option<&[[f64; 3]]>,
) -> Result<Vec<f64>, SolveError> {
    assemble_loads_with_amplitudes(
        model,
        dofmap,
        step,
        load_factor,
        Some((time, total_time)),
        1.0,
        displacement,
    )
}

/// Like [`assemble_loads_at`] but loads without `*AMPLITUDE` are ramped by
/// `ramp` (`tempload.f`: `xloadact = xloadold + (xload-xloadold)*reltime`).
/// Dynamic steps ramp from zero at the start of the first step to the full
/// value at the end (`reltime = theta+dtheta`); later steps inherit the full
/// target.
pub fn assemble_loads_at_ramped(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    time: f64,
    total_time: f64,
    ramp: f64,
) -> Result<Vec<f64>, SolveError> {
    assemble_loads_with_amplitudes(
        model,
        dofmap,
        step,
        load_factor,
        Some((time, total_time)),
        ramp,
        None,
    )
}

fn amplitude_factor(model: &Model, name: &str, times: Option<(f64, f64)>, ramp: f64) -> f64 {
    let Some((time, total_time)) = times else {
        return ramp;
    };
    let Some(amplitude) = model.amplitude(name) else {
        return ramp;
    };
    let argument = if amplitude.total_time {
        total_time
    } else {
        time
    };
    amplitude.value(argument)
}

/// A `*COUPLING, *DISTRIBUTING` surface ready to distribute reference loads
/// (`../src/couplings.f` lines 560-960).
struct DistributingLoad {
    ref_node: usize,
    /// Local surface axes `e1, e2, e3`.
    axes: [[f64; 3]; 3],
    /// One row per surface node and global component (`coeffc(0..6)` of
    /// `couplings.f`), in node-major/component-minor order.
    rows: Vec<(usize, [f64; 6])>,
}

/// Build the distributing coefficients of every `*COUPLING, *DISTRIBUTING`.
fn distributing_couplings(model: &Model) -> Result<Vec<DistributingLoad>, SolveError> {
    let mut out = Vec::new();
    for coupling in &model.couplings {
        if coupling.kind != ccx_model::CouplingKind::Distributing {
            continue;
        }
        let Some(surface) = &coupling.surface else {
            continue;
        };
        let weights = crate::mpc::face_area_weights(model, surface)?;
        if weights.is_empty() || coupling.ref_node >= model.nodes.len() {
            continue;
        }
        let mut cg = [0.0; 3];
        for &(node, weight) in &weights {
            for (axis, value) in cg.iter_mut().enumerate() {
                *value += model.nodes[node].x[axis] * weight;
            }
        }
        let mut inertia = [[0.0; 3]; 3];
        for &(node, weight) in &weights {
            let r = [
                model.nodes[node].x[0] - cg[0],
                model.nodes[node].x[1] - cg[1],
                model.nodes[node].x[2] - cg[2],
            ];
            for row in 0..3 {
                for column in 0..3 {
                    inertia[row][column] += r[row] * r[column] * weight;
                }
            }
        }
        let (_, vectors) = symmetric_eigen(inertia);
        // `couplings.f`: e1 = z(:,3), e2 = z(:,2), e3 = e1 x e2.
        let e1 = [vectors[0][2], vectors[1][2], vectors[2][2]];
        let e2 = [vectors[0][1], vectors[1][1], vectors[2][1]];
        let e3 = [
            e1[1] * e2[2] - e1[2] * e2[1],
            e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0],
        ];
        let axes = [e1, e2, e3];
        let mut sums = [0.0; 3];
        for &(node, weight) in &weights {
            let r = [
                model.nodes[node].x[0] - cg[0],
                model.nodes[node].x[1] - cg[1],
                model.nodes[node].x[2] - cg[2],
            ];
            for axis in 0..3 {
                let d = axes[axis][0] * r[0] + axes[axis][1] * r[1] + axes[axis][2] * r[2];
                let rp = [
                    r[0] - d * axes[axis][0],
                    r[1] - d * axes[axis][1],
                    r[2] - d * axes[axis][2],
                ];
                sums[axis] += (rp[0] * rp[0] + rp[1] * rp[1] + rp[2] * rp[2]) * weight;
            }
        }
        let pcg = [
            model.nodes[coupling.ref_node].x[0] - cg[0],
            model.nodes[coupling.ref_node].x[1] - cg[1],
            model.nodes[coupling.ref_node].x[2] - cg[2],
        ];
        let pcl = [
            pcg[0] * e1[0] + pcg[1] * e1[1] + pcg[2] * e1[2],
            pcg[0] * e2[0] + pcg[1] * e2[1] + pcg[2] * e2[2],
            pcg[0] * e3[0] + pcg[1] * e3[1] + pcg[2] * e3[2],
        ];
        let mut rows = Vec::with_capacity(weights.len() * 3);
        for &(node, weight) in &weights {
            let r = [
                model.nodes[node].x[0] - cg[0],
                model.nodes[node].x[1] - cg[1],
                model.nodes[node].x[2] - cg[2],
            ];
            let mut rp = [[0.0; 3]; 3];
            for axis in 0..3 {
                let d = axes[axis][0] * r[0] + axes[axis][1] * r[1] + axes[axis][2] * r[2];
                rp[axis] = [
                    r[0] - d * axes[axis][0],
                    r[1] - d * axes[axis][1],
                    r[2] - d * axes[axis][2],
                ];
            }
            for component in 0..3 {
                let (a, b) = match component {
                    0 => (1, 2),
                    1 => (2, 0),
                    _ => (0, 1),
                };
                let mut trans = [0.0; 3];
                let mut rot = [0.0; 3];
                for axis in 0..3 {
                    trans[axis] = axes[axis][component] * weight;
                    rot[axis] = if sums[axis].abs() > f64::MIN_POSITIVE {
                        (axes[axis][a] * rp[axis][b] - axes[axis][b] * rp[axis][a]) * weight
                            / sums[axis]
                    } else {
                        0.0
                    };
                }
                // Correction for a force not in the center of gravity.
                trans[0] += rot[1] * pcl[2] - rot[2] * pcl[1];
                trans[1] += rot[2] * pcl[0] - rot[0] * pcl[2];
                trans[2] += rot[0] * pcl[1] - rot[1] * pcl[0];
                let row = [trans[0], trans[1], trans[2], rot[0], rot[1], rot[2]];
                rows.push((node, row));
            }
        }
        out.push(DistributingLoad {
            ref_node: coupling.ref_node,
            axes,
            rows,
        });
    }
    Ok(out)
}

/// Distribute one reference `*CLOAD` (`dof` is 0-based) to the surface rows
/// (`../src/cloaddistributing.f` without an `ORIENTATION`).
fn distribute_cload(
    coupling: &DistributingLoad,
    dof: usize,
    value: f64,
    dofmap: &DofMap,
    f: &mut [f64],
) {
    let direction = if dof < 3 { dof } else { dof - 3 };
    for (index, &(node, row)) in coupling.rows.iter().enumerate() {
        let component = index % 3;
        let coeff = if dof < 3 {
            coupling.axes[0][direction] * row[0]
                + coupling.axes[1][direction] * row[1]
                + coupling.axes[2][direction] * row[2]
        } else {
            coupling.axes[0][direction] * row[3]
                + coupling.axes[1][direction] * row[4]
                + coupling.axes[2][direction] * row[5]
        };
        if let Some(global) = dofmap.dof(node, component) {
            f[global] += value * coeff;
        }
    }
}

/// Eigendecomposition of a symmetric 3x3 matrix (cyclic Jacobi).  Returns
/// ascending eigenvalues and the columns of the eigenvector matrix.
#[allow(clippy::needless_range_loop)]
fn symmetric_eigen(m: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut a = m;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..30 {
        let mut off = 0.0;
        for i in 0..3 {
            for j in (i + 1)..3 {
                off += a[i][j] * a[i][j];
            }
        }
        if off <= 1e-30 {
            break;
        }
        for p in 0..3 {
            for q in (p + 1)..3 {
                if a[p][q].abs() <= 1e-18 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (1.0 + theta * theta).sqrt())
                } else {
                    -1.0 / (-theta + (1.0 + theta * theta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..3 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..3 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..3 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
    let values = [
        a[order[0]][order[0]],
        a[order[1]][order[1]],
        a[order[2]][order[2]],
    ];
    let mut vectors = [[0.0; 3]; 3];
    for (column, &source) in order.iter().enumerate() {
        for row in 0..3 {
            vectors[row][column] = v[row][source];
        }
    }
    (values, vectors)
}

fn assemble_loads_with_amplitudes(
    model: &Model,
    dofmap: &DofMap,
    step: &Step,
    load_factor: f64,
    times: Option<(f64, f64)>,
    ramp: f64,
    displacement: Option<&[[f64; 3]]>,
) -> Result<Vec<f64>, SolveError> {
    let mut f = vec![0.0; dofmap.ndof];

    // `*CLOAD` is a *value*, not an increment: in CalculiX a later entry for
    // the same node/dof replaces the earlier one (`xforc(1,id)=value` in
    // `src/cloads.f`).  `ccx-input` resolves step inheritance by cloning the
    // previous step's entries, so the same node/dof can occur several times
    // here; summing them would cancel a `OP=MOD` load reversal.  Keep the
    // last entry, exactly like CalculiX.  The amplitude of that last entry is
    // kept with it.
    let mut cload = vec![0.0; dofmap.ndof];
    let mut cload_amplitude = vec![1.0; dofmap.ndof];
    let mut local_loads: std::collections::BTreeMap<(usize, usize), (f64, f64)> =
        std::collections::BTreeMap::new();
    let transforms = crate::transform::node_transforms(model);
    for load in &step.cload {
        let factor = match step.cload_amplitude.get(&(load.node, load.dof)) {
            Some(name) => amplitude_factor(model, name, times, ramp),
            None => ramp,
        };
        if let Some(global) = dofmap.dof(load.node, load.dof) {
            cload[global] = load.value;
            cload_amplitude[global] = factor;
        }
        // A `*TRANSFORM` node interprets dofs 1..3 in its local frame
        // (`cload.f:101-123`); dofs 4..6 stay global.
        if load.dof < 3 && transforms.get(load.node).copied().flatten().is_some() {
            local_loads.insert((load.node, load.dof), (load.value, factor));
            // The local card is the authoritative one for these translations;
            // do not also apply a stale global entry for the same node/dof.
            for component in 0..3 {
                if let Some(global) = dofmap.dof(load.node, component) {
                    cload[global] = 0.0;
                }
            }
        }
    }
    // `*COUPLING, *DISTRIBUTING` (`../src/cloaddistributing.f`): a `*CLOAD`
    // on the reference node is not applied there.  It is distributed to the
    // surface nodes with the coefficients `coeffc` of `../src/couplings.f`.
    // The reference loads are captured before the direct assembly and the
    // reference dofs are zeroed.
    let distributing = distributing_couplings(model)?;
    for coupling in &distributing {
        for load in &step.cload {
            if load.node != coupling.ref_node || load.dof > 5 {
                continue;
            }
            let factor = match step.cload_amplitude.get(&(load.node, load.dof)) {
                Some(name) => amplitude_factor(model, name, times, ramp),
                None => ramp,
            };
            distribute_cload(
                coupling,
                load.dof,
                load.value * factor * load_factor,
                dofmap,
                &mut f,
            );
        }
        for component in 0..6 {
            if let Some(global) = dofmap.dof(coupling.ref_node, component) {
                cload[global] = 0.0;
            }
        }
    }
    for ((value, amplitude), force) in cload.iter().zip(&cload_amplitude).zip(f.iter_mut()) {
        *force += value * amplitude * load_factor;
    }

    // Local concentrated loads: `f_global = f_local * a(:,local)`.
    for ((node, local_dof), (value, factor)) in local_loads {
        let Some(transform_index) = transforms.get(node).copied().flatten() else {
            continue;
        };
        let Some(axes) = crate::transform::axes_at(model, &model.transforms[transform_index], node)
        else {
            continue;
        };
        for (component, row) in axes.iter().enumerate() {
            if let Some(global) = dofmap.dof(node, component) {
                f[global] += value * factor * load_factor * row[local_dof];
            }
        }
    }

    // `*DLOAD, AMPLITUDE=` is stored per entry of `step.dload`.
    let mut dload_scale = Vec::with_capacity(step.dload.len());
    for (index, _dload) in step.dload.iter().enumerate() {
        let factor = match step
            .dload_amplitude
            .get(index)
            .and_then(|name| name.as_deref())
        {
            Some(name) => amplitude_factor(model, name, times, ramp),
            None => ramp,
        };
        dload_scale.push(factor);
    }

    for (dload_index, dload) in step.dload.iter().enumerate() {
        let load_factor = load_factor * dload_scale.get(dload_index).copied().unwrap_or(1.0);
        match dload {
            Dload::Pressure { faces, magnitude } => {
                let magnitude = magnitude * load_factor;
                for &(element, face) in faces {
                    let Some(elem) = model.elements.get(element) else {
                        return Err(SolveError::InvalidLoad(format!(
                            "pressure on unknown element index {element}"
                        )));
                    };
                    // A `*MODEL CHANGE`-removed element has no section and no
                    // active dofs; CalculiX keeps the load entry but skips the
                    // deactivated element.
                    if model.section_of(element).is_none() {
                        continue;
                    }
                    let local =
                        element_pressure_displaced(model, element, face, magnitude, displacement)?;
                    add_local(model, dofmap, elem, &local, &mut f);
                }
            }
            Dload::Gravity {
                elements,
                magnitude,
                direction,
            } => {
                let magnitude = magnitude * load_factor;
                for &element in elements {
                    let Some(elem) = model.elements.get(element) else {
                        return Err(SolveError::InvalidLoad(format!(
                            "gravity on unknown element index {element}"
                        )));
                    };
                    if model.section_of(element).is_none() {
                        continue;
                    }
                    if elem.etype.family() == ElementFamily::Point {
                        // A `MASS` element has its own mass value and no
                        // material; springs/dashpots have no inertia.
                        if let Some(mass) = point_mass(model, element)? {
                            let local: Vec<f64> = (0..elem.nodes.len() * 3)
                                .map(|i| {
                                    if i % 3 == 0 {
                                        mass * magnitude * direction[0]
                                    } else if i % 3 == 1 {
                                        mass * magnitude * direction[1]
                                    } else {
                                        mass * magnitude * direction[2]
                                    }
                                })
                                .collect();
                            add_local(model, dofmap, elem, &local, &mut f);
                        }
                        continue;
                    }
                    let density = element_density(model, element)?;
                    let body = [
                        density * magnitude * direction[0],
                        density * magnitude * direction[1],
                        density * magnitude * direction[2],
                    ];
                    add_body_force(model, dofmap, element, body, &mut f)?;
                }
            }
            // Self-gravity between all nodes (`../src/bodyforce.f`,
            // `ibody(1,*)==3`) needs the node masses and the Newton constant
            // of `*PHYSICAL CONSTANTS`; it is not implemented by this solver,
            // so do not silently drop the load.
            Dload::Newton { .. } => {
                return Err(SolveError::InvalidLoad(
                    "NEWTON self-gravity load is not implemented".to_string(),
                ));
            }
            // `PxNP` takes the pressure from the boundary condition of dof 2
            // of the named node (`../src/tempload.f` lines 373-383:
            // `xloadact(1,i)=xbounact(ilboun(id))`).  The label's face is
            // loaded with that value, exactly like a uniform `Px`.
            Dload::NetworkPressure { faces, node } => {
                let value = boundary_pressure(model, step, *node)?;
                let magnitude = value * load_factor;
                for &(element, face) in faces {
                    let Some(elem) = model.elements.get(element) else {
                        return Err(SolveError::InvalidLoad(format!(
                            "network pressure on unknown element index {element}"
                        )));
                    };
                    if model.section_of(element).is_none() {
                        continue;
                    }
                    let local =
                        element_pressure_displaced(model, element, face, magnitude, displacement)?;
                    add_local(model, dofmap, elem, &local, &mut f);
                }
            }
            // `PxNUy` is defined by the user subroutine `dload.f`
            // (`doc/CalculiX.tex` §"Distributed loads").  No user subroutine
            // is linked, so the numerical fields of the data line are used as
            // the pressure magnitude: the first value is the uniform pressure
            // of the face.  This is the documented simplification; a deck that
            // supplies no value is rejected instead of silently unloading.
            Dload::NonUniformPressure {
                faces,
                label,
                values,
            } => {
                let Some(magnitude) = values.first().copied() else {
                    return Err(SolveError::InvalidLoad(format!(
                        "*DLOAD {label}: non-uniform pressure needs a magnitude (the \
                         user subroutine dload.f is not available); supply the pressure \
                         as the first value of the data line"
                    )));
                };
                let magnitude = magnitude * load_factor;
                for &(element, face) in faces {
                    let Some(elem) = model.elements.get(element) else {
                        return Err(SolveError::InvalidLoad(format!(
                            "non-uniform pressure on unknown element index {element}"
                        )));
                    };
                    if model.section_of(element).is_none() {
                        continue;
                    }
                    let local =
                        element_pressure_displaced(model, element, face, magnitude, displacement)?;
                    add_local(model, dofmap, elem, &local, &mut f);
                }
            }
            Dload::BodyForce {
                elements,
                direction,
                magnitude,
            } => {
                let magnitude = magnitude * load_factor;
                let body = [
                    magnitude * direction[0],
                    magnitude * direction[1],
                    magnitude * direction[2],
                ];
                for &element in elements {
                    add_body_force(model, dofmap, element, body, &mut f)?;
                }
            }
            Dload::Centrifugal {
                elements,
                omega2,
                point,
                axis,
            } => {
                let omega2 = omega2 * load_factor;
                let axis_norm = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
                if axis_norm <= f64::MIN_POSITIVE {
                    return Err(SolveError::InvalidLoad(
                        "centrifugal load with a zero axis".to_string(),
                    ));
                }
                let axis = [
                    axis[0] / axis_norm,
                    axis[1] / axis_norm,
                    axis[2] / axis_norm,
                ];
                for &element in elements {
                    let Some(elem) = model.elements.get(element) else {
                        return Err(SolveError::InvalidLoad(format!(
                            "centrifugal load on unknown element index {element}"
                        )));
                    };
                    if model.section_of(element).is_none() {
                        continue;
                    }
                    let local = crate::centrifugal_load(model, element, omega2, *point, axis)?;
                    add_local(model, dofmap, elem, &local, &mut f);
                }
            }
        }
    }

    Ok(f)
}

/// Value of the pressure boundary condition that feeds a `PxNP` load.
///
/// `tempload.f` uses the boundary condition on dof 2 (`*BOUNDARY, ... ,2`)
/// of the network node and applies it as the face pressure.  The same
/// inheritance rule as [`assemble_loads_scaled`] is used: the step's complete
/// boundary set if it has one, otherwise `initial_boundary`.
fn boundary_pressure(model: &Model, step: &Step, node: usize) -> Result<f64, SolveError> {
    let boundaries: &[ccx_model::Boundary] = if step.boundary.is_empty() {
        &model.initial_boundary
    } else {
        &step.boundary
    };
    for boundary in boundaries.iter().rev() {
        if boundary.node != node {
            continue;
        }
        // dof 2 is the y translation, 0-based dof 1.
        if boundary.first_dof <= 1 && boundary.last_dof >= 1 {
            return Ok(boundary.value);
        }
    }
    Err(SolveError::InvalidLoad(format!(
        "network pressure references node {}, which has no *BOUNDARY on dof 2 \
         (the PxNP pressure is the boundary value of that dof)",
        model.nodes.get(node).map_or(-1, |n| n.id)
    )))
}

fn add_body_force(
    model: &Model,
    dofmap: &DofMap,
    element: usize,
    body: [f64; 3],
    f: &mut [f64],
) -> Result<(), SolveError> {
    let Some(elem) = model.elements.get(element) else {
        return Err(SolveError::InvalidLoad(format!(
            "body force on unknown element index {element}"
        )));
    };
    let local = consistent_body_force(model, element, body)?;
    add_local(model, dofmap, elem, &local, f);
    Ok(())
}

fn add_local(
    model: &Model,
    dofmap: &DofMap,
    elem: &ccx_model::Element,
    local: &[f64],
    f: &mut [f64],
) {
    let n = crate::elements::active_dofs_per_node(model, dofmap, elem);
    let Some(dofs) = dofmap.element_dofs(&elem.nodes, n) else {
        return;
    };
    // A `MASS` element always returns its nominal three components per node;
    // only the active dofs (two on an axisymmetric node) are applied.
    if local.len() < dofs.len() {
        return;
    }
    for (&dof, &value) in dofs.iter().zip(local) {
        f[dof] += value;
    }
}

fn element_density(model: &Model, element: usize) -> Result<f64, SolveError> {
    let Some(material) = model
        .material_of(element)
        .and_then(|index| model.materials.get(index))
    else {
        let id = model.elements.get(element).map(|e| e.id).unwrap_or(-1);
        return Err(SolveError::MissingSection { element: id });
    };
    material.density.ok_or_else(|| {
        let id = model.elements.get(element).map(|e| e.id).unwrap_or(-1);
        SolveError::MissingDensity { element: id }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Boundary, Dload, Elastic, ElasticType, Element, FaceLabel, Material, Section};

    fn cube() -> (Model, Step) {
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let mut model = Model::new();
        for (i, x) in coords.iter().enumerate() {
            model.add_node((i + 1) as i32, *x).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ccx_model::ElementType::C3D8,
            nodes: (0..8).collect(),
            elset: None,
        });
        model.element_map.insert(1, 0);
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
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        (model, Step::default())
    }

    #[test]
    fn network_pressure_uses_the_boundary_value() {
        let (model, mut step) = cube();
        step.dload.push(Dload::NetworkPressure {
            faces: vec![(0, FaceLabel::S(2))],
            node: 0,
        });
        step.boundary.push(Boundary {
            node: 0,
            first_dof: 1,
            last_dof: 1,
            value: -1.0,
            explicit_value: true,
        });
        let dofmap = crate::DofMap::build(&model);
        let network = assemble_loads_scaled(&model, &dofmap, &step, 1.0).unwrap();

        let (model2, mut uniform) = cube();
        uniform.dload.push(Dload::Pressure {
            faces: vec![(0, FaceLabel::S(2))],
            magnitude: -1.0,
        });
        let reference = assemble_loads_scaled(&model2, &dofmap, &uniform, 1.0).unwrap();
        assert_eq!(network, reference);
        assert!(network.iter().any(|value| *value != 0.0));
    }

    #[test]
    fn nonuniform_pressure_uses_its_first_value() {
        let (model, mut step) = cube();
        step.dload.push(Dload::NonUniformPressure {
            faces: vec![(0, FaceLabel::S(2))],
            label: "P2NU1".to_string(),
            values: vec![-2.0],
        });
        let (model2, mut uniform) = cube();
        uniform.dload.push(Dload::Pressure {
            faces: vec![(0, FaceLabel::S(2))],
            magnitude: -2.0,
        });
        let dofmap = crate::DofMap::build(&model);
        let nonuniform = assemble_loads_scaled(&model, &dofmap, &step, 1.0).unwrap();
        let reference = assemble_loads_scaled(&model2, &dofmap, &uniform, 1.0).unwrap();
        assert_eq!(nonuniform, reference);
    }
}
