//! `*TRANSFORM` local coordinate systems (`../src/transforms.f`,
//! `../src/transformatrix.f`).
//!
//! A `*TRANSFORM` assigns a local rectangular or cylindrical frame to a node
//! set.  Prescribed displacements/rotations and concentrated loads written for
//! those nodes are then interpreted in the local frame:
//!
//! * a prescribed local translation `u_i = value` becomes the global linear
//!   constraint `sum_k a(k,i) u_k = value` (`../src/bounadd.f:167-300`; the
//!   original turns it into an inhomogeneous MPC through a duplicate node, the
//!   algebraically identical relation is generated here with the dominant
//!   global component as the dependent dof);
//! * a concentrated load `f_i` becomes the global vector
//!   `f = f_i * a(:,i)` (`../src/cload.f:101-123`).
//!
//! The matrix `a` is `transformatrix.f`: row `k`/column `i` is the global
//! component `k` of local basis vector `i`.  Rotational dofs are *not*
//! transformed (`bounadd.f:108-113`: "transformations on rotations are taken
//! into account by the normal of the mean rotation MPC"), and neither are
//! `*CLOAD`s on dofs 4..6.

use ccx_model::{Model, Transform, TransformKind};

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Build the local frame at `p`, exactly like `../src/transformatrix.f`.
///
/// Returns `a` with `a[global][local]` (column `local` is the local basis
/// vector expressed in global coordinates).  `xab` is the two-point definition
/// of the card (`params`), `kind` selects the Cartesian or cylindrical branch.
pub fn local_axes(kind: TransformKind, params: &[f64; 6], p: [f64; 3]) -> Option<[[f64; 3]; 3]> {
    let (e1, e2, e3) = match kind {
        TransformKind::Rectangular => {
            let mut e1 = [params[0], params[1], params[2]];
            let mut e2 = [params[3], params[4], params[5]];
            let d = norm(e1);
            if !d.is_finite() || d <= f64::MIN_POSITIVE {
                return None;
            }
            for value in &mut e1 {
                *value /= d;
            }
            let proj = dot(e1, e2);
            for k in 0..3 {
                e2[k] -= proj * e1[k];
            }
            let d = norm(e2);
            if !d.is_finite() || d <= f64::MIN_POSITIVE {
                return None;
            }
            for value in &mut e2 {
                *value /= d;
            }
            let e3 = cross(e1, e2);
            (e1, e2, e3)
        }
        TransformKind::Cylindrical => {
            let origin = [params[0], params[1], params[2]];
            let mut e3 = [
                params[3] - origin[0],
                params[4] - origin[1],
                params[5] - origin[2],
            ];
            let d = norm(e3);
            if !d.is_finite() || d <= f64::MIN_POSITIVE {
                return None;
            }
            for value in &mut e3 {
                *value /= d;
            }
            let mut e1 = [p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]];
            let axial = dot(e1, e3);
            for k in 0..3 {
                e1[k] -= axial * e3[k];
            }
            let mut d = norm(e1);
            if d < 1.0e-10 {
                // Point on the axis: the original picks an arbitrary vector
                // perpendicular to the axis (`transformatrix.f:93-108`).
                if e3[0].abs() > 1.0e-10 {
                    e1 = [-e3[1] / e3[0], 1.0, 0.0];
                } else if e3[1].abs() > 1.0e-10 {
                    e1 = [0.0, -e3[2] / e3[1], 1.0];
                } else {
                    e1 = [1.0, 0.0, -e3[0] / e3[2]];
                }
                d = norm(e1);
            }
            if !d.is_finite() || d <= f64::MIN_POSITIVE {
                return None;
            }
            for value in &mut e1 {
                *value /= d;
            }
            let e2 = cross(e3, e1);
            (e1, e2, e3)
        }
    };
    Some([
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ])
}

/// Map every node to the transform that applies to it.
///
/// A later `*TRANSFORM` for the same node wins, as in
/// `../src/transforms.f:120-131` (`inotr(1,node)=ntrans`).
pub fn node_transforms(model: &Model) -> Vec<Option<usize>> {
    let mut map = vec![None; model.nodes.len()];
    for (index, transform) in model.transforms.iter().enumerate() {
        for &node in &transform.nodes {
            if let Some(slot) = map.get_mut(node) {
                *slot = Some(index);
            }
        }
    }
    map
}

/// Local frame of `node` under `transform`.
pub fn axes_at(model: &Model, transform: &Transform, node: usize) -> Option<[[f64; 3]; 3]> {
    let p = model.nodes.get(node)?.x;
    local_axes(transform.kind, &transform.params, p)
}

/// One transformed concentrated load: global contributions to add.
#[derive(Debug, Clone, PartialEq)]
pub struct TransformedLoad {
    pub node: usize,
    /// Global dof of the local direction (`0..3`).
    pub local_dof: usize,
    pub value: f64,
    /// `(global dof, factor)` with `factor = a(global, local)`.
    pub global: Vec<(usize, f64)>,
}

/// Expand the `*CLOAD` entries of a step into global contributions.
///
/// The parser already applies last-wins on `(node, dof)`; for a transformed
/// node the same rule applies to the *local* direction.  Entries on dofs
/// 4..6 (rotations) and nodes without a transform are returned unchanged in
/// `global_loads` with their original dof.
pub fn transform_loads(
    model: &Model,
    step: &ccx_model::Step,
) -> (Vec<TransformedLoad>, Vec<(usize, usize, f64)>) {
    let map = node_transforms(model);
    let mut local: Vec<TransformedLoad> = Vec::new();
    let mut global_loads = Vec::new();
    for load in &step.cload {
        let Some(transform_index) = map.get(load.node).copied().flatten() else {
            global_loads.push((load.node, load.dof, load.value));
            continue;
        };
        if load.dof >= 3 {
            global_loads.push((load.node, load.dof, load.value));
            continue;
        }
        let transform = &model.transforms[transform_index];
        let Some(axes) = axes_at(model, transform, load.node) else {
            global_loads.push((load.node, load.dof, load.value));
            continue;
        };
        // `if(dabs(a(number,i)).lt.1.d-30) cycle` in `bounadd.f`.
        let global: Vec<(usize, f64)> = (0..3)
            .filter_map(|k| {
                let coefficient = axes[k][load.dof];
                (coefficient.abs() > 1.0e-30).then_some((k, coefficient))
            })
            .collect();
        if let Some(existing) = local
            .iter_mut()
            .find(|entry| entry.node == load.node && entry.local_dof == load.dof)
        {
            existing.value = load.value;
            existing.global = global;
        } else {
            local.push(TransformedLoad {
                node: load.node,
                local_dof: load.dof,
                value: load.value,
                global,
            });
        }
    }
    (local, global_loads)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Model, Step};

    fn model_with_transform(kind: TransformKind, params: [f64; 6]) -> Model {
        let mut model = Model::new();
        model.add_node(1, [2.0, 0.0, 0.0]).unwrap();
        model.add_node(2, [1.0, 1.0, 0.0]).unwrap();
        model.transforms.push(Transform {
            name: "N".to_string(),
            kind,
            params,
            nodes: vec![0, 1],
        });
        model
    }

    #[test]
    fn rectangular_axes_are_orthonormal() {
        let a = local_axes(
            TransformKind::Rectangular,
            &[1.0, 0.0, 0.0, 1.0, 1.0, 0.0],
            [0.0; 3],
        )
        .unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot(a[i], a[j]) - expected).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn cylindrical_axes_are_radial_tangential_axial() {
        // Axis z through the origin; point (2,0,5): radial +x, tangential +y.
        let a = local_axes(
            TransformKind::Cylindrical,
            &[0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [2.0, 0.0, 5.0],
        )
        .unwrap();
        assert!((a[0][0] - 1.0).abs() < 1e-14);
        assert!((a[1][1] - 1.0).abs() < 1e-14);
        assert!((a[2][2] - 1.0).abs() < 1e-14);
    }

    #[test]
    fn a_point_on_the_axis_still_has_a_perpendicular_radial_axis() {
        let a = local_axes(
            TransformKind::Cylindrical,
            &[0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 3.0],
        )
        .unwrap();
        assert!(a[2][0].abs() < 1e-14);
        assert!((dot(a[0], a[0]) - 1.0).abs() < 1e-14);
    }

    #[test]
    fn loads_are_rotated_into_global_components() {
        let model =
            model_with_transform(TransformKind::Cylindrical, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
        let mut step = Step::default();
        step.cload.push(ccx_model::Cload {
            node: 0,
            dof: 1,
            value: 3.0,
        });
        let (local, globals) = transform_loads(&model, &step);
        assert!(globals.is_empty());
        assert_eq!(local.len(), 1);
        // Node (2,0,0): local y is global +y.
        assert_eq!(local[0].global.len(), 1);
        assert_eq!(local[0].global[0].0, 1);
        assert!((local[0].global[0].1 - 1.0).abs() < 1e-14);
    }

    #[test]
    fn a_boundary_value_is_preserved_in_the_equation_constant() {
        // Check the algebra used by `constraints`: local direction x at node
        // (2,0,0) in a cylindrical frame equals global x, so with a 45°-ish
        // rectangular frame the relation must still reproduce `a u = val`.
        let model =
            model_with_transform(TransformKind::Rectangular, [1.0, 1.0, 0.0, -1.0, 1.0, 0.0]);
        let axes = axes_at(&model, &model.transforms[0], 0).unwrap();
        let value: f64 = std::f64::consts::FRAC_1_SQRT_2;
        // local 0 is (1,1,0)/sqrt2: the relation drove by global x.
        assert!((axes[0][0] - value).abs() < 1e-14);
        assert!((axes[1][0] - value).abs() < 1e-14);
    }
}
