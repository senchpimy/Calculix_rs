//! Gradient error estimator written as the `ERROR` FRD block.
//!
//! This is a direct transcription of `src/errorestimator.f`: the error in a
//! node is the maximum difference of the extreme principal stresses across the
//! integration points of the incident elements (mechanical problems), mapped
//! to a stress error in percent through the heuristic formulas hard-coded in
//! the Fortran routine.  It is **not** the Zienkiewicz–Zhu estimator of
//! [`ccx_remesh`]; `src/frd.c` writes this one under `filab(13) == "ERR "`.
//!
//! The element classes are selected from the *expanded* element label of
//! `src/gen3delem.f` (for example `CPS8` becomes `"C3D20 S"`, i.e. the
//! expanded 20-node brick), exactly like the `lakonl(4:...)` tests of the
//! Fortran routine.
//!
//! The routine only needs integration-point stresses, which are part of
//! [`ccx_model::StepResult`], so no additional solver data is required.

use ccx_model::{ElementFamily, ElementType, Model, StepResult};

/// Heuristic family of `src/errorestimator.f` (mechanical branch).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    Tet10,
    Brick20,
    Brick20Expanded,
    Brick20Reduced,
    Brick20ReducedExpanded,
    Brick8I,
    Brick8,
    Brick8Expanded,
    Wedge15,
    /// Element families the Fortran routine does not cover
    /// (`C3D8R*`, `C3D6*`, `C3D4`): the estimate stays zero.
    Uncovered,
}

struct Params {
    /// Number of corner nodes reported to the nodes.
    corners: usize,
    /// Number of integration points used in the first pass.
    points: usize,
    class: Class,
}

/// Element parameters of `src/errorestimator.f`.
fn params(etype: &ElementType) -> Option<Params> {
    use Class::*;
    use ElementType::*;
    Some(match etype {
        // --- true solids ---------------------------------------------------
        C3D10 => Params {
            corners: 4,
            points: 4,
            class: Tet10,
        },
        C3D4 => Params {
            corners: 4,
            points: 1,
            class: Uncovered,
        },
        C3D20 => Params {
            corners: 8,
            points: 27,
            class: Brick20,
        },
        C3D20R => Params {
            corners: 8,
            points: 8,
            class: Brick20Reduced,
        },
        C3D8 => Params {
            corners: 8,
            points: 8,
            class: Brick8,
        },
        C3D8I => Params {
            corners: 8,
            points: 8,
            class: Brick8I,
        },
        C3D8R => Params {
            corners: 8,
            points: 1,
            class: Uncovered,
        },
        C3D15 => Params {
            corners: 6,
            points: 9,
            class: Wedge15,
        },
        C3D6 => Params {
            corners: 6,
            points: 2,
            class: Uncovered,
        },
        // --- plane stress / plane strain / axisymmetric --------------------
        CPS3 | CPE3 | CAX3 => Params {
            corners: 3,
            points: 1,
            class: Uncovered,
        },
        CPS4R | CPE4R | CAX4R => Params {
            corners: 4,
            points: 1,
            class: Uncovered,
        },
        CPS4 | CPE4 | CAX4 => Params {
            corners: 4,
            points: 4,
            class: Brick8Expanded,
        },
        CPS6 | CPE6 | CAX6 => Params {
            corners: 3,
            points: 7,
            class: Uncovered,
        },
        CPS8 | CPE8 | CAX8 => Params {
            corners: 4,
            points: 9,
            class: Brick20Expanded,
        },
        CPS8R | CPE8R | CAX8R => Params {
            corners: 4,
            points: 4,
            class: Brick20ReducedExpanded,
        },
        // --- shells / membranes -------------------------------------------
        S3 | M3D3 | M2D3 => Params {
            corners: 3,
            points: 1,
            class: Uncovered,
        },
        S4 | M3D4 | M2D4 => Params {
            corners: 4,
            points: 4,
            class: Brick8I,
        },
        S4R | M3D4R => Params {
            corners: 4,
            points: 1,
            class: Uncovered,
        },
        S6 | M3D6 => Params {
            corners: 3,
            points: 7,
            class: Uncovered,
        },
        S8 | M3D8 => Params {
            corners: 4,
            points: 9,
            class: Brick20,
        },
        S8R | M3D8R => Params {
            corners: 4,
            points: 4,
            class: Brick20Reduced,
        },
        // --- beams / trusses ----------------------------------------------
        B21 | B31 | B31R | T2D2 | T3D2 => Params {
            corners: 2,
            points: 1,
            class: Brick8I,
        },
        B22 | B32 | T3D3 => Params {
            corners: 3,
            points: 2,
            class: Brick20,
        },
        B32R => Params {
            corners: 3,
            // `errorestimator.f` sees the expanded `C3D20RB`; its
            // `lakonl(4:6) == '20R'` branch selects the 8-point `gauss3d2`
            // rule (`mint3d=8`), not the 2 axial stations of the print scheme.
            points: 8,
            class: Brick20Reduced,
        },
        _ => return None,
    })
}

/// Apply the heuristic of `src/errorestimator.f`.
fn heuristic(class: Class, relative: f64) -> f64 {
    match class {
        Class::Tet10 => 30.0 * relative,
        Class::Brick20 => {
            if relative <= 0.26 {
                5.115 * relative
            } else {
                27.792 * relative - 5.895
            }
        }
        Class::Brick20Expanded => {
            if relative <= 0.325 {
                9.538 * relative
            } else {
                53.695 * relative - 14.351
            }
        }
        Class::Brick20Reduced => {
            if relative <= 0.18 {
                20.278 * relative
            } else {
                74.318 * relative - 9.727
            }
        }
        Class::Brick20ReducedExpanded => 54.054 * relative,
        Class::Brick8I => {
            if relative <= 0.165 {
                30.303 * relative
            } else {
                139.535 * relative - 18.023
            }
        }
        Class::Brick8 => {
            if relative <= 0.157 {
                31.847 * relative
            } else {
                85.324 * relative - 8.396
            }
        }
        Class::Brick8Expanded => 74.074 * relative,
        Class::Wedge15 => 46.189 * relative,
        Class::Uncovered => 0.0,
    }
}

/// Error estimate in percent for every model node (`errn` of `src/frd.c`).
///
/// `step` is only used to look up the element types; the values come from
/// [`StepResult::elements`].
pub fn error_estimator(model: &Model, result: &StepResult) -> Vec<f64> {
    let mut relative = vec![0.0f64; model.nodes.len()];

    // First pass: maximum relative principal stress difference per node.
    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            continue;
        };
        let Some(params) = params(&element.etype) else {
            continue;
        };
        // `src/errorestimator.f` tracks both extreme eigenvalues separately
        // and then selects the pair with the larger absolute value.
        let mut min1 = f64::INFINITY;
        let mut max1 = f64::NEG_INFINITY;
        let mut min3 = f64::INFINITY;
        let mut max3 = f64::NEG_INFINITY;
        for point in element_result.integration_points.iter().take(params.points) {
            let (smallest, largest) = principal_extremes(point.stress);
            min1 = min1.min(smallest);
            max1 = max1.max(smallest);
            min3 = min3.min(largest);
            max3 = max3.max(largest);
        }
        if !min1.is_finite() || !max3.is_finite() {
            continue;
        }
        let (minimum, maximum) = if max3 >= -min1 {
            (min3, max3)
        } else {
            (min1, max1)
        };
        let absolute = maximum - minimum;
        let scale = maximum.abs().max(minimum.abs());
        let value = if scale < 1.0e-30 {
            0.0
        } else {
            absolute / scale
        };
        for &node in element.nodes.iter() {
            if let Some(slot) = relative.get_mut(node) {
                *slot = (*slot).max(value);
            }
        }
    }

    // Second pass: heuristic conversion to a stress error.
    let mut out = vec![0.0f64; model.nodes.len()];
    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            continue;
        };
        let Some(params) = params(&element.etype) else {
            continue;
        };
        // The reference files report the estimate at every element node
        // (including the midside nodes), so the maximum is propagated to the
        // whole connectivity.  `corners` is kept for the element classes that
        // need it.
        let _ = params.corners;
        for &node in element.nodes.iter() {
            if let Some(slot) = out.get_mut(node) {
                *slot = slot.max(heuristic(params.class, relative[node]));
            }
        }
    }
    out
}

/// Smallest and largest eigenvalue of a symmetric 3x3 stress tensor given as
/// `[xx, yy, zz, xy, xz, yz]` (`calceigenvalues` of `src/errorestimator.f`).
fn principal_extremes(s: [f64; 6]) -> (f64, f64) {
    let a = s[0];
    let b = s[1];
    let c = s[2];
    let d = s[3];
    let e = s[4];
    let f = s[5];
    // Characteristic polynomial of a symmetric 3x3 matrix.
    let p1 = d * d + e * e + f * f;
    if p1 < 1.0e-30 {
        let mut values = [a, b, c];
        values.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        return (values[0], values[2]);
    }
    let q = (a + b + c) / 3.0;
    let p2 = (a - q).powi(2) + (b - q).powi(2) + (c - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    if p < 1.0e-30 {
        return (q, q);
    }
    let b11 = (a - q) / p;
    let b22 = (b - q) / p;
    let b33 = (c - q) / p;
    let b12 = d / p;
    let b13 = e / p;
    let b23 = f / p;
    let det = b11 * (b22 * b33 - b23 * b23) - b12 * (b12 * b33 - b23 * b13)
        + b13 * (b12 * b23 - b22 * b13);
    let mut r = det / 2.0;
    r = r.clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    let largest = q + 2.0 * p * phi.cos();
    let smallest = q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos();
    (smallest, largest)
}

/// Error estimate of an expanded job, projected back to the source nodes.
///
/// CalculiX computes the `ERROR` block on the expanded solid and transfers it
/// to the source node; the maximum over the section nodes reproduces the
/// reference `simplebeampipe5` block much more closely than their mean.
/// `node_parent[i]` is the 0-based source node of expanded node `i`
/// (`ExpandedModel::parent`).  This is the compact-`OUTPUT=2D` hand-off the
/// CLI uses for decks such as `simplebeampipe5`.
pub fn expanded_error_on_source(
    source_node_count: usize,
    expanded_model: &Model,
    expanded_result: &StepResult,
    node_parent: &[Option<usize>],
) -> Vec<f64> {
    let expanded = error_estimator(expanded_model, expanded_result);
    let mut out: Vec<f64> = vec![0.0; source_node_count];
    for (index, parent) in node_parent.iter().enumerate() {
        let Some(parent) = parent else {
            continue;
        };
        let Some(&value) = expanded.get(index) else {
            continue;
        };
        if let Some(slot) = out.get_mut(*parent) {
            *slot = (*slot).max(value);
        }
    }
    out
}

/// True when the estimator produces a non-zero block for this model.
pub fn has_estimable_elements(model: &Model) -> bool {
    model
        .elements
        .iter()
        .any(|element| !matches!(element.etype.family(), ElementFamily::Point))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn principal_extremes_of_uniaxial_tensor() {
        let (smallest, largest) = principal_extremes([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!((smallest - 0.0).abs() < 1.0e-12);
        assert!((largest - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn heuristic_matches_fortran_constants() {
        assert!((heuristic(Class::Brick20Expanded, 0.5) - (53.695 * 0.5 - 14.351)).abs() < 1e-12);
        assert!((heuristic(Class::Tet10, 0.2) - 6.0).abs() < 1e-12);
    }

    #[test]
    fn uniaxial_range_is_reported_at_every_corner() {
        use ccx_model::{
            ElementResult, ElementType, IntegrationPointResult, Material, Model, NodalResults,
            Section, StepResult,
        };
        let mut model = Model::new();
        for (index, x) in [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
        .into_iter()
        .enumerate()
        {
            model.add_node(index as i32 + 1, x).unwrap();
        }
        model.materials.push(Material {
            name: "EL".into(),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
            .add_element(1, ElementType::C3D8, (0..8).collect())
            .unwrap();
        let point = |s: f64| IntegrationPointResult {
            point: [0.5, 0.5, 0.5],
            strain: [0.0; 6],
            stress: [s, 0.0, 0.0, 0.0, 0.0, 0.0],
            energy: 0.0,
        };
        let result = StepResult {
            step: 0,
            increment: 1,
            time: 1.0,
            load_factor: 1.0,
            nodal: NodalResults::default(),
            elements: vec![ElementResult {
                element: 0,
                integration_points: vec![point(10.0), point(-10.0)],
            }],
            total_force: [0.0; 3],
        };
        let values = error_estimator(&model, &result);
        // Relative range 1.0 > 0.157: 85.324 * 1.0 - 8.396.
        assert!((values[0] - (85.324 - 8.396)).abs() < 1.0e-9);
        assert!(
            values
                .iter()
                .all(|value| (value - values[0]).abs() < 1.0e-9)
        );
    }
}
